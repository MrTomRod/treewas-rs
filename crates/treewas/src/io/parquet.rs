//! Apache Parquet readers for SNP matrices and phenotypes.
//!
//! Reads directly into the final column-major `Vec<u8>` buffer of [`SnpMatrix`]
//! using projected Arrow record batches (parallelised across column chunks with
//! `rayon`), avoiding both text parsing and row-major intermediate copies.

use std::collections::HashSet;
use std::fs::File;
use std::path::Path;
use std::sync::Arc;

use arrow_array::cast::AsArray;
use arrow_array::types::{
    ArrowDictionaryKeyType, ArrowPrimitiveType, Float32Type, Float64Type, Int8Type, Int16Type,
    Int32Type, Int64Type, UInt8Type, UInt16Type, UInt32Type, UInt64Type,
};
use arrow_array::{Array, BooleanArray, DictionaryArray, PrimitiveArray};
use arrow_schema::{DataType, Schema};
use parquet::arrow::ProjectionMask;
use parquet::arrow::arrow_reader::{
    ArrowReaderMetadata, ArrowReaderOptions, ParquetRecordBatchReaderBuilder,
};
use parquet::file::metadata::ParquetMetaData;
use rayon::prelude::*;

use super::{ColumnSelector, Key, PhenotypeReadOptions, SnpReadOptions};
use crate::data::{NA, Phenotype, SnpMatrix, is_missing_token};
use crate::error::{Error, Result};

/// Maximum number of rows decoded per Arrow `RecordBatch`.
const BATCH_ROWS: usize = 4096;

/// Lock-free, thread-safe `ChunkReader` backed by `pread` on Unix.
///
/// Parquet's default `ChunkReader` for `std::fs::File` uses `try_clone()` +
/// `seek()`, which shares the OS file description offset across clones and
/// would race under concurrent rayon workers.  Using `read_at` / `read_exact_at`
/// avoids both the race and extra `dup`/`seek` syscalls while keeping a single
/// file descriptor open.
#[cfg(unix)]
#[derive(Clone, Debug)]
struct SharedFile {
    file: Arc<File>,
    len: u64,
}

#[cfg(unix)]
impl SharedFile {
    fn open(path: &Path) -> Result<Self> {
        let file = File::open(path).map_err(|e| Error::io(path, e))?;
        let len = file.metadata().map_err(|e| Error::io(path, e))?.len();
        Ok(Self {
            file: Arc::new(file),
            len,
        })
    }

    fn reader(&self) -> Result<Self> {
        Ok(self.clone())
    }
}

#[cfg(unix)]
struct PreadCursor {
    file: Arc<File>,
    pos: u64,
    len: u64,
}

#[cfg(unix)]
impl std::io::Read for PreadCursor {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        use std::os::unix::fs::FileExt;
        if self.pos >= self.len {
            return Ok(0);
        }
        let max = usize::try_from(self.len - self.pos)
            .unwrap_or(usize::MAX)
            .min(buf.len());
        let n = self.file.read_at(&mut buf[..max], self.pos)?;
        self.pos += n as u64;
        Ok(n)
    }
}

#[cfg(unix)]
impl parquet::file::reader::Length for SharedFile {
    fn len(&self) -> u64 {
        self.len
    }
}

#[cfg(unix)]
impl parquet::file::reader::ChunkReader for SharedFile {
    type T = PreadCursor;

    fn get_read(&self, start: u64) -> parquet::errors::Result<Self::T> {
        Ok(PreadCursor {
            file: Arc::clone(&self.file),
            pos: start,
            len: self.len,
        })
    }

    fn get_bytes(&self, start: u64, length: usize) -> parquet::errors::Result<bytes::Bytes> {
        use std::os::unix::fs::FileExt;
        let end = start.checked_add(length as u64).ok_or_else(|| {
            parquet::errors::ParquetError::EOF("read range overflow in parquet file".into())
        })?;
        if end > self.len {
            return Err(parquet::errors::ParquetError::EOF(format!(
                "expected to read {length} bytes at offset {start}, file length is {}",
                self.len
            )));
        }
        let mut buf = vec![0u8; length];
        self.file.read_exact_at(&mut buf, start)?;
        Ok(bytes::Bytes::from(buf))
    }
}

/// Non-Unix fallback: each worker opens its own independent `File` handle.
#[cfg(not(unix))]
#[derive(Clone, Debug)]
struct SharedFile {
    path: std::path::PathBuf,
}

#[cfg(not(unix))]
impl SharedFile {
    fn open(path: &Path) -> Result<Self> {
        // Eagerly check the file can be opened so missing files fail with Error::Io.
        let _ = File::open(path).map_err(|e| Error::io(path, e))?;
        Ok(Self {
            path: path.to_path_buf(),
        })
    }

    fn reader(&self) -> Result<File> {
        File::open(&self.path).map_err(|e| Error::io(&self.path, e))
    }
}

fn pq_err(e: impl std::fmt::Display) -> Error {
    Error::InvalidData(format!("parquet error: {e}"))
}

fn check_unique(names: &[String], what: &str) -> Result<()> {
    let mut seen = HashSet::with_capacity(names.len());
    for n in names {
        if !seen.insert(n.as_str()) {
            return Err(Error::InvalidData(format!("duplicated {what} name '{n}'")));
        }
    }
    Ok(())
}

/// If the Parquet file carries pandas metadata naming a single physical index
/// column (not a virtual `RangeIndex`), return its column index in `schema`.
fn pandas_index_column(meta: &ParquetMetaData, schema: &Schema) -> Option<usize> {
    let kvs = meta.file_metadata().key_value_metadata()?;
    let val = kvs
        .iter()
        .find(|kv| kv.key == "pandas")
        .and_then(|kv| kv.value.as_deref())?;
    let doc: serde_json::Value = serde_json::from_str(val).ok()?;
    let idx_cols = doc.get("index_columns")?.as_array()?;
    if idx_cols.len() != 1 {
        return None;
    }
    let name = idx_cols[0].as_str()?;
    schema.fields().iter().position(|f| f.name() == name)
}

fn resolve_column(sel: &ColumnSelector, schema: &Schema) -> Result<usize> {
    let ncol = schema.fields().len();
    match sel {
        ColumnSelector::Index(i) => {
            if *i < ncol {
                Ok(*i)
            } else {
                Err(Error::InvalidData(format!("column index {i} out of range")))
            }
        }
        ColumnSelector::Name(n) => schema
            .fields()
            .iter()
            .position(|f| f.name() == n)
            .ok_or_else(|| Error::InvalidData(format!("column '{n}' not found"))),
    }
}

/// Append stringified IDs from an Arrow column to `out`.
fn extract_ids(
    arr: &dyn Array,
    out: &mut Vec<String>,
    row_offset: usize,
    what: &str,
) -> Result<()> {
    fn null_err(what: &str, row: usize) -> Error {
        Error::InvalidData(format!("missing (null) {what} id at row {}", row + 1))
    }

    macro_rules! int_ids {
        ($ty:ty) => {{
            let a = arr.as_primitive::<$ty>();
            for i in 0..a.len() {
                if a.is_null(i) {
                    return Err(null_err(what, row_offset + i));
                }
                out.push(a.value(i).to_string());
            }
        }};
    }

    match arr.data_type() {
        DataType::Utf8 => {
            let a = arr.as_string::<i32>();
            for i in 0..a.len() {
                if a.is_null(i) {
                    return Err(null_err(what, row_offset + i));
                }
                out.push(a.value(i).to_string());
            }
        }
        DataType::LargeUtf8 => {
            let a = arr.as_string::<i64>();
            for i in 0..a.len() {
                if a.is_null(i) {
                    return Err(null_err(what, row_offset + i));
                }
                out.push(a.value(i).to_string());
            }
        }
        DataType::Utf8View => {
            let a = arr.as_string_view();
            for i in 0..a.len() {
                if a.is_null(i) {
                    return Err(null_err(what, row_offset + i));
                }
                out.push(a.value(i).to_string());
            }
        }
        DataType::Int8 => int_ids!(Int8Type),
        DataType::Int16 => int_ids!(Int16Type),
        DataType::Int32 => int_ids!(Int32Type),
        DataType::Int64 => int_ids!(Int64Type),
        DataType::UInt8 => int_ids!(UInt8Type),
        DataType::UInt16 => int_ids!(UInt16Type),
        DataType::UInt32 => int_ids!(UInt32Type),
        DataType::UInt64 => int_ids!(UInt64Type),
        DataType::Dictionary(key_dt, _) => {
            extract_dict_ids(arr, key_dt, out, row_offset, what)?;
        }
        other => {
            return Err(Error::InvalidData(format!(
                "unsupported Parquet column type {other:?} for {what} id column"
            )));
        }
    }
    Ok(())
}

fn extract_dict_ids(
    arr: &dyn Array,
    key_dt: &DataType,
    out: &mut Vec<String>,
    row_offset: usize,
    what: &str,
) -> Result<()> {
    fn run<K: ArrowDictionaryKeyType>(
        dict: &DictionaryArray<K>,
        out: &mut Vec<String>,
        row_offset: usize,
        what: &str,
    ) -> Result<()>
    where
        K::Native: TryInto<usize>,
    {
        let keys = dict.keys();
        let vals = dict.values().as_ref();
        // Pre-format referenced dictionary entries lazily.
        let mut cache: Vec<Option<String>> = vec![None; vals.len()];
        for i in 0..dict.len() {
            if dict.is_null(i) {
                return Err(Error::InvalidData(format!(
                    "missing (null) {what} id at row {}",
                    row_offset + i + 1
                )));
            }
            let idx: usize = keys.value(i).try_into().map_err(|_| {
                Error::InvalidData(format!("invalid dictionary index in {what} id column"))
            })?;
            if idx >= vals.len() {
                return Err(Error::InvalidData(format!(
                    "dictionary index {idx} out of range in {what} id column"
                )));
            }
            if vals.is_null(idx) {
                return Err(Error::InvalidData(format!(
                    "missing (null) {what} id at row {}",
                    row_offset + i + 1
                )));
            }
            if let Some(s) = &cache[idx] {
                out.push(s.clone());
            } else {
                let s = scalar_id_at(vals, idx, what)?;
                cache[idx] = Some(s.clone());
                out.push(s);
            }
        }
        Ok(())
    }

    macro_rules! dispatch {
        ($k:ty) => {
            run(arr.as_dictionary::<$k>(), out, row_offset, what)
        };
    }

    match key_dt {
        DataType::Int8 => dispatch!(Int8Type),
        DataType::Int16 => dispatch!(Int16Type),
        DataType::Int32 => dispatch!(Int32Type),
        DataType::Int64 => dispatch!(Int64Type),
        DataType::UInt8 => dispatch!(UInt8Type),
        DataType::UInt16 => dispatch!(UInt16Type),
        DataType::UInt32 => dispatch!(UInt32Type),
        DataType::UInt64 => dispatch!(UInt64Type),
        other => Err(Error::InvalidData(format!(
            "unsupported dictionary key type {other:?} for {what} id column"
        ))),
    }
}

fn scalar_id_at(vals: &dyn Array, idx: usize, what: &str) -> Result<String> {
    Ok(match vals.data_type() {
        DataType::Utf8 => vals.as_string::<i32>().value(idx).to_string(),
        DataType::LargeUtf8 => vals.as_string::<i64>().value(idx).to_string(),
        DataType::Utf8View => vals.as_string_view().value(idx).to_string(),
        DataType::Int8 => vals.as_primitive::<Int8Type>().value(idx).to_string(),
        DataType::Int16 => vals.as_primitive::<Int16Type>().value(idx).to_string(),
        DataType::Int32 => vals.as_primitive::<Int32Type>().value(idx).to_string(),
        DataType::Int64 => vals.as_primitive::<Int64Type>().value(idx).to_string(),
        DataType::UInt8 => vals.as_primitive::<UInt8Type>().value(idx).to_string(),
        DataType::UInt16 => vals.as_primitive::<UInt16Type>().value(idx).to_string(),
        DataType::UInt32 => vals.as_primitive::<UInt32Type>().value(idx).to_string(),
        DataType::UInt64 => vals.as_primitive::<UInt64Type>().value(idx).to_string(),
        other => {
            return Err(Error::InvalidData(format!(
                "unsupported dictionary value type {other:?} for {what} id column"
            )));
        }
    })
}

/// Per-column mapping of provisional codes `0` and `1` to their canonical [`Key`].
///
/// Using per-column key slots lets columns decode completely in parallel without
/// shared mutable state, while keeping standard `0`/`1` columns remap-free.
#[derive(Clone, Debug, Default)]
struct ColKeys {
    slots: [Option<Key>; 2],
}

impl ColKeys {
    #[inline]
    fn is_std_binary(&self) -> bool {
        matches!(self.slots[0], None | Some(Key::Num(0.0)))
            && matches!(self.slots[1], None | Some(Key::Num(1.0)))
    }

    #[inline]
    fn code_num(&mut self, v: f64) -> Result<u8> {
        if !v.is_finite() {
            return Err(Error::InvalidData(format!(
                "non-finite genotype value '{v}'; only binary SNP data is supported"
            )));
        }
        let v = if v == 0.0 { 0.0 } else { v };
        if v == 0.0 {
            match &self.slots[0] {
                Some(Key::Num(x)) if *x == 0.0 => return Ok(0),
                None => {
                    self.slots[0] = Some(Key::Num(0.0));
                    return Ok(0);
                }
                _ => {}
            }
        } else if v == 1.0 {
            match &self.slots[1] {
                Some(Key::Num(x)) if *x == 1.0 => return Ok(1),
                None => {
                    self.slots[1] = Some(Key::Num(1.0));
                    return Ok(1);
                }
                _ => {}
            }
        }
        self.code_key(Key::Num(v))
    }

    fn code_key(&mut self, k: Key) -> Result<u8> {
        if self.slots[0].as_ref() == Some(&k) {
            return Ok(0);
        }
        if self.slots[1].as_ref() == Some(&k) {
            return Ok(1);
        }
        if self.slots[0].is_none() {
            self.slots[0] = Some(k);
            return Ok(0);
        }
        if self.slots[1].is_none() {
            self.slots[1] = Some(k);
            return Ok(1);
        }
        Err(Error::InvalidData(format!(
            "more than two distinct genotype values (found {:?}, {:?} and {:?}); \
             only binary SNP data is supported",
            self.slots[0].as_ref().unwrap(),
            self.slots[1].as_ref().unwrap(),
            k
        )))
    }

    /// Integer genotype, compared exactly: values `f64` represents exactly
    /// take the float path, larger ones are kept as [`Key::Int`].
    #[inline]
    fn code_int(&mut self, v: i128) -> Result<u8> {
        if v.unsigned_abs() <= 1u128 << 53 {
            self.code_num(v as f64)
        } else {
            self.code_key(Key::Int(v))
        }
    }

    #[inline]
    fn code_str(&mut self, tok: &str) -> Result<u8> {
        let tok = tok.trim();
        if is_missing_token(tok) {
            return Ok(NA);
        }
        match Key::of(tok) {
            Key::Num(v) => self.code_num(v),
            other => self.code_key(other),
        }
    }
}

/// Merge per-column key tables into one global binary mapping (matching
/// [`super::Coder`]) and return, for each column, `Some([map0, map1])` if its
/// provisional codes need in-place remapping.
fn resolve_global_keys(col_keys: &[ColKeys]) -> Result<Vec<Option<[u8; 2]>>> {
    let mut global: Vec<Key> = Vec::with_capacity(2);
    for ck in col_keys {
        for k in ck.slots.iter().flatten() {
            if !global.contains(k) {
                if global.len() == 2 {
                    return Err(Error::InvalidData(format!(
                        "more than two distinct genotype values (found {:?}, {:?} and {:?}); \
                         only binary SNP data is supported",
                        global[0], global[1], k
                    )));
                }
                global.push(k.clone());
            }
        }
    }
    if global.len() == 2 && global[0].cmp(&global[1]) == std::cmp::Ordering::Greater {
        global.swap(0, 1);
    }
    let code_of = |k: &Key| -> u8 {
        match global.as_slice() {
            [Key::Num(v)] if *v == 1.0 => 1,
            [a] if a == k => 0,
            [a, _] if a == k => 0,
            _ => 1,
        }
    };
    let mut remaps = Vec::with_capacity(col_keys.len());
    for ck in col_keys {
        let m0 = ck.slots[0].as_ref().map(code_of);
        let m1 = ck.slots[1].as_ref().map(code_of);
        let needs = m0.is_some_and(|c| c != 0) || m1.is_some_and(|c| c != 1);
        remaps.push(needs.then_some([m0.unwrap_or(0), m1.unwrap_or(1)]));
    }
    Ok(remaps)
}

trait IntGenotype: Copy + PartialEq {
    const ZERO: Self;
    const ONE: Self;
    fn to_i128(self) -> i128;
}

macro_rules! impl_int_geno {
    ($($t:ty),*) => {$(
        impl IntGenotype for $t {
            const ZERO: Self = 0;
            const ONE: Self = 1;
            #[inline]
            fn to_i128(self) -> i128 { self as i128 }
        }
    )*};
}
impl_int_geno!(i8, i16, i32, i64, u8, u16, u32, u64);

fn decode_bool(arr: &BooleanArray, keys: &mut ColKeys, dst: &mut [u8]) -> Result<()> {
    if keys.is_std_binary() {
        let mut has0 = false;
        let mut has1 = false;
        if arr.null_count() == 0 {
            for (d, v) in dst.iter_mut().zip(arr.values().iter()) {
                *d = u8::from(v);
                has0 |= !v;
                has1 |= v;
            }
        } else {
            for (i, d) in dst.iter_mut().enumerate() {
                if arr.is_null(i) {
                    *d = NA;
                } else {
                    let v = arr.value(i);
                    *d = u8::from(v);
                    has0 |= !v;
                    has1 |= v;
                }
            }
        }
        if has0 {
            keys.slots[0] = Some(Key::Num(0.0));
        }
        if has1 {
            keys.slots[1] = Some(Key::Num(1.0));
        }
        return Ok(());
    }
    for (i, d) in dst.iter_mut().enumerate() {
        *d = if arr.is_null(i) {
            NA
        } else {
            keys.code_num(if arr.value(i) { 1.0 } else { 0.0 })?
        };
    }
    Ok(())
}

fn decode_u8(arr: &PrimitiveArray<UInt8Type>, keys: &mut ColKeys, dst: &mut [u8]) -> Result<()> {
    if keys.is_std_binary() && arr.null_count() == 0 {
        let vals = arr.values().as_ref();
        let mut any_bad = false;
        let mut has0 = false;
        let mut has1 = false;
        for &v in vals {
            any_bad |= v > 1;
            has0 |= v == 0;
            has1 |= v == 1;
        }
        if !any_bad {
            dst.copy_from_slice(vals);
            if has0 {
                keys.slots[0] = Some(Key::Num(0.0));
            }
            if has1 {
                keys.slots[1] = Some(Key::Num(1.0));
            }
            return Ok(());
        }
    }
    decode_int(arr, keys, dst)
}

fn decode_int<T>(arr: &PrimitiveArray<T>, keys: &mut ColKeys, dst: &mut [u8]) -> Result<()>
where
    T: ArrowPrimitiveType,
    T::Native: IntGenotype,
{
    let vals = arr.values();
    if keys.is_std_binary() {
        let mut has0 = false;
        let mut has1 = false;
        let mut slow_at = None;
        if arr.null_count() == 0 {
            for (i, (&v, d)) in vals.iter().zip(dst.iter_mut()).enumerate() {
                if v == T::Native::ZERO {
                    *d = 0;
                    has0 = true;
                } else if v == T::Native::ONE {
                    *d = 1;
                    has1 = true;
                } else {
                    slow_at = Some(i);
                    break;
                }
            }
        } else {
            for (i, d) in dst.iter_mut().enumerate() {
                if arr.is_null(i) {
                    *d = NA;
                } else {
                    let v = vals[i];
                    if v == T::Native::ZERO {
                        *d = 0;
                        has0 = true;
                    } else if v == T::Native::ONE {
                        *d = 1;
                        has1 = true;
                    } else {
                        slow_at = Some(i);
                        break;
                    }
                }
            }
        }
        if has0 {
            keys.slots[0] = Some(Key::Num(0.0));
        }
        if has1 {
            keys.slots[1] = Some(Key::Num(1.0));
        }
        if let Some(start) = slow_at {
            for i in start..vals.len() {
                dst[i] = if arr.is_null(i) {
                    NA
                } else {
                    keys.code_int(vals[i].to_i128())?
                };
            }
        }
        return Ok(());
    }
    for (i, d) in dst.iter_mut().enumerate() {
        *d = if arr.is_null(i) {
            NA
        } else {
            keys.code_int(vals[i].to_i128())?
        };
    }
    Ok(())
}

fn decode_float<T>(arr: &PrimitiveArray<T>, keys: &mut ColKeys, dst: &mut [u8]) -> Result<()>
where
    T: ArrowPrimitiveType,
    T::Native: Copy + Into<f64>,
{
    let vals = arr.values();
    if keys.is_std_binary() {
        let mut has0 = false;
        let mut has1 = false;
        let mut slow_at = None;
        if arr.null_count() == 0 {
            for (i, (&raw, d)) in vals.iter().zip(dst.iter_mut()).enumerate() {
                let v: f64 = raw.into();
                if v.is_nan() {
                    *d = NA;
                } else if v == 0.0 {
                    *d = 0;
                    has0 = true;
                } else if v == 1.0 {
                    *d = 1;
                    has1 = true;
                } else {
                    slow_at = Some(i);
                    break;
                }
            }
        } else {
            for (i, d) in dst.iter_mut().enumerate() {
                if arr.is_null(i) {
                    *d = NA;
                } else {
                    let v: f64 = vals[i].into();
                    if v.is_nan() {
                        *d = NA;
                    } else if v == 0.0 {
                        *d = 0;
                        has0 = true;
                    } else if v == 1.0 {
                        *d = 1;
                        has1 = true;
                    } else {
                        slow_at = Some(i);
                        break;
                    }
                }
            }
        }
        if has0 {
            keys.slots[0] = Some(Key::Num(0.0));
        }
        if has1 {
            keys.slots[1] = Some(Key::Num(1.0));
        }
        if let Some(start) = slow_at {
            for i in start..vals.len() {
                dst[i] = if arr.is_null(i) {
                    NA
                } else {
                    let v: f64 = vals[i].into();
                    if v.is_nan() { NA } else { keys.code_num(v)? }
                };
            }
        }
        return Ok(());
    }
    for (i, d) in dst.iter_mut().enumerate() {
        *d = if arr.is_null(i) {
            NA
        } else {
            let v: f64 = vals[i].into();
            if v.is_nan() { NA } else { keys.code_num(v)? }
        };
    }
    Ok(())
}

fn decode_dict_genotype(
    arr: &dyn Array,
    key_dt: &DataType,
    col_keys: &mut ColKeys,
    dst: &mut [u8],
    col_name: &str,
) -> Result<()> {
    fn run<K: ArrowDictionaryKeyType>(
        dict: &DictionaryArray<K>,
        col_keys: &mut ColKeys,
        dst: &mut [u8],
        col_name: &str,
    ) -> Result<()>
    where
        K::Native: TryInto<usize>,
    {
        let keys = dict.keys();
        let vals = dict.values().as_ref();
        // Lazily decode only dictionary entries referenced by non-null rows,
        // so unused dictionary entries cannot trigger false >2-value errors.
        let mut cache: Vec<Option<u8>> = vec![None; vals.len()];
        for (i, d) in dst.iter_mut().enumerate() {
            if dict.is_null(i) {
                *d = NA;
                continue;
            }
            let idx: usize = keys.value(i).try_into().map_err(|_| {
                Error::InvalidData(format!(
                    "invalid dictionary index in genotype column '{col_name}'"
                ))
            })?;
            if idx >= cache.len() {
                return Err(Error::InvalidData(format!(
                    "dictionary index {idx} out of range in genotype column '{col_name}'"
                )));
            }
            if let Some(c) = cache[idx] {
                *d = c;
            } else {
                let c = decode_scalar_genotype(vals, idx, col_keys, col_name)?;
                cache[idx] = Some(c);
                *d = c;
            }
        }
        Ok(())
    }

    macro_rules! dispatch {
        ($k:ty) => {
            run(arr.as_dictionary::<$k>(), col_keys, dst, col_name)
        };
    }

    match key_dt {
        DataType::Int8 => dispatch!(Int8Type),
        DataType::Int16 => dispatch!(Int16Type),
        DataType::Int32 => dispatch!(Int32Type),
        DataType::Int64 => dispatch!(Int64Type),
        DataType::UInt8 => dispatch!(UInt8Type),
        DataType::UInt16 => dispatch!(UInt16Type),
        DataType::UInt32 => dispatch!(UInt32Type),
        DataType::UInt64 => dispatch!(UInt64Type),
        other => Err(Error::InvalidData(format!(
            "unsupported dictionary key type {other:?} in genotype column '{col_name}'"
        ))),
    }
}

fn decode_scalar_genotype(
    vals: &dyn Array,
    idx: usize,
    keys: &mut ColKeys,
    col_name: &str,
) -> Result<u8> {
    if vals.is_null(idx) {
        return Ok(NA);
    }
    match vals.data_type() {
        DataType::Utf8 => keys.code_str(vals.as_string::<i32>().value(idx)),
        DataType::LargeUtf8 => keys.code_str(vals.as_string::<i64>().value(idx)),
        DataType::Utf8View => keys.code_str(vals.as_string_view().value(idx)),
        DataType::Boolean => keys.code_num(if vals.as_boolean().value(idx) {
            1.0
        } else {
            0.0
        }),
        DataType::Int8 => keys.code_int(vals.as_primitive::<Int8Type>().value(idx) as i128),
        DataType::Int16 => keys.code_int(vals.as_primitive::<Int16Type>().value(idx) as i128),
        DataType::Int32 => keys.code_int(vals.as_primitive::<Int32Type>().value(idx) as i128),
        DataType::Int64 => keys.code_int(vals.as_primitive::<Int64Type>().value(idx) as i128),
        DataType::UInt8 => keys.code_int(vals.as_primitive::<UInt8Type>().value(idx) as i128),
        DataType::UInt16 => keys.code_int(vals.as_primitive::<UInt16Type>().value(idx) as i128),
        DataType::UInt32 => keys.code_int(vals.as_primitive::<UInt32Type>().value(idx) as i128),
        DataType::UInt64 => keys.code_int(vals.as_primitive::<UInt64Type>().value(idx) as i128),
        DataType::Float32 => {
            let v = vals.as_primitive::<Float32Type>().value(idx) as f64;
            if v.is_nan() { Ok(NA) } else { keys.code_num(v) }
        }
        DataType::Float64 => {
            let v = vals.as_primitive::<Float64Type>().value(idx);
            if v.is_nan() { Ok(NA) } else { keys.code_num(v) }
        }
        DataType::Null => Ok(NA),
        other => Err(Error::InvalidData(format!(
            "unsupported dictionary value type {other:?} in genotype column '{col_name}'"
        ))),
    }
}

fn decode_genotype_array(
    arr: &dyn Array,
    keys: &mut ColKeys,
    dst: &mut [u8],
    col_name: &str,
) -> Result<()> {
    debug_assert_eq!(arr.len(), dst.len());
    match arr.data_type() {
        DataType::Boolean => decode_bool(arr.as_boolean(), keys, dst),
        DataType::UInt8 => decode_u8(arr.as_primitive::<UInt8Type>(), keys, dst),
        DataType::Int8 => decode_int(arr.as_primitive::<Int8Type>(), keys, dst),
        DataType::Int16 => decode_int(arr.as_primitive::<Int16Type>(), keys, dst),
        DataType::Int32 => decode_int(arr.as_primitive::<Int32Type>(), keys, dst),
        DataType::Int64 => decode_int(arr.as_primitive::<Int64Type>(), keys, dst),
        DataType::UInt16 => decode_int(arr.as_primitive::<UInt16Type>(), keys, dst),
        DataType::UInt32 => decode_int(arr.as_primitive::<UInt32Type>(), keys, dst),
        DataType::UInt64 => decode_int(arr.as_primitive::<UInt64Type>(), keys, dst),
        DataType::Float32 => decode_float(arr.as_primitive::<Float32Type>(), keys, dst),
        DataType::Float64 => decode_float(arr.as_primitive::<Float64Type>(), keys, dst),
        DataType::Utf8 => {
            let a = arr.as_string::<i32>();
            for (i, d) in dst.iter_mut().enumerate() {
                *d = if a.is_null(i) {
                    NA
                } else {
                    keys.code_str(a.value(i))?
                };
            }
            Ok(())
        }
        DataType::LargeUtf8 => {
            let a = arr.as_string::<i64>();
            for (i, d) in dst.iter_mut().enumerate() {
                *d = if a.is_null(i) {
                    NA
                } else {
                    keys.code_str(a.value(i))?
                };
            }
            Ok(())
        }
        DataType::Utf8View => {
            let a = arr.as_string_view();
            for (i, d) in dst.iter_mut().enumerate() {
                *d = if a.is_null(i) {
                    NA
                } else {
                    keys.code_str(a.value(i))?
                };
            }
            Ok(())
        }
        DataType::Dictionary(key_dt, _) => decode_dict_genotype(arr, key_dt, keys, dst, col_name),
        DataType::Null => {
            dst.fill(NA);
            Ok(())
        }
        other => Err(Error::InvalidData(format!(
            "unsupported Parquet column type {other:?} in genotype column '{col_name}'"
        ))),
    }
}

/// Wrapper allowing parallel workers to write to strictly disjoint column strips
/// of a shared `Vec<u8>` in transposed layout.
///
/// Safety invariant: every worker writes only to indices
/// `row * stride + (col_start..col_end)` where `row < n_rows`, and the
/// `[col_start..col_end)` intervals assigned to concurrent workers are pairwise
/// disjoint and contained in `0..stride`.
struct DisjointMatrixWriter {
    ptr: *mut u8,
    n_rows: usize,
    stride: usize,
}

// SAFETY: Concurrent callers write to disjoint column ranges within each row.
unsafe impl Sync for DisjointMatrixWriter {}

impl DisjointMatrixWriter {
    fn new(buf: &mut [u8], n_rows: usize, stride: usize) -> Self {
        assert_eq!(buf.len(), n_rows * stride, "matrix buffer size mismatch");
        Self {
            ptr: buf.as_mut_ptr(),
            n_rows,
            stride,
        }
    }

    /// Write `src` to row `row`, columns `col_start..col_start + src.len()`.
    ///
    /// # Safety
    /// The caller must hold exclusive logical ownership of column range
    /// `col_start..col_start + src.len()` across all concurrent writers.
    #[inline]
    unsafe fn write_strip(&self, row: usize, col_start: usize, src: &[u8]) {
        // checked in release builds too: one comparison pair per strip copy
        assert!(row < self.n_rows, "strip row out of range");
        assert!(
            col_start + src.len() <= self.stride,
            "strip columns out of range"
        );
        let offset = row * self.stride + col_start;
        // SAFETY: `offset + src.len() <= n_rows * stride == buf.len()` and the
        // caller guarantees disjoint column ownership.
        unsafe {
            std::ptr::copy_nonoverlapping(src.as_ptr(), self.ptr.add(offset), src.len());
        }
    }
}

/// Read a SNP matrix from a Parquet file directly into column-major storage.
pub(super) fn read_snp_matrix(path: &Path, opts: &SnpReadOptions) -> Result<SnpMatrix> {
    let shared = SharedFile::open(path)?;
    let meta = ArrowReaderMetadata::load(&shared.reader()?, ArrowReaderOptions::default())
        .map_err(pq_err)?;
    let schema = meta.schema();
    let n_total_cols = schema.fields().len();
    if n_total_cols == 0 {
        return Err(Error::InvalidData("SNP file is empty".into()));
    }
    if n_total_cols == 1 {
        return Err(Error::InvalidData("SNP file has no data columns".into()));
    }

    let raw_rows = meta.metadata().file_metadata().num_rows();
    if raw_rows < 0 {
        return Err(Error::InvalidData(
            "Parquet file has negative row count".into(),
        ));
    }
    let n_file_rows = usize::try_from(raw_rows)
        .map_err(|_| Error::InvalidData("Parquet row count exceeds addressable memory".into()))?;
    if n_file_rows == 0 {
        return Err(Error::InvalidData("SNP file has no rows".into()));
    }

    let id_col = match &opts.id_column {
        Some(sel) => resolve_column(sel, schema)?,
        None => pandas_index_column(meta.metadata(), schema).unwrap_or(0),
    };

    let data_file_cols: Vec<usize> = (0..n_total_cols).filter(|&c| c != id_col).collect();
    let head_names: Vec<String> = data_file_cols
        .iter()
        .map(|&c| schema.field(c).name().clone())
        .collect();
    let n_data_cols = data_file_cols.len();

    let (row_what, col_what) = if opts.transpose {
        ("locus", "individual")
    } else {
        ("individual", "locus")
    };
    check_unique(&head_names, col_what)?;

    // Read the ID column first (fail fast on duplicates/nulls before allocating the matrix).
    let mut row_names = Vec::with_capacity(n_file_rows);
    {
        let mask = ProjectionMask::roots(meta.parquet_schema(), [id_col]);
        let reader =
            ParquetRecordBatchReaderBuilder::new_with_metadata(shared.reader()?, meta.clone())
                .with_projection(mask)
                .with_batch_size(BATCH_ROWS.min(n_file_rows))
                .build()
                .map_err(pq_err)?;
        for batch in reader {
            let batch = batch.map_err(pq_err)?;
            let row_offset = row_names.len();
            extract_ids(
                batch.column(0).as_ref(),
                &mut row_names,
                row_offset,
                row_what,
            )?;
        }
    }
    if row_names.len() != n_file_rows {
        return Err(Error::InvalidData(format!(
            "Parquet metadata reported {n_file_rows} rows, but {} were read",
            row_names.len()
        )));
    }
    check_unique(&row_names, row_what)?;

    let total_cells = n_file_rows.checked_mul(n_data_cols).ok_or_else(|| {
        Error::InvalidData(format!(
            "SNP matrix dimensions ({n_file_rows} x {n_data_cols}) overflow addressable memory"
        ))
    })?;
    let mut data: Vec<u8> = Vec::new();
    data.try_reserve_exact(total_cells).map_err(|_| {
        Error::InvalidData(format!(
            "cannot allocate {total_cells} bytes for {n_file_rows} x {n_data_cols} SNP matrix (out of memory)"
        ))
    })?;
    data.resize(total_cells, NA);

    let n_threads = rayon::current_num_threads().max(1);
    let batch_size = BATCH_ROWS.min(n_file_rows).max(1);

    let col_keys: Vec<ColKeys> = if !opts.transpose {
        // Wide layout: each file column is one contiguous locus column in `data`.
        // Keep per-thread column count bounded (<= 128) so simultaneous Parquet
        // column readers / codec contexts stay modest across threads (e.g. on
        // 200k-column wide files).
        let chunk_cols = n_data_cols.div_ceil(n_threads * 4).clamp(64, 128);
        let chunk_keys: Result<Vec<Vec<ColKeys>>> = data
            .par_chunks_mut(chunk_cols * n_file_rows)
            .enumerate()
            .map(|(chunk_idx, chunk_buf)| {
                let c_start = chunk_idx * chunk_cols;
                let c_end = (c_start + chunk_cols).min(n_data_cols);
                let chunk_len = c_end - c_start;
                let file_cols = &data_file_cols[c_start..c_end];
                let mask = ProjectionMask::roots(meta.parquet_schema(), file_cols.iter().copied());
                let reader = ParquetRecordBatchReaderBuilder::new_with_metadata(
                    shared.reader()?,
                    meta.clone(),
                )
                .with_projection(mask)
                .with_batch_size(batch_size)
                .build()
                .map_err(pq_err)?;

                let mut local_keys = vec![ColKeys::default(); chunk_len];
                let mut row_offset = 0usize;
                for batch in reader {
                    let batch = batch.map_err(pq_err)?;
                    let n = batch.num_rows();
                    if row_offset + n > n_file_rows {
                        return Err(Error::InvalidData(
                            "Parquet reader yielded more rows than declared in metadata".into(),
                        ));
                    }
                    for k in 0..chunk_len {
                        let dst = &mut chunk_buf
                            [k * n_file_rows + row_offset..k * n_file_rows + row_offset + n];
                        decode_genotype_array(
                            batch.column(k).as_ref(),
                            &mut local_keys[k],
                            dst,
                            &head_names[c_start + k],
                        )?;
                    }
                    row_offset += n;
                }
                if row_offset != n_file_rows {
                    return Err(Error::InvalidData(format!(
                        "Parquet metadata reported {n_file_rows} rows, but {row_offset} were read"
                    )));
                }
                Ok(local_keys)
            })
            .collect();
        chunk_keys?.into_iter().flatten().collect()
    } else {
        // Transposed layout: file rows = loci, file columns = individuals.
        // Element (ind i, locus j) is at data[j * n_data_cols + i].
        // Partition columns into cache-line-aligned strips so parallel workers
        // write disjoint column ranges of every row.
        let chunk_cols = if n_data_cols <= 64 {
            n_data_cols
        } else {
            let raw = n_data_cols.div_ceil(n_threads * 2).clamp(64, 256);
            raw.div_ceil(64) * 64
        };
        let n_chunks = n_data_cols.div_ceil(chunk_cols);
        let writer = DisjointMatrixWriter::new(&mut data, n_file_rows, n_data_cols);

        let chunk_keys: Result<Vec<Vec<ColKeys>>> = (0..n_chunks)
            .into_par_iter()
            .map(|chunk_idx| {
                let c_start = chunk_idx * chunk_cols;
                let c_end = (c_start + chunk_cols).min(n_data_cols);
                let chunk_len = c_end - c_start;
                let file_cols = &data_file_cols[c_start..c_end];
                let mask = ProjectionMask::roots(meta.parquet_schema(), file_cols.iter().copied());
                let reader = ParquetRecordBatchReaderBuilder::new_with_metadata(
                    shared.reader()?,
                    meta.clone(),
                )
                .with_projection(mask)
                .with_batch_size(batch_size)
                .build()
                .map_err(pq_err)?;

                let mut local_keys = vec![ColKeys::default(); chunk_len];
                let mut col_buf = vec![0u8; chunk_len * batch_size];
                let mut row_strip = vec![0u8; chunk_len];
                let mut row_offset = 0usize;
                for batch in reader {
                    let batch = batch.map_err(pq_err)?;
                    let n = batch.num_rows();
                    if row_offset + n > n_file_rows {
                        return Err(Error::InvalidData(
                            "Parquet reader yielded more rows than declared in metadata".into(),
                        ));
                    }
                    if col_buf.len() < chunk_len * n {
                        col_buf.resize(chunk_len * n, 0);
                    }
                    for k in 0..chunk_len {
                        let dst = &mut col_buf[k * n..(k + 1) * n];
                        decode_genotype_array(
                            batch.column(k).as_ref(),
                            &mut local_keys[k],
                            dst,
                            &head_names[c_start + k],
                        )?;
                    }
                    // Scatter row-by-row in contiguous `chunk_len`-byte strips.
                    for r in 0..n {
                        for k in 0..chunk_len {
                            row_strip[k] = col_buf[k * n + r];
                        }
                        // SAFETY: `[c_start..c_start + chunk_len)` is uniquely
                        // owned by this rayon worker.
                        unsafe {
                            writer.write_strip(row_offset + r, c_start, &row_strip);
                        }
                    }
                    row_offset += n;
                }
                if row_offset != n_file_rows {
                    return Err(Error::InvalidData(format!(
                        "Parquet metadata reported {n_file_rows} rows, but {row_offset} were read"
                    )));
                }
                Ok(local_keys)
            })
            .collect();
        chunk_keys?.into_iter().flatten().collect()
    };

    let remaps = resolve_global_keys(&col_keys)?;
    if remaps.iter().any(Option::is_some) {
        if !opts.transpose {
            data.par_chunks_mut(n_file_rows)
                .zip(remaps.par_iter())
                .for_each(|(col, remap)| {
                    if let Some(map) = remap {
                        for c in col.iter_mut() {
                            if *c != NA {
                                *c = map[*c as usize];
                            }
                        }
                    }
                });
        } else {
            data.par_chunks_mut(n_data_cols).for_each(|row| {
                for (c, remap) in row.iter_mut().zip(&remaps) {
                    if let Some(map) = remap
                        && *c != NA
                    {
                        *c = map[*c as usize];
                    }
                }
            });
        }
    }

    if opts.transpose {
        SnpMatrix::new(head_names, row_names, data)
    } else {
        SnpMatrix::new(row_names, head_names, data)
    }
}

/// Read a phenotype vector from a Parquet file.
pub(super) fn read_phenotype(path: &Path, opts: &PhenotypeReadOptions) -> Result<Phenotype> {
    let shared = SharedFile::open(path)?;
    let meta = ArrowReaderMetadata::load(&shared.reader()?, ArrowReaderOptions::default())
        .map_err(pq_err)?;
    let schema = meta.schema();
    let ncol = schema.fields().len();
    if ncol < 2 {
        return Err(Error::InvalidData(
            "phenotype file needs at least two columns (id, value)".into(),
        ));
    }

    let id_col = match &opts.id_column {
        Some(sel) => resolve_column(sel, schema)?,
        None => pandas_index_column(meta.metadata(), schema).unwrap_or(0),
    };
    let val_col = match &opts.column {
        Some(sel) => resolve_column(sel, schema)?,
        None if ncol == 2 => 1 - id_col.min(1),
        None => {
            return Err(Error::InvalidData(
                "phenotype table has more than two columns; select one with `column`".into(),
            ));
        }
    };
    if val_col == id_col {
        return Err(Error::InvalidData(
            "phenotype and id columns must differ".into(),
        ));
    }

    let raw_rows = meta.metadata().file_metadata().num_rows();
    let n_rows = usize::try_from(raw_rows.max(0)).unwrap_or(0);
    let val_name = schema.field(val_col).name().clone();
    let val_dt = schema.field(val_col).data_type().clone();

    // ProjectionMask preserves file schema order, not the iterator order.
    let mask = ProjectionMask::roots(meta.parquet_schema(), [id_col, val_col]);
    let (batch_id_idx, batch_val_idx) = if id_col < val_col { (0, 1) } else { (1, 0) };
    let reader = ParquetRecordBatchReaderBuilder::new_with_metadata(shared.reader()?, meta.clone())
        .with_projection(mask)
        .with_batch_size(BATCH_ROWS.min(n_rows.max(1)))
        .build()
        .map_err(pq_err)?;

    let mut names = Vec::with_capacity(n_rows);
    let is_numeric_dt = is_numeric_phen_type(&val_dt);
    let mut num_vals: Vec<f64> = if is_numeric_dt {
        Vec::with_capacity(n_rows)
    } else {
        Vec::new()
    };
    let mut str_vals: Vec<Option<String>> = if !is_numeric_dt {
        Vec::with_capacity(n_rows)
    } else {
        Vec::new()
    };

    for batch in reader {
        let batch = batch.map_err(pq_err)?;
        let row_offset = names.len();
        extract_ids(
            batch.column(batch_id_idx).as_ref(),
            &mut names,
            row_offset,
            "phenotype",
        )?;
        let col = batch.column(batch_val_idx).as_ref();
        if is_numeric_dt {
            extract_numeric_phen(col, &mut num_vals, &val_name)?;
        } else {
            extract_string_phen(col, &mut str_vals, &val_name)?;
        }
    }

    if is_numeric_dt {
        Phenotype::from_numeric(names, num_vals)
    } else {
        Phenotype::from_strings(names, str_vals)
    }
}

fn is_numeric_phen_type(dt: &DataType) -> bool {
    match dt {
        DataType::Boolean
        | DataType::Int8
        | DataType::Int16
        | DataType::Int32
        | DataType::Int64
        | DataType::UInt8
        | DataType::UInt16
        | DataType::UInt32
        | DataType::UInt64
        | DataType::Float32
        | DataType::Float64 => true,
        DataType::Dictionary(_, val_dt) => is_numeric_phen_type(val_dt),
        _ => false,
    }
}

fn extract_numeric_phen(arr: &dyn Array, out: &mut Vec<f64>, col_name: &str) -> Result<()> {
    macro_rules! prim {
        ($ty:ty) => {{
            let a = arr.as_primitive::<$ty>();
            for i in 0..a.len() {
                out.push(if a.is_null(i) {
                    f64::NAN
                } else {
                    a.value(i) as f64
                });
            }
        }};
    }

    match arr.data_type() {
        DataType::Boolean => {
            let a = arr.as_boolean();
            for i in 0..a.len() {
                out.push(if a.is_null(i) {
                    f64::NAN
                } else if a.value(i) {
                    1.0
                } else {
                    0.0
                });
            }
        }
        DataType::Int8 => prim!(Int8Type),
        DataType::Int16 => prim!(Int16Type),
        DataType::Int32 => prim!(Int32Type),
        DataType::Int64 => prim!(Int64Type),
        DataType::UInt8 => prim!(UInt8Type),
        DataType::UInt16 => prim!(UInt16Type),
        DataType::UInt32 => prim!(UInt32Type),
        DataType::UInt64 => prim!(UInt64Type),
        DataType::Float32 => prim!(Float32Type),
        DataType::Float64 => prim!(Float64Type),
        DataType::Dictionary(key_dt, _) => extract_dict_numeric_phen(arr, key_dt, out, col_name)?,
        other => {
            return Err(Error::InvalidData(format!(
                "unsupported Parquet column type {other:?} for phenotype column '{col_name}'"
            )));
        }
    }
    Ok(())
}

fn extract_dict_numeric_phen(
    arr: &dyn Array,
    key_dt: &DataType,
    out: &mut Vec<f64>,
    col_name: &str,
) -> Result<()> {
    fn run<K: ArrowDictionaryKeyType>(
        dict: &DictionaryArray<K>,
        out: &mut Vec<f64>,
        col_name: &str,
    ) -> Result<()>
    where
        K::Native: TryInto<usize>,
    {
        let mut dict_vals = Vec::with_capacity(dict.values().len());
        extract_numeric_phen(dict.values().as_ref(), &mut dict_vals, col_name)?;
        let keys = dict.keys();
        for i in 0..dict.len() {
            if dict.is_null(i) {
                out.push(f64::NAN);
            } else {
                let idx: usize = keys.value(i).try_into().map_err(|_| {
                    Error::InvalidData(format!(
                        "invalid dictionary index in phenotype column '{col_name}'"
                    ))
                })?;
                out.push(*dict_vals.get(idx).ok_or_else(|| {
                    Error::InvalidData(format!(
                        "dictionary index {idx} out of range in phenotype column '{col_name}'"
                    ))
                })?);
            }
        }
        Ok(())
    }

    macro_rules! dispatch {
        ($k:ty) => {
            run(arr.as_dictionary::<$k>(), out, col_name)
        };
    }

    match key_dt {
        DataType::Int8 => dispatch!(Int8Type),
        DataType::Int16 => dispatch!(Int16Type),
        DataType::Int32 => dispatch!(Int32Type),
        DataType::Int64 => dispatch!(Int64Type),
        DataType::UInt8 => dispatch!(UInt8Type),
        DataType::UInt16 => dispatch!(UInt16Type),
        DataType::UInt32 => dispatch!(UInt32Type),
        DataType::UInt64 => dispatch!(UInt64Type),
        other => Err(Error::InvalidData(format!(
            "unsupported dictionary key type {other:?} for phenotype column '{col_name}'"
        ))),
    }
}

fn extract_string_phen(
    arr: &dyn Array,
    out: &mut Vec<Option<String>>,
    col_name: &str,
) -> Result<()> {
    match arr.data_type() {
        DataType::Utf8 => {
            let a = arr.as_string::<i32>();
            for i in 0..a.len() {
                out.push((!a.is_null(i)).then(|| a.value(i).to_string()));
            }
        }
        DataType::LargeUtf8 => {
            let a = arr.as_string::<i64>();
            for i in 0..a.len() {
                out.push((!a.is_null(i)).then(|| a.value(i).to_string()));
            }
        }
        DataType::Utf8View => {
            let a = arr.as_string_view();
            for i in 0..a.len() {
                out.push((!a.is_null(i)).then(|| a.value(i).to_string()));
            }
        }
        DataType::Null => {
            out.extend(std::iter::repeat_n(None, arr.len()));
        }
        DataType::Dictionary(key_dt, _) => extract_dict_string_phen(arr, key_dt, out, col_name)?,
        other => {
            return Err(Error::InvalidData(format!(
                "unsupported Parquet column type {other:?} for phenotype column '{col_name}'"
            )));
        }
    }
    Ok(())
}

fn extract_dict_string_phen(
    arr: &dyn Array,
    key_dt: &DataType,
    out: &mut Vec<Option<String>>,
    col_name: &str,
) -> Result<()> {
    fn run<K: ArrowDictionaryKeyType>(
        dict: &DictionaryArray<K>,
        out: &mut Vec<Option<String>>,
        col_name: &str,
    ) -> Result<()>
    where
        K::Native: TryInto<usize>,
    {
        let mut dict_vals = Vec::with_capacity(dict.values().len());
        extract_string_phen(dict.values().as_ref(), &mut dict_vals, col_name)?;
        let keys = dict.keys();
        for i in 0..dict.len() {
            if dict.is_null(i) {
                out.push(None);
            } else {
                let idx: usize = keys.value(i).try_into().map_err(|_| {
                    Error::InvalidData(format!(
                        "invalid dictionary index in phenotype column '{col_name}'"
                    ))
                })?;
                out.push(
                    dict_vals
                        .get(idx)
                        .ok_or_else(|| {
                            Error::InvalidData(format!(
                                "dictionary index {idx} out of range in phenotype column '{col_name}'"
                            ))
                        })?
                        .clone(),
                );
            }
        }
        Ok(())
    }

    macro_rules! dispatch {
        ($k:ty) => {
            run(arr.as_dictionary::<$k>(), out, col_name)
        };
    }

    match key_dt {
        DataType::Int8 => dispatch!(Int8Type),
        DataType::Int16 => dispatch!(Int16Type),
        DataType::Int32 => dispatch!(Int32Type),
        DataType::Int64 => dispatch!(Int64Type),
        DataType::UInt8 => dispatch!(UInt8Type),
        DataType::UInt16 => dispatch!(UInt16Type),
        DataType::UInt32 => dispatch!(UInt32Type),
        DataType::UInt64 => dispatch!(UInt64Type),
        other => Err(Error::InvalidData(format!(
            "unsupported dictionary key type {other:?} for phenotype column '{col_name}'"
        ))),
    }
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;
    use std::sync::Arc;

    use arrow_array::{
        ArrayRef, BooleanArray, DictionaryArray, Float32Array, Float64Array, Int8Array, Int16Array,
        Int32Array, Int64Array, LargeStringArray, NullArray, RecordBatch, StringArray, UInt8Array,
        UInt16Array, UInt32Array, UInt64Array,
    };
    use arrow_schema::{DataType, Field, Schema};
    use parquet::arrow::ArrowWriter;
    use parquet::basic::{Compression, GzipLevel, ZstdLevel};
    use parquet::file::metadata::KeyValue;
    use parquet::file::properties::WriterProperties;

    use super::*;
    use crate::io::{read_phenotype, read_snp_matrix};

    struct TempDir(PathBuf);

    impl TempDir {
        fn new(tag: &str) -> Self {
            use std::sync::atomic::{AtomicU64, Ordering};
            static CTR: AtomicU64 = AtomicU64::new(0);
            let n = CTR.fetch_add(1, Ordering::Relaxed);
            let dir =
                std::env::temp_dir().join(format!("treewas-pq-{}-{}-{n}", tag, std::process::id()));
            std::fs::create_dir_all(&dir).unwrap();
            Self(dir)
        }
    }

    impl Drop for TempDir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    fn write_parquet(path: &Path, batch: &RecordBatch, props: Option<WriterProperties>) {
        let f = File::create(path).unwrap();
        let mut w = ArrowWriter::try_new(f, batch.schema(), props).unwrap();
        w.write(batch).unwrap();
        w.close().unwrap();
    }

    #[test]
    fn wide_all_column_types_and_nulls() {
        let dir = TempDir::new("types");
        let path = dir.0.join("snps.parquet");

        let dict_vals = StringArray::from(vec!["0", "1", "NA", "UNUSED_THIRD"]);
        let dict_keys = Int32Array::from(vec![Some(0), Some(1), Some(2), None]);
        let dict_arr = DictionaryArray::new(dict_keys, Arc::new(dict_vals));

        let schema = Arc::new(Schema::new(vec![
            Field::new("id", DataType::Utf8, false),
            Field::new("b", DataType::Boolean, true),
            Field::new("u8", DataType::UInt8, true),
            Field::new("i8", DataType::Int8, true),
            Field::new("i16", DataType::Int16, true),
            Field::new("i32", DataType::Int32, true),
            Field::new("i64", DataType::Int64, true),
            Field::new("u16", DataType::UInt16, true),
            Field::new("u32", DataType::UInt32, true),
            Field::new("u64", DataType::UInt64, true),
            Field::new("f32", DataType::Float32, true),
            Field::new("f64", DataType::Float64, true),
            Field::new("str", DataType::Utf8, true),
            Field::new("lstr", DataType::LargeUtf8, true),
            Field::new(
                "dict",
                DataType::Dictionary(Box::new(DataType::Int32), Box::new(DataType::Utf8)),
                true,
            ),
            Field::new("all_null", DataType::Null, true),
        ]));

        let batch = RecordBatch::try_new(
            schema,
            vec![
                Arc::new(StringArray::from(vec!["s1", "s2", "s3", "s4"])) as ArrayRef,
                Arc::new(BooleanArray::from(vec![
                    Some(false),
                    Some(true),
                    None,
                    Some(false),
                ])),
                Arc::new(UInt8Array::from(vec![Some(0), Some(1), Some(0), None])),
                Arc::new(Int8Array::from(vec![Some(1), Some(0), None, Some(1)])),
                Arc::new(Int16Array::from(vec![Some(0), Some(1), Some(1), Some(0)])),
                Arc::new(Int32Array::from(vec![Some(1), None, Some(0), Some(1)])),
                Arc::new(Int64Array::from(vec![Some(0), Some(0), Some(1), None])),
                Arc::new(UInt16Array::from(vec![Some(1), Some(1), Some(0), Some(0)])),
                Arc::new(UInt32Array::from(vec![Some(0), Some(1), None, Some(1)])),
                Arc::new(UInt64Array::from(vec![None, Some(0), Some(1), Some(0)])),
                Arc::new(Float32Array::from(vec![
                    Some(0.0),
                    Some(1.0),
                    Some(f32::NAN),
                    None,
                ])),
                Arc::new(Float64Array::from(vec![
                    Some(-0.0),
                    Some(1.0),
                    None,
                    Some(f64::NAN),
                ])),
                Arc::new(StringArray::from(vec![
                    Some("TRUE"),
                    Some("false"),
                    Some("."),
                    None,
                ])),
                Arc::new(LargeStringArray::from(vec![
                    Some("T"),
                    Some("F"),
                    Some("-"),
                    Some("?"),
                ])),
                Arc::new(dict_arr),
                Arc::new(NullArray::new(4)),
            ],
        )
        .unwrap();
        write_parquet(&path, &batch, None);

        let m = read_snp_matrix(&path, &SnpReadOptions::default()).unwrap();
        assert_eq!(m.dims(), (4, 15));
        assert_eq!(m.row_names(), &["s1", "s2", "s3", "s4"]);
        assert_eq!(m.col(0), &[0, 1, NA, 0]); // bool
        assert_eq!(m.col(1), &[0, 1, 0, NA]); // u8
        assert_eq!(m.col(2), &[1, 0, NA, 1]); // i8
        assert_eq!(m.col(3), &[0, 1, 1, 0]); // i16
        assert_eq!(m.col(4), &[1, NA, 0, 1]); // i32
        assert_eq!(m.col(5), &[0, 0, 1, NA]); // i64
        assert_eq!(m.col(6), &[1, 1, 0, 0]); // u16
        assert_eq!(m.col(7), &[0, 1, NA, 1]); // u32
        assert_eq!(m.col(8), &[NA, 0, 1, 0]); // u64
        assert_eq!(m.col(9), &[0, 1, NA, NA]); // f32
        assert_eq!(m.col(10), &[0, 1, NA, NA]); // f64
        assert_eq!(m.col(11), &[1, 0, NA, NA]); // str
        assert_eq!(m.col(12), &[1, 0, NA, NA]); // lstr
        assert_eq!(m.col(13), &[0, 1, NA, NA]); // dict
        assert_eq!(m.col(14), &[NA, NA, NA, NA]); // all_null
    }

    #[test]
    fn transposed_layout_and_remap() {
        let dir = TempDir::new("transpose");
        let path = dir.0.join("snps.pq");

        // Loci in rows, individuals in columns; alleles "G"/"A" (G appears first,
        // so remapping must turn A -> 0 and G -> 1).
        let schema = Arc::new(Schema::new(vec![
            Field::new("locus", DataType::Utf8, false),
            Field::new("indA", DataType::Utf8, true),
            Field::new("indB", DataType::Utf8, true),
            Field::new("indC", DataType::Utf8, true),
        ]));
        let batch = RecordBatch::try_new(
            schema,
            vec![
                Arc::new(StringArray::from(vec!["L1", "L2"])) as ArrayRef,
                Arc::new(StringArray::from(vec![Some("G"), Some("A")])),
                Arc::new(StringArray::from(vec![Some("A"), None])),
                Arc::new(StringArray::from(vec![Some("G"), Some("G")])),
            ],
        )
        .unwrap();
        write_parquet(&path, &batch, None);

        let opts = SnpReadOptions {
            transpose: true,
            ..Default::default()
        };
        let m = read_snp_matrix(&path, &opts).unwrap();
        assert_eq!(m.row_names(), &["indA", "indB", "indC"]);
        assert_eq!(m.col_names(), &["L1", "L2"]);
        assert_eq!(m.col(0), &[1, 0, 1]);
        assert_eq!(m.col(1), &[0, NA, 1]);
    }

    /// Finding 10: 64-bit integer genotypes are compared exactly (no `f64`
    /// round trip): `2^53` and `2^53 + 1` are two distinct values.
    #[test]
    fn large_int64_and_uint64_genotypes_compare_exactly() {
        let dir = TempDir::new("bigint");
        let big = 1i64 << 53;
        let one_col = |name: &str, dt: DataType, col: ArrayRef| {
            let path = dir.0.join(format!("{name}.parquet"));
            let schema = Arc::new(Schema::new(vec![
                Field::new("id", DataType::Utf8, false),
                Field::new("g", dt, true),
            ]));
            let ids = Arc::new(StringArray::from(vec!["a", "b", "c"])) as ArrayRef;
            let batch = RecordBatch::try_new(schema, vec![ids, col]).unwrap();
            write_parquet(&path, &batch, None);
            read_snp_matrix(&path, &SnpReadOptions::default())
        };
        let m = one_col(
            "i",
            DataType::Int64,
            Arc::new(Int64Array::from(vec![big, big + 1, big])),
        )
        .unwrap();
        assert_eq!(m.col(0), &[0, 1, 0]);
        let m = one_col(
            "u",
            DataType::UInt64,
            Arc::new(UInt64Array::from(vec![
                u64::MAX,
                u64::MAX - 1,
                u64::MAX - 1,
            ])),
        )
        .unwrap();
        assert_eq!(m.col(0), &[1, 0, 0]);
        // three distinct values stay an error
        let e = one_col(
            "three",
            DataType::Int64,
            Arc::new(Int64Array::from(vec![big, big + 1, big + 2])),
        )
        .unwrap_err();
        assert!(e.to_string().contains("more than two"), "{e}");
    }

    #[test]
    fn two_numeric_values_and_errors() {
        let dir = TempDir::new("numvals");

        // {1, 2} across two different columns -> 1 maps to 0, 2 maps to 1
        let p_two = dir.0.join("two.parquet");
        let schema = Arc::new(Schema::new(vec![
            Field::new("id", DataType::Utf8, false),
            Field::new("c1", DataType::Int32, true),
            Field::new("c2", DataType::Int32, true),
        ]));
        let batch = RecordBatch::try_new(
            schema.clone(),
            vec![
                Arc::new(StringArray::from(vec!["a", "b"])) as ArrayRef,
                Arc::new(Int32Array::from(vec![Some(1), Some(1)])),
                Arc::new(Int32Array::from(vec![Some(2), None])),
            ],
        )
        .unwrap();
        write_parquet(&p_two, &batch, None);
        let m = read_snp_matrix(&p_two, &SnpReadOptions::default()).unwrap();
        assert_eq!(m.col(0), &[0, 0]);
        assert_eq!(m.col(1), &[1, NA]);

        // Single value 1 stays 1
        let p_one = dir.0.join("one.parquet");
        let batch_one = RecordBatch::try_new(
            schema.clone(),
            vec![
                Arc::new(StringArray::from(vec!["a", "b"])) as ArrayRef,
                Arc::new(Int32Array::from(vec![Some(1), Some(1)])),
                Arc::new(Int32Array::from(vec![None, Some(1)])),
            ],
        )
        .unwrap();
        write_parquet(&p_one, &batch_one, None);
        let m1 = read_snp_matrix(&p_one, &SnpReadOptions::default()).unwrap();
        assert_eq!(m1.col(0), &[1, 1]);
        assert_eq!(m1.col(1), &[NA, 1]);

        // Three distinct values across columns -> error
        let p_three = dir.0.join("three.parquet");
        let batch_three = RecordBatch::try_new(
            schema,
            vec![
                Arc::new(StringArray::from(vec!["a", "b"])) as ArrayRef,
                Arc::new(Int32Array::from(vec![Some(0), Some(1)])),
                Arc::new(Int32Array::from(vec![Some(2), Some(0)])),
            ],
        )
        .unwrap();
        write_parquet(&p_three, &batch_three, None);
        let err = read_snp_matrix(&p_three, &SnpReadOptions::default()).unwrap_err();
        assert!(err.to_string().contains("more than two"), "{err}");

        // Infinite float -> error
        let p_inf = dir.0.join("inf.parquet");
        let s_inf = Arc::new(Schema::new(vec![
            Field::new("id", DataType::Utf8, false),
            Field::new("c1", DataType::Float64, false),
        ]));
        let b_inf = RecordBatch::try_new(
            s_inf,
            vec![
                Arc::new(StringArray::from(vec!["a", "b"])) as ArrayRef,
                Arc::new(Float64Array::from(vec![0.0, f64::INFINITY])),
            ],
        )
        .unwrap();
        write_parquet(&p_inf, &b_inf, None);
        assert!(read_snp_matrix(&p_inf, &SnpReadOptions::default()).is_err());
    }

    #[test]
    fn pandas_index_metadata_and_id_column_override() {
        let dir = TempDir::new("pandas");
        let path = dir.0.join("pd.parquet");

        // Simulate pandas putting the index column LAST and recording it in metadata
        let schema = Arc::new(Schema::new(vec![
            Field::new("L1", DataType::UInt8, false),
            Field::new("L2", DataType::UInt8, false),
            Field::new("__index_level_0__", DataType::Utf8, false),
        ]));
        let batch = RecordBatch::try_new(
            schema,
            vec![
                Arc::new(UInt8Array::from(vec![0, 1, 1])) as ArrayRef,
                Arc::new(UInt8Array::from(vec![1, 0, 1])),
                Arc::new(StringArray::from(vec!["s1", "s2", "s3"])),
            ],
        )
        .unwrap();
        let props = WriterProperties::builder()
            .set_key_value_metadata(Some(vec![KeyValue::new(
                "pandas".into(),
                Some(r#"{"index_columns": ["__index_level_0__"]}"#.into()),
            )]))
            .build();
        write_parquet(&path, &batch, Some(props));

        let m = read_snp_matrix(&path, &SnpReadOptions::default()).unwrap();
        assert_eq!(m.row_names(), &["s1", "s2", "s3"]);
        assert_eq!(m.col_names(), &["L1", "L2"]);
        assert_eq!(m.col(0), &[0, 1, 1]);
        assert_eq!(m.col(1), &[1, 0, 1]);

        // RangeIndex metadata (non-string entry) falls back to column 0
        let path_range = dir.0.join("range.parquet");
        let schema_r = Arc::new(Schema::new(vec![
            Field::new("sample", DataType::Utf8, false),
            Field::new("L1", DataType::UInt8, false),
        ]));
        let batch_r = RecordBatch::try_new(
            schema_r,
            vec![
                Arc::new(StringArray::from(vec!["x", "y"])) as ArrayRef,
                Arc::new(UInt8Array::from(vec![1, 0])),
            ],
        )
        .unwrap();
        let props_r = WriterProperties::builder()
            .set_key_value_metadata(Some(vec![KeyValue::new(
                "pandas".into(),
                Some(
                    r#"{"index_columns": [{"kind": "range", "start": 0, "stop": 2, "step": 1}]}"#
                        .into(),
                ),
            )]))
            .build();
        write_parquet(&path_range, &batch_r, Some(props_r));
        let mr = read_snp_matrix(&path_range, &SnpReadOptions::default()).unwrap();
        assert_eq!(mr.row_names(), &["x", "y"]);
        assert_eq!(mr.col_names(), &["L1"]);
        assert_eq!(mr.col(0), &[1, 0]);

        // Explicit id_column by name and index
        let path_mid = dir.0.join("mid.parquet");
        let schema_m = Arc::new(Schema::new(vec![
            Field::new("L1", DataType::UInt8, false),
            Field::new("isolate", DataType::Int32, false),
            Field::new("L2", DataType::UInt8, false),
        ]));
        let batch_m = RecordBatch::try_new(
            schema_m,
            vec![
                Arc::new(UInt8Array::from(vec![0, 1])) as ArrayRef,
                Arc::new(Int32Array::from(vec![10, 20])),
                Arc::new(UInt8Array::from(vec![1, 0])),
            ],
        )
        .unwrap();
        write_parquet(&path_mid, &batch_m, None);
        let mm = read_snp_matrix(
            &path_mid,
            &SnpReadOptions {
                id_column: Some(ColumnSelector::Name("isolate".into())),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(mm.row_names(), &["10", "20"]);
        assert_eq!(mm.col_names(), &["L1", "L2"]);
        let mm2 = read_snp_matrix(
            &path_mid,
            &SnpReadOptions {
                id_column: Some(ColumnSelector::Index(1)),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(mm, mm2);
    }

    #[test]
    fn magic_bytes_detection_and_compressions() {
        let dir = TempDir::new("codecs");
        let schema = Arc::new(Schema::new(vec![
            Field::new("id", DataType::Utf8, false),
            Field::new("s1", DataType::UInt8, false),
        ]));
        let batch = RecordBatch::try_new(
            schema,
            vec![
                Arc::new(StringArray::from(vec!["a", "b"])) as ArrayRef,
                Arc::new(UInt8Array::from(vec![1, 0])),
            ],
        )
        .unwrap();

        for (name, codec) in [
            ("snappy.dat", Compression::SNAPPY),
            ("zstd.parquet", Compression::ZSTD(ZstdLevel::default())),
            ("gzip.pq", Compression::GZIP(GzipLevel::default())),
            ("lz4.parquet", Compression::LZ4_RAW),
        ] {
            let p = dir.0.join(name);
            let props = WriterProperties::builder().set_compression(codec).build();
            write_parquet(&p, &batch, Some(props));
            let m = read_snp_matrix(&p, &SnpReadOptions::default()).unwrap();
            assert_eq!(m.row_names(), &["a", "b"], "failed for {name}");
            assert_eq!(m.col(0), &[1, 0], "failed for {name}");
        }

        // Plain CSV starting with "PAR1" must still be parsed as CSV, not Parquet
        let csv_path = dir.0.join("par1.csv");
        std::fs::write(&csv_path, "PAR1,s1\na,1\nb,0\n").unwrap();
        let m = read_snp_matrix(&csv_path, &SnpReadOptions::default()).unwrap();
        assert_eq!(m.col(0), &[1, 0]);
    }

    #[test]
    fn phenotype_parquet_variants() {
        let dir = TempDir::new("phen");

        // Multi-column table with numeric, bool, string, dict columns + nulls
        let dict_vals = StringArray::from(vec!["res", "sus"]);
        let dict_keys = Int8Array::from(vec![Some(0), Some(1), None]);
        let dict_col = DictionaryArray::new(dict_keys, Arc::new(dict_vals));

        let schema = Arc::new(Schema::new(vec![
            Field::new("mic", DataType::Float64, true),
            Field::new("flag", DataType::Boolean, true),
            Field::new("cat", DataType::Utf8, true),
            Field::new(
                "dcat",
                DataType::Dictionary(Box::new(DataType::Int8), Box::new(DataType::Utf8)),
                true,
            ),
            Field::new("sample", DataType::Utf8, false),
        ]));
        let batch = RecordBatch::try_new(
            schema,
            vec![
                Arc::new(Float64Array::from(vec![Some(1.5), None, Some(f64::NAN)])) as ArrayRef,
                Arc::new(BooleanArray::from(vec![Some(true), Some(false), None])),
                Arc::new(StringArray::from(vec![Some("A"), Some("NA"), Some("B")])),
                Arc::new(dict_col),
                Arc::new(StringArray::from(vec!["s1", "s2", "s3"])),
            ],
        )
        .unwrap();
        let props = WriterProperties::builder()
            .set_key_value_metadata(Some(vec![KeyValue::new(
                "pandas".into(),
                Some(r#"{"index_columns": ["sample"]}"#.into()),
            )]))
            .build();
        let p = dir.0.join("phen.parquet");
        write_parquet(&p, &batch, Some(props));

        // More than 2 columns without selector -> error
        assert!(read_phenotype(&p, &PhenotypeReadOptions::default()).is_err());

        // Pandas index auto-detected as id_column; select `mic` by name
        let p_mic = read_phenotype(
            &p,
            &PhenotypeReadOptions {
                column: Some(ColumnSelector::Name("mic".into())),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(p_mic.names(), &["s1", "s2", "s3"]);
        assert!(p_mic.is_numeric());
        assert_eq!(p_mic.value(0), Some(1.5));
        assert!(p_mic.is_missing(1));
        assert!(p_mic.is_missing(2));

        // Select bool column by index
        let p_flag = read_phenotype(
            &p,
            &PhenotypeReadOptions {
                column: Some(ColumnSelector::Index(1)),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(p_flag.value(0), Some(1.0));
        assert_eq!(p_flag.value(1), Some(0.0));
        assert!(p_flag.is_missing(2));

        // String column with textual "NA"
        let p_cat = read_phenotype(
            &p,
            &PhenotypeReadOptions {
                column: Some(ColumnSelector::Name("cat".into())),
                id_column: Some(ColumnSelector::Name("sample".into())),
                ..Default::default()
            },
        )
        .unwrap();
        assert!(!p_cat.is_numeric());
        assert_eq!(p_cat.raw(0), Some("A"));
        assert!(p_cat.is_missing(1));
        assert_eq!(p_cat.raw(2), Some("B"));

        // Dictionary string column
        let p_dcat = read_phenotype(
            &p,
            &PhenotypeReadOptions {
                column: Some(ColumnSelector::Name("dcat".into())),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(p_dcat.raw(0), Some("res"));
        assert_eq!(p_dcat.raw(1), Some("sus"));
        assert!(p_dcat.is_missing(2));

        // 2-column phenotype with pandas index at position 1
        let p2 = dir.0.join("phen2.parquet");
        let s2 = Arc::new(Schema::new(vec![
            Field::new("val", DataType::Int32, true),
            Field::new("__index_level_0__", DataType::Utf8, false),
        ]));
        let b2 = RecordBatch::try_new(
            s2,
            vec![
                Arc::new(Int32Array::from(vec![Some(0), Some(1)])) as ArrayRef,
                Arc::new(StringArray::from(vec!["x", "y"])),
            ],
        )
        .unwrap();
        let props2 = WriterProperties::builder()
            .set_key_value_metadata(Some(vec![KeyValue::new(
                "pandas".into(),
                Some(r#"{"index_columns": ["__index_level_0__"]}"#.into()),
            )]))
            .build();
        write_parquet(&p2, &b2, Some(props2));
        let got2 = read_phenotype(&p2, &PhenotypeReadOptions::default()).unwrap();
        assert_eq!(got2.names(), &["x", "y"]);
        assert_eq!(got2.value(0), Some(0.0));
        assert_eq!(got2.value(1), Some(1.0));
    }

    #[test]
    fn small_binary_tsv_and_parquet_equivalence() {
        let dir = TempDir::new("equiv");
        let ds =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../validation/datasets/small_binary");
        let ref_snps = read_snp_matrix(ds.join("snps.tsv"), &SnpReadOptions::default()).unwrap();
        let ref_phen =
            read_phenotype(ds.join("phen.tsv"), &PhenotypeReadOptions::default()).unwrap();

        // Wide parquet
        let mut fields = vec![Field::new("id", DataType::Utf8, false)];
        let mut cols: Vec<ArrayRef> =
            vec![Arc::new(StringArray::from(ref_snps.row_names().to_vec()))];
        for (j, name) in ref_snps.col_names().iter().enumerate() {
            fields.push(Field::new(name, DataType::UInt8, false));
            cols.push(Arc::new(UInt8Array::from(ref_snps.col(j).to_vec())));
        }
        let wide_batch = RecordBatch::try_new(Arc::new(Schema::new(fields)), cols).unwrap();
        let wide_path = dir.0.join("snps_wide.parquet");
        write_parquet(&wide_path, &wide_batch, None);
        assert_eq!(
            read_snp_matrix(&wide_path, &SnpReadOptions::default()).unwrap(),
            ref_snps
        );

        // Transposed parquet
        let mut t_fields = vec![Field::new("locus", DataType::Utf8, false)];
        let mut t_cols: Vec<ArrayRef> =
            vec![Arc::new(StringArray::from(ref_snps.col_names().to_vec()))];
        for (i, name) in ref_snps.row_names().iter().enumerate() {
            t_fields.push(Field::new(name, DataType::UInt8, false));
            t_cols.push(Arc::new(UInt8Array::from(ref_snps.row(i))));
        }
        let tr_batch = RecordBatch::try_new(Arc::new(Schema::new(t_fields)), t_cols).unwrap();
        let tr_path = dir.0.join("snps_tr.parquet");
        write_parquet(&tr_path, &tr_batch, None);
        assert_eq!(
            read_snp_matrix(
                &tr_path,
                &SnpReadOptions {
                    transpose: true,
                    ..Default::default()
                }
            )
            .unwrap(),
            ref_snps
        );

        // Phenotype parquet
        let p_schema = Arc::new(Schema::new(vec![
            Field::new("id", DataType::Utf8, false),
            Field::new("phen", DataType::Float64, true),
        ]));
        let p_vals: Vec<Option<f64>> = (0..ref_phen.len()).map(|i| ref_phen.value(i)).collect();
        let p_batch = RecordBatch::try_new(
            p_schema,
            vec![
                Arc::new(StringArray::from(ref_phen.names().to_vec())) as ArrayRef,
                Arc::new(Float64Array::from(p_vals)),
            ],
        )
        .unwrap();
        let p_path = dir.0.join("phen.parquet");
        write_parquet(&p_path, &p_batch, None);
        assert_eq!(
            read_phenotype(&p_path, &PhenotypeReadOptions::default()).unwrap(),
            ref_phen
        );
    }

    #[test]
    fn duplicate_and_null_id_errors() {
        let dir = TempDir::new("errs");

        // Null ID
        let p_null = dir.0.join("null_id.parquet");
        let s = Arc::new(Schema::new(vec![
            Field::new("id", DataType::Utf8, true),
            Field::new("L1", DataType::UInt8, false),
        ]));
        let b = RecordBatch::try_new(
            s,
            vec![
                Arc::new(StringArray::from(vec![Some("a"), None])) as ArrayRef,
                Arc::new(UInt8Array::from(vec![0, 1])),
            ],
        )
        .unwrap();
        write_parquet(&p_null, &b, None);
        let e = read_snp_matrix(&p_null, &SnpReadOptions::default()).unwrap_err();
        assert!(e.to_string().contains("null"), "{e}");

        // Duplicate ID
        let p_dup = dir.0.join("dup_id.parquet");
        let s2 = Arc::new(Schema::new(vec![
            Field::new("id", DataType::Utf8, false),
            Field::new("L1", DataType::UInt8, false),
        ]));
        let b2 = RecordBatch::try_new(
            s2,
            vec![
                Arc::new(StringArray::from(vec!["a", "a"])) as ArrayRef,
                Arc::new(UInt8Array::from(vec![0, 1])),
            ],
        )
        .unwrap();
        write_parquet(&p_dup, &b2, None);
        let e2 = read_snp_matrix(&p_dup, &SnpReadOptions::default()).unwrap_err();
        assert!(e2.to_string().contains("duplicated"), "{e2}");

        // Missing file returns Error::Io
        let e3 =
            read_snp_matrix(dir.0.join("nope.parquet"), &SnpReadOptions::default()).unwrap_err();
        assert!(matches!(e3, Error::Io { .. }), "{e3:?}");
    }
}
