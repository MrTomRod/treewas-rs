//! Readers for SNP matrices, phenotypes and trees.
//!
//! Delimited parsing uses the [`csv`] crate; `.gz` inputs are decompressed
//! with [`flate2`].  When the `parquet` feature is enabled (the default),
//! Apache Parquet files (`.parquet`, `.pq`, or files with `PAR1` magic bytes)
//! are also supported for SNP matrices and phenotypes.  The cell/token
//! conventions (value mapping, missing tokens) are treeWAS-specific and
//! therefore implemented here.
//!
//! # SNP matrix files
//!
//! Layout: first row = locus names, first column = individual names
//! (rows are individuals, as in the R `snps` argument); the top-left cell is
//! ignored.  A header with one cell fewer than the data rows (as written by
//! R's `write.csv(row.names = TRUE)` variants) is accepted too.  For Parquet
//! files, a pandas index column recorded in file metadata is used as the id
//! column by default when [`SnpReadOptions::id_column`] is `None`.  Set
//! [`SnpReadOptions::transpose`] for files with loci in rows.
//!
//! Cell values: `0`/`1`, `TRUE`/`FALSE` (any case), `T`/`F` (always boolean, so a nucleotide `T` allele
//! is read as 1 — recode such files); missing:
//! `NA`, `NaN` (any case), empty, `.`, `-`, `?`.  Any other pair of exactly
//! two distinct tokens is mapped with the sorted-first token → 0 (R:
//! `as.numeric(as.factor(snps)) - 1`); more than two distinct non-missing
//! tokens is an error.  Numeric tokens are compared numerically
//! (`1` == `1.0`) and sort before text tokens.  A file containing only the
//! value `1` keeps it as `1` (R's factor trick would yield 0).

#[cfg(feature = "parquet")]
mod parquet;

use std::io::{Read, Seek, SeekFrom};
use std::path::Path;

use crate::data::{NA, Phenotype, SnpMatrix, is_missing_token};
use crate::error::{Error, Result};
use crate::newick;
use crate::tree::Tree;

/// Options for [`read_snp_matrix`] / [`parse_snp_matrix`].
#[derive(Clone, Debug, Default)]
pub struct SnpReadOptions {
    /// Field delimiter; `None` = detect (extension, then sniffing).
    pub delimiter: Option<u8>,
    /// The file has loci in rows and individuals in columns.
    pub transpose: bool,
    /// Column holding the row ids (individuals, or loci with `transpose`),
    /// by header/column name or 0-based index.  `None` = pandas index column
    /// (for Parquet files with pandas metadata), otherwise the first column.
    pub id_column: Option<ColumnSelector>,
}

/// Options for [`read_phenotype`] / [`parse_phenotype`].
#[derive(Clone, Debug, Default)]
pub struct PhenotypeReadOptions {
    /// Field delimiter; `None` = detect.
    pub delimiter: Option<u8>,
    /// Does the file have a header row?  `None` = auto-detect.
    pub header: Option<bool>,
    /// Column holding the phenotype: by header name or 0-based index.
    /// `None` = the second column (the file must then have exactly two).
    pub column: Option<ColumnSelector>,
    /// Column holding the individual ids (default: the first).
    pub id_column: Option<ColumnSelector>,
}

/// Select a table column by header name or by 0-based position.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ColumnSelector {
    /// Header name.
    Name(String),
    /// 0-based position.
    Index(usize),
}

/// Detect Parquet files by extension (`.parquet`, `.pq`) or by checking for
/// the `PAR1` header and footer magic bytes.
fn is_parquet_file(path: &Path) -> Result<bool> {
    if path
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("parquet") || e.eq_ignore_ascii_case("pq"))
    {
        return Ok(true);
    }
    let mut f = std::fs::File::open(path).map_err(|e| Error::io(path, e))?;
    let mut head = [0u8; 4];
    match f.read(&mut head) {
        Ok(4) if &head == b"PAR1" => {}
        Ok(_) => return Ok(false),
        Err(e) => return Err(Error::io(path, e)),
    }
    // Check footer magic too so a CSV/TSV starting with "PAR1" is not misdetected.
    let len = match f.metadata() {
        Ok(m) => m.len(),
        Err(_) => return Ok(false),
    };
    if len < 12 || f.seek(SeekFrom::End(-4)).is_err() {
        return Ok(false);
    }
    let mut tail = [0u8; 4];
    match f.read_exact(&mut tail) {
        Ok(()) => Ok(&tail == b"PAR1"),
        Err(_) => Ok(false),
    }
}

fn read_all(path: &Path) -> Result<String> {
    let mut file = std::fs::File::open(path).map_err(|e| Error::io(path, e))?;
    let is_gz = path
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("gz"));
    let mut s = String::new();
    if is_gz {
        flate2::read::MultiGzDecoder::new(file)
            .read_to_string(&mut s)
            .map_err(|e| Error::io(path, e))?;
    } else {
        file.read_to_string(&mut s)
            .map_err(|e| Error::io(path, e))?;
    }
    // a UTF-8 byte order mark (written by some editors/Excel) is not part of the data
    if s.starts_with('\u{feff}') {
        s.remove(0);
    }
    Ok(s)
}

/// Delimiter from the file name (ignoring a trailing `.gz`), if conclusive.
fn delimiter_from_extension(path: &Path) -> Option<u8> {
    let mut p = path.to_path_buf();
    if p.extension().is_some_and(|e| e.eq_ignore_ascii_case("gz")) {
        p.set_extension("");
    }
    match p.extension()?.to_str()?.to_ascii_lowercase().as_str() {
        "csv" => Some(b','),
        "tsv" | "tab" => Some(b'\t'),
        _ => None,
    }
}

/// Sniff the delimiter from the first non-empty line: tab if it has at least
/// as many tabs as commas (and one), comma otherwise.
fn sniff_delimiter(text: &str) -> u8 {
    let line = text.lines().find(|l| !l.trim().is_empty()).unwrap_or("");
    let tabs = line.matches('\t').count();
    let commas = line.matches(',').count();
    if tabs > 0 && tabs >= commas {
        b'\t'
    } else {
        b','
    }
}

fn records(text: &str, delim: u8) -> Result<Vec<Vec<String>>> {
    let mut rdr = csv::ReaderBuilder::new()
        .delimiter(delim)
        .has_headers(false)
        .flexible(true)
        .trim(csv::Trim::All)
        .from_reader(text.as_bytes());
    let mut out = Vec::new();
    for rec in rdr.records() {
        let rec = rec?;
        if rec.len() == 1 && rec.get(0).is_some_and(|s| s.is_empty()) {
            continue; // blank line
        }
        out.push(rec.iter().map(|s| s.to_string()).collect());
    }
    Ok(out)
}

/// Canonical form of a genotype token.
#[derive(Clone, Debug, PartialEq)]
enum Key {
    Num(f64),
    /// An integer beyond `f64`'s exact range (`|v| > 2^53`), kept exactly
    /// (64-bit integer Parquet columns).
    #[cfg(feature = "parquet")]
    Int(i128),
    Str(String),
}

impl Key {
    fn of(tok: &str) -> Key {
        let lower = tok.to_ascii_lowercase();
        match lower.as_str() {
            "true" | "t" => return Key::Num(1.0),
            "false" | "f" => return Key::Num(0.0),
            _ => {}
        }
        match tok.parse::<f64>() {
            Ok(v) if v.is_finite() => Key::Num(v),
            _ => Key::Str(tok.to_string()),
        }
    }

    fn cmp(&self, other: &Key) -> std::cmp::Ordering {
        use std::cmp::Ordering::*;
        match (self, other) {
            (Key::Num(a), Key::Num(b)) => a.total_cmp(b),
            #[cfg(feature = "parquet")]
            (Key::Int(a), Key::Int(b)) => a.cmp(b),
            #[cfg(feature = "parquet")]
            (Key::Num(a), Key::Int(b)) => cmp_f64_i128(*a, *b),
            #[cfg(feature = "parquet")]
            (Key::Int(a), Key::Num(b)) => cmp_f64_i128(*b, *a).reverse(),
            #[cfg(feature = "parquet")]
            (Key::Int(_), Key::Str(_)) => Less,
            #[cfg(feature = "parquet")]
            (Key::Str(_), Key::Int(_)) => Greater,
            (Key::Num(_), Key::Str(_)) => Less,
            (Key::Str(_), Key::Num(_)) => Greater,
            (Key::Str(a), Key::Str(b)) => a.cmp(b),
        }
    }
}

/// Exact comparison of an `f64` with an `i128` (no rounding of the integer).
/// Consistent with `f64::total_cmp` for non-finite values, so mixed
/// `Num`/`Int` comparisons form a total order.
#[cfg(feature = "parquet")]
fn cmp_f64_i128(a: f64, b: i128) -> std::cmp::Ordering {
    use std::cmp::Ordering::*;
    const TWO_127: f64 = 170141183460469231731687303715884105728.0; // 2^127
    if !a.is_finite() {
        return a.total_cmp(&(b as f64));
    }
    if a >= TWO_127 {
        return Greater;
    }
    if a < -TWO_127 {
        return Less;
    }
    let t = a.trunc();
    match (t as i128).cmp(&b) {
        Equal => a.partial_cmp(&t).unwrap_or(Equal),
        o => o,
    }
}

/// Collects the (at most two) distinct genotype tokens of a file.
struct Coder {
    keys: Vec<Key>,
    /// provisional codes of the tokens `"0"` and `"1"` once seen (fast path:
    /// real files consist almost only of these and `NA`)
    fast: [Option<u8>; 2],
}

impl Coder {
    fn new() -> Coder {
        Coder {
            keys: Vec::new(),
            fast: [None; 2],
        }
    }

    /// Provisional code: index of the token in order of first appearance,
    /// or [`NA`].
    fn code(&mut self, tok: &str) -> Result<u8> {
        let fast_slot = match tok.as_bytes() {
            b"0" => Some(0usize),
            b"1" => Some(1usize),
            _ => None,
        };
        if let Some(c) = fast_slot.and_then(|s| self.fast[s]) {
            return Ok(c);
        }
        if is_missing_token(tok) {
            return Ok(NA);
        }
        let k = Key::of(tok);
        if let Some(i) = self.keys.iter().position(|x| *x == k) {
            if let Some(s) = fast_slot {
                self.fast[s] = Some(i as u8);
            }
            return Ok(i as u8);
        }
        if self.keys.len() == 2 {
            return Err(Error::InvalidData(format!(
                "more than two distinct genotype values (found {:?}, {:?} and '{tok}'); \
                 only binary SNP data is supported",
                self.keys[0], self.keys[1]
            )));
        }
        self.keys.push(k);
        let c = (self.keys.len() - 1) as u8;
        if let Some(s) = fast_slot {
            self.fast[s] = Some(c);
        }
        Ok(c)
    }

    /// Final mapping provisional code → 0/1.
    fn mapping(&self) -> [u8; 2] {
        match self.keys.as_slice() {
            [] => [0, 1],
            [Key::Num(v)] if *v == 1.0 => [1, 0],
            [_] => [0, 1],
            [a, b] if a.cmp(b) == std::cmp::Ordering::Greater => [1, 0],
            [_, _] => [0, 1],
            _ => [0, 1],
        }
    }
}

/// Parse an in-memory SNP matrix (see the [module docs](self) for the
/// format).  `delimiter_hint` is used when `opts.delimiter` is `None`; if it
/// is `None` too the delimiter is sniffed.
pub fn parse_snp_matrix(
    text: &str,
    opts: &SnpReadOptions,
    delimiter_hint: Option<u8>,
) -> Result<SnpMatrix> {
    let delim = opts
        .delimiter
        .or(delimiter_hint)
        .unwrap_or_else(|| sniff_delimiter(text));
    // stream the records (no per-cell allocation: files can have 1e8 cells)
    let mut rdr = csv::ReaderBuilder::new()
        .delimiter(delim)
        .has_headers(false)
        .flexible(true)
        .trim(csv::Trim::All)
        .from_reader(text.as_bytes());
    let mut rec = csv::ByteRecord::new();
    let mut next = |rec: &mut csv::ByteRecord| -> Result<bool> {
        loop {
            if !rdr.read_byte_record(rec)? {
                return Ok(false);
            }
            if rec.len() == 1 && rec.get(0).is_some_and(|f| f.is_empty()) {
                continue; // blank line
            }
            return Ok(true);
        }
    };
    let utf8 = |b: &[u8]| -> Result<String> {
        std::str::from_utf8(b)
            .map(str::to_string)
            .map_err(|_| Error::InvalidData("SNP file is not valid UTF-8".into()))
    };
    if !next(&mut rec)? {
        return Err(Error::InvalidData("SNP file is empty".into()));
    }
    let header: Vec<String> = rec.iter().map(utf8).collect::<Result<_>>()?;
    let mut coder = Coder::new();
    let mut row_names: Vec<String> = Vec::new();
    let mut codes: Vec<u8> = Vec::new();
    let mut width = 0usize;
    let mut id_col = 0usize;
    let mut ln = 1usize;
    while next(&mut rec)? {
        ln += 1;
        if row_names.is_empty() {
            width = rec.len();
            if let Some(sel) = &opts.id_column {
                id_col = match sel {
                    ColumnSelector::Index(i) => {
                        if *i < width {
                            *i
                        } else {
                            return Err(Error::InvalidData(format!(
                                "column index {i} out of range"
                            )));
                        }
                    }
                    ColumnSelector::Name(n) => {
                        if header.len() != width {
                            return Err(Error::InvalidData(format!(
                                "header has {} fields but the first data row has {}",
                                header.len(),
                                width
                            )));
                        }
                        header
                            .iter()
                            .position(|c| c == n)
                            .ok_or_else(|| Error::InvalidData(format!("column '{n}' not found")))?
                    }
                };
            }
            codes.reserve(text.len() / 2 / width.max(1) * width.saturating_sub(1));
        } else if rec.len() != width {
            return Err(Error::InvalidData(format!(
                "data row {} has {} fields, expected {}",
                ln,
                rec.len(),
                width
            )));
        }
        row_names.push(utf8(&rec[id_col])?);
        for (col_idx, tok) in rec.iter().enumerate() {
            if col_idx == id_col {
                continue;
            }
            let tok = std::str::from_utf8(tok)
                .map_err(|_| Error::InvalidData("SNP file is not valid UTF-8".into()))?;
            codes.push(coder.code(tok)?);
        }
    }
    if row_names.is_empty() {
        return Err(Error::InvalidData(
            "SNP file has a header but no rows".into(),
        ));
    }
    // header names: drop the id column (or keep all when the header lacks the corner cell)
    let head_names: Vec<String> = if header.len() == width {
        header
            .into_iter()
            .enumerate()
            .filter_map(|(i, name)| (i != id_col).then_some(name))
            .collect()
    } else if header.len() + 1 == width && id_col == 0 {
        header
    } else {
        return Err(Error::InvalidData(format!(
            "header has {} fields but the first data row has {}",
            header.len(),
            width
        )));
    };
    if width == 1 {
        return Err(Error::InvalidData("SNP file has no data columns".into()));
    }
    let map = coder.mapping();
    for c in codes.iter_mut() {
        if *c != NA {
            *c = map[*c as usize];
        }
    }
    // codes is [file_row][file_col]; names: file rows = row_names, file cols = head_names
    if opts.transpose {
        // file rows are loci, file columns are individuals
        // column-major layout of the target equals the file's row-major layout
        SnpMatrix::new(head_names, row_names, codes)
    } else {
        SnpMatrix::from_row_major(row_names, head_names, &codes)
    }
}

/// Read a SNP matrix file (delimited text, optionally `.gz`, or Parquet); see
/// the [module docs](self).
pub fn read_snp_matrix(path: impl AsRef<Path>, opts: &SnpReadOptions) -> Result<SnpMatrix> {
    let path = path.as_ref();
    if is_parquet_file(path)? {
        #[cfg(feature = "parquet")]
        return parquet::read_snp_matrix(path, opts);
        #[cfg(not(feature = "parquet"))]
        return Err(Error::InvalidData(
            "Parquet input requires the `parquet` cargo feature (rebuild with `--features parquet`)"
                .into(),
        ));
    }
    let text = read_all(path)?;
    parse_snp_matrix(&text, opts, delimiter_from_extension(path))
}

/// Parse an in-memory phenotype table.
///
/// Two columns (`id`, `value`) with an optional header, or a multi-column
/// table with a header from which [`PhenotypeReadOptions::column`] selects
/// the phenotype.  Header auto-detection: a header is assumed if the first
/// row's first cell looks like an id-column name (`id`, `name`, `sample`,
/// `strain`, `isolate`, `individual`, `taxon`, `tip`, `label`), or if its value
/// cell is non-numeric while some later row's value cell is numeric.
pub fn parse_phenotype(
    text: &str,
    opts: &PhenotypeReadOptions,
    delimiter_hint: Option<u8>,
) -> Result<Phenotype> {
    let delim = opts
        .delimiter
        .or(delimiter_hint)
        .unwrap_or_else(|| sniff_delimiter(text));
    let recs = records(text, delim)?;
    if recs.is_empty() {
        return Err(Error::InvalidData("phenotype file is empty".into()));
    }
    let ncol = recs[0].len();
    if ncol < 2 {
        return Err(Error::InvalidData(
            "phenotype file needs at least two columns (id, value)".into(),
        ));
    }
    let val_col_default = ncol == 2;
    let has_header = match opts.header {
        Some(h) => h,
        None => detect_phenotype_header(&recs),
    };
    let (header, body): (Option<&Vec<String>>, &[Vec<String>]) = if has_header {
        (Some(&recs[0]), &recs[1..])
    } else {
        (None, &recs[..])
    };
    let resolve = |sel: &ColumnSelector| -> Result<usize> {
        match sel {
            ColumnSelector::Index(i) => {
                if *i < ncol {
                    Ok(*i)
                } else {
                    Err(Error::InvalidData(format!("column index {i} out of range")))
                }
            }
            ColumnSelector::Name(n) => header
                .and_then(|h| h.iter().position(|c| c == n))
                .ok_or_else(|| {
                    Error::InvalidData(format!(
                        "column '{n}' not found (does the file have a header?)"
                    ))
                }),
        }
    };
    let id_col = match &opts.id_column {
        Some(s) => resolve(s)?,
        None => 0,
    };
    let val_col = match &opts.column {
        Some(s) => resolve(s)?,
        None if val_col_default => 1 - id_col.min(1),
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
    let mut names = Vec::with_capacity(body.len());
    let mut raw = Vec::with_capacity(body.len());
    for (k, row) in body.iter().enumerate() {
        if row.len() != ncol {
            return Err(Error::InvalidData(format!(
                "phenotype row {} has {} fields, expected {}",
                k + 1 + usize::from(has_header),
                row.len(),
                ncol
            )));
        }
        names.push(row[id_col].clone());
        raw.push(Some(row[val_col].clone()));
    }
    Phenotype::from_strings(names, raw)
}

fn detect_phenotype_header(recs: &[Vec<String>]) -> bool {
    const ID_NAMES: [&str; 9] = [
        "id",
        "name",
        "sample",
        "strain",
        "isolate",
        "individual",
        "taxon",
        "tip",
        "label",
    ];
    let first = &recs[0];
    if ID_NAMES.contains(&first[0].to_ascii_lowercase().as_str()) {
        return true;
    }
    if recs.len() < 2 {
        return false;
    }
    // value cell of the first row is neither numeric nor missing while a
    // later row has a numeric value in the same position
    let v = first.get(1).map(String::as_str).unwrap_or("");
    let first_numeric = is_missing_token(v) || v.parse::<f64>().is_ok();
    !first_numeric
        && recs[1..]
            .iter()
            .any(|r| r.get(1).is_some_and(|c| c.parse::<f64>().is_ok()))
}

/// Read a phenotype file (delimited text, optionally `.gz`, or Parquet); see
/// [`parse_phenotype`].
pub fn read_phenotype(path: impl AsRef<Path>, opts: &PhenotypeReadOptions) -> Result<Phenotype> {
    let path = path.as_ref();
    if is_parquet_file(path)? {
        #[cfg(feature = "parquet")]
        return parquet::read_phenotype(path, opts);
        #[cfg(not(feature = "parquet"))]
        return Err(Error::InvalidData(
            "Parquet input requires the `parquet` cargo feature (rebuild with `--features parquet`)"
                .into(),
        ));
    }
    let text = read_all(path)?;
    parse_phenotype(&text, opts, delimiter_from_extension(path))
}

/// Read the first tree of a Newick file (`.gz` supported); see
/// [`crate::newick::parse`] for the accepted syntax.
pub fn read_tree(path: impl AsRef<Path>) -> Result<Tree> {
    let path = path.as_ref();
    let text = read_all(path)?;
    if text.trim_start().to_ascii_lowercase().starts_with("#nexus") {
        return Err(Error::Newick(
            "NEXUS files are not supported; provide a plain Newick file".into(),
        ));
    }
    let tree = newick::parse(&text)?;
    // R's read.tree would return several trees; we use the first
    if let Some(i) = text.find(';')
        && text[i + 1..].contains('(')
    {
        log::warn!(
            "{} contains more than one tree; only the first is used",
            path.display()
        );
    }
    Ok(tree)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn snps(text: &str) -> Result<SnpMatrix> {
        parse_snp_matrix(text, &SnpReadOptions::default(), None)
    }

    #[test]
    fn csv_and_tsv_with_missing() {
        let m = snps("id,s1,s2,s3\nA,0,1,NA\nB,1,.,0\nC,,-,1\n").unwrap();
        assert_eq!(m.dims(), (3, 3));
        assert_eq!(m.row_names(), &["A", "B", "C"]);
        assert_eq!(m.col(0), &[0, 1, NA]);
        assert_eq!(m.col(1), &[1, NA, NA]);
        assert_eq!(m.col(2), &[NA, 0, 1]);
        let t = snps("\ts1\ts2\nA\t0\t1\nB\t1\t0\n").unwrap();
        assert_eq!(t.col_names(), &["s1", "s2"]);
        assert_eq!(t.col(1), &[1, 0]);
    }

    #[test]
    fn boolean_tokens() {
        let m = snps("id,a,b\nx,TRUE,false\ny,False,T\nz,t,F\n").unwrap();
        assert_eq!(m.col(0), &[1, 0, 1]);
        assert_eq!(m.col(1), &[0, 1, 0]);
    }

    #[test]
    fn two_arbitrary_tokens_sorted_first_is_zero() {
        let m = snps("id,a,b\nx,G,A\ny,A,G\n").unwrap();
        assert_eq!(m.col(0), &[1, 0]);
        assert_eq!(m.col(1), &[0, 1]);
        let n = snps("id,a\nx,2\ny,1.5\nz,2.0\n").unwrap();
        assert_eq!(n.col(0), &[1, 0, 1]);
    }

    #[test]
    fn single_value_files() {
        assert_eq!(snps("id,a\nx,1\ny,1\n").unwrap().col(0), &[1, 1]);
        assert_eq!(snps("id,a\nx,0\ny,NA\n").unwrap().col(0), &[0, NA]);
    }

    #[test]
    fn too_many_values_is_error() {
        let e = snps("id,a\nx,0\ny,1\nz,2\n").unwrap_err();
        assert!(e.to_string().contains("more than two"));
    }

    #[test]
    fn ragged_and_empty_errors() {
        assert!(snps("").is_err());
        assert!(snps("id,a,b\nx,0\n").is_err());
        assert!(snps("id,a\n").is_err());
        assert!(snps("id,a\nx,0\nx,1\n").is_err()); // duplicate individual
        assert!(snps("id,a,a\nx,0,1\n").is_err()); // duplicate locus
    }

    #[test]
    fn header_without_corner_cell() {
        let m = snps("s1,s2\nA,0,1\nB,1,0\n").unwrap();
        assert_eq!(m.col_names(), &["s1", "s2"]);
        assert_eq!(m.row_names(), &["A", "B"]);
    }

    #[test]
    fn transposed() {
        let opts = SnpReadOptions {
            transpose: true,
            ..Default::default()
        };
        // loci in rows, individuals in columns
        let m = parse_snp_matrix("locus,A,B,C\ns1,0,1,1\ns2,1,0,NA\n", &opts, None).unwrap();
        assert_eq!(m.row_names(), &["A", "B", "C"]);
        assert_eq!(m.col_names(), &["s1", "s2"]);
        assert_eq!(m.col(0), &[0, 1, 1]);
        assert_eq!(m.col(1), &[1, 0, NA]);
    }

    #[test]
    fn quoted_fields_and_crlf() {
        let m = snps("\"id\",\"s 1\"\r\n\"A\",0\r\n\"B\",1\r\n").unwrap();
        assert_eq!(m.col_names(), &["s 1"]);
        assert_eq!(m.col(0), &[0, 1]);
    }

    fn pheno(text: &str, opts: &PhenotypeReadOptions) -> Result<Phenotype> {
        parse_phenotype(text, opts, None)
    }

    #[test]
    fn phenotype_with_and_without_header() {
        let d = PhenotypeReadOptions::default();
        let a = pheno("id,pheno\nA,1\nB,0\nC,NA\n", &d).unwrap();
        assert_eq!(a.names(), &["A", "B", "C"]);
        assert_eq!(a.value(0), Some(1.0));
        assert!(a.is_missing(2));
        let b = pheno("A\t1\nB\t0\n", &d).unwrap();
        assert_eq!(b.len(), 2);
        let c = pheno("A,res\nB,sus\nC,res\n", &d).unwrap();
        assert_eq!(c.len(), 3);
        assert_eq!(c.levels(), vec!["res", "sus"]);
        // header with text first row and numeric later rows
        let h = pheno("strainx,trait\nA,2.5\nB,3\n", &d).unwrap();
        assert_eq!(h.len(), 2);
    }

    #[test]
    fn phenotype_column_selection() {
        let txt = "id,mic,res\nA,1.5,1\nB,2.5,0\n";
        let mut o = PhenotypeReadOptions::default();
        assert!(pheno(txt, &o).is_err());
        o.column = Some(ColumnSelector::Name("res".into()));
        let p = pheno(txt, &o).unwrap();
        assert_eq!(p.value(1), Some(0.0));
        o.column = Some(ColumnSelector::Index(1));
        assert_eq!(pheno(txt, &o).unwrap().value(0), Some(1.5));
        o.column = Some(ColumnSelector::Name("nope".into()));
        assert!(pheno(txt, &o).is_err());
    }

    #[test]
    fn file_roundtrip_incl_gz() {
        use flate2::{Compression, write::GzEncoder};
        let dir = std::env::temp_dir().join(format!("treewas-io-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let plain = dir.join("s.csv");
        std::fs::write(&plain, "id,a\nx,0\ny,1\n").unwrap();
        let gz = dir.join("s.tsv.gz");
        let mut enc = GzEncoder::new(Vec::new(), Compression::default());
        enc.write_all(b"id\ta\nx\t1\ny\t0\n").unwrap();
        std::fs::write(&gz, enc.finish().unwrap()).unwrap();
        let o = SnpReadOptions::default();
        assert_eq!(read_snp_matrix(&plain, &o).unwrap().col(0), &[0, 1]);
        assert_eq!(read_snp_matrix(&gz, &o).unwrap().col(0), &[1, 0]);
        let tre = dir.join("t.nwk");
        std::fs::write(&tre, "((a:1,b:2):1,\n(c:1,d:1):1);\n").unwrap();
        assert_eq!(read_tree(&tre).unwrap().n_tips, 4);
        std::fs::write(&tre, "#NEXUS\nbegin trees;").unwrap();
        assert!(read_tree(&tre).is_err());
        assert!(read_snp_matrix(dir.join("missing.csv"), &o).is_err());
        std::fs::remove_dir_all(&dir).ok();
    }

    #[cfg(feature = "parquet")]
    #[test]
    fn key_order_is_exact_and_antisymmetric() {
        use std::cmp::Ordering::*;
        let p53 = 1i128 << 53;
        let a = Key::Num(p53 as f64); // 2^53
        let b = Key::Int(p53 + 1);
        assert_eq!(a.cmp(&b), Less);
        assert_eq!(b.cmp(&a), Greater);
        assert_eq!(Key::Num(p53 as f64).cmp(&Key::Int(p53)), Equal);
        assert_eq!(Key::Int(p53).cmp(&Key::Num(p53 as f64)), Equal);
        // fractional part, huge and non-finite floats
        let f = Key::Num(9007199254740992.5f64.next_up());
        assert_eq!(f.cmp(&Key::Int(p53)), Greater);
        assert_eq!(Key::Num(1e300).cmp(&Key::Int(i128::MAX)), Greater);
        assert_eq!(Key::Num(-1e300).cmp(&Key::Int(i128::MIN)), Less);
        assert_eq!(Key::Num(f64::INFINITY).cmp(&Key::Int(i128::MAX)), Greater);
        assert_eq!(Key::Int(5).cmp(&Key::Str("x".into())), Less);
        assert_eq!(Key::Str("x".into()).cmp(&Key::Int(5)), Greater);
        let keys = [
            Key::Num(-1e300),
            Key::Int(-p53 - 1),
            Key::Num(0.0),
            Key::Num(p53 as f64),
            Key::Int(p53 + 1),
            Key::Int(p53 + 2),
            Key::Num(1e30),
            Key::Num(1e300),
            Key::Str("a".into()),
        ];
        for (i, x) in keys.iter().enumerate() {
            for (j, y) in keys.iter().enumerate() {
                assert_eq!(x.cmp(y), i.cmp(&j), "{x:?} vs {y:?}");
                assert_eq!(x.cmp(y), y.cmp(x).reverse());
            }
        }
    }
}
