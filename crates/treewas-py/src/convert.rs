//! Conversions between numpy / Python objects and the `treewas` data types.

use ndarray::ArrayView2;
use numpy::{PyArray1, PyArray2, PyReadonlyArray2};
use pyo3::exceptions::{PyFileNotFoundError, PyOSError, PyValueError};
use pyo3::prelude::*;
use treewas::data::{NA, SnpMatrix};

pyo3::create_exception!(
    _treewas,
    TreeWasError,
    PyValueError,
    "Invalid input or failed computation in treewas (subclass of ``ValueError``)."
);

/// Map a library error to a Python exception (I/O errors become `OSError`).
pub fn err(e: treewas::Error) -> PyErr {
    match &e {
        treewas::Error::Io { source, .. } if source.kind() == std::io::ErrorKind::NotFound => {
            PyFileNotFoundError::new_err(e.to_string())
        }
        treewas::Error::Io { .. } => PyOSError::new_err(e.to_string()),
        _ => TreeWasError::new_err(e.to_string()),
    }
}

/// Shorthand for a [`TreeWasError`] with a message.
pub fn bad<T>(msg: impl Into<String>) -> PyResult<T> {
    Err(TreeWasError::new_err(msg.into()))
}

/// Element types accepted for genotype arrays.
pub trait Geno: numpy::Element + Copy {
    /// Genotype code (`0`, `1`, [`NA`]) or `None` if the value is not a
    /// valid genotype.
    fn code(self) -> Option<u8>;
    /// Value as `f64` (`NaN` for missing).
    fn to_f64(self) -> f64;
}

macro_rules! geno_int {
    ($($t:ty),*) => {$(
        impl Geno for $t {
            #[inline]
            fn code(self) -> Option<u8> {
                match self { 0 => Some(0), 1 => Some(1), _ => None }
            }
            #[inline]
            fn to_f64(self) -> f64 { self as f64 }
        }
    )*};
}
geno_int!(u8, i8, u16, i16, u32, i32, u64, i64);

impl Geno for bool {
    #[inline]
    fn code(self) -> Option<u8> {
        Some(self as u8)
    }
    #[inline]
    fn to_f64(self) -> f64 {
        self as u8 as f64
    }
}

macro_rules! geno_float {
    ($($t:ty),*) => {$(
        impl Geno for $t {
            #[inline]
            fn code(self) -> Option<u8> {
                if self.is_nan() { Some(NA) } else if self == 0.0 { Some(0) } else if self == 1.0 { Some(1) } else { None }
            }
            #[inline]
            fn to_f64(self) -> f64 { self as f64 }
        }
    )*};
}
geno_float!(f32, f64);

/// Calls `$body` with `$view: ArrayView2<$T>` for the first supported dtype.
macro_rules! with_view {
    ($obj:expr, $view:ident : $T:ident => $body:expr) => {{
        let obj: &Bound<'_, PyAny> = $obj;
        macro_rules! try_ty {
            ($ty:ty) => {
                if let Ok(arr) = obj.extract::<PyReadonlyArray2<'_, $ty>>() {
                    #[allow(non_camel_case_types)]
                    type $T = $ty;
                    let $view: ArrayView2<'_, $ty> = arr.as_array();
                    return $body;
                }
            };
        }
        try_ty!(bool);
        try_ty!(u8);
        try_ty!(f64);
        try_ty!(i64);
        try_ty!(i32);
        try_ty!(f32);
        try_ty!(i8);
        try_ty!(u16);
        try_ty!(i16);
        try_ty!(u32);
        try_ty!(u64);
        Err(PyValueError::new_err(
            "expected a 2-D numpy array of dtype bool, integer or float",
        ))
    }};
}

/// Genotype array (individuals x loci, any layout) to a column-major code
/// vector, validating the values.
pub fn geno_codes(obj: &Bound<'_, PyAny>) -> PyResult<(usize, usize, Vec<u8>)> {
    fn run<T: Geno>(v: ArrayView2<'_, T>) -> PyResult<(usize, usize, Vec<u8>)> {
        let (n, m) = v.dim();
        let mut out = vec![0u8; n * m];
        let mut bad_at: Option<(usize, usize)> = None;
        if v.is_standard_layout() {
            for (i, row) in v.rows().into_iter().enumerate() {
                for (j, &x) in row.iter().enumerate() {
                    match x.code() {
                        Some(c) => out[j * n + i] = c,
                        None => bad_at = bad_at.or(Some((i, j))),
                    }
                }
            }
        } else {
            for (j, col) in v.columns().into_iter().enumerate() {
                for (i, &x) in col.iter().enumerate() {
                    match x.code() {
                        Some(c) => out[j * n + i] = c,
                        None => bad_at = bad_at.or(Some((i, j))),
                    }
                }
            }
        }
        if let Some((i, j)) = bad_at {
            return bad(format!(
                "genotypes must be 0, 1 or missing (NaN); invalid value at row {i}, column {j}"
            ));
        }
        Ok((n, m, out))
    }
    with_view!(obj, view: T => run::<T>(view))
}

/// Any numeric 2-D array to a column-major `f64` vector (`NaN` = missing).
pub fn f64_colmajor(obj: &Bound<'_, PyAny>) -> PyResult<(usize, usize, Vec<f64>)> {
    fn run<T: Geno>(v: ArrayView2<'_, T>) -> PyResult<(usize, usize, Vec<f64>)> {
        let (n, m) = v.dim();
        let mut out = vec![0f64; n * m];
        for (j, col) in v.columns().into_iter().enumerate() {
            for (i, &x) in col.iter().enumerate() {
                out[j * n + i] = x.to_f64();
            }
        }
        Ok((n, m, out))
    }
    with_view!(obj, view: T => run::<T>(view))
}

/// Genotype array + names to a [`SnpMatrix`].  `col_names = None` numbers the
/// loci `"1".."m"`.
pub fn snp_matrix(
    obj: &Bound<'_, PyAny>,
    row_names: Vec<String>,
    col_names: Option<Vec<String>>,
) -> PyResult<SnpMatrix> {
    let (n, m, data) = geno_codes(obj)?;
    if row_names.len() != n {
        return bad(format!(
            "sample_names has {} entries but the genotype matrix has {n} rows",
            row_names.len()
        ));
    }
    let cols = match col_names {
        Some(c) => {
            if c.len() != m {
                return bad(format!(
                    "locus_names has {} entries but the genotype matrix has {m} columns",
                    c.len()
                ));
            }
            c
        }
        None => (1..=m).map(|j| j.to_string()).collect(),
    };
    SnpMatrix::new(row_names, cols, data).map_err(err)
}

/// Column-major data to an F-ordered 2-D numpy array.
pub fn fortran_array<'py, T: numpy::Element>(
    py: Python<'py>,
    n: usize,
    m: usize,
    data: Vec<T>,
) -> PyResult<Bound<'py, PyArray2<T>>> {
    use ndarray::ShapeBuilder;
    use numpy::IntoPyArray;
    let a = ndarray::Array2::from_shape_vec((n, m).f(), data)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(a.into_pyarray(py))
}

/// `Vec<f64>` to a 1-D numpy array.
pub fn arr1<'py, T: numpy::Element>(py: Python<'py>, v: Vec<T>) -> Bound<'py, PyArray1<T>> {
    PyArray1::from_vec(py, v)
}
