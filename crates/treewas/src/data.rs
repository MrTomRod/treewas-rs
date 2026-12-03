//! Core data containers: binary SNP matrix with missing values and a
//! phenotype vector.
//!
//! [`SnpMatrix`] stores genotypes **column-major** (one contiguous slice per
//! locus) because every treeWAS computation is per locus; this is also what
//! makes per-locus work cache friendly and trivially parallel
//! ([`SnpMatrix::par_map_cols`]).  The same type is convenient for ancestral
//! reconstructions (rows = tips followed by internal nodes).

use rayon::prelude::*;

use crate::error::{Error, Result};

/// Code for a missing genotype in [`SnpMatrix`] (`NA` in R).
pub const NA: u8 = 2;

/// Individuals × loci matrix of binary genotypes (`0`, `1`) with
/// [`NA`] = 2 for missing values.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SnpMatrix {
    n_rows: usize,
    n_cols: usize,
    /// Column-major: element `(i, j)` is at `j * n_rows + i`.
    data: Vec<u8>,
    row_names: Vec<String>,
    col_names: Vec<String>,
}

impl SnpMatrix {
    /// Build from column-major data (`data[j * n_rows + i]`).
    ///
    /// Validates sizes, that all values are `0`, `1` or [`NA`], and that
    /// names are unique.
    pub fn new(row_names: Vec<String>, col_names: Vec<String>, data: Vec<u8>) -> Result<SnpMatrix> {
        let (n_rows, n_cols) = (row_names.len(), col_names.len());
        if data.len() != n_rows * n_cols {
            return Err(Error::InvalidData(format!(
                "SNP data has {} cells but {} x {} were expected",
                data.len(),
                n_rows,
                n_cols
            )));
        }
        if let Some(&bad) = data.iter().find(|&&v| v > NA) {
            return Err(Error::InvalidData(format!(
                "genotype codes must be 0, 1 or NA(=2), found {bad}"
            )));
        }
        check_unique(&row_names, "individual")?;
        check_unique(&col_names, "locus")?;
        Ok(SnpMatrix {
            n_rows,
            n_cols,
            data,
            row_names,
            col_names,
        })
    }

    /// Build from row-major data (`data[i * n_cols + j]`), transposing into
    /// the internal column-major layout.
    pub fn from_row_major(
        row_names: Vec<String>,
        col_names: Vec<String>,
        data: &[u8],
    ) -> Result<SnpMatrix> {
        let (n_rows, n_cols) = (row_names.len(), col_names.len());
        if data.len() != n_rows * n_cols {
            return Err(Error::InvalidData(format!(
                "SNP data has {} cells but {} x {} were expected",
                data.len(),
                n_rows,
                n_cols
            )));
        }
        let mut cm = vec![0u8; data.len()];
        for i in 0..n_rows {
            for j in 0..n_cols {
                cm[j * n_rows + i] = data[i * n_cols + j];
            }
        }
        SnpMatrix::new(row_names, col_names, cm)
    }

    /// Number of individuals (rows).
    pub fn n_rows(&self) -> usize {
        self.n_rows
    }

    /// Number of loci (columns).
    pub fn n_cols(&self) -> usize {
        self.n_cols
    }

    /// `(n_rows, n_cols)`.
    pub fn dims(&self) -> (usize, usize) {
        (self.n_rows, self.n_cols)
    }

    /// Individual names (R `rownames`).
    pub fn row_names(&self) -> &[String] {
        &self.row_names
    }

    /// Locus names (R `colnames`).
    pub fn col_names(&self) -> &[String] {
        &self.col_names
    }

    /// Genotypes of locus `j` for all individuals (contiguous).
    pub fn col(&self, j: usize) -> &[u8] {
        &self.data[j * self.n_rows..(j + 1) * self.n_rows]
    }

    /// Mutable genotypes of locus `j`.  Callers must keep values in
    /// `{0, 1, NA}`.
    pub fn col_mut(&mut self, j: usize) -> &mut [u8] {
        &mut self.data[j * self.n_rows..(j + 1) * self.n_rows]
    }

    /// Raw column-major buffer.
    pub fn as_slice(&self) -> &[u8] {
        &self.data
    }

    /// Value at individual `i`, locus `j`.
    pub fn get(&self, i: usize, j: usize) -> u8 {
        self.data[j * self.n_rows + i]
    }

    /// Genotypes of individual `i` across all loci (copied).
    pub fn row(&self, i: usize) -> Vec<u8> {
        (0..self.n_cols).map(|j| self.get(i, j)).collect()
    }

    /// Iterator over the locus slices.
    pub fn cols(&self) -> impl Iterator<Item = &[u8]> {
        // chunks_exact panics on 0, so special-case the empty matrix
        let step = self.n_rows.max(1);
        self.data.chunks(step).take(self.n_cols)
    }

    /// Apply `f` to every locus in parallel (rayon), returning results in
    /// column order.
    pub fn par_map_cols<T, F>(&self, f: F) -> Vec<T>
    where
        T: Send,
        F: Fn(usize, &[u8]) -> T + Sync + Send,
    {
        let n = self.n_rows;
        (0..self.n_cols)
            .into_par_iter()
            .map(|j| f(j, &self.data[j * n..(j + 1) * n]))
            .collect()
    }

    /// `true` if any value is missing.
    pub fn has_na(&self) -> bool {
        self.data.contains(&NA)
    }

    /// `true` if locus `j` contains a missing value.
    pub fn col_has_na(&self, j: usize) -> bool {
        self.col(j).contains(&NA)
    }

    /// Index of the individual called `label`.
    pub fn row_index(&self, label: &str) -> Option<usize> {
        self.row_names.iter().position(|r| r == label)
    }

    /// New matrix with the given rows, in the given order.
    pub fn select_rows(&self, rows: &[usize]) -> Result<SnpMatrix> {
        if let Some(&r) = rows.iter().find(|&&r| r >= self.n_rows) {
            return Err(Error::InvalidArgument(format!(
                "row index {r} out of range"
            )));
        }
        let mut data = Vec::with_capacity(rows.len() * self.n_cols);
        for j in 0..self.n_cols {
            let c = self.col(j);
            data.extend(rows.iter().map(|&r| c[r]));
        }
        SnpMatrix::new(
            rows.iter().map(|&r| self.row_names[r].clone()).collect(),
            self.col_names.clone(),
            data,
        )
    }

    /// Reorder/subset rows by a label list (`snps[labels, ]` in R); fails if
    /// a label is missing.
    pub fn select_rows_by_label<S: AsRef<str>>(&self, labels: &[S]) -> Result<SnpMatrix> {
        let idx: std::collections::HashMap<&str, usize> = self
            .row_names
            .iter()
            .enumerate()
            .map(|(i, s)| (s.as_str(), i))
            .collect();
        let rows = labels
            .iter()
            .map(|l| {
                idx.get(l.as_ref()).copied().ok_or_else(|| {
                    Error::InvalidData(format!(
                        "individual '{}' not found in SNP matrix",
                        l.as_ref()
                    ))
                })
            })
            .collect::<Result<Vec<_>>>()?;
        self.select_rows(&rows)
    }

    /// New matrix without the given rows.
    pub fn drop_rows(&self, rows: &[usize]) -> Result<SnpMatrix> {
        let drop: std::collections::HashSet<usize> = rows.iter().copied().collect();
        let keep: Vec<usize> = (0..self.n_rows).filter(|r| !drop.contains(r)).collect();
        self.select_rows(&keep)
    }

    /// New matrix with the given loci, in the given order.
    pub fn select_cols(&self, cols: &[usize]) -> Result<SnpMatrix> {
        if let Some(&c) = cols.iter().find(|&&c| c >= self.n_cols) {
            return Err(Error::InvalidArgument(format!(
                "column index {c} out of range"
            )));
        }
        let mut data = Vec::with_capacity(cols.len() * self.n_rows);
        for &j in cols {
            data.extend_from_slice(self.col(j));
        }
        SnpMatrix::new(
            self.row_names.clone(),
            cols.iter().map(|&c| self.col_names[c].clone()).collect(),
            data,
        )
    }

    /// New matrix without the given loci.
    pub fn drop_cols(&self, cols: &[usize]) -> Result<SnpMatrix> {
        let drop: std::collections::HashSet<usize> = cols.iter().copied().collect();
        let keep: Vec<usize> = (0..self.n_cols).filter(|c| !drop.contains(c)).collect();
        self.select_cols(&keep)
    }

    /// Indices of individuals whose genotype is missing at **every** locus
    /// (the rows treeWAS drops before analysis).  An empty matrix has none.
    pub fn all_na_rows(&self) -> Vec<usize> {
        if self.n_cols == 0 {
            return Vec::new();
        }
        (0..self.n_rows)
            .filter(|&i| (0..self.n_cols).all(|j| self.get(i, j) == NA))
            .collect()
    }
}

fn check_unique(names: &[String], what: &str) -> Result<()> {
    let mut seen = std::collections::HashSet::with_capacity(names.len());
    for n in names {
        if !seen.insert(n.as_str()) {
            return Err(Error::InvalidData(format!("duplicated {what} name '{n}'")));
        }
    }
    Ok(())
}

/// Named phenotype vector that may be numeric or textual, with missing
/// values.
///
/// The raw strings are kept (R's logic branches on "is numeric" and on the
/// number of distinct levels); `value(i)` gives the parsed number where
/// available.  Type inference (discrete / continuous / categorical) is the
/// pipeline's job.
#[derive(Clone, Debug, PartialEq)]
pub struct Phenotype {
    names: Vec<String>,
    raw: Vec<Option<String>>,
    values: Vec<Option<f64>>,
    /// Fixed at construction (as in R, where the column type is decided when
    /// the file is read): subsetting a character vector never turns it
    /// numeric.
    numeric: bool,
}

/// Tokens treated as missing in phenotype and SNP files (case-insensitive
/// for `NA` / `NaN`).
pub fn is_missing_token(t: &str) -> bool {
    let t = t.trim();
    t.is_empty()
        || t == "."
        || t == "-"
        || t == "?"
        || t.eq_ignore_ascii_case("na")
        || t.eq_ignore_ascii_case("nan")
}

/// Canonical text of a number (used as the level label of numeric
/// phenotypes): shortest round-trip decimal, `-0` as `0`, R's `Inf`/`-Inf`.
fn canonical_number(v: f64) -> String {
    if v.is_infinite() {
        return if v > 0.0 { "Inf" } else { "-Inf" }.to_string();
    }
    let v = v + 0.0; // -0.0 -> 0.0
    if v == 0.0 || (1e-5..1e15).contains(&v.abs()) {
        format!("{v}")
    } else {
        format!("{v:e}")
    }
}

impl Phenotype {
    /// Build from names and raw textual values (`None` = missing).
    /// Textual missing tokens (see [`is_missing_token`]) are turned into
    /// `None`; names must be unique.
    pub fn from_strings(names: Vec<String>, raw: Vec<Option<String>>) -> Result<Phenotype> {
        if names.len() != raw.len() {
            return Err(Error::InvalidData(
                "phenotype names and values differ in length".into(),
            ));
        }
        check_unique(&names, "phenotype")?;
        let raw: Vec<Option<String>> = raw
            .into_iter()
            .map(|r| {
                r.map(|s| s.trim().to_string())
                    .filter(|s| !is_missing_token(s))
            })
            .collect();
        let values = raw
            .iter()
            .map(|r| {
                // `Inf`/`-Inf` are numbers (as in R's `as.numeric`); `NaN` is a missing token
                r.as_ref()
                    .and_then(|s| s.parse::<f64>().ok())
                    .filter(|v| !v.is_nan())
                    .map(|v| v + 0.0) // -0.0 -> 0.0
            })
            .collect();
        let mut p = Phenotype {
            names,
            raw,
            values,
            numeric: false,
        };
        p.numeric = p.compute_is_numeric();
        // In a numeric column every spelling of a number is the same level
        // (R reads `1`, `1.0` and `1e0` as the number 1 and `-0` as 0), so the
        // text kept for level lookup is the canonical spelling of the value.
        if p.is_numeric() {
            for (r, v) in p.raw.iter_mut().zip(&p.values) {
                if let (Some(r), Some(v)) = (r.as_mut(), v) {
                    *r = canonical_number(*v);
                }
            }
        }
        Ok(p)
    }

    /// Build from numeric values (`NaN` = missing).
    pub fn from_numeric(names: Vec<String>, values: Vec<f64>) -> Result<Phenotype> {
        let raw = values
            .iter()
            .map(|v| {
                if v.is_nan() {
                    None
                } else {
                    Some(canonical_number(*v))
                }
            })
            .collect();
        let mut p = Phenotype::from_strings(names, raw)?;
        p.values = values
            .iter()
            .map(|&v| if v.is_nan() { None } else { Some(v + 0.0) }) // -0.0 -> 0.0
            .collect();
        Ok(p)
    }

    /// Number of individuals.
    pub fn len(&self) -> usize {
        self.names.len()
    }

    /// `true` if empty.
    pub fn is_empty(&self) -> bool {
        self.names.is_empty()
    }

    /// Individual names.
    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// Raw string of individual `i` (`None` if missing).
    pub fn raw(&self, i: usize) -> Option<&str> {
        self.raw[i].as_deref()
    }

    /// Parsed numeric value of individual `i` (`None` if missing or not a
    /// number).
    pub fn value(&self, i: usize) -> Option<f64> {
        self.values[i]
    }

    /// `true` if individual `i` has no value.
    pub fn is_missing(&self, i: usize) -> bool {
        self.raw[i].is_none()
    }

    /// Indices of missing individuals.
    pub fn missing_indices(&self) -> Vec<usize> {
        (0..self.len()).filter(|&i| self.is_missing(i)).collect()
    }

    /// `true` if at least one value is present and **all** present values
    /// parse as numbers (R: `is.numeric` after reading a column).
    ///
    /// Decided at construction and kept by [`select`](Self::select): as in R,
    /// dropping the non-numeric individuals of a character column does not
    /// make it numeric (its levels keep their original spelling).  A
    /// numeric phenotype without any remaining value is not numeric.
    pub fn is_numeric(&self) -> bool {
        self.numeric && self.raw.iter().any(Option::is_some)
    }

    fn compute_is_numeric(&self) -> bool {
        let mut any = false;
        for (r, v) in self.raw.iter().zip(&self.values) {
            if r.is_some() {
                any = true;
                if v.is_none() {
                    return false;
                }
            }
        }
        any
    }

    /// Distinct non-missing raw values, sorted numerically when the
    /// phenotype is numeric and lexicographically (byte order; R uses locale
    /// collation) otherwise — the analogue of `levels(as.factor(x))`.
    pub fn levels(&self) -> Vec<String> {
        let mut set: Vec<&String> = self.raw.iter().flatten().collect();
        if self.is_numeric() {
            set.sort_by(|a, b| {
                let (x, y) = (
                    a.parse::<f64>().unwrap_or(0.0),
                    b.parse::<f64>().unwrap_or(0.0),
                );
                x.total_cmp(&y).then_with(|| a.cmp(b))
            });
            // distinct by numeric value
            set.dedup_by(|a, b| a.parse::<f64>().ok() == b.parse::<f64>().ok());
        } else {
            set.sort();
            set.dedup();
        }
        set.into_iter().cloned().collect()
    }

    /// Subset/reorder by indices.
    pub fn select(&self, idx: &[usize]) -> Result<Phenotype> {
        if let Some(&i) = idx.iter().find(|&&i| i >= self.len()) {
            return Err(Error::InvalidArgument(format!("index {i} out of range")));
        }
        Ok(Phenotype {
            names: idx.iter().map(|&i| self.names[i].clone()).collect(),
            raw: idx.iter().map(|&i| self.raw[i].clone()).collect(),
            values: idx.iter().map(|&i| self.values[i]).collect(),
            numeric: self.numeric,
        })
    }

    /// Subset/reorder by name; fails on unknown names.
    pub fn select_by_label<S: AsRef<str>>(&self, labels: &[S]) -> Result<Phenotype> {
        let idx: std::collections::HashMap<&str, usize> = self
            .names
            .iter()
            .enumerate()
            .map(|(i, s)| (s.as_str(), i))
            .collect();
        let rows = labels
            .iter()
            .map(|l| {
                idx.get(l.as_ref()).copied().ok_or_else(|| {
                    Error::InvalidData(format!(
                        "individual '{}' not found in phenotype",
                        l.as_ref()
                    ))
                })
            })
            .collect::<Result<Vec<_>>>()?;
        self.select(&rows)
    }

    /// Drop individuals with missing phenotype; returns the reduced
    /// phenotype and the names that were removed.
    pub fn drop_missing(&self) -> (Phenotype, Vec<String>) {
        let keep: Vec<usize> = (0..self.len()).filter(|&i| !self.is_missing(i)).collect();
        let dropped = self
            .missing_indices()
            .into_iter()
            .map(|i| self.names[i].clone())
            .collect();
        // keep is always valid
        let p = self.select(&keep).unwrap_or_else(|_| self.clone());
        (p, dropped)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn s(v: &[&str]) -> Vec<String> {
        v.iter().map(|x| x.to_string()).collect()
    }

    fn mat() -> SnpMatrix {
        // rows a,b,c ; cols x,y
        SnpMatrix::from_row_major(s(&["a", "b", "c"]), s(&["x", "y"]), &[0, 1, 1, 2, 0, 0]).unwrap()
    }

    #[test]
    fn layout_and_access() {
        let m = mat();
        assert_eq!(m.dims(), (3, 2));
        assert_eq!(m.col(0), &[0, 1, 0]);
        assert_eq!(m.col(1), &[1, 2, 0]);
        assert_eq!(m.get(1, 1), NA);
        assert_eq!(m.row(0), vec![0, 1]);
        assert!(m.has_na());
        assert!(m.col_has_na(1));
        assert!(!m.col_has_na(0));
        assert_eq!(m.cols().count(), 2);
    }

    #[test]
    fn select_and_drop() {
        let m = mat();
        let r = m.select_rows_by_label(&["c", "a"]).unwrap();
        assert_eq!(r.row_names(), &["c", "a"]);
        assert_eq!(r.col(0), &[0, 0]);
        assert!(m.select_rows_by_label(&["zz"]).is_err());
        let d = m.drop_rows(&[1]).unwrap();
        assert_eq!(d.row_names(), &["a", "c"]);
        let c = m.drop_cols(&[0]).unwrap();
        assert_eq!(c.col_names(), &["y"]);
        assert_eq!(c.col(0), &[1, 2, 0]);
    }

    #[test]
    fn validation() {
        assert!(SnpMatrix::new(s(&["a"]), s(&["x", "y"]), vec![0]).is_err());
        assert!(SnpMatrix::new(s(&["a"]), s(&["x"]), vec![3]).is_err());
        assert!(SnpMatrix::new(s(&["a", "a"]), s(&["x"]), vec![0, 1]).is_err());
        assert!(SnpMatrix::new(s(&[]), s(&[]), vec![]).is_ok());
    }

    #[test]
    fn all_na_rows() {
        let m = SnpMatrix::from_row_major(s(&["a", "b"]), s(&["x", "y"]), &[2, 2, 0, 2]).unwrap();
        assert_eq!(m.all_na_rows(), vec![0]);
    }

    #[test]
    fn parallel_map() {
        let m = mat();
        let sums = m.par_map_cols(|_, c| c.iter().filter(|&&v| v == 1).count());
        assert_eq!(sums, vec![1, 1]);
    }

    #[test]
    fn phenotype_basics() {
        let p = Phenotype::from_strings(
            s(&["a", "b", "c", "d"]),
            vec![Some("1".into()), Some("NA".into()), Some("0".into()), None],
        )
        .unwrap();
        assert!(p.is_numeric());
        assert_eq!(p.missing_indices(), vec![1, 3]);
        assert_eq!(p.levels(), vec!["0", "1"]);
        let (q, dropped) = p.drop_missing();
        assert_eq!(q.names(), &["a", "c"]);
        assert_eq!(dropped, vec!["b", "d"]);
        let t =
            Phenotype::from_strings(s(&["a", "b"]), vec![Some("res".into()), Some("sus".into())])
                .unwrap();
        assert!(!t.is_numeric());
        assert_eq!(t.levels(), vec!["res", "sus"]);
        assert_eq!(t.value(0), None);
    }

    #[test]
    fn numeric_levels_sorted_numerically() {
        let p = Phenotype::from_numeric(s(&["a", "b", "c"]), vec![10.0, 2.0, f64::NAN]).unwrap();
        assert_eq!(p.levels(), vec!["2", "10"]);
        assert!(p.is_missing(2));
    }

    #[test]
    fn numericness_is_fixed_at_construction() {
        // R: `c("1","1.0","2","3","foo")[-5]` stays a character vector
        let raw: Vec<Option<String>> = ["1", "1.0", "2", "3", "foo"]
            .iter()
            .map(|x| Some(x.to_string()))
            .collect();
        let p = Phenotype::from_strings(s(&["a", "b", "c", "d", "e"]), raw).unwrap();
        assert!(!p.is_numeric());
        let q = p.select(&[0, 1, 2, 3]).unwrap();
        assert!(!q.is_numeric());
        assert_eq!(q.levels(), ["1", "1.0", "2", "3"]);
        assert_eq!(q.raw(1), Some("1.0"));
        // a numeric phenotype stays numeric and canonical
        let n = Phenotype::from_strings(
            s(&["a", "b", "c"]),
            vec![Some("1".into()), Some("1.0".into()), Some("-0".into())],
        )
        .unwrap();
        assert!(n.is_numeric());
        assert_eq!(n.levels(), ["0", "1"]);
        assert_eq!(n.value(2).unwrap().to_bits(), 0.0f64.to_bits());
        assert!(n.select(&[0, 1]).unwrap().is_numeric());
        assert!(!n.select(&[]).unwrap().is_numeric());
    }
}
