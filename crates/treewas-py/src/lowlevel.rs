//! Thin wrappers around single library stages.

use numpy::{PyArray1, PyReadonlyArray1};
use pyo3::prelude::*;
use treewas::asr::{
    AsrMethod, AsrOptions, AsrType, Polytomies, PolytomyMode, TieBreak, acctran_snps, ml_snps,
};
use treewas::io::{ColumnSelector, PhenotypeReadOptions, SnpReadOptions};
use treewas::scores::{Edges, ScoreContext, ScoreOptions, Test};
use treewas::simulate::{NSubs, NullSimulation, SimOptions};
use treewas::tree::Tree;

use crate::convert::{arr1, bad, err, f64_colmajor, fortran_array, snp_matrix};
use crate::run::{parse_n_subs, parse_recon};

type PhenRecOut<'py> = (Bound<'py, PyArray1<f64>>, Vec<String>, String, String);
type PhenFileOut<'py> = (
    Vec<String>,
    Option<Bound<'py, PyArray1<f64>>>,
    Vec<Option<String>>,
);

/// Parse a Newick string and apply the treeWAS preprocessing (pruningwise
/// order, midpoint rooting of unrooted trees, default node labels).
fn prepared_tree(newick: &str) -> PyResult<Tree> {
    let t = treewas::newick::parse(newick).map_err(err)?;
    let mut t = t.prepare_like_treewas().map_err(err)?;
    t.ensure_node_labels();
    Ok(t)
}

fn node_names(t: &Tree) -> Vec<String> {
    let mut v = t.tip_label.clone();
    v.extend(t.node_label.clone().unwrap_or_default());
    v
}

/// Row names, defaulting to the tip order of the tree.
fn rows_or_tips(names: Option<Vec<String>>, t: &Tree) -> Vec<String> {
    names.unwrap_or_else(|| t.tip_label.clone())
}

#[pyfunction]
#[pyo3(signature = (snps, tree, sample_names=None, locus_names=None))]
pub fn fitch_n_subs<'py>(
    py: Python<'py>,
    snps: &Bound<'py, PyAny>,
    tree: &str,
    sample_names: Option<Vec<String>>,
    locus_names: Option<Vec<String>>,
) -> PyResult<Bound<'py, PyArray1<u32>>> {
    let t = treewas::newick::parse(tree).map_err(err)?;
    let m = snp_matrix(snps, rows_or_tips(sample_names, &t), locus_names)?;
    let counts = py
        .detach(|| treewas::asr::fitch_n_subs(&m, &t, Polytomies::Exact))
        .map_err(err)?;
    Ok(arr1(py, counts))
}

#[pyfunction]
#[pyo3(signature = (snps, tree, method="parsimony".to_string(), sample_names=None, locus_names=None))]
pub fn reconstruct_snps<'py>(
    py: Python<'py>,
    snps: &Bound<'py, PyAny>,
    tree: &str,
    method: String,
    sample_names: Option<Vec<String>>,
    locus_names: Option<Vec<String>>,
) -> PyResult<(Bound<'py, PyAny>, Vec<String>, String)> {
    let ty = parse_recon(&method, "method")?;
    let t = prepared_tree(tree)?;
    let m = snp_matrix(snps, rows_or_tips(sample_names, &t), locus_names)?;
    let rec = py
        .detach(|| match ty {
            AsrType::Parsimony => acctran_snps(&m, &t, PolytomyMode::Exact),
            AsrType::Ml => ml_snps(&m, &t, TieBreak::First),
        })
        .map_err(err)?;
    let arr = fortran_array(py, rec.n_nodes, rec.n_cols, rec.data)?;
    Ok((
        arr.into_any(),
        node_names(&t),
        treewas::newick::to_newick(&t) + ";",
    ))
}

#[pyfunction]
#[pyo3(signature = (names, values, tree, method="parsimony".to_string(), continuous=false))]
pub fn reconstruct_phenotype<'py>(
    py: Python<'py>,
    names: Vec<String>,
    values: PyReadonlyArray1<'py, f64>,
    tree: &str,
    method: String,
    continuous: bool,
) -> PyResult<PhenRecOut<'py>> {
    let ty = parse_recon(&method, "method")?;
    let t = prepared_tree(tree)?;
    let vals = values.as_array().to_vec();
    if names.len() != vals.len() {
        return bad("names and values differ in length");
    }
    let mut aligned = Vec::with_capacity(t.n_tips);
    for tip in &t.tip_label {
        match names.iter().position(|n| n == tip) {
            Some(i) => aligned.push(vals[i]),
            None => return bad(format!("tip {tip:?} has no phenotype value")),
        }
    }
    if names.len() != t.n_tips {
        return bad("phenotype names and tree tip labels differ");
    }
    let am = if continuous {
        AsrMethod::Continuous
    } else {
        AsrMethod::Discrete
    };
    let r = py
        .detach(|| treewas::asr::reconstruct_phenotype(&aligned, &t, ty, am, AsrOptions::default()))
        .map_err(err)?;
    Ok((
        arr1(py, r.values),
        node_names(&t),
        match r.used_type {
            AsrType::Parsimony => "parsimony",
            AsrType::Ml => "ml",
        }
        .into(),
        match r.used_method {
            AsrMethod::Discrete => "discrete",
            AsrMethod::Continuous => "continuous",
        }
        .into(),
    ))
}

/// Null simulation of `n_snps` loci along the tree.  `n_subs` is a
/// distribution ((names, counts), or a number = one class); `poisson_mean`
/// draws the substitutions per locus from a Poisson distribution instead.
#[allow(clippy::too_many_arguments)]
#[pyfunction]
#[pyo3(signature = (tree, n_snps, n_subs=None, seed=None, mode="native".to_string(), poisson_mean=None, poly_threshold=0.01))]
pub fn simulate_snps<'py>(
    py: Python<'py>,
    tree: &str,
    n_snps: usize,
    n_subs: Option<&Bound<'py, PyAny>>,
    seed: Option<u64>,
    mode: String,
    poisson_mean: Option<f64>,
    poly_threshold: f64,
) -> PyResult<(Bound<'py, PyAny>, Vec<String>, u64)> {
    let t = prepared_tree(tree)?;
    let ns = match (n_subs, poisson_mean) {
        (Some(_), Some(_)) => return bad("give either n_subs or poisson_mean, not both"),
        (Some(o), None) => parse_n_subs(o)?,
        (None, Some(mu)) => NSubs::Poisson(mu),
        (None, None) => return bad("n_subs (or poisson_mean) is required"),
    };
    let mode = crate::run::parse_mode(&mode)?;
    // no seed given: draw a fresh one (reported back to the caller)
    let seed = seed.unwrap_or_else(|| treewas::simulate::draw_seed(mode.is_r()));
    let opts = SimOptions {
        strict_r_edge_order: mode.is_upstream(),
        poly_threshold,
        ..Default::default()
    };
    let plan = || {
        if mode.is_r() {
            let s = i32::try_from(seed).map_err(|_| {
                treewas::Error::InvalidArgument("the R modes need a seed that fits an i32".into())
            })?;
            NullSimulation::plan(&t, n_snps, &ns, Some(s), &opts)
        } else {
            NullSimulation::plan_native(&t, n_snps, &ns, seed, &opts)
        }
    };
    let m = py
        .detach(|| plan().and_then(|p| p.to_matrix(None)))
        .map_err(err)?;
    let rows = m.row_names().to_vec();
    let arr = fortran_array(py, m.n_rows(), m.n_cols(), m.as_slice().to_vec())?;
    Ok((arr.into_any(), rows, seed))
}

fn score_impl<'py>(
    py: Python<'py>,
    test: Test,
    snps: &Bound<'py, PyAny>,
    phen: PyReadonlyArray1<'py, f64>,
    tree: Option<&str>,
    correct_prop: bool,
    categorical: bool,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let (n_rows, n_cols, data) = f64_colmajor(snps)?;
    let phen = phen.as_array().to_vec();
    let edges = match tree {
        Some(t) => Some(Edges::from_tree(&prepared_tree(t)?).map_err(err)?),
        None => None,
    };
    let opts = ScoreOptions {
        correct_prop,
        categorical,
        ..Default::default()
    };
    let out = py
        .detach(|| {
            ScoreContext::new(test, &phen, edges.as_ref(), opts)
                .and_then(|c| c.score_matrix_f64_shaped(&data, n_rows, n_cols))
        })
        .map_err(err)?;
    Ok(arr1(py, out))
}

#[pyfunction]
#[pyo3(signature = (snps, phen, correct_prop=false, categorical=false))]
pub fn terminal_score<'py>(
    py: Python<'py>,
    snps: &Bound<'py, PyAny>,
    phen: PyReadonlyArray1<'py, f64>,
    correct_prop: bool,
    categorical: bool,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    score_impl(
        py,
        Test::Terminal,
        snps,
        phen,
        None,
        correct_prop,
        categorical,
    )
}

#[pyfunction]
#[pyo3(signature = (snps_rec, phen_rec, tree, categorical=false))]
pub fn simultaneous_score<'py>(
    py: Python<'py>,
    snps_rec: &Bound<'py, PyAny>,
    phen_rec: PyReadonlyArray1<'py, f64>,
    tree: &str,
    categorical: bool,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    score_impl(
        py,
        Test::Simultaneous,
        snps_rec,
        phen_rec,
        Some(tree),
        false,
        categorical,
    )
}

#[pyfunction]
#[pyo3(signature = (snps_rec, phen_rec, tree, correct_prop=false, categorical=false))]
pub fn subsequent_score<'py>(
    py: Python<'py>,
    snps_rec: &Bound<'py, PyAny>,
    phen_rec: PyReadonlyArray1<'py, f64>,
    tree: &str,
    correct_prop: bool,
    categorical: bool,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    score_impl(
        py,
        Test::Subsequent,
        snps_rec,
        phen_rec,
        Some(tree),
        correct_prop,
        categorical,
    )
}

fn selector(o: Option<&Bound<'_, PyAny>>) -> PyResult<Option<ColumnSelector>> {
    let Some(o) = o.filter(|o| !o.is_none()) else {
        return Ok(None);
    };
    if let Ok(i) = o.extract::<usize>() {
        return Ok(Some(ColumnSelector::Index(i)));
    }
    if let Ok(s) = o.extract::<String>() {
        return Ok(Some(ColumnSelector::Name(s)));
    }
    bad("column must be a header name (str) or a 0-based position (int)")
}

fn delimiter(d: Option<String>) -> PyResult<Option<u8>> {
    match d {
        None => Ok(None),
        Some(s) if s.len() == 1 && s.is_ascii() => Ok(Some(s.as_bytes()[0])),
        Some(_) => bad("delimiter must be a single ASCII character"),
    }
}

#[pyfunction]
#[pyo3(signature = (path, transpose=false, delimiter_=None, id_column=None))]
pub fn read_snps<'py>(
    py: Python<'py>,
    path: std::path::PathBuf,
    transpose: bool,
    delimiter_: Option<String>,
    id_column: Option<&Bound<'py, PyAny>>,
) -> PyResult<(Bound<'py, PyAny>, Vec<String>, Vec<String>)> {
    let opts = SnpReadOptions {
        delimiter: delimiter(delimiter_)?,
        transpose,
        id_column: selector(id_column)?,
    };
    let m = py
        .detach(|| treewas::io::read_snp_matrix(&path, &opts))
        .map_err(err)?;
    let (rows, cols) = (m.row_names().to_vec(), m.col_names().to_vec());
    let arr = fortran_array(py, m.n_rows(), m.n_cols(), m.as_slice().to_vec())?;
    Ok((arr.into_any(), rows, cols))
}

#[pyfunction]
#[pyo3(signature = (path, column=None, id_column=None, delimiter_=None, header=None))]
pub fn read_phen<'py>(
    py: Python<'py>,
    path: std::path::PathBuf,
    column: Option<&Bound<'py, PyAny>>,
    id_column: Option<&Bound<'py, PyAny>>,
    delimiter_: Option<String>,
    header: Option<bool>,
) -> PyResult<PhenFileOut<'py>> {
    let opts = PhenotypeReadOptions {
        delimiter: delimiter(delimiter_)?,
        header,
        column: selector(column)?,
        id_column: selector(id_column)?,
    };
    let p = py
        .detach(|| treewas::io::read_phenotype(&path, &opts))
        .map_err(err)?;
    let raw: Vec<Option<String>> = (0..p.len()).map(|i| p.raw(i).map(str::to_string)).collect();
    let numeric = p.is_numeric().then(|| {
        arr1(
            py,
            (0..p.len())
                .map(|i| p.value(i).unwrap_or(f64::NAN))
                .collect(),
        )
    });
    Ok((p.names().to_vec(), numeric, raw))
}
