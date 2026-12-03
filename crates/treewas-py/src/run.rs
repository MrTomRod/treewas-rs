//! The `treewas()` entry point: option parsing and result conversion.

use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};
use treewas::asr::{AsrMethod, AsrType};
use treewas::data::{Phenotype, SnpMatrix};
use treewas::pipeline::{
    By, Correction, Mode, PhenKind, PhenTransform, PhenType, TreeWasOptions, TreeWasResult, treewas,
};
use treewas::rstats::SumMode;
use treewas::scores::Test;
use treewas::significance::{SigExtra, SigTable};
use treewas::simulate::{NSubs, SimOptions};

use crate::convert::{arr1, bad, err, fortran_array, snp_matrix};

pub fn parse_tests(tests: Vec<String>) -> PyResult<Vec<Test>> {
    let mut out = Vec::new();
    for t in tests {
        let t = match t.to_ascii_lowercase().as_str() {
            "terminal" => Test::Terminal,
            "simultaneous" => Test::Simultaneous,
            "subsequent" => Test::Subsequent,
            other => {
                return bad(format!(
                    "unknown test {other:?} (use 'terminal', 'simultaneous', 'subsequent')"
                ));
            }
        };
        if !out.contains(&t) {
            out.push(t);
        }
    }
    Ok(out)
}

pub fn parse_recon(s: &str, what: &str) -> PyResult<AsrType> {
    match s.to_ascii_lowercase().as_str() {
        "parsimony" => Ok(AsrType::Parsimony),
        "ml" => Ok(AsrType::Ml),
        other => bad(format!(
            "{what}: unknown reconstruction {other:?} (use 'parsimony' or 'ML')"
        )),
    }
}

fn parse_phen_type(s: Option<String>) -> PyResult<Option<PhenType>> {
    Ok(match s.as_deref().map(str::to_ascii_lowercase).as_deref() {
        None => None,
        Some("discrete") => Some(PhenType::Discrete),
        Some("continuous") => Some(PhenType::Continuous),
        Some("categorical") => Some(PhenType::Categorical),
        Some(o) => {
            return bad(format!(
                "unknown phen_type {o:?} (use 'discrete', 'continuous' or 'categorical')"
            ));
        }
    })
}

fn parse_correction(s: &str) -> PyResult<Correction> {
    match s.to_ascii_lowercase().as_str() {
        "bonf" | "bonferroni" => Ok(Correction::Bonferroni),
        "fdr" => Ok(Correction::Fdr),
        "bh" | "fdr_bh" => Ok(Correction::Bh),
        "by" | "fdr_by" => Ok(Correction::By),
        "none" | "false" => Ok(Correction::None),
        o => bad(format!(
            "unknown p_value_correct {o:?} (use 'bonf', 'bh', 'by', 'fdr' or 'none')"
        )),
    }
}

fn parse_by(s: &str) -> PyResult<By> {
    match s.to_ascii_lowercase().as_str() {
        "count" => Ok(By::Count),
        "density" => Ok(By::Density),
        o => bad(format!(
            "unknown p_value_by {o:?} (use 'count' or 'density')"
        )),
    }
}

fn parse_sum(s: &str) -> PyResult<SumMode> {
    match s.to_ascii_lowercase().as_str() {
        "fast" => Ok(SumMode::Fast),
        "r80" => Ok(SumMode::R80),
        o => bad(format!("unknown sum_mode {o:?} (use 'fast' or 'r80')")),
    }
}

pub fn parse_mode(s: &str) -> PyResult<Mode> {
    match s.to_ascii_lowercase().replace('_', "-").as_str() {
        "native" => Ok(Mode::Native),
        "reference-r" | "reference" => Ok(Mode::ReferenceR),
        "upstream-r" | "upstream" => Ok(Mode::UpstreamR),
        o => bad(format!(
            "unknown mode {o:?} (use 'native', 'reference-r' or 'upstream-r')"
        )),
    }
}

fn parse_transform(s: &str) -> PyResult<PhenTransform> {
    match s.to_ascii_lowercase().as_str() {
        "none" => Ok(PhenTransform::None),
        "rank" => Ok(PhenTransform::Rank),
        o => bad(format!(
            "unknown phen_transform {o:?} (use 'none' or 'rank')"
        )),
    }
}

/// `n_subs`: a `(names, counts)` pair.  As in R's `treeWAS()`, a single
/// number is a distribution with one class (every locus gets one
/// substitution); the Poisson interpretation is the separate `poisson_mean`.
pub fn parse_n_subs(obj: &Bound<'_, PyAny>) -> PyResult<NSubs> {
    if let Ok(x) = obj.extract::<f64>() {
        return NSubs::from_named(vec![1], vec![x]).map_err(err);
    }
    let (names, counts): (Vec<usize>, Vec<f64>) = obj.extract().map_err(|_| {
        crate::convert::TreeWasError::new_err(
            "n_subs must be a number, a sequence of counts or a mapping {n_substitutions: count}",
        )
    })?;
    NSubs::from_named(names, counts).map_err(err)
}

fn s_list<'py>(py: Python<'py>, v: &[String]) -> PyResult<Bound<'py, PyList>> {
    PyList::new(py, v)
}

fn kind_name(k: PhenKind) -> &'static str {
    match k {
        PhenKind::Binary => "binary",
        PhenKind::Discrete => "discrete",
        PhenKind::Continuous => "continuous",
        PhenKind::Categorical => "categorical",
    }
}

fn counts_dict<'py>(
    py: Python<'py>,
    columns: Vec<String>,
    rows: Vec<Vec<u32>>,
) -> PyResult<Bound<'py, PyDict>> {
    let n = rows.len();
    let k = columns.len();
    let mut data = Vec::with_capacity(n * k);
    for j in 0..k {
        for r in &rows {
            data.push(r[j]);
        }
    }
    let d = PyDict::new(py);
    d.set_item("columns", columns)?;
    d.set_item("values", fortran_array(py, n, k, data)?)?;
    Ok(d)
}

fn sig_dict<'py>(py: Python<'py>, s: &SigTable) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("names", &s.names)?;
    d.set_item(
        "locus",
        arr1(py, s.locus.iter().map(|&x| x as i64).collect()),
    )?;
    d.set_item("p_value", arr1(py, s.p_value.clone()))?;
    d.set_item("q_value", s.q_value.clone().map(|q| arr1(py, q)))?;
    d.set_item("score", arr1(py, s.score.clone()))?;
    let counts = match &s.extra {
        SigExtra::None => None,
        SigExtra::Binary(c) => Some(counts_dict(
            py,
            ["G1P1", "G0P0", "G1P0", "G0P1"].map(String::from).to_vec(),
            c.iter()
                .map(|c| vec![c.g1p1, c.g0p0, c.g1p0, c.g0p1])
                .collect(),
        )?),
        SigExtra::Categorical(c) => Some(counts_dict(py, c.columns.clone(), c.rows.clone())?),
    };
    d.set_item("counts", counts)?;
    Ok(d)
}

fn n_subs_dict<'py>(py: Python<'py>, n: &NSubs) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    match n {
        NSubs::Poisson(m) => d.set_item("poisson_mean", m)?,
        NSubs::Distribution { names, counts } => {
            d.set_item("names", arr1(py, names.iter().map(|&x| x as i64).collect()))?;
            d.set_item("counts", arr1(py, counts.clone()))?;
        }
    }
    Ok(d)
}

fn result_dict<'py>(py: Python<'py>, r: TreeWasResult) -> PyResult<Bound<'py, PyDict>> {
    let out = PyDict::new(py);
    out.set_item("phen_kind", kind_name(r.phen_kind))?;
    out.set_item(
        "phen_type",
        r.phen_type.map(|p| match p {
            PhenType::Discrete => "discrete",
            PhenType::Continuous => "continuous",
            PhenType::Categorical => "categorical",
        }),
    )?;
    out.set_item("tree", format!("{};", treewas::newick::to_newick(&r.tree)))?;
    out.set_item("sample_names", s_list(py, r.snps.row_names())?)?;
    out.set_item("locus_names", s_list(py, r.snps.col_names())?)?;
    out.set_item("phen", arr1(py, r.phen.clone()))?;
    match &r.phen_rec {
        Some(p) => {
            let d = PyDict::new(py);
            d.set_item("values", arr1(py, p.values.clone()))?;
            d.set_item("node_names", &p.node_names)?;
            d.set_item(
                "type",
                match p.used_type {
                    AsrType::Parsimony => "parsimony",
                    AsrType::Ml => "ml",
                },
            )?;
            d.set_item(
                "method",
                match p.used_method {
                    AsrMethod::Discrete => "discrete",
                    AsrMethod::Continuous => "continuous",
                },
            )?;
            out.set_item("phen_rec", d)?;
        }
        None => out.set_item("phen_rec", py.None())?,
    }
    out.set_item("n_subs", n_subs_dict(py, &r.n_subs)?)?;
    out.set_item("fitch_counts", r.fitch_counts.clone().map(|c| arr1(py, c)))?;
    out.set_item("n_snps_sim", r.n_snps_sim)?;

    let tests = PyList::empty(py);
    for t in &r.tests {
        let d = PyDict::new(py);
        d.set_item("name", t.test.name())?;
        d.set_item("corr_dat", arr1(py, t.corr_dat.clone()))?;
        d.set_item("corr_sim", arr1(py, t.corr_sim.clone()))?;
        d.set_item("p_vals", arr1(py, t.p_vals.clone()))?;
        d.set_item("q_vals", t.q_vals.clone().map(|q| arr1(py, q)))?;
        d.set_item("threshold", t.threshold)?;
        d.set_item("min_p", t.min_p)?;
        d.set_item("n_nan_sim", t.n_nan_sim)?;
        d.set_item("sig", t.sig.as_ref().map(|s| sig_dict(py, s)).transpose()?)?;
        tests.append(d)?;
    }
    out.set_item("tests", tests)?;
    out.set_item("combined", &r.combined)?;

    let ct = r.combined_table().map_err(err)?;
    let d = PyDict::new(py);
    d.set_item("names", &ct.names)?;
    d.set_item(
        "locus",
        arr1(py, ct.locus.iter().map(|&x| x as i64).collect()),
    )?;
    let scores = PyDict::new(py);
    let pv = PyDict::new(py);
    for (i, t) in r.tests.iter().enumerate() {
        scores.set_item(t.test.name(), arr1(py, ct.score[i].clone()))?;
        pv.set_item(t.test.name(), arr1(py, ct.p_value[i].clone()))?;
    }
    d.set_item("score", scores)?;
    d.set_item("p_value", pv)?;
    let qv = match &ct.q_value {
        Some(qvs) => {
            let qd = PyDict::new(py);
            for (i, t) in r.tests.iter().enumerate() {
                qd.set_item(t.test.name(), arr1(py, qvs[i].clone()))?;
            }
            Some(qd)
        }
        None => None,
    };
    d.set_item("q_value", qv)?;
    // categorical phenotypes: the counts come from the per-test tables
    let counts = if let Some(c) = &ct.counts {
        Some(counts_dict(
            py,
            ["G1P1", "G0P0", "G1P0", "G0P1"].map(String::from).to_vec(),
            c.iter()
                .map(|c| vec![c.g1p1, c.g0p0, c.g1p0, c.g0p1])
                .collect(),
        )?)
    } else {
        categorical_combined_counts(py, &r, &ct.locus)?
    };
    d.set_item("counts", counts)?;
    out.set_item("combined_table", d)?;

    match &r.pairwise {
        Some(pw) => {
            let l = PyList::empty(py);
            for p in &pw.pairs {
                let d = PyDict::new(py);
                d.set_item("name", &p.name)?;
                d.set_item("levels", p.levels.to_vec())?;
                d.set_item("loci", arr1(py, p.loci.iter().map(|&x| x as i64).collect()))?;
                d.set_item("locus_names", &p.locus_names)?;
                d.set_item(
                    "pw_sig",
                    arr1(py, p.pw_sig.iter().map(|&x| x as i64).collect()),
                )?;
                let tl = PyList::empty(py);
                for t in &p.tests {
                    let td = PyDict::new(py);
                    td.set_item("name", t.test.name())?;
                    td.set_item("corr_dat", arr1(py, t.corr_dat.clone()))?;
                    td.set_item("corr_sim", t.corr_sim.clone().map(|c| arr1(py, c)))?;
                    td.set_item("p_vals", arr1(py, t.p_vals.clone()))?;
                    td.set_item("q_vals", t.q_vals.clone().map(|q| arr1(py, q)))?;
                    td.set_item("threshold", t.threshold)?;
                    td.set_item("min_p", t.min_p)?;
                    td.set_item(
                        "sig_indices",
                        arr1(py, t.sig_indices.iter().map(|&x| x as i64).collect()),
                    )?;
                    td.set_item("sig_names", &t.sig_names)?;
                    tl.append(td)?;
                }
                d.set_item("tests", tl)?;
                d.set_item(
                    "counts",
                    counts_dict(py, p.counts.columns.clone(), p.counts.rows.clone())?,
                )?;
                l.append(d)?;
            }
            out.set_item("pairwise", l)?;
        }
        None => out.set_item("pairwise", py.None())?,
    }

    out.set_item(
        "removed_individuals",
        r.removed_individuals
            .iter()
            .map(|x| (x.id.clone(), x.reason.clone()))
            .collect::<Vec<_>>(),
    )?;
    out.set_item(
        "removed_loci",
        r.removed_loci
            .iter()
            .map(|x| (x.id.clone(), x.n_na, x.reason.clone()))
            .collect::<Vec<_>>(),
    )?;
    out.set_item("warnings", &r.warnings)?;
    out.set_item("notices", &r.notices)?;

    if let Some(rec) = &r.snps_rec {
        out.set_item(
            "snps_rec",
            fortran_array(py, rec.n_nodes, rec.n_cols, rec.data.clone())?,
        )?;
    }
    if let Some(m) = &r.snps_sim {
        out.set_item(
            "snps_sim",
            fortran_array(py, m.n_rows(), m.n_cols(), m.as_slice().to_vec())?,
        )?;
    }
    if let Some(rec) = &r.snps_sim_rec {
        out.set_item(
            "snps_sim_rec",
            fortran_array(py, rec.n_nodes, rec.n_cols, rec.data.clone())?,
        )?;
    }

    out.set_item("seed", r.seed)?;
    out.set_item(
        "mode",
        match r.mode {
            Mode::Native => "native",
            Mode::ReferenceR => "reference-r",
            Mode::UpstreamR => "upstream-r",
        },
    )?;
    let tm = &r.timings;
    let t = PyDict::new(py);
    for (k, v) in [
        ("prepare", tm.prepare),
        ("n_subs", tm.n_subs),
        ("plan", tm.plan),
        ("real", tm.real),
        ("null", tm.null),
        ("significance", tm.significance),
        ("pairwise", tm.pairwise),
        ("total", tm.total),
    ] {
        t.set_item(k, v)?;
    }
    out.set_item("timings", t)?;
    Ok(out)
}

/// Contingency counts of the combined loci of a categorical phenotype, taken
/// from the first per-test table that lists the locus (`NaN`-free: loci absent
/// from every table cannot occur for combined loci).
fn categorical_combined_counts<'py>(
    py: Python<'py>,
    r: &TreeWasResult,
    loci: &[usize],
) -> PyResult<Option<Bound<'py, PyDict>>> {
    let mut columns: Option<Vec<String>> = None;
    for t in &r.tests {
        if let Some(s) = &t.sig
            && let SigExtra::Categorical(c) = &s.extra
        {
            columns = Some(c.columns.clone());
            break;
        }
    }
    let Some(columns) = columns else {
        return Ok(None);
    };
    let mut rows = Vec::with_capacity(loci.len());
    for &l in loci {
        let mut row = vec![0u32; columns.len()];
        'found: for t in &r.tests {
            if let Some(s) = &t.sig
                && let SigExtra::Categorical(c) = &s.extra
                && let Some(k) = s.locus.iter().position(|&x| x == l)
            {
                row = c.rows[k].clone();
                break 'found;
            }
        }
        rows.push(row);
    }
    Ok(Some(counts_dict(py, columns, rows)?))
}

/// Phenotype from either a float array (numeric, NaN = missing) or a list of
/// `str | None`.
pub fn phenotype(names: Vec<String>, values: &Bound<'_, PyAny>) -> PyResult<Phenotype> {
    if let Ok(a) = values.extract::<numpy::PyReadonlyArray1<'_, f64>>() {
        let v = a.as_array().to_vec();
        return Phenotype::from_numeric(names, v).map_err(err);
    }
    let v: Vec<Option<String>> = values.extract().map_err(|_| {
        crate::convert::TreeWasError::new_err(
            "phenotype values must be a float array or a list of str/None",
        )
    })?;
    Phenotype::from_strings(names, v).map_err(err)
}

#[allow(clippy::too_many_arguments)]
#[pyfunction]
#[pyo3(signature = (
    snps, sample_names, locus_names, phen_names, phen_values, tree, *,
    phen_type=None, tests=vec!["terminal".to_string(), "simultaneous".to_string(), "subsequent".to_string()],
    n_snps_sim=None, n_subs=None, n_subs_poisson=None, correct_prop=false,
    snps_reconstruction="parsimony".to_string(), snps_sim_reconstruction="parsimony".to_string(),
    phen_reconstruction="parsimony".to_string(), na_rm=true, p_value=0.01,
    p_value_correct="bonf".to_string(), p_value_by="count".to_string(), seed=None,
    mode="native".to_string(), phen_transform="none".to_string(),
    pairwise=true, keep_simulated=false,
    keep_reconstruction=false, keep_pairwise_null=false, sum_mode=None,
    threads=None, poly_threshold=0.01
))]
pub fn run_treewas<'py>(
    py: Python<'py>,
    snps: &Bound<'py, PyAny>,
    sample_names: Vec<String>,
    locus_names: Option<Vec<String>>,
    phen_names: Vec<String>,
    phen_values: &Bound<'py, PyAny>,
    tree: &str,
    phen_type: Option<String>,
    tests: Vec<String>,
    n_snps_sim: Option<usize>,
    n_subs: Option<&Bound<'py, PyAny>>,
    n_subs_poisson: Option<f64>,
    correct_prop: bool,
    snps_reconstruction: String,
    snps_sim_reconstruction: String,
    phen_reconstruction: String,
    na_rm: bool,
    p_value: f64,
    p_value_correct: String,
    p_value_by: String,
    seed: Option<u64>,
    mode: String,
    phen_transform: String,
    pairwise: bool,
    keep_simulated: bool,
    keep_reconstruction: bool,
    keep_pairwise_null: bool,
    sum_mode: Option<String>,
    threads: Option<usize>,
    poly_threshold: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let snps_rec = parse_recon(&snps_reconstruction, "snps_reconstruction")?;
    if n_subs.is_some() && n_subs_poisson.is_some() {
        return bad("give either n_subs or n_subs_poisson, not both");
    }
    let n_subs = match (n_subs, n_subs_poisson) {
        (Some(o), _) => Some(parse_n_subs(o)?),
        (None, Some(mu)) => Some(NSubs::Poisson(mu)),
        _ => None,
    };
    let opts = TreeWasOptions {
        phen_type: parse_phen_type(phen_type)?,
        mode: parse_mode(&mode)?,
        phen_transform: parse_transform(&phen_transform)?,
        n_subs,
        n_snps_sim,
        tests: parse_tests(tests)?,
        correct_prop,
        snps_reconstruction: snps_rec,
        snps_sim_reconstruction: parse_recon(&snps_sim_reconstruction, "snps_sim_reconstruction")?,
        phen_reconstruction: parse_recon(&phen_reconstruction, "phen_reconstruction")?,
        na_rm,
        p_value,
        p_value_correct: parse_correction(&p_value_correct)?,
        p_value_by: parse_by(&p_value_by)?,
        seed,
        pairwise,
        keep_simulated,
        keep_reconstruction,
        keep_pairwise_null,
        sum_mode: sum_mode.as_deref().map(parse_sum).transpose()?,
        threads,
        sim: SimOptions {
            poly_threshold,
            ..Default::default()
        },
    };
    let snps: SnpMatrix = snp_matrix(snps, sample_names, locus_names)?;
    let phen = phenotype(phen_names, phen_values)?;
    let tree = treewas::newick::parse(tree).map_err(err)?;
    let result = py
        .detach(|| treewas(snps, phen, tree, &opts))
        .map_err(err)?;
    result_dict(py, result)
}
