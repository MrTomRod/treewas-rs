//! `treewas` command line interface.
//!
//! ```text
//! treewas run --snps snps.tsv --phen phen.tsv --tree tree.nwk --out results/
//! ```

use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Args, Parser, Subcommand, ValueEnum};
use serde_json::json;
use treewas::asr::AsrType;
use treewas::io::{
    ColumnSelector, PhenotypeReadOptions, SnpReadOptions, read_phenotype, read_snp_matrix,
    read_tree,
};
use treewas::pipeline::{
    By, Correction, Mode, PhenKind, PhenTransform, PhenType, TreeWasOptions, TreeWasResult,
};
use treewas::rstats::SumMode;
use treewas::scores::Test;
use treewas::significance::SigExtra;
use treewas::simulate::{NSubs, SimOptions};

/// Phylogenetic GWAS for microbial genomes: a Rust port of treeWAS
/// (Collins & Didelot 2018).
#[derive(Parser, Debug)]
#[command(name = "treewas", version = treewas::VERSION, about, propagate_version = true)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Run treeWAS on a genotype matrix, a phenotype and a tree.
    Run(RunArgs),
}

#[derive(Copy, Clone, Debug, ValueEnum)]
enum PhenTypeArg {
    Discrete,
    Continuous,
    Categorical,
}

#[derive(Copy, Clone, Debug, ValueEnum, PartialEq, Eq)]
enum TestArg {
    Terminal,
    Simultaneous,
    Subsequent,
}

#[derive(Copy, Clone, Debug, ValueEnum)]
enum CorrectArg {
    Bonf,
    Fdr,
    Bh,
    By,
    None,
}

#[derive(Copy, Clone, Debug, ValueEnum)]
enum ByArg {
    Count,
    Density,
}

#[derive(Copy, Clone, Debug, ValueEnum)]
enum ReconArg {
    Parsimony,
    Ml,
}

#[derive(Copy, Clone, Debug, ValueEnum)]
enum SumArg {
    Fast,
    R80,
}

#[derive(Copy, Clone, Debug, ValueEnum)]
enum ModeArg {
    /// The method of reference R, implemented the natural Rust way (default).
    Native,
    /// Bit-reproducible against reference R (treeWAS + phangorn with our patches).
    ReferenceR,
    /// Additionally replay the bugs of upstream (unpatched) R.
    UpstreamR,
}

#[derive(Copy, Clone, Debug, ValueEnum)]
enum TransformArg {
    None,
    Rank,
}

#[derive(Args, Debug)]
struct RunArgs {
    /// Genotype matrix (TSV/CSV, optionally .gz, or Parquet .parquet/.pq):
    /// individuals in rows, loci in columns, values 0/1/NA (see --transpose).
    #[arg(long)]
    snps: PathBuf,
    /// Phenotype table (id, value), TSV/CSV (optionally .gz) or Parquet.
    #[arg(long)]
    phen: PathBuf,
    /// Newick tree whose tip labels are the individual ids.
    #[arg(long)]
    tree: PathBuf,
    /// Output directory (created; ends with `/` or exists) or file prefix.
    #[arg(long)]
    out: PathBuf,

    /// The genotype file has loci in rows and individuals in columns.
    #[arg(long)]
    transpose: bool,
    /// Genotype row id column, by header/column name or 0-based index
    /// (default: pandas index column in Parquet, else first column).
    #[arg(long)]
    snps_id_column: Option<String>,
    /// Phenotype column, by header name or 0-based index (multi-column files).
    #[arg(long)]
    phen_column: Option<String>,
    /// Phenotype id column, by header name or 0-based index
    /// (default: pandas index column in Parquet, else first column).
    #[arg(long)]
    phen_id_column: Option<String>,

    /// Phenotype type (default: inferred).
    #[arg(long, value_enum)]
    phen_type: Option<PhenTypeArg>,
    /// Tests to run, comma separated.
    #[arg(long, value_enum, value_delimiter = ',', default_values_t = [TestArg::Terminal, TestArg::Simultaneous, TestArg::Subsequent])]
    test: Vec<TestArg>,
    /// Number of simulated loci (default: 10 x the number of loci).
    #[arg(long)]
    n_snps_sim: Option<usize>,
    /// File with the distribution of substitutions per simulated locus
    /// (numbers separated by whitespace/commas: weight of loci with 1, 2, ...
    /// substitutions).  As in R's `treeWAS()`, a single number is a one-class
    /// distribution (every locus gets exactly one substitution).  Default:
    /// Fitch parsimony of the real loci.
    #[arg(long, conflicts_with = "n_subs_poisson")]
    n_subs: Option<PathBuf>,
    /// Draw the number of substitutions per simulated locus from a Poisson
    /// distribution with this mean (zeros redrawn) instead of the Fitch
    /// distribution (not what R's `treeWAS()` does).
    #[arg(long)]
    n_subs_poisson: Option<f64>,
    /// Minimum minor-allele frequency of simulated null loci, in [0, 0.5).
    /// Simulated loci need at least max(1, n_tips * poly_threshold) copies of
    /// each allele; 0 disables the frequency cutoff while still requiring
    /// every simulated locus to be polymorphic.  R's `treeWAS()` hardcodes
    /// 0.01 in `snp.sim()`.
    #[arg(long, value_name = "FRACTION", default_value_t = 0.01)]
    poly_threshold: f64,
    /// Nominal significance level (or FDR q-value level for `bh` / `by`).
    #[arg(long, default_value_t = 0.01)]
    p_value: f64,
    /// Multiple-testing correction (`bonf`, `bh`, `by`, `fdr` [R literal], `none`).
    #[arg(long, value_enum, default_value_t = CorrectArg::Bonf)]
    p_value_correct: CorrectArg,
    /// Threshold from quantiles of the null scores or of their density.
    #[arg(long, value_enum, default_value_t = ByArg::Count)]
    p_value_by: ByArg,
    /// Reconstruction of the real loci.
    #[arg(long, value_enum, default_value_t = ReconArg::Parsimony)]
    snps_reconstruction: ReconArg,
    /// Reconstruction of the simulated loci (R's default: parsimony).
    #[arg(long, value_enum, default_value_t = ReconArg::Parsimony)]
    snps_sim_reconstruction: ReconArg,
    /// Reconstruction of the phenotype.
    #[arg(long, value_enum, default_value_t = ReconArg::Parsimony)]
    phen_reconstruction: ReconArg,
    /// Marginal-corrected (phi) terminal and subsequent scores.
    #[arg(long)]
    correct_prop: bool,
    /// Keep loci with more than 75 % missing values.
    #[arg(long)]
    no_na_rm: bool,
    /// Random seed (any u64 in native mode, an i32 in the R modes).  If
    /// omitted, a seed is drawn and reported in `summary.json` and the log.
    #[arg(long)]
    seed: Option<u64>,
    /// Number of threads, at least 1 (default: all cores).
    #[arg(long, value_parser = parse_threads)]
    threads: Option<usize>,
    /// Implementation family: `native` (default), `reference-r` (bit-reproducible
    /// against treeWAS + phangorn with our patches) or `upstream-r` (also replays
    /// the bugs of the unpatched package).
    #[arg(long, value_enum, default_value_t = ModeArg::Native)]
    mode: ModeArg,
    /// Transform a numeric phenotype before the analysis (`rank` = average
    /// ranks, as the vignette's phen.cont.rank).
    #[arg(long, value_enum, default_value_t = TransformArg::None)]
    phen_transform: TransformArg,
    /// Skip the pairwise post-hoc tests of categorical phenotypes.
    #[arg(long)]
    no_pairwise: bool,
    /// Summation mode (default: `fast` in native mode, `r80` -- R's 80-bit
    /// sums, bit-exact but slower -- in the R modes).
    #[arg(long, value_enum)]
    sum_mode: Option<SumArg>,
    /// Also write the null score vectors.
    #[arg(long)]
    write_null: bool,
    /// Only warnings and errors on stderr.
    #[arg(short, long)]
    quiet: bool,
}

/// Where output files go.
struct OutPaths {
    dir: Option<PathBuf>,
    prefix: String,
}

impl OutPaths {
    fn new(out: &Path) -> std::io::Result<OutPaths> {
        let s = out.to_string_lossy().to_string();
        if s.ends_with('/') || s.ends_with(std::path::MAIN_SEPARATOR) || out.is_dir() {
            std::fs::create_dir_all(out)?;
            Ok(OutPaths {
                dir: Some(out.to_path_buf()),
                prefix: String::new(),
            })
        } else {
            if let Some(p) = out.parent().filter(|p| !p.as_os_str().is_empty()) {
                std::fs::create_dir_all(p)?;
            }
            Ok(OutPaths {
                dir: None,
                prefix: s,
            })
        }
    }

    fn file(&self, name: &str) -> PathBuf {
        match &self.dir {
            Some(d) => d.join(name),
            None => PathBuf::from(format!("{}.{}", self.prefix, name)),
        }
    }
}

fn fnum(v: f64) -> String {
    if v.is_nan() {
        "NA".into()
    } else if v.is_infinite() {
        if v > 0.0 { "Inf".into() } else { "-Inf".into() }
    } else {
        format!("{v}")
    }
}

type Tsv = csv::Writer<std::fs::File>;

fn tsv(path: &Path) -> Result<Tsv, String> {
    csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .map_err(|e| format!("cannot write {}: {e}", path.display()))
}

fn werr<E: std::fmt::Display>(path: &Path) -> impl FnOnce(E) -> String + '_ {
    move |e| format!("cannot write {}: {e}", path.display())
}

fn parse_selector(s: &str) -> ColumnSelector {
    s.parse::<usize>()
        .map(ColumnSelector::Index)
        .unwrap_or_else(|_| ColumnSelector::Name(s.to_string()))
}

fn parse_threads(s: &str) -> Result<usize, String> {
    match s.parse::<usize>() {
        Ok(0) => Err("must be at least 1 (omit --threads to use all cores)".into()),
        Ok(n) => Ok(n),
        Err(e) => Err(e.to_string()),
    }
}

fn read_n_subs(path: &Path) -> Result<NSubs, String> {
    // a single number is a one-class distribution, as in the R driver
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    let nums: Result<Vec<f64>, _> = text
        .split(|c: char| c.is_whitespace() || c == ',')
        .filter(|t| !t.is_empty())
        .map(|t| t.parse::<f64>())
        .collect();
    let nums = nums.map_err(|e| format!("{}: not a number list: {e}", path.display()))?;
    match nums.len() {
        0 => Err(format!("{} is empty", path.display())),
        _ => Ok(NSubs::from_counts(nums)),
    }
}

fn recon(a: ReconArg) -> AsrType {
    match a {
        ReconArg::Parsimony => AsrType::Parsimony,
        ReconArg::Ml => AsrType::Ml,
    }
}

fn build_options(a: &RunArgs) -> Result<TreeWasOptions, String> {
    if !a.poly_threshold.is_finite() || !(0.0..0.5).contains(&a.poly_threshold) {
        return Err(format!(
            "--poly-threshold must be finite and in [0, 0.5), got {}",
            a.poly_threshold
        ));
    }
    let mut tests: Vec<Test> = Vec::new();
    for t in &a.test {
        let t = match t {
            TestArg::Terminal => Test::Terminal,
            TestArg::Simultaneous => Test::Simultaneous,
            TestArg::Subsequent => Test::Subsequent,
        };
        if !tests.contains(&t) {
            tests.push(t);
        }
    }
    Ok(TreeWasOptions {
        phen_type: a.phen_type.map(|p| match p {
            PhenTypeArg::Discrete => PhenType::Discrete,
            PhenTypeArg::Continuous => PhenType::Continuous,
            PhenTypeArg::Categorical => PhenType::Categorical,
        }),
        n_subs: match (&a.n_subs, a.n_subs_poisson) {
            (Some(p), _) => Some(read_n_subs(p)?),
            (None, Some(mu)) => Some(NSubs::Poisson(mu)),
            (None, None) => None,
        },
        n_snps_sim: a.n_snps_sim,
        tests,
        correct_prop: a.correct_prop,
        snps_reconstruction: recon(a.snps_reconstruction),
        snps_sim_reconstruction: recon(a.snps_sim_reconstruction),
        phen_reconstruction: recon(a.phen_reconstruction),
        na_rm: !a.no_na_rm,
        p_value: a.p_value,
        p_value_correct: match a.p_value_correct {
            CorrectArg::Bonf => Correction::Bonferroni,
            CorrectArg::Fdr => Correction::Fdr,
            CorrectArg::Bh => Correction::Bh,
            CorrectArg::By => Correction::By,
            CorrectArg::None => Correction::None,
        },
        p_value_by: match a.p_value_by {
            ByArg::Count => By::Count,
            ByArg::Density => By::Density,
        },
        seed: a.seed,
        mode: match a.mode {
            ModeArg::Native => Mode::Native,
            ModeArg::ReferenceR => Mode::ReferenceR,
            ModeArg::UpstreamR => Mode::UpstreamR,
        },
        phen_transform: match a.phen_transform {
            TransformArg::None => PhenTransform::None,
            TransformArg::Rank => PhenTransform::Rank,
        },
        pairwise: !a.no_pairwise,
        sum_mode: a.sum_mode.map(|m| match m {
            SumArg::Fast => SumMode::Fast,
            SumArg::R80 => SumMode::R80,
        }),
        // the CLI sets up the one global pool in `run`; the pipeline uses it
        threads: None,
        keep_pairwise_null: a.write_null,
        sim: SimOptions {
            poly_threshold: a.poly_threshold,
            ..Default::default()
        },
        ..Default::default()
    })
}

fn write_loci(res: &TreeWasResult, path: &Path) -> Result<(), String> {
    let mut w = tsv(path)?;
    let mut head = vec!["locus".to_string(), "index".to_string()];
    for t in &res.tests {
        let n = t.test.name();
        head.push(format!("{n}.score"));
        head.push(format!("{n}.p_value"));
        if t.q_vals.is_some() {
            head.push(format!("{n}.q_value"));
        }
        head.push(format!("{n}.significant"));
    }
    head.push("significant_any".into());
    w.write_record(&head).map_err(werr(path))?;
    // the per-test significant set (not `|score| > threshold`, which ignores
    // the native tie tolerance)
    let flags: Vec<Vec<bool>> = res
        .tests
        .iter()
        .map(|t| {
            let mut f = vec![false; res.snps.n_cols()];
            if let Some(s) = &t.sig {
                for &l in &s.locus {
                    f[l - 1] = true;
                }
            }
            f
        })
        .collect();
    for (j, name) in res.snps.col_names().iter().enumerate() {
        let mut row = vec![name.clone(), (j + 1).to_string()];
        let mut any = false;
        for (ti, t) in res.tests.iter().enumerate() {
            let s = t.corr_dat[j];
            let sig = flags[ti][j];
            any |= sig;
            row.push(fnum(s));
            row.push(fnum(t.p_vals[j]));
            if let Some(q) = &t.q_vals {
                row.push(fnum(q[j]));
            }
            row.push(u8::from(sig).to_string());
        }
        row.push(u8::from(any).to_string());
        w.write_record(&row).map_err(werr(path))?;
    }
    w.flush().map_err(werr(path))
}

/// The combined significant-loci table (as `write.treeWAS`, plus the
/// contingency counts of binary and categorical phenotypes).
fn write_significant(res: &TreeWasResult, path: &Path) -> Result<(), String> {
    let tab = res.combined_table().map_err(|e| e.to_string())?;
    let mut w = tsv(path)?;
    let mut head: Vec<String> = vec!["name".into(), "locus".into()];
    for t in &res.tests {
        head.push(format!("score.{}", t.test.name()));
    }
    for t in &res.tests {
        head.push(format!("p.value.{}", t.test.name()));
    }
    if tab.q_value.is_some() {
        for t in &res.tests {
            head.push(format!("q.value.{}", t.test.name()));
        }
    }
    let mut cat_cols: Vec<String> = Vec::new();
    if tab.counts.is_some() {
        head.extend(["G1P1", "G0P0", "G1P0", "G0P1"].map(String::from));
    } else {
        for t in &res.tests {
            if let Some(s) = &t.sig
                && let SigExtra::Categorical(c) = &s.extra
            {
                cat_cols = c.columns.clone();
                break;
            }
        }
        head.extend(cat_cols.iter().cloned());
    }
    w.write_record(&head).map_err(werr(path))?;
    for (i, name) in tab.names.iter().enumerate() {
        let mut row = vec![name.clone(), tab.locus[i].to_string()];
        for s in tab.score.iter().take(res.tests.len()) {
            row.push(fnum(s[i]));
        }
        for p in tab.p_value.iter().take(res.tests.len()) {
            row.push(fnum(p[i]));
        }
        if let Some(qv) = &tab.q_value {
            for col in qv {
                row.push(fnum(col[i]));
            }
        }
        if let Some(c) = &tab.counts {
            row.extend([c[i].g1p1, c[i].g0p0, c[i].g1p0, c[i].g0p1].map(|v| v.to_string()));
        } else if !cat_cols.is_empty() {
            let mut vals = vec!["NA".to_string(); cat_cols.len()];
            'found: for t in &res.tests {
                if let Some(s) = &t.sig
                    && let SigExtra::Categorical(c) = &s.extra
                    && let Some(k) = s.locus.iter().position(|&l| l == tab.locus[i])
                {
                    vals = c.rows[k].iter().map(|v| v.to_string()).collect();
                    break 'found;
                }
            }
            row.extend(vals);
        }
        w.write_record(&row).map_err(werr(path))?;
    }
    w.flush().map_err(werr(path))
}

fn write_null(res: &TreeWasResult, path: &Path) -> Result<(), String> {
    let mut w = tsv(path)?;
    let mut head = vec!["index".to_string()];
    head.extend(res.tests.iter().map(|t| t.test.name().to_string()));
    w.write_record(&head).map_err(werr(path))?;
    for i in 0..res.n_snps_sim {
        let mut row = vec![(i + 1).to_string()];
        row.extend(res.tests.iter().map(|t| fnum(t.corr_sim[i])));
        w.write_record(&row).map_err(werr(path))?;
    }
    w.flush().map_err(werr(path))
}

/// File-name safe version of a pair name (anything outside `[A-Za-z0-9._-]`
/// becomes `_`); the original labels are in `summary.json`.
fn safe_name(s: &str) -> String {
    s.chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-') {
                c
            } else {
                '_'
            }
        })
        .collect()
}

fn write_pairwise(res: &TreeWasResult, out: &OutPaths) -> Result<Vec<PathBuf>, String> {
    let mut files = Vec::new();
    let Some(pw) = &res.pairwise else {
        return Ok(files);
    };
    for (k, p) in pw.pairs.iter().enumerate() {
        let path = out.file(&pairwise_file(k, &p.name));
        let mut w = tsv(&path)?;
        let mut head = vec![
            "locus".to_string(),
            "index".to_string(),
            "pw.sig".to_string(),
        ];
        for t in &p.tests {
            head.push(format!("{}.score", t.test.name()));
            head.push(format!("{}.p_value", t.test.name()));
            if t.q_vals.is_some() {
                head.push(format!("{}.q_value", t.test.name()));
            }
            head.push(format!("{}.significant", t.test.name()));
        }
        head.extend(p.counts.columns.iter().cloned());
        w.write_record(&head).map_err(werr(&path))?;
        for i in 0..p.loci.len() {
            let mut row = vec![
                p.locus_names[i].clone(),
                p.loci[i].to_string(),
                p.pw_sig[i].to_string(),
            ];
            for t in &p.tests {
                row.push(fnum(t.corr_dat[i]));
                row.push(fnum(t.p_vals[i]));
                if let Some(q) = &t.q_vals {
                    row.push(fnum(q[i]));
                }
                row.push(u8::from(t.sig_indices.contains(&i)).to_string());
            }
            row.extend(p.counts.rows[i].iter().map(|v| v.to_string()));
            w.write_record(&row).map_err(werr(&path))?;
        }
        w.flush().map_err(werr(&path))?;
        files.push(path);
    }
    Ok(files)
}

fn pairwise_file(k: usize, name: &str) -> String {
    format!("pairwise.{}.{}.tsv", k + 1, safe_name(name))
}

fn kind_name(k: PhenKind) -> &'static str {
    match k {
        PhenKind::Binary => "binary",
        PhenKind::Discrete => "discrete",
        PhenKind::Continuous => "continuous",
        PhenKind::Categorical => "categorical",
    }
}

fn summary(
    a: &RunArgs,
    res: &TreeWasResult,
    files: &[PathBuf],
    skipped: &[String],
) -> serde_json::Value {
    let tests: serde_json::Map<String, serde_json::Value> = res
        .tests
        .iter()
        .map(|t| {
            let n_sig = t.sig.as_ref().map_or(0, |s| s.locus.len());
            (
                t.test.name().to_string(),
                json!({
                    "threshold": t.threshold,
                    "min_p_value": t.min_p,
                    "n_significant": n_sig,
                    "n_nan_null_scores": t.n_nan_sim,
                    "significant_loci": t.sig.as_ref().map(|s| s.names.clone()).unwrap_or_default(),
                }),
            )
        })
        .collect();
    // an array, in R's combn order
    let pairwise = res.pairwise.as_ref().map(|pw| {
        pw.pairs
            .iter()
            .enumerate()
            .map(|(k, p)| {
                let t: serde_json::Map<String, serde_json::Value> = p
                    .tests
                    .iter()
                    .map(|t| {
                        (
                            t.test.name().to_string(),
                            json!({"threshold": t.threshold, "significant_loci": t.sig_names}),
                        )
                    })
                    .collect();
                json!({"index": k + 1, "name": p.name, "levels": p.levels,
                       "file": pairwise_file(k, &p.name), "tests": t})
            })
            .collect::<Vec<_>>()
    });
    let n_subs = match &res.n_subs {
        NSubs::Poisson(m) => json!({"poisson_mean": m}),
        NSubs::Distribution { names, counts } => {
            // counts are whole numbers unless the user supplied weights
            let counts: Vec<serde_json::Value> = counts
                .iter()
                .map(|&c| {
                    if c.fract() == 0.0 && c.abs() < 9e15 {
                        json!(c as i64)
                    } else {
                        json!(c)
                    }
                })
                .collect();
            json!({"names": names, "counts": counts})
        }
    };
    json!({
        "version": treewas::VERSION,
        "settings": {
            "seed": res.seed,
            "seed_given": a.seed.is_some(),
            "mode": format!("{:?}", res.mode),
            "phen_transform": format!("{:?}", a.phen_transform).to_lowercase(),
            "tests": res.tests.iter().map(|t| t.test.name()).collect::<Vec<_>>(),
            "p_value": a.p_value,
            "p_value_correct": format!("{:?}", a.p_value_correct).to_lowercase(),
            "p_value_by": format!("{:?}", a.p_value_by).to_lowercase(),
            "snps_reconstruction": format!("{:?}", a.snps_reconstruction).to_lowercase(),
            "snps_sim_reconstruction": format!("{:?}", a.snps_sim_reconstruction).to_lowercase(),
            "phen_reconstruction": format!("{:?}", a.phen_reconstruction).to_lowercase(),
            "correct_prop": a.correct_prop,
            "na_rm": !a.no_na_rm,
            "poly_threshold": a.poly_threshold,
            "threads": a.threads,
        },
        "data": {
            "n_individuals": res.snps.n_rows(),
            "n_loci": res.snps.n_cols(),
            "n_loci_simulated": res.n_snps_sim,
            "phenotype_kind": kind_name(res.phen_kind),
            "removed_individuals": res.removed_individuals.iter()
                .map(|r| json!({"id": r.id, "reason": r.reason})).collect::<Vec<_>>(),
            "removed_loci": res.removed_loci.iter()
                .map(|r| json!({"id": r.id, "n_na": r.n_na, "reason": r.reason})).collect::<Vec<_>>(),
            "n_subs": n_subs,
        },
        "tests": tests,
        "combined_significant_loci": res.combined,
        "pairwise": pairwise,
        "warnings": res.warnings,
        "notices": res.notices,
        "skipped_outputs": skipped,
        "files": files.iter().filter_map(|f| f.file_name()).map(|f| f.to_string_lossy().to_string()).collect::<Vec<_>>(),
    })
}

fn run(a: RunArgs) -> Result<(), String> {
    let t0 = std::time::Instant::now();
    // one pool for reading and the analysis (the pipeline is given
    // `threads: None` and runs in this global pool)
    if let Some(n) = a.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()
            .map_err(|e| format!("cannot build thread pool: {e}"))?;
    }
    let opts = build_options(&a)?;
    let out =
        OutPaths::new(&a.out).map_err(|e| format!("cannot create {}: {e}", a.out.display()))?;
    log::info!("reading input");
    let snps = read_snp_matrix(
        &a.snps,
        &SnpReadOptions {
            transpose: a.transpose,
            id_column: a.snps_id_column.as_deref().map(parse_selector),
            ..Default::default()
        },
    )
    .map_err(|e| format!("{}: {e}", a.snps.display()))?;
    let phen = read_phenotype(
        &a.phen,
        &PhenotypeReadOptions {
            column: a.phen_column.as_deref().map(parse_selector),
            id_column: a.phen_id_column.as_deref().map(parse_selector),
            ..Default::default()
        },
    )
    .map_err(|e| format!("{}: {e}", a.phen.display()))?;
    let tree = read_tree(&a.tree).map_err(|e| format!("{}: {e}", a.tree.display()))?;
    log::info!(
        "{} individuals x {} loci, {} tree tips",
        snps.n_rows(),
        snps.n_cols(),
        tree.n_tips
    );
    let t_read = t0.elapsed().as_secs_f64();

    let res = treewas::pipeline::treewas(snps, phen, tree, &opts).map_err(|e| e.to_string())?;
    for w in &res.warnings {
        log::warn!("{w}");
    }
    for n in &res.notices {
        log::info!("{n}");
    }

    // the main results first; a failure in an optional output must not lose them
    let mut files = Vec::new();
    let mut skipped: Vec<String> = Vec::new();
    let mut put = |name: &str, f: &dyn Fn(&Path) -> Result<(), String>| -> Result<(), String> {
        let p = out.file(name);
        f(&p)?;
        files.push(p);
        Ok(())
    };
    put("loci.tsv", &|p| write_loci(&res, p))?;
    put("significant.tsv", &|p| write_significant(&res, p))?;
    let mut optional = |name: &str, r: Result<(), String>| {
        if let Err(e) = r {
            log::warn!("{name} not written: {e}");
            skipped.push(format!("{name}: {e}"));
        }
    };
    if let Some(r) = &res.phen_rec {
        optional(
            "phen_rec.tsv",
            put("phen_rec.tsv", &|p| {
                let mut w = tsv(p)?;
                w.write_record(["node", "value"]).map_err(werr(p))?;
                for (n, v) in r.node_names.iter().zip(&r.values) {
                    w.write_record([n.as_str(), &fnum(*v)]).map_err(werr(p))?;
                }
                w.flush().map_err(werr(p))
            }),
        );
    }
    optional(
        "tree.nwk",
        put("tree.nwk", &|p| {
            std::fs::write(p, format!("{}\n", treewas::newick::to_newick(&res.tree)))
                .map_err(werr(p))
        }),
    );
    if a.write_null {
        optional(
            "null_scores.tsv",
            put("null_scores.tsv", &|p| write_null(&res, p)),
        );
    }
    match write_pairwise(&res, &out) {
        Ok(f) => files.extend(f),
        Err(e) => {
            log::warn!("pairwise tables not written: {e}");
            skipped.push(format!("pairwise tables: {e}"));
        }
    }
    let sum_path = out.file("summary.json");
    let doc = summary(&a, &res, &files, &skipped);
    std::fs::write(
        &sum_path,
        serde_json::to_string_pretty(&doc).map_err(|e| e.to_string())?,
    )
    .map_err(werr(&sum_path))?;
    let tm = &res.timings;
    log::info!(
        "timings: read {:.2}s, prepare {:.2}s, n.subs {:.2}s, plan {:.2}s, real {:.2}s, null {:.2}s, significance {:.2}s, pairwise {:.2}s",
        t_read,
        tm.prepare,
        tm.n_subs,
        tm.plan,
        tm.real,
        tm.null,
        tm.significance,
        tm.pairwise
    );
    log::info!("seed {} ({:?} mode)", res.seed, res.mode);

    for t in &res.tests {
        log::info!(
            "{}: threshold {:.4}, {} significant locus/loci",
            t.test.name(),
            t.threshold,
            t.sig.as_ref().map_or(0, |s| s.locus.len())
        );
    }
    log::info!(
        "{} locus/loci significant in at least one test; results in {}  ({:.1}s)",
        res.combined.len(),
        sum_path
            .parent()
            .map_or(".".into(), |p| p.display().to_string()),
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    match cli.command {
        Command::Run(a) => {
            let default = if a.quiet { "warn" } else { "info" };
            env_logger::Builder::from_env(env_logger::Env::default().default_filter_or(default))
                .format_target(false)
                .format_timestamp_secs()
                .init();
            match run(a) {
                Ok(()) => ExitCode::SUCCESS,
                Err(e) => {
                    eprintln!("error: {e}");
                    ExitCode::FAILURE
                }
            }
        }
    }
}
