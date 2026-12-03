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
use treewas::pipeline::{By, Correction, PhenKind, PhenType, TreeWasOptions, TreeWasResult};
use treewas::rstats::SumMode;
use treewas::scores::Test;
use treewas::significance::SigExtra;
use treewas::simulate::NSubs;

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

#[derive(Args, Debug)]
struct RunArgs {
    /// Genotype matrix (TSV/CSV, optionally .gz): individuals in rows, loci in
    /// columns, values 0/1/NA (see --transpose).
    #[arg(long)]
    snps: PathBuf,
    /// Phenotype table (id, value), TSV/CSV.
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
    /// Phenotype column, by header name or 0-based index (multi-column files).
    #[arg(long)]
    phen_column: Option<String>,
    /// Phenotype id column, by header name or 0-based index (default: first).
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
    /// (numbers separated by whitespace/commas: loci with 1, 2, ...
    /// substitutions; a single number is a Poisson mean).  Default: Fitch
    /// parsimony of the real loci.
    #[arg(long)]
    n_subs: Option<PathBuf>,
    /// Nominal significance level.
    #[arg(long, default_value_t = 0.01)]
    p_value: f64,
    /// Multiple-testing correction of the threshold.
    #[arg(long, value_enum, default_value_t = CorrectArg::Bonf)]
    p_value_correct: CorrectArg,
    /// Threshold from quantiles of the null scores or of their density.
    #[arg(long, value_enum, default_value_t = ByArg::Count)]
    p_value_by: ByArg,
    /// Reconstruction of the real loci.
    #[arg(long, value_enum, default_value_t = ReconArg::Parsimony)]
    snps_reconstruction: ReconArg,
    /// Reconstruction of the simulated loci (default: as --snps-reconstruction).
    #[arg(long, value_enum)]
    snps_sim_reconstruction: Option<ReconArg>,
    /// Reconstruction of the phenotype.
    #[arg(long, value_enum, default_value_t = ReconArg::Parsimony)]
    phen_reconstruction: ReconArg,
    /// Marginal-corrected (phi) terminal and subsequent scores.
    #[arg(long)]
    correct_prop: bool,
    /// Keep loci with more than 75 % missing values.
    #[arg(long)]
    no_na_rm: bool,
    /// Random seed (reproducible, and identical to R's `seed`).
    #[arg(long)]
    seed: Option<i32>,
    /// Number of threads (default: all cores).
    #[arg(long)]
    threads: Option<usize>,
    /// Reproduce R wherever the default deviates (bugs fixed in this port).
    #[arg(long)]
    strict_r: bool,
    /// Reconstruct simulated loci like real ones (keep fractional states at
    /// ambiguous nodes, which R only does for the real loci).
    #[arg(long)]
    consistent_ambiguity: bool,
    /// Emulate R's treatment of logical/character genotype input (real loci
    /// reconstructed like simulated ones; see --consistent-ambiguity).
    #[arg(long)]
    logical_input: bool,
    /// Keep the numeric phenotype values for >2 levels (R analyses their ranks).
    #[arg(long)]
    keep_numeric_phen: bool,
    /// Skip the pairwise post-hoc tests of categorical phenotypes.
    #[arg(long)]
    no_pairwise: bool,
    /// Summation mode: `r80` emulates R's 80-bit sums bit-exactly (slower).
    #[arg(long, value_enum, default_value_t = SumArg::Fast)]
    sum_mode: SumArg,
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

fn read_n_subs(path: &Path) -> Result<NSubs, String> {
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
        1 => Ok(NSubs::Poisson(nums[0])),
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
        n_subs: a.n_subs.as_deref().map(read_n_subs).transpose()?,
        n_snps_sim: a.n_snps_sim,
        tests,
        correct_prop: a.correct_prop,
        snps_reconstruction: recon(a.snps_reconstruction),
        snps_sim_reconstruction: recon(a.snps_sim_reconstruction.unwrap_or(a.snps_reconstruction)),
        phen_reconstruction: recon(a.phen_reconstruction),
        na_rm: !a.no_na_rm,
        p_value: a.p_value,
        p_value_correct: match a.p_value_correct {
            CorrectArg::Bonf => Correction::Bonferroni,
            CorrectArg::Fdr => Correction::Fdr,
            CorrectArg::None => Correction::None,
        },
        p_value_by: match a.p_value_by {
            ByArg::Count => By::Count,
            ByArg::Density => By::Density,
        },
        seed: a.seed,
        strict_r: a.strict_r,
        consistent_ambiguity: a.consistent_ambiguity,
        logical_input: a.logical_input,
        keep_numeric_phen_values: a.keep_numeric_phen,
        pairwise: !a.no_pairwise,
        sum_mode: match a.sum_mode {
            SumArg::Fast => SumMode::Fast,
            SumArg::R80 => SumMode::R80,
        },
        threads: a.threads,
        keep_pairwise_null: a.write_null,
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
        head.push(format!("{n}.significant"));
    }
    head.push("significant_any".into());
    w.write_record(&head).map_err(werr(path))?;
    for (j, name) in res.snps.col_names().iter().enumerate() {
        let mut row = vec![name.clone(), (j + 1).to_string()];
        let mut any = false;
        for t in &res.tests {
            let s = t.corr_dat[j];
            let sig = s.abs() > t.threshold;
            any |= sig;
            row.push(fnum(s));
            row.push(fnum(t.p_vals[j]));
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
        for t in 0..res.tests.len() {
            row.push(fnum(tab.score[t][i]));
        }
        for t in 0..res.tests.len() {
            row.push(fnum(tab.p_value[t][i]));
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

fn write_pairwise(res: &TreeWasResult, out: &OutPaths) -> Result<Vec<PathBuf>, String> {
    let mut files = Vec::new();
    let Some(pw) = &res.pairwise else {
        return Ok(files);
    };
    for p in &pw.pairs {
        let path = out.file(&format!("pairwise.{}.tsv", p.name));
        let mut w = tsv(&path)?;
        let mut head = vec![
            "locus".to_string(),
            "index".to_string(),
            "pw.sig".to_string(),
        ];
        for t in &p.tests {
            head.push(format!("{}.score", t.test.name()));
            head.push(format!("{}.p_value", t.test.name()));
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

fn kind_name(k: PhenKind) -> &'static str {
    match k {
        PhenKind::Binary => "binary",
        PhenKind::Discrete => "discrete",
        PhenKind::Continuous => "continuous",
        PhenKind::Categorical => "categorical",
    }
}

fn summary(a: &RunArgs, res: &TreeWasResult, files: &[PathBuf], t_read: f64) -> serde_json::Value {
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
    let pairwise = res.pairwise.as_ref().map(|pw| {
        pw.pairs
            .iter()
            .map(|p| {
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
                (p.name.clone(), serde_json::Value::Object(t))
            })
            .collect::<serde_json::Map<_, _>>()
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
    let tm = &res.timings;
    json!({
        "version": treewas::VERSION,
        "settings": {
            "seed": a.seed,
            "tests": res.tests.iter().map(|t| t.test.name()).collect::<Vec<_>>(),
            "p_value": a.p_value,
            "p_value_correct": format!("{:?}", a.p_value_correct).to_lowercase(),
            "p_value_by": format!("{:?}", a.p_value_by).to_lowercase(),
            "snps_reconstruction": format!("{:?}", a.snps_reconstruction).to_lowercase(),
            "snps_sim_reconstruction": format!("{:?}", a.snps_sim_reconstruction.unwrap_or(a.snps_reconstruction)).to_lowercase(),
            "phen_reconstruction": format!("{:?}", a.phen_reconstruction).to_lowercase(),
            "correct_prop": a.correct_prop,
            "na_rm": !a.no_na_rm,
            "strict_r": a.strict_r,
            "consistent_ambiguity": a.consistent_ambiguity,
            "logical_input": a.logical_input,
            "keep_numeric_phen": a.keep_numeric_phen,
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
        "timings_seconds": {
            "read_input": t_read, "prepare": tm.prepare, "n_subs": tm.n_subs, "plan": tm.plan,
            "real": tm.real, "null": tm.null, "significance": tm.significance,
            "pairwise": tm.pairwise, "total": tm.total,
        },
        "files": files.iter().filter_map(|f| f.file_name()).map(|f| f.to_string_lossy().to_string()).collect::<Vec<_>>(),
    })
}

fn run(a: RunArgs) -> Result<(), String> {
    let t0 = std::time::Instant::now();
    let opts = build_options(&a)?;
    let out =
        OutPaths::new(&a.out).map_err(|e| format!("cannot create {}: {e}", a.out.display()))?;
    log::info!("reading input");
    let snps = read_snp_matrix(
        &a.snps,
        &SnpReadOptions {
            transpose: a.transpose,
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

    let mut files = Vec::new();
    let mut put = |name: &str, f: &dyn Fn(&Path) -> Result<(), String>| -> Result<(), String> {
        let p = out.file(name);
        f(&p)?;
        files.push(p);
        Ok(())
    };
    put("loci.tsv", &|p| write_loci(&res, p))?;
    put("significant.tsv", &|p| write_significant(&res, p))?;
    if let Some(r) = &res.phen_rec {
        put("phen_rec.tsv", &|p| {
            let mut w = tsv(p)?;
            w.write_record(["node", "value"]).map_err(werr(p))?;
            for (n, v) in r.node_names.iter().zip(&r.values) {
                w.write_record([n.as_str(), &fnum(*v)]).map_err(werr(p))?;
            }
            w.flush().map_err(werr(p))
        })?;
    }
    put("tree.nwk", &|p| {
        std::fs::write(p, format!("{};\n", treewas::newick::to_newick(&res.tree))).map_err(werr(p))
    })?;
    if a.write_null {
        put("null_scores.tsv", &|p| write_null(&res, p))?;
    }
    files.extend(write_pairwise(&res, &out)?);
    let sum_path = out.file("summary.json");
    let doc = summary(&a, &res, &files, t_read);
    std::fs::write(
        &sum_path,
        serde_json::to_string_pretty(&doc).map_err(|e| e.to_string())?,
    )
    .map_err(werr(&sum_path))?;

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
