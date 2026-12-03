//! End-to-end validation of `treewas::pipeline::treewas` against the golden
//! fixtures of the R package: the full driver is run from the INPUT files in
//! `validation/datasets/<name>/` (through the `io` readers) with the options
//! recorded in each fixture's `meta.json`, and every stage the fixtures store
//! is compared.
//!
//! `Mode::ReferenceR` is compared with `fixtures/pipeline_reference` (falling
//! back to the upstream file where the two are identical), `Mode::UpstreamR`
//! with `fixtures/pipeline`.  Run with `--nocapture` to see the report.

mod common;

use common::*;
use serde_json::Value;
use std::path::{Path, PathBuf};
use treewas::asr::AsrType;
use treewas::data::SnpMatrix;
use treewas::io::*;
use treewas::pipeline::*;
use treewas::significance::SigExtra;
use treewas::simulate::NSubs;

fn dataset_dir(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../validation/datasets")
        .join(name)
}

/// What upstream R's fixture allows for [`Mode::UpstreamR`].
#[derive(Clone, Copy, PartialEq, Debug)]
enum Up {
    /// Everything compared matches upstream R.
    Exact,
    /// Upstream R fails on this input (`error.json`): so must `UpstreamR`.
    Error,
    /// Null-dependent stages are not compared (upstream R's simulation is
    /// invalid there); only the real-locus scores are.
    Partial,
}

struct Case {
    /// fixture path relative to `fixtures/pipeline`
    fixture: &'static str,
    dataset: &'static str,
    up: Up,
}

/// `ReferenceR` must match the reference-R fixtures exactly for every case.
const CASES: &[Case] = &[
    Case {
        fixture: "small_binary",
        dataset: "small_binary",
        up: Up::Exact,
    },
    Case {
        fixture: "small_binary/variants/phen_ml",
        dataset: "small_binary",
        up: Up::Exact,
    },
    Case {
        fixture: "small_binary/variants/snps_ml",
        dataset: "small_binary",
        up: Up::Exact,
    },
    Case {
        fixture: "small_binary/variants/nsubs_single",
        dataset: "small_binary",
        up: Up::Exact,
    },
    Case {
        fixture: "small_na",
        dataset: "small_na",
        up: Up::Exact,
    },
    Case {
        fixture: "unrooted_multi",
        dataset: "unrooted_multi",
        up: Up::Exact,
    },
    Case {
        fixture: "unrooted_multi/variants/n_subs_user",
        dataset: "unrooted_multi",
        up: Up::Exact,
    },
    Case {
        fixture: "continuous",
        dataset: "continuous",
        up: Up::Exact,
    },
    Case {
        fixture: "continuous/variants/phen_ml",
        dataset: "continuous",
        up: Up::Exact,
    },
    Case {
        fixture: "continuous/variants/phen_parsimony",
        dataset: "continuous",
        up: Up::Exact,
    },
    Case {
        fixture: "continuous/variants/ranked_input",
        dataset: "continuous",
        up: Up::Exact,
    },
    Case {
        fixture: "categorical",
        dataset: "categorical",
        up: Up::Exact,
    },
    Case {
        fixture: "categorical/variants/phen_ml",
        dataset: "categorical",
        up: Up::Exact,
    },
    Case {
        fixture: "categorical/variants/named_loci",
        dataset: "categorical",
        up: Up::Exact,
    },
    Case {
        fixture: "categorical/variants/terminal_only",
        dataset: "categorical",
        up: Up::Exact,
    },
    Case {
        fixture: "discrete_numeric",
        dataset: "discrete_numeric",
        up: Up::Exact,
    },
    Case {
        fixture: "many_subs",
        dataset: "many_subs",
        up: Up::Exact,
    },
    Case {
        fixture: "many_subs/variants/forced_nsubs",
        dataset: "many_subs",
        up: Up::Partial,
    },
    Case {
        fixture: "midpoint_order",
        dataset: "midpoint_order",
        up: Up::Exact,
    },
    Case {
        fixture: "same_na",
        dataset: "same_na",
        up: Up::Exact,
    },
    Case {
        fixture: "monomorphic_cat",
        dataset: "monomorphic_cat",
        up: Up::Error,
    },
    Case {
        fixture: "multifurcating",
        dataset: "multifurcating",
        up: Up::Exact,
    },
    Case {
        fixture: "tiny4",
        dataset: "tiny4",
        up: Up::Exact,
    },
    Case {
        fixture: "tiny3",
        dataset: "tiny3",
        up: Up::Error,
    },
    Case {
        fixture: "cat_one_sig",
        dataset: "cat_one_sig",
        up: Up::Exact,
    },
    Case {
        fixture: "cat_one_sig/variants/numeric_names",
        dataset: "cat_one_sig",
        up: Up::Error,
    },
    Case {
        fixture: "single_locus",
        dataset: "single_locus",
        up: Up::Error,
    },
    Case {
        fixture: "single_locus/variants/ml",
        dataset: "single_locus",
        up: Up::Error,
    },
    Case {
        fixture: "example",
        dataset: "example",
        up: Up::Exact,
    },
];

struct Loaded {
    snps: SnpMatrix,
    phen: treewas::data::Phenotype,
    tree: treewas::tree::Tree,
    opts: TreeWasOptions,
}

fn load(case: &Case, mode: Mode) -> Loaded {
    // the options recorded by the R run of this mode (reference first; upstream R has no meta.json
    // where it fails)
    let fxs = Fx::new(case, true);
    let fx = fixtures_root().join(case.fixture);
    let meta = if mode == Mode::UpstreamR {
        read_json(&fx, "meta.json").or_else(|| fxs.json("meta.json"))
    } else {
        fxs.json("meta.json")
    }
    .unwrap();
    let d = dataset_dir(case.dataset);
    let snps_file = if case.fixture.ends_with("raw_columns") {
        d.join("snps_raw.tsv.gz")
    } else if d.join("snps.tsv.gz").exists() {
        d.join("snps.tsv.gz")
    } else {
        d.join("snps.tsv")
    };
    let mut snps = read_snp_matrix(&snps_file, &SnpReadOptions::default()).unwrap();
    if case.fixture.ends_with("numeric_names") {
        let names: Vec<String> = (1..=snps.n_cols()).map(|i| i.to_string()).collect();
        snps = SnpMatrix::new(snps.row_names().to_vec(), names, snps.as_slice().to_vec()).unwrap();
    }
    if case.fixture.ends_with("named_loci") {
        let names: Vec<String> = (1..=snps.n_cols()).map(|i| format!("L{i:04}")).collect();
        snps = SnpMatrix::new(snps.row_names().to_vec(), names, snps.as_slice().to_vec()).unwrap();
    }
    let phen = read_phenotype(d.join("phen.tsv"), &PhenotypeReadOptions::default()).unwrap();
    let tree = read_tree(d.join("tree.nwk")).unwrap();
    let args = &meta["args_given"];
    let mut opts = TreeWasOptions {
        seed: args["seed"].as_u64(),
        mode,
        keep_pairwise_null: true,
        ..Default::default()
    };
    if let Some(t) = args["test"].as_str() {
        opts.tests = vec![match t {
            "terminal" => treewas::scores::Test::Terminal,
            "simultaneous" => treewas::scores::Test::Simultaneous,
            _ => treewas::scores::Test::Subsequent,
        }];
    }
    if case.fixture.ends_with("ranked_input") {
        opts.phen_transform = PhenTransform::Rank;
    }
    opts.phen_type = match args["phen.type"].as_str() {
        Some("categorical") => Some(PhenType::Categorical),
        Some("discrete") => Some(PhenType::Discrete),
        Some("continuous") => Some(PhenType::Continuous),
        _ => None,
    };
    let asr = |v: &Value| match v.as_str() {
        Some("ML") => Some(AsrType::Ml),
        Some("parsimony") => Some(AsrType::Parsimony),
        _ => None,
    };
    if let Some(t) = asr(&args["phen.reconstruction"]) {
        opts.phen_reconstruction = t;
    }
    if let Some(t) = asr(&args["snps.reconstruction"]) {
        opts.snps_reconstruction = t;
    }
    if let Some(t) = asr(&args["snps.sim.reconstruction"]) {
        opts.snps_sim_reconstruction = t;
    }
    if !args["n.subs"].is_null() {
        // the names of the R vector (gaps in the numbers of substitutions) are in n_subs.json
        let counts = nums(&args["n.subs"]);
        let names = fxs
            .json("n_subs.json")
            .map(|j| {
                strs(&j["n_subs_names"])
                    .iter()
                    .map(|x| x.parse().unwrap())
                    .collect::<Vec<usize>>()
            })
            .filter(|n| n.len() == counts.len());
        opts.n_subs = Some(match names {
            Some(n) => NSubs::from_named(n, counts).unwrap(),
            None => NSubs::from_counts(counts),
        });
    } else if matches!(case.dataset, "unrooted_multi" | "multifurcating") && mode == Mode::UpstreamR
    {
        // R's Fitch score on a multifurcating tree uses an unseeded random
        // multi2di; replay the n.subs R drew
        let ns = read_json(&fx, "n_subs.json").unwrap(); // upstream fixture
        opts.n_subs = Some(NSubs::from_counts(nums(&ns["n_subs_passed_to_snp_sim"])));
    }
    // R's default n.snps.sim is 10 x the input number of loci
    opts.n_snps_sim = Some(snps.n_cols() * 10);
    Loaded {
        snps,
        phen,
        tree,
        opts,
    }
}

#[derive(Default)]
struct Report(Vec<String>);

impl Report {
    fn add(&mut self, s: String) {
        if self.0.len() < 2000 {
            self.0.push(s);
        }
    }
    fn vec(&mut self, what: &str, got: &[f64], want: &[f64], rel: f64) {
        if got.len() != want.len() {
            self.add(format!("{what}: length {} vs {}", got.len(), want.len()));
            return;
        }
        let mut n = 0;
        let mut worst = 0.0f64;
        let mut first = None;
        for (k, (&g, &w)) in got.iter().zip(want).enumerate() {
            let ok = (g.is_nan() && w.is_nan()) || g == w || {
                let d = (g - w).abs();
                d <= rel * w.abs().max(g.abs()) || d <= 1e-15
            };
            if !ok {
                n += 1;
                let d = (g - w).abs() / w.abs().max(1e-300);
                worst = worst.max(d);
                first.get_or_insert((k, g, w));
            }
        }
        if n > 0 {
            self.add(format!(
                "{what}: {n}/{} differ, worst rel {worst:e}, first {:?}",
                got.len(),
                first
            ));
        }
    }
    fn eq<T: PartialEq + std::fmt::Debug>(&mut self, what: &str, got: T, want: T) {
        if got != want {
            self.add(format!("{what}: got {got:?}, want {want:?}"));
        }
    }
}

/// Fixture directories searched in order (the fixed-R directory only holds the
/// files that differ from upstream R's).
struct Fx(Vec<PathBuf>);

impl Fx {
    fn new(case: &Case, fixed: bool) -> Fx {
        let mut v = Vec::new();
        if fixed {
            v.push(
                fixtures_root()
                    .parent()
                    .unwrap()
                    .join("pipeline_reference")
                    .join(case.fixture),
            );
        }
        v.push(fixtures_root().join(case.fixture));
        Fx(v)
    }
    fn json(&self, name: &str) -> Option<Value> {
        self.0.iter().find_map(|d| read_json(d, name))
    }
    fn path(&self, rel: &str) -> PathBuf {
        self.0
            .iter()
            .map(|d| d.join(rel))
            .find(|p| p.exists())
            .unwrap_or_else(|| self.0[0].join(rel))
    }
}

fn compare(case: &Case, up: bool, res: &TreeWasResult, fx: &Fx, rep: &mut Report) {
    let meta = fx.json("meta.json").unwrap();
    let partial = up && case.up == Up::Partial;
    // ---- removals
    let want_ind: Vec<String> = meta["individuals_removed"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v["id"].as_str().unwrap().to_string())
        .collect();
    let mut got_ind: Vec<String> = res
        .removed_individuals
        .iter()
        .map(|r| r.id.clone())
        .collect();
    let mut want_ind_s = want_ind.clone();
    got_ind.sort();
    want_ind_s.sort();
    rep.eq("removed individuals", got_ind, want_ind_s);
    let want_loci: Vec<(String, usize, String)> = meta["loci_removed"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| {
            (
                v["id"].as_str().unwrap().to_string(),
                v["n_na"].as_u64().unwrap() as usize,
                v["reason"].as_str().unwrap().to_string(),
            )
        })
        .collect();
    let got_loci: Vec<(String, usize, String)> = res
        .removed_loci
        .iter()
        .map(|r| (r.id.clone(), r.n_na, r.reason.clone()))
        .collect();
    rep.eq("removed loci", got_loci, want_loci);
    rep.eq(
        "n_snps_sim",
        res.n_snps_sim,
        meta["n_snps_sim"].as_u64().unwrap() as usize,
    );
    // ---- cleaned data
    let want = read_tsv_matrix(&fx.path("snps_clean.tsv.gz")).unwrap();
    rep.eq(
        "snps rows",
        res.snps.row_names().to_vec(),
        want.row_names().to_vec(),
    );
    rep.eq(
        "snps cols",
        res.snps.col_names().to_vec(),
        want.col_names().to_vec(),
    );
    if res.snps.as_slice() != want.as_slice() {
        rep.add("snps_clean values differ".into());
    }
    // ---- tree
    let tj = fx.json("tree.json").unwrap();
    let edge: Vec<[u32; 2]> = tj["edge"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| {
            let r = usizes(r);
            [r[0] as u32 - 1, r[1] as u32 - 1]
        })
        .collect();
    rep.eq("tree edge", res.tree.edge.clone(), edge);
    rep.vec(
        "tree edge_length",
        &res.tree.edge_length,
        &nums(&tj["edge_length"]),
        1e-15,
    );
    rep.eq(
        "tip_label",
        res.tree.tip_label.clone(),
        strs(&tj["tip_label"]),
    );
    rep.eq(
        "node_label",
        res.tree.node_label.clone().unwrap_or_default(),
        strs(&tj["node_label"]),
    );
    // ---- n.subs
    let ns = fx.json("n_subs.json").unwrap();
    if let Some(f) = &res.fitch_counts {
        let want: Vec<u32> = usizes(&ns["fitch_per_locus"])
            .into_iter()
            .map(|v| v as u32)
            .collect();
        if !(up && ns["fitch_uses_random_multi2di"].as_bool().unwrap_or(false)) {
            rep.eq("fitch counts", f.clone(), want);
        }
    }
    if let NSubs::Distribution { counts, .. } = &res.n_subs {
        rep.vec(
            "n_subs",
            counts,
            &nums(&ns["n_subs_passed_to_snp_sim"]),
            0.0,
        );
    }
    // ---- phenotype
    let pc = fx.json("phen_clean.json").unwrap();
    rep.eq("phen names", res.tree.tip_label.clone(), strs(&pc["names"]));
    rep.vec("phen values", &res.phen, &nums(&pc["values"]), 0.0);
    if let Some(pr) = &res.phen_rec {
        let want = fx.json("phen_rec.json").unwrap();
        rep.vec("phen_rec", &pr.values, &nums(&want["values"]), 1e-14);
    }
    // ---- scores
    let sc = fx.json("scores.json").unwrap();
    let sig = fx.json("sig.json").unwrap();
    for t in &res.tests {
        let n = t.test.name();
        rep.vec(
            &format!("{n} corr_dat"),
            &t.corr_dat,
            &nums(&sc[n]["corr_dat"]),
            1e-12,
        );
        if !partial {
            rep.vec(
                &format!("{n} corr_sim"),
                &t.corr_sim,
                &nums(&sc[n]["corr_sim"]),
                1e-12,
            );
            rep.vec(
                &format!("{n} threshold"),
                &[t.threshold],
                &[num(&sig[n]["sig_thresh"])],
                1e-12,
            );
            rep.vec(
                &format!("{n} p_vals"),
                &t.p_vals,
                &nums(&sig[n]["p_vals"]),
                1e-9,
            );
            rep.vec(
                &format!("{n} min_p"),
                &[t.min_p],
                &[num(&sig[n]["min_p_value"])],
                1e-15,
            );
            // table
            let ss = &sig[n]["sig_snps"];
            match (&t.sig, ss.get("table")) {
                (None, None) => {}
                (Some(tab), Some(rows)) => {
                    let rows = rows.as_array().unwrap();
                    rep.eq(
                        &format!("{n} sig names"),
                        tab.names.clone(),
                        strs(&ss["names"]),
                    );
                    rep.eq(&format!("{n} sig count"), tab.locus.len(), rows.len());
                    if tab.locus.len() == rows.len() {
                        for (k, r) in rows.iter().enumerate() {
                            rep.eq(
                                &format!("{n} locus {k}"),
                                tab.locus[k],
                                r["SNP.locus"].as_u64().unwrap() as usize,
                            );
                            rep.vec(
                                &format!("{n} p.value {k}"),
                                &[tab.p_value[k]],
                                &[num(&r["p.value"])],
                                1e-9,
                            );
                            rep.vec(
                                &format!("{n} score {k}"),
                                &[tab.score[k]],
                                &[num(&r["score"])],
                                1e-12,
                            );
                            match &tab.extra {
                                SigExtra::Binary(c) => {
                                    let w = [
                                        r["G1P1"].as_u64().unwrap(),
                                        r["G0P0"].as_u64().unwrap(),
                                        r["G1P0"].as_u64().unwrap(),
                                        r["G0P1"].as_u64().unwrap(),
                                    ];
                                    rep.eq(
                                        &format!("{n} counts {k}"),
                                        [
                                            c[k].g1p1 as u64,
                                            c[k].g0p0 as u64,
                                            c[k].g1p0 as u64,
                                            c[k].g0p1 as u64,
                                        ],
                                        w,
                                    );
                                }
                                SigExtra::Categorical(c) => {
                                    for (ci, col) in c.columns.iter().enumerate() {
                                        if let Some(v) = r.get(col).and_then(|v| v.as_u64()) {
                                            rep.eq(
                                                &format!("{n} {col} {k}"),
                                                c.rows[k][ci] as u64,
                                                v,
                                            );
                                        } else {
                                            rep.add(format!("{n}: fixture lacks column {col}"));
                                        }
                                    }
                                }
                                SigExtra::None => {}
                            }
                        }
                    }
                }
                (a, b) => rep.add(format!(
                    "{n} sig table presence: got {} want {}",
                    a.is_some(),
                    b.is_some()
                )),
            }
        }
    }
    if !partial {
        let want_comb: Vec<String> = match sig["treeWAS.combined"]["combined"].as_array() {
            Some(a) => a.iter().map(|x| x.as_str().unwrap().to_string()).collect(),
            None => vec![],
        };
        rep.eq("combined", res.combined.clone(), want_comb);
    }
    // ---- pairwise
    if let Some(pw) = fx.json("pairwise.json") {
        if pw.get("pairs").is_none() {
            if res.pairwise.is_some() {
                rep.add("pairwise: R skipped the step, we ran it".into());
            }
        } else if let Some(got) = &res.pairwise {
            let want_pairs = strs(&pw["pairs"]);
            let got_pairs: Vec<String> = got.pairs.iter().map(|p| p.name.clone()).collect();
            rep.eq("pair names", got_pairs, want_pairs);
            for p in &got.pairs {
                let Some(wt) = pw["tests"].get(&p.name) else {
                    continue;
                };
                for t in &p.tests {
                    let w = &wt[t.test.name()];
                    let n = format!("pair {} {}", p.name, t.test.name());
                    rep.vec(
                        &format!("{n} corr_dat"),
                        &t.corr_dat,
                        &nums(&w["corr_dat"]),
                        1e-12,
                    );
                    if let Some(cs) = &t.corr_sim {
                        rep.vec(&format!("{n} corr_sim"), cs, &nums(&w["corr_sim"]), 1e-12);
                    }
                    rep.vec(
                        &format!("{n} thresh"),
                        &[t.threshold],
                        &[num(&w["sig_thresh"])],
                        1e-12,
                    );
                    rep.vec(&format!("{n} p_vals"), &t.p_vals, &nums(&w["p_vals"]), 1e-9);
                }
                let comb = &pw["combined"][&p.name];
                let rows = comb["rows"].as_array().unwrap();
                rep.eq(&format!("pair {} nrows", p.name), p.loci.len(), rows.len());
                if p.loci.len() == rows.len() {
                    for (k, r) in rows.iter().enumerate() {
                        rep.eq(
                            &format!("pair {} locus {k}", p.name),
                            p.loci[k],
                            r["SNP.locus"].as_u64().unwrap() as usize,
                        );
                        rep.eq(
                            &format!("pair {} pw.sig {k}", p.name),
                            p.pw_sig[k] as u64,
                            r["pw.sig"].as_u64().unwrap(),
                        );
                        for (ci, col) in p.counts.columns.iter().enumerate() {
                            rep.eq(
                                &format!("pair {} {col} {k}", p.name),
                                p.counts.rows[k][ci] as u64,
                                r[col].as_u64().unwrap_or(u64::MAX),
                            );
                        }
                    }
                }
            }
        } else {
            rep.add("pairwise: fixture has results, we have none".into());
        }
    }
}

fn run_case(case: &Case, mode: Mode) -> Option<Report> {
    let up = mode == Mode::UpstreamR;
    let l = load(case, mode);
    let res = treewas(l.snps, l.phen, l.tree, &l.opts);
    if up && case.up == Up::Error {
        assert!(
            res.is_err(),
            "{}: upstream R fails, so must UpstreamR",
            case.fixture
        );
        return None;
    }
    let res = res.unwrap_or_else(|e| panic!("{} ({mode:?}): {e}", case.fixture));
    let mut rep = Report::default();
    compare(case, up, &res, &Fx::new(case, !up), &mut rep);
    Some(rep)
}

fn run_cases(filter: impl Fn(&Case) -> bool) {
    let mut failed = Vec::new();
    for case in CASES.iter().filter(|c| filter(c)) {
        for mode in [Mode::ReferenceR, Mode::UpstreamR] {
            let t = std::time::Instant::now();
            let Some(rep) = run_case(case, mode) else {
                eprintln!(
                    "{:45} {:12?} (R fails: error reproduced)",
                    case.fixture, mode
                );
                continue;
            };
            eprintln!(
                "{:45} {:12?} {:6.1}s  {} mismatch(es)",
                case.fixture,
                mode,
                t.elapsed().as_secs_f64(),
                rep.0.len()
            );
            for m in rep.0.iter().take(25) {
                eprintln!("      {m}");
            }
            if !rep.0.is_empty() {
                failed.push(format!("{} ({mode:?})", case.fixture));
            }
        }
    }
    assert!(failed.is_empty(), "unexpected mismatches: {failed:?}");
}

#[test]
fn pipeline_small_datasets() {
    run_cases(|c| c.dataset != "example");
}

#[test]
fn pipeline_example() {
    run_cases(|c| c.dataset == "example");
}

/// With R's 80-bit sum mode (the default of the R modes) every score of every
/// case must be bit-identical to R's (reference R for `ReferenceR`, upstream
/// R for `UpstreamR`); the reconstruction based scores of a continuous
/// phenotype are excluded (see below).
#[test]
fn pipeline_scores_bit_identical_in_r80_mode() {
    let mut total = 0usize;
    let mut diff = Vec::new();
    for case in CASES {
        for mode in [Mode::ReferenceR, Mode::UpstreamR] {
            let up = mode == Mode::UpstreamR;
            if up && case.up != Up::Exact {
                continue;
            }
            let l = load(case, mode);
            let res = treewas(l.snps, l.phen, l.tree, &l.opts).unwrap();
            let sc = Fx::new(case, !up).json("scores.json").unwrap();
            for t in &res.tests {
                let n = t.test.name();
                // `fast_anc` is an equivalent but not bit-identical algorithm
                // (~1e-15 relative), which carries over to scores that use the
                // reconstruction of a continuous phenotype
                if case.dataset == "continuous" && t.test != treewas::scores::Test::Terminal {
                    continue;
                }
                for (what, got, want) in [
                    ("corr_dat", &t.corr_dat, nums(&sc[n]["corr_dat"])),
                    ("corr_sim", &t.corr_sim, nums(&sc[n]["corr_sim"])),
                ] {
                    for (k, (&g, &w)) in got.iter().zip(&want).enumerate() {
                        total += 1;
                        if !(g.to_bits() == w.to_bits() || (g.is_nan() && w.is_nan()) || g == w) {
                            diff.push(format!(
                                "{} {mode:?} {n} {what} #{k}: {g:e} vs {w:e}",
                                case.fixture
                            ));
                        }
                    }
                }
            }
        }
    }
    eprintln!(
        "R80: {total} scores compared, {} not bit-identical",
        diff.len()
    );
    for d in diff.iter().take(10) {
        eprintln!("   {d}");
    }
    assert!(diff.is_empty());
}

/// The matrices returned with `keep_simulated` / `keep_reconstruction` (which
/// the streaming engine builds chunk by chunk) equal R's stored matrices.
#[test]
fn pipeline_kept_matrices_match_fixtures() {
    for case in CASES.iter().filter(|c| c.dataset != "example") {
        for mode in [Mode::ReferenceR, Mode::UpstreamR] {
            let up = mode == Mode::UpstreamR;
            if up && case.up != Up::Exact {
                continue;
            }
            let mut l = load(case, mode);
            l.opts.keep_simulated = true;
            l.opts.keep_reconstruction = true;
            let has_rec = l.opts.tests.iter().any(|t| t.uses_reconstruction());
            let res = treewas(l.snps, l.phen, l.tree, &l.opts).unwrap();
            let fx = Fx::new(case, !up);
            let want_sim = read_tsv_matrix(&fx.path("sim/snps_sim.tsv.gz")).unwrap();
            let want_sim = want_sim
                .select_rows_by_label(res.tree.tip_label.as_slice())
                .unwrap();
            let got_sim = res.snps_sim.as_ref().unwrap();
            assert_eq!(
                got_sim.as_slice(),
                want_sim.as_slice(),
                "{} {mode:?}: simulated tips",
                case.fixture
            );
            if !has_rec {
                continue;
            }
            let check = |what: &str, got: &treewas::asr::RecMatrix, path: &str| {
                let Some(want) = read_tsv_geno(&fx.path(path)) else {
                    return;
                };
                let w: Vec<f64> = match want {
                    Geno::Bin(m) => m
                        .as_slice()
                        .iter()
                        .map(|&v| if v == 2 { f64::NAN } else { v as f64 })
                        .collect(),
                    Geno::Frac { data, .. } => data,
                };
                assert_eq!(got.data.len(), w.len(), "{} {what}", case.fixture);
                for (k, (&g, &x)) in got.data.iter().zip(&w).enumerate() {
                    assert!(
                        (g.is_nan() && x.is_nan()) || (g - x).abs() <= 1e-15,
                        "{} {mode:?} {what} #{k}: {g} vs {x}",
                        case.fixture
                    );
                }
            };
            check(
                "snps_rec",
                res.snps_rec.as_ref().unwrap(),
                "snps_rec.tsv.gz",
            );
            check(
                "snps_sim_rec",
                res.snps_sim_rec.as_ref().unwrap(),
                "sim/snps_sim_rec.tsv.gz",
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Native mode
// ---------------------------------------------------------------------------

/// Same simulated loci, different mode: the draws of `ReferenceR` are fed
/// through the Native downstream computations (plain summation, Monte-Carlo
/// p-values).  Every score, threshold and significant set must equal reference
/// R's (to floating-point tolerance), and the p-values must be the documented
/// Monte-Carlo p-values of reference R's null scores.
#[test]
fn native_downstream_equals_reference_r_given_the_same_draws() {
    for case in CASES.iter().filter(|c| c.up != Up::Partial) {
        let lr = load(case, Mode::ReferenceR);
        let reference = treewas(lr.snps, lr.phen, lr.tree, &lr.opts).unwrap();
        let mut ln = load(case, Mode::Native);
        ln.opts.seed = Some(1);
        let native = treewas_with_simulation(
            ln.snps,
            ln.phen,
            ln.tree,
            &ln.opts,
            reference.simulation.clone(),
        )
        .unwrap();
        let mut rep = Report::default();
        let sig = Fx::new(case, true).json("sig.json");
        for (n, r) in native.tests.iter().zip(&reference.tests) {
            let w = format!("{} {}", case.fixture, n.test.name());
            rep.vec(&format!("{w} corr_dat"), &n.corr_dat, &r.corr_dat, 1e-11);
            rep.vec(&format!("{w} corr_sim"), &n.corr_sim, &r.corr_sim, 1e-11);
            rep.vec(
                &format!("{w} threshold"),
                &[n.threshold],
                &[r.threshold],
                1e-11,
            );
            let names =
                |t: &TestResult| t.sig.as_ref().map(|s| s.names.clone()).unwrap_or_default();
            rep.eq(&format!("{w} significant set"), names(n), names(r));
            // Monte-Carlo p-values from the null scores
            let scale = r
                .corr_sim
                .iter()
                .fold(0.0f64, |m, v| if v.is_nan() { m } else { m.max(v.abs()) });
            let tol = 1e-10 * scale;
            let nn = r.corr_sim.iter().filter(|v| !v.is_nan()).count() as f64;
            for (j, &d) in r.corr_dat.iter().enumerate() {
                let want = if d.is_nan() {
                    f64::NAN
                } else {
                    let ge = r
                        .corr_sim
                        .iter()
                        .filter(|v| !v.is_nan() && v.abs() >= d.abs() - tol)
                        .count();
                    (1 + ge) as f64 / (nn + 1.0)
                };
                let got = n.p_vals[j];
                assert!(
                    (got.is_nan() && want.is_nan()) || (got - want).abs() < 1e-12,
                    "{w} p-value of locus {j}: {got} vs {want}"
                );
                assert!(
                    got.is_nan() || got > 0.0,
                    "{w}: Monte-Carlo p-values are never 0"
                );
            }
            let _ = &sig;
        }
        assert_eq!(
            native.combined, reference.combined,
            "{} combined",
            case.fixture
        );
        assert!(rep.0.is_empty(), "{}: {:?}", case.fixture, rep.0);
    }
}

fn ks_two_sample(a: &mut [f64], b: &mut [f64]) -> f64 {
    a.sort_by(|x, y| x.total_cmp(y));
    b.sort_by(|x, y| x.total_cmp(y));
    let (na, nb) = (a.len() as f64, b.len() as f64);
    let mut d = 0.0f64;
    let mut vals: Vec<f64> = a.iter().chain(b.iter()).copied().collect();
    vals.sort_by(|x, y| x.total_cmp(y));
    vals.dedup();
    for v in vals {
        let fa = a.partition_point(|&x| x <= v) as f64 / na;
        let fb = b.partition_point(|&x| x <= v) as f64 / nb;
        d = d.max((fa - fb).abs());
    }
    d
}

/// The Native generator's null score distributions are statistically
/// indistinguishable from ReferenceR's (two-sample Kolmogorov-Smirnov test of
/// the pooled |null scores| over fixed seeds, alpha = 0.001), and the
/// thresholds agree within their Monte-Carlo spread.
fn native_null_matches_reference(datasets: &[&str], seeds: u64) {
    for &ds in datasets {
        let case = CASES.iter().find(|c| c.fixture == ds).unwrap();
        let mut pooled: Vec<(Vec<f64>, Vec<f64>)> = vec![(vec![], vec![]); 3];
        let mut thr: Vec<(Vec<f64>, Vec<f64>)> = vec![(vec![], vec![]); 3];
        for seed in 1..=seeds {
            for mode in [Mode::ReferenceR, Mode::Native] {
                let mut l = load(case, mode);
                l.opts.seed = Some(seed);
                l.opts.pairwise = false;
                let r = treewas(l.snps, l.phen, l.tree, &l.opts).unwrap();
                for (k, t) in r.tests.iter().enumerate() {
                    let v = t.corr_sim.iter().filter(|x| !x.is_nan()).map(|x| x.abs());
                    if mode == Mode::ReferenceR {
                        pooled[k].0.extend(v);
                        thr[k].0.push(t.threshold);
                    } else {
                        pooled[k].1.extend(v);
                        thr[k].1.push(t.threshold);
                    }
                }
            }
        }
        for k in 0..3 {
            let (mut a, mut b) = (pooled[k].0.clone(), pooled[k].1.clone());
            let crit = 1.95 * ((a.len() + b.len()) as f64 / (a.len() * b.len()) as f64).sqrt();
            let d = ks_two_sample(&mut a, &mut b);
            eprintln!(
                "{ds} test {k}: KS D = {d:.5} (critical {crit:.5}); n = {}",
                a.len()
            );
            assert!(
                d < crit,
                "{ds}: native null differs from reference R's (D = {d}, crit {crit})"
            );
            // thresholds: means within 3 standard errors of the difference
            let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
            let var = |v: &[f64]| {
                let m = mean(v);
                v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (v.len() as f64 - 1.0)
            };
            let (ta, tb) = (&thr[k].0, &thr[k].1);
            let se = (var(ta) / ta.len() as f64 + var(tb) / tb.len() as f64)
                .sqrt()
                .max(1e-9);
            let z = (mean(ta) - mean(tb)).abs() / se;
            eprintln!(
                "   thresholds: reference {:.4}, native {:.4}, z = {z:.2}",
                mean(ta),
                mean(tb)
            );
            assert!(
                z < 4.0 || (mean(ta) - mean(tb)).abs() < 1e-9 || se <= 1e-9,
                "{ds}: threshold z = {z}"
            );
        }
    }
}

#[test]
fn native_null_distribution_matches_reference_r() {
    native_null_matches_reference(
        &["small_binary", "small_na", "continuous", "midpoint_order"],
        12,
    );
}

/// Heavier version (more seeds, the `example` dataset): `cargo test --release
/// -- --ignored native_null`.
#[test]
#[ignore]
fn native_null_distribution_matches_reference_r_many_seeds() {
    native_null_matches_reference(&["example", "unrooted_multi", "categorical"], 40);
}

/// Size of the difference between reference R and upstream R on every dataset
/// (both validated against their fixtures above): loci whose scores change,
/// the largest change, thresholds and significant sets.  Prints a table with
/// `--nocapture`.
#[test]
fn pipeline_impact_of_the_reference_patches() {
    eprintln!(
        "{:36} {:12} {:>13} {:>8} {:>14} {:>8} {:>17} {:>8}",
        "case",
        "test",
        "real changed",
        "max|d|",
        "null changed",
        "max|d|",
        "threshold up->ref",
        "sig same"
    );
    for case in CASES.iter().filter(|c| c.up == Up::Exact) {
        let run = |mode| {
            let l = load(case, mode);
            treewas(l.snps, l.phen, l.tree, &l.opts).unwrap()
        };
        let (rf, up) = (run(Mode::ReferenceR), run(Mode::UpstreamR));
        for (a, b) in rf.tests.iter().zip(&up.tests) {
            let d = |x: &[f64], y: &[f64]| {
                let (mut n, mut m) = (0usize, 0.0f64);
                for (&u, &v) in x.iter().zip(y) {
                    let dd = (u - v).abs();
                    if dd > 1e-12 {
                        n += 1;
                        m = m.max(dd);
                    }
                }
                (n, m)
            };
            let (nr, mr) = d(&a.corr_dat, &b.corr_dat);
            let (ns, ms) = d(&a.corr_sim, &b.corr_sim);
            let names = |t: &TestResult| {
                let mut v = t.sig.as_ref().map(|s| s.names.clone()).unwrap_or_default();
                v.sort();
                v
            };
            eprintln!(
                "{:36} {:12} {:>5}/{:<7} {:>8.4} {:>6}/{:<7} {:>8.4} {:>8.4}->{:<8.4} {:>8} (n_sig {} -> {})",
                case.fixture,
                a.test.name(),
                nr,
                a.corr_dat.len(),
                mr,
                ns,
                a.corr_sim.len(),
                ms,
                b.threshold,
                a.threshold,
                names(a) == names(b),
                names(b).len(),
                names(a).len()
            );
        }
    }
}
