//! Shared loaders for the golden-fixture tests of the scores/significance
//! modules (not a test target itself).
#![allow(dead_code)]

use serde_json::Value;
use std::io::Read;
use std::path::{Path, PathBuf};
use treewas::data::SnpMatrix;
use treewas::scores::Edges;

pub fn fixtures_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/pipeline")
}

/// Read `<dir>/<name>` or `<dir>/<name>.gz` as JSON.
pub fn read_json(dir: &Path, name: &str) -> Option<Value> {
    let p = dir.join(name);
    let gz = dir.join(format!("{name}.gz"));
    let text = if p.exists() {
        std::fs::read_to_string(&p).ok()?
    } else if gz.exists() {
        let mut s = String::new();
        flate2::read::GzDecoder::new(std::fs::File::open(&gz).ok()?)
            .read_to_string(&mut s)
            .ok()?;
        s
    } else {
        return None;
    };
    Some(serde_json::from_str(&text).unwrap_or_else(|e| panic!("{}: {e}", p.display())))
}

pub fn num(v: &Value) -> f64 {
    match v {
        Value::Number(n) => n.as_f64().unwrap(),
        Value::String(s) => match s.as_str() {
            "NA" | "NaN" => f64::NAN,
            "Inf" => f64::INFINITY,
            "-Inf" => f64::NEG_INFINITY,
            o => o.parse().unwrap(),
        },
        Value::Null => f64::NAN,
        _ => panic!("not a number: {v}"),
    }
}

pub fn nums(v: &Value) -> Vec<f64> {
    match v.as_array() {
        Some(a) => a.iter().map(num).collect(),
        None => vec![num(v)],
    }
}

pub fn strs(v: &Value) -> Vec<String> {
    match v.as_array() {
        Some(a) => a.iter().map(|x| x.as_str().unwrap().to_string()).collect(),
        None => vec![v.as_str().unwrap().to_string()],
    }
}

pub fn usizes(v: &Value) -> Vec<usize> {
    match v.as_array() {
        Some(a) => a.iter().map(|x| x.as_u64().unwrap() as usize).collect(),
        None => vec![v.as_u64().unwrap() as usize],
    }
}

/// Read a (possibly gzipped) tab separated 0/1/NA matrix with header row
/// `id <col names>`.
pub fn read_tsv_matrix(path: &Path) -> Option<SnpMatrix> {
    if !path.exists() {
        return None;
    }
    let mut text = String::new();
    let f = std::fs::File::open(path).ok()?;
    if path.extension().is_some_and(|e| e == "gz") {
        flate2::read::GzDecoder::new(f)
            .read_to_string(&mut text)
            .ok()?;
    } else {
        std::io::BufReader::new(f).read_to_string(&mut text).ok()?;
    }
    let mut lines = text.lines();
    let header: Vec<String> = lines
        .next()?
        .split('\t')
        .skip(1)
        .map(|s| s.to_string())
        .collect();
    let mut rows = Vec::new();
    let mut data = Vec::new();
    for l in lines {
        if l.is_empty() {
            continue;
        }
        let mut it = l.split('\t');
        rows.push(it.next().unwrap().to_string());
        for c in it {
            data.push(match c {
                "0" => 0u8,
                "1" => 1,
                "NA" => 2,
                o => panic!("bad cell {o:?}"),
            });
        }
    }
    Some(SnpMatrix::from_row_major(rows, header, &data).unwrap())
}

/// A genotype matrix that is either strictly 0/1/NA or holds fractional values.
pub enum Geno {
    Bin(SnpMatrix),
    /// column-major, NaN = NA
    Frac {
        n_rows: usize,
        row_names: Vec<String>,
        data: Vec<f64>,
    },
}

impl Geno {
    pub fn n_rows(&self) -> usize {
        match self {
            Geno::Bin(m) => m.n_rows(),
            Geno::Frac { n_rows, .. } => *n_rows,
        }
    }
    pub fn row_names(&self) -> &[String] {
        match self {
            Geno::Bin(m) => m.row_names(),
            Geno::Frac { row_names, .. } => row_names,
        }
    }
    pub fn is_frac(&self) -> bool {
        matches!(self, Geno::Frac { .. })
    }
    pub fn scores(&self, ctx: &treewas::scores::ScoreContext) -> Vec<f64> {
        match self {
            Geno::Bin(m) => ctx.score_matrix(m).unwrap(),
            Geno::Frac { data, .. } => ctx.score_matrix_f64(data).unwrap(),
        }
    }
    pub fn col_slice(&self, j: usize) -> Geno {
        match self {
            Geno::Bin(m) => Geno::Bin(m.select_cols(&[j]).unwrap()),
            Geno::Frac {
                n_rows,
                row_names,
                data,
            } => Geno::Frac {
                n_rows: *n_rows,
                row_names: row_names.clone(),
                data: data[j * n_rows..(j + 1) * n_rows].to_vec(),
            },
        }
    }
}

/// Like [`read_tsv_matrix`] but keeps fractional values.
pub fn read_tsv_geno(path: &Path) -> Option<Geno> {
    if !path.exists() {
        return None;
    }
    let mut text = String::new();
    let f = std::fs::File::open(path).ok()?;
    if path.extension().is_some_and(|e| e == "gz") {
        flate2::read::GzDecoder::new(f)
            .read_to_string(&mut text)
            .ok()?;
    } else {
        std::io::BufReader::new(f).read_to_string(&mut text).ok()?;
    }
    let mut lines = text.lines();
    let header: Vec<String> = lines
        .next()?
        .split('\t')
        .skip(1)
        .map(|s| s.to_string())
        .collect();
    let mut rows = Vec::new();
    let mut vals: Vec<f64> = Vec::new();
    for l in lines {
        if l.is_empty() {
            continue;
        }
        let mut it = l.split('\t');
        rows.push(it.next().unwrap().to_string());
        for c in it {
            vals.push(if c == "NA" {
                f64::NAN
            } else {
                c.parse().unwrap()
            });
        }
    }
    let (nr, nc) = (rows.len(), header.len());
    let mut cm = vec![0.0; nr * nc];
    for i in 0..nr {
        for j in 0..nc {
            cm[j * nr + i] = vals[i * nc + j];
        }
    }
    if cm.iter().all(|v| v.is_nan() || *v == 0.0 || *v == 1.0) {
        let u8s: Vec<u8> = cm
            .iter()
            .map(|v| if v.is_nan() { 2 } else { *v as u8 })
            .collect();
        Some(Geno::Bin(SnpMatrix::new(rows, header, u8s).unwrap()))
    } else {
        Some(Geno::Frac {
            n_rows: nr,
            row_names: rows,
            data: cm,
        })
    }
}

/// All inputs/outputs of one pipeline fixture directory.
pub struct Fixture {
    pub name: String,
    pub dir: PathBuf,
    pub n_tips: usize,
    pub n_nodes: usize,
    /// `[parent, child]` 0-based rows of the pruningwise tree
    pub edge_rows: Vec<[u32; 2]>,
    pub edges: Edges,
    pub tip_labels: Vec<String>,
    pub phen: Vec<f64>,
    pub phen_rec: Vec<f64>,
    pub categorical: bool,
    pub snps: SnpMatrix,
    pub snps_rec: Option<Geno>,
    /// full simulated matrices if available, else the first 2000 columns
    pub snps_sim: Option<SnpMatrix>,
    pub snps_sim_rec: Option<Geno>,
    pub sim_is_partial: bool,
}

pub fn load_fixture(dir: &Path, name: &str) -> Option<Fixture> {
    let tree = read_json(dir, "tree.json")?;
    let edge_rows: Vec<[u32; 2]> = tree["edge"]
        .as_array()?
        .iter()
        .map(|r| {
            let r = usizes(r);
            [r[0] as u32 - 1, r[1] as u32 - 1]
        })
        .collect();
    let n_tips = tree["n_tips"].as_u64()? as usize;
    let n_nodes = n_tips + tree["Nnode"].as_u64()? as usize;
    let tip_labels = strs(&tree["tip_label"]);
    let edges = Edges::from_rows(&edge_rows, n_nodes).unwrap();
    let pc = read_json(dir, "phen_clean.json")?;
    let pnames = strs(&pc["names"]);
    assert_eq!(
        pnames, tip_labels,
        "{name}: phen_clean names are in tip order"
    );
    let phen = nums(&pc["values"]);
    let pr = read_json(dir, "phen_rec.json")?;
    let phen_rec = nums(&pr["values"]);
    assert_eq!(phen_rec.len(), n_nodes);
    let meta = read_json(dir, "meta.json")?;
    let categorical = meta["phen_type_effective"]
        .as_str()
        .is_some_and(|s| s.starts_with("categorical"));
    let snps_raw = read_tsv_matrix(&dir.join("snps_clean.tsv.gz"))?;
    let snps = snps_raw.select_rows_by_label(&tip_labels).unwrap();
    // reconstruction: all columns, or unique columns expanded through snps_index
    let snps_rec = if let Some(m) = read_tsv_geno(&dir.join("snps_rec.tsv.gz")) {
        Some(m)
    } else if let Some(u) = read_tsv_geno(&dir.join("snps_rec_unique.tsv.gz")) {
        let idx = usizes(&read_json(dir, "snps_index.json")?["snps_index"]);
        let n = u.n_rows();
        match u {
            Geno::Bin(u) => {
                let mut data = Vec::with_capacity(n * idx.len());
                for &i in &idx {
                    data.extend_from_slice(u.col(i - 1));
                }
                Some(Geno::Bin(
                    SnpMatrix::new(u.row_names().to_vec(), snps.col_names().to_vec(), data)
                        .unwrap(),
                ))
            }
            Geno::Frac {
                row_names,
                data: ud,
                ..
            } => {
                let mut data = Vec::with_capacity(n * idx.len());
                for &i in &idx {
                    data.extend_from_slice(&ud[(i - 1) * n..i * n]);
                }
                Some(Geno::Frac {
                    n_rows: n,
                    row_names,
                    data,
                })
            }
        }
    } else {
        None
    };
    if let Some(m) = &snps_rec {
        assert_eq!(m.n_rows(), n_nodes, "{name}");
        assert_eq!(
            &m.row_names()[..n_tips],
            &tip_labels[..],
            "{name}: rec rows start with tips"
        );
    }
    let sim_dir = dir.join("sim");
    let (snps_sim, sim_is_partial) =
        if let Some(m) = read_tsv_matrix(&sim_dir.join("snps_sim.tsv.gz")) {
            (Some(m), false)
        } else {
            (
                read_tsv_matrix(&sim_dir.join("snps_sim_first2000.tsv.gz")),
                true,
            )
        };
    let snps_sim = snps_sim.map(|m| m.select_rows_by_label(&tip_labels).unwrap());
    let snps_sim_rec = read_tsv_geno(&sim_dir.join("snps_sim_rec.tsv.gz"));
    Some(Fixture {
        name: name.to_string(),
        dir: dir.to_path_buf(),
        n_tips,
        n_nodes,
        edge_rows,
        edges,
        tip_labels,
        phen,
        phen_rec,
        categorical,
        snps,
        snps_rec,
        snps_sim,
        snps_sim_rec,
        sim_is_partial,
    })
}

/// Every pipeline fixture directory (datasets and their variants).
pub fn all_fixtures() -> Vec<Fixture> {
    let root = fixtures_root();
    let mut out = Vec::new();
    let mut names: Vec<_> = std::fs::read_dir(&root)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().to_string())
        .collect();
    names.sort();
    for n in names {
        if n.starts_with('_') {
            continue;
        }
        let d = root.join(&n);
        if let Some(f) = load_fixture(&d, &n) {
            out.push(f);
        }
        let vd = d.join("variants");
        if vd.exists() {
            let mut vs: Vec<_> = std::fs::read_dir(&vd)
                .unwrap()
                .map(|e| e.unwrap().file_name().to_string_lossy().to_string())
                .collect();
            vs.sort();
            for v in vs {
                if let Some(f) = load_fixture(&vd.join(&v), &format!("{n}/{v}")) {
                    out.push(f);
                }
            }
        }
    }
    out
}
