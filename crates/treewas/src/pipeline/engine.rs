//! Streaming scoring engine.
//!
//! Loci (real or simulated) are processed in chunks.  Per chunk and in
//! parallel: tip genotypes (copied from the real matrix, or expanded from the
//! simulation plan and NA-masked) → terminal-type scores; reconstruction of
//! the chunk (ACCTRAN per locus, or discrete ML for the whole chunk) →
//! reconstruction-based scores.  Only the score vectors survive (plus the
//! tip / reconstruction matrices if explicitly requested), so memory stays
//! `O(threads × nodes + loci)`.

use rayon::prelude::*;

use crate::asr::parsimony::{CODE_HALF, code_to_f64};
use crate::asr::{Acctran, SnpLevels, TieBreak, ml_tips};
use crate::data::{NA, SnpMatrix};
use crate::error::Result;
use crate::scores::{ScoreContext, Workspace as ScoreWs};
use crate::simulate::{NaMask, NullSimulation, Workspace as SimWs};
use crate::tree::Tree;

/// What a score job reads.
pub(crate) enum JobInput {
    /// Tip genotypes, optionally restricted to a subset of rows.
    Tips { rows: Option<Vec<usize>> },
    /// Reconstruction at all nodes.
    Nodes,
}

/// One score computed for every locus.
pub(crate) struct Job {
    pub ctx: ScoreContext,
    pub input: JobInput,
}

/// NA pattern copied onto the simulated loci.
pub(crate) enum SimMask {
    /// No missing data in the real matrix.
    None,
    /// Intended behaviour (recycled NA pattern of the real loci).
    Normal(NaMask),
    /// R's `sapply` quirk for equal NA counts k > 1: simulated locus `j`
    /// only gets the single NA at row `rows[j % rows.len()]`.
    StrictEqual(Vec<u32>),
}

impl SimMask {
    /// Build the mask of the real (cleaned) matrix.  `strict`: reproduce
    /// R's scrambled pattern for equal NA counts.
    pub fn new(real: &SnpMatrix, strict: bool) -> SimMask {
        let mask = NaMask::new(real);
        if mask.is_empty() {
            return SimMask::None;
        }
        if strict {
            let per_col: Vec<Vec<u32>> = real
                .cols()
                .map(|c| {
                    c.iter()
                        .enumerate()
                        .filter(|&(_, &v)| v == NA)
                        .map(|(i, _)| i as u32)
                        .collect()
                })
                .collect();
            let k = per_col[0].len();
            if k > 1 && per_col.iter().all(|c| c.len() == k) {
                return SimMask::StrictEqual(per_col.into_iter().flatten().collect());
            }
        }
        SimMask::Normal(mask)
    }

    #[inline]
    fn apply(&self, col: &mut [u8], j: usize) {
        match self {
            SimMask::None => {}
            SimMask::Normal(m) => m.apply_to_col(col, j),
            SimMask::StrictEqual(rows) => {
                if let Some(v) = col.get_mut(rows[j % rows.len()] as usize) {
                    *v = NA;
                }
            }
        }
    }

    /// `true` if any of the first `n_sim` simulated loci receives an NA.
    pub fn sim_has_na(&self, real: &SnpMatrix, n_sim: usize) -> bool {
        match self {
            SimMask::None => false,
            SimMask::StrictEqual(_) => n_sim > 0,
            SimMask::Normal(_) => (0..n_sim.min(real.n_cols())).any(|j| real.col_has_na(j)),
        }
    }
}

/// Where tip genotypes come from.
pub(crate) enum TipSource<'a> {
    /// A genotype matrix whose rows are already in tree tip order.
    Real(&'a SnpMatrix),
    /// The null simulation (plan + mask).
    Sim {
        sim: &'a NullSimulation,
        mask: &'a SimMask,
    },
}

/// Reconstruction method of a pass.
pub(crate) enum Recon {
    /// ACCTRAN kernel (levels and `logical` already fixed).
    Acctran(Acctran),
    /// Discrete ML (deterministic first-state tie break) with these levels.
    Ml(SnpLevels),
}

/// Output of [`run`].
pub(crate) struct EngineOut {
    /// `scores[job][locus]`.
    pub scores: Vec<Vec<f64>>,
    /// Tip genotypes (`n_tips × n_loci`, column-major) if requested.
    pub tips: Option<Vec<u8>>,
    /// Reconstruction (`n_nodes × n_loci`, column-major, `NaN` = NA) if
    /// requested.
    pub rec: Option<Vec<f64>>,
}

struct Tls {
    sim: Option<SimWs>,
    jws: Vec<ScoreWs>,
    gather: Vec<u8>,
    dec: Vec<f64>,
}

fn chunk_size(n_nodes: usize) -> usize {
    ((1usize << 22) / n_nodes.max(1)).clamp(256, 8192)
}

/// Run all `jobs` over `n_loci` loci of `source`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn run(
    tree: &Tree,
    source: &TipSource<'_>,
    n_loci: usize,
    jobs: &[Job],
    recon: Option<&Recon>,
    keep_tips: bool,
    keep_rec: bool,
    what: &str,
) -> Result<EngineOut> {
    let nt = tree.n_tips;
    let nn = tree.n_nodes();
    let nj = jobs.len();
    let has_nodes = jobs.iter().any(|j| matches!(j.input, JobInput::Nodes));
    let mut scores: Vec<Vec<f64>> = Vec::with_capacity(nj);
    for _ in 0..nj {
        let mut v: Vec<f64> = Vec::new();
        v.try_reserve_exact(n_loci).map_err(|_| {
            crate::error::Error::InvalidArgument(format!(
                "not enough memory for {n_loci} scores per test"
            ))
        })?;
        v.resize(n_loci, 0.0);
        scores.push(v);
    }
    let mut out_tips = keep_tips.then(|| Vec::with_capacity(nt * n_loci));
    let mut out_rec = (keep_rec && has_nodes).then(|| Vec::with_capacity(nn * n_loci));
    if n_loci == 0 || nj == 0 {
        return Ok(EngineOut {
            scores,
            tips: out_tips,
            rec: out_rec,
        });
    }
    let chunk = chunk_size(nn);
    let mut tips_buf: Vec<u8> = vec![0; nt * chunk.min(n_loci)];
    let mut rec_buf: Vec<u8> = vec![0; if has_nodes { nn * chunk.min(n_loci) } else { 0 }];
    let mut res: Vec<f64> = vec![0.0; nj * chunk.min(n_loci)];
    let init = || Tls {
        sim: match source {
            TipSource::Sim { sim, .. } => Some(sim.workspace()),
            _ => None,
        },
        jws: jobs.iter().map(|j| j.ctx.workspace()).collect(),
        gather: Vec::new(),
        dec: vec![0.0; nn],
    };
    let mut start = 0usize;
    let mut next_report = n_loci / 10;
    while start < n_loci {
        let c = chunk.min(n_loci - start);
        // ---- stage 1: tips + tip-based scores
        tips_buf[..nt * c]
            .par_chunks_mut(nt)
            .zip(res[..nj * c].par_chunks_mut(nj))
            .enumerate()
            .for_each_init(init, |tls, (k, (tips, r))| {
                let locus = start + k;
                match source {
                    TipSource::Real(m) => tips.copy_from_slice(m.col(locus)),
                    TipSource::Sim { sim, mask } => {
                        if let Some(ws) = tls.sim.as_mut() {
                            sim.tips_into(locus, tips, ws);
                        }
                        mask.apply(tips, locus);
                    }
                }
                for (ji, job) in jobs.iter().enumerate() {
                    if let JobInput::Tips { rows } = &job.input {
                        r[ji] = match rows {
                            None => job.ctx.score(tips, &mut tls.jws[ji]),
                            Some(rows) => {
                                tls.gather.clear();
                                tls.gather.extend(rows.iter().map(|&i| tips[i]));
                                job.ctx.score(&tls.gather, &mut tls.jws[ji])
                            }
                        };
                    }
                }
            });
        // ---- stage 2: reconstruction + node-based scores
        if has_nodes {
            match recon {
                Some(Recon::Acctran(kern)) => {
                    rec_buf[..nn * c]
                        .par_chunks_mut(nn)
                        .zip(tips_buf[..nt * c].par_chunks(nt))
                        .for_each_init(
                            || kern.workspace(),
                            |ws, (rec, tips)| kern.reconstruct_column_codes(tips, rec, ws),
                        );
                }
                Some(Recon::Ml(levels)) => {
                    let rm = ml_tips(&tips_buf[..nt * c], c, tree, *levels, TieBreak::First)?;
                    rec_buf[..nn * c]
                        .par_chunks_mut(nn)
                        .zip(rm.data.par_chunks(nn))
                        .for_each(|(dst, src)| {
                            for (d, &v) in dst.iter_mut().zip(src) {
                                *d = if v.is_nan() { NA } else { v as u8 };
                            }
                        });
                }
                None => {
                    return Err(crate::error::Error::InvalidArgument(
                        "a reconstruction-based test needs a reconstruction method".into(),
                    ));
                }
            }
            rec_buf[..nn * c]
                .par_chunks(nn)
                .zip(res[..nj * c].par_chunks_mut(nj))
                .for_each_init(init, |tls, (rec, r)| {
                    let frac = rec.iter().any(|&v| v >= CODE_HALF);
                    if frac {
                        for (d, &v) in tls.dec.iter_mut().zip(rec) {
                            *d = code_to_f64(v);
                        }
                    }
                    for (ji, job) in jobs.iter().enumerate() {
                        if matches!(job.input, JobInput::Nodes) {
                            r[ji] = if frac {
                                job.ctx.score_f64(&tls.dec, &mut tls.jws[ji])
                            } else {
                                job.ctx.score(rec, &mut tls.jws[ji])
                            };
                        }
                    }
                });
        }
        // ---- gather
        for (k, r) in res[..nj * c].chunks(nj).enumerate() {
            for (ji, &v) in r.iter().enumerate() {
                scores[ji][start + k] = v;
            }
        }
        if let Some(t) = out_tips.as_mut() {
            t.extend_from_slice(&tips_buf[..nt * c]);
        }
        if let Some(r) = out_rec.as_mut() {
            r.extend(rec_buf[..nn * c].iter().map(|&v| code_to_f64(v)));
        }
        start += c;
        if start >= next_report && n_loci >= 20_000 {
            log::info!("{what}: {start}/{n_loci} loci");
            next_report = start + n_loci / 10;
        }
    }
    Ok(EngineOut {
        scores,
        tips: out_tips,
        rec: out_rec,
    })
}
