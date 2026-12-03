//! Rust port of the treeWAS algorithm (Collins & Didelot 2018).
//!
//! See the repository README for the overall design.  The one-call entry point
//! is [`pipeline::treewas`] (a port of R's `treeWAS()`); the building blocks
//! are [`tree`] (ape-compatible phylogeny), [`rng`] (bit-exact R random
//! numbers), [`data`] (containers), [`io`] (file readers), [`asr`] (ancestral
//! state reconstruction), [`simulate`] (null SNP simulation), [`scores`]
//! (the three association scores), [`significance`] (thresholds, p-values and
//! result tables) and [`rstats`] (R-compatible statistics helpers).
//!
//! ```no_run
//! use treewas::prelude::*;
//!
//! # fn main() -> treewas::Result<()> {
//! let snps = read_snp_matrix("snps.tsv", &SnpReadOptions::default())?;
//! let phen = read_phenotype("phen.tsv", &PhenotypeReadOptions::default())?;
//! let tree = read_tree("tree.nwk")?;
//! let result = treewas(snps, phen, tree, &TreeWasOptions { seed: Some(1), mode: Mode::Native, ..Default::default() })?;
//! println!("{} significant loci", result.combined.len());
//! # Ok(()) }
//! ```
//!
//! In-memory data needs no files: build a [`data::SnpMatrix`]
//! (`SnpMatrix::new` / `from_row_major`, genotypes `0`, `1` or [`data::NA`]),
//! a [`data::Phenotype`] (`from_strings` / `from_numeric`) and a
//! [`tree::Tree`] ([`newick::parse`]) and call [`pipeline::treewas`]:
//!
//! ```
//! use treewas::data::{Phenotype, SnpMatrix};
//! use treewas::newick;
//! use treewas::pipeline::{treewas, Mode, TreeWasOptions};
//!
//! # fn main() -> treewas::Result<()> {
//! let ids: Vec<String> = "abcdefgh".chars().map(|c| c.to_string()).collect();
//! let tree = newick::parse("(((a:1,b:1):1,(c:1,d:1):1):1,((e:1,f:1):1,(g:1,h:1):1):1);")?;
//! // individuals in rows, loci in columns (row-major), 0/1 genotypes
//! let genotypes: [[u8; 3]; 8] = [
//!     [1, 0, 1], [1, 0, 0], [1, 1, 0], [1, 1, 1],
//!     [0, 0, 1], [0, 0, 0], [0, 1, 0], [0, 1, 1],
//! ];
//! let flat: Vec<u8> = genotypes.iter().flatten().copied().collect();
//! let loci = vec!["L1".to_string(), "L2".to_string(), "L3".to_string()];
//! let snps = SnpMatrix::from_row_major(ids.clone(), loci, &flat)?;
//! let phen = Phenotype::from_numeric(ids, vec![1., 1., 1., 1., 0., 0., 0., 0.])?;
//!
//! let opts = TreeWasOptions { seed: Some(1), mode: Mode::Native, ..Default::default() };
//! let result = treewas(snps, phen, tree, &opts)?;
//! assert_eq!(result.tests.len(), 3); // terminal, simultaneous, subsequent
//! assert_eq!(result.tests[0].corr_dat.len(), 3); // one terminal score per locus
//! assert_eq!(result.n_snps_sim, 30); // 10 x the number of loci
//! # Ok(()) }
//! ```

#![warn(missing_docs)]

pub mod asr;
pub mod data;
pub mod error;
pub mod io;
pub(crate) mod native_rng;
pub mod newick;
pub mod pipeline;
pub mod rng;
pub mod rstats;
pub mod scores;
pub mod significance;
pub mod simulate;
pub mod tree;

pub use error::{Error, Result};

/// The names needed for the usual workflow (`use treewas::prelude::*`).
pub mod prelude {
    pub use crate::asr::AsrType;
    pub use crate::data::{Phenotype, SnpMatrix};
    pub use crate::error::{Error, Result};
    pub use crate::io::{
        ColumnSelector, PhenotypeReadOptions, SnpReadOptions, read_phenotype, read_snp_matrix,
        read_tree,
    };
    pub use crate::pipeline::{
        By, Correction, Mode, PairResult, PairwiseResult, PhenKind, PhenTransform, PhenType,
        TestResult, TreeWasOptions, TreeWasResult, treewas,
    };
    pub use crate::scores::Test;
    pub use crate::simulate::NSubs;
    pub use crate::tree::Tree;
}

/// Crate version (`CARGO_PKG_VERSION`).
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
