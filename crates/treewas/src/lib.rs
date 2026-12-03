//! Rust port of the treeWAS algorithm (Collins & Didelot 2018).
//!
//! See the repository README for the overall design.  Modules:
//! [`tree`] (ape-compatible phylogeny), [`rng`] (bit-exact R random numbers),
//! [`data`] (containers), [`io`] (file readers); the remaining modules are
//! owned by other workers.

#![warn(missing_docs)]

pub mod asr;
pub mod data;
pub mod error;
pub mod io;
pub mod newick;
pub mod pipeline;
pub mod rng;
pub mod rstats;
pub mod scores;
pub mod significance;
pub mod simulate;
pub mod tree;

pub use error::{Error, Result};

/// Crate version (`CARGO_PKG_VERSION`).
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
