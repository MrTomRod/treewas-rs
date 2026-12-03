//! Error type shared by the whole crate.

use std::path::PathBuf;

/// Result alias using [`Error`].
pub type Result<T> = std::result::Result<T, Error>;

/// All errors produced by the `treewas` library.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// An I/O error, with the offending path when known.
    #[error("I/O error{}: {source}", path.as_ref().map(|p| format!(" on {}", p.display())).unwrap_or_default())]
    Io {
        /// File that was being read or written, if any.
        path: Option<PathBuf>,
        /// Underlying error.
        #[source]
        source: std::io::Error,
    },
    /// A delimited-text (CSV/TSV) parsing error.
    #[error("delimited text error: {0}")]
    Csv(#[from] csv::Error),
    /// A Newick string could not be parsed (or uses an unsupported feature).
    #[error("Newick parse error: {0}")]
    Newick(String),
    /// A tree violates the structural requirements of the `phylo` model.
    #[error("invalid tree: {0}")]
    InvalidTree(String),
    /// Tabular input (SNP matrix / phenotype) is malformed or inconsistent.
    #[error("invalid data: {0}")]
    InvalidData(String),
    /// A function was called with an argument outside its domain.
    #[error("invalid argument: {0}")]
    InvalidArgument(String),
}

impl Error {
    /// Wrap an [`std::io::Error`] together with the path it relates to.
    pub fn io(path: impl Into<PathBuf>, source: std::io::Error) -> Self {
        Error::Io {
            path: Some(path.into()),
            source,
        }
    }
}

impl From<std::io::Error> for Error {
    fn from(source: std::io::Error) -> Self {
        Error::Io { path: None, source }
    }
}
