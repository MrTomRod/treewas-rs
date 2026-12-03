//! Python bindings for the `treewas` crate.
//!
//! This is the native module `treewas._treewas`; the user-facing API is the
//! pure-Python package in `python/treewas/`, which normalises its inputs
//! (pandas, mappings, paths) and wraps the results in typed objects.

mod convert;
mod lowlevel;
mod run;

use pyo3::prelude::*;

pub use convert::TreeWasError;

#[pymodule]
fn _treewas(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("TreeWasError", m.py().get_type::<TreeWasError>())?;
    m.add("__version__", treewas::VERSION)?;
    m.add_function(wrap_pyfunction!(run::run_treewas, m)?)?;
    m.add_function(wrap_pyfunction!(lowlevel::fitch_n_subs, m)?)?;
    m.add_function(wrap_pyfunction!(lowlevel::reconstruct_snps, m)?)?;
    m.add_function(wrap_pyfunction!(lowlevel::reconstruct_phenotype, m)?)?;
    m.add_function(wrap_pyfunction!(lowlevel::simulate_snps, m)?)?;
    m.add_function(wrap_pyfunction!(lowlevel::terminal_score, m)?)?;
    m.add_function(wrap_pyfunction!(lowlevel::simultaneous_score, m)?)?;
    m.add_function(wrap_pyfunction!(lowlevel::subsequent_score, m)?)?;
    m.add_function(wrap_pyfunction!(lowlevel::read_snps, m)?)?;
    m.add_function(wrap_pyfunction!(lowlevel::read_phen, m)?)?;
    Ok(())
}
