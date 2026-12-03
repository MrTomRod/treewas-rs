"""treewas: phylogenetic GWAS for microbial genomes.

A Rust port of the treeWAS algorithm (Collins & Didelot 2018).  The main
entry point is :func:`treewas.treewas`.
"""

from ._api import (
    Simulation,
    SnpReconstruction,
    SnpTable,
    fitch_n_subs,
    read_phen,
    read_snps,
    reconstruct_phenotype,
    reconstruct_snps,
    simulate_snps,
    simultaneous_score,
    subsequent_score,
    terminal_score,
    treewas,
)
from ._inputs import TreeWasError
from ._result import (
    CombinedTable,
    CountTable,
    NSubs,
    PairResult,
    PairwiseTest,
    PhenotypeReconstruction,
    SignificantTable,
    TestResult,
    TreeWasResult,
)
from ._treewas import __version__

__all__ = [
    "treewas",
    "TreeWasError",
    "TreeWasResult",
    "TestResult",
    "SignificantTable",
    "CombinedTable",
    "CountTable",
    "PairResult",
    "PairwiseTest",
    "PhenotypeReconstruction",
    "NSubs",
    "fitch_n_subs",
    "reconstruct_snps",
    "reconstruct_phenotype",
    "simulate_snps",
    "terminal_score",
    "simultaneous_score",
    "subsequent_score",
    "read_snps",
    "read_phen",
    "SnpTable",
    "SnpReconstruction",
    "Simulation",
    "__version__",
]
