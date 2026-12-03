"""Result objects returned by :func:`treewas.treewas`."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np
import numpy.typing as npt

FloatArray = npt.NDArray[np.float64]


def _pandas() -> Any:
    try:
        import pandas as pd
    except ImportError as e:  # pragma: no cover - depends on the environment
        raise ImportError(
            "pandas is required for this method (pip install pandas)"
        ) from e
    return pd


@dataclass
class CountTable:
    """Contingency counts of loci (rows) for a binary or categorical phenotype.

    ``columns`` are ``G1P1, G0P0, G1P0, G0P1`` (binary) or ``G0P<level>,
    G1P<level>`` per phenotype level (categorical).
    """

    columns: list[str]
    values: npt.NDArray[np.uint32]


@dataclass
class SignificantTable:
    """Loci significant for one test (R's ``sig.snps`` data frame).

    Ordered by decreasing ``|score|``.  ``locus`` is the **1-based** position
    in the cleaned locus list (as in R).
    """

    names: list[str]
    locus: npt.NDArray[np.int64]
    p_value: FloatArray
    score: FloatArray
    counts: Optional[CountTable] = None
    #: adjusted q-values (present when ``p_value_correct`` is ``"bh"`` or ``"by"``)
    q_value: Optional[FloatArray] = None

    def to_frame(self) -> Any:
        """pandas DataFrame indexed by locus name."""
        pd = _pandas()
        cols: dict[str, Any] = {"locus": self.locus, "p_value": self.p_value}
        if self.q_value is not None:
            cols["q_value"] = self.q_value
        cols["score"] = self.score
        df = pd.DataFrame(
            cols,
            index=pd.Index(self.names, name="name"),
        )
        if self.counts is not None:
            for k, c in enumerate(self.counts.columns):
                df[c] = self.counts.values[:, k]
        return df


@dataclass
class TestResult:
    """Result of one association test (``results$terminal`` etc. in R)."""

    __test__ = False  # not a pytest class

    name: str
    #: score of every locus (``corr.dat``), cleaned-locus order
    corr_dat: FloatArray
    #: score of every simulated locus (``corr.sim``, the null distribution)
    corr_sim: FloatArray
    #: p-value of every locus (empirical, ``1 - ecdf(|corr_sim|)(|corr_dat|)``)
    p_values: FloatArray
    #: significance threshold on ``|score|``
    threshold: float
    #: smallest resolvable p-value, ``1 / len(corr_sim)``
    min_p: float
    #: number of ``NaN`` null scores that were dropped
    n_nan_sim: int
    #: significant loci (``None`` if there are none)
    significant: Optional[SignificantTable]
    #: adjusted q-value of every locus (present for ``"bh"`` / ``"by"``, else ``None``)
    q_values: Optional[FloatArray] = None

    @property
    def significant_names(self) -> list[str]:
        """Names of the significant loci (by decreasing ``|score|``)."""
        return [] if self.significant is None else list(self.significant.names)


@dataclass
class PairwiseTest:
    """One test of a pairwise comparison."""

    __test__ = False

    name: str
    corr_dat: FloatArray
    corr_sim: Optional[FloatArray]
    p_values: FloatArray
    threshold: float
    min_p: float
    #: 0-based indices into :attr:`PairResult.loci` of the significant loci
    sig_indices: npt.NDArray[np.int64]
    sig_names: list[str]
    #: adjusted q-values (present for ``"bh"`` / ``"by"``, else ``None``)
    q_values: Optional[FloatArray] = None


@dataclass
class PairResult:
    """Post-hoc comparison of two levels of a categorical phenotype."""

    name: str
    levels: list[str]
    #: 1-based positions of the analysed loci
    loci: npt.NDArray[np.int64]
    locus_names: list[str]
    #: number of tests in which each locus is significant for this pair
    pw_sig: npt.NDArray[np.int64]
    tests: dict[str, PairwiseTest]
    counts: CountTable

    def to_frame(self) -> Any:
        """pandas DataFrame (one row per analysed locus)."""
        pd = _pandas()
        data: dict[str, Any] = {"locus": self.loci, "pw_sig": self.pw_sig}
        for n, t in self.tests.items():
            sig = np.zeros(len(self.loci), dtype=bool)
            sig[t.sig_indices] = True
            data[f"{n}.score"] = t.corr_dat
            data[f"{n}.p_value"] = t.p_values
            if t.q_values is not None:
                data[f"{n}.q_value"] = t.q_values
            data[f"{n}.significant"] = sig
        for k, c in enumerate(self.counts.columns):
            data[c] = self.counts.values[:, k]
        return pd.DataFrame(data, index=pd.Index(self.locus_names, name="name"))


@dataclass
class CombinedTable:
    """Loci significant in at least one test (R's ``treeWAS.combined`` table).

    ``score`` and ``p_value`` map test name to an array aligned with
    ``names`` (``NaN`` where the locus is not significant for that test).
    """

    names: list[str]
    locus: npt.NDArray[np.int64]
    score: dict[str, FloatArray]
    p_value: dict[str, FloatArray]
    counts: Optional[CountTable]
    #: adjusted q-values per test (present for ``"bh"`` / ``"by"``, else ``None``)
    q_value: Optional[dict[str, FloatArray]] = None

    def to_frame(self) -> Any:
        pd = _pandas()
        data: dict[str, Any] = {"locus": self.locus}
        for n, v in self.score.items():
            data[f"score.{n}"] = v
        for n, v in self.p_value.items():
            data[f"p_value.{n}"] = v
        if self.q_value is not None:
            for n, v in self.q_value.items():
                data[f"q_value.{n}"] = v
        if self.counts is not None:
            for k, c in enumerate(self.counts.columns):
                data[c] = self.counts.values[:, k]
        return pd.DataFrame(data, index=pd.Index(self.names, name="name"))


@dataclass
class NSubs:
    """Distribution of substitutions per simulated locus.

    Either a Poisson mean (``poisson_mean``) or ``counts[i]`` loci with
    ``names[i]`` substitutions.
    """

    poisson_mean: Optional[float] = None
    names: Optional[npt.NDArray[np.int64]] = None
    counts: Optional[FloatArray] = None


@dataclass
class PhenotypeReconstruction:
    """Phenotype at every node (tips first, then internal nodes).

    ``NaN`` marks an ambiguous node.  ``type`` / ``method`` are the
    reconstruction actually used (``"parsimony"`` / ``"ml"``,
    ``"discrete"`` / ``"continuous"``).
    """

    values: FloatArray
    node_names: list[str]
    type: str
    method: str


@dataclass
class TreeWasResult:
    """Everything :func:`treewas.treewas` computes."""

    #: ``"binary"``, ``"discrete"``, ``"continuous"`` or ``"categorical"``
    phen_kind: str
    phen_type: Optional[str]
    #: processed tree (individuals removed, midpoint-rooted if unrooted), Newick
    tree: str
    #: individuals after cleaning, in tree tip order
    sample_names: list[str]
    #: loci after cleaning
    locus_names: list[str]
    #: numeric phenotype as analysed (tip order)
    phen: FloatArray
    phen_rec: Optional[PhenotypeReconstruction]
    n_subs: NSubs
    #: Fitch parsimony score of every locus (when ``n_subs`` was computed)
    fitch_counts: Optional[npt.NDArray[np.uint32]]
    n_snps_sim: int
    #: results per test, in the order requested
    tests: dict[str, TestResult]
    #: names of the loci significant in at least one test (sorted)
    combined: list[str]
    combined_table: CombinedTable
    #: categorical phenotypes only
    pairwise: Optional[list[PairResult]]
    #: ``(id, reason)``
    removed_individuals: list[tuple[str, str]]
    #: ``(id, n_na, reason)``
    removed_loci: list[tuple[str, int, str]]
    warnings: list[str]
    notices: list[str]
    #: reconstruction of the real loci, nodes x loci (``keep_reconstruction``)
    snps_rec: Optional[FloatArray] = None
    #: simulated tip genotypes, tips x simulated loci, ``uint8`` with 2 =
    #: missing (``keep_simulated``)
    snps_sim: Optional[npt.NDArray[np.uint8]] = None
    snps_sim_rec: Optional[FloatArray] = None
    timings: dict[str, float] = field(default_factory=dict)
    #: the seed actually used (the given one, or the one drawn when none was
    #: given): rerunning with it reproduces the run
    seed: int = 0
    #: ``"native"``, ``"reference-r"`` or ``"upstream-r"``
    mode: str = "native"

    def __getitem__(self, test: str) -> TestResult:
        return self.tests[test]

    def to_frame(self) -> Any:
        """pandas DataFrame with one row per locus.

        Columns ``<test>.score``, ``<test>.p_value``, ``<test>.significant``
        for every test and ``significant_any``.  The ``.significant`` flags are
        the loci of each test's :attr:`TestResult.significant` table (which
        applies the native tie tolerance), as in ``significant.tsv``.
        """
        pd = _pandas()
        data: dict[str, Any] = {}
        any_sig = np.zeros(len(self.locus_names), dtype=bool)
        for n, t in self.tests.items():
            sig = np.zeros(len(self.locus_names), dtype=bool)
            if t.significant is not None:
                sig[np.asarray(t.significant.locus, dtype=np.int64) - 1] = True
            any_sig |= sig
            data[f"{n}.score"] = t.corr_dat
            data[f"{n}.p_value"] = t.p_values
            if t.q_values is not None:
                data[f"{n}.q_value"] = t.q_values
            data[f"{n}.significant"] = sig
        data["significant_any"] = any_sig
        return pd.DataFrame(data, index=pd.Index(self.locus_names, name="locus"))

    def significant(self) -> Any:
        """pandas DataFrame of the loci significant in at least one test."""
        return self.combined_table.to_frame()

    def summary(self) -> str:
        """Short human-readable summary."""
        lines = [
            f"treeWAS: {len(self.sample_names)} individuals, "
            f"{len(self.locus_names)} loci, {self.n_snps_sim} simulated loci, "
            f"{self.phen_kind} phenotype"
        ]
        for n, t in self.tests.items():
            k = 0 if t.significant is None else len(t.significant.names)
            lines.append(f"  {n}: threshold {t.threshold:.4g}, {k} significant")
        lines.append(f"  {len(self.combined)} locus/loci significant in any test")
        return "\n".join(lines)

    def __repr__(self) -> str:
        return f"<TreeWasResult: {self.summary()}>"
