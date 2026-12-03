"""Public functions of the ``treewas`` package."""

from __future__ import annotations

import os
from collections.abc import Mapping, Sequence
from typing import Any, NamedTuple, Optional, Union

import numpy as np
import numpy.typing as npt

from . import _treewas
from ._inputs import (
    TreeWasError,
    correction_input,
    genotype_array,
    n_subs_input,
    numeric_phenotype,
    phenotype_input,
    snps_and_names,
    tree_text,
)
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

__all__ = [
    "treewas",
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
]

TreeLike = Union[str, "os.PathLike[str]"]
SnpsLike = Any  # numpy array or pandas DataFrame
PhenLike = Any  # mapping, pandas Series or (names, values)
NSubsLike = Union[None, float, Sequence[float], Mapping[int, float], npt.NDArray[Any]]
FloatArray = npt.NDArray[np.float64]


def _counts(d: Optional[dict[str, Any]]) -> Optional[CountTable]:
    return None if d is None else CountTable(list(d["columns"]), d["values"])


def _sig(d: Optional[dict[str, Any]]) -> Optional[SignificantTable]:
    if d is None:
        return None
    return SignificantTable(
        names=list(d["names"]),
        locus=d["locus"],
        p_value=d["p_value"],
        q_value=d.get("q_value"),
        score=d["score"],
        counts=_counts(d["counts"]),
    )


def _build_result(r: dict[str, Any]) -> TreeWasResult:
    tests = {
        t["name"]: TestResult(
            name=t["name"],
            corr_dat=t["corr_dat"],
            corr_sim=t["corr_sim"],
            p_values=t["p_vals"],
            q_values=t.get("q_vals"),
            threshold=t["threshold"],
            min_p=t["min_p"],
            n_nan_sim=t["n_nan_sim"],
            significant=_sig(t["sig"]),
        )
        for t in r["tests"]
    }
    ct = r["combined_table"]
    combined_table = CombinedTable(
        names=list(ct["names"]),
        locus=ct["locus"],
        score=ct["score"],
        p_value=ct["p_value"],
        q_value=ct.get("q_value"),
        counts=_counts(ct["counts"]),
    )
    pairwise = None
    if r["pairwise"] is not None:
        pairwise = [
            PairResult(
                name=p["name"],
                levels=list(p["levels"]),
                loci=p["loci"],
                locus_names=list(p["locus_names"]),
                pw_sig=p["pw_sig"],
                tests={
                    t["name"]: PairwiseTest(
                        name=t["name"],
                        corr_dat=t["corr_dat"],
                        corr_sim=t["corr_sim"],
                        p_values=t["p_vals"],
                        q_values=t.get("q_vals"),
                        threshold=t["threshold"],
                        min_p=t["min_p"],
                        sig_indices=t["sig_indices"],
                        sig_names=list(t["sig_names"]),
                    )
                    for t in p["tests"]
                },
                counts=CountTable(list(p["counts"]["columns"]), p["counts"]["values"]),
            )
            for p in r["pairwise"]
        ]
    pr = r["phen_rec"]
    ns = r["n_subs"]
    return TreeWasResult(
        phen_kind=r["phen_kind"],
        phen_type=r["phen_type"],
        tree=r["tree"],
        sample_names=list(r["sample_names"]),
        locus_names=list(r["locus_names"]),
        phen=r["phen"],
        phen_rec=None
        if pr is None
        else PhenotypeReconstruction(
            pr["values"], list(pr["node_names"]), pr["type"], pr["method"]
        ),
        n_subs=NSubs(ns.get("poisson_mean"), ns.get("names"), ns.get("counts")),
        fitch_counts=r["fitch_counts"],
        n_snps_sim=r["n_snps_sim"],
        tests=tests,
        combined=list(r["combined"]),
        combined_table=combined_table,
        pairwise=pairwise,
        removed_individuals=list(r["removed_individuals"]),
        removed_loci=list(r["removed_loci"]),
        warnings=list(r["warnings"]),
        notices=list(r["notices"]),
        snps_rec=r.get("snps_rec"),
        snps_sim=r.get("snps_sim"),
        snps_sim_rec=r.get("snps_sim_rec"),
        timings=dict(r["timings"]),
        seed=int(r["seed"]),
        mode=str(r["mode"]),
    )


def treewas(
    snps: SnpsLike,
    phen: PhenLike,
    tree: TreeLike,
    *,
    sample_names: Optional[Sequence[Any]] = None,
    locus_names: Optional[Sequence[Any]] = None,
    phen_type: Optional[str] = None,
    tests: Sequence[str] = ("terminal", "simultaneous", "subsequent"),
    n_snps_sim: Optional[int] = None,
    n_subs: NSubsLike = None,
    n_subs_poisson: Optional[float] = None,
    correct_prop: bool = False,
    snps_reconstruction: str = "parsimony",
    snps_sim_reconstruction: str = "parsimony",
    phen_reconstruction: Optional[str] = None,
    na_rm: bool = True,
    p_value: float = 0.01,
    p_value_correct: Union[str, bool, None] = "bonf",
    p_value_by: str = "count",
    seed: Optional[int] = None,
    mode: str = "native",
    phen_transform: str = "none",
    pairwise: bool = True,
    keep_simulated: bool = False,
    keep_reconstruction: bool = False,
    keep_pairwise_null: bool = False,
    sum_mode: Optional[str] = None,
    threads: Optional[int] = None,
    poly_threshold: float = 0.01,
) -> TreeWasResult:
    """Run treeWAS (Collins & Didelot 2018) on a genotype matrix, a phenotype
    and a phylogenetic tree.

    This is a port of R's ``treeWAS()`` for a user-supplied tree.  ``mode``
    selects the implementation family: ``"native"`` (default) runs the method
    of *reference R* (treeWAS + phangorn with the patches of
    ``validation/patches``) with a modern, thread-count independent random
    generator and Monte-Carlo p-values; ``"reference-r"`` is bit-reproducible
    against reference R for the same ``seed``; ``"upstream-r"`` additionally
    replays the bugs of the unpatched package.

    Parameters
    ----------
    snps
        Genotypes, individuals x loci: a 2-D numpy array (``bool``, integer
        0/1, or float with ``NaN`` for missing values; C or Fortran order) or
        a pandas ``DataFrame`` (index = individuals, columns = loci).  For
        arrays, pass ``sample_names`` (and optionally ``locus_names``;
        default ``"1"..."m"``).
    phen
        Phenotype: a mapping ``{individual: value}``, a pandas ``Series``
        indexed by individual, or a ``(names, values)`` pair.  Values are
        numeric or strings; ``None`` / ``NaN`` mean missing.  Two distinct
        values give a binary phenotype, more are continuous (numeric) or
        categorical (strings); override with ``phen_type``.
    tree
        Newick string or path to a Newick file (``.gz`` allowed); tip labels
        are the individual names.  Unrooted trees are midpoint-rooted.
    sample_names, locus_names
        Row / column names of a numpy ``snps`` (override pandas labels).
    phen_type
        ``None`` (infer), ``"discrete"``, ``"continuous"`` or
        ``"categorical"``.
    tests
        Subset of ``"terminal"``, ``"simultaneous"``, ``"subsequent"``.
    n_snps_sim
        Number of simulated null loci (default 10 x the number of loci).
    n_subs
        Substitutions per simulated locus: a sequence ``counts[i]`` = weight
        of ``i + 1`` substitutions, or a mapping ``{n_substitutions: count}``.
        As in R's ``treeWAS()``, a single number is a distribution with one
        class (every locus gets exactly one substitution).  Default: Fitch
        parsimony of the real loci.
    n_subs_poisson
        Instead of ``n_subs``: draw the number of substitutions per locus
        from a Poisson distribution with this mean (not an R driver feature).
    correct_prop
        Marginal-corrected (phi) terminal and subsequent scores.
    snps_reconstruction, snps_sim_reconstruction, phen_reconstruction
        ``"parsimony"`` (ACCTRAN) or ``"ML"`` (R's defaults: parsimony;
        ``phen_reconstruction=None`` means ``"parsimony"``).
    na_rm
        Remove loci with more than 75 % missing values.
    p_value, p_value_correct, p_value_by
        Significance level (or FDR q-value level for ``"bh"`` / ``"by"``),
        correction (``"bonf"``, ``"bh"``, ``"by"``, ``"fdr"`` [R literal],
        ``"none"``) and threshold by ``"count"`` or ``"density"`` of the null
        scores (ignored for ``"bh"`` / ``"by"``).
    seed
        Random seed: any non-negative integer in native mode, a 32-bit
        integer in the R modes.  If omitted a seed is drawn and returned in
        ``result.seed``.
    mode
        ``"native"``, ``"reference-r"`` or ``"upstream-r"`` (see above).
    phen_transform
        ``"none"`` (default) or ``"rank"`` (average ranks of a numeric
        phenotype, as the vignette's ``phen.cont.rank``).
    pairwise
        Run the pairwise post-hoc tests of categorical phenotypes.
    keep_simulated, keep_reconstruction
        Also return the simulated matrix / the reconstructions (memory
        heavy).
    keep_pairwise_null
        Keep the null scores of the pairwise tests.
    sum_mode
        ``"fast"`` or ``"r80"`` (R's 80-bit sums, bit-exact but slower);
        default ``"fast"`` in native mode, ``"r80"`` in the R modes.
    threads
        Number of threads, at least 1 (default: all cores).
    poly_threshold
        Minimum minor-allele frequency of simulated null loci, in ``[0, 0.5)``
        (default ``0.01``, R's hardcoded ``polyThres``).  Simulated loci need
        at least ``max(1, n_tips * poly_threshold)`` copies of each allele;
        ``0.0`` disables the frequency cutoff while still requiring every
        simulated locus to be polymorphic.

    Returns
    -------
    TreeWasResult
        See its attributes; ``.to_frame()`` and ``.significant()`` give
        pandas DataFrames.

    Raises
    ------
    TreeWasError
        (a ``ValueError``) for invalid or inconsistent input;
        ``FileNotFoundError`` / ``OSError`` for unreadable tree files.
    """
    arr, rows, cols = snps_and_names(snps, sample_names, locus_names)
    if rows is None:
        raise TreeWasError(
            "sample_names is required when snps is not a pandas DataFrame"
        )
    phen_names, phen_values = phenotype_input(phen)
    raw = _treewas.run_treewas(
        arr,
        rows,
        cols,
        phen_names,
        phen_values,
        tree_text(tree),
        phen_type=phen_type,
        tests=list(tests),
        n_snps_sim=n_snps_sim,
        n_subs=n_subs_input(n_subs),
        n_subs_poisson=n_subs_poisson,
        correct_prop=correct_prop,
        snps_reconstruction=snps_reconstruction,
        snps_sim_reconstruction=snps_sim_reconstruction,
        phen_reconstruction=phen_reconstruction or "parsimony",
        na_rm=na_rm,
        p_value=p_value,
        p_value_correct=correction_input(p_value_correct),
        p_value_by=p_value_by,
        seed=seed,
        mode=mode,
        phen_transform=phen_transform,
        pairwise=pairwise,
        keep_simulated=keep_simulated,
        keep_reconstruction=keep_reconstruction,
        keep_pairwise_null=keep_pairwise_null,
        sum_mode=sum_mode,
        threads=threads,
        poly_threshold=poly_threshold,
    )
    return _build_result(raw)


# ---------------------------------------------------------------------------
# building blocks
# ---------------------------------------------------------------------------


def fitch_n_subs(
    snps: SnpsLike,
    tree: TreeLike,
    *,
    sample_names: Optional[Sequence[Any]] = None,
    locus_names: Optional[Sequence[Any]] = None,
) -> npt.NDArray[np.uint32]:
    """Fitch parsimony score (minimum number of substitutions) of every locus.

    Port of ``get.fitch.n.mts``.  Missing genotypes are wildcards.  Without
    ``sample_names`` (and for plain arrays) the rows are assumed to be in the
    tip order of the tree.  Multifurcations are scored exactly (R resolves
    them randomly).
    """
    arr, rows, cols = snps_and_names(snps, sample_names, locus_names)
    return _treewas.fitch_n_subs(arr, tree_text(tree), rows, cols)


class SnpReconstruction(NamedTuple):
    """Ancestral reconstruction of genotypes."""

    #: nodes x loci (tips first, then internal nodes); fractional values mark
    #: ambiguous parsimony nodes, ``NaN`` = missing
    values: FloatArray
    node_names: list[str]
    #: the processed (pruningwise, rooted) tree whose node ids the rows use
    tree: str


def reconstruct_snps(
    snps: SnpsLike,
    tree: TreeLike,
    *,
    method: str = "parsimony",
    sample_names: Optional[Sequence[Any]] = None,
    locus_names: Optional[Sequence[Any]] = None,
) -> SnpReconstruction:
    """Reconstruct the genotype of every node of the tree for every locus.

    ``method`` is ``"parsimony"`` (ACCTRAN) or ``"ML"``.  Unrooted trees are
    midpoint-rooted first, as in treeWAS.  Without ``sample_names`` the rows
    are assumed to be in tip order.
    """
    arr, rows, cols = snps_and_names(snps, sample_names, locus_names)
    v, names, newick = _treewas.reconstruct_snps(arr, tree_text(tree), method, rows, cols)
    return SnpReconstruction(v, names, newick)


def reconstruct_phenotype(
    phen: PhenLike,
    tree: TreeLike,
    *,
    method: str = "parsimony",
    continuous: bool = False,
) -> PhenotypeReconstruction:
    """Reconstruct a numeric phenotype at every node of the tree.

    ``method`` is ``"parsimony"`` or ``"ML"``; ``continuous=True`` forces
    maximum-likelihood ancestral estimation (``fastAnc``).  As in treeWAS, a
    parsimony request for a phenotype with more than 75 % distinct values is
    switched to ML (see the returned ``type``).
    """
    names, values = numeric_phenotype(phen)
    v, node_names, typ, meth = _treewas.reconstruct_phenotype(
        names, values, tree_text(tree), method, continuous
    )
    return PhenotypeReconstruction(v, node_names, typ, meth)


class _SimulationBase(NamedTuple):
    #: tips x loci, ``uint8`` (0/1)
    snps: npt.NDArray[np.uint8]
    #: tip labels of the (processed) tree, row order of ``snps``
    sample_names: list[str]


class Simulation(_SimulationBase):
    """Simulated genotypes at the tips (``snps``, ``sample_names``).

    A two-field tuple; the ``seed`` attribute is the seed that was used (the
    given one, or the freshly drawn one when ``seed=None``).
    """

    seed: int = 0


def simulate_snps(
    tree: TreeLike,
    n_snps: int,
    n_subs: Union[None, float, Sequence[float], Mapping[int, float]] = None,
    seed: Optional[int] = None,
    *,
    mode: str = "native",
    poisson_mean: Optional[float] = None,
    poly_threshold: float = 0.01,
) -> Simulation:
    """Simulate unassociated loci along the tree (port of ``snp.sim``).

    ``n_subs`` is a distribution of substitutions per locus (see
    :func:`treewas.treewas`; a single number is a one-class distribution);
    ``poisson_mean`` instead draws the numbers from a Poisson distribution.
    ``poly_threshold`` (in ``[0, 0.5)``, default ``0.01``) sets the minimum
    minor-allele frequency of simulated loci (at least one copy of each allele
    is always required).
    With ``mode="reference-r"`` and the same ``seed`` the matrix equals
    reference R's ``snp.sim`` output (``"upstream-r"``: upstream's, including
    its invalid edge order).
    With ``seed=None`` a fresh random seed is drawn (so repeated calls differ);
    it is available as ``result.seed``.
    """
    ns = n_subs_input(n_subs)
    if ns is None and poisson_mean is None:
        raise TreeWasError("n_subs (or poisson_mean) is required")
    m, names, used = _treewas.simulate_snps(
        tree_text(tree),
        n_snps,
        ns,
        seed,
        mode,
        poisson_mean,
        poly_threshold,
    )
    sim = Simulation(m, names)
    sim.seed = used
    return sim


def _matrix(x: Any) -> Any:
    return genotype_array(x) if not isinstance(x, np.ndarray) else x


def _vec(x: Any) -> FloatArray:
    if hasattr(x, "to_numpy"):
        x = x.to_numpy()
    return np.ascontiguousarray(np.asarray(x, dtype=np.float64).ravel())


def terminal_score(
    snps: SnpsLike,
    phen: Any,
    *,
    correct_prop: bool = False,
    categorical: bool = False,
) -> FloatArray:
    """Score 1 of every locus: genotype vs phenotype at the tips.

    ``snps`` is tips x loci and ``phen`` the numeric phenotype of the same
    rows (``NaN`` = missing; numeric codes if ``categorical``).
    """
    return _treewas.terminal_score(_matrix(snps), _vec(phen), correct_prop, categorical)


def simultaneous_score(
    snps_rec: SnpsLike,
    phen_rec: Any,
    tree: TreeLike,
    *,
    categorical: bool = False,
) -> FloatArray:
    """Score 2: simultaneous changes of genotype and phenotype along branches.

    ``snps_rec`` and ``phen_rec`` are reconstructions at all nodes (see
    :func:`reconstruct_snps`, :func:`reconstruct_phenotype`), ``tree`` the
    same tree that was used for them.
    """
    return _treewas.simultaneous_score(
        _matrix(snps_rec), _vec(phen_rec), tree_text(tree), categorical
    )


def subsequent_score(
    snps_rec: SnpsLike,
    phen_rec: Any,
    tree: TreeLike,
    *,
    correct_prop: bool = False,
    categorical: bool = False,
) -> FloatArray:
    """Score 3: genotype and phenotype co-occurrence integrated along branches."""
    return _treewas.subsequent_score(
        _matrix(snps_rec), _vec(phen_rec), tree_text(tree), correct_prop, categorical
    )


# ---------------------------------------------------------------------------
# readers
# ---------------------------------------------------------------------------


class SnpTable(NamedTuple):
    """Genotype matrix read from a file."""

    #: individuals x loci; ``uint8`` 0/1, or ``float32`` with ``NaN`` if
    #: any value is missing
    snps: npt.NDArray[Any]
    sample_names: list[str]
    locus_names: list[str]

    def to_frame(self) -> Any:
        """pandas DataFrame (index = individuals, columns = loci)."""
        from ._result import _pandas

        return _pandas().DataFrame(
            self.snps, index=self.sample_names, columns=self.locus_names
        )


def read_snps(
    path: Union[str, "os.PathLike[str]"],
    *,
    transpose: bool = False,
    delimiter: Optional[str] = None,
    id_column: Union[int, str, None] = None,
) -> SnpTable:
    """Read a genotype matrix from a TSV/CSV (optionally ``.gz``) or Parquet
    (``.parquet``/``.pq``) file.

    The file has individuals in rows and loci in columns (``transpose=True``
    for the opposite).  Values are 0/1; ``NA``, ``NaN``, empty, ``.``, ``-``
    and ``?`` (or Parquet nulls) are missing.  ``id_column`` selects the row
    id column by header/column name or 0-based position (default: pandas index
    column in Parquet, else the first column).
    """
    a, rows, cols = _treewas.read_snps(os.fspath(path), transpose, delimiter, id_column)
    if (a == 2).any():
        f = a.astype(np.float32)
        f[a == 2] = np.nan
        a = f
    return SnpTable(a, rows, cols)


def read_phen(
    path: Union[str, "os.PathLike[str]"],
    *,
    column: Union[int, str, None] = None,
    id_column: Union[int, str, None] = None,
    delimiter: Optional[str] = None,
    header: Optional[bool] = None,
) -> dict[str, Union[float, str, None]]:
    """Read a phenotype table (TSV/CSV, optionally ``.gz``, or Parquet) into
    ``{individual: value}``.

    Values are floats if every non-missing value is numeric, else strings;
    missing values are ``None``.  ``column`` / ``id_column`` select columns
    by header name or 0-based position (default: pandas index column in
    Parquet, else id first, value second).
    """
    names, numeric, raw = _treewas.read_phen(
        os.fspath(path), column, id_column, delimiter, header
    )
    if numeric is not None:
        return {
            n: (None if raw[i] is None else float(numeric[i]))
            for i, n in enumerate(names)
        }
    return dict(zip(names, raw))
