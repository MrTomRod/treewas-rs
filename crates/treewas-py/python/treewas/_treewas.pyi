"""Type stubs of the native module (internal; use the `treewas` package)."""

from typing import Any, Optional, Sequence

import numpy as np
import numpy.typing as npt

__version__: str

class TreeWasError(ValueError): ...

def run_treewas(
    snps: npt.NDArray[Any],
    sample_names: list[str],
    locus_names: Optional[list[str]],
    phen_names: list[str],
    phen_values: npt.NDArray[np.float64] | list[Optional[str]],
    tree: str,
    *,
    phen_type: Optional[str] = ...,
    tests: Sequence[str] = ...,
    n_snps_sim: Optional[int] = ...,
    n_subs: float | tuple[list[int], list[float]] | None = ...,
    n_subs_poisson: Optional[float] = ...,
    correct_prop: bool = ...,
    snps_reconstruction: str = ...,
    snps_sim_reconstruction: str = ...,
    phen_reconstruction: str = ...,
    na_rm: bool = ...,
    p_value: float = ...,
    p_value_correct: str = ...,
    p_value_by: str = ...,
    seed: Optional[int] = ...,
    mode: str = ...,
    phen_transform: str = ...,
    pairwise: bool = ...,
    keep_simulated: bool = ...,
    keep_reconstruction: bool = ...,
    keep_pairwise_null: bool = ...,
    sum_mode: Optional[str] = ...,
    threads: Optional[int] = ...,
    poly_threshold: float = ...,
) -> dict[str, Any]: ...
def fitch_n_subs(
    snps: npt.NDArray[Any],
    tree: str,
    sample_names: Optional[list[str]] = ...,
    locus_names: Optional[list[str]] = ...,
) -> npt.NDArray[np.uint32]: ...
def reconstruct_snps(
    snps: npt.NDArray[Any],
    tree: str,
    method: str = ...,
    sample_names: Optional[list[str]] = ...,
    locus_names: Optional[list[str]] = ...,
) -> tuple[npt.NDArray[np.float64], list[str], str]: ...
def reconstruct_phenotype(
    names: list[str],
    values: npt.NDArray[np.float64],
    tree: str,
    method: str = ...,
    continuous: bool = ...,
) -> tuple[npt.NDArray[np.float64], list[str], str, str]: ...
def simulate_snps(
    tree: str,
    n_snps: int,
    n_subs: float | tuple[list[int], list[float]] | None = ...,
    seed: Optional[int] = ...,
    mode: str = ...,
    poisson_mean: Optional[float] = ...,
    poly_threshold: float = ...,
) -> tuple[npt.NDArray[np.uint8], list[str], int]: ...
def terminal_score(
    snps: npt.NDArray[Any],
    phen: npt.NDArray[np.float64],
    correct_prop: bool = ...,
    categorical: bool = ...,
) -> npt.NDArray[np.float64]: ...
def simultaneous_score(
    snps_rec: npt.NDArray[Any],
    phen_rec: npt.NDArray[np.float64],
    tree: str,
    categorical: bool = ...,
) -> npt.NDArray[np.float64]: ...
def subsequent_score(
    snps_rec: npt.NDArray[Any],
    phen_rec: npt.NDArray[np.float64],
    tree: str,
    correct_prop: bool = ...,
    categorical: bool = ...,
) -> npt.NDArray[np.float64]: ...
def read_snps(
    path: str,
    transpose: bool = ...,
    delimiter_: Optional[str] = ...,
    id_column: int | str | None = ...,
) -> tuple[npt.NDArray[np.uint8], list[str], list[str]]: ...
def read_phen(
    path: str,
    column: int | str | None = ...,
    id_column: int | str | None = ...,
    delimiter_: Optional[str] = ...,
    header: Optional[bool] = ...,
) -> tuple[list[str], Optional[npt.NDArray[np.float64]], list[Optional[str]]]: ...
