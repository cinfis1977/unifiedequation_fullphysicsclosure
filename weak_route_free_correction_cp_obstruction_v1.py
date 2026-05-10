from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from weak_route_free_cp_correlation_kernel_v1 import block_toeplitz_from_lags
from weak_route_free_nonautonomous_fdt_v1 import RouteFreeNonAutonomousFDTPath

Array = np.ndarray


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _hermitize(a: Array) -> Array:
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


@dataclass(frozen=True)
class RouteFreeCorrectionCPObstruction:
    correction_lag0_min_eig: float
    correction_lag0_max_eig: float
    correction_lag0_nonhermiticity: float
    correction_block_min_eig: float
    correction_block_nonhermiticity: float
    response_block_min_eig: float
    response_block_nonhermiticity: float
    correction_norm: float
    response_norm: float
    correction_over_response: float


def _history_norm(values: tuple[Array, ...]) -> float:
    return float(np.sqrt(sum(float(np.linalg.norm(value) ** 2) for value in values)))


def _block_min_eig(values: tuple[Array, ...]) -> float:
    block = block_toeplitz_from_lags([_c128(value) for value in values])
    return float(np.min(np.linalg.eigvalsh(_hermitize(block))).real)


def _block_nonhermiticity(values: tuple[Array, ...]) -> float:
    block = block_toeplitz_from_lags([_c128(value) for value in values])
    return float(np.linalg.norm(block - block.conj().T))


def correction_cp_obstruction(path: RouteFreeNonAutonomousFDTPath) -> RouteFreeCorrectionCPObstruction:
    corrections = tuple(_c128(value) for value in path.interval_correction_bins)
    responses = tuple(_c128(value) for value in path.interval_response_bins)
    if not corrections:
        raise ValueError("path must contain at least one correction interval")
    lag0 = _hermitize(corrections[0])
    correction_norm = _history_norm(corrections)
    response_norm = _history_norm(responses)
    return RouteFreeCorrectionCPObstruction(
        correction_lag0_min_eig=float(np.min(np.linalg.eigvalsh(lag0)).real),
        correction_lag0_max_eig=float(np.max(np.linalg.eigvalsh(lag0)).real),
        correction_lag0_nonhermiticity=float(np.linalg.norm(corrections[0] - corrections[0].conj().T)),
        correction_block_min_eig=_block_min_eig(corrections),
        correction_block_nonhermiticity=_block_nonhermiticity(corrections),
        response_block_min_eig=_block_min_eig(responses),
        response_block_nonhermiticity=_block_nonhermiticity(responses),
        correction_norm=correction_norm,
        response_norm=response_norm,
        correction_over_response=correction_norm / max(response_norm, 1.0e-300),
    )


def correction_cp_obstruction_summary(obstruction: RouteFreeCorrectionCPObstruction) -> dict[str, float]:
    return {
        "correction_lag0_min_eig": float(obstruction.correction_lag0_min_eig),
        "correction_lag0_max_eig": float(obstruction.correction_lag0_max_eig),
        "correction_lag0_nonhermiticity": float(obstruction.correction_lag0_nonhermiticity),
        "correction_block_min_eig": float(obstruction.correction_block_min_eig),
        "correction_block_nonhermiticity": float(obstruction.correction_block_nonhermiticity),
        "response_block_min_eig": float(obstruction.response_block_min_eig),
        "response_block_nonhermiticity": float(obstruction.response_block_nonhermiticity),
        "correction_norm": float(obstruction.correction_norm),
        "response_norm": float(obstruction.response_norm),
        "correction_over_response": float(obstruction.correction_over_response),
    }


__all__ = [
    "RouteFreeCorrectionCPObstruction",
    "correction_cp_obstruction",
    "correction_cp_obstruction_summary",
]
