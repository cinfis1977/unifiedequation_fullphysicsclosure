from __future__ import annotations

import numpy as np

from weak_route_free_cp_dilation_v1 import RouteFreeContractiveHistorySystem

Array = np.ndarray


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _hermitize(a: Array) -> Array:
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


def _matrix_exp_eig(a: Array, t: float) -> Array:
    vals, vecs = np.linalg.eig(_c128(a))
    inv_vecs = np.linalg.inv(vecs)
    return _c128(vecs @ np.diag(np.exp(vals * float(t))) @ inv_vecs)


def _matrix_exp_bin_integral(a: Array, lo: float, hi: float) -> Array:
    a_arr = _c128(a)
    delta = _matrix_exp_eig(a_arr, float(hi)) - _matrix_exp_eig(a_arr, float(lo))
    return _c128(np.linalg.solve(a_arr, delta))


def cp_correlation_bin(
    system: RouteFreeContractiveHistorySystem,
    coupling_modes: Array,
    *,
    dL: float,
    lag_index: int,
) -> Array:
    """Stationary CP auxiliary correlation bin for a chosen port coupling.

    In contractive coordinates, `A + A^dagger = -D` and the canonical stationary
    covariance with noise `D` is the identity. For lag t >= 0, the correlation
    kernel is G^dagger exp(A t) G. This is a CP noise-correlation candidate, not
    the retarded response kernel C exp(A t) B.
    """

    step = max(float(dL), 1.0e-12)
    lag = max(int(lag_index), 0)
    integral = _matrix_exp_bin_integral(system.generator, float(lag) * step, float(lag + 1) * step)
    g = _c128(coupling_modes)
    return _c128(g.conj().T @ integral @ g)


def block_toeplitz_from_lags(coeffs: list[Array]) -> Array:
    if not coeffs:
        raise ValueError("coeffs must not be empty")
    n_lag = len(coeffs)
    n_mode = coeffs[0].shape[0]
    out = np.zeros((n_lag * n_mode, n_lag * n_mode), dtype=np.complex128)
    for row in range(n_lag):
        for col in range(n_lag):
            lag = abs(row - col)
            coeff = _c128(coeffs[lag])
            if row >= col:
                out[row * n_mode : (row + 1) * n_mode, col * n_mode : (col + 1) * n_mode] = coeff
            else:
                out[row * n_mode : (row + 1) * n_mode, col * n_mode : (col + 1) * n_mode] = coeff.conj().T
    return _c128(out)


def min_block_toeplitz_eig(coeffs: list[Array]) -> float:
    block = block_toeplitz_from_lags(coeffs)
    return float(np.min(np.linalg.eigvalsh(_hermitize(block))).real)


__all__ = [
    "block_toeplitz_from_lags",
    "cp_correlation_bin",
    "min_block_toeplitz_eig",
]
