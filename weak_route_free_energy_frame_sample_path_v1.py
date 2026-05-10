from __future__ import annotations

import numpy as np

Array = np.ndarray


def substrate_rhs(_L: float, x: Array) -> Array:
    drive = np.asarray([0.006, -0.004, 0.003, -0.002, 0.001], dtype=float)
    restoring = np.asarray([0.02, 0.015, 0.01, 0.012, 0.008], dtype=float)
    center = np.asarray([0.04, -0.02, 0.2, -0.1, 0.95], dtype=float)
    return np.asarray(drive - restoring * (np.asarray(x, dtype=float) - center), dtype=float)


def h_sm_fn(L: float, _x: Array, _energy_gev: float) -> Array:
    base = np.asarray(
        [
            [0.20, 0.03 + 0.02j, -0.01 + 0.015j],
            [0.03 - 0.02j, -0.06, 0.025 - 0.012j],
            [-0.01 - 0.015j, 0.025 + 0.012j, -0.14],
        ],
        dtype=np.complex128,
    )
    shape = np.asarray(
        [
            [0.01, -0.004 + 0.003j, 0.002 - 0.001j],
            [-0.004 - 0.003j, -0.006, 0.003 + 0.002j],
            [0.002 + 0.001j, 0.003 - 0.002j, -0.004],
        ],
        dtype=np.complex128,
    )
    return np.asarray(base + np.sin(0.7 * float(L)) * shape, dtype=np.complex128)


def sample_x0() -> Array:
    return np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float)


__all__ = ["h_sm_fn", "sample_x0", "substrate_rhs"]
