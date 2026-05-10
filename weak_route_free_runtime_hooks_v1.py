from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from weak_route_free_augmented_memory_v1 import RouteFreeAugmentedMemory, zero_route_free_augmented_memory
from weak_route_free_exact_history_kernel_v1 import route_free_exact_history_raw_operator_history
from weak_route_free_bridge_adapter_v1 import RouteFreeBridgeState, RouteFreeWeakBridgeAdapter
from weak_route_free_lamb_shift_v1 import route_free_dissipative_lamb_shift_history
from weak_route_free_split_augmented_memory_v1 import (
    RouteFreeSplitAugmentedMemory,
    zero_route_free_split_augmented_memory,
)

Array = np.ndarray


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _f64(a: object) -> Array:
    return np.asarray(a, dtype=np.float64)


@dataclass(frozen=True)
class RouteFreeRuntimePoint:
    energy_gev: float
    L_km: float
    x: Any
    dx_dL: Array
    h_sm: Array


def route_free_bridge_state(
    adapter: RouteFreeWeakBridgeAdapter,
    point: RouteFreeRuntimePoint,
) -> RouteFreeBridgeState:
    return adapter.build_state(
        energy_gev=float(point.energy_gev),
        x=point.x,
        dx_dL=_f64(point.dx_dL),
        h_sm=_c128(point.h_sm),
    )


def route_free_h_geo(
    adapter: RouteFreeWeakBridgeAdapter,
    point: RouteFreeRuntimePoint,
) -> Array:
    return route_free_bridge_state(adapter, point).h_geo.copy()


def route_free_fixed_flavor_connection() -> Array:
    return np.zeros((3, 3), dtype=np.complex128)


def route_free_instantaneous_raw_operator_history(
    adapter: RouteFreeWeakBridgeAdapter,
    point: RouteFreeRuntimePoint,
    *,
    max_lags: int,
) -> tuple[Array, Array, tuple[Array, ...]]:
    """Diagnostic-only instantaneous CP family in raw-operator-history shape.

    This is not an exact-history memory closure. It exists only to define the
    minimal runtime data shape produced by the route-free pullback while the
    nonlocal lag kernel is still being derived.
    """

    state = route_free_bridge_state(adapter, point)
    n_mode = len(state.lindblad_ops)
    gamma = np.zeros((n_mode, n_mode), dtype=np.complex128)
    for idx, rate in enumerate(state.lindblad_rates):
        gamma[idx, idx] = complex(max(float(rate), 0.0))
    weights = np.zeros((max(int(max_lags), 0), n_mode, n_mode), dtype=np.complex128)
    return gamma, weights, tuple(op.copy() for op in state.lindblad_ops)


def route_free_q_sector_raw_operator_exact_history(
    adapter: RouteFreeWeakBridgeAdapter,
    point: RouteFreeRuntimePoint,
    *,
    dL: float,
    max_lags: int,
) -> tuple[Array, Array, tuple[Array, ...]]:
    state = route_free_bridge_state(adapter, point)
    return route_free_exact_history_raw_operator_history(
        state,
        dL=float(dL),
        max_lags=int(max_lags),
    )


def route_free_zero_augmented_memory(
    adapter: RouteFreeWeakBridgeAdapter,
    point: RouteFreeRuntimePoint,
) -> RouteFreeAugmentedMemory:
    return zero_route_free_augmented_memory(route_free_bridge_state(adapter, point))


def route_free_q_sector_dissipative_lamb_shift_history(
    adapter: RouteFreeWeakBridgeAdapter,
    point: RouteFreeRuntimePoint,
    *,
    dL: float,
    max_lags: int,
) -> tuple[Array, tuple[Array, ...], tuple[Array, ...]]:
    return route_free_dissipative_lamb_shift_history(
        route_free_bridge_state(adapter, point),
        dL=float(dL),
        max_lags=int(max_lags),
    )


def route_free_zero_split_augmented_memory(
    adapter: RouteFreeWeakBridgeAdapter,
    point: RouteFreeRuntimePoint,
) -> RouteFreeSplitAugmentedMemory:
    return zero_route_free_split_augmented_memory(route_free_bridge_state(adapter, point))


__all__ = [
    "RouteFreeRuntimePoint",
    "route_free_bridge_state",
    "route_free_fixed_flavor_connection",
    "route_free_h_geo",
    "route_free_instantaneous_raw_operator_history",
    "route_free_q_sector_dissipative_lamb_shift_history",
    "route_free_q_sector_raw_operator_exact_history",
    "route_free_zero_split_augmented_memory",
    "route_free_zero_augmented_memory",
]
