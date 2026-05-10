from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

import weak_route_free_kernel_v1 as rf

Array = np.ndarray


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _f64(a: object) -> Array:
    return np.asarray(a, dtype=np.float64)


def _state_vector(x: Any) -> Array:
    if hasattr(x, "as_vector"):
        return _f64(x.as_vector())
    if all(hasattr(x, name) for name in ("q", "p", "phi_lock", "chi_eb", "xi_ord")):
        return _f64([x.q, x.p, x.phi_lock, x.chi_eb, x.xi_ord])
    arr = _f64(x).reshape(-1)
    if arr.size < rf.SUBSTRATE_DIM:
        raise ValueError("substrate state must contain q,p,phi_lock,chi_eb,xi_ord")
    return arr[: rf.SUBSTRATE_DIM]


@dataclass(frozen=True)
class RouteFreeChannel:
    channel_type: str
    source_flavor: int
    target_flavor: int

    def __post_init__(self) -> None:
        if self.channel_type not in {"appearance", "disappearance"}:
            raise ValueError("channel_type must be 'appearance' or 'disappearance'")
        if int(self.source_flavor) not in range(rf.FLAVOR_DIM):
            raise ValueError("source_flavor must be 0, 1, or 2")
        if int(self.target_flavor) not in range(rf.FLAVOR_DIM):
            raise ValueError("target_flavor must be 0, 1, or 2")
        if self.channel_type == "appearance" and int(self.source_flavor) == int(self.target_flavor):
            raise ValueError("appearance requires source_flavor != target_flavor")
        if self.channel_type == "disappearance" and int(self.source_flavor) != int(self.target_flavor):
            raise ValueError("disappearance requires source_flavor == target_flavor")


@dataclass(frozen=True)
class RouteFreeBridgeState:
    kernel: rf.RouteFreeWeakKernel
    transport: Array
    covariance: Array
    h_geo: Array
    lindblad_rates: tuple[float, ...]
    lindblad_ops: tuple[Array, ...]


class RouteFreeWeakBridgeAdapter:
    """Diagnostic-only adapter for the route-free weak kernel.

    This class intentionally does not implement the old exact_bridge API. The
    old API lacks explicit H_SM and source/target flavor inputs; supporting it
    here would reintroduce hidden defaults or semantic channel-name inference.
    """

    def __init__(self, *, channel: RouteFreeChannel, mu_w: float) -> None:
        self.channel = channel
        self.mu_w = float(mu_w)
        if self.mu_w <= 0.0:
            raise ValueError("mu_w must be positive")

    def build_state(
        self,
        *,
        energy_gev: float,
        x: Any,
        dx_dL: Array,
        h_sm: Array,
    ) -> RouteFreeBridgeState:
        omega = 1.267 / max(float(energy_gev), 1.0e-12)
        kernel = rf.build_route_free_kernel(
            h_sm=_c128(h_sm),
            x=_state_vector(x),
            dx_dL=_f64(dx_dL),
            mu_w=self.mu_w,
            omega=omega,
        )
        if self.channel.channel_type == "appearance":
            transport, covariance = rf.appearance_transport(
                kernel,
                int(self.channel.source_flavor),
                int(self.channel.target_flavor),
            )
        else:
            transport, covariance = rf.disappearance_transport(kernel, int(self.channel.source_flavor))
        h_geo = rf.h_geo_from_edge_covariance(covariance, float(energy_gev))
        rates, ops = rf.lindblad_family_from_edge_covariance(covariance)
        return RouteFreeBridgeState(
            kernel=kernel,
            transport=_c128(transport),
            covariance=_c128(covariance),
            h_geo=_c128(h_geo),
            lindblad_rates=tuple(float(r) for r in rates),
            lindblad_ops=tuple(_c128(op) for op in ops),
        )

    def h_geo(
        self,
        *,
        energy_gev: float,
        x: Any,
        dx_dL: Array,
        h_sm: Array,
    ) -> Array:
        return self.build_state(energy_gev=energy_gev, x=x, dx_dL=dx_dL, h_sm=h_sm).h_geo.copy()

    def lindblad_family(
        self,
        *,
        energy_gev: float,
        x: Any,
        dx_dL: Array,
        h_sm: Array,
    ) -> tuple[tuple[float, ...], tuple[Array, ...]]:
        state = self.build_state(energy_gev=energy_gev, x=x, dx_dL=dx_dL, h_sm=h_sm)
        return state.lindblad_rates, tuple(op.copy() for op in state.lindblad_ops)

    def connection(self) -> Array:
        return np.zeros((rf.FLAVOR_DIM, rf.FLAVOR_DIM), dtype=np.complex128)


__all__ = [
    "RouteFreeBridgeState",
    "RouteFreeChannel",
    "RouteFreeWeakBridgeAdapter",
]
