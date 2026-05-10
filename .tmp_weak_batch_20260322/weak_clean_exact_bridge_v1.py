from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any

import numpy as np

from weak_clean_physical_topology_v1 import CleanChannelGeometry, RouteMode
from weak_uploaded_hsub_complete_full_graph_primitive_source_term_family_v1 import (
    build_complete_full_graph_primitive_source_term_family_hsub_block_differentials,
    build_complete_full_graph_primitive_source_term_family_hsub_blocks,
)

Array = np.ndarray


def _c128(a: Any) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _f64(a: Any) -> Array:
    return np.asarray(a, dtype=np.float64)


def _hermitize(a: Array) -> Array:
    return 0.5 * (_c128(a) + _c128(a).conj().T)


def _safe_angle(z: complex) -> float:
    if abs(z) <= 1e-18:
        return 0.0
    return float(np.angle(z))


def _phase_derivative(theta_minus: float, theta_plus: float, domega: float) -> float:
    dtheta = float(np.angle(np.exp(1j * (theta_plus - theta_minus))))
    return dtheta / max(2.0 * domega, 1e-12)


def _trace_lambda(a: Array, lam: Array) -> complex:
    return 0.5 * complex(np.trace(_c128(a) @ _c128(lam)))


def _matrix_exponential(a: Array) -> Array:
    vals, vecs = np.linalg.eig(_c128(a))
    inv_vecs = np.linalg.inv(vecs)
    exp_vals = np.diag(np.exp(vals))
    return _c128(vecs @ exp_vals @ inv_vecs)


def _matrix_exponential_frechet(a: Array, da: Array) -> Array:
    vals, vecs = np.linalg.eig(_c128(a))
    inv_vecs = np.linalg.inv(vecs)
    e_tilde = inv_vecs @ _c128(da) @ vecs
    exp_vals = np.exp(vals)
    lam_i = vals[:, None]
    lam_j = vals[None, :]
    diff = lam_i - lam_j
    numer = exp_vals[:, None] - exp_vals[None, :]
    f = np.broadcast_to(exp_vals[:, None], diff.shape).astype(np.complex128).copy()
    mask = np.abs(diff) > 1.0e-12
    f[mask] = numer[mask] / diff[mask]
    return _c128(vecs @ (f * e_tilde) @ inv_vecs)


def _unitary_factor(a: Array) -> Array:
    gram = _hermitize(_c128(a).conj().T @ _c128(a))
    vals, vecs = np.linalg.eigh(gram)
    inv_sqrt = vecs @ np.diag(1.0 / np.sqrt(np.clip(vals.real, 1e-12, None))) @ vecs.conj().T
    return _c128(a) @ _c128(inv_sqrt)


def _topology_for_channel(channel_type: str, is_antinu: bool, phase_amp: float, frac_width: float) -> list[RouteMode]:
    from weak_clean_physical_topology_v1 import topology_for_channel

    return topology_for_channel(
        channel_type=str(channel_type),
        is_antinu=bool(is_antinu),
        phase_amp=float(phase_amp),
        frac_width=float(frac_width),
    )


def _history_tail_lag_budget_from_weights(
    gamma_inst: Array,
    weights: Array,
    dL: float,
    min_lags: int,
    max_lags: int,
    tail_tol: float,
) -> int:
    _ = gamma_inst
    _ = max(float(dL), 1.0e-12)
    min_lags = max(int(min_lags), 0)
    max_lags = max(int(max_lags), min_lags)
    tail_tol = max(float(tail_tol), 1.0e-18)
    weights_arr = np.asarray(weights)
    if weights_arr.ndim == 2:
        slice_norms = np.asarray([float(np.linalg.norm(np.asarray(weights_arr[n], dtype=np.float64), ord=2)) for n in range(weights_arr.shape[0])], dtype=np.float64)
    elif weights_arr.ndim == 3:
        slice_norms = np.asarray([float(np.linalg.norm(_c128(weights_arr[n]), ord=2)) for n in range(weights_arr.shape[0])], dtype=np.float64)
    else:
        raise ValueError("weights must be (n_lag,n_mode) or (n_lag,n_mode,n_mode)")
    total = float(np.sum(slice_norms))
    if total <= 0.0:
        return min_lags
    tail = total
    for n, norm in enumerate(slice_norms):
        tail -= float(norm)
        if n >= min_lags and tail <= tail_tol * total:
            return min(n, max_lags)
    return max_lags


def _compress_raw_operator_matrix_history_to_component_family(
    gamma_inst: Array,
    weights: Array,
    ops: tuple[Array, ...],
    *,
    tol: float = 1.0e-15,
) -> tuple[tuple[float, ...], tuple[tuple[float, ...], ...], tuple[Array, ...]]:
    gamma_mat = _hermitize(_c128(gamma_inst))
    weights_arr = _c128(np.asarray(weights, dtype=np.complex128))
    if weights_arr.ndim != 3:
        raise ValueError("weights must be (n_lag,n_mode,n_mode)")
    total = _hermitize(gamma_mat + np.sum(weights_arr, axis=0))
    evals, vecs = np.linalg.eigh(total)
    order = np.argsort(evals.real)[::-1]

    gamma_out: list[float] = []
    weights_out: list[tuple[float, ...]] = []
    ops_out: list[Array] = []
    lag_count = int(weights_arr.shape[0])

    for idx in order:
        eig = float(evals[idx].real)
        if eig <= tol:
            continue
        vec = _c128(vecs[:, idx])
        pivot = int(np.argmax(np.abs(vec)))
        if abs(vec[pivot]) > tol:
            vec = vec * np.exp(-1j * np.angle(vec[pivot]))
        op_mix = np.zeros_like(_c128(ops[0]))
        for coeff, op in zip(vec, ops):
            op_mix = op_mix + complex(coeff) * _c128(op)
        op_norm = float(np.linalg.norm(op_mix))
        if op_norm <= tol:
            continue
        op_mix = _c128(op_mix / op_norm)

        g_inst = max(float(np.real(np.vdot(vec, gamma_mat @ vec))), 0.0)
        lag_vals: list[float] = []
        for n in range(lag_count):
            lag_vals.append(max(float(np.real(np.vdot(vec, weights_arr[n] @ vec))), 0.0))
        if g_inst <= tol and sum(lag_vals) <= tol:
            continue
        gamma_out.append(g_inst)
        weights_out.append(tuple(lag_vals))
        ops_out.append(op_mix)

    if gamma_out:
        return tuple(gamma_out), tuple(weights_out), tuple(ops_out)

    # conservative fallback: retain the original raw operators with diagonal weights only
    diag_gamma = np.maximum(np.real(np.diag(gamma_mat)), 0.0)
    diag_weights = np.maximum(np.real(np.diagonal(weights_arr, axis1=1, axis2=2)), 0.0)
    keep = [i for i in range(len(ops)) if float(diag_gamma[i]) > tol or float(np.sum(diag_weights[:, i])) > tol]
    if not keep:
        return (0.0,), ((0.0,) * lag_count,), (_c128(LAMBDA_3),)
    return (
        tuple(float(diag_gamma[i]) for i in keep),
        tuple(tuple(float(diag_weights[n, i]) for n in range(lag_count)) for i in keep),
        tuple(_c128(ops[i]) for i in keep),
    )


LAMBDA_3 = _c128([[1, 0, 0], [0, -1, 0], [0, 0, 0]])
LAMBDA_8 = _c128((1.0 / math.sqrt(3.0)) * np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]], dtype=np.complex128))


@dataclass(frozen=True)
class ExactBridgeSnapshot:
    sigma2: tuple[float, float, float]
    delta_modes: tuple[float, float, float]
    lambda_modes: tuple[float, float, float]
    omega_even_modes: tuple[float, float, float]
    omega_odd_modes: tuple[float, float, float]
    phi_gate_modes: tuple[float, float, float]
    gamma3: float
    gamma8: float
    drive_frequency: float
    drive_phase: float
    drive_width_km: float
    xi_target: float
    q0: float
    p0: float
    phi0: float
    chi0: float
    xi0: float


@dataclass(frozen=True)
class MicroscopicQuadraticKernel:
    omega: float
    M_E: Array
    M_Q: Array
    Gamma_E: Array
    Gamma_Q: Array
    B_E: Array
    B_Q: Array
    K_EE: Array
    K_QQ: Array
    K_EQ: Array


@dataclass(frozen=True)
class MicroscopicQuadraticKernelDifferential:
    M_E: Array
    M_Q: Array
    Gamma_E: Array
    Gamma_Q: Array
    B_E: Array
    B_Q: Array
    K_EE: Array
    K_QQ: Array
    K_EQ: Array


@dataclass(frozen=True)
class RawMemoryExactOperatorEntry:
    op: Array
    amplitude: float
    energy_gev: float
    kernel: MicroscopicQuadraticKernel
    basis: Array


class WeakCleanExactBridge:
    """Clean weak bridge from linearized quadratic substrate dynamics using strict cycle-return transport."""

    def __init__(
        self,
        geometry: CleanChannelGeometry,
        *,
        dm31_ref_eV2: float,
        matter_density_gcc: float = 2.6,
        electron_fraction: float = 0.5,
        transport_mode: str = "strict_cycle",
        k_common_scale: float = 1.0,
        aux_v2_scale: float = 1.0,
    ) -> None:
        self.geometry = geometry
        self.dm31_ref_eV2 = float(dm31_ref_eV2)
        self.mu_w = max(abs(self.dm31_ref_eV2), 1e-8)
        self.matter_density_gcc = float(matter_density_gcc)
        self.electron_fraction = float(electron_fraction)
        self.transport_mode = str(transport_mode)
        self.k_common_scale = float(k_common_scale)
        self.aux_v2_scale = float(aux_v2_scale)
        if self.transport_mode != "strict_cycle":
            raise ValueError(
                "WeakCleanExactBridge no longer supports fallback transport modes; "
                "use transport_mode='strict_cycle'."
            )
        if self.k_common_scale <= 0.0:
            raise ValueError("k_common_scale must be > 0")
        if self.aux_v2_scale < 0.0:
            raise ValueError("aux_v2_scale must be >= 0")
        self.weak_dim = 3
        route_ref = _topology_for_channel(
            channel_type=str(self.geometry.channel_type),
            is_antinu=bool(self.geometry.is_antinu),
            phase_amp=1.0,
            frac_width=float(self.geometry.frac_width),
        )
        self.edge_dim = len(route_ref)
        # Running weak kernel is now routed through a direct symbolic full-graph
        # generator together with explicit uploaded-style sector term families
        # H_CT / H_RT / H_bubble / H_plane / H_coup / H_mis over the running
        # coordinate graph, carrying:
        #   x_{i,a}, q_i, b_i, b_{i,2}, phi_i, tau_i, kappa_i, y_{i,mn}, y_{ij,mn}
        # and then reduced back to the running edge/env blocks.
        self.env_dim = 5 + self.edge_dim
        self.edge_projectors = tuple(np.diag(np.eye(self.edge_dim, dtype=np.float64)[i]).astype(np.complex128) for i in range(self.edge_dim))
        self._quadratic_kernel_cache: dict[tuple[Any, ...], tuple[list[RouteMode], MicroscopicQuadraticKernel]] = {}
        self._kernel_jacobian_cache: dict[
            tuple[Any, ...],
            tuple[list[RouteMode], MicroscopicQuadraticKernel, MicroscopicQuadraticKernelDifferential],
        ] = {}
        self._reference_snapshot_fast_cache: ExactBridgeSnapshot | None = None
        self._mode_observables_cache: dict[tuple[Any, ...], tuple[Array, Array, Array, Array, Array, Array, Array]] = {}
        self._response_matrix_cache: dict[tuple[Any, ...], Array] = {}
        self._corr_time_cache: dict[tuple[Any, ...], float] = {}
        self._edge_quantities_cache: dict[tuple[Any, ...], tuple[list[RouteMode], Array, Array, Array, Array, Array]] = {}
        self._response_base_cache: dict[tuple[Any, ...], tuple[Any, ...]] = {}
        self._raw_exact_history_cache: dict[tuple[Any, ...], tuple[int, Array, Array, tuple[Array, ...]]] = {}

    def _x_key(self, x: Any) -> tuple[float, float, float, float, float]:
        return (
            float(getattr(x, "q", 0.0)),
            float(getattr(x, "p", 0.0)),
            float(getattr(x, "phi_lock", 0.0)),
            float(getattr(x, "chi_eb", 0.0)),
            float(getattr(x, "xi_ord", 1.0)),
        )

    @staticmethod
    def _cache_set(cache: dict[tuple[Any, ...], Any], key: tuple[Any, ...], value: Any, *, max_items: int = 64) -> None:
        cache[key] = value
        if len(cache) > max_items:
            cache.pop(next(iter(cache)))

    def _kernel_cache_key(
        self,
        energy_gev: float,
        x: Any,
        *,
        shift: str | None = None,
        eps: float = 0.0,
    ) -> tuple[Any, ...]:
        return (
            "kernel",
            str(self.geometry.channel),
            str(self.geometry.channel_type),
            bool(self.geometry.is_antinu),
            float(energy_gev),
            self._x_key(x),
            str(shift),
            float(eps),
            str(self.transport_mode),
            float(self.k_common_scale),
            float(self.aux_v2_scale),
        )

    def _state_cache_key(self, prefix: str, energy_gev: float, x: Any) -> tuple[Any, ...]:
        return (
            str(prefix),
            str(self.geometry.channel),
            str(self.geometry.channel_type),
            bool(self.geometry.is_antinu),
            float(energy_gev),
            self._x_key(x),
            str(self.transport_mode),
            float(self.k_common_scale),
            float(self.aux_v2_scale),
        )

    def _phase31(self, energy_gev: float) -> float:
        return 1.267 * self.mu_w * max(self.geometry.baseline_km, 1.0) / max(float(energy_gev), 1e-6)

    def _state_scale(self) -> float:
        return float(min(0.08, 1.6 * math.sqrt(self.mu_w)))

    def _oscillation_active_energy(self) -> float:
        # The clean geometric bridge should concentrate where the atmospheric-scale
        # transport phase is O(1), not at the arithmetic center of a wide true-energy
        # support. Use the first-maximum scale as the natural active band anchor.
        l_km = max(float(self.geometry.baseline_km), 1e-6)
        e_star = (2.0 * 1.267 * self.mu_w * l_km) / math.pi
        return float(max(e_star, 0.20))

    def _reference_energy(self) -> float:
        if str(self.geometry.channel_type) == "disappearance":
            return self._oscillation_active_energy()
        return float(max(self.geometry.mean_E, 0.20))

    def _active_band_parameters(self) -> tuple[float, float]:
        e_support = max(float(self.geometry.mean_E), 0.20)
        e_active = self._oscillation_active_energy()
        e0 = min(e_support, e_active)
        sigma_e = max(0.65 * e0 * (1.0 + 0.35 * float(self.geometry.frac_width)), 0.30)
        return float(e0), float(sigma_e)

    def _energy_resonance_scale(self, energy_gev: float) -> float:
        e0, sigma_e = self._active_band_parameters()
        z = (float(energy_gev) - e0) / sigma_e
        return float(math.exp(-0.5 * z * z))

    def _auxiliary_hybrid_scale(self, energy_gev: float, x: Any) -> float:
        s = self._state_scale()
        band = self._energy_resonance_scale(energy_gev)
        phi_lock = float(getattr(x, "phi_lock", 0.0))
        chi_eb = float(getattr(x, "chi_eb", 0.0))
        xi_ord = float(getattr(x, "xi_ord", 1.0))
        support = 0.55 + 0.45 * min(max(xi_ord, 0.0), 1.2)
        phase_mix = 1.0 + 0.60 * abs(phi_lock) + 0.45 * abs(chi_eb)
        return float((0.40 + 2.20 * s) * band * support * phase_mix)

    def _auxiliary_sheet_scale(self, energy_gev: float, x: Any) -> float:
        s = self._state_scale()
        band = self._energy_resonance_scale(energy_gev)
        phase_amp = math.tanh(max(self._phase31(energy_gev), 0.0))
        phi_lock = float(getattr(x, "phi_lock", 0.0))
        chi_eb = float(getattr(x, "chi_eb", 0.0))
        xi_ord = float(getattr(x, "xi_ord", 1.0))
        order_support = 0.70 + 0.30 * min(max(xi_ord, 0.0), 1.25)
        phase_support = 1.0 + 0.80 * abs(phi_lock) + 0.65 * abs(chi_eb)
        dispersive_window = 0.35 + 0.65 * band
        return float(
            self.aux_v2_scale
            * (0.30 + 2.80 * s)
            * (0.35 + 0.65 * phase_amp)
            * dispersive_window
            * order_support
            * phase_support
        )

    def _active_band_nodes(self) -> tuple[Array, Array]:
        if str(self.geometry.channel_type) != "disappearance":
            e_ref = self._reference_energy()
            return np.asarray([e_ref], dtype=float), np.asarray([1.0], dtype=float)

        e0, sigma_e = self._active_band_parameters()
        e_lo = max(float(self.geometry.support_lo), 0.20)
        e_hi = max(float(self.geometry.support_hi), e_lo + 1e-6)
        lo = max(e_lo, e0 - 2.0 * sigma_e)
        hi = min(e_hi, e0 + 2.0 * sigma_e)
        if hi <= lo + 1e-9:
            nodes = np.asarray([min(max(e0, e_lo), e_hi)], dtype=float)
            return nodes, np.asarray([1.0], dtype=float)
        nodes = np.linspace(lo, hi, 5, dtype=float)
        weights = np.asarray([self._energy_resonance_scale(float(e)) for e in nodes], dtype=float)
        weights = np.clip(weights, 1e-12, None)
        weights /= np.sum(weights)
        return nodes, weights

    def _route_modes(self, energy_gev: float, x: Any) -> list[RouteMode]:
        phase_amp = math.tanh(max(self._phase31(energy_gev), 0.0))
        base = _topology_for_channel(
            channel_type=str(self.geometry.channel_type),
            is_antinu=bool(self.geometry.is_antinu),
            phase_amp=phase_amp,
            frac_width=float(self.geometry.frac_width),
        )
        s = self._state_scale()
        band_scale = self._energy_resonance_scale(energy_gev)
        q = float(getattr(x, "q", 0.0))
        p = float(getattr(x, "p", 0.0))
        phi_lock = float(getattr(x, "phi_lock", 0.0))
        chi_eb = float(getattr(x, "chi_eb", 0.0))
        xi_ord = float(getattr(x, "xi_ord", 1.0))
        out: list[RouteMode] = []
        for m in base:
            delay = float(m.delay + s * q * (0.45 + 0.25 * abs(m.orientation)))
            lock = float(min(max(m.lock + 0.55 * s * (xi_ord - 1.0), 0.0), 1.2))
            gate_phase = float(band_scale * (m.gate_phase + 0.45 * s * phi_lock))
            holo_phase = float(band_scale * (m.holo_phase + s * (0.95 * chi_eb * m.orientation + 0.20 * p)))
            out.append(
                RouteMode(
                    name=m.name,
                    weight=float(m.weight),
                    delay=delay,
                    lock=lock,
                    gate_phase=gate_phase,
                    holo_phase=holo_phase,
                    orientation=float(m.orientation),
                )
            )
        return out

    def _shift_primitive(self, arr: Array, shift: str | None, eps: float, orient: Array) -> Array:
        out = _f64(arr).copy()
        if shift == "delta":
            ramp = np.linspace(1.0, -1.0, out.size, dtype=float)
            out = out + eps * ramp
        elif shift == "omega_even":
            out = out + eps * np.ones(out.size, dtype=float)
        elif shift == "omega_odd":
            out = out + eps * orient
        elif shift == "lambda":
            out = out + eps * np.ones(out.size, dtype=float)
        elif shift == "phi_gate":
            out = out + eps * np.ones(out.size, dtype=float)
        return out

    def _shift_primitive_derivative(self, arr: Array, shift: str | None, orient: Array) -> Array:
        out = np.zeros_like(_f64(arr), dtype=float)
        if shift == "delta":
            out = np.linspace(1.0, -1.0, out.size, dtype=float)
        elif shift == "omega_even":
            out = np.ones(out.size, dtype=float)
        elif shift == "omega_odd":
            out = _f64(orient)
        elif shift == "phi_gate":
            out = np.ones(out.size, dtype=float)
        elif shift == "lambda":
            base = _f64(arr)
            out = np.where((base > 0.0) & (base < 1.2), 1.0, 0.0)
        return out

    @staticmethod
    def _dabs(arr: Array, darr: Array) -> Array:
        x = _f64(arr)
        dx = _f64(darr)
        out = np.zeros_like(x, dtype=float)
        mask = np.abs(x) > 1.0e-12
        out[mask] = np.sign(x[mask]) * dx[mask]
        return out

    @staticmethod
    def _dclip_one_minus(locks: Array, dlocks: Array) -> Array:
        l = _f64(locks)
        dl = _f64(dlocks)
        out = np.zeros_like(l, dtype=float)
        mask = l < 1.0
        out[mask] = -dl[mask]
        return out

    @staticmethod
    def _dsqrt_nonnegative(x: float, dx: float) -> float:
        if x <= 1.0e-12:
            return 0.0
        return 0.5 * dx / math.sqrt(x)

    def _ordered_basis(self, C: Array) -> tuple[Array, Array]:
        vals, vecs = np.linalg.eigh(_hermitize(C))
        order = np.argsort(vals.real)[::-1]
        vals = np.clip(vals[order].real, 0.0, None)
        vecs = vecs[:, order]
        return vals, vecs

    def _weak_basis(self, C: Array, basis_ref: Array | None = None) -> tuple[Array, Array]:
        vals, vecs = self._ordered_basis(C)
        if basis_ref is None:
            basis = vecs[:, : self.weak_dim].copy()
            sel_vals = vals[: self.weak_dim].copy()
            for i in range(basis.shape[1]):
                idx = int(np.argmax(np.abs(basis[:, i])))
                phase = np.angle(basis[idx, i])
                basis[:, i] *= np.exp(-1j * phase)
                if np.real(basis[idx, i]) < 0.0:
                    basis[:, i] *= -1.0
            return sel_vals, basis

        overlaps = np.abs(basis_ref.conj().T @ vecs)
        remaining = list(range(vecs.shape[1]))
        perm: list[int] = []
        for i in range(basis_ref.shape[1]):
            best = max(remaining, key=lambda j: overlaps[i, j])
            perm.append(best)
            remaining.remove(best)
        basis = vecs[:, perm].copy()
        sel_vals = vals[perm].copy()
        for i in range(basis.shape[1]):
            ov = complex(np.vdot(basis_ref[:, i], basis[:, i]))
            if abs(ov) > 1e-12:
                basis[:, i] *= np.exp(-1j * np.angle(ov))
            if np.real(np.vdot(basis_ref[:, i], basis[:, i])) < 0.0:
                basis[:, i] *= -1.0
        return sel_vals, basis

    def _cycle_time(self, energy_gev: float) -> float:
        phase31 = max(self._phase31(energy_gev), 1e-6)
        return float((2.0 * math.pi) / phase31)

    def _phase_space_generator(self, kernel: MicroscopicQuadraticKernel) -> Array:
        zeros_ee = np.zeros((self.edge_dim, self.edge_dim), dtype=np.complex128)
        zeros_eq = np.zeros((self.edge_dim, self.env_dim), dtype=np.complex128)
        zeros_qe = np.zeros((self.env_dim, self.edge_dim), dtype=np.complex128)
        zeros_qq = np.zeros((self.env_dim, self.env_dim), dtype=np.complex128)
        eye_e = np.eye(self.edge_dim, dtype=np.complex128)
        eye_q = np.eye(self.env_dim, dtype=np.complex128)
        inv_me = np.linalg.inv(kernel.M_E)
        inv_mq = np.linalg.inv(kernel.M_Q)
        ge = kernel.Gamma_E + kernel.B_E
        gq = kernel.Gamma_Q + kernel.B_Q
        qe = kernel.K_EQ.conj().T
        return np.block(
            [
                [zeros_ee, eye_e, zeros_eq, zeros_eq],
                [-inv_me @ kernel.K_EE, -inv_me @ ge, -inv_me @ kernel.K_EQ, zeros_eq],
                [zeros_qe, zeros_qe, zeros_qq, eye_q],
                [-inv_mq @ qe, zeros_qe, -inv_mq @ kernel.K_QQ, -inv_mq @ gq],
            ]
        )

    def _phase_space_generator_derivative(
        self,
        kernel: MicroscopicQuadraticKernel,
        dkernel: MicroscopicQuadraticKernelDifferential,
    ) -> Array:
        zeros_ee = np.zeros((self.edge_dim, self.edge_dim), dtype=np.complex128)
        zeros_eq = np.zeros((self.edge_dim, self.env_dim), dtype=np.complex128)
        zeros_qe = np.zeros((self.env_dim, self.edge_dim), dtype=np.complex128)
        zeros_qq = np.zeros((self.env_dim, self.env_dim), dtype=np.complex128)
        inv_me = np.linalg.inv(kernel.M_E)
        inv_mq = np.linalg.inv(kernel.M_Q)
        dinv_me = -inv_me @ dkernel.M_E @ inv_me
        dinv_mq = -inv_mq @ dkernel.M_Q @ inv_mq
        ge = kernel.Gamma_E + kernel.B_E
        gq = kernel.Gamma_Q + kernel.B_Q
        dge = dkernel.Gamma_E + dkernel.B_E
        dgq = dkernel.Gamma_Q + dkernel.B_Q
        qe = kernel.K_EQ.conj().T
        dqe = dkernel.K_EQ.conj().T
        return np.block(
            [
                [zeros_ee, zeros_ee, zeros_eq, zeros_eq],
                [
                    -(dinv_me @ kernel.K_EE + inv_me @ dkernel.K_EE),
                    -(dinv_me @ ge + inv_me @ dge),
                    -(dinv_me @ kernel.K_EQ + inv_me @ dkernel.K_EQ),
                    zeros_eq,
                ],
                [zeros_qe, zeros_qe, zeros_qq, zeros_qq],
                [
                    -(dinv_mq @ qe + inv_mq @ dqe),
                    zeros_qe,
                    -(dinv_mq @ kernel.K_QQ + inv_mq @ dkernel.K_QQ),
                    -(dinv_mq @ gq + inv_mq @ dgq),
                ],
            ]
        )

    def _edge_transport_unitary(self, kernel: MicroscopicQuadraticKernel, time_scale: float) -> Array:
        generator = self._phase_space_generator(kernel)
        u_full = _matrix_exponential(generator * float(time_scale))
        return _unitary_factor(u_full[: self.edge_dim, : self.edge_dim])

    def _edge_transport_amplitude(self, kernel: MicroscopicQuadraticKernel, time_scale: float) -> Array:
        generator = self._phase_space_generator(kernel)
        u_full = _matrix_exponential(generator * float(time_scale))
        return _c128(u_full[: self.edge_dim, : self.edge_dim])

    def _edge_transport_amplitude_derivative(
        self,
        kernel: MicroscopicQuadraticKernel,
        dkernel: MicroscopicQuadraticKernelDifferential,
        time_scale: float,
    ) -> Array:
        generator = self._phase_space_generator(kernel)
        dgenerator = self._phase_space_generator_derivative(kernel, dkernel)
        du_full = _matrix_exponential_frechet(generator * float(time_scale), dgenerator * float(time_scale))
        return _c128(du_full[: self.edge_dim, : self.edge_dim])

    def _cycle_edge_operator(self, kernel: MicroscopicQuadraticKernel, energy_gev: float) -> Array:
        return self._edge_transport_unitary(kernel, self._cycle_time(energy_gev))

    def _cycle_edge_amplitude(self, kernel: MicroscopicQuadraticKernel, energy_gev: float) -> Array:
        return self._edge_transport_amplitude(kernel, self._cycle_time(energy_gev))

    def _cycle_edge_amplitude_derivative(
        self,
        kernel: MicroscopicQuadraticKernel,
        dkernel: MicroscopicQuadraticKernelDifferential,
        energy_gev: float,
    ) -> Array:
        return self._edge_transport_amplitude_derivative(kernel, dkernel, self._cycle_time(energy_gev))

    def _return_weight_vector(self, modes: list[RouteMode]) -> Array:
        weights = np.clip(_f64([m.weight for m in modes]), 1.0e-9, None)
        locks = np.clip(_f64([m.lock for m in modes]), 0.0, 1.2)
        occ_raw = weights * np.maximum(locks, 1.0e-6)
        occ_mean = max(float(np.mean(occ_raw)), 1.0e-12)
        return _f64(occ_raw / occ_mean)

    def _return_weight_vector_derivative(self, modes: list[RouteMode], shift: str) -> Array:
        weights = np.clip(_f64([m.weight for m in modes]), 1.0e-9, None)
        locks = np.clip(_f64([m.lock for m in modes]), 0.0, 1.2)
        orient = _f64([m.orientation for m in modes])
        dlocks = self._shift_primitive_derivative(locks, shift if shift == "lambda" else None, orient)
        occ_raw = weights * np.maximum(locks, 1.0e-6)
        d_occ_raw = weights * np.where(locks > 1.0e-6, dlocks, 0.0)
        occ_mean = max(float(np.mean(occ_raw)), 1.0e-12)
        d_occ_mean = float(np.mean(d_occ_raw))
        return _f64((d_occ_raw * occ_mean - occ_raw * d_occ_mean) / max(occ_mean * occ_mean, 1.0e-12))

    def _return_selector(self, modes: list[RouteMode], kernel: MicroscopicQuadraticKernel, energy_gev: float) -> Array:
        # Strict disappearance return should be built from the raw one-cycle
        # transfer amplitude, not from its unitary factor. Otherwise same-branch
        # return is over-coherent and the survival channels are artificially
        # lifted. Weight the branch return probability by route occupancy and
        # relock support so that poorly relocked branches do not contribute as
        # much coherent survival return after one substrate cycle.
        u_edge = self._cycle_edge_amplitude(kernel, energy_gev)
        occ_lock = self._return_weight_vector(modes)

        pi_ret = np.zeros((self.edge_dim, self.edge_dim), dtype=np.complex128)
        for i, proj in enumerate(self.edge_projectors):
            amp = proj @ u_edge @ proj
            ret_prob = float(np.real(np.trace(amp.conj().T @ amp)))
            pi_ret += complex(occ_lock[i] * ret_prob, 0.0) * proj
        return _c128(pi_ret)

    def _return_selector_derivative(
        self,
        modes: list[RouteMode],
        kernel: MicroscopicQuadraticKernel,
        dkernel: MicroscopicQuadraticKernelDifferential,
        energy_gev: float,
        shift: str,
    ) -> tuple[Array, Array]:
        u_edge = self._cycle_edge_amplitude(kernel, energy_gev)
        du_edge = self._cycle_edge_amplitude_derivative(kernel, dkernel, energy_gev)
        occ_lock = self._return_weight_vector(modes)
        d_occ_lock = self._return_weight_vector_derivative(modes, shift)

        pi_ret = np.zeros((self.edge_dim, self.edge_dim), dtype=np.complex128)
        d_pi_ret = np.zeros((self.edge_dim, self.edge_dim), dtype=np.complex128)
        for i, proj in enumerate(self.edge_projectors):
            amp = proj @ u_edge @ proj
            d_amp = proj @ du_edge @ proj
            ret_prob = float(np.real(np.trace(amp.conj().T @ amp)))
            d_ret_prob = 2.0 * float(np.real(np.trace(amp.conj().T @ d_amp)))
            pi_ret += complex(occ_lock[i] * ret_prob, 0.0) * proj
            d_pi_ret += complex(d_occ_lock[i] * ret_prob + occ_lock[i] * d_ret_prob, 0.0) * proj
        return _c128(pi_ret), _c128(d_pi_ret)

    def _quadratic_kernel(
        self,
        energy_gev: float,
        x: Any,
        *,
        shift: str | None = None,
        eps: float = 0.0,
    ) -> tuple[list[RouteMode], MicroscopicQuadraticKernel]:
        key = self._kernel_cache_key(energy_gev, x, shift=shift, eps=eps)
        cached = self._quadratic_kernel_cache.get(key)
        if cached is not None:
            modes_cached, kernel_cached = cached
            return list(modes_cached), kernel_cached
        modes = self._route_modes(energy_gev, x)
        weights = _f64([m.weight for m in modes])
        delays = _f64([m.delay for m in modes])
        locks = _f64([m.lock for m in modes])
        gates = _f64([m.gate_phase for m in modes])
        holos = _f64([m.holo_phase for m in modes])
        orient = _f64([m.orientation for m in modes])

        if shift == "delta":
            delays = self._shift_primitive(delays, shift, eps, orient)
        elif shift == "omega_even":
            holos = self._shift_primitive(holos, shift, eps, orient)
        elif shift == "omega_odd":
            holos = self._shift_primitive(holos, shift, eps, orient)
        elif shift == "lambda":
            locks = np.clip(self._shift_primitive(locks, shift, eps, orient), 0.0, 1.2)
        elif shift == "phi_gate":
            gates = self._shift_primitive(gates, shift, eps, orient)

        omega = 1.267 / max(float(energy_gev), 1e-6)
        phase_amp = math.tanh(max(self._phase31(energy_gev), 0.0))
        band_scale = self._energy_resonance_scale(energy_gev)
        geom_scale = float(max(phase_amp, 0.0)) * band_scale
        aux_scale = self._auxiliary_hybrid_scale(energy_gev, x)
        sheet_scale = self._auxiliary_sheet_scale(energy_gev, x)
        width = float(self.geometry.frac_width)
        blocks = build_complete_full_graph_primitive_source_term_family_hsub_blocks(
            mu_w=self.mu_w,
            channel_type=str(self.geometry.channel_type),
            phase_amp=float(phase_amp),
            weights=weights,
            delays=delays,
            locks=locks,
            gates=gates,
            holos=holos,
            orient=orient,
            geom_scale=geom_scale,
            aux_scale=aux_scale,
            sheet_scale=sheet_scale,
            width=width,
            k_common_scale=self.k_common_scale,
        )

        shifted_modes = [
            RouteMode(
                name=str(modes[i].name),
                weight=float(weights[i]),
                delay=float(delays[i]),
                lock=float(locks[i]),
                gate_phase=float(gates[i]),
                holo_phase=float(holos[i]),
                orientation=float(orient[i]),
            )
            for i in range(self.edge_dim)
        ]

        out = (shifted_modes, MicroscopicQuadraticKernel(
            omega=float(omega),
            M_E=blocks.M_E,
            M_Q=blocks.M_Q,
            Gamma_E=blocks.Gamma_E,
            Gamma_Q=blocks.Gamma_Q,
            B_E=blocks.B_E,
            B_Q=blocks.B_Q,
            K_EE=blocks.K_EE,
            K_QQ=blocks.K_QQ,
            K_EQ=blocks.K_EQ,
        ))
        self._cache_set(self._quadratic_kernel_cache, key, out)
        return list(out[0]), out[1]

    def _dynamic_blocks(self, kernel: MicroscopicQuadraticKernel) -> tuple[Array, Array, Array, Array]:
        omega = float(kernel.omega)
        D_E = kernel.K_EE - (omega**2) * kernel.M_E + 1j * omega * (kernel.Gamma_E + kernel.B_E)
        D_Q = kernel.K_QQ - (omega**2) * kernel.M_Q + 1j * omega * (kernel.Gamma_Q + kernel.B_Q)
        K_QE = kernel.K_EQ.conj().T
        Sigma_E = kernel.K_EQ @ np.linalg.inv(D_Q) @ K_QE
        R_E = np.linalg.inv(D_E - Sigma_E)
        return D_E, D_Q, Sigma_E, R_E

    def _kernel_jacobian_analytic(
        self,
        energy_gev: float,
        x: Any,
        shift: str,
    ) -> tuple[list[RouteMode], MicroscopicQuadraticKernel, MicroscopicQuadraticKernelDifferential]:
        key = (
            "kernel_jac",
            str(self.geometry.channel),
            str(self.geometry.channel_type),
            bool(self.geometry.is_antinu),
            float(energy_gev),
            self._x_key(x),
            str(shift),
            str(self.transport_mode),
            float(self.k_common_scale),
            float(self.aux_v2_scale),
        )
        cached = self._kernel_jacobian_cache.get(key)
        if cached is not None:
            modes_cached, kernel_cached, dkernel_cached = cached
            return list(modes_cached), kernel_cached, dkernel_cached
        response_base = self._response_base(energy_gev, x)
        modes0 = list(response_base[0])
        kernel0 = response_base[1]
        weights = _f64([m.weight for m in modes0])
        delays = _f64([m.delay for m in modes0])
        locks = np.clip(_f64([m.lock for m in modes0]), 0.0, 1.2)
        gates = _f64([m.gate_phase for m in modes0])
        holos = _f64([m.holo_phase for m in modes0])
        orient = _f64([m.orientation for m in modes0])

        d_delays = np.zeros_like(delays, dtype=float)
        d_locks = np.zeros_like(locks, dtype=float)
        d_gates = np.zeros_like(gates, dtype=float)
        d_holos = np.zeros_like(holos, dtype=float)
        if shift == "delta":
            d_delays = self._shift_primitive_derivative(delays, shift, orient)
        elif shift == "lambda":
            d_locks = self._shift_primitive_derivative(locks, shift, orient)
        elif shift == "phi_gate":
            d_gates = self._shift_primitive_derivative(gates, shift, orient)
        elif shift in {"omega_even", "omega_odd"}:
            d_holos = self._shift_primitive_derivative(holos, shift, orient)

        phase_amp = math.tanh(max(self._phase31(energy_gev), 0.0))
        band_scale = self._energy_resonance_scale(energy_gev)
        geom_scale = float(max(phase_amp, 0.0)) * band_scale
        aux_scale = self._auxiliary_hybrid_scale(energy_gev, x)
        sheet_scale = self._auxiliary_sheet_scale(energy_gev, x)
        width = float(self.geometry.frac_width)
        dblocks = build_complete_full_graph_primitive_source_term_family_hsub_block_differentials(
            mu_w=self.mu_w,
            channel_type=str(self.geometry.channel_type),
            phase_amp=float(phase_amp),
            weights=weights,
            delays=delays,
            locks=locks,
            gates=gates,
            holos=holos,
            orient=orient,
            d_delays=d_delays,
            d_locks=d_locks,
            d_gates=d_gates,
            d_holos=d_holos,
            geom_scale=geom_scale,
            aux_scale=aux_scale,
            sheet_scale=sheet_scale,
            width=width,
            k_common_scale=self.k_common_scale,
        )

        dk = MicroscopicQuadraticKernelDifferential(
            M_E=dblocks.M_E,
            M_Q=dblocks.M_Q,
            Gamma_E=dblocks.Gamma_E,
            Gamma_Q=dblocks.Gamma_Q,
            B_E=dblocks.B_E,
            B_Q=dblocks.B_Q,
            K_EE=dblocks.K_EE,
            K_QQ=dblocks.K_QQ,
            K_EQ=dblocks.K_EQ,
        )
        out = (modes0, kernel0, dk)
        self._cache_set(self._kernel_jacobian_cache, key, out)
        return list(out[0]), out[1], out[2]

    def _dynamic_block_derivatives(
        self,
        kernel: MicroscopicQuadraticKernel,
        dkernel: MicroscopicQuadraticKernelDifferential,
    ) -> tuple[Array, Array, Array, Array, Array, Array]:
        D_E, D_Q, Sigma_E, R_E = self._dynamic_blocks(kernel)
        omega = float(kernel.omega)
        dD_E = dkernel.K_EE - (omega**2) * dkernel.M_E + 1j * omega * (dkernel.Gamma_E + dkernel.B_E)
        dD_Q = dkernel.K_QQ - (omega**2) * dkernel.M_Q + 1j * omega * (dkernel.Gamma_Q + dkernel.B_Q)
        inv_DQ = np.linalg.inv(D_Q)
        K_QE = kernel.K_EQ.conj().T
        dK_QE = dkernel.K_EQ.conj().T
        dSigma_E = (
            dkernel.K_EQ @ inv_DQ @ K_QE
            + kernel.K_EQ @ inv_DQ @ dK_QE
            - kernel.K_EQ @ inv_DQ @ dD_Q @ inv_DQ @ K_QE
        )
        dR_E = -R_E @ (dD_E - dSigma_E) @ R_E
        return D_E, D_Q, Sigma_E, R_E, dSigma_E, dR_E

    def _disappearance_transport(
        self,
        energy_gev: float,
        x: Any,
        *,
        shift: str | None = None,
        eps: float = 0.0,
        basis_ref: Array | None = None,
    ) -> tuple[list[RouteMode], Array, Array, Array, Array, Array, Array, Array]:
        modes, kernel = self._quadratic_kernel(energy_gev, x, shift=shift, eps=eps)
        _, _, Sigma_E, R_E = self._dynamic_blocks(kernel)
        C_E = _hermitize(R_E.conj().T @ R_E)
        _, basis_w = self._weak_basis(C_E)
        Pi_ret = self._return_selector(modes, kernel, energy_gev)
        T_ret = _hermitize(R_E @ Pi_ret @ R_E)
        T_ret_B = _hermitize(R_E @ Pi_ret @ Sigma_E @ R_E)
        C_dis = _hermitize(T_ret.conj().T @ T_ret)
        _, basis_dis = self._weak_basis(C_dis, basis_ref=basis_ref if basis_ref is not None else basis_w)
        Sigma_ret = _hermitize(basis_dis.conj().T @ T_ret_B @ basis_dis)
        return modes, R_E, Sigma_E, C_dis, basis_dis, Sigma_ret, T_ret, T_ret_B

    def _edge_quantities(self, energy_gev: float, x: Any) -> tuple[list[RouteMode], Array, Array, Array, Array, Array]:
        key = self._state_cache_key("edge_quantities", energy_gev, x)
        cached = self._edge_quantities_cache.get(key)
        if cached is not None:
            modes, R_E, Sigma_E, C_E, vecs, Sigma_w = cached
            return list(modes), R_E.copy(), Sigma_E.copy(), C_E.copy(), vecs.copy(), Sigma_w.copy()
        if str(self.geometry.channel_type) == "disappearance":
            modes, R_E, Sigma_E, C_dis, basis_dis, Sigma_ret, _, _ = self._disappearance_transport(energy_gev, x)
            out = (list(modes), R_E.copy(), Sigma_E.copy(), C_dis.copy(), basis_dis.copy(), Sigma_ret.copy())
            self._cache_set(self._edge_quantities_cache, key, out)
            modes_o, R_E_o, Sigma_E_o, C_dis_o, basis_dis_o, Sigma_ret_o = out
            return list(modes_o), R_E_o.copy(), Sigma_E_o.copy(), C_dis_o.copy(), basis_dis_o.copy(), Sigma_ret_o.copy()
        modes, kernel = self._quadratic_kernel(energy_gev, x)
        _, _, Sigma_E, R_E = self._dynamic_blocks(kernel)
        C_E = _hermitize(R_E.conj().T @ R_E)
        _, vecs = self._weak_basis(C_E)
        Sigma_w = _hermitize(vecs.conj().T @ Sigma_E @ vecs)
        out = (list(modes), R_E.copy(), Sigma_E.copy(), C_E.copy(), vecs.copy(), Sigma_w.copy())
        self._cache_set(self._edge_quantities_cache, key, out)
        modes_o, R_E_o, Sigma_E_o, C_E_o, vecs_o, Sigma_w_o = out
        return list(modes_o), R_E_o.copy(), Sigma_E_o.copy(), C_E_o.copy(), vecs_o.copy(), Sigma_w_o.copy()

    def _response_base(self, energy_gev: float, x: Any) -> tuple[Any, ...]:
        key = self._state_cache_key("response_base", energy_gev, x)
        cached = self._response_base_cache.get(key)
        if cached is not None:
            return cached
        if str(self.geometry.channel_type) == "disappearance":
            modes0, kernel0 = self._quadratic_kernel(energy_gev, x)
            _, _, Sigma_E, R_E = self._dynamic_blocks(kernel0)
            C_E = _hermitize(R_E.conj().T @ R_E)
            _, basis_w = self._weak_basis(C_E)
            Pi_ret = self._return_selector(modes0, kernel0, energy_gev)
            T_ret_B = _hermitize(R_E @ Pi_ret @ Sigma_E @ R_E)
            C_dis = _hermitize(T_ret_B.conj().T @ T_ret_B)
            _, basis0 = self._weak_basis(C_dis, basis_ref=basis_w)
            out = (list(modes0), kernel0, Sigma_E.copy(), R_E.copy(), basis0.copy())
        else:
            modes0, kernel0 = self._quadratic_kernel(energy_gev, x)
            _, _, Sigma_E, R_E = self._dynamic_blocks(kernel0)
            C_E = _hermitize(R_E.conj().T @ R_E)
            _, basis0 = self._weak_basis(C_E)
            out = (list(modes0), kernel0, Sigma_E.copy(), R_E.copy(), basis0.copy())
        self._cache_set(self._response_base_cache, key, out)
        return out

    def _full_resolvent(self, energy_gev: float, x: Any) -> tuple[list[RouteMode], Array, Array]:
        modes, kernel = self._quadratic_kernel(energy_gev, x)
        D_E, D_Q, _, R_E = self._dynamic_blocks(kernel)
        K_QE = kernel.K_EQ.conj().T
        D_full = np.block(
            [
                [D_E, -kernel.K_EQ],
                [-K_QE, D_Q],
            ]
        )
        R_full = np.linalg.inv(D_full)
        return modes, R_E, R_full

    def _mode_observables(self, energy_gev: float, x: Any) -> tuple[Array, Array, Array, Array, Array, Array, Array]:
        key = ("mode_obs", str(self.geometry.channel), str(self.geometry.channel_type), bool(self.geometry.is_antinu), float(energy_gev), self._x_key(x), str(self.transport_mode))
        cached = self._mode_observables_cache.get(key)
        if cached is not None:
            return tuple(v.copy() if isinstance(v, np.ndarray) else v for v in cached)  # type: ignore[return-value]
        if str(self.geometry.channel_type) == "disappearance":
            out = self._mode_observables_disappearance(energy_gev, x)
            self._cache_set(self._mode_observables_cache, key, tuple(v.copy() if isinstance(v, np.ndarray) else v for v in out))
            return out
        modes, R_E, _, C_E, basis, _ = self._edge_quantities(energy_gev, x)
        _, _, R_full = self._full_resolvent(energy_gev, x)
        P_B = np.zeros((self.edge_dim + self.env_dim, self.edge_dim + self.env_dim), dtype=np.complex128)
        P_B[self.edge_dim :, self.edge_dim :] = np.eye(self.env_dim, dtype=np.complex128)

        omega = 1.267 / max(float(energy_gev), 1e-6)
        domega = max(0.05 * abs(omega), 1e-3)
        e_minus = 1.267 / max(omega + domega, 1e-6)
        e_plus = 1.267 / max(max(omega - domega, 1e-6), 1e-6)
        _, R_E_m, R_full_m = self._full_resolvent(e_minus, x)
        _, R_E_p, R_full_p = self._full_resolvent(e_plus, x)

        delta_modes = np.zeros(self.weak_dim, dtype=float)
        lambda_modes = np.zeros(self.weak_dim, dtype=float)
        omega_even_modes = np.zeros(self.weak_dim, dtype=float)
        omega_odd_modes = np.zeros(self.weak_dim, dtype=float)
        phi_gate_modes = np.zeros(self.weak_dim, dtype=float)
        weight_modes = np.zeros((self.weak_dim, self.edge_dim), dtype=float)

        gate_diag = np.diag([m.gate_phase for m in modes]).astype(np.complex128)
        gate_op = np.diag(np.exp(1j * np.diag(gate_diag))).astype(np.complex128)
        lock_vals = np.asarray([1.0 - m.lock for m in modes], dtype=float)
        orient = np.asarray([m.orientation for m in modes], dtype=float)

        R_w = _c128(basis.conj().T @ R_E @ basis)
        W_plus = R_w[0, 1] * R_w[1, 2] * R_w[2, 0]
        W_minus = R_w[0, 2] * R_w[2, 1] * R_w[1, 0]
        omega_plus = _safe_angle(W_plus)
        omega_minus = _safe_angle(W_minus)
        omega_even_scalar = 0.5 * (omega_plus + omega_minus)
        omega_odd_scalar = 0.5 * (omega_plus - omega_minus)

        for n in range(self.weak_dim):
            v = basis[:, n]
            weight_modes[n] = np.abs(v) ** 2
            A_E = complex(v.conj().T @ R_E @ v)
            A_E_m = complex(v.conj().T @ R_E_m @ v)
            A_E_p = complex(v.conj().T @ R_E_p @ v)

            A_B = complex(v.conj().T @ (R_full[: self.edge_dim, :] @ P_B @ R_full[:, : self.edge_dim]) @ v)
            A_B_m = complex(v.conj().T @ (R_full_m[: self.edge_dim, :] @ P_B @ R_full_m[:, : self.edge_dim]) @ v)
            A_B_p = complex(v.conj().T @ (R_full_p[: self.edge_dim, :] @ P_B @ R_full_p[:, : self.edge_dim]) @ v)

            T_E = _phase_derivative(_safe_angle(A_E_m), _safe_angle(A_E_p), domega)
            T_B = _phase_derivative(_safe_angle(A_B_m), _safe_angle(A_B_p), domega)
            delta_modes[n] = float(T_B - T_E)
            lambda_modes[n] = float(np.sum(weight_modes[n] * lock_vals))
            phi_gate_modes[n] = _safe_angle(complex(v.conj().T @ gate_op @ v))
            omega_even_modes[n] = float(omega_even_scalar)
            omega_odd_modes[n] = float(np.sum(weight_modes[n] * orient) * omega_odd_scalar)

        sigma2 = np.clip(np.linalg.eigvalsh(C_E).real[::-1][: self.weak_dim], 0.0, None)
        out = (sigma2, delta_modes, lambda_modes, omega_even_modes, omega_odd_modes, phi_gate_modes, basis)
        self._cache_set(self._mode_observables_cache, key, tuple(v.copy() if isinstance(v, np.ndarray) else v for v in out))
        return out

    def _mode_observables_disappearance(self, energy_gev: float, x: Any) -> tuple[Array, Array, Array, Array, Array, Array, Array]:
        modes, R_E, _, C_dis, basis, _, T_ret, T_ret_B = self._disappearance_transport(energy_gev, x)
        omega = 1.267 / max(float(energy_gev), 1e-6)
        domega = max(0.05 * abs(omega), 1e-3)
        e_minus = 1.267 / max(omega + domega, 1e-6)
        e_plus = 1.267 / max(max(omega - domega, 1e-6), 1e-6)
        _, _, _, _, _, _, T_ret_m, T_ret_B_m = self._disappearance_transport(e_minus, x, basis_ref=basis)
        _, _, _, _, _, _, T_ret_p, T_ret_B_p = self._disappearance_transport(e_plus, x, basis_ref=basis)

        delta_modes = np.zeros(self.weak_dim, dtype=float)
        lambda_modes = np.zeros(self.weak_dim, dtype=float)
        omega_even_modes = np.zeros(self.weak_dim, dtype=float)
        omega_odd_modes = np.zeros(self.weak_dim, dtype=float)
        phi_gate_modes = np.zeros(self.weak_dim, dtype=float)
        weight_modes = np.zeros((self.weak_dim, self.edge_dim), dtype=float)

        gate_diag = np.diag([m.gate_phase for m in modes]).astype(np.complex128)
        gate_op = np.diag(np.exp(1j * np.diag(gate_diag))).astype(np.complex128)
        lock_vals = np.asarray([1.0 - m.lock for m in modes], dtype=float)
        orient = np.asarray([m.orientation for m in modes], dtype=float)

        T_ret_w = _c128(basis.conj().T @ T_ret @ basis)
        W_plus = T_ret_w[0, 1] * T_ret_w[1, 2] * T_ret_w[2, 0]
        W_minus = T_ret_w[0, 2] * T_ret_w[2, 1] * T_ret_w[1, 0]
        omega_plus = _safe_angle(W_plus)
        omega_minus = _safe_angle(W_minus)
        omega_even_scalar = 0.5 * (omega_plus + omega_minus)
        omega_odd_scalar = 0.5 * (omega_plus - omega_minus)

        for n in range(self.weak_dim):
            v = basis[:, n]
            weight_modes[n] = np.abs(v) ** 2
            A_ret = complex(v.conj().T @ T_ret @ v)
            A_ret_m = complex(v.conj().T @ T_ret_m @ v)
            A_ret_p = complex(v.conj().T @ T_ret_p @ v)

            A_ret_B = complex(v.conj().T @ T_ret_B @ v)
            A_ret_B_m = complex(v.conj().T @ T_ret_B_m @ v)
            A_ret_B_p = complex(v.conj().T @ T_ret_B_p @ v)

            T_ret_e = _phase_derivative(_safe_angle(A_ret_m), _safe_angle(A_ret_p), domega)
            T_ret_b = _phase_derivative(_safe_angle(A_ret_B_m), _safe_angle(A_ret_B_p), domega)
            delta_modes[n] = float(T_ret_b - T_ret_e)
            lambda_modes[n] = float(np.sum(weight_modes[n] * lock_vals))
            phi_gate_modes[n] = _safe_angle(complex(v.conj().T @ gate_op @ v))
            omega_even_modes[n] = float(omega_even_scalar)
            omega_odd_modes[n] = float(np.sum(weight_modes[n] * orient) * omega_odd_scalar)

        sigma2 = np.clip(np.linalg.eigvalsh(C_dis).real[::-1][: self.weak_dim], 0.0, None)
        return sigma2, delta_modes, lambda_modes, omega_even_modes, omega_odd_modes, phi_gate_modes, basis

    def _edge_quantities_shifted(
        self,
        energy_gev: float,
        x: Any,
        *,
        shift: str,
        eps: float,
        basis_ref: Array,
    ) -> tuple[list[RouteMode], Array, Array, Array, Array, Array]:
        if str(self.geometry.channel_type) == "disappearance":
            modes, R_E, Sigma_E, C_dis, basis_dis, Sigma_ret, _, _ = self._disappearance_transport(
                energy_gev,
                x,
                shift=shift,
                eps=eps,
                basis_ref=basis_ref,
            )
            return modes, R_E, Sigma_E, C_dis, basis_dis, Sigma_ret
        modes, kernel = self._quadratic_kernel(energy_gev, x, shift=shift, eps=eps)
        _, _, Sigma_E, R_E = self._dynamic_blocks(kernel)
        C_E = _hermitize(R_E.conj().T @ R_E)
        _, vecs = self._weak_basis(C_E, basis_ref)
        Sigma_w = _hermitize(vecs.conj().T @ Sigma_E @ vecs)
        return modes, R_E, Sigma_E, C_E, vecs, Sigma_w

    def _response_matrix(self, energy_gev: float, x: Any, shift: str) -> Array:
        key = ("response", str(self.geometry.channel), str(self.geometry.channel_type), bool(self.geometry.is_antinu), float(energy_gev), self._x_key(x), str(shift), str(self.transport_mode))
        cached = self._response_matrix_cache.get(key)
        if cached is not None:
            return cached.copy()
        response_base = self._response_base(energy_gev, x)
        if str(self.geometry.channel_type) == "disappearance":
            modes0, kernel0, dkernel = self._kernel_jacobian_analytic(energy_gev, x, shift)
            Sigma_E = response_base[2]
            R_E = response_base[3]
            basis0 = response_base[4]
            _, _, _Sigma_E_dyn, _R_E_dyn, dSigma_E, dR_E = self._dynamic_block_derivatives(kernel0, dkernel)
            Pi_ret, dPi_ret = self._return_selector_derivative(modes0, kernel0, dkernel, energy_gev, shift)
            dT_ret_B = (
                dR_E @ Pi_ret @ Sigma_E @ R_E
                + R_E @ dPi_ret @ Sigma_E @ R_E
                + R_E @ Pi_ret @ dSigma_E @ R_E
                + R_E @ Pi_ret @ Sigma_E @ dR_E
            )
            out = _hermitize(basis0.conj().T @ dT_ret_B @ basis0)
        else:
            _, kernel0, dkernel = self._kernel_jacobian_analytic(energy_gev, x, shift)
            basis0 = response_base[4]
            _, _, _, _R_E, dSigma_E, _dR_E = self._dynamic_block_derivatives(kernel0, dkernel)
            out = _hermitize(basis0.conj().T @ dSigma_E @ basis0)
        self._cache_set(self._response_matrix_cache, key, out.copy())
        return out

    def _correlation_time(self, energy_gev: float, x: Any, basis: Array, op: Array) -> float:
        key = (
            "corr_time",
            str(self.geometry.channel),
            str(self.geometry.channel_type),
            bool(self.geometry.is_antinu),
            float(energy_gev),
            self._x_key(x),
            str(self.transport_mode),
            tuple(np.round(np.diag(op).real, 12).tolist()),
        )
        cached = self._corr_time_cache.get(key)
        if cached is not None:
            return float(cached)

        _, kernel = self._quadratic_kernel(energy_gev, x)
        gamma_e = np.real(np.diag(kernel.Gamma_E)) / np.maximum(np.real(np.diag(kernel.M_E)), 1e-12)
        gamma_q = np.real(np.diag(kernel.Gamma_Q)) / np.maximum(np.real(np.diag(kernel.M_Q)), 1e-12)
        gamma_eff = max(0.5 * (float(np.mean(gamma_e)) + float(np.mean(gamma_q))), 1e-3)
        tau_env = 1.0 / gamma_eff
        t_max = min(4.0 * tau_env, 6.0 * self._cycle_time(energy_gev))
        times = np.linspace(0.0, t_max, 6, dtype=float)

        norm0 = float(np.real(np.trace(_c128(op) @ _c128(op).conj().T)))
        if norm0 <= 1e-18:
            self._cache_set(self._corr_time_cache, key, 0.0)
            return 0.0

        corrs = np.zeros_like(times, dtype=float)
        for i, t in enumerate(times):
            u_edge = self._edge_transport_unitary(kernel, float(t))
            u_w = _unitary_factor(basis.conj().T @ u_edge @ basis)
            op_t = _hermitize(u_w.conj().T @ op @ u_w)
            corrs[i] = float(np.real(np.trace(op_t @ _c128(op).conj().T))) / norm0

        tau = float(np.trapezoid(np.maximum(corrs, 0.0), times))
        self._cache_set(self._corr_time_cache, key, tau)
        return tau

    def h_geo(self, energy_gev: float, L_km: float, x: Any) -> Array:
        sigma2, delta_modes, lambda_modes, omega_even_modes, omega_odd_modes, phi_gate_modes, _ = self._mode_observables(energy_gev, x)
        sigma_norm = max(float(np.mean(sigma2)), 1.0)
        O_delta = np.diag(delta_modes - float(np.mean(delta_modes))).astype(np.complex128)
        O_lambda = np.diag(lambda_modes - float(np.mean(lambda_modes))).astype(np.complex128)
        O_omega_even = np.diag(omega_even_modes - float(np.mean(omega_even_modes))).astype(np.complex128)
        O_omega_odd = np.diag(omega_odd_modes - float(np.mean(omega_odd_modes))).astype(np.complex128)
        O_phi = np.diag(phi_gate_modes - float(np.mean(phi_gate_modes))).astype(np.complex128)

        J_delta = self._response_matrix(energy_gev, x, "delta") / sigma_norm
        J_lambda = self._response_matrix(energy_gev, x, "lambda") / sigma_norm
        J_omega_even = self._response_matrix(energy_gev, x, "omega_even") / sigma_norm
        J_omega_odd = self._response_matrix(energy_gev, x, "omega_odd") / sigma_norm
        J_phi = self._response_matrix(energy_gev, x, "phi_gate") / sigma_norm

        delta_m2 = (
            0.35 * _hermitize(J_delta @ O_delta)
            + 0.20 * _hermitize(J_lambda @ O_lambda)
            + 0.30 * _hermitize(J_omega_even @ O_omega_even)
            + 0.30 * _hermitize(J_omega_odd @ O_omega_odd)
            + 0.45 * _hermitize(J_phi @ O_phi)
        )
        delta_m2 = _hermitize(delta_m2 - np.trace(delta_m2) / 3.0 * np.eye(3, dtype=np.complex128))
        return (1.267 / max(float(energy_gev), 1e-6)) * delta_m2

    def decoherence_rates(self, L_km: float, x: Any) -> tuple[float, float]:
        gamma3, gamma8, _tau3, _tau8 = self.memory_kernel_parameters(L_km, x)
        return gamma3, gamma8

    def _memory_kernel_moments(
        self,
        L_km: float,
        x: Any,
    ) -> tuple[Array, Array, Array, Array, Array, Array, Array]:
        energies, weights = self._active_band_nodes()
        C = np.zeros((2, 2), dtype=float)
        tau_num = np.zeros((2, 2), dtype=float)
        g3_components: list[float] = []
        g8_components: list[float] = []
        tau3_components: list[float] = []
        tau8_components: list[float] = []
        for energy_ref, w_e in zip(energies, weights):
            sigma2, delta_modes, lambda_modes, _, _, _, basis = self._mode_observables(float(energy_ref), x)
            sigma_norm = max(float(np.mean(sigma2)), 1.0)
            J_delta = self._response_matrix(float(energy_ref), x, "delta") / sigma_norm
            J_lambda = self._response_matrix(float(energy_ref), x, "lambda") / sigma_norm

            delta_ctr = delta_modes - float(np.mean(delta_modes))
            lambda_ctr = lambda_modes - float(np.mean(lambda_modes))
            S_delta = _hermitize(J_delta @ np.diag(delta_ctr))
            S_lambda = _hermitize(J_lambda @ np.diag(lambda_ctr))

            f3_delta = _trace_lambda(S_delta, LAMBDA_3)
            f8_delta = _trace_lambda(S_delta, LAMBDA_8)
            f3_lambda = _trace_lambda(S_lambda, LAMBDA_3)
            f8_lambda = _trace_lambda(S_lambda, LAMBDA_8)

            var_delta = float(np.mean(delta_ctr**2))
            var_lambda = float(np.mean(lambda_ctr**2))
            tau_delta = self._correlation_time(float(energy_ref), x, basis, np.diag(delta_ctr).astype(np.complex128))
            tau_lambda = self._correlation_time(float(energy_ref), x, basis, np.diag(lambda_ctr).astype(np.complex128))
            g3_delta = tau_delta * (var_delta * abs(f3_delta) ** 2)
            g3_lambda = tau_lambda * (var_lambda * abs(f3_lambda) ** 2)
            g8_delta = tau_delta * (var_delta * abs(f8_delta) ** 2)
            g8_lambda = tau_lambda * (var_lambda * abs(f8_lambda) ** 2)
            cross_delta = tau_delta * var_delta * float(np.real(f3_delta * np.conj(f8_delta)))
            cross_lambda = tau_lambda * var_lambda * float(np.real(f3_lambda * np.conj(f8_lambda)))
            C_delta = np.asarray([[g3_delta, cross_delta], [cross_delta, g8_delta]], dtype=float)
            C_lambda = np.asarray([[g3_lambda, cross_lambda], [cross_lambda, g8_lambda]], dtype=float)
            C_e = C_delta + C_lambda
            tau_e = tau_delta * C_delta + tau_lambda * C_lambda
            C += float(w_e) * C_e
            tau_num += float(w_e) * tau_e
            g3_components.extend([float(w_e) * g3_delta, float(w_e) * g3_lambda])
            g8_components.extend([float(w_e) * g8_delta, float(w_e) * g8_lambda])
            tau3_components.extend([float(w_e) * (tau_delta * g3_delta), float(w_e) * (tau_lambda * g3_lambda)])
            tau8_components.extend([float(w_e) * (tau_delta * g8_delta), float(w_e) * (tau_lambda * g8_lambda)])
        return (
            C,
            tau_num,
            np.asarray(g3_components, dtype=float),
            np.asarray(g8_components, dtype=float),
            np.asarray(tau3_components, dtype=float),
            np.asarray(tau8_components, dtype=float),
        )

    def _memory_kernel_component_family(
        self,
        L_km: float,
        x: Any,
    ) -> tuple[tuple[Array, ...], tuple[float, ...]]:
        energies, weights = self._active_band_nodes()
        vectors: list[Array] = []
        taus: list[float] = []
        for energy_ref, w_e in zip(energies, weights):
            sigma2, delta_modes, lambda_modes, _, _, _, basis = self._mode_observables(float(energy_ref), x)
            sigma_norm = max(float(np.mean(sigma2)), 1.0)
            J_delta = self._response_matrix(float(energy_ref), x, "delta") / sigma_norm
            J_lambda = self._response_matrix(float(energy_ref), x, "lambda") / sigma_norm

            delta_ctr = delta_modes - float(np.mean(delta_modes))
            lambda_ctr = lambda_modes - float(np.mean(lambda_modes))
            S_delta = _hermitize(J_delta @ np.diag(delta_ctr))
            S_lambda = _hermitize(J_lambda @ np.diag(lambda_ctr))

            f3_delta = _trace_lambda(S_delta, LAMBDA_3)
            f8_delta = _trace_lambda(S_delta, LAMBDA_8)
            f3_lambda = _trace_lambda(S_lambda, LAMBDA_3)
            f8_lambda = _trace_lambda(S_lambda, LAMBDA_8)

            var_delta = float(np.mean(delta_ctr**2))
            var_lambda = float(np.mean(lambda_ctr**2))
            tau_delta = max(self._correlation_time(float(energy_ref), x, basis, np.diag(delta_ctr).astype(np.complex128)), 0.0)
            tau_lambda = max(self._correlation_time(float(energy_ref), x, basis, np.diag(lambda_ctr).astype(np.complex128)), 0.0)

            comp_delta = float(w_e) * tau_delta * var_delta * np.asarray(
                [
                    [abs(f3_delta) ** 2, float(np.real(f3_delta * np.conj(f8_delta)))],
                    [float(np.real(f3_delta * np.conj(f8_delta))), abs(f8_delta) ** 2],
                ],
                dtype=float,
            )
            comp_lambda = float(w_e) * tau_lambda * var_lambda * np.asarray(
                [
                    [abs(f3_lambda) ** 2, float(np.real(f3_lambda * np.conj(f8_lambda)))],
                    [float(np.real(f3_lambda * np.conj(f8_lambda))), abs(f8_lambda) ** 2],
                ],
                dtype=float,
            )

            for comp, tau in ((comp_delta, tau_delta), (comp_lambda, tau_lambda)):
                evals, vecs = np.linalg.eigh(0.5 * (comp + comp.T))
                for idx in np.argsort(evals.real)[::-1]:
                    amp = max(float(evals[idx].real), 0.0)
                    if amp <= 1.0e-18:
                        continue
                    vec = np.asarray(vecs[:, idx].real, dtype=float) * math.sqrt(amp)
                    if abs(vec[0]) > 1.0e-12:
                        if vec[0] < 0.0:
                            vec = -vec
                    elif abs(vec[1]) > 1.0e-12 and vec[1] < 0.0:
                        vec = -vec
                    vectors.append(vec)
                    taus.append(float(tau))
        if not vectors:
            return (np.zeros(2, dtype=float),), (0.0,)
        return tuple(np.asarray(v, dtype=float) for v in vectors), tuple(float(t) for t in taus)

    def _weak_basis_transport_unitary(
        self,
        kernel: MicroscopicQuadraticKernel,
        basis: Array,
        t: float,
    ) -> Array:
        u_edge = self._edge_transport_unitary(kernel, float(t))
        basis_arr = _c128(basis)
        if basis_arr.ndim != 2 or basis_arr.shape[0] != u_edge.shape[0]:
            raise ValueError(
                "weak basis transport requires an edge-space basis with shape "
                f"({u_edge.shape[0]}, n); got {basis_arr.shape}"
            )
        return _unitary_factor(basis_arr.conj().T @ _c128(u_edge) @ basis_arr)

    def _raw_memory_operator_exact_family(
        self,
        L_km: float,
        x: Any,
    ) -> tuple[RawMemoryExactOperatorEntry, ...]:
        energies, weights = self._active_band_nodes()
        entries: list[RawMemoryExactOperatorEntry] = []
        for energy_ref, w_e in zip(energies, weights):
            sigma2, delta_modes, lambda_modes, _, _, _, basis = self._mode_observables(float(energy_ref), x)
            sigma_norm = max(float(np.mean(sigma2)), 1.0)
            J_delta = self._response_matrix(float(energy_ref), x, "delta") / sigma_norm
            J_lambda = self._response_matrix(float(energy_ref), x, "lambda") / sigma_norm

            delta_ctr = delta_modes - float(np.mean(delta_modes))
            lambda_ctr = lambda_modes - float(np.mean(lambda_modes))
            S_delta = _hermitize(J_delta @ np.diag(delta_ctr))
            S_lambda = _hermitize(J_lambda @ np.diag(lambda_ctr))
            _modes, kernel = self._quadratic_kernel(float(energy_ref), x)

            for op_raw, var in ((S_delta, float(np.mean(delta_ctr**2))), (S_lambda, float(np.mean(lambda_ctr**2)))):
                norm = float(np.linalg.norm(op_raw))
                amp = float(w_e) * max(float(var), 0.0) * (norm**2)
                if amp <= 1.0e-18 or norm <= 1.0e-18:
                    continue
                entries.append(
                    RawMemoryExactOperatorEntry(
                        op=_c128(op_raw / norm),
                        amplitude=float(amp),
                        energy_gev=float(energy_ref),
                        kernel=kernel,
                        basis=_c128(basis),
                    )
                )
        if not entries:
            energy_ref = float(energies[0]) if len(energies) > 0 else 1.0
            _, _, _, _, basis_ref, _ = self._edge_quantities(energy_ref, x)
            return (
                RawMemoryExactOperatorEntry(
                    op=_c128(LAMBDA_3),
                    amplitude=0.0,
                    energy_gev=energy_ref,
                    kernel=self._quadratic_kernel(energy_ref, x)[1],
                    basis=_c128(basis_ref),
                ),
            )
        return tuple(entries)

    def _raw_operator_exact_history_kernel_matrix(
        self,
        entries: tuple[RawMemoryExactOperatorEntry, ...],
        t: float,
    ) -> Array:
        n_mode = len(entries)
        if n_mode == 0:
            return np.zeros((1, 1), dtype=np.complex128)
        transported: list[Array] = []
        for entry in entries:
            u_w = self._weak_basis_transport_unitary(entry.kernel, entry.basis, float(t))
            transported.append(_hermitize(u_w.conj().T @ _c128(entry.op) @ u_w))
        out = np.zeros((n_mode, n_mode), dtype=np.complex128)
        norm_div = 3.0
        for i, entry_i in enumerate(entries):
            for j, entry_j in enumerate(entries):
                amp = math.sqrt(max(float(entry_i.amplitude), 0.0) * max(float(entry_j.amplitude), 0.0))
                if amp <= 1.0e-18:
                    continue
                cij = complex(np.trace(transported[i].conj().T @ _c128(entry_j.op)) / norm_div)
                cji = complex(np.trace(transported[j].conj().T @ _c128(entry_i.op)) / norm_div)
                out[i, j] = amp * 0.5 * (cij + np.conjugate(cji))
        return _hermitize(out)

    def _raw_operator_exact_history_bin_integral(
        self,
        entries: tuple[RawMemoryExactOperatorEntry, ...],
        t_lo: float,
        t_hi: float,
    ) -> Array:
        if t_hi <= t_lo:
            return np.zeros((len(entries), len(entries)), dtype=np.complex128)
        nodes = np.asarray([-math.sqrt(3.0 / 5.0), 0.0, math.sqrt(3.0 / 5.0)], dtype=float)
        weights = np.asarray([5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0], dtype=float)
        mid = 0.5 * (float(t_lo) + float(t_hi))
        half = 0.5 * (float(t_hi) - float(t_lo))
        acc = np.zeros((len(entries), len(entries)), dtype=np.complex128)
        for node, w in zip(nodes, weights):
            t = mid + half * float(node)
            acc = acc + float(w) * self._raw_operator_exact_history_kernel_matrix(entries, t)
        return _hermitize(acc * half)

    def _raw_memory_operator_family(
        self,
        L_km: float,
        x: Any,
    ) -> tuple[tuple[Array, ...], tuple[float, ...], tuple[float, ...]]:
        energies, weights = self._active_band_nodes()
        ops: list[Array] = []
        gammas: list[float] = []
        taus: list[float] = []
        for energy_ref, w_e in zip(energies, weights):
            sigma2, delta_modes, lambda_modes, _, _, _, basis = self._mode_observables(float(energy_ref), x)
            sigma_norm = max(float(np.mean(sigma2)), 1.0)
            J_delta = self._response_matrix(float(energy_ref), x, "delta") / sigma_norm
            J_lambda = self._response_matrix(float(energy_ref), x, "lambda") / sigma_norm

            delta_ctr = delta_modes - float(np.mean(delta_modes))
            lambda_ctr = lambda_modes - float(np.mean(lambda_modes))
            S_delta = _hermitize(J_delta @ np.diag(delta_ctr))
            S_lambda = _hermitize(J_lambda @ np.diag(lambda_ctr))

            var_delta = float(np.mean(delta_ctr**2))
            var_lambda = float(np.mean(lambda_ctr**2))
            tau_delta = max(self._correlation_time(float(energy_ref), x, basis, np.diag(delta_ctr).astype(np.complex128)), 0.0)
            tau_lambda = max(self._correlation_time(float(energy_ref), x, basis, np.diag(lambda_ctr).astype(np.complex128)), 0.0)

            for op_raw, tau, var in ((S_delta, tau_delta, var_delta), (S_lambda, tau_lambda, var_lambda)):
                norm = float(np.linalg.norm(op_raw))
                gamma = float(w_e) * max(float(tau), 0.0) * max(float(var), 0.0) * (norm**2)
                if gamma <= 1.0e-18 or norm <= 1.0e-18:
                    continue
                ops.append(_c128(op_raw / norm))
                gammas.append(gamma)
                taus.append(float(tau))
        if not ops:
            return (_c128(LAMBDA_3),), (0.0,), (0.0,)
        return tuple(ops), tuple(float(g) for g in gammas), tuple(float(t) for t in taus)


    def memory_raw_operator_exact_history(
        self,
        L_km: float,
        x: Any,
        dL: float,
        max_lags: int,
    ) -> tuple[Array, Array, tuple[Array, ...]]:
        dL = max(float(dL), 1.0e-12)
        lag_count = max(int(max_lags), 0) + 1
        key = (
            "raw_exact_history",
            str(self.geometry.channel),
            str(self.geometry.channel_type),
            bool(self.geometry.is_antinu),
            float(L_km),
            self._x_key(x),
            float(dL),
            str(self.transport_mode),
            float(self.k_common_scale),
            float(self.aux_v2_scale),
        )
        cached = self._raw_exact_history_cache.get(key)
        if cached is not None:
            cached_max, gamma_inst_cached, weights_cached, ops_cached = cached
            if int(cached_max) >= int(max_lags):
                return _c128(gamma_inst_cached), _c128(weights_cached[:lag_count]), tuple(_c128(op) for op in ops_cached)
        entries = self._raw_memory_operator_exact_family(L_km, x)
        n_mode = len(entries)
        gamma_inst = np.zeros((n_mode, n_mode), dtype=np.complex128)
        weights = np.zeros((lag_count, n_mode, n_mode), dtype=np.complex128)
        for n in range(lag_count):
            t_lo = float(n) * dL
            t_hi = float(n + 1) * dL
            weights[n] = self._raw_operator_exact_history_bin_integral(entries, t_lo, t_hi)
        ops = tuple(_c128(entry.op) for entry in entries)
        self._cache_set(self._raw_exact_history_cache, key, (int(max_lags), _c128(gamma_inst), _c128(weights), ops))
        return _c128(gamma_inst), _c128(weights), ops

    def raw_operator_exact_history_lag_budget(
        self,
        L_km: float,
        x: Any,
        dL: float,
        min_lags: int,
        max_lags: int,
        tail_tol: float,
    ) -> int:
        gamma_inst, weights, _ops = self.memory_raw_operator_exact_history(L_km, x, dL, max_lags)
        return _history_tail_lag_budget_from_weights(gamma_inst, weights, dL, min_lags, max_lags, tail_tol)

    def memory_raw_operator_matrix_history(
        self,
        L_km: float,
        x: Any,
        dL: float,
        max_lags: int,
    ) -> tuple[Array, Array, tuple[Array, ...]]:
        ops, gammas, taus = self._raw_memory_operator_family(L_km, x)
        dL = max(float(dL), 1.0e-12)
        lag_count = max(int(max_lags), 0) + 1
        n_mode = len(ops)
        if n_mode == 0:
            return np.zeros((1, 1), dtype=np.complex128), np.zeros((lag_count, 1, 1), dtype=np.complex128), (_c128(LAMBDA_3),)
        overlaps = np.zeros((n_mode, n_mode), dtype=np.complex128)
        for i, op_i in enumerate(ops):
            for j, op_j in enumerate(ops):
                overlaps[i, j] = np.trace(op_i.conj().T @ op_j) / max(float(op_i.shape[0]), 1.0)
        gamma_inst = np.zeros((n_mode, n_mode), dtype=np.complex128)
        weights = np.zeros((lag_count, n_mode, n_mode), dtype=np.complex128)
        for i, (gamma_i, tau_i) in enumerate(zip(gammas, taus)):
            gamma_i = max(float(gamma_i), 0.0)
            tau_i = max(float(tau_i), 0.0)
            if gamma_i <= 1.0e-18:
                continue
            if tau_i < 0.25 * dL:
                gamma_inst[i, i] += gamma_i
            else:
                for n in range(lag_count):
                    lo = n * dL
                    hi = (n + 1) * dL
                    weights[n, i, i] += gamma_i * (math.exp(-lo / tau_i) - math.exp(-hi / tau_i))
        for i in range(n_mode):
            for j in range(i + 1, n_mode):
                ov = 0.5 * (overlaps[i, j] + np.conjugate(overlaps[j, i]))
                if abs(ov) <= 1.0e-18:
                    continue
                gamma_mix = ov * math.sqrt(max(float(gammas[i]), 0.0) * max(float(gammas[j]), 0.0))
                tau_mix = max(min(max(float(taus[i]), 0.0), max(float(taus[j]), 0.0)), 0.0)
                if abs(gamma_mix) <= 1.0e-18:
                    continue
                if tau_mix < 0.25 * dL:
                    gamma_inst[i, j] += gamma_mix
                    gamma_inst[j, i] += np.conjugate(gamma_mix)
                else:
                    for n in range(lag_count):
                        lo = n * dL
                        hi = (n + 1) * dL
                        w = gamma_mix * (math.exp(-lo / tau_mix) - math.exp(-hi / tau_mix))
                        weights[n, i, j] += w
                        weights[n, j, i] += np.conjugate(w)
        gamma_inst = _hermitize(gamma_inst)
        for n in range(lag_count):
            weights[n] = _hermitize(weights[n])
        return gamma_inst, weights, tuple(_c128(op) for op in ops)

    def raw_operator_matrix_history_lag_budget(
        self,
        L_km: float,
        x: Any,
        dL: float,
        min_lags: int,
        max_lags: int,
        tail_tol: float,
    ) -> int:
        gamma_inst, weights, _ops = self.memory_raw_operator_matrix_history(L_km, x, dL, max_lags)
        _ = gamma_inst
        dL = max(float(dL), 1.0e-12)
        min_lags = max(int(min_lags), 0)
        max_lags = max(int(max_lags), min_lags)
        tail_tol = max(float(tail_tol), 1.0e-18)
        total = float(np.sum([np.linalg.norm(weights[n], ord=2) for n in range(weights.shape[0])]))
        if total <= 0.0:
            return min_lags
        tail = total
        for n in range(weights.shape[0]):
            tail -= float(np.linalg.norm(weights[n], ord=2))
            if n >= min_lags and tail <= tail_tol * total:
                return min(n, max_lags)
        return max_lags

    def memory_kernel_parameters(self, L_km: float, x: Any) -> tuple[float, float, float, float]:
        gamma_modes, tau_modes, _c3, _c8 = self.memory_operator_modes(L_km, x)
        gamma3 = float(gamma_modes[0]) if len(gamma_modes) > 0 else 0.0
        gamma8 = float(gamma_modes[1]) if len(gamma_modes) > 1 else 0.0
        tau3 = float(tau_modes[0]) if len(tau_modes) > 0 else 0.0
        tau8 = float(tau_modes[1]) if len(tau_modes) > 1 else 0.0
        return gamma3, gamma8, tau3, tau8

    def memory_operator_modes(
        self,
        L_km: float,
        x: Any,
    ) -> tuple[tuple[float, ...], tuple[float, ...], tuple[float, ...], tuple[float, ...]]:
        C, tau_num, _g3_components, _g8_components, _tau3_components, _tau8_components = self._memory_kernel_moments(L_km, x)
        evals, vecs = np.linalg.eigh(C)
        order = np.argsort(evals.real)[::-1]
        gamma_out: list[float] = []
        tau_out: list[float] = []
        c3_out: list[float] = []
        c8_out: list[float] = []
        for idx in order:
            gamma = max(float(evals[idx].real), 0.0)
            vec = np.asarray(vecs[:, idx].real, dtype=float)
            if abs(vec[0]) > 1.0e-12:
                if vec[0] < 0.0:
                    vec = -vec
            elif abs(vec[1]) > 1.0e-12 and vec[1] < 0.0:
                vec = -vec
            tau_mode = 0.0
            if gamma > 0.0:
                tau_mode = float(vec.T @ tau_num @ vec) / max(gamma, 1.0e-12)
            gamma_out.append(gamma)
            tau_out.append(max(tau_mode, 0.0))
            c3_out.append(float(vec[0]))
            c8_out.append(float(vec[1]))
        if not gamma_out:
            return (0.0,), (0.0,), (1.0,), (0.0,)
        return tuple(gamma_out), tuple(tau_out), tuple(c3_out), tuple(c8_out)

    def memory_kernel_spectrum(self, L_km: float, x: Any) -> tuple[tuple[float, ...], tuple[float, ...], tuple[float, ...], tuple[float, ...]]:
        C, _tau_num, g3_components_raw, g8_components_raw, tau3_components_raw, tau8_components_raw = self._memory_kernel_moments(L_km, x)
        evals = np.clip(np.linalg.eigvalsh(C).real, 0.0, None)
        gamma3_total = float(evals[1])
        gamma8_total = float(evals[0])

        sum_g3 = float(np.sum(g3_components_raw))
        sum_g8 = float(np.sum(g8_components_raw))
        if sum_g3 > 0.0:
            g3_components = gamma3_total * g3_components_raw / sum_g3
            tau3_components = np.where(g3_components_raw > 0.0, tau3_components_raw / np.maximum(g3_components_raw, 1.0e-12), 0.0)
        else:
            g3_components = np.zeros_like(g3_components_raw)
            tau3_components = np.zeros_like(g3_components_raw)
        if sum_g8 > 0.0:
            g8_components = gamma8_total * g8_components_raw / sum_g8
            tau8_components = np.where(g8_components_raw > 0.0, tau8_components_raw / np.maximum(g8_components_raw, 1.0e-12), 0.0)
        else:
            g8_components = np.zeros_like(g8_components_raw)
            tau8_components = np.zeros_like(g8_components_raw)
        mask3 = (g3_components > 0.0) & (tau3_components >= 0.0)
        mask8 = (g8_components > 0.0) & (tau8_components >= 0.0)
        if not np.any(mask3):
            g3_out = np.zeros(1, dtype=float)
            tau3_out = np.zeros(1, dtype=float)
        else:
            g3_out = g3_components[mask3]
            tau3_out = tau3_components[mask3]
        if not np.any(mask8):
            g8_out = np.zeros(1, dtype=float)
            tau8_out = np.zeros(1, dtype=float)
        else:
            g8_out = g8_components[mask8]
            tau8_out = tau8_components[mask8]
        return tuple(map(float, g3_out)), tuple(map(float, tau3_out)), tuple(map(float, g8_out)), tuple(map(float, tau8_out))

    def memory_kernel_history(
        self,
        L_km: float,
        x: Any,
        dL: float,
        max_lags: int,
    ) -> tuple[float, tuple[float, ...], float, tuple[float, ...]]:
        C, _tau_num, g3_components_raw, g8_components_raw, tau3_components_raw, tau8_components_raw = self._memory_kernel_moments(L_km, x)
        evals = np.clip(np.linalg.eigvalsh(C).real, 0.0, None)
        gamma3_total = float(evals[1])
        gamma8_total = float(evals[0])
        dL = max(float(dL), 1.0e-12)
        lag_count = max(int(max_lags), 0) + 1

        def _resolved_tau(tau: float) -> float:
            tau = max(float(tau), 0.0)
            if tau < 0.25 * dL:
                return 0.0
            return tau

        def _history_from_raw(
            gamma_total: float,
            g_raw: Array,
            tau_g_raw: Array,
        ) -> tuple[float, tuple[float, ...]]:
            g_raw = np.asarray(g_raw, dtype=float)
            tau_g_raw = np.asarray(tau_g_raw, dtype=float)
            weights = np.zeros(lag_count, dtype=float)
            gamma_inst = 0.0
            sum_g = float(np.sum(g_raw))
            if gamma_total <= 0.0 or sum_g <= 0.0:
                return 0.0, tuple(float(w) for w in weights)
            gamma_components = gamma_total * g_raw / sum_g
            tau_components = np.where(g_raw > 0.0, tau_g_raw / np.maximum(g_raw, 1.0e-12), 0.0)
            for g, tau in zip(gamma_components, tau_components):
                g = max(float(g), 0.0)
                tau = _resolved_tau(float(tau))
                if g <= 0.0:
                    continue
                if tau <= 0.0:
                    gamma_inst += g
                    continue
                for n in range(lag_count):
                    lo = n * dL
                    hi = (n + 1) * dL
                    weights[n] += g * (math.exp(-lo / tau) - math.exp(-hi / tau))
            return gamma_inst, tuple(float(w) for w in weights)

        gamma3_inst, w3 = _history_from_raw(gamma3_total, g3_components_raw, tau3_components_raw)
        gamma8_inst, w8 = _history_from_raw(gamma8_total, g8_components_raw, tau8_components_raw)
        return gamma3_inst, w3, gamma8_inst, w8

    def memory_operator_history(
        self,
        L_km: float,
        x: Any,
        dL: float,
        max_lags: int,
    ) -> tuple[tuple[float, ...], tuple[tuple[float, ...], ...], tuple[float, ...], tuple[float, ...]]:
        gamma_modes, tau_modes, c3_modes, c8_modes = self.memory_operator_modes(L_km, x)
        dL = max(float(dL), 1.0e-12)
        lag_count = max(int(max_lags), 0) + 1
        gamma_inst_out: list[float] = []
        weights_out: list[tuple[float, ...]] = []
        for gamma, tau in zip(gamma_modes, tau_modes):
            gamma = max(float(gamma), 0.0)
            tau = max(float(tau), 0.0)
            weights = np.zeros(lag_count, dtype=float)
            gamma_inst = 0.0
            if gamma <= 0.0:
                gamma_inst_out.append(0.0)
                weights_out.append(tuple(float(w) for w in weights))
                continue
            if tau < 0.25 * dL:
                gamma_inst = gamma
            else:
                for n in range(lag_count):
                    lo = n * dL
                    hi = (n + 1) * dL
                    weights[n] += gamma * (math.exp(-lo / tau) - math.exp(-hi / tau))
            gamma_inst_out.append(gamma_inst)
            weights_out.append(tuple(float(w) for w in weights))
        return tuple(gamma_inst_out), tuple(weights_out), c3_modes, c8_modes

    def memory_operator_component_history(
        self,
        L_km: float,
        x: Any,
        dL: float,
        max_lags: int,
    ) -> tuple[tuple[float, ...], tuple[tuple[float, ...], ...], tuple[float, ...], tuple[float, ...]]:
        vectors, taus = self._memory_kernel_component_family(L_km, x)
        dL = max(float(dL), 1.0e-12)
        lag_count = max(int(max_lags), 0) + 1
        gamma_inst_out: list[float] = []
        weights_out: list[tuple[float, ...]] = []
        c3_out: list[float] = []
        c8_out: list[float] = []
        for vec, tau in zip(vectors, taus):
            vec = np.asarray(vec, dtype=float)
            gamma = float(max(np.dot(vec, vec), 0.0))
            weights = np.zeros(lag_count, dtype=float)
            gamma_inst = 0.0
            if gamma <= 1.0e-18:
                continue
            norm = math.sqrt(gamma)
            c3_out.append(float(vec[0] / norm))
            c8_out.append(float(vec[1] / norm))
            tau = max(float(tau), 0.0)
            if tau < 0.25 * dL:
                gamma_inst = gamma
            else:
                for n in range(lag_count):
                    lo = n * dL
                    hi = (n + 1) * dL
                    weights[n] += gamma * (math.exp(-lo / tau) - math.exp(-hi / tau))
            gamma_inst_out.append(gamma_inst)
            weights_out.append(tuple(float(w) for w in weights))
        if not gamma_inst_out:
            return (0.0,), ((0.0,) * lag_count,), (1.0,), (0.0,)
        return tuple(gamma_inst_out), tuple(weights_out), tuple(c3_out), tuple(c8_out)

    def memory_raw_operator_component_history(
        self,
        L_km: float,
        x: Any,
        dL: float,
        max_lags: int,
    ) -> tuple[tuple[float, ...], tuple[tuple[float, ...], ...], tuple[Array, ...]]:
        gamma_inst, weights, ops = self.memory_raw_operator_matrix_history(L_km, x, dL, max_lags)
        return _compress_raw_operator_matrix_history_to_component_family(gamma_inst, weights, ops)

    def memory_operator_matrix_history(
        self,
        L_km: float,
        x: Any,
        dL: float,
        max_lags: int,
    ) -> tuple[Array, Array]:
        vectors, taus = self._memory_kernel_component_family(L_km, x)
        dL = max(float(dL), 1.0e-12)
        lag_count = max(int(max_lags), 0) + 1
        gamma_inst = np.zeros((2, 2), dtype=float)
        weights = np.zeros((lag_count, 2, 2), dtype=float)
        for vec, tau in zip(vectors, taus):
            comp = np.outer(np.asarray(vec, dtype=float), np.asarray(vec, dtype=float))
            tau = max(float(tau), 0.0)
            if float(np.max(np.abs(comp))) <= 1.0e-18:
                continue
            if tau < 0.25 * dL:
                gamma_inst = gamma_inst + comp
                continue
            for n in range(lag_count):
                lo = n * dL
                hi = (n + 1) * dL
                weights[n] = weights[n] + comp * (math.exp(-lo / tau) - math.exp(-hi / tau))
        return gamma_inst, weights

    def matrix_history_lag_budget(
        self,
        L_km: float,
        x: Any,
        dL: float,
        min_lags: int,
        max_lags: int,
        tail_tol: float,
    ) -> int:
        vectors, taus = self._memory_kernel_component_family(L_km, x)
        dL = max(float(dL), 1.0e-12)
        min_lags = max(int(min_lags), 0)
        max_lags = max(int(max_lags), min_lags)
        tail_tol = max(float(tail_tol), 1.0e-18)
        total = 0.0
        comps: list[tuple[float, float]] = []
        for vec, tau in zip(vectors, taus):
            gamma = float(np.linalg.norm(np.outer(vec, vec), ord=2))
            total += gamma
            comps.append((gamma, max(float(tau), 0.0)))
        if total <= 0.0:
            return min_lags
        req = min_lags
        for gamma, tau in comps:
            if gamma <= 0.0 or tau <= 0.0:
                continue
            local_tol = max(tail_tol * total / max(gamma, 1.0e-18), 1.0e-18)
            n_req = int(max(0.0, math.ceil((tau / dL) * math.log(1.0 / local_tol)) - 1.0))
            req = max(req, n_req)
        return min(req, max_lags)

    def component_history_lag_budget(
        self,
        L_km: float,
        x: Any,
        dL: float,
        min_lags: int,
        max_lags: int,
        tail_tol: float,
    ) -> int:
        gamma_inst, weights, _ops = self.memory_raw_operator_component_history(L_km, x, dL, max_lags)
        return _history_tail_lag_budget_from_weights(gamma_inst, np.asarray(weights, dtype=np.float64).T, dL, min_lags, max_lags, tail_tol)

    def raw_component_history_lag_budget(
        self,
        L_km: float,
        x: Any,
        dL: float,
        min_lags: int,
        max_lags: int,
        tail_tol: float,
    ) -> int:
        gamma_inst, weights, _ops = self.memory_raw_operator_component_history(L_km, x, dL, max_lags)
        return _history_tail_lag_budget_from_weights(gamma_inst, np.asarray(weights, dtype=np.float64).T, dL, min_lags, max_lags, tail_tol)

    def operator_history_lag_budget(
        self,
        L_km: float,
        x: Any,
        dL: float,
        min_lags: int,
        max_lags: int,
        tail_tol: float,
    ) -> int:
        gamma_modes, tau_modes, _c3_modes, _c8_modes = self.memory_operator_modes(L_km, x)
        dL = max(float(dL), 1.0e-12)
        min_lags = max(int(min_lags), 0)
        max_lags = max(int(max_lags), min_lags)
        tail_tol = max(float(tail_tol), 1.0e-18)
        total = float(np.sum(np.clip(np.asarray(gamma_modes, dtype=float), 0.0, None)))
        if total <= 0.0:
            return min_lags
        req = min_lags
        for gamma, tau in zip(gamma_modes, tau_modes):
            gamma = max(float(gamma), 0.0)
            tau = max(float(tau), 0.0)
            if gamma <= 0.0 or tau <= 0.0:
                continue
            local_tol = max(tail_tol * total / max(gamma, 1.0e-18), 1.0e-18)
            n_req = int(max(0.0, math.ceil((tau / dL) * math.log(1.0 / local_tol)) - 1.0))
            req = max(req, n_req)
        return min(req, max_lags)

    def history_lag_budget(
        self,
        L_km: float,
        x: Any,
        dL: float,
        min_lags: int,
        max_lags: int,
        tail_tol: float,
    ) -> int:
        g3, tau3, g8, tau8 = self.memory_kernel_spectrum(L_km, x)
        dL = max(float(dL), 1.0e-12)
        min_lags = max(int(min_lags), 0)
        max_lags = max(int(max_lags), min_lags)
        tail_tol = max(float(tail_tol), 1.0e-18)

        def _budget(gamma: tuple[float, ...], tau: tuple[float, ...]) -> int:
            gamma_arr = np.clip(np.asarray(gamma, dtype=float), 0.0, None)
            tau_arr = np.clip(np.asarray(tau, dtype=float), 0.0, None)
            total = float(np.sum(gamma_arr))
            if total <= 0.0:
                return min_lags
            req = min_lags
            for g, t in zip(gamma_arr, tau_arr):
                g = float(g)
                t = max(float(t), 0.0)
                if g <= 0.0 or t <= 0.0:
                    continue
                local_tol = max(tail_tol * total / max(g, 1.0e-18), 1.0e-18)
                n_req = int(max(0.0, math.ceil((t / dL) * math.log(1.0 / local_tol)) - 1.0))
                req = max(req, n_req)
            return min(req, max_lags)

        return max(_budget(g3, tau3), _budget(g8, tau8))

    def connection(self, energy_gev: float, L_km: float, x: Any, dx_dL: Array) -> Array:
        _, _, _, _, basis0, _ = self._edge_quantities(energy_gev, x)
        eps = 1.0e-3

        class _Shift:
            pass

        xs = _Shift()
        xs.q = float(getattr(x, "q", 0.0) + eps * float(dx_dL[0]))
        xs.p = float(getattr(x, "p", 0.0) + eps * float(dx_dL[1]))
        xs.phi_lock = float(getattr(x, "phi_lock", 0.0) + eps * float(dx_dL[2]))
        xs.chi_eb = float(getattr(x, "chi_eb", 0.0) + eps * float(dx_dL[3]))
        xs.xi_ord = float(getattr(x, "xi_ord", 1.0) + eps * float(dx_dL[4]))
        _, _, _, _, basis1, _ = self._edge_quantities(energy_gev, xs)

        for i in range(self.weak_dim):
            ov = complex(np.vdot(basis0[:, i], basis1[:, i]))
            if abs(ov) > 1e-12:
                basis1[:, i] *= np.exp(-1j * np.angle(ov))
            if np.real(np.vdot(basis0[:, i], basis1[:, i])) < 0.0:
                basis1[:, i] *= -1.0

        dbasis = (basis1 - basis0) / max(eps, 1e-12)
        A = 1j * (basis0.conj().T @ dbasis)
        return _hermitize(A - np.trace(A) / 3.0 * np.eye(3, dtype=np.complex128))

    def reference_snapshot_fast(self) -> ExactBridgeSnapshot:
        cached = self._reference_snapshot_fast_cache
        if cached is not None:
            return cached

        class _Ref:
            q = 0.0
            p = 0.0
            phi_lock = 0.0
            chi_eb = 0.0
            xi_ord = 1.0

        energy_ref = self._reference_energy()
        modes = self._route_modes(energy_ref, _Ref())
        weights = np.asarray([m.weight for m in modes], dtype=float)
        weights = np.clip(weights, 1.0e-12, None)
        weights = weights / np.sum(weights)
        order = np.argsort(weights)[::-1][: self.weak_dim]

        sigma2 = np.asarray(weights[order], dtype=float)
        sigma2 = sigma2 / max(float(np.mean(sigma2)), 1.0e-12)
        phase_amp = math.tanh(max(self._phase31(energy_ref), 0.0))
        delta_modes = phase_amp * np.asarray([modes[i].delay for i in order], dtype=float)
        lambda_modes = np.asarray([1.0 - modes[i].lock for i in order], dtype=float)
        omega_even_modes = np.asarray([modes[i].holo_phase for i in order], dtype=float)
        omega_odd_modes = np.asarray([modes[i].orientation * modes[i].holo_phase for i in order], dtype=float)
        phi_gate_modes = np.asarray([modes[i].gate_phase for i in order], dtype=float)

        sigma_norm = max(float(np.mean(sigma2)), 1.0)
        obs_scale = self.mu_w / sigma_norm
        delta_ctr = delta_modes - float(np.mean(delta_modes))
        lambda_ctr = lambda_modes - float(np.mean(lambda_modes))
        gamma3 = float((obs_scale ** 2) * np.mean(delta_ctr**2))
        gamma8 = float((obs_scale ** 2) * np.mean(lambda_ctr**2))
        drive_frequency = math.pi / max(self.geometry.baseline_km, 1.0)
        drive_phase = float(np.mean(phi_gate_modes) + np.mean(omega_odd_modes))
        drive_width_km = float(np.clip(0.10 * self.geometry.baseline_km * (1.0 + self.geometry.frac_width), 30.0, 150.0))
        xi_target = float(np.clip(1.0 - obs_scale * float(np.mean(lambda_modes)), 0.85, 1.10))
        snapshot = ExactBridgeSnapshot(
            sigma2=tuple(float(x) for x in sigma2.tolist()),
            delta_modes=tuple(float(x) for x in delta_modes.tolist()),
            lambda_modes=tuple(float(x) for x in lambda_modes.tolist()),
            omega_even_modes=tuple(float(x) for x in omega_even_modes.tolist()),
            omega_odd_modes=tuple(float(x) for x in omega_odd_modes.tolist()),
            phi_gate_modes=tuple(float(x) for x in phi_gate_modes.tolist()),
            gamma3=float(gamma3),
            gamma8=float(gamma8),
            drive_frequency=float(drive_frequency),
            drive_phase=float(drive_phase),
            drive_width_km=float(drive_width_km),
            xi_target=float(xi_target),
            q0=float(obs_scale * np.mean(delta_modes)),
            p0=float(obs_scale * np.mean(omega_even_modes)),
            phi0=float(obs_scale * np.mean(phi_gate_modes)),
            chi0=float(obs_scale * np.mean(omega_odd_modes)),
            xi0=float(np.clip(1.0 - obs_scale * np.mean(lambda_modes), 0.85, 1.05)),
        )
        self._reference_snapshot_fast_cache = snapshot
        return snapshot

    def reference_snapshot(self) -> ExactBridgeSnapshot:
        return self.reference_snapshot_fast()


def build_clean_exact_bridge(
    geometry: CleanChannelGeometry,
    *,
    dm31_ref_eV2: float,
    matter_density_gcc: float = 2.6,
    electron_fraction: float = 0.5,
    transport_mode: str = "strict_cycle",
    k_common_scale: float = 1.0,
    aux_v2_scale: float = 1.0,
) -> WeakCleanExactBridge:
    return WeakCleanExactBridge(
        geometry,
        dm31_ref_eV2=dm31_ref_eV2,
        matter_density_gcc=matter_density_gcc,
        electron_fraction=electron_fraction,
        transport_mode=transport_mode,
        k_common_scale=k_common_scale,
        aux_v2_scale=aux_v2_scale,
    )


__all__ = [
    "ExactBridgeSnapshot",
    "MicroscopicQuadraticKernel",
    "WeakCleanExactBridge",
    "build_clean_exact_bridge",
]
