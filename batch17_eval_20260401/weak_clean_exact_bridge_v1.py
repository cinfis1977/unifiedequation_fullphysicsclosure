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
    shift = max(float(np.max(vals.real)), 0.0)
    exp_vals = np.exp(vals - shift)
    lam_i = vals[:, None]
    lam_j = vals[None, :]
    diff = lam_i - lam_j
    numer = exp_vals[:, None] - exp_vals[None, :]
    f = np.broadcast_to(exp_vals[:, None], diff.shape).astype(np.complex128).copy()
    mask = np.abs(diff) > 1.0e-12
    f[mask] = numer[mask] / diff[mask]
    return _c128(vecs @ (f * e_tilde) @ inv_vecs)


def _unitary_factor(a: Array) -> Array:
    arr = _c128(a)
    scale = max(float(np.linalg.norm(arr)), 1.0)
    arr = arr / scale
    gram = _hermitize(arr.conj().T @ arr)
    vals, vecs = np.linalg.eigh(gram)
    inv_sqrt = vecs @ np.diag(1.0 / np.sqrt(np.clip(vals.real, 1e-12, None))) @ vecs.conj().T
    return arr @ _c128(inv_sqrt)


def _psd_clip(a: Array, *, tol: float = 1.0e-12) -> Array:
    herm = _hermitize(a)
    vals, vecs = np.linalg.eigh(herm)
    vals = np.clip(vals.real, tol, None)
    return _c128(vecs @ np.diag(vals) @ vecs.conj().T)


def _trace_normalize_psd(a: Array, *, tol: float = 1.0e-12) -> Array:
    psd = _psd_clip(a, tol=tol)
    tr = max(float(np.trace(psd).real), tol)
    return _c128(psd / tr)


def _matrix_sqrt_psd(a: Array, *, tol: float = 1.0e-12) -> Array:
    psd = _psd_clip(a, tol=tol)
    vals, vecs = np.linalg.eigh(psd)
    vals = np.clip(vals.real, tol, None)
    return _c128(vecs @ np.diag(np.sqrt(vals)) @ vecs.conj().T)


def _psd_fidelity(a: Array, b: Array, *, tol: float = 1.0e-12) -> float:
    rho_a = _trace_normalize_psd(a, tol=tol)
    rho_b = _trace_normalize_psd(b, tol=tol)
    sqrt_a = _matrix_sqrt_psd(rho_a, tol=tol)
    overlap = _hermitize(sqrt_a @ rho_b @ sqrt_a)
    vals = np.linalg.eigvalsh(overlap)
    fid = float(np.sum(np.sqrt(np.clip(vals.real, 0.0, None))))
    return float(max(0.0, min(1.0, fid)))


def _psd_geometric_mean(a: Array, b: Array, *, tol: float = 1.0e-12) -> Array:
    rho_a = _trace_normalize_psd(a, tol=tol)
    rho_b = _trace_normalize_psd(b, tol=tol)
    sqrt_a = _matrix_sqrt_psd(rho_a, tol=tol)
    overlap = _hermitize(sqrt_a @ rho_b @ sqrt_a)
    sqrt_overlap = _matrix_sqrt_psd(overlap, tol=tol)
    return _trace_normalize_psd(_hermitize(sqrt_a @ sqrt_overlap @ sqrt_a), tol=tol)


def _selector_psd_footprint(pi_op: Array, *, tol: float = 1.0e-12) -> Array:
    op = _c128(pi_op)
    abs_op = _matrix_sqrt_psd(_hermitize(op.conj().T @ op), tol=tol)
    return _trace_normalize_psd(abs_op, tol=tol)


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
class ProjectedWeakGeometricObject:
    sigma2: tuple[float, float, float]
    basis: Array
    O_delta: Array
    O_lambda: Array
    O_omega_even: Array
    O_omega_odd: Array
    O_phi: Array
    J_delta: Array
    J_lambda: Array
    J_omega_even: Array
    J_omega_odd: Array
    J_phi: Array
    delta_h_sub_edge: Array
    delta_h_sub_w: Array
    delta_m2: Array
    h_geo: Array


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
        self._projected_geo_cache: dict[tuple[Any, ...], ProjectedWeakGeometricObject] = {}
        self._edge_quantities_cache: dict[tuple[Any, ...], tuple[list[RouteMode], Array, Array, Array, Array, Array]] = {}
        self._response_base_cache: dict[tuple[Any, ...], tuple[Any, ...]] = {}
        self._raw_exact_history_cache: dict[tuple[Any, ...], tuple[int, Array, Array, tuple[Array, ...]]] = {}
        self._appearance_ref_gate_cache: dict[tuple[float], tuple[float, float, float]] = {}
        self._appearance_ref_profile_cache: tuple[float, float, float, float] | None = None
        self._support_window_quantile_cache: tuple[float, float, float] | None = None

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

    def _support_energy_nodes(self) -> Array:
        e_lo = max(float(self.geometry.support_lo), 0.20)
        e_hi = max(float(self.geometry.support_hi), e_lo + 1.0e-6)
        if e_hi <= e_lo + 1.0e-9:
            return np.asarray([e_lo], dtype=float)
        phase_lo = self._phase31(e_hi)
        phase_hi = self._phase31(e_lo)
        phase_span = max(abs(float(phase_hi - phase_lo)), 0.0)
        half_period = 0.5 * math.pi
        n_nodes = int(math.ceil(phase_span / max(half_period, 1.0e-9))) * 8 + 1
        n_nodes = min(max(n_nodes, 17), 97)
        if n_nodes % 2 == 0:
            n_nodes += 1
        return np.linspace(e_lo, e_hi, n_nodes, dtype=float)

    def _transport_phase_window(self, energy_gev: float) -> float:
        phase31 = max(float(self._phase31(energy_gev)), 0.0)
        sin31 = math.sin(phase31)
        cos31 = math.cos(phase31)
        conv = sin31 * sin31
        holo = abs(sin31 * cos31)
        if str(self.geometry.channel_type) == "appearance":
            window = conv + holo
        else:
            window = conv * (1.0 + 0.5 * cos31 * cos31)
        return float(max(window, 1.0e-12))

    def _support_weighted_energy_stats(self) -> tuple[float, float]:
        nodes = self._support_energy_nodes()
        weights = np.asarray([self._transport_phase_window(float(e)) for e in nodes], dtype=float)
        weights = np.clip(weights, 1.0e-12, None)
        weights /= float(np.sum(weights))
        mean_e = float(np.sum(weights * nodes))
        var_e = float(np.sum(weights * (nodes - mean_e) ** 2))
        sigma_e = math.sqrt(max(var_e, 0.0))
        sigma_floor = 0.05 * max(mean_e, 0.20)
        return mean_e, max(sigma_e, sigma_floor)


    def _support_window_quantiles(self) -> tuple[float, float, float]:
        cached = self._support_window_quantile_cache
        if cached is not None:
            return (float(cached[0]), float(cached[1]), float(cached[2]))
        nodes = self._support_energy_nodes()
        weights = np.asarray([self._transport_phase_window(float(e)) for e in nodes], dtype=float)
        weights = np.clip(weights, 1.0e-12, None)
        weights /= float(np.sum(weights))
        cdf = np.cumsum(weights)
        def _q(p: float) -> float:
            idx = int(np.searchsorted(cdf, float(p), side="left"))
            idx = min(max(idx, 0), nodes.size - 1)
            return float(nodes[idx])
        out = (_q(0.35), _q(0.50), _q(0.65))
        self._support_window_quantile_cache = out
        return (float(out[0]), float(out[1]), float(out[2]))
    def _reference_energy(self) -> float:
        mean_e, _sigma_e = self._support_weighted_energy_stats()
        return float(max(mean_e, 0.20))

    @staticmethod
    def _smoothstep01(z: float) -> float:
        z = max(0.0, min(1.0, float(z)))
        return float(z * z * (3.0 - 2.0 * z))

    def _reference_substrate_state(self) -> Any:
        snapshot = self.reference_snapshot_fast()

        class _Ref:
            pass

        ref = _Ref()
        ref.q = float(snapshot.q0)
        ref.p = float(snapshot.p0)
        ref.phi_lock = float(snapshot.phi0)
        ref.chi_eb = float(snapshot.chi0)
        ref.xi_ord = float(snapshot.xi0)
        return ref

    def _appearance_reference_pi_profile(self) -> tuple[float, float]:
        cached = self._appearance_ref_profile_cache
        if cached is not None:
            return (float(cached[0]), float(cached[1]))
        x_ref = self._reference_substrate_state()
        nodes = self._support_energy_nodes()
        rels: list[float] = []
        t_local_norms: list[float] = []
        for energy_node in nodes:
            _modes_l, _kernel_l, _Sigma_E, _R_E, _A_app, _R_live, _Sigma_live, Pi_local, _basis_seed, _T_conv, _T_conv_B = self._appearance_live_local_blocks(
                float(energy_node), x_ref
            )
            _beta, _R_anchor, _Sigma_anchor, Pi_anchor = self._appearance_anchor_blocks(float(energy_node), x_ref)
            rels.append(float(np.linalg.norm(Pi_local - Pi_anchor) / max(float(np.linalg.norm(Pi_local)), 1.0e-18)))
            T_local = _hermitize(_R_live @ Pi_local @ _R_live)
            t_local_norms.append(float(np.linalg.norm(T_local)))
        if not rels:
            out = (1.0e-12, 1.0, 1.0e-12, 1.0)
            self._appearance_ref_profile_cache = out
            return (float(out[0]), float(out[1]))
        if len(rels) == 1:
            gate_lo = max(float(rels[0]), 1.0e-12)
            out = (gate_lo, gate_lo + 1.0e-12, gate_lo, gate_lo + 1.0e-12)
            self._appearance_ref_profile_cache = out
            return (float(out[0]), float(out[1]))
        log_rel = np.log1p(np.asarray(rels, dtype=float))
        diffs = np.diff(log_rel)
        gap_idx = int(np.argmax(np.maximum(diffs, 0.0)))
        gate_lo = float(rels[gap_idx])
        gate_hi = float(rels[min(gap_idx + 1, len(rels) - 1)])
        if gate_hi <= gate_lo + 1.0e-12:
            gate_hi = gate_lo + 1.0e-12
        positive_pre = np.maximum(diffs[:gap_idx], 0.0)
        if positive_pre.size == 0 or float(np.max(positive_pre)) <= 0.0:
            conn_lo = gate_lo
            conn_hi = gate_hi
        else:
            shoulder_idx = int(np.argmax(positive_pre))
            crest_idx = int(np.argmax(np.asarray(t_local_norms[: gap_idx + 1], dtype=float)))
            inner_idx = min(crest_idx + max((shoulder_idx - crest_idx) // 2, 1), len(rels) - 1)
            outer_idx = min(shoulder_idx, len(rels) - 1)
            conn_lo = float(rels[crest_idx])
            conn_hi = float(math.sqrt(max(float(rels[inner_idx]), 1.0e-18) * max(float(rels[outer_idx]), 1.0e-18)))
            if conn_hi <= conn_lo + 1.0e-12:
                conn_hi = max(gate_lo, conn_lo + 1.0e-12)
        out = (gate_lo, gate_hi, conn_lo, conn_hi)
        self._appearance_ref_profile_cache = out
        return (gate_lo, gate_hi)

    def _appearance_reference_pi_turnon_profile(self) -> tuple[float, float]:
        cached = self._appearance_ref_profile_cache
        if cached is None:
            self._appearance_reference_pi_profile()
            cached = self._appearance_ref_profile_cache
        assert cached is not None
        return (float(cached[2]), float(cached[3]))

    def _appearance_reference_pi_metrics(self, energy_gev: float) -> tuple[float, float, float]:
        key = (float(energy_gev),)
        cached = self._appearance_ref_gate_cache.get(key)
        if cached is not None:
            return cached
        x_ref = self._reference_substrate_state()
        _modes_l, _kernel_l, _Sigma_E, _R_E, _A_app, _R_live, _Sigma_live, Pi_local, _basis_seed, _T_conv, _T_conv_B = self._appearance_live_local_blocks(
            float(energy_gev), x_ref
        )
        _beta, _R_anchor, _Sigma_anchor, Pi_anchor = self._appearance_anchor_blocks(float(energy_gev), x_ref)
        pi_rel = float(np.linalg.norm(Pi_local - Pi_anchor) / max(float(np.linalg.norm(Pi_local)), 1.0e-18))
        gate_lo, gate_hi = self._appearance_reference_pi_profile()
        gate = self._smoothstep01(
            (math.log1p(pi_rel) - math.log1p(gate_lo)) / max(math.log1p(gate_hi) - math.log1p(gate_lo), 1.0e-12)
        )
        conn_lo, conn_hi = self._appearance_reference_pi_turnon_profile()
        conn_on = self._smoothstep01(
            (math.log1p(pi_rel) - math.log1p(conn_lo)) / max(math.log1p(conn_hi) - math.log1p(conn_lo), 1.0e-12)
        )
        conn_weight = float(conn_on * (1.0 - gate))
        out = (float(gate), float(pi_rel), float(conn_weight))
        self._cache_set(self._appearance_ref_gate_cache, key, out)
        return out

    def _active_band_parameters(self) -> tuple[float, float]:
        return self._support_weighted_energy_stats()

    def _energy_resonance_scale(self, energy_gev: float) -> float:
        nodes = self._support_energy_nodes()
        max_window = max(float(np.max([self._transport_phase_window(float(e)) for e in nodes])), 1.0e-12)
        return float(self._transport_phase_window(energy_gev) / max_window)

    def _route_invariants(self, modes: list[RouteMode]) -> tuple[float, float, float, float, float]:
        weights = np.clip(_f64([m.weight for m in modes]), 1.0e-12, None)
        weights /= max(float(np.sum(weights)), 1.0e-12)
        delays = _f64([m.delay for m in modes])
        locks = _f64([m.lock for m in modes])
        gates = _f64([m.gate_phase for m in modes])
        holos = _f64([m.holo_phase for m in modes])
        orient = _f64([m.orientation for m in modes])
        delay_rms = math.sqrt(max(float(np.sum(weights * delays * delays)), 0.0))
        lock_support = float(np.sum(weights * np.clip(locks, 0.0, 1.2)))
        gate_rms = math.sqrt(max(float(np.sum(weights * gates * gates)), 0.0))
        holo_rms = math.sqrt(max(float(np.sum(weights * holos * holos)), 0.0))
        orient_rms = math.sqrt(max(float(np.sum(weights * orient * orient)), 0.0))
        return delay_rms, lock_support, gate_rms, holo_rms, orient_rms

    def _auxiliary_hybrid_scale(self, energy_gev: float, x: Any, modes: list[RouteMode]) -> float:
        band = self._energy_resonance_scale(energy_gev)
        q = float(getattr(x, "q", 0.0))
        p = float(getattr(x, "p", 0.0))
        phi_lock = float(getattr(x, "phi_lock", 0.0))
        chi_eb = float(getattr(x, "chi_eb", 0.0))
        xi_ord = float(getattr(x, "xi_ord", 1.0))
        delay_rms, lock_support, gate_rms, holo_rms, orient_rms = self._route_invariants(modes)
        state_norm = math.sqrt(q * q + p * p + phi_lock * phi_lock + chi_eb * chi_eb + (xi_ord - 1.0) ** 2)
        phase_norm = math.sqrt(gate_rms * gate_rms + holo_rms * holo_rms)
        support_norm = math.sqrt(max(lock_support, 1.0e-12))
        route_norm = math.sqrt(delay_rms * delay_rms + orient_rms * orient_rms)
        return float(max(band * support_norm * math.sqrt(state_norm * state_norm + phase_norm * phase_norm + route_norm * route_norm), 1.0e-12))

    def _auxiliary_sheet_scale(self, energy_gev: float, x: Any, modes: list[RouteMode]) -> float:
        band = self._energy_resonance_scale(energy_gev)
        phase_amp = math.tanh(max(self._phase31(energy_gev), 0.0))
        q = float(getattr(x, "q", 0.0))
        p = float(getattr(x, "p", 0.0))
        phi_lock = float(getattr(x, "phi_lock", 0.0))
        chi_eb = float(getattr(x, "chi_eb", 0.0))
        xi_ord = float(getattr(x, "xi_ord", 1.0))
        delay_rms, lock_support, gate_rms, holo_rms, orient_rms = self._route_invariants(modes)
        state_norm = math.sqrt(q * q + p * p + phi_lock * phi_lock + chi_eb * chi_eb + (xi_ord - 1.0) ** 2)
        sheet_norm = math.sqrt(delay_rms * delay_rms + gate_rms * gate_rms + holo_rms * holo_rms + orient_rms * orient_rms)
        return float(
            self.aux_v2_scale
            * band
            * max(phase_amp, 1.0e-12)
            * max(math.sqrt(max(lock_support, 1.0e-12)), 1.0e-12)
            * math.sqrt(1.0 + state_norm * state_norm + sheet_norm * sheet_norm)
        )

    def _active_band_nodes(self) -> tuple[Array, Array]:
        nodes = self._support_energy_nodes()
        weights = np.asarray([self._transport_phase_window(float(e)) for e in nodes], dtype=float)
        weights = np.clip(weights, 1e-12, None)
        weights /= np.sum(weights)
        return nodes, weights

    def _memory_reference_nodes(self, energy_gev: float | None = None) -> tuple[Array, Array]:
        if energy_gev is not None:
            e_lo = max(float(self.geometry.support_lo), 0.20)
            e_hi = max(float(self.geometry.support_hi), e_lo + 1e-6)
            e_ref = float(min(max(float(energy_gev), e_lo), e_hi))
            return np.asarray([e_ref], dtype=float), np.asarray([1.0], dtype=float)
        return self._active_band_nodes()

    def _route_modes(self, energy_gev: float, x: Any) -> list[RouteMode]:
        _ = x
        phase_amp = math.tanh(max(self._phase31(energy_gev), 0.0))
        base = _topology_for_channel(
            channel_type=str(self.geometry.channel_type),
            is_antinu=bool(self.geometry.is_antinu),
            phase_amp=phase_amp,
            frac_width=float(self.geometry.frac_width),
        )
        return [
            RouteMode(
                name=m.name,
                weight=float(m.weight),
                delay=float(m.delay),
                lock=float(m.lock),
                gate_phase=float(m.gate_phase),
                holo_phase=float(m.holo_phase),
                orientation=float(m.orientation),
            )
            for m in base
        ]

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
        a = _c128(generator * float(time_scale))
        vals, vecs = np.linalg.eig(a)
        shift = max(float(np.max(vals.real)), 0.0)
        u_full = _c128(vecs @ np.diag(np.exp(vals - shift)) @ np.linalg.inv(vecs))
        return _unitary_factor(u_full[: self.edge_dim, : self.edge_dim])

    def _edge_transport_amplitude(self, kernel: MicroscopicQuadraticKernel, time_scale: float) -> Array:
        generator = self._phase_space_generator(kernel)
        a = _c128(generator * float(time_scale))
        vals, vecs = np.linalg.eig(a)
        shift = max(float(np.max(vals.real)), 0.0)
        u_full = _c128(vecs @ np.diag(np.exp(vals - shift)) @ np.linalg.inv(vecs))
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
        occ_total = max(float(np.sum(occ_raw)), 1.0e-12)
        return _f64(occ_raw / occ_total)

    def _return_weight_vector_derivative(self, modes: list[RouteMode], shift: str) -> Array:
        weights = np.clip(_f64([m.weight for m in modes]), 1.0e-9, None)
        locks = np.clip(_f64([m.lock for m in modes]), 0.0, 1.2)
        orient = _f64([m.orientation for m in modes])
        dlocks = self._shift_primitive_derivative(locks, shift if shift == "lambda" else None, orient)
        occ_raw = weights * np.maximum(locks, 1.0e-6)
        d_occ_raw = weights * np.where(locks > 1.0e-6, dlocks, 0.0)
        occ_total = max(float(np.sum(occ_raw)), 1.0e-12)
        d_occ_total = float(np.sum(d_occ_raw))
        return _f64((d_occ_raw * occ_total - occ_raw * d_occ_total) / max(occ_total * occ_total, 1.0e-12))

    def _return_selector(self, modes: list[RouteMode], kernel: MicroscopicQuadraticKernel, energy_gev: float) -> Array:
        u_edge = self._cycle_edge_amplitude(kernel, energy_gev)
        pi_ret = np.zeros((self.edge_dim, self.edge_dim), dtype=np.complex128)
        for proj in self.edge_projectors:
            pi_ret += proj @ u_edge @ proj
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
        pi_ret = np.zeros((self.edge_dim, self.edge_dim), dtype=np.complex128)
        d_pi_ret = np.zeros((self.edge_dim, self.edge_dim), dtype=np.complex128)
        for proj in self.edge_projectors:
            pi_ret += proj @ u_edge @ proj
            d_pi_ret += proj @ du_edge @ proj
        return _c128(pi_ret), _c128(d_pi_ret)

    def _conversion_branch_support(self, modes: list[RouteMode]) -> tuple[Array, Array]:
        weights = np.clip(_f64([m.weight for m in modes]), 1.0e-12, None)
        weights /= max(float(np.sum(weights)), 1.0e-12)
        orient = np.clip(_f64([m.orientation for m in modes]), -1.0, 1.0)
        mix = np.sqrt(np.clip(1.0 - orient * orient, 0.0, None))
        plus_raw = np.clip(weights * (np.clip(orient, 0.0, None) + 0.5 * mix), 0.0, None)
        minus_raw = np.clip(weights * (np.clip(-orient, 0.0, None) + 0.5 * mix), 0.0, None)
        plus = plus_raw / max(float(np.sum(plus_raw)), 1.0e-12)
        minus = minus_raw / max(float(np.sum(minus_raw)), 1.0e-12)
        return _f64(plus), _f64(minus)

    def _appearance_basis_seed(self, modes: list[RouteMode], C_E: Array, energy_gev: float) -> Array:
        plus, minus = self._conversion_branch_support(modes)
        overlap = np.sqrt(np.clip(plus * minus, 0.0, None))
        S_overlap = np.diag(overlap).astype(np.complex128)
        phase_amp = math.tanh(max(self._phase31(energy_gev), 0.0))
        geom_scale = float(max(phase_amp, 0.0)) * self._energy_resonance_scale(energy_gev)
        alpha = max(0.0, 1.0 - geom_scale) ** 2
        C_overlap = _hermitize(S_overlap @ _c128(C_E) @ S_overlap)
        C_seed = _hermitize((1.0 - alpha) * _c128(C_E) + alpha * C_overlap)
        _, basis_seed = self._weak_basis(C_seed)
        return basis_seed

    def _appearance_transport_map(self, modes: list[RouteMode], C_E: Array, energy_gev: float) -> Array:
        plus, minus = self._conversion_branch_support(modes)
        overlap = np.sqrt(np.clip(plus * minus, 0.0, None))
        overlap_norm = overlap / max(float(np.max(overlap)), 1.0e-12)
        phase_amp = math.tanh(max(self._phase31(energy_gev), 0.0))
        geom_scale = float(max(phase_amp, 0.0)) * self._energy_resonance_scale(energy_gev)
        tail = max(0.0, min(1.0, 1.0 - geom_scale / 0.35))
        scale = (1.0 - tail) + tail * overlap_norm
        support = np.diag(scale).astype(np.complex128)
        unsupported = np.diag(np.clip(1.0 - overlap_norm, 0.0, None) ** 2).astype(np.complex128)
        C_unsupported = _hermitize(unsupported @ _c128(C_E) @ unsupported)
        evals, evecs = np.linalg.eigh(C_unsupported)
        v_soft = _c128(evecs[:, int(np.argmax(evals.real))])
        norm = float(np.linalg.norm(v_soft))
        if norm <= 1.0e-12:
            return _c128(support)
        v_soft = _c128(v_soft / norm)
        proj_soft = np.eye(self.edge_dim, dtype=np.complex128) - tail * np.outer(v_soft, v_soft.conj())
        return _c128(support @ proj_soft)

    def _appearance_tail_anchor_gate(self, energy_gev: float) -> float:
        gate, _pi_rel, _conn_weight = self._appearance_reference_pi_metrics(float(energy_gev))
        return float(gate)

    def _appearance_structural_envelope(
        self,
        modes: list[RouteMode],
        R_E: Array,
        Pi_conv: Array,
    ) -> tuple[float, Array, Array, Array, Array, Array]:
        _ = modes
        C_edge = _hermitize(R_E.conj().T @ R_E)
        T_conv_raw = _hermitize(R_E @ Pi_conv @ R_E)
        C_conv = _hermitize(T_conv_raw.conj().T @ T_conv_raw)
        selector_psd = _selector_psd_footprint(Pi_conv)
        sqrt_edge = _matrix_sqrt_psd(C_edge)
        C_sup = _hermitize(sqrt_edge @ selector_psd @ sqrt_edge)
        tr_conv = max(float(np.trace(C_conv).real), 0.0)
        tr_sup = max(float(np.trace(C_sup).real), 0.0)
        rho_conv = _trace_normalize_psd(C_conv if tr_conv > 1.0e-18 else C_edge)
        rho_sup = _trace_normalize_psd(C_sup if tr_sup > 1.0e-18 else C_edge)
        C_env = _psd_geometric_mean(rho_conv, rho_sup)
        beta = _psd_fidelity(rho_conv, rho_sup)
        lam_max = max(float(np.max(np.linalg.eigvalsh(C_env).real)), 1.0e-12)
        A_car = _matrix_sqrt_psd(C_env / lam_max)
        C_basis = _hermitize(A_car @ C_conv @ A_car)
        return beta, A_car, C_env, C_basis, C_sup, C_conv

    def _appearance_intrinsic_basis(
        self,
        C_app: Array,
        T_conv_B: Array,
        C_shadow: Array,
    ) -> tuple[Array, Array]:
        vals, vecs = self._ordered_basis(C_app)
        basis = _c128(vecs[:, : self.weak_dim].copy())
        sel_vals = np.asarray(vals[: self.weak_dim], dtype=float).copy()
        H2 = _hermitize(T_conv_B.conj().T @ T_conv_B)
        H3 = _hermitize(C_shadow)
        scale = max(float(sel_vals[0]) if len(sel_vals) > 0 else 0.0, 1.0)
        tol = max(1.0e-9, 1.0e-6 * scale)
        start = 0
        while start < self.weak_dim:
            end = start + 1
            while end < self.weak_dim and abs(float(sel_vals[end - 1] - sel_vals[end])) <= tol:
                end += 1
            sub = _c128(basis[:, start:end])
            if end - start > 1:
                H2_sub = _hermitize(sub.conj().T @ H2 @ sub)
                evals2, rot2 = np.linalg.eigh(H2_sub)
                order2 = np.argsort(evals2.real)[::-1]
                sub = _c128(sub @ rot2[:, order2])
                evals2 = np.asarray(evals2[order2].real, dtype=float)
                scale2 = max(float(np.max(np.abs(evals2))) if evals2.size else 0.0, 1.0)
                tol2 = max(1.0e-9, 1.0e-6 * scale2)
                inner_start = 0
                while inner_start < (end - start):
                    inner_end = inner_start + 1
                    while inner_end < (end - start) and abs(float(evals2[inner_end - 1] - evals2[inner_end])) <= tol2:
                        inner_end += 1
                    if inner_end - inner_start > 1:
                        sub2 = _c128(sub[:, inner_start:inner_end])
                        H3_sub = _hermitize(sub2.conj().T @ H3 @ sub2)
                        evals3, rot3 = np.linalg.eigh(H3_sub)
                        order3 = np.argsort(evals3.real)[::-1]
                        sub[:, inner_start:inner_end] = _c128(sub2 @ rot3[:, order3])
                    inner_start = inner_end
            basis[:, start:end] = sub
            start = end
        for i in range(basis.shape[1]):
            idx = int(np.argmax(np.abs(basis[:, i])))
            phase = np.angle(basis[idx, i])
            basis[:, i] *= np.exp(-1j * phase)
            if np.real(basis[idx, i]) < 0.0:
                basis[:, i] *= -1.0
        return sel_vals, _c128(basis)

    def _appearance_theorem_object(
        self,
        modes: list[RouteMode],
        R_E: Array,
        Sigma_E: Array,
        Pi_conv: Array,
        Pi_shadow: Array,
    ) -> tuple[float, Array, Array, Array, Array, Array, Array, Array, Array, Array, Array, Array]:
        _ = Pi_shadow
        plus, minus = self._conversion_branch_support(modes)
        s_plus = np.diag(np.sqrt(np.clip(plus, 0.0, None))).astype(np.complex128)
        s_minus = np.diag(np.sqrt(np.clip(minus, 0.0, None))).astype(np.complex128)
        Sigma_branch = _hermitize(s_plus @ Sigma_E @ s_minus + s_minus @ Sigma_E @ s_plus)
        beta, A_app, C_env, _C_basis_env, C_sup, C_conv = self._appearance_structural_envelope(modes, R_E, Sigma_branch)
        T_conv_raw = _hermitize(R_E @ Sigma_branch @ R_E)
        T_conv_B_raw = _hermitize(R_E @ Sigma_branch @ Sigma_E @ R_E)
        T_conv = _hermitize(A_app @ T_conv_raw @ A_app)
        T_conv_B = _hermitize(A_app @ T_conv_B_raw @ A_app)
        C_app = _hermitize(T_conv.conj().T @ T_conv)
        C_shadow = _trace_normalize_psd(_hermitize(Sigma_branch.conj().T @ Sigma_branch))
        _, basis_seed = self._appearance_intrinsic_basis(C_app, T_conv_B, C_shadow)
        return beta, A_app, C_env, C_sup, C_conv, T_conv_raw, T_conv_B_raw, T_conv, T_conv_B, C_app, C_shadow, basis_seed

    def _appearance_structural_connection_weight(self, energy_gev: float, x: Any) -> float:
        modes, kernel = self._quadratic_kernel(energy_gev, x)
        _D_E, _D_Q, Sigma_E, R_E = self._dynamic_blocks(kernel)
        Pi_conv = self._conversion_selector(modes, kernel, energy_gev)
        Pi_shadow = self._return_selector(modes, kernel, energy_gev)
        beta, _A_app, _C_env, _C_sup, _C_conv, _T_raw, _T_B_raw, _T_conv, _T_conv_B, _C_app, _C_shadow, _basis_seed = self._appearance_theorem_object(modes, R_E, Sigma_E, Pi_conv, Pi_shadow)
        return float(beta)

    def _appearance_theorem_object_derivative_fd(
        self,
        energy_gev: float,
        x: Any,
        shift: str,
        *,
        eps_fd: float | None = None,
    ) -> tuple[Array, Array, Array, Array, Array, Array, Array, Array]:
        eps = float(self._state_scale() if eps_fd is None else eps_fd)
        eps = max(abs(eps), 1.0e-5)
        modes_p, kernel_p = self._quadratic_kernel(energy_gev, x, shift=shift, eps=+eps)
        _D_E_p, _D_Q_p, Sigma_E_p, R_E_p = self._dynamic_blocks(kernel_p)
        Pi_conv_p = self._conversion_selector(modes_p, kernel_p, energy_gev)
        Pi_shadow_p = self._return_selector(modes_p, kernel_p, energy_gev)
        _beta_p, A_app_p, _C_env_p, _C_sup_p, _C_conv_p, _T_raw_p, _T_B_raw_p, T_conv_p, T_conv_B_p, C_app_p, C_shadow_p, _basis_p = self._appearance_theorem_object(modes_p, R_E_p, Sigma_E_p, Pi_conv_p, Pi_shadow_p)

        modes_m, kernel_m = self._quadratic_kernel(energy_gev, x, shift=shift, eps=-eps)
        _D_E_m, _D_Q_m, Sigma_E_m, R_E_m = self._dynamic_blocks(kernel_m)
        Pi_conv_m = self._conversion_selector(modes_m, kernel_m, energy_gev)
        Pi_shadow_m = self._return_selector(modes_m, kernel_m, energy_gev)
        _beta_m, A_app_m, _C_env_m, _C_sup_m, _C_conv_m, _T_raw_m, _T_B_raw_m, T_conv_m, T_conv_B_m, C_app_m, C_shadow_m, _basis_m = self._appearance_theorem_object(modes_m, R_E_m, Sigma_E_m, Pi_conv_m, Pi_shadow_m)

        scale = 1.0 / max(2.0 * eps, 1.0e-12)
        dA_app = _c128((A_app_p - A_app_m) * scale)
        dC_app = _c128((C_app_p - C_app_m) * scale)
        dT_conv = _c128((T_conv_p - T_conv_m) * scale)
        dT_conv_B = _c128((T_conv_B_p - T_conv_B_m) * scale)
        dR_app_fd = _c128((A_app_p @ R_E_p @ A_app_p - A_app_m @ R_E_m @ A_app_m) * scale)
        dSigma_app_fd = _c128((A_app_p @ Sigma_E_p @ A_app_p - A_app_m @ Sigma_E_m @ A_app_m) * scale)
        dPi_conv_fd = _c128((Pi_conv_p - Pi_conv_m) * scale)
        dC_shadow = _c128((C_shadow_p - C_shadow_m) * scale)
        return dA_app, dC_app, dT_conv, dT_conv_B, dR_app_fd, dSigma_app_fd, dPi_conv_fd, dC_shadow

    def _appearance_intrinsic_bundle_connection(
        self,
        C: Array,
        T_conv_B: Array,
        C_shadow: Array,
        basis: Array,
        dC: Array,
        dT_conv_B: Array,
        dC_shadow: Array,
    ) -> Array:
        vals = np.asarray(np.linalg.eigvalsh(_hermitize(C)).real, dtype=float)
        vals = np.sort(vals)[::-1][: self.weak_dim]
        basis_arr = _c128(basis)
        dC_h = _hermitize(dC)
        H2 = _hermitize(T_conv_B.conj().T @ T_conv_B)
        dH2 = _hermitize(dT_conv_B.conj().T @ T_conv_B + T_conv_B.conj().T @ dT_conv_B)
        H3 = _hermitize(C_shadow)
        dH3 = _hermitize(dC_shadow)
        scale = max(float(vals[0]) if len(vals) > 0 else 0.0, 1.0)
        tol = max(1.0e-9, 1.0e-6 * scale)
        clusters: list[tuple[int, int]] = []
        start = 0
        while start < self.weak_dim:
            end = start + 1
            while end < self.weak_dim and abs(float(vals[end - 1] - vals[end])) <= tol:
                end += 1
            clusters.append((start, end))
            start = end
        H2_basis = _hermitize(basis_arr.conj().T @ H2 @ basis_arr)
        dH2_basis = _hermitize(basis_arr.conj().T @ dH2 @ basis_arr)
        H3_basis = _hermitize(basis_arr.conj().T @ H3 @ basis_arr)
        dH3_basis = _hermitize(basis_arr.conj().T @ dH3 @ basis_arr)
        K = np.zeros((self.weak_dim, self.weak_dim), dtype=np.complex128)
        cluster_of = {}
        h2_cluster_of = {}
        for c_idx, (a, b) in enumerate(clusters):
            h2_diag = np.asarray(np.diag(H2_basis[a:b, a:b]).real, dtype=float)
            scale2 = max(float(np.max(np.abs(h2_diag))) if h2_diag.size else 0.0, 1.0)
            tol2 = max(1.0e-9, 1.0e-6 * scale2)
            sub_start = a
            while sub_start < b:
                sub_end = sub_start + 1
                while sub_end < b and abs(float(H2_basis[sub_end - 1, sub_end - 1].real - H2_basis[sub_end, sub_end].real)) <= tol2:
                    sub_end += 1
                for i in range(sub_start, sub_end):
                    h2_cluster_of[i] = (c_idx, sub_start, sub_end)
                sub_start = sub_end
            for i in range(a, b):
                cluster_of[i] = c_idx
        for i in range(self.weak_dim):
            vi = basis_arr[:, i]
            for j in range(self.weak_dim):
                if i == j:
                    continue
                if cluster_of[i] != cluster_of[j]:
                    gap = float(vals[j] - vals[i])
                    if abs(gap) <= 1.0e-12:
                        continue
                    num = complex(np.vdot(vi, dC_h @ basis_arr[:, j]))
                    K[i, j] = num / gap
                elif h2_cluster_of[i] != h2_cluster_of[j]:
                    hgap = float(H2_basis[j, j].real - H2_basis[i, i].real)
                    if abs(hgap) <= 1.0e-12:
                        continue
                    K[i, j] = complex(dH2_basis[i, j]) / hgap
                else:
                    h3gap = float(H3_basis[j, j].real - H3_basis[i, i].real)
                    if abs(h3gap) <= 1.0e-12:
                        continue
                    K[i, j] = complex(dH3_basis[i, j]) / h3gap
        K = 0.5 * (K - K.conj().T)
        A = 1j * K
        return _hermitize(A - np.trace(A) / 3.0 * np.eye(self.weak_dim, dtype=np.complex128))

    def _appearance_connection_from_theorem_object(
        self,
        energy_gev: float,
        x: Any,
        dx_dL: Array,
    ) -> Array:
        modes0, kernel0 = self._quadratic_kernel(float(energy_gev), x)
        _D_E0, _D_Q0, Sigma_E0, R_E0 = self._dynamic_blocks(kernel0)
        Pi_conv0 = self._conversion_selector(modes0, kernel0, float(energy_gev))
        Pi_shadow0 = self._return_selector(modes0, kernel0, float(energy_gev))
        _beta0, A_app0, _C_env0, _C_sup0, _C_conv0, _T_raw0, _T_B_raw0, T_conv0, T_conv_B0, C_app0, C_shadow0, basis0 = self._appearance_theorem_object(modes0, R_E0, Sigma_E0, Pi_conv0, Pi_shadow0)

        class _Shift:
            pass

        eps = 1.0e-3
        xp = _Shift()
        xm = _Shift()
        xp.q = float(getattr(x, "q", 0.0) + eps * float(dx_dL[0]))
        xp.p = float(getattr(x, "p", 0.0) + eps * float(dx_dL[1]))
        xp.phi_lock = float(getattr(x, "phi_lock", 0.0) + eps * float(dx_dL[2]))
        xp.chi_eb = float(getattr(x, "chi_eb", 0.0) + eps * float(dx_dL[3]))
        xp.xi_ord = float(getattr(x, "xi_ord", 1.0) + eps * float(dx_dL[4]))
        xm.q = float(getattr(x, "q", 0.0) - eps * float(dx_dL[0]))
        xm.p = float(getattr(x, "p", 0.0) - eps * float(dx_dL[1]))
        xm.phi_lock = float(getattr(x, "phi_lock", 0.0) - eps * float(dx_dL[2]))
        xm.chi_eb = float(getattr(x, "chi_eb", 0.0) - eps * float(dx_dL[3]))
        xm.xi_ord = float(getattr(x, "xi_ord", 1.0) - eps * float(dx_dL[4]))

        modes_p, kernel_p = self._quadratic_kernel(float(energy_gev), xp)
        _D_E_p, _D_Q_p, Sigma_E_p, R_E_p = self._dynamic_blocks(kernel_p)
        Pi_conv_p = self._conversion_selector(modes_p, kernel_p, float(energy_gev))
        Pi_shadow_p = self._return_selector(modes_p, kernel_p, float(energy_gev))
        _beta_p, _A_app_p, _C_env_p, _C_sup_p, _C_conv_p, _T_raw_p, _T_B_raw_p, T_conv_p, T_conv_B_p, C_app_p, C_shadow_p, _basis_p = self._appearance_theorem_object(modes_p, R_E_p, Sigma_E_p, Pi_conv_p, Pi_shadow_p)

        modes_m, kernel_m = self._quadratic_kernel(float(energy_gev), xm)
        _D_E_m, _D_Q_m, Sigma_E_m, R_E_m = self._dynamic_blocks(kernel_m)
        Pi_conv_m = self._conversion_selector(modes_m, kernel_m, float(energy_gev))
        Pi_shadow_m = self._return_selector(modes_m, kernel_m, float(energy_gev))
        _beta_m, _A_app_m, _C_env_m, _C_sup_m, _C_conv_m, _T_raw_m, _T_B_raw_m, T_conv_m, T_conv_B_m, C_app_m, C_shadow_m, _basis_m = self._appearance_theorem_object(modes_m, R_E_m, Sigma_E_m, Pi_conv_m, Pi_shadow_m)

        scale = 1.0 / max(2.0 * eps, 1.0e-12)
        dC_app = _c128((C_app_p - C_app_m) * scale)
        dT_conv_B = _c128((T_conv_B_p - T_conv_B_m) * scale)
        dC_shadow = _c128((C_shadow_p - C_shadow_m) * scale)
        conn_bundle = self._appearance_intrinsic_bundle_connection(C_app0, T_conv_B0, C_shadow0, basis0, dC_app, dT_conv_B, dC_shadow)
        return _c128(conn_bundle)

    def _appearance_structural_carrier_derivative_fd(
        self,
        energy_gev: float,
        x: Any,
        shift: str,
        *,
        eps_fd: float | None = None,
    ) -> tuple[Array, Array, Array, Array, Array, Array]:
        dA_app, dC_app, _dT_conv, dT_conv_B, dR_app_fd, dSigma_app_fd, dPi_conv_fd, _dC_shadow = self._appearance_theorem_object_derivative_fd(
            energy_gev,
            x,
            shift,
            eps_fd=eps_fd,
        )
        return dA_app, dC_app, dR_app_fd, dSigma_app_fd, dPi_conv_fd, dT_conv_B

    def _disappearance_structural_envelope(
        self,
        R_E: Array,
        Pi_ret: Array,
    ) -> tuple[float, Array, Array, Array, Array]:
        C_edge = _hermitize(R_E.conj().T @ R_E)
        T_ret_raw = _hermitize(R_E @ Pi_ret @ R_E)
        C_ret = _hermitize(T_ret_raw.conj().T @ T_ret_raw)
        selector_psd = _selector_psd_footprint(Pi_ret)
        sqrt_edge = _matrix_sqrt_psd(C_edge)
        C_sup = _hermitize(sqrt_edge @ selector_psd @ sqrt_edge)
        tr_ret = max(float(np.trace(C_ret).real), 0.0)
        tr_sup = max(float(np.trace(C_sup).real), 0.0)
        rho_ret = _trace_normalize_psd(C_ret if tr_ret > 1.0e-18 else C_edge)
        rho_sup = _trace_normalize_psd(C_sup if tr_sup > 1.0e-18 else C_edge)
        C_env = _psd_geometric_mean(rho_ret, rho_sup)
        beta = _psd_fidelity(rho_ret, rho_sup)
        lam_max = max(float(np.max(np.linalg.eigvalsh(C_env).real)), 1.0e-12)
        A_car = _matrix_sqrt_psd(C_env / lam_max)
        return beta, A_car, C_env, C_sup, C_ret

    def _disappearance_structural_connection_weight(self, energy_gev: float, x: Any) -> float:
        modes, kernel = self._quadratic_kernel(energy_gev, x)
        _D_E, _D_Q, _Sigma_E, R_E = self._dynamic_blocks(kernel)
        Pi_ret = self._return_selector(modes, kernel, energy_gev)
        beta, _A_car, _C_env, _C_sup, _C_ret = self._disappearance_structural_envelope(R_E, Pi_ret)
        return float(max(0.0, min(1.0, beta)))

    def _disappearance_intrinsic_basis(
        self,
        C_dis: Array,
        T_ret_B: Array,
        C_shadow: Array,
    ) -> tuple[Array, Array]:
        vals, vecs = self._ordered_basis(C_dis)
        basis = _c128(vecs[:, : self.weak_dim].copy())
        sel_vals = np.asarray(vals[: self.weak_dim], dtype=float).copy()
        H2 = _hermitize(T_ret_B.conj().T @ T_ret_B)
        H3 = _hermitize(C_shadow)
        scale = max(float(sel_vals[0]) if len(sel_vals) > 0 else 0.0, 1.0)
        tol = max(1.0e-9, 1.0e-6 * scale)
        start = 0
        while start < self.weak_dim:
            end = start + 1
            while end < self.weak_dim and abs(float(sel_vals[end - 1] - sel_vals[end])) <= tol:
                end += 1
            sub = _c128(basis[:, start:end])
            if end - start > 1:
                H2_sub = _hermitize(sub.conj().T @ H2 @ sub)
                evals2, rot2 = np.linalg.eigh(H2_sub)
                order2 = np.argsort(evals2.real)[::-1]
                sub = _c128(sub @ rot2[:, order2])
                evals2 = np.asarray(evals2[order2].real, dtype=float)
                scale2 = max(float(np.max(np.abs(evals2))) if evals2.size else 0.0, 1.0)
                tol2 = max(1.0e-9, 1.0e-6 * scale2)
                inner_start = 0
                while inner_start < (end - start):
                    inner_end = inner_start + 1
                    while inner_end < (end - start) and abs(float(evals2[inner_end - 1] - evals2[inner_end])) <= tol2:
                        inner_end += 1
                    if inner_end - inner_start > 1:
                        sub2 = _c128(sub[:, inner_start:inner_end])
                        H3_sub = _hermitize(sub2.conj().T @ H3 @ sub2)
                        evals3, rot3 = np.linalg.eigh(H3_sub)
                        order3 = np.argsort(evals3.real)[::-1]
                        sub[:, inner_start:inner_end] = _c128(sub2 @ rot3[:, order3])
                    inner_start = inner_end
            basis[:, start:end] = sub
            start = end
        for i in range(basis.shape[1]):
            idx = int(np.argmax(np.abs(basis[:, i])))
            phase = np.angle(basis[idx, i])
            basis[:, i] *= np.exp(-1j * phase)
            if np.real(basis[idx, i]) < 0.0:
                basis[:, i] *= -1.0
        return sel_vals, _c128(basis)

    def _disappearance_theorem_object(
        self,
        R_E: Array,
        Sigma_E: Array,
        Pi_ret: Array,
        Pi_shadow: Array,
    ) -> tuple[float, Array, Array, Array, Array, Array, Array, Array, Array, Array, Array, Array]:
        beta, A_dis, C_env, C_sup, C_ret = self._disappearance_structural_envelope(R_E, Pi_ret)
        T_ret_raw = _hermitize(R_E @ Pi_ret @ R_E)
        T_ret_B_raw = _hermitize(R_E @ Pi_ret @ Sigma_E @ R_E)
        T_shadow_raw = _hermitize(R_E @ Pi_shadow @ R_E)
        T_ret = _hermitize(A_dis @ T_ret_raw @ A_dis)
        T_ret_B = _hermitize(A_dis @ T_ret_B_raw @ A_dis)
        T_shadow = _hermitize(A_dis @ T_shadow_raw @ A_dis)
        C_dis = _hermitize(T_ret.conj().T @ T_ret)
        C_shadow = _hermitize(T_shadow.conj().T @ T_shadow)
        _, basis_seed = self._disappearance_intrinsic_basis(C_dis, T_ret_B, C_shadow)
        return beta, A_dis, C_env, C_sup, C_ret, T_ret_raw, T_ret_B_raw, T_ret, T_ret_B, C_dis, C_shadow, basis_seed

    def _disappearance_theorem_object_derivative_fd(
        self,
        energy_gev: float,
        x: Any,
        shift: str,
        *,
        eps_fd: float | None = None,
    ) -> tuple[Array, Array, Array, Array, Array, Array, Array, Array]:
        eps = float(self._state_scale() if eps_fd is None else eps_fd)
        eps = max(abs(eps), 1.0e-5)
        modes_p, kernel_p = self._quadratic_kernel(energy_gev, x, shift=shift, eps=+eps)
        _D_E_p, _D_Q_p, Sigma_E_p, R_E_p = self._dynamic_blocks(kernel_p)
        Pi_ret_p = self._return_selector(modes_p, kernel_p, energy_gev)
        Pi_shadow_p = self._conversion_selector(modes_p, kernel_p, energy_gev)
        _beta_p, A_dis_p, _C_env_p, _C_sup_p, _C_ret_p, _T_raw_p, _T_B_raw_p, T_ret_p, T_ret_B_p, C_dis_p, C_shadow_p, _basis_p = self._disappearance_theorem_object(R_E_p, Sigma_E_p, Pi_ret_p, Pi_shadow_p)

        modes_m, kernel_m = self._quadratic_kernel(energy_gev, x, shift=shift, eps=-eps)
        _D_E_m, _D_Q_m, Sigma_E_m, R_E_m = self._dynamic_blocks(kernel_m)
        Pi_ret_m = self._return_selector(modes_m, kernel_m, energy_gev)
        Pi_shadow_m = self._conversion_selector(modes_m, kernel_m, energy_gev)
        _beta_m, A_dis_m, _C_env_m, _C_sup_m, _C_ret_m, _T_raw_m, _T_B_raw_m, T_ret_m, T_ret_B_m, C_dis_m, C_shadow_m, _basis_m = self._disappearance_theorem_object(R_E_m, Sigma_E_m, Pi_ret_m, Pi_shadow_m)

        scale = 1.0 / max(2.0 * eps, 1.0e-12)
        dA_dis = _c128((A_dis_p - A_dis_m) * scale)
        dC_dis = _c128((C_dis_p - C_dis_m) * scale)
        dT_ret = _c128((T_ret_p - T_ret_m) * scale)
        dT_ret_B = _c128((T_ret_B_p - T_ret_B_m) * scale)
        dR_dis_fd = _c128((A_dis_p @ R_E_p @ A_dis_p - A_dis_m @ R_E_m @ A_dis_m) * scale)
        dSigma_dis_fd = _c128((A_dis_p @ Sigma_E_p @ A_dis_p - A_dis_m @ Sigma_E_m @ A_dis_m) * scale)
        dPi_ret_fd = _c128((Pi_ret_p - Pi_ret_m) * scale)
        dC_shadow = _c128((C_shadow_p - C_shadow_m) * scale)
        return dA_dis, dC_dis, dT_ret, dT_ret_B, dR_dis_fd, dSigma_dis_fd, dPi_ret_fd, dC_shadow

    def _disappearance_intrinsic_bundle_connection(
        self,
        C: Array,
        T_ret_B: Array,
        C_shadow: Array,
        basis: Array,
        dC: Array,
        dT_ret_B: Array,
        dC_shadow: Array,
    ) -> Array:
        vals = np.asarray(np.linalg.eigvalsh(_hermitize(C)).real, dtype=float)
        vals = np.sort(vals)[::-1][: self.weak_dim]
        basis_arr = _c128(basis)
        dC_h = _hermitize(dC)
        H2 = _hermitize(T_ret_B.conj().T @ T_ret_B)
        dH2 = _hermitize(dT_ret_B.conj().T @ T_ret_B + T_ret_B.conj().T @ dT_ret_B)
        H3 = _hermitize(C_shadow)
        dH3 = _hermitize(dC_shadow)
        scale = max(float(vals[0]) if len(vals) > 0 else 0.0, 1.0)
        tol = max(1.0e-9, 1.0e-6 * scale)
        clusters: list[tuple[int, int]] = []
        start = 0
        while start < self.weak_dim:
            end = start + 1
            while end < self.weak_dim and abs(float(vals[end - 1] - vals[end])) <= tol:
                end += 1
            clusters.append((start, end))
            start = end
        H2_basis = _hermitize(basis_arr.conj().T @ H2 @ basis_arr)
        dH2_basis = _hermitize(basis_arr.conj().T @ dH2 @ basis_arr)
        H3_basis = _hermitize(basis_arr.conj().T @ H3 @ basis_arr)
        dH3_basis = _hermitize(basis_arr.conj().T @ dH3 @ basis_arr)
        K = np.zeros((self.weak_dim, self.weak_dim), dtype=np.complex128)
        cluster_of = {}
        h2_cluster_of = {}
        for c_idx, (a, b) in enumerate(clusters):
            h2_diag = np.asarray(np.diag(H2_basis[a:b, a:b]).real, dtype=float)
            scale2 = max(float(np.max(np.abs(h2_diag))) if h2_diag.size else 0.0, 1.0)
            tol2 = max(1.0e-9, 1.0e-6 * scale2)
            sub_start = a
            while sub_start < b:
                sub_end = sub_start + 1
                while sub_end < b and abs(float(H2_basis[sub_end - 1, sub_end - 1].real - H2_basis[sub_end, sub_end].real)) <= tol2:
                    sub_end += 1
                for i in range(sub_start, sub_end):
                    h2_cluster_of[i] = (c_idx, sub_start, sub_end)
                sub_start = sub_end
            for i in range(a, b):
                cluster_of[i] = c_idx
        for i in range(self.weak_dim):
            vi = basis_arr[:, i]
            for j in range(self.weak_dim):
                if i == j:
                    continue
                if cluster_of[i] != cluster_of[j]:
                    gap = float(vals[j] - vals[i])
                    if abs(gap) <= 1.0e-12:
                        continue
                    num = complex(np.vdot(vi, dC_h @ basis_arr[:, j]))
                    K[i, j] = num / gap
                elif h2_cluster_of[i] != h2_cluster_of[j]:
                    hgap = float(H2_basis[j, j].real - H2_basis[i, i].real)
                    if abs(hgap) <= 1.0e-12:
                        continue
                    K[i, j] = complex(dH2_basis[i, j]) / hgap
                else:
                    h3gap = float(H3_basis[j, j].real - H3_basis[i, i].real)
                    if abs(h3gap) <= 1.0e-12:
                        continue
                    K[i, j] = complex(dH3_basis[i, j]) / h3gap
        K = 0.5 * (K - K.conj().T)
        A = 1j * K
        return _hermitize(A - np.trace(A) / 3.0 * np.eye(self.weak_dim, dtype=np.complex128))

    def _disappearance_connection_from_theorem_object(
        self,
        energy_gev: float,
        x: Any,
        dx_dL: Array,
    ) -> Array:
        modes0, kernel0 = self._quadratic_kernel(float(energy_gev), x)
        _D_E0, _D_Q0, Sigma_E0, R_E0 = self._dynamic_blocks(kernel0)
        Pi_ret0 = self._return_selector(modes0, kernel0, float(energy_gev))
        Pi_shadow0 = self._conversion_selector(modes0, kernel0, float(energy_gev))
        _beta0, _A_dis0, _C_env0, _C_sup0, _C_ret0, T_ret_raw0, T_ret_B_raw0, _T_ret0, _T_ret_B0, _C_dis0, _C_shadow0, _basis0 = self._disappearance_theorem_object(R_E0, Sigma_E0, Pi_ret0, Pi_shadow0)
        C_raw0 = _hermitize(T_ret_raw0.conj().T @ T_ret_raw0)
        T_shadow_raw0 = _hermitize(R_E0 @ Pi_shadow0 @ R_E0)
        C_shadow_raw0 = _hermitize(T_shadow_raw0.conj().T @ T_shadow_raw0)
        _vals0, basis0 = self._disappearance_intrinsic_basis(C_raw0, T_ret_B_raw0, C_shadow_raw0)

        class _Shift:
            pass

        eps = 1.0e-3
        xp = _Shift()
        xm = _Shift()
        xp.q = float(getattr(x, 'q', 0.0) + eps * float(dx_dL[0]))
        xp.p = float(getattr(x, 'p', 0.0) + eps * float(dx_dL[1]))
        xp.phi_lock = float(getattr(x, 'phi_lock', 0.0) + eps * float(dx_dL[2]))
        xp.chi_eb = float(getattr(x, 'chi_eb', 0.0) + eps * float(dx_dL[3]))
        xp.xi_ord = float(getattr(x, 'xi_ord', 1.0) + eps * float(dx_dL[4]))
        xm.q = float(getattr(x, 'q', 0.0) - eps * float(dx_dL[0]))
        xm.p = float(getattr(x, 'p', 0.0) - eps * float(dx_dL[1]))
        xm.phi_lock = float(getattr(x, 'phi_lock', 0.0) - eps * float(dx_dL[2]))
        xm.chi_eb = float(getattr(x, 'chi_eb', 0.0) - eps * float(dx_dL[3]))
        xm.xi_ord = float(getattr(x, 'xi_ord', 1.0) - eps * float(dx_dL[4]))

        modes_p, kernel_p = self._quadratic_kernel(float(energy_gev), xp)
        _D_E_p, _D_Q_p, Sigma_E_p, R_E_p = self._dynamic_blocks(kernel_p)
        Pi_ret_p = self._return_selector(modes_p, kernel_p, float(energy_gev))
        Pi_shadow_p = self._conversion_selector(modes_p, kernel_p, float(energy_gev))
        _beta_p, _A_dis_p, _C_env_p, _C_sup_p, _C_ret_p, T_ret_raw_p, T_ret_B_raw_p, _T_ret_p, _T_ret_B_p, _C_dis_p, _C_shadow_p, _basis_p = self._disappearance_theorem_object(R_E_p, Sigma_E_p, Pi_ret_p, Pi_shadow_p)
        C_raw_p = _hermitize(T_ret_raw_p.conj().T @ T_ret_raw_p)
        T_shadow_raw_p = _hermitize(R_E_p @ Pi_shadow_p @ R_E_p)
        C_shadow_raw_p = _hermitize(T_shadow_raw_p.conj().T @ T_shadow_raw_p)

        modes_m, kernel_m = self._quadratic_kernel(float(energy_gev), xm)
        _D_E_m, _D_Q_m, Sigma_E_m, R_E_m = self._dynamic_blocks(kernel_m)
        Pi_ret_m = self._return_selector(modes_m, kernel_m, float(energy_gev))
        Pi_shadow_m = self._conversion_selector(modes_m, kernel_m, float(energy_gev))
        _beta_m, _A_dis_m, _C_env_m, _C_sup_m, _C_ret_m, T_ret_raw_m, T_ret_B_raw_m, _T_ret_m, _T_ret_B_m, _C_dis_m, _C_shadow_m, _basis_m = self._disappearance_theorem_object(R_E_m, Sigma_E_m, Pi_ret_m, Pi_shadow_m)
        C_raw_m = _hermitize(T_ret_raw_m.conj().T @ T_ret_raw_m)
        T_shadow_raw_m = _hermitize(R_E_m @ Pi_shadow_m @ R_E_m)
        C_shadow_raw_m = _hermitize(T_shadow_raw_m.conj().T @ T_shadow_raw_m)

        scale = 1.0 / max(2.0 * eps, 1.0e-12)
        dC_raw = _c128((C_raw_p - C_raw_m) * scale)
        dT_ret_B_raw = _c128((T_ret_B_raw_p - T_ret_B_raw_m) * scale)
        dC_shadow_raw = _c128((C_shadow_raw_p - C_shadow_raw_m) * scale)
        conn_bundle = self._disappearance_intrinsic_bundle_connection(C_raw0, T_ret_B_raw0, C_shadow_raw0, basis0, dC_raw, dT_ret_B_raw, dC_shadow_raw)
        return _c128(conn_bundle)

    def _appearance_anchor_reference(
        self,
        x: Any,
    ) -> tuple[float, list[RouteMode], MicroscopicQuadraticKernel, Array, Array, Array, Array, Array]:
        e_ref = self._reference_energy()
        modes_ref, kernel_ref = self._quadratic_kernel(float(e_ref), x)
        D_ref, _Dq_ref, Sigma_ref, R_ref = self._dynamic_blocks(kernel_ref)
        C_ref = _hermitize(R_ref.conj().T @ R_ref)
        basis_ref = self._appearance_basis_seed(modes_ref, C_ref, float(e_ref))
        Pi_ref = self._conversion_selector(modes_ref, kernel_ref, float(e_ref))
        return float(e_ref), list(modes_ref), kernel_ref, D_ref.copy(), Sigma_ref.copy(), R_ref.copy(), Pi_ref.copy(), basis_ref.copy()

    def _appearance_live_local_blocks(
        self,
        energy_gev: float,
        x: Any,
        *,
        shift: str | None = None,
        eps: float = 0.0,
    ) -> tuple[list[RouteMode], MicroscopicQuadraticKernel, Array, Array, Array, Array, Array, Array, Array, Array, Array]:
        modes, kernel = self._quadratic_kernel(energy_gev, x, shift=shift, eps=eps)
        _D_E, _D_Q, Sigma_E, R_E = self._dynamic_blocks(kernel)
        Pi_conv = self._conversion_selector(modes, kernel, energy_gev)
        Pi_shadow = self._return_selector(modes, kernel, energy_gev)
        _beta_app, A_app, _C_env, _C_sup, _C_conv, _T_raw, _T_B_raw, T_conv, T_conv_B, C_app, _C_shadow, basis_seed = self._appearance_theorem_object(modes, R_E, Sigma_E, Pi_conv, Pi_shadow)
        R_app = _c128(A_app @ R_E @ A_app)
        Sigma_app = _c128(A_app @ Sigma_E @ A_app)
        return modes, kernel, Sigma_E, R_E, A_app, R_app, Sigma_app, Pi_conv, basis_seed, T_conv, T_conv_B

    def _appearance_anchor_blocks(
        self,
        energy_gev: float,
        x: Any,
        *,
        shift: str | None = None,
        eps: float = 0.0,
    ) -> tuple[float, Array, Array, Array]:
        modes, kernel = self._quadratic_kernel(energy_gev, x, shift=shift, eps=eps)
        D_local, _D_Q, Sigma_local, _R_local = self._dynamic_blocks(kernel)
        e_ref, _modes_ref, _kernel_ref, D_ref, Sigma_ref, _R_ref, Pi_ref, _basis_ref = self._appearance_anchor_reference(x)
        mean_e, sigma_e = self._support_weighted_energy_stats()
        sigma_e = max(float(sigma_e), 1.0e-6)
        beta = max(self._energy_resonance_scale(energy_gev), math.exp(-0.5 * ((float(energy_gev) - float(e_ref)) / sigma_e) ** 2))
        S_local = _c128(D_local - Sigma_local)
        S_ref = _c128(D_ref - Sigma_ref)
        S_eff = _c128(beta * S_local + (1.0 - beta) * S_ref)
        R_anchor = np.linalg.inv(S_eff)
        Sigma_anchor = _c128(beta * Sigma_local + (1.0 - beta) * Sigma_ref)
        Pi_local = self._conversion_selector(modes, kernel, energy_gev)
        pi_local_norm = float(np.linalg.norm(Pi_local))
        pi_ref_norm = max(float(np.linalg.norm(Pi_ref)), 1.0e-12)
        Pi_ref_scaled = (pi_local_norm / pi_ref_norm) * Pi_ref
        Pi_anchor = _hermitize(beta * Pi_local + (1.0 - beta) * Pi_ref_scaled)
        return float(beta), _c128(R_anchor), _c128(Sigma_anchor), _c128(Pi_anchor)

    def _conversion_selector(self, modes: list[RouteMode], kernel: MicroscopicQuadraticKernel, energy_gev: float) -> Array:
        _ = modes
        u_edge = self._cycle_edge_amplitude(kernel, energy_gev)
        pi_ret = np.zeros((self.edge_dim, self.edge_dim), dtype=np.complex128)
        for proj in self.edge_projectors:
            pi_ret += proj @ u_edge @ proj
        pi_conv = _hermitize(u_edge - pi_ret)
        return _c128(pi_conv)

    def _conversion_selector_derivative(
        self,
        modes: list[RouteMode],
        kernel: MicroscopicQuadraticKernel,
        dkernel: MicroscopicQuadraticKernelDifferential,
        energy_gev: float,
        shift: str,
    ) -> tuple[Array, Array]:
        _ = (modes, shift)
        u_edge = self._cycle_edge_amplitude(kernel, energy_gev)
        du_edge = self._cycle_edge_amplitude_derivative(kernel, dkernel, energy_gev)
        pi_ret = np.zeros((self.edge_dim, self.edge_dim), dtype=np.complex128)
        d_pi_ret = np.zeros((self.edge_dim, self.edge_dim), dtype=np.complex128)
        for proj in self.edge_projectors:
            pi_ret += proj @ u_edge @ proj
            d_pi_ret += proj @ du_edge @ proj
        pi_conv = _hermitize(u_edge - pi_ret)
        d_pi_conv = _hermitize(du_edge - d_pi_ret)
        return _c128(pi_conv), _c128(d_pi_conv)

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
        aux_scale = self._auxiliary_hybrid_scale(energy_gev, x, modes)
        sheet_scale = self._auxiliary_sheet_scale(energy_gev, x, modes)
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
        aux_scale = self._auxiliary_hybrid_scale(energy_gev, x, modes0)
        sheet_scale = self._auxiliary_sheet_scale(energy_gev, x, modes0)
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
        _ = basis_ref
        modes, kernel = self._quadratic_kernel(energy_gev, x, shift=shift, eps=eps)
        _, _, Sigma_E, R_E = self._dynamic_blocks(kernel)
        Pi_ret = self._return_selector(modes, kernel, energy_gev)
        Pi_shadow = self._conversion_selector(modes, kernel, energy_gev)
        _beta, _A_dis, _C_env, _C_sup, _C_ret, _T_raw, _T_B_raw, T_ret, T_ret_B, C_dis, _C_shadow, basis_dis = self._disappearance_theorem_object(R_E, Sigma_E, Pi_ret, Pi_shadow)
        Sigma_ret = _hermitize(basis_dis.conj().T @ T_ret_B @ basis_dis)
        return modes, R_E, Sigma_E, C_dis, basis_dis, Sigma_ret, T_ret, T_ret_B

    def _appearance_transport(
        self,
        energy_gev: float,
        x: Any,
        *,
        shift: str | None = None,
        eps: float = 0.0,
        basis_ref: Array | None = None,
    ) -> tuple[list[RouteMode], Array, Array, Array, Array, Array, Array, Array]:
        _ = basis_ref
        modes, _kernel, _Sigma_E, _R_E, _A_app, R_app, Sigma_app, _Pi_conv, basis_seed, T_conv, T_conv_B = self._appearance_live_local_blocks(
            energy_gev,
            x,
            shift=shift,
            eps=eps,
        )
        C_app = _hermitize(T_conv.conj().T @ T_conv)
        basis_app = _c128(basis_seed)
        Sigma_conv = _hermitize(basis_app.conj().T @ T_conv_B @ basis_app)
        return modes, R_app, Sigma_app, C_app, basis_app, Sigma_conv, T_conv, T_conv_B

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
        modes, R_E, Sigma_E, C_app, basis_app, Sigma_conv, _, _ = self._appearance_transport(energy_gev, x)
        out = (list(modes), R_E.copy(), Sigma_E.copy(), C_app.copy(), basis_app.copy(), Sigma_conv.copy())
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
            Pi_ret = self._return_selector(modes0, kernel0, energy_gev)
            Pi_shadow = self._conversion_selector(modes0, kernel0, energy_gev)
            _beta0, _A_dis0, _C_env0, _C_sup0, _C_ret0, _T_raw0, _T_B_raw0, _T_ret0, _T_ret_B0, _C_dis0, _C_shadow0, basis0 = self._disappearance_theorem_object(R_E, Sigma_E, Pi_ret, Pi_shadow)
            out = (list(modes0), kernel0, Sigma_E.copy(), R_E.copy(), basis0.copy())
        else:
            modes0, kernel0, _Sigma_E, _R_E, _A_app, R_app, Sigma_app, _Pi_conv, basis_seed, T_conv, T_conv_B = self._appearance_live_local_blocks(energy_gev, x)
            _C_app = _hermitize(T_conv.conj().T @ T_conv)
            basis0 = _c128(basis_seed)
            out = (list(modes0), kernel0, Sigma_app.copy(), R_app.copy(), basis0.copy())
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
        modes, _R_E, _, C_app, basis, _, T_conv, T_conv_B = self._appearance_transport(energy_gev, x)

        omega = 1.267 / max(float(energy_gev), 1e-6)
        domega = max(0.05 * abs(omega), 1e-3)
        e_minus = 1.267 / max(omega + domega, 1e-6)
        e_plus = 1.267 / max(max(omega - domega, 1e-6), 1e-6)
        _, _, _, _, _, _, T_conv_m, T_conv_B_m = self._appearance_transport(e_minus, x, basis_ref=basis)
        _, _, _, _, _, _, T_conv_p, T_conv_B_p = self._appearance_transport(e_plus, x, basis_ref=basis)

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

        T_conv_w = _c128(basis.conj().T @ T_conv @ basis)
        W_plus = T_conv_w[0, 1] * T_conv_w[1, 2] * T_conv_w[2, 0]
        W_minus = T_conv_w[0, 2] * T_conv_w[2, 1] * T_conv_w[1, 0]
        omega_plus = _safe_angle(W_plus)
        omega_minus = _safe_angle(W_minus)
        omega_even_scalar = 0.5 * (omega_plus + omega_minus)
        omega_odd_scalar = 0.5 * (omega_plus - omega_minus)

        for n in range(self.weak_dim):
            v = basis[:, n]
            weight_modes[n] = np.abs(v) ** 2
            A_conv = complex(v.conj().T @ T_conv @ v)
            A_conv_m = complex(v.conj().T @ T_conv_m @ v)
            A_conv_p = complex(v.conj().T @ T_conv_p @ v)

            A_conv_B = complex(v.conj().T @ T_conv_B @ v)
            A_conv_B_m = complex(v.conj().T @ T_conv_B_m @ v)
            A_conv_B_p = complex(v.conj().T @ T_conv_B_p @ v)
            A_conv_tot = A_conv + A_conv_B
            A_conv_tot_m = A_conv_m + A_conv_B_m
            A_conv_tot_p = A_conv_p + A_conv_B_p

            T_conv_e = _phase_derivative(_safe_angle(A_conv_m), _safe_angle(A_conv_p), domega)
            T_conv_tot = _phase_derivative(_safe_angle(A_conv_tot_m), _safe_angle(A_conv_tot_p), domega)
            delta_modes[n] = float(T_conv_tot - T_conv_e)
            lambda_modes[n] = float(np.sum(weight_modes[n] * lock_vals))
            phi_gate_modes[n] = _safe_angle(complex(v.conj().T @ gate_op @ v))
            omega_even_modes[n] = float(omega_even_scalar)
            omega_odd_modes[n] = float(np.sum(weight_modes[n] * orient) * omega_odd_scalar)

        sigma2 = np.clip(np.linalg.eigvalsh(C_app).real[::-1][: self.weak_dim], 0.0, None)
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
            A_ret_tot = A_ret + A_ret_B
            A_ret_tot_m = A_ret_m + A_ret_B_m
            A_ret_tot_p = A_ret_p + A_ret_B_p

            T_ret_e = _phase_derivative(_safe_angle(A_ret_m), _safe_angle(A_ret_p), domega)
            T_ret_tot = _phase_derivative(_safe_angle(A_ret_tot_m), _safe_angle(A_ret_tot_p), domega)
            delta_modes[n] = float(T_ret_tot - T_ret_e)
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
        modes, R_E, Sigma_E, C_app, basis_app, Sigma_conv, _, _ = self._appearance_transport(
            energy_gev,
            x,
            shift=shift,
            eps=eps,
            basis_ref=basis_ref,
        )
        return modes, R_E, Sigma_E, C_app, basis_app, Sigma_conv

    def _response_matrix(self, energy_gev: float, x: Any, shift: str) -> Array:
        key = ("response", str(self.geometry.channel), str(self.geometry.channel_type), bool(self.geometry.is_antinu), float(energy_gev), self._x_key(x), str(shift), str(self.transport_mode))
        cached = self._response_matrix_cache.get(key)
        if cached is not None:
            return cached.copy()
        response_base = self._response_base(energy_gev, x)
        if str(self.geometry.channel_type) == "disappearance":
            basis0 = response_base[4]
            _dA_dis_fd, _dC_dis_fd, _dT_ret_fd, dT_ret_B_fd, _dR_dis_fd, _dSigma_dis_fd, _dPi_ret_fd, _dC_shadow = self._disappearance_theorem_object_derivative_fd(
                energy_gev,
                x,
                shift,
            )
            out = _hermitize(basis0.conj().T @ dT_ret_B_fd @ basis0)
        else:
            _modes0, _kernel0, _dkernel = self._kernel_jacobian_analytic(energy_gev, x, shift)
            basis0 = response_base[4]
            _dA_app_fd, _dC_app_fd, _dT_conv_fd, dT_conv_B_fd, _dR_app_fd, _dSigma_app_fd, _dPi_conv_fd, _dC_shadow = self._appearance_theorem_object_derivative_fd(
                energy_gev,
                x,
                shift,
            )
            out = _hermitize(basis0.conj().T @ dT_conv_B_fd @ basis0)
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

    def projected_weak_geometric_object(self, energy_gev: float, L_km: float, x: Any) -> ProjectedWeakGeometricObject:
        key = (
            "projected_geo",
            str(self.geometry.channel),
            str(self.geometry.channel_type),
            bool(self.geometry.is_antinu),
            float(energy_gev),
            float(L_km),
            self._x_key(x),
            str(self.transport_mode),
        )
        cached = self._projected_geo_cache.get(key)
        if cached is not None:
            return ProjectedWeakGeometricObject(
                sigma2=tuple(float(v) for v in cached.sigma2),
                basis=cached.basis.copy(),
                O_delta=cached.O_delta.copy(),
                O_lambda=cached.O_lambda.copy(),
                O_omega_even=cached.O_omega_even.copy(),
                O_omega_odd=cached.O_omega_odd.copy(),
                O_phi=cached.O_phi.copy(),
                J_delta=cached.J_delta.copy(),
                J_lambda=cached.J_lambda.copy(),
                J_omega_even=cached.J_omega_even.copy(),
                J_omega_odd=cached.J_omega_odd.copy(),
                J_phi=cached.J_phi.copy(),
                delta_h_sub_edge=cached.delta_h_sub_edge.copy(),
                delta_h_sub_w=cached.delta_h_sub_w.copy(),
                delta_m2=cached.delta_m2.copy(),
                h_geo=cached.h_geo.copy(),
            )

        sigma2, delta_modes, lambda_modes, omega_even_modes, omega_odd_modes, phi_gate_modes, basis = self._mode_observables(energy_gev, x)
        O_delta = np.diag(delta_modes - float(np.mean(delta_modes))).astype(np.complex128)
        O_lambda = np.diag(lambda_modes - float(np.mean(lambda_modes))).astype(np.complex128)
        O_omega_even = np.diag(omega_even_modes - float(np.mean(omega_even_modes))).astype(np.complex128)
        O_omega_odd = np.diag(omega_odd_modes - float(np.mean(omega_odd_modes))).astype(np.complex128)
        O_phi = np.diag(phi_gate_modes - float(np.mean(phi_gate_modes))).astype(np.complex128)

        J_delta = self._response_matrix(energy_gev, x, "delta")
        J_lambda = self._response_matrix(energy_gev, x, "lambda")
        J_omega_even = self._response_matrix(energy_gev, x, "omega_even")
        J_omega_odd = self._response_matrix(energy_gev, x, "omega_odd")
        J_phi = self._response_matrix(energy_gev, x, "phi_gate")

        O_delta_edge = _hermitize(basis @ O_delta @ basis.conj().T)
        O_lambda_edge = _hermitize(basis @ O_lambda @ basis.conj().T)
        O_omega_even_edge = _hermitize(basis @ O_omega_even @ basis.conj().T)
        O_omega_odd_edge = _hermitize(basis @ O_omega_odd @ basis.conj().T)
        O_phi_edge = _hermitize(basis @ O_phi @ basis.conj().T)
        J_delta_edge = _hermitize(basis @ J_delta @ basis.conj().T)
        J_lambda_edge = _hermitize(basis @ J_lambda @ basis.conj().T)
        J_omega_even_edge = _hermitize(basis @ J_omega_even @ basis.conj().T)
        J_omega_odd_edge = _hermitize(basis @ J_omega_odd @ basis.conj().T)
        J_phi_edge = _hermitize(basis @ J_phi @ basis.conj().T)
        delta_h_sub_edge = _hermitize(
            _hermitize(J_delta_edge @ O_delta_edge)
            + _hermitize(J_lambda_edge @ O_lambda_edge)
            + _hermitize(J_omega_even_edge @ O_omega_even_edge)
            + _hermitize(J_omega_odd_edge @ O_omega_odd_edge)
            + _hermitize(J_phi_edge @ O_phi_edge)
        )
        delta_h_sub_w = _hermitize(basis.conj().T @ delta_h_sub_edge @ basis)
        delta_m2 = _hermitize(delta_h_sub_w - np.trace(delta_h_sub_w) / 3.0 * np.eye(3, dtype=np.complex128))
        h_geo = (1.267 / max(float(energy_gev), 1e-6)) * delta_m2

        obj = ProjectedWeakGeometricObject(
            sigma2=tuple(float(v) for v in sigma2),
            basis=basis.copy(),
            O_delta=O_delta.copy(),
            O_lambda=O_lambda.copy(),
            O_omega_even=O_omega_even.copy(),
            O_omega_odd=O_omega_odd.copy(),
            O_phi=O_phi.copy(),
            J_delta=J_delta.copy(),
            J_lambda=J_lambda.copy(),
            J_omega_even=J_omega_even.copy(),
            J_omega_odd=J_omega_odd.copy(),
            J_phi=J_phi.copy(),
            delta_h_sub_edge=delta_h_sub_edge.copy(),
            delta_h_sub_w=delta_h_sub_w.copy(),
            delta_m2=delta_m2.copy(),
            h_geo=h_geo.copy(),
        )
        self._cache_set(self._projected_geo_cache, key, obj)
        return ProjectedWeakGeometricObject(
            sigma2=tuple(float(v) for v in obj.sigma2),
            basis=obj.basis.copy(),
            O_delta=obj.O_delta.copy(),
            O_lambda=obj.O_lambda.copy(),
            O_omega_even=obj.O_omega_even.copy(),
            O_omega_odd=obj.O_omega_odd.copy(),
            O_phi=obj.O_phi.copy(),
            J_delta=obj.J_delta.copy(),
            J_lambda=obj.J_lambda.copy(),
            J_omega_even=obj.J_omega_even.copy(),
            J_omega_odd=obj.J_omega_odd.copy(),
            J_phi=obj.J_phi.copy(),
            delta_h_sub_edge=obj.delta_h_sub_edge.copy(),
            delta_h_sub_w=obj.delta_h_sub_w.copy(),
            delta_m2=obj.delta_m2.copy(),
            h_geo=obj.h_geo.copy(),
        )

    def h_geo(self, energy_gev: float, L_km: float, x: Any) -> Array:
        return self.projected_weak_geometric_object(energy_gev, L_km, x).h_geo.copy()

    def decoherence_rates(self, L_km: float, x: Any) -> tuple[float, float]:
        gamma3, gamma8, _tau3, _tau8 = self.memory_kernel_parameters(L_km, x)
        return gamma3, gamma8

    def _memory_kernel_moments(
        self,
        L_km: float,
        x: Any,
        energy_gev: float | None = None,
    ) -> tuple[Array, Array, Array, Array, Array, Array, Array]:
        energies, weights = self._memory_reference_nodes(energy_gev)
        C = np.zeros((2, 2), dtype=float)
        tau_num = np.zeros((2, 2), dtype=float)
        g3_components: list[float] = []
        g8_components: list[float] = []
        tau3_components: list[float] = []
        tau8_components: list[float] = []
        for energy_ref, w_e in zip(energies, weights):
            sigma2, delta_modes, lambda_modes, _, _, _, basis = self._mode_observables(float(energy_ref), x)
            J_delta = self._response_matrix(float(energy_ref), x, "delta")
            J_lambda = self._response_matrix(float(energy_ref), x, "lambda")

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
        energy_gev: float | None = None,
    ) -> tuple[tuple[Array, ...], tuple[float, ...]]:
        energies, weights = self._memory_reference_nodes(energy_gev)
        vectors: list[Array] = []
        taus: list[float] = []
        for energy_ref, w_e in zip(energies, weights):
            sigma2, delta_modes, lambda_modes, _, _, _, basis = self._mode_observables(float(energy_ref), x)
            J_delta = self._response_matrix(float(energy_ref), x, "delta")
            J_lambda = self._response_matrix(float(energy_ref), x, "lambda")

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
        energy_gev: float | None = None,
    ) -> tuple[RawMemoryExactOperatorEntry, ...]:
        energies, weights = self._memory_reference_nodes(energy_gev)
        entries: list[RawMemoryExactOperatorEntry] = []
        for energy_ref, w_e in zip(energies, weights):
            sigma2, delta_modes, lambda_modes, _, _, _, basis = self._mode_observables(float(energy_ref), x)
            J_delta = self._response_matrix(float(energy_ref), x, "delta")
            J_lambda = self._response_matrix(float(energy_ref), x, "lambda")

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
        energy_gev: float | None = None,
    ) -> tuple[tuple[Array, ...], tuple[float, ...], tuple[float, ...]]:
        energies, weights = self._memory_reference_nodes(energy_gev)
        ops: list[Array] = []
        gammas: list[float] = []
        taus: list[float] = []
        for energy_ref, w_e in zip(energies, weights):
            sigma2, delta_modes, lambda_modes, _, _, _, basis = self._mode_observables(float(energy_ref), x)
            J_delta = self._response_matrix(float(energy_ref), x, "delta")
            J_lambda = self._response_matrix(float(energy_ref), x, "lambda")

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
        energy_gev: float | None = None,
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
            None if energy_gev is None else float(energy_gev),
            str(self.transport_mode),
            float(self.k_common_scale),
            float(self.aux_v2_scale),
        )
        cached = self._raw_exact_history_cache.get(key)
        if cached is not None:
            cached_max, gamma_inst_cached, weights_cached, ops_cached = cached
            if int(cached_max) >= int(max_lags):
                return _c128(gamma_inst_cached), _c128(weights_cached[:lag_count]), tuple(_c128(op) for op in ops_cached)
        entries = self._raw_memory_operator_exact_family(L_km, x, energy_gev)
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
        energy_gev: float | None = None,
    ) -> int:
        gamma_inst, weights, _ops = self.memory_raw_operator_exact_history(L_km, x, dL, max_lags, energy_gev)
        return _history_tail_lag_budget_from_weights(gamma_inst, weights, dL, min_lags, max_lags, tail_tol)

    def memory_raw_operator_matrix_history(
        self,
        L_km: float,
        x: Any,
        dL: float,
        max_lags: int,
        energy_gev: float | None = None,
    ) -> tuple[Array, Array, tuple[Array, ...]]:
        ops, gammas, taus = self._raw_memory_operator_family(L_km, x, energy_gev)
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
        energy_gev: float | None = None,
    ) -> int:
        gamma_inst, weights, _ops = self.memory_raw_operator_matrix_history(L_km, x, dL, max_lags, energy_gev)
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

    def memory_kernel_parameters(self, L_km: float, x: Any, energy_gev: float | None = None) -> tuple[float, float, float, float]:
        gamma_modes, tau_modes, _c3, _c8 = self.memory_operator_modes(L_km, x, energy_gev)
        gamma3 = float(gamma_modes[0]) if len(gamma_modes) > 0 else 0.0
        gamma8 = float(gamma_modes[1]) if len(gamma_modes) > 1 else 0.0
        tau3 = float(tau_modes[0]) if len(tau_modes) > 0 else 0.0
        tau8 = float(tau_modes[1]) if len(tau_modes) > 1 else 0.0
        return gamma3, gamma8, tau3, tau8

    def memory_operator_modes(
        self,
        L_km: float,
        x: Any,
        energy_gev: float | None = None,
    ) -> tuple[tuple[float, ...], tuple[float, ...], tuple[float, ...], tuple[float, ...]]:
        C, tau_num, _g3_components, _g8_components, _tau3_components, _tau8_components = self._memory_kernel_moments(
            L_km,
            x,
            energy_gev,
        )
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

    def memory_kernel_spectrum(self, L_km: float, x: Any, energy_gev: float | None = None) -> tuple[tuple[float, ...], tuple[float, ...], tuple[float, ...], tuple[float, ...]]:
        C, _tau_num, g3_components_raw, g8_components_raw, tau3_components_raw, tau8_components_raw = self._memory_kernel_moments(L_km, x, energy_gev)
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
        energy_gev: float | None = None,
    ) -> tuple[float, tuple[float, ...], float, tuple[float, ...]]:
        C, _tau_num, g3_components_raw, g8_components_raw, tau3_components_raw, tau8_components_raw = self._memory_kernel_moments(L_km, x, energy_gev)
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
        energy_gev: float | None = None,
    ) -> tuple[tuple[float, ...], tuple[tuple[float, ...], ...], tuple[float, ...], tuple[float, ...]]:
        gamma_modes, tau_modes, c3_modes, c8_modes = self.memory_operator_modes(L_km, x, energy_gev)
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
        energy_gev: float | None = None,
    ) -> tuple[tuple[float, ...], tuple[tuple[float, ...], ...], tuple[float, ...], tuple[float, ...]]:
        vectors, taus = self._memory_kernel_component_family(L_km, x, energy_gev)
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
        energy_gev: float | None = None,
    ) -> tuple[tuple[float, ...], tuple[tuple[float, ...], ...], tuple[Array, ...]]:
        gamma_inst, weights, ops = self.memory_raw_operator_matrix_history(L_km, x, dL, max_lags, energy_gev)
        return _compress_raw_operator_matrix_history_to_component_family(gamma_inst, weights, ops)

    def memory_operator_matrix_history(
        self,
        L_km: float,
        x: Any,
        dL: float,
        max_lags: int,
        energy_gev: float | None = None,
    ) -> tuple[Array, Array]:
        vectors, taus = self._memory_kernel_component_family(L_km, x, energy_gev)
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
        vectors, taus = self._memory_kernel_component_family(L_km, x, energy_gev)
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
        # The exact-history core propagates rho in the fixed physical flavor basis.
        # The theorem-bundle Berry connection is therefore an internal frame
        # connection; it must cancel from the physical Hamiltonian unless the core
        # is rewritten in the moving theorem-bundle representation.
        return np.zeros((self.weak_dim, self.weak_dim), dtype=np.complex128)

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

        delta_ctr = delta_modes - float(np.mean(delta_modes))
        lambda_ctr = lambda_modes - float(np.mean(lambda_modes))
        gamma3 = float(np.mean(delta_ctr**2))
        gamma8 = float(np.mean(lambda_ctr**2))
        e_ref = self._reference_energy()
        _mean_e, sigma_e = self._support_weighted_energy_stats()
        drive_frequency = max(self._phase31(e_ref) / max(self.geometry.baseline_km, 1.0), 1.0e-6)
        drive_phase = float(np.mean(phi_gate_modes) + np.mean(omega_odd_modes))
        drive_width_km = float(max(self.geometry.baseline_km * sigma_e / max(e_ref, 1.0e-6), 1.0))
        xi_target = float(1.0 - float(np.mean(lambda_modes)))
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
            q0=float(np.mean(delta_modes)),
            p0=float(np.mean(omega_even_modes)),
            phi0=float(np.mean(phi_gate_modes)),
            chi0=float(np.mean(omega_odd_modes)),
            xi0=float(1.0 - np.mean(lambda_modes)),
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
    "ProjectedWeakGeometricObject",
    "WeakCleanExactBridge",
    "build_clean_exact_bridge",
]



















