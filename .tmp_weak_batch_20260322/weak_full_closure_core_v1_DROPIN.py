from __future__ import annotations

"""Weak-sector dynamic closure core.

This file is a strict rebuild scaffold, not a claim of completed physics closure.
It implements a model-faithful *candidate* weak-sector core with:

- dynamic substrate state X(L)
- 3-flavor density-matrix propagation
- standard H_vac + H_mat
- dynamic H_geo generated from substrate variables
- optional mechanism-labeled dephasing channels

The module is self-contained and importable.
"""

from dataclasses import dataclass, field
from typing import Callable, Iterable, Mapping
import math

import numpy as np

Array = np.ndarray
C = complex


def _complex128(a: Array) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _float64(a: Array) -> Array:
    return np.asarray(a, dtype=np.float64)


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
        slice_norms = np.asarray([float(np.linalg.norm(_complex128(weights_arr[n]), ord=2)) for n in range(weights_arr.shape[0])], dtype=np.float64)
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


# -------------------------
# SU(3) generators
# -------------------------

LAMBDA_1 = _complex128([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
LAMBDA_2 = _complex128([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]])
LAMBDA_3 = _complex128([[1, 0, 0], [0, -1, 0], [0, 0, 0]])
LAMBDA_4 = _complex128([[0, 0, 1], [0, 0, 0], [1, 0, 0]])
LAMBDA_5 = _complex128([[0, 0, -1j], [0, 0, 0], [1j, 0, 0]])
LAMBDA_6 = _complex128([[0, 0, 0], [0, 0, 1], [0, 1, 0]])
LAMBDA_7 = _complex128([[0, 0, 0], [0, 0, -1j], [0, 1j, 0]])
LAMBDA_8 = _complex128((1.0 / math.sqrt(3.0)) * np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]], dtype=np.complex128))

SU3 = {
    1: LAMBDA_1,
    2: LAMBDA_2,
    3: LAMBDA_3,
    4: LAMBDA_4,
    5: LAMBDA_5,
    6: LAMBDA_6,
    7: LAMBDA_7,
    8: LAMBDA_8,
}


def commutator(a: Array, b: Array) -> Array:
    return a @ b - b @ a


def lindblad_dissipator(rho: Array, L: Array) -> Array:
    Ld = L.conj().T
    return L @ rho @ Ld - 0.5 * (Ld @ L @ rho + rho @ Ld @ L)


def lindblad_cross_dissipator(rho: Array, A: Array, B: Array) -> Array:
    Ad = A.conj().T
    Bd = B.conj().T
    mixed_left = A @ rho @ Bd + B @ rho @ Ad
    mixed_right = 0.5 * ((Bd @ A + Ad @ B) @ rho + rho @ (Bd @ A + Ad @ B))
    return mixed_left - mixed_right


def project_density_matrix(rho: Array) -> Array:
    """Hermitize, clip negative eigenvalues, renormalize trace."""
    rho_h = 0.5 * (rho + rho.conj().T)
    vals, vecs = np.linalg.eigh(rho_h)
    vals = np.clip(vals.real, 0.0, None)
    total = float(vals.sum())
    if total <= 0.0:
        out = np.zeros((3, 3), dtype=np.complex128)
        out[0, 0] = 1.0
        return out
    vals /= total
    out = (vecs * vals) @ vecs.conj().T
    out = 0.5 * (out + out.conj().T)
    out /= np.trace(out)
    return out


# -------------------------
# PMNS and standard pieces
# -------------------------


@dataclass(slots=True)
class OscillationParameters:
    theta12: float
    theta13: float
    theta23: float
    delta_cp: float
    dm21: float
    dm31: float


@dataclass(slots=True)
class MatterProfile:
    density_gcc: float = 2.6
    electron_fraction: float = 0.5
    is_antinu: bool = False

    def a_cc(self, energy_gev: float) -> float:
        # Standard approximate charged-current matter potential in eV^2.
        sign = -1.0 if bool(self.is_antinu) else 1.0
        return sign * 7.56e-5 * self.density_gcc * self.electron_fraction * energy_gev


@dataclass(slots=True)
class WeakObservableProfile:
    delta_mean: float = 0.0
    delta_var: float = 0.0
    lambda_mean: float = 0.0
    lambda_var: float = 0.0
    omega_even: float = 0.0
    omega_odd: float = 0.0
    phi_gate: float = 0.0
    drive_frequency: float = 0.0
    drive_phase: float = 0.0
    drive_width_km: float = 50.0
    drive_center_km: float = -1.0
    xi_target: float = 1.0
    q0: float = 0.0
    p0: float = 0.0
    phi0: float = 0.0
    chi0: float = 0.0
    xi0: float = 1.0


@dataclass(slots=True)
class WeakClosureConfig:
    osc: OscillationParameters
    matter: MatterProfile = field(default_factory=MatterProfile)

    # dynamic substrate parameters
    zeta: float = 0.05
    omega0: float = 0.05
    drive_amplitude: float = 0.002
    omega_lock: float = 0.02
    delta_k_eb: float = 0.01
    c_q: float = 0.2
    c_p: float = 0.05
    c_phi: float = 0.2
    c_chi: float = 0.1
    c_xi: float = 0.05
    ell_ord: float = 50.0

    # H_geo locked coefficients in SU(3) basis
    g2: float = 0.002
    g3: float = 0.001
    g5: float = 0.002
    g7: float = 0.0015
    g8: float = 0.0005

    # optional decoherence coefficients
    gamma3_0: float = 0.0
    gamma8_0: float = 0.0
    gamma3_p2: float = 0.0
    gamma3_xi: float = 0.0
    gamma8_chi2: float = 0.0

    # moving-basis connection coefficients
    a2_conn: float = 0.0
    a5_conn: float = 0.0
    a8_conn: float = 0.0

    # optional exact operational weak bridge
    exact_bridge: Any | None = None

    # numerical
    project_every_step: bool = True
    density_mode: str = "gksl"

    def validate(self) -> None:
        if self.ell_ord <= 0:
            raise ValueError("ell_ord must be > 0")
        if self.omega0 < 0 or self.zeta < 0:
            raise ValueError("omega0 and zeta must be >= 0")
        if self.density_mode not in {
            "gksl",
            "non_markovian_exponential",
            "non_markovian_biexponential",
            "non_markovian_multipole",
            "non_markovian_history_operator",
            "non_markovian_operator_history",
            "non_markovian_matrix_history",
            "non_markovian_raw_operator_matrix_history",
            "non_markovian_raw_operator_exact_history",
            "non_markovian_component_history",
        }:
            raise ValueError(
                "density_mode must be 'gksl', 'non_markovian_exponential', "
                "'non_markovian_biexponential', 'non_markovian_multipole', "
                "'non_markovian_history_operator', or "
                "'non_markovian_operator_history', or "
                "'non_markovian_matrix_history', or "
                "'non_markovian_raw_operator_matrix_history', or "
                "'non_markovian_raw_operator_exact_history', or "
                "'non_markovian_component_history'"
            )


@dataclass(slots=True)
class SubstrateState:
    q: float
    p: float
    phi_lock: float
    chi_eb: float
    xi_ord: float

    def as_vector(self) -> Array:
        return _float64([self.q, self.p, self.phi_lock, self.chi_eb, self.xi_ord])

    @classmethod
    def from_vector(cls, x: Array) -> "SubstrateState":
        x = _float64(x)
        return cls(
            q=float(x[0]),
            p=float(x[1]),
            phi_lock=float(x[2]),
            chi_eb=float(x[3]),
            xi_ord=float(x[4]),
        )


@dataclass(slots=True)
class ClosureStepDiagnostics:
    L: float
    q: float
    p: float
    phi_lock: float
    chi_eb: float
    xi_ord: float
    gamma3: float
    gamma8: float
    tau3: float
    tau8: float
    hermiticity_error: float
    trace_error: float
    min_eigenvalue: float


@dataclass(slots=True)
class WeakClosureResult:
    L_grid: Array
    rho_path: Array  # shape (nL, 3, 3)
    substrate_path: Array  # shape (nL, 5)
    diagnostics: list[ClosureStepDiagnostics]

    def probabilities(self) -> Array:
        """Diagonal flavor probabilities in the flavor basis."""
        out = np.zeros((self.rho_path.shape[0], 3), dtype=np.float64)
        for i, rho in enumerate(self.rho_path):
            out[i] = np.real(np.diag(rho))
        return out


def pmns_matrix(params: OscillationParameters) -> Array:
    s12, c12 = math.sin(params.theta12), math.cos(params.theta12)
    s13, c13 = math.sin(params.theta13), math.cos(params.theta13)
    s23, c23 = math.sin(params.theta23), math.cos(params.theta23)
    d = params.delta_cp
    e_minus = math.cos(d) - 1j * math.sin(d)
    e_plus = math.cos(d) + 1j * math.sin(d)

    U = np.array(
        [
            [c12 * c13, s12 * c13, s13 * e_minus],
            [-s12 * c23 - c12 * s23 * s13 * e_plus, c12 * c23 - s12 * s23 * s13 * e_plus, s23 * c13],
            [s12 * s23 - c12 * c23 * s13 * e_plus, -c12 * s23 - s12 * c23 * s13 * e_plus, c23 * c13],
        ],
        dtype=np.complex128,
    )
    return U


def h_vacuum(params: OscillationParameters) -> Array:
    U = pmns_matrix(params)
    # Mass-squared convention with m1^2 = 0.
    M2 = np.diag([0.0, params.dm21, params.dm31]).astype(np.complex128)
    return U @ M2 @ U.conj().T


def h_matter(profile: MatterProfile, energy_gev: float) -> Array:
    a = profile.a_cc(energy_gev)
    H = np.zeros((3, 3), dtype=np.complex128)
    H[0, 0] = a
    return H


# -------------------------
# Dynamic substrate -> H_geo
# -------------------------


@dataclass(slots=True)
class ClosureEnvironment:
    drive_profile: Callable[[float], float]
    xi_target_profile: Callable[[float], float]


def observable_profile_from_mapping(m: Mapping[str, float | int]) -> WeakObservableProfile:
    def _get(name: str, default: float) -> float:
        return float(m.get(name, default))

    return WeakObservableProfile(
        delta_mean=_get("delta_mean", 0.0),
        delta_var=_get("delta_var", 0.0),
        lambda_mean=_get("lambda_mean", 0.0),
        lambda_var=_get("lambda_var", 0.0),
        omega_even=_get("omega_even", 0.0),
        omega_odd=_get("omega_odd", 0.0),
        phi_gate=_get("phi_gate", 0.0),
        drive_frequency=_get("drive_frequency", 0.0),
        drive_phase=_get("drive_phase", 0.0),
        drive_width_km=max(_get("drive_width_km", 50.0), 1e-6),
        drive_center_km=_get("drive_center_km", -1.0),
        xi_target=_get("xi_target", 1.0),
        q0=_get("q0", 0.0),
        p0=_get("p0", 0.0),
        phi0=_get("phi0", 0.0),
        chi0=_get("chi0", 0.0),
        xi0=_get("xi0", 1.0),
    )


def closure_environment_from_observable_profile(
    profile: WeakObservableProfile,
    *,
    baseline_km: float,
) -> ClosureEnvironment:
    center = float(profile.drive_center_km)
    if center < 0.0:
        center = 0.5 * float(baseline_km)
    width = max(float(profile.drive_width_km), 1e-6)
    omega = float(profile.drive_frequency)
    phase = float(profile.drive_phase)
    lambda_pos = max(float(profile.lambda_mean), 0.0)

    def _envelope(L: float) -> float:
        return math.exp(-0.5 * ((float(L) - center) / width) ** 2)

    def drive_profile(L: float) -> float:
        envelope = _envelope(L)
        carrier = 1.0 if abs(omega) <= 1e-12 else math.sin(omega * float(L) + phase)
        return envelope * carrier

    def xi_target_profile(L: float) -> float:
        envelope = _envelope(L)
        lock_carrier = 1.0 if abs(omega) <= 1e-12 else 0.5 * (1.0 + math.cos(omega * float(L) + phase))
        # Only positive lambda contributes to coherent lock support.
        # Negative lambda is treated downstream as order-loss/dephasing, not as a negative coherent source.
        val = float(profile.xi_target) + lambda_pos * envelope * lock_carrier
        return float(np.clip(val, 0.0, 1.5))

    return ClosureEnvironment(
        drive_profile=drive_profile,
        xi_target_profile=xi_target_profile,
    )


def closure_config_from_observable_profile(
    profile: WeakObservableProfile,
    *,
    osc: OscillationParameters,
    matter: MatterProfile,
    baseline_km: float,
) -> WeakClosureConfig:
    amp_scale = max(
        abs(float(profile.delta_mean)),
        abs(float(profile.lambda_mean)),
        abs(float(profile.omega_even)),
        abs(float(profile.omega_odd)),
        abs(float(profile.phi_gate)),
        1e-9,
    )
    omega0 = max(abs(float(profile.drive_frequency)), 1e-6)
    width = max(float(profile.drive_width_km), 1.0)
    gamma_delta = max(float(profile.delta_var), 0.0)
    gamma_lambda = max(float(profile.lambda_var), 0.0)
    lambda_mean = float(profile.lambda_mean)
    lambda_pos = max(lambda_mean, 0.0)
    lambda_neg = max(-lambda_mean, 0.0)
    # Weak minimal-core interpretation:
    # - phi_gate is the primary dynamic crossing driver
    # - Delta contributes through dephasing/load, not as a direct coherent mean source
    # - Omega provides holonomy-side coherent structure
    return WeakClosureConfig(
        osc=osc,
        matter=matter,
        zeta=gamma_delta + gamma_lambda,
        omega0=omega0,
        drive_amplitude=0.85 * float(profile.phi_gate),
        omega_lock=omega0,
        delta_k_eb=0.35 * float(profile.omega_even),
        c_q=0.0,
        c_p=0.0,
        c_phi=float(profile.omega_even),
        c_chi=float(profile.omega_odd),
        # Positive lambda supports xi-ordering; negative lambda is handled as order-loss/dephasing.
        c_xi=0.25 * lambda_pos,
        ell_ord=width,
        g2=float(profile.omega_odd),
        g3=0.0,
        g5=float(profile.phi_gate),
        g7=0.18 * lambda_pos,
        g8=0.55 * float(profile.omega_even),
        gamma3_0=gamma_delta,
        # Current weak closure evidence says lambda variance behaves like an extension-level
        # dephasing source, not a minimal-core ingredient.
        gamma8_0=0.0,
        gamma3_p2=0.0,
        gamma3_xi=1.20 * lambda_neg,
        gamma8_chi2=0.5 * gamma_delta,
        a2_conn=float(profile.phi_gate) * amp_scale,
        a5_conn=float(profile.omega_odd) * amp_scale,
        a8_conn=0.08 * lambda_pos * amp_scale,
        project_every_step=True,
    )


def initial_substrate_from_observable_profile(profile: WeakObservableProfile) -> SubstrateState:
    return SubstrateState(
        q=float(profile.q0),
        p=float(profile.p0),
        phi_lock=float(profile.phi0),
        chi_eb=float(profile.chi0),
        xi_ord=float(np.clip(profile.xi0, 0.0, 1.5)),
    )


def default_environment() -> ClosureEnvironment:
    return ClosureEnvironment(
        drive_profile=lambda L: math.sin(0.01 * L),
        xi_target_profile=lambda L: 1.0,
    )


def substrate_rhs(L: float, x: Array, cfg: WeakClosureConfig, env: ClosureEnvironment) -> Array:
    q, p, phi_lock, chi_eb, xi_ord = map(float, x)
    D = float(env.drive_profile(L))
    xi_star = float(env.xi_target_profile(L))

    dq = p
    dp = -2.0 * cfg.zeta * cfg.omega0 * p - (cfg.omega0 ** 2) * q + cfg.drive_amplitude * D
    dphi = cfg.omega_lock + cfg.c_q * q + cfg.c_p * p
    dchi = cfg.delta_k_eb + cfg.c_phi * math.sin(phi_lock) + cfg.c_chi * q
    dxi = (xi_star - xi_ord) / cfg.ell_ord + cfg.c_xi * math.tanh(q)
    return _float64([dq, dp, dphi, dchi, dxi])


def rk4_step_substrate(L: float, x: Array, dL: float, cfg: WeakClosureConfig, env: ClosureEnvironment) -> Array:
    k1 = substrate_rhs(L, x, cfg, env)
    k2 = substrate_rhs(L + 0.5 * dL, x + 0.5 * dL * k1, cfg, env)
    k3 = substrate_rhs(L + 0.5 * dL, x + 0.5 * dL * k2, cfg, env)
    k4 = substrate_rhs(L + dL, x + dL * k3, cfg, env)
    return x + (dL / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)


def k_of_E(energy_gev: float) -> float:
    return 1.267 / energy_gev


def h_geo_from_substrate(energy_gev: float, L_km: float, x: SubstrateState, cfg: WeakClosureConfig) -> Array:
    if cfg.exact_bridge is not None:
        return _complex128(cfg.exact_bridge.h_geo(float(energy_gev), float(L_km), x))

    f2 = math.sin(x.chi_eb)
    f3 = x.q
    f5 = math.sin(x.phi_lock)
    f7 = (1.0 - x.xi_ord) * math.sin(x.chi_eb)
    f8 = x.p

    H = (
        cfg.g2 * f2 * LAMBDA_2
        + cfg.g3 * f3 * LAMBDA_3
        + cfg.g5 * f5 * LAMBDA_5
        + cfg.g7 * f7 * LAMBDA_7
        + cfg.g8 * f8 * LAMBDA_8
    )
    return k_of_E(energy_gev) * H


def decoherence_rates_from_substrate(L_km: float, x: SubstrateState, cfg: WeakClosureConfig) -> tuple[float, float]:
    if cfg.exact_bridge is not None:
        g3, g8 = cfg.exact_bridge.decoherence_rates(float(L_km), x)
        return max(0.0, float(g3)), max(0.0, float(g8))

    gamma3 = cfg.gamma3_0 + cfg.gamma3_p2 * (x.p ** 2) + cfg.gamma3_xi * max(0.0, 1.0 - x.xi_ord)
    gamma8 = cfg.gamma8_0 + cfg.gamma8_chi2 * (x.chi_eb ** 2)
    return max(0.0, gamma3), max(0.0, gamma8)


def memory_kernel_parameters_from_substrate(
    L_km: float,
    x: SubstrateState,
    cfg: WeakClosureConfig,
    energy_gev: float,
) -> tuple[float, float, float, float]:
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "memory_kernel_parameters"):
        g3, g8, tau3, tau8 = cfg.exact_bridge.memory_kernel_parameters(float(L_km), x)
        return max(0.0, float(g3)), max(0.0, float(g8)), max(0.0, float(tau3)), max(0.0, float(tau8))
    g3, g8 = decoherence_rates_from_substrate(L_km, x, cfg)
    tau = max(0.5 * float(cfg.ell_ord), 0.0)
    return g3, g8, tau, tau


def memory_kernel_spectrum_from_substrate(
    L_km: float,
    x: SubstrateState,
    cfg: WeakClosureConfig,
    energy_gev: float,
) -> tuple[Array, Array, Array, Array]:
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "memory_kernel_spectrum"):
        g3, tau3, g8, tau8 = cfg.exact_bridge.memory_kernel_spectrum(float(L_km), x)
        g3_arr = np.clip(_float64(np.asarray(g3, dtype=np.float64)), 0.0, None)
        g8_arr = np.clip(_float64(np.asarray(g8, dtype=np.float64)), 0.0, None)
        tau3_arr = np.clip(_float64(np.asarray(tau3, dtype=np.float64)), 0.0, None)
        tau8_arr = np.clip(_float64(np.asarray(tau8, dtype=np.float64)), 0.0, None)
        if g3_arr.size != tau3_arr.size or g8_arr.size != tau8_arr.size:
            raise ValueError("memory_kernel_spectrum must return matching gamma/tau pole counts")
        return g3_arr, tau3_arr, g8_arr, tau8_arr
    g3, g8, tau3, tau8 = memory_kernel_parameters_from_substrate(L_km, x, cfg, energy_gev)
    return _float64([g3]), _float64([tau3]), _float64([g8]), _float64([tau8])


def resolved_memory_time(tau: float, dL: float) -> float:
    tau = max(float(tau), 0.0)
    dL = max(float(dL), 1.0e-12)
    # If the memory time is far below the numerical step, the exponential-memory
    # auxiliary system is stiff and the correct resolved limit is instantaneous
    # GKSL. Keep explicit memory only when the kernel is numerically resolvable.
    if tau < 0.25 * dL:
        return 0.0
    return tau


def resolved_memory_spectrum(gamma: Array, tau: Array, dL: float) -> tuple[Array, Array]:
    gamma = np.clip(_float64(np.asarray(gamma, dtype=np.float64)), 0.0, None)
    tau = np.clip(_float64(np.asarray(tau, dtype=np.float64)), 0.0, None)
    out_tau = np.zeros_like(tau)
    for i in range(tau.size):
        out_tau[i] = resolved_memory_time(float(tau[i]), dL)
    return gamma, out_tau




def _compress_raw_operator_matrix_history_to_component_family(
    gamma_inst: Array,
    weights: Array,
    ops: tuple[Array, ...],
    *,
    tol: float = 1.0e-15,
) -> tuple[Array, Array, tuple[Array, ...]]:
    gamma_mat = 0.5 * (_complex128(gamma_inst) + _complex128(gamma_inst).conj().T)
    weights_arr = _complex128(np.asarray(weights, dtype=np.complex128))
    if weights_arr.ndim != 3:
        raise ValueError("weights must be (n_lag,n_mode,n_mode)")
    total = gamma_mat + np.sum(weights_arr, axis=0)
    total = 0.5 * (total + total.conj().T)
    evals, vecs = np.linalg.eigh(total)
    order = np.argsort(evals.real)[::-1]

    gamma_out: list[float] = []
    weights_out: list[Array] = []
    ops_out: list[Array] = []
    lag_count = int(weights_arr.shape[0])

    for idx in order:
        eig = float(evals[idx].real)
        if eig <= tol:
            continue
        vec = _complex128(vecs[:, idx])
        pivot = int(np.argmax(np.abs(vec)))
        if abs(vec[pivot]) > tol:
            vec = vec * np.exp(-1j * np.angle(vec[pivot]))
        op_mix = np.zeros_like(_complex128(ops[0]))
        for coeff, op in zip(vec, ops):
            op_mix = op_mix + complex(coeff) * _complex128(op)
        op_norm = float(np.linalg.norm(op_mix))
        if op_norm <= tol:
            continue
        op_mix = _complex128(op_mix / op_norm)
        g_inst = max(float(np.real(np.vdot(vec, gamma_mat @ vec))), 0.0)
        lag_vals = np.zeros(lag_count, dtype=np.float64)
        for n in range(lag_count):
            lag_vals[n] = max(float(np.real(np.vdot(vec, weights_arr[n] @ vec))), 0.0)
        if g_inst <= tol and float(np.sum(lag_vals)) <= tol:
            continue
        gamma_out.append(g_inst)
        weights_out.append(lag_vals)
        ops_out.append(op_mix)

    if gamma_out:
        return _float64(np.asarray(gamma_out, dtype=np.float64)), _float64(np.asarray(weights_out, dtype=np.float64)), tuple(ops_out)

    diag_gamma = np.clip(np.real(np.diag(gamma_mat)), 0.0, None)
    diag_weights = np.clip(np.real(np.diagonal(weights_arr, axis1=1, axis2=2)).T, 0.0, None)
    keep = [i for i in range(len(ops)) if float(diag_gamma[i]) > tol or float(np.sum(diag_weights[i])) > tol]
    if not keep:
        return _float64(np.asarray([0.0])), _float64(np.zeros((1, lag_count), dtype=np.float64)), (_complex128(LAMBDA_3),)
    return (
        _float64(np.asarray([diag_gamma[i] for i in keep], dtype=np.float64)),
        _float64(np.asarray([diag_weights[i] for i in keep], dtype=np.float64)),
        tuple(_complex128(ops[i]) for i in keep),
    )

def discrete_history_kernel_from_spectrum(
    gamma: Array,
    tau: Array,
    dL: float,
    *,
    max_lags: int,
) -> tuple[float, Array]:
    gamma = np.clip(_float64(np.asarray(gamma, dtype=np.float64)), 0.0, None)
    tau = np.clip(_float64(np.asarray(tau, dtype=np.float64)), 0.0, None)
    weights = np.zeros(max(max_lags, 0) + 1, dtype=np.float64)
    gamma_inst = 0.0
    for g, t in zip(gamma, tau):
        g = float(g)
        t = float(t)
        if g <= 0.0:
            continue
        if t <= 0.0:
            gamma_inst += g
            continue
        for n in range(weights.size):
            lo = n * dL
            hi = (n + 1) * dL
            weights[n] += g * (math.exp(-lo / t) - math.exp(-hi / t))
    return gamma_inst, weights


def adaptive_history_lag_budget_from_spectrum(
    gamma: Array,
    tau: Array,
    dL: float,
    *,
    min_lags: int = 32,
    max_lags: int = 256,
    tail_tol: float = 1.0e-10,
) -> int:
    gamma = np.clip(_float64(np.asarray(gamma, dtype=np.float64)), 0.0, None)
    tau = np.clip(_float64(np.asarray(tau, dtype=np.float64)), 0.0, None)
    if gamma.size == 0 or tau.size == 0:
        return max(int(min_lags), 0)
    dL = max(float(dL), 1.0e-12)
    min_lags = max(int(min_lags), 0)
    max_lags = max(int(max_lags), min_lags)
    total_gamma = float(np.sum(gamma))
    if total_gamma <= 0.0:
        return min_lags
    req = min_lags
    for g, t in zip(gamma, tau):
        g = float(g)
        t = float(t)
        if g <= 0.0 or t <= 0.0:
            continue
        local_tol = max(float(tail_tol) * total_gamma / max(g, 1.0e-18), 1.0e-18)
        n_req = int(max(0.0, math.ceil((t / dL) * math.log(1.0 / local_tol)) - 1.0))
        req = max(req, n_req)
    return min(req, max_lags)


def memory_kernel_history_from_substrate(
    L_km: float,
    x: SubstrateState,
    cfg: WeakClosureConfig,
    energy_gev: float,
    dL: float,
    *,
    max_lags: int = 32,
) -> tuple[float, Array, float, Array]:
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "memory_kernel_history"):
        g3i, w3, g8i, w8 = cfg.exact_bridge.memory_kernel_history(float(L_km), x, float(dL), int(max_lags))
        return (
            max(0.0, float(g3i)),
            np.clip(_float64(np.asarray(w3, dtype=np.float64)), 0.0, None),
            max(0.0, float(g8i)),
            np.clip(_float64(np.asarray(w8, dtype=np.float64)), 0.0, None),
        )
    g3_spec, tau3_spec, g8_spec, tau8_spec = memory_kernel_spectrum_from_substrate(L_km, x, cfg, energy_gev)
    g3_spec, tau3_spec = resolved_memory_spectrum(g3_spec, tau3_spec, dL)
    g8_spec, tau8_spec = resolved_memory_spectrum(g8_spec, tau8_spec, dL)
    g3_inst, w3 = discrete_history_kernel_from_spectrum(g3_spec, tau3_spec, dL, max_lags=max_lags)
    g8_inst, w8 = discrete_history_kernel_from_spectrum(g8_spec, tau8_spec, dL, max_lags=max_lags)
    return g3_inst, w3, g8_inst, w8


def adaptive_history_lag_budget_from_substrate(
    L_km: float,
    x: SubstrateState,
    cfg: WeakClosureConfig,
    energy_gev: float,
    dL: float,
    *,
    min_lags: int = 32,
    max_lags: int = 256,
    tail_tol: float = 1.0e-10,
) -> int:
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "history_lag_budget"):
        return max(int(cfg.exact_bridge.history_lag_budget(float(L_km), x, float(dL), int(min_lags), int(max_lags), float(tail_tol))), int(min_lags))
    g3_spec, tau3_spec, g8_spec, tau8_spec = memory_kernel_spectrum_from_substrate(L_km, x, cfg, energy_gev)
    g3_spec, tau3_spec = resolved_memory_spectrum(g3_spec, tau3_spec, dL)
    g8_spec, tau8_spec = resolved_memory_spectrum(g8_spec, tau8_spec, dL)
    req3 = adaptive_history_lag_budget_from_spectrum(g3_spec, tau3_spec, dL, min_lags=min_lags, max_lags=max_lags, tail_tol=tail_tol)
    req8 = adaptive_history_lag_budget_from_spectrum(g8_spec, tau8_spec, dL, min_lags=min_lags, max_lags=max_lags, tail_tol=tail_tol)
    return max(req3, req8)


def memory_operator_modes_from_substrate(
    L_km: float,
    x: SubstrateState,
    cfg: WeakClosureConfig,
    energy_gev: float,
) -> tuple[Array, Array, tuple[Array, ...]]:
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "memory_operator_modes"):
        gamma, tau, c3, c8 = cfg.exact_bridge.memory_operator_modes(float(L_km), x)
        gamma_arr = np.clip(_float64(np.asarray(gamma, dtype=np.float64)), 0.0, None)
        tau_arr = np.clip(_float64(np.asarray(tau, dtype=np.float64)), 0.0, None)
        c3_arr = _float64(np.asarray(c3, dtype=np.float64))
        c8_arr = _float64(np.asarray(c8, dtype=np.float64))
        if not (gamma_arr.size == tau_arr.size == c3_arr.size == c8_arr.size):
            raise ValueError("memory_operator_modes must return matching mode counts")
        ops = tuple(_complex128(c3_arr[i] * LAMBDA_3 + c8_arr[i] * LAMBDA_8) for i in range(gamma_arr.size))
        return gamma_arr, tau_arr, ops
    gamma3, gamma8, tau3, tau8 = memory_kernel_parameters_from_substrate(L_km, x, cfg, energy_gev)
    return (
        _float64([gamma3, gamma8]),
        _float64([tau3, tau8]),
        (_complex128(LAMBDA_3), _complex128(LAMBDA_8)),
    )


def memory_operator_history_from_substrate(
    L_km: float,
    x: SubstrateState,
    cfg: WeakClosureConfig,
    energy_gev: float,
    dL: float,
    *,
    max_lags: int = 32,
) -> tuple[Array, Array, tuple[Array, ...]]:
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "memory_operator_history"):
        gamma_inst, weights, c3, c8 = cfg.exact_bridge.memory_operator_history(float(L_km), x, float(dL), int(max_lags))
        gamma_arr = np.clip(_float64(np.asarray(gamma_inst, dtype=np.float64)), 0.0, None)
        weights_arr = np.clip(_float64(np.asarray(weights, dtype=np.float64)), 0.0, None)
        c3_arr = _float64(np.asarray(c3, dtype=np.float64))
        c8_arr = _float64(np.asarray(c8, dtype=np.float64))
        if gamma_arr.ndim != 1:
            raise ValueError("memory_operator_history gamma_inst must be 1D")
        if weights_arr.ndim != 2 or weights_arr.shape[0] != gamma_arr.size:
            raise ValueError("memory_operator_history weights must be (n_mode, n_lag)")
        if not (c3_arr.size == gamma_arr.size == c8_arr.size):
            raise ValueError("memory_operator_history operator coefficients must match mode count")
        ops = tuple(_complex128(c3_arr[i] * LAMBDA_3 + c8_arr[i] * LAMBDA_8) for i in range(gamma_arr.size))
        return gamma_arr, weights_arr, ops
    g3i, w3, g8i, w8 = memory_kernel_history_from_substrate(L_km, x, cfg, energy_gev, dL, max_lags=max_lags)
    return (
        _float64([g3i, g8i]),
        np.vstack([_float64(w3), _float64(w8)]),
        (_complex128(LAMBDA_3), _complex128(LAMBDA_8)),
    )


def memory_operator_component_history_from_substrate(
    L_km: float,
    x: SubstrateState,
    cfg: WeakClosureConfig,
    energy_gev: float,
    dL: float,
    *,
    max_lags: int = 32,
) -> tuple[Array, Array, tuple[Array, ...]]:
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "memory_raw_operator_component_history"):
        gamma_inst, weights, ops = cfg.exact_bridge.memory_raw_operator_component_history(
            float(L_km),
            x,
            float(dL),
            int(max_lags),
        )
        gamma_arr = np.clip(_float64(np.asarray(gamma_inst, dtype=np.float64)), 0.0, None)
        weights_arr = np.clip(_float64(np.asarray(weights, dtype=np.float64)), 0.0, None)
        ops_tuple = tuple(_complex128(np.asarray(op, dtype=np.complex128)) for op in ops)
        if gamma_arr.ndim != 1:
            raise ValueError("memory_raw_operator_component_history gamma_inst must be 1D")
        if weights_arr.ndim != 2 or weights_arr.shape[0] != gamma_arr.size:
            raise ValueError("memory_raw_operator_component_history weights must be (n_mode, n_lag)")
        if len(ops_tuple) != gamma_arr.size:
            raise ValueError("memory_raw_operator_component_history operators must match mode count")
        return gamma_arr, weights_arr, ops_tuple
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "memory_operator_component_history"):
        gamma_inst, weights, c3, c8 = cfg.exact_bridge.memory_operator_component_history(float(L_km), x, float(dL), int(max_lags))
        gamma_arr = np.clip(_float64(np.asarray(gamma_inst, dtype=np.float64)), 0.0, None)
        weights_arr = np.clip(_float64(np.asarray(weights, dtype=np.float64)), 0.0, None)
        c3_arr = _float64(np.asarray(c3, dtype=np.float64))
        c8_arr = _float64(np.asarray(c8, dtype=np.float64))
        if gamma_arr.ndim != 1:
            raise ValueError("memory_operator_component_history gamma_inst must be 1D")
        if weights_arr.ndim != 2 or weights_arr.shape[0] != gamma_arr.size:
            raise ValueError("memory_operator_component_history weights must be (n_mode, n_lag)")
        if not (c3_arr.size == gamma_arr.size == c8_arr.size):
            raise ValueError("memory_operator_component_history operator coefficients must match mode count")
        ops = tuple(_complex128(c3_arr[i] * LAMBDA_3 + c8_arr[i] * LAMBDA_8) for i in range(gamma_arr.size))
        return gamma_arr, weights_arr, ops
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "memory_raw_operator_exact_history"):
        gamma_inst, weights, ops = cfg.exact_bridge.memory_raw_operator_exact_history(float(L_km), x, float(dL), int(max_lags))
        gamma_arr, weights_arr, ops_tuple = _compress_raw_operator_matrix_history_to_component_family(
            _complex128(np.asarray(gamma_inst, dtype=np.complex128)),
            _complex128(np.asarray(weights, dtype=np.complex128)),
            tuple(_complex128(np.asarray(op, dtype=np.complex128)) for op in ops),
        )
        return gamma_arr, weights_arr, ops_tuple
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "memory_raw_operator_matrix_history"):
        gamma_inst, weights, ops = cfg.exact_bridge.memory_raw_operator_matrix_history(float(L_km), x, float(dL), int(max_lags))
        gamma_arr, weights_arr, ops_tuple = _compress_raw_operator_matrix_history_to_component_family(
            _complex128(np.asarray(gamma_inst, dtype=np.complex128)),
            _complex128(np.asarray(weights, dtype=np.complex128)),
            tuple(_complex128(np.asarray(op, dtype=np.complex128)) for op in ops),
        )
        return gamma_arr, weights_arr, ops_tuple
    return memory_operator_history_from_substrate(L_km, x, cfg, energy_gev, dL, max_lags=max_lags)


def operator_history_lag_budget_from_substrate(
    L_km: float,
    x: SubstrateState,
    cfg: WeakClosureConfig,
    energy_gev: float,
    dL: float,
    *,
    min_lags: int = 32,
    max_lags: int = 256,
    tail_tol: float = 1.0e-10,
) -> int:
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "operator_history_lag_budget"):
        return max(
            int(cfg.exact_bridge.operator_history_lag_budget(float(L_km), x, float(dL), int(min_lags), int(max_lags), float(tail_tol))),
            int(min_lags),
        )
    return adaptive_history_lag_budget_from_substrate(
        L_km,
        x,
        cfg,
        energy_gev,
        dL,
        min_lags=min_lags,
        max_lags=max_lags,
        tail_tol=tail_tol,
    )


def component_history_lag_budget_from_substrate(
    L_km: float,
    x: SubstrateState,
    cfg: WeakClosureConfig,
    energy_gev: float,
    dL: float,
    *,
    min_lags: int = 32,
    max_lags: int = 256,
    tail_tol: float = 1.0e-10,
) -> int:
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "raw_component_history_lag_budget"):
        return max(
            int(
                cfg.exact_bridge.raw_component_history_lag_budget(
                    float(L_km),
                    x,
                    float(dL),
                    int(min_lags),
                    int(max_lags),
                    float(tail_tol),
                )
            ),
            int(min_lags),
        )
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "component_history_lag_budget"):
        return max(
            int(cfg.exact_bridge.component_history_lag_budget(float(L_km), x, float(dL), int(min_lags), int(max_lags), float(tail_tol))),
            int(min_lags),
        )
    return operator_history_lag_budget_from_substrate(
        L_km,
        x,
        cfg,
        energy_gev,
        dL,
        min_lags=min_lags,
        max_lags=max_lags,
        tail_tol=tail_tol,
    )


def memory_operator_matrix_history_from_substrate(
    L_km: float,
    x: SubstrateState,
    cfg: WeakClosureConfig,
    energy_gev: float,
    dL: float,
    *,
    max_lags: int = 32,
) -> tuple[Array, Array]:
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "memory_operator_matrix_history"):
        gamma_inst, weights = cfg.exact_bridge.memory_operator_matrix_history(float(L_km), x, float(dL), int(max_lags))
        gamma_arr = _float64(np.asarray(gamma_inst, dtype=np.float64))
        weights_arr = _float64(np.asarray(weights, dtype=np.float64))
        if gamma_arr.shape != (2, 2):
            raise ValueError("memory_operator_matrix_history gamma_inst must be (2,2)")
        if weights_arr.ndim != 3 or weights_arr.shape[1:] != (2, 2):
            raise ValueError("memory_operator_matrix_history weights must be (n_lag,2,2)")
        return gamma_arr, weights_arr
    g3i, w3, g8i, w8 = memory_kernel_history_from_substrate(L_km, x, cfg, energy_gev, dL, max_lags=max_lags)
    weights = np.zeros((max(len(w3), len(w8)), 2, 2), dtype=np.float64)
    if len(w3):
        weights[: len(w3), 0, 0] = _float64(w3)
    if len(w8):
        weights[: len(w8), 1, 1] = _float64(w8)
    gamma = np.zeros((2, 2), dtype=np.float64)
    gamma[0, 0] = float(g3i)
    gamma[1, 1] = float(g8i)
    return gamma, weights


def memory_raw_operator_matrix_history_from_substrate(
    L_km: float,
    x: SubstrateState,
    cfg: WeakClosureConfig,
    energy_gev: float,
    dL: float,
    *,
    max_lags: int = 32,
) -> tuple[Array, Array, tuple[Array, ...]]:
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "memory_raw_operator_matrix_history"):
        gamma_inst, weights, ops = cfg.exact_bridge.memory_raw_operator_matrix_history(float(L_km), x, float(dL), int(max_lags))
        gamma_arr = _complex128(np.asarray(gamma_inst, dtype=np.complex128))
        weights_arr = _complex128(np.asarray(weights, dtype=np.complex128))
        ops_tuple = tuple(_complex128(np.asarray(op, dtype=np.complex128)) for op in ops)
        if gamma_arr.ndim != 2 or gamma_arr.shape[0] != gamma_arr.shape[1]:
            raise ValueError("memory_raw_operator_matrix_history gamma_inst must be square")
        if weights_arr.ndim != 3 or weights_arr.shape[1:] != gamma_arr.shape:
            raise ValueError("memory_raw_operator_matrix_history weights must be (n_lag,n_mode,n_mode)")
        if len(ops_tuple) != gamma_arr.shape[0]:
            raise ValueError("memory_raw_operator_matrix_history operators must match mode count")
        return gamma_arr, weights_arr, ops_tuple
    gamma_inst, weights, ops = memory_operator_component_history_from_substrate(
        L_km,
        x,
        cfg,
        energy_gev,
        dL,
        max_lags=max_lags,
    )
    n_mode = int(len(ops))
    gamma_mat = np.zeros((n_mode, n_mode), dtype=np.complex128)
    weights_mat = np.zeros((weights.shape[1] if weights.ndim == 2 else 0, n_mode, n_mode), dtype=np.complex128)
    for i in range(min(n_mode, gamma_inst.size)):
        gamma_mat[i, i] = complex(gamma_inst[i])
    if weights.ndim == 2:
        for i in range(min(n_mode, weights.shape[0])):
            weights_mat[: weights.shape[1], i, i] = _complex128(weights[i])
    return gamma_mat, weights_mat, tuple(_complex128(np.asarray(op, dtype=np.complex128)) for op in ops)


def memory_raw_operator_exact_history_from_substrate(
    L_km: float,
    x: SubstrateState,
    cfg: WeakClosureConfig,
    energy_gev: float,
    dL: float,
    *,
    max_lags: int = 32,
) -> tuple[Array, Array, tuple[Array, ...]]:
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "memory_raw_operator_exact_history"):
        gamma_inst, weights, ops = cfg.exact_bridge.memory_raw_operator_exact_history(float(L_km), x, float(dL), int(max_lags))
        gamma_arr = _complex128(np.asarray(gamma_inst, dtype=np.complex128))
        weights_arr = _complex128(np.asarray(weights, dtype=np.complex128))
        ops_tuple = tuple(_complex128(np.asarray(op, dtype=np.complex128)) for op in ops)
        if gamma_arr.ndim != 2 or gamma_arr.shape[0] != gamma_arr.shape[1]:
            raise ValueError("memory_raw_operator_exact_history gamma_inst must be square")
        if weights_arr.ndim != 3 or weights_arr.shape[1:] != gamma_arr.shape:
            raise ValueError("memory_raw_operator_exact_history weights must be (n_lag,n_mode,n_mode)")
        if len(ops_tuple) != gamma_arr.shape[0]:
            raise ValueError("memory_raw_operator_exact_history operators must match mode count")
        return gamma_arr, weights_arr, ops_tuple
    return memory_raw_operator_matrix_history_from_substrate(L_km, x, cfg, energy_gev, dL, max_lags=max_lags)


def raw_operator_exact_history_lag_budget_from_substrate(
    L_km: float,
    x: SubstrateState,
    cfg: WeakClosureConfig,
    energy_gev: float,
    dL: float,
    *,
    min_lags: int = 32,
    max_lags: int = 256,
    tail_tol: float = 1.0e-10,
) -> int:
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "raw_operator_exact_history_lag_budget"):
        return max(
            int(cfg.exact_bridge.raw_operator_exact_history_lag_budget(float(L_km), x, float(dL), int(min_lags), int(max_lags), float(tail_tol))),
            int(min_lags),
        )
    gamma_inst, weights, _ops = memory_raw_operator_exact_history_from_substrate(
        L_km,
        x,
        cfg,
        energy_gev,
        dL,
        max_lags=max_lags,
    )
    return _history_tail_lag_budget_from_weights(gamma_inst, weights, dL, min_lags, max_lags, tail_tol)


def raw_operator_matrix_history_lag_budget_from_substrate(
    L_km: float,
    x: SubstrateState,
    cfg: WeakClosureConfig,
    energy_gev: float,
    dL: float,
    *,
    min_lags: int = 32,
    max_lags: int = 256,
    tail_tol: float = 1.0e-10,
) -> int:
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "raw_operator_matrix_history_lag_budget"):
        return max(
            int(cfg.exact_bridge.raw_operator_matrix_history_lag_budget(float(L_km), x, float(dL), int(min_lags), int(max_lags), float(tail_tol))),
            int(min_lags),
        )
    gamma_inst, weights, _ops = memory_raw_operator_matrix_history_from_substrate(
        L_km,
        x,
        cfg,
        energy_gev,
        dL,
        max_lags=max_lags,
    )
    _ = gamma_inst
    norms = np.asarray([np.linalg.norm(weights[n], ord=2) for n in range(weights.shape[0])], dtype=float)
    total = float(np.sum(norms))
    if total <= 0.0:
        return int(min_lags)
    tail = total
    req = int(min_lags)
    for n, norm in enumerate(norms):
        tail -= float(norm)
        if n >= int(min_lags) and tail <= float(tail_tol) * total:
            req = n
            break
    return min(max(req, int(min_lags)), int(max_lags))


def matrix_history_lag_budget_from_substrate(
    L_km: float,
    x: SubstrateState,
    cfg: WeakClosureConfig,
    energy_gev: float,
    dL: float,
    *,
    min_lags: int = 32,
    max_lags: int = 256,
    tail_tol: float = 1.0e-10,
) -> int:
    if cfg.exact_bridge is not None and hasattr(cfg.exact_bridge, "matrix_history_lag_budget"):
        return max(
            int(cfg.exact_bridge.matrix_history_lag_budget(float(L_km), x, float(dL), int(min_lags), int(max_lags), float(tail_tol))),
            int(min_lags),
        )
    return adaptive_history_lag_budget_from_substrate(
        L_km,
        x,
        cfg,
        energy_gev,
        dL,
        min_lags=min_lags,
        max_lags=max_lags,
        tail_tol=tail_tol,
    )


def connection_from_substrate(L_km: float, x: SubstrateState, dx_dL: Array, cfg: WeakClosureConfig, energy_gev: float) -> Array:
    """Minimal moving-basis connection term in the flavor-space closure."""
    if cfg.exact_bridge is not None:
        return _complex128(cfg.exact_bridge.connection(float(energy_gev), float(L_km), x, _float64(dx_dL)))

    dq, dp, dphi, dchi, dxi = map(float, dx_dL)
    return (
        cfg.a2_conn * dphi * LAMBDA_2
        + cfg.a5_conn * dchi * LAMBDA_5
        + cfg.a8_conn * (dxi + 0.25 * dq - 0.1 * dp) * LAMBDA_8
    )


def density_rhs(rho: Array, H_total: Array, gamma3: float, gamma8: float) -> Array:
    drho = -1j * commutator(H_total, rho)
    if gamma3 > 0.0:
        drho = drho + gamma3 * lindblad_dissipator(rho, LAMBDA_3)
    if gamma8 > 0.0:
        drho = drho + gamma8 * lindblad_dissipator(rho, LAMBDA_8)
    return drho


def rk4_step_density(rho: Array, H_total: Array, gamma3: float, gamma8: float, dL: float) -> Array:
    k1 = density_rhs(rho, H_total, gamma3, gamma8)
    k2 = density_rhs(rho + 0.5 * dL * k1, H_total, gamma3, gamma8)
    k3 = density_rhs(rho + 0.5 * dL * k2, H_total, gamma3, gamma8)
    k4 = density_rhs(rho + dL * k3, H_total, gamma3, gamma8)
    return rho + (dL / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)


def density_rhs_non_markovian(
    rho: Array,
    mem3: Array,
    mem8: Array,
    H_total: Array,
    gamma3: float,
    gamma8: float,
    tau3: float,
    tau8: float,
) -> tuple[Array, Array, Array]:
    drho = -1j * commutator(H_total, rho)

    D3 = lindblad_dissipator(rho, LAMBDA_3)
    D8 = lindblad_dissipator(rho, LAMBDA_8)

    if tau3 > 0.0:
        dmem3 = (D3 - mem3) / tau3
        drho = drho + gamma3 * mem3
    else:
        dmem3 = np.zeros_like(rho, dtype=np.complex128)
        if gamma3 > 0.0:
            drho = drho + gamma3 * D3

    if tau8 > 0.0:
        dmem8 = (D8 - mem8) / tau8
        drho = drho + gamma8 * mem8
    else:
        dmem8 = np.zeros_like(rho, dtype=np.complex128)
        if gamma8 > 0.0:
            drho = drho + gamma8 * D8

    return drho, dmem3, dmem8


def rk4_step_density_non_markovian(
    rho: Array,
    mem3: Array,
    mem8: Array,
    H_total: Array,
    gamma3: float,
    gamma8: float,
    tau3: float,
    tau8: float,
    dL: float,
) -> tuple[Array, Array, Array]:
    k1_rho, k1_m3, k1_m8 = density_rhs_non_markovian(rho, mem3, mem8, H_total, gamma3, gamma8, tau3, tau8)
    k2_rho, k2_m3, k2_m8 = density_rhs_non_markovian(
        rho + 0.5 * dL * k1_rho,
        mem3 + 0.5 * dL * k1_m3,
        mem8 + 0.5 * dL * k1_m8,
        H_total,
        gamma3,
        gamma8,
        tau3,
        tau8,
    )
    k3_rho, k3_m3, k3_m8 = density_rhs_non_markovian(
        rho + 0.5 * dL * k2_rho,
        mem3 + 0.5 * dL * k2_m3,
        mem8 + 0.5 * dL * k2_m8,
        H_total,
        gamma3,
        gamma8,
        tau3,
        tau8,
    )
    k4_rho, k4_m3, k4_m8 = density_rhs_non_markovian(
        rho + dL * k3_rho,
        mem3 + dL * k3_m3,
        mem8 + dL * k3_m8,
        H_total,
        gamma3,
        gamma8,
        tau3,
        tau8,
    )
    rho_new = rho + (dL / 6.0) * (k1_rho + 2 * k2_rho + 2 * k3_rho + k4_rho)
    mem3_new = mem3 + (dL / 6.0) * (k1_m3 + 2 * k2_m3 + 2 * k3_m3 + k4_m3)
    mem8_new = mem8 + (dL / 6.0) * (k1_m8 + 2 * k2_m8 + 2 * k3_m8 + k4_m8)
    return rho_new, mem3_new, mem8_new


def density_rhs_non_markovian_multiexponential(
    rho: Array,
    mem3: Array,
    mem8: Array,
    H_total: Array,
    gamma3: Array,
    gamma8: Array,
    tau3: Array,
    tau8: Array,
) -> tuple[Array, Array, Array]:
    drho = -1j * commutator(H_total, rho)
    D3 = lindblad_dissipator(rho, LAMBDA_3)
    D8 = lindblad_dissipator(rho, LAMBDA_8)
    dmem3 = np.zeros_like(mem3, dtype=np.complex128)
    dmem8 = np.zeros_like(mem8, dtype=np.complex128)

    for i in range(gamma3.size):
        if tau3[i] > 0.0:
            dmem3[i] = (D3 - mem3[i]) / tau3[i]
            drho = drho + float(gamma3[i]) * mem3[i]
        elif gamma3[i] > 0.0:
            drho = drho + float(gamma3[i]) * D3

    for i in range(gamma8.size):
        if tau8[i] > 0.0:
            dmem8[i] = (D8 - mem8[i]) / tau8[i]
            drho = drho + float(gamma8[i]) * mem8[i]
        elif gamma8[i] > 0.0:
            drho = drho + float(gamma8[i]) * D8

    return drho, dmem3, dmem8


def rk4_step_density_non_markovian_multiexponential(
    rho: Array,
    mem3: Array,
    mem8: Array,
    H_total: Array,
    gamma3: Array,
    gamma8: Array,
    tau3: Array,
    tau8: Array,
    dL: float,
) -> tuple[Array, Array, Array]:
    k1_rho, k1_m3, k1_m8 = density_rhs_non_markovian_multiexponential(rho, mem3, mem8, H_total, gamma3, gamma8, tau3, tau8)
    k2_rho, k2_m3, k2_m8 = density_rhs_non_markovian_multiexponential(
        rho + 0.5 * dL * k1_rho,
        mem3 + 0.5 * dL * k1_m3,
        mem8 + 0.5 * dL * k1_m8,
        H_total,
        gamma3,
        gamma8,
        tau3,
        tau8,
    )
    k3_rho, k3_m3, k3_m8 = density_rhs_non_markovian_multiexponential(
        rho + 0.5 * dL * k2_rho,
        mem3 + 0.5 * dL * k2_m3,
        mem8 + 0.5 * dL * k2_m8,
        H_total,
        gamma3,
        gamma8,
        tau3,
        tau8,
    )
    k4_rho, k4_m3, k4_m8 = density_rhs_non_markovian_multiexponential(
        rho + dL * k3_rho,
        mem3 + dL * k3_m3,
        mem8 + dL * k3_m8,
        H_total,
        gamma3,
        gamma8,
        tau3,
        tau8,
    )
    rho_new = rho + (dL / 6.0) * (k1_rho + 2 * k2_rho + 2 * k3_rho + k4_rho)
    mem3_new = mem3 + (dL / 6.0) * (k1_m3 + 2 * k2_m3 + 2 * k3_m3 + k4_m3)
    mem8_new = mem8 + (dL / 6.0) * (k1_m8 + 2 * k2_m8 + 2 * k3_m8 + k4_m8)
    return rho_new, mem3_new, mem8_new


def density_rhs_non_markovian_history_operator(
    rho: Array,
    H_total: Array,
    current_coeff3: float,
    current_coeff8: float,
    tail_term3: Array,
    tail_term8: Array,
) -> Array:
    drho = -1j * commutator(H_total, rho)
    D3 = lindblad_dissipator(rho, LAMBDA_3)
    D8 = lindblad_dissipator(rho, LAMBDA_8)
    if current_coeff3 > 0.0:
        drho = drho + current_coeff3 * D3
    if current_coeff8 > 0.0:
        drho = drho + current_coeff8 * D8
    return drho + tail_term3 + tail_term8


def rk4_step_density_non_markovian_history_operator(
    rho: Array,
    H_total: Array,
    current_coeff3: float,
    current_coeff8: float,
    tail_term3: Array,
    tail_term8: Array,
    dL: float,
) -> Array:
    k1 = density_rhs_non_markovian_history_operator(rho, H_total, current_coeff3, current_coeff8, tail_term3, tail_term8)
    k2 = density_rhs_non_markovian_history_operator(rho + 0.5 * dL * k1, H_total, current_coeff3, current_coeff8, tail_term3, tail_term8)
    k3 = density_rhs_non_markovian_history_operator(rho + 0.5 * dL * k2, H_total, current_coeff3, current_coeff8, tail_term3, tail_term8)
    k4 = density_rhs_non_markovian_history_operator(rho + dL * k3, H_total, current_coeff3, current_coeff8, tail_term3, tail_term8)
    return rho + (dL / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)


def density_rhs_non_markovian_operator_history(
    rho: Array,
    H_total: Array,
    current_coeff: Array,
    tail_terms: tuple[Array, ...],
    ops: tuple[Array, ...],
) -> Array:
    drho = -1j * commutator(H_total, rho)
    coeff = _float64(np.asarray(current_coeff, dtype=np.float64))
    for i, op in enumerate(ops):
        if i < coeff.size and coeff[i] > 0.0:
            drho = drho + float(coeff[i]) * lindblad_dissipator(rho, op)
    for tail in tail_terms:
        drho = drho + _complex128(tail)
    return drho


def rk4_step_density_non_markovian_operator_history(
    rho: Array,
    H_total: Array,
    current_coeff: Array,
    tail_terms: tuple[Array, ...],
    ops: tuple[Array, ...],
    dL: float,
) -> Array:
    k1 = density_rhs_non_markovian_operator_history(rho, H_total, current_coeff, tail_terms, ops)
    k2 = density_rhs_non_markovian_operator_history(rho + 0.5 * dL * k1, H_total, current_coeff, tail_terms, ops)
    k3 = density_rhs_non_markovian_operator_history(rho + 0.5 * dL * k2, H_total, current_coeff, tail_terms, ops)
    k4 = density_rhs_non_markovian_operator_history(rho + dL * k3, H_total, current_coeff, tail_terms, ops)
    return rho + (dL / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)


def density_rhs_non_markovian_matrix_history(
    rho: Array,
    H_total: Array,
    current_coeff: Array,
    tail_term3: Array,
    tail_term8: Array,
    tail_term38: Array,
) -> Array:
    drho = -1j * commutator(H_total, rho)
    coeff = _float64(np.asarray(current_coeff, dtype=np.float64))
    if coeff.shape != (2, 2):
        raise ValueError("current_coeff must be (2,2) for non_markovian_matrix_history")
    D3 = lindblad_dissipator(rho, LAMBDA_3)
    D8 = lindblad_dissipator(rho, LAMBDA_8)
    D38 = lindblad_cross_dissipator(rho, LAMBDA_3, LAMBDA_8)
    drho = drho + float(coeff[0, 0]) * D3
    drho = drho + float(coeff[1, 1]) * D8
    drho = drho + float(0.5 * (coeff[0, 1] + coeff[1, 0])) * D38
    return drho + tail_term3 + tail_term8 + tail_term38


def rk4_step_density_non_markovian_matrix_history(
    rho: Array,
    H_total: Array,
    current_coeff: Array,
    tail_term3: Array,
    tail_term8: Array,
    tail_term38: Array,
    dL: float,
) -> Array:
    k1 = density_rhs_non_markovian_matrix_history(rho, H_total, current_coeff, tail_term3, tail_term8, tail_term38)
    k2 = density_rhs_non_markovian_matrix_history(rho + 0.5 * dL * k1, H_total, current_coeff, tail_term3, tail_term8, tail_term38)
    k3 = density_rhs_non_markovian_matrix_history(rho + 0.5 * dL * k2, H_total, current_coeff, tail_term3, tail_term8, tail_term38)
    k4 = density_rhs_non_markovian_matrix_history(rho + dL * k3, H_total, current_coeff, tail_term3, tail_term8, tail_term38)
    return rho + (dL / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)


def density_rhs_non_markovian_raw_operator_matrix_history(
    rho: Array,
    H_total: Array,
    current_coeff: Array,
    tail_term: Array,
    ops: tuple[Array, ...],
) -> Array:
    drho = -1j * commutator(H_total, rho)
    coeff = _complex128(np.asarray(current_coeff, dtype=np.complex128))
    if coeff.ndim != 2 or coeff.shape[0] != coeff.shape[1]:
        raise ValueError("current_coeff must be square for non_markovian_raw_operator_matrix_history")
    if coeff.shape[0] != len(ops):
        raise ValueError("current_coeff dimension must match operator count")
    coeff = 0.5 * (coeff + coeff.conj().T)
    for i, op_i in enumerate(ops):
        for j, op_j in enumerate(ops):
            cij = coeff[i, j]
            if abs(cij) > 0.0:
                drho = drho + cij * lindblad_cross_dissipator(rho, op_i, op_j)
    return drho + _complex128(tail_term)


def rk4_step_density_non_markovian_raw_operator_matrix_history(
    rho: Array,
    H_total: Array,
    current_coeff: Array,
    tail_term: Array,
    ops: tuple[Array, ...],
    dL: float,
) -> Array:
    k1 = density_rhs_non_markovian_raw_operator_matrix_history(rho, H_total, current_coeff, tail_term, ops)
    k2 = density_rhs_non_markovian_raw_operator_matrix_history(rho + 0.5 * dL * k1, H_total, current_coeff, tail_term, ops)
    k3 = density_rhs_non_markovian_raw_operator_matrix_history(rho + 0.5 * dL * k2, H_total, current_coeff, tail_term, ops)
    k4 = density_rhs_non_markovian_raw_operator_matrix_history(rho + dL * k3, H_total, current_coeff, tail_term, ops)
    return rho + (dL / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)


# -------------------------
# Public runner-like API
# -------------------------


def pure_flavor_density(flavor_index: int) -> Array:
    if flavor_index not in (0, 1, 2):
        raise ValueError("flavor_index must be 0, 1, or 2")
    rho = np.zeros((3, 3), dtype=np.complex128)
    rho[flavor_index, flavor_index] = 1.0
    return rho


def propagate_weak_closure(
    *,
    energy_gev: float,
    L_grid: Iterable[float],
    cfg: WeakClosureConfig,
    x0: SubstrateState,
    rho0: Array,
    env: ClosureEnvironment | None = None,
) -> WeakClosureResult:
    cfg.validate()
    env = env or default_environment()

    L_grid_arr = _float64(np.array(list(L_grid), dtype=np.float64))
    if L_grid_arr.ndim != 1 or L_grid_arr.size < 2:
        raise ValueError("L_grid must be a 1D array with at least two points")
    if not np.all(np.diff(L_grid_arr) > 0.0):
        raise ValueError("L_grid must be strictly increasing")

    x_path = np.zeros((L_grid_arr.size, 5), dtype=np.float64)
    rho_path = np.zeros((L_grid_arr.size, 3, 3), dtype=np.complex128)
    diagnostics: list[ClosureStepDiagnostics] = []

    x = x0.as_vector().copy()
    rho = project_density_matrix(_complex128(rho0))
    mem3 = np.zeros_like(rho, dtype=np.complex128)
    mem8 = np.zeros_like(rho, dtype=np.complex128)
    mem3_multi = np.zeros((0, 3, 3), dtype=np.complex128)
    mem8_multi = np.zeros((0, 3, 3), dtype=np.complex128)
    D3_history: list[Array] = []
    D8_history: list[Array] = []
    D38_history: list[Array] = []
    operator_histories: list[list[Array]] = []

    H_vac = h_vacuum(cfg.osc)

    x_path[0] = x
    rho_path[0] = rho

    for i in range(L_grid_arr.size - 1):
        L = float(L_grid_arr[i])
        dL = float(L_grid_arr[i + 1] - L_grid_arr[i])

        x = rk4_step_substrate(L, x, dL, cfg, env)
        x_state = SubstrateState.from_vector(x)

        dx_dL = substrate_rhs(L_grid_arr[i + 1], x, cfg, env)
        A_conn = connection_from_substrate(L_grid_arr[i + 1], x_state, dx_dL, cfg, energy_gev)
        H_total = k_of_E(energy_gev) * (H_vac + h_matter(cfg.matter, energy_gev)) + h_geo_from_substrate(energy_gev, L_grid_arr[i + 1], x_state, cfg) - A_conn
        gamma3 = 0.0
        gamma8 = 0.0
        tau3 = 0.0
        tau8 = 0.0
        if cfg.density_mode != "non_markovian_raw_operator_exact_history":
            gamma3, gamma8, tau3_raw, tau8_raw = memory_kernel_parameters_from_substrate(L_grid_arr[i + 1], x_state, cfg, energy_gev)
            tau3 = resolved_memory_time(tau3_raw, dL)
            tau8 = resolved_memory_time(tau8_raw, dL)
        if cfg.density_mode == "non_markovian_raw_operator_exact_history":
            max_lags = raw_operator_exact_history_lag_budget_from_substrate(
                L_grid_arr[i + 1],
                x_state,
                cfg,
                energy_gev,
                dL,
                min_lags=32,
                max_lags=256,
                tail_tol=1.0e-10,
            )
            gamma_inst_mat, weights_mat, ops = memory_raw_operator_exact_history_from_substrate(
                L_grid_arr[i + 1],
                x_state,
                cfg,
                energy_gev,
                dL,
                max_lags=max_lags,
            )
            n_mode = len(ops)
            if len(operator_histories) != n_mode * n_mode:
                operator_histories = [[] for _ in range(n_mode * n_mode)]
            current_coeff = _complex128(gamma_inst_mat.copy())
            if weights_mat.ndim == 3 and weights_mat.shape[0] > 0:
                current_coeff = current_coeff + _complex128(weights_mat[0])
            gamma3 = float(np.linalg.norm(current_coeff, ord=2))
            gamma8 = 0.0
            if weights_mat.ndim == 3 and weights_mat.shape[0] > 0:
                lag_norms = np.asarray([float(np.linalg.norm(_complex128(weights_mat[n]), ord=2)) for n in range(weights_mat.shape[0])], dtype=np.float64)
                total_lag = float(np.sum(lag_norms))
                if total_lag > 0.0:
                    lag_centers = (np.arange(lag_norms.size, dtype=np.float64) + 0.5) * dL
                    tau3 = float(np.sum(lag_centers * lag_norms) / total_lag)
                else:
                    tau3 = 0.0
            else:
                tau3 = 0.0
            tau8 = 0.0
            tail_term = np.zeros_like(rho, dtype=np.complex128)
            for flat_idx, history in enumerate(operator_histories):
                row = flat_idx // max(n_mode, 1)
                col = flat_idx % max(n_mode, 1)
                if weights_mat.ndim == 3 and row < weights_mat.shape[1] and col < weights_mat.shape[2]:
                    for j, Dij in enumerate(history):
                        if j + 1 >= weights_mat.shape[0]:
                            break
                        tail_term = tail_term + _complex128(weights_mat[j + 1, row, col]) * Dij
            rho = rk4_step_density_non_markovian_raw_operator_matrix_history(
                rho,
                H_total,
                current_coeff,
                tail_term,
                ops,
                dL,
            )
            for row, op_i in enumerate(ops):
                for col, op_j in enumerate(ops):
                    flat_idx = row * n_mode + col
                    D_new = lindblad_cross_dissipator(rho, op_i, op_j)
                    operator_histories[flat_idx].insert(0, D_new.copy())
                    del operator_histories[flat_idx][max_lags:]
        elif cfg.density_mode == "non_markovian_raw_operator_matrix_history":
            max_lags = raw_operator_matrix_history_lag_budget_from_substrate(
                L_grid_arr[i + 1],
                x_state,
                cfg,
                energy_gev,
                dL,
                min_lags=32,
                max_lags=256,
                tail_tol=1.0e-10,
            )
            gamma_inst_mat, weights_mat, ops = memory_raw_operator_matrix_history_from_substrate(
                L_grid_arr[i + 1],
                x_state,
                cfg,
                energy_gev,
                dL,
                max_lags=max_lags,
            )
            n_mode = len(ops)
            if len(operator_histories) != n_mode * n_mode:
                operator_histories = [[] for _ in range(n_mode * n_mode)]
            current_coeff = _complex128(gamma_inst_mat.copy())
            if weights_mat.ndim == 3 and weights_mat.shape[0] > 0:
                current_coeff = current_coeff + _complex128(weights_mat[0])
            tail_term = np.zeros_like(rho, dtype=np.complex128)
            for flat_idx, history in enumerate(operator_histories):
                row = flat_idx // max(n_mode, 1)
                col = flat_idx % max(n_mode, 1)
                if weights_mat.ndim == 3 and row < weights_mat.shape[1] and col < weights_mat.shape[2]:
                    for j, Dij in enumerate(history):
                        if j + 1 >= weights_mat.shape[0]:
                            break
                        tail_term = tail_term + _complex128(weights_mat[j + 1, row, col]) * Dij
            rho = rk4_step_density_non_markovian_raw_operator_matrix_history(
                rho,
                H_total,
                current_coeff,
                tail_term,
                ops,
                dL,
            )
            for row, op_i in enumerate(ops):
                for col, op_j in enumerate(ops):
                    flat_idx = row * n_mode + col
                    D_new = lindblad_cross_dissipator(rho, op_i, op_j)
                    operator_histories[flat_idx].insert(0, D_new.copy())
                    del operator_histories[flat_idx][max_lags:]
        elif cfg.density_mode == "non_markovian_component_history":
            max_lags = component_history_lag_budget_from_substrate(
                L_grid_arr[i + 1],
                x_state,
                cfg,
                energy_gev,
                dL,
                min_lags=32,
                max_lags=256,
                tail_tol=1.0e-10,
            )
            gamma_inst_vec, weights_mat, ops = memory_operator_component_history_from_substrate(
                L_grid_arr[i + 1],
                x_state,
                cfg,
                energy_gev,
                dL,
                max_lags=max_lags,
            )
            current_coeff = gamma_inst_vec.copy()
            if weights_mat.ndim == 2 and weights_mat.shape[1] > 0:
                current_coeff = current_coeff + weights_mat[:, 0]
            if len(operator_histories) != len(ops):
                operator_histories = [[] for _ in ops]
            tail_terms: list[Array] = []
            for mode_idx, history in enumerate(operator_histories):
                tail = np.zeros_like(rho, dtype=np.complex128)
                if weights_mat.ndim == 2 and mode_idx < weights_mat.shape[0]:
                    for j, Dij in enumerate(history):
                        if j + 1 >= weights_mat.shape[1]:
                            break
                        tail = tail + float(weights_mat[mode_idx, j + 1]) * Dij
                tail_terms.append(tail)
            rho = rk4_step_density_non_markovian_operator_history(
                rho,
                H_total,
                current_coeff,
                tuple(tail_terms),
                ops,
                dL,
            )
            for mode_idx, op in enumerate(ops):
                D_new = lindblad_dissipator(rho, op)
                operator_histories[mode_idx].insert(0, D_new.copy())
                del operator_histories[mode_idx][max_lags:]
        elif cfg.density_mode == "non_markovian_matrix_history":
            max_lags = matrix_history_lag_budget_from_substrate(
                L_grid_arr[i + 1],
                x_state,
                cfg,
                energy_gev,
                dL,
                min_lags=32,
                max_lags=256,
                tail_tol=1.0e-10,
            )
            gamma_inst_mat, weights_mat = memory_operator_matrix_history_from_substrate(
                L_grid_arr[i + 1],
                x_state,
                cfg,
                energy_gev,
                dL,
                max_lags=max_lags,
            )
            current_coeff = _float64(gamma_inst_mat.copy())
            if weights_mat.ndim == 3 and weights_mat.shape[0] > 0:
                current_coeff = current_coeff + weights_mat[0]
            tail_term3 = np.zeros_like(rho, dtype=np.complex128)
            tail_term8 = np.zeros_like(rho, dtype=np.complex128)
            tail_term38 = np.zeros_like(rho, dtype=np.complex128)
            for j, Dij in enumerate(D3_history):
                if j + 1 >= weights_mat.shape[0]:
                    break
                tail_term3 = tail_term3 + float(weights_mat[j + 1, 0, 0]) * Dij
            for j, Dij in enumerate(D8_history):
                if j + 1 >= weights_mat.shape[0]:
                    break
                tail_term8 = tail_term8 + float(weights_mat[j + 1, 1, 1]) * Dij
            for j, Dij in enumerate(D38_history):
                if j + 1 >= weights_mat.shape[0]:
                    break
                tail_term38 = tail_term38 + float(0.5 * (weights_mat[j + 1, 0, 1] + weights_mat[j + 1, 1, 0])) * Dij
            rho = rk4_step_density_non_markovian_matrix_history(
                rho,
                H_total,
                current_coeff,
                tail_term3,
                tail_term8,
                tail_term38,
                dL,
            )
            D3_history.insert(0, lindblad_dissipator(rho, LAMBDA_3).copy())
            D8_history.insert(0, lindblad_dissipator(rho, LAMBDA_8).copy())
            D38_history.insert(0, lindblad_cross_dissipator(rho, LAMBDA_3, LAMBDA_8).copy())
            del D3_history[max_lags:]
            del D8_history[max_lags:]
            del D38_history[max_lags:]
        elif cfg.density_mode == "non_markovian_operator_history":
            max_lags = operator_history_lag_budget_from_substrate(
                L_grid_arr[i + 1],
                x_state,
                cfg,
                energy_gev,
                dL,
                min_lags=32,
                max_lags=256,
                tail_tol=1.0e-10,
            )
            gamma_inst_vec, weights_mat, ops = memory_operator_history_from_substrate(
                L_grid_arr[i + 1],
                x_state,
                cfg,
                energy_gev,
                dL,
                max_lags=max_lags,
            )
            current_coeff = gamma_inst_vec.copy()
            if weights_mat.ndim == 2 and weights_mat.shape[1] > 0:
                current_coeff = current_coeff + weights_mat[:, 0]
            if len(operator_histories) != len(ops):
                operator_histories = [[] for _ in ops]
            tail_terms: list[Array] = []
            for mode_idx, history in enumerate(operator_histories):
                tail = np.zeros_like(rho, dtype=np.complex128)
                if weights_mat.ndim == 2 and mode_idx < weights_mat.shape[0]:
                    for j, Dij in enumerate(history):
                        if j + 1 >= weights_mat.shape[1]:
                            break
                        tail = tail + float(weights_mat[mode_idx, j + 1]) * Dij
                tail_terms.append(tail)
            rho = rk4_step_density_non_markovian_operator_history(
                rho,
                H_total,
                current_coeff,
                tuple(tail_terms),
                ops,
                dL,
            )
            for mode_idx, op in enumerate(ops):
                D_new = lindblad_dissipator(rho, op)
                operator_histories[mode_idx].insert(0, D_new.copy())
                del operator_histories[mode_idx][max_lags:]
        elif cfg.density_mode == "non_markovian_history_operator":
            max_lags = adaptive_history_lag_budget_from_substrate(
                L_grid_arr[i + 1],
                x_state,
                cfg,
                energy_gev,
                dL,
                min_lags=32,
                max_lags=256,
                tail_tol=1.0e-10,
            )
            gamma3_inst, weights3, gamma8_inst, weights8 = memory_kernel_history_from_substrate(
                L_grid_arr[i + 1],
                x_state,
                cfg,
                energy_gev,
                dL,
                max_lags=max_lags,
            )
            current_coeff3 = gamma3_inst + (float(weights3[0]) if weights3.size else 0.0)
            current_coeff8 = gamma8_inst + (float(weights8[0]) if weights8.size else 0.0)
            tail_term3 = np.zeros_like(rho, dtype=np.complex128)
            tail_term8 = np.zeros_like(rho, dtype=np.complex128)
            for j, Dij in enumerate(D3_history):
                if j + 1 >= weights3.size:
                    break
                tail_term3 = tail_term3 + float(weights3[j + 1]) * Dij
            for j, Dij in enumerate(D8_history):
                if j + 1 >= weights8.size:
                    break
                tail_term8 = tail_term8 + float(weights8[j + 1]) * Dij
            rho = rk4_step_density_non_markovian_history_operator(
                rho,
                H_total,
                current_coeff3,
                current_coeff8,
                tail_term3,
                tail_term8,
                dL,
            )
            D3_new = lindblad_dissipator(rho, LAMBDA_3)
            D8_new = lindblad_dissipator(rho, LAMBDA_8)
            D3_history.insert(0, D3_new.copy())
            D8_history.insert(0, D8_new.copy())
            del D3_history[max_lags:]
            del D8_history[max_lags:]
        elif cfg.density_mode in {"non_markovian_biexponential", "non_markovian_multipole"}:
            gamma3_spec, tau3_spec_raw, gamma8_spec, tau8_spec_raw = memory_kernel_spectrum_from_substrate(
                L_grid_arr[i + 1], x_state, cfg, energy_gev
            )
            gamma3_spec, tau3_spec = resolved_memory_spectrum(gamma3_spec, tau3_spec_raw, dL)
            gamma8_spec, tau8_spec = resolved_memory_spectrum(gamma8_spec, tau8_spec_raw, dL)
            if mem3_multi.shape[0] != gamma3_spec.size:
                mem3_multi = np.zeros((gamma3_spec.size, 3, 3), dtype=np.complex128)
            if mem8_multi.shape[0] != gamma8_spec.size:
                mem8_multi = np.zeros((gamma8_spec.size, 3, 3), dtype=np.complex128)
            rho, mem3_multi, mem8_multi = rk4_step_density_non_markovian_multiexponential(
                rho,
                mem3_multi,
                mem8_multi,
                H_total,
                gamma3_spec,
                gamma8_spec,
                tau3_spec,
                tau8_spec,
                dL,
            )
            tau3 = float(np.sum(gamma3_spec * tau3_spec) / max(np.sum(gamma3_spec), 1.0e-12)) if gamma3_spec.size else 0.0
            tau8 = float(np.sum(gamma8_spec * tau8_spec) / max(np.sum(gamma8_spec), 1.0e-12)) if gamma8_spec.size else 0.0
            gamma3 = float(np.sum(gamma3_spec))
            gamma8 = float(np.sum(gamma8_spec))
        elif cfg.density_mode == "non_markovian_exponential":
            rho, mem3, mem8 = rk4_step_density_non_markovian(rho, mem3, mem8, H_total, gamma3, gamma8, tau3, tau8, dL)
        else:
            rho = rk4_step_density(rho, H_total, gamma3, gamma8, dL)
        if cfg.project_every_step:
            rho = project_density_matrix(rho)
            mem3 = 0.5 * (mem3 + mem3.conj().T)
            mem8 = 0.5 * (mem8 + mem8.conj().T)
            if mem3_multi.size:
                mem3_multi = 0.5 * (mem3_multi + mem3_multi.conj().transpose(0, 2, 1))
            if mem8_multi.size:
                mem8_multi = 0.5 * (mem8_multi + mem8_multi.conj().transpose(0, 2, 1))

        x_path[i + 1] = x
        rho_path[i + 1] = rho

        herm_err = float(np.max(np.abs(rho - rho.conj().T)))
        trace_err = float(abs(np.trace(rho) - 1.0))
        min_eig = float(np.min(np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))).real)

        diagnostics.append(
            ClosureStepDiagnostics(
                L=L_grid_arr[i + 1],
                q=x_state.q,
                p=x_state.p,
                phi_lock=x_state.phi_lock,
                chi_eb=x_state.chi_eb,
                xi_ord=x_state.xi_ord,
                gamma3=gamma3,
                gamma8=gamma8,
                tau3=tau3,
                tau8=tau8,
                hermiticity_error=herm_err,
                trace_error=trace_err,
                min_eigenvalue=min_eig,
            )
        )

    return WeakClosureResult(
        L_grid=L_grid_arr,
        rho_path=rho_path,
        substrate_path=x_path,
        diagnostics=diagnostics,
    )


def survival_probability(result: WeakClosureResult, flavor_index: int = 0) -> Array:
    probs = result.probabilities()
    return probs[:, flavor_index]


def transition_probability(result: WeakClosureResult, flavor_from: int, flavor_to: int) -> Array:
    if flavor_from != 0:
        raise NotImplementedError(
            "This helper assumes rho0 is already set to the desired source flavor; use result.probabilities() directly for general cases."
        )
    probs = result.probabilities()
    return probs[:, flavor_to]


if __name__ == "__main__":
    cfg = WeakClosureConfig(
        osc=OscillationParameters(
            theta12=0.587,
            theta13=0.149,
            theta23=0.846,
            delta_cp=-1.5,
            dm21=7.53e-5,
            dm31=2.50e-3,
        ),
        gamma3_p2=0.0,
        gamma3_xi=0.0,
        gamma8_chi2=0.0,
    )
    L_grid = np.linspace(0.0, 295.0, 400)
    result = propagate_weak_closure(
        energy_gev=1.0,
        L_grid=L_grid,
        cfg=cfg,
        x0=SubstrateState(q=0.0, p=0.0, phi_lock=0.0, chi_eb=0.0, xi_ord=1.0),
        rho0=pure_flavor_density(1),
    )
    probs = result.probabilities()
    final = probs[-1]
    print("final_probs", np.round(final, 6).tolist())
    print("trace", float(np.trace(result.rho_path[-1]).real))
