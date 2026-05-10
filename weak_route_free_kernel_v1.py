from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np

Array = np.ndarray

FLAVOR_DIM = 3
EDGE_LABELS: tuple[tuple[int, int], ...] = (
    (0, 1),
    (1, 0),
    (0, 2),
    (2, 0),
    (1, 2),
    (2, 1),
)
EDGE_DIM = len(EDGE_LABELS)
SUBSTRATE_DIM = 5


def _c128(a: object) -> Array:
    return np.asarray(a, dtype=np.complex128)


def _f64(a: object) -> Array:
    return np.asarray(a, dtype=np.float64)


def _hermitize(a: Array) -> Array:
    arr = _c128(a)
    return 0.5 * (arr + arr.conj().T)


def _hs_norm(a: Array) -> float:
    return float(np.sqrt(max(float(np.real(np.trace(_c128(a).conj().T @ _c128(a)))), 0.0)))


def _normalize_hs(a: Array, *, tol: float = 1.0e-14) -> Array:
    norm = _hs_norm(a)
    if norm <= tol:
        return np.zeros_like(_c128(a))
    return _c128(a / norm)


def flavor_projector(index: int) -> Array:
    if int(index) not in range(FLAVOR_DIM):
        raise ValueError("flavor index must be 0, 1, or 2")
    out = np.zeros((FLAVOR_DIM, FLAVOR_DIM), dtype=np.complex128)
    out[int(index), int(index)] = 1.0
    return out


def edge_operator(source: int, target: int) -> Array:
    if int(source) == int(target):
        raise ValueError("directed edge requires source != target")
    out = np.zeros((FLAVOR_DIM, FLAVOR_DIM), dtype=np.complex128)
    out[int(target), int(source)] = 1.0
    return out


def edge_index(source: int, target: int) -> int:
    label = (int(source), int(target))
    try:
        return EDGE_LABELS.index(label)
    except ValueError as exc:
        raise ValueError(f"unknown directed edge {label}") from exc


def edge_lift(op: Array) -> Array:
    arr = _c128(op)
    if arr.shape != (FLAVOR_DIM, FLAVOR_DIM):
        raise ValueError("flavor operator must be 3x3")
    return _c128([arr[target, source] for source, target in EDGE_LABELS])


def edge_embed(vec: Array) -> Array:
    vals = _c128(vec).reshape(-1)
    if vals.size != EDGE_DIM:
        raise ValueError(f"edge vector must have length {EDGE_DIM}")
    out = np.zeros((FLAVOR_DIM, FLAVOR_DIM), dtype=np.complex128)
    for coeff, (source, target) in zip(vals, EDGE_LABELS):
        out[target, source] += complex(coeff)
    return out


def edge_projector(edges: Iterable[tuple[int, int]]) -> Array:
    out = np.zeros((EDGE_DIM, EDGE_DIM), dtype=np.complex128)
    for source, target in edges:
        idx = edge_index(source, target)
        out[idx, idx] = 1.0
    return out


def appearance_projector(source: int, target: int) -> Array:
    if int(source) == int(target):
        raise ValueError("appearance source and target must differ")
    return edge_projector(((int(source), int(target)), (int(target), int(source))))


def disappearance_projector(source: int) -> Array:
    source_i = int(source)
    edges: list[tuple[int, int]] = []
    for gamma in range(FLAVOR_DIM):
        if gamma == source_i:
            continue
        edges.append((source_i, gamma))
        edges.append((gamma, source_i))
    return edge_projector(edges)


def directed_incidence() -> Array:
    out = np.zeros((FLAVOR_DIM, EDGE_DIM), dtype=np.float64)
    for idx, (source, target) in enumerate(EDGE_LABELS):
        out[source, idx] = -1.0
        out[target, idx] = 1.0
    return out


def edge_laplacian() -> Array:
    inc = directed_incidence()
    return _c128(inc.T @ inc)


def substrate_features(x: Array) -> Array:
    q, p, phi_lock, chi_eb, xi_ord = map(float, _f64(x).reshape(-1)[:SUBSTRATE_DIM])
    return _f64([q, p, np.sin(phi_lock), np.sin(chi_eb), xi_ord - 1.0])


def substrate_feature_jacobian(x: Array) -> Array:
    _q, _p, phi_lock, chi_eb, _xi_ord = map(float, _f64(x).reshape(-1)[:SUBSTRATE_DIM])
    return np.diag([1.0, 1.0, np.cos(phi_lock), np.cos(chi_eb), 1.0]).astype(np.float64)


def sm_feature_operators(h_sm: Array) -> tuple[Array, Array, Array, Array, Array]:
    h = _hermitize(_c128(h_sm))
    h_diag = np.diag(np.diag(h)).astype(np.complex128)
    h_off = _hermitize(h - h_diag)
    p_e = flavor_projector(0)
    g_q = _hermitize(np.real(h_off))
    g_p = _hermitize(0.5 * (h_off - np.conjugate(h_off)))
    g_phi = _hermitize(1j * (p_e @ h_off - h_off @ p_e))
    g_chi = _hermitize(1j * (h_diag @ h_off - h_off @ h_diag))
    g_xi = _hermitize(h_diag - np.trace(h_diag) / FLAVOR_DIM * np.eye(FLAVOR_DIM, dtype=np.complex128))
    return tuple(_normalize_hs(g) for g in (g_q, g_p, g_phi, g_chi, g_xi))  # type: ignore[return-value]


def coupling_feature_matrix(h_sm: Array) -> Array:
    cols = [edge_lift(g) for g in sm_feature_operators(h_sm)]
    return _c128(np.column_stack(cols))


def substrate_gamma_metric(x: Array, dx_dL: Array, mu_w: float, *, tol: float = 1.0e-14) -> Array:
    """Full route-free Rayleigh metric on substrate feature space.

    The old rank-one velocity metric leaves Q-sector modes undamped. The
    route-free memory object needs the intrinsic feature-pullback metric; the
    path direction still enters the gyroscopic transport form `B_Q`.
    """

    j_eta = substrate_feature_jacobian(x)
    _ = dx_dL, tol
    return _c128(float(mu_w) * (np.eye(SUBSTRATE_DIM, dtype=np.float64) + j_eta.T @ j_eta))


def substrate_transport_form(x: Array, dx_dL: Array, mu_w: float) -> Array:
    eta = substrate_features(x)
    j_eta = substrate_feature_jacobian(x)
    u_eta = _f64(j_eta @ _f64(dx_dL).reshape(-1)[:SUBSTRATE_DIM])
    area = np.outer(eta, u_eta) - np.outer(u_eta, eta)
    return _c128(0.5 * float(mu_w) * area)


def edge_liouvillian_transport_form(h_sm: Array) -> Array:
    h = _hermitize(h_sm)
    basis = [edge_operator(source, target) for source, target in EDGE_LABELS]
    a = np.zeros((EDGE_DIM, EDGE_DIM), dtype=np.complex128)
    for col, op in enumerate(basis):
        lop = -1j * (h @ op - op @ h)
        for row, bra in enumerate(basis):
            a[row, col] = np.trace(bra.conj().T @ lop)
    return _c128(0.5 * (a - a.conj().T))


@dataclass(frozen=True)
class RouteFreeWeakKernel:
    M_E: Array
    M_Q: Array
    Gamma_E: Array
    Gamma_Q: Array
    B_E: Array
    B_Q: Array
    K_EE: Array
    K_QQ: Array
    K_EQ: Array
    D_E: Array
    D_Q: Array
    Sigma_E: Array
    R_E: Array
    C_x: Array


def build_route_free_kernel(
    *,
    h_sm: Array,
    x: Array,
    dx_dL: Array,
    mu_w: float,
    omega: float,
) -> RouteFreeWeakKernel:
    mu = float(mu_w)
    om = float(omega)
    if mu <= 0.0:
        raise ValueError("mu_w must be positive")
    h = _hermitize(h_sm)
    j_eta = substrate_feature_jacobian(x)
    c_f = coupling_feature_matrix(h)
    c_x = _c128(c_f @ j_eta)

    M_E = np.eye(EDGE_DIM, dtype=np.complex128)
    M_Q = np.eye(SUBSTRATE_DIM, dtype=np.complex128)
    K_EE = _c128(mu * (np.eye(EDGE_DIM, dtype=np.complex128) + edge_laplacian()))
    K_QQ = _c128(mu * (np.eye(SUBSTRATE_DIM, dtype=np.complex128) + j_eta.T @ j_eta))
    Gamma_Q = substrate_gamma_metric(x, dx_dL, mu)
    B_Q = substrate_transport_form(x, dx_dL, mu)
    Gamma_E = _hermitize(c_x @ Gamma_Q @ c_x.conj().T)
    B_E = edge_liouvillian_transport_form(h)
    K_EQ = _c128(mu * c_x)

    D_E = _c128(K_EE - (om * om) * M_E + 1j * om * (Gamma_E + B_E))
    D_Q = _c128(K_QQ - (om * om) * M_Q + 1j * om * (Gamma_Q + B_Q))
    Sigma_E = _c128(K_EQ @ np.linalg.inv(D_Q) @ K_EQ.conj().T)
    R_E = _c128(np.linalg.inv(D_E - Sigma_E))
    return RouteFreeWeakKernel(
        M_E=M_E,
        M_Q=M_Q,
        Gamma_E=Gamma_E,
        Gamma_Q=Gamma_Q,
        B_E=B_E,
        B_Q=B_Q,
        K_EE=K_EE,
        K_QQ=K_QQ,
        K_EQ=K_EQ,
        D_E=D_E,
        D_Q=D_Q,
        Sigma_E=Sigma_E,
        R_E=R_E,
        C_x=c_x,
    )


def appearance_transport(kernel: RouteFreeWeakKernel, source: int, target: int) -> tuple[Array, Array]:
    p_ab = edge_projector(((int(source), int(target)),))
    p_ba = edge_projector(((int(target), int(source)),))
    sigma = _c128(p_ab @ kernel.Sigma_E @ p_ba + p_ba @ kernel.Sigma_E @ p_ab)
    transport = _c128(kernel.R_E @ sigma @ kernel.R_E)
    return transport, _hermitize(transport.conj().T @ transport)


def disappearance_transport(kernel: RouteFreeWeakKernel, source: int) -> tuple[Array, Array]:
    proj = disappearance_projector(int(source))
    sigma = _c128(proj @ kernel.Sigma_E @ proj)
    transport = _c128(kernel.R_E @ sigma @ kernel.R_E)
    return transport, _hermitize(transport.conj().T @ transport)


def edge_covariance_to_flavor_operator(cov: Array) -> Array:
    c = _hermitize(cov)
    if c.shape != (EDGE_DIM, EDGE_DIM):
        raise ValueError(f"edge covariance must be {EDGE_DIM}x{EDGE_DIM}")
    basis = [edge_operator(source, target) for source, target in EDGE_LABELS]
    out = np.zeros((FLAVOR_DIM, FLAVOR_DIM), dtype=np.complex128)
    for i, op_i in enumerate(basis):
        op_i_dag = op_i.conj().T
        for j, op_j in enumerate(basis):
            out += c[i, j] * (op_i_dag @ op_j)
    return _hermitize(out)


def traceless_hermitian(op: Array) -> Array:
    h = _hermitize(op)
    return _hermitize(h - np.trace(h) / FLAVOR_DIM * np.eye(FLAVOR_DIM, dtype=np.complex128))


def h_geo_from_edge_covariance(cov: Array, energy_gev: float) -> Array:
    k_e = 1.267 / max(float(energy_gev), 1.0e-12)
    return _c128(k_e * traceless_hermitian(edge_covariance_to_flavor_operator(cov)))


def lindblad_family_from_edge_covariance(
    cov: Array,
    *,
    tol: float = 1.0e-14,
) -> tuple[tuple[float, ...], tuple[Array, ...]]:
    c = _hermitize(cov)
    vals, vecs = np.linalg.eigh(c)
    order = np.argsort(vals.real)[::-1]
    rates: list[float] = []
    ops: list[Array] = []
    for idx in order:
        rate = max(float(vals[idx].real), 0.0)
        if rate <= tol:
            continue
        op = edge_embed(vecs[:, idx])
        norm2 = float(np.real(np.trace(op.conj().T @ op)))
        if norm2 <= tol:
            continue
        rates.append(float(rate * norm2))
        ops.append(_c128(op / np.sqrt(norm2)))
    return tuple(rates), tuple(ops)


__all__ = [
    "EDGE_LABELS",
    "RouteFreeWeakKernel",
    "appearance_projector",
    "appearance_transport",
    "build_route_free_kernel",
    "coupling_feature_matrix",
    "directed_incidence",
    "disappearance_projector",
    "disappearance_transport",
    "edge_embed",
    "edge_covariance_to_flavor_operator",
    "edge_laplacian",
    "edge_lift",
    "edge_operator",
    "edge_projector",
    "flavor_projector",
    "h_geo_from_edge_covariance",
    "lindblad_family_from_edge_covariance",
    "sm_feature_operators",
    "substrate_feature_jacobian",
    "substrate_features",
    "traceless_hermitian",
]
