from __future__ import annotations

"""
substrate_fields_v2.py
======================

Fundamental substrate-state container and derived field helpers for the Bell/
entanglement v2 stack.

This module intentionally stops at the substrate layer. It does **not** include:
- Bell density-matrix objects
- detector / analyzer settings
- observed-data parsing
- measurement probabilities

Locked implementation choices used here
--------------------------------------
1. Fundamental fields are exactly: ``b1``, ``b2``, ``phi``.
2. The reduced universal substrate family is the 6-parameter set
   ``{d_B, r_c, gamma_A, r_phi, gamma_C, lambda_L}``.
3. The old 9-parameter substrate family is reduced by the locked relations
   ``gamma_0 = 0``, ``lambda_O = lambda_M = lambda_L``,
   ``gamma_phi = eta_A = gamma_C``, ``d_phi = r_phi * d_B``,
   ``c_B = r_c * d_B``.
4. The flux layer is implemented in the symmetric minimal form:
   equal drift mobilities for the two support packets (``m1 = m2 = 1``),
   equal self-diffusion (``d1 = d2 = d_B``), and equal mutual-separation
   couplings (``c12 = c21 = c_B``).

The goal is not to claim validated physics. The goal is to provide a clean,
model-faithful substrate API that later modules can consume without mixing in
Bell-side shortcuts.
"""

from dataclasses import dataclass, field
from typing import Any, Mapping, Sequence

import numpy as np
from numpy.typing import NDArray

Array = NDArray[np.float64]


@dataclass(frozen=True)
class SubstrateParams:
    """Locked minimal universal substrate parameter family.

    Parameters
    ----------
    d_B:
        Fundamental support-packet smoothing / transport scale.
    r_c:
        Relative strength of mutual separation with respect to ``d_B``.
        The derived coupling is ``c_B = r_c * d_B``.
    gamma_A:
        Converts derived attenuation into support-amplitude loss.
    r_phi:
        Relative lock-phase smoothing strength with respect to ``d_B``.
        The derived phase diffusion is ``d_phi = r_phi * d_B``.
    gamma_C:
        Universal coherence-loss scale. In the reduced family this also acts as
        both the lock relaxation scale and the attenuation-to-coherence scale.
    lambda_L:
        Single lock-response scale. In the reduced family it replaces separate
        overlap-feed and mismatch-suppression couplings.
    eps_dir:
        Small positive regularizer used when normalizing vector fields.
    eps_den:
        Small positive regularizer used in overlap/mismatch denominators.
    """

    d_B: float
    r_c: float
    gamma_A: float
    r_phi: float
    gamma_C: float
    lambda_L: float
    eps_dir: float = 1.0e-12
    eps_den: float = 1.0e-12

    def __post_init__(self) -> None:
        for name in ("d_B", "r_c", "gamma_A", "r_phi", "gamma_C", "lambda_L"):
            value = getattr(self, name)
            if not np.isfinite(value):
                raise ValueError(f"{name} must be finite, got {value!r}.")
            if value < 0.0:
                raise ValueError(f"{name} must be >= 0, got {value!r}.")
        for name in ("eps_dir", "eps_den"):
            value = getattr(self, name)
            if not np.isfinite(value) or value <= 0.0:
                raise ValueError(f"{name} must be positive and finite, got {value!r}.")

    @property
    def c_B(self) -> float:
        """Mutual-separation coupling derived from ``r_c`` and ``d_B``."""
        return self.r_c * self.d_B

    @property
    def d_phi(self) -> float:
        """Lock-phase smoothing derived from ``r_phi`` and ``d_B``."""
        return self.r_phi * self.d_B

    @property
    def gamma_phi(self) -> float:
        """Reduced lock-relaxation scale."""
        return self.gamma_C

    @property
    def eta_A(self) -> float:
        """Reduced attenuation-to-coherence scale."""
        return self.gamma_C

    @property
    def lambda_O(self) -> float:
        """Overlap-to-lock feed coefficient in the reduced family."""
        return self.lambda_L

    @property
    def lambda_M(self) -> float:
        """Mismatch-to-lock suppression coefficient in the reduced family."""
        return self.lambda_L

    def to_dict(self) -> dict[str, float]:
        return {
            "d_B": float(self.d_B),
            "r_c": float(self.r_c),
            "gamma_A": float(self.gamma_A),
            "r_phi": float(self.r_phi),
            "gamma_C": float(self.gamma_C),
            "lambda_L": float(self.lambda_L),
            "eps_dir": float(self.eps_dir),
            "eps_den": float(self.eps_den),
        }


@dataclass(slots=True)
class SubstrateState:
    """Fundamental substrate state for one snapshot in space (and optionally time)."""

    b1: Array
    b2: Array
    phi: Array
    t: float | None = None
    metadata: Mapping[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        object.__setattr__(self, "b1", _as_float_array(self.b1, name="b1"))
        object.__setattr__(self, "b2", _as_float_array(self.b2, name="b2"))
        object.__setattr__(self, "phi", _as_float_array(self.phi, name="phi"))
        _validate_same_shape(self.b1, self.b2, self.phi)
        if self.b1.ndim < 1:
            raise ValueError("Substrate fields must have at least 1 spatial dimension.")
        if np.any(self.b1 < 0.0):
            raise ValueError("b1 must be nonnegative in the substrate layer.")
        if np.any(self.b2 < 0.0):
            raise ValueError("b2 must be nonnegative in the substrate layer.")
        if self.t is not None and not np.isfinite(self.t):
            raise ValueError(f"t must be finite when provided, got {self.t!r}.")

    @property
    def shape(self) -> tuple[int, ...]:
        return self.b1.shape

    @property
    def ndim(self) -> int:
        return self.b1.ndim


@dataclass(slots=True)
class FluxBundle:
    """Convenience bundle for the substrate flux layer."""

    j1: Array
    j2: Array
    e_phi: Array
    v_phi: Array


@dataclass(slots=True)
class DerivedFields:
    """Convenience bundle for all first-layer derived substrate fields."""

    fluxes: FluxBundle
    pi: Array
    sigma: Array
    u: Array
    attenuation: Array
    coherence_support: Array


def compute_fluxes(
    state: SubstrateState,
    params: SubstrateParams,
    spacing: float | Sequence[float] = 1.0,
) -> FluxBundle:
    """Compute the two support-packet fluxes and lock transport velocity.

    Minimal locked symmetric form:
    ``j1 = + b1 e_phi - d_B grad(b1) - c_B b1 grad(b2)``
    ``j2 = - b2 e_phi - d_B grad(b2) - c_B b2 grad(b1)``

    where ``e_phi = grad(phi) / (|grad(phi)| + eps)`` and
    ``v_phi = (j1 + j2) / (b1 + b2 + eps)``.
    """

    grad_phi = _gradient(state.phi, spacing)
    grad_b1 = _gradient(state.b1, spacing)
    grad_b2 = _gradient(state.b2, spacing)

    e_phi = _normalize_vector_field(grad_phi, eps=params.eps_dir)

    b1v = state.b1[np.newaxis, ...]
    b2v = state.b2[np.newaxis, ...]

    j1 = (+b1v * e_phi) - (params.d_B * grad_b1) - (params.c_B * b1v * grad_b2)
    j2 = (-b2v * e_phi) - (params.d_B * grad_b2) - (params.c_B * b2v * grad_b1)

    v_phi = (j1 + j2) / (state.b1[np.newaxis, ...] + state.b2[np.newaxis, ...] + params.eps_den)
    return FluxBundle(j1=j1, j2=j2, e_phi=e_phi, v_phi=v_phi)


def compute_pi(
    state: SubstrateState,
    params: SubstrateParams,
    spacing: float | Sequence[float] = 1.0,
    fluxes: FluxBundle | None = None,
) -> Array:
    """Compute the total substrate flow ``pi = j1 + j2``."""
    if fluxes is None:
        fluxes = compute_fluxes(state, params=params, spacing=spacing)
    return fluxes.j1 + fluxes.j2


def compute_sigma(
    state: SubstrateState,
    params: SubstrateParams,
    spacing: float | Sequence[float] = 1.0,
    pi: Array | None = None,
) -> Array:
    """Compute the traceless shear / anisotropy tensor.

    Implements
    ``sigma = sym(grad(pi)) - (div(pi) / d) I``
    where ``d`` is the spatial dimension.
    """
    if pi is None:
        pi = compute_pi(state, params=params, spacing=spacing)
    _validate_vector_field(pi, ndim=state.ndim, name="pi")

    jac = _jacobian(pi, spacing)
    sym = 0.5 * (jac + np.swapaxes(jac, 0, 1))
    div = np.trace(jac, axis1=0, axis2=1)
    identity = np.eye(state.ndim, dtype=np.float64).reshape((state.ndim, state.ndim) + (1,) * state.ndim)
    sigma = sym - (div[np.newaxis, np.newaxis, ...] / float(state.ndim)) * identity
    return sigma


def compute_u(
    state: SubstrateState,
    spacing: float | Sequence[float] = 1.0,
) -> Array:
    """Compute the effective energy / potential density.

    Locked reduced form:
    ``u = (b1 + b2) + |grad b1|^2 + |grad b2|^2 + |grad phi|^2 + b1*b2``.
    """
    grad_b1 = _gradient(state.b1, spacing)
    grad_b2 = _gradient(state.b2, spacing)
    grad_phi = _gradient(state.phi, spacing)

    return (
        state.b1
        + state.b2
        + _vector_norm_sq(grad_b1)
        + _vector_norm_sq(grad_b2)
        + _vector_norm_sq(grad_phi)
        + (state.b1 * state.b2)
    )


def compute_attenuation(
    state: SubstrateState,
    params: SubstrateParams,
    spacing: float | Sequence[float] = 1.0,
    u: Array | None = None,
    sigma: Array | None = None,
) -> Array:
    """Compute the derived attenuation field.

    Locked reduced form:
    ``a = |grad(u)| + ||sigma||_F + |laplacian(phi)|``.
    """
    if u is None:
        u = compute_u(state, spacing=spacing)
    if sigma is None:
        sigma = compute_sigma(state, params=params, spacing=spacing)

    grad_u = _gradient(u, spacing)
    lap_phi = _laplacian(state.phi, spacing)
    return _vector_norm(grad_u) + _frobenius_norm(sigma) + np.abs(lap_phi)


def compute_coherence_support(
    state: SubstrateState,
    params: SubstrateParams,
    spacing: float | Sequence[float] = 1.0,
    pi: Array | None = None,
    attenuation: Array | None = None,
) -> Array:
    """Compute the derived coherence-support field.

    Reduced coordinate-free form:
    ``C = exp(-Lambda_mis) * exp(-gamma_C * attenuation)``
    with
    ``Lambda_mis = 1 - e_pi · e_lock``,
    ``e_pi = pi / (|pi| + eps)``,
    ``e_lock = grad(phi) / (|grad(phi)| + eps)``.

    A fully quiescent cell (both ``|pi|`` and ``|grad(phi)|`` numerically zero)
    is treated as zero misalignment rather than forced mismatch.
    """
    if pi is None:
        pi = compute_pi(state, params=params, spacing=spacing)
    if attenuation is None:
        attenuation = compute_attenuation(state, params=params, spacing=spacing)

    grad_phi = _gradient(state.phi, spacing)
    pi_norm = _vector_norm(pi)
    lock_norm = _vector_norm(grad_phi)
    e_pi = _normalize_vector_field(pi, eps=params.eps_dir)
    e_lock = _normalize_vector_field(grad_phi, eps=params.eps_dir)

    dot = np.sum(e_pi * e_lock, axis=0)
    both_quiet = (pi_norm <= params.eps_dir) & (lock_norm <= params.eps_dir)
    misalignment = np.where(both_quiet, 0.0, 1.0 - np.clip(dot, -1.0, 1.0))

    coherence = np.exp(-misalignment) * np.exp(-params.gamma_C * attenuation)
    return np.clip(coherence, 0.0, 1.0)


def compute_lock_feedback(
    state: SubstrateState,
    params: SubstrateParams,
) -> Array:
    """Compute the reduced overlap-minus-mismatch lock feedback density.

    This helper is optional but belongs to the substrate layer because it is a
    direct local functional of the fundamental fields:

    ``f_lock = lambda_L * [ b1*b2/(b1+b2+eps) - |b1-b2|/(b1+b2+eps) ]``
    """
    denom = state.b1 + state.b2 + params.eps_den
    overlap_drive = (state.b1 * state.b2) / denom
    mismatch_drive = np.abs(state.b1 - state.b2) / denom
    return params.lambda_L * (overlap_drive - mismatch_drive)


def compute_all_derived(
    state: SubstrateState,
    params: SubstrateParams,
    spacing: float | Sequence[float] = 1.0,
) -> DerivedFields:
    """Convenience wrapper that computes the first-layer derived fields."""
    fluxes = compute_fluxes(state, params=params, spacing=spacing)
    pi = compute_pi(state, params=params, spacing=spacing, fluxes=fluxes)
    sigma = compute_sigma(state, params=params, spacing=spacing, pi=pi)
    u = compute_u(state, spacing=spacing)
    attenuation = compute_attenuation(state, params=params, spacing=spacing, u=u, sigma=sigma)
    coherence_support = compute_coherence_support(
        state,
        params=params,
        spacing=spacing,
        pi=pi,
        attenuation=attenuation,
    )
    return DerivedFields(
        fluxes=fluxes,
        pi=pi,
        sigma=sigma,
        u=u,
        attenuation=attenuation,
        coherence_support=coherence_support,
    )


def _as_float_array(value: Any, name: str) -> Array:
    array = np.asarray(value, dtype=np.float64)
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must contain only finite values.")
    return array


def _validate_same_shape(*arrays: Array) -> None:
    shapes = {arr.shape for arr in arrays}
    if len(shapes) != 1:
        raise ValueError(f"All substrate fields must share the same shape, got {sorted(shapes)!r}.")


def _normalize_spacing(spacing: float | Sequence[float], ndim: int) -> tuple[float, ...]:
    if isinstance(spacing, (int, float)):
        value = float(spacing)
        if not np.isfinite(value) or value <= 0.0:
            raise ValueError(f"spacing must be positive and finite, got {spacing!r}.")
        return (value,) * ndim

    values = tuple(float(s) for s in spacing)
    if len(values) != ndim:
        raise ValueError(f"spacing must have length {ndim}, got {len(values)}.")
    for idx, value in enumerate(values):
        if not np.isfinite(value) or value <= 0.0:
            raise ValueError(f"spacing[{idx}] must be positive and finite, got {value!r}.")
    return values


def _gradient(field: Array, spacing: float | Sequence[float]) -> Array:
    spacings = _normalize_spacing(spacing, field.ndim)
    edge_order = 2 if min(field.shape) >= 3 else 1
    grads = np.gradient(field, *spacings, edge_order=edge_order)
    return np.stack([np.asarray(g, dtype=np.float64) for g in grads], axis=0)


def _laplacian(field: Array, spacing: float | Sequence[float]) -> Array:
    spacings = _normalize_spacing(spacing, field.ndim)
    edge_order = 2 if min(field.shape) >= 3 else 1
    result = np.zeros_like(field, dtype=np.float64)
    for axis, dx in enumerate(spacings):
        first = np.gradient(field, dx, axis=axis, edge_order=edge_order)
        second = np.gradient(first, dx, axis=axis, edge_order=edge_order)
        result = result + np.asarray(second, dtype=np.float64)
    return result


def _jacobian(vector_field: Array, spacing: float | Sequence[float]) -> Array:
    ndim = vector_field.shape[0]
    trailing_shape = vector_field.shape[1:]
    spacings = _normalize_spacing(spacing, len(trailing_shape))
    edge_order = 2 if min(trailing_shape) >= 3 else 1
    jac = np.empty((ndim, ndim) + trailing_shape, dtype=np.float64)
    for comp in range(ndim):
        grads = np.gradient(vector_field[comp], *spacings, edge_order=edge_order)
        for axis, grad in enumerate(grads):
            jac[comp, axis] = np.asarray(grad, dtype=np.float64)
    return jac


def _validate_vector_field(vector_field: Array, ndim: int, name: str) -> None:
    if vector_field.ndim < 2:
        raise ValueError(f"{name} must be a vector field with shape (ndim, ...).")
    if vector_field.shape[0] != ndim:
        raise ValueError(
            f"{name} first axis must equal the spatial dimension {ndim}, got {vector_field.shape[0]}."
        )


def _normalize_vector_field(vector_field: Array, eps: float) -> Array:
    norm = _vector_norm(vector_field)
    return vector_field / (norm[np.newaxis, ...] + eps)


def _vector_norm(vector_field: Array) -> Array:
    return np.sqrt(np.sum(np.square(vector_field), axis=0))


def _vector_norm_sq(vector_field: Array) -> Array:
    return np.sum(np.square(vector_field), axis=0)


def _frobenius_norm(tensor_field: Array) -> Array:
    return np.sqrt(np.sum(np.square(tensor_field), axis=(0, 1)))


__all__ = [
    "SubstrateParams",
    "SubstrateState",
    "FluxBundle",
    "DerivedFields",
    "compute_fluxes",
    "compute_pi",
    "compute_sigma",
    "compute_u",
    "compute_attenuation",
    "compute_coherence_support",
    "compute_lock_feedback",
    "compute_all_derived",
]