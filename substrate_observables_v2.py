from __future__ import annotations

"""
substrate_observables_v2.py
===========================

Bell-relevant observable extraction from substrate snapshots.

This module intentionally stops at the observable layer. It contains:
- source-contact detection
- path tracing from substrate flux integral curves
- source observables: O_s, C_s, M_s, phi_s, tau_s
- path observables: tau_A, tau_B, sigma_A, sigma_B
- path-averaged omega, b, a, c, ell, kappa

It must not contain:
- Bell density matrix evolution
- measurement probabilities
- detector / analyzer settings
- observed Bell counts
"""

from dataclasses import dataclass, field
from typing import Any, Mapping, Sequence

import numpy as np
from numpy.typing import NDArray

from substrate_fields_v2 import (
    DerivedFields,
    SubstrateParams,
    SubstrateState,
    compute_all_derived,
)

Array = NDArray[np.float64]


@dataclass(slots=True)
class SourceContactEvent:
    snapshot_index: int
    time: float
    overlap_integral: float
    center_coords: Array
    center_index: tuple[int, ...]
    metadata: Mapping[str, Any] = field(default_factory=dict)


@dataclass(slots=True)
class SourceObservables:
    O_s: float
    C_s: float
    M_s: float
    phi_s: float
    tau_s: float
    overlap_integral: float
    center_coords: Array
    center_index: tuple[int, ...]
    local_weight_mass: float
    metadata: Mapping[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "O_s": float(self.O_s),
            "C_s": float(self.C_s),
            "M_s": float(self.M_s),
            "phi_s": float(self.phi_s),
            "tau_s": float(self.tau_s),
            "overlap_integral": float(self.overlap_integral),
            "center_coords": [float(x) for x in self.center_coords],
            "center_index": [int(i) for i in self.center_index],
            "local_weight_mass": float(self.local_weight_mass),
            "metadata": dict(self.metadata),
        }


@dataclass(slots=True)
class PathTrace:
    side: str
    points: Array
    indices: Array
    step_size: float
    total_length: float
    terminated_reason: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "side": self.side,
            "points": self.points.tolist(),
            "indices": self.indices.tolist(),
            "step_size": float(self.step_size),
            "total_length": float(self.total_length),
            "terminated_reason": self.terminated_reason,
        }


@dataclass(slots=True)
class PathObservables:
    side: str
    tau: float
    sigma: float
    omega: float
    b: float
    a: float
    c: float
    ell: float
    kappa: float
    length: float
    num_points: int
    end_coords: Array
    end_index: tuple[int, ...]
    trace: PathTrace

    def to_dict(self) -> dict[str, Any]:
        return {
            "side": self.side,
            "tau": float(self.tau),
            "sigma": float(self.sigma),
            "omega": float(self.omega),
            "b": float(self.b),
            "a": float(self.a),
            "c": float(self.c),
            "ell": float(self.ell),
            "kappa": float(self.kappa),
            "length": float(self.length),
            "num_points": int(self.num_points),
            "end_coords": [float(x) for x in self.end_coords],
            "end_index": [int(i) for i in self.end_index],
            "trace": self.trace.to_dict(),
        }


@dataclass(slots=True)
class BellInstanceObservables:
    source: SourceObservables
    path_A: PathObservables
    path_B: PathObservables

    def to_dict(self) -> dict[str, Any]:
        return {
            "source": self.source.to_dict(),
            "path_A": self.path_A.to_dict(),
            "path_B": self.path_B.to_dict(),
        }


def detect_source_contact(
    snapshots: Sequence[SubstrateState],
    spacing: float | Sequence[float] = 1.0,
    times: Sequence[float] | None = None,
    eps: float = 1.0e-12,
) -> SourceContactEvent:
    states = _coerce_snapshots(snapshots)
    time_values = _resolve_times(states, times)
    best_idx = -1
    best_overlap = -np.inf
    best_center = None

    for idx, state in enumerate(states):
        overlap = state.b1 * state.b2
        overlap_integral = float(np.sum(overlap) * _cell_volume(spacing, state.ndim))
        if overlap_integral > best_overlap:
            best_overlap = overlap_integral
            best_idx = idx
            best_center = _weighted_barycenter(overlap, spacing, eps=eps)

    if best_idx < 0 or best_center is None:
        raise RuntimeError("Failed to detect source contact.")

    center_index = _coords_to_index(best_center, spacing, states[best_idx].shape)
    return SourceContactEvent(
        snapshot_index=best_idx,
        time=float(time_values[best_idx]),
        overlap_integral=float(best_overlap),
        center_coords=best_center,
        center_index=center_index,
        metadata={"contact_rule": "argmax_t integral(b1*b2)"},
    )


def extract_source_observables(
    snapshots: Sequence[SubstrateState],
    params: SubstrateParams,
    spacing: float | Sequence[float] = 1.0,
    contact: SourceContactEvent | None = None,
    times: Sequence[float] | None = None,
    local_radius_cells: float = 1.5,
) -> SourceObservables:
    states = _coerce_snapshots(snapshots)
    if contact is None:
        contact = detect_source_contact(states, spacing=spacing, times=times)

    state = states[contact.snapshot_index]
    derived = compute_all_derived(state, params=params, spacing=spacing)
    idx = contact.center_index
    point = contact.center_coords
    weights = _local_contact_weights(
        state=state,
        center_coords=point,
        spacing=spacing,
        radius_cells=local_radius_cells,
        eps=params.eps_den,
    )

    if float(np.sum(weights)) <= 0.0:
        weights = state.b1 * state.b2

    denom = state.b1 + state.b2 + params.eps_den
    overlap_ratio = (2.0 * np.sqrt(np.clip(state.b1 * state.b2, 0.0, None))) / denom
    mismatch_ratio = np.abs(state.b1 - state.b2) / denom

    O_s = _weighted_mean(overlap_ratio, weights, eps=params.eps_den)
    M_s = _weighted_mean(mismatch_ratio, weights, eps=params.eps_den)
    C_s = _weighted_mean(derived.coherence_support, weights, eps=params.eps_den)
    phi_s = _weighted_circular_mean(state.phi, weights, eps=params.eps_den)

    return SourceObservables(
        O_s=float(np.clip(O_s, 0.0, 1.0)),
        C_s=float(np.clip(C_s, 0.0, 1.0)),
        M_s=float(np.clip(M_s, 0.0, 1.0)),
        phi_s=float(phi_s),
        tau_s=float(contact.time),
        overlap_integral=float(contact.overlap_integral),
        center_coords=np.asarray(point, dtype=np.float64),
        center_index=idx,
        local_weight_mass=float(np.sum(weights)),
        metadata={
            "snapshot_index": int(contact.snapshot_index),
            "local_radius_cells": float(local_radius_cells),
            "source_rule": "local overlap/mismatch/coherence averages around overlap barycenter",
        },
    )


def trace_flux_path(
    state: SubstrateState,
    params: SubstrateParams,
    start_coords: Sequence[float],
    side: str,
    spacing: float | Sequence[float] = 1.0,
    step_size: float | None = None,
    max_steps: int = 256,
    min_flux_norm: float = 1.0e-12,
    max_length: float | None = None,
) -> PathTrace:
    if side not in {"A", "B"}:
        raise ValueError(f"side must be 'A' or 'B', got {side!r}.")

    derived = compute_all_derived(state, params=params, spacing=spacing)
    flux = derived.fluxes.j1 if side == "A" else derived.fluxes.j2
    spacings = _normalize_spacing(spacing, state.ndim)
    ds = float(step_size) if step_size is not None else 0.75 * min(spacings)
    if not np.isfinite(ds) or ds <= 0.0:
        raise ValueError(f"step_size must be positive and finite, got {step_size!r}.")

    bounds = np.asarray([(0.0, (n - 1) * h) for n, h in zip(state.shape, spacings)], dtype=np.float64)
    point = np.asarray(start_coords, dtype=np.float64)
    if point.shape != (state.ndim,):
        raise ValueError(f"start_coords must have shape ({state.ndim},), got {point.shape}.")

    point = _clip_point_to_bounds(point, bounds)
    points = [point.copy()]
    indices = [_coords_to_index(point, spacing, state.shape)]
    total_length = 0.0
    terminated_reason = "max_steps"

    for _ in range(max_steps):
        idx = _coords_to_index(point, spacing, state.shape)
        vec = flux[(slice(None),) + idx]
        norm = float(np.linalg.norm(vec))
        if not np.isfinite(norm) or norm <= min_flux_norm:
            terminated_reason = "flux_vanish"
            break

        direction = vec / norm
        next_point = point + ds * direction

        if _point_outside_bounds(next_point, bounds):
            terminated_reason = "boundary"
            break

        point = next_point
        total_length += ds
        points.append(point.copy())
        indices.append(_coords_to_index(point, spacing, state.shape))

        if max_length is not None and total_length >= max_length:
            terminated_reason = "max_length"
            break

    return PathTrace(
        side=side,
        points=np.asarray(points, dtype=np.float64),
        indices=np.asarray(indices, dtype=np.int64),
        step_size=ds,
        total_length=float(total_length),
        terminated_reason=terminated_reason,
    )


def extract_path_observables(
    state: SubstrateState,
    params: SubstrateParams,
    source: SourceObservables,
    side: str,
    spacing: float | Sequence[float] = 1.0,
    step_size: float | None = None,
    max_steps: int = 256,
    min_flux_norm: float = 1.0e-12,
    max_length: float | None = None,
) -> PathObservables:
    if side not in {"A", "B"}:
        raise ValueError(f"side must be 'A' or 'B', got {side!r}.")

    derived = compute_all_derived(state, params=params, spacing=spacing)
    trace = trace_flux_path(
        state=state,
        params=params,
        start_coords=source.center_coords,
        side=side,
        spacing=spacing,
        step_size=step_size,
        max_steps=max_steps,
        min_flux_norm=min_flux_norm,
        max_length=max_length,
    )

    if trace.points.shape[0] == 0:
        raise RuntimeError(f"Empty path trace for side {side}.")

    sigma_norm_field = _sigma_norm_field(derived.sigma)
    grad_phi = _gradient(state.phi, spacing)
    pi = derived.pi
    pi_unit = _normalize_vector_field(pi, eps=params.eps_dir)
    lock_unit = _normalize_vector_field(grad_phi, eps=params.eps_dir)
    lap_phi = _laplacian(state.phi, spacing)

    flux = derived.fluxes.j1 if side == "A" else derived.fluxes.j2
    support = state.b1 if side == "A" else state.b2

    tangents = _path_tangents(trace.points)
    tau_sum = 0.0
    sigma_vals: list[float] = []
    omega_vals: list[float] = []
    b_vals: list[float] = []
    a_vals: list[float] = []
    c_vals: list[float] = []
    ell_vals: list[float] = []
    kappa_vals: list[float] = []

    ds = trace.step_size
    for point, tangent in zip(trace.points, tangents):
        idx = _coords_to_index(point, spacing, state.shape)

        flux_here = flux[(slice(None),) + idx]
        support_here = float(support[idx])
        speed = float(np.linalg.norm(flux_here) / (support_here + params.eps_den))
        tau_sum += ds / (speed + params.eps_den)

        sigma_here = float(sigma_norm_field[idx])
        a_here = float(derived.attenuation[idx])
        c_here = float(derived.coherence_support[idx])

        gphi_here = grad_phi[(slice(None),) + idx]
        omega_here = float(abs(np.dot(gphi_here, tangent)))

        imbalance_here = float(abs(state.b1[idx] - state.b2[idx]) / (state.b1[idx] + state.b2[idx] + params.eps_den))
        ell_here = float(1.0 - np.clip(np.dot(pi_unit[(slice(None),) + idx], lock_unit[(slice(None),) + idx]), -1.0, 1.0))
        kappa_here = float(abs(lap_phi[idx]) + sigma_here)

        sigma_vals.append(sigma_here)
        omega_vals.append(omega_here)
        b_vals.append(imbalance_here)
        a_vals.append(a_here)
        c_vals.append(c_here)
        ell_vals.append(ell_here)
        kappa_vals.append(kappa_here)

    end_coords = trace.points[-1]
    end_index = tuple(int(i) for i in trace.indices[-1])

    return PathObservables(
        side=side,
        tau=float(tau_sum),
        sigma=float(np.mean(sigma_vals) if sigma_vals else 0.0),
        omega=float(np.mean(omega_vals) if omega_vals else 0.0),
        b=float(np.mean(b_vals) if b_vals else 0.0),
        a=float(np.mean(a_vals) if a_vals else 0.0),
        c=float(np.mean(c_vals) if c_vals else 0.0),
        ell=float(np.mean(ell_vals) if ell_vals else 0.0),
        kappa=float(np.mean(kappa_vals) if kappa_vals else 0.0),
        length=float(trace.total_length),
        num_points=int(trace.points.shape[0]),
        end_coords=np.asarray(end_coords, dtype=np.float64),
        end_index=end_index,
        trace=trace,
    )


def extract_bell_instance_observables(
    snapshots: Sequence[SubstrateState],
    params: SubstrateParams,
    spacing: float | Sequence[float] = 1.0,
    times: Sequence[float] | None = None,
    contact: SourceContactEvent | None = None,
    local_radius_cells: float = 1.5,
    step_size: float | None = None,
    max_steps: int = 256,
    min_flux_norm: float = 1.0e-12,
    max_length: float | None = None,
) -> BellInstanceObservables:
    states = _coerce_snapshots(snapshots)
    if contact is None:
        contact = detect_source_contact(states, spacing=spacing, times=times)

    source = extract_source_observables(
        snapshots=states,
        params=params,
        spacing=spacing,
        contact=contact,
        times=times,
        local_radius_cells=local_radius_cells,
    )
    state = states[contact.snapshot_index]
    path_A = extract_path_observables(
        state=state,
        params=params,
        source=source,
        side="A",
        spacing=spacing,
        step_size=step_size,
        max_steps=max_steps,
        min_flux_norm=min_flux_norm,
        max_length=max_length,
    )
    path_B = extract_path_observables(
        state=state,
        params=params,
        source=source,
        side="B",
        spacing=spacing,
        step_size=step_size,
        max_steps=max_steps,
        min_flux_norm=min_flux_norm,
        max_length=max_length,
    )
    return BellInstanceObservables(source=source, path_A=path_A, path_B=path_B)


def _coerce_snapshots(snapshots: Sequence[SubstrateState]) -> list[SubstrateState]:
    states = list(snapshots)
    if not states:
        raise ValueError("At least one substrate snapshot is required.")
    for idx, state in enumerate(states):
        if not isinstance(state, SubstrateState):
            raise TypeError(f"snapshots[{idx}] is not a SubstrateState.")
    return states


def _resolve_times(states: Sequence[SubstrateState], times: Sequence[float] | None) -> Array:
    if times is not None:
        out = np.asarray(times, dtype=np.float64)
        if out.shape != (len(states),):
            raise ValueError(f"times must have shape ({len(states)},), got {out.shape}.")
        if not np.all(np.isfinite(out)):
            raise ValueError("times must be finite.")
        return out
    vals = []
    for idx, state in enumerate(states):
        if state.t is None:
            vals.append(float(idx))
        else:
            vals.append(float(state.t))
    return np.asarray(vals, dtype=np.float64)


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


def _cell_volume(spacing: float | Sequence[float], ndim: int) -> float:
    spacings = _normalize_spacing(spacing, ndim)
    return float(np.prod(spacings))


def _coordinate_grids(shape: tuple[int, ...], spacing: float | Sequence[float]) -> list[Array]:
    spacings = _normalize_spacing(spacing, len(shape))
    axes = [np.arange(n, dtype=np.float64) * h for n, h in zip(shape, spacings)]
    return np.meshgrid(*axes, indexing="ij")


def _weighted_barycenter(weights: Array, spacing: float | Sequence[float], eps: float) -> Array:
    total = float(np.sum(weights))
    if total <= eps:
        shape = weights.shape
        spacings = _normalize_spacing(spacing, len(shape))
        return np.asarray([(n - 1) * h / 2.0 for n, h in zip(shape, spacings)], dtype=np.float64)

    coords = _coordinate_grids(weights.shape, spacing)
    center = [float(np.sum(c * weights) / (total + eps)) for c in coords]
    return np.asarray(center, dtype=np.float64)


def _coords_to_index(
    coords: Sequence[float],
    spacing: float | Sequence[float],
    shape: tuple[int, ...],
) -> tuple[int, ...]:
    point = np.asarray(coords, dtype=np.float64)
    spacings = _normalize_spacing(spacing, len(shape))
    idx = []
    for x, h, n in zip(point, spacings, shape):
        i = int(np.rint(x / h))
        idx.append(int(np.clip(i, 0, n - 1)))
    return tuple(idx)


def _clip_point_to_bounds(point: Array, bounds: Array) -> Array:
    out = point.copy()
    for ax in range(point.shape[0]):
        out[ax] = np.clip(out[ax], bounds[ax, 0], bounds[ax, 1])
    return out


def _point_outside_bounds(point: Array, bounds: Array) -> bool:
    return bool(np.any(point < bounds[:, 0]) or np.any(point > bounds[:, 1]))


def _local_contact_weights(
    state: SubstrateState,
    center_coords: Sequence[float],
    spacing: float | Sequence[float],
    radius_cells: float,
    eps: float,
) -> Array:
    coords = _coordinate_grids(state.shape, spacing)
    center = np.asarray(center_coords, dtype=np.float64)
    spacings = _normalize_spacing(spacing, state.ndim)
    radius = float(radius_cells) * min(spacings)
    if radius <= 0.0:
        raise ValueError(f"radius_cells must be positive, got {radius_cells!r}.")

    dist2 = np.zeros(state.shape, dtype=np.float64)
    for c, xc in zip(coords, center):
        dist2 += (c - xc) ** 2
    gaussian = np.exp(-0.5 * dist2 / (radius * radius + eps))
    return (state.b1 * state.b2) * gaussian


def _weighted_mean(values: Array, weights: Array, eps: float) -> float:
    return float(np.sum(values * weights) / (np.sum(weights) + eps))


def _weighted_circular_mean(angles: Array, weights: Array, eps: float) -> float:
    z = np.sum(weights * np.exp(1j * angles))
    if abs(z) <= eps:
        return 0.0
    return float(np.angle(z))


def _sigma_norm_field(sigma: Array) -> Array:
    return np.sqrt(np.sum(np.square(sigma), axis=(0, 1)))


def _path_tangents(points: Array) -> Array:
    if points.shape[0] == 1:
        tangent = np.zeros(points.shape[1], dtype=np.float64)
        tangent[0] = 1.0
        return tangent[np.newaxis, :]

    diffs = np.diff(points, axis=0)
    tangents = []
    for i in range(points.shape[0]):
        if i == 0:
            vec = diffs[0]
        elif i == points.shape[0] - 1:
            vec = diffs[-1]
        else:
            vec = 0.5 * (diffs[i - 1] + diffs[i])
        norm = float(np.linalg.norm(vec))
        if norm <= 0.0:
            basis = np.zeros(points.shape[1], dtype=np.float64)
            basis[0] = 1.0
            tangents.append(basis)
        else:
            tangents.append(vec / norm)
    return np.asarray(tangents, dtype=np.float64)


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


def _normalize_vector_field(vector_field: Array, eps: float) -> Array:
    norm = np.sqrt(np.sum(np.square(vector_field), axis=0))
    return vector_field / (norm[np.newaxis, ...] + eps)


__all__ = [
    "SourceContactEvent",
    "SourceObservables",
    "PathTrace",
    "PathObservables",
    "BellInstanceObservables",
    "detect_source_contact",
    "extract_source_observables",
    "trace_flux_path",
    "extract_path_observables",
    "extract_bell_instance_observables",
]