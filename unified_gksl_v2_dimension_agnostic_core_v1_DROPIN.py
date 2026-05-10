from __future__ import annotations

"""
Dimension-agnostic Unified GKSL v2 core.

Honesty notes:
- This file is a generic finite-dimensional GKSL host.
- It does NOT by itself make any sector physically correct.
- It replaces the 2x2/two-flavor assumptions of the uploaded unified_gksl.py
  with a dimension-agnostic evolution engine.
- Sector physics must still be supplied by adapters.
"""

from dataclasses import dataclass
from typing import Any, Callable, Dict, List, Mapping, MutableMapping, Optional

import numpy as np

EPS = 1e-12

HamiltonianFn = Callable[[float, Mapping[str, Any]], np.ndarray]
DissipatorFn = Callable[[float, np.ndarray, Mapping[str, Any]], np.ndarray]
ObservableFn = Callable[..., Any]
InitialStateFn = Callable[[Mapping[str, Any]], np.ndarray]


@dataclass
class StateAudit:
    trace_real: float
    trace_imag: float
    trace_error: float
    min_eigenvalue: float
    max_eigenvalue: float
    hermiticity_error: float
    purity: float


@dataclass
class EvolutionConfig:
    n_steps: int = 400
    project_positive_every: int = 0
    renormalize_trace_every: int = 1
    store_trajectory: bool = False
    positivity_floor: float = 0.0


class UnifiedGKSLv2:
    def __init__(
        self,
        dim: int,
        *,
        evolution_variable: str = "u",
        rho0: Optional[np.ndarray] = None,
        rho0_fn: Optional[InitialStateFn] = None,
    ) -> None:
        if dim <= 0:
            raise ValueError("dim must be positive")
        if rho0 is not None and rho0_fn is not None:
            raise ValueError("Provide either rho0 or rho0_fn, not both")
        self.dim = int(dim)
        self.evolution_variable = str(evolution_variable)
        self._rho0 = None if rho0 is None else self._validate_matrix(rho0, "rho0")
        self._rho0_fn = rho0_fn
        self.h_terms: List[HamiltonianFn] = []
        self.d_terms: List[DissipatorFn] = []
        self.final_observables: Dict[str, ObservableFn] = {}
        self.trajectory_observables: Dict[str, ObservableFn] = {}
        self.metadata: Dict[str, Any] = {}

    # ------------------------------------------------------------------
    # Registration API
    # ------------------------------------------------------------------
    def add_hamiltonian_term(self, fn: HamiltonianFn) -> None:
        self.h_terms.append(fn)

    def add_dissipator_term(self, fn: DissipatorFn) -> None:
        self.d_terms.append(fn)

    def add_final_observable(self, name: str, fn: ObservableFn) -> None:
        self.final_observables[str(name)] = fn

    def add_trajectory_observable(self, name: str, fn: ObservableFn) -> None:
        self.trajectory_observables[str(name)] = fn

    def set_metadata(self, **kwargs: Any) -> None:
        self.metadata.update(kwargs)

    # ------------------------------------------------------------------
    # Linear algebra helpers
    # ------------------------------------------------------------------
    def _validate_matrix(self, a: np.ndarray, name: str) -> np.ndarray:
        arr = np.asarray(a, dtype=complex)
        if arr.shape != (self.dim, self.dim):
            raise ValueError(f"{name} must have shape {(self.dim, self.dim)}, got {arr.shape}")
        return arr

    @staticmethod
    def _hermitize(rho: np.ndarray) -> np.ndarray:
        return 0.5 * (rho + rho.conj().T)

    @staticmethod
    def _commutator(a: np.ndarray, b: np.ndarray) -> np.ndarray:
        return a @ b - b @ a

    @staticmethod
    def _normalize_trace(rho: np.ndarray) -> np.ndarray:
        tr = np.trace(rho)
        if abs(tr) < EPS:
            dim = rho.shape[0]
            return np.eye(dim, dtype=complex) / float(dim)
        return rho / tr

    def _positivity_project(self, rho: np.ndarray, floor: float = 0.0) -> np.ndarray:
        rho_h = self._hermitize(rho)
        vals, vecs = np.linalg.eigh(rho_h)
        vals = np.clip(vals.real, floor, None)
        if float(np.sum(vals)) < EPS:
            out = np.eye(self.dim, dtype=complex) / float(self.dim)
        else:
            out = (vecs * vals) @ vecs.conj().T
            out = self._normalize_trace(out)
        return self._hermitize(out)

    def state_audit(self, rho: np.ndarray) -> StateAudit:
        rho_h = self._hermitize(rho)
        vals = np.linalg.eigvalsh(rho_h)
        tr = np.trace(rho)
        purity = np.real(np.trace(rho_h @ rho_h))
        return StateAudit(
            trace_real=float(np.real(tr)),
            trace_imag=float(np.imag(tr)),
            trace_error=float(abs(tr - 1.0)),
            min_eigenvalue=float(np.min(vals.real)),
            max_eigenvalue=float(np.max(vals.real)),
            hermiticity_error=float(np.max(np.abs(rho - rho.conj().T))),
            purity=float(purity),
        )

    # ------------------------------------------------------------------
    # Model assembly
    # ------------------------------------------------------------------
    def initial_state(self, ctx: Optional[Mapping[str, Any]] = None) -> np.ndarray:
        ctx = {} if ctx is None else ctx
        if self._rho0_fn is not None:
            rho0 = np.asarray(self._rho0_fn(ctx), dtype=complex)
            return self._validate_matrix(rho0, "rho0_fn(ctx)")
        if self._rho0 is not None:
            return np.array(self._rho0, dtype=complex, copy=True)
        raise ValueError("No initial state configured")

    def H(self, u: float, ctx: Mapping[str, Any]) -> np.ndarray:
        Htot = np.zeros((self.dim, self.dim), dtype=complex)
        for fn in self.h_terms:
            part = np.asarray(fn(u, ctx), dtype=complex)
            Htot += self._validate_matrix(part, "Hamiltonian term")
        return self._hermitize(Htot)

    def D(self, u: float, rho: np.ndarray, ctx: Mapping[str, Any]) -> np.ndarray:
        Dtot = np.zeros((self.dim, self.dim), dtype=complex)
        for fn in self.d_terms:
            part = np.asarray(fn(u, rho, ctx), dtype=complex)
            Dtot += self._validate_matrix(part, "Dissipator term")
        return Dtot

    def generator(self, u: float, rho: np.ndarray, ctx: Mapping[str, Any]) -> np.ndarray:
        Htot = self.H(u, ctx)
        return -1j * self._commutator(Htot, rho) + self.D(u, rho, ctx)

    # ------------------------------------------------------------------
    # Integrator
    # ------------------------------------------------------------------
    def evolve(
        self,
        u0: float,
        u1: float,
        *,
        ctx: Optional[MutableMapping[str, Any]] = None,
        config: Optional[EvolutionConfig] = None,
        rho0_override: Optional[np.ndarray] = None,
    ) -> Dict[str, Any]:
        ctx_map: MutableMapping[str, Any] = {} if ctx is None else dict(ctx)
        cfg = EvolutionConfig() if config is None else config
        if cfg.n_steps <= 0:
            raise ValueError("n_steps must be positive")

        rho = self.initial_state(ctx_map) if rho0_override is None else self._validate_matrix(rho0_override, "rho0_override")
        rho = self._hermitize(rho)
        rho = self._normalize_trace(rho)

        du = float(u1 - u0) / float(cfg.n_steps)
        trajectory: List[Dict[str, Any]] = []

        def maybe_store(step: int, u: float, state: np.ndarray) -> None:
            if not cfg.store_trajectory:
                return
            audit = self.state_audit(state)
            trajectory.append(
                {
                    "step": int(step),
                    self.evolution_variable: float(u),
                    "audit": audit.__dict__,
                    "rho": state.tolist(),
                }
            )

        maybe_store(0, float(u0), rho)

        for step in range(1, cfg.n_steps + 1):
            u = float(u0 + (step - 1) * du)
            k1 = self.generator(u, rho, ctx_map)
            k2 = self.generator(u + 0.5 * du, rho + 0.5 * du * k1, ctx_map)
            k3 = self.generator(u + 0.5 * du, rho + 0.5 * du * k2, ctx_map)
            k4 = self.generator(u + du, rho + du * k3, ctx_map)
            rho = rho + (du / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            rho = self._hermitize(rho)
            if cfg.renormalize_trace_every > 0 and step % cfg.renormalize_trace_every == 0:
                rho = self._normalize_trace(rho)
            if cfg.project_positive_every > 0 and step % cfg.project_positive_every == 0:
                rho = self._positivity_project(rho, floor=cfg.positivity_floor)
            maybe_store(step, float(u + du), rho)

        final_audit = self.state_audit(rho)
        outputs: Dict[str, Any] = {
            "engine": "UnifiedGKSLv2",
            "dimension": int(self.dim),
            "evolution_variable": self.evolution_variable,
            "u0": float(u0),
            "u1": float(u1),
            "config": {
                "n_steps": int(cfg.n_steps),
                "project_positive_every": int(cfg.project_positive_every),
                "renormalize_trace_every": int(cfg.renormalize_trace_every),
                "store_trajectory": bool(cfg.store_trajectory),
                "positivity_floor": float(cfg.positivity_floor),
            },
            "metadata": dict(self.metadata),
            "final_audit": final_audit.__dict__,
            "rho_final": rho.tolist(),
        }

        final_obs: Dict[str, Any] = {}
        for name, fn in self.final_observables.items():
            final_obs[name] = fn(rho, ctx_map)
        if final_obs:
            outputs["final_observables"] = final_obs

        if cfg.store_trajectory:
            outputs["trajectory"] = trajectory
            traj_obs: Dict[str, Any] = {}
            for name, fn in self.trajectory_observables.items():
                traj_obs[name] = fn(trajectory, ctx_map)
            if traj_obs:
                outputs["trajectory_observables"] = traj_obs

        return outputs


__all__ = [
    "UnifiedGKSLv2",
    "EvolutionConfig",
    "StateAudit",
    "HamiltonianFn",
    "DissipatorFn",
    "ObservableFn",
    "InitialStateFn",
]
