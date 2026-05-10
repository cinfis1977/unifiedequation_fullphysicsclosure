from __future__ import annotations

from pathlib import Path
from typing import Iterable

from weak_route_free_energy_frame_runtime_v1 import (
    RouteFreeEnergyFrameChannel,
    RouteFreeEnergyFrameRuntimeResult,
    fixed_energy_frame_edge_ops,
    propagate_route_free_energy_frame_runtime,
    pure_energy_frame_flavor_density,
    route_free_energy_frame_runtime_summary,
)
from weak_route_free_intrinsic_substrate_dynamics_v1 import (
    RouteFreeIntrinsicSubstrateParams,
    intrinsic_substrate_rhs,
)

ACTIVE_THEOREM_MODULES: tuple[str, ...] = (
    "weak_route_free_kernel_core_v1.py",
    "weak_route_free_exact_history_kernel_v1.py",
    "weak_route_free_cp_dilation_v1.py",
    "weak_route_free_response_noise_split_v1.py",
    "weak_route_free_physical_q_covariance_v1.py",
    "weak_route_free_energy_frame_cp_helpers_v1.py",
    "weak_route_free_energy_frame_cp_v1.py",
    "weak_route_free_energy_frame_auxiliary_reproduction_v1.py",
    "weak_route_free_energy_frame_enlarged_cp_dynamics_v1.py",
    "weak_route_free_energy_frame_runtime_v1.py",
    "weak_route_free_intrinsic_substrate_dynamics_v1.py",
)

FORBIDDEN_ACTIVE_SYMBOLS: tuple[str, ...] = (
    "weak_clean_",
    "weak_route_free_bridge_adapter",
    "weak_route_free_enlarged_cp_dynamics_v1",
    "weak_route_free_nonautonomous_propagator",
    "RouteFreeWeakBridgeAdapter",
    "RouteFreeBridgeState",
    "RouteFreeRuntimePoint",
    "route_free_bridge_state",
    "CleanChannelGeometry",
    "RouteMode",
    "_appearance_transport_map",
    "_conversion_selector",
    "h_geo_from_edge_covariance",
    "lindblad_family_from_edge_covariance",
    "appearance_transport(",
    "disappearance_transport(",
    "state.h_geo",
    "benchmark",
    "anchor",
    "suppressor",
)


def active_theorem_module_paths(root: Path | str | None = None) -> tuple[Path, ...]:
    base = Path.cwd() if root is None else Path(root)
    return tuple(base / name for name in ACTIVE_THEOREM_MODULES)


def active_theorem_path_residue_report(
    root: Path | str | None = None,
    *,
    forbidden_symbols: Iterable[str] = FORBIDDEN_ACTIVE_SYMBOLS,
) -> dict[str, object]:
    symbols = tuple(str(symbol) for symbol in forbidden_symbols)
    findings: list[dict[str, object]] = []
    for path in active_theorem_module_paths(root):
        text = path.read_text(encoding="utf-8")
        for lineno, line in enumerate(text.splitlines(), start=1):
            for symbol in symbols:
                if symbol in line:
                    findings.append(
                        {
                            "path": path.name,
                            "line": int(lineno),
                            "symbol": symbol,
                            "text": line.strip(),
                        }
                    )
    return {
        "active_module_count": len(ACTIVE_THEOREM_MODULES),
        "forbidden_symbol_count": len(symbols),
        "finding_count": len(findings),
        "findings": findings,
    }


def assert_active_theorem_path_clean(root: Path | str | None = None) -> dict[str, object]:
    report = active_theorem_path_residue_report(root)
    if int(report["finding_count"]) != 0:
        raise RuntimeError(f"active theorem path has legacy residue: {report['findings']}")
    return report


def propagate_intrinsic_route_free_energy_frame_runtime(
    *,
    energy_gev,
    L_grid,
    channel: RouteFreeEnergyFrameChannel,
    mu_w: float,
    rho0,
    x0,
    h_sm_fn,
    substrate_params: RouteFreeIntrinsicSubstrateParams | None = None,
) -> RouteFreeEnergyFrameRuntimeResult:
    params = RouteFreeIntrinsicSubstrateParams() if substrate_params is None else substrate_params

    def substrate_rhs(L, x):
        return intrinsic_substrate_rhs(float(L), x, params)

    return propagate_route_free_energy_frame_runtime(
        energy_gev=float(energy_gev),
        L_grid=L_grid,
        channel=channel,
        mu_w=float(mu_w),
        rho0=rho0,
        x0=x0,
        substrate_rhs=substrate_rhs,
        h_sm_fn=h_sm_fn,
    )


__all__ = [
    "ACTIVE_THEOREM_MODULES",
    "FORBIDDEN_ACTIVE_SYMBOLS",
    "RouteFreeEnergyFrameChannel",
    "RouteFreeEnergyFrameRuntimeResult",
    "RouteFreeIntrinsicSubstrateParams",
    "active_theorem_module_paths",
    "active_theorem_path_residue_report",
    "assert_active_theorem_path_clean",
    "fixed_energy_frame_edge_ops",
    "intrinsic_substrate_rhs",
    "propagate_intrinsic_route_free_energy_frame_runtime",
    "propagate_route_free_energy_frame_runtime",
    "pure_energy_frame_flavor_density",
    "route_free_energy_frame_runtime_summary",
]
