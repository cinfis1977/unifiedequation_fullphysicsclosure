from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any

import numpy as np


@dataclass(frozen=True)
class CleanChannelGeometry:
    channel: str
    channel_type: str
    baseline_km: float
    is_antinu: bool
    mean_E: float
    std_E: float
    frac_width: float
    support_lo: float
    support_hi: float


@dataclass(frozen=True)
class RouteMode:
    name: str
    weight: float
    delay: float
    lock: float
    gate_phase: float
    holo_phase: float
    orientation: float


def _clip(x: float, lo: float, hi: float) -> float:
    return float(min(max(float(x), float(lo)), float(hi)))


def channel_geometry_from_pack(pack: dict[str, Any], channel: dict[str, Any]) -> CleanChannelGeometry:
    bins = channel["bins"]
    E_lo = np.asarray(bins["E_lo"], dtype=float)
    E_hi = np.asarray(bins["E_hi"], dtype=float)
    E_ctr = np.asarray(bins["E_ctr"], dtype=float)
    if E_ctr.size < 1:
        raise ValueError(f"{channel.get('name', '?')}: missing bin energy grid")

    mean_E = float(np.mean(E_ctr))
    std_E = float(np.std(E_ctr))
    frac_width = std_E / mean_E if mean_E > 0.0 else 0.0
    baseline_km = float(channel.get("baseline_km", pack.get("meta", {}).get("baseline_km", 0.0)))
    return CleanChannelGeometry(
        channel=str(channel["name"]),
        channel_type=str(channel["type"]),
        baseline_km=baseline_km,
        is_antinu=bool(channel.get("is_antinu", False)),
        mean_E=mean_E,
        std_E=std_E,
        frac_width=float(frac_width),
        support_lo=float(np.min(E_lo)),
        support_hi=float(np.max(E_hi)),
    )


def topology_for_channel(
    *,
    channel_type: str,
    is_antinu: bool,
    phase_amp: float,
    frac_width: float,
) -> list[RouteMode]:
    anti_sign = -1.0 if bool(is_antinu) else 1.0
    width = max(float(frac_width), 0.0)

    if str(channel_type) == "appearance":
        weights = np.asarray([0.26, 0.18, 0.16, 0.14, 0.14, 0.12], dtype=float)
        delays = np.asarray(
            [
                -0.11 * phase_amp * (0.60 + 0.60 * width),
                -0.04 * phase_amp * (0.50 + 0.45 * width),
                +0.01 * phase_amp * (0.30 + 0.20 * width),
                +0.06 * phase_amp * (0.35 + 0.35 * width),
                +0.13 * phase_amp * (0.45 + 0.70 * width),
                +0.09 * phase_amp * (0.35 + 0.55 * width),
            ],
            dtype=float,
        )
        locks = np.asarray([0.92, 0.88, 0.80, 0.74, 0.62, 0.70], dtype=float)
        gates = np.asarray([0.070, 0.034, 0.012, 0.022, 0.100, 0.058], dtype=float)
        holos = np.asarray([0.030, 0.016, 0.004, -0.010, -0.026, -0.018], dtype=float)
    else:
        weights = np.asarray([0.16, 0.14, 0.24, 0.12, 0.22, 0.12], dtype=float)
        delays = np.asarray(
            [
                -0.24 * phase_amp * (0.55 + 0.50 * width),
                -0.10 * phase_amp * (0.45 + 0.35 * width),
                +0.03 * phase_amp * (0.25 + 0.20 * width),
                +0.09 * phase_amp * (0.30 + 0.35 * width),
                +0.26 * phase_amp * (0.45 + 0.80 * width),
                +0.18 * phase_amp * (0.40 + 0.65 * width),
            ],
            dtype=float,
        )
        locks = np.asarray([0.89, 0.83, 0.76, 0.68, 0.58, 0.65], dtype=float)
        gates = np.asarray([0.185, 0.110, 0.055, 0.095, 0.215, 0.155], dtype=float)
        holos = np.asarray([0.205, 0.118, 0.048, -0.028, -0.172, -0.096], dtype=float)

    weights = weights / np.sum(weights)
    # High-energy weak geometry must decouple as the oscillation phase shrinks.
    # Delays already carry phase_amp; gate and holonomy phases must do the same.
    geom_scale = float(max(phase_amp, 0.0))
    gates = anti_sign * geom_scale * gates
    holos = anti_sign * geom_scale * holos
    orientations = np.asarray([+1.0, +0.55, 0.0, -0.25, -1.0, -0.60], dtype=float)
    names = [
        "edge_coherent",
        "edge_shear",
        "mixed_bridge",
        "relay_loop",
        "bulk_return",
        "lock_memory",
    ]

    return [
        RouteMode(
            name=str(names[i]),
            weight=float(weights[i]),
            delay=float(delays[i]),
            lock=float(_clip(locks[i], 0.0, 1.1)),
            gate_phase=float(gates[i]),
            holo_phase=float(holos[i]),
            orientation=float(orientations[i]),
        )
        for i in range(len(names))
    ]


__all__ = [
    "CleanChannelGeometry",
    "RouteMode",
    "channel_geometry_from_pack",
    "topology_for_channel",
]
