#!/usr/bin/env python3
"""Reproducible smoke for the strong exact transport engine v1."""

from __future__ import annotations

import json

from integration_artifacts.mastereq.strong_c1_eikonal_amplitude import EikonalC1Params, EikonalC1State
from integration_artifacts.mastereq.strong_exact_transport_engine_v1 import (
    bridge_snapshot_from_episode,
    build_transport_episode_from_state,
)


def main() -> int:
    pars = EikonalC1Params()
    state = EikonalC1State.initialize(pars)
    state.advance_to(3.0, pars)

    episode = build_transport_episode_from_state(state, pars, max_nodes=16)
    bridge = bridge_snapshot_from_episode(
        episode,
        sqrts_GeV=100.0,
        sqrts_ref_GeV=13000.0,
        s0_GeV2=pars.s0_GeV2,
        A_locked=-0.003,
    )

    out = {
        "n_local_states": len(episode.local_states),
        "n_local_steps": len(episode.local_steps),
        "trace_rho_final": float(episode.rho_history[-1].trace().real),
        "schedule_norm_max": float(abs(episode.schedule_operator).max()),
        "c1_abs": float(episode.c1_abs),
        "delta_geo": float(episode.delta_geo),
        "P_s_trace": float(episode.P_s.trace().real),
        "bridge_A_abs": float(abs(bridge.A_str)),
        "bridge_delta_t_eff": float(bridge.delta_t_eff),
        "bridge_gamma_eff": float(bridge.gamma_eff),
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
