from __future__ import annotations

import json
from pathlib import Path

import numpy as np

import weak_route_free_kernel_v1 as rf


def herm_err(a: np.ndarray) -> float:
    return float(np.linalg.norm(a - a.conj().T))


def skew_err(a: np.ndarray) -> float:
    return float(np.linalg.norm(a + a.conj().T))


def min_eig_herm(a: np.ndarray) -> float:
    h = 0.5 * (a + a.conj().T)
    return float(np.min(np.linalg.eigvalsh(h)).real)


def proj_err(p: np.ndarray) -> float:
    return float(np.linalg.norm(p @ p - p))


def main() -> None:
    h_sm = np.asarray(
        [
            [0.20, 0.03 + 0.02j, -0.01 + 0.015j],
            [0.03 - 0.02j, -0.06, 0.025 - 0.012j],
            [-0.01 - 0.015j, 0.025 + 0.012j, -0.14],
        ],
        dtype=np.complex128,
    )
    x = np.asarray([0.08, -0.03, 0.4, -0.2, 0.92], dtype=float)
    dx = np.asarray([0.01, -0.02, 0.03, -0.04, 0.05], dtype=float)
    kernel = rf.build_route_free_kernel(h_sm=h_sm, x=x, dx_dL=dx, mu_w=2.5e-3, omega=0.45)
    t_app, c_app = rf.appearance_transport(kernel, 1, 0)
    t_dis, c_dis = rf.disappearance_transport(kernel, 1)
    h_app = rf.h_geo_from_edge_covariance(c_app, energy_gev=2.25)
    h_dis = rf.h_geo_from_edge_covariance(c_dis, energy_gev=2.25)
    rates_app, ops_app = rf.lindblad_family_from_edge_covariance(c_app)
    rates_dis, ops_dis = rf.lindblad_family_from_edge_covariance(c_dis)
    p_app = rf.appearance_projector(1, 0)
    p_dis = rf.disappearance_projector(1)
    out = {
        "projectors": {
            "appearance_idempotency_error": proj_err(p_app),
            "disappearance_idempotency_error": proj_err(p_dis),
            "appearance_hermiticity_error": herm_err(p_app),
            "disappearance_hermiticity_error": herm_err(p_dis),
        },
        "kernel_shapes": {
            "M_E": list(kernel.M_E.shape),
            "M_Q": list(kernel.M_Q.shape),
            "K_EQ": list(kernel.K_EQ.shape),
            "Sigma_E": list(kernel.Sigma_E.shape),
            "R_E": list(kernel.R_E.shape),
        },
        "hermitian_forms": {
            "M_E_error": herm_err(kernel.M_E),
            "M_Q_error": herm_err(kernel.M_Q),
            "K_EE_error": herm_err(kernel.K_EE),
            "K_QQ_error": herm_err(kernel.K_QQ),
            "Gamma_E_error": herm_err(kernel.Gamma_E),
            "Gamma_Q_error": herm_err(kernel.Gamma_Q),
            "Sigma_E_error": herm_err(kernel.Sigma_E),
            "C_app_error": herm_err(c_app),
            "C_dis_error": herm_err(c_dis),
        },
        "positive_forms": {
            "M_E_min_eig": min_eig_herm(kernel.M_E),
            "M_Q_min_eig": min_eig_herm(kernel.M_Q),
            "K_EE_min_eig": min_eig_herm(kernel.K_EE),
            "K_QQ_min_eig": min_eig_herm(kernel.K_QQ),
            "Gamma_E_min_eig": min_eig_herm(kernel.Gamma_E),
            "Gamma_Q_min_eig": min_eig_herm(kernel.Gamma_Q),
            "C_app_min_eig": min_eig_herm(c_app),
            "C_dis_min_eig": min_eig_herm(c_dis),
        },
        "skew_forms": {
            "B_E_skew_error": skew_err(kernel.B_E),
            "B_Q_skew_error": skew_err(kernel.B_Q),
        },
        "transport_norms": {
            "T_app_norm": float(np.linalg.norm(t_app)),
            "T_dis_norm": float(np.linalg.norm(t_dis)),
            "C_x_norm": float(np.linalg.norm(kernel.C_x)),
        },
        "fixed_flavor_pullback": {
            "H_app_hermiticity_error": herm_err(h_app),
            "H_dis_hermiticity_error": herm_err(h_dis),
            "H_app_trace_abs": float(abs(np.trace(h_app))),
            "H_dis_trace_abs": float(abs(np.trace(h_dis))),
            "H_app_norm": float(np.linalg.norm(h_app)),
            "H_dis_norm": float(np.linalg.norm(h_dis)),
            "app_lindblad_count": len(ops_app),
            "dis_lindblad_count": len(ops_dis),
            "app_rate_min": float(min(rates_app)) if rates_app else 0.0,
            "dis_rate_min": float(min(rates_dis)) if rates_dis else 0.0,
            "app_op_norms": [float(np.linalg.norm(op)) for op in ops_app],
            "dis_op_norms": [float(np.linalg.norm(op)) for op in ops_dis],
        },
    }
    out_path = Path("out/weak_batch17_eval_20260401/route_free_kernel_invariant_probe.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"WROTE {out_path.resolve()}")


if __name__ == "__main__":
    main()
