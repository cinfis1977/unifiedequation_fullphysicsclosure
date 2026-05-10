from pathlib import Path
path = Path(r'c:\Dropbox\projects\new_master_equation_with_gauga_structure_test_git\.tmp_weak_batch_20260322\weak_full_closure_core_v1_DROPIN.py')
text = path.read_text(encoding='utf-8')
old = '''        dx_dL = substrate_rhs(L_grid_arr[i + 1], x, cfg, env)
        A_conn = connection_from_substrate(L_grid_arr[i + 1], x_state, dx_dL, cfg, energy_gev)
        H_total = k_of_E(energy_gev) * (H_vac + h_matter(cfg.matter, energy_gev)) + h_geo_from_substrate(energy_gev, L_grid_arr[i + 1], x_state, cfg) - A_conn
        gamma3, gamma8, tau3_raw, tau8_raw = memory_kernel_parameters_from_substrate(L_grid_arr[i + 1], x_state, cfg, energy_gev)
        tau3 = resolved_memory_time(tau3_raw, dL)
        tau8 = resolved_memory_time(tau8_raw, dL)
        if cfg.density_mode == "non_markovian_raw_operator_exact_history":
'''
new = '''        dx_dL = substrate_rhs(L_grid_arr[i + 1], x, cfg, env)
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
'''
if old not in text:
    raise SystemExit('loop start anchor not found')
text = text.replace(old, new, 1)
old2 = '''            current_coeff = _complex128(gamma_inst_mat.copy())
            if weights_mat.ndim == 3 and weights_mat.shape[0] > 0:
                current_coeff = current_coeff + _complex128(weights_mat[0])
            tail_term = np.zeros_like(rho, dtype=np.complex128)
'''
new2 = '''            current_coeff = _complex128(gamma_inst_mat.copy())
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
'''
if old2 not in text:
    raise SystemExit('raw exact branch anchor not found')
text = text.replace(old2, new2, 1)
path.write_text(text, encoding='utf-8')
print('patched')
