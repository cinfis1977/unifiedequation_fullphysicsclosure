from pathlib import Path
import re
path = Path(r'c:\Dropbox\projects\new_master_equation_with_gauga_structure_test_git\.tmp_weak_batch_20260322\weak_clean_exact_bridge_v1.py')
text = path.read_text(encoding='utf-8')
text = text.replace(
    "        self._response_matrix_cache: dict[tuple[Any, ...], Array] = {}\n        self._corr_time_cache: dict[tuple[Any, ...], float] = {}\n",
    "        self._response_matrix_cache: dict[tuple[Any, ...], Array] = {}\n        self._corr_time_cache: dict[tuple[Any, ...], float] = {}\n        self._edge_quantities_cache: dict[tuple[Any, ...], tuple[list[RouteMode], Array, Array, Array, Array, Array]] = {}\n        self._response_base_cache: dict[tuple[Any, ...], tuple[Any, ...]] = {}\n",
    1,
)
text = text.replace(
    "    def _phase31(self, energy_gev: float) -> float:\n",
    "    def _state_cache_key(self, prefix: str, energy_gev: float, x: Any) -> tuple[Any, ...]:\n        return (\n            str(prefix),\n            str(self.geometry.channel),\n            str(self.geometry.channel_type),\n            bool(self.geometry.is_antinu),\n            float(energy_gev),\n            self._x_key(x),\n            str(self.transport_mode),\n            float(self.k_common_scale),\n            float(self.aux_v2_scale),\n        )\n\n    def _phase31(self, energy_gev: float) -> float:\n",
    1,
)
text = re.sub(
    r"    def _edge_quantities\(self, energy_gev: float, x: Any\) -> tuple\[list\[RouteMode\], Array, Array, Array, Array, Array\]:\n(?:.*?\n)*?    def _full_resolvent",
    '''    def _edge_quantities(self, energy_gev: float, x: Any) -> tuple[list[RouteMode], Array, Array, Array, Array, Array]:
        key = self._state_cache_key("edge_quantities", energy_gev, x)
        cached = self._edge_quantities_cache.get(key)
        if cached is not None:
            modes, R_E, Sigma_E, C_E, vecs, Sigma_w = cached
            return list(modes), R_E.copy(), Sigma_E.copy(), C_E.copy(), vecs.copy(), Sigma_w.copy()
        if str(self.geometry.channel_type) == "disappearance":
            modes, R_E, Sigma_E, C_dis, basis_dis, Sigma_ret, _, _ = self._disappearance_transport(energy_gev, x)
            out = (list(modes), R_E.copy(), Sigma_E.copy(), C_dis.copy(), basis_dis.copy(), Sigma_ret.copy())
            self._cache_set(self._edge_quantities_cache, key, out)
            modes_o, R_E_o, Sigma_E_o, C_dis_o, basis_dis_o, Sigma_ret_o = out
            return list(modes_o), R_E_o.copy(), Sigma_E_o.copy(), C_dis_o.copy(), basis_dis_o.copy(), Sigma_ret_o.copy()
        modes, kernel = self._quadratic_kernel(energy_gev, x)
        _, _, Sigma_E, R_E = self._dynamic_blocks(kernel)
        C_E = _hermitize(R_E.conj().T @ R_E)
        _, vecs = self._weak_basis(C_E)
        Sigma_w = _hermitize(vecs.conj().T @ Sigma_E @ vecs)
        out = (list(modes), R_E.copy(), Sigma_E.copy(), C_E.copy(), vecs.copy(), Sigma_w.copy())
        self._cache_set(self._edge_quantities_cache, key, out)
        modes_o, R_E_o, Sigma_E_o, C_E_o, vecs_o, Sigma_w_o = out
        return list(modes_o), R_E_o.copy(), Sigma_E_o.copy(), C_E_o.copy(), vecs_o.copy(), Sigma_w_o.copy()

    def _response_base(self, energy_gev: float, x: Any) -> tuple[Any, ...]:
        key = self._state_cache_key("response_base", energy_gev, x)
        cached = self._response_base_cache.get(key)
        if cached is not None:
            return cached
        if str(self.geometry.channel_type) == "disappearance":
            modes0, kernel0 = self._quadratic_kernel(energy_gev, x)
            _, _, Sigma_E, R_E = self._dynamic_blocks(kernel0)
            C_E = _hermitize(R_E.conj().T @ R_E)
            _, basis_w = self._weak_basis(C_E)
            Pi_ret = self._return_selector(modes0, kernel0, energy_gev)
            T_ret_B = _hermitize(R_E @ Pi_ret @ Sigma_E @ R_E)
            C_dis = _hermitize(T_ret_B.conj().T @ T_ret_B)
            _, basis0 = self._weak_basis(C_dis, basis_ref=basis_w)
            out = (list(modes0), kernel0, Sigma_E.copy(), R_E.copy(), basis0.copy())
        else:
            modes0, kernel0 = self._quadratic_kernel(energy_gev, x)
            _, _, Sigma_E, R_E = self._dynamic_blocks(kernel0)
            C_E = _hermitize(R_E.conj().T @ R_E)
            _, basis0 = self._weak_basis(C_E)
            out = (list(modes0), kernel0, Sigma_E.copy(), R_E.copy(), basis0.copy())
        self._cache_set(self._response_base_cache, key, out)
        return out

    def _full_resolvent''',
    text,
    count=1,
    flags=re.DOTALL,
)
text = re.sub(
    r"    def _kernel_jacobian_analytic\(\n        self,\n        energy_gev: float,\n        x: Any,\n        shift: str,\n    \) -> tuple\[list\[RouteMode\], MicroscopicQuadraticKernel, MicroscopicQuadraticKernelDifferential\]:\n(?:.*?\n)*?    def _dynamic_block_derivatives",
    '''    def _kernel_jacobian_analytic(
        self,
        energy_gev: float,
        x: Any,
        shift: str,
    ) -> tuple[list[RouteMode], MicroscopicQuadraticKernel, MicroscopicQuadraticKernelDifferential]:
        key = (
            "kernel_jac",
            str(self.geometry.channel),
            str(self.geometry.channel_type),
            bool(self.geometry.is_antinu),
            float(energy_gev),
            self._x_key(x),
            str(shift),
            str(self.transport_mode),
            float(self.k_common_scale),
            float(self.aux_v2_scale),
        )
        cached = self._kernel_jacobian_cache.get(key)
        if cached is not None:
            modes_cached, kernel_cached, dkernel_cached = cached
            return list(modes_cached), kernel_cached, dkernel_cached
        response_base = self._response_base(energy_gev, x)
        modes0 = list(response_base[0])
        kernel0 = response_base[1]
        weights = _f64([m.weight for m in modes0])
        delays = _f64([m.delay for m in modes0])
        locks = np.clip(_f64([m.lock for m in modes0]), 0.0, 1.2)
        gates = _f64([m.gate_phase for m in modes0])
        holos = _f64([m.holo_phase for m in modes0])
        orient = _f64([m.orientation for m in modes0])

        d_delays = np.zeros_like(delays, dtype=float)
        d_locks = np.zeros_like(locks, dtype=float)
        d_gates = np.zeros_like(gates, dtype=float)
        d_holos = np.zeros_like(holos, dtype=float)
        if shift == "delta":
            d_delays = self._shift_primitive_derivative(delays, shift, orient)
        elif shift == "lambda":
            d_locks = self._shift_primitive_derivative(locks, shift, orient)
        elif shift == "phi_gate":
            d_gates = self._shift_primitive_derivative(gates, shift, orient)
        elif shift in {"omega_even", "omega_odd"}:
            d_holos = self._shift_primitive_derivative(holos, shift, orient)

        phase_amp = math.tanh(max(self._phase31(energy_gev), 0.0))
        band_scale = self._energy_resonance_scale(energy_gev)
        geom_scale = float(max(phase_amp, 0.0)) * band_scale
        aux_scale = self._auxiliary_hybrid_scale(energy_gev, x)
        sheet_scale = self._auxiliary_sheet_scale(energy_gev, x)
        width = float(self.geometry.frac_width)
        dblocks = build_complete_full_graph_primitive_source_term_family_hsub_block_differentials(
            mu_w=self.mu_w,
            channel_type=str(self.geometry.channel_type),
            phase_amp=float(phase_amp),
            weights=weights,
            delays=delays,
            locks=locks,
            gates=gates,
            holos=holos,
            orient=orient,
            d_delays=d_delays,
            d_locks=d_locks,
            d_gates=d_gates,
            d_holos=d_holos,
            geom_scale=geom_scale,
            aux_scale=aux_scale,
            sheet_scale=sheet_scale,
            width=width,
            k_common_scale=self.k_common_scale,
        )

        dk = MicroscopicQuadraticKernelDifferential(
            M_E=dblocks.M_E,
            M_Q=dblocks.M_Q,
            Gamma_E=dblocks.Gamma_E,
            Gamma_Q=dblocks.Gamma_Q,
            B_E=dblocks.B_E,
            B_Q=dblocks.B_Q,
            K_EE=dblocks.K_EE,
            K_QQ=dblocks.K_QQ,
            K_EQ=dblocks.K_EQ,
        )
        out = (modes0, kernel0, dk)
        self._cache_set(self._kernel_jacobian_cache, key, out)
        return list(out[0]), out[1], out[2]

    def _dynamic_block_derivatives''',
    text,
    count=1,
    flags=re.DOTALL,
)
text = re.sub(
    r"    def _response_matrix\(self, energy_gev: float, x: Any, shift: str\) -> Array:\n(?:.*?\n)*?    def _correlation_time",
    '''    def _response_matrix(self, energy_gev: float, x: Any, shift: str) -> Array:
        key = ("response", str(self.geometry.channel), str(self.geometry.channel_type), bool(self.geometry.is_antinu), float(energy_gev), self._x_key(x), str(shift), str(self.transport_mode))
        cached = self._response_matrix_cache.get(key)
        if cached is not None:
            return cached.copy()
        response_base = self._response_base(energy_gev, x)
        if str(self.geometry.channel_type) == "disappearance":
            modes0, kernel0, dkernel = self._kernel_jacobian_analytic(energy_gev, x, shift)
            Sigma_E = response_base[2]
            R_E = response_base[3]
            basis0 = response_base[4]
            _, _, _Sigma_E_dyn, _R_E_dyn, dSigma_E, dR_E = self._dynamic_block_derivatives(kernel0, dkernel)
            Pi_ret, dPi_ret = self._return_selector_derivative(modes0, kernel0, dkernel, energy_gev, shift)
            dT_ret_B = (
                dR_E @ Pi_ret @ Sigma_E @ R_E
                + R_E @ dPi_ret @ Sigma_E @ R_E
                + R_E @ Pi_ret @ dSigma_E @ R_E
                + R_E @ Pi_ret @ Sigma_E @ dR_E
            )
            out = _hermitize(basis0.conj().T @ dT_ret_B @ basis0)
        else:
            _, kernel0, dkernel = self._kernel_jacobian_analytic(energy_gev, x, shift)
            basis0 = response_base[4]
            _, _, _, _R_E, dSigma_E, _dR_E = self._dynamic_block_derivatives(kernel0, dkernel)
            out = _hermitize(basis0.conj().T @ dSigma_E @ basis0)
        self._cache_set(self._response_matrix_cache, key, out.copy())
        return out

    def _correlation_time''',
    text,
    count=1,
    flags=re.DOTALL,
)
path.write_text(text, encoding='utf-8')
print('patched')
