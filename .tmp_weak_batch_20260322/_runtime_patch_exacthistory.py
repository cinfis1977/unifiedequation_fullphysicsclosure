from pathlib import Path
path = Path(r'c:\Dropbox\projects\new_master_equation_with_gauga_structure_test_git\.tmp_weak_batch_20260322\weak_clean_exact_bridge_v1.py')
text = path.read_text(encoding='utf-8')
old = '        self._edge_quantities_cache: dict[tuple[Any, ...], tuple[list[RouteMode], Array, Array, Array, Array, Array]] = {}\n        self._response_base_cache: dict[tuple[Any, ...], tuple[Any, ...]] = {}\n'
new = '        self._edge_quantities_cache: dict[tuple[Any, ...], tuple[list[RouteMode], Array, Array, Array, Array, Array]] = {}\n        self._response_base_cache: dict[tuple[Any, ...], tuple[Any, ...]] = {}\n        self._raw_exact_history_cache: dict[tuple[Any, ...], tuple[int, Array, Array, tuple[Array, ...]]] = {}\n'
if old not in text:
    raise SystemExit('cache insertion anchor not found')
text = text.replace(old, new, 1)
old2 = '''    def memory_raw_operator_exact_history(
        self,
        L_km: float,
        x: Any,
        dL: float,
        max_lags: int,
    ) -> tuple[Array, Array, tuple[Array, ...]]:
        entries = self._raw_memory_operator_exact_family(L_km, x)
        dL = max(float(dL), 1.0e-12)
        lag_count = max(int(max_lags), 0) + 1
        n_mode = len(entries)
        gamma_inst = np.zeros((n_mode, n_mode), dtype=np.complex128)
        weights = np.zeros((lag_count, n_mode, n_mode), dtype=np.complex128)
        for n in range(lag_count):
            t_lo = float(n) * dL
            t_hi = float(n + 1) * dL
            weights[n] = self._raw_operator_exact_history_bin_integral(entries, t_lo, t_hi)
        return gamma_inst, _c128(weights), tuple(_c128(entry.op) for entry in entries)
'''
new2 = '''    def memory_raw_operator_exact_history(
        self,
        L_km: float,
        x: Any,
        dL: float,
        max_lags: int,
    ) -> tuple[Array, Array, tuple[Array, ...]]:
        dL = max(float(dL), 1.0e-12)
        lag_count = max(int(max_lags), 0) + 1
        key = (
            "raw_exact_history",
            str(self.geometry.channel),
            str(self.geometry.channel_type),
            bool(self.geometry.is_antinu),
            float(L_km),
            self._x_key(x),
            float(dL),
            str(self.transport_mode),
            float(self.k_common_scale),
            float(self.aux_v2_scale),
        )
        cached = self._raw_exact_history_cache.get(key)
        if cached is not None:
            cached_max, gamma_inst_cached, weights_cached, ops_cached = cached
            if int(cached_max) >= int(max_lags):
                return _c128(gamma_inst_cached), _c128(weights_cached[:lag_count]), tuple(_c128(op) for op in ops_cached)
        entries = self._raw_memory_operator_exact_family(L_km, x)
        n_mode = len(entries)
        gamma_inst = np.zeros((n_mode, n_mode), dtype=np.complex128)
        weights = np.zeros((lag_count, n_mode, n_mode), dtype=np.complex128)
        for n in range(lag_count):
            t_lo = float(n) * dL
            t_hi = float(n + 1) * dL
            weights[n] = self._raw_operator_exact_history_bin_integral(entries, t_lo, t_hi)
        ops = tuple(_c128(entry.op) for entry in entries)
        self._cache_set(self._raw_exact_history_cache, key, (int(max_lags), _c128(gamma_inst), _c128(weights), ops))
        return _c128(gamma_inst), _c128(weights), ops
'''
if old2 not in text:
    raise SystemExit('memory_raw_operator_exact_history anchor not found')
text = text.replace(old2, new2, 1)
old3 = '''    def raw_operator_exact_history_lag_budget(
        self,
        L_km: float,
        x: Any,
        dL: float,
        min_lags: int,
        max_lags: int,
        tail_tol: float,
    ) -> int:
        surrogate_budget = self.raw_operator_matrix_history_lag_budget(L_km, x, dL, min_lags, max_lags, tail_tol)
        if surrogate_budget <= int(min_lags):
            return int(min_lags)
        gamma_inst, weights, _ops = self.memory_raw_operator_exact_history(L_km, x, dL, surrogate_budget)
        return _history_tail_lag_budget_from_weights(gamma_inst, weights, dL, min_lags, surrogate_budget, tail_tol)
'''
new3 = '''    def raw_operator_exact_history_lag_budget(
        self,
        L_km: float,
        x: Any,
        dL: float,
        min_lags: int,
        max_lags: int,
        tail_tol: float,
    ) -> int:
        gamma_inst, weights, _ops = self.memory_raw_operator_exact_history(L_km, x, dL, max_lags)
        return _history_tail_lag_budget_from_weights(gamma_inst, weights, dL, min_lags, max_lags, tail_tol)
'''
if old3 not in text:
    raise SystemExit('raw_operator_exact_history_lag_budget anchor not found')
text = text.replace(old3, new3, 1)
path.write_text(text, encoding='utf-8')
print('patched')
