from __future__ import annotations

"""
bell_dissipator_builder_v2.py
=============================

Dissipator-channel builder for the entanglement v2 stack.

This module intentionally stops at the dissipator layer. It contains:
- dissipator-rate extraction from path observables
- Lindblad channel construction
- local transport loss
- local dephasing
- odd-sector dephasing
- pair-break
- dissipator application / superoperator build

It must not contain:
- analyzer / detector settings
- measurement probabilities
- observed Bell counts

Honest status
-------------
This file is an implementation-ready dissipator scaffold, not a validated final
microscopic derivation. The architecture/required channel families are locked by
the uploaded blueprint, but the exact rate maps remain an implementation choice.
"""

from dataclasses import dataclass, field
from typing import Any, Mapping, Sequence

import numpy as np
from numpy.typing import NDArray

from substrate_fields_v2 import SubstrateParams
from substrate_observables_v2 import BellInstanceObservables
from bell_source_builder_v2 import BASIS_9, BASIS_INDEX, BellBridgeParams
from bell_hamiltonian_builder_v2 import PathHamiltonianScalars, build_path_scalars

ComplexArray = NDArray[np.complex128]


@dataclass(frozen=True)
class DissipatorRates:
    """Scalar rate bundle for the Bell dissipator layer.

    Notes
    -----
    Required qualitative limits from the uploaded notes:
    - gamma_C -> inf destroys coherence
    - r_pb -> 0 removes pair-break
    - symmetric paths imply Xi_sh -> 0

    The exact rate maps below are implementation choices consistent with those
    limits, not a claimed final first-principles derivation.
    """

    gamma_loss_A: float
    gamma_loss_B: float
    gamma_dephase_A: float
    gamma_dephase_B: float
    gamma_odd: float
    gamma_pair_break: float

    c_lock_bar: float
    Xi_sh: float

    def __post_init__(self) -> None:
        for name in (
            "gamma_loss_A",
            "gamma_loss_B",
            "gamma_dephase_A",
            "gamma_dephase_B",
            "gamma_odd",
            "gamma_pair_break",
            "c_lock_bar",
            "Xi_sh",
        ):
            value = getattr(self, name)
            if not np.isfinite(value):
                raise ValueError(f"{name} must be finite, got {value!r}.")
            if value < 0.0:
                raise ValueError(f"{name} must be >= 0, got {value!r}.")

    def to_dict(self) -> dict[str, float]:
        return {
            "gamma_loss_A": float(self.gamma_loss_A),
            "gamma_loss_B": float(self.gamma_loss_B),
            "gamma_dephase_A": float(self.gamma_dephase_A),
            "gamma_dephase_B": float(self.gamma_dephase_B),
            "gamma_odd": float(self.gamma_odd),
            "gamma_pair_break": float(self.gamma_pair_break),
            "c_lock_bar": float(self.c_lock_bar),
            "Xi_sh": float(self.Xi_sh),
        }


@dataclass(slots=True)
class LindbladChannel:
    """One named Lindblad channel."""

    name: str
    category: str
    rate: float
    operator: ComplexArray
    metadata: Mapping[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.operator.shape != (9, 9):
            raise ValueError(f"Lindblad operator must have shape (9, 9), got {self.operator.shape}.")
        if not np.all(np.isfinite(self.operator.real)) or not np.all(np.isfinite(self.operator.imag)):
            raise ValueError(f"Non-finite entries in operator for channel {self.name!r}.")
        if not np.isfinite(self.rate) or self.rate < 0.0:
            raise ValueError(f"rate must be finite and >= 0 for channel {self.name!r}, got {self.rate!r}.")

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "category": self.category,
            "rate": float(self.rate),
            "fro_norm": float(np.linalg.norm(self.operator)),
            "metadata": dict(self.metadata),
        }


@dataclass(slots=True)
class DissipatorDiagnostics:
    """Audit-friendly diagnostics for the dissipator layer."""

    num_channels: int
    num_pair_break_channels: int
    num_loss_channels: int
    num_dephase_channels: int
    num_odd_channels: int

    trace_test_error: float
    hermiticity_test_error: float

    no_detector_channel_confirmed: bool
    rates: DissipatorRates
    metadata: Mapping[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "num_channels": int(self.num_channels),
            "num_pair_break_channels": int(self.num_pair_break_channels),
            "num_loss_channels": int(self.num_loss_channels),
            "num_dephase_channels": int(self.num_dephase_channels),
            "num_odd_channels": int(self.num_odd_channels),
            "trace_test_error": float(self.trace_test_error),
            "hermiticity_test_error": float(self.hermiticity_test_error),
            "no_detector_channel_confirmed": bool(self.no_detector_channel_confirmed),
            "rates": self.rates.to_dict(),
            "metadata": dict(self.metadata),
        }


@dataclass(slots=True)
class DissipatorBuildResult:
    """Convenience bundle for dissipator outputs."""

    channels: list[LindbladChannel]
    rates: DissipatorRates
    path_scalars: PathHamiltonianScalars
    diagnostics: DissipatorDiagnostics

    def to_dict(self) -> dict[str, Any]:
        return {
            "channels": [c.to_dict() for c in self.channels],
            "rates": self.rates.to_dict(),
            "path_scalars": self.path_scalars.to_dict(),
            "diagnostics": self.diagnostics.to_dict(),
            "basis": list(BASIS_9),
        }


def build_dissipator_rates(
    obs: BellInstanceObservables,
    uparams: SubstrateParams,
    bridge: BellBridgeParams,
    path_scalars: PathHamiltonianScalars | None = None,
) -> tuple[DissipatorRates, PathHamiltonianScalars]:
    """Build dissipator-rate scalars from extracted path observables.

    Implementation choice
    ---------------------
    We use:
    - transport loss ~ gamma_A * [attenuation + (1-c)]
    - local dephasing ~ gamma_C * (1-c)
    - odd-sector dephasing ~ gamma_C * [(1-c_lock_bar) + |Xi_sh|]
    - pair-break ~ gamma_C * r_pb * [(1-c_lock_bar) + |Xi_sh|]

    with:
    - c_lock_bar = c_A * c_B
    - Xi_sh = 0.5 * (|sigma_A - sigma_B| + |ell_A - ell_B|)

    This matches the required qualitative limits but is still a proposal.
    """
    scalars = path_scalars if path_scalars is not None else build_path_scalars(obs)

    c_lock_bar = _nonneg(scalars.c_A * scalars.c_B)
    Xi_sh = _nonneg(0.5 * (abs(scalars.sigma_A - scalars.sigma_B) + abs(scalars.ell_A - scalars.ell_B)))

    gamma_loss_A = _nonneg(uparams.gamma_A * (scalars.a_A + (1.0 - scalars.c_A)))
    gamma_loss_B = _nonneg(uparams.gamma_A * (scalars.a_B + (1.0 - scalars.c_B)))

    gamma_dephase_A = _nonneg(uparams.gamma_C * (1.0 - scalars.c_A))
    gamma_dephase_B = _nonneg(uparams.gamma_C * (1.0 - scalars.c_B))

    gamma_odd = _nonneg(uparams.gamma_C * ((1.0 - c_lock_bar) + abs(Xi_sh)))
    gamma_pair_break = _nonneg(uparams.gamma_C * bridge.r_pb * ((1.0 - c_lock_bar) + abs(Xi_sh)))

    rates = DissipatorRates(
        gamma_loss_A=float(gamma_loss_A),
        gamma_loss_B=float(gamma_loss_B),
        gamma_dephase_A=float(gamma_dephase_A),
        gamma_dephase_B=float(gamma_dephase_B),
        gamma_odd=float(gamma_odd),
        gamma_pair_break=float(gamma_pair_break),
        c_lock_bar=float(c_lock_bar),
        Xi_sh=float(Xi_sh),
    )
    return rates, scalars


def build_local_transport_loss_channels(rates: DissipatorRates) -> list[LindbladChannel]:
    """Build local transport-loss channels.

    These channels move local excitation into the local |0> sector, independent
    of analyzer settings and detector efficiencies.
    """
    channels: list[LindbladChannel] = []

    # Alice loss: |+b> -> |0b| and |-b> -> |0b| for b in {0,+,-}
    A_loss_plus = np.zeros((9, 9), dtype=np.complex128)
    A_loss_minus = np.zeros((9, 9), dtype=np.complex128)
    for b in ("0", "+", "-"):
        A_loss_plus += _global_transition(src="+" + b, dst="0" + b)
        A_loss_minus += _global_transition(src="-" + b, dst="0" + b)

    # Bob loss: |a+> -> |a0| and |a-> -> |a0| for a in {0,+,-}
    B_loss_plus = np.zeros((9, 9), dtype=np.complex128)
    B_loss_minus = np.zeros((9, 9), dtype=np.complex128)
    for a in ("0", "+", "-"):
        B_loss_plus += _global_transition(src=a + "+", dst=a + "0")
        B_loss_minus += _global_transition(src=a + "-", dst=a + "0")

    channels.append(
        LindbladChannel(
            name="loss_A_plus",
            category="local_transport_loss",
            rate=float(rates.gamma_loss_A),
            operator=A_loss_plus,
            metadata={"arm": "A", "spin": "+"},
        )
    )
    channels.append(
        LindbladChannel(
            name="loss_A_minus",
            category="local_transport_loss",
            rate=float(rates.gamma_loss_A),
            operator=A_loss_minus,
            metadata={"arm": "A", "spin": "-"},
        )
    )
    channels.append(
        LindbladChannel(
            name="loss_B_plus",
            category="local_transport_loss",
            rate=float(rates.gamma_loss_B),
            operator=B_loss_plus,
            metadata={"arm": "B", "spin": "+"},
        )
    )
    channels.append(
        LindbladChannel(
            name="loss_B_minus",
            category="local_transport_loss",
            rate=float(rates.gamma_loss_B),
            operator=B_loss_minus,
            metadata={"arm": "B", "spin": "-"},
        )
    )
    return channels


def build_local_dephasing_channels(rates: DissipatorRates) -> list[LindbladChannel]:
    """Build local dephasing channels on Alice and Bob."""
    return [
        LindbladChannel(
            name="dephase_A",
            category="local_dephasing",
            rate=float(rates.gamma_dephase_A),
            operator=_diag_local_sz("A"),
            metadata={"arm": "A"},
        ),
        LindbladChannel(
            name="dephase_B",
            category="local_dephasing",
            rate=float(rates.gamma_dephase_B),
            operator=_diag_local_sz("B"),
            metadata={"arm": "B"},
        ),
    ]


def build_odd_sector_dephasing_channels(rates: DissipatorRates) -> list[LindbladChannel]:
    """Build odd-sector dephasing channels.

    Acts only on the opposite-sign pair subspace {|+->, |-+>}.
    """
    L_odd = np.zeros((9, 9), dtype=np.complex128)
    L_odd[BASIS_INDEX["+-"], BASIS_INDEX["+-"]] = 1.0
    L_odd[BASIS_INDEX["-+"], BASIS_INDEX["-+"]] = -1.0

    return [
        LindbladChannel(
            name="odd_sector_dephase",
            category="odd_sector_dephasing",
            rate=float(rates.gamma_odd),
            operator=L_odd,
            metadata={"subspace": ["+-", "-+"]},
        )
    ]


def build_pair_break_channels(rates: DissipatorRates) -> list[LindbladChannel]:
    """Build pair-break channels.

    Pair-break is distinct from generic local transport loss: it acts only from
    the two-arm pair sector and converts pair states into one-arm survivor
    singles. It is controlled by the Bell-specific bridge ratio r_pb through
    rates.gamma_pair_break.

    We include both 'A lost / B survives' and 'B lost / A survives' outcomes as
    separate jump channels.
    """
    channels: list[LindbladChannel] = []
    half_rate = 0.5 * float(rates.gamma_pair_break)

    pair_to_single = [
        ("++", "0+", "+0"),
        ("+-", "0-", "+0"),
        ("-+", "0+", "-0"),
        ("--", "0-", "-0"),
    ]

    for src, dst_A_lost, dst_B_lost in pair_to_single:
        channels.append(
            LindbladChannel(
                name=f"pair_break_A_lost_{src}",
                category="pair_break",
                rate=half_rate,
                operator=_global_transition(src=src, dst=dst_A_lost),
                metadata={"src": src, "dst": dst_A_lost, "lost_arm": "A"},
            )
        )
        channels.append(
            LindbladChannel(
                name=f"pair_break_B_lost_{src}",
                category="pair_break",
                rate=half_rate,
                operator=_global_transition(src=src, dst=dst_B_lost),
                metadata={"src": src, "dst": dst_B_lost, "lost_arm": "B"},
            )
        )

    return channels


def build_dissipator_channels(
    obs: BellInstanceObservables,
    uparams: SubstrateParams,
    bridge: BellBridgeParams,
    path_scalars: PathHamiltonianScalars | None = None,
) -> DissipatorBuildResult:
    """Build the full Bell dissipator channel family."""
    rates, scalars = build_dissipator_rates(
        obs=obs,
        uparams=uparams,
        bridge=bridge,
        path_scalars=path_scalars,
    )

    channels: list[LindbladChannel] = []
    channels.extend(build_local_transport_loss_channels(rates))
    channels.extend(build_local_dephasing_channels(rates))
    channels.extend(build_odd_sector_dephasing_channels(rates))
    channels.extend(build_pair_break_channels(rates))

    diagnostics = _make_dissipator_diagnostics(channels=channels, rates=rates)

    return DissipatorBuildResult(
        channels=channels,
        rates=rates,
        path_scalars=scalars,
        diagnostics=diagnostics,
    )


def apply_dissipator(
    rho: ComplexArray,
    channels: Sequence[LindbladChannel],
) -> ComplexArray:
    """Apply the total Lindblad dissipator D[rho] to a 9x9 density matrix."""
    _validate_density_matrix_shape(rho)

    out = np.zeros_like(rho, dtype=np.complex128)
    for ch in channels:
        if ch.rate <= 0.0:
            continue
        L = ch.operator
        A = L.conj().T @ L
        out += ch.rate * (L @ rho @ L.conj().T - 0.5 * (A @ rho + rho @ A))
    return out


def build_dissipator_superoperator(
    channels: Sequence[LindbladChannel],
) -> ComplexArray:
    """Build the 81x81 column-stacking dissipator superoperator."""
    dim = 9
    I = np.eye(dim, dtype=np.complex128)
    S = np.zeros((dim * dim, dim * dim), dtype=np.complex128)

    for ch in channels:
        if ch.rate <= 0.0:
            continue
        L = ch.operator
        A = L.conj().T @ L
        S += ch.rate * (
            np.kron(L.conj(), L)
            - 0.5 * np.kron(I, A)
            - 0.5 * np.kron(A.T, I)
        )
    return S


def _make_dissipator_diagnostics(
    channels: Sequence[LindbladChannel],
    rates: DissipatorRates,
) -> DissipatorDiagnostics:
    rho_test = np.eye(9, dtype=np.complex128) / 9.0
    D_rho = apply_dissipator(rho_test, channels)

    trace_err = float(abs(np.trace(D_rho)))
    herm_err = float(np.max(np.abs(D_rho - D_rho.conj().T)))

    num_pair_break = sum(ch.category == "pair_break" for ch in channels)
    num_loss = sum(ch.category == "local_transport_loss" for ch in channels)
    num_dephase = sum(ch.category == "local_dephasing" for ch in channels)
    num_odd = sum(ch.category == "odd_sector_dephasing" for ch in channels)

    no_detector_channel_confirmed = all("detector" not in ch.name.lower() for ch in channels)

    return DissipatorDiagnostics(
        num_channels=len(channels),
        num_pair_break_channels=int(num_pair_break),
        num_loss_channels=int(num_loss),
        num_dephase_channels=int(num_dephase),
        num_odd_channels=int(num_odd),
        trace_test_error=trace_err,
        hermiticity_test_error=herm_err,
        no_detector_channel_confirmed=bool(no_detector_channel_confirmed),
        rates=rates,
        metadata={
            "basis": list(BASIS_9),
            "note": "Detector inefficiency is intentionally excluded from dissipator channels.",
        },
    )


def _validate_density_matrix_shape(rho: ComplexArray) -> None:
    if rho.shape != (9, 9):
        raise ValueError(f"rho must have shape (9, 9), got {rho.shape}.")
    if not np.all(np.isfinite(rho.real)) or not np.all(np.isfinite(rho.imag)):
        raise ValueError("rho contains non-finite entries.")


def _global_transition(src: str, dst: str) -> ComplexArray:
    """Return |dst><src| in the locked 9D basis."""
    if src not in BASIS_INDEX:
        raise KeyError(f"Unknown source basis label {src!r}.")
    if dst not in BASIS_INDEX:
        raise KeyError(f"Unknown destination basis label {dst!r}.")
    out = np.zeros((9, 9), dtype=np.complex128)
    out[BASIS_INDEX[dst], BASIS_INDEX[src]] = 1.0
    return out


def _diag_local_sz(arm: str) -> ComplexArray:
    """Return a diagonal local-Sz operator embedded in the 9D basis."""
    if arm not in {"A", "B"}:
        raise ValueError(f"arm must be 'A' or 'B', got {arm!r}.")

    out = np.zeros((9, 9), dtype=np.complex128)
    for label, idx in BASIS_INDEX.items():
        a, b = label[0], label[1]
        if arm == "A":
            symbol = a
        else:
            symbol = b

        if symbol == "+":
            out[idx, idx] = 1.0
        elif symbol == "-":
            out[idx, idx] = -1.0
        else:
            out[idx, idx] = 0.0
    return out


def _nonneg(x: float) -> float:
    value = float(x)
    if not np.isfinite(value):
        raise ValueError(f"Non-finite value encountered: {x!r}")
    return max(0.0, value)


__all__ = [
    "DissipatorRates",
    "LindbladChannel",
    "DissipatorDiagnostics",
    "DissipatorBuildResult",
    "build_dissipator_rates",
    "build_local_transport_loss_channels",
    "build_local_dephasing_channels",
    "build_odd_sector_dephasing_channels",
    "build_pair_break_channels",
    "build_dissipator_channels",
    "apply_dissipator",
    "build_dissipator_superoperator",
]