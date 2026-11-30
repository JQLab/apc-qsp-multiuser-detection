"""Collision-free common modulation alphabets for unordered K-user sums.

All users use the same symbol alphabet.  The construction uses radix B=K+1,
so the multiplicity of every symbol (0,...,K) is a legal base-B digit and the
fixed-K multiset sum has a unique representation.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations_with_replacement
from math import comb, factorial
from collections import Counter
from pathlib import Path
import sys

LOCAL_PACKAGES = Path(__file__).resolve().parent / ".packages_eight_symbol"
if not LOCAL_PACKAGES.exists():
    LOCAL_PACKAGES = Path(__file__).resolve().parent / ".packages"
if LOCAL_PACKAGES.exists():
    sys.path.insert(0, str(LOCAL_PACKAGES))

import numpy as np


@dataclass(frozen=True)
class Modulation:
    name: str
    k_users: int
    amplitude_levels: int
    phase_levels: int
    symbol_inphase: np.ndarray
    amplitudes: np.ndarray
    phases: np.ndarray
    radix_codes: tuple[int, ...]

    @property
    def order(self) -> int:
        return self.amplitude_levels * self.phase_levels


def _base_codes(k_users: int, order: int) -> tuple[int, ...]:
    base = int(k_users) + 1
    return tuple(base**m for m in range(int(order)))


def phase_only_modulation(k_users: int, phase_levels: int) -> Modulation:
    """Return a 1 x M collision-free, nonuniform phase-only alphabet."""
    codes = _base_codes(k_users, phase_levels)
    low, high = codes[0], codes[-1]
    x = 2.0 * (np.asarray(codes, dtype=float) - low) / (high - low) - 1.0
    phases = np.arccos(np.clip(x, -1.0, 1.0))
    return Modulation(
        name=f"1x{phase_levels} CF-phase",
        k_users=int(k_users),
        amplitude_levels=1,
        phase_levels=int(phase_levels),
        symbol_inphase=x,
        amplitudes=np.ones(1),
        phases=phases,
        radix_codes=codes,
    )


def apsk_modulation(k_users: int, amplitude_levels: int, phase_levels: int) -> Modulation:
    """Return an M_alpha x M_p radix-factorized collision-free APSK alphabet."""
    base = int(k_users) + 1
    ma, mp = int(amplitude_levels), int(phase_levels)
    order = ma * mp
    amplitudes = np.asarray(
        [base ** (a * mp - (ma - 1) * mp) for a in range(ma)], dtype=float
    )
    phase_cosines = np.asarray(
        [base ** (p - (mp - 1)) for p in range(mp)], dtype=float
    )
    phases = np.arccos(np.clip(phase_cosines, -1.0, 1.0))
    x = np.asarray(
        [amplitudes[a] * phase_cosines[p] for a in range(ma) for p in range(mp)],
        dtype=float,
    )
    return Modulation(
        name=f"{ma}x{mp} CF-APSK",
        k_users=int(k_users),
        amplitude_levels=ma,
        phase_levels=mp,
        symbol_inphase=x,
        amplitudes=amplitudes,
        phases=phases,
        radix_codes=_base_codes(k_users, order),
    )


def requested_modulations(k_users: int, formats=None) -> tuple[Modulation, ...]:
    if formats is None:
        formats = ("1x4", "1x16", "2x2", "4x4")
    supported = {"1x4", "1x8", "1x16", "2x2", "2x4", "4x4"}
    result = []
    for name in formats:
        if name not in supported:
            raise ValueError(f"Unsupported modulation: {name}")
        ma, mp = (int(value) for value in name.split("x"))
        result.append(
            phase_only_modulation(k_users, mp) if ma == 1
            else apsk_modulation(k_users, ma, mp)
        )
    return tuple(result)


def candidate_multisets(modulation: Modulation, amplitude: float):
    candidates = tuple(
        combinations_with_replacement(range(modulation.order), modulation.k_users)
    )
    rates = np.asarray(
        [amplitude * sum(modulation.symbol_inphase[index] for index in item)
         for item in candidates],
        dtype=float,
    )
    code_sums = tuple(
        sum(modulation.radix_codes[index] for index in item) for item in candidates
    )
    if len(set(code_sums)) != len(code_sums):
        raise AssertionError(f"{modulation.name} is not collision-free.")
    expected = comb(modulation.order + modulation.k_users - 1, modulation.k_users)
    if len(candidates) != expected:
        raise AssertionError("Unexpected multiset candidate count.")
    return candidates, rates, code_sums


def independent_user_prior(candidates, order):
    """Multiset probabilities induced by independent, uniform user symbols."""
    k_users = len(candidates[0])
    probabilities = []
    for candidate in candidates:
        multiplicities = Counter(candidate)
        permutations = factorial(k_users)
        for count in multiplicities.values():
            permutations //= factorial(count)
        probabilities.append(permutations / order**k_users)
    return np.asarray(probabilities, dtype=float)
