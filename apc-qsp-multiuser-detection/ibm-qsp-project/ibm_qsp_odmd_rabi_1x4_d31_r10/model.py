"""Gate-level QSP model and the source project's real-AWGN comparison."""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from classical_benchmarks import gaussian_interval, optimal_regions, sic_regions
from collision_free_modulation import (
    candidate_multisets, independent_user_prior, requested_modulations,
)

ROOT = Path(__file__).resolve().parent
PHASE_RECORD = json.loads((ROOT / "phases_d31.json").read_text(encoding="utf-8-sig"))
PHASES = tuple(float(x) for x in PHASE_RECORD["phases"])
DEPTH = 31
T_UNIT_NS = 10.0
MAX_TIME_NS = 625.0 * (1.0 - 1e-9)
MAX_T_NORM = MAX_TIME_NS / T_UNIT_NS
T2_US = 328.20117403127284
POSTERIOR_LEVEL = 0.2
SIGMA0 = 1.0
ROUND_TARGET = {"1x4": 10}
TIME_GRID = np.unique(np.r_[1.0, np.linspace(0.5, MAX_T_NORM, 31)])

if len(PHASES) != DEPTH + 1:
    raise AssertionError("The saved phase sequence must contain d+1 phases")


@dataclass(frozen=True)
class Case:
    format: str
    users: int
    amplitude: float
    candidates: tuple[tuple[int, ...], ...]
    rates: np.ndarray
    prior: np.ndarray
    symbols: np.ndarray

    @property
    def name(self) -> str:
        return f"{self.format}_K{self.users}_A{self.amplitude:g}"

    @property
    def rounds(self) -> int:
        return ROUND_TARGET[self.format]

    @property
    def order(self) -> int:
        return len(self.symbols)


def make_case(fmt: str, users: int, amplitude: float) -> Case:
    if fmt not in ROUND_TARGET or users not in (2, 3) or amplitude <= 0:
        raise ValueError("This project permits only 1x4, K=2/3, and positive amplitude")
    modulation = requested_modulations(users, (fmt,))[0]
    candidates, rates, _ = candidate_multisets(modulation, amplitude)
    prior = independent_user_prior(candidates, modulation.order)
    if not np.isclose(prior.sum(), 1.0) or len(np.unique(rates)) != len(rates):
        raise AssertionError("Invalid multiset prior or signal alphabet")
    return Case(fmt, users, amplitude, candidates, rates, prior,
                np.asarray(modulation.symbol_inphase, dtype=float))


def qsp_probability(theta: np.ndarray | float) -> np.ndarray:
    """P(X-minus) for |0>, Rz(phi0), [Rx(theta), Rz(phi_j)]^d."""
    theta = np.asarray(theta, dtype=float)
    x = np.zeros_like(theta)
    y = np.zeros_like(theta)
    z = np.ones_like(theta)
    c, s = np.cos(theta), np.sin(theta)
    for phi in PHASES[1:]:
        next_y = c * y - s * z
        next_z = s * y + c * z
        cp, sp = math.cos(phi), math.sin(phi)
        x, y, z = cp * x - sp * next_y, sp * x + cp * next_y, next_z
    return np.clip((1.0 - x) / 2.0, 1e-12, 1.0 - 1e-12)


def qsp_circuit():
    """Parameterized, measurable one-qubit circuit for IBM SamplerV2."""
    from qiskit import QuantumCircuit
    from qiskit.circuit import Parameter

    theta = Parameter("theta")
    qc = QuantumCircuit(1, 1)
    qc.rz(PHASES[0], 0)
    for phi in PHASES[1:]:
        qc.rx(theta, 0)
        qc.rz(phi, 0)
    qc.h(0)
    qc.measure(0, 0)
    return qc


def binary_entropy(p: np.ndarray) -> np.ndarray:
    p = np.clip(p, 1e-12, 1.0 - 1e-12)
    return -p * np.log2(p) - (1.0 - p) * np.log2(1.0 - p)


def plan_round(posterior: np.ndarray, case: Case, running_max_t: float):
    """Select source project's constrained posterior-MI time using circuit likelihood."""
    plausible = posterior >= POSTERIOR_LEVEL * posterior.max()
    selected = case.rates[plausible]
    center = 0.5 * (float(selected.min()) + float(selected.max()))
    maxdev = float(np.max(np.abs(selected - center)))
    safe_limit = math.inf if maxdev == 0 else math.pi / maxdev
    cap = min(MAX_T_NORM, safe_limit)
    times = np.unique(np.r_[TIME_GRID[TIME_GRID <= cap + 1e-12], cap])
    angles = -math.pi + times[:, None] * (case.rates[None, :] - center)
    ideal = qsp_probability(angles)
    visibility = np.exp(-DEPTH * np.maximum(running_max_t, times) * T_UNIT_NS
                        / (1000.0 * T2_US))
    probs = np.clip(0.5 + visibility[:, None] * (ideal - 0.5), 1e-12, 1 - 1e-12)
    mixed = probs @ posterior
    info = binary_entropy(mixed) - binary_entropy(probs) @ posterior
    best = int(np.argmax(info))
    t = float(times[best])
    if t * maxdev > math.pi + 1e-10:
        raise AssertionError("Posterior-domain angle constraint violated")
    theta = -math.pi + t * (case.rates - center)
    return t, center, theta, probs[best]


def update_posterior(posterior: np.ndarray, p_one: np.ndarray, bit: int) -> np.ndarray:
    weighted = posterior * (p_one if bit else 1.0 - p_one)
    evidence = float(weighted.sum())
    if evidence <= 0 or not math.isfinite(evidence):
        raise FloatingPointError("Invalid Bayesian evidence")
    return weighted / evidence


def decision_information(case: Case, variance: float, regions) -> float:
    """Exact I(C; hard decision) for the classical scalar Gaussian channel."""
    joint = np.zeros((len(case.rates), len(case.rates)), dtype=float)
    sigma = math.sqrt(variance)
    for decision, lo, hi in regions:
        joint[:, decision] += case.prior * np.asarray([
            gaussian_interval(lo, hi, mean, sigma) for mean in case.rates
        ])
    if not np.allclose(joint.sum(axis=1), case.prior, atol=2e-10, rtol=0):
        raise AssertionError("Decoder regions fail to partition the observation")
    decisions = joint.sum(axis=0, keepdims=True)
    product = case.prior[:, None] * decisions
    positive = joint > 0
    return float(np.sum(joint[positive] * np.log2(joint[positive] / product[positive])))


def classical_comparison(case: Case, F: float) -> dict:
    """Recompute JMLD, SIC, and corrected real-channel bound at measured mean F."""
    if F <= 0:
        raise ValueError("F must be positive")
    variance = SIGMA0**2 / F
    means = case.rates.tolist()
    prior = case.prior.tolist()
    jmld = optimal_regions(means, prior, variance, use_prior=False)
    sic = sic_regions((case.amplitude * case.symbols).tolist(),
                      case.candidates, case.users)
    entropy = float(-np.sum(case.prior * np.log2(case.prior)))
    signal_mean = float(case.prior @ case.rates)
    signal_var = float(case.prior @ ((case.rates - signal_mean) ** 2))
    bound = min(entropy, 0.5 * math.log2(1 + F * signal_var / SIGMA0**2))
    result = {"F": F, "noise_variance": variance, "source_entropy_bits": entropy,
              "aggregate_variance": signal_var, "real_awgn_bound_bits": bound}
    for label, regions in (("JMLD", jmld), ("SIC", sic)):
        correct = sum(case.prior[i] * gaussian_interval(lo, hi, means[i],
                       math.sqrt(variance)) for i, lo, hi in regions)
        result[f"{label}_Pe"] = float(np.clip(1 - correct, 0, 1))
        result[f"{label}_decision_information_bits"] = decision_information(
            case, variance, regions)
        if result[f"{label}_decision_information_bits"] > bound + 2e-8:
            raise AssertionError("Classical decision information exceeds channel bound")
    return result
