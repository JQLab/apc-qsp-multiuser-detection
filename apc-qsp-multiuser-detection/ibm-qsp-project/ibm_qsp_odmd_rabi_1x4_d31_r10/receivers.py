"""Direct Rabi and Hadamard-test ODMD for the shared 1x4 Rx signal model."""

from __future__ import annotations

import math

import numpy as np

from model import DEPTH, MAX_TIME_NS, MAX_T_NORM, T2_US, T_UNIT_NS, TIME_GRID

ROUNDS = 10
AMPLITUDE = 0.05
REAL_SHOTS = DEPTH // 2
IMAG_SHOTS = DEPTH - REAL_SHOTS
CONTROL_MODEL_US = 0.01  # Historical contrast term from source simulation.


def rabi_circuit():
    from qiskit import QuantumCircuit
    from qiskit.circuit import Parameter

    angle = Parameter("theta")
    circuit = QuantumCircuit(1, 1)
    circuit.rx(angle, 0)
    circuit.measure(0, 0)
    return circuit


def odmd_circuit(quadrature: str):
    """Measure Re/Im <+|Rx(theta)|+>; bit 0 is the plus outcome."""
    from qiskit import QuantumCircuit
    from qiskit.circuit import Parameter

    if quadrature not in ("real", "imag"):
        raise ValueError("quadrature must be real or imag")
    angle = Parameter("theta")
    circuit = QuantumCircuit(2, 1)
    circuit.h(1)                  # Target is the X eigenstate |+>.
    circuit.h(0)                  # Ancilla Hadamard test.
    circuit.crx(angle, 0, 1)     # Controlled shared signal U=Rx(theta).
    if quadrature == "imag":
        circuit.sdg(0)           # P(ancilla=0)=(1+Im <U>)/2.
    circuit.h(0)
    circuit.measure(0, 0)
    return circuit


def entropy(probabilities: np.ndarray, axis: int = -1) -> np.ndarray:
    probabilities = np.asarray(probabilities, dtype=float)
    positive = np.where(probabilities > 0, probabilities, 1.0)
    return -np.sum(probabilities * np.log2(positive), axis=axis)


def rabi_times_ns(rates: np.ndarray) -> np.ndarray:
    max_abs = float(np.max(np.abs(rates)))
    cap = min(MAX_T_NORM, math.pi / max_abs) if max_abs else MAX_T_NORM
    times = np.unique(np.r_[TIME_GRID[TIME_GRID <= cap + 1e-12], cap])
    if not len(times) or times[-1] * max_abs > math.pi + 1e-10:
        raise AssertionError("Invalid uncentered Rabi time grid")
    return times * T_UNIT_NS


def rabi_p_one(times_ns: np.ndarray, rates: np.ndarray) -> np.ndarray:
    times = np.asarray(times_ns, dtype=float)
    angles = (times[..., None] / T_UNIT_NS) * np.asarray(rates, dtype=float)
    visibility = np.exp(-(times[..., None] / 1000.0 + CONTROL_MODEL_US) / T2_US)
    return np.clip(0.5 * (1.0 - visibility * np.cos(angles)), 1e-12, 1 - 1e-12)


def binomial_likelihood(p_one: np.ndarray, shots: int = DEPTH) -> np.ndarray:
    """Return L[time, count, hypothesis] for one or more candidate times."""
    p = np.atleast_2d(np.asarray(p_one, dtype=float))
    counts = np.arange(shots + 1)
    coefficients = np.asarray([math.comb(shots, int(k)) for k in counts])
    values = (coefficients[None, :, None]
              * p[:, None, :] ** counts[None, :, None]
              * (1 - p[:, None, :]) ** (shots - counts)[None, :, None])
    return values / values.sum(axis=1, keepdims=True)


def plan_rabi(posterior: np.ndarray, rates: np.ndarray) -> tuple[float, np.ndarray]:
    times = rabi_times_ns(rates)
    likelihood = binomial_likelihood(rabi_p_one(times, rates))
    mixed = likelihood @ np.asarray(posterior, dtype=float)
    conditional_entropy = entropy(likelihood, axis=1) @ posterior
    information = entropy(mixed, axis=1) - conditional_entropy
    best = int(np.argmax(information))
    return float(times[best]), likelihood[best]


def odmd_horizons_ns(rates: np.ndarray) -> np.ndarray:
    max_abs = float(np.max(np.abs(rates)))
    upper = min(MAX_TIME_NS, math.pi * T_UNIT_NS / max_abs)
    candidates = np.asarray([25, 50, 100, 150, 200, 250, 300, 350,
                             400, 500, 600], dtype=float)
    result = np.unique(np.r_[candidates[candidates <= upper + 1e-12], upper])
    if result[0] <= 5 or result[-1] > MAX_TIME_NS + 1e-10:
        raise AssertionError("Invalid ODMD horizon")
    return result


def odmd_times_ns(horizon_ns: float, rates: np.ndarray) -> np.ndarray:
    times = np.linspace(5.0, float(horizon_ns), ROUNDS)
    if times[-1] > MAX_TIME_NS + 1e-10 or (
            times[-1] / T_UNIT_NS * np.max(np.abs(rates)) > math.pi + 1e-10):
        raise AssertionError("ODMD violates uncentered time constraint")
    return times


def odmd_p_zero(times_ns: np.ndarray, rates: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    times = np.asarray(times_ns, dtype=float)
    phi = -0.5 * times[..., None] / T_UNIT_NS * np.asarray(rates, dtype=float)
    visibility = np.exp(-(times[..., None] / 1000.0 + CONTROL_MODEL_US) / T2_US)
    return (np.clip((1 + visibility * np.cos(phi)) / 2, 1e-12, 1 - 1e-12),
            np.clip((1 + visibility * np.sin(phi)) / 2, 1e-12, 1 - 1e-12))


def dmd_eigenvalues(samples: np.ndarray) -> np.ndarray:
    """Source project's batched rank-one delay-DMD eigenvalue at R=10."""
    samples = np.asarray(samples, dtype=complex)
    n, rounds = samples.shape
    delay_rows = max(1, int((rounds - 1) / 3.5))
    delay_cols = rounds - delay_rows - 1
    windows = np.lib.stride_tricks.sliding_window_view(samples, delay_rows, axis=1)
    matrix = np.swapaxes(windows[:, :delay_cols + 1, :], 1, 2).copy()
    shifted = np.swapaxes(windows[:, 1:delay_cols + 2, :], 1, 2).copy()
    left, singular, right_h = np.linalg.svd(matrix, full_matrices=False)
    right = right_h[:, 0, :].conj()
    numerator = np.einsum("ni,nij,nj->n", left[:, :, 0].conj(), shifted,
                          right, optimize=True)
    return numerator / np.maximum(singular[:, 0], 1e-15)


def odmd_decode(real_plus: np.ndarray, imag_plus: np.ndarray,
                times_ns: np.ndarray, rates: np.ndarray, prior: np.ndarray) -> np.ndarray:
    real_plus = np.asarray(real_plus, dtype=float)
    imag_plus = np.asarray(imag_plus, dtype=float)
    observed = 2 * real_plus / REAL_SHOTS - 1 + 1j * (
        2 * imag_plus / IMAG_SHOTS - 1)
    eigenvalues = dmd_eigenvalues(observed)
    delta = float((times_ns[1] - times_ns[0]) / T_UNIT_NS)
    templates = np.angle(np.exp(-0.5j * np.asarray(rates) * delta))
    estimates = np.argmin(np.abs(np.angle(eigenvalues)[:, None]
                                 - templates[None, :]), axis=1)
    estimates[np.abs(eigenvalues) < 1e-12] = int(np.argmax(prior))
    return estimates.astype(int)


def train_odmd_horizon(case, training_trials: int, seed: int) -> tuple[float, list[dict]]:
    """Select non-adaptive ODMD spacing with independent offline data."""
    truth = np.random.default_rng(seed).choice(
        len(case.rates), size=training_trials, p=case.prior)
    scores = []
    for index, horizon in enumerate(odmd_horizons_ns(case.rates)):
        times = odmd_times_ns(float(horizon), case.rates)
        real_p, imag_p = odmd_p_zero(times, case.rates)
        rng = np.random.default_rng(seed + 1000 + index)
        real = rng.binomial(REAL_SHOTS, real_p[:, truth].T)
        imag = rng.binomial(IMAG_SHOTS, imag_p[:, truth].T)
        estimate = odmd_decode(real, imag, times, case.rates, case.prior)
        scores.append({"horizon_ns": float(horizon),
                       "training_errors": int(np.count_nonzero(estimate != truth)),
                       "training_trials": training_trials})
    chosen = min(scores, key=lambda item: (item["training_errors"], item["horizon_ns"]))
    return chosen["horizon_ns"], scores
