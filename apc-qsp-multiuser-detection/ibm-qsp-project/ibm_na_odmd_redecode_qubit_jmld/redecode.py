"""Re-decode saved IBM NA-ODMD counts as estimate-then-ML Qubit-JMLD.

This is offline analysis of existing hardware results. It never connects to IBM.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def wilson(errors: int, trials: int) -> tuple[float, float]:
    z = 1.959963984540054
    p = errors / trials
    denominator = 1 + z * z / trials
    center = (p + z * z / (2 * trials)) / denominator
    radius = z * math.sqrt(p * (1 - p) / trials + z * z / (4 * trials**2)) / denominator
    return center - radius, center + radius


def write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def shot_variance(
    time_ns: float, rates: np.ndarray, n_real: int, n_imag: int,
    time_unit_ns: float, t2_us: float, control_model_us: float,
) -> np.ndarray:
    """First-order variance of S_hat from the two binomial count estimates."""
    t = time_ns / time_unit_ns
    phi = -0.5 * t * rates
    visibility = math.exp(-(time_ns / 1000.0 + control_model_us) / t2_us)
    cosine, sine = np.cos(phi), np.sin(phi)
    var_x = (1.0 - visibility**2 * cosine**2) / n_real
    var_y = (1.0 - visibility**2 * sine**2) / n_imag
    var_phi = (sine**2 * var_x + cosine**2 * var_y) / visibility**2
    return np.maximum((2.0 / t) ** 2 * var_phi, 1e-12)


def analyze(source: Path, run_dir: Path, output_dir: Path) -> None:
    # The project modules encode the exact candidate alphabet and ODMD decoder.
    sys.path.insert(0, str(source))
    from model import T2_US, T_UNIT_NS, make_case  # noqa: E402
    from receivers import (CONTROL_MODEL_US, IMAG_SHOTS, REAL_SHOTS,
                           odmd_decode)  # noqa: E402

    state = json.loads((run_dir / "state.json").read_text(encoding="utf-8"))
    if state["mode"] != "hardware" or state["backend"] != "ibm_fez":
        raise ValueError("Expected the completed ibm_fez hardware run")
    fmt, rounds = state["format"], int(state["R"])
    trials = int(state["trials"])
    if (fmt, rounds) not in (("1x4", 10), ("1x8", 60)) or trials != 32:
        raise ValueError("Unexpected source case or trial count")
    output_dir.mkdir(parents=True, exist_ok=True)

    summary: list[dict] = []
    decisions: list[dict] = []
    for k in (2, 3):
        config = state["cases"][str(k)]
        case = make_case(fmt, k, float(state["A"]))
        truth = np.asarray(config["truth"], dtype=int)
        odmd = config["ODMD"]
        real = np.asarray(odmd["real_plus"], dtype=int)
        imag = np.asarray(odmd["imag_plus"], dtype=int)
        times = np.asarray(odmd["times_ns"], dtype=float)
        qsp_rounds = config["QSP"]["rounds"]
        if (real.shape != (trials, rounds) or imag.shape != (trials, rounds)
                or len(times) != rounds or len(qsp_rounds) != rounds
                or len(truth) != trials):
            raise ValueError(f"Incomplete saved observations for {fmt}, K={k}")
        if np.any((real < 0) | (real > REAL_SHOTS)) or np.any(
            (imag < 0) | (imag > IMAG_SHOTS)
        ):
            raise ValueError("Invalid saved Hadamard-test counts")

        scores = np.zeros((trials, len(case.rates)))
        for r, time_ns in enumerate(times, start=1):
            x = 2.0 * real[:, r - 1] / REAL_SHOTS - 1.0
            y = 2.0 * imag[:, r - 1] / IMAG_SHOTS - 1.0
            estimated_phase = np.arctan2(y, x)
            estimated_signal = -2.0 * estimated_phase / (time_ns / T_UNIT_NS)
            # The hardware run did not inject a Gaussian input-noise draw.
            # The approximate ML likelihood therefore adds finite-shot
            # variance only; real device noise is reflected in saved counts.
            variance = shot_variance(
                float(time_ns), case.rates, REAL_SHOTS, IMAG_SHOTS,
                T_UNIT_NS, T2_US, CONTROL_MODEL_US,
            )
            scores += (-0.5 * np.log(2.0 * np.pi * variance)[None, :]
                       - 0.5 * (estimated_signal[:, None]
                                - case.rates[None, :]) ** 2 / variance[None, :])
            jmld_decision = np.argmax(scores, axis=1)
            qsp_decision = np.asarray(qsp_rounds[r - 1]["map_index"], dtype=int)
            method_decisions = {"APC-QSP": qsp_decision,
                                "Qubit-JMLD": jmld_decision}
            if r >= 2:
                method_decisions["NA-ODMD"] = odmd_decode(
                    real[:, :r], imag[:, :r], times[:r],
                    case.rates, case.prior,
                )
            for method, estimate in method_decisions.items():
                wrong = int(np.count_nonzero(estimate != truth))
                low, high = wilson(wrong, trials)
                summary.append({"case": fmt, "K": k, "A": state["A"],
                                "R": r, "method": method, "trials": trials,
                                "wrong_decisions": wrong,
                                "block_error": wrong / trials,
                                "wilson_low": low, "wilson_high": high})
                for trial in range(trials):
                    decisions.append({"case": fmt, "K": k, "R": r,
                                      "method": method, "trial": trial,
                                      "true_index": int(truth[trial]),
                                      "decision_index": int(estimate[trial]),
                                      "correct": int(estimate[trial] == truth[trial])})
        if not np.array_equal(method_decisions["NA-ODMD"], odmd["estimate"]):
            raise AssertionError("Recomputed NA-ODMD does not match saved run")

    with (run_dir / "summary.csv").open(newline="", encoding="utf-8") as handle:
        original_summary = list(csv.DictReader(handle))
    for row in original_summary:
        renamed = {"QSP": "APC-QSP", "ODMD": "NA-ODMD"}.get(row["method"])
        if renamed is None:
            continue
        matched = [item for item in summary if item["K"] == int(row["K"])
                   and item["R"] == rounds and item["method"] == renamed]
        if len(matched) != 1 or matched[0]["wrong_decisions"] != int(row["wrong_decisions"]):
            raise AssertionError("Saved QSP/ODMD summary does not match re-decoded data")

    write_csv(output_dir / f"ibm_{fmt}_qubit_jmld_by_round.csv", summary)
    write_csv(output_dir / f"ibm_{fmt}_qubit_jmld_trial_decisions.csv", decisions)

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0), sharey=True)
    styles = (("APC-QSP", "#1768a5", "-o"),
              ("NA-ODMD", "#8a4bb0", "-s"),
              ("Qubit-JMLD", "#d47616", "-^"))
    stride = 1 if rounds == 10 else 5
    ticks = list(range(stride, rounds + 1, stride))
    for axis, k in zip(axes, (2, 3)):
        for method, color, style in styles:
            selected = [row for row in summary if row["K"] == k
                        and row["method"] == method
                        and (row["R"] % stride == 0 or row["R"] == rounds)]
            axis.plot([row["R"] for row in selected],
                      [row["block_error"] for row in selected], style,
                      color=color, lw=2, ms=5, label=method)
        axis.set_xlabel("Rounds")
        axis.set_xticks(ticks)
        axis.set_ylim(0, 1.02)
        axis.grid(alpha=0.2)
        axis.text(0.03, 0.04, f"{fmt.replace('x', '×')}, K={k}",
                  transform=axis.transAxes, ha="left", va="bottom")
    axes[0].set_ylabel("Probability of error")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3,
               frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(output_dir / f"ibm_{fmt}_qsp_odmd_qubit_jmld_vs_round.png", dpi=240)
    fig.savefig(output_dir / f"ibm_{fmt}_qsp_odmd_qubit_jmld_vs_round.pdf")
    plt.close(fig)

    for k in (2, 3):
        final = [row for row in summary if row["K"] == k and row["R"] == rounds]
        print(fmt, f"K={k}, A={state['A']}, R={rounds}",
              ", ".join(f"{row['method']}: {row['wrong_decisions']}/{trials}"
                        for row in final))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    analyze(args.source.resolve(), args.run_dir.resolve(), args.output_dir.resolve())
