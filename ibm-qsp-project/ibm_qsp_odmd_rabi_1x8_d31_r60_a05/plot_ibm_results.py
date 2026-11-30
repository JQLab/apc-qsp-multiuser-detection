"""Rebuild the completed IBM comparison figures from saved local results only."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from model import DEPTH
from receivers import IMAG_SHOTS, REAL_SHOTS, ROUNDS
from run import write_outputs

ROOT = Path(__file__).resolve().parent
METHODS = ("QSP", "ODMD", "Direct Rabi")
STYLE = {
    "QSP": ("#1767a3", "o", "-"),
    "ODMD": ("#cf6530", "s", "--"),
    "Direct Rabi": ("#793f9c", "^", "-."),
}
DISPLAY_METHOD = {
    "QSP": "APC-QSP",
    "ODMD": "NA-ODMD",
    "Direct Rabi": "ABR",
}


def save_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def load_csv(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def validate_complete(state: dict) -> None:
    if state.get("mode") != "hardware" or state.get("pending") is not None:
        raise ValueError("This report needs a completed saved IBM hardware run")
    for k in ("2", "3"):
        case = state["cases"][k]
        if case["ODMD"]["estimate"] is None or any(
                len(case[method]["rounds"]) != ROUNDS
                for method in ("QSP", "Direct Rabi")):
            raise ValueError(f"K={k} has not completed all ten rounds")


def plot_pe(run_dir: Path, rows: list[dict], state: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.25), sharey=True)
    for ax, k in zip(axes, (2, 3)):
        for method in METHODS:
            subset = sorted((row for row in rows if int(row["K"]) == k
                             and row["method"] == method
                             and int(row["R"]) % 5 == 0),
                            key=lambda row: int(row["R"]))
            color, marker, line = STYLE[method]
            ax.plot([int(row["R"]) for row in subset],
                    [float(row["block_error"]) for row in subset],
                    color=color, marker=marker, linestyle=line,
                    linewidth=2.1, markersize=5.5,
                    label=DISPLAY_METHOD[method])
        ax.set(xlabel="Rounds", xlim=(4, ROUNDS + 1), ylim=(0, 1))
        ax.set_xticks(range(5, ROUNDS + 1, 5))
        ax.text(.04, .06, f"$K={k}$", transform=ax.transAxes,
                ha="left", va="bottom", fontsize=11)
        ax.grid(alpha=.23)
    axes[0].set_ylabel("Probability of error")
    axes[0].legend(loc="upper right", fontsize=9)
    fig.tight_layout()
    fig.savefig(run_dir / "ibm_1x8_pe_vs_R.png", dpi=300,
                bbox_inches="tight")
    fig.savefig(run_dir / "ibm_1x8_pe_vs_R.pdf", bbox_inches="tight")
    plt.close(fig)


def posterior_rows(state: dict) -> list[dict]:
    rows = []
    for k in (2, 3):
        for method in ("QSP", "Direct Rabi"):
            for entry in state["cases"][str(k)][method]["rounds"]:
                maximum = np.asarray(entry["max_posterior"], dtype=float)
                true = np.asarray(entry["true_posterior"], dtype=float)
                rows.append({
                    "K": k, "method": method, "R": entry["round"],
                    "trials": len(true),
                    "mean_max_posterior": float(maximum.mean()),
                    "mean_true_posterior": float(true.mean()),
                    "true_posterior_p10": float(np.percentile(true, 10)),
                    "true_posterior_p90": float(np.percentile(true, 90)),
                })
    return rows


def plot_posterior(run_dir: Path, rows: list[dict], state: dict) -> None:
    methods = (("QSP", "APC-QSP"), ("Direct Rabi", "ABR"))
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.35), sharey=True)
    for ax, k in zip(axes, (2, 3)):
        for method, method_label in methods:
            subset = [row for row in rows if row["K"] == k
                      and row["method"] == method]
            color = STYLE[method][0]
            rounds = [row["R"] for row in subset]
            ax.plot(rounds, [row["mean_max_posterior"] for row in subset],
                    color=color, marker=STYLE[method][1],
                    markevery=5, linewidth=2, label="Max Pr")
            ax.plot(rounds, [row["mean_true_posterior"] for row in subset],
                    color=color, linestyle="--", linewidth=2,
                    label="True Pr")
        ax.set(ylim=(0, 1), xlim=(0, ROUNDS + 1), xlabel="Rounds")
        ax.set_xticks(range(0, ROUNDS + 1, 10))
        ax.text(.04, .92, "APC-QSP", color=STYLE["QSP"][0],
                transform=ax.transAxes, ha="left", va="top", fontsize=10)
        ax.text(.04, .84, "ABR", color=STYLE["Direct Rabi"][0],
                transform=ax.transAxes, ha="left", va="top", fontsize=10)
        ax.text(.96, .92, f"$K={k}$", transform=ax.transAxes,
                ha="right", va="top", fontsize=10)
        ax.grid(alpha=.23)
    axes[0].set_ylabel("Posterior probability")
    legend_handles = [
        Line2D([0], [0], color="#333333", linewidth=2, marker="o",
               label="Max Pr"),
        Line2D([0], [0], color="#333333", linewidth=2, linestyle="--",
               label="True Pr"),
    ]
    fig.legend(handles=legend_handles, loc="upper center", ncol=2,
               fontsize=9, frameon=True)
    fig.tight_layout(rect=(0, 0, 1, .94))
    fig.savefig(run_dir / "ibm_1x8_posterior_vs_R.png", dpi=300,
                bbox_inches="tight")
    fig.savefig(run_dir / "ibm_1x8_posterior_vs_R.pdf",
                bbox_inches="tight")
    plt.close(fig)


def timing_rows(state: dict) -> list[dict]:
    estimates = state["circuit_timing_estimates"]
    rows = []
    for k in (2, 3):
        case = state["cases"][str(k)]
        for method in METHODS:
            for r in range(1, ROUNDS + 1):
                if method == "ODMD":
                    sensing_us = (DEPTH * sum(case["ODMD"]["times_ns"][:r])
                                  / 1000.0)
                    real = estimates["ODMD_real"]
                    imag = estimates["ODMD_imag"]
                    gate_ns = r * (REAL_SHOTS * real[
                        "gate_instruction_sum_ns_per_shot"] + IMAG_SHOTS *
                        imag["gate_instruction_sum_ns_per_shot"])
                    measure_ns = r * (REAL_SHOTS * real[
                        "measurement_instruction_sum_ns_per_shot"] +
                        IMAG_SHOTS * imag[
                            "measurement_instruction_sum_ns_per_shot"])
                else:
                    times = np.asarray([entry["time_ns"] for entry in
                                        case[method]["rounds"][:r]], dtype=float)
                    sensing_us = float(DEPTH * times.sum(axis=0).mean() / 1000)
                    shots = r * (1 if method == "QSP" else DEPTH)
                    gate_ns = shots * estimates[method][
                        "gate_instruction_sum_ns_per_shot"]
                    measure_ns = shots * estimates[method][
                        "measurement_instruction_sum_ns_per_shot"]
                rows.append({
                    "K": k, "method": method, "R": r,
                    "nominal_model_sensing_us_per_trial": sensing_us,
                    "backend_target_gate_estimate_us_per_trial": gate_ns / 1000,
                    "backend_target_measurement_estimate_us_per_trial":
                        measure_ns / 1000,
                })
    return rows


def plot_timing_components(run_dir: Path, rows: list[dict], state: dict) -> None:
    method_labels = {**DISPLAY_METHOD, "ODMD": "Qubit-JMLD"}
    quantities = (
        ("nominal_model_sensing_us_per_trial", "Sensing exposure",
         "#1769a4"),
        ("backend_target_gate_estimate_us_per_trial", "Gate delay",
         "#df7918"),
        ("backend_target_measurement_estimate_us_per_trial",
         "Measurement delay", "#8a4bb0"),
    )
    full_rows = [row for row in rows if row["R"] == ROUNDS]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.7), sharey=True)
    x = np.arange(len(METHODS), dtype=float)
    max_total = 0.0
    for ax, k in zip(axes, (2, 3)):
        bottoms = np.zeros(len(METHODS), dtype=float)
        totals = np.zeros(len(METHODS), dtype=float)
        for key, component_label, color in quantities:
            values = []
            for method in METHODS:
                row = next(item for item in full_rows
                           if item["K"] == k and item["method"] == method)
                values.append(float(row[key]))
            bars = ax.bar(x, values, width=.62, bottom=bottoms,
                          color=color, edgecolor="white", linewidth=.7,
                          label=component_label, zorder=3)
            bottoms += np.asarray(values)
            totals += np.asarray(values)
        max_total = max(max_total, float(totals.max()))
        for position, total in zip(x, totals):
            ax.text(position, total * 1.05, f"{total:.1f}",
                    ha="center", va="bottom", fontsize=9)
        ax.set_xticks(x, [method_labels[method] for method in METHODS])
        ax.set_yscale("log")
        ax.text(.04, .94, f"$K={k}$", transform=ax.transAxes,
                ha="left", va="top", fontsize=11)
        ax.grid(axis="y", which="both", alpha=.23)
        ax.set_axisbelow(True)
    upper = 10 ** np.ceil(np.log10(max_total * 1.15))
    for ax in axes:
        ax.set_ylim(10, upper)
    axes[0].set_ylabel("Total time (µs)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3,
               frameon=True, fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, .90))
    fig.savefig(run_dir / "ibm_1x8_timing_components_bar.png", dpi=300,
                bbox_inches="tight")
    fig.savefig(run_dir / "ibm_1x8_timing_components_bar.pdf",
                bbox_inches="tight")
    plt.close(fig)


def job_delay_rows(state: dict) -> list[dict]:
    rows = []
    for method in METHODS:
        jobs = [job for job in state["jobs"] if job["method"] == method]
        metrics = [job.get("ibm_metrics") or {} for job in jobs]
        execution_ns = [item.get("circuits_execution_time_ns") for item in metrics]
        usage = [item.get("usage") or {} for item in metrics]
        rows.append({
            "method": method, "jobs": len(jobs),
            "K_cases_batched_in_same_jobs": "2,3",
            "ibm_circuits_execution_s": (sum(execution_ns) / 1e9
                                          if all(v is not None for v in execution_ns)
                                          else ""),
            "client_wait_s_includes_queue_network_execution":
                sum(job["client_wait_ms"] for job in jobs) / 1000,
            "host_planning_and_update_s_shared_batch":
                sum(job["planning_control_ms"] +
                    job["posterior_update_control_ms"] for job in jobs) / 1000,
            "ibm_qpu_charge_s_as_saved":
                sum(item.get("qpu_charge_time_seconds", 0) for item in usage),
            "charge_status_pending_jobs":
                sum(item.get("status") != "complete" for item in usage),
        })
    return rows


def plot_job_delay(run_dir: Path, rows: list[dict], state: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
    labels = [row["method"] for row in rows]
    colors = [STYLE[method][0] for method in labels]
    measures = (
        ("ibm_circuits_execution_s", "IBM-reported circuit execution", "s on QPU"),
        ("client_wait_s_includes_queue_network_execution",
         "Observed client wait", "s including queue/network"),
    )
    for ax, (key, title, unit) in zip(axes, measures):
        values = [float(row[key]) for row in rows]
        bars = ax.bar(labels, values, color=colors, width=.65)
        ax.bar_label(bars, fmt="%.2f", padding=3, fontsize=9)
        ax.set_title(title)
        ax.set_ylabel(unit)
        ax.set_ylim(0, max(max(values) * 1.17, 1e-6))
        ax.tick_params(axis="x", rotation=15)
        ax.grid(axis="y", alpha=.2)
        ax.set_axisbelow(True)
    fig.suptitle(f"IBM {state['backend']} · full R=60 comparison · "
                 "K=2 and K=3 batched in each job", fontsize=14)
    fig.text(.5, .01,
             "QSP: 60 jobs  ·  Direct Rabi: 60 jobs  ·  ODMD: 1 job. "
             "Client wait includes queue, network, and execution.",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, .055, 1, .92))
    fig.savefig(run_dir / "ibm_job_delay.png", dpi=185)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=ROOT / "runs" / "ibm_32")
    args = parser.parse_args()
    run_dir = args.run_dir.resolve()
    state = json.loads((run_dir / "state.json").read_text(encoding="utf-8"))
    validate_complete(state)
    write_outputs(state, run_dir)
    plot_pe(run_dir, load_csv(run_dir / "pe_by_round.csv"), state)
    posterior = posterior_rows(state)
    save_csv(run_dir / "ibm_posterior_vs_R.csv", posterior)
    plot_posterior(run_dir, posterior, state)
    timing = timing_rows(state)
    save_csv(run_dir / "ibm_timing_components_vs_R.csv", timing)
    plot_timing_components(run_dir, timing, state)
    delay = job_delay_rows(state)
    save_csv(run_dir / "ibm_job_delay.csv", delay)
    plot_job_delay(run_dir, delay, state)
    print(f"Saved four IBM comparison figures and data tables in {run_dir}")


if __name__ == "__main__":
    main()
