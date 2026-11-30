"""Local validation or explicit IBM submission of 1x4 QSP / ODMD / Rabi."""

from __future__ import annotations

import argparse
import csv
import json
import math
import time
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from model import (DEPTH, MAX_TIME_NS, PHASES, T_UNIT_NS, make_case,
                   plan_round, qsp_circuit, update_posterior)
from receivers import (AMPLITUDE, IMAG_SHOTS, REAL_SHOTS, ROUNDS,
                       binomial_likelihood, odmd_circuit, odmd_decode,
                       odmd_p_zero, odmd_times_ns, plan_rabi, rabi_circuit,
                       rabi_p_one, train_odmd_horizon)

ROOT = Path(__file__).resolve().parent
METHODS = ("QSP", "Direct Rabi", "ODMD")


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def atomic_json(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, default=str), encoding="utf-8")
    tmp.replace(path)


def initial_state(args) -> dict:
    cases = {}
    for k in (2, 3):
        case = make_case("1x4", k, AMPLITUDE)
        truth = np.random.default_rng(args.seed + k * 10000).choice(
            len(case.rates), size=args.trials, p=case.prior).tolist()
        horizon, scores = train_odmd_horizon(
            case, args.odmd_training_trials, args.seed + k * 10000 + 1)
        posterior = np.tile(case.prior, (args.trials, 1)).tolist()
        cases[str(k)] = {
            "K": k, "truth": truth,
            "QSP": {"posterior": posterior, "running_max_t": [0.0] * args.trials,
                    "rounds": []},
            "Direct Rabi": {"posterior": posterior, "rounds": []},
            "ODMD": {"horizon_ns": horizon,
                     "times_ns": odmd_times_ns(horizon, case.rates).tolist(),
                     "training_scores": scores, "real_plus": None,
                     "imag_plus": None, "estimate": None},
        }
    return {"schema": 1, "mode": args.mode, "format": "1x4", "A": AMPLITUDE,
            "d": DEPTH, "R": ROUNDS, "time_cap_ns": MAX_TIME_NS,
            "trials": args.trials, "seed": args.seed,
            "odmd_training_trials": args.odmd_training_trials,
            "backend": args.backend, "physical_qubit": args.physical_qubit,
            "odmd_target_qubit": None, "cases": cases,
            "pending": None, "jobs": [], "created_utc": utc_now()}


def validate_resume(state: dict, args) -> None:
    wanted = {"mode": args.mode, "trials": args.trials, "seed": args.seed,
              "odmd_training_trials": args.odmd_training_trials,
              "physical_qubit": args.physical_qubit}
    for key, value in wanted.items():
        if state.get(key) != value:
            raise ValueError(f"Run directory has {key}={state.get(key)!r}, "
                             f"but command asks for {value!r}")
    if args.backend and state["backend"] and args.backend != state["backend"]:
        raise ValueError("Backend differs from saved run")
    if (state["format"], state["A"], state["d"], state["R"], state["time_cap_ns"]) != (
            "1x4", AMPLITUDE, DEPTH, ROUNDS, MAX_TIME_NS):
        raise ValueError("Run configuration differs from this fixed project")


def plan_qsp(state: dict) -> list[dict]:
    plans = []
    for key, config in state["cases"].items():
        case = make_case("1x4", int(key), AMPLITUDE)
        receiver = config["QSP"]
        times, centers, angles, probs = [], [], [], []
        for i, posterior in enumerate(receiver["posterior"]):
            t, center, theta, p_one = plan_round(
                np.asarray(posterior, dtype=float), case,
                float(receiver["running_max_t"][i]))
            times.append(float(t * T_UNIT_NS))
            centers.append(float(center))
            angles.append(float(theta[config["truth"][i]]))
            probs.append(p_one.tolist())
        plans.append({"K": int(key), "method": "QSP", "time_ns": times,
                      "center": centers, "theta_rad": angles, "p_one": probs,
                      "shots": 1})
    return plans


def plan_direct_rabi(state: dict) -> list[dict]:
    plans = []
    for key, config in state["cases"].items():
        case = make_case("1x4", int(key), AMPLITUDE)
        times, angles = [], []
        for i, posterior in enumerate(config["Direct Rabi"]["posterior"]):
            t, _ = plan_rabi(np.asarray(posterior, dtype=float), case.rates)
            times.append(t)
            angles.append(float(t / T_UNIT_NS * case.rates[config["truth"][i]]))
        plans.append({"K": int(key), "method": "Direct Rabi",
                      "time_ns": times, "theta_rad": angles, "shots": DEPTH})
    return plans


def plan_odmd(state: dict) -> list[dict]:
    plans = []
    for key, config in state["cases"].items():
        case = make_case("1x4", int(key), AMPLITUDE)
        times = np.asarray(config["ODMD"]["times_ns"], dtype=float)
        truth = np.asarray(config["truth"], dtype=int)
        angles = (times[None, :] / T_UNIT_NS * case.rates[truth, None]).reshape(-1)
        for quadrature, shots in (("real", REAL_SHOTS), ("imag", IMAG_SHOTS)):
            plans.append({"K": int(key), "method": "ODMD",
                          "quadrature": quadrature, "theta_rad": angles.tolist(),
                          "shots": shots, "shape": [state["trials"], ROUNDS]})
    return plans


def make_plans(method: str, state: dict) -> list[dict]:
    start = time.perf_counter_ns()
    plans = {"QSP": plan_qsp, "Direct Rabi": plan_direct_rabi,
             "ODMD": plan_odmd}[method](state)
    return plans, (time.perf_counter_ns() - start) / 1e6


def local_results(state: dict, method: str, plans: list[dict]) -> list:
    results = []
    round_index = (len(state["cases"]["2"][method]["rounds"])
                   if method != "ODMD" else 0)
    for index, plan in enumerate(plans):
        case = make_case("1x4", plan["K"], AMPLITUDE)
        config = state["cases"][str(plan["K"])]
        truth = np.asarray(config["truth"], dtype=int)
        rng = np.random.default_rng(state["seed"] + 100000 * (index + 1)
                                    + 1000 * round_index + {"QSP": 1,
                                      "Direct Rabi": 2, "ODMD": 3}[method])
        if method == "QSP":
            p_true = np.asarray(plan["p_one"])[np.arange(state["trials"]), truth]
            results.append((rng.random(state["trials"]) < p_true).astype(int).tolist())
        elif method == "Direct Rabi":
            p_true = rabi_p_one(np.asarray(plan["time_ns"]), case.rates)[
                np.arange(state["trials"]), truth]
            results.append(rng.binomial(DEPTH, p_true).tolist())
        else:
            times = np.asarray(config["ODMD"]["times_ns"])
            real_p, imag_p = odmd_p_zero(times, case.rates)
            p_true = (real_p if plan["quadrature"] == "real" else imag_p)[
                :, truth].T
            results.append(rng.binomial(plan["shots"], p_true).tolist())
    return results


def apply_results(state: dict, method: str, plans: list[dict], results: list) -> None:
    if len(results) != len(plans):
        raise ValueError("Incorrect number of PUB results")
    if method == "ODMD":
        grouped = {}
        for plan, values in zip(plans, results):
            counts = np.asarray(values, dtype=int)
            if (counts.shape != (state["trials"], ROUNDS) or
                    np.any((counts < 0) | (counts > plan["shots"]))):
                raise ValueError("Invalid ODMD count matrix")
            grouped[(plan["K"], plan["quadrature"])] = counts
        for key, config in state["cases"].items():
            case = make_case("1x4", int(key), AMPLITUDE)
            receiver = config["ODMD"]
            real = grouped[(int(key), "real")]
            imag = grouped[(int(key), "imag")]
            receiver["real_plus"] = real.tolist()
            receiver["imag_plus"] = imag.tolist()
            receiver["estimate"] = odmd_decode(
                real, imag, np.asarray(receiver["times_ns"]),
                case.rates, case.prior).tolist()
        return

    for plan, values in zip(plans, results):
        config = state["cases"][str(plan["K"])]
        case = make_case("1x4", plan["K"], AMPLITUDE)
        receiver = config[method]
        counts = np.asarray(values, dtype=int)
        if counts.shape != (state["trials"],) or np.any(
                (counts < 0) | (counts > plan["shots"])):
            raise ValueError("Invalid QSP/Rabi count vector")
        posterior = np.asarray(receiver["posterior"], dtype=float)
        if method == "QSP":
            p_one = np.asarray(plan["p_one"], dtype=float)
            for i, bit in enumerate(counts):
                posterior[i] = update_posterior(
                    posterior[i], p_one[i], int(bit))
            receiver["running_max_t"] = np.maximum(
                receiver["running_max_t"],
                np.asarray(plan["time_ns"]) / T_UNIT_NS).tolist()
        else:
            likelihood = binomial_likelihood(
                rabi_p_one(np.asarray(plan["time_ns"]), case.rates))
            for i, count in enumerate(counts):
                posterior[i] *= likelihood[i, count]
                posterior[i] /= posterior[i].sum()
        receiver["posterior"] = posterior.tolist()
        truth = np.asarray(config["truth"], dtype=int)
        receiver["rounds"].append({
            "round": len(receiver["rounds"]) + 1,
            "time_ns": plan["time_ns"], "theta_rad": plan["theta_rad"],
            "center_signal": plan.get("center"),
            "outcome": counts.tolist(),
            "map_index": posterior.argmax(axis=1).tolist(),
            "max_posterior": posterior.max(axis=1).tolist(),
            "true_posterior": posterior[np.arange(state["trials"]), truth].tolist(),
        })


def transpile_circuits(backend, physical_qubit: int):
    from qiskit.transpiler import generate_preset_pass_manager

    if physical_qubit < 0 or physical_qubit >= backend.num_qubits:
        raise ValueError("physical-qubit is outside backend")
    neighbors = {v if u == physical_qubit else u
                 for u, v in backend.coupling_map.get_edges()
                 if u == physical_qubit or v == physical_qubit}
    if not neighbors:
        raise ValueError("Selected qubit has no ODMD controlled-gate neighbor")
    target_qubit = int(sorted(neighbors)[0])
    single = generate_preset_pass_manager(
        backend=backend, optimization_level=1, initial_layout=[physical_qubit])
    pair = generate_preset_pass_manager(
        backend=backend, optimization_level=1,
        initial_layout=[physical_qubit, target_qubit])
    circuits = {"QSP": single.run(qsp_circuit()),
                "Direct Rabi": single.run(rabi_circuit()),
                "ODMD_real": pair.run(odmd_circuit("real")),
                "ODMD_imag": pair.run(odmd_circuit("imag"))}
    return circuits, target_qubit


def circuit_timing_estimate(circuit, backend) -> dict:
    """Best-effort sum of target instruction durations, not elapsed QPU time."""
    gate_ns = measure_ns = 0.0
    unknown = []
    for instruction in circuit.data:
        name = instruction.operation.name
        qargs = tuple(circuit.find_bit(qubit).index for qubit in instruction.qubits)
        try:
            duration = backend.target[name][qargs].duration
        except (KeyError, IndexError, TypeError, AttributeError):
            duration = None
        if duration is None:
            unknown.append({"operation": name, "qubits": list(qargs)})
        elif name == "measure":
            measure_ns += float(duration) * 1e9
        else:
            gate_ns += float(duration) * 1e9
    return {"gate_instruction_sum_ns_per_shot": gate_ns,
            "measurement_instruction_sum_ns_per_shot": measure_ns,
            "unknown_duration_instructions": unknown,
            "scope": "backend target estimate; not actual per-job sensing/readout latency"}


def sampler_pubs(plans: list[dict], circuits: dict) -> list[tuple]:
    pubs = []
    for plan in plans:
        name = ("ODMD_" + plan["quadrature"] if plan["method"] == "ODMD"
                else plan["method"])
        parameters = np.asarray(plan["theta_rad"], dtype=float)[:, None]
        pubs.append((circuits[name], parameters, plan["shots"]))
    return pubs


def hardware_counts(job, plans: list[dict], trials: int) -> list:
    result = job.result()
    if len(result) != len(plans):
        raise ValueError("Unexpected number of IBM PUB results")
    output = []
    for pub, plan in zip(result, plans):
        bits = pub.data.c
        expected = trials * ROUNDS if plan["method"] == "ODMD" else trials
        if bits.shape != (expected,) or bits.num_shots != plan["shots"]:
            raise ValueError(f"Unexpected BitArray {bits.shape}, {bits.num_shots} shots")
        count_bit = "0" if plan["method"] == "ODMD" else "1"
        counts = [sum(bit == count_bit for bit in bits.get_bitstrings(loc=i))
                  for i in range(expected)]
        output.append((np.asarray(counts).reshape(trials, ROUNDS).tolist()
                       if plan["method"] == "ODMD" else counts))
    return output


def run_hardware(state: dict, state_path: Path, args) -> None:
    # No account connection or job submission is reachable without --submit.
    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2

    service = QiskitRuntimeService(name=args.account_name,
                                   plans_preference=["open"])
    backend = (service.backend(state["backend"]) if state["backend"]
               else service.least_busy(operational=True, simulator=False))
    if backend.configuration().simulator:
        raise ValueError("IBM hardware mode selected a simulator")
    circuits, target_qubit = transpile_circuits(backend, args.physical_qubit)
    if state["odmd_target_qubit"] is not None and (
            state["odmd_target_qubit"] != target_qubit):
        raise ValueError("Selected ODMD target qubit differs from saved run")
    state["backend"] = backend.name
    state["odmd_target_qubit"] = target_qubit
    state["circuit_timing_estimates"] = {
        name: circuit_timing_estimate(circuit, backend)
        for name, circuit in circuits.items()}
    atomic_json(state_path, state)
    sampler = SamplerV2(mode=backend)

    def stage(method: str, round_number: int | None) -> None:
        if state["pending"] is not None:
            pending = state["pending"]
            if (pending["method"], pending["round"]) != (method, round_number):
                raise ValueError("Saved pending IBM job belongs to another stage")
            job = service.job(pending["job_id"])
            print(f"Retrieving IBM job {job.job_id()}", flush=True)
        else:
            plans, planning_ms = make_plans(method, state)
            pubs = sampler_pubs(plans, circuits)
            job = sampler.run(pubs)
            pending = {"method": method, "round": round_number,
                       "job_id": job.job_id(), "plans": plans,
                       "planning_control_ms": planning_ms,
                       "submitted_utc": utc_now(),
                       "pub_count": len(pubs),
                       "parameter_bindings": sum(len(p["theta_rad"]) for p in plans),
                       "one_shot_equivalents": sum(len(p["theta_rad"]) * p["shots"]
                                                   for p in plans)}
            state["pending"] = pending
            atomic_json(state_path, state)
            print(f"Submitted {method} round {round_number}: {job.job_id()}",
                  flush=True)
        wait_start = time.perf_counter_ns()
        counts = hardware_counts(job, pending["plans"], state["trials"])
        client_wait_ms = (time.perf_counter_ns() - wait_start) / 1e6
        try:
            metrics = json.loads(json.dumps(job.metrics(), default=str))
            metrics_error = None
        except Exception as exc:
            metrics, metrics_error = None, f"{type(exc).__name__}: {exc}"
        update_start = time.perf_counter_ns()
        apply_results(state, method, pending["plans"], counts)
        update_ms = (time.perf_counter_ns() - update_start) / 1e6
        state["jobs"].append({
            **{key: value for key, value in pending.items() if key != "plans"},
            "completed_utc": utc_now(), "client_wait_ms": client_wait_ms,
            "posterior_update_control_ms": update_ms,
            "ibm_metrics": metrics, "ibm_metrics_error": metrics_error})
        state["pending"] = None
        atomic_json(state_path, state)
        write_outputs(state, state_path.parent)
        print(f"Completed {method} round {round_number}", flush=True)

    if state["cases"]["2"]["ODMD"]["estimate"] is None:
        stage("ODMD", None)
    for round_number in range(1, args.stop_after_round + 1):
        if len(state["cases"]["2"]["QSP"]["rounds"]) < round_number:
            stage("QSP", round_number)
        if len(state["cases"]["2"]["Direct Rabi"]["rounds"]) < round_number:
            stage("Direct Rabi", round_number)


def run_local(state: dict, state_path: Path, args) -> None:
    def stage(method: str, round_number: int | None) -> None:
        plans, planning_ms = make_plans(method, state)
        counts = local_results(state, method, plans)
        start = time.perf_counter_ns()
        apply_results(state, method, plans, counts)
        update_ms = (time.perf_counter_ns() - start) / 1e6
        state["jobs"].append({"method": method, "round": round_number,
                              "job_id": None, "planning_control_ms": planning_ms,
                              "posterior_update_control_ms": update_ms,
                              "client_wait_ms": 0.0, "ibm_metrics": None,
                              "pub_count": len(plans),
                              "parameter_bindings": sum(len(p["theta_rad"])
                                                        for p in plans),
                              "one_shot_equivalents": sum(len(p["theta_rad"]) *
                                                          p["shots"] for p in plans)})
        atomic_json(state_path, state)
        write_outputs(state, state_path.parent)

    if state["cases"]["2"]["ODMD"]["estimate"] is None:
        stage("ODMD", None)
    for round_number in range(1, args.stop_after_round + 1):
        if len(state["cases"]["2"]["QSP"]["rounds"]) < round_number:
            stage("QSP", round_number)
        if len(state["cases"]["2"]["Direct Rabi"]["rounds"]) < round_number:
            stage("Direct Rabi", round_number)
        print(f"Completed local round {round_number}/{args.stop_after_round}",
              flush=True)


def wilson(errors: int, trials: int) -> tuple[float, float]:
    z = 1.959963984540054
    p = errors / trials
    denominator = 1 + z * z / trials
    center = (p + z * z / (2 * trials)) / denominator
    radius = z * math.sqrt(p * (1 - p) / trials + z * z /
                           (4 * trials * trials)) / denominator
    return center - radius, center + radius


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_outputs(state: dict, out: Path) -> None:
    summary, trace, timing, round_errors = [], [], [], []
    for key, config in state["cases"].items():
        truth = np.asarray(config["truth"], dtype=int)
        for method in METHODS:
            receiver = config[method]
            if method == "ODMD":
                if receiver["estimate"] is None:
                    continue
                estimates = np.asarray(receiver["estimate"], dtype=int)
                rounds = ROUNDS
                nominal_us = DEPTH * sum(receiver["times_ns"]) / 1000.0
                readouts = DEPTH * ROUNDS
                real = np.asarray(receiver["real_plus"], dtype=int)
                imag = np.asarray(receiver["imag_plus"], dtype=int)
                times = np.asarray(receiver["times_ns"], dtype=float)
                case = make_case("1x4", int(key), AMPLITUDE)
                for prefix in range(2, ROUNDS + 1):
                    prefix_estimates = odmd_decode(
                        real[:, :prefix], imag[:, :prefix], times[:prefix],
                        case.rates, case.prior)
                    errors = int(np.count_nonzero(prefix_estimates != truth))
                    low, high = wilson(errors, state["trials"])
                    round_errors.append({
                        "mode": state["mode"], "backend": state["backend"] or "local",
                        "K": int(key), "method": method, "R": prefix,
                        "d": DEPTH, "trials": state["trials"],
                        "wrong_decisions": errors,
                        "block_error": errors / state["trials"],
                        "block_error_wilson_low": low,
                        "block_error_wilson_high": high,
                        "signal_queries_per_trial": prefix * DEPTH,
                        "last_time_ns": float(times[prefix - 1]),
                        "time_selection": "prefix of the R=10 offline-optimized grid",
                    })
                if not np.array_equal(prefix_estimates, estimates):
                    raise AssertionError("ODMD R=10 prefix differs from final decode")
            else:
                rounds = len(receiver["rounds"])
                if not rounds:
                    continue
                estimates = np.asarray(receiver["rounds"][-1]["map_index"])
                nominal_us = DEPTH * np.mean(np.sum(
                    [entry["time_ns"] for entry in receiver["rounds"]], axis=0)) / 1000
                readouts = rounds * (1 if method == "QSP" else DEPTH)
                for entry in receiver["rounds"]:
                    errors = int(np.count_nonzero(
                        np.asarray(entry["map_index"], dtype=int) != truth))
                    low, high = wilson(errors, state["trials"])
                    round_errors.append({
                        "mode": state["mode"], "backend": state["backend"] or "local",
                        "K": int(key), "method": method, "R": entry["round"],
                        "d": DEPTH, "trials": state["trials"],
                        "wrong_decisions": errors,
                        "block_error": errors / state["trials"],
                        "block_error_wilson_low": low,
                        "block_error_wilson_high": high,
                        "signal_queries_per_trial": entry["round"] * DEPTH,
                        "last_time_ns": "",
                        "time_selection": "adaptive after prior Bayesian round",
                    })
                    for i in range(state["trials"]):
                        trace.append({"K": int(key), "method": method,
                                      "round": entry["round"], "trial": i,
                                      "true_index": int(truth[i]),
                                      "map_index": entry["map_index"][i],
                                      "max_posterior": entry["max_posterior"][i],
                                      "true_posterior": entry["true_posterior"][i],
                                      "selected_time_ns": entry["time_ns"][i],
                                      "center_signal": (
                                          entry["center_signal"][i]
                                          if entry.get("center_signal") is not None
                                          else ""),
                                      "outcome_or_one_count": entry["outcome"][i]})
            errors = int(np.count_nonzero(estimates != truth))
            low, high = wilson(errors, state["trials"])
            summary.append({"mode": state["mode"], "backend": state["backend"]
                            or "local", "K": int(key), "A": AMPLITUDE,
                            "method": method, "d": DEPTH, "R": rounds,
                            "trials": state["trials"], "wrong_decisions": errors,
                            "block_error": errors / state["trials"],
                            "se_proxy_bits_per_block": int(key) *
                                (1 - errors / state["trials"]) * math.log2(4),
                            "block_error_wilson_low": low,
                            "block_error_wilson_high": high,
                            "mean_nominal_model_sensing_us": nominal_us,
                            "readouts_per_trial": readouts,
                            "time_cap_ns": MAX_TIME_NS})
    for job in state["jobs"]:
        metrics = job.get("ibm_metrics") or {}
        usage = metrics.get("usage") or {}
        if not isinstance(usage, dict):
            usage = {"raw": usage}
        timing.append({"method": job["method"], "round": job["round"],
                       "job_id": job["job_id"], "backend": state["backend"],
                       "pub_count": job["pub_count"],
                       "parameter_bindings": job["parameter_bindings"],
                       "one_shot_equivalents": job["one_shot_equivalents"],
                       "host_planning_control_ms": job["planning_control_ms"],
                       "host_posterior_update_control_ms":
                           job["posterior_update_control_ms"],
                       "client_wait_ms_includes_queue_network_execution":
                           job["client_wait_ms"],
                       "ibm_qpu_charge_time_seconds": usage.get(
                           "qpu_charge_time_seconds", usage.get("quantum_seconds")),
                       "ibm_charge_status": usage.get("status"),
                       "ibm_circuits_execution_time_seconds": (
                           metrics["circuits_execution_time_ns"] / 1e9
                           if metrics.get("circuits_execution_time_ns") is not None
                           else ""),
                       "ibm_timestamps_json": json.dumps(
                           metrics.get("timestamps"), default=str),
                       "submitted_utc": job.get("submitted_utc"),
                       "completed_utc": job.get("completed_utc")})
    write_csv(out / "summary.csv", summary)
    write_csv(out / "posterior_trace.csv", trace)
    write_csv(out / "job_timing.csv", timing)
    write_csv(out / "pe_by_round.csv", round_errors)
    odmd_errors = [row for row in round_errors if row["method"] == "ODMD"]
    write_csv(out / "odmd_prefix_pe.csv", odmd_errors)
    if odmd_errors:
        fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.2), sharey=True)
        for ax, k in zip(axes, (2, 3)):
            rows = sorted((row for row in odmd_errors if row["K"] == k),
                          key=lambda row: row["R"])
            ax.plot([row["R"] for row in rows],
                    [row["block_error"] for row in rows], "-o",
                    color="#8a4bb0")
            ax.set_title(f"1×4, K={k}")
            ax.set_xlabel("ODMD time points used (R)")
            ax.set_xticks(range(2, ROUNDS + 1))
            ax.set_ylim(0, 1)
            ax.grid(alpha=0.25)
        axes[0].set_ylabel("Observed block-error fraction")
        fig.suptitle(f"{state['mode'].title()} ODMD prefixes from one R=10 job · "
                     f"{state['trials']} trials per case")
        fig.tight_layout()
        fig.savefig(out / "odmd_pe_by_round.png", dpi=170)
        plt.close(fig)
    if round_errors:
        fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.2), sharey=True)
        for ax, k in zip(axes, (2, 3)):
            for method, color, style in (("QSP", "#1769a4", "-o"),
                                         ("Direct Rabi", "#df7918", "-s"),
                                         ("ODMD", "#8a4bb0", "-^")):
                rows = sorted((row for row in round_errors
                               if row["K"] == k and row["method"] == method),
                              key=lambda row: row["R"])
                if rows:
                    ax.plot([row["R"] for row in rows],
                            [row["block_error"] for row in rows], style,
                            color=color, label=method)
            ax.set_title(f"1×4, K={k}")
            ax.set_xlabel("Rounds / ODMD time points (R)")
            ax.set_xticks(range(1, ROUNDS + 1))
            ax.set_ylim(0, 1)
            ax.grid(alpha=0.25)
        axes[0].set_ylabel("Observed block-error fraction")
        axes[0].legend(fontsize=8)
        fig.suptitle(f"{state['mode'].title()} receiver error by R · "
                     f"{state['trials']} trials per case")
        fig.tight_layout()
        fig.savefig(out / "pe_by_round.png", dpi=170)
        plt.close(fig)
    breakdown = []
    estimates = state.get("circuit_timing_estimates", {})
    for row in summary:
        method = row["method"]
        jobs = [job for job in state["jobs"] if job["method"] == method]
        usage = []
        circuit_execution = []
        pending_charge = 0
        for job in jobs:
            metrics = job.get("ibm_metrics") or {}
            raw = metrics.get("usage") or {}
            if isinstance(raw, dict):
                charge = raw.get("qpu_charge_time_seconds",
                                 raw.get("quantum_seconds"))
                if charge is not None:
                    usage.append(float(charge))
                if raw.get("status") == "pending":
                    pending_charge += 1
            if metrics.get("circuits_execution_time_ns") is not None:
                circuit_execution.append(
                    float(metrics["circuits_execution_time_ns"]) / 1e9)
        if method == "ODMD":
            real = estimates.get("ODMD_real", {})
            imag = estimates.get("ODMD_imag", {})
            gate_ns = ROUNDS * (
                REAL_SHOTS * real.get("gate_instruction_sum_ns_per_shot", 0)
                + IMAG_SHOTS * imag.get("gate_instruction_sum_ns_per_shot", 0))
            measurement_ns = ROUNDS * (
                REAL_SHOTS * real.get("measurement_instruction_sum_ns_per_shot", 0)
                + IMAG_SHOTS * imag.get("measurement_instruction_sum_ns_per_shot", 0))
        else:
            estimate = estimates.get(method, {})
            gate_ns = row["readouts_per_trial"] * estimate.get(
                "gate_instruction_sum_ns_per_shot", 0)
            measurement_ns = row["readouts_per_trial"] * estimate.get(
                "measurement_instruction_sum_ns_per_shot", 0)
        breakdown.append({
            "mode": state["mode"], "K": row["K"], "method": method,
            "rounds_complete": row["R"],
            "nominal_model_signal_exposure_us_per_trial":
                row["mean_nominal_model_sensing_us"],
            "backend_target_gate_sum_estimate_us_per_trial":
                gate_ns / 1000 if estimates else "",
            "backend_target_measurement_sum_estimate_us_per_trial":
                measurement_ns / 1000 if estimates else "",
            "measured_host_planning_control_ms_shared_batch": sum(
                job["planning_control_ms"] for job in jobs),
            "measured_host_update_decode_control_ms_shared_batch": sum(
                job["posterior_update_control_ms"] for job in jobs),
            "client_wait_s_includes_queue_network_execution_shared_batch": sum(
                job["client_wait_ms"] for job in jobs) / 1000,
            "ibm_reported_qpu_usage_s_shared_batch": sum(usage) if usage else "",
            "ibm_reported_circuits_execution_s_shared_batch": (
                sum(circuit_execution) if circuit_execution else ""),
            "ibm_charge_status_pending_jobs": pending_charge,
            "timing_scope": "model exposure, target estimates, host wall time, "
                            "and IBM job usage are distinct quantities",
        })
    write_csv(out / "timing_breakdown.csv", breakdown)
    if len(summary) == 6 and all(row["R"] == ROUNDS for row in summary):
        fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.4), sharey=True)
        colors = {"QSP": "#1769a4", "Direct Rabi": "#df7918",
                  "ODMD": "#8a4bb0"}
        for ax, k in zip(axes, (2, 3)):
            subset = [row for row in summary if row["K"] == k]
            ax.bar([row["method"] for row in subset],
                   [row["block_error"] for row in subset],
                   color=[colors[row["method"]] for row in subset])
            ax.set_title(f"1×4, K={k}, d=31, R=10")
            ax.set_ylim(0, 1)
            ax.tick_params(axis="x", rotation=20)
            ax.grid(axis="y", alpha=0.25)
        axes[0].set_ylabel("Observed block-error fraction")
        fig.suptitle(f"{state['mode'].title()} receiver comparison · "
                     f"{state['trials']} trials per case")
        fig.tight_layout()
        fig.savefig(out / "block_error_comparison.png", dpi=170)
        plt.close(fig)
        fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.4), sharey=False)
        for ax, k in zip(axes, (2, 3)):
            subset = [row for row in summary if row["K"] == k]
            ax.bar([row["method"] for row in subset],
                   [row["se_proxy_bits_per_block"] for row in subset],
                   color=[colors[row["method"]] for row in subset])
            ax.set_title(f"1×4, K={k}, d=31, R=10")
            ax.set_ylim(0, k * math.log2(4))
            ax.tick_params(axis="x", rotation=20)
            ax.grid(axis="y", alpha=0.25)
        axes[0].set_ylabel("K(1−Pe)log₂(4) (bits per block)")
        fig.suptitle(f"{state['mode'].title()} block-success SE proxy · "
                     f"{state['trials']} trials per case")
        fig.tight_layout()
        fig.savefig(out / "se_proxy_comparison.png", dpi=170)
        plt.close(fig)
    if trace:
        fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
        for ax, k in zip(axes, (2, 3)):
            for method, color in (("QSP", "#1769a4"),
                                  ("Direct Rabi", "#df7918")):
                x = sorted({row["round"] for row in trace
                            if row["K"] == k and row["method"] == method})
                if not x:
                    continue
                maxima = [np.mean([row["max_posterior"] for row in trace
                                   if row["K"] == k and row["method"] == method
                                   and row["round"] == r]) for r in x]
                truths = [np.mean([row["true_posterior"] for row in trace
                                  if row["K"] == k and row["method"] == method
                                  and row["round"] == r]) for r in x]
                ax.plot(x, maxima, "-o", color=color, label=f"{method} max")
                ax.plot(x, truths, "--", color=color, label=f"{method} true")
            ax.set_title(f"K={k}")
            ax.set_xlabel("Bayesian round")
            ax.set_ylim(0, 1)
            ax.grid(alpha=0.25)
        axes[0].set_ylabel("Mean posterior probability")
        axes[0].legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(out / "posterior_by_round.png", dpi=170)
        plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("local", "hardware"), default="local")
    parser.add_argument("--submit", action="store_true",
                        help="Required to allow real IBM jobs")
    parser.add_argument("--report-only", action="store_true",
                        help="Regenerate saved reports without connecting to IBM")
    parser.add_argument("--account-name")
    parser.add_argument("--backend")
    parser.add_argument("--physical-qubit", type=int, default=0)
    parser.add_argument("--trials", type=int, default=32)
    parser.add_argument("--seed", type=int, default=20260919)
    parser.add_argument("--odmd-training-trials", type=int, default=1000)
    parser.add_argument("--stop-after-round", type=int, default=ROUNDS)
    parser.add_argument("--run-dir", type=Path)
    args = parser.parse_args()
    if args.report_only:
        if args.submit or args.run_dir is None:
            parser.error("--report-only requires --run-dir and forbids --submit")
        out = args.run_dir.resolve()
        state_path = out / "state.json"
        if not state_path.is_file():
            parser.error(f"No saved run at {state_path}")
        state = json.loads(state_path.read_text(encoding="utf-8"))
        write_outputs(state, out)
        print(f"Regenerated reports in {out}", flush=True)
        return
    if args.mode == "hardware" and (not args.submit or not args.account_name):
        parser.error("Hardware requires --submit and --account-name")
    if args.mode == "local" and args.submit:
        parser.error("--submit is only valid in hardware mode")
    if args.trials < 2 or args.odmd_training_trials < 2:
        parser.error("Use at least two test and ODMD training trials")
    if not 1 <= args.stop_after_round <= ROUNDS:
        parser.error("stop-after-round must be in 1..10")
    out = (args.run_dir or ROOT / "runs" / args.mode).resolve()
    out.mkdir(parents=True, exist_ok=True)
    state_path = out / "state.json"
    if state_path.exists():
        state = json.loads(state_path.read_text(encoding="utf-8"))
        validate_resume(state, args)
    else:
        state = initial_state(args)
        atomic_json(state_path, state)
    if args.mode == "hardware":
        run_hardware(state, state_path, args)
    else:
        run_local(state, state_path, args)
    write_outputs(state, out)
    print(f"Saved results in {out}", flush=True)


if __name__ == "__main__":
    main()
