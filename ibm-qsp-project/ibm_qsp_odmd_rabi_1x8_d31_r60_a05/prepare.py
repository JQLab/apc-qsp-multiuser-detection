"""Offline fake-backend transpilation and IBM workload plan; never contacts IBM."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from types import SimpleNamespace

from qiskit.primitives.containers import SamplerPub
from qiskit_ibm_runtime.fake_provider import FakeSherbrooke

from receivers import AMPLITUDE, ROUNDS
from run import (DEPTH, ROOT, circuit_timing_estimate, initial_state,
                 make_plans, sampler_pubs, transpile_circuits)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=int, default=32)
    parser.add_argument("--odmd-training-trials", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=20260919)
    parser.add_argument("--physical-qubit", type=int, default=0)
    parser.add_argument("--output", type=Path, default=ROOT / "hardware_plan.json")
    args = parser.parse_args()
    if args.trials < 2 or args.odmd_training_trials < 2:
        parser.error("Use at least two trials")
    fake = FakeSherbrooke()
    circuits, target_qubit = transpile_circuits(fake, args.physical_qubit)
    offline_args = SimpleNamespace(mode="hardware", trials=args.trials,
                                   seed=args.seed, backend=fake.name,
                                   physical_qubit=args.physical_qubit,
                                   odmd_training_trials=args.odmd_training_trials)
    state = initial_state(offline_args)
    layouts = {}
    for method in ("ODMD", "QSP", "Direct Rabi"):
        plans, _ = make_plans(method, state)
        pubs = sampler_pubs(plans, circuits)
        for pub in pubs:
            SamplerPub.coerce(pub)
        layouts[method] = {
            "pubs_per_job": len(pubs),
            "bindings_per_job": sum(len(plan["theta_rad"]) for plan in plans),
            "shots_per_pub": [plan["shots"] for plan in plans],
            "one_shot_equivalents_per_job": sum(
                len(plan["theta_rad"]) * plan["shots"] for plan in plans),
            "jobs": 1 if method == "ODMD" else ROUNDS,
        }
    plan = {
        "status": "offline only; no IBM account connection or job submission",
        "source": "qsp_odmd_rabi_sequential_collision_free",
        "format": "1x8", "K": [2, 3], "A": AMPLITUDE,
        "d": DEPTH, "R": ROUNDS, "trials_per_case": args.trials,
        "strict_time_cap_ns": state["time_cap_ns"],
        "same_truth_trials_across_receivers": True,
        "job_layout": layouts,
        "maximum_sequential_jobs": sum(item["jobs"] for item in layouts.values()),
        "total_one_shot_equivalents": sum(
            item["jobs"] * item["one_shot_equivalents_per_job"]
            for item in layouts.values()),
        "fake_backend": fake.name,
        "fake_physical_qubits": [args.physical_qubit, target_qubit],
        "fake_isa_operations": {name: dict(circuit.count_ops())
                                for name, circuit in circuits.items()},
        "fake_target_duration_estimates": {
            name: circuit_timing_estimate(circuit, fake)
            for name, circuit in circuits.items()},
        "timing_note": "Target durations are estimates; actual sensing/control/"
                       "readout cannot be separated from IBM job metrics.",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(plan, indent=2), encoding="utf-8")
    print(f"Saved offline plan: {args.output.resolve()}")
    print(f"{plan['maximum_sequential_jobs']} possible IBM jobs; "
          f"{plan['total_one_shot_equivalents']} one-shot equivalents")


if __name__ == "__main__":
    main()
