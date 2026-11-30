"""Offline checks for the IBM payload, receiver likelihoods, and resume path."""

from __future__ import annotations

import tempfile
import csv
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from qiskit.primitives.containers import SamplerPub
from qiskit.primitives import StatevectorSampler
from qiskit.quantum_info import Statevector
from qiskit_ibm_runtime.fake_provider import FakeSherbrooke

from model import (DEPTH, MAX_TIME_NS, PHASES, T_UNIT_NS, make_case,
                   plan_round, qsp_circuit, qsp_probability)
from receivers import (IMAG_SHOTS, REAL_SHOTS, ROUNDS, odmd_circuit,
                       odmd_horizons_ns, odmd_times_ns, rabi_circuit,
                       rabi_times_ns)
from run import (hardware_counts, initial_state, run_local, sampler_pubs,
                 transpile_circuits, validate_resume, make_plans, write_outputs)


def ideal_probability(circuit, angle: float, bit: int) -> float:
    bound = circuit.assign_parameters([angle]).remove_final_measurements(
        inplace=False)
    return float(Statevector.from_instruction(bound).probabilities([0])[bit])


class ProjectTests(unittest.TestCase):
    def test_shared_qsp_phase_circuit(self):
        self.assertEqual(len(PHASES), DEPTH + 1)
        for angle in (-2.0, -0.7, 0.0, 0.7, 1.9):
            self.assertAlmostEqual(ideal_probability(qsp_circuit(), angle, 1),
                                   float(qsp_probability(angle)), places=11)

    def test_rabi_and_odmd_hadamard_probabilities(self):
        angle = 0.7
        self.assertAlmostEqual(ideal_probability(rabi_circuit(), angle, 1),
                               (1 - np.cos(angle)) / 2, places=11)
        self.assertAlmostEqual(ideal_probability(odmd_circuit("real"), angle, 0),
                               (1 + np.cos(angle / 2)) / 2, places=11)
        self.assertAlmostEqual(ideal_probability(odmd_circuit("imag"), angle, 0),
                               (1 - np.sin(angle / 2)) / 2, places=11)

    def test_corrected_time_cap_and_angle_constraints(self):
        self.assertLess(MAX_TIME_NS, 62.5)
        self.assertGreater(MAX_TIME_NS, 62.4)
        for k in (2, 3):
            case = make_case("1x8", k, .5)
            t, center, _, _ = plan_round(case.prior, case, 0.0)
            self.assertLessEqual(t * T_UNIT_NS, MAX_TIME_NS + 1e-9)
            self.assertLessEqual(t * max(abs(case.rates - center)), np.pi + 1e-9)
            rabi = rabi_times_ns(case.rates)
            self.assertLessEqual(rabi.max(), MAX_TIME_NS + 1e-9)
            self.assertLessEqual(rabi.max() / T_UNIT_NS *
                                 max(abs(case.rates)), np.pi + 1e-9)
            for horizon in odmd_horizons_ns(case.rates):
                times = odmd_times_ns(float(horizon), case.rates)
                self.assertEqual(len(times), ROUNDS)
                self.assertLessEqual(times[-1], MAX_TIME_NS + 1e-9)

    def test_offline_pub_shapes_and_job_layout(self):
        args = SimpleNamespace(mode="local", trials=8, seed=17,
                               backend=None, physical_qubit=0,
                               odmd_training_trials=30)
        state = initial_state(args)
        circuits, target_qubit = transpile_circuits(FakeSherbrooke(), 0)
        self.assertNotEqual(target_qubit, 0)
        expected = {"ODMD": (4, 8 * ROUNDS * 4, [REAL_SHOTS, IMAG_SHOTS,
                                                REAL_SHOTS, IMAG_SHOTS]),
                    "QSP": (2, 8 * 2, [1, 1]),
                    "Direct Rabi": (2, 8 * 2, [DEPTH, DEPTH])}
        for method, (pub_count, bindings, shots) in expected.items():
            plans, _ = make_plans(method, state)
            pubs = sampler_pubs(plans, circuits)
            self.assertEqual(len(pubs), pub_count)
            self.assertEqual(sum(len(plan["theta_rad"]) for plan in plans), bindings)
            self.assertEqual([plan["shots"] for plan in plans], shots)
            for pub in pubs:
                SamplerPub.coerce(pub)

    def test_local_checkpoint_resume_and_posterior_history(self):
        args = SimpleNamespace(mode="local", trials=8, seed=23,
                               backend=None, physical_qubit=0,
                               odmd_training_trials=30,
                               stop_after_round=1)
        state = initial_state(args)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "state.json"
            run_local(state, path, args)
            self.assertEqual(len(state["jobs"]), 3)
            args.stop_after_round = 3
            validate_resume(state, args)
            run_local(state, path, args)
            self.assertEqual(len(state["jobs"]), 7)
            write_outputs(state, Path(directory))
            with (Path(directory) / "odmd_prefix_pe.csv").open(
                    newline="", encoding="utf-8") as stream:
                prefixes = list(csv.DictReader(stream))
            self.assertEqual(len(prefixes), 2 * (ROUNDS - 1))
            with (Path(directory) / "summary.csv").open(
                    newline="", encoding="utf-8") as stream:
                summary = list(csv.DictReader(stream))
            for k in (2, 3):
                final_prefix = next(row for row in prefixes
                                    if int(row["K"]) == k and int(row["R"]) == ROUNDS)
                final_summary = next(row for row in summary
                                     if int(row["K"]) == k and row["method"] == "ODMD")
                self.assertEqual(final_prefix["wrong_decisions"],
                                 final_summary["wrong_decisions"])
                self.assertEqual(float(final_prefix["block_error"]),
                                 float(final_summary["block_error"]))
            self.assertTrue((Path(directory) / "odmd_pe_by_round.png").is_file())
            for case in state["cases"].values():
                self.assertEqual(len(case["QSP"]["rounds"]), 3)
                self.assertEqual(len(case["Direct Rabi"]["rounds"]), 3)
                self.assertEqual(len(case["ODMD"]["estimate"]), 8)
                for method in ("QSP", "Direct Rabi"):
                    for entry in case[method]["rounds"]:
                        self.assertEqual(len(entry["max_posterior"]), 8)
                        self.assertEqual(len(entry["true_posterior"]), 8)
                        self.assertTrue(all(0 <= value <= 1 for value in
                                            entry["true_posterior"]))

    def test_sampler_bitarray_decoding_for_all_three_methods(self):
        args = SimpleNamespace(mode="local", trials=2, seed=31,
                               backend=None, physical_qubit=0,
                               odmd_training_trials=10)
        state = initial_state(args)
        circuits = {"QSP": qsp_circuit(), "Direct Rabi": rabi_circuit(),
                    "ODMD_real": odmd_circuit("real"),
                    "ODMD_imag": odmd_circuit("imag")}
        sampler = StatevectorSampler(seed=47)
        for method in ("ODMD", "QSP", "Direct Rabi"):
            plans, _ = make_plans(method, state)
            job = sampler.run(sampler_pubs(plans, circuits))
            decoded = hardware_counts(job, plans, 2)
            self.assertEqual(len(decoded), len(plans))
            expected_shape = (2, ROUNDS) if method == "ODMD" else (2,)
            for counts, plan in zip(decoded, plans):
                self.assertEqual(np.asarray(counts).shape, expected_shape)
                self.assertTrue(np.all(np.asarray(counts) <= plan["shots"]))


if __name__ == "__main__":
    unittest.main()
