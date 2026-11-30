"""Verify saved hardware results without Qiskit, IBM access, or file writes."""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BUNDLE = ROOT / "ibm-qsp-project"
PROJECTS = {"1x4": "ibm_qsp_odmd_rabi_1x4_d31_r10",
            "1x8": "ibm_qsp_odmd_rabi_1x8_d31_r60_a05"}
EXPECTED = {("1x4", 2): (8, 15, 8), ("1x4", 3): (4, 19, 15),
            ("1x8", 2): (10, 29, 24), ("1x8", 3): (19, 31, 28)}
METHODS = ("APC-QSP", "Qubit-JMLD", "ABR")


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def read_csv(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def close(actual, expected, context: str) -> None:
    require(math.isfinite(float(actual)) and math.isclose(
        float(actual), float(expected), rel_tol=1e-9, abs_tol=1e-11), context)


def source_hashes() -> dict[str, str]:
    return {p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(BUNDLE.rglob("*"))
            if p.is_file() and "__pycache__" not in p.parts}


def verify_manifest() -> dict[str, str]:
    record = json.loads((ROOT / "source-manifest.json").read_text(encoding="utf-8"))
    records = record["files"] if isinstance(record, dict) else record
    expected = {item["path"].replace("\\", "/"): item["sha256"] for item in records}
    actual = source_hashes()
    require(actual == expected, "Bundled files differ from source-manifest.json")
    return actual


def candidate_rates(order: int, users: int, amplitude: float) -> np.ndarray:
    codes = np.asarray([(users + 1) ** m for m in range(order)], dtype=float)
    symbols = 2 * (codes - codes[0]) / (codes[-1] - codes[0]) - 1
    return np.asarray([amplitude * sum(symbols[m] for m in candidate)
                       for candidate in itertools.combinations_with_replacement(
                           range(order), users)])


def jmld_decisions(real: np.ndarray, imag: np.ndarray, times: np.ndarray,
                   rates: np.ndarray, t2_us: float) -> np.ndarray:
    """Recompute estimate-then-ML decisions directly from finite-shot counts."""
    scores = np.zeros((len(real), len(rates)))
    decisions = []
    for r, time_ns in enumerate(times):
        t = time_ns / 10.0
        phase = -0.5 * t * rates
        visibility = math.exp(-(time_ns / 1000 + 0.01) / t2_us)
        cosine, sine = np.cos(phase), np.sin(phase)
        var_x = (1 - visibility**2 * cosine**2) / 15
        var_y = (1 - visibility**2 * sine**2) / 16
        variance = np.maximum((2 / t)**2 * (
            sine**2 * var_x + cosine**2 * var_y) / visibility**2, 1e-12)
        observed = -2 * np.arctan2(2 * imag[:, r] / 16 - 1,
                                   2 * real[:, r] / 15 - 1) / t
        scores += -0.5 * np.log(2 * np.pi * variance) - 0.5 * (
            observed[:, None] - rates) ** 2 / variance
        decisions.append(scores.argmax(axis=1))
    return np.asarray(decisions)


def odmd_decisions(real, imag, times, rates, prior) -> np.ndarray:
    samples = 2 * real / 15 - 1 + 1j * (2 * imag / 16 - 1)
    rows = max(1, int((samples.shape[1] - 1) / 3.5))
    cols = samples.shape[1] - rows - 1
    windows = np.lib.stride_tricks.sliding_window_view(samples, rows, axis=1)
    matrix = np.swapaxes(windows[:, :cols + 1], 1, 2).copy()
    shifted = np.swapaxes(windows[:, 1:cols + 2], 1, 2).copy()
    left, singular, right_h = np.linalg.svd(matrix, full_matrices=False)
    eigenvalue = np.einsum("ni,nij,nj->n", left[:, :, 0].conj(), shifted,
                          right_h[:, 0, :].conj()) / np.maximum(singular[:, 0], 1e-15)
    template = np.angle(np.exp(-0.5j * rates * (times[1] - times[0]) / 10))
    result = np.abs(np.angle(eigenvalue)[:, None] - template).argmin(axis=1)
    result[np.abs(eigenvalue) < 1e-12] = int(np.argmax(prior))
    return result


def verify_case(bundle: Path, fmt: str) -> dict[tuple, int]:
    project = bundle / PROJECTS[fmt]
    run = project / "runs/ibm_32"
    state = json.loads((run / "state.json").read_text(encoding="utf-8"))
    rounds, order = (10, 4) if fmt == "1x4" else (60, 8)
    require((state["mode"], state["backend"], state["format"], state["trials"],
             state["d"], state["R"], state["pending"]) ==
            ("hardware", "ibm_fez", fmt, 32, 31, rounds, None), f"Invalid {fmt} run")
    t2 = json.loads((project / "historical_t2.json").read_text())["T2_us"]
    analysis = bundle / "ibm_na_odmd_redecode_qubit_jmld" / f"results_{fmt}"
    all_decisions, truths, expected_errors = {}, {}, {}
    for k in (2, 3):
        config = state["cases"][str(k)]
        truth = np.asarray(config["truth"], dtype=int)
        truths[k] = truth
        rates = candidate_rates(order, k, state["A"])
        require(truth.shape == (32,) and np.all((truth >= 0) & (truth < len(rates))),
                f"Invalid {fmt} K={k} truth")
        raw = config["ODMD"]
        real, imag = np.asarray(raw["real_plus"]), np.asarray(raw["imag_plus"])
        times = np.asarray(raw["times_ns"], dtype=float)
        require(real.shape == imag.shape == (32, rounds) and times.shape == (rounds,)
                and np.all(times > 0) and np.all((real >= 0) & (real <= 15))
                and np.all((imag >= 0) & (imag <= 16)), f"Invalid {fmt} count arrays")
        jmld = jmld_decisions(real, imag, times, rates, t2)
        # The tie fallback uses the original independent-user prior.
        candidates = itertools.combinations_with_replacement(range(order), k)
        prior = np.asarray([math.factorial(k) / (order**k * math.prod(
            math.factorial(candidate.count(m)) for m in set(candidate)))
            for candidate in candidates])
        for method, raw_name in (("APC-QSP", "QSP"), ("ABR", "Direct Rabi")):
            receiver = config[raw_name]
            entries = receiver["rounds"]
            require(len(entries) == rounds, f"Incomplete {fmt} {method}")
            posterior = np.asarray(receiver["posterior"])
            require(posterior.shape == (32, len(rates)) and np.all(posterior >= 0)
                    and np.allclose(posterior.sum(axis=1), 1), "Invalid final posterior")
            require(np.array_equal(posterior.argmax(axis=1), entries[-1]["map_index"]),
                    "Final posterior decision mismatch")
            for r, entry in enumerate(entries, 1):
                estimate = np.asarray(entry["map_index"])
                require(entry["round"] == r and estimate.shape == (32,), "Invalid round")
                all_decisions[(k, r, method)] = estimate
        for r in range(1, rounds + 1):
            all_decisions[(k, r, "Qubit-JMLD")] = jmld[r - 1]
            if r >= 2:
                all_decisions[(k, r, "NA-ODMD")] = odmd_decisions(
                    real[:, :r], imag[:, :r], times[:r], rates, prior)
        require(np.array_equal(all_decisions[(k, rounds, "NA-ODMD")], raw["estimate"]),
                f"Saved ODMD decision mismatch for {fmt} K={k}")
    expected_keys = {(k, r, method, trial) for k, r, method in all_decisions
                     if method != "ABR" for trial in range(32)}
    observed = set()
    for row in read_csv(analysis / f"ibm_{fmt}_qubit_jmld_trial_decisions.csv"):
        key = int(row["K"]), int(row["R"]), row["method"], int(row["trial"])
        require(key in expected_keys and key not in observed, "Missing/duplicate trial key")
        observed.add(key)
        k, r, method, trial = key
        decision = int(all_decisions[k, r, method][trial])
        require(int(row["decision_index"]) == decision and int(row["true_index"]) ==
                truths[k][trial] and int(row["correct"]) == int(decision == truths[k][trial]),
                f"Trial decision mismatch: {fmt} {key}")
    require(observed == expected_keys, f"Incomplete {fmt} trial decisions")
    for (k, r, method), estimates in all_decisions.items():
        expected_errors[fmt, k, r, method] = int(np.count_nonzero(estimates != truths[k]))
    summaries = read_csv(analysis / f"ibm_{fmt}_qubit_jmld_by_round.csv")
    summary_keys = set()
    for row in summaries:
        key = fmt, int(row["K"]), int(row["R"]), row["method"]
        require(key not in summary_keys and key in expected_errors and key[-1] != "ABR",
                "Invalid redecoded summary key")
        summary_keys.add(key)
        wrong = expected_errors[key]
        require(int(row["wrong_decisions"]) == wrong and int(row["trials"]) == 32,
                f"Summary error mismatch: {key}")
        close(row["block_error"], wrong / 32, f"Summary fraction mismatch: {key}")
    require(summary_keys == {k for k in expected_errors if k[-1] != "ABR"},
            "Incomplete redecoded summaries")
    verify_posteriors(run, state)
    for k in (2, 3):
        final = tuple(expected_errors[fmt, k, rounds, m] for m in METHODS)
        require(final == EXPECTED[fmt, k], f"Unexpected {fmt} K={k} final errors: {final}")
        print(f"{fmt} K={k}: APC-QSP / Qubit-JMLD / ABR = {final} errors out of 32")
    return expected_errors


def verify_posteriors(run: Path, state: dict) -> None:
    observed = set()
    for row in read_csv(run / "posterior_trace.csv"):
        k, method, r, i = int(row["K"]), row["method"], int(row["round"]), int(row["trial"])
        key = k, method, r, i
        require(key not in observed, "Duplicate posterior-trace row")
        observed.add(key)
        config = state["cases"][str(k)]
        entry = config[method]["rounds"][r - 1]
        require(int(row["true_index"]) == config["truth"][i]
                and int(row["map_index"]) == entry["map_index"][i]
                and int(row["outcome_or_one_count"]) == entry["outcome"][i],
                f"Posterior-trace decision mismatch: {key}")
        for csv_key, state_key in (("max_posterior", "max_posterior"),
                                   ("true_posterior", "true_posterior"),
                                   ("selected_time_ns", "time_ns")):
            close(row[csv_key], entry[state_key][i], f"Posterior trace mismatch: {key}")
        if method == "QSP":
            close(row["center_signal"], entry["center_signal"][i], "Center mismatch")
    require(observed == {(k, m, r, i) for k in (2, 3) for m in ("QSP", "Direct Rabi")
                         for r in range(1, state["R"] + 1) for i in range(32)},
            "Incomplete posterior trace")
    for row in read_csv(run / "ibm_posterior_vs_R.csv"):
        entry = state["cases"][row["K"]][row["method"]]["rounds"][int(row["R"]) - 1]
        true = np.asarray(entry["true_posterior"])
        for field, expected in (("mean_max_posterior", np.mean(entry["max_posterior"])),
                                ("mean_true_posterior", true.mean()),
                                ("true_posterior_p10", np.percentile(true, 10)),
                                ("true_posterior_p90", np.percentile(true, 90))):
            close(row[field], expected, f"Aggregate posterior mismatch: {field}")


def verify_combined(path: Path, errors: dict, *, final_only: bool = False) -> None:
    expected = {key for key in errors if key[-1] in METHODS
                and (not final_only or key[2] == (10 if key[0] == "1x4" else 60))}
    observed = set()
    for row in read_csv(path):
        key = row["case"], int(row["K"]), int(row["R"]), row["method"]
        require(key in expected and key not in observed, f"Unexpected/duplicate row in {path.name}")
        observed.add(key)
        require(int(row["wrong_decisions"]) == errors[key] and int(row["trials"]) == 32,
                f"Combined decision mismatch: {key}")
        close(row["block_error"], errors[key] / 32, f"Combined fraction mismatch: {key}")
    require(observed == expected, f"Incomplete {path.name}")


def compare_csv(reference: Path, generated: Path) -> None:
    first, second = read_csv(reference), read_csv(generated)
    require(len(first) == len(second), f"Generated row count mismatch: {generated}")
    for row_number, (a, b) in enumerate(zip(first, second), 2):
        require(a.keys() == b.keys(), f"Generated columns mismatch: {generated}")
        for field, value in a.items():
            if value == b[field]:
                continue
            try:
                close(b[field], value, f"Generated value mismatch: {generated.name}:{row_number}/{field}")
            except (ValueError, TypeError):
                raise ValueError(f"Generated value mismatch: {generated.name}:{row_number}/{field}") from None


def verify_generated(output: Path, errors: dict, hashes: dict) -> None:
    analysis = BUNDLE / "ibm_na_odmd_redecode_qubit_jmld"
    for fmt in PROJECTS:
        for stem in ("by_round", "trial_decisions"):
            name = f"ibm_{fmt}_qubit_jmld_{stem}.csv"
            compare_csv(analysis / f"results_{fmt}" / name, output / f"results_{fmt}" / name)
    combined = output / "three_receivers"
    verify_combined(combined / "ibm_three_receivers_by_round.csv", errors)
    verify_combined(combined / "final_results.csv", errors, final_only=True)
    provenance = json.loads((output / "provenance.json").read_text(encoding="utf-8"))
    require(provenance["source_sha256"] == hashes and provenance["sources_unchanged"]
            and not provenance["new_ibm_jobs"], "Generated provenance mismatch")
    for name, digest in provenance["output_sha256"].items():
        require(hashlib.sha256((output / name).read_bytes()).hexdigest() == digest,
                f"Generated output checksum mismatch: {name}")
    for prefix in ("ibm", "ibm_1x8"):
        for stem in ("pe_vs_R", "posterior_vs_R", "timing_components_bar"):
            for suffix, magic in (("png", b"\x89PNG"), ("pdf", b"%PDF")):
                path = output / "figures" / f"{prefix}_{stem}_large_text.{suffix}"
                require(path.read_bytes().startswith(magic), f"Missing/invalid figure: {path.name}")
    for suffix in ("png", "pdf"):
        require((output / "figures" / f"ibm_1x8_timing_components_bar_matched_1x4.{suffix}").is_file(),
                "Missing matched timing figure")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, help="Also check a regenerated output directory")
    args = parser.parse_args()
    hashes = verify_manifest()
    errors = {}
    for fmt in PROJECTS:
        errors.update(verify_case(BUNDLE, fmt))
    combined = BUNDLE / "ibm_na_odmd_redecode_qubit_jmld/results_three_receivers_subfloats"
    verify_combined(combined / "ibm_three_receivers_by_round.csv", errors)
    verify_combined(combined / "final_results.csv", errors, final_only=True)
    if args.results:
        verify_generated(args.results.resolve(), errors, hashes)
    print(f"Verified {len(hashes)} bundled files, 4,480 Qubit-JMLD decisions, posterior traces, and final results.")


if __name__ == "__main__":
    main()
