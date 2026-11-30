# IBM circuit experiments

The [offline reproduction workflow](reproduce.md) is the starting point for using the saved results. This page describes the original experiment drivers for local model sampling, payload preparation, and new IBM acquisition.

## Dependencies

Use a separate environment for IBM experiment tools and install:

```sh
python -m pip install -r requirements-hardware.txt
```

The original experiment folders include their dependency ranges in `requirements.txt`. Configure an IBM Quantum account using the installed IBM Runtime tooling before submitting new IBM jobs; `--account-name` refers to a saved account name. The original driver calls this submission mode `hardware`. That legacy command-line label and saved schema are retained for compatibility.

## Local model sampling

For a short four-symbol validation run, execute from the repository root:

```sh
python ibm-qsp-project/ibm_qsp_odmd_rabi_1x4_d31_r10/run.py --mode local --trials 8 --odmd-training-trials 30 --stop-after-round 1 --run-dir outputs/local-1x4
```

This uses NumPy draws from the supplied receiver probability models. It is not a full IBM noise simulation or a replacement for the manuscript's controlled simulation benchmark. A new output directory keeps the bundled IBM records separate.

For the eight-symbol case, use `ibm_qsp_odmd_rabi_1x8_d31_r60_a05/run.py` and a separate output directory. Its source fixes the amplitude, cap, and maximum round count for that experiment.

## Prepare an offline payload

The original `prepare.py` uses `FakeSherbrooke` to compile circuits and check the planned IBM workload without contacting the IBM service:

```sh
python ibm-qsp-project/ibm_qsp_odmd_rabi_1x4_d31_r10/prepare.py --output outputs/hardware-plan-1x4.json
```

The plan includes circuit operations, target-duration estimates, parameter bindings, shot counts, and possible job counts. The fake backend is a preparation aid, not a recreation of the historical `ibm_fez` execution.

## New IBM acquisition

IBM submission mode requires both `--submit` and a saved `--account-name`. The following is a template: replace the account and backend placeholders with your configured values.

```sh
python ibm-qsp-project/ibm_qsp_odmd_rabi_1x4_d31_r10/run.py --mode hardware --submit --account-name YOUR_SAVED_ACCOUNT --backend YOUR_BACKEND --physical-qubit 0 --run-dir outputs/hardware-1x4
```

The driver submits real IBM jobs. Choose a backend and physical qubit suitable for the circuit; the Hadamard-test baseline also needs a connected neighboring qubit. By default, each setting uses 32 test trials and 1,000 independent offline training trials for choosing the ODMD horizon. Results from a new acquisition are a new experiment and are not expected to reproduce the saved outcomes bit for bit.

The saved comparison used `ibm_fez`, physical qubit 0 for QSP/ABR, and qubit 1 as the Hadamard-test target. Compilation uses optimization level 1. Consecutive one-qubit gates may be combined, so logical query count and physical compiled depth should be reported separately.

## Checkpoints and reports

Each completed acquisition stage saves `state.json`; a submitted job is also recorded as pending so that a resumed invocation can retrieve it. Resume with the same run directory and matching trial count, seed, training count, physical qubit, and experiment configuration. Each alphabet requires its own process and run directory.

The original four-symbol driver regenerates reports after stages. The eight-symbol driver checkpoints each stage and writes reports at the end of its requested run. The `--report-only --run-dir ...` option regenerates reports without connecting to IBM.

Those original reports use the historical labels `QSP`, `Direct Rabi`, and `ODMD`, including ODMD's original delay-DMD decisions. The final IBM comparison's **Qubit-JMLD** curves require the separate offline `redecode.py` analysis; see [Methods](methods.md#measurement-and-decoder-names).

The original `test_project.py` files cover ideal circuit probabilities, angle and time constraints, payload shapes, resume behavior, and BitArray decoding. They require the IBM experiment dependencies; the eight-symbol resume test deliberately uses a short run. These tests are separate from the saved-data verifier.

## Timing and calibration

The IBM experiment models use the historical coherence reference recorded in `historical_t2.json`. It comes from a different backend and is applied as a decoder contrast model. The saved experiments do not separately identify the contribution of every physical noise source.

Timing reports separate nominal signal exposure, backend gate/readout estimates, host control time, reported circuit execution, and client waiting. In particular, the stacked timing figures are not end-to-end receiver latency measurements. See [Data provenance](data-provenance.md).
