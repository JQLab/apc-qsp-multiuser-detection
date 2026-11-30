# APC-QSP

**Single-transmon multiuser detection**

[Quick start](#quick-start) · [Hardware results](#hardware-results) · [Reproduce figures](docs/reproduce.md) · [Data](docs/data-provenance.md) · [Methods](docs/methods.md) · [Citation](CITATION.cff)

APC-QSP uses a fixed quantum signal processing sequence and posterior-guided measurements to distinguish multiuser symbol combinations. Each round combines **31 coherent signal queries before one binary readout**; the classical posterior guides the next round.

![Receiver architecture from the manuscript: mixed user signals drive a sensing qubit; alternating signal, reference, and phase rotations precede each readout; sequential processing updates the hypothesis probabilities before decoding.](assets/QSP_receiver_cropped.png)

[Receiver architecture — original vector PDF](assets/QSP_receiver_cropped.pdf)

Research code and saved IBM Quantum results for **“Demonstrating Quantum Advantage for Wireless Multi-user Detection using One Transmon Qubit”** by Shiqian Guo, Yuyang Zhang, Brent Clelland, Weijian Chen, and Jianqing Liu, North Carolina State University.

This repository contains the **gate-encoded IBM hardware comparison** and its posterior analysis. The complete controlled simulation, random-phase ablation, and phase-synthesis workflows are separate from the supplied materials. See the [figure coverage map](docs/figure-map.md).

## Hardware results

The saved `ibm_fez` experiments compare adaptive posterior-centered QSP (APC-QSP), qubit joint maximum-likelihood detection (Qubit-JMLD), and adaptive Bayesian Rabi sensing (ABR). Each user-count setting has 32 test trials. Signals are encoded as programmed qubit rotations; these experiments do not directly receive an incident wireless waveform.

![Observed block-error fraction versus update round for the eight-symbol alphabet, comparing APC-QSP, Qubit-JMLD, and ABR for two and three users.](ibm-qsp-project/figures/ibm_1x8_pe_vs_R_large_text.png)

Final observed block errors, with 32 trials in every row:

| Alphabet | Users | Amplitude | Rounds | APC-QSP | Qubit-JMLD | ABR |
|:---|---:|---:|---:|---:|---:|---:|
| 1×4 | 2 | 0.05 | 10 | **8/32** | 15/32 | 8/32 |
| 1×4 | 3 | 0.05 | 10 | **4/32** | 19/32 | 15/32 |
| 1×8 | 2 | 0.5 | 60 | **10/32** | 29/32 | 24/32 |
| 1×8 | 3 | 0.5 | 60 | **19/32** | 31/32 | 28/32 |

[Complete per-round results](ibm-qsp-project/ibm_na_odmd_redecode_qubit_jmld/results_three_receivers_subfloats/ibm_three_receivers_by_round.csv) · [Final results CSV](ibm-qsp-project/ibm_na_odmd_redecode_qubit_jmld/results_three_receivers_subfloats/final_results.csv) · [PNG and vector PDF figures](ibm-qsp-project/figures/)

Qubit-JMLD is an offline **estimate-then-ML** re-decoding of the stored Hadamard-test counts. The original acquisition records call this measurement protocol `ODMD` and retain its original decoder as well. The acquisition name `Direct Rabi` corresponds to ABR. These distinctions are explained in [Methods](docs/methods.md).

## Quick start

Use Python 3.11. Clone the repository and run the following commands from its root:

```sh
git clone https://github.com/JQLab/apc-qsp-multiuser-detection.git
cd apc-qsp-multiuser-detection
python -m pip install -r requirements-analysis.txt
python scripts/verify_results.py
python scripts/reproduce_figures.py
python scripts/verify_results.py --results outputs/reproduction
```

The workflow re-decodes the saved counts, rebuilds the plots, and checks the resulting tables against the bundled records. **No IBM account is needed.** Original scripts run in a temporary copy, while generated files are written to `outputs/reproduction/`:

| Output | Contents |
|:---|:---|
| `figures/` | Error, posterior, and timing plots for both alphabets, plus the alternate eight-symbol timing layout; PNG and PDF |
| `results_1x4/`, `results_1x8/` | Re-decoded per-round tables and per-trial decisions |
| `three_receivers/` | Combined APC-QSP, Qubit-JMLD, and ABR results |
| `provenance.json` | Reproduction inputs and run information |

See [Reproduction](docs/reproduce.md) for output details and the [hardware guide](docs/hardware.md) for the separate local-model and IBM acquisition paths.

## Repository guide

| Location | Purpose |
|:---|:---|
| [`ibm-qsp-project/`](ibm-qsp-project/) | Preserved experiment sources, saved observations, derived tables, and exported figures |
| [`scripts/`](scripts/) | Unified offline reproduction and result verification |
| [`docs/figure-map.md`](docs/figure-map.md) | Manuscript figure-to-data and reproduction index |
| [`docs/methods.md`](docs/methods.md) | Signal model, angle convention, priors, and decoder terminology |
| [`docs/data-provenance.md`](docs/data-provenance.md) | Data contents, processing chain, and source checksums |
| [`docs/hardware.md`](docs/hardware.md) | Original acquisition configuration and hardware instructions |

The original package layout is retained so that its experiment-specific imports, stored hypotheses, and analysis paths remain traceable. [`source-manifest.json`](source-manifest.json) records the bundled source checksums.

## Interpretation and scope

The receiver identifies **unordered symbol combinations and multiplicities**, under known user count, equal known amplitudes, synchrony, and carrier-phase coherence. The hardware prior differs from the uniform-hypothesis prior used in the manuscript's controlled simulation. Timing bars combine nominal sensing exposure with backend instruction-duration estimates; they are not measurements of end-to-end receiver latency. The [methods](docs/methods.md) and [data provenance](docs/data-provenance.md) pages describe these settings.

## Citation

Please cite the accompanying manuscript when using these methods or results. Author and project metadata are provided in [`CITATION.cff`](CITATION.cff). Publication metadata can be updated there when available.

For questions about the work, contact [Jianqing Liu](mailto:jliu96@ncsu.edu). For reproducibility questions, [open an issue](https://github.com/JQLab/apc-qsp-multiuser-detection/issues).
