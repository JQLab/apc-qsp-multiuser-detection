# Data contents and provenance

The preserved [`ibm-qsp-project/`](../ibm-qsp-project/) directory contains the supplied IBM experiment package: 70 files comprising 20 Python sources, 27 CSV tables, 6 JSON records, 2 dependency files, 1 README, and 7 figure exports in both PNG and PDF. The root analysis wrappers work from a temporary copy rather than rewriting these inputs.

[`source-manifest.json`](../source-manifest.json) records relative paths, byte counts, and SHA-256 checksums. `python scripts/verify_results.py` checks the manifest and the numerical consistency of the bundled records.

## IBM experiment configurations

| Setting | Four-symbol experiment | Eight-symbol experiment |
|:---|:---|:---|
| Acquisition folder | `ibm_qsp_odmd_rabi_1x4_d31_r10` | `ibm_qsp_odmd_rabi_1x8_d31_r60_a05` |
| Backend in saved state | `ibm_fez` | `ibm_fez` |
| Active users | 2 and 3 | 2 and 3 |
| Trials per user-count setting | 32 | 32 |
| Amplitude | 0.05 | 0.5 |
| QSP depth / rounds | 31 / 10 | 31 / 60 |
| Sensing-time cap | approximately 625 ns | approximately 62.5 ns |
| QSP/ABR physical qubit | 0 | 0 |
| Hadamard-test target qubit | 1 | 1 |
| Saved acquisition jobs | 21 | 121 |

Both user counts are batched in each applicable job. QSP and ABR are acquired by adaptive round; the nonadaptive Hadamard time grid is acquired together. The trial hypotheses are shared across receivers within each setting.

## Reading the records

Each acquisition folder has a `runs/ibm_32/` directory:

| File | Content |
|:---|:---|
| `state.json` | Trial truth indices, current posteriors, per-round times/angles/outcomes/decisions, Hadamard-test counts, and saved job metadata |
| `posterior_trace.csv` | Per-trial, per-round APC-QSP and ABR truth/MAP indices, posterior summaries, chosen time, center, and outcome/count |
| `summary.csv` | Final original acquisition results, including the original ODMD decoder |
| `pe_by_round.csv`, `odmd_prefix_pe.csv` | Original decoder error summaries and ODMD prefix analysis |
| `ibm_posterior_vs_R.csv` | Aggregated maximum and true-hypothesis posterior statistics |
| `ibm_timing_components_vs_R.csv` | Nominal exposure and backend target-duration estimates |
| `job_timing.csv`, `ibm_job_delay.csv`, `timing_breakdown.csv` | Job execution, host timing, client wait, and resource accounting kept as separate quantities |

The eight-symbol folder additionally provides `ibm_1x8_*` posterior/timing aliases and a selected error table. Some posterior and timing aliases are identical copies of the generic-named tables.

These are classified bits and counts, not raw analog IQ waveforms. The candidate alphabet and its index ordering are reconstructed by the matching acquisition folder's `model.py` and `collision_free_modulation.py`.

## Processing chain

```text
state.json: hypotheses, QSP/ABR histories, Hadamard counts
    ├── original reports: QSP / Direct Rabi / ODMD
    ├── redecode.py: estimate-then-ML Qubit-JMLD decisions
    │       └── per-trial and per-round Qubit-JMLD CSVs
    └── plot_three_receivers.py: APC-QSP / Qubit-JMLD / ABR
            └── combined per-round and final results
                    └── plot_hardware_figures.py: error figures

saved posterior/timing CSVs
    └── plot_hardware_figures.py: posterior and timing figures
```

The saved per-trial re-decoding tables are in [`results_1x4/`](../ibm-qsp-project/ibm_na_odmd_redecode_qubit_jmld/results_1x4/) and [`results_1x8/`](../ibm-qsp-project/ibm_na_odmd_redecode_qubit_jmld/results_1x8/). The combined [420-row per-round table](../ibm-qsp-project/ibm_na_odmd_redecode_qubit_jmld/results_three_receivers_subfloats/ibm_three_receivers_by_round.csv) covers all rounds, user counts, and three final comparison methods. Its [12-row final table](../ibm-qsp-project/ibm_na_odmd_redecode_qubit_jmld/results_three_receivers_subfloats/final_results.csv) contains four scenarios times three receivers.

The eight-symbol error figure displays round 1 and every fifth round, while the CSV retains every round. The timing layout script changes typography and margins only.

## Manuscript figure exports

The selected Fig. 2, Fig. 3, and Fig. 4 images in [`assets/results/`](../assets/results/) are exports from the supplied manuscript, with vector PDF excerpts and PNG previews. Their export provenance is recorded in [`figure-sources.json`](../assets/results/figure-sources.json). They are separate from the 70-file experiment package and are not replacement observations or new simulations.

The Fig. 3 panels can also be rebuilt from the saved IBM records. Fig. 2 and Fig. 4 are included as figure assets; their complete simulation or ablation source data and workflows are not bundled. See the [figure map](figure-map.md).

## Source records and replay limits

The packaged IBM service job IDs have been replaced with sequential labels and caller metadata has been omitted. The outcomes, counts, and decisions needed for offline analysis are retained. File checksums and numerical replay establish consistency within this package; they do not independently authenticate the anonymized service jobs.

`phases_d31.json` records the fixed phase sequence, its original source path, and source hash. The corresponding phase-synthesis project is not part of this package. `historical_t2.json` documents the historical `ibm_marrakesh` coherence reference used by the IBM experiment likelihood model, rather than an `ibm_fez` calibration.

Saved states record backend instruction-duration estimates but do not include the full transpiled circuits. The 31-query count describes the logical sequence; physical gate boundaries and depth depend on compilation.

The repository's generated outputs are derived from these records. See [Reproduction](reproduce.md) for how to rebuild and verify them and [the figure map](figure-map.md) for materials outside the supplied package.
