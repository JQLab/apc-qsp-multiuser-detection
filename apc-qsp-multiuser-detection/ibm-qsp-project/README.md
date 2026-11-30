# Single-transmon multiuser detection on IBM Quantum

This project contains the two completed `ibm_fez` experiments that compare adaptive posterior-centered quantum signal processing (APC-QSP), qubit joint maximum-likelihood detection (Qubit-JMLD), and adaptive Bayesian Rabi sensing (ABR). Each experiment encoded the multiuser signal as a rotation on the processor. Each user-count setting has 32 trials. The QSP measurement used physical qubit 0, depth 31, and one binary readout per round.

![Observed block error versus round for the eight-symbol alphabet](figures/ibm_1x8_pe_vs_R_large_text.png)

## Observed errors at the final round

| Alphabet | Amplitude | Rounds | Users | APC-QSP | Qubit-JMLD | ABR |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1×4 | 0.05 | 10 | 2 | 8/32 | 15/32 | 8/32 |
| 1×4 | 0.05 | 10 | 3 | 4/32 | 19/32 | 15/32 |
| 1×8 | 0.5 | 60 | 2 | 10/32 | 29/32 | 24/32 |
| 1×8 | 0.5 | 60 | 3 | 19/32 | 31/32 | 28/32 |

[Download the complete per-round results](ibm_na_odmd_redecode_qubit_jmld/results_three_receivers_subfloats/ibm_three_receivers_by_round.csv).

## Files for a project page

- [Figures](figures/) contains six publication plots, each in PNG and PDF. Use PNGs on the page and PDFs for vector downloads. They cover block error, posterior evolution and timing for both alphabets. The timing bars combine nominal sensing exposure with backend instruction-duration estimates.
- [Four-symbol experiment](ibm_qsp_odmd_rabi_1x4_d31_r10/) and [eight-symbol experiment](ibm_qsp_odmd_rabi_1x8_d31_r60_a05/) contain the original Python sources and the 32 phase angles in `phases_d31.json`. Inside each, `runs/ibm_32/state.json` records the true hypotheses, outcomes, counts and decisions. `posterior_trace.csv` provides per-trial and per-round records.
- [Qubit-JMLD analysis](ibm_na_odmd_redecode_qubit_jmld/) contains the offline decoder and trial decisions. It applies estimate-then-ML decoding to the stored real and imaginary Hadamard-test counts acquired by the method labeled ODMD. Curves labeled Qubit-JMLD use these re-decoded results. The acquisition files call ABR “Direct Rabi.”
- [Hardware figure script](plot_hardware_figures.py) uses the original plotting functions with portable paths. It writes the six hardware plots and their data audit to `rebuilt_figures/`.

## Reproduce the hardware plots offline

Run these commands from the extracted project root using Python with Matplotlib and NumPy installed.

```sh
python ibm_na_odmd_redecode_qubit_jmld/plot_three_receivers.py
python plot_hardware_figures.py
python match_timing_1x8_to_1x4.py
```

The third command rebuilds the alternate eight-symbol timing layout cited in the November 18 manuscript. The saved PNG and PDF are also in `figures/`. The two original large-text timing images are included as exported. Re-rendering those two with the recovered script changes some pixels while preserving the extracted labels and values. The saved images can be used directly for the page.

To verify the Qubit-JMLD decision for each trial directly from the Hadamard counts, run the decoder for each acquisition folder. The following command shows the eight-symbol case. For the four-symbol case, substitute `ibm_qsp_odmd_rabi_1x4_d31_r10` for the acquisition folder and `results_1x4` for the output directory.

```sh
python ibm_na_odmd_redecode_qubit_jmld/redecode.py --source ibm_qsp_odmd_rabi_1x8_d31_r60_a05 --run-dir ibm_qsp_odmd_rabi_1x8_d31_r60_a05/runs/ibm_32 --output-dir ibm_na_odmd_redecode_qubit_jmld/results_1x8
```

## IBM circuit and Bayesian update

In each acquisition folder, `model.py` defines `qsp_circuit`, `plan_round` and `update_posterior`. The logical circuit starts in the ground state, applies the preparation phase, then applies a centered `rx(theta)` and `rz(phi_j)` per query. A Hadamard precedes the binary measurement. The host folds the reference into the angle before parameter binding. The decoder includes the visibility correction specified in `plan_round`, using the historical coherence reference documented in `historical_t2.json`.

`run.py` compiles the parameterized circuit with optimization level 1 and binds the per-trial angles for IBM SamplerV2. Each adaptive round batches trials across both user counts. Hardware submission requires an IBM account and explicit submission arguments. The analysis commands above run entirely on saved outcomes.

The packaged run records replace the IBM service job IDs with sequential labels and omit caller metadata. This preserves the measured outcomes and the information needed for offline decoding. The package covers the hardware comparison. The depth-selection sweep is a separate simulation project.
