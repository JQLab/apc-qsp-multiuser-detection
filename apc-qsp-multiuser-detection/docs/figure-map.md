# Manuscript figure and data map

This index follows the supplied manuscript and Supplementary Information. The repository packages the completed IBM comparison, its re-decoded Qubit-JMLD results, and posterior analysis. Figures outside that package are listed explicitly.

## Included hardware results

Run `python scripts/reproduce_figures.py` from the repository root to create the following outputs. Paths in the output column are relative to `outputs/reproduction/`.

| Manuscript item | Bundled source | Analysis | Output |
|:---|:---|:---|:---|
| Fig. 3a, four-symbol error | 1×4 `state.json` and saved Hadamard counts | Re-decode counts, then assemble three receivers | `figures/ibm_pe_vs_R_large_text.png` and `.pdf` |
| Fig. 3b, eight-symbol error | 1×8 `state.json` and saved Hadamard counts | Re-decode counts, then assemble three receivers | `figures/ibm_1x8_pe_vs_R_large_text.png` and `.pdf` |
| Fig. 3c, four-symbol timing | 1×4 saved timing-component CSV | Plot nominal exposure and backend estimates | `figures/ibm_timing_components_bar_large_text.png` and `.pdf` |
| Fig. 3d, eight-symbol timing | 1×8 saved timing-component CSV | Same accounting; alternate layout also exported | `figures/ibm_1x8_timing_components_bar_matched_1x4.png` and `.pdf` |
| Supplementary Fig. 5a, four-symbol posterior | 1×4 recorded round histories and posterior CSV | Plot mean maximum and true-hypothesis posteriors | `figures/ibm_posterior_vs_R_large_text.png` and `.pdf` |
| Supplementary Fig. 5b, eight-symbol posterior | 1×8 recorded round histories and posterior CSV | Same two posterior summaries | `figures/ibm_1x8_posterior_vs_R_large_text.png` and `.pdf` |

The six plot types are exported as separate panels rather than a single assembled manuscript page. The original and alternate eight-symbol timing layouts share identical data. Exported source figures are also available in [`ibm-qsp-project/figures/`](../ibm-qsp-project/figures/).

## Source directories

| Material | Location |
|:---|:---|
| Four-symbol hardware record | [`ibm_qsp_odmd_rabi_1x4_d31_r10/runs/ibm_32/`](../ibm-qsp-project/ibm_qsp_odmd_rabi_1x4_d31_r10/runs/ibm_32/) |
| Eight-symbol hardware record | [`ibm_qsp_odmd_rabi_1x8_d31_r60_a05/runs/ibm_32/`](../ibm-qsp-project/ibm_qsp_odmd_rabi_1x8_d31_r60_a05/runs/ibm_32/) |
| Qubit-JMLD decoder and saved decisions | [`ibm_na_odmd_redecode_qubit_jmld/`](../ibm-qsp-project/ibm_na_odmd_redecode_qubit_jmld/) |
| Three-receiver per-round data | [`ibm_three_receivers_by_round.csv`](../ibm-qsp-project/ibm_na_odmd_redecode_qubit_jmld/results_three_receivers_subfloats/ibm_three_receivers_by_round.csv) |
| Final four-scenario summary | [`final_results.csv`](../ibm-qsp-project/ibm_na_odmd_redecode_qubit_jmld/results_three_receivers_subfloats/final_results.csv) |

The error panels use the offline estimate-then-ML Qubit-JMLD decisions, not the original delay-DMD estimates in the acquisition `summary.csv` files. The timing panels use the same underlying measurement acquisition and its saved resource accounting.

## Materials outside the supplied package

| Manuscript item | Current status |
|:---|:---|
| Fig. 1 receiver schematic and response illustration | The manuscript's [receiver architecture](../assets/QSP_receiver_cropped.pdf) is included as the original vector PDF and a [PNG preview](../assets/QSP_receiver_cropped.png). Source data and plotting code for the response illustration are not packaged. |
| Fig. 2 controlled simulation comparison | The complete simulation workflow and figure source data are not included. The original local sampling mode is a separate validation path. |
| Fig. 4 phase-design and centering ablation | Random phase banks, corresponding acquisitions, and analysis data are not included. Its designed-sequence 0/32 endpoint is a separate experiment from the packaged 8/32 four-symbol, two-user result. |
| Supplementary Figs. 1–2 | Circuit/control and physical-chain explanatory diagrams are not included as original figure sources. |
| Supplementary Figs. 3–4 | Complete phase-synthesis, depth-selection, and depth-sweep projects are not included. The saved depth-31 phase sequence is included. |
| Supplementary Table 1 | The complete posterior-cutoff sweep and its source data are not included. |

The supplied Supplementary Information retains an author verification note about the depth-sweep time-cap formula and numerical caps. That note concerns the separate sweep project; the hardware folders explicitly fix their own caps at approximately 625 ns and 62.5 ns. See [Methods](methods.md) and [Hardware](hardware.md).
