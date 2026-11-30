# Signal model and decoder conventions

This page describes the conventions used by the bundled IBM experiment code. It distinguishes those records from the manuscript's separate controlled simulation.

## Detection task

There are `K = 2` or `3` synchronous, carrier-phase-coherent users with the same known received amplitude `A`. Each selects one of `M = 4` or `8` phase symbols. The retained in-phase coordinate is

$$S_c=A\sum_{k=1}^{K}\cos\beta_{m_k}.$$

The hypothesis `c` is an **unordered multiset**, so the decoder recovers which symbols occurred and their multiplicities. It does not assign each symbol to an individual user.

The collision-free alphabet uses the base `B = K + 1`:

$$\chi_m=2\frac{B^m-1}{B^{M-1}-1}-1,\qquad \beta_m=\arccos\chi_m.$$

The `K`-user count vector has legal base-`B` digits, which gives distinct noiseless coordinates for the evaluated multisets. The numbers of candidates are 10 and 20 for the four-symbol cases, and 36 and 120 for the eight-symbol cases. See [`collision_free_modulation.py`](../ibm-qsp-project/ibm_qsp_odmd_rabi_1x4_d31_r10/collision_free_modulation.py).

## Priors

The IBM experiment code samples unordered hypotheses using the multiset prior induced by independent uniform symbols for labeled users:

$$p_0(c)=\frac{K!}{M^K\prod_{m=0}^{M-1} n_{c,m}!}.$$

Multisets with more labeled-user permutations therefore receive higher probability. The manuscript's controlled simulation instead samples **unordered hypotheses uniformly** for every receiver. These are different experiments and priors.

## APC-QSP circuit and feedback

The logical circuit starts in `|0⟩`, applies `Rz(phi_0)`, then repeats a centered `Rx` and an indexed `Rz` phase for 31 queries. A final Hadamard precedes computational-basis measurement, making recorded outcome 1 correspond to the X-basis `|−⟩` projection.

The angle supplied to each query is

$$\delta_{c,r}=g t_r(S_c-S_{\mathrm{center},r})-\pi,$$

with nominal `g = 10^8 rad s⁻¹` per normalized coordinate. In code, `t_norm = time_ns / 10` and `delta = t_norm * (S - center) - pi`. The driver combines signal and reference rotations before parameter binding.

The preparation phase only gives the initial ground state a global phase; the 31 phases after the queries shape the response. Both acquisition folders include the same saved 32-angle sequence in `phases_d31.json`.

Before each readout, the controller:

1. Selects candidates whose posterior is at least 0.2 times the maximum posterior.
2. Places the reference at the midpoint of their minimum and maximum signal coordinates.
3. Limits sensing times so that the selected candidates' residual angles satisfy the posterior-centered angular constraint.
4. Evaluates expected binary-outcome information gain over feasible times and chooses the first maximizing entry in the ordered time array.
5. Updates the posterior using the measured bit and decodes its maximum-probability candidate.

The subset guides control selection. **Every candidate remains in the likelihood calculation and Bayesian update.** Coherence is required within a sequence; the classical posterior carries information between rounds. The code is in [`model.py`](../ibm-qsp-project/ibm_qsp_odmd_rabi_1x4_d31_r10/model.py).

The IBM experiment decoder applies the contrast model

$$P(1\mid c,t)=\tfrac12+V_r(t)\left(q_{31}(\delta)-\tfrac12\right),\qquad V_r(t)=\exp\left[-\frac{31\max(t_{\mathrm{previous\ max}},t)}{T_2}\right].$$

The historical reference `T2 = 328.20117403127284 µs` comes from `ibm_marrakesh` qubits 2 and 35. It is not a calibration of `ibm_fez` qubit 0. The [`historical_t2.json`](../ibm-qsp-project/ibm_qsp_odmd_rabi_1x4_d31_r10/historical_t2.json) record preserves that provenance.

## Measurement and decoder names

| Stored label | Meaning | Displayed result |
|:---|:---|:---|
| `QSP` | Adaptive 31-query QSP sequence and Bayesian update | APC-QSP |
| `Direct Rabi` | Adaptive Bayesian direct-Rabi sensing, with 31 shots per round | ABR |
| `ODMD` | Nonadaptive real/imaginary Hadamard-test acquisition; original rank-one delay-DMD decoder | NA-ODMD in historical analyses |
| `Qubit-JMLD` | Later offline estimate-then-ML decoder of the same Hadamard-test counts | Qubit-JMLD in the three-receiver comparison |

The APC-QSP sensing circuit uses one qubit. The original Hadamard tests for the comparison baseline use an ancilla and target, with 15 real-quadrature and 16 imaginary-quadrature shots per round. All three protocols are charged 31 logical signal queries per round; their readout counts differ by a factor of 31.

For Qubit-JMLD in the IBM comparison, `redecode.py` forms real and imaginary estimates from the stored counts, uses `atan2` to estimate the phase and signal coordinate, propagates finite-shot uncertainty to first-order signal variance, and accumulates an approximate Gaussian ML score over rounds. It does not include the candidate prior in that ML score. This differs from both the original delay-DMD decoder and the exact count-likelihood method described for the controlled simulation. See [`redecode.py`](../ibm-qsp-project/ibm_na_odmd_redecode_qubit_jmld/redecode.py).

## Resource accounting and interpretation

The four-symbol experiment uses `A = 0.05`, 10 rounds, and a sensing-time cap just below 625 ns. The eight-symbol experiment uses `A = 0.5`, 60 rounds, and a cap just below 62.5 ns. Each user-count setting has 32 recorded test trials.

The plotted timing components combine nominal sensing exposure with summed backend instruction-duration estimates. They are distinct from host planning, posterior-update time, IBM circuit execution, queue/network wait, reset, and feedback latency. The records do not establish end-to-end wireless receiver latency.

The manuscript's classical comparison uses a prescribed gain and common-offset noise model. The current IBM experiment package does not reproduce that complete simulation or demonstrate a direct physical wireless link. Similarly, the nominal block-bit score `K log₂(M) (1 − Pe)` is not a measured user-resolved throughput.

Mean maximum posterior, mean true-hypothesis posterior, and observed accuracy measure different quantities. For example, the eight-symbol, three-user APC-QSP error rises from 17/32 at round 30 to 19/32 at round 60, despite a small increase in mean true-hypothesis posterior.
