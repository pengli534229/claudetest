# MF-SIC (Li, de Lamare, Fa, 2011) — re-simulation review notes

Source: `MFSIC.tex` / `MFSIC.pdf` (Google Drive folder). No original MATLAB code
was in the folder; everything here is a fresh NumPy re-implementation
(`detectors.py`, `run_uncoded.py`), run on Spectre (22 cores) because the
MATLAB R2021b license on Spectre has expired.

## 1. Problems found in the paper / algorithm

### 1a. SNR axis definition (Fig. 2, Fig. 3, SAC statistics)
* The paper's uncoded curves are reproduced **only if the noise variance is
  scaled by K** (sum transmit power normalised to 1), i.e.
  `sigma_v^2 = K / (log2(C) * Eb/N0)`. With per-user Eb/N0 every curve is
  6–10 dB better than published (`calib.py`).
  4x4 QPSK @ 12 dB:  paper SIC≈5e-3, SD≈5e-4 ; re-sim (total power) SIC=5.2e-3,
  MF-SIC=9.1e-4, ML=6.6e-4 ; re-sim (per-user) SIC=9.4e-4, ML=2.5e-6.
* Consequence: Fig. 2 ("BER vs number of users at Eb/N0 = 12 dB") silently
  lowers the per-user SNR by 10log10(K) as K grows (9 dB at K = 8), so the
  overloading penalty is overstated. The axis should be labelled as total
  SNR or the per-user definition should be used.
* The SAC statistics (13.34/5.21/2.51/3.15 %, mean 6.1 % at 16 dB) are **not
  reproduced** under either normalisation (16 dB total: 3.07/0.69/0.20/0.24 %;
  12 dB total: 7.68/3.82/2.20/3.24 %). Layers 2–4 match the 12 dB numbers.

### 1b. Table I (algorithm listing) errors
* Line 1: filter uses `sigma_v^2 I`; text uses `sigma_v^2/sigma_s^2 I`. Equal only
  if sigma_s^2 = 1 — but under the total-power normalisation sigma_s^2 = 1/K
  per user. If the code scaled symbols instead of noise, the MMSE filter was
  mis-regularised by a factor K.
* Line 7: inner loop `q = k to K` should be `q = k+1 to K` (q = k is harmless
  only because line 12 overwrites position k with c_m).
* Line 8: left side should be `r_hat_q^m`, not `r_hat_k^m`.
* Line 12 should be inside the m-loop (after the q-loop).
* Line 18: `r_check_k = r - sum_{k=1}^{n-1} h_k s_k` reuses k and an undefined n;
  should be `r_check_{k+1} = r - sum_{j=1}^{k} h_j s_hat_j`.
* The candidate list L must contain Q(u_k) itself; this is what makes the
  selection monotone (the SIC path is always one of the candidates). Worth
  stating explicitly.

### 1c. Biased MMSE output
* Q(.) and the SAC are applied to the biased `u_k = w_k^H r` (no division by
  `g_k = w_k^H h_k`). For QPSK the slicer is unaffected. For 16-QAM the biased
  slicer is sub-optimal (see results/qam16).
* Surprising: for QPSK the biased SAC distance is *better* than the unbiased
  one — the bias makes the test implicitly SINR-aware. This motivates the
  posterior SAC below.

### 1d. Coded / IDD section (not yet simulated — analysis only)
* Eq. (15)/(16) use `exp(-|u_k - s_k|^2 / sigma_v^2)`; the Gaussian model of
  eqs. (19)–(21) requires `exp(-|u_k - V_k a_c|^2 / sigma_eps^2)`. A literal
  implementation mis-scales the LLRs.
* The SC/MMSE soft replica `z = [u_1..0..u_K]` uses filter outputs; the
  standard (Wang–Poor) replica uses soft symbols E[s] from decoder LLRs.
* In iteration 1 the LLRs of user k come from `u_k` (pre-MF); the MF
  correction of user k's own decision does not enter its LLR — only later
  layers benefit. A list-based soft output (max-log over the M candidate
  metrics) would use the MF work directly.
* "list-SD" appears in Fig. 6 but is not described.

### 1e. Missing related work
MF-SIC with SAC is a reliability-gated, per-layer generalisation of the
B-Chase detector (Waters & Barry, IEEE TSP 2008) / parallel detection
(Li et al.). A reviewer today would expect that comparison.

## 2. New ideas tested

| idea | status | result |
|---|---|---|
| Posterior-probability SAC: trigger MF when 1 - max_a P(a given z) > th, with z = u/g and error variance (1-g)/g | done (`tradeoff`) | Same BER with 2–3x fewer MF calls (K=4: 7.2e-4 at 2.1 % vs 7.9e-4 at 4.2 %; K=6: 1.19e-2 at 15.6 % vs 49 %) |
| QR-domain MF-SIC: one MMSE-extended QR, back-substitution, metric ‖y−Rb‖² − σ²‖b‖² | done (`qrtest.py`) | Bit-exact with paper MF-SIC (QPSK and 16-QAM); O(K²) per candidate, no K matrix inversions |
| Unbiased slicer for 16-QAM | in `qam16` run | see results |
| MF on every layer (dth = 0), upper bound of MF gain | in `users` run | see results |

## 3. FPGA notes
* Use the QR-domain form: preprocessing = 1 complex QR (CORDIC/Givens or
  MGS) per channel coherence interval; detection = back-substitution +
  slicer + PED accumulators.
* The SAC makes work data-dependent. Two architectures to compare:
  (a) fixed-complexity: M parallel candidate lanes always active on the
  first layer (B-Chase-like, deterministic throughput);
  (b) "fast path + shared MF engine": every symbol vector goes through the
  plain SIC pipeline, unreliable layers are queued to one shared MF engine
  sized by the trigger rate (posterior SAC keeps it low); fall back to the
  SIC decision on queue overflow (graceful degradation).
* Tools on Spectre: Vivado/Vitis HLS 2020.2 (C:\Xilinx) and AMD 2025.2.
