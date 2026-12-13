# MF-SIC (Li, de Lamare, Fa, 2011) — re-simulation review notes

Source: `MFSIC.tex` / `MFSIC.pdf` (Google Drive folder). No original MATLAB code
was in the folder; everything here is a fresh NumPy re-implementation
(`detectors.py`, `run_uncoded.py`), run on Spectre (22 cores). (Update 2026-12-12: the MATLAB R2021b
license on Spectre works again; Communications, Parallel Computing and 5G Toolbox
functions run, including nrLDPCEncode/nrLDPCDecode/nrRateMatchLDPC, verified by a
noiseless round trip with base graph 2. license('test','5G_Toolbox') still returns 0.)


## 0. Findings from the original 2011 MATLAB code (Drive folder 189zEz…)

The upload contains detector/function files only (no top-level simulation script),
so the exact SNR set-up and plotting scripts are not available. Files reviewed:
MFSIC.m, MFSIC_detector.m, MFSIC_tent.m, MBMFSIC.m, init_MB.m, filter_mmse.m,
shadow.m, supermut.m, MLrule.m, Slicer.m, sicQR.m, MFQR.m, SPIC_detector_ptp.m,
Demod2D_MIMO.m, MAP.m, MAP_lim.m, MAP_lim_DynClip.m, Gau_para_Bayers.m.
`run_orig.m` runs the original functions unmodified next to corrected versions on
identical samples (`orig/` is kept outside git).

### Bugs (confirmed by running the original code)
1. **Stale candidate pool in MFSIC.m / MBMFSIC.m.** When layer j is unreliable,
   `pool(j,:)` is set to the M candidates and is never overwritten with the selected
   symbol `optm(j)`. At a later unreliable layer j' the ML selection
   `MLrule(pool, y, CSI)` scores candidate c with row j = c-th candidate of layer j
   instead of the decided symbol, while the cancellation `r` used the decided one.
   Fix: `pool(j,:) = optm(j)` after the selection. Effect grows with the number of
   unreliable layers per vector (overloaded / low SNR): K=6, 12 dB: 2.6e-2 → 1.5e-2.
2. **MBMFSIC.m reads branch 1 for all branches**: `pool(i,:)=s_hat(i)` uses linear
   indexing, i.e. `s_hat(i,1)`; must be `s_hat(i,l)`.
3. **filter_mmse.m returns ZF, not MMSE**: `G = ((H'*H)\H')'` is active and the MMSE
   line is commented out. ZF is singular for K > N_R (overloaded Fig. 2 points).
   With these filters MB-MF-SIC is 2.7–6.3x worse than with MMSE (K=4..6, 12 dB), and
   worse than single-branch MF-SIC, which contradicts the published Fig. 2. So the
   paper was probably produced with an MMSE version; the uploaded file may be a later
   edit. Worth checking.
4. The commented MMSE line uses `nTx/10^(0.1*snr)` as noise variance — confirms the
   total-power SNR normalisation found by calibration (sigma^2 ∝ K).

Measured (run_orig.m, 5e4 vectors/point, QPSK, N_R = 4, total-power SNR):

| case | orig MFSIC.m | fixed MF-SIC | orig MBMFSIC (ZF) | orig MB + MMSE | fixed MB |
|---|---|---|---|---|---|
| K=4, 12 dB | 8.9e-4 | 7.7e-4 | 1.6e-3 | 5.9e-4 | 5.0e-4 |
| K=4, 16 dB | 1.3e-4 | 1.3e-4 | 2.7e-4 | 3.5e-5 | 2.3e-5 |
| K=5, 12 dB | 5.7e-3 | 4.0e-3 | 1.6e-2 | 2.9e-3 | 1.9e-3 |
| K=6, 12 dB | 2.7e-2 | 1.5e-2 | 9.3e-2 | 1.5e-2 | 7.0e-3 |


### Simulation drivers (Drive folder 1-a2bU…, 2009–2012 uncoded MF-SIC-SA project)
Files reviewed: QPSK/Perf_MFSICSA.m + MCVBLAST_rd.m, QAM/Perf_MFSICSA.m + MFSICSA.m,
QAM 2/MFSICSAC_QAM.m, QPSK SE/Perf.m + MFSICSA.m, PHD/Simulation/Simulate.m, and the
per-folder mapper/Slicer/shadow/supermut. No IDD driver is in this upload.
11. **SNR definition confirmed**: QAM/MFSICSA.m uses
    `sigma_n = sqrt(N_T/(snr*Mod_type))`, i.e. sigma^2 = K/(log2 M * Eb/N0) (total
    transmit power = K, Eb/N0 per bit of the whole vector). Simulate.m does the same via
    `awgn(H*Tx, EbNo + 10log10(modOrd))`. The early QPSK script uses
    `sqrt(N_T/snr)` (no log2 M, marked "CAUTIONS") — a 3 dB different axis; make sure
    every published curve used the same convention.
12. **Quasi-static block fading**: one channel H (and one ordering + filter set) per
    frame of 200–300 symbol vectors; stopping rule counts bit errors, which arrive in
    bursts per bad channel. Effective sample size is the number of frames, so the
    confidence intervals at low BER are wider than the bit count suggests. This also
    explains the low FLOPS/symbol figure in the paper: filter computation is amortised
    over the frame (fair only if the FSD's preprocessing is amortised the same way).
13. The stale-pool bug (item 1) is present in every MF-SIC version, from 2009
    (MCVBLAST_rd.m) to 2011 (MFSIC.m).
14. The SAC changed over time: the 2010 QPSK shadow.m flags symbols *close to the
    decision boundary* (|Re| < d or |Im| < d), a proper reliability test for QPSK
    (QPSK LLR ∝ distance to the boundary); the 2011 version (and the paper) flags symbols
    *far from the nearest point* (> d), a different region.
15. 16-QAM mapper is unit energy (/sqrt(10)) and the slicer is the plain nearest-point
    slicer on the biased MMSE output (no division by w^H h), confirming item 1c.
16. Folders use different modulation codes (QPSK folder: 0/1/2/3; QAM folder: 1/2/4/6 =
    log2 M); each folder is internally consistent, but mixing files across folders would
    silently select the wrong constellation.
17. On ZF vs MMSE: the published Fig. 2 MB curve (K=4: ≈6e-4, better than MF-SIC) matches
    MB with MMSE filters (5.0e-4 to 5.9e-4), not the uploaded ZF filter_mmse.m (1.6e-3);
    ZF is also singular for the overloaded K > 4 points. So ZF was probably used for other
    curves/baselines, but the published MB curves look MMSE.


### IDD drivers (Drive folder 1E__Uo…, 2010 SingleUser/MultiUser projects)
Files reviewed: SingleUser/SICCC/System_demo.m + SPIC_detector.m + MFSIC_detector.m,
SingleUser/PICCC/System_demo.m + PIC_detector.m, MultiUser/SICCC/untitled.m,
ref_forming.m. These are 2010 point-to-point (4x4) precursors; the 2011 K = 8 driver used
for Figs. 5–6 (with SPIC_detector_ptp, MB, LS channel estimation) is not in the upload.
The decoder/demapper come from the Coded Modulation Library (ConvEncode, SisoDecode,
Demod2D, Somap, Modulate_cml), which is not included.

18. **Residual-interference variance sign error (PIC_detector.m, SPIC_detector.m, and the
    commented block in SPIC_detector_ptp.m)**: `temp = 1 - s.^2` instead of
    `1 - abs(s).^2`. The constellation is `exp(1i*2*pi*[0 1 2 3]/4)` = {1, j, -1, -j}, so
    for a confidently known symbol at ±j the code gives variance 1 - (±j)^2 = **2**
    (should be 0), and for intermediate soft symbols the "variance" is complex, making
    Lambda non-Hermitian. Every soft-cancellation iteration (SC baseline in all
    iterations, MF-SIC-SC from iteration 2) uses a wrong MMSE filter. Because both the
    baseline and the proposed scheme share it, the relative comparison in Figs. 5–6 is
    distorted in an unknown direction.
19. **Noise variance vs. detector sigma**: noise is `sigma*(randn + 1i*randn)` (complex
    variance 2*sigma^2), but MFSIC_detector / PIC_detector use `sigma^2` in the MMSE
    filter (3 dB under-regularised).
20. **LLR scale**: `Demod2D(z, const, 1/sigma)` scales by 1/sigma — neither 1/(2 sigma^2)
    (channel) nor the post-filter V_k / sigma_eps^2. The error is SNR dependent:
    1.4x over-confident at Eb/N0 = 0 dB, 2.2x under-confident at 10 dB (vs. 1/(2 sigma^2)).
    The 2011 SPIC_detector_ptp.m changed this to 1/(2*sigma^2) (item 6).
21. Iteration 1 of MF-SIC-SC converts the pre-MF soft outputs z to LLRs (MFSIC_detector
    returns z, not the MF decisions) — same as item 5.
22. In this MFSIC_detector version, `MLrule` / `z_h(j)=optm(j)` sit outside the
    `if shadow` block: evaluated at every layer (harmless — row j is constant when
    reliable — but wasted work, and it scores stale completion rows).
23. Methodology: the information word `x` is generated once, outside the SNR and frame
    loops (same codeword every frame); the channel is block fading with one H per
    1000-bit codeword (quasi-static), so coded BER is outage dominated; `times = 1`
    (SICCC) / `times = 2` (PICCC) iterations as configured; MultiUser/untitled.m runs
    with `nTx = 1` (no multiuser interference) and d = 0.38; SICCC uses d = 0.517,
    the paper d = 0.5.
24. SNR convention here: `Es_N0 = Eb_N0 + 10log10(R) - 10log10(Nr)` with R = Rb*m*Nt,
    i.e. Eb counted per receive antenna (array gain excluded) — different from the
    uncoded convention (item 11). Figures mixing coded and uncoded results are on
    different axes.

### IDD-side observations
5. SPIC_detector_ptp.m (iteration 1) calls `MFSIC_detector` (SAC commented out → MF on
   every layer, d = 0.517 unused) and converts its *soft* outputs z (pre-MF) to LLRs:
   the MF decisions are discarded; MF only helps through cancellation of later layers.
6. LLR scaling uses `Demod2D(z, const, 1/(2*sigma^2))` — the channel noise variance —
   not the post-filter V_k / sigma_eps^2 (Gau_para_Bayers.m computes those but is not
   called here). The filter output is biased (gain g_k < 1), so the LLRs are mis-scaled.
7. The commented PIC block uses `temp = 1 - s.^2` for the residual variance; for complex
   symbols this must be `1 - abs(s).^2`. The soft-symbol block also hard-codes
   `reshape(Le,8,250)`.
8. MAP_lim.m (limited-candidate / list max-log) scales the metric by 1/(2σ²) and the
   prior by L/2 and then halves both, giving d/(4σ²) − xL/4, whereas MAP.m and
   MAP_lim_DynClip.m give d/σ² − xL/2: channel and prior terms are mis-weighted by
   a factor 2 relative to each other (affects the list-SD curves in Fig. 6).
9. MFQR.m is identical to sicQR.m (MF not implemented in the QR version).
10. MFSIC.m returns z_h for one vector only (z_h(j) is not indexed by snapshot);
    fine for nVec = 1 as used.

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

## 4. Clean IDD chain — measured (matlab/run_idd.m, 2026-12-12)
Setup: K = 8, N_R = 8, (7,5)_8 code, 498 info + 2 tail bits -> 1000 coded bits, random
interleaver per user, 500 QPSK symbols {1, j, -1, -j} (Gray), block Rayleigh fading (one H
per frame), perfect CSI, log-MAP BCJR (matches comm.APPDecoder to 5e-15). Eb/N0 per user per
receive antenna, sigma^2 = 1/(0.996 Eb/N0). All receivers on identical frames; 224–2800
frames per point (results_idd.json).

| BER @ 0 dB             | it 1   | it 2   | it 4   |
|------------------------|--------|--------|--------|
| SC                     | 1.2e-2 | 6.1e-5 | 2.2e-5 |
| SC (2010 code)         | 1.5e-2 | 1.9e-3 | 1.1e-3 |
| SIC-SC                 | 4.7e-3 | 7.4e-5 | 2.2e-5 |
| MF-SIC-SC (2010 code)  | 1.7e-3 | 1.3e-3 | 1.1e-3 |
| MF-SIC-SC (fixed)      | 1.5e-3 | 3.8e-5 | 2.2e-5 |
| MF-SIC list-LLR (new)  | 5.1e-4 | 3.3e-5 | 2.2e-5 |
| Single-user bound      | 2.2e-5 |        |        |

* The 2010 SC bugs create an error floor 30–100x above the corrected chain (0–3 dB).
  Ablation: the variance bug (1 - s.^2) alone gives the floor (4.9e-4 at 0 dB, it 4); the
  scaling bugs alone mainly slow convergence at low SNR (2.6e-2 vs 3.1e-3 at -4 dB).
* Corrected, every receiver reaches the single-user bound by iteration 3–4; SC catches up
  with MF-SIC-SC by iteration 2 (-2 dB: 1.0e-3 vs 1.2e-3), so the paper's "fewer
  iterations" benefit does not survive the fix.
* NEW list-LLR front end (max-log over MF-SIC candidates + single-bit flips of the best):
  ~3x lower first-iteration BER than MF-SIC-SC (5.1e-4 vs 1.5e-3 at 0 dB), small lead at
  iteration 2. This is where MF-SIC's candidate work pays off in a coded system.
* Axis: the paper's single-user curve hits 1e-5 near 14 dB vs 0.5 dB here (~13 dB offset);
  not explained by the 2010 SNR formula, so the published coded axis cannot be mapped.

## 5. GL-SIC (gated list SIC) and benchmarks — Phase 1/2 (branch glsic-phase1, 2026-12-12)
Plan: posterior gate + QR-domain MF-SIC + list LLRs as one detector (GL-SIC), benchmarked
against EP, soft K-best and MMSE-PIC; letter first. Code: `matlab/glsic_prep.m`, `glsic.m`,
`glsic_llr.m`, `det_ep.m`, `det_kbest.m`, `demap_gen.m`; drivers `run_glsic_uncoded.m` (S3),
`run_bench.m` + `ldpc_frame.m` (S1, NR LDPC), `run_idd_s2.m` + `idd_frame_s2.m` (S2).

### Verification
* `glsic_check` (1e5 vectors per configuration, 18 configurations, QPSK/16-QAM, 4x4/8x8):
  QR-domain z and g equal the MMSE-SIC filter quantities (5e-15); decisions and gate flags
  identical to `mfsic_core(...,'post')` on every vector; metric identity
  ||r-Hx||^2 = ||y-Lx||^2 - s2||x||^2 + c exact (6.6e-14); M-QAM list LLRs reproduce the
  QPSK `idd_iter1 'list'` LLRs (7.3e-14). g_k = 1 - s2/L_kk^2 comes free with the QR.
* `bench_check`: EP (complex form, T = 0) == MMSE-PIC `idd_sc` with priors (3.5e-13);
  real form == complex form at T = 0 without priors (1.5e-13); K-best with a full list ==
  brute-force max-log APP with priors, 4x4 QPSK and 3x3 16-QAM (1.6e-12, 5.1e-13).

### Uncoded (S3, total-power SNR, 3e5 vectors / 300 errors per point; high-SNR points have few errors)
| case | SIC | paper gate | GL-SIC 0.05 | GL-SIC 0.01 | MF always | ML |
|---|---|---|---|---|---|---|
| 4x4 QPSK 16 dB | 1.6e-3 | 1.1e-4 (1.0 %) | 1.0e-4 (0.4 %) | 3.3e-5 (0.8 %) | 2.6e-5 | 2.0e-5 |
| 8x8 QPSK 12 dB | 5.0e-3 | 3.4e-4 (3.4 %) | 4.7e-4 (1.0 %) | 1.9e-4 (1.8 %) | 2.9e-4 | — |
| 8x8 16-QAM 20 dB | 7.7e-3 | 4.5e-4 (7.0 %) | 4.7e-4 (1.5 %) | 1.4e-4 (2.3 %) | 3.0e-4 | — |
(percent = layers that trigger MF.)
* The posterior gate reaches the paper gate's BER with 2–5x fewer MF calls, or 3x lower BER at
  equal calls. Mean cost stays within 5–60 % of plain SIC above the waterfall (8x8 16-QAM 20 dB:
  1970 vs 1217 real mults per vector), but the worst case is 4–20x SIC (up to 24.6k) — the
  hardware argument needs a bounded variant (cap on triggered layers per vector).
* **Gating also helps performance**: "MF always" (th = 0) is worse than th = 0.01 at mid SNR
  (8x8 16-QAM 16 dB: 2.1e-3 vs 1.3e-3): MF on reliable layers can replace a correct decision
  through the greedy-completion metric.
* Diversity: GL-SIC stays above ML at high SNR (4x4 QPSK 20 dB: 1.4e-5 vs 8e-7).
* EP (real-valued form, as in the reference; complex-circular form is worse) is far from ML in
  small square uncoded systems: 4x4 QPSK 16 dB EP 1.4–2.0e-4 for T = 5..20 and damping 0.5..0.95,
  GL-SIC 0.05 9.4e-5, K-best 16 = ML 1.9e-5.

### Coded — first observations (runs in progress)
* S2 smoke (paper IDD set-up, -1 dB, 4 frames): iteration-1 BER K-best16 1.1e-3, GL-SIC 1.3e-3,
  EP 1.5e-3, paper-gate list 1.6e-3, MMSE-PIC 1.8e-2; all at the single-user bound by it2.
* **GL-SIC in every IDD iteration degrades** (1.3e-3 -> 6e-3): its list ignores the decoder
  priors, so the prior-consistent vector is often missing and max-log LLRs become confidently
  wrong. Use GL-SIC in iteration 1 + MMSE-PIC after, or make candidate generation prior-aware
  (open design item).
* S1 (NR LDPC, 8x8 16-QAM, rate 1/2) at -1 dB, rho = 0: FER EP 0.52, LMMSE 0.98, K-best and
  GL-SIC ~1.0 — EP leads at low SNR in single-pass coded detection; full grid pending.

### Prior-aware GL-SIC for IDD (commit f0b2e85 + smoke, 8 frames per point — indicative only)
`glsic(..., lp)`: per-layer slicing, gate and candidate ranking use the posterior
-|z/g - a|^2/((1-g)/g) + lp(k,a); candidates selected by channel metric + prior term; the
prior hard-decision vector joins the list. Without lp the algorithm is unchanged
(glsic_check, 2e4 vectors x 18 configurations: identical decisions/gates, LLRs 6.6e-14).

| -3 dB, BER it1 / it2 / it4 (FER it4) | mults/vector it1 -> it4 |
|---|---|
| MMSE-PIC 4.1e-2 / 2.7e-3 / 9.7e-4 (0.109) | 3925 -> 3925 |
| GL-SIC + PIC 1.8e-2 / 2.3e-3 / 8.8e-4 (0.094) | 7771 -> 3925 |
| GL-SIC every iteration, channel-only list 1.8e-2 / 2.8e-2 / 4.2e-2 (0.812) | 7771 -> 7771 |
| **GL-SIC every iteration, prior-aware list 1.8e-2 / 1.6e-3 / 7.8e-4 (0.078)** | 7771 -> 3647 |
| EP T=3 1.5e-2 / 9.4e-4 / 7.8e-4 (0.078) | 19200 |
| K-best 16 1.5e-2 / 9.7e-4 / 7.8e-4 (0.078) | 3616 |
| single-user bound 7.5e-4 (0.078) | |

* The prior-aware list removes the degradation and reaches the single-user bound by it4 at
  -3 dB (by it2 at -2 / -1 dB), equal to EP and K-best.
* Its cost falls across iterations (priors make the gate rarely trigger): ~K-best-16 level,
  below MMSE-PIC, ~5x below EP. Iteration 1 is the expensive one at low SNR.
* Full S2 run with this variant queued on Spectre (glsic2\matlab, s2p.log).

### Trigger cap — bounded worst case (commit 509bcc9, run_glsic_cap, ~300 errors per point)
`glsic(..., cap)`: at most `cap` MF layers per vector (first unreliable layers win, later ones
keep the SIC decision). Worst case in closed form (`glsic_wc`): MF on layers 1..cap; tight
(attained with forced MF) and never exceeded in T5.

| case, th = 0.01 | uncapped | cap 2 | cap 1 | cap 0 = SIC | worst case cap 2 vs uncapped |
|---|---|---|---|---|---|
| 8x8 16-QAM 16 dB | 1.65e-3 | 1.66e-3 | 2.21e-3 | 1.77e-2 | 9345 vs 24641 (7.7x vs 20x SIC) |
| 8x8 16-QAM 20 dB | 1.13e-4 | 1.13e-4 | 1.33e-4 | 7.31e-3 | |
| 8x8 QPSK 8 dB | 5.44e-3 | 5.50e-3 | 7.83e-3 | 1.96e-2 | 3553 vs 9761 (4.8x vs 13x SIC) |
| 8x8 QPSK 12 dB | 1.76e-4 | 1.76e-4 | 2.80e-4 | 4.31e-3 | |
| 4x4 QPSK 16 dB | 4.25e-5 | 4.25e-5 | 4.44e-5 | 1.64e-3 | 1073 vs 1617 |

* **cap = 2 is free** (within Monte-Carlo error) in every case, and cuts the guaranteed worst
  case 2.6–2.7x for K = 8; mean cost unchanged. Recommended default.
* cap = 1 is nearly free at high SNR / th = 0.05, costs 1.2–1.6x BER at low SNR with th = 0.01.
* Fraction of vectors that would exceed the cap is small: cap 2 -> <= 6 % (8x8 QPSK 8 dB),
  < 1 % above the waterfall.
* Hardware reading: fixed budget = SIC pass + 2 MF engines' worth of completions per vector;
  the posterior gate decides where to spend them.

### Coded benchmarks S1 / S2 — results (glsic2 runs, 2026-12-12; first runs died with the tunnel)
**S1** (NR LDPC BG2 rate 1/2, 8x8 16-QAM, single pass, RB-wise block fading; 128–1504 frames
x 8 codewords per point). Approximate Eb/N0 [dB] at FER = 1e-2 (interpolated):

| detector | rho 0 | rho 0.5 | rho 0.7 | mean mults/vector (rho 0, 2 dB) |
|---|---|---|---|---|
| EP T=5, LLR clip 8 (fixed baseline) | 0.5 | 4.05 | 8.3 | 30.3k |
| EP T=5, LLR clip 50 (original) | 0.6 | 4.9 (**floor ~1e-3, rising with SNR**) | **floor ~1e-2** (5.8e-3 at 10 dB, 0.7–1.1e-2 at 11–14 dB) | 30.3k |
| K-best 64 / 32 / 16 | 0.6 / 0.9 / 1.3 | 3.5 / 3.7 / 3.9 | 6.3 / 6.5 / 7.2 | 32.9k / 17.2k / 9.3k |
| GL-SIC 0.05 | 1.8 | 5.2 | 9.6 | 21.7k (max 30.3k) |
| GL-SIC 0.05 cap 2 | 2.1 | 5.6 | 9.9 | 14.7k (max 15.0k) |
| LMMSE | 2.2 | 6.0 | 10.5 | 0.8k |
| MMSE-SIC (hard cancel.) | 5.3 | > 9 | > 9 | 1.1k |

(rho 0.7: 6–9 dB from the main run at 128 frames per point, 10–14 dB from `run_bench_ext.cmd`
at 1504 frames per point. Preprocessing (QR / LMMSE
inverse per RB) excluded for all but EP, whose per-vector inversions are included.)
* GL-SIC is ~1.2–1.3 dB behind soft K-best 64 (rho 0, 0.5) and ~3.3 dB at rho 0.7; K-best 16,
  which costs less, beats it by 0.5 / 1.3 / 2.4 dB. GL-SIC stays ~0.4–0.9 dB ahead of LMMSE. In the 16-QAM waterfall region most layers trigger, so the gate saves little; the cap
  costs ~0.3–0.4 dB here (unlike the uncoded case).
* **EP floor at rho = 0.5** (3.3e-4 at 6 dB -> 1.8e-3 at 9 dB) **and ~1e-2 at rho = 0.7**: likely instability of this EP
  implementation in correlated channels (damping / variance floor / negative-precision
  handling). Must be fixed or explained before EP is used as a published baseline.

**S2** (paper IDD set-up, K = 8 QPSK, 204 frames per point, 720 at 1 dB). BER:

| | it1 0 dB | it2 -3 dB | it4 -3 dB | mults/vector it1 / it2 (-3 dB) |
|---|---|---|---|---|
| MMSE-PIC | 1.2e-2 | 3.3e-3 | 9.5e-4 | 3925 / 3925 |
| paper-gate list + PIC | 5.7e-4 | 3.3e-3 | 9.9e-4 | — / 3925 |
| GL-SIC + PIC (cap 2) | 4.8e-4 (5.5e-4) | 3.0e-3 (3.3e-3) | 9.7e-4 (9.4e-4) | 7558 (6027) / 3925 |
| GL-SIC prior-aware (cap 2) | 4.8e-4 (5.5e-4) | 2.0e-3 (2.2e-3) | 9.7e-4 (9.5e-4) | 7558 (6027) / 4245 |
| EP T=3 | 4.8e-4 | 1.4e-3 | 9.3e-4 | 19200 / 19200 |
| K-best 16 | **1.7e-4** | **1.4e-3** | 9.5e-4 | **3616 / 3616** |
| single-user bound | 1.6e-5 | 9.2e-4 | 9.2e-4 | |

* All receivers reach the single-user bound by iteration 4. Prior-aware GL-SIC closes part of
  the it2 gap (2.0e-3 vs 3.0e-3 for GL-SIC + PIC) but K-best 16 is better in it1 and it2 at
  half the cost.

### Go/no-go (all S1/S2 runs complete)
**No-go for GL-SIC as a soft-output detector**: soft K-best dominates it in S1 and S2
(better FER/BER at equal or lower cost). GL-SIC's demonstrated strength is hard-output /
uncoded detection: near-ML BER at near-SIC mean cost with a bounded worst case (cap 2 free).
Options for the letter: (a) reposition as a low-complexity hard-output detector benchmarked
against K-best/FSD on BER vs mean and worst-case complexity; (b) narrow to QPSK/low-order
IDD with the cap; (c) drop the soft-detector claim. Open: EP floor at rho = 0.5.

### EP error floor in correlated channels — cause and fix (2026-12-12)
* **Cause** (`ep_diag`): not numerical — no cavity variance ever goes non-positive, and the
  guard / absolute variance floor change nothing. EP converges to an overconfident wrong
  fixed point: a wrongly decided neighbour gets a near-hard site (Lambda up to 1e8) and is
  cancelled as if known, so the cavity of x_k inherits false confidence -> extrinsic LLRs with
  |L| >= 20 and the wrong sign (up to ~2 % of bits at rho 0.7, 14 dB; none at T = 0 / MMSE).
  The LDPC decoder cannot recover confidently wrong bits -> FER floor rising with SNR.
* **Coded test** (S1 set-up, 608 frames x 8 codewords per point, frame errors):

| | rho 0.5: 7 / 8 / 9 dB | rho 0.7: 10 / 11 / 12 / 13 / 14 dB |
|---|---|---|
| EP T=5 (original, clip 50) | 3 / 9 / 13 | 23 / 37 / 56 / 54 / 32 |
| EP T=5 vrel 0.1 | 0 / 1 / 4 | 4 / 3 / 9 / 10 / 10 |
| EP T=5 vrel 0.3 | 0 / 0 / 0 | 0 / 0 / 0 / 1 / 1 |
| EP T=2 | 0 / 0 / 0 | 0 / 0 / 0 / 0 / 0 |
| **EP T=5, LLR clip 8** | **0 / 0 / 0** | **0 / 0 / 0 / 0 / 0** |
| LMMSE | 1 / 0 / 0 | 175 / 18 / 0 / 0 / 0 |

* **Fix: clip EP's output LLRs at +-8** (`det_ep` opts.clip = 8) — the same clip already used
  for K-best and GL-SIC, so it is also the fair comparison. The original +-50 clip let a few
  confidently wrong bits defeat the decoder. Waterfall check (clip must not cost SNR at
  rho 0 / 0.5 / 0.7) running: `run_bench_epwf.cmd`.
* **Waterfall check** (608 frames x 8 codewords per point): clip 8 costs nothing at rho 0
  (FER 1.2e-3 vs 1.6e-3 at 1 dB) and helps in correlated channels — rho 0.5: 1.25e-2 vs 3.0e-2
  at 4 dB; rho 0.7: 2.9e-2 vs 2.3e-1 at 8 dB, 0 vs 23 frame errors at 10 dB. FER = 1e-2 at
  0.5 / 4.05 / 8.3 dB (rho 0 / 0.5 / 0.7) vs 0.6 / 4.2 / 9.6 dB unclipped. The fixed EP sits
  between K-best 16 and K-best 64 at rho 0, and ~0.2 / 1.1 dB behind K-best 16 at rho 0.5 / 0.7.
  Use clip 8 for EP in every further comparison; the conclusions on GL-SIC are unchanged.

### Decisive hard-output benchmark — GL-SIC vs K-best and FSD (run_hardout, 2026-12-12)
Uncoded, total-power SNR, new channel per vector, common random numbers, ~300 bit errors per
point (fewer at the highest SNR), 2e5 vectors max. All detectors on the MMSE-extended QR;
K-best with MMSE-BLAST ordering, FSD with FSD ordering; multiplications per vector with
the same counting rules (preprocessing and comparisons/sorting excluded).

| case | best GL-SIC (0.01 cap 2, BLAST order): BER, mean / max mults | K-best 4: BER, mults (fixed) | ML / near-ML ref. |
|---|---|---|---|
| 8x8 16-QAM 16 dB | 5.9e-4, 2147 / 9345 | **7.1e-5**, 2560 | 3.8e-5 |
| 8x8 16-QAM 20 dB | 4.5e-5, 1314 / 9345 | **3.1e-6**, 2560 | 1.6e-7 |
| 8x8 QPSK 12 dB | 7.6e-5, 786 / 3553 | **2.5e-5**, 1168 | 2.4e-5 |
| 8x8 QPSK 16 dB | 1.6e-6, 738 / 3337 | **0 (of 1.6e6 bits)**, 1168 | 0 |
| 4x4 QPSK 12 / 16 dB | = ML (6.6e-4 / 1.6e-5), 267 / 1073 | = ML, 368 | 6.1e-4 / 1.6e-5 |
| 4x4 QPSK 20 dB | 3.8e-6, 242 / 685 | 0, 368 | 0 |

* **K-best 4 (MMSE-BLAST) is near-ML everywhere** and beats the best GL-SIC by 3–15x in BER
  in every 8x8 case, at a mean cost within -33 % / +20 % of GL-SIC and a 1.4–3.6x lower
  (and fixed) worst case. FSD nf=1 is also better than GL-SIC at 8x8 16-QAM (3.3e-4 at
  8752 fixed) but K-best 4 dominates FSD as well.
* GL-SIC's only edge: 4x4 QPSK, where it matches ML at 12/16 dB with ~30 % lower mean cost
  than K-best 4 (244–267 vs 368) — but a 3x higher worst case and a gap at 20 dB.
* MMSE (V-BLAST) ordering helps GL-SIC a lot (3–5x lower BER than the paper's column-norm
  ordering at equal cost); the cap again costs nothing.
* Caveat: sorting/comparison cost is not counted; it favours K-best slightly (64 candidates
  sorted per layer at 16-QAM), not enough to change the ranking.

### Decision point
**No-go for a hard-output letter.** With the coded results (S1/S2), GL-SIC is dominated by
soft K-best in every tested setting, and by small-list MMSE-ordered K-best for hard output.
The detector track does not support a publication. Remaining assets: (1) the verified
corrections to the 2011 paper (needs the co-authors); (2) the EP finding (confidently wrong
LLRs in correlated channels, fixed by LLR clipping; literature check needed before any
novelty claim); (3) the validated benchmark chain (NR LDPC, IDD, EP / K-best / FSD with
exactness checks) for future work.

### Literature check: EP overconfident LLRs in correlated channels + clipping (2026-12-13)
Web search (IEEE Xplore full texts not accessible; the Cespedes et al. TCOM 2014 / ISIT 2014
PDFs returned 403, so their LLR handling is unchecked).

**Already known (cannot be claimed):**
* EP degrades in correlated / ill-conditioned channels: Arai et al., arXiv 2509.23792 (2025,
  OvEP — outliers in the denoiser input from correlated LMMSE outputs propagate as spurious
  hard decisions; fix: overlapping-block EP); Luo et al., Entropy 27(10):1030, 2025 (transmit
  correlation rho 0.5-0.8; fix: DFT precoding); plus Chen et al. (correlated-channel EP) cited
  there. All uncoded, SER/BER only, no decoder LLRs.
* Approximate / reduced-search detectors give overconfident LLRs that cause coded error floors,
  fixed by LLR scaling or clipping: excited MCMC (arXiv 1707.03422), reduced-search enumeration
  (arXiv 2603.05441, per-bit scaling), learned SIC (arXiv 2601.16586, clip at 2x 95th pct.),
  max-log/SOVA turbo (Papke et al.; Vogt & Finger). GNN-EP turbo (Zhou et al., arXiv 2308.11335)
  reports reliability overestimation and uses adaptive LLR scaling (for GEPNet, not plain EP).
* LLR clipping itself is standard (Studer et al. JSAC 2008 / TIT 2010 soft-output sphere
  decoding; fixed-point LLR saturation in every hardware receiver).
* EP stabilisers in the literature: damping, minimum variance, negative-precision guard
  (Cespedes 2014; Santos & Murillo-Fuentes 2018) — no LLR clip reported in what was readable.

**Not found:** a paper showing a *coded FER floor of plain EP rising with SNR in correlated
channels*, traced to confidently wrong extrinsic LLRs at an overconfident fixed point, and
removed by LLR clipping (with damping / epsilon not helping and a relative variance floor
helping partially).

**Assessment:** a modest, probably new observation, but the remedy is standard practice and
the ingredients are known. Not a stand-alone letter. Usable as (a) a remark/section in a
benchmark or tutorial paper ("EP baselines must be LLR-clipped in correlated channels, or
comparisons are biased" — e.g. the unclipped EP in our S1 was 1.3 dB worse at rho 0.7), or
(b) a letter only if extended: principled clip/scaling from the EP cavity variance, LLR
calibration (reliability diagrams / ECE) vs rho, 3GPP CDL channels, IDD, and a comparison with
OvEP / DFT precoding. Before any claim: read Cespedes TCOM/ISIT 2014, Santos & Murillo-Fuentes
2018 and Chen et al. in full (institutional access).
