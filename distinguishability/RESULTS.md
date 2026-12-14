# Results: distinguishability of the sampled E0 responses (stage 5)

Every number below is read from `results/distinguishability.json`. That file comes from the production run on the
14 accepted E0 entries: 14 ECO–BH pairs, 91 ECO–ECO pairs and 91 residual pairs. It records the SHA-256 of the code
and of [METHOD.md](METHOD.md); `python -m eco_distinguish check` verifies these. Definitions are in METHOD.md. The
figures in `figures/` are drawn from the same file, and [walkthrough.ipynb](walkthrough.ipynb) explains each one.

**Scope.**
* These are similarities between responses at the sampled parameter points of one controlled experiment. E0 is
  nonrotating, axial ℓ = 2, with a Gaussian source and an observer at r* = 95 M.
* They are not parameter regions, contours or unique identifications. They are not detector statements: no detection
  probability, Bayes factor, event rate or mismatch threshold is computed or implied.
* The two INCONCLUSIVE library entries are excluded from every statistic: BS σ_c 0.270963 and QH E_Pl M 10^6.
* All comparisons are at equal mass except the unknown-mass fit (section 7, and section 14, step 4).

**How to read the numbers.**
* **D_SC(W)** is ‖a − b‖_W / N_ref. N_ref = ‖B‖_PR = 2.357 is the BH prompt norm. D_SC keeps the source clock, the
  sign and the amplitude.
* **M_SC(W)** is 1 − cos at the source clock. **M_PA(W)** is 1 − cos after the time, phase and amplitude alignment
  fitted on the prompt window PR. Both range over [0, 2]; a value above 1 means the windows are anti-correlated at that
  alignment.
* **M_τφ(W)** is shape only: time (|τ| ≤ 5 M) and phase are optimized out. It ranges over [0, 1].
* **n30 … n200** are the same statistics on the strain shape, weighted by the aLIGO design noise curve at 30, 60, 100
  and 200 M_⊙. This is a weighting of the comparison, not a detection statement.
* **Windows:** P = [100, 150) M, R = [150, 190) M, L = [190, 500] M, F = [100, 500] M. The BH prompt peaks at
  t = 151 M, so P and R split the prompt peak.
* **Uncertainty.** A value quoted without a marker is RESOLVED: it exceeds 3 times its numerical uncertainty, which
  combines refinement, control and interpolation terms, each assessed. Over all 8629 resolved records the median
  relative uncertainty is 3.5×10^-6, and 95 % lie below 3×10^-4.
* **Ordering.** DECIDED means two pair values differ by more than 3 times the sum of their uncertainties.
  *Undecided* orderings are marked as such and are not read as an order.

## 1. Summary

1. **The QH–BH similarity is prompt-dominated.**
   * Before t = 190 M all three QH points are unresolved from the BH at the numerical resolution: D_SC ≈ 10^-10 in P
     and R, UNRESOLVED. That is a statement about the resolution, not an equality.
   * Their whole difference is a late correction in L. The correction carries 1.2×10^-6 of the BH's F-window norm²;
     the BH itself keeps only 1.8×10^-4 of its F-window norm² in L.
   * A whole-record normalized match is therefore diluted by the shared prompt. M_τφ(F) = 6.1×10^-7, while the late
     window alone gives M_τφ(L) = 3.4×10^-3, 5600 times larger. With noise weighting at 60 M_⊙ the two are 2.1×10^-7
     and 4.9×10^-3.
2. **Under whole-record statistics, the closest cross-family pair is WH 2.005–QH 10^12, but this is a likeness to the
   BH.**
   * The pair has D_SC(F) = 0.112 and M_τφ(F) = 6.1×10^-3.
   * As competitors of WH 2.005, the BH and the three QH points lie within 0.6 % of each other.
3. **The closest GS–WH pair is GS 0.44–WH 2.005 under every whole-record statistic.**
   * This holds white and at all four masses: M_τφ(F) = 1.11×10^-2, n60 2.8×10^-3.
   * The pair needs almost no alignment (τ = −0.02 M, φ = 0.005 rad, A = 1.005), so the match is the shared prompt.
   * In the late window the pair has M_τφ(L) = 0.29.
   * At equal mass, all six quantified single observables separate the pair: the dominant late component's
     frequency, damping and quality factor, the residual onset, and the prompt and late residual amplitudes.
4. **Frequency can be matched; damping and timing are not matched at any of the library's sampled points.**
   * GS 0.47 and WH 2.05 have the closest dominant frequencies, 1.5 % apart, which a 1.5 % mass change would remove.
     Their quality factors still differ by 15 %, a ratio no mass change alters.
   * GS 0.47 and WH 2.005 have the closest quality factors, 2.6 % apart. Their frequencies differ by 4.9 % and their
     onsets by 11.6 M.
5. **For GS and WH, almost all of the difference from the BH lies after t = 150 M.** At most 0.2 % of ‖T − B‖²_F
   falls in P.
   * GS 0.4 has 97 % of ‖T − B‖²_F in R. The L share grows with compactness, to 62 % for GS 0.49.
   * WH has 66–92 % in L.
   * The ranking of the 91 ECO–ECO pairs by D_SC(F) is unrelated to the late, prompt-anchored ranking M_PA(L):
     Kendall τ = 0.002.
6. **BS is the only family with a substantial prompt difference from the BH.**
   * D_SC(P) = 0.12–0.18, against at most 5×10^-3 for GS and 2×10^-4 for WH.
   * The onset of the BS difference is at 115–121 M.
   * The BS late window holds only 9 % of the BH's late norm.
   * The three BS points are each other's nearest competitors under every statistic.
7. **Several late-window similarities disappear when timing and amplitude are retained.**
   * GS 0.4 matches the BH's late window in shape after a free phase: M_τφ(L) = 0.097, with φ* = −2.65 rad.
   * At the alignment fitted on the prompt, its late window is anti-correlated with the BH's: M_PA(L) = 1.81.
   * The same holds for GS 0.44 and every WH entry (section 6).
8. **Source width changes the magnitudes by factors of 2–4 but changes few conclusions.**
   * Moving the observer to r* = 120 M changes values by at most 3 % and no conclusion.
   * No whole-record nearest competitor changes. Two late-window ones do.
9. **Method sensitivity: the whole-record conclusions survive every method variant**, white and at 60 and 100 M_⊙.
   * At 30 and 200 M_⊙, three variants change the nearest competitor of one or two GS entries.
   * Late-window conclusions change under a few variants, for single WH entries.
   * Noise-weighted values carry a method sensitivity of order 10–40 %, mostly from the low-frequency treatment
     (section 9).
10. **With the mass ratio fitted, late-window mismatches fall by up to 95 %. What remains depends on the window and
    on how well the source time is assumed to be known** (section 7).
    * b's whole record is read at the other's mass and delay about the shared source time, and only then are both cut
      to the same fixed samples of Lu = [190, 398.9] M. Two earlier versions of the fit are withdrawn.
    * All 26 minima are RESOLVED and STABLE: the lowest minimum is the same in every realization, every numerical
      check and every comparison-grid level. Their uncertainties, which now include the comparison grid, are at most
      2.2×10^-5. 8 locations are interior and identified, 1 is interior but not identified, and 17 are held at a
      bound, which is a constraint of the question and not a determined value. QH against the BH stays at μ* ≈ 1
      (within 1.3×10^-5, but not exactly 1): a mass change cannot remove the late correction.
    * In 17 of the 26 fits the delay sits at its ±5 M bound, and a wider delay range lowers those minima by up to
      98 %. The window, the gate, the clock and the reference move the minimum of 24 fits by more than 2 % in μ or
      1 M in τ; only QH 10^8 and 10^10 against the BH stay within 0.2 M. A fitted minimum is a nonzero mismatch under
      these assumptions, not a detector statement.
    * A departure from the BH does not name the ECO. GS 0.4 and the three QH points depart from a rescaled BH by
      similar amounts (1.6–3.4×10^-3) and stay 0.026 apart from each other.
11. **At C*, a GS point added where the dominant GS pole has WH 2.005's quality factor, the pair with WH 2.005
    separates at equal mass. With the mass fitted, a mismatch remains under every question tested, and the lowest
    one is not at the mass ratio that aligns the dominant poles** (section 14).
    * C* = 0.46942545 lies between GS 0.44 and GS 0.47. A new E0 record there, made with the response library's own
      code, confirms the match in the waveform: its dominant Q, 7.9020 ± 3.2×10^-4, is WITHIN WH 2.005's
      7.9018 ± 2.7×10^-5. The mass ratio that aligns the dominant frequencies, μ_f = 1.047156, therefore also aligns
      the damping rates within these uncertainties. That is an agreement within uncertainty, not an exact equality of
      the complex poles.
    * At equal mass, all 87 decided statistics resolve the pair.
    * On Lu with |τ| ≤ 5 M, the mismatch changes by −0.0205 at the frequency-aligning ratio μ_f: from 0.1321 at
      μ = 1 to 0.1116, a change of 15.5 % of the μ = 1 value. The free fit reaches 0.0933 at μ* = 1.0284, with the
      delay at its bound.
    * The fit's numerical uncertainty is 1.5×10^-6, comparison-grid term included. Separately, across the question
      variants, which change what is compared, the minimum lies between 0.038 and 0.166. That range is descriptive,
      not an uncertainty.
    * The residual amplitude ratios are windowed in t/M, so they move with the mass. Under the dilation alone at
      μ_f, GS C*'s are 2.58 and 1.85 times WH 2.005's (descriptive).
    * This is one sampled pair at E0. It says nothing about a region, and nothing about detection.

## 2. Each ECO against its matched BH, by window (fig1)

White statistics. The last column splits ‖T − B‖²_F among P, R and L; the three disjoint windows make up F.

| Entry | D_SC(P) | D_SC(R) | D_SC(L) | D_SC(F) | M_SC(F) | M_τφ(F) | M_τφ(L) | M_PA(L) | ‖T−B‖² share P / R / L |
|---|---|---|---|---|---|---|---|---|---|
| GS 0.4 | 5.45×10^-3 | 0.145 | 0.0264 | 0.148 | 0.0103 | 0.0103 | 0.0967 | 1.81 | 0.001 / 0.967 / 0.032 |
| GS 0.44 | 9.94×10^-4 | 0.163 | 0.0656 | 0.176 | 0.0148 | 0.0145 | 0.120 | 1.43 | 0.000 / 0.861 / 0.139 |
| GS 0.47 | 4.0×10^-4 | 0.174 | 0.165 | 0.240 | 0.0278 | 0.0274 | 0.192 | 0.219 | 0.000 / 0.526 / 0.474 |
| GS 0.49 | 8.86×10^-6 | 0.149 | 0.188 | 0.240 | 0.0278 | 0.0276 | 0.533 | 1.45 | 0.000 / 0.384 / 0.616 |
| WH 2.0005 | 1.2×10^-10 (unresolved) | 0.0368 | 0.123 | 0.129 | 0.00821 | 0.00821 | 0.460 | 1.22 | 0.000 / 0.082 / 0.918 |
| WH 2.005 | 3.3×10^-8 (unresolved) | 0.0644 | 0.0914 | 0.112 | 0.00615 | 0.00615 | 0.300 | 0.866 | 0.000 / 0.332 / 0.668 |
| WH 2.02 | 1.17×10^-5 | 0.0783 | 0.119 | 0.142 | 0.0101 | 0.0100 | 0.521 | 1.14 | 0.000 / 0.302 / 0.698 |
| WH 2.05 | 1.65×10^-4 | 0.0734 | 0.103 (unquantified) | 0.127 | 0.00799 | 0.00798 | 0.747 | 0.757 | 0.000 / 0.336 / 0.664 |
| BS 0.18 | 0.183 | 0.319 | 0.0134 | 0.368 | 0.0656 | 0.0275 | 0.573 | 0.707 | 0.248 / 0.751 / 0.001 |
| BS 0.22 | 0.142 | 0.287 | 0.0135 | 0.320 | 0.0497 | 0.0236 | 0.564 | 0.754 | 0.196 / 0.802 / 0.002 |
| BS 0.25 | 0.117 | 0.269 | 0.0135 | 0.293 | 0.0416 | 0.0213 | 0.561 | 0.787 | 0.159 / 0.839 / 0.002 |
| QH 10^8 | 2×10^-10 (unresolved) | 4×10^-10 (unresolved) | 1.11×10^-3 | 1.11×10^-3 | 6.12×10^-7 | 6.12×10^-7 | 3.44×10^-3 | 3.44×10^-3 | 0.000 / 0.000 / 1.000 |
| QH 10^10 | 2×10^-10 (unresolved) | 2×10^-10 (unresolved) | 1.11×10^-3 | 1.11×10^-3 | 6.12×10^-7 | 6.12×10^-7 | 3.44×10^-3 | 3.44×10^-3 | 0.000 / 0.000 / 1.000 |
| QH 10^12 | 1×10^-10 (unresolved) | 2×10^-10 (unresolved) | 1.11×10^-3 | 1.11×10^-3 | 6.12×10^-7 | 6.12×10^-7 | 3.44×10^-3 | 3.44×10^-3 | 0.000 / 0.000 / 1.000 |

The table below gives the noise-weighted shape mismatch M_τφ(F), and at 60 M_⊙ also the late window and the
amplitude-sensitive distance D^n(F).

| Entry | n30 | n60 | n100 | n200 | n60 M_τφ(L) | n60 M_PA(L) | n60 D^n(F) |
|---|---|---|---|---|---|---|---|
| GS 0.4 | 1.20×10^-3 | 2.45×10^-3 | 4.47×10^-3 | 0.0135 | 0.208 | 1.59 | 0.0714 |
| GS 0.44 | 1.71×10^-3 | 3.49×10^-3 | 6.36×10^-3 | 0.0191 | 0.136 | 1.13 | 0.0854 |
| GS 0.47 | 3.74×10^-3 | 7.30×10^-3 | 0.0131 | 0.0388 | 0.199 | 0.242 | 0.124 |
| GS 0.49 | 5.20×10^-3 | 9.17×10^-3 | 0.0158 | 0.0428 | 0.520 | 1.45 | 0.138 |
| WH 2.0005 | 1.33×10^-3 | 2.45×10^-3 | 4.34×10^-3 | 0.0126 | 0.488 | 1.17 | 0.0708 |
| WH 2.005 | 1.09×10^-3 | 1.95×10^-3 | 3.39×10^-3 | 9.46×10^-3 | 0.327 | 0.801 | 0.0631 |
| WH 2.02 | 1.72×10^-3 | 3.13×10^-3 | 5.47×10^-3 | 0.0156 | 0.568 | 1.11 | 0.0799 |
| WH 2.05 | 1.37×10^-3 | 2.48×10^-3 | 4.35×10^-3 | 0.0125 | 0.891 | 0.936 | 0.0712 |
| BS 0.18 | 5.93×10^-3 | 9.40×10^-3 | 0.0141 | 0.0292 | 0.244 | 0.335 | 0.220 |
| BS 0.22 | 4.77×10^-3 | 7.79×10^-3 | 0.0120 | 0.0261 | 0.240 | 0.323 | 0.187 |
| BS 0.25 | 4.13×10^-3 | 6.87×10^-3 | 0.0108 | 0.0241 | 0.239 | 0.322 | 0.168 |
| QH (each) | 1.16×10^-7 | 2.05×10^-7 | 3.56×10^-7 | 9.95×10^-7 | 4.92×10^-3 | 4.92×10^-3 | 6.46×10^-4 |

**Where the difference begins.** The stage-3 residual onset is where |T − B| first exceeds 10^-3 A_ref, with
A_ref = 0.622 the BH prompt peak. By family:

| Family | Onset |
|---|---|
| BS | 115–121 M |
| GS | 141–156 M (rising with compactness) |
| WH | 151–170 M (earlier as r0 grows) |
| QH | 321–395 M (36.8 M later per factor 100 in E_Pl M) |

BS begins first and QH last. The GS and WH ranges overlap (GS 0.49 at 155.5 M, WH 2.02 at 155.0 M), although every
sampled GS–WH pair is separated by its onset (section 5). The onset is a property of the residual, so measuring it
requires the source time and the BH waveform (section 11).

**By family.**
* **GS.** The prompt agrees with the BH to D_SC(P) ≤ 5×10^-3. The difference sits in R for the least compact point and
  moves into L as compactness rises.
  * Whole-record mismatches are small: M_τφ(F) = 0.010–0.028, n60 (2.5–9.2)×10^-3.
* **WH.** The prompt agrees with the BH; the two most compact points are UNRESOLVED from it in P. 66–92 % of the
  difference lies in L.
  * Whole-record mismatches are the smallest of the three non-QH families: M_τφ(F) = 0.006–0.010. The late window
    differs strongly: M_τφ(L) = 0.30–0.75.
* **BS.** The response departs from the BH before the BH prompt peak and differs in the prompt itself:
  D_SC(P) = 0.12–0.18.
  * The late window L holds little energy for either record. ‖T‖_L/‖B‖_L = 0.088–0.092, so D_SC(L) = 0.0134 is
    essentially the missing BH late signal.
  * The stage-3 fit of the BS late residual finds only the BH fundamental (0.3737 − 0.0890i). It also finds this
    component, with one common amplitude 0.030 A_ref, in every GS and WH residual. This is consistent with no sampled
    GS, WH or BS record ringing at the BH fundamental in L.
* **QH.** The QH records are numerically unresolved from the BH before 190 M (section 10).
  * The amplitude-sensitive D_SC = 1.11×10^-3 is the same in L and F; the normalized whole-record statistics are
    smaller by the prompt dilution.

## 3. ECO against ECO: maps, nearest competitors and closest pairs (fig2, fig3)

**Closest pair per family combination.** Each cell gives the pair, then its value. *u* marks a minimum that is
undecided against the runner-up pair of the same combination.

| Combination | D_SC(F) | M_τφ(F) | n60 M_τφ(F) | M_τφ(L) | M_PA(L) |
|---|---|---|---|---|---|
| GS–GS | 0.4–0.44: 0.190 | 0.4–0.44: 0.0124 | 0.4–0.44: 3.02×10^-3 | 0.4–0.44: 0.0698 | 0.4–0.44: 0.150 |
| GS–WH | 0.44–2.005: 0.153 | 0.44–2.005: 0.0111 | 0.44–2.005: 2.77×10^-3 | 0.47–2.005: 0.232 | 0.44–2.005: 0.500 |
| GS–BS | 0.49–0.25: 0.366 | 0.4–0.25: 0.0387 | 0.4–0.25: 0.0111 | 0.4–0.25: 0.398 | 0.44–0.25: 0.598 |
| GS–QH | 0.4–10^8: 0.148 *u* | 0.4–10^8: 0.0103 *u* | 0.4–10^8: 2.45×10^-3 *u* | 0.4–10^8: 0.0998 *u* | 0.47–10^8: 0.217 |
| WH–WH | 2.0005–2.02: 0.165 | 2.0005–2.02: 0.0135 | 2.0005–2.05: 4.12×10^-3 | 2.0005–2.05: 0.407 | 2.0005–2.02: 0.862 |
| WH–BS | 2.05–0.25: 0.302 | 2.05–0.25: 0.0247 | 2.05–0.25: 8.46×10^-3 | 2.005–0.25: 0.669 | 2.005–0.25: 0.710 |
| WH–QH | 2.005–10^12: 0.112 | 2.005–10^12: 6.13×10^-3 | 2.005–10^12: 1.94×10^-3 | 2.005–10^10: 0.292 | 2.05–10^12: 0.773 |
| BS–BS | 0.22–0.25: 0.0514 | 0.22–0.25: 2.37×10^-4 | 0.22–0.25: 7.85×10^-5 | 0.22–0.25: 3.18×10^-5 | 0.22–0.25: 0.0248 |
| BS–QH | 0.25–10^8: 0.293 *u* | 0.25–10^10: 0.0213 *u* | 0.25–10^12: 6.87×10^-3 *u* | 0.25–10^8: 0.563 | 0.18–10^10: 0.708 *u* |
| QH–QH | 10^10–10^12: 1.49×10^-3 | 10^10–10^12: 1.11×10^-6 | 10^10–10^12: 3.42×10^-7 | 10^10–10^12: 6.19×10^-3 | 10^10–10^12: 6.19×10^-3 |

The *u* marks follow from QH being BH-like. A minimum against QH is undecided whenever the three QH points are
almost equally close.

**Nearest competitor of each entry.** Each cell gives the competitor, then the value. Every ordering against the
runner-up is DECIDED unless marked.

| Entry | D_SC(F) | M_τφ(F) | n60 M_τφ(F) | n200 M_τφ(F) | M_τφ(L) | M_PA(L) |
|---|---|---|---|---|---|---|
| GS 0.4 | BH 0.148 (undecided vs QH 10^8) | BH 0.0103 (undecided vs QH 10^8) | BH 2.45×10^-3 | BH 0.0135 | GS 0.44 0.0698 | GS 0.44 0.150 |
| GS 0.44 | WH 2.005 0.153 | WH 2.005 0.0111 | WH 2.005 2.77×10^-3 | GS 0.4 0.0140 | GS 0.4 0.0698 | GS 0.4 0.150 |
| GS 0.47 | WH 2.05 0.217 | WH 2.05 0.0227 | WH 2.05 6.94×10^-3 | WH 2.005 0.0332 | GS 0.44 0.171 | QH 10^8 0.217 |
| GS 0.49 | GS 0.4 0.222 | GS 0.4 0.0230 | GS 0.4 8.30×10^-3 | GS 0.4 0.0361 | WH 2.05 0.458 | GS 0.4 0.724 |
| WH 2.0005 | BH 0.129 | BH 8.21×10^-3 | BH 2.45×10^-3 | BH 0.0126 | GS 0.47 0.293 | WH 2.02 0.862 |
| WH 2.005 | QH 10^12 0.112 | QH 10^12 6.13×10^-3 | QH 10^12 1.94×10^-3 | QH 10^12 9.44×10^-3 | GS 0.47 0.232 | GS 0.44 0.500 |
| WH 2.02 | QH 10^8 0.142 | QH 10^8 9.98×10^-3 | QH 10^8 3.12×10^-3 | QH 10^8 0.0155 | GS 0.47 0.407 | WH 2.0005 0.862 |
| WH 2.05 | BH 0.127 | BH 7.98×10^-3 | BH 2.48×10^-3 | BH 0.0125 | WH 2.0005 0.407 | GS 0.47 0.669 |
| BS 0.18 | BS 0.22 0.0881 | BS 0.22 5.17×10^-4 | BS 0.22 1.84×10^-4 | BS 0.22 2.79×10^-4 | BS 0.22 1.70×10^-4 | BS 0.22 0.0391 |
| BS 0.22 | BS 0.25 0.0514 | BS 0.25 2.37×10^-4 | BS 0.25 7.85×10^-5 | BS 0.25 1.42×10^-4 | BS 0.25 3.18×10^-5 | BS 0.25 0.0248 |
| BS 0.25 | BS 0.22 0.0514 | BS 0.22 2.37×10^-4 | BS 0.22 7.85×10^-5 | BS 0.22 1.42×10^-4 | BS 0.22 3.18×10^-5 | BS 0.22 0.0248 |
| QH (each) | BH 1.11×10^-3 | BH 6.12×10^-7 | BH 2.05×10^-7 | BH 9.95×10^-7 | BH 3.44×10^-3 | BH 3.44×10^-3 |

**BH and QH as competitors.** Where the nearest competitor and the runner-up are the BH and a QH record, the two
values differ by at most 0.6 %.
* For GS 0.4 under the white F statistics this gap is 0.003–0.006 %, and the order is UNDECIDED.
* WH 2.005 and WH 2.02 have a QH nearest competitor. In both cases that QH record is closer than the BH by
  0.09–0.28 % (decided). The small late QH correction happens to overlap their late signal slightly.
* None of this is a likeness to the QH correction itself. Section 6 shows what the late window says instead.

## 4. The closest GS–WH pair (fig4)

**Under every whole-record statistic it is GS 0.44–WH 2.005.** This holds white and noise-weighted at 30, 60, 100 and
200 M_⊙.

| Statistic | GS 0.44 vs WH 2.005 |
|---|---|
| D_SC(F) | 0.153 |
| M_τφ(F) | 0.0111 ± 3.2×10^-7 |
| n60 | 2.77×10^-3 |
| n200 | 0.0147 |

**Nuisances fitted on F:** τ* = −0.022 M, φ* = +0.005 rad, A* = 1.005. The whole-record match needs no alignment: it
is the shared prompt.

**Refitted on the late window**, the same pair needs τ* = −1.79 M and A* = 0.46.
* It keeps M_τφ(L) = 0.291. Widening the shift range to ±50 M finds the same optimum.
* Anchored on the prompt: M_PA(L) = 0.500, with a prompt-to-late delay of −1.83 M and an amplitude ratio of 0.45.
* Under M_τφ(L) the closest GS–WH pair is GS 0.47–WH 2.005 instead (0.232).

**One observable at a time.** Stage-3 measurements, decided with the stage-3 rule:

| Observable | GS 0.44 | WH 2.005 | State |
|---|---|---|---|
| dominant late component, Mω | 0.4404 − 0.0636i | 0.4254 − 0.0269i | Re and Im both SEPARATE |
| quality factor Q = Re/(2 abs Im) | 3.46 | 7.90 | SEPARATES |
| residual onset | 144.9 M | 160.6 M | SEPARATES |
| prompt residual peak / A_ref | 0.190 | 0.0975 | SEPARATES |
| late residual peak / A_ref | 0.0982 | 0.0894 | SEPARATES |
| late residual peak time | 192.9 M | 194.1 M | UNQUANTIFIED in stage 3 |
| first residual packet | 172.7 M | 187.8 M | NOT_DECISIVE (refinement levels only) |
| packet spacing | not measured | 74.0 M | MISSING for GS |
| interface position x | −1.71 M | −9.98 M | model-internal, not measurable |

## 5. Frequency against damping and timing

The table lists the five GS–WH pairs closest in dominant frequency. The third, GS 0.47–WH 2.005, also has the closest
quality factors of all 16 pairs. μ_f is the ratio of dominant frequencies, Re ω_WH / Re ω_GS: the mass ratio that would
align the two frequencies.

| Pair | Re Mω | ΔRe | Q | ΔQ | μ_f | Δonset |
|---|---|---|---|---|---|---|
| GS 0.47–WH 2.05 | 0.4051 / 0.4113 | −1.5 % | 8.11 / 6.95 | 15 % | 1.015 | −2.0 M |
| GS 0.44–WH 2.005 | 0.4404 / 0.4254 | 3.5 % | 3.46 / 7.90 | −78 % | 0.966 | −15.7 M |
| GS 0.47–WH 2.005 | 0.4051 / 0.4254 | −4.9 % | 8.11 / 7.90 | 2.6 % | 1.050 | −11.6 M |
| GS 0.4–WH 2.0005 | 0.4502 / 0.4754 | −5.4 % | 2.02 / 5.43 | −91 % | 1.056 | −28.4 M |
| GS 0.4–WH 2.005 | 0.4502 / 0.4254 | 5.7 % | 2.02 / 7.90 | −119 % | 0.945 | −19.1 M |

ΔRe and ΔQ are relative to the mean of the two.

At equal mass, all five observables separate every one of the 16 GS–WH pairs: Re, Im, Q, onset and late amplitude.
Mass rescaling divides every frequency and damping rate by the same μ, so it can remove ΔRe but not ΔQ. The late
amplitude is a peak in a window fixed in t/M, so a mass rescaling moves that window across the residual; it is an
equal-mass diagnostic (section 11).
* The frequency-closest pair is separated by Q (15 %).
* The Q-closest pair still differs in Q by 2.6 %, which SEPARATES at the stage-3 uncertainty (3.5×10^-4 in Q). Its
  4.9 % frequency difference would be removed by a 5 % mass change. Its onsets differ by 11.6 M.
* No sampled pair is close in both.

Two remarks keep this from being read too broadly:
* **These are sampled points.** The GS quality factor rises with compactness: 2.02, 3.46, 8.11 and 48.0 at 0.40,
  0.44, 0.47 and 0.49. The sampled values bracket WH 2.005's 7.90 between GS 0.44 and GS 0.47. A single dominant pole
  therefore cannot exclude a GS–WH match at an unsampled compactness (section 14).
* **Onset needs the source clock, so it may not stand.** The onset is measured from the known source time. In an
  observation without that clock, the onset difference would not be available (section 11).

## 6. Similarities that disappear when timing and amplitude are retained

The three late-window statistics retain progressively more:
* M_τφ(L) keeps shape only.
* M_PA(L) uses the time, phase and amplitude fitted on the prompt.
* D_SC(L) keeps the source clock and the amplitude.

The table gives each entry against the BH. τ*_L, φ*_L and A*_L are the free late-window optimum. ‖T‖/‖B‖ is the
late-window norm ratio.

| Entry | M_τφ(L) | τ*_L | φ*_L | A*_L | M_PA(L) | M_SC(L) | ‖T‖_L/‖B‖_L | D_SC(L) |
|---|---|---|---|---|---|---|---|---|
| GS 0.4 | 0.097 | −0.03 M | −2.65 | 0.98 | 1.81 | 1.81 | 1.09 | 0.026 |
| GS 0.44 | 0.120 | +0.49 M | −2.21 | 3.9 | 1.43 | 1.35 | 4.5 | 0.066 |
| GS 0.47 | 0.192 | +0.01 M | −0.08 | 10.7 | 0.219 | 0.194 | 13.2 | 0.165 |
| GS 0.49 | 0.533 | +0.02 M | +2.93 | 6.4 | 1.45 | 1.46 | 13.6 | 0.188 |
| WH 2.0005 | 0.460 | +4.71 M | +0.01 | 4.9 | 1.22 | 1.22 | 9.0 | 0.123 |
| WH 2.005 | 0.300 | +1.20 M | −1.90 | 4.8 | 0.866 | 0.862 | 6.9 | 0.091 |
| WH 2.02 | 0.521 | +4.59 M | −0.07 | 4.2 | 1.14 | 1.13 | 8.7 | 0.119 |
| WH 2.05 | 0.747 | −0.02 M | +0.31 | 2.0 | 0.757 | 0.757 | 7.9 | 0.103 (unquantified) |
| BS (each) | 0.56–0.57 | −3.17 M | −0.42 to −0.46 | 0.04 | 0.71–0.79 | 1.05–1.07 | 0.09 | 0.013 |
| QH (each) | 3.44×10^-3 | 0 | 0 | 1.00 | 3.44×10^-3 | 3.44×10^-3 | 1.003 | 1.1×10^-3 |

**What disappears.**
* **GS 0.4 is the clearest case.** In shape its late window is the most BH-like of all GS and WH entries:
  M_τφ(L) = 0.097, with a late norm only 9 % above the BH's.
  * The match needs a phase rotation of −2.65 rad. At the source clock, or at the prompt alignment, the late windows
    are anti-correlated: M_SC(L) = M_PA(L) = 1.81.
  * Its late residual holds a GS component, 0.4502 − 0.1114i, with Q = 2.02. This is close to the BH fundamental's
    Q = 2.10 but 20 % higher in frequency.
* **GS 0.44 (0.120 → 1.43) and GS 0.49 (0.533 → 1.45)** follow the same pattern. Their late windows also carry 4.5 and
  13.6 times the BH's late norm.
* **WH.** All four entries go from 0.30–0.75 to 0.76–1.22. Two of them need a 4.6–4.7 M shift even inside the
  ±5 M range.
* **GS 0.47 is the exception.** Its late window is nearly in phase with the BH's, φ* = −0.08 rad, so
  M_PA(L) = 0.219 ≈ M_τφ(L). But it carries 13 times the BH's late norm, which D_SC(L) = 0.165 retains.
* **Between ECOs**, the shape-only nearest competitors in L are mostly GS points: GS 0.4–0.44 at 0.070, and GS 0.47
  for three of the four WH entries.
  * Retaining the prompt alignment moves six of the eight GS and WH nearest competitors.
  * GS 0.47's nearest becomes QH 10^8 (0.217), essentially the BH (section 3).

Ordering statistics over the 91 ECO–ECO pairs, as Kendall τ between rankings. The 14 ECO–BH pairs are not ranked:
each is one entry against its own BH record, not a pair of entries (`analysis.ordering.kendall_population`):

| Ranking compared with D_SC(F) | Kendall τ |
|---|---|
| M_SC(F) | 0.995 |
| M_τφ(F) | 0.80 |
| n60 M_τφ(F) | 0.79 |
| n200 M_τφ(F) | 0.68 |
| M_τφ(L) | 0.36 |
| D_SC(L) | 0.15 |
| M_PA(L) | 0.002 |

The nearest competitor changes for every GS and WH entry between D_SC(F) and M_τφ(L), and for seven of the eight
between D_SC(F) and M_PA(L). It never changes for BS or QH. Changing the statistic within the whole record, white or
noise-weighted, changes almost nothing:
* D_SC(F) to M_SC(F): 0 entries change their nearest competitor.
* D_SC(F) to M_τφ(F): 0.
* D_SC(F) to n60: 0.
* D_SC(F) to n200: 2 (GS 0.44 and GS 0.47).

## 7. Unknown mass (fig7)

The published fit rescales and delays the complete record before applying a fixed observation window. Earlier
development fits that moved the gate with the signal are superseded; their numerical tables are not part of this
release. METHOD.md section 5 preserves the protocol's amendment history. All values below use the final definition.

**What is computed** (METHOD.md section 5).
* μ = M_b/M_a ∈ [0.8, 1.25]. b is read on a's clock as b((t − τ)/μ): its whole record, through a cubic spline, about
  the common source time t = 0, with a delay of b's source |τ| ≤ 5 M (positive τ delays b). The declared scaling
  assumption is that each record's whole experiment (source, observer and clock) scales with its own object's mass.
* Only then are both cut to the same fixed samples of Lu = [190, 398.9] M on a's clock, with the same rectangular
  gate. The phase is a rotation of b's segment by its analytic signal (the zero-extended segment's exact Hilbert
  transform), and the norm of b's segment is recomputed for every (μ, τ). Nothing else moves: no shifted gate, no
  circular wrap, no extrapolation and no zero fill.
* **M_fit** is the minimum over μ, τ and φ. **M_1** is the minimum over τ and φ at μ = 1: the same statistic, window,
  support and optimization without the mass. dM_1 = M_1 − M_fit is computed in every realization (a paired
  difference).
* M_1 is not the equal-mass M_τφ(L) of sections 2–6, which shifts the cut segment on L = [190, 500] M and is
  unchanged. The two differ by factors of 0.97–2.1 over the 26 pairs; the largest is QH 10^12–BH, whose correction
  Lu truncates (below).
* **Why Lu ends at 398.9 M.** Every array of every record is finite to 519.89 M. Less stage 3's 15 M record edge, b
  can be read to 504.89 M, and the domain's worst corner (μ = 0.8, τ = −5 M) reads it at 1.25 × (t + 5 M). The window
  end can therefore be at most 398.912 M; the earlier 400 M was not supported. Nothing is clipped: a domain that
  leaves the support is refused.
* **The search.** Every local minimum of a 181 × 145 grid in (ln μ, τ), refined by bounded L-BFGS-B with the analytic
  gradient, restarted where it stalls, accepted only as a stationary point, and then polished by Newton steps on the
  analytic gradient (below). The minima are labelled 0 (the lowest), 1, 2, … and the labels stay fixed: every
  realization of section 7, every numerical check (a quintic spline, the spline through every second sample,
  Nelder–Mead, refinements started a quarter step to either side, a search grid twice as dense, a staggered search
  grid) and every comparison-grid level runs its own search and tracks each label. A finite grid proves no global
  optimum; the checks test the search.
* **The comparison grid** *(amendment after the review of c12cf9b; METHOD.md section 5, "Comparison grid")*. The
  members are compared at fixed nodes: the window's samples, the midpoints of 2984 cells of width h = 0.07 M on the
  edges [190.015, 398.895] M. The nodes are part of the numerical method, and no earlier term varied them. Every fit
  is therefore also run on the same cells divided into 2 and 4, with both members read from their native stage-3
  records. Each level runs its own search, tracks every label and forms its differences within itself. The term
  u_grid of the production level comes from the three levels and is stored apart, with its state and its levels.
* **Five separate reports per fit.**
  1. The minimum against zero, with M_1 and dM_1. u now holds section 7's terms, u_num and u_grid.
  2. Winning-basin stability over every realization, numerical check and grid level, in this order: SWITCHES when
     another minimum lies below label 0 somewhere (a confirmed switch stands whatever is missing elsewhere);
     UNDECIDED when label 0 is not tracked somewhere, with a search failure named apart from a minimum that moved;
     SINGLE when no other minimum exists anywhere; STABLE when label 0 is tracked everywhere and its margin to the
     next minimum is resolved; UNDECIDED otherwise.
  3. The location μ*, τ*, φ* with uncertainties, in three disjoint classes. BOUNDARY: μ* or τ* is held at its bound
     nominally or in any realization, check or grid level. INTERIOR_IDENTIFIED: the winner is STABLE or SINGLE and
     not FLAT, μ* and τ* have complete records, and the region within 3u of the minimum closes inside the domain.
     INTERIOR_UNRESOLVED: every other interior fit. An active bound is a constraint of the question, not a
     determined mass ratio or delay, so a coordinate held there carries no uncertainty.
  4. The boundary: whether μ* or τ* sits at its bound, nominally or in any realization, check or grid level.
  5. Robustness: the question variants of METHOD.md section 8, reported apart and never added to the uncertainty.

**The 26 fits.** The pairs are each ECO against its BH and the 12 distinct pairs of an entry with its nearest
other-family entry at equal mass (METHOD.md section 5). They were selected at equal mass and are not claimed to be the
closest pairs after the fit. u is the uncertainty of M_fit: section 7's terms, the numerical term and the
comparison-grid term, rounded up to two digits. The margin is the lowest other minimum minus M_fit. (bound) marks a
coordinate held at its bound, τ at ±5 M or μ at 0.8. Such a coordinate is a constraint of the question and carries no
uncertainty (–). The location column is report 3's class. The last column is the range of M_fit over the eight question
variants; they carry no uncertainty of their own.

| Pair | M_1 | M_fit | u | M_fit below M_1 | μ* | u of μ* | τ* (M) | margin | location | M_fit, question variants |
|---|---|---|---|---|---|---|---|---|---|---|
| GS 0.4–BH | 0.0646 | 3.45×10^-3 | 1.1×10^-6 | 94.7 % | 0.8687 | 3.4×10^-7 | +5.00 (bound) | 0.011 | bound | 1.0×10^-4–0.012 |
| GS 0.44–BH | 0.0973 | 0.0344 | 3.2×10^-6 | 64.6 % | 0.8493 | 5.9×10^-6 | +3.73 | 3.2×10^-3 | interior, identified | 0.023–0.043 |
| GS 0.47–BH | 0.188 | 0.168 | 1.3×10^-5 | 10.5 % | 0.9610 | 6.0×10^-6 | −2.01 | 9.8×10^-3 | interior, identified | 0.17–0.18 |
| GS 0.49–BH | 0.492 | 0.440 | 1.2×10^-6 | 10.6 % | 1.1311 | 5.6×10^-6 | +1.80 | 6.8×10^-3 | interior, identified | 0.20–0.55 |
| WH 2.0005–BH | 0.475 | 0.429 | 8.7×10^-6 | 9.7 % | 0.8952 | 9.6×10^-7 | −5.00 (bound) | 2.3×10^-3 | bound | 0.19–0.75 |
| WH 2.005–BH | 0.237 | 0.228 | 1.1×10^-7 | 4.0 % | 0.9687 | 5.7×10^-7 | −5.00 (bound) | 1.7×10^-3 | bound | 0.14–0.28 |
| WH 2.02–BH | 0.521 | 0.501 | 2.8×10^-6 | 3.8 % | 0.9579 | 3.9×10^-7 | −2.47 | 0.010 | interior, identified | 0.15–0.57 |
| WH 2.05–BH | 0.729 | 0.643 | 3.6×10^-6 | 11.7 % | 0.8341 | 1.9×10^-7 | +5.00 (bound) | 4.9×10^-3 | bound | 0.22–0.80 |
| BS 0.18–BH | 0.376 | 0.184 | 2.1×10^-5 | 51.1 % | 0.8000 (bound) | – (bound) | −5.00 (bound) | 0.087 | bound | 0.020–0.35 |
| BS 0.22–BH | 0.368 | 0.180 | 2.2×10^-5 | 51.1 % | 0.8000 (bound) | – (bound) | −5.00 (bound) | 0.085 | bound | 0.020–0.34 |
| BS 0.25–BH | 0.366 | 0.179 | 2.2×10^-5 | 51.0 % | 0.8000 (bound) | – (bound) | −5.00 (bound) | 0.086 | bound | 0.020–0.34 |
| QH 10^8–BH | 3.43×10^-3 | 3.43×10^-3 | 7.8×10^-8 | 1.0×10^-5 % | 1.0000 | 8.8×10^-8 | −0.0024 | 5.6×10^-3 | interior, identified | 4.3×10^-4–0.025 |
| QH 10^10–BH | 3.40×10^-3 | 3.40×10^-3 | 7.6×10^-8 | 3.6×10^-7 % | 1.0000 | 3.1×10^-8 | +0.0004 | 5.6×10^-3 | interior, identified | 4.3×10^-4–0.025 |
| QH 10^12–BH | 1.64×10^-3 | 1.64×10^-3 | 5.4×10^-8 | 1.2×10^-5 % | 1.0000 | 5.0×10^-9 | +0.0014 | 5.6×10^-3 | interior, identified | 1.6×10^-10–0.012 |
| GS 0.4–QH 10^8 | 0.0668 | 0.0265 | 2.7×10^-6 | 60.2 % | 0.9402 | 1.4×10^-7 | +5.00 (bound) | 0.025 | bound | 6.4×10^-4–0.089 |
| GS 0.44–QH 10^10 | 0.0988 | 0.0726 | 2.6×10^-6 | 26.5 % | 0.9142 | 8.9×10^-7 | +5.00 (bound) | 1.7×10^-3 | bound | 0.025–0.071 |
| GS 0.47–QH 10^8 | 0.187 | 0.181 | 9.5×10^-6 | 3.2 % | 1.0116 | 9.3×10^-7 | +5.00 (bound) | 1.3×10^-4 | bound | 0.17–0.20 |
| GS 0.49–WH 2.05 | 0.334 | 0.275 | 2.7×10^-6 | 17.7 % | 1.0197 | 3.5×10^-6 | +2.06 | 0.037 | interior, identified | 0.064–0.28 |
| GS 0.47–WH 2.0005 | 0.255 | 0.254 | 3.9×10^-6 | 0.3 % | 1.0050 | 3.5×10^-6 | −4.99 | 0.015 | interior, not identified | 0.14–0.30 |
| GS 0.47–WH 2.005 | 0.134 | 0.0924 | 9.4×10^-7 | 30.8 % | 1.0293 | 1.5×10^-6 | +5.00 (bound) | 8.4×10^-3 | bound | 0.039–0.17 |
| GS 0.47–WH 2.02 | 0.348 | 0.160 | 4.3×10^-6 | 53.9 % | 0.8986 | 1.5×10^-6 | −5.00 (bound) | 2.7×10^-3 | bound | 0.13–0.19 |
| GS 0.4–BS 0.18 | 0.421 | 0.116 | 2.0×10^-5 | 72.5 % | 1.2230 | 1.8×10^-7 | +5.00 (bound) | 0.11 | bound | 0.034–0.43 |
| GS 0.4–BS 0.22 | 0.408 | 0.111 | 1.7×10^-5 | 72.7 % | 1.2205 | 4.3×10^-7 | +5.00 (bound) | 0.078 | bound | 0.033–0.38 |
| GS 0.4–BS 0.25 | 0.397 | 0.109 | 1.6×10^-5 | 72.6 % | 1.2189 | 5.1×10^-7 | +5.00 (bound) | 0.061 | bound | 0.033–0.38 |
| GS 0.4–QH 10^10 | 0.0667 | 0.0265 | 2.7×10^-6 | 60.2 % | 0.9402 | 1.4×10^-7 | +5.00 (bound) | 0.025 | bound | 5.9×10^-4–0.089 |
| GS 0.4–QH 10^12 | 0.0656 | 0.0257 | 2.6×10^-6 | 60.7 % | 0.9402 | 1.4×10^-7 | +5.00 (bound) | 0.025 | bound | 2.8×10^-4–0.083 |

**Tally.** All 26 minima are RESOLVED and STABLE, on every comparison-grid level as well. 8 locations are interior and
identified, 1 is interior but not identified (GS 0.47–WH 2.0005), and 17 are held at a bound: τ* at ±5 M, and in the
three BS–BH fits μ* at 0.8 as well. Under at least one question variant every optimum lies more than one grid step
from label 0, and for 24 fits more than 2 % in μ or 1 M in τ (report 5). Against c12cf9b no decision changed; every
u(M_fit) grew, by a median factor of 5.1 (below).

**Report 1: the minimum.**
* All 78 values of M_1, M_fit and dM_1 are RESOLVED, on every grid level. The uncertainty of M_fit is at most
  2.2×10^-5 (BS 0.25–BH; relative, at most 3.2×10^-4, in GS 0.4–BH), that of M_1 at most 2.4×10^-5 and that of dM_1
  at most 1.9×10^-5. The comparison-grid term is more than half of u(M_fit) in 18 fits.
* What the fit removes, dM_1 / M_1:
  * 50–95 %: GS 0.4–BH (94.7 %); GS 0.4 against the three BS points (72.5–72.7 %); GS 0.44–BH (64.6 %); GS 0.4
    against the three QH points (60.2–60.7 %); GS 0.47–WH 2.02 (53.9 %); BS–BH (51.0–51.1 %, at the μ = 0.8 edge).
  * 10–31 %: GS 0.47–WH 2.005 (30.8 %), GS 0.44–QH 10^10 (26.5 %), GS 0.49–WH 2.05 (17.7 %), WH 2.05–BH (11.7 %),
    GS 0.49–BH (10.6 %), GS 0.47–BH (10.5 %).
  * Under 10 %: WH 2.0005–BH (9.7 %), WH 2.005–BH (4.0 %), WH 2.02–BH (3.8 %), GS 0.47–QH 10^8 (3.2 %),
    GS 0.47–WH 2.0005 (0.3 %).
  * QH against the BH: at most 1.3×10^-7 of M_1. μ* is approximately 1, not exactly: 1.0000126, 0.9999976 and
    0.9999903 for QH 10^8, 10^10 and 10^12, between 78 and 1971 times its uncertainty from 1 (u ≤ 8.8×10^-8). The
    reduction is RESOLVED and negligible: a mass change cannot remove the late correction.
* A RESOLVED M_fit is a nonzero numerical mismatch under the declared scaling assumption, this window and this
  delay range. It is not a detector statement and not a unique identification.

**Report 2: winning-basin stability.** All 26 fits are STABLE.
* Label 0 is MATCHED in every row: every realization, every numerical check and every comparison-grid level, 21–33
  rows per fit. No row finds a lower minimum elsewhere (no DEEPER minimum, no search failure), and no label 0 is
  UNCONVERGED.
* Every margin is RESOLVED, on every grid level. The smallest is GS 0.47–QH 10^8's: 1.26×10^-4, 45 times its
  uncertainty (88 times at c12cf9b), to a minimum at μ = 0.9745, τ = +4.34 M. Every other margin exceeds 1300 times
  its uncertainty.
* No nearest competitor is FLAT. The lowest barrier between label 0 and its nearest competitor is 6.7×10^-3, in
  GS 0.47–WH 2.0005.

**Report 3: location.**
* Three disjoint classes (METHOD.md section 5). **Interior and identified (8):** GS 0.44, 0.47 and 0.49, WH 2.02 and
  the three QH points, each against the BH; and GS 0.49–WH 2.05. **Interior, not identified (1):** GS 0.47–WH 2.0005.
  **Held at a bound (17):** the fits of report 4.
* μ* is COMPLETE in the 23 fits that do not hold it at 0.8, with u(μ*) ≤ 6.0×10^-6, and τ* in the 9 interior fits.
  A coordinate held at its bound carries no uncertainty: the bound is a constraint of the question, not a determined
  mass ratio or delay. *(At c12cf9b a fit at a bound could be called identified; 25 were.)*
* GS 0.47–WH 2.0005 is not identified. Its minimum lies 0.011 M inside the τ = −5 M bound, and the region within 3u of
  it (half-width 0.13 M in τ) reaches the bound. Its M_fit is only 0.3 % below M_1.
* One descriptive record is UNQUANTIFIED, because its refinement ladder gives no estimate: the gap to label 11 of
  GS 0.4–QH 10^10. It enters no decision. Four more were UNQUANTIFIED at c12cf9b (τ* and φ at μ = 1 of QH 10^8–BH,
  φ of GS 0.4–BS 0.18, A of QH 10^12–BH). Their ladders were set by where the optimizer stopped, and after the polish
  they are COMPLETE (below).

**Report 4: the boundary.**
* **τ at its bound.** 17 fits hold τ* at ±5 M, nominally and in every realization, check and grid level:
  * GS 0.4–BH, and WH 2.0005, 2.005 and 2.05 against the BH;
  * the three BS–BH;
  * GS 0.4 against the three QH points and the three BS points;
  * GS 0.44–QH 10^10;
  * GS 0.47 against QH 10^8, WH 2.005 and WH 2.02.
* **μ at its edge.** The three BS–BH fits also hold μ* at its lower edge, 0.8.
* **Interior.** Nine fits are interior in both:
  * GS 0.44, 0.47 and 0.49, WH 2.02 and the three QH points, each against the BH;
  * GS 0.49–WH 2.05;
  * GS 0.47–WH 2.0005, 0.011 M from its bound.
* At a bound, M_fit is the minimum of the stated question, not a stationary point of M. The delay range is part of
  the question, and the variants with |τ| ≤ 20 M and 50 M show what lies beyond it (report 5).

**Report 5: robustness to the question** (fig7, right: the band). Each variant runs its own search. The table gives
the median and the largest relative change of M_fit over the 26 fits, and the number of optima displaced by more than
one grid step: the variant's lowest minimum, mapped to the production coordinates, lies more than one grid step
(0.25 % in μ or 0.07 M in τ) from label 0 (METHOD.md section 8). That counts how far the optimum moved; it does not
test whether the two optima share a basin. The two longer delay ranges are compared with their controls: the
production fit recomputed on the same shorter window.

| Question variant | Change of M_fit: median / largest | Optimum displaced by more than one step |
|---|---|---|
| Lu starting at 180 M | 32 % / +125 % (GS 0.4–BH) | 22 of 26 |
| Lu starting at 200 M | 25 % / +655 % (QH 10^12–BH) | 22 |
| Lu ending at 360 M | 1.3 % / −100 % (QH 10^12–BH) | 2 |
| 5 M Tukey gate | 17 % / +128 % (GS 0.4–BS 0.18) | 22 |
| delay bound held at the BH prompt peak, 150.99 M | 20 % / +252 % (GS 0.4–BS 0.25) | 22 |
| the other member as the reference | 48 % / +81 % (GS 0.47–WH 2.005) | 26 |
| \|τ\| ≤ 20 M, against its control on [190, 383.9] M | 14 % / −70 % (BS 0.25–BH) | 21 |
| \|τ\| ≤ 50 M, against its control on [190, 353.9] M | 36 % / −98 % (GS 0.4–QH 10^12) | 21 |

* **The delay range weighs most.**
  * With |τ| ≤ 20 M, 14 minima fall more than 10 % below their control, and 12 winners sit at the new ±20 M bound.
  * With |τ| ≤ 50 M, 15 fall more than 10 %. GS 0.4 against the three QH points falls by 97.6–98.4 % at
    τ* = +42 M, to 2.8–6.4×10^-4. GS 0.4–BH falls by 97.0 %, to 1.03×10^-4 at μ* = 0.829, τ* = +27.6 M.
  * The shorter windows alone (each control against production) change M_fit by +2.3 % to −17 % for every pair
    without a QH point. For QH pairs they change it by up to −100 %, because they cut the corrections: QH 10^12–BH
    falls by 92 % at 383.9 M and by 100 % at 353.9 M.
* **The clock.** Holding the delay bound at the BH prompt peak instead of the source time is a changed timing
  assumption. (A pivot with its bounds remapped is only a change of coordinates, as the tests confirm; METHOD.md
  section 8.) It moves 22 winners. For GS 0.4–BH it reaches the basin that |τ| ≤ 50 M finds: 1.03×10^-4 at
  μ* = 0.829.
* **The reference.** With the other member as the reference, the window lies on that member's clock. M is not
  symmetric in (a, b), and every winner moves by more than one grid step.
* **How far the winners move.** One grid step is a strict test. Under at least one variant, the minimum of 24 fits
  lies more than 2 % away in μ or 1 M away in τ, and this holds with the two delay-range variants left out. QH 10^8–BH
  and QH 10^10–BH move only under the swapped reference, by 0.20 and 0.15 M in τ and less than 0.1 % in μ: their
  minima stay where they are.
* **The window.** A start at 180 or 200 M changes M_fit by a median of 25–32 % and moves 22 winners. The late window
  begins on a decaying signal, so its start decides how much of the early, larger part is compared. An end at 360 M
  changes M_fit by a median of 1.3 %. The exception is QH 10^12–BH, which falls to 3.2×10^-9 because its correction
  then lies outside the window.
* **The smallest minima under any question.** Among pairs without a QH point, the smallest variant minimum is
  GS 0.4–BH's 1.03×10^-4. The next are the three BS–BH pairs at 0.020 (|τ| ≤ 50 M, μ at the 0.8 edge). Every other
  such pair stays at or above 0.023 (GS 0.44–BH).
* The variants change what is compared. They are not numerical errors and are never added to u.

**Numerical checks.** Each check reruns the whole search and tracks every label; label 0 stays MATCHED in all of
them. "0" means equal at the stored 10 significant digits. The three optimizer checks measure the optimizer's floor
(METHOD.md section 5).

| Check | Largest relative change: M_fit | M_1 | μ* | Largest change of τ* |
|---|---|---|---|---|
| quintic spline | 7.9×10^-10 | 1.5×10^-9 | 1.2×10^-10 | 3.7×10^-7 M |
| cubic spline through every second sample | 1.2×10^-8 | 1.1×10^-8 | 8.2×10^-10 | 1.9×10^-7 M |
| Nelder–Mead refinement | 0 | 0 | 0 | 1.0×10^-12 M |
| refinements started a quarter step above | 0 | 0 | 0 | 1.0×10^-12 M |
| refinements started a quarter step below | 0 | 0 | 0 | 1.1×10^-12 M |
| search grid twice as dense | 0 | 0 | 0 | 0 |
| staggered search grid | 0 | 0 | 0 | 0 |

* The numerical term u_num is at most 8.5×10^-10 of M_fit.
* Every refinement is polished to its stationary point. The optimizer checks agree within 1.1×10^-12 M; changing
  the spline moves the location by at most 3.7×10^-7 M, in GS 0.47–WH 2.0005, whose delay is the flat direction of a
  minimum near its bound.

**Comparison-grid and optimizer validation.** Each fit is independently rerun on the same observation cells at
spacings h, h/2 and h/4, with h = 0.07 M and both members interpolated from their native records. The resulting grid
term is recorded separately and included in the decision uncertainty; interpolation is not counted twice.

* All 26 M_fit ladders are CONVERGED, with successive-difference ratios 3.84–4.00, consistent with second-order
  midpoint quadrature. Every M_1 and dM_1 ladder also converges.
* The complete uncertainties of M_fit are at most 2.2×10^-5. The comparison grid contributes more than half of the
  uncertainty in 18 of the 26 fits. Every minimum remains RESOLVED and STABLE on every grid level.
* A coordinate held at its bound has no grid uncertainty assigned: it is AT_BOUND, not an identified parameter.
  One remote local-minimum gap remains without a refinement estimate; the winning fits do not depend on it.
* Newton polishing of the analytic gradient resolves the very flat QH–BH valleys. Displaced starts finish within
  7×10^-12 M in delay on the assessed cases. Optimizer precision, waveform refinement, comparison-grid refinement
  and changes to the physical comparison question remain separate records.

All level values, states and numerical checks are retained in the machine-readable results. The tables above report
only the final uncertainty budget, not superseded development estimates.

**Synthetic validation.** For a(t) = f(t), b(t) = f(1.08 t − 2.3), with f two damped tones, the objective at the
known solution μ = 1.08, τ = −2.3 M is 6×10^-18. The final fit changes the source timing rather than shifting a cut
segment. Sensitivity to the finite observation window is reported separately below and in the question variants.

**The QH 10^12 packet near 395 M.** Lu ends before the records do. For each entry the results record the share of
its residual's energy, between 190 M and the end of the usable record (504.89 M), that lies inside Lu:
* 1.0000 (to four digits) for GS 0.4, 0.44, 0.47 and the three BS points;
* 0.88 for GS 0.49 and 0.91–0.94 for the WH points;
* 0.99986 for QH 10^8 and 0.988 for QH 10^10;
* 0.4748 for QH 10^12. Its correction peaks at 395.85 M, 3 M before the window's end, and more than half of its
  energy lies beyond it.

For QH 10^12–BH, M_fit and M_1 therefore measure only the part of the correction that arrives before 398.9 M; the end
at 360 M, which drops the packet, gives 3.2×10^-9. This is a truncation of the window, not a degeneracy with the
mass. The equal-mass M_τφ(L) of sections 2–6, on L = [190, 500] M, holds the whole packet: 3.44×10^-3, 2.1 times
M_1.

**What it means.**
* **Equal mass and an unknown mass are different questions.** Equal-mass separation (sections 2–6) does not carry
  over to separation with the mass free. A fitted mass ratio removes up to 95 % of a late-window mismatch on Lu.
* **The answer depends on the timing assumption.** In 17 of the 26 fits the ±5 M delay bound is active, so the
  minimum is set by how well the source time is assumed to be known. Widening the bound lowers minima by up to 98 %;
  moving the clock to the prompt peak changes them by a median of 20 %. A minimum here is a mismatch under stated
  assumptions, never a property of the pair alone.
* **μ* is a fit parameter, not a mass measurement.** Where it is not held at a bound, its numerical uncertainty is
  at most 6.0×10^-6. Yet the minima of 24 fits move by more than 2 % in μ or 1 M in τ under some question variant,
  and μ* moves by up to the width of the domain (BS–BH: 0.80–1.25). In 17 fits a coordinate is held at its bound:
  there the fit determines no mass ratio or delay, only the minimum of the stated domain.
* **Numerical precision is not the limiting factor.** With the comparison grid, u(M_fit) is at most 2.2×10^-5, and
  every decision of c12cf9b stands. The question variants change the minima by a median of 1.3–48 %.
* **A departure from the BH does not identify the ECO.**
  * Among the 14 ECO–BH fits, the four lowest are GS 0.4 (3.4×10^-3) and the three QH points (1.6–3.4×10^-3).
    The next is GS 0.44, at 0.034.
  * GS 0.4 and the QH points stay 0.026 apart with the mass free and |τ| ≤ 5 M: two families depart from the BH by
    the same amount and still differ from each other.
  * With |τ| ≤ 50 M, GS 0.4–BH falls to 1.0×10^-4, below QH 10^8–BH on the same window (3.3×10^-3). That window,
    [190, 353.9] M, holds QH 10^8's correction, which begins at 321 M (stage 3's onset, section 2). Those of
    QH 10^10 and 10^12 begin at 358 and 395 M, so the window holds little or none of them, and their values there
    are not comparable.
  * The size of a departure from the BH therefore does not name the family that produced it.

## 8. Source dependence at the B0 points (fig6)

Stage 3 recorded source controls only at GS 0.44, WH 2.005, BS 0.22 and QH 10^10:
* S3 and S5: source widths 3 M and 5 M, against 4 M in E0.
* O120: observer at r* = 120 M, shifted by the 25 M retarded-time offset.

Each control has its own BH reference and its own N_ref. The comparison set is these four points and the BH.

| Point | D_SC(F): E0 / S3 / S5 / O120 | M_τφ(F): E0 / S3 / S5 / O120 | M_τφ(L): E0 / S3 / S5 / O120 |
|---|---|---|---|
| GS 0.44 | 0.176 / 0.354 / 0.0791 / 0.176 | 0.0145 / 0.0537 / 0.00305 / 0.0144 | 0.120 / 0.121 / 0.111 / 0.121 |
| WH 2.005 | 0.112 / 0.184 / 0.0648 / 0.112 | 0.00615 / 0.0163 / 0.00208 / 0.00611 | 0.300 / 0.256 / 0.370 / 0.299 |
| BS 0.22 | 0.320 / 0.513 / 0.193 / 0.319 | 0.0236 / 0.0598 / 0.0090 / 0.0234 | 0.564 / 0.557 / 0.528 / 0.557 |
| QH 10^10 | 1.11 / 1.64 / 0.674 / 1.10 (×10^-3) | 6.12 / 13.4 / 2.27 / 6.09 (×10^-7) | 3.44 / 4.21 / 3.00 / 3.42 (×10^-3) |

N_ref is 2.357, 1.991, 2.620 and 2.363 for E0, S3, S5 and O120.

* **Source width.** The narrower source (S3) multiplies the amplitude-sensitive distances by 1.5–2.0 and the
  whole-record mismatches by 2.2–3.7. The wider source (S5) multiplies them by 0.45–0.61 and 0.21–0.38. A narrower
  pulse has more high-frequency content, where the responses differ more.
  * The late-window shape mismatches change much less: within about ±25 %.
  * **The size of an ECO–BH difference is not a property of the ECO alone. It depends on the source spectrum.**
* **Conclusions.** No nearest competitor changes under the whole-record statistics.
  * Under M_τφ(L), WH 2.005's nearest moves from GS 0.44 to QH 10^10 in both S3 and S5. In S3, BH and QH are within
    2.3 % of each other as competitors.
  * Under M_PA(L) in S3, BS 0.22's nearest moves from GS 0.44 to the BH. The values are 0.6163 vs 0.6179 for QH 10^10,
    decided.
* **Observer radius.** O120 changes values by at most 3 % (BS 0.22's M_PA(L)) and no conclusion. The finite-radius
  treatment (METHOD section 6) is not a limiting factor at these radii.

## 9. Method sensitivity (fig7)

This is fig7's left panel; its right panel is the unknown-mass fit of section 7, with its own question variants.

Each conclusion was recomputed under 19 descriptive variants on the fine records:
* gate;
* window edges;
* shift range;
* frame padding;
* optimizer;
* prompt anchor P instead of PR;
* noise ramps;
* conversion order IT;
* low-frequency cut;
* 20 Hz detector cut;
* linear PSD interpolation.

A conclusion *survives* when no variant changes it.

| View | Variants that change a nearest competitor or the closest cross-family pair |
|---|---|
| D_SC(F), M_SC(F), M_τφ(F) | none (largest value change 10 %, under the 5 M Tukey gate) |
| n60 M_τφ(F), n100 M_τφ(F), n60 D^n(F) | none |
| n30 M_τφ(F) | end450: GS 0.47 |
| n200 M_τφ(F) | IT: GS 0.44, GS 0.47; fdet20: GS 0.4 |
| M_PA(L) | end450: WH 2.0005 |
| M_τφ(L) | Tukey gate: WH 2.05, and the closest pair; end450: WH 2.05, and the closest pair; shift range 20 M or 50 M: WH 2.02 |
| D_SC(L) | Tukey gate: WH 2.02, and the closest pair; end450: the closest pair |
| n60 M_PA(L) | noise ramp 0 M: WH 2.05; noise ramp 10 M: WH 2.02; IT: WH 2.02 |

* **Whole-record conclusions** are the robust ones.
  * The white ones survive every variant.
  * The noise-weighted ones survive at 60 and 100 M_⊙.
  * At 30 M_⊙ the 450 M window end changes one nearest competitor.
  * At 200 M_⊙ the conversion order (IT) and the 20 Hz cut change three.
* **Late-window conclusions** are METHOD_DEPENDENT for single WH entries: 2.0005, 2.02 and 2.05.
  * Under M_τφ(L) the closest cross-family pair is GS 0.4–QH 10^8 (0.0998). The Tukey gate replaces it with
    GS 0.44–QH 10^10, which is 0.123 in production. The 450 M end replaces it with GS 0.4–QH 10^12, which was undecided
    against it in production.
  * Under D_SC(L) both replacements were within 3 % of the production pair.
  * The late window begins on a still-decaying signal. The late residual peaks at 190.0–190.5 M for BS and for GS 0.4,
    0.47 and 0.49, so how the window's first 5 M is gated matters.
* **Shift-range demonstration (white, ±5 M → ±50 M).** 20 of the 105 pairs have their late-window optimum at the ±5 M
  boundary. For none of them does ±50 M halve the mismatch.

**Values change more than conclusions.** The table gives the relative change of the stored values over all pairs, as
median / maximum, for the variants that change each statistic most. Every variant's median and maximum are stored in
`analysis.survival` of the results file.

| Statistic | Variant: median / max relative change |
|---|---|
| D_SC(F) | end450 0.2 % / 4 % |
| M_SC(F) | end450 0.3 % / 7 % |
| M_τφ(F) | Tukey gate 0.2 % / 10 %; end450 0.5 % / 7 % |
| M_τφ(L) | Tukey gate 7 % / 115 %; end450 0.3 % / 12 %; shift range 20 M or 50 M: 0 / 29–37 % |
| M_PA(L) | Tukey gate 8 % / 93 %; anchor P 5 % / 115 % |
| D_SC(L) | Tukey gate 4 % / 72 % |
| n60 M_τφ(F) | IT 30 % / 231 %; x_min 8: 20 % / 21 %; x_min 4: 9 % / 12 %; no x_min cut: 11 % / 17 % |
| n200 M_τφ(F) | IT 39 % / 787 %; 20 Hz cut 13 % / 39 %; x_min 8: 3 % / 13 % |
| n60 D^n(F) | IT 17 % / 17 %; x_min 8: 10 % / 10 % |
| n60 M_PA(L) | noise ramp 0 M: 13 % / 104 %; noise ramp 10 M: 15 % / 72 %; IT 12 % / 75 %; anchor P 2 % / 95 % |

* **Low-frequency treatment.** The noise-weighted values depend on it at the 10–40 % level: the conversion order and
  the finite-radius cut x_min. TI and IT differ by boundary and low-frequency terms (METHOD section 6). TI is the
  declared production choice.
* **Where the largest changes fall.** They fall on the BS–BS pairs, whose production values are small: at 200 M_⊙, IT
  raises BS 0.18–0.22 from 2.8×10^-4 to 2.5×10^-3.
* **Read the noise-weighted numbers as descriptive at that precision.** Their orderings are the robust part.

## 10. QH in detail (fig5)

**Prompt dominance.**

| Weighting | M(F) | M(L) | BH norm² share of L |
|---|---|---|---|
| white | 6.12×10^-7 | 3.44×10^-3 | 1.77×10^-4 |
| n30 | 1.16×10^-7 | 3.80×10^-3 | 3.0×10^-5 |
| n60 | 2.05×10^-7 | 4.92×10^-3 | 4.1×10^-5 |
| n100 | 3.56×10^-7 | 5.85×10^-3 | 6.0×10^-5 |
| n200 | 9.95×10^-7 | 7.30×10^-3 | 1.35×10^-4 |

* P and R are UNRESOLVED from the BH for every QH point and every weighting; L is RESOLVED.
* The residual's share of ‖T − B‖² before 190 M is below 2×10^-13.
* **The QH–BH similarity is prompt-dominated.** A normalized whole-record statistic measures the late correction only
  in proportion to how little late signal the BH has.
* The amplitude-sensitive distance D_SC = 1.11×10^-3 N_ref is not diluted. It is the size of the correction itself.
* The correction's own norm² is 1.2×10^-6 of the BH's F-window norm² (white; `residual_over_bh_norm_sq_F` in
  `analysis.qh_prompt`). The 1.8×10^-4 of the table is a different quantity: the BH's own late share.

**The three QH points against each other.**
* Whole records: D_SC(F) = 1.49×10^-3 between neighbours, M_τφ(F) = 1.1×10^-6.
* Late window: M_τφ(L) = 6.19×10^-3 between neighbours and 6.99×10^-3 for 10^8–10^12, all at τ* ≈ 0.

**Hierarchy delay.** The stage-3 prediction for the delay per factor 100 in E_Pl M is 8 ln 100 M = 36.84136 M. The
cross-correlation of the residual packets gives 36.84135, 36.84135 and 36.84135 M.

**What free shifts remove.** The residual packets alone are compared in the late window:

| Pair | ±5 M | ±20 M | ±50 M |
|---|---|---|---|
| 10^8–10^10 | 0.606, at the edge | 0.245, at the edge | 4.7×10^-5, at τ* = −36.841 M |
| 10^10–10^12 | 0.606, at the edge | 0.245, at the edge | 2.4×10^-7, at τ* = −36.841 M |
| 10^8–10^12 | 0.964, at the edge | 0.897, at the edge | 0.417, at the edge: their 73.7 M delay exceeds the range |

**Compared alone with a free shift wider than the delay, the QH corrections lose exactly the hierarchy delay that
separates them.** The production range ±5 M keeps them apart. METHOD.md anticipated this for a late-only comparison
of two QH points; the data show that it holds for the corrections, not for the whole records in L.
* Comparing the whole records in L does not have this problem. There the BH signal that both records carry, 12 times
  the correction in norm, pins τ* ≈ 0: τ* stays below 2×10^-4 M at ±5, 20 and 50 M, and M_τφ(L) stays at
  6.19×10^-3 (6.99×10^-3 for 10^8–10^12).
* The remaining 4.7×10^-5 for 10^8–10^10 comes from the 10^8 record's second packet. That packet sits at
  t ≈ 485 M, inside L, and has no counterpart in the 10^10 record within 520 M.

## 11. Which signatures separate the closest pairs, and which can be extracted

Each stage-3 observable is labelled with what measuring it would require. Most are measured on the residual, so they
all need the matched BH waveform.

| Observable | What extracting it needs | Closest pairs it separates |
|---|---|---|
| dominant late Re Mω, Im Mω | BH waveform; the mass | all 16 GS–WH pairs |
| quality factor Q | BH waveform; **not the mass** | all 16 GS–WH pairs |
| residual onset | source time; BH waveform; mass | all 32 compared pairs |
| prompt and late residual peaks / A_ref | BH waveform; **not the overall amplitude**; windows fixed in t/M, so the mass places them | every compared pair at equal mass; GS 0.49's prompt peak is UNQUANTIFIED in stage 3 |
| late residual peak time | source time; BH waveform; mass | none: UNQUANTIFIED in stage 3 |
| first packet time, packet spacing | source time (first packet only); BH waveform; mass | none: these carry refinement levels only, so NOT_DECISIVE by construction |
| stage-3 class | the model itself | not a measurement |
| interface position x | the model itself | not a measurement |

* **Mass-invariant and amplitude-free.** The observable that separates the GS–WH pairs without the mass or the source
  clock is the quality factor of the dominant late component.
* **The amplitude ratios are equal-mass diagnostics.** They do not need the overall amplitude, which cancels in the
  ratio. They are not mass-free: PR = [100, 190) M and L = [190, 500] M are fixed in t/M from the source time, and
  reading a record at another mass moves them across the residual. The withdrawn text called them mass-free. Section
  14, step 4, gives them after the mass rescaling for the C* pairs.
* **The interface position is model-internal.** Its values are −0.27 to −5.7 M for GS, −5.3 to −14.6 M for WH and
  −40 M for QH. It is the most different quantity between the models, yet no waveform comparison measures it.
* **Coincidences that only an unquantified observable could address:**
  * WH 2.02 and QH 10^8 have packet spacings of 161.8 and 160.5 M, 1.3 M apart (NOT_DECISIVE). Their onsets differ
    by 166 M and their late residual peaks by a factor of 73.
  * GS 0.4 and the BS points have late residual peak times 0.4 M apart (UNQUANTIFIED).
* **Missing, not zero.** Comparisons involving BS or QH lack the dominant-mode observables, because stage 3 identifies
  no dominant late component for those classes (INCONCLUSIVE). GS lacks a packet spacing. These are reported as
  MISSING and enter no conclusion.

## 12. Residual against residual (diagnostic)

The normalized residual comparison is defined only where both residuals are resolved. In the 91 pairs that is 36 in
P, 55 in R, and all 91 in L and F.
* **Amplitude-sensitive distances are redundant.** Every pair shares one BH reference, or BHGS references equal to it
  within 5×10^-10. For them the residual difference is the total difference, so D_SC of residuals repeats the totals.
* **The closest residual pairs are BS–BS.** Under M_τφ(L) the values are 2.2×10^-7 to 5.0×10^-6. Next is GS 0.4
  against each BS point, at 0.017.
* **This is inherited from the BH subtraction, not a shared ECO feature.**
  * Each BS late residual is mostly the BH's own late signal with opposite sign. BS's own late signal is 9 % of the
    BH's.
  * GS 0.4's late residual is dominated by the same BH signal: its record carries a phase-rotated, BH-sized late
    signal.
* Residual similarity is therefore not used for any conclusion above.

## 13. Negative, undecided and missing results

* **No classifier, no region.** No region of parameter space and no rule assigning a record to a family is inferred.
  The study is ten family combinations sampled at 14 points.
* **Undecided orderings.**
  * GS 0.4's nearest competitor under the white whole-record statistics: BH or QH 10^8.
  * Every family minimum against QH, as the *u* marks in section 3.
  * In the late-window views, several pairs within 10^-4 relative of each other.
* **Unresolved.** 423 records are within 3 times their uncertainty of zero. All lie in windows where the records equal
  the BH within numerical error:
  * QH in P and R, against the BH, each other and WH;
  * WH 2.0005 and 2.005 in P;
  * five noise-weighted GS 0.49 prompt-window values of order 10^-13.

  UNRESOLVED is not a demonstration of equality.
* **Unquantified.** 112 records carry no uncertainty and no decision. The stage-3 ladder rule leaves them
  UNQUANTIFIED when the refinement levels do not support an estimate. Six of them fall in the views used above:
  * WH 2.05–BH, D_SC(L);
  * GS 0.44–GS 0.47, D_SC(L);
  * GS 0.44–GS 0.49, M_τφ(L) at Δ = 5 M and Δ = 50 M;
  * GS 0.47–BS 0.18, n60 D^n(F);
  * GS 0.47–BS 0.25, n30 M_τφ(F).

  No record is REFINEMENT_ONLY: every control set exists. **Level-dependent:** two n30 prompt-window values of order
  10^-13.
* **Unknown mass (section 7).**
  * The location of GS 0.47–WH 2.0005 is not identified: the region within 3u of its minimum reaches the τ = −5 M
    bound.
  * 17 fits hold τ* at its ±5 M bound, and the three BS–BH fits also hold μ* at 0.8. Their minima are those of the
    stated domain. Beyond it they are known only through the |τ| ≤ 20 M and 50 M variants, which widen the delay
    range but not the mass range.
  * One descriptive mass-fit record is UNQUANTIFIED: the gap to label 11 of GS 0.4–QH 10^10. It enters no decision.
    The 23 coordinates held at a bound (17 τ*, 3 μ*, 3 τ at μ = 1) are AT_BOUND: constraints of the question, with no
    uncertainty.
  * Lu truncates QH 10^12's correction, which peaks at 395.85 M: 47.48 % of its late residual energy lies inside the
    window.
  * Every uncertainty, the comparison-grid term included, is an estimate of numerical error. 3u is not a rigorous
    upper limit.
  * Under at least one question variant the minimum of 24 fits moves by more than 2 % in μ or 1 M in τ, and the
    minima change by up to 98 % (the delay range) or 655 % (the window start). These are choices of what is compared,
    not numerical errors.
* **Not tested here.**
  * Other multipoles, polar perturbations and rotation.
  * Other sources, and other observers beyond the B0 controls.
  * Points between the sampled parameters; the fixed physical Planck energy for QH across masses (METHOD section 6).
  * Any detector-level question.

## 14. Targeted follow-up: matching the dominant GS and WH poles (fig8)

The data answer the question at the sampled points.
* The QH points are the BH plus a late correction.
* The BS points are their own closest kin and differ from everything in the prompt.
* The GS and WH points resemble the BH and each other only through the shared prompt. At equal mass, their late
  windows separate them under every one-observable comparison that stage 3 quantifies.

The data do not answer whether a GS–WH pair at unsampled parameters could share the dominant late component. This is
the only near-degeneracy the observables leave open. The mass makes the frequency free, and the GS quality factor runs
through WH 2.005's value of 7.90 between GS 0.44 (3.46) and GS 0.47 (8.11).

**The four-part follow-up performed here:**
1. Continue the GS axial-0 pole along the library's existing compactness path (0.47 → 0.44, step 0.005). The library
   already uses this path to label GS 0.44.
2. Find the compactness C* where Q_GS(C*) = 7.90. This is a pole calculation with no time evolution.
3. Compute one E0 record at C*, with its BHGS reference, three refinement levels and the library's controls.
4. Rerun this stage on the pair (GS C*, WH 2.005), with the mass fitted.

At C* the dominant pole's frequency and Q both match after mass rescaling. The pair tests whether other measured
features and the waveform comparisons still separate this GS–WH pair. The results below distinguish equal-mass
separation from the mass-rescaled comparison; neither is a detector-level identification.

The four steps have been carried out (below). The E0 record is kept in this stage's results, in the library's format.
No published library result changed. The library's two code changes, found on the way, are described under step 3:
a fix to `gs_modes` and a check in its variation rule. Step 4 answers the question at C* in part. The pair separates
at equal mass. With the mass fitted, a mismatch remains whose size depends on the window and the delay range.
Aligning the dominant frequencies lowers it by 15.5 % of its μ = 1 value, and the lowest mismatch lies at another
mass ratio.

### C*: steps 1 and 2 done

The numbers in this subsection are read from `results/cstar.json`, which `python -m eco_distinguish cstar` writes. It
is a pole calculation with the frozen library's own GS solver and seed (`eco_library.modes`, imported read-only); no
library file changes.

* **Target.** Q_T = 7.901809 ± 2.7×10^-5 (COMPLETE): the stage-3 quality factor of WH 2.005's dominant late component,
  the WH-even-2 pole, Mω = 0.4253690 − 0.0269159i.
* **Result.** C* = 0.46942545, with the interval 0.46942537–0.46942552 from the target's uncertainty. The library's own
  WH-even-2 pole at r0 = 2.005 gives the same value to 4×10^-10. The shell lies at a = 2.1303 M.
* **The GS pole at C*** is Mω = 0.4062148 − 0.0257039i, with a residual of 10^-14 and a spread of 3.5×10^-13 under the
  library's numerical-setting variants. Q does not depend on the mass, so the mass ratio that matches the frequency,
  M_WH/M_GS = 1.0472, also matches the damping to the precision of the Q match: Q − Q_T = 1.5×10^-6, within the
  target's uncertainty of 2.7×10^-5 (below). In the convention of section 7 (μ = M_WH/M_GS, WH read on GS's clock as
  WH(t/μ)) this is μ = 1.047, inside the fitted range [0.8, 1.25].
* **Q is steep here.** dQ/dC = 350, so C* lies only 5.7×10^-4 below GS 0.47. A change of 10^-4 in compactness moves
  Q by 0.035 (0.4 %).
* **Branch identity.**
  * The track is ten times finer than the library's path. It starts at the catalogue's GS 0.47 root and meets the
    library's own first step at 0.465 to 2.5×10^-15. That path labels GS 0.44.
  * Around the tracked root at 0.47, at C* and at 0.465, the argument principle counts exactly one zero of the
    Wronskian within 0.02 in Mω. This is more than ten times the largest step of the track, 1.2×10^-3.
  * Along the track Q falls monotonically from 8.108 to 6.606, so C* is the only crossing between 0.47 and 0.465. At
    the library's steps from 0.465 to 0.44, Q falls from 6.61 to 3.46.
* **For the E0 record.** The compactness 0.46942545 has Q − Q_T = 1.5×10^-6, well within the target's uncertainty.

**What C* does not settle.** At C* the dominant poles agree after mass rescaling, by construction, within the
target's uncertainty: the frequency at the aligning ratio, and Q to 1.5×10^-6. That alone decides nothing about the
waveforms. Whether the pair still separates needed step 3, an E0 record at C*, and then
step 4. At the sampled points the other late components differ:
* WH 2.005 carries WH-odd-3 (Q = 3.9) at 0.063 A_ref and the long-lived WH-odd-1 (Q = 115) at 0.020 A_ref.
* At GS 0.47 and GS 0.44, stage 3 finds no stable late component above 0.003 A_ref besides the GS pole and a BH-like
  one.

Step 4 tests whether this difference persists at C*.

### C*: step 3, the E0 record

`python -m eco_distinguish cstar-record` makes the record with the response library's own code, imported read-only
and driven from stage 5 (`eco_distinguish/cstar_record.py`). No library file changes. The record is
`results/cstar-record/`: a one-entry catalogue in the library's format (1.1), its export and index, and `build.json`.

* **Plan.** The plan is the library's block B1 with the GS point moved to C* = 0.46942545 (block "CSTAR", 53 jobs).
  Of these, only the 11 GS and BHGS jobs run: three resolutions of each, plus the five systematic controls. They
  took 744 CPU-seconds.
* **Library steps.** The record goes through:
  * the block report and the readback verification;
  * the transfer validation against a fresh BH monitor run;
  * the GS pole, by the library's own call `modes.gs_modes(target)` (fixed on the way, below);
  * the 1.0 and 1.1 catalogue entry;
  * the reflection coefficients;
  * the transfer-gate review and record-length rows;
  * the export;
  * the library's export and status audits.
* **Deviations.** `build.json` lists seven deviations from the library's pipeline. All follow from making one point
  of one new block, because the library's commands and assembly are written for its four blocks and all their points:
  * planning an undeclared block;
  * running and verifying 11 of the 53 jobs;
  * summarizing and assembling only those jobs, with the library's per-entry code repeated for one point;
  * registering the block in memory for the export.
* **Outcome.** The record is ACCEPTED_V1, with no reasons.
  * All four windows are QUANTIFIED_TD_DOMINANT, and the observable is resolved. The error budget is 6–10×10^-5 of
    the norm, against the library's limit of 0.1.
  * The observed orders are 2.02–2.03 for GS and 4.00 for BHGS, consistent with the declared orders. Every
    systematic control is covered.
  * The frequency-domain transfer agrees with the time-domain record in every window (VALIDATED_AGAINST_TD), at
    0.82 of the combined budget.
  * The GS pole is Mω = 0.4062148 − 0.0257039i (VERIFIED_BY_VARIATION, spread 3.5×10^-13). It agrees with
    `results/cstar.json`'s root to 10^-8; that root is at the unrounded C*. Both reflection arrays are
    VERIFIED_BY_VARIATION. The record holds 9.6 decay times of the
    slowest verified pole.
  * Stage 3's adapter loads the export with the library's own audit, and its control waveforms from the record's
    raw block root.
* **Validation on a published entry.** `cstar-record --rebuild` runs the same steps on GS 0.47 and compares the
  result in two ways (`results/cstar-record/rebuild-gs-0.47.json`).
  * **Its archives.** It first re-runs, with the library's runner, block B1's 44 jobs that stage 3 re-ran, on the
    same plan. Stage 3's own archives were made before the library's `gs_modes` fix (below), and the library's block
    report and verification refuse archives made by other library sources. Every array of the fresh archives, 678 in
    44 jobs, equals stage 3's bit for bit, so the comparisons below are those the validation gave before the fix.
  * The library's own catalogue_base.assemble and catalogue.assemble_pair run unchanged on all 44 archives of that
    run. Their GS entry equals the driver's bit for bit: the 1.0 entry, the 1.1 entry and the 1.1 top-level fields.
  * Against the published entry, every state, label and key is equal. The published entry was made on Linux with
    python 3.10, the rebuild here on Windows with python 3.11, so numbers differ in three declared ways:
    * The time-domain records agree to 1.9×10^-14.
    * Numbers derived from them differ by at most 8.4×10^-7 relative. The largest difference is in the BHGS
      late-window error estimate, which is itself 4.6×10^-8 of the window norm.
    * Fresh numerics whose values sit at the roundoff level differ more. For example, the root-finder spread of
      3.4618×10^-13 differs by 10^-5 relative.
  * Two group-delay states of the barrier reflection flip, at Mω = 1.355 and 1.435, where σ_τ lies within 0.4 % of
    its limit. Both lie outside the packet band 0.15–0.9, in which the library makes its group-delay claims, and the
    packet-band counts are equal.

**Solver validation.** The library continuation now takes at least one step whenever the requested compactness
is different from the fiducial value, including points closer than half the nominal continuation step. Its variation
rule also requires the supplied root to solve the unvaried equation at that point within the solver tolerance and
searched region; otherwise it is NOT_CONVERGED rather than assigned an inflated uncertainty.

These safeguards affect evaluation at new points, not the published library records: the original GS paths and the
returned mode rows at the library points are unchanged. The C* record uses the library's own default call. The
stage-3 and atlas provenance that records the solver hash was refreshed without changing scientific values, classes
or claim statuses. The GS 0.47 rebuild described above verifies the driver against the published entry.

### C*: step 4, the pair at C*

`python -m eco_distinguish cstar-pair` writes `results/cstar_pair.json`. It runs the main study's computation
(`eco_distinguish/cstar_pair.py`) on three entries: GS C*, GS 0.47 and WH 2.005.
* **What is computed.**
  * every ECO–BH and ECO–ECO pair, with its uncertainty;
  * the residual pairs;
  * the 19 method variants;
  * the unknown-mass fit of section 7, with its uncertainty, its numerical checks, its three comparison-grid levels
    and its question variants;
  * the one-observable comparisons of section 11.
* **The marks.** For the three ECO–ECO pairs the fit's statistic is also evaluated, with its full uncertainty, at
  μ = 1 and at the frequency-aligning ratio μ_f = Re ω_b / Re ω_a. μ_f is evaluated at its nominal value and at both
  ends of its stage-3 band μ_f(1 ± δ). Each mark uses the same window, samples, delay range and phase as the fit, and
  only μ differs, and each is evaluated on every comparison-grid level. MARK checks that the free fit lies below
  every mark in every row. For GS C* and WH 2.005, μ_f also aligns the damping within its uncertainty.
* **The mass profile.** For the same three pairs the computation records the lowest M over τ at every μ node of the
  production grid, every local minimum, and the τ branches at μ = 1 and at the marks. For GS C*–WH 2.005 it also
  records the whole (μ, τ) map (fig8).
* **The amplitude ratios** are given under labelled alignments: at equal mass (stage 3's definitions), under the
  dilation alone (τ = 0) at μ_f and at μ*, and at the fitted alignment (μ*, τ*). b's residual and its reference
  window are mapped with the same (μ, τ), and only inside b's support. They have no control term and are
  descriptive.
* **Decisions.** The decisions are the main study's: a statistic is RESOLVED when it exceeds 3 times its decision
  uncertainty, and an observable SEPARATES under stage 3's rule. No threshold is added.
* **The comparison grid of the six fits** (section 7). 148 records are CONVERGED and 4 coordinates held at a bound
  are AT_BOUND. One descriptive record, τ at the upper end of C*–GS 0.47's μ_f band, is NON_ASYMPTOTIC. No decision
  changed against c12cf9b, and u(M_fit) grew by factors of 1.00–4.9 (median 1.4). The bridge exceeds the
  interpolation part in 49 records, one of them M_fit (C*–GS 0.47, 1.3×10^-13), each at most 0.066 % of its grid
  term, and the excess is added to it.
* **The record's signature.** Stage 3's `analyse_entry` analyses the record unchanged, with its control waveforms
  (`results/cstar-record/signature.json`). The same call reproduces GS 0.47's stored signature record bit for bit.
* **Checks against the main results.**
  * Three pairs here are also in the main results: GS 0.47 and WH 2.005, each against the BH and against each other.
    For these, the statistics, uncertainty details, residual pairs, method variants, mass fits and mass variants
    equal the stored ones at the stored precision (67 records, `consistency`).
  * The profile's refinement of its grid minimum reproduces the stored fit exactly.

**The record measures the predicted pole.**
* Stage 3 finds the record's dominant late component at Mω = 0.4062136 − 0.0257032i. Its real part lies 1.2×10^-6
  from the library pole's, against an uncertainty of 1.5×10^-6, and its imaginary part 7.5×10^-7 from it, against
  9.3×10^-7.
* Its quality factor, 7.9020 ± 3.2×10^-4, is WITHIN WH 2.005's 7.9018 ± 2.7×10^-5. The match was built from pole
  calculations, and it now holds in the waveforms within the uncertainties. After the mass rescaling by
  μ_f = 1.047156 that aligns the two dominant frequencies, the damping rates differ by 2.6×10^-5, relative. The
  relative uncertainty of the record's Q is 4.0×10^-5. This is an agreement within uncertainty, not an exact equality
  of the complex poles.

**At equal mass the pair separates as GS 0.47 does.** All 87 decided statistics of GS C*–WH 2.005 are RESOLVED, by at
least 133 times their uncertainties.

| Statistic | GS C*–WH 2.005 | GS 0.47–WH 2.005 | GS 0.44–WH 2.005 | GS C*–GS 0.47 |
|---|---|---|---|---|
| M_τφ(F) | 0.0228 | 0.0242 | 0.0111 | 8.2×10^-5 |
| D_SC(F) | 0.237 | 0.244 | 0.153 | 0.016 |
| M_τφ(R) | 0.0322 | 0.0332 | 0.0190 | 9.2×10^-5 |
| M_τφ(L) | 0.2306 | 0.2325 | 0.2911 | 4.1×10^-4 |
| D_SC(L) | 0.170 | 0.177 | 0.080 | 0.013 |
| M_SC(L) | 0.702 | 0.750 | 0.491 | 2.5×10^-3 |
| M_τφ(L), 60 M_⊙ | 0.259 | 0.262 | 0.316 | 3.4×10^-4 |

* **The effect of matching Q.** Moving the GS point from 0.47 to C* changes each tabulated statistic of the pair
  with WH 2.005 by 0.8–6.4 %. The late-window M_τφ(L) changes least, from 0.2325 to 0.2306.
* **C* against GS 0.47.** The two GS points, 5.7×10^-4 apart in compactness, are also resolved in all 87 statistics.
  The closest margin is in the prompt window at 200 M_⊙, at 4.2 times its uncertainty.

**With the mass fitted: μ = 1, the frequency-aligning ratio and the fit, side by side** (fig8). Every value uses the
same fixed samples of Lu = [190, 398.9] M, the same delay range |τ| ≤ 5 M and a fitted phase. Only μ differs.

| Pair | M_1 (μ = 1) | M_f at μ_f | Change at μ_f | M_fit | μ*, τ* | M_fit below M_1 |
|---|---|---|---|---|---|---|
| GS C*–WH 2.005 | 0.13208 | 0.11156 at μ_f = 1.047156 | −0.02053 (−15.5 %) | 0.093268 | 1.02845, +5 M (bound) | 29.4 % |
| GS 0.47–WH 2.005 | 0.13355 | 0.11202 at μ_f = 1.050049 | −0.02153 (−16.1 %) | 0.092411 | 1.02934, +5 M (bound) | 30.8 % |
| GS C*–GS 0.47 | 3.436×10^-4 | 7.828×10^-5 at μ_f = 0.997245 | −2.653×10^-4 (−77.2 %) | 7.738×10^-5 | 0.99707, +0.47 M | 77.5 % |

μ_f is the ratio of the dominant late frequencies, Re ω_b / Re ω_a. The percentages are of M_1, computed from the
unrounded values. The GS 0.47–WH 2.005 row repeats section 7's fit.

For GS C*–WH 2.005 in full (uncertainties in parentheses, comparison-grid term included and rounded up to two digits;
every M is RESOLVED; a coordinate held at its bound has none):

| Alignment | μ | τ (M) | φ (rad) | M | Bound |
|---|---|---|---|---|---|
| μ = 1 | 1 | +3.7443 (3.3×10^-4) | −0.36073 (7.0×10^-5) | 0.1320827 (2.1×10^-6) | none |
| μ_f | 1.047155953 | +1.6657 (2.2×10^-4) | +2.89457 (5.9×10^-5) | 0.1115564 (5.2×10^-6) | none |
| fit, label 0 | 1.0284474 (1.4×10^-6) | +5 (bound) | +3.02720 (2.7×10^-5) | 0.0932675 (1.5×10^-6) | τ at +5 M |
| label 1 | 1.06730 | +5 (bound) | | 0.1037305 | τ at +5 M |
| label 2 | 1.00880 | +1.914 | | 0.1304091 | none |
| label 3 | 1.11429 | +5 (bound) | | 0.1794482 | τ at +5 M |

* The other minima are those of the objective over the whole domain (fig8, left). Their gaps above label 0 are
  0.010463, 0.037142 and 0.086181, each RESOLVED (u ≤ 3.7×10^-6).
* At μ = 1 the profile over τ has a second branch at τ = −3.773 M, with M = 0.1962. At μ_f the τ edges give 0.1318
  (+5 M) and 0.1698 (−5 M), both above the interior minimum.

* **The mismatch changes by −0.0205 at the frequency-aligning ratio.** For GS C*–WH 2.005 it goes from 0.1321 at
  μ = 1 to 0.1116 at μ_f, a change of 15.5 % of M_1. Over μ_f's stage-3 band, 1.047152–1.047160, M_f stays within
  0.111551–0.111562 and the change within −0.020521 to −0.020532. Every value is RESOLVED: u ≤ 5.2×10^-6 for M_1
  and M_f, and u ≤ 6.6×10^-6 for the change, comparison-grid term included. These are minima of one statistic at
  two mass ratios. The change is not a decomposition of the mismatch into a frequency part and a remainder.
* **The lowest mismatch lies at another mass ratio.**
  * The free fit is 0.093268 ± 1.5×10^-6 at μ* = 1.028447 ± 1.4×10^-6, 1.8 % below μ_f, with the delay at its +5 M
    bound. The bound is a constraint of the question, so the fit determines no delay. M_f lies 0.0183 above it
    (RESOLVED), and M_fit lies 29.4 % below M_1.
  * The objective's two lowest minima (fig8, left) lie at μ = 1.028 (0.0933, label 0) and μ = 1.067 (0.1037,
    label 1), both at τ = +5 M. μ_f lies between them, where the profile over τ is higher (fig8, right).
  * The fit is STABLE: label 0 is MATCHED in all 21 rows, its realizations, its seven numerical checks and its three
    comparison-grid levels. Its margin to the second minimum, 0.0105, is RESOLVED on every level.
  * GS 0.47–WH 2.005 behaves the same way: −0.0215 at its μ_f = 1.0500, and a fit of 0.0924 at μ* = 1.0293.
* **The question variants** (GS C*–WH 2.005):
  * Window start 180 M: 0.0546 at μ* = 1.0271; start 200 M: 0.1618 at 1.0319. End at 360 M: 0.0803 at 1.0277. The
    5 M Tukey gate: 0.1146 at 1.0256.
  * |τ| ≤ 20 M: 0.0418, at the new bound τ* = +20 M, 53.0 % below its control on [190, 383.9] M (0.0889).
  * |τ| ≤ 50 M: 0.0380 at an interior τ* = +20.4 M and μ* = 1.0243, 51.1 % below its control on [190, 353.9] M
    (0.0778).
  * The delay bound held at the BH prompt peak: 0.1304 at μ = 1.0088, the basin of the third minimum. The other
    member as the reference: 0.1659 at μ = 1.0118.
  * μ* stays within 1.024–1.032 under the window, gate and delay variants, and moves to 1.009–1.012 under the clock
    and the reference. No variant puts it at μ_f.
* **The GS–GS pair.** For GS C* against GS 0.47 the fit removes 77.5 % of M_1. It does so at μ* = 0.997075, which
  lies 1.7×10^-4 from their frequency ratio, μ_f = 0.997245. M_f lies 9.1×10^-7 above M_fit, RESOLVED. For two GS
  points 5.7×10^-4 apart in compactness, the lowest mismatch and the frequency ratio nearly coincide.
* **Two windows.** The equal-mass M_τφ(L) of the table above, 0.2306, is on L = [190, 500] M and shifts the cut
  segment. The comparator here, M_1 = 0.1321, is on Lu with the delay applied before the cut.

**One observable at a time (equal mass, stage 3's rule; section 11).**

| Observable | Extracting it needs | GS C* | WH 2.005 | GS C*–WH | GS 0.47–WH |
|---|---|---|---|---|---|
| dominant late Q | the matched BH; mass-invariant | 7.9020 | 7.9018 | WITHIN | SEPARATES |
| dominant late Re Mω | the mass, the matched BH | 0.40621 | 0.42537 | SEPARATES | SEPARATES |
| dominant late Im Mω | the mass, the matched BH | −0.025703 | −0.026916 | SEPARATES | SEPARATES |
| prompt residual peak / A_ref | the matched BH; windows in t/M, so the mass | 0.2052 | 0.0975 | SEPARATES | SEPARATES |
| late residual peak / A_ref | the matched BH; windows in t/M, so the mass | 0.1804 | 0.0894 | SEPARATES | SEPARATES |
| residual onset, t/M | source time, mass, matched BH | 148.95 | 160.63 | SEPARATES | SEPARATES |
| late residual peak time | source time, mass, matched BH | 190.05 | 194.11 | UNQUANTIFIED | UNQUANTIFIED |
| first residual packet, t/M | source time, mass, matched BH | 178.53 | 187.76 | NOT_DECISIVE | NOT_DECISIVE |
| packet spacing / M | the mass, the matched BH | missing | 74.04 | MISSING | MISSING |
| stage-3 class | (model-internal) | TRAPPED_RESONANCE | TRAPPED_RESONANCE | SAME | SAME |

* **What the match removes.** It removes the quality factor's separation, which is what it was built to do, and
  nothing else.
* **The amplitude ratios at equal mass.** GS C*'s are 2.1 and 2.0 times WH 2.005's, as at GS 0.47 (0.2054 and
  0.1807). Their windows are fixed in t/M from the source time, so these are equal-mass values (section 11).
* **The amplitude ratios after the mass rescaling**, each labelled by its alignment (peaks of |R| over A_ref):

  | Window | GS C* | WH 2.005: equal mass | dilation alone at μ_f | dilation alone at μ* | fitted (μ*, τ*) |
  |---|---|---|---|---|---|
  | prompt (PR) | 0.2052 | 0.0975 (ratio 2.11) | 0.0795 (2.58) | 0.0795 (2.58) | 0.0778 (2.64) |
  | late (L) | 0.1804 | 0.0894 (2.02) | 0.0975 (1.85) | 0.0975 (1.85) | 0.0975 (1.85) |

  * The late value moves because the late window, mapped to WH 2.005's clock, then holds WH's largest residual peak.
    In stage 3's record that peak lies at 186.8 M, inside PR at equal mass. At μ_f the mapped window is
    [181.4, 477.5] M. 0.0975 is WH's equal-mass prompt value, read in the other window.
  * No control term was computed, so these values are descriptive.
* **Packet spacing.** It is missing for GS C*, as for every GS point, so it compares nothing.
* **Late components** (stage 3; listed, not decided).
  * At C*, as at GS 0.47 and 0.44, stage 3 finds no late component above 0.003 A_ref besides the GS pole
    (0.209 A_ref) and a BH-like one (0.030 A_ref).
  * WH 2.005 carries WH-odd-3 (0.063 A_ref, Q = 3.9), the long-lived WH-odd-1 (0.020 A_ref, Q = 115), WH-even-0
    (0.0027 A_ref, Q = 905) and an unlabelled component (0.0094 A_ref).
* **Method variants.** Across the 19 variants, GS C*–WH 2.005's M_τφ(L) stays within 0.211–0.231 (end450 lowest).
  GS 0.47 against WH 2.005 stays within 0.213–0.232.

**What step 4 establishes.** At C* the dominant late poles of GS and WH 2.005 agree within their uncertainties after
the mass rescaling by μ_f = 1.047156 that aligns their frequencies. Under the stated assumptions:
* At equal mass the pair separates in every decided statistic, as GS 0.47 does.
* On Lu with |τ| ≤ 5 M, the mismatch changes by −0.0205 at the frequency-aligning ratio, from 0.1321 to 0.1116, a
  change of 15.5 % of its μ = 1 value.
* The lowest mismatch, 0.0933 ± 1.5×10^-6, lies at μ* = 1.0284, not at μ_f, and with the delay at its bound. The
  three values 0.13208 (μ = 1), 0.11156 (μ_f) and 0.09327 (μ*) are minima of one statistic on the same samples, not a
  decomposition of the mismatch.
* A nonzero late-window mismatch remains under every question variant: 0.038–0.166. That range describes how the
  minimum depends on the question; it is not an uncertainty. The fit's numerical precision is the ± above. The
  mismatch is a numerical mismatch between two E0 responses under the declared scaling assumption, not a detector
  statement.
* After the rescaling, GS C*'s residual amplitude ratios remain about twice WH 2.005's under every alignment
  (1.85–2.64). They are descriptive, and because their windows are fixed in t/M, their values move with the mass
  ratio.

Aligning the dominant frequencies lowers the mismatch by 15.5 % of its μ = 1 value, the lowest mismatch lies at
another mass ratio, and a mismatch of 0.038–0.166 remains under every question tested. The comparison does not say
which parts of the waveform carry that mismatch.

**What remains unresolved.**
* **Detection.** Whether the remaining mismatch separates the pair in detector data is not addressed. No noise or
  detection statement is made; that is stage 6.
* **What carries it.** The remaining mismatch is not decomposed into components here. The window start weighs
  heavily: a start of 180 M lowers the minimum to 0.055, and one of 200 M raises it to 0.162.
* **The clock and the delay.** With the delay bound held at the prompt peak the minimum is 0.130. With |τ| ≤ 50 M
  it is 0.038, at τ* = +20.4 M. The shared source time is a declared assumption; the records do not determine it.

**What it does not establish.**
* **One pair.** It is a result for one pair of sampled points. It says nothing about other GS–WH pairs, other WH
  points or any region of parameters.
* **E0 only.** At C* the source width and the observer were not varied (the record's coverage says
  NOT_MEASURED (E0 only)).
* **One window and one scaling assumption.** The fit uses Lu, |τ| ≤ 5 M and the source-time clock. Section 7 shows
  how the minima change with each.
* **The residual observables need the matched BH waveform.** The amplitude ratios and the onset are measured on the
  residual, so extracting them from data needs that waveform. Their windows are fixed in t/M, so they also need the
  mass (section 11).
* **No noise or detection statement** is made; that is stage 6.
