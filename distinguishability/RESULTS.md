# Results: distinguishability of the sampled E0 responses (stage 5)

Every number below is read from `results/distinguishability.json`. That file comes from the production run on the
14 accepted E0 entries: 14 ECO–BH pairs, 91 ECO–ECO pairs and 91 residual pairs. It records the SHA-256 of the code
and of [METHOD.md](METHOD.md); `python -m eco_distinguish check` verifies these. Definitions are in METHOD.md. The
figures in `figures/` are drawn from the same file, and [walkthrough.ipynb](walkthrough.ipynb) explains each one.

*(Correction, 2026-12-18.)* The response library's thin-shell wormhole was recomputed with the throat junction of its
perfect-fluid shell (`../response-library/docs/JUNCTION.md`), and this study was rerun, as METHOD.md stands, on the
new stage-3 inputs. Every number below that involves a WH entry or C* comes from that rerun. The WH entries now differ
from the BH mostly after 190 M (85–100 % of ‖T − B‖²_F lies in L), their residual onsets are later (158–205 M), the
closest GS–WH pair is a different one (section 4), and C* moved from 0.4694 to 0.4772, because WH 2.005's dominant
late component, still labelled WH-even-2, now has Q = 11.96 instead of 7.90 (section 14). Statements that quote the
earlier records are marked *(earlier WH records)*. The earlier results are kept at the tag
`wh-junction-yxm-historical`.

*(Addition, 2026-12-18.)* Section 14 now also matches a GS point to each of the other three sampled WH points, each
with its E0 record and its pair: C*(2.05) = 0.46634595 for WH 2.05, which the corrected records made the WH member of
the closest GS–WH pairs (finding 12, fig9), and C*(2.0005) = 0.46441492 and C*(2.02) = 0.48275811 for WH 2.0005 and WH
2.02 (finding 13, fig10, fig11). For WH 2.0005, whose dominant late component is not a catalogued pole, a rule is
declared there.

*(Addition, 2026-12-19.)* Section 14 now also tests at pole level, between r0/M = 2.00005 and 2.5, the pattern that
the four matched points show in the dominant frequencies at equal mass (`results/parity.json`, fig12). It follows one
WH pole, not the parity: WH-odd-1 lies 0.102–0.433 % from the GS-axial-0 pole with its Q at every throat where it can
be matched, and every other WH pole, the odd ones included, 2.53 % or more. The test makes no record and changes no
published result.

*(Addition, 2026-12-19.)* Section 14 then measures which WH pole dominates the late E0 response at seven throats
between the sampled ones, from records made with the library's own code and read with stage 3's analysis
(`results/dominance.json`, fig13). The dominant pole steps down one rank at a time as the throat moves out: WH-even-4
at r0/M = 2.0005, WH-odd-3 from 2.000998 to 2.003155, WH-even-2 from 2.005 to 2.015811 and WH-odd-1 from 2.02 to
2.05, every margin decided. So of these eleven throats, the dominant frequencies nearly coincide at equal mass
(|δ| < 0.5 %) only at the three from 2.02 up, where WH-odd-1 dominates; at the eight below, δ is +2.66 % or more.
The change to WH-odd-1 lies between 2.015811 and 2.02. The rule was amended once, after six of the seven records:
stage 3's root-check searches are bounded, which can only withhold a pole's name. It withheld one, of a minor
component. No published result changed.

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
  combines refinement, control and interpolation terms, each assessed. Over all 8551 resolved records the median
  relative uncertainty is 4.4×10^-6, and 95 % lie below 8×10^-4.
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
2. **Under whole-record statistics, the closest cross-family pair is WH 2.05–QH 10^12, but this is a likeness to the
   BH.**
   * The pair has D_SC(F) = 0.0847 and M_τφ(F) = 3.5×10^-3.
   * As competitors of WH 2.05, the BH and the three QH points lie within 0.4 % of each other.
3. **The closest GS–WH pair is GS 0.4–WH 2.05 under every whole-record statistic.**
   * This holds white and at all four masses: M_τφ(F) = 1.48×10^-2, n60 3.8×10^-3.
   * The pair needs almost no alignment (τ = −0.10 M, φ = 0.011 rad, A = 1.004), so the match is the shared prompt.
   * In the late window the pair has M_τφ(L) = 0.34, with the shift at its −5 M bound. Under the late-window
     statistics M_τφ(L) and M_PA(L) the closest GS–WH pair is GS 0.47–WH 2.05 instead (0.128 and 0.172).
   * At equal mass, all six quantified single observables separate the pair: the dominant late component's
     frequency, damping and quality factor, the residual onset, and the prompt and late residual amplitudes.
4. **Frequency can be matched; damping and timing are not matched at any of the library's sampled points.**
   * GS 0.4 and WH 2.0005 have the closest dominant frequencies, 0.9 % apart, which a 0.9 % mass change would
     remove. Their quality factors still differ by 105 %, a ratio no mass change alters, and their onsets by 63.6 M.
   * GS 0.47 and WH 2.05 have the closest quality factors, 15 % apart. Their frequencies differ by 1.5 % and their
     onsets by 8.9 M.
5. **For GS and WH, almost all of the difference from the BH lies after t = 150 M.** At most 0.2 % of ‖T − B‖²_F
   falls in P.
   * GS 0.4 has 97 % of ‖T − B‖²_F in R. The L share grows with compactness, to 62 % for GS 0.49.
   * WH has 85–100 % in L.
   * The ranking of the 91 ECO–ECO pairs by D_SC(F) is nearly unrelated to the late, prompt-anchored ranking
     M_PA(L): Kendall τ = 0.086.
6. **BS is the only family with a substantial prompt difference from the BH.**
   * D_SC(P) = 0.12–0.18, against at most 5.5×10^-3 for GS and 7.2×10^-6 for WH.
   * The onset of the BS difference is at 115–121 M.
   * The BS late window holds only 9 % of the BH's late norm.
   * The three BS points are each other's nearest competitors under every statistic.
7. **Several late-window similarities disappear when timing and amplitude are retained.**
   * GS 0.4 matches the BH's late window in shape after a free phase: M_τφ(L) = 0.097, with φ* = −2.65 rad.
   * At the alignment fitted on the prompt, its late window is anti-correlated with the BH's: M_PA(L) = 1.81.
   * The same holds for GS 0.44. The WH late windows are not BH-like even in shape, M_τφ(L) = 0.27–0.82, and
     retaining the prompt alignment raises them to 0.34–1.08; only WH 2.02 becomes anti-correlated (section 6).
8. **Source width changes the magnitudes by factors of 2–4 but changes few conclusions.**
   * Moving the observer to r* = 120 M changes values by at most 3 % and no conclusion.
   * No whole-record nearest competitor changes. Two late-window ones do.
9. **Method sensitivity: the whole-record conclusions survive every method variant**, white and at 30 and 60 M_⊙.
   * At 100 and 200 M_⊙, two variants change the nearest competitor of one or two GS entries.
   * Late-window conclusions change under several variants, mostly for WH entries: the shift ranges ±20 M and ±50 M
     change the late nearest competitor of three of them.
   * Noise-weighted values carry a method sensitivity of order 10–40 %, mostly from the low-frequency treatment
     (section 9).
10. **With the mass ratio fitted, late-window mismatches fall by up to 95 %. What remains depends on the window and
    on how well the source time is assumed to be known** (section 7).
    * b's whole record is read at the other's mass and delay about the shared source time, and only then are both cut
      to the same fixed samples of Lu = [190, 398.9] M. Two earlier versions of the fit are withdrawn.
    * All 26 minima are RESOLVED and STABLE: the lowest minimum is the same in every realization, every numerical
      check and every comparison-grid level. Their uncertainties, which now include the comparison grid, are at most
      2.2×10^-5. 11 locations are interior and identified, and 15 are held at a bound, which is a constraint of the
      question and not a determined value. QH against the BH stays at μ* ≈ 1 (within 1.3×10^-5, but not exactly 1):
      a mass change cannot remove the late correction.
    * In 15 of the 26 fits the delay sits at its ±5 M bound, and a wider delay range lowers those minima by up to
      98 %. The window, the gate, the clock and the reference move the minimum of 24 fits by more than 2 % in μ or
      1 M in τ; only QH 10^8 and 10^10 against the BH stay within 0.2 M. A fitted minimum is a nonzero mismatch under
      these assumptions, not a detector statement.
    * A departure from the BH does not name the ECO. GS 0.4 and the three QH points depart from a rescaled BH by
      similar amounts (1.6–3.4×10^-3) and stay 0.026 apart from each other.
11. **At C*, a GS point added where the dominant GS pole has WH 2.005's quality factor, the pair with WH 2.005
    separates at equal mass. With the mass fitted, aligning the dominant poles barely changes the late-window
    mismatch, and a mismatch remains under every question tested** (section 14).
    * C* = 0.47716923 lies between GS 0.47 and GS 0.49 *(0.4694, between GS 0.44 and GS 0.47, in the earlier WH
      records)*. A new E0 record there, made with the response library's own code, confirms the match in the
      waveform: its dominant Q, 11.96392 ± 4.9×10^-4, is WITHIN WH 2.005's 11.963600 ± 1.3×10^-5. The mass ratio
      that aligns the dominant frequencies, μ_f = 1.026650, therefore also aligns the damping rates within these
      uncertainties. That is an agreement within uncertainty, not an exact equality of the complex poles.
    * At equal mass, all 87 decided statistics resolve the pair.
    * On Lu with |τ| ≤ 5 M, the mismatch changes by −5.3×10^-5 at the frequency-aligning ratio μ_f: from 0.18919 at
      μ = 1 to 0.18914, 0.028 % of the μ = 1 value. The free fit reaches 0.18678 at μ* = 1.0199, 0.66 % below μ_f,
      with an interior delay: 1.27 % below the μ = 1 value.
    * The fit's numerical uncertainty is 5.1×10^-6, comparison-grid term included. Separately, across the question
      variants, which change what is compared, the minimum lies between 0.106 and 0.193. That range is descriptive,
      not an uncertainty.
    * With the mass fitted, GS 0.47 and GS C*, whose dominant Q are 8.11 and 11.96, come to 0.0180 of each other,
      about a tenth of GS C*'s mismatch with WH 2.005.
    * The residual amplitude ratios are windowed in t/M, so they move with the mass. In the late window GS C*'s is
      2.4 times WH 2.005's under every alignment tried (descriptive).
    * This is one sampled pair at E0. It says nothing about a region, and nothing about detection.
12. **At C*(2.05), a GS point added where the dominant GS pole has WH 2.05's quality factor, the two dominant poles
    nearly coincide at equal mass, and the pair still separates. With the mass fitted, GS 0.47 comes closer to WH 2.05
    than C*(2.05) does** (section 14).
    * C*(2.05) = 0.46634595 lies between GS 0.44 and GS 0.47. Its E0 record's dominant Q, 6.95304 ± 2.9×10^-4, is
      WITHIN WH 2.05's 6.952852 ± 2.2×10^-6, and the frequency-aligning mass ratio is μ_f = 0.998798: at equal mass
      the two dominant poles differ by 0.12 %, in frequency and in damping.
    * At equal mass, all 86 decided statistics resolve the pair; the 87th, D_PA(P), is UNQUANTIFIED.
    * On Lu with |τ| ≤ 5 M, the mismatch is 0.08491 at μ = 1 and 0.08457 at μ_f, 0.40 % lower. The free fit reaches
      0.08368 at μ* = 0.9918, with an interior delay: 1.45 % below the μ = 1 value. GS 0.47 against WH 2.05 reaches
      0.0772, with its delay at the +5 M bound, and it is the lower of the two under six of the eight question
      variants.
    * Across the question variants the minimum lies between 0.036 and 0.095 (descriptive).
    * With the mass fitted, GS C*(2.05) and GS 0.47 come to 0.0028 of each other, about a thirtieth of GS C*(2.05)'s
      mismatch with WH 2.05.
    * Together with C*, this is the second matched point at E0. It says nothing about a region, and nothing about
      detection.
13. **At C*(2.0005) and C*(2.02), GS points added where the dominant GS pole has the quality factor of WH 2.0005 and
    of WH 2.02, both pairs separate at equal mass, and a mismatch remains under every question tested. Across the four
    matched points, the dominant frequencies also nearly coincide at equal mass only for the two odd WH poles**
    (section 14).
    * C*(2.0005) = 0.46441492 lies between GS 0.44 and GS 0.47. WH 2.0005's dominant late component, an even pole with
      Q = 6.4659 that the library's catalogue does not list, is accepted under a rule declared for it and checked
      against the library's own pole condition. C*(2.02) = 0.48275811 lies between GS 0.47 and GS 0.49, matched to
      WH-odd-1 with Q = 18.523. Each E0 record's dominant Q is WITHIN the target's.
    * At equal mass the matched poles differ by 9.4 % (μ_f = 1.094204) and by 0.11 % (μ_f = 0.998878). Each pair
      separates in all 86 decided statistics; the 87th is UNQUANTIFIED.
    * On Lu with |τ| ≤ 5 M, GS C*(2.0005)–WH 2.0005 goes from 0.663 at μ = 1 to 0.526 at μ_f, and the fit reaches
      0.2788 at μ* = 0.876, 20 % below μ_f, with its delay at the −5 M bound. GS C*(2.02)–WH 2.02 goes from 0.04872 to
      0.05038, and the fit reaches 0.04230 at μ* = 1.0076, with an interior delay.
    * Across the question variants the minimum lies between 0.115 and 0.494 at C*(2.0005), and between 0.0035 and
      0.103 at C*(2.02), where the lowest needs a delay of −41.7 M (descriptive).
    * For the two odd WH poles (WH 2.02, WH 2.05) the matched GS pole has the WH frequency to 0.11 % and 0.12 % at
      equal mass; for the two even ones (WH 2.005, WH 2.0005) it is 2.7 % and 9.4 % away. This is an observation at
      four points. At pole level, between r0/M = 2.00005 and 2.5, it follows one pole, not the parity (section 14,
      fig12): WH-odd-1 lies 0.102–0.433 % from the GS pole with its Q at all 33 throats where it can be matched, and
      every other WH pole, the odd ones included, 2.53 % or more. E0 records at seven throats between the sampled
      ones (section 14, fig13) find WH-odd-1 dominant at the three throats from 2.02 to 2.05 and WH-even-4, WH-odd-3
      or WH-even-2 at the eight below, so only at those three do the dominant frequencies nearly coincide.
    * With the mass fitted, the matched point comes closer to its WH point than GS 0.47 does for WH 2.02 (0.0423
      against 0.0658) and WH 2.0005 (0.279 against 0.324), but not for WH 2.005 and WH 2.05.
    * These are four sampled pairs at E0. They say nothing about a region, and nothing about detection.

## 2. Each ECO against its matched BH, by window (fig1)

White statistics. The last column splits ‖T − B‖²_F among P, R and L; the three disjoint windows make up F.

| Entry | D_SC(P) | D_SC(R) | D_SC(L) | D_SC(F) | M_SC(F) | M_τφ(F) | M_τφ(L) | M_PA(L) | ‖T−B‖² share P / R / L |
|---|---|---|---|---|---|---|---|---|---|
| GS 0.4 | 5.45×10^-3 | 0.145 | 0.0264 | 0.148 | 0.0103 | 0.0103 | 0.0967 | 1.81 | 0.001 / 0.967 / 0.032 |
| GS 0.44 | 9.94×10^-4 | 0.163 | 0.0656 | 0.176 | 0.0148 | 0.0145 | 0.120 | 1.43 | 0.000 / 0.861 / 0.139 |
| GS 0.47 | 4.0×10^-4 | 0.174 | 0.165 | 0.240 | 0.0278 | 0.0274 | 0.192 | 0.219 | 0.000 / 0.526 / 0.474 |
| GS 0.49 | 8.86×10^-6 | 0.149 | 0.188 | 0.240 | 0.0278 | 0.0276 | 0.533 | 1.45 | 0.000 / 0.384 / 0.616 |
| WH 2.0005 | 1.2×10^-10 (unresolved) | 4.10×10^-5 | 0.0965 | 0.0965 | 0.00463 | 0.00463 | 0.818 | 0.821 | 0.000 / 0.000 / 1.000 |
| WH 2.005 | 2.9×10^-10 (unresolved) | 1.35×10^-3 | 0.0957 | 0.0957 | 0.00454 | 0.00454 | 0.583 | 0.629 | 0.000 / 0.000 / 1.000 |
| WH 2.02 | 2.3×10^-7 (unresolved) | 0.0114 | 0.104 | 0.105 | 0.00542 | 0.00542 | 0.529 | 1.08 | 0.000 / 0.012 / 0.988 |
| WH 2.05 | 7.19×10^-6 | 0.0325 | 0.0782 | 0.0847 | 0.00354 | 0.00354 | 0.266 | 0.338 | 0.000 / 0.147 / 0.853 |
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
| WH 2.0005 | 8.73×10^-4 | 1.54×10^-3 | 2.68×10^-3 | 7.45×10^-3 | 0.812 | 0.825 | 0.0561 |
| WH 2.005 | 8.94×10^-4 | 1.56×10^-3 | 2.69×10^-3 | 7.36×10^-3 | 0.568 | 0.628 | 0.0564 |
| WH 2.02 | 9.76×10^-4 | 1.76×10^-3 | 3.07×10^-3 | 8.72×10^-3 | 0.489 | 1.06 | 0.0599 |
| WH 2.05 | 7.34×10^-4 | 1.26×10^-3 | 2.15×10^-3 | 5.69×10^-3 | 0.243 | 0.362 | 0.0507 |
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
| WH | 158–205 M (earlier as r0 grows) |
| QH | 321–395 M (36.8 M later per factor 100 in E_Pl M) |

BS begins first and QH last. The GS and WH ranges do not overlap but nearly meet (GS 0.49 at 155.5 M, WH 2.05 at
158.0 M), and every sampled GS–WH pair is separated by its onset (section 5). The onset is a property of the residual,
so measuring it requires the source time and the BH waveform (section 11).

**By family.**
* **GS.** The prompt agrees with the BH to D_SC(P) ≤ 5.5×10^-3. The difference sits in R for the least compact point
  and moves into L as compactness rises.
  * Whole-record mismatches are small: M_τφ(F) = 0.010–0.028, n60 (2.5–9.2)×10^-3.
* **WH.** The prompt agrees with the BH. Three of the four points (r0/M = 2.0005, 2.005 and 2.02) are UNRESOLVED from
  it in P, and WH 2.05 differs by D_SC(P) = 7.2×10^-6. 85–100 % of the difference lies in L.
  * Whole-record mismatches are the smallest of the three non-QH families: M_τφ(F) = 0.0035–0.0054. The late window
    differs strongly: M_τφ(L) = 0.27–0.82.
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
| GS–WH | 0.4–2.05: 0.176 | 0.4–2.05: 0.0148 | 0.4–2.05: 3.77×10^-3 | 0.47–2.05: 0.128 | 0.47–2.05: 0.172 |
| GS–BS | 0.49–0.25: 0.366 | 0.4–0.25: 0.0387 | 0.4–0.25: 0.0111 | 0.4–0.25: 0.398 | 0.44–0.25: 0.598 |
| GS–QH | 0.4–10^8: 0.148 *u* | 0.4–10^8: 0.0103 *u* | 0.4–10^8: 2.45×10^-3 *u* | 0.4–10^8: 0.0998 *u* | 0.47–10^8: 0.217 |
| WH–WH | 2.0005–2.005: 0.113 | 2.0005–2.005: 6.25×10^-3 | 2.0005–2.005: 2.06×10^-3 | 2.005–2.02: 0.358 | 2.0005–2.005: 0.651 |
| WH–BS | 2.0005–0.25: 0.309 | 2.0005–0.25: 0.0258 | 2.0005–0.25: 8.43×10^-3 | 2.05–0.25: 0.710 | 2.05–0.18: 0.755 |
| WH–QH | 2.05–10^12: 0.0847 | 2.05–10^12: 3.54×10^-3 | 2.05–10^12: 1.26×10^-3 | 2.05–10^10: 0.267 | 2.05–10^12: 0.337 |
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
| GS 0.44 | BH 0.176 (undecided vs QH 10^8) | GS 0.4 0.0124 | GS 0.4 3.02×10^-3 | GS 0.4 0.0140 | GS 0.4 0.0698 | GS 0.4 0.150 |
| GS 0.47 | WH 2.05 0.203 | WH 2.05 0.0185 | WH 2.05 5.08×10^-3 | WH 2.05 0.0253 | WH 2.05 0.128 | WH 2.05 0.172 |
| GS 0.49 | GS 0.4 0.222 | GS 0.4 0.0230 | GS 0.4 8.30×10^-3 | GS 0.4 0.0361 | BH 0.533 | GS 0.4 0.724 |
| WH 2.0005 | QH 10^12 0.0965 | QH 10^12 4.62×10^-3 | QH 10^12 1.54×10^-3 | QH 10^12 7.44×10^-3 | WH 2.02 0.377 | WH 2.005 0.651 |
| WH 2.005 | QH 10^10 0.0956 | QH 10^10 4.53×10^-3 | QH 10^12 1.56×10^-3 | QH 10^12 7.34×10^-3 | GS 0.47 0.267 | GS 0.47 0.444 |
| WH 2.02 | QH 10^8 0.104 | QH 10^8 5.39×10^-3 | QH 10^8 1.75×10^-3 | QH 10^8 8.68×10^-3 | GS 0.47 0.336 | WH 2.0005 0.946 |
| WH 2.05 | QH 10^12 0.0847 | QH 10^12 3.54×10^-3 | QH 10^12 1.26×10^-3 | QH 10^12 5.68×10^-3 | GS 0.47 0.128 | GS 0.47 0.172 |
| BS 0.18 | BS 0.22 0.0881 | BS 0.22 5.17×10^-4 | BS 0.22 1.84×10^-4 | BS 0.22 2.79×10^-4 | BS 0.22 1.70×10^-4 | BS 0.22 0.0391 |
| BS 0.22 | BS 0.25 0.0514 | BS 0.25 2.37×10^-4 | BS 0.25 7.85×10^-5 | BS 0.25 1.42×10^-4 | BS 0.25 3.18×10^-5 | BS 0.25 0.0248 |
| BS 0.25 | BS 0.22 0.0514 | BS 0.22 2.37×10^-4 | BS 0.22 7.85×10^-5 | BS 0.22 1.42×10^-4 | BS 0.22 3.18×10^-5 | BS 0.22 0.0248 |
| QH (each) | BH 1.11×10^-3 | BH 6.12×10^-7 | BH 2.05×10^-7 | BH 9.95×10^-7 | BH 3.44×10^-3 | BH 3.44×10^-3 |

**BH and QH as competitors.** Where the nearest competitor and the runner-up are the BH and a QH record, or two QH
records, the two values differ by at most 0.53 %. The one exception is GS 0.49 under M_τφ(L), at either shift range:
its nearest competitor is the BH, and QH 10^12 lies 4.0 % above it (decided).
* For GS 0.4 under the white F statistics this gap is 0.003–0.006 %, and the order is UNDECIDED. For GS 0.44 the BH
  leads QH 10^8 by 0.002–0.004 % under D_SC(F), M_SC(F) and n60 D^n(F), and the order is UNDECIDED or LEVEL_DEPENDENT.
* Every WH entry has a QH nearest competitor under the whole-record statistics, closer than the BH by 0.05–0.55 %
  (decided): QH 10^12 for WH 2.0005 and WH 2.05, QH 10^10 or 10^12 for WH 2.005, and QH 10^8 for WH 2.02. The small
  late QH correction happens to overlap their late signal slightly.
* None of this is a likeness to the QH correction itself. Section 6 shows what the late window says instead.

## 4. The closest GS–WH pair (fig4)

**Under every whole-record statistic it is GS 0.4–WH 2.05.** This holds white and noise-weighted at 30, 60, 100 and
200 M_⊙.

| Statistic | GS 0.4 vs WH 2.05 |
|---|---|
| D_SC(F) | 0.176 |
| M_τφ(F) | 0.0148 ± 6.0×10^-8 |
| n60 | 3.77×10^-3 |
| n200 | 0.0202 |

**Nuisances fitted on F:** τ* = −0.098 M, φ* = +0.011 rad, A* = 1.004. The whole-record match needs almost no
alignment: it is the shared prompt.

**Refitted on the late window**, the same pair needs τ* = −5 M, the bound of the shift range, and A* = 0.11.
* It keeps M_τφ(L) = 0.344. Widening the shift range to ±50 M moves the optimum to τ* = −5.85 M and lowers it only
  to 0.343.
* Anchored on the prompt: M_PA(L) = 1.42, with a prompt-to-late delay of −4.91 M and an amplitude ratio of 0.11. At
  that alignment the late windows are anti-correlated.
* Under M_τφ(L) and M_PA(L) the closest GS–WH pair is GS 0.47–WH 2.05 instead (0.128 and 0.172).

**One observable at a time.** Stage-3 measurements, decided with the stage-3 rule:

| Observable | GS 0.4 | WH 2.05 | State |
|---|---|---|---|
| dominant late component, Mω | 0.4502 − 0.1114i | 0.4113 − 0.0296i | Re and Im both SEPARATE |
| quality factor Q = Re/(2 abs Im) | 2.02 | 6.95 | SEPARATES |
| residual onset | 141.5 M | 158.0 M | SEPARATES |
| prompt residual peak / A_ref | 0.173 | 0.0552 | SEPARATES |
| late residual peak / A_ref | 0.0521 | 0.0710 | SEPARATES |
| late residual peak time | 190.5 M | 196.8 M | UNQUANTIFIED in stage 3 |
| first residual packet | 167.5 M | 200.2 M | NOT_DECISIVE (refinement levels only) |
| packet spacing | not measured | not measured | MISSING for both |
| interface position x | −0.27 M | −5.33 M | model-internal, not measurable |

## 5. Frequency against damping and timing

The table lists the five GS–WH pairs closest in dominant frequency. The second, GS 0.47–WH 2.05, also has the closest
quality factors of all 16 pairs. μ_f is the ratio of dominant frequencies, Re ω_WH / Re ω_GS: the mass ratio that would
align the two frequencies.

| Pair | Re Mω | ΔRe | Q | ΔQ | μ_f | Δonset |
|---|---|---|---|---|---|---|
| GS 0.4–WH 2.0005 | 0.4502 / 0.4541 | −0.9 % | 2.02 / 6.47 | −105 % | 1.009 | −63.6 M |
| GS 0.47–WH 2.05 | 0.4051 / 0.4113 | −1.5 % | 8.11 / 6.95 | 15 % | 1.015 | −8.9 M |
| GS 0.47–WH 2.005 | 0.4051 / 0.3989 | 1.5 % | 8.11 / 12.0 | −38 % | 0.985 | −38.5 M |
| GS 0.44–WH 2.0005 | 0.4404 / 0.4541 | −3.0 % | 3.46 / 6.47 | −60 % | 1.031 | −60.2 M |
| GS 0.44–WH 2.05 | 0.4404 / 0.4113 | 6.8 % | 3.46 / 6.95 | −67 % | 0.934 | −13.1 M |

ΔRe and ΔQ are relative to the mean of the two.

At equal mass, all five observables separate every one of the 16 GS–WH pairs: Re, Im, Q, onset and late amplitude.
Mass rescaling divides every frequency and damping rate by the same μ, so it can remove ΔRe but not ΔQ. The late
amplitude is a peak in a window fixed in t/M, so a mass rescaling moves that window across the residual; it is an
equal-mass diagnostic (section 11).
* The frequency-closest pair is separated by Q (105 %) and by its onset (63.6 M).
* The Q-closest pair still differs in Q by 15 %, which SEPARATES at the stage-3 uncertainties (3.3×10^-4 and
  2.2×10^-6 in Q). Its 1.5 % frequency difference would be removed by a 1.5 % mass change. Its onsets differ by
  8.9 M.
* No sampled pair is close in both.

Two remarks keep this from being read too broadly:
* **These are sampled points.** The GS quality factor rises with compactness: 2.02, 3.46, 8.11 and 48.0 at 0.40, 0.44,
  0.47 and 0.49. The sampled values bracket every WH dominant Q: 6.47 and 6.95 (WH 2.0005 and 2.05) lie between GS
  0.44 and GS 0.47, and 11.96 and 18.5 (WH 2.005 and 2.02) between GS 0.47 and GS 0.49. A single dominant pole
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
| WH 2.0005 | 0.818 | −0.01 M | +0.18 | 1.3 | 0.821 | 0.821 | 7.4 | 0.097 |
| WH 2.005 | 0.583 | +5.00 M (bound) | −1.89 | 3.1 | 0.629 | 0.629 | 7.5 | 0.096 |
| WH 2.02 | 0.529 | +5.00 M (bound) | −0.03 | 3.6 | 1.08 | 1.08 | 7.7 | 0.104 |
| WH 2.05 | 0.266 | +0.33 M | −0.61 | 4.8 | 0.338 | 0.337 | 6.5 | 0.078 |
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
* **WH.** All four entries go from 0.27–0.82 to 0.34–1.08; only WH 2.02 becomes anti-correlated. WH 2.005 and WH 2.02
  hold the late shift at the +5 M bound. With ±50 M they reach 0.39 and 0.42, at +24.0 and +17.2 M, and WH 2.0005
  reaches 0.39 at +43.5 M (section 9).
* **GS 0.47 is the exception.** Its late window is nearly in phase with the BH's, φ* = −0.08 rad, so
  M_PA(L) = 0.219 ≈ M_τφ(L). But it carries 13 times the BH's late norm, which D_SC(L) = 0.165 retains.
* **Between ECOs**, the shape-only nearest competitors in L are mostly GS points: GS 0.4–0.44 at 0.070, and GS 0.47
  for three of the four WH entries.
  * Retaining the prompt alignment moves three of the eight GS and WH nearest competitors (GS 0.49, WH 2.0005 and
    WH 2.02).
  * GS 0.47's nearest stays WH 2.05 (0.128, then 0.172): the closest GS–WH pair of the late window (section 3).

Ordering statistics over the 91 ECO–ECO pairs, as Kendall τ between rankings. The 14 ECO–BH pairs are not ranked:
each is one entry against its own BH record, not a pair of entries (`analysis.ordering.kendall_population`):

| Ranking compared with D_SC(F) | Kendall τ |
|---|---|
| M_SC(F) | 0.997 |
| M_τφ(F) | 0.83 |
| n60 M_τφ(F) | 0.82 |
| n200 M_τφ(F) | 0.73 |
| M_τφ(L) | 0.33 |
| D_SC(L) | 0.16 |
| M_PA(L) | 0.086 |

The nearest competitor changes for seven of the eight GS and WH entries between D_SC(F) and M_τφ(L), all but GS 0.47,
and for six of the eight between D_SC(F) and M_PA(L), all but GS 0.47 and GS 0.49. It never changes for BS or QH.
Changing the statistic within the whole record, white or noise-weighted, changes little:
* D_SC(F) to M_SC(F): 0 entries change their nearest competitor.
* D_SC(F) to M_τφ(F): 1 (GS 0.44, from the BH to GS 0.4).
* D_SC(F) to n60: 2 (GS 0.44, and WH 2.005, from QH 10^10 to QH 10^12).
* D_SC(F) to n200: 2 (the same two).

## 7. Unknown mass (fig7)

The published fit rescales and delays the complete record before applying a fixed observation window. Earlier
development fits that moved the gate with the signal are superseded; their numerical tables are not part of this
release. METHOD.md section 5 preserves the protocol's amendment history. All values below use the final definition.

**Withdrawn values** *(earlier WH records)*. All values of the two earlier versions of this fit are withdrawn, among
them GS 0.4–BH's 6.49×10^-3 at μ* = 0.8912, and the C* pair's 0.1228 at μ* = 1.0527 and 0.1298 at the pole-aligning
ratio. Nothing below uses them. The commit c12cf9b, quoted below and in METHOD.md, is the development version of
2026-12-12 that first used the final definition, before the comparison-grid term was added. It was not published, so it
is not in this repository's history.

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
  unchanged. The two differ by factors of 0.92–2.1 over the 26 pairs; the largest is QH 10^12–BH, whose correction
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
| WH 2.0005–BH | 0.808 | 0.794 | 2.1×10^-6 | 1.8 % | 1.0652 | 3.7×10^-7 | −5.00 (bound) | 3.1×10^-3 | bound | 0.18–0.81 |
| WH 2.005–BH | 0.602 | 0.589 | 4.8×10^-6 | 2.1 % | 1.0134 | 1.6×10^-6 | +3.90 | 4.8×10^-3 | interior, identified | 0.19–0.59 |
| WH 2.02–BH | 0.577 | 0.568 | 8.5×10^-6 | 1.4 % | 1.0351 | 3.7×10^-6 | −0.94 | 0.014 | interior, identified | 0.19–0.59 |
| WH 2.05–BH | 0.218 | 0.197 | 4.6×10^-6 | 10.0 % | 0.9646 | 1.8×10^-6 | −3.50 | 8.2×10^-3 | interior, identified | 0.14–0.23 |
| BS 0.18–BH | 0.376 | 0.184 | 2.1×10^-5 | 51.1 % | 0.8000 (bound) | – (bound) | −5.00 (bound) | 0.087 | bound | 0.020–0.35 |
| BS 0.22–BH | 0.368 | 0.180 | 2.2×10^-5 | 51.1 % | 0.8000 (bound) | – (bound) | −5.00 (bound) | 0.085 | bound | 0.020–0.34 |
| BS 0.25–BH | 0.366 | 0.179 | 2.2×10^-5 | 51.0 % | 0.8000 (bound) | – (bound) | −5.00 (bound) | 0.086 | bound | 0.020–0.34 |
| QH 10^8–BH | 3.43×10^-3 | 3.43×10^-3 | 7.8×10^-8 | 9.9×10^-6 % | 1.0000 | 8.8×10^-8 | −0.0024 | 5.6×10^-3 | interior, identified | 4.3×10^-4–0.025 |
| QH 10^10–BH | 3.40×10^-3 | 3.40×10^-3 | 7.6×10^-8 | 3.6×10^-7 % | 1.0000 | 3.1×10^-8 | +0.0004 | 5.6×10^-3 | interior, identified | 4.3×10^-4–0.025 |
| QH 10^12–BH | 1.64×10^-3 | 1.64×10^-3 | 5.4×10^-8 | 1.2×10^-5 % | 1.0000 | 5.0×10^-9 | +0.0014 | 5.6×10^-3 | interior, identified | 1.6×10^-10–0.012 |
| GS 0.4–QH 10^8 | 0.0668 | 0.0265 | 2.7×10^-6 | 60.2 % | 0.9402 | 1.4×10^-7 | +5.00 (bound) | 0.025 | bound | 6.4×10^-4–0.089 |
| GS 0.44–QH 10^10 | 0.0988 | 0.0726 | 2.6×10^-6 | 26.5 % | 0.9142 | 8.9×10^-7 | +5.00 (bound) | 1.7×10^-3 | bound | 0.025–0.071 |
| GS 0.47–WH 2.05 | 0.0852 | 0.0772 | 3.6×10^-6 | 9.3 % | 1.0208 | 1.3×10^-6 | +5.00 (bound) | 5.5×10^-3 | bound | 0.042–0.090 |
| GS 0.49–QH 10^12 | 0.502 | 0.440 | 1.2×10^-6 | 12.3 % | 1.1311 | 5.7×10^-6 | +1.80 | 6.8×10^-3 | interior, identified | 0.20–0.55 |
| GS 0.47–WH 2.0005 | 0.546 | 0.324 | 9.8×10^-6 | 40.7 % | 0.9117 | 2.5×10^-6 | −5.00 (bound) | 2.8×10^-3 | bound | 0.10–0.45 |
| GS 0.47–WH 2.005 | 0.239 | 0.172 | 6.0×10^-6 | 28.3 % | 0.9533 | 1.7×10^-6 | −5.00 (bound) | 6.8×10^-3 | bound | 0.11–0.24 |
| GS 0.47–WH 2.02 | 0.314 | 0.0658 | 5.7×10^-6 | 79.0 % | 0.9187 | 3.5×10^-6 | −3.26 | 0.016 | interior, identified | 0.056–0.13 |
| GS 0.4–BS 0.18 | 0.421 | 0.116 | 2.0×10^-5 | 72.5 % | 1.2230 | 1.8×10^-7 | +5.00 (bound) | 0.11 | bound | 0.034–0.43 |
| GS 0.4–BS 0.22 | 0.408 | 0.111 | 1.7×10^-5 | 72.7 % | 1.2205 | 4.3×10^-7 | +5.00 (bound) | 0.078 | bound | 0.033–0.38 |
| GS 0.4–BS 0.25 | 0.397 | 0.109 | 1.6×10^-5 | 72.6 % | 1.2189 | 5.1×10^-7 | +5.00 (bound) | 0.061 | bound | 0.033–0.38 |
| GS 0.4–QH 10^10 | 0.0667 | 0.0265 | 2.7×10^-6 | 60.2 % | 0.9402 | 1.4×10^-7 | +5.00 (bound) | 0.025 | bound | 5.9×10^-4–0.089 |
| GS 0.4–QH 10^12 | 0.0656 | 0.0257 | 2.6×10^-6 | 60.7 % | 0.9402 | 1.4×10^-7 | +5.00 (bound) | 0.025 | bound | 2.8×10^-4–0.083 |

**Tally.** All 26 minima are RESOLVED and STABLE, on every comparison-grid level as well. 11 locations are interior
and identified, and 15 are held at a bound: τ* at ±5 M, and in the three BS–BH fits μ* at 0.8 as well. Under at least
one question variant every optimum lies more than one grid step from label 0, and for 24 fits more than 2 % in μ or
1 M in τ (report 5).
*The pair set after the throat correction.* The 12 ECO–ECO fits are chosen at equal mass, so the corrected WH records
changed two of them: GS 0.47–WH 2.05 and GS 0.49–QH 10^12 replace GS 0.47–QH 10^8 and GS 0.49–WH 2.05. The 17 fits
without a WH entry that the previous release also ran agree with it to 3×10^-10 of M_1, with no decision or state
changed. Against c12cf9b, before the comparison-grid term, none of their decisions changed and every u(M_fit) grew, by
a median factor of 16 (below). The eight fits with a WH entry are new: they use the corrected records.

**Report 1: the minimum.**
* All 78 values of M_1, M_fit and dM_1 are RESOLVED, on every grid level. The uncertainty of M_fit is at most
  2.2×10^-5 (BS 0.25–BH; relative, at most 3.2×10^-4, in GS 0.4–BH), that of M_1 at most 2.4×10^-5 and that of dM_1
  at most 3.1×10^-5. The comparison-grid term is more than half of u(M_fit) in 16 fits.
* What the fit removes, dM_1 / M_1:
  * 50–95 %: GS 0.4–BH (94.7 %); GS 0.47–WH 2.02 (79.0 %); GS 0.4 against the three BS points (72.5–72.7 %); GS
    0.44–BH (64.6 %); GS 0.4 against the three QH points (60.2–60.7 %); BS–BH (51.0–51.1 %, at the μ = 0.8 edge).
  * 9–41 %: GS 0.47–WH 2.0005 (40.7 %), GS 0.47–WH 2.005 (28.3 %), GS 0.44–QH 10^10 (26.5 %), GS 0.49–QH 10^12 (12.3
    %), GS 0.49–BH (10.6 %), GS 0.47–BH (10.5 %), WH 2.05–BH (10.0 %), GS 0.47–WH 2.05 (9.3 %).
  * Under 3 %: WH 2.005–BH (2.1 %), WH 2.0005–BH (1.8 %), WH 2.02–BH (1.4 %).
  * QH against the BH: at most 1.3×10^-7 of M_1. μ* is approximately 1, not exactly: 1.0000126, 0.9999976 and
    0.9999903 for QH 10^8, 10^10 and 10^12, between 78 and 1971 times its uncertainty from 1 (u ≤ 8.8×10^-8). The
    reduction is RESOLVED and negligible: a mass change cannot remove the late correction.
* A RESOLVED M_fit is a nonzero numerical mismatch under the declared scaling assumption, this window and this
  delay range. It is not a detector statement and not a unique identification.

**Report 2: winning-basin stability.** All 26 fits are STABLE.
* Label 0 is MATCHED in every row: every realization, every numerical check and every comparison-grid level, 21–33
  rows per fit. No row finds a lower minimum elsewhere (no DEEPER minimum, no search failure), and no label 0 is
  UNCONVERGED.
* Every margin is RESOLVED, on every grid level. The smallest is GS 0.47–WH 2.0005's: 2.77×10^-3, 420 times its
  uncertainty, to a minimum at μ = 0.9303 with τ at its −5 M bound. Every other margin exceeds 760 times its
  uncertainty.
* No nearest competitor is FLAT. The lowest barrier between label 0 and its nearest competitor is 3.9×10^-4, in GS
  0.47–WH 2.0005.

**Report 3: location.**
* Three disjoint classes (METHOD.md section 5). **Interior and identified (11):** GS 0.44, 0.47 and 0.49, WH 2.005,
  2.02 and 2.05 and the three QH points, each against the BH; GS 0.49–QH 10^12; and GS 0.47–WH 2.02. **Interior, not
  identified:** none. **Held at a bound (15):** the fits of report 4.
* μ* is COMPLETE in the 23 fits that do not hold it at 0.8, with u(μ*) ≤ 6.0×10^-6, and τ* in the 11 interior fits. A
  coordinate held at its bound carries no uncertainty: the bound is a constraint of the question, not a determined
  mass ratio or delay. *(At c12cf9b, on the earlier WH records, a fit at a bound could be called identified; 25
  were.)*
* Two descriptive records are UNQUANTIFIED, because their refinement ladders give no estimate: the gaps to label 11 of
  GS 0.4–QH 10^10 and to label 2 of GS 0.47–WH 2.02. They enter no decision. Four more were UNQUANTIFIED at c12cf9b
  (τ* and φ at μ = 1 of QH 10^8–BH, φ of GS 0.4–BS 0.18, A of QH 10^12–BH). Their ladders were set by where the
  optimizer stopped, and after the polish they are COMPLETE (below).

**Report 4: the boundary.**
* **τ at its bound.** 15 fits hold τ* at ±5 M, nominally and in every realization, check and grid level:
  * GS 0.4–BH and WH 2.0005–BH;
  * the three BS–BH;
  * GS 0.4 against the three QH points and the three BS points;
  * GS 0.44–QH 10^10;
  * GS 0.47 against WH 2.0005, WH 2.005 and WH 2.05.
* **μ at its edge.** The three BS–BH fits also hold μ* at its lower edge, 0.8.
* **Interior.** Eleven fits are interior in both:
  * GS 0.44, 0.47 and 0.49, WH 2.005, 2.02 and 2.05 and the three QH points, each against the BH;
  * GS 0.49–QH 10^12 and GS 0.47–WH 2.02.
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
| Lu starting at 180 M | 28 % / +125 % (GS 0.4–BH) | 23 of 26 |
| Lu starting at 200 M | 27 % / +655 % (QH 10^12–BH) | 22 |
| Lu ending at 360 M | 1.4 % / −100 % (QH 10^12–BH) | 1 |
| 5 M Tukey gate | 16 % / +128 % (GS 0.4–BS 0.18) | 22 |
| delay bound held at the BH prompt peak, 150.99 M | 29 % / +252 % (GS 0.4–BS 0.25) | 22 |
| the other member as the reference | 54 % / +102 % (GS 0.47–WH 2.02) | 26 |
| \|τ\| ≤ 20 M, against its control on [190, 383.9] M | 17 % / −70 % (BS 0.25–BH) | 21 |
| \|τ\| ≤ 50 M, against its control on [190, 353.9] M | 32 % / −98 % (GS 0.4–QH 10^12) | 21 |

* **The delay range weighs most.**
  * With |τ| ≤ 20 M, 15 minima fall more than 10 % below their control, and 12 winners sit at the new ±20 M bound.
  * With |τ| ≤ 50 M, 15 fall more than 10 %. GS 0.4 against the three QH points falls by 97.6–98.4 % at
    τ* = +42 M, to 2.8–6.4×10^-4. GS 0.4–BH falls by 97.0 %, to 1.03×10^-4 at μ* = 0.829, τ* = +27.6 M.
  * The shorter windows alone (each control against production) change M_fit by +0.01 % to −14 % for every pair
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
* **The window.** A start at 180 or 200 M changes M_fit by a median of 27–28 % and moves 22–23 winners. The late
  window begins on a decaying signal, so its start decides how much of the early, larger part is compared. An end at
  360 M changes M_fit by a median of 1.4 %. The exception is QH 10^12–BH, which falls to 3.2×10^-9 because its
  correction then lies outside the window.
* **The smallest minima under any question.** Among pairs without a QH point, the smallest variant minimum is
  GS 0.4–BH's 1.03×10^-4. The next are the three BS–BH pairs at 0.020 (|τ| ≤ 50 M, μ at the 0.8 edge). Every other
  such pair stays at or above 0.023 (GS 0.44–BH).
* The variants change what is compared. They are not numerical errors and are never added to u.

**Numerical checks.** Each check reruns the whole search and tracks every label; label 0 stays MATCHED in all of
them. "0" means equal at the stored 10 significant digits. The three optimizer checks measure the optimizer's floor
(METHOD.md section 5).

| Check | Largest relative change: M_fit | M_1 | μ* | Largest change of τ* |
|---|---|---|---|---|
| quintic spline | 9.1×10^-10 | 2.0×10^-9 | 9.9×10^-10 | 2.6×10^-7 M |
| cubic spline through every second sample | 1.3×10^-8 | 1.6×10^-8 | 8.2×10^-10 | 4.3×10^-8 M |
| Nelder–Mead refinement | 0 | 0 | 0 | 4.5×10^-12 M |
| refinements started a quarter step above | 0 | 0 | 0 | 1.9×10^-12 M |
| refinements started a quarter step below | 0 | 0 | 0 | 9.0×10^-13 M |
| search grid twice as dense | 0 | 0 | 0 | 0 |
| staggered search grid | 0 | 0 | 0 | 0 |

* The numerical term u_num is at most 8.5×10^-10 of M_fit.
* Every refinement is polished to its stationary point. The optimizer checks agree within 4.5×10^-12 M; changing
  the spline moves the location by at most 2.6×10^-7 M, in WH 2.005–BH.

**Comparison-grid and optimizer validation.** Each fit is independently rerun on the same observation cells at
spacings h, h/2 and h/4, with h = 0.07 M and both members interpolated from their native records. The resulting grid
term is recorded separately and included in the decision uncertainty; interpolation is not counted twice.

* All 26 M_fit ladders are CONVERGED, with successive-difference ratios 3.84–4.01, consistent with second-order
  midpoint quadrature. Every M_1 and dM_1 ladder also converges.
* The complete uncertainties of M_fit are at most 2.2×10^-5. The comparison grid contributes more than half of the
  uncertainty in 16 of the 26 fits. Every minimum remains RESOLVED and STABLE on every grid level.
* A coordinate held at its bound has no grid uncertainty assigned: it is AT_BOUND, not an identified parameter.
  Two remote local-minimum gaps remain without a refinement estimate; the winning fits do not depend on them.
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
* 0.88 for GS 0.49 and 0.91–0.99 for the WH points;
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
* **The answer depends on the timing assumption.** In 15 of the 26 fits the ±5 M delay bound is active, so the
  minimum is set by how well the source time is assumed to be known. Widening the bound lowers minima by up to 98 %;
  moving the clock to the prompt peak changes them by a median of 29 %. A minimum here is a mismatch under stated
  assumptions, never a property of the pair alone.
* **μ* is a fit parameter, not a mass measurement.** Where it is not held at a bound, its numerical uncertainty is
  at most 6.0×10^-6. Yet the minima of 24 fits move by more than 2 % in μ or 1 M in τ under some question variant,
  and μ* moves by up to the width of the domain (BS–BH: 0.80–1.25). In 15 fits a coordinate is held at its bound:
  there the fit determines no mass ratio or delay, only the minimum of the stated domain.
* **Numerical precision is not the limiting factor.** With the comparison grid, u(M_fit) is at most 2.2×10^-5, and
  every decision of c12cf9b on a fit without a WH entry stands. The question variants change the minima by a median of
  1.4–54 %.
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
| WH 2.005 | 0.0957 / 0.140 / 0.0591 / 0.0954 | 0.00454 / 0.00968 / 0.00174 / 0.00452 | 0.583 / 0.583 / 0.595 / 0.583 |
| BS 0.22 | 0.320 / 0.513 / 0.193 / 0.319 | 0.0236 / 0.0598 / 0.0090 / 0.0234 | 0.564 / 0.557 / 0.528 / 0.557 |
| QH 10^10 | 1.11 / 1.64 / 0.674 / 1.10 (×10^-3) | 6.12 / 13.4 / 2.27 / 6.09 (×10^-7) | 3.44 / 4.21 / 3.00 / 3.42 (×10^-3) |

N_ref is 2.357, 1.991, 2.620 and 2.363 for E0, S3, S5 and O120.

* **Source width.** The narrower source (S3) multiplies the amplitude-sensitive distances by 1.5–2.0 and the
  whole-record mismatches by 2.1–3.7. The wider source (S5) multiplies them by 0.45–0.62 and 0.21–0.38. A narrower
  pulse has more high-frequency content, where the responses differ more.
  * The late-window shape mismatches change much less: within about ±25 %.
  * **The size of an ECO–BH difference is not a property of the ECO alone. It depends on the source spectrum.**
* **Conclusions.** No nearest competitor changes under the whole-record statistics.
  * Under M_τφ(L) in S5, WH 2.005's nearest moves from GS 0.44 to QH 10^10 (0.581 against 0.592, decided). In S3 it
    stays GS 0.44 (0.538, against 0.582 for QH 10^10).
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
| D_SC(F), M_SC(F), M_τφ(F) | none (largest value change 9.8 %, under the 5 M Tukey gate) |
| n30 M_τφ(F), n60 M_τφ(F), n60 D^n(F) | none |
| n100 M_τφ(F) | IT: GS 0.44 |
| n200 M_τφ(F) | IT: GS 0.44; fdet20: GS 0.4 |
| M_PA(L) | Tukey gate: WH 2.02 |
| M_τφ(L) | Tukey gate: the closest pair; end450: the closest pair; shift range 20 M or 50 M: WH 2.0005, WH 2.005, WH 2.02 |
| D_SC(L) | Tukey gate: WH 2.02, and the closest pair; end450: the closest pair |
| n60 M_PA(L) | noise ramp 0 M: GS 0.47, WH 2.02, and the closest pair; noise ramp 2.5 M: WH 2.02 |

* **Whole-record conclusions** are the robust ones.
  * The white ones survive every variant.
  * The noise-weighted ones survive at 30 and 60 M_⊙.
  * At 100 M_⊙ the conversion order (IT) changes one nearest competitor, GS 0.44's.
  * At 200 M_⊙ the conversion order and the 20 Hz cut change two, GS 0.44's and GS 0.4's.
* **Late-window conclusions** are METHOD_DEPENDENT for three WH entries, 2.0005, 2.005 and 2.02, and under the 0 M
  noise ramp for GS 0.47 as well.
  * Under M_τφ(L) the closest cross-family pair is GS 0.4–QH 10^8 (0.0998). The Tukey gate replaces it with GS 0.47–WH
    2.05, which is 0.128 in production. The 450 M end replaces it with GS 0.4–QH 10^12, which was undecided against it
    in production.
  * Under D_SC(L) both replacements were within 3 % of the production pair.
  * The late window begins on a still-decaying signal. The late residual peaks at 190.0–190.5 M for BS and for GS 0.4,
    0.47 and 0.49, so how the window's first 5 M is gated matters.
* **Shift-range demonstration (white, ±5 M → ±50 M).** 35 of the 105 pairs have their late-window optimum at the ±5 M
  boundary: 32 involve a WH entry, and the other three are GS 0.49 against the three BS points. ±50 M halves the
  mismatch of seven pairs, all with WH 2.0005.
  * Against GS 0.44, GS 0.47 and WH 2.005, whose ±5 M optima sit at the boundary, it falls from 0.912, 0.567 and 0.420
    to 0.381, 0.238 and 0.098, at τ* = −42.5, −35.7 and +26.9 M.
  * Against the BH and the three QH points, whose ±5 M optima are interior, it falls from 0.815–0.846 to 0.371–0.391
    at τ* = +43.4 to +44.1 M: a second, deeper optimum lies outside the production range.

**Values change more than conclusions.** The table gives the relative change of the stored values over all pairs, as
median / maximum, for the variants that change each statistic most. Every variant's median and maximum are stored in
`analysis.survival` of the results file.

| Statistic | Variant: median / max relative change |
|---|---|
| D_SC(F) | end450 0.08 % / 4 % |
| M_SC(F) | end450 0.15 % / 8 % |
| M_τφ(F) | Tukey gate 0.2 % / 10 %; end450 0.3 % / 8 % |
| M_τφ(L) | Tukey gate 10 % / 115 %; end450 0.15 % / 11 %; shift range 20 M or 50 M: 0 / 68–77 % |
| M_PA(L) | Tukey gate 6 % / 93 %; anchor P 3 % / 115 % |
| D_SC(L) | Tukey gate 4 % / 72 % |
| n60 M_τφ(F) | IT 30 % / 231 %; x_min 8: 20 % / 21 %; x_min 4: 9 % / 12 %; no x_min cut: 11 % / 17 % |
| n200 M_τφ(F) | IT 39 % / 787 %; 20 Hz cut 13 % / 39 %; x_min 8: 3 % / 13 % |
| n60 D^n(F) | IT 17 % / 17 %; x_min 8: 10 % / 10 % |
| n60 M_PA(L) | noise ramp 0 M: 7 % / 104 %; noise ramp 10 M: 12 % / 72 %; IT 12 % / 75 %; anchor P 0.7 % / 95 % |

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
| first packet time, packet spacing | source time (first packet only); BH waveform; mass | none: the first packet carries refinement levels only, so NOT_DECISIVE by construction; the packet spacing is MISSING for every compared pair |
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
* **A coincidence that only an unquantified observable could address:** GS 0.4 and the BS points have late residual
  peak times 0.4 M apart (UNQUANTIFIED). *(In the earlier WH records WH 2.02 and QH 10^8 had packet spacings 1.3 M
  apart; the corrected WH 2.02 has none.)*
* **Missing, not zero.** Comparisons involving BS or QH lack the dominant-mode observables, because stage 3 identifies
    no dominant late component for those classes (INCONCLUSIVE). Only WH 2.0005 (84.8 M) and QH 10^8 (160.5 M) have a
  packet spacing, so every compared pair lacks one on at least one side. These are reported as MISSING and enter no
  conclusion.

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
  * GS 0.44's nearest competitor under D_SC(F), M_SC(F) and n60 D^n(F): BH or QH 10^8.
  * The GS–QH and BS–QH family minima in four of the five views of section 3 (its *u* marks). The WH–QH minima
    are decided.
  * In the late-window views, several pairs within 10^-4 relative of each other.
* **Unresolved.** 495 records are within 3 times their uncertainty of zero. All lie in windows where the records equal
  the BH within numerical error:
  * QH in P and R, against the BH and each other;
  * WH 2.0005, 2.005 and 2.02 in P, against the BH, each other and QH;
  * 21 noise-weighted GS 0.49 prompt-window values of order 10^-13 to 10^-12, against the BH, QH and those three WH
    points.

  UNRESOLVED is not a demonstration of equality.
* **Unquantified.** 135 records carry no uncertainty and no decision. The stage-3 ladder rule leaves them
  UNQUANTIFIED when the refinement levels do not support an estimate. Five of them fall in the views used above:
  * GS 0.44–GS 0.47, D_SC(L);
  * GS 0.44–GS 0.49, M_τφ(L) at Δ = 5 M and Δ = 50 M;
  * GS 0.47–BS 0.18, n60 D^n(F);
  * GS 0.47–BS 0.25, n30 M_τφ(F).

  No record is REFINEMENT_ONLY: every control set exists. **Level-dependent:** two n30 prompt-window values of order
  10^-13.
* **Unknown mass (section 7).**
  * 15 fits hold τ* at its ±5 M bound, and the three BS–BH fits also hold μ* at 0.8. Their minima are those of the
    stated domain. Beyond it they are known only through the |τ| ≤ 20 M and 50 M variants, which widen the delay
    range but not the mass range.
  * Two descriptive mass-fit records are UNQUANTIFIED: the gaps to label 11 of GS 0.4–QH 10^10 and to label 2 of GS
    0.47–WH 2.02. They enter no decision. The 23 coordinates held at a bound (15 τ*, 3 μ*, 5 τ at μ = 1) are AT_BOUND:
    constraints of the question, with no uncertainty.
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

## 14. Targeted follow-up: matching the dominant GS and WH poles (fig8–fig13)

The data answer the question at the sampled points.
* The QH points are the BH plus a late correction.
* The BS points are their own closest kin and differ from everything in the prompt.
* The GS and WH points resemble the BH and each other only through the shared prompt. At equal mass, their late
  windows separate them under every one-observable comparison that stage 3 quantifies.

The data do not answer whether a GS–WH pair at unsampled parameters could share the dominant late component. The mass
makes the frequency free, and the GS quality factor rises with compactness through every WH dominant value (section
5). The follow-up keeps the target it took from the earlier WH records, WH 2.005: in those records it was the WH
member of the closest GS–WH pair and of the pair closest in Q *(earlier WH records)*. In the corrected records WH
2.005's dominant late component is still the WH-even-2 pole, now with Q = 11.96, between GS 0.47 (8.11) and GS 0.49
(48.0). The closest GS–WH pairs now involve WH 2.05 (sections 4 and 5), whose dominant Q of 6.95 lies between GS 0.44
and GS 0.47. The same four steps were then carried out for the other three sampled WH points: for WH 2.05 at C*(2.05),
and for WH 2.0005 and WH 2.02 at C*(2.0005) and C*(2.02) (the subsections below). The last two subsections test,
at pole level, the pattern that the four matched points show in the dominant frequencies (fig12), and measure which
WH pole dominates the late response between the sampled throats (fig13).

**The four-part follow-up performed here:**
1. Continue the GS axial-0 pole from GS 0.47 along the library's existing compactness path, towards the target's
   quality factor: here upward, 0.47 → 0.48 in steps of 0.0005. The library labels GS 0.49 along the same path
   (0.47 → 0.49, step 0.005).
2. Find the compactness C* where Q_GS(C*) = Q_T, the target's quality factor. This is a pole calculation with no time
   evolution.
3. Compute one E0 record at C*, with its BHGS reference, three refinement levels and the library's controls.
4. Rerun this stage on the pair (GS C*, WH 2.005), with the mass fitted.

At C* the dominant pole's frequency and Q both match after mass rescaling. The pair tests whether other measured
features and the waveform comparisons still separate this GS–WH pair. The results below distinguish equal-mass
separation from the mass-rescaled comparison; neither is a detector-level identification.

The four steps were carried out again on the corrected records (below). The E0 record is kept in this stage's
results, in the library's format. The C* steps changed no published library result. The library's two code changes
found on the way in the first pass, a fix to `gs_modes` and a check in its variation rule, are described under step
3. Step 4 answers the question at C*. The pair separates at equal mass. With the mass fitted, aligning the dominant
frequencies lowers the late-window mismatch by only 0.028 % of its μ = 1 value, the lowest mismatch lies 1.3 % below
that value at a nearby mass ratio, and a mismatch of 0.106–0.193 remains under every question tested. *(In the
earlier WH records, at C* = 0.4694, the alignment lowered it by 15.5 % and the fit by 29.4 %.)*

### C*: steps 1 and 2

The numbers in this subsection are read from `results/cstar.json`, which `python -m eco_distinguish cstar` writes. It
is a pole calculation with the frozen library's own GS solver and seed (`eco_library.modes`, imported read-only); no
library file changes.

* **Target.** Q_T = 11.963600 ± 1.3×10^-5 (COMPLETE): the stage-3 quality factor of WH 2.005's dominant late
  component, the WH-even-2 pole, Mω = 0.3989017 − 0.0166715i. *(In the earlier WH records: Q_T = 7.901809, from
  Mω = 0.4253690 − 0.0269159i.)*
* **Result.** C* = 0.477169227, with the interval 0.477169211–0.477169243 from the target's uncertainty. The
  library's own WH-even-2 pole at r0 = 2.005 gives the same value to 1.0×10^-10. The shell lies at a = 2.0957 M.
* **The GS pole at C*** is Mω = 0.3885481 − 0.0162388i, with a residual of 3.6×10^-15 and a spread of 3.1×10^-13
  under the library's numerical-setting variants. Q does not depend on the mass, so the mass ratio that matches the
  frequency, M_WH/M_GS = 1.026647, also matches the damping rate, to 2×10^-14. In the convention of section 7
  (μ = M_WH/M_GS, WH read on GS's clock as WH(t/μ)) this is μ = 1.0266, inside the fitted range [0.8, 1.25].
* **Q is steep here.** dQ/dC = 780, and C* lies 7.17×10^-3 above GS 0.47. A change of 10^-4 in compactness moves Q
  by 0.078 (0.65 %).
* **Branch identity.**
  * The track is ten times finer than the library's path. It starts at the catalogue's GS 0.47 root and meets the
    library's own steps at 0.475 and 0.48 to 1.0×10^-15. That path continues to GS 0.49 and labels it.
  * Around the tracked root at 0.47, at C* and at 0.48, the argument principle counts exactly one zero of the
    Wronskian inside a circle of radius 0.020, 0.013 and 0.010 in Mω. The radius is 0.02 or 0.8 |Im Mω|,
    whichever is smaller, so the circle stays below the real axis: the library's exterior solution is defined only
    for Im ω < 0. The smallest radius is 6.3 times the largest step of the track, 1.6×10^-3.
  * Along the track Q rises monotonically from 8.108 to 14.631, so C* is the only crossing between 0.47 and 0.48. At
    GS 0.49 the library's pole has Q = 48.0.
* **For the E0 record.** The compactness 0.47716923 has Q − Q_T = 2.4×10^-6, well within the target's uncertainty.

**What C* does not settle.** At C* the dominant poles agree after mass rescaling, by construction, within the
target's uncertainty: the frequency at the aligning ratio, and Q to 2.4×10^-6 at the record's compactness. That alone
decides nothing about the waveforms. Whether the pair still separates needed step 3, an E0 record at C*, and then
step 4. At the sampled points the other late components differ:
* Besides its dominant pole (0.097 A_ref) and a BH-like component, WH 2.005 carries WH-odd-3 (Q = 3.9) at
  0.063 A_ref, the long-lived WH-odd-1 (Q = 115) at 0.020 A_ref and an unlabelled component (Q = 2.2) at 0.013 A_ref.
* Besides the GS pole and a BH-like component (0.030 A_ref), stage 3 finds one unlabelled component at GS 0.47
  (0.0021 A_ref, Q = 1.3) and one at GS 0.49 (0.070 A_ref, Q = 2.9). The GS pole carries 0.21 A_ref at GS 0.47 and
  0.084 A_ref at GS 0.49.

Step 4 tests whether this difference persists at C*.

### C*: step 3, the E0 record

`python -m eco_distinguish cstar-record` makes the record with the response library's own code, imported read-only
and driven from stage 5 (`eco_distinguish/cstar_record.py`). No library file changes. The record is
`results/cstar-record/`: a one-entry catalogue in the library's format (1.1), its export and index, and `build.json`.

* **Plan.** The plan is the library's block B1 with the GS point moved to C* = 0.47716923 (block "CSTAR", 53 jobs).
  Of these, only the 11 GS and BHGS jobs run: three resolutions of each, plus the five systematic controls. Their
  run times add up to 8.8 minutes.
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
  * All four windows are QUANTIFIED_TD_DOMINANT, and the observable is resolved. The error budget is
    5.8×10^-5–1.1×10^-4 of the norm, against the library's limit of 0.1.
  * The observed orders are 2.02 (full window) and 2.015 (late window) for GS and 4.00 for BHGS, consistent with the
    declared orders 2 and 4. Every systematic control is covered.
  * The frequency-domain transfer agrees with the time-domain record in every window (VALIDATED_AGAINST_TD), at
    0.81–0.83 of the combined budget.
  * The GS pole is Mω = 0.3885481 − 0.0162388i (VERIFIED_BY_VARIATION, spread 3.1×10^-13). It agrees with
    `results/cstar.json`'s root to 9×10^-9; that root is at the unrounded C*. Both reflection arrays are
    VERIFIED_BY_VARIATION.
  * The record holds 6.1 decay times of the slowest verified pole (61.6 M) after the signal's arrival at 145 M, more
    than the library's five: its rule needs 453 M of the 520 M record. *(At the earlier C*, 9.6 decay times.)*
  * Stage 3's adapter loads the export with the library's own audit, and its control waveforms from the record's
    raw block root.
* **Validation on a published entry.** `cstar-record --rebuild` runs the same steps on GS 0.47 and compares the
  result in two ways (`results/cstar-record/rebuild-gs-0.47.json`).
  * **Its archives.** It first re-runs, with the library's runner, block B1's 44 jobs that stage 3 uses, on the
    library's B1 plan. Every array of the fresh archives, 678 in 44 jobs, equals stage 3's bit for bit.
  * The library's own catalogue_base.assemble and catalogue.assemble_pair run unchanged on all 44 archives of that
    run. Their GS entry equals the driver's bit for bit: the 1.0 entry, the 1.1 entry and the 1.1 top-level fields.
  * Against the published entry, under the library's comparison rule (every number and array within 10^-12
    relative), nothing differs, and the time-domain records agree bit for bit. The published entry was remade for
    the throat correction on the machine and interpreter of the rebuild (Windows, python 3.11.9). *(The earlier
    published entry was made on Linux with python 3.10; against it the time-domain records agreed to 1.9×10^-14,
    derived numbers to 8.4×10^-7 relative, and two group-delay states flipped outside the packet band.)*

**Solver validation.** The library continuation now takes at least one step whenever the requested compactness
is different from the fiducial value, including points closer than half the nominal continuation step. Its variation
rule also requires the supplied root to solve the unvaried equation at that point within the solver tolerance and
searched region; otherwise it is NOT_CONVERGED rather than assigned an inflated uncertainty.

These safeguards affect evaluation at new points, not the published library records: the original GS paths and the
returned mode rows at the library points are unchanged. The C* record uses the library's own default call. When the
fix was made, the stage-3 and atlas provenance that records the solver hash was refreshed without changing
scientific values, classes or claim statuses. The GS 0.47 rebuild described above verifies the driver against the
published entry.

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
* **The pair order.** The main study orders a pair by model and then by parameter, and its first member a is the
  fit's reference (μ = M_b/M_a). C* now lies above GS 0.47, so their pair is GS 0.47–GS C*, with GS 0.47 as a.
* **The mass profile.** For the same three pairs the computation records the lowest M over τ at every μ node of the
  production grid, every local minimum, and the τ branches at μ = 1 and at the marks. For GS C*–WH 2.005 it also
  records the whole (μ, τ) map (fig8).
* **The amplitude ratios** are given under labelled alignments: at equal mass (stage 3's definitions), under the
  dilation alone (τ = 0) at μ_f and at μ*, and at the fitted alignment (μ*, τ*). b's residual and its reference
  window are mapped with the same (μ, τ), and only inside b's support. They have no control term and are
  descriptive.
* **Decisions.** The decisions are the main study's: a statistic is RESOLVED when it exceeds 3 times its decision
  uncertainty, and an observable SEPARATES under stage 3's rule. No threshold is added.
* **The comparison grid of the six fits** (section 7). 148 records are CONVERGED, and 6 coordinates held at a bound
  are AT_BOUND: the delay of GS 0.47–WH 2.005 in its fit, at μ = 1 and at the three marks, and that of GS C*–WH 2.005
  at μ = 1. The bridge exceeds the interpolation part in 48 records, two of them M_fit (GS C*–BH, 2.1×10^-12, and GS
  0.47–GS C*, 5.3×10^-13), each at most 0.11 % of its grid term, and the excess is added to it.
* **The record's signature.** Stage 3's `analyse_entry` analyses the record unchanged, with its control waveforms
  (`results/cstar-record/signature.json`). The same call reproduces GS 0.47's stored signature record bit for bit.
* **Checks against the main results.**
  * Three pairs here are also in the main results: GS 0.47 and WH 2.005, each against the BH and against each other.
    For these, the statistics, uncertainty details, residual pairs, method variants, mass fits and mass variants
    equal the stored ones at the stored precision (67 records, `consistency`).
  * The profile's refinement of its grid minimum reproduces the stored fit exactly.

**The record measures the predicted pole.**
* Stage 3 finds the record's dominant late component at Mω = 0.3885470 − 0.0162383i. Its real part lies 1.1×10^-6
  from the library pole's, against a combined uncertainty of 1.5×10^-6, and its imaginary part 4.8×10^-7 from it,
  against 6.0×10^-7 (CONSISTENT).
* Its quality factor, 11.96392 ± 4.9×10^-4, is WITHIN WH 2.005's 11.963600 ± 1.3×10^-5. The match was built from
  pole calculations, and it now holds in the waveforms within the uncertainties. After the mass rescaling by
  μ_f = 1.026650 that aligns the two dominant frequencies, the damping rates differ by 2.7×10^-5, relative. The
  relative uncertainty of the record's Q is 4.1×10^-5. This is an agreement within uncertainty, not an exact
  equality of the complex poles.

**At equal mass the pair separates, as GS 0.47 does.** All 87 decided statistics of GS C*–WH 2.005 are RESOLVED, by
at least 53 times their uncertainties.

| Statistic | GS C*–WH 2.005 | GS 0.47–WH 2.005 | GS 0.49–WH 2.005 | GS 0.47–GS C* |
|---|---|---|---|---|
| M_τφ(F) | 0.0260 | 0.0241 | 0.0356 | 0.0185 |
| D_SC(F) | 0.235 | 0.224 | 0.273 | 0.232 |
| M_τφ(R) | 0.0346 | 0.0369 | 0.0275 (UNQUANTIFIED) | 0.0189 |
| M_τφ(L) | 0.2217 | 0.2667 | 0.7047 | 0.1096 |
| D_SC(L) | 0.167 | 0.141 | 0.229 | 0.195 |
| M_SC(L) | 0.380 | 0.404 | 1.256 | 0.502 |
| M_τφ(L), 60 M_⊙ | 0.229 | 0.262 | 0.675 | 0.0915 |

GS 0.49–WH 2.005 is the stored pair of the main results. GS 0.47 and GS 0.49 are the sampled points on either side of
C*.
* **The effect of matching Q.** Moving the GS point from 0.47 to C* changes each tabulated statistic of the pair with
  WH 2.005 by 4.9–18.1 %, in either direction. The late-window M_τφ(L) falls from 0.2667 to 0.2217. At GS 0.49 it is
  0.7047.
* **C* against GS 0.47.** The two GS points, 7.17×10^-3 apart in compactness, are also resolved in all 87
  statistics. The closest margin is in the prompt window at 200 M_⊙, at 42 times its uncertainty. In the late window
  they are closer to each other (M_τφ(L) = 0.1096) than C* is to WH 2.005 (0.2217).

**With the mass fitted: μ = 1, the frequency-aligning ratio and the fit, side by side** (fig8). Every value uses the
same fixed samples of Lu = [190, 398.9] M, the same delay range |τ| ≤ 5 M and a fitted phase. Only μ differs.

| Pair | M_1 (μ = 1) | M_f at μ_f | Change at μ_f | M_fit | μ*, τ* | M_fit below M_1 |
|---|---|---|---|---|---|---|
| GS C*–WH 2.005 | 0.18919 | 0.18914 at μ_f = 1.026650 | −5.3×10^-5 (−0.028 %) | 0.18678 | 1.01985, −2.94 M | 1.27 % |
| GS 0.47–WH 2.005 | 0.23946 | 0.18207 at μ_f = 0.984712 | −0.05739 (−24.0 %) | 0.17160 | 0.95328, −5 M (bound) | 28.3 % |
| GS 0.47–GS C* | 0.092388 | 0.018073 at μ_f = 0.959151 | −0.07431 (−80.4 %) | 0.017962 | 0.95762, −0.91 M | 80.6 % |

μ_f is the ratio of the dominant late frequencies, Re ω_b / Re ω_a. The percentages are of M_1, computed from the
unrounded values. The GS 0.47–WH 2.005 row repeats section 7's fit.

For GS C*–WH 2.005 in full (uncertainties in parentheses, comparison-grid term included and rounded up to two digits;
every M is RESOLVED; a coordinate held at its bound has none):

| Alignment | μ | τ (M) | φ (rad) | M | Bound |
|---|---|---|---|---|---|
| μ = 1 | 1 | −5 (bound) | +2.57702 (1.1×10^-4) | 0.1891893 (7.1×10^-6) | τ at −5 M |
| μ_f | 1.026649747 | −4.4996 (4.0×10^-4) | +0.03217 (8.8×10^-5) | 0.1891362 (7.9×10^-6) | none |
| fit, label 0 | 1.0198522 (4.2×10^-6) | −2.9400 (8.7×10^-4) | +0.02831 (8.0×10^-5) | 0.1867777 (5.1×10^-6) | none |
| label 1 | 1.00114 | −5 (bound) | | 0.1890442 | τ at −5 M |
| label 2 | 1.02195 | +5 (bound) | | 0.1934935 | τ at +5 M |
| label 3 | 0.80456 | +5 (bound) | | 0.4338219 | τ at +5 M |

* The other minima are those of the objective over the whole domain (fig8, left). Their gaps above label 0 are
  0.0022665, 0.0067158 and 0.24704, each RESOLVED (u ≤ 2.0×10^-5).
* At μ = 1 the profile over τ has a second branch at τ = +1.509 M, with M = 0.2058. At μ_f its two branches give
  0.1891 (τ = −4.50 M) and 0.1989 (τ = +4.54 M); the lower is the mark.

* **The mismatch barely changes at the frequency-aligning ratio.** For GS C*–WH 2.005 it goes from 0.18919 at μ = 1
  to 0.18914 at μ_f, a change of −5.3×10^-5, 0.028 % of M_1. Over μ_f's stage-3 band, 1.026646–1.026654, M_f stays
  within 0.189133–0.189139 and the change within −5.0×10^-5 to −5.6×10^-5. Every value is RESOLVED: u ≤ 7.9×10^-6 for
  M_1 and M_f, and u ≤ 1.3×10^-5 for the change, comparison-grid term included. These are minima of one statistic at
  two mass ratios. The change is not a decomposition of the mismatch into a frequency part and a remainder.
* **The lowest mismatch lies near μ_f and only a little lower.**
  * The free fit is 0.186778 ± 5.1×10^-6 at μ* = 1.019852 ± 4.2×10^-6, 0.66 % below μ_f, with an interior delay
    τ* = −2.940 M (INTERIOR_IDENTIFIED). M_f lies 2.36×10^-3 above it (RESOLVED), and M_fit lies 1.27 % below M_1.
  * The objective's lowest minima (fig8, left) lie in one valley near μ = 1: label 0 at μ = 1.0199, label 1 at 1.0011
    (0.18904, τ at −5 M) and label 2 at 1.0219 (0.19349, τ at +5 M). Along the profile over τ (fig8, right) the
    mismatch is nearly flat from μ = 1 to μ_f.
  * The fit is STABLE: label 0 is MATCHED in all 20 rows, its realizations, its seven numerical checks and its three
    comparison-grid levels. Its margin to the second minimum, 2.27×10^-3, is RESOLVED on every level.
  * GS 0.47–WH 2.005 behaves differently. Aligning its frequencies at μ_f = 0.9847 lowers its mismatch by 24.0 %, and
    its fit, 0.1716 at μ* = 0.9533 with the delay at its −5 M bound, lies below GS C*'s 0.1868. Which of the two is
    lower depends on the delay range: with |τ| ≤ 20 M or 50 M, GS C*'s is (0.1199 and 0.1065, against 0.1267 and
    0.1137; descriptive).
* **The question variants** (GS C*–WH 2.005):
  * Window start 180 M: 0.1924 at μ* = 1.0088, with τ at its +5 M bound; start 200 M: 0.1347 at 1.0248. End at
    360 M: 0.1755 at 1.0203. The 5 M Tukey gate: 0.1500 at 1.0126, with τ at its −5 M bound.
  * |τ| ≤ 20 M: 0.1199, at the new bound τ* = −20 M (μ* = 1.0243), 34.4 % below its control on [190, 383.9] M
    (0.1827).
  * |τ| ≤ 50 M: 0.1065 at an interior τ* = −30.0 M and μ* = 1.0326, 37.7 % below its control on [190, 353.9] M
    (0.1710).
  * The delay bound held at the BH prompt peak: 0.1763 at μ* = 1.0152, with τ at its −5 M bound. The other member as
    the reference: 0.1706 at μ = 1.0195 (in this section's convention).
  * μ* stays within 1.0087–1.0327 under every variant, a range that contains μ_f = 1.0266: the questions move the best
    mass ratio by more than its distance from μ_f.
* **The GS–GS pair.** For GS 0.47 against GS C* the fit removes 80.6 % of M_1. It does so at μ* = 0.957620, which
  lies 1.5×10^-3 from their frequency ratio, μ_f = 0.959151. M_f lies 1.1×10^-4 above M_fit, RESOLVED. With the mass
  fitted, these two GS points, whose dominant Q are 8.11 and 11.96, come to 0.0180 of each other, a tenth of GS C*'s
  0.1868 against WH 2.005, with which it shares the dominant Q.
* **Two windows.** The equal-mass M_τφ(L) of the table above, 0.2217, is on L = [190, 500] M and shifts the cut
  segment. The comparator here, M_1 = 0.1892, is on Lu with the delay applied before the cut.

**One observable at a time (equal mass, stage 3's rule; section 11).**

| Observable | Extracting it needs | GS C* | WH 2.005 | GS C*–WH | GS 0.47–WH |
|---|---|---|---|---|---|
| dominant late Q | the matched BH; mass-invariant | 11.9639 | 11.9636 | WITHIN | SEPARATES |
| dominant late Re Mω | the mass, the matched BH | 0.38855 | 0.39890 | SEPARATES | SEPARATES |
| dominant late Im Mω | the mass, the matched BH | −0.016238 | −0.016671 | SEPARATES | SEPARATES |
| prompt residual peak / A_ref | the matched BH; windows in t/M, so the mass | 0.2068 | 0.0048 | UNQUANTIFIED | SEPARATES |
| late residual peak / A_ref | the matched BH; windows in t/M, so the mass | 0.1791 | 0.0754 | SEPARATES | SEPARATES |
| residual onset, t/M | source time, mass, matched BH | 150.66 | 187.53 | SEPARATES | SEPARATES |
| late residual peak time | source time, mass, matched BH | 192.08 | 222.81 | UNQUANTIFIED | UNQUANTIFIED |
| first residual packet, t/M | source time, mass, matched BH | 179.97 | 223.69 | NOT_DECISIVE | NOT_DECISIVE |
| packet spacing / M | the mass, the matched BH | missing | missing | MISSING | MISSING |
| stage-3 class | (model-internal) | TRAPPED_RESONANCE | TRAPPED_RESONANCE | SAME | SAME |

* **What the match removes.** It removes the quality factor's separation, which is what it was built to do, and
  nothing else.
* **The prompt residual peak of GS C* is UNQUANTIFIED.** Its three levels, 0.2068087, 0.2068092 and 0.2068096,
  approach at an observed order of 0.39, below stage 3's floor of 0.694, so they bound nothing (stage 3's ladder
  rule). The comparison is therefore UNQUANTIFIED, not SEPARATES, although WH 2.005's value is 43 times smaller. GS
  0.47's value (0.2054) is quantified, and GS 0.47–WH 2.005 SEPARATES.
* **The amplitude ratios at equal mass.** GS C*'s late value is 2.4 times WH 2.005's; GS 0.47's (0.1807) is 2.4
  times as well. WH 2.005's prompt residual is small because its residual sets on only at 187.5 M (section 2). The
  windows are fixed in t/M from the source time, so these are equal-mass values (section 11).
* **The amplitude ratios after the mass rescaling**, each labelled by its alignment (peaks of |R| over A_ref):

  | Window | GS C* | WH 2.005: equal mass | dilation alone at μ_f | dilation alone at μ* | fitted (μ*, τ*) |
  |---|---|---|---|---|---|
  | prompt (PR) | 0.2068 (UNQUANTIFIED) | 0.0048 (ratio 43) | 0.00066 (313) | 0.00066 (313) | 0.0034 (60) |
  | late (L) | 0.1791 | 0.0754 (2.37) | 0.0754 (2.37) | 0.0754 (2.37) | 0.0754 (2.37) |

  * The late value does not move: the late window, mapped to WH 2.005's clock, still holds WH's late residual peak
    at 222.8 M.
  * The prompt values follow where the mapped window ends. At equal mass WH 2.005's prompt peak lies at the window's
    last sample, 189.98 M, as its residual sets on. The dilation alone ends the mapped window at 185.1 M (μ_f) or
    186.3 M (μ*), and the peak falls to 0.00066; the fitted alignment ends it at 189.2 M.
  * No control term was computed, so these values are descriptive.
* **Packet spacing.** It is missing for GS C*, as for every GS point, and for the corrected WH 2.005, so it compares
  nothing.
* **Late components** (stage 3; listed, not decided).
  * At C*, stage 3 finds the GS pole (0.197 A_ref), a BH-like component (0.030 A_ref) and an unlabelled one at
    Mω = 0.5503 − 0.1705i (0.0068 A_ref, Q = 1.6). GS 0.47 and GS 0.49 show the same three kinds; their unlabelled
    components lie at 0.5631 − 0.2091i (0.0021 A_ref, Q = 1.3) and 0.5004 − 0.0869i (0.070 A_ref, Q = 2.9).
  * WH 2.005 carries its dominant WH-even-2 pole at 0.097 A_ref, about half of GS C*'s, WH-odd-3 (0.063 A_ref,
    Q = 3.9), the BH-like component (0.030 A_ref), the long-lived WH-odd-1 (0.020 A_ref, Q = 115), an unlabelled
    component at 0.5543 − 0.1240i (0.013 A_ref, Q = 2.2) and WH-even-0 (0.0002 A_ref, Q = 1.2×10^4).
* **Method variants.** Across the ten method variants that recompute it, GS C*–WH 2.005's M_τφ(L) stays within
  0.194–0.222 (white_tukey5 lowest). GS 0.47 against WH 2.005 stays within 0.211–0.267.

**What step 4 establishes.** At C* the dominant late poles of GS and WH 2.005 agree within their uncertainties after
the mass rescaling by μ_f = 1.026650 that aligns their frequencies. Under the stated assumptions:
* At equal mass the pair separates in every decided statistic, as GS 0.47 does.
* On Lu with |τ| ≤ 5 M, aligning the dominant frequencies changes the mismatch by −5.3×10^-5, from 0.18919 to
  0.18914, 0.028 % of its μ = 1 value.
* The lowest mismatch, 0.18678 ± 5.1×10^-6, lies at μ* = 1.0199, 0.66 % below μ_f, with an interior delay; it is
  1.27 % below M_1. The three values 0.18919 (μ = 1), 0.18914 (μ_f) and 0.18678 (μ*) are minima of one statistic on
  the same samples, not a decomposition of the mismatch.
* A nonzero late-window mismatch remains under every question variant: 0.106–0.193. That range describes how the
  minimum depends on the question; it is not an uncertainty. The fit's numerical precision is the ± above. The
  mismatch is a numerical mismatch between two E0 responses under the declared scaling assumption, not a detector
  statement.
* With the mass fitted, GS 0.47 and GS C* come to 0.0180 of each other, about a tenth of GS C*'s mismatch with WH
  2.005, although only GS C* and WH 2.005 share the dominant Q.
* After the rescaling, GS C*'s late residual amplitude ratio remains 2.4 times WH 2.005's under every alignment. It
  is descriptive, and because its window is fixed in t/M, its value can move with the mass ratio.

Matching the dominant pole leaves the late-window mismatch of this pair almost where it was: aligning the dominant
frequencies lowers it by 0.028 % of its μ = 1 value, the best mass ratio by 1.3 %, and a mismatch of 0.106–0.193
remains under every question tested. The comparison does not say which parts of the waveform carry that mismatch.

**What remains unresolved.**
* **Detection.** Whether the remaining mismatch separates the pair in detector data is not addressed. No noise or
  detection statement is made; that is stage 6.
* **What carries it.** The remaining mismatch is not decomposed into components here. Stage 3 lists late components
  of WH 2.005 that GS C* lacks (above), but the fit does not attribute the mismatch to them. The window start weighs
  on it: a start of 180 M raises the minimum to 0.192, and one of 200 M lowers it to 0.135.
* **The clock and the delay.** With the delay bound held at the prompt peak the minimum is 0.176. With |τ| ≤ 50 M it
  is 0.106, at τ* = −30.0 M. The shared source time is a declared assumption; the records do not determine it.

**What it does not establish.**
* **One pair.** It is a result for one pair of sampled points. It says nothing about other GS–WH pairs, other WH
  points or any region of parameters. The same steps for the other three WH points follow: WH 2.05, which now forms
  the closest GS–WH pairs (sections 4 and 5), WH 2.0005 and WH 2.02.
* **E0 only.** At C* the source width and the observer were not varied (the record's coverage says
  NOT_MEASURED (E0 only)).
* **One window and one scaling assumption.** The fit uses Lu, |τ| ≤ 5 M and the source-time clock. Section 7 shows
  how the minima change with each.
* **The residual observables need the matched BH waveform.** The amplitude ratios and the onset are measured on the
  residual, so extracting them from data needs that waveform. Their windows are fixed in t/M, so they also need the
  mass (section 11).
* **No noise or detection statement** is made; that is stage 6.

### C*(2.05): the same steps for WH 2.05

The corrected records made WH 2.05 the WH member of the closest GS–WH pairs (sections 4 and 5). Its dominant late
component is the odd pole WH-odd-1, which the throat correction does not change
(`../response-library/docs/JUNCTION.md`), and its Q of 6.95 lies between GS 0.44 (3.46) and GS 0.47 (8.11). The four
steps above were repeated for it with the same code and rules. Each command takes `--target 2.05`, and every rule
above applies with WH 2.05 and its record in place of WH 2.005 and C*'s. The outputs are `results/cstar-wh2.05.json`,
`results/cstar-record-wh2.05/`, `results/cstar_pair-wh2.05.json` and fig9.

Generalizing the code to two targets changed none of C*'s results. Its outputs were regenerated: they differ from the
earlier ones only in the recorded SHA-256 values, times and durations, and the record's catalogue, export and
signature are byte-identical.

### C*(2.05): steps 1 and 2

The numbers in this subsection are read from `results/cstar-wh2.05.json`, which `python -m eco_distinguish cstar
--target 2.05` writes.

* **Target.** Q_T = 6.952852 ± 2.2×10^-6 (COMPLETE): the stage-3 quality factor of WH 2.05's dominant late component,
  the WH-odd-1 pole, Mω = 0.4112973 − 0.0295776i.
* **Result.** C*(2.05) = 0.466345951, with the interval 0.466345943–0.466345960 from the target's uncertainty. The
  library's own WH-odd-1 pole at r0 = 2.05 gives the same value to 2.1×10^-11. The shell lies at a = 2.1443 M.
* **The GS pole at C*(2.05)** is Mω = 0.4117934 − 0.0296133i, with a residual of 9.5×10^-15 and a spread of 4.0×10^-13
  under the library's numerical-setting variants. The mass ratio that matches the frequency, M_WH/M_GS = 0.998795,
  also matches the damping rate, to 7×10^-14. In the convention of section 7 this is μ = 0.9988: at equal mass the two
  dominant poles already differ by only 0.12 %.
* **Q is less steep here.** dQ/dC = 271, and C*(2.05) lies 3.65×10^-3 below GS 0.47. A change of 10^-4 in compactness
  moves Q by 0.027 (0.39 %).
* **Branch identity.**
  * The track runs down from the catalogue's GS 0.47 root, 0.47 → 0.465 in ten steps of 0.0005, ten times finer than
    the library's path. It meets the library's own step at 0.465 to 2.5×10^-15; that path continues to GS 0.44 and
    labels it.
  * Around the tracked root at 0.47, at C*(2.05) and at 0.465, the argument principle counts exactly one zero of the
    Wronskian inside a circle of radius 0.020 in Mω (0.019985 at 0.47, where 0.8 |Im Mω| is the smaller). The smallest
    radius is 17 times the largest step of the track, 1.2×10^-3.
  * Along the track Q falls monotonically from 8.108 to 6.606, so C*(2.05) is the only crossing between 0.465 and
    0.47. At GS 0.44 the library's pole has Q = 3.46.
* **For the E0 record.** The compactness 0.46634595 has Q − Q_T = −3.1×10^-7, well within the target's uncertainty.

**What C*(2.05) does not settle.** At C*(2.05) the dominant poles agree after the mass rescaling, by construction, and
the rescaling is small. That alone decides nothing about the waveforms. At the sampled points the other late
components differ:
* Besides its dominant pole (0.103 A_ref) and a BH-like component (0.030 A_ref), WH 2.05 carries WH-even-2 (Q = 2.2)
  at 0.018 A_ref and the long-lived WH-even-0 (Q = 174) at 0.014 A_ref.
* Besides the GS pole and a BH-like component (0.030 A_ref), stage 3 finds one unlabelled component at GS 0.47
  (0.0021 A_ref, Q = 1.3) and none at GS 0.44. The GS pole carries 0.21 A_ref at GS 0.47 and 0.12 A_ref at GS 0.44.

### C*(2.05): step 3, the E0 record

`python -m eco_distinguish cstar-record --target 2.05` makes the record in the same way as at C*, with its raw runs in
`distinguishability/runs/cstar-wh2.05`. The record is `results/cstar-record-wh2.05/`. Its `build.json` lists the same
seven deviations and names its target.

* **Plan.** Block "CSTAR2" is the library's block B1 with the GS point moved to C*(2.05) = 0.46634595: 53 jobs, of
  which the same 11 run. Their run times add up to 10.2 minutes.
* **Outcome.** The record is ACCEPTED_V1, with no reasons.
  * All four windows are QUANTIFIED_TD_DOMINANT, and the observable is resolved. The error budget is
    6.6×10^-5–1.1×10^-4 of the norm.
  * The observed orders are 2.035 (full window) and 2.023 (late window) for GS and 4.00 for BHGS. Every systematic
    control is covered.
  * The frequency-domain transfer agrees with the time-domain record in every window (VALIDATED_AGAINST_TD), at
    0.81–0.83 of the combined budget.
  * The GS pole, from the library's call `modes.gs_modes(target)` in one step from 0.47, is
    Mω = 0.4117934 − 0.0296133i (VERIFIED_BY_VARIATION, spread 4.0×10^-13). It agrees with
    `results/cstar-wh2.05.json`'s root to 2.5×10^-9. Both reflection arrays are VERIFIED_BY_VARIATION.
  * The record holds 11.1 decay times of the slowest verified pole (33.8 M) after the signal's arrival at 145 M; the
    library's rule needs 314 M of the 520 M record.
  * Stage 3's adapter loads the export with the library's own audit, and its control waveforms from the record's raw
    block root.
* **Validation.** The steps are those validated on GS 0.47 above (`results/cstar-record/rebuild-gs-0.47.json`, which
  serves every target); only the compactness and the block name differ. No library file changes.

### C*(2.05): step 4, the pair at C*(2.05)

`python -m eco_distinguish cstar-pair --target 2.05` writes `results/cstar_pair-wh2.05.json`. It computes everything
listed under step 4 above on GS C*(2.05), GS 0.47 and WH 2.05, with the (μ, τ) map of GS C*(2.05)–WH 2.05 (fig9).
* **The pair order.** C*(2.05) lies below GS 0.47, so their pair is GS C*(2.05)–GS 0.47, with GS C*(2.05) as a.
* **The comparison grid of the six fits.** 156 records are CONVERGED, and one coordinate held at a bound is AT_BOUND:
  the delay of GS 0.47–WH 2.05 in its fit. The bridge exceeds the interpolation part in 55 records, one of them M_fit
  (GS C*(2.05)–GS 0.47, 4.8×10^-13), each at most 0.45 % of its grid term, and the excess is added to it.
* **The record's signature** is stage 3's `analyse_entry`, unchanged, with the record's control waveforms
  (`results/cstar-record-wh2.05/signature.json`).
* **Checks against the main results.** GS 0.47 and WH 2.05, each against the BH and against each other, equal the
  stored pairs at the stored precision (67 records, `consistency`). The profile's refinement of its grid minimum
  reproduces the stored fit exactly.

**The record measures the predicted pole.**
* Stage 3 finds the record's dominant late component at Mω = 0.4117922 − 0.0296124i. Its real part lies 1.2×10^-6 from
  the library pole's, against a combined uncertainty of 1.6×10^-6, and its imaginary part 9.0×10^-7 from it, against
  1.2×10^-6 (CONSISTENT).
* Its quality factor, 6.95304 ± 2.9×10^-4, is WITHIN WH 2.05's 6.952852 ± 2.2×10^-6. After the mass rescaling by
  μ_f = 0.998798 that aligns the two dominant frequencies, the damping rates differ by 2.7×10^-5, relative; the
  relative uncertainty of the record's Q is 4.2×10^-5. This is an agreement within uncertainty, not an exact equality
  of the complex poles.
* μ_f lies 1.2×10^-3 below 1, so at equal mass the two dominant poles differ by only 0.12 %, in frequency and in
  damping. At stage 3's uncertainties both differences SEPARATE.

**At equal mass the pair separates, as GS 0.47 does.** Of the 87 statistics, 86 are decided, and all 86 are RESOLVED,
by at least 154 times their uncertainties. The 87th, D_PA(P) = 0.1545, is UNQUANTIFIED. With only GS C*(2.05)'s record
refined, its three levels give 0.1544828, 0.1544839 and 0.1544847. They approach at an observed order of 0.27, below
stage 3's floor of 0.694, so they bound nothing (stage 3's ladder rule).

| Statistic | GS C*(2.05)–WH 2.05 | GS 0.47–WH 2.05 | GS 0.44–WH 2.05 | GS C*(2.05)–GS 0.47 |
|---|---|---|---|---|
| M_τφ(F) | 0.0157 | 0.0185 | 0.0161 | 0.00256 |
| D_SC(F) | 0.185 | 0.203 | 0.183 | 0.0897 |
| M_τφ(R) | 0.0310 | 0.0330 | 0.0244 | 0.00330 |
| M_τφ(L) | 0.1188 | 0.1284 | 0.2250 | 0.0130 |
| D_SC(L) | 0.0894 | 0.117 | 0.109 | 0.0716 |
| M_SC(L) | 0.119 | 0.189 | 1.088 | 0.0860 |
| M_τφ(L), 60 M_⊙ | 0.167 | 0.181 | 0.218 | 0.0104 |

GS 0.44–WH 2.05 is the stored pair of the main results. GS 0.44 and GS 0.47 are the sampled points on either side of
C*(2.05).
* **The effect of matching Q.** Moving the GS point from 0.47 to C*(2.05) lowers every tabulated statistic of the pair
  with WH 2.05, by 6.0–37.0 %. The late-window M_τφ(L) falls from 0.1284 to 0.1188. At GS 0.44 it is 0.2250.
* **C*(2.05) against GS 0.47.** The two GS points, 3.65×10^-3 apart in compactness, are resolved in all 87 statistics.
  The closest margin is in the prompt window at 200 M_⊙, at 26.9 times its uncertainty. In the late window they are
  much closer to each other (M_τφ(L) = 0.0130) than C*(2.05) is to WH 2.05 (0.1188).

**With the mass fitted: μ = 1, the frequency-aligning ratio and the fit, side by side** (fig9). Every value uses the
same fixed samples of Lu = [190, 398.9] M, the same delay range |τ| ≤ 5 M and a fitted phase. Only μ differs.

| Pair | M_1 (μ = 1) | M_f at μ_f | Change at μ_f | M_fit | μ*, τ* | M_fit below M_1 |
|---|---|---|---|---|---|---|
| GS C*(2.05)–WH 2.05 | 0.084910 | 0.084572 at μ_f = 0.998798 | −3.39×10^-4 (−0.399 %) | 0.083681 | 0.99183, +2.65 M | 1.45 % |
| GS 0.47–WH 2.05 | 0.085170 | 0.083524 at μ_f = 1.015312 | −0.001646 (−1.93 %) | 0.077219 | 1.02085, +5 M (bound) | 9.34 % |
| GS C*(2.05)–GS 0.47 | 0.011018 | 0.0027823 at μ_f = 0.983735 | −0.008236 (−74.7 %) | 0.0027569 | 0.98279, +2.76 M | 75.0 % |

The percentages are of M_1, computed from the unrounded values. The GS 0.47–WH 2.05 row repeats section 7's fit.

For GS C*(2.05)–WH 2.05 in full (uncertainties in parentheses, comparison-grid term included and rounded up to two
digits; every M is RESOLVED; a coordinate held at its bound has none):

| Alignment | μ | τ (M) | φ (rad) | M | Bound |
|---|---|---|---|---|---|
| μ = 1 | 1 | +1.0074 (1.7×10^-4) | −0.40964 (4.0×10^-5) | 0.0849101 (1.9×10^-6) | none |
| μ_f | 0.998798217 | +1.2496 (1.7×10^-4) | −0.40690 (4.0×10^-5) | 0.0845715 (1.7×10^-6) | none |
| fit, label 0 | 0.9918343 (4.8×10^-6) | +2.6511 (8.2×10^-4) | −0.39033 (2.8×10^-5) | 0.0836814 (4.9×10^-7) | none |
| label 1 | 1.01690 | +5 (bound) | | 0.0986765 | τ at +5 M |
| label 2 | 0.99209 | −5 (bound) | | 0.1133256 | τ at −5 M |
| label 3 | 1.05988 | +5 (bound) | | 0.2293187 | τ at +5 M |

* The other minima are those of the objective over the whole domain (fig9, left). Their gaps above label 0 are
  0.014995, 0.029644 and 0.14564, each RESOLVED (u ≤ 1.1×10^-5).
* At μ = 1 the profile over τ has two more branches, both at the delay bound: τ = +5 M (M = 0.1208) and τ = −5 M
  (0.1271). At μ_f the other branch is at τ = −5 M (0.1238); the lower is the mark.

* **The mismatch barely changes at the frequency-aligning ratio.** For GS C*(2.05)–WH 2.05 it goes from 0.084910 at
  μ = 1 to 0.084572 at μ_f, a change of −3.39×10^-4, 0.40 % of M_1. Over μ_f's stage-3 band, 0.998794–0.998802, M_f
  stays within 0.0845705–0.0845725 and the change within −3.37×10^-4 to −3.40×10^-4. Every value is RESOLVED:
  u ≤ 1.9×10^-6 for M_1 and M_f, and u ≤ 2.0×10^-7 for the change, comparison-grid term included. These are minima of
  one statistic at two mass ratios, not a decomposition of the mismatch.
* **The lowest mismatch lies near μ_f and only a little lower.**
  * The free fit is 0.083681 ± 4.9×10^-7 at μ* = 0.991834 ± 4.8×10^-6, 0.70 % below μ_f, with an interior delay
    τ* = +2.651 M (INTERIOR_IDENTIFIED). M_f lies 8.90×10^-4 above it (RESOLVED), and M_fit lies 1.45 % below M_1.
  * The objective's next minima (fig9, left) lie at the delay bounds: label 1 at μ = 1.0169 (0.09868, τ at +5 M),
    label 2 at 0.9921 (0.11333, τ at −5 M) and label 3 at 1.0599 (0.22932, τ at +5 M). Along the profile over τ
    (fig9, right) the mismatch falls steadily from μ = 1 to μ* and rises again below it.
  * The fit is STABLE: label 0 is MATCHED in all 20 rows, its realizations, its seven numerical checks and its three
    comparison-grid levels. Its margin to the second minimum, 0.0150, is RESOLVED on every level.
  * GS 0.47 comes closer to WH 2.05 with the mass fitted. Aligning its frequencies at μ_f = 1.0153 lowers its mismatch
    by 1.93 %, and its fit, 0.07722 at μ* = 1.0208 with the delay at its +5 M bound, lies 9.34 % below its M_1 and
    below GS C*(2.05)'s 0.08368. GS 0.47's minimum is also the lower one under six of the eight question variants. GS
    C*(2.05)'s is lower with |τ| ≤ 50 M (0.0362 against 0.0422) and with WH 2.05 as the reference (0.0860 against
    0.0897; descriptive).
* **The question variants** (GS C*(2.05)–WH 2.05):
  * Window start 180 M: 0.0655 at μ* = 0.9784 (τ* = +4.74 M); start 200 M: 0.0942 at 1.0143, with τ at its +5 M bound.
    End at 360 M: 0.0706 at 0.9916. The 5 M Tukey gate: 0.0775 at 1.0039, with τ at its +5 M bound.
  * |τ| ≤ 20 M: 0.0543, at the new bound τ* = +20 M (μ* = 0.9807), 30.7 % below its control on [190, 383.9] M
    (0.0784).
  * |τ| ≤ 50 M: 0.0362 at an interior τ* = +30.3 M and μ* = 0.9621, 48.2 % below its control on [190, 353.9] M
    (0.0699).
  * The delay bound held at the BH prompt peak leaves the nominal minimum, 0.0837, whose delay is interior. The other
    member as the reference: 0.0860 at μ = 0.9940 (in this section's convention).
  * μ* stays within 0.9620–1.0143 under every variant, a range that contains both μ_f = 0.9988 and μ = 1.
* **The GS–GS pair.** For GS C*(2.05) against GS 0.47 the fit removes 75.0 % of M_1. It does so at μ* = 0.982794,
  which lies 9.4×10^-4 from their frequency ratio, μ_f = 0.983735. M_f lies 2.5×10^-5 above M_fit, RESOLVED. With the
  mass fitted, these two GS points, whose dominant Q are 6.95 and 8.11, come to 0.00276 of each other, about a
  thirtieth of GS C*(2.05)'s 0.0837 against WH 2.05, with which it shares the dominant Q.
* **Two windows.** The equal-mass M_τφ(L) of the table above, 0.1188, is on L = [190, 500] M and shifts the cut
  segment. The comparator here, M_1 = 0.0849, is on Lu with the delay applied before the cut.

**One observable at a time (equal mass, stage 3's rule; section 11).**

| Observable | Extracting it needs | GS C*(2.05) | WH 2.05 | GS C*(2.05)–WH | GS 0.47–WH |
|---|---|---|---|---|---|
| dominant late Q | the matched BH; mass-invariant | 6.95304 | 6.95285 | WITHIN | SEPARATES |
| dominant late Re Mω | the mass, the matched BH | 0.41179 | 0.41130 | SEPARATES | SEPARATES |
| dominant late Im Mω | the mass, the matched BH | −0.029612 | −0.029578 | SEPARATES | SEPARATES |
| prompt residual peak / A_ref | the matched BH; windows in t/M, so the mass | 0.2040 | 0.0552 | SEPARATES | SEPARATES |
| late residual peak / A_ref | the matched BH; windows in t/M, so the mass | 0.1719 | 0.0710 | SEPARATES | SEPARATES |
| residual onset, t/M | source time, mass, matched BH | 148.39 | 157.95 | SEPARATES | SEPARATES |
| late residual peak time | source time, mass, matched BH | 190.05 | 196.84 | UNQUANTIFIED | UNQUANTIFIED |
| first residual packet, t/M | source time, mass, matched BH | 177.87 | 200.23 | NOT_DECISIVE | NOT_DECISIVE |
| packet spacing / M | the mass, the matched BH | missing | missing | MISSING | MISSING |
| stage-3 class | (model-internal) | TRAPPED_RESONANCE | TRAPPED_RESONANCE | SAME | SAME |

* **What the match removes.** It removes the quality factor's separation, which is what it was built to do. At equal
  mass it also brings the dominant frequencies within 0.13 % of each other, but they still SEPARATE, and every other
  quantified observable separates the pair as it does GS 0.47 and WH 2.05.
* **The prompt residual peak is quantified here.** GS C*(2.05)'s, 0.2040, is 3.7 times WH 2.05's. (At C* the same
  comparison was UNQUANTIFIED.)
* **The amplitude ratios at equal mass.** GS C*(2.05)'s late value is 2.4 times WH 2.05's; GS 0.47's (0.1807) is 2.5
  times. The windows are fixed in t/M from the source time, so these are equal-mass values (section 11).
* **The amplitude ratios after the mass rescaling**, each labelled by its alignment (peaks of |R| over A_ref):

  | Window | GS C*(2.05) | WH 2.05: equal mass | dilation alone at μ_f | dilation alone at μ* | fitted (μ*, τ*) |
  |---|---|---|---|---|---|
  | prompt (PR) | 0.2040 | 0.0552 (ratio 3.70) | 0.0552 (3.70) | 0.0552 (3.70) | 0.0552 (3.70) |
  | late (L) | 0.1719 | 0.0710 (2.42) | 0.0710 (2.42) | 0.0710 (2.42) | 0.0710 (2.42) |

  * Neither value moves: μ_f and μ* lie within 0.9 % of 1. The fitted alignment changes WH 2.05's prompt value only in
    the fifth digit, from 0.05521 to 0.05520. For GS 0.47 against WH 2.05, whose μ* is 1.0208, WH 2.05's prompt value
    falls to 0.0429 at μ_f and to 0.0326 at μ*.
  * No control term was computed, so these values are descriptive.
* **Packet spacing** is missing for GS C*(2.05), as for every GS point, and for WH 2.05, so it compares nothing.
* **Late components** (stage 3; listed, not decided).
  * At C*(2.05), stage 3 finds the GS pole (0.205 A_ref), a BH-like component (0.030 A_ref) and an unlabelled one at
    Mω = 0.5673 − 0.2274i (0.0012 A_ref, Q = 1.2). GS 0.47 shows the same three kinds, its unlabelled component at
    0.5631 − 0.2091i (0.0021 A_ref, Q = 1.3); GS 0.44 only the GS pole (0.116 A_ref) and the BH-like component.
  * WH 2.05 carries its dominant WH-odd-1 pole at 0.103 A_ref, half of GS C*(2.05)'s, the BH-like component
    (0.030 A_ref), WH-even-2 at 0.4815 − 0.1097i (0.018 A_ref, Q = 2.2) and the long-lived WH-even-0 at
    0.27959 − 0.00081i (0.014 A_ref, Q = 174). No component of the three GS records has a Q above 8.11.
* **Method variants.** Across the ten method variants that recompute it, GS C*(2.05)–WH 2.05's M_τφ(L) stays within
  0.105–0.119 (end450 lowest). GS 0.47 against WH 2.05 stays within 0.115–0.132.

**What step 4 establishes at C*(2.05).** The dominant late poles of GS C*(2.05) and WH 2.05 agree within their
uncertainties after the mass rescaling by μ_f = 0.998798, and at equal mass they differ by 0.12 %. Under the stated
assumptions:
* At equal mass the pair separates in all 86 decided statistics, as GS 0.47 does in its 87.
* On Lu with |τ| ≤ 5 M, aligning the dominant frequencies changes the mismatch by −3.39×10^-4, from 0.08491 to
  0.08457, 0.40 % of its μ = 1 value.
* The lowest mismatch, 0.083681 ± 4.9×10^-7, lies at μ* = 0.9918, 0.70 % below μ_f, with an interior delay; it is
  1.45 % below M_1. The three values are minima of one statistic on the same samples, not a decomposition of the
  mismatch.
* A nonzero late-window mismatch remains under every question variant: 0.036–0.095. That range describes how the
  minimum depends on the question; it is not an uncertainty.
* With the mass fitted, GS 0.47, whose dominant Q differs from WH 2.05's by 15 %, comes closer to WH 2.05 (0.0772)
  than GS C*(2.05) does, at the nominal setting and under six of the eight question variants. Matching the dominant Q
  did not lower the fitted mismatch.
* With the mass fitted, GS C*(2.05) and GS 0.47 come to 0.0028 of each other, about a thirtieth of GS C*(2.05)'s
  mismatch with WH 2.05.
* GS C*(2.05)'s residual amplitude ratios remain 3.7 (prompt) and 2.4 (late) times WH 2.05's under every alignment.
  They are descriptive, and their windows are fixed in t/M.

**C* and C*(2.05) agree.** At C* and at C*(2.05) the dominant late poles of a GS and a WH response agree within their
uncertainties after the mass rescaling. In both pairs aligning them changes the late-window mismatch by less than
0.5 % of its μ = 1 value, the fitted mismatch stays above that of the neighbouring sampled GS point, GS 0.47, at the
nominal setting, and a mismatch remains under every question tested. The comparison does not say which parts of the
waveforms carry it. (At C*(2.0005) and C*(2.02), below, the first two do not hold.)

**What remains unresolved at C*(2.05).**
* **Detection.** Whether the remaining mismatch separates the pair in detector data is not addressed; that is stage 6.
* **What carries it.** WH 2.05 carries WH-even-2 and the long-lived WH-even-0, which no GS record here has, but the
  fit does not attribute the mismatch to them. The window start weighs on it: a start of 180 M lowers the minimum to
  0.066, and one of 200 M raises it to 0.094.
* **The clock and the delay.** With |τ| ≤ 50 M the minimum is 0.036, at τ* = +30.3 M. The shared source time is a
  declared assumption; the records do not determine it.

### C*(2.0005) and C*(2.02): the same steps for WH 2.0005 and WH 2.02

The GS quality factor also passes the dominant Q of the other two sampled WH points (section 5): WH 2.0005's 6.47 lies
between GS 0.44 (3.46) and GS 0.47 (8.11), and WH 2.02's 18.5 between GS 0.47 and GS 0.49 (48.0). The four steps were
repeated for both with the same code and rules. Each command takes `--target 2.0005` or `--target 2.02`, and every
rule above applies with the target and its record in place of WH 2.005 and C*'s. The outputs are
`results/cstar-wh2.0005.json`, `results/cstar-record-wh2.0005/`, `results/cstar_pair-wh2.0005.json` and fig10, and the
same files for `wh2.02` and fig11. As before, GS 0.47 is compared alongside, and the stored pair of the sampled GS
point on the other side of each matched point is tabulated: GS 0.44–WH 2.0005 and GS 0.49–WH 2.02.

Generalizing the code to four targets changed none of the earlier results. The outputs of C* and C*(2.05) were
regenerated: they differ only in the recorded SHA-256 values, times and durations. Their records' catalogues, exports
and signatures are byte-identical, and so are fig1–fig9.

**A rule added for WH 2.0005** *(declared 2026-12-18, when the gap below was found and before C*(2.0005) was computed;
it changes nothing for the other three targets, whose dominant components are catalogue rows)*. Steps 1 and 2 check C*
against the target's pole in the library's catalogue. WH 2.0005's dominant late component, Mω = 0.4540561 − 0.0351114i
with Q = 6.465931 ± 1.1×10^-4 (COMPLETE), is not one of the four poles that the catalogue lists at r0/M = 2.0005
(WH-even-0, WH-odd-1, WH-even-2 and WH-odd-3, all of lower frequency), so stage 3 leaves it unlabelled. Stage 3's root
check confirms it as a pole of the library's WH condition: CONFIRMED_POLE on a COMPLETE basis, even parity, root
0.45405606620 − 0.03511142425i, VERIFIED_BY_VARIATION (spread 8.7×10^-13). The library's pole census
(`../response-library/results/checks/wh-pole-census.json`), which finds 6 even and 5 odd poles at this radius in
0.05 ≤ Re Mω ≤ 1, −0.6 ≤ Im Mω < 0, lists the same root as its third even pole. The rule:
* A dominant component that the catalogue does not list is accepted as a target only if stage 3's root check is
  CONFIRMED_POLE, with a COMPLETE basis and a VERIFIED_BY_VARIATION root. Otherwise the calculation stops.
* Its root is then solved again from stage 3's root, with the library's own WH condition of that parity
  (`eco_library.modes.wh_residual`, production throat), its solver and its variation rule. The solver must accept the
  root, the variants must verify it, and it must lie within its own spread of stage 3's root; otherwise the
  calculation stops.
* The root solved again serves as the target's library pole. It has no branch label, and it takes the place of the
  catalogue row in the cross-checks of steps 1 and 2.

For WH 2.0005 the root solved again has a residual of 4.1×10^-13 and a spread of 8.9×10^-13, and it lies 5.5×10^-14
from stage 3's root.

### C*(2.0005) and C*(2.02): steps 1 and 2

The numbers are read from `results/cstar-wh2.0005.json` and `results/cstar-wh2.02.json`, which `python -m
eco_distinguish cstar --target 2.0005` and `--target 2.02` write.

| | C*(2.0005) | C*(2.02) |
|---|---|---|
| Target: the dominant late component | the unlisted even pole (above) | WH-odd-1 |
| Its Mω | 0.4540561 − 0.0351114i | 0.3706143 − 0.0100044i |
| Q_T (COMPLETE) | 6.465931 ± 1.1×10^-4 | 18.522580 ± 1.6×10^-5 |
| C* | 0.464414916 | 0.482758112 |
| Interval from Q_T's uncertainty | 0.464414489–0.464415344 | 0.482758102–0.482758121 |
| C* from the library's pole instead differs by | 3.1×10^-9 | 1.3×10^-11 |
| Shell radius a | 2.1532 M | 2.0714 M |
| GS pole at C* | 0.4149648 − 0.0320886i | 0.3710306 − 0.0100156i |
| Its residual; spread under the variants | 1.7×10^-14; 3.9×10^-13 | 2.6×10^-15; 2.9×10^-13 |
| μ_f = M_WH/M_GS; damping matched to | 1.094204; 6×10^-14 | 0.998878; 4×10^-14 |
| Dominant poles apart at equal mass | 9.42 % | 0.112 % |
| dQ/dC; Q change for 10^-4 in compactness | 234; 0.023 (0.36 %) | 1746; 0.17 (0.94 %) |
| C* from GS 0.47 | 5.59×10^-3 below | 1.276×10^-2 above |
| Track in steps of 0.0005 | 0.47 → 0.46, 20 steps | 0.47 → 0.485, 30 steps |
| Q along the track (monotonic) | 8.108 → 5.576 | 8.108 → 23.337 |
| Library path met at; to | 0.465, 0.46; 2.5×10^-15 | 0.475, 0.48, 0.485; 1.1×10^-15 |
| Circle radius at 0.47, C*, track end | 0.019985, 0.020, 0.020 | 0.019985, 0.0080, 0.0062 |
| Smallest radius over largest step | 17 (step 1.2×10^-3) | 2.9 (step 2.2×10^-3) |
| Q − Q_T at the record's compactness | 8.5×10^-7 (at 0.46441492) | −3.4×10^-6 (at 0.48275811) |

* **Branch identity.** Around the tracked root at 0.47, at each C* and at each track end, the argument principle
  counts exactly one zero of the Wronskian inside the circle. Q is monotonic along both tracks, so each C* is the only
  crossing on its track. The library's path continues from the track ends to GS 0.44 (Q = 3.46) and to GS 0.49
  (Q = 48.0) and labels them. Near C*(2.02) the radius is 0.8 |Im Mω|, which keeps the circle below the real axis, and
  the smallest radius is 2.9 times the largest step (6.3 at C*, 17 at C*(2.05) and C*(2.0005)).
* **The interval of C*(2.0005)** is wider than the others because Q_T's uncertainty is larger and Q is less steep. The
  value from the library's pole lies 3.1×10^-9 from C*(2.0005), inside the interval's half-width, 4.3×10^-7.
* **The mass ratios.** Both μ_f lie inside the fitted range μ ∈ [0.8, 1.25] (section 7). At C*(2.0005) the ratio that
  matches the frequency is far from 1: at equal mass the two dominant poles differ by 9.4 %, in frequency and in
  damping.

### C*(2.0005) and C*(2.02): step 3, the E0 records

`python -m eco_distinguish cstar-record --target 2.0005` and `--target 2.02` make the records in the same way as at
C*, with their raw runs in `distinguishability/runs/cstar-wh2.0005` and `cstar-wh2.02`. The records are
`results/cstar-record-wh2.0005/` and `results/cstar-record-wh2.02/`; each `build.json` lists the same seven deviations
and names its target. The steps are those validated on GS 0.47 (`results/cstar-record/rebuild-gs-0.47.json`, which
serves every target). No library file changes.

| | C*(2.0005) | C*(2.02) |
|---|---|---|
| Block: B1 with the GS point moved | "CSTAR3", GS 0.46441492 | "CSTAR4", GS 0.48275811 |
| Jobs run of 53; their run times in all | 11; 11.4 minutes | 11; 12.6 minutes |
| State | ACCEPTED_V1, no reasons | ACCEPTED_V1, no reasons |
| All four windows | QUANTIFIED_TD_DOMINANT | QUANTIFIED_TD_DOMINANT |
| Error budget, of the norm | 6.5×10^-5–1.1×10^-4 | 4.7×10^-5–1.3×10^-4 |
| Observed order: GS full, GS late; BHGS | 2.036, 2.023; 4.00 | 2.017, 2.012; 4.00 |
| Transfer VALIDATED_AGAINST_TD, at most | 0.83 of the combined budget | 0.84 of the combined budget |
| GS pole (VERIFIED_BY_VARIATION): from step 2's root; spread | 7.4×10^-9; 3.9×10^-13 | 7.3×10^-9; 2.9×10^-13 |
| Both reflection arrays | VERIFIED_BY_VARIATION | VERIFIED_BY_VARIATION |
| Slowest verified pole's decay time; held after 145 M | 31.2 M; 12.0 times | 99.8 M; 3.75 times |
| The library's record-length rule needs | 301 M of the 520 M record | 644 M, more than the record |

* Every systematic control is covered. Stage 3's adapter loads each export with the library's own audit, and its
  control waveforms from the record's raw block root.
* **C*(2.02)'s record rings beyond its end.** Its slowest verified pole is the GS pole itself (Q = 18.5), with a decay
  time of 99.8 M, and the library's rule, a record end five decay times after the signal's arrival, asks for 644 M.
  The library then adds "ringing beyond the record end (the record holds 3.8 slowest-pole decay times)" to the entry's
  `not_covered` list and keeps its state, as it does for GS 0.49 (1.3 decay times). WH 2.02's own entry carries "decay
  beyond the record end": its slowest pole, WH-even-0, has a decay time of 8.9×10^3 M. The windows compared end at
  500 M, inside the record, so the note concerns what the record does not show, not the values compared.

### C*(2.0005): step 4, the pair at C*(2.0005)

`python -m eco_distinguish cstar-pair --target 2.0005` writes `results/cstar_pair-wh2.0005.json`. It computes
everything listed under step 4 above on GS C*(2.0005), GS 0.47 and WH 2.0005, with the (μ, τ) map of GS C*(2.0005)–WH
2.0005 (fig10). C*(2.0005) lies below GS 0.47, so their pair is GS C*(2.0005)–GS 0.47, with GS C*(2.0005) as a.
* **The comparison grid of the six fits.** 142 records are CONVERGED, and 11 coordinates held at a bound are AT_BOUND,
  all delays: the fitted delay of WH 2.0005–BH, and in GS C*(2.0005)–WH 2.0005 and GS 0.47–WH 2.0005 the delays at
  μ = 1, at μ_f and its band, and of the fit. The bridge exceeds the interpolation part in 34 records, one of them
  M_fit (GS C*(2.0005)–GS 0.47, 7.7×10^-13), each at most 0.43 % of its grid term, and the excess is added to it.
* **Checks.** The record's signature is stage 3's `analyse_entry`, unchanged, with the record's control waveforms. GS
  0.47 and WH 2.0005, each against the BH and against each other, equal the stored pairs at the stored precision (67
  records, `consistency`).

**The record measures the predicted pole.** Stage 3 finds the record's dominant late component at
Mω = 0.4149636 − 0.0320876i, CONSISTENT with the library pole: its real part lies 1.2×10^-6 from it, against a
combined uncertainty of 1.5×10^-6, and its imaginary part 9.5×10^-7, against 1.2×10^-6. Its quality factor,
6.46611 ± 2.7×10^-4, is WITHIN WH 2.0005's 6.465931 ± 1.1×10^-4. After the mass rescaling by μ_f = 1.094207 the
damping rates differ by 2.7×10^-5, relative; the relative uncertainty of the record's Q is 4.1×10^-5. At equal mass
the dominant poles differ by 9.4 %, in frequency and in damping, and both differences SEPARATE.

**At equal mass the pair separates, as GS 0.47 does.** Of the 87 statistics, 86 are decided, and all 86 are RESOLVED,
by at least 185 times their uncertainties. The 87th, M_τφ(R) = 0.0378, is UNQUANTIFIED. Its refinement levels,
0.0377816, 0.0377815 and 0.0377813, approach at an observed order of 0.55, below stage 3's floor of 0.694, so they
bound nothing (stage 3's ladder rule). GS 0.47 is resolved from WH 2.0005 in all 87.

| Statistic | GS C*(2.0005)–WH 2.0005 | GS 0.47–WH 2.0005 | GS 0.44–WH 2.0005 | GS C*(2.0005)–GS 0.47 |
|---|---|---|---|---|
| M_τφ(F) | 0.0319 | 0.0341 | 0.0191 | 0.00528 |
| D_SC(F) | 0.259 | 0.266 | 0.201 | 0.128 |
| M_τφ(R) | 0.0378 (UNQUANTIFIED) | 0.0371 | 0.0302 | 0.00714 |
| M_τφ(L) | 0.6781 | 0.5669 | 0.9123 | 0.0261 |
| D_SC(L) | 0.188 | 0.201 | 0.118 | 0.101 |
| M_SC(L) | 1.164 | 0.992 | 1.058 (UNQUANTIFIED) | 0.180 |
| M_τφ(L), 60 M_⊙ | 0.651 | 0.521 | 0.891 | 0.0205 |

GS 0.44–WH 2.0005 is the stored pair of the main results. GS 0.44 and GS 0.47 are the sampled points on either side of
C*(2.0005).
* **The effect of matching Q at a 9.4 % frequency offset.** Moving the GS point from 0.47 to C*(2.0005) lowers
  M_τφ(F), D_SC(F) and D_SC(L) by 6.2 %, 2.6 % and 6.4 %, and raises the late-window shape statistics: M_τφ(L) from
  0.5669 to 0.6781 (+19.6 %), M_SC(L) by 17.3 % and M_τφ(L) at 60 M_⊙ by 25.0 %. M_τφ(R) of the matched pair is
  UNQUANTIFIED.
* **C*(2.0005) against GS 0.47.** The two GS points, 5.59×10^-3 apart in compactness, are resolved in all 87
  statistics, the closest margin at 42.7 times its uncertainty. In the late window they are 26 times closer to each
  other (M_τφ(L) = 0.0261) than C*(2.0005) is to WH 2.0005.

**With the mass fitted** (fig10). As above, every value uses the same fixed samples of Lu = [190, 398.9] M, the delay
range |τ| ≤ 5 M and a fitted phase; only μ differs.

| Pair | M_1 (μ = 1) | M_f at μ_f | Change at μ_f | M_fit | μ*, τ* | M_fit below M_1 |
|---|---|---|---|---|---|---|
| GS C*(2.0005)–WH 2.0005 | 0.66334 | 0.52644 at μ_f = 1.094207 | −20.6 % | 0.27881 | 0.87570, −5 M (bound) | 58.0 % |
| GS 0.47–WH 2.0005 | 0.54599 | 0.36375 at μ_f = 1.120864 | −33.4 % | 0.32366 | 0.91174, −5 M (bound) | 40.7 % |
| GS C*(2.0005)–GS 0.47 | 0.022231 | 0.0060535 at μ_f = 0.976217 | −72.8 % | 0.0060086 | 0.97493, +4.00 M | 73.0 % |

The percentages are of M_1, computed from the unrounded values. In both GS–WH rows the delay is at its −5 M bound at
μ = 1 and at its +5 M bound at μ_f. For GS C*(2.0005)–WH 2.0005 in full (uncertainties in parentheses, comparison-grid
term included and rounded up to two digits; every M is RESOLVED; a coordinate held at its bound has none):

| Alignment | μ | τ (M) | φ (rad) | M | Bound |
|---|---|---|---|---|---|
| μ = 1 | 1 | −5 (bound) | −0.39345 (1.2×10^-4) | 0.663342 (1.8×10^-5) | τ at −5 M |
| μ_f | 1.094207083 | +5 (bound) | −2.10175 (1.1×10^-4) | 0.526442 (1.5×10^-5) | τ at +5 M |
| fit, label 0 | 0.8756992 (1.1×10^-6) | −5 (bound) | −0.68033 (9.8×10^-5) | 0.278814 (1.3×10^-5) | τ at −5 M |
| label 1 | 0.90068 | −5 (bound) | | 0.279347 | τ at −5 M |
| label 2 | 0.84948 | −5 (bound) | | 0.321458 | τ at −5 M |
| label 3 | 0.80053 | +5 (bound) | | 0.355068 | τ at +5 M |

* **Aligning the dominant frequencies lowers the mismatch by a fifth.** It goes from 0.66334 at μ = 1 to 0.52644 at
  μ_f, a change of −0.13690, 20.6 % of M_1, with the delay at a bound at both. Over μ_f's stage-3 band,
  1.094202–1.094212, M_f stays within 0.526427–0.526457 and the change within −0.13688 to −0.13692. Every value is
  RESOLVED: u ≤ 1.8×10^-5 for M_1 and M_f, and u ≤ 3.3×10^-5 for the change, comparison-grid term included.
* **The lowest mismatch lies far from μ_f.** The free fit is 0.27881 ± 1.3×10^-5 at μ* = 0.8756992 ± 1.1×10^-6, 20.0 %
  below μ_f, with its delay at the −5 M bound (location BOUNDARY): τ* is a constraint of the question, not a
  determined value. M_fit lies 58.0 % below M_1.
* **A shallow valley along the delay bound.** Label 1, at μ = 0.9007 and also at the −5 M bound, lies only 5.3×10^-4
  above label 0 (RESOLVED, u ≤ 4.9×10^-6). Along the profile over τ (fig10, right) the mismatch varies by at most
  2.1 % over μ = 0.87–0.91. The fit is STABLE: label 0 is MATCHED in all 21 rows of its check, and its margin to label
  1 is RESOLVED.
* **C*(2.0005) comes closer to WH 2.0005 than GS 0.47 does.** GS 0.47 against WH 2.0005 reaches 0.32366 at
  μ* = 0.9117, also with its delay at the −5 M bound; C*(2.0005)'s minimum is 13.9 % lower. It is also the lower one
  under five of the eight question variants (window start 180 M and 200 M, end at 360 M, the Tukey gate and
  |τ| ≤ 20 M).
* **The question variants** (GS C*(2.0005)–WH 2.0005):
  * Window start 180 M: 0.291 at μ* = 1.0743 (τ* = +4.38 M). Start 200 M: 0.184 at 0.9238; end at 360 M: 0.257 at
    0.8998; the 5 M Tukey gate: 0.253 at 0.8952, all three with τ at its −5 M bound.
  * |τ| ≤ 20 M: 0.156, at the new bound τ* = −20 M (μ* = 0.9330), 43.0 % below its control on [190, 383.9] M (0.274).
  * |τ| ≤ 50 M: 0.115 at an interior τ* = −29.4 M and μ* = 0.9423, 54.4 % below its control on [190, 353.9] M (0.253).
  * The delay bound held at the BH prompt peak: 0.473 at μ* = 0.9177, with τ at its −5 M bound. The other member as
    the reference: 0.493 at μ = 0.8986 (in this section's convention), with τ at its bound.
  * μ* stays within 0.8952–1.0744 under every variant, a range that contains μ = 1 but not μ_f = 1.0942.
* **The GS–GS pair.** For GS C*(2.0005) against GS 0.47 the fit removes 73.0 % of M_1. It does so at μ* = 0.974929,
  1.3×10^-3 from their frequency ratio, μ_f = 0.976217, with an interior delay. C*(2.0005)'s fitted mismatch with WH
  2.0005 is 46 times theirs, 0.0060086.
* **Two windows.** As at C*(2.05), the equal-mass M_τφ(L) of the table above, 0.6781, is on L = [190, 500] M and
  shifts the cut segment; M_1 = 0.6633 is on Lu with the delay applied before the cut.

**One observable at a time (equal mass, stage 3's rule; section 11).**

| Observable | GS C*(2.0005) | WH 2.0005 | GS C*(2.0005)–WH | GS 0.47–WH |
|---|---|---|---|---|
| dominant late Q | 6.46611 | 6.46593 | WITHIN | SEPARATES |
| dominant late Re Mω | 0.41496 | 0.45406 | SEPARATES | SEPARATES |
| dominant late Im Mω | −0.032088 | −0.035111 | SEPARATES | SEPARATES |
| prompt residual peak / A_ref | 0.2032 | 1.04×10^-4 | SEPARATES | SEPARATES |
| late residual peak / A_ref | 0.1606 | 0.0750 | SEPARATES | SEPARATES |
| residual onset, t/M | 148.06 | 205.04 | SEPARATES | SEPARATES |
| late residual peak time | 190.05 | 241.22 | UNQUANTIFIED | UNQUANTIFIED |
| first residual packet, t/M | 177.45 | 241.79 | NOT_DECISIVE | NOT_DECISIVE |
| packet spacing / M | missing | 84.82 | MISSING | MISSING |
| stage-3 class | INCONCLUSIVE | TRAPPED_RESONANCE | DIFFERENT | SAME |

What each observable needs in order to be extracted is listed in the C*(2.05) table above.
* **What the match removes.** The quality factor's separation, and nothing else: every other quantified observable
  separates the pair, as it separates GS 0.47 and WH 2.0005.
* **The class differs only through an undecided criterion.** Stage 3 leaves GS C*(2.0005)'s class INCONCLUSIVE because
  one criterion of TRAPPED_RESONANCE is NOT_RUN: that cavity poles carry at least half of the stable oscillatory
  amplitude at 190 M. The share is 0.869, but a refinement ladder of that amplitude is UNQUANTIFIED, so the criterion
  is not decided. Every other required criterion passes, and stage 3 lists this one as the criterion that would
  upgrade the class to TRAPPED_RESONANCE, the class of WH 2.0005 and of the other three matched records. DIFFERENT
  therefore records an undecided criterion, not a measured difference.
* **The amplitude ratios.** At equal mass GS C*(2.0005)'s prompt residual peak is about 1950 times WH 2.0005's, whose
  residual sets on at 205 M, and its late one 2.14 times. After the rescaling WH 2.0005's prompt value is 3.7×10^-6 at
  μ_f (dilation alone), 0.0207 at μ* and 0.0224 at the fitted (μ*, τ*); its late value is 0.0750 at μ_f. At μ*, with
  or without the fitted delay, the late window mapped to WH 2.0005's clock ends past its usable record (504.9 M), so
  those two values are not computed (never extrapolated). No control term was computed, so these values are
  descriptive.
* **Packet spacing** is missing for GS C*(2.0005), as for every GS point; WH 2.0005's is 84.82 M. It compares nothing.
* **Late components** (stage 3; listed, not decided).
  * At C*(2.0005), stage 3 finds the GS pole (0.201 A_ref), a BH-like component (0.030 A_ref) and an unlabelled one at
    Mω = 0.5690 − 0.2366i (0.00092 A_ref, Q = 1.2).
  * WH 2.0005 carries its dominant pole at 0.093 A_ref, less than half of GS C*(2.0005)'s, and several others of
    comparable size: WH-odd-3 (Q = 18.5) at 0.078 A_ref, an unlabelled component at 0.5233 − 0.0715i (Q = 3.66) at
    0.050, the BH-like one (0.030), an unlabelled one at 0.5982 − 0.1120i (Q = 2.67) at 0.019 and WH-even-2 (Q = 120)
    at 0.019, with WH-odd-1 (0.0010) and WH-even-0 (7×10^-6) much smaller. The two unlabelled components lie 3.5×10^-7
    and 2.2×10^-5 from census poles, of odd and of even parity.
* **Method variants.** Across the ten method variants that recompute it, GS C*(2.0005)–WH 2.0005's M_τφ(L) stays
  within 0.300–0.679 (shift50 lowest). GS 0.47 against WH 2.0005 stays within 0.238–0.568.

**What step 4 establishes at C*(2.0005).** The dominant late poles of GS C*(2.0005) and WH 2.0005 agree within their
uncertainties after the mass rescaling by μ_f = 1.094207; at equal mass they differ by 9.4 %. Under the stated
assumptions:
* At equal mass the pair separates in all 86 decided statistics, as GS 0.47 does in its 87.
* On Lu with |τ| ≤ 5 M, aligning the dominant frequencies lowers the mismatch from 0.6633 to 0.5264, by 20.6 % of its
  μ = 1 value.
* The lowest mismatch, 0.27881 ± 1.3×10^-5, lies at μ* = 0.8757, 20.0 % below μ_f, with its delay at the −5 M bound;
  it is 58.0 % below M_1. The mismatch is lowest away from the frequency-aligning ratio.
* A nonzero late-window mismatch remains under every question variant: 0.115–0.494. That range describes how the
  minimum depends on the question; it is not an uncertainty.
* With the mass fitted, GS C*(2.0005) comes closer to WH 2.0005 than GS 0.47 does (0.279 against 0.324), at the
  nominal setting and under five of the eight question variants.
* WH 2.0005's late window carries several components of comparable size besides its dominant pole; the fit does not
  attribute the remaining mismatch to any of them.

### C*(2.02): step 4, the pair at C*(2.02)

`python -m eco_distinguish cstar-pair --target 2.02` writes `results/cstar_pair-wh2.02.json`, with the (μ, τ) map of
GS C*(2.02)–WH 2.02 (fig11). C*(2.02) lies above GS 0.47, so their pair is GS 0.47–GS C*(2.02), with GS 0.47 as a.
* **The comparison grid of the six fits.** 143 records are CONVERGED, and 7 coordinates held at a bound are AT_BOUND,
  all delays: the delays at μ = 1 of GS C*(2.02)–BH, WH 2.02–BH, GS 0.47–WH 2.02 and GS C*(2.02)–WH 2.02, and of the
  last at μ_f and its band. The bridge exceeds the interpolation part in 37 records, one of them M_fit (GS 0.47–GS
  C*(2.02), 3.8×10^-14), each at most 0.029 % of its grid term, and the excess is added to it.
* **Checks.** As at C*(2.0005); the stored pairs are reproduced (67 records).

**The record measures the predicted pole.** Stage 3 finds the record's dominant late component at
Mω = 0.3710296 − 0.0100153i, CONSISTENT with the library pole: 1.0×10^-6 from it in the real part, against a combined
uncertainty of 1.4×10^-6, and 2.9×10^-7 in the imaginary part, against 3.7×10^-7. Its quality factor,
18.52306 ± 7.5×10^-4, is WITHIN WH 2.02's 18.522580 ± 1.6×10^-5. After the mass rescaling by μ_f = 0.998881 the
damping rates differ by 2.6×10^-5, relative; the relative uncertainty of the record's Q is 4.1×10^-5. At equal mass
the dominant poles differ by 0.11 %, and both differences SEPARATE.

**At equal mass the pair separates, as GS 0.47 does.** Of the 87 statistics, 86 are decided, and all 86 are RESOLVED,
by at least 18.9 times their uncertainties. The 87th, D_SC(P) at 100 M_⊙, 8.63×10^-6, is UNQUANTIFIED. Its refinement
levels, 8.62368×10^-6, 8.62603×10^-6 and 8.62780×10^-6, approach at an observed order of 0.41, below stage 3's floor
of 0.694. GS 0.47 is resolved from WH 2.02 in all 87.

| Statistic | GS C*(2.02)–WH 2.02 | GS 0.47–WH 2.02 | GS 0.49–WH 2.02 | GS 0.47–GS C*(2.02) |
|---|---|---|---|---|
| M_τφ(F) | 0.0193 | 0.0431 | 0.0345 | 0.0621 |
| D_SC(F) | 0.201 | 0.299 | 0.268 | 0.388 |
| M_τφ(R) | 0.0307 | 0.0375 | 0.0260 | 0.0654 |
| M_τφ(L) | 0.0400 | 0.3359 | 0.7350 | 0.3976 |
| D_SC(L) | 0.128 | 0.242 | 0.225 | 0.311 |
| M_SC(L) | 0.0688 | 1.483 | 1.194 | 1.246 |
| M_τφ(L), 60 M_⊙ | 0.0243 | 0.291 | 0.710 | 0.321 |

GS 0.49–WH 2.02 is the stored pair of the main results. GS 0.47 and GS 0.49 are the sampled points on either side of
C*(2.02).
* **The effect of matching Q.** Moving the GS point from 0.47 to C*(2.02) lowers every tabulated statistic of the pair
  with WH 2.02, by 18.0–95.4 %. The late-window M_τφ(L) falls from 0.3359 to 0.0400, by a factor of 8.4. At GS 0.49 it
  is 0.7350.
* **C*(2.02) against GS 0.47.** The two GS points, 1.276×10^-2 apart in compactness, are resolved in 86 of 87
  statistics, the closest margin at 61.1 times its uncertainty; the 87th, M_PA(L) at 30 M_⊙, is UNQUANTIFIED. In the
  late window C*(2.02) is about ten times closer to WH 2.02 (M_τφ(L) = 0.0400) than to GS 0.47 (0.3976).

**With the mass fitted** (fig11), on the same samples of Lu with |τ| ≤ 5 M:

| Pair | M_1 (μ = 1) | M_f at μ_f | Change at μ_f | M_fit | μ*, τ* | M_fit below M_1 |
|---|---|---|---|---|---|---|
| GS C*(2.02)–WH 2.02 | 0.048720 | 0.050384 at μ_f = 0.998881 | +3.42 % | 0.042298 | 1.00762, −4.76 M | 13.2 % |
| GS 0.47–WH 2.02 | 0.31382 | 0.066752 at μ_f = 0.914883 | −78.7 % | 0.065791 | 0.91870, −3.26 M | 79.0 % |
| GS 0.47–GS C*(2.02) | 0.33036 | 0.074367 at μ_f = 0.915909 | −77.5 % | 0.074103 | 0.91392, −1.64 M | 77.6 % |

The percentages are of M_1, computed from the unrounded values. For GS C*(2.02)–WH 2.02 in full (as above):

| Alignment | μ | τ (M) | φ (rad) | M | Bound |
|---|---|---|---|---|---|
| μ = 1 | 1 | −5 (bound) | +1.68351 (1.2×10^-4) | 0.0487200 (6.5×10^-6) | τ at −5 M |
| μ_f | 0.998880749 | −5 (bound) | +1.78643 (1.2×10^-4) | 0.0503838 (7.4×10^-6) | τ at −5 M |
| fit, label 0 | 1.0076170 (3.6×10^-6) | −4.7612 (1.1×10^-3) | +0.90477 (3.3×10^-4) | 0.0422976 (2.4×10^-6) | none |
| label 1 | 1.19432 | +5 (bound) | | 0.463682 | τ at +5 M |
| label 2 | 1.20791 | −5 (bound) | | 0.483456 | τ at −5 M |
| label 3 | 0.91175 | −5 (bound) | | 0.513625 | τ at −5 M |

* At μ = 1 and at μ_f the profile over τ has a second branch with an interior delay: τ = −2.97 M (M = 0.048741,
  2.1×10^-5 above the mark) and τ = −2.69 M (0.050788). The lower, at the bound, is the mark.
* **Aligning the dominant frequencies raises the mismatch a little.** It goes from 0.048720 at μ = 1 to 0.050384 at
  μ_f, with the delay at its −5 M bound at both: M_1 − M_f = −1.664×10^-3 (u = 9.4×10^-7), 3.42 % of M_1. As a
  reduction it is therefore UNRESOLVED; the rise is 1.8×10^3 times its uncertainty. Over μ_f's stage-3 band,
  0.998877–0.998885, M_f stays within 0.0503784–0.0503893 and the change within +1.658×10^-3 to +1.670×10^-3. M_1 and
  M_f are RESOLVED, with u ≤ 7.4×10^-6, comparison-grid term included.
* **The lowest mismatch lies near μ_f, 13 % below M_1.** The free fit is 0.042298 ± 2.4×10^-6 at
  μ* = 1.0076170 ± 3.6×10^-6, 0.87 % above μ_f, with an interior delay τ* = −4.761 M (INTERIOR_IDENTIFIED). It is
  STABLE: label 0 is MATCHED in all 20 rows of its check, and the next minimum lies 0.421 above it, at the delay bound
  and μ = 1.194.
* **C*(2.02) comes closer to WH 2.02 than GS 0.47 does.** GS 0.47 against WH 2.02 reaches 0.065791 at μ* = 0.9187 with
  an interior delay, after its frequency alignment has already removed 78.7 % of its M_1. C*(2.02)'s minimum is 35.7 %
  lower, and it is the lower one under seven of the eight question variants (not with the window starting at 180 M:
  0.102 against 0.097).
* **The question variants** (GS C*(2.02)–WH 2.02):
  * Window start 180 M: 0.102 at μ* = 0.9970, with τ at its −5 M bound. Start 200 M: 0.0160 at 1.0058 (τ* = −2.07 M).
    End at 360 M: 0.0415 at 1.0091 and the 5 M Tukey gate: 0.0306 at 1.0018, both with τ at its −5 M bound.
  * |τ| ≤ 20 M: 0.0116 at an interior τ* = −18.7 M (μ* = 1.0038), 72.0 % below its control on [190, 383.9] M (0.0416).
  * |τ| ≤ 50 M: 0.00355 at an interior τ* = −41.7 M and μ* = 0.9977, 91.5 % below its control on [190, 353.9] M
    (0.0415).
  * The delay bound held at the BH prompt peak leaves the nominal minimum, 0.0423, whose delay is interior. The other
    member as the reference: 0.0411 at μ = 1.0071 (in this section's convention), with τ at its bound.
  * μ* stays within 0.9969–1.0091 under every variant, a range that contains both μ_f = 0.9989 and μ = 1.
* **The GS–GS pair.** GS 0.47 and GS C*(2.02), whose dominant Q are 8.11 and 18.52, come to 0.074103 of each other at
  μ* = 0.913922, 2.0×10^-3 from their frequency ratio, μ_f = 0.915909, with an interior delay. That is 1.75 times
  C*(2.02)'s fitted mismatch with WH 2.02: unlike C* and C*(2.05), C*(2.02) is closer to its WH point than to GS 0.47
  with the mass fitted.
* **Two windows.** The equal-mass M_τφ(L) of the table above, 0.0400, is on L = [190, 500] M; M_1 = 0.0487 is on Lu
  with the delay applied before the cut.

**One observable at a time (equal mass, stage 3's rule; section 11).**

| Observable | GS C*(2.02) | WH 2.02 | GS C*(2.02)–WH | GS 0.47–WH |
|---|---|---|---|---|
| dominant late Q | 18.52306 | 18.52258 | WITHIN | SEPARATES |
| dominant late Re Mω | 0.37103 | 0.37061 | SEPARATES | SEPARATES |
| dominant late Im Mω | −0.010015 | −0.010004 | SEPARATES | SEPARATES |
| prompt residual peak / A_ref | 0.2061 | 0.0210 | UNQUANTIFIED | SEPARATES |
| late residual peak / A_ref | 0.1658 | 0.0719 | SEPARATES | SEPARATES |
| residual onset, t/M | 152.30 | 166.38 | SEPARATES | SEPARATES |
| late residual peak time | 193.83 | 211.75 | UNQUANTIFIED | UNQUANTIFIED |
| first residual packet, t/M | 181.04 | 212.09 | NOT_DECISIVE | NOT_DECISIVE |
| packet spacing / M | missing | missing | MISSING | MISSING |
| stage-3 class | TRAPPED_RESONANCE | TRAPPED_RESONANCE | SAME | SAME |

* **What the match removes.** The quality factor's separation. At equal mass it also brings the dominant frequencies
  to 0.11 % of each other, but they still SEPARATE, as does every other quantified observable.
* **The prompt residual peak of GS C*(2.02) is UNQUANTIFIED,** as at C*: its levels, 0.2061479, 0.2061488 and
  0.2061493, approach at an observed order of 0.68, below stage 3's floor of 0.694. WH 2.02's value is 9.8 times
  smaller.
* **The amplitude ratios.** GS C*(2.02)'s late value is 2.31 times WH 2.02's at equal mass and under every alignment,
  since μ_f and μ* lie within 0.8 % of 1; its prompt value is 9.8 times WH 2.02's (0.0210, or 0.0212 at the fitted
  alignment). These values are descriptive.
* **Late components** (stage 3; listed, not decided).
  * At C*(2.02), stage 3 finds the GS pole (0.163 A_ref), a BH-like component (0.030 A_ref) and an unlabelled one at
    Mω = 0.5343 − 0.1369i (0.018 A_ref, Q = 1.95).
  * WH 2.02 carries its dominant WH-odd-1 pole at 0.082 A_ref, half of GS C*(2.02)'s, WH-even-2 at 0.4522 − 0.0561i
    (Q = 4.03) at 0.069 A_ref, the BH-like component (0.030), WH-odd-3 (Q = 1.88) at 0.0078 and the long-lived
    WH-even-0 (Q = 1.0×10^3) at 0.0024.
* **Method variants.** Across the ten method variants GS C*(2.02)–WH 2.02's M_τφ(L) stays within 0.0261–0.0401
  (white_tukey5 lowest). GS 0.47 against WH 2.02 stays within 0.285–0.337.

**What step 4 establishes at C*(2.02).** The dominant late poles of GS C*(2.02) and WH 2.02 agree within their
uncertainties after the mass rescaling by μ_f = 0.998881, and at equal mass they differ by 0.11 %. Under the stated
assumptions:
* At equal mass the pair separates in all 86 decided statistics, as GS 0.47 does in its 87.
* On Lu with |τ| ≤ 5 M, aligning the dominant frequencies raises the mismatch from 0.04872 to 0.05038, by 3.4 % of its
  μ = 1 value.
* The lowest mismatch, 0.042298 ± 2.4×10^-6, lies at μ* = 1.0076, with an interior delay, 13.2 % below M_1.
* A nonzero late-window mismatch remains under every question variant: 0.0035–0.103. That range describes how the
  minimum depends on the question; it is not an uncertainty. Its lowest value needs a delay of −41.7 M; the shared
  source time is a declared assumption, and the records do not determine it.
* With the mass fitted, GS C*(2.02) comes closer to WH 2.02 than GS 0.47 does (0.0423 against 0.0658), at the nominal
  setting and under seven of the eight question variants. It is also closer to WH 2.02 than to GS 0.47 (0.0741).
* WH 2.02's late window carries WH-even-2 at 0.85 times the amplitude of its dominant pole; no GS record here has a
  comparable second component. The fit does not attribute the remaining mismatch to it.

### The four matched points

Each sampled WH point now has its matched GS point. The numbers below are those of the subsections above; the parity
of a WH pole is the library's reflection parity at the throat (`../response-library/docs/JUNCTION.md`, section 6).

| WH target | Its dominant pole | Q_T | C* | μ_f (step 2) | Poles apart at equal mass |
|---|---|---|---|---|---|
| WH 2.0005 | unlisted, even | 6.465931 | 0.46441492 | 1.094204 | 9.42 % |
| WH 2.005 | WH-even-2 | 11.963600 | 0.47716923 | 1.026647 | 2.66 % |
| WH 2.02 | WH-odd-1 | 18.522580 | 0.48275811 | 0.998878 | 0.112 % |
| WH 2.05 | WH-odd-1 | 6.952852 | 0.46634595 | 0.998795 | 0.120 % |

| WH target | M_τφ(L) at equal mass: matched GS, GS 0.47 | M_1 | M_f | M_fit (μ*) | GS 0.47's M_fit |
|---|---|---|---|---|---|
| WH 2.0005 | 0.678, 0.567 | 0.66334 | 0.52644 | 0.27881 (0.8757; τ at its bound) | 0.32366 |
| WH 2.005 | 0.222, 0.267 | 0.18919 | 0.18914 | 0.18678 (1.0199) | 0.17160 |
| WH 2.02 | 0.0400, 0.336 | 0.048720 | 0.050384 | 0.042298 (1.0076) | 0.065791 |
| WH 2.05 | 0.119, 0.128 | 0.084910 | 0.084572 | 0.083681 (0.9918) | 0.077219 |

* **Common to all four.** The dominant late poles agree within their uncertainties after the mass rescaling (Q
  WITHIN), and at equal mass each pair separates in all of its decided statistics (86 or 87 of 87). With the mass
  fitted, a nonzero late-window mismatch remains under every question tested: across the four pairs and their variants
  the minimum lies between 0.0035 and 0.494.
* **At equal mass the frequencies nearly coincide only for the two odd WH poles.** For WH-odd-1 at r0/M = 2.02 and
  2.05, the GS pole with the same Q differs in frequency from the WH pole by 0.11 % and 0.12 % at equal mass; for the
  two even poles, at 2.005 and 2.0005, by 2.7 % and 9.4 %. This is an observation at four points. In the library the
  odd WH solutions vanish at the throat, Ψ(0) = 0, and the even ones obey Ψ′(0+) = (Λ/2) Ψ(0); whether this explains
  the pattern was not tested. At pole level it follows WH-odd-1, not the parity (next subsection), so the parity
  of the throat condition alone does not explain it.
* **Aligning the dominant frequencies lowers the mismatch substantially only at WH 2.0005.** At μ_f the mismatch
  changes by −20.6 %, −0.028 %, +3.42 % and −0.40 % of its μ = 1 value (WH 2.0005, 2.005, 2.02 and 2.05). At the three
  targets whose μ_f lies within 3 % of 1, the fit lies 0.66 %, 0.87 % and 0.70 % from μ_f (WH 2.005, 2.02 and 2.05);
  at WH 2.0005 it lies 20.0 % below μ_f, with its delay at the bound.
* **With the mass fitted, the matched point comes closer to its WH point than GS 0.47 does at two of the four
  targets:** WH 2.02 and WH 2.0005, but not WH 2.005 and WH 2.05. Matching the dominant Q does not by itself bring the
  responses closer.
* **The WH late windows carry more than one strong component** (stage 3; listed, not decided). The WH dominant pole
  carries about half of the matched GS pole's amplitude: 0.093 against 0.201 A_ref at WH 2.0005, 0.097 against 0.197
  at WH 2.005, 0.082 against 0.163 at WH 2.02 and 0.103 against 0.205 at WH 2.05. The next WH pole carries 0.078,
  0.063, 0.069 and 0.018 A_ref. In the matched GS records the largest component besides the GS pole and the BH-like
  one carries 0.018 A_ref at C*(2.02) and at most 0.0068 A_ref at the other three. The fits do not attribute the
  remaining mismatch to these components.

**What the four matched points do not establish.**
* **Four pairs.** C*, C*(2.05), C*(2.0005) and C*(2.02) are four matched points, one for each sampled WH point. They
  say nothing about WH points between the sampled ones, other families or any region of parameters, and the parity
  pattern above is an observation at these four points. The next subsection tests that pattern at pole level.
* **E0 only.** At each matched point the source width and the observer were not varied (each record's coverage says
  NOT_MEASURED (E0 only)).
* **One window and one scaling assumption.** The fits use Lu, |τ| ≤ 5 M and the source-time clock. Section 7 shows how
  the minima change with each; at C*(2.02) a delay range of ±50 M lowers the minimum by 91.5 %.
* **The residual observables need the matched BH waveform**, and their windows, fixed in t/M, also need the mass
  (section 11).
* **No noise or detection statement** is made; that is stage 6.

### The parity pattern at pole level (fig12)

The numbers in this subsection are read from `results/parity.json`, which `python -m eco_distinguish parity` writes
(`eco_distinguish/parity.py`). It is a pole calculation with the frozen library's own WH and GS conditions, solver and
continuation and its WH pole census (`../response-library/results/checks/wh-pole-census.json`), used without change.
No record was made, and no library file or published result changed.

**The question.** At the four matched points the dominant frequencies nearly coincide at equal mass only where the WH
pole is odd: they are 0.112 % and 0.120 % apart for WH-odd-1 at r0/M = 2.02 and 2.05, against 2.66 % and 9.42 % for
the even poles at 2.005 and 2.0005 (previous subsection). Does this hold between and beyond the sampled throats? The
test asks it of poles, not of responses. For each WH pole whose Q lies in the range of the GS-axial-0 branch, the GS
compactness C_m with the same Q is found as C* was (steps 1 and 2), and δ = Re ω_WH / Re ω_GS(C_m) − 1 is the two
poles' relative distance in frequency at equal mass. Equal Q is equal arg Mω, so 1 + δ is the mass ratio that aligns
both the frequency and the damping: for a target's dominant pole it is μ_f of step 2. A negative δ means that the WH
frequency lies below the GS one.

**The rule**, declared on 2026-12-19 before any pole other than the four targets' dominant poles was matched. The
module's docstring states it in full, and the results file records the module's SHA-256.
* **WH poles.** The axial ℓ = 2 poles of the library's production throat, of both parities, in the library's search
  region (0.05 ≤ Re Mω ≤ 1, −0.6 ≤ Im Mω < 0). At the four sampled radii they are all the roots of the census, which
  is complete in the region there, each solved again with the library's solver. Each is continued in ln(r0/M − 2) to
  the neighbouring sampled radii, and from the outer two to one decade beyond the sampled throats: 42 throats in all,
  r0/M − 2 = 5×10^-5 · 10^(k/10) for k = 0 … 40, and 0.02. A step is accepted when every root passes the library's
  residual test and moves less than a third of its distance to the nearest other root of its parity; otherwise it is
  halved, at most six times. A pole that leaves the region ends its track there.
* **Names.** A pole is named by its parity and its rank j in Re Mω among all the census roots at r0/M = 2.0005, as the
  catalogue names its four (WH-even-0, WH-odd-1, WH-even-2 and WH-odd-3). The poles with j ≥ 4 are not in the
  catalogue; WH 2.0005's dominant late component is WH-even-4.
* **GS branch.** GS-axial-0, continued from the frozen seed at M/a = 0.47 down to 0.325 and up to 0.499, in C*'s steps
  of 0.0005 and, above 0.49, in steps of 5 % of 1/2 − M/a. A WH pole is matched only if its Q lies in the branch's
  range.
* **Near.** The frequencies nearly coincide if |δ| < τ = 0.5 %, a threshold between the larger odd offset (0.120 %)
  and the smaller even one (2.66 %) at the four matched points. Two rules are tested at every matched pole. R1
  (parity) holds at an odd pole that is near and at an even pole that is not. R2 (one branch) holds at WH-odd-1 if it
  is near, and at any other pole if it is not. R2 was added because the census already shows an odd pole far from the
  GS branch: WH-odd-3 at 2.0005 has Q = 18.46, close to WH 2.02's dominant 18.52, at a frequency 4.95 % higher. A rule
  holds on the tested set if it holds at every matched pole. Whether δ increases with j at each throat is reported
  without a threshold.
* **Uncertainty.** Each matched WH pole and its GS pole are solved again under the library's numerical variants, and
  u_δ propagates their spreads to first order: an estimate, not a bound. A pole whose |δ| lies within 3 u_δ of τ, or
  that has no usable spread, is UNDECIDED under both rules.
* **Checks**, required to pass before the result is read: the census roots are solved again within 10^-6; each root
  that arrives at a sampled radius is one census root there; a pole reached from two sides is the same root from both,
  within 10^-6; a track ends only where its pole leaves the region; Q rises strictly along the GS track; the track
  agrees with the library's own continuation at its steps of 0.005 from 0.47; the argument principle counts one GS
  root around the track's root; and the four targets' dominant poles are census poles whose matched compactness is the
  stored C*, C*(2.05), C*(2.0005) or C*(2.02) within 10^-10.

**Changes to the method, made before the production result was read.**
1. In a trial on a reduced grid (the four sampled radii and r0/M − 2 = 5×10^-5), the library's solver often failed to
   reach WH-even-0 below r0/M = 2.02, where that pole lies very close to the real axis (Q above 10^3). Its trial
   points crossed the axis, where the exterior solution is not defined, and the tracks advanced only by halving their
   steps. A root that the solver does not reach is now solved again for (Re, ln|Im|) Mω, which keeps every trial point
   below the axis. Before this change only the trial's checks and the four dominant poles were read; its other values
   were read afterwards to design the figure, with the rule fixed.
2. The first full run failed one check: four tracks above r0/M = 2.05 ended with rejected steps at Q = 0.658, where
   −arg Mω reaches the exterior solution's default contour angle of 0.65 rad. Only its checks and track diagnostics
   were read, and its output was set aside. Every root is now solved with the census's contour angle, min(1.56,
   max(0.65, 0.35 − arg Mω)) rad (`../response-library/scripts/studies/wh_pole_census.py`): the default wherever
   −arg Mω ≤ 0.30 (Q ≥ 1.6164), and rotated past the root below. A first repeat, which used that angle only where the
   default failed, stopped on an overflow in the (Re, ln|Im|) solve before writing anything. A trial point where the
   residual overflows now counts as one where it cannot be evaluated, as in the library's solver. The production run
   then repeated the whole calculation.

**Checks.** All eight pass.
* The 34 census roots are solved again within 2.5×10^-13 of the census, and the 46 roots that arrive at a sampled
  radius each match one census root there within 3.5×10^-13. The 179 values of a pole at a throat reached by two or
  three tracks agree within 4.3×10^-13.
* Seven poles leave the region as r0 grows, three through Re Mω = 1 and four through Im Mω = −0.6; no other track
  ends. The 367 accepted steps took 1593 solves by the library's solver and 37 for (Re, ln|Im|); seven trial solves
  failed and were retried with a halved step. 442 solves, at Q < 1.6164, used a rotated contour. The 42 matched poles
  there are among them; the library's variation check solves them again with the default angle and its variants.
* The GS track's 376 points have Q rising strictly, from 1.1597 at M/a = 0.325 to 3537.5 at 0.499. The track agrees
  with the library's continuation at its 33 steps within 5.6×10^-14, and the argument principle counts one root around
  it at 43 points.
* The four targets' dominant poles are census poles. Their matched compactness equals the stored C*, C*(2.05),
  C*(2.0005) and C*(2.02) within 4.7×10^-14, and their δ equals μ_f − 1 of step 2, which comes from stage 3's measured
  component, within 1.2×10^-8.
* Every matched WH pole and its GS pole are VERIFIED_BY_VARIATION. u_δ is at most 1.3×10^-9, and every |δ| lies at
  least 3.0×10^6 u_δ from τ, so no pole is UNDECIDED.

**Result.** The table lists the 11 poles that are matched somewhere, with their matched throats, the Q range there and
δ, the ranges rounded outward. WH-even-10 is the highest census root at 2.0005. Of the 354 values of a pole at a
throat (190 even, 164 odd), 270 are matched (140 even, 130 odd). Of the 84 not matched, 33 have Q above the GS range
(WH-even-0 below r0/M = 2.01256 and WH-odd-1 below 2.0004) and 51 below it.

| Pole | Parity | Matched at | Q | δ at equal mass |
|---|---|---|---|---|
| WH-even-0 | even | 18 throats, r0/M = 2.01256–2.5 | 6.59–2466 | −11.35 % to −5.90 % |
| WH-odd-1 | odd | 33 throats, r0/M = 2.0004–2.5 | 1.23–3130 | −0.433 % to −0.102 % |
| WH-even-2 | even | 36 throats, r0/M = 2.00005–2.12559 | 1.27–1246 | +2.53 % to +14.27 % |
| WH-odd-3 | odd | 32 throats, r0/M = 2.00005–2.05 | 1.22–128.1 | +4.66 % to +31.96 % |
| WH-even-4 | even | 29 throats, r0/M = 2.00005–2.02506 | 1.17–26.23 | +6.54 % to +49.18 % |
| WH-odd-5 | odd | 25 throats, r0/M = 2.00005–2.01256 | 1.21–9.796 | +10.20 % to +63.67 % |
| WH-even-6 | even | 23 throats, r0/M = 2.00005–2.00792 | 1.19–5.520 | +17.54 % to +81.26 % |
| WH-odd-7 | odd | 21 throats, r0/M = 2.00005–2.005 | 1.21–3.957 | +28.15 % to +96.65 % |
| WH-even-8 | even | 20 throats, r0/M = 2.00005–2.00397 | 1.18–3.212 | +40.72 % to +117.41 % |
| WH-odd-9 | odd | 19 throats, r0/M = 2.00005–2.00315 | 1.17–2.789 | +54.45 % to +136.96 % |
| WH-even-10 | even | 14 throats, r0/M = 2.00005–2.001 | 1.43–2.519 | +68.92 % to +124.81 % |

* **The pattern follows one pole, not the parity.** WH-odd-1 lies 0.102–0.433 % below the GS frequency at all
  33 throats where it can be matched. Every other pole lies 2.53 % or more away wherever it is matched (237 values),
  the odd ones included (WH-odd-3 at 4.66 % or more). R2 holds at all 270 matched poles. R1 does not hold: it fails at
  97, every matched throat of WH-odd-3 (32), WH-odd-5 (25), WH-odd-7 (21) and WH-odd-9 (19).
* **How much the verdicts depend on τ.** R2 would hold for any τ between 0.433 % and 2.53 %; the declared 0.5 % lies
  near the lower end, which WH-odd-1 sets at r0/M = 2.5. No τ makes R1 hold, since the odd poles other than WH-odd-1
  reach 137.0 %, beyond the even poles' smallest offset of 2.53 % (at WH-even-2, r0/M = 2.00199).
* **WH-odd-1 is nearly constant across the sampled throats and drifts above them.** From r0/M = 2.0004 to 2.05 its δ
  lies between −0.121 % and −0.102 %. Above 2.05 its offset grows as its Q falls: δ = −0.432 % at r0/M = 2.5, where
  Q = 1.23, near the bottom of the GS range.
* **δ is ordered by j.** At each of the 42 throats δ increases with j over the matched poles. WH-even-0 lies below the
  GS frequency (−11.35 % to −5.90 %), WH-odd-1 just below it, and every pole from WH-even-2 up lies above it, further
  for higher j.

**What the test does not establish.**
* **Poles, not responses.** δ compares two poles. When the test was made, which pole dominates a response's late
  window had been measured only at the four sampled throats (WH-even-4, WH-even-2, WH-odd-1 and WH-odd-1 at 2.0005,
  2.005, 2.02 and 2.05). Between them it was measured afterwards at seven throats (next subsection); beyond them it is
  not known. So the test does not say where a WH response's dominant frequency nearly coincides with a GS one. It
  says only that, among the tested poles and against GS-axial-0, this needs WH-odd-1 to dominate.
* **The tested set.** It is complete only at the four sampled radii. Between them it is the census poles continued, so
  a pole that enters and leaves the region between two of them is missed; below 2.0005 and above 2.05 a pole that
  enters the region is not tested. Only GS-axial-0 is compared, at Q = 1.1597 to 3537.5, in the axial ℓ = 2 sector.
* **Equal mass only.** δ is the offset at equal mass. With the mass free, one pole pair can always be aligned, at
  μ = 1 + δ, as at the four matched points.
* **The cause is not examined.** Why WH-odd-1 stays this close to the GS branch, and why δ grows with j, was not
  tested.

### The dominant pole between the sampled throats (fig13)

The numbers in this subsection are read from `results/dominance.json`, which `python -m eco_distinguish dominance`
writes (`eco_distinguish/dominance.py`), and from the seven E0 records it made with the library's own code
(`eco_distinguish/whrecord.py`; `results/dominance/`). No file of the library or of stage 3 changed, and no published
result.

**The question.** At pole level the dominant frequency of a WH response can nearly coincide at equal mass with that of
its matched GS pole only where WH-odd-1 dominates (previous subsection). Which pole dominates had been measured only
at the four sampled throats: WH-even-4 at r0/M = 2.0005, WH-even-2 at 2.005, and WH-odd-1 at 2.02 and 2.05. Here
the library's E0 record of WH is made at seven throats between them and read with stage 3's analysis.

**The rule**, declared on 2026-12-19 before any record at a new throat was made. The docstrings of `dominance.py` and
`whrecord.py` state it in full, and the results file records both modules' SHA-256.
* **Throats.** Seven points of the parity test's grid, r0/M − 2 = 5×10^-5 · 10^(k/10): r0/M = 2.000998, 2.001991
  and 2.003155 between 2.0005 and 2.005 (k = 13, 16, 18); 2.007924, 2.012559 and 2.015811 between 2.005 and 2.02
  (k = 22, 24, 25); and 2.031548 between 2.02 and 2.05 (k = 28).
* **Records.** At each throat the library's E0 record of WH is made with the library's own code, as the C* records
  were for GS (step 3). Its block has block B1's points with WH at r0, and only its 12 WH and BH jobs run: three
  refinement levels of each and the three controls. The other steps are the library's block report, verification and
  summary; the transfer validation, which must give VALIDATED_AGAINST_TD as in the library's pipeline; the poles,
  continued by the library's own call from the frozen seeds at 2.0005; the library's assembly for one entry; the
  reflection coefficients and the two per-entry studies; and the export. Stage 3's analysis (`analyse_entry`, with the
  record's control runs) gives the record's stable late components. A record supports a result only if it is
  ACCEPTED_V1 and stage 3's adapter loads it as usable for claims.
* **Validation**, required to pass before any new throat is run. The same steps are run on block B1's own WH and BH
  archives (stage 3's copy of the library's run), and must give back the published WH 2.0005 entry. The archives'
  checksums must equal the published ones. The library's own assembly, run unchanged on all 44 archives of the block,
  must give the same entry, JSON for JSON. The entry, its export and its two study rows must equal the published ones
  under the library's comparison rule. Stage 3's analysis of it must give the stored record's stable components.
* **Dominant component.** The stable late component with the largest starting amplitude |a(190 M)| / A_ref that is
  not BH-QNM-like, as for the four targets. The runner-up is the next in that order.
* **Its pole.** A component is named only if stage 3 confirms it as a cavity pole: by its verified library mode or,
  where the catalogue does not list it, by its root check's CONFIRMED_POLE root. The name is that of the parity test's
  pole within 10^-6 of it. Any other component is not named.
* **Margin.** The dominant component's |a(190)| exceeds the runner-up's decisively (DECIDED) if the difference exceeds
  K_SIG = 3 times its uncertainty. The uncertainty is stage 3's for |a(190)|: the refinement of Re and Im a(190), the
  method spread, the controls and the interpolation, of both components, summed. Where a refinement ladder is
  NON_ASYMPTOTIC, stage 3's rule applies: the difference is decided on each refinement level with the other terms, and
  a decision that changes with resolution is LEVEL_DEPENDENT. An unknown term leaves the margin UNDETERMINED.
* **Reading.** At each throat: the dominant pole, its δ at equal mass from the parity test, and whether |δ| < τ =
  0.5 %. It is descriptive, with no further threshold.

**Change, made before any record at a new throat.** The first validation failed, on two fields of the entry's
identity. It assembled the 1.1 entry with `cstar_record`'s copy of the library's per-entry assembly, written for GS
before the throat correction. That copy writes the library's default model-definition version,
`eco-model-definitions/1`. Since the correction the library writes version 2 for WH (`catalogue.definition_version`).
So the version in the entry's identity payload and the payload's hash differed from the published ones, in the entry
and in the export header: five differences in all. Every number and array was identical, as were the base entry and
the stage-3 components. GS keeps version 1, so the four C* records are unaffected. The record steps now use their own
copy of the library's per-entry assembly, which takes the version from the library. The validation was then run again
from a fresh copy of the archives. Only the first run's verdicts and differences were read, and its output was set
aside.

**Amendment, made after six of the seven records had been made and read.** At r0/M = 2.001991 (k = 16) stage 3's
analysis had not finished after 37 minutes; at the other six throats it took 67–140 s. A copy of the analysis that
logged each evaluation of the pole condition showed why. For a component that the catalogue does not list, stage 3's
root check starts the library's pole solver at the component, once in each WH parity. Started at
Mω = 0.678 − 0.187i, the odd-parity search moved away from the component: after 41 evaluations it had reached
|Mω| ≈ 8500, where one evaluation took 42 s. The solver accepts a root only inside its search region
(0.05 ≤ Re Mω ≤ 1, −0.6 ≤ Im Mω < 0), so such a search could count only if it came back. The run was stopped and the
rule amended (`whrecord.py` and `dominance.py`, "Amendment"):
* Every root-check search is bounded. A search that evaluates the WH pole condition at |Mω| > 10, more than eight
  times the region's farthest point, is stopped. The component's root check is then recorded as SEARCH_STOPPED, with
  the parity, the point reached and the number of evaluations.
* SEARCH_STOPPED decides nothing. Stage 3 leaves the cavity pole undecided for a root-check state it does not know,
  so the component is not named.
* The bound can only withhold a name, never give or change one. Where no search reaches it, the analysis is stage
  3's, unchanged. Neither stage 3 nor the library was changed. Stage 3's own analysis has no such bound, but every
  published analysis finished, so no published result is affected.
* The validation and the seven records were made again with it. The time-domain archives of the first run were kept,
  since the amendment does not touch them; every later step was rerun, and the first run's other outputs were set
  aside.

Its effect:
* One search reached the bound: at k = 16, the odd-parity search from the component at Mω = 0.678 − 0.187i, stopped
  at Mω = 15.13 − 2.44i after 28 evaluations. That component, with |a(190)| = 0.0021 A_ref the seventh of eight, is
  not named. For orientation only, the parity test's nearest pole is WH-even-6, 0.0014 away.
* In the validation and at the six other throats no search reached the bound. Their outputs equal the first run's
  except for checksums. The library's reflection file records its own run time, so its bytes, and the checksums of it
  that the catalogue, the export header and the signature carry, change with every run. Every value in the exports is
  identical, and so is every field of the six signatures but the two export checksums.

**Validation.** All four parts pass with the amended analysis. Apart from its inputs, which name the code, and the new
record of the bound, the validation file is the same as the first passing one.
* The 12 archives equal stage 3's copy, and the six that the published entry lists have its checksums.
* The library's own assembly on the 44 archives gives the same base and 1.1 entry, identical.
* The rebuilt entry, its export and its study rows show no difference from the published ones under the library's
  comparison rule: every number within 10^-12 relative, with provenance keys such as checksums left out.
* Stage 3's analysis of the rebuilt entry gives the stored record's eight stable components, with identical states,
  frequencies and amplitudes. No root-check search reached the bound.

**Records.** All seven are ACCEPTED_V1 and usable for claims. In each, the 12 archives read back VERIFIED with every
check passed, the transfer is VALIDATED_AGAINST_TD, the library's four catalogued poles are continued to the throat,
and the library's export and status audits report nothing. Each record's stage-3 signature was made in the throat's
own process, with single-threaded BLAS. Recomputed from their raw runs in that setting (`check --raw`), all seven
signatures are identical to the stored ones. With eight BLAS threads, 973 of the numbers in the signature at
r0/M = 2.000998 change in their rounding (the largest relative change, 0.99, in an interpolation uncertainty of
3×10^-16) and two texts change (which control gives one maximum, and a printed convergence order of 0.39 for 0.38),
with every state the same.

**The result.** Q is the dominant component's. δ is the parity test's, at equal mass, and "near" means |δ| < 0.5 %.
The ratio is the runner-up's |a(190)| over the dominant component's. "By level": decided on each refinement level.

| r0/M | Record | Dominant pole | \|a(190)\| / A_ref | Q | δ | Near | Runner-up | Ratio | Margin |
|---|---|---|---|---|---|---|---|---|---|
| 2.0005 | sampled | WH-even-4 * | 0.0933 | 6.47 | +9.42 % | no | WH-odd-3 | 0.84 | DECIDED, by level |
| 2.000998 | new | WH-odd-3 | 0.0966 | 11.05 | +5.22 % | no | WH-even-4 * | 0.75 | DECIDED |
| 2.001991 | new | WH-odd-3 | 0.0976 | 6.90 | +6.13 % | no | WH-even-2 | 0.63 | DECIDED |
| 2.003155 | new | WH-odd-3 | 0.0847 | 5.16 | +7.15 % | no | WH-even-2 | 0.95 | DECIDED |
| 2.005 | sampled | WH-even-2 | 0.0965 | 11.96 | +2.66 % | no | WH-odd-3 | 0.66 | DECIDED |
| 2.007924 | new | WH-even-2 | 0.102 | 8.12 | +2.90 % | no | WH-odd-3 | 0.39 | DECIDED |
| 2.012559 | new | WH-even-2 | 0.0928 | 5.66 | +3.31 % | no | WH-odd-1 | 0.60 | DECIDED |
| 2.015811 | new | WH-even-2 | 0.0824 | 4.77 | +3.61 % | no | WH-odd-1 | 0.83 | DECIDED |
| 2.02 | sampled | WH-odd-1 | 0.0815 | 18.52 | −0.112 % | yes | WH-even-2 | 0.85 | DECIDED |
| 2.031548 | new | WH-odd-1 | 0.101 | 11.09 | −0.114 % | yes | WH-even-2 | 0.41 | DECIDED, by level |
| 2.05 | sampled | WH-odd-1 | 0.103 | 6.95 | −0.120 % | yes | WH-even-2 | 0.18 | DECIDED |

\* Named by its root check's CONFIRMED_POLE root: the library's catalogue does not list it. Every other name comes
from the record's verified library mode.

* **The dominant pole steps down one rank at a time as the throat moves out.** WH-even-4 dominates at 2.0005, WH-odd-3
  from 2.000998 to 2.003155, WH-even-2 from 2.005 to 2.015811 and WH-odd-1 from 2.02 to 2.05. The rank j falls from 4
  to 1, by one at each change, so the parity alternates. Among the eleven throats (fig13), WH-odd-3 is largest at
  2.001991 and WH-even-2 at 2.007924. WH-even-4 only falls, to 0.0017 A_ref at 2.012559, and is not among the stable
  components above it; WH-odd-1 only grows, from 0.0010 A_ref at 2.0005 to 0.103 at 2.05.
* **Of the eleven throats, the dominant frequencies nearly coincide only at the three from 2.02 up.** δ is −0.112 %,
  −0.114 % and −0.120 % at 2.02, 2.031548 and 2.05, where WH-odd-1 dominates. At the eight throats below, the dominant
  pole is WH-even-4, WH-odd-3 or WH-even-2, and δ is +2.66 % or more (+9.42 % at 2.0005). WH-odd-3, which no sampled
  throat showed dominant, is an odd pole that is not near: δ = +5.22 %, +6.13 % and +7.15 % at its three throats.
* **Each change lies between two neighbouring throats.** From WH-even-4 to WH-odd-3 between 2.0005 and 2.000998, from
  WH-odd-3 to WH-even-2 between 2.003155 and 2.005, and from WH-even-2 to WH-odd-1 between 2.015811 and 2.02.
* **Every margin is decided, by a wide factor.** The closest race is at 2.003155, where WH-even-2 reaches 0.95 of
  WH-odd-3's |a(190)|. There the difference is still more than 200 times its estimated uncertainty.

**What this does not establish.**
* **Where between the throats.** Each change is located only between two throats of the grid; the dominant pole is not
  measured between them.
* **Other choices of the ranking.** The ranking uses stage 3's starting amplitudes at 190 M in the E0 experiment.
  Other start times, sources and observers were not tried; near a change, where two amplitudes are close, they could
  order the components differently.
* **Poles near, not responses compared.** "Near" uses the parity test's δ between the dominant WH pole and the GS pole
  with its Q. No GS record was made at the matched points of the new throats, so responses are compared only at the
  four matched points.
* **Outside the library's WH interval.** Below 2.0005 and above 2.05 no record was made.
* **Eleven sampled throats at E0.** They say nothing about a region, and nothing about detection.
