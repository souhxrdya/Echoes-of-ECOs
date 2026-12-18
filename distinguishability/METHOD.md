# Method: distinguishability of the sampled E0 responses (stage 5)

This protocol was written before any comparison between two different models was computed. The only numbers looked
at beforehand were properties of the black-hole (BH) reference alone and of the noise curve (sections 6 and 7); they
fixed the low-frequency and finite-radius conventions. Every constant named here lives in
`eco_distinguish/conventions.py` and is recorded in the results file. Two amendments made during implementation, after
test evaluations of a few pairs and before the production run, are marked *(amendment)*. Corrections made after
the production run, following an independent review, are marked *(correction, date)*. Each was written before any
value it defines was computed; RESULTS.md says which earlier values it withdraws. Amendments made while piloting a
correction on a few pairs, before its production run, say so and what was seen.

*(Correction, 2026-12-18.)* The response library's thin-shell wormhole was recomputed with the throat junction of its
perfect-fluid shell, Λ = −2(r0 − 2M)/r0² (`../response-library/docs/JUNCTION.md`), which replaces the coefficient
printed by Yang, Xia and Miao. Every stage-3 input of the four WH entries changed, and with them C* (RESULTS.md
section 14). No rule, constant or threshold of this protocol was changed for it, and the protocol was rerun as it
stands. The C* locator (`eco_distinguish/cstar.py`, outside this protocol) was generalized: it tracked the GS pole
only from M/a = 0.47 to 0.465, which bracketed the earlier target; it now tracks it from 0.47 towards the target's
quality factor, in either direction (RESULTS.md section 14). Its branch check now counts the roots inside a circle of
radius 0.02 or 0.8 |Im ω|, whichever is smaller: the fixed radius 0.02 crossed the real axis, where the library's
exterior solution is not defined, at the less damped roots towards the new target. Statements below that quote values
seen in earlier pilot or production runs that involve a WH entry or C* describe the records of that time and are
marked *(earlier WH records)*: they record why a rule was adopted and are not results. The earlier results are kept at
the tag `wh-junction-yxm-historical`.

## 1. Question and inputs

*At the sampled parameters, which responses resemble the BH or another ECO, under which comparison assumptions, and
which available signatures separate them?*

* **Records.** The 14 accepted E0 entries of the version-1 response library (stage 2), read only through the checked
  stage-3 adapter (`eco_signatures.adapter.load_library`, which recomputes the library's fingerprints and runs its
  audit): GS compactness 0.40, 0.44, 0.47, 0.49; WH r0/M 2.0005, 2.005, 2.02, 2.05; BS σ_c 0.18, 0.22, 0.25; QH
  E_Pl M 10^8, 10^10, 10^12. The two INCONCLUSIVE entries (BS σ_c 0.270963, QH E_Pl M 10^6) are excluded from every
  statistic and map; the code refuses them unless a caller passes them explicitly, and the results list them as
  excluded.
* **Experiment E0.** Nonrotating, axial (odd-parity) l = 2, G = c = M_ADM = 1; unit left-going Gaussian of width 4 M
  from r* = 55 M; observer at r* = 95 M (areal radius r_o = 87.4895 M); record 0–520 M on the common grid dt = 0.07 M.
  All 14 records are compared on the first 7428 samples (t ≤ 519.89 M; the GS grid has one more sample, unused).
  This is a controlled response experiment, not a merger catalogue.
* **Models, as the library defines them.** WH: thin-shell Schwarzschild wormhole (not Damour–Solodukhin). BS: axial
  perturbations on a fixed boson-star background (not the coupled polar scalar–metric problem). QH: a phenomenological
  near-horizon boundary (reflectivity) prescription, not a spacetime. GS: thin-shell gravastar.
* **BH references.** Each entry's matched BH record as exported: one BH run shared by WH, BS and QH (bitwise identical
  across entries, checked by the adapter) and one BHGS run per GS entry (the GS grid depends on compactness). These are
  numerical realizations of one physical BH: at the fine level the BHGS runs differ from the BH run by ≤ 5×10^-10
  (A_ref units) while their own refinement differences are ~10^-8, so they are the same BH within numerical error.
  No BH–BH comparison is reported as a physical difference.
* **Signals.** Total T (the ECO record), matched BH B, residual R = T − B. For QH the residual is the stored
  correction (never the difference of two near-equal totals) and T = B + R.
* **Source controls.** At the four B0 points (GS 0.44, WH 2.005, BS 0.22, QH 10^10) the stage-3 targeted records with
  source width 3 M and 5 M (S3, S5) and observer r* = 120 M (O120, shifted by the retarded-time offset 25 M), each with
  its own BH reference, levels and controls (`eco_signatures.controls.load_control`). Only these four points.
* **Carried-forward limitations.** Missing BS and QH modes, echo times, and a BH-overtone correspondence remain
  missing: a missing feature is never set to zero or read as evidence against a model.

## 2. Windows

Stage-3 sample sets (`eco_signatures.rules.WINDOWS`, `evidence.window_mask`): P = [100, 150), R = [150, 190),
PR = [100, 190), L = [190, 500], F = [100, 500]. P is the stage-3 50 M prompt window, not the library's 90 M "prompt"
(which is PR). PR is used only for the amplitude reference and for prompt anchoring. The P/R boundary lies 1 M before
the BH prompt peak (t = 150.99 M, value −A_ref), so P and R split the prompt peak; the definition is kept and edge
sensitivity is reported (section 8).

## 3. Inner products, gating, time shift and phase (white comparisons)

* Inner product over a window: ⟨x, y⟩_W = Σ_{k∈W} x_k y_k dt; ‖x‖_W = ⟨x, x⟩_W^{1/2}.
* **Gated segment.** x_W is the window's samples (rectangular gate; a 5 M Tukey gate is a sensitivity variant), placed
  in a zero frame whose length N_f is the smallest odd 3^a 5^b 7^c ≥ 8 n_W + 2(⌈50 M/dt⌉ + 2) (padding 4 and 16 are
  variants). The frame's zeros are the definition of the gated segment; no sample outside the window, and none outside
  the record, is ever used or assumed to be zero. An odd frame has no Nyquist bin, so every nonzero frequency has its
  conjugate partner and the shifts and rotations below are exact isometries.
* **Time shift** S_τ moves the gated segment as a block (segment shift). Integer lags are exact; sub-sample lags use
  the frame's trigonometric interpolant, refined by a bounded scalar optimizer on that interpolant. The frame exceeds
  the segment by more than Δ on each side, so no shift wraps around. The segment shift is a statistic of the cut
  segments: it moves the gate's edges with the signal. It is not a delay of the source read through a fixed window,
  and it does not by itself remove an uncertainty in the arrival time (section 5 applies such a delay before the
  cut).
* **Phase.** R_φ multiplies the positive-frequency DFT components of the frame by e^{−iφ} (negative ones by e^{+iφ}),
  leaving the zero-frequency bin unchanged: R_φ cos(ωt) = cos(ωt − φ). For these real single-channel
  records φ is a constant offset of the analytic-signal phase: what an unknown polarization/orientation phase or a
  phase convention would remove. It is not an orbital phase.
* S_τ and R_φ are isometries of the frame (norms preserved exactly; tested). The rotated or shifted segment is never
  truncated back to the window: the part that leaves the window still counts in its norm and simply does not overlap,
  so an optimization cannot create agreement by discarding signal. The Hilbert quadrature is computed on the whole
  frame and never truncated, so ⟨a_W, R_φ S_τ b_W⟩ = A(τ) cos φ + B(τ) sin φ exactly and max_φ = √(A² + B²) (the
  zero-frequency term, whose share vanishes as the frame grows, is added unrotated). Recorded for every optimum: τ*, φ*,
  the fitted amplitude A* = ⟨a_W, R_φ* S_τ* b_W⟩ / ‖b_W‖², the fraction of ‖b_W‖² moved outside the window (support
  loss), and a boundary flag when |τ*| is within 0.5 dt of Δ.
* **Symmetry.** M_SC, D_SC, M_τ, M_τφ and M_PA are symmetric in (a, b) (adjoint of an isometry, symmetric ranges); D_PA
  is not (b is scaled onto a) and is reported in a stated order. Only D_SC is a metric. Mismatches satisfy no triangle
  inequality and similarity is not transitive: no clustering or "equivalence class" is inferred.

## 4. Statistics

N_ref = ‖B‖_PR of the fine BH run (2.35745); A_ref = 0.62203 (BH prompt peak).

| Symbol | Definition | Keeps |
|---|---|---|
| D_SC(W) | ‖a − b‖_W / N_ref | source clock, sign, amplitude |
| M_SC(W) | 1 − ⟨a, b⟩_W / (‖a‖_W ‖b‖_W), evaluated as ‖â − b̂‖²/2 (stored difference used when it exists) | source clock, sign |
| M_τ(W; Δ) | 1 − max_{abs τ ≤ Δ} ⟨a_W, S_τ b_W⟩ / norms | sign; a segment shift of up to Δ allowed |
| M_τφ(W; Δ) | 1 − max_{abs τ ≤ Δ, φ} ⟨a_W, R_φ S_τ b_W⟩ / norms | shape only |
| τ_P, φ_P, A_P | optimum and fitted amplitude of M_τφ(PR; 5 M) | the prompt alignment |
| M_PA(W), D_PA(W) | 1 − ⟨a_W, R_φP S_τP b_W⟩/norms; ‖a_W − A_P R_φP S_τP b_W‖ / N_ref | prompt-to-late timing and amplitude |

Δ = 5 M in production. Δ = 20 M and 50 M are demonstrations of what free segment shifts remove: in particular a
late-only, freely shifted comparison of two QH points removes the hierarchy delay (36.84 M per factor 100 in E_Pl M)
that separates them. Optimization discards information, so each optimized result is reported with the quantities it
removed: τ*, φ*, the window norm ratio ‖a_W‖/‖b_W‖, and, against the prompt anchor, the prompt-to-late delay
τ*_W − τ_P and the relative amplitude A*_W / A_P as separate measurements.

**Comparison sets.**
1. *ECO total vs its matched BH* (14 entries). D_SC(T, B) = ‖R‖_W / N_ref uses the residual directly; M_SC uses the
   stored difference, so no statistic is formed by subtracting near-equal totals.
2. *ECO total vs ECO total* (91 pairs: 18 within-family, 73 cross-family).
3. *Residual vs residual* (diagnostic, white only). A normalized comparison of residuals is computed in a window only
   when both residuals are resolved there by the stage-3 gate (`windows[W].resolved_gated`); otherwise it is
   UNDEFINED (an identically zero or unresolved residual has no shape). The amplitude-sensitive D_SC of residuals uses
   the common N_ref and is always defined.

Normalized shape statistics never stand alone: every pair also carries D_SC or D_PA against the common reference, so
two responses that agree in shape but differ in amplitude are not reported as agreeing.

## 5. Unknown mass

Every other section compares the two members at the same mass. Here the mass ratio is fitted.

*History.* The first version of this section cut and gated the late window first and then dilated the gated segment.
The first correction *(correction, 2026-12-12)* rescaled the whole record before the cut, but it still applied the
time shift to the cut segment inside a padded frame. A shift of the cut segment moves the gate's edges with the
signal, so it is a segment statistic and not a delay of the source. For a(t) = f(t), b(t) = f(1.08 t − 2.3) with f
two damped tones, that fit returned 0.00715 at μ = 1.0781, τ = −1.60 M. Applying the delay before the cut gives 0
at μ = 1.08, τ = −2.3 M. Its phase was the frame's, with the zero-frequency bin left unrotated, so its values moved
with the padding:
* C*–WH 2.005 moved by 1.1×10⁻⁵ from padding 8 to 32, more than its stated uncertainty *(earlier WH records)*;
* in WH 2.05–BH the lowest minimum moved from μ = 0.8555 to 0.8272 at padding 16 *(earlier WH records)*.

Its gap between the two lowest minima was sorted afresh in every realization, so it could not change sign. The
definition below replaces both earlier versions *(second correction, 2026-12-12, made after inspecting the first
correction's results)*. It, its convergence tests, its basin matching and its failure rules were written before any
of its values on a library pair was computed. RESULTS.md section 7 lists the withdrawn values.

* **What is compared.** E0 responses under a declared scaling assumption.
  * Each record is the E0 experiment in units of its own object's mass. The source (width 4 M, at r* = 55 M), the
    observer (r* = 95 M) and the clock all scale with that mass, so rescaling a record rescales the whole experiment:
    a scaled source and observer.
  * It is not the same source and observer around a heavier object. That record was not computed and is not
    interpolated.
  * QH keeps its label E_Pl M under the rescaling: the prescription and the hierarchy are those of the record
    (section 6, "QH and mass").
* **Reference and parameters.**
  * a is the reference: its clock t is in units of M_a, and in an ECO–BH pair a is the ECO.
  * μ = M_b / M_a ∈ [0.8, 1.25].
  * τ is a delay of b's source clock in units of M_a, with |τ| ≤ 5 M_a. Positive τ delays b.
  * b read on a's clock is b_μτ(t) = b(p + (t − p − τ)/μ), with the pivot p = 0, the common source time: the
    instant at which the two scaled experiments agree by construction.
  * The amplitude scaling (strain ∝ M) cancels in the normalized statistic. The statistic is not symmetric in (a, b),
    because the window is placed on the reference's clock.
* **Order of operations.**
  1. b_μτ is evaluated from the whole record: a not-a-knot cubic spline through all of b's computed samples. At μ = 1
     and τ a multiple of dt it returns b's own samples.
  2. A = g a and B = g b_μτ are taken on the same fixed samples of the window Lu on a's clock, with the same gate g:
     rectangular in production, a 5 M Tukey gate as a variant.
  3. The phase acts as below, and |B| is recomputed for every trial (μ, τ).

  Nothing else moves: no shift of the cut segment, no translated gate, no circular wrap, no extrapolation and no
  zero fill of a missing sample.
* **Window and support.** Fixed by support before any comparison.
  * Every trial must read b inside the record minus stage 3's 15 M record-edge zone (`rules.RECORD_EDGE_M`), that
    is [0, 504.89] M.
  * A record's support is its leading run of finite samples, checked on every array the fit uses: each refinement
    level, control waveform and interpolation estimate. All of them are finite to 519.89 M.
  * The needed time is affine in t and τ and monotonic in μ, so the domain's corners decide. At μ = 0.8 and
    τ = −5 M, the window end can be at most 0.8 × 504.89 − 5 = 398.912 M.
  * The window is therefore Lu = [190, 398.9] M (closed). The bound lies between the samples 398.86 and 398.93 M,
    so Lu holds the 2984 samples 190.05 … 398.86 M. It is the longest window that starts where L starts.
  * The earlier [190, 400] M would need b up to (399.98 + 5)/0.8 = 506.2 M and is not supported.
  * The fit refuses a domain that leaves the support (SUPPORT) and never clips a trial.
  * Variants that need longer delays use shorter windows from the same rule: |τ| ≤ 20 M uses [190, 383.9] M and
    |τ| ≤ 50 M uses [190, 353.9] M. On each of these windows the production fit is recomputed as that variant's
    control.
  * The cubic spline's boundary effect decays by about a factor 0.27 per sample, so 15 M (214 samples) leaves none.
  * Lu ends before the record does. For every entry the results record the share of its residual's and its total's
    energy between 190 M and the usable end (504.89 M) that lies inside Lu. A packet cut by the window's end is a
    truncation, not a mass degeneracy: the QH 10^12 echo packet peaks near 396 M, and less than half of that entry's
    late residual energy lies inside Lu.
* **Phase.** The analytic phase of the gated segment in the zero-extension limit.
  * R_φ = cos φ + sin φ H, where H is the ideal discrete Hilbert transformer (response −i sgn ω on
    (−π/dt, π/dt)) of the segment extended by the gate's own zeros: (H x)_i = Σ_j h_{i−j} x_j, with
    h_k = 2/(πk) for odd k and 0 for even k.
  * The zeros are the gate, not missing data.
  * There is no frame and no zero-frequency bin. A finite segment has a continuous spectrum, whose value at ω = 0
    carries no weight.
  * H is antisymmetric and isometric, so R_φ is orthogonal on the zero-extended sequences: |R_φ B| = |B| exactly,
    and ⟨A, H A⟩ = 0.
  * The inner product is the white one of section 3 (the factor dt cancels).
  * R_φ cos(ωt) = cos(ωt − φ). φ is the rotation applied to b's segment.
  * max_φ ⟨A, R_φ B⟩ = √(P² + Q²), with P = ⟨A, B⟩ and Q = ⟨H A, B⟩, at φ* = atan2(−Q, P). The reference
    quadrature H A is computed once, by exact linear convolution.
  * φ is an explicit real-signal shape freedom of the compared segments, not a measured orbital phase.
  * A finite odd frame gives the same quantities up to its zero-frequency bin and its wrap. These converge to this
    limit as O(1/N_f), which is checked in the tests against explicit rotations in frames of growing length.
  * The equal-mass statistics keep the frame of section 3.
* **Score.** M = 1 − √(p² + q²), where p = ⟨â, b̂⟩, q = ⟨ĥ, b̂⟩, â = A/|A|, ĥ = H A/|A| on Lu and b̂ = B/|B|.
  It is evaluated as (|b̂ − p â − q ĥ|² + q² ℓ)/(1 + √(p² + q²)), where ℓ = 1 − |ĥ|² is the share of H A
  outside Lu (Pythagoras: â and HA/|A| are orthonormal). This form keeps its relative accuracy as the overlap
  approaches one.
* **Statistics.**
  * **M_fit** is the minimum of M over the domain μ ∈ [0.8, 1.25], |τ| ≤ 5 M, with μ*, τ*, φ* and A* = √(p² + q²)
    |A|/|B| (descriptive).
  * **M_1** is the minimum over τ and φ at μ = 1. It is a new comparator, with the same window, convention, support
    and optimization. It is not M_τφ(L), which shifts the cut segment inside a padded frame.
  * **dM_1 = M_1 − M_fit** is evaluated in every realization (a paired difference). A reduction is claimed only
    when dM_1 is RESOLVED.
  * For the C* comparisons (RESULTS.md section 14), the same is computed at the frequency-aligning ratio μ_f:
    M_f, dM_f = M_f − M_fit and d1M_f = M_1 − M_f.
  * The equal-mass statistics of sections 3 and 4, M_τφ(L) included, are unchanged. They are gated-segment
    comparisons: their segment shift is a statistic of the cut segments, not a removal of an uncertainty in the
    source's arrival time.
* **Search.**
  * **Grid.** 181 log-uniform μ nodes, with μ = 1 the middle node, times the τ nodes k dt (|k dt| ≤ 5 M) plus τ = ±5 M.
  * **Candidates.** Every grid node that lies above none of its up to 8 neighbours (edges and corners included), and
    every local minimum of the μ = 1 row.
  * **Refinement.** Each candidate is refined inside the domain by bounded L-BFGS-B with the analytic gradient, in the
    coordinates (ln μ/h_μ, τ/dt), where h_μ is the grid step.
  * **Stationarity** *(amendment during piloting, after the four pilot pairs' values were seen and before the
    production run, earlier WH records: in WH 2.05–BH, L-BFGS-B stopped in a long, badly scaled valley; three
    refinements ended with gradients up to 5×10⁻⁴ per step, and one of them was carried as a spurious minimum that
    every check then reported as MOVED. Restarted, each reaches an existing minimum).* A refined point is a minimum
    only when the gradient projected on the domain is at most 10⁻⁷ per grid step in the scaled coordinates. A
    refinement that stops above that is restarted from where it stopped (fresh memory or simplex), at most four times.
    A point that never passes is not a minimum and is counted. A refinement never returns a point above its start.
  * **Polish** *(amendment after this review's first comparison-grid production run, whose values were seen, and
    before the final run: in that run the location ladders of the QH–BH fits were set by where the optimizer stopped,
    not by the grid).* A converged point is polished by Newton's method on the analytic gradient.
    * Near the QH–BH minima M is a long, flat valley in (ln μ, τ). For QH 10^12–BH the smallest eigenvalue of the
      scaled Hessian is 8.5×10⁻⁵ of the largest, and along the valley M changes by its roundoff (10⁻¹⁸) over
      1.3×10⁻⁷ M of τ.
    * L-BFGS-B's line search compares values of M, so it stopped anywhere there. The τ of fifteen refinements from
      displaced starts spread over 2.0×10⁻⁸ M for QH 10^12–BH, 3.3×10⁻⁸ M for QH 10^10–BH and QH 10^8–BH, and
      1.8×10⁻⁷ M for GS 0.44–BH, and at h/4 the end point moved by 10⁻⁷ M when the readers changed. The analytic
      gradient still resolves the stationary point.
    * Each step solves H s = −g on the coordinates not held at a bound, H from differences of the analytic
      gradient. It is taken only when H is positive definite there, the step is at most 0.25 grid steps (the same
      minimum) and stays inside the domain (at fixed μ, inside the row's bracket), the largest gradient component
      decreases, and M stays within 10⁻¹⁴ of the converged value. There are at most four steps, and a polished point
      that fails the stationarity test is not used.
    * After the polish the same displaced starts end within 7×10⁻¹² M in τ and 3.2×10⁻¹⁴ in μ.
  * **Merging.** Refined points within 0.25 grid steps of each other (in both coordinates) are one minimum.
  * **Fixed μ.** At a fixed μ (M_1, M_f), every local minimum of the τ row is refined: these are the distinct τ
    branches.
  * **Consequence.** M_fit ≤ M_1 by construction. A finite grid proves no global optimum, so the checks below test
    the search.
* **Search and numerical checks (every pair, fine records).**
  * Search: a grid twice as dense (361 μ nodes × τ step dt/2); a staggered grid (nodes half a step from the
    production ones, plus the domain's edges).
  * Optimizer: Nelder–Mead instead of L-BFGS-B from the same candidates. *(Amendment with the polish.)* Also two
    displaced starts: every refinement, in (μ, τ) and at fixed μ, starts a quarter search-grid step above, or below,
    its candidate in ln μ and in τ. Before the polish, Nelder–Mead from the same candidates moved τ* of
    QH 10^12–BH by 0, while displaced starts spread it over 2.0×10⁻⁸ M.
  * Numerical: a quintic spline (interpolation), and the cubic spline through every second sample of b (sampling).
  * Each check re-runs the whole search and tracks the labelled minima, as a realization does.
  * A SEARCH failure is a check whose lowest minimum is not label 0, or is lower by more than ε = 10⁻¹²: label 0 is
    then not reported as the global minimum.
  * The numerical term of a statistic S is u_num = max(|S_quintic − S|, |S_stride2 − S|/15) + f +
    max(|S_dense − S|, |S_staggered − S|). The cubic spline's error scales as h⁴, so the every-second-sample value
    moves S by about 15 times that error.
  * f = max(|S_NM − S|, |S_+ − S|, |S_− − S|) is the optimizer's floor: the largest change under the three
    optimizer checks.
  * u_num is added to S's assessed uncertainty terms. A check that cannot track a label leaves the record
    incomplete; its value never stands in for zero.
* **Comparison grid** *(amendment after the review of the committed results c12cf9b and before this production run.
  It is not blind: the reviewer's values of M_fit at h, h/2 and h/4 for four fits, and my reproduction of them and
  of three more, were seen before this rule was written. The reviewer found |M(h/4) − M(h)| above the old u in 17 of
  the 26 fits: the comparison nodes are part of the numerical method, and no earlier term varied them)*.
  * The production nodes are the window's samples t_k = k h (h = 0.07 M). They are the midpoints of n = 2984 cells
    of width h on the fixed edges [190.015, 398.895] M, and every inner product is the midpoint rule of an integral
    over those cells. The quadrature H is the discrete transformer of the same nodes.
  * Level r ∈ {1, 2, 4} divides every cell into r and compares at the sub-cell midpoints
    t_j = 190.015 + (j + ½) h/r, j = 0 … 2984 r − 1, on the same edges.
    * The window, the rectangular gate, the domain, the score and the search grid are the production ones: 181 μ
      nodes and the τ step h at every level. The comparison spacing h/r, the delay domain and the search resolution
      are kept apart.
    * The quadrature is recomputed on each level's own nodes. No quadrature vector is reused on other samples.
  * Both members are read from their stage-3 native fine records.
    * The spacing is 0.035 M for WH, BS, QH and the BH, and 0.0347–0.0353 M for GS. A QH total is its BH stage plus
      its stored correction, each with its own spline.
    * The reader is the not-a-knot cubic spline through the native samples: the interpolant stage 3 resampled the
      common grid from. It is the same at every level and is never extrapolated.
    * Every trial must lie inside the same usable support: 15 M short of the last native sample.
    * A clock is never rounded to a sample.
  * Each level runs the whole fit, as a realization does.
    * Its own search on the production search grid discovers its candidates independently.
    * Every nominal label is refined from its nominal location and matched.
    * μ = 1 and the marks are evaluated.
    * dM_1, dM_f, d1M_f, the margin and the gaps are formed within each level.
  * A statistic S with level values S(h), S(h/2), S(h/4) has d₁ = S(h) − S(h/2) and d₂ = S(h/2) − S(h/4). It is
    graded in this order:
    * **AT_BOUND:** a location coordinate (μ*, τ*, or the τ at μ = 1 or at a mark) held at its bound on any level
      or nominally, whatever its levels. The bound is a constraint of the question, not a determined value. There
      is no grid term (never zero).
    * **ROUNDOFF:** |d₁|, |d₂| ≤ 10⁻¹² max |S|. The term is 0.
    * **FLOOR:** |d₂| ≤ f, the optimizer's floor measured by the optimizer checks above. The levels cannot show an
      order. The descriptive spread is 1.25 max(|d₁|, |d₁ + d₂|, f).
    * **CONVERGED:** d₁ d₂ > 0, |d₁| > |d₂|, and p = log₂(d₁/d₂) lies within 2 ± 0.5. The midpoint rule on fixed
      cells has order 2, its leading term being the edge terms of the hard-edged window.
      * The error of the production level is e_h = |S(h) − S(h/4)| / (1 − 4^−min(p, 2)). At p = 2 this is
        (16/15) |S(h/4) − S(h)|.
      * The term is u_grid = 1.25 e_h: stage 3's three-level safety factor, not a new tolerance.
      * |S(h/4) − S(h/2)|/3 would be the error of the h/4 level, which is not the value reported.
    * **UNQUANTIFIED:** a level is missing, or the order is below 0.694 (stage 3's LOW_ORDER_MIN). There is no term
      (never zero), so the record is not COMPLETE.
    * **NON_ASYMPTOTIC:** anything else (the order outside the band, a change of sign, no decrease). The descriptive
      spread is 1.25 max(|d₁|, |S(h) − S(h/4)| / (1 − 4^−p)), and it is never called a bound.
    * A decision with a FLOOR or NON_ASYMPTOTIC grid term must also hold on each grid level.
  * **Bridge.** S(h) of level 1 differs from the production S only by the interpolant.
    * Production reads a by its samples and b by the cubic spline of the common record. Level 1 reads both by the
      native splines.
    * That difference is the interpolation error that u_num's interpolation part,
      max(|S_quintic − S|, |S_stride2 − S|/15), already holds. For M_fit in six of the seven pilot fits
      *(earlier WH records)* |S_production − S(h)| was below that part (3.9×10⁻¹¹ against 4.2×10⁻¹¹ in BS 0.22–BH,
      5.0 against 5.5×10⁻¹¹ in C*–WH 2.005, and 2.0 against 2.1×10⁻¹⁰ in GS 0.47–WH 2.0005). In C*–GS 0.47 it
      exceeded that part by 1.3×10⁻¹³ (1.565 against 1.434×10⁻¹²).
    * It is counted once: u_grid adds max(0, |S_production − S(h)| − that part), for every statistic.
  * The native spline's own error enters every level. In the seven pilot fits *(earlier WH records)* every level was
    refitted with a quintic spline through the same native samples (the whole tracked fit, after the polish).
    * Every value (M_fit, M_1, M_f, their changes and the margin) moved by at most 2×10⁻¹¹, and by at most 1.2 % of
      its finest level difference |d₂|.
    * Every location, phase and amplitude moved by at most 2.3 % of its |d₂|, except τ at μ_f of C*–GS 0.47:
      1.6×10⁻¹⁰ M, 13 % of its |d₂|. At p = 2 the grid term is 6.7 |d₂|, so all of these are at most 2 % of it.
    * Before the polish, μ* and τ* of QH 10^12–BH moved by 4 and 148 times their |d₂|. That was where the optimizer
      stopped (above), not the reader: the two members' reader changes did not add.
    * The reader's error is therefore not added separately.
  * u = section 7's terms + u_num + u_grid, each stored apart, with its state and its three levels.
* **Labels and tracking across realizations.**
  * The nominal (fine-record) minima are labelled 0 (the lowest), 1, 2, … by their nominal values. The labels then
    stay fixed.
  * In every realization of section 7, and in every check above, the realization's own search is run afresh, and
    each label is refined from its nominal location.
  * A label is MATCHED when its refined point passes the stationarity test and lies within 1 grid step of its
    nominal location in both coordinates, MOVED when it lies farther, and UNCONVERGED when it fails the test.
  * Two labels k, j > 0 whose MATCHED points lie within 0.25 steps of each other are both MERGED. A label k > 0
    whose point falls within 0.25 steps of label 0's is MERGED: that competitor has vanished, and label 0 stays
    MATCHED.
  * A minimum of the realization's own search that lies more than 1 step from every tracked point is APPEARING.
    It is DEEPER when it lies below the tracked label 0 by more than ε.
* **Per realization.**
  * M_fit is the lowest value found by the realization's own search and its tracked points.
  * μ*, τ*, φ* and A* are those of label 0's tracked point; they are missing unless label 0 is MATCHED.
  * The winner's signed margin is m = (the lowest other minimum found) − M(label 0). Points within 0.25 steps of
    label 0's point are the winner itself. m is negative when anything lies below the fixed winner. A competitor
    that falls into label 0 has vanished, and label 0 stays MATCHED.
  * gap_k = M(label k) − M(label 0) is signed, and missing unless both labels are MATCHED.
  * M_1 and dM_1 come with the realization's own optimization.
  * Every phase of a realization or check is taken on the nominal value's branch (within π of it).
* **Reported separately**, each with section 7's uncertainty records plus u_num and u_grid:
  1. **The constrained minimum against zero.** M_fit RESOLVED means a nonzero numerical mismatch under these
     assumptions. It is not distinguishability by a detector (section 6, "What this is not") and not a unique
     identification of either model.
  2. **Winning-basin stability** *(amendment during piloting, before any production value: the first rule required
     every per-label gap to be resolved, and a competitor 0.006 above the winner that dissolves under a numerical
     check, in WH 2.05–BH, left that rule undecidable for a reason unrelated to the winner; earlier WH records)*.
     * The rows are every realization, every check and every comparison-grid level. *(Amendment with the comparison
       grid: the grid levels join the rows, and the precedence below is stated explicitly.)*
     * SWITCHES: m < −ε in some row, or a DEEPER minimum in some row. Another minimum lies below the fixed winner
       where label 0 is tracked. A confirmed switch stands whatever is missing elsewhere.
     * UNDECIDED: label 0 is not MATCHED in some row. A search failure (UNCONVERGED, or a row whose search found no
       minimum) is named apart from a minimum that MOVED or MERGED, which is physical sensitivity.
     * SINGLE: label 0 is MATCHED in every row and no other minimum is found in any row.
     * STABLE: label 0 is MATCHED in every row and its margin m is RESOLVED.
     * UNDECIDED otherwise: m within its uncertainty.
     * The per-label gaps show which competitor is nearest and whether that changes; they are reported for every
       label and are not needed for the decision.
     * A competitor with a barrier below ε on the straight path to label 0 is FLAT: the location is not identified
       along that path.
  3. **Location and identifiability.**
     * u(μ*), u(τ*) and u(φ*) come from the tracked records.
     * The half-widths in μ and τ of the region M ≤ M_fit + 3 u(M_fit) come from the local curvature in the scaled
       coordinates.
     * A coordinate held at a bound gets the linear half-width δ/|∂M| from its gradient into the domain. This
       half-width is conditional on the bound and says nothing beyond it.
     * Three disjoint classes *(amendment with the comparison grid: before it, a fit at a bound could be called
       identified)*:
       * **BOUNDARY:** μ* or τ* is at its bound, nominally or in any realization, check or grid level. An active
         bound is a constraint of the question, not a determined mass ratio or delay. A pinned coordinate is not
         known exactly, and it has no grid term.
       * **INTERIOR_IDENTIFIED:** all of these hold.
         * Label 0 is STABLE or SINGLE, and no competitor is FLAT.
         * The records of μ* and τ* are COMPLETE.
         * The region within 3 u(M_fit) has positive curvature and closes inside the domain.
       * **INTERIOR_UNRESOLVED:** every other interior fit. This includes a region that reaches a bound (near-bound),
         a flat direction, a lost or switching winner, and missing evidence.
     * For one tone, a delay is a carrier phase on the infinite line. On the window only the rotation's edge terms of
       the hard-edged segment, and any other content, can pin τ (tested). Where one dominant mode carries the
       alignment, τ* is set by those terms and is not a measured delay.
  4. **Boundary.** μ* at 0.8 or 1.25, or |τ*| = 5 M, nominal or in any realization, check or grid level. A
     boundary minimum says nothing about values outside the domain.
  5. **Robustness to scientific assumptions.** These are the question variants of section 8. They are reported
     apart from the numerical checks and never added to the uncertainty. A variant's "within one step" flag says
     only that its optimum is displaced by at most one grid step in each coordinate from the production optimum. It
     is a displacement, not a test that the two optima share a basin.
* **Decisions.**
  * Section 7's rules (K_SIG = 3) apply with u = section 7's terms + u_num + u_grid.
  * A gap or a reduction is RESOLVED only above 3u and above ε, on every level used: the paired levels when the
    refinement term is descriptive, and the grid levels when the grid term is.
  * Missing values are never zero.
* **Frequency-aligning mark.**
  * μ_f = Re ω_b / Re ω_a is stage 3's measurement at its nominal value, at full precision. It is the mass ratio
    at which b's dominant late frequency, read on a's clock, equals a's.
  * Its own stage-3 uncertainty is carried separately: M_f is also evaluated at μ_f(1 ± δ), with
    δ = u_a/Re ω_a + u_b/Re ω_b.
  * The free fit must not lie above M_f or M_1 by more than ε (MARK) in any row: realization, check or grid level.
    * PASS: no violation, and every comparison is present.
    * FAIL: a violation. This is an algorithmic failure, and the check fails.
    * INCOMPLETE: a comparison is missing somewhere (a failed search, or no τ branch at a mark). It never passes.
* **Amplitude ratios.** Peaks of |R| over A_ref are given at equal mass, under the dilation alone (τ = 0), and at the
  fitted alignment (μ*, τ*). In each case b's residual and b's reference window are mapped with the same (μ, τ),
  only where the mapped windows lie inside b's support. Each value is labelled as what it is.
* **Pairs.** Each ECO against its BH (14 pairs), and each entry against its nearest other-family competitor under the
  equal-mass M_τφ(L; 5 M) (12 distinct pairs): 26 pairs. These were selected at equal mass and are not claimed to be
  the closest pairs after the fit. The C* comparisons of RESULTS.md section 14 use the same definition.
* **Validation** (`tests/test_mass.py`).
  * The phase convention, checked against explicit rotations in frames of growing length.
  * The reviewer's counterexample.
  * Pure delays of both signs.
  * μ above, below and equal to 1.
  * Identity and amplitude scaling.
  * Significant edges and a nonzero mean.
  * Support and invalid samples.
  * The pivot as a reparameterization (remapped delay bounds) and as a changed timing assumption.
  * Competing, flat, boundary and deliberately ambiguous minima, and label tracking through a branch switch.
  * Identifiable multi-tone recovery against a single tone, whose delay only the rotation's edge terms can pin.
  * In every case both the objective's value at the truth and the optimizer's recovery are checked. Tolerances come
    from the optimizer's accuracy and from sampling refinement.

## 6. Strain-shape weighting and the noise curve

* **What the field is.** The evolved field is the Regge–Wheeler function Q = f h_1/r (Martel & Poisson 2005,
  gr-qc/0502028, eq. 5.17). Outside sources Q = ½ ∂_t Ψ_CPM (their eq. 5.18; the sign is a convention common to all
  records), and the radiative strain is proportional to the Cunningham–Price–Moncrief function at null infinity,
  h_+ − i h_× ∝ Ψ_CPM(u, r → ∞) (eqs. 6.12–6.15), with dE/du ∝ |∂_u Ψ_CPM|² = 4|Q|² (eq. 6.16; the frozen baseline uses
  the same relation). Q is therefore not a strain: the strain shape is h̃(ω) = 2 Q̃(ω)/(−iω) under
  X(ω) = ∫ x e^{iωt} dt. Angular factors and 1/distance are common to all records and cancel in every statistic below.
* **Order of operations.** Production (TI): taper Q over the window, transform, divide by −iω on the analysis band.
  It needs no integration constant and no sample outside the window. Variant (IT): h(t) = 2∫_0^t Q dt' from the
  record start (trapezoid), taper-weighted mean removed, then tapered and transformed. Tapering and integration do not
  commute; the two differ by boundary and zero-frequency terms at frequencies ≲ 1/T_W (P: Mω ≲ 0.13, L: ≲ 0.02), and
  the difference is reported as a method sensitivity.
* **Zero frequency and the integration constant.** The time integral of Q over the record is not zero and is not
  radiation: for the BH it is −1.8344 at r* = 95 M and −1.1149 at r* = 120 M, ratio 0.6078 against
  (r_95/r_120)² = 0.6104, the r^-2 fall-off of a static l = 2 near-zone field. The strain's integration constant is
  therefore not used (TI), and the zero-frequency region is excluded by the band below.
* **Finite radius.** At r_o the outgoing l = 2 field differs from its asymptotic form by the factor
  1 + 3i/x − 3/x² (x = ωr_o; |.|² = 1 + 3/x² + 9/x⁴; the flat-space Riccati–Hankel solution, M/r corrections
  neglected). All records share r_o, so this common linear filter changes only the weighting of the inner products. The
  analysis band starts at x ≥ x_min = 6 (Mω ≥ 0.0686, amplitude factor ≤ 4.4 %); x_min = 4, 8 and no cut are variants,
  and the O120 control tests the radius dependence directly. Nothing here is a waveform at null infinity.
* **Noise curve.** Advanced LIGO design sensitivity, LIGO-T1800044-v5 (Barsotti, Gras, Evans, Fritschel 2018),
  file `aLIGODesign.txt`: amplitude spectral density in 1/√Hz (the document plots it as "Strain [1/√Hz]"), 3000
  log-spaced points from 5 to 5000 Hz. Stored in `data/` with its URL, retrieval date and SHA-256. S_n = ASD²,
  interpolated linearly in log ASD against log f (linear-in-PSD is a variant). A band outside 5–5000 Hz is an error,
  never an extrapolation.
* **Noise-weighted inner product** (Lindblom, Owen & Brown 2008, arXiv:0809.3844, eq. 3):
  ⟨a, b⟩_n = 4 Re Σ_{f_k∈B} ã(f_k) b̃*(f_k) / S_n(f_k) Δf on the padded frame's grid, B = [f_lo, 5000 Hz],
  f_lo = max(10 Hz, f(x_min)); f_det = 20 Hz is a variant. Time shift and phase act as in section 3 (|τ| ≤ 5 M in units
  of M). The noise-weighted statistics M^n_SC, M^n_τφ, M^n_PA and D^n = ‖h_a − h_b‖_n / ‖h_B,PR‖_n (the BH prompt
  reference under the same weighting) mirror the white ones. Tapers: Tukey with 5 M ramps inside the window
  (0, 2.5 and 10 M are variants).
* **Masses.** 30, 60, 100, 200 M_⊙ (T_M = 4.925490947×10^-6 s × M/M_⊙), chosen after checking coverage: B spans
  Mω ≥ 0.0686 at every mass (f_lo = 73.9, 36.9, 22.2, 11.1 Hz, above the 10 Hz cut) up to Mω = 4.6–31, which contains
  every listed mode (lowest: WH 2.0005, Mω = 0.122, 20–131 Hz; Mω = 0.187, 30–201 Hz in the earlier WH records) and
  the BH fundamental (Mω = 0.374: 402, 201, 121, 60 Hz). Under the 20 Hz variant the 200 M_⊙ band starts at
  Mω = 0.124, so that lowest WH mode (19.7 Hz at 200 M_⊙) lies just below it.
* **QH and mass.** The QH label E_Pl M is held fixed when M changes, so each mass implies a different physical Planck
  energy; holding the physical E_Pl fixed instead would move the delayed packets by 8 ln(M_2/M_1) M (15.2 M from 30 to
  200 M_⊙), a record that was not computed and is not interpolated. Stellar-mass values of E_Pl M are ~10^39, far
  outside the sampled 10^8–10^12.
* **What this is not.** Distinguishability with a detector needs the absolute signal amplitude: by Lindblom–Owen–Brown
  eq. 5 two waveforms are indistinguishable when ‖δh‖_n < 1, and by their eq. 13 a mismatch is ‖δh_⊥‖²_n/(2ρ²) at
  small mismatch, so the same mismatch can be resolved or not depending on ρ. E0 fixes no distance or source energy.
  No detection probability, Bayes factor, event rate or mismatch threshold is computed or implied; observability is
  stage 6.

## 7. Numerical evidence

* **Runs.** Each signal is a sum of runs with three refinement levels: GS (order 2) and its own BHGS run (4); WH, BS
  (4) and the shared BH run (4); the QH correction (4) plus the shared BH run. A run shared by both members of a pair
  is varied in both at once, so QH − BH = R exactly at every level.
* **Refinement.** Every statistic, with its optimization redone, is evaluated (i) with all runs at the same level
  (paired ladder) and (ii) with one run at a time at coarse/medium/fine and the others fine (member ladders). Each
  ladder is graded by the stage-3 rule (`evidence.scalar_uncertainty`, declared order the minimum over the runs
  involved): CONVERGED gives a Richardson-type estimate, NON_ASYMPTOTIC a descriptive level spread, UNQUANTIFIED
  nothing. The refinement term is max(paired, sum of members), the stage-3 composition rule: equal nominal spacing is
  not evidence that errors cancel. With a NON_ASYMPTOTIC ladder the same composition of spreads is used, as the
  stage-3 window floors use it, labelled descriptive and never called a bound, and a decision must then hold on each
  of the three paired levels.
* **Systematic controls.** The library's control-difference waveforms (actual signed waveforms re-run by stage 3,
  `numerics.get_controls`) are added to the fine record of the run they act on; the statistic is recomputed with its
  optimization redone and |ΔS| is summed over controls and runs. Interpolation: the signed common-grid interpolation
  estimates (`numerics.get_interp_signed`) are treated the same way. No positive error envelope is ever transformed as
  if it were a signed waveform, and no independence or Gaussianity is assumed.
* **Special cases.** A run whose coarse and medium levels leave the statistic unchanged to roundoff (stage-3
  ROUNDOFF_REL) contributes nothing to the member sum (NO_EFFECT; for example the BH run in D_SC(QH, BH), where it
  cancels exactly). When the paired levels agree to roundoff and every run is NO_EFFECT, the refinement term is zero
  (ROUNDOFF, for example an optimum pinned at the range edge); when the paired levels agree to roundoff but single runs
  move the statistic, the member sum alone is used, decided level by level (stage-3 MEMBER_BOUND_ONLY, descriptive).
  A control or interpolation waveform that is identically zero contributes nothing; one with no finite sample is
  NOT_ASSESSED.
* **State.** COMPLETE when refinement, controls and interpolation are all assessed for every run; REFINEMENT_ONLY
  when a control set is missing (the value is kept and labelled; a missing term can only add); UNQUANTIFIED otherwise.
  A missing term is never zero.
* **Decisions.** A statistic is RESOLVED from zero when it exceeds K_SIG = 3 times its uncertainty (stage-3 scalar
  rule; on each of the three paired levels when the refinement term is a descriptive spread), UNRESOLVED when it does
  not, LEVEL_DEPENDENT when the levels disagree; RESOLVED needs a COMPLETE record (else NOT_DECISIVE), UNRESOLVED stands
  on an incomplete one. UNRESOLVED is not a demonstration of equality. An ordering between two pairs is DECIDED when
  their difference exceeds 3 × the sum of their uncertainties (level by level likewise), else UNDECIDED; overlapping
  rankings are reported as undecided, not ordered.

## 8. Method sensitivity and source dependence (kept separate from uncertainty)

Descriptive variants, each computed on the fine records and never added to the uncertainty: gate (white: rectangular
vs 5 M Tukey; noise: ramps 0, 2.5, 5, 10 M); window edges (P/R boundary at 145 or 155 M; L and F ending at 450 M);
shift range (5, 20, 50 M); conversion order (TI, IT); low-frequency cut (x_min 4, 6, 8, none; f_det 10 or 20 Hz);
frame padding (4, 8, 16); optimizer (bounded refinement vs parabolic peak interpolation); noise interpolation
(log-log vs linear PSD); prompt anchor on P instead of PR *(amendment: a test evaluation showed that PR = [100, 190)
contains the start of some reflected responses, so a PR anchor absorbs part of an early difference; PR stays the
production anchor as declared)*. A conclusion *survives* when every variant leaves it unchanged; otherwise it is
METHOD_DEPENDENT and the variants that change it are named. The variants are evaluated on the fine records without
uncertainty and are compared through the conclusions they change (nearest competitor, closest pair) and the relative
change of each statistic. Source dependence (S3, S5, O120 at the B0 points) is a third, separate category.

*(Second correction, 2026-12-12.)* The unknown-mass fit of section 5 has its own variants. They are computed on the
fine records of every unknown-mass pair and of the C* comparisons, and are kept apart by purpose:
* *numerical* (the same question computed differently; they also give the numerical term u_num of section 5): a
  quintic spline; the cubic spline through every second sample of b; Nelder–Mead refinement; refinements started a
  quarter step either side of their candidates; a grid twice as dense in μ and τ; a staggered grid;
* *question* (a changed assumption; descriptive, never added to the uncertainty): Lu starting at 180 or 200 M, or ending
  at 360 M; the 5 M Tukey gate; |τ| ≤ 20 M and |τ| ≤ 50 M, each on the shorter window its support allows
  ([190, 383.9] and [190, 353.9] M), each with the production fit recomputed on that window as its *control*, so that
  the change of window and the change of delay range are separated; the delay bound |τ| ≤ 5 M held at the BH prompt
  peak (150.99 M) instead of the source time, a changed timing assumption; the other member as the reference
  (reported with μ = M_a/M_b and labelled as swapped).

Each variant runs its own search. Its lowest minimum is mapped to the production coordinates (swap: μ = 1/μ′,
τ = −τ′/μ′; prompt clock: τ = τ_p + p(1 − μ)). It is "within one step" when it lies within 1 grid step of label 0 in
both coordinates. That measures how far the optimum moved, not whether the two optima share a basin.

The frame paddings 4 and 16 of the first correction have no counterpart: the phase is taken in the zero-extension limit
(section 5), whose convergence from finite frames is a test. The parabolic optimizer is replaced by Nelder–Mead, and
the 361-point μ grid by the dense and staggered grids. A pivot with the delay bounds remapped (τ_p = τ − p(1 − μ)) is
the same fit written in other coordinates; it is a test, not a variant.

## 9. Signatures that separate pairs

For each closest pair the stage-3 measurements (`signatures/results/signatures.json`) are compared one observable at a
time, each with its own uncertainty: the dominant late ringing component that is not BH-like (frequency, damping,
the mass-invariant quality factor, and the library pole branch it matches where stage 3 records one), residual onset,
residual amplitudes (prompt and late, over A_ref), the late residual peak time, packet times and spacing, and the
stage-3 class. No combined feature vector, no zero-filled missing mode and no covariance fitted to 14 points. Each
observable is labelled by what extracting it needs: a known source time; the matched BH waveform (to form the
residual); the mass, or nothing about it (mass-invariant); a window placed in t/M from the source time; nothing
about the overall amplitude (a ratio of two amplitudes in one record); or the model itself (model-internal, for
example the interface position), which no waveform comparison measures. *(Correction, 2026-12-12: the residual
amplitudes are peaks of |R| in PR = [100, 190) and L = [190, 500] M. A mass rescaling moves those windows across
the residual, so the amplitudes are equal-mass diagnostics of the stated windows, not mass-free observables.)* Most stage-3 observables are measured on the residual, so extracting them from data
also needs the matched BH waveform; this is stated with each. A pair difference is decided with the stage-3 rule
(`evidence.decide`, `within_rule`, K_SIG = 3): SEPARATES, WITHIN or LEVEL_DEPENDENT. Packet times carry only
refinement levels in stage 3 (no control, interpolation or method term), so they can be found WITHIN but never
SEPARATES (NOT_DECISIVE) *(amendment)*. The quality factor's uncertainty is propagated linearly from the component's
frequency and damping.

## 10. Failure states

UNDEFINED (a zero or unresolved norm in a normalized statistic), UNRESOLVED (statistic within 3 × uncertainty of
zero), BOUNDARY (optimum at the edge of its range), SUPPORT_LOSS (more than 5 % of a segment's norm moved outside the
window by the optimum, reported, not rejected), UNQUANTIFIED / REFINEMENT_ONLY (section 7), METHOD_DEPENDENT
(section 8), EXCLUDED (an entry outside the accepted 14). The unknown-mass fit (section 5) adds SUPPORT (a domain that
leaves a record's support: refused), SEARCH (a check finds another lowest minimum), MARK (the free fit above a tested
feasible mark), and MOVED, MERGED, UNCONVERGED and DEEPER for a labelled minimum in a realization. None of them is turned into a
number.
