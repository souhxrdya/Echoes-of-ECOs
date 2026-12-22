# Validation

What was checked, how, and with what result. The method is described in [METHOD.md](METHOD.md) and the
results in [RESULTS.md](RESULTS.md). Every rule below was fixed in the code before the runs it judges;
no threshold, window or order was changed to obtain a pass, and failed checks are reported, not removed.

## 1. Summary

| Check | Scope | Result |
|---|---|---|
| Convergence at three resolutions, declared order confirmed | all 16 entries, ECO and BH reference | confirmed (p = 3.86–4.07; GS 2.01–2.03) |
| Error budget of the observable ≤ 0.1 of its norm (late, full) | all 16 | met by all 16; largest accepted 1.5e-4 |
| Controls (time step, domain, model settings) | all sequences | full coverage; non-negligible ones counted in the budget |
| Hard checks of every record | all records | production records pass; the failed checks, all reported, are in diagnostic jobs (section 2) |
| Independent frequency-domain reconstruction | GS, WH (8 entries) | pass; each entry's larger (late or full) disagreement is 0.26–0.85 of the combined budget |
| Independent causal solver, original test | QH (4 entries) | pass at 10^8, 10^10, 10^12 (0.053%, 0.0083%, 0.0082% against 1%); fails at 10^6 (5.2%) by design: the two methods evaluate different kernels (section 6) |
| Independent causal solver, like-for-like test (same kernel and wall) | QH (4 entries) | pass at all four (0.0082–0.023% against 1%; section 6) |
| Independent method for the waveform | BS | none: stated gap |
| Reflection coefficients: variants and an independent solver | GS, WH | all 16 arrays agree to better than 1e-6 |
| Modes: spread under changed numerical settings | GS, WH | 19 verified (σ_num 1.7e-13 to 1.2e-12); one WH pole UNQUANTIFIED: its variants agree to roundoff (RESULTS.md, section 2) |
| BS modes | BS | withdrawn (section 5) |
| Status audit: every state re-derived from its evidence | catalogue and every result file | pass (`python -m eco_library audit`) |
| Full reproduction from the frozen equations | whole library | identical to the committed results (section 8) |

## 2. Convergence, controls and gates

Each sequence is computed at Δx = 0.2, 0.1 and 0.05 M. The observed order in the late window is 3.86–4.07
for the order-4 sequences and 2.01–2.03 for the gravastars (order 2 from the shell junction), within the
declared band of ±0.5. Every sequence has controls that change one setting at a time (time step halved;
left and right boundaries moved; for BS the background tolerance, profile sampling and domain; for QH the
Fourier settings), and the control coverage of every entry is complete.

The checks that fail are all in diagnostic jobs and are kept in the block reports: the replay of the
frozen notebook's BH record flags a causal-boundary warning (its domain is the notebook's own); the
published radius of mini boson star II does not match its own table (an inconsistency in print; the
mini BS I values match); and the BS turning-point check (B1) and the QH negative-lag screen (B2) are
the gates that make BS σ_c = 0.270963 and QH E_Pl M = 10^6 inconclusive.

The gates were audited on the actual waveforms of all 16 entries: no rule turned out too weak to keep,
and no run had to be repeated. The smallest margin between the end of an analysis window and the first
possible return of a signal from the computational boundary is 68.8 M.

## 3. Independent checks

**GS and WH: frequency-domain reconstruction.** The response is rebuilt from the BH signal and the
frequency-dependent reflection of the ECO interior, and compared with the direct evolution in the late
and full windows without fitting. The declared gate allows ten times the combined numerical budget of the
two constructions; the measured disagreements (for each entry the larger of the late and full windows)
are 0.26 to 0.85 of the budget itself, so the gate would pass even at factor 1; over both windows they
are 0.13 to 0.85 (`results/checks/transfer-gate-review.json`). The two constructions share the potential,
the initial data and the BH source run, and differ in the method of solution.

**QH: causal solver.** An independent time-domain solver with a reflecting wall in the near-horizon
region reproduces the production correction to 0.053% (10^8), 0.0083% (10^10) and 0.0082% (10^12) in the
late window, against a 1% gate. At 10^6 this original test fails by design, and the like-for-like test,
which gives both methods the same kernel and wall, passes at all four hierarchies (section 6).

**BS: no independent method.** The boson-star waveforms rest on convergence and controls only; an
independent-method comparison is a stated gap. The equilibrium itself agrees with the published
table (RESULTS.md, section 5).

## 4. Reflection coefficients

The outgoing solution is started from the asymptotic series (truncation error ≤ 1.3e-13) instead of a
plane wave, which removes a barrier-coefficient error of up to 9.7e-5 in the frozen notebook's shortcut.
Two variants (half step; start radii ×1.5) and an independent adaptive solver agree with the production
arrays to 2.5e-11 (GS interface: 3.0e-10), far inside the 1e-6 rule. Delays are quoted only where their
state is `RESOLVED`. The frequencies where they are not are listed per entry in RESULTS.md (section 3);
they are mostly barrier coefficients above Mω ≈ 0.8–1.0, and for the wormholes also interface
coefficients above Mω ≈ 0.8, where |R| becomes small and its phase can no longer be resolved or defined.
Some of these states differ between two computers at frequencies where the delay is ill-conditioned
(section 8).

## 5. Boson-star modes withdrawn

The baseline notebook's BS poles were followed into the library and tested by changing the radius at
which the interior solution is matched to the Schwarzschild exterior. Between 1.4 and 2.6 R99 they move
by 19–29%, while the condition number of the matching grows; their small numerical spread measured only
the root solver. They are therefore not modes of the star and are listed as withdrawn
(`results/checks/bs-mode-matching-study.json`).

## 6. Quantum horizon at E_Pl M = 10^6: a failed test, not a failed model

**The original test and its record.** The original independent check compared the production correction
with a causal PDE that reflects at a wall in the near-horizon region (x_s = −40 M), and required
agreement to 1% in the late window. At E_Pl M = 10^6 the two differ by 5.2% (5.17–5.21% at the three
resolutions), and the difference neither shrinks with resolution nor with a longer Fourier period. The
entry keeps the state INCONCLUSIVE that this predeclared rule gives. The label is retained as the record
of that test, with its explanation, and the original study file is kept unchanged
(`results/historical/qh-1e6-study/`). The failure is a property of the test, not of the computation: the
two methods evaluate different kernels.

**Two prescriptions.** The production response applies R(ω) on the real axis (METHOD.md, section 7).
Continued from ω > 0, R has poles at ω = iκ(m + ½) in the upper half plane, so its kernel K(t) keeps a
leading edge at negative lags, (κg/64E′) e^{κt/2} for t < 0 from the lowest pole. The wall PDE convolves
the incoming wave at x_s with the kernel at lags ≥ 0 only, so it omits that edge. At E_Pl M = 10^6 and
x_s = −40 M the omitted edge is 2.5e-3 of the kernel's L2 norm, and 5.2% of the late correction. Every
causal wall omits it: across the admissible planes x_s = −35 to −44 M the original statistic is 1.49% to
13.8%, so no wall position passes a 1% gate at 10^6. It falls with the hierarchy: 1.7% at 3 × 10^6, 0.52%
at 10^7, and 0.036–0.062% at 10^8, below the gate.

**The like-for-like test.** The redesigned test gives both methods the same kernel and the same boundary:
the frequency-domain construction is rebuilt with the kernel at lags ≥ 0 at the wall plane, and compared
with the wall PDE, for every QH entry inside its library block (catalogue field
`like_for_like_validation`). It passes at every hierarchy and plane studied. In the study's plane scan
(production step 0.05 M, PDE step 0.025 M) the difference is 3.3e-4 of the correction at 10^7 and above,
3.5e-4 at 3 × 10^6 and 3.9e-4 at 10^6, and it varies by about 1% between the planes. Per entry, at the PDE
steps 0.05, 0.025 and 0.0125 M, the late difference at 10^8, 10^10 and 10^12 is 1.31e-3, 3.29e-4 and
8.21e-5, falling fourfold per halving of the step: it is the second-order discretisation error of the wall
PDE. At 10^6 it is 1.33e-3, 3.94e-4 and 2.32e-4: the last halving lowers it only 1.7-fold. The part that
the step does not remove, 2.2e-4, is an error of the frequency-domain side and is explained below. The
difference stays 43 times below the 1% gate. The like-for-like
comparison quoted in the review of the original study (0.16–0.18% at its coarsest resolution) is of the
same size as the 0.13% found here at the coarsest PDE step. This test was designed after the original one
failed; it changes no entry's state. The original difference is the leading edge plus this numerical
difference. That decomposition cannot decide anything by itself: by the triangle inequality its residual
is never larger than the like-for-like difference, whatever the numbers, so the catalogue records it as a
consistency check only. The classification (`validation_assessment`, recomputed by the audit) asks
instead whether the leading edge alone fails the original gate. A failed original test is
ORIGINAL_TEST_FAILED_BY_DESIGN only if the like-for-like test passes and the leading edge, resolved above
the FFT floor (MEASURED), exceeds the 1% gate on the original test's normalisation (the late PDE
correction): an exact causal wall would then fail the original test too. Otherwise it is UNEXPLAINED, and
a failed like-for-like test is LIKE_FOR_LIKE_FAILED. At 10^6 the leading edge is 5.207% of the late
correction (MEASURED) against the original difference of 5.206%, a residual of 1.3e-5, within the
like-for-like difference: the entry is ORIGINAL_TEST_FAILED_BY_DESIGN. At 10^8 to 10^12 both tests pass
(BOTH_TESTS_PASS).

**The step-independent part at 10^6.** The late difference at 10^6, 1.3295e-3, 3.9351e-4 and 2.3238e-4 at
the PDE steps 0.05, 0.025 and 0.0125 M, consists of the second-order part of the other hierarchies
(1.3140e-3, 3.2853e-4 and 8.2118e-5 at 10^10) and a part that does not depend on the step. The two are
uncorrelated, so their norms add in quadrature, and the second is 2.17e-4 of the late correction. Until
2026-12-22 this section gave it as an open term of about 2e-4 (1.79e-4 or 1.99e-4, from fits that add the
norms linearly), with an unidentified origin.

It comes from the outer end of the barrier integration (`results/checks/qh-outer-end.json`). The
frequency-domain side takes the barrier's coefficients from a plane wave started at x_R = 200 M, which cuts
the potential off there. The cut reflects the fraction V(x_R)/(4ω²) of an outgoing wave, 2.9e-4 at the late
response's mean frequency, and this copy reaches the observer at x_o = 95 M a time 2(x_R − x_o) = 210 M
after the wave itself. At 10^6 the first return crests at 285 M, so its copy should crest at 495 M, at the
end of the late window (190–500 M). The step-independent part crests there, with 3.1e-4 of the first
return's crest, and all but 5e-6 of its squared norm lies after 430 M. At 10^8 and above the copy's crest
falls after the window. With x_R moved to 300, 400 or 600 M and nothing else changed, the step-independent
part falls to at most 4e-7, and the late difference becomes 1.31e-3, 3.28e-4 and 8.19e-5, fourfold per
halving as at the other hierarchies. The comparison is therefore limited by the PDE step alone once the
copy is moved out of the window.

The effect was already in the entry's error budget. The library's own control with x_R = 300 M, made for
every entry, had recorded the same change in the production response, 2.15e-4 of the late correction at
10^6 and at most 1.8e-6 at the other hierarchies (catalogue field
`observable_resolution.late.non_subdominant_controls_relative`), and it makes up nearly all of the 2.2e-4
that RESULTS.md, section 1, lists as that entry's late budget. Stage 3 met the same copies in its long
record at 10^8 and uses x_R = 600 M there (`signatures/README.md`). The production value stays at 200 M:
in the validated domain, 10^8 to 10^12, the copy changes the late correction by at most 1.8e-6. The
stored waveform at 10^6 contains it. In the like-for-like response the copy is 0.29 of the correction at
470–490 M and 1.7 times the correction at 490–510 M (rms), so the end of that record, after about 470 M,
should not be read as signal. The entry is INCONCLUSIVE and supports no claim. No gate, state or
classification changes: the like-for-like test passes on its predeclared rule, and the residual of the
decomposition (1.3e-5) lies within the like-for-like difference. The study was made after the term had
been seen, and its numbers are estimates, not bounds.

**Conventions, contour and stability.** These checks are in `results/checks/qh-kernel-study.json`
(`scripts/studies/qh_kernel_study.py`):

* the closed form of R agrees with the library to 4.6e-13 on 4000 frequencies of each sign;
* the residues at iκ(m + ½) agree with the formula to 5e-15, and the argument principle on a rectangle
  around iκ/2 counts −1 (one pole, no zero);
* with the e^{−iωt} convention the FFT kernel at negative lags equals the residue sum to 1.5e-4, and to
  9.6e-6 at four times the Fourier period, which fixes the sign of the convention and the direction of
  the contour;
* a Laplace (Bromwich) inversion along Im ω = 0.2, above the pole, is causal, but it equals the Fourier
  kernel minus the leading edge continued to t > 0, which grows as e^{κt/2} (e-folding time 8 M;
  agreement 1.9e-8). A causal version of the prescription is therefore unstable, and the bounded
  production version is acausal at the level of the leading edge.

**What this means for the entry.** The production response at 10^6 is a correct evaluation of the
prescription: the like-for-like test passes, and the leading edge is resolved and quantified. The
prescription itself responds before its cause at this hierarchy, by 5.2% of the late correction at x_s =
−40 M. That is a statement about the model, not a numerical failure. Validated QH statements stay limited
to E_Pl M = 10^8 to 10^12 at γ = 1, where the original test also passes.

**Negative-lag fractions and their floor.** The FFT estimates the negative-lag fraction from a periodic
kernel. Its period is the record length N h (N = next power of two of at least 32 times the samples and
at least 32768: 26214.4 M at h = 0.05 M, with no window). The periodic kernel folds the tail of the
causal kernel back into the negative lags, and this wrap-around floor is estimated from the same
construction at period 4N (2.7e-5 at the production period, 3.3e-6 at four times it). A value counts as
MEASURED only if it is at least ten times its floor; otherwise it is an upper limit
(UPPER_LIMIT_NUMERICAL_FLOOR). Every QH entry carries this label, and the leading edge per entry inherits
it:

| E_Pl M | residue value | FFT, period 26214.4 M | FFT, period 104857.6 M |
|---|---|---|---|
| 10^6 | 2.52e-3 | 2.51e-3 (measured) | 2.51e-3 (measured) |
| 10^8 | 2.52e-5 | 4.35e-5 (upper limit) | 2.55e-5 (upper limit) |
| 10^10 | 2.52e-7 | 3.51e-5 (upper limit) | 4.34e-6 (upper limit) |
| 10^12 | 2.52e-9 | 3.52e-5 (upper limit) | 4.34e-6 (upper limit) |

The values 4.3e-6 at 10^10 and 10^12 in the original study were these floors, not measured fractions.

**What `state` means in these two catalogue fields.** In `like_for_like_validation.by_level` and
`leading_edge.finest_level`, `"state": "MEASURED"` says only that the number was computed (its opposite
there is INCOMPLETE, or UNQUANTIFIED when the record is too short; `offfiducial.qh_leading_edge`). It does
not say that the number is a resolved measurement. Two kinds of rows carry it although they are not
measurements. (1) The prompt and ringdown ratios of both fields are 2.8e3 to 9.1e5 at every QH entry: they
are normalised by the PDE correction in those windows (100–190 M and 150–190 M), which is thousands of
times smaller than the difference. They are not acceptance windows (`ACCEPTANCE_WINDOWS` = late and full),
and no gate, classification or later stage reads them. (2) At 10^8, 10^10 and 10^12 the leading edge is
not resolved above its FFT floor, and at 10^10 and 10^12 below the decomposition residual (late window:
1.25e-5 against 7.05e-5 at 10^10, 7.45e-6 against 7.50e-5 at 10^12); those rows carry `value_state`
UPPER_LIMIT_NUMERICAL_FLOOR, which is the field that says whether the edge is resolved, and the
classification (`validation_assessment`, from `catalogue.qh_assessment`) reads `value_state`, not `state`.
`value_state` is the kernel's label for the whole entry, copied to every window. The catalogue is left
unchanged: renaming the field would change the frozen library code and its hashed outputs, and with them
every later stage, for no change of any decision.

## 7. Robustness

* **Source width:** at the B0 points (σ = 3, 4, 5 M) the residuals change by 28–48% per unit of width:
  results hold for the stated experiment only.
* **Observer position:** moving the observer from r* = 95 to 120 M changes the late residual at fixed
  retarded time by about 2%, at the B0 points and at the edge points GS 0.49 and WH 2.0005; orders and
  budgets are unchanged (`results/checks/edge-robustness-o120.json`).
* **Source position:** not studied.
* **Record length:** for each entry, the length a record would need to follow the slowest verified mode
  (`results/checks/record-length-requirements.json`); the slow WH decay, the GS 0.49 ringing beyond 1.3
  decay times and the later QH packets are outside the 520 M records. At WH 2.0005 the longest-lived pole
  (decay time 4.1e6 M) has an unquantified spread and is not used, so the length given there (1.1e5 M) is
  a lower limit. The WH round trip is taken from barrier peak to barrier peak through the throat and back
  (31–68 M), because the corrected throat transmits almost completely; with the earlier coefficient it
  was taken to the throat and back.

## 8. Reproduction

`python -m eco_library reproduce` recomputes the whole library from the frozen notebook's equations,
and `python -m eco_library compare` checks the result against `results/`: every number, string and array
must agree to 1e-12 (relative); only provenance fields
(file names, checksums, the producing commit, and the number of archive files hashed) are excluded,
listed in `eco_library/pipeline.py`.

The committed results were produced by such a reproduction with the code in this repository, after the
wormhole throat correction (`docs/JUNCTION.md`), on Windows (CPython 3.11.9, numpy 1.26.4, scipy 1.15.3,
h5py 3.13.0). `compare` passes against that reproduction, and the walkthrough re-runs the jobs of WH
2.005 and finds its entry bitwise identical.

The results before the correction were produced on Linux (CPython 3.10.12, the same numpy, scipy and
h5py). That is the one comparison between two computers available, and it shows that the 1e-12 rule holds
there only for the quantities that are not themselves at the floating-point floor
(`results/checks/wh-junction-impact.json`). Between the two, the GS, BS and QH entries keep every state
and reason; their signals and reflection coefficients agree to 3.1e-14 of their scale, and the delays to
2.1e-8. Quantities that are differences at the floating-point floor differ by more: the relative
differences between a production run and a control run, of order 1e-11 to 1e-8, by up to 23% of
themselves; the delay uncertainties σ_τ by up to 39%; the mode spreads σ_num by up to 0.3%; observed
orders and budget fractions by up to 4e-4. At BS 0.22 two controls (BS_BVP_TOL, BS_HALF_TIMESTEP) now
exceed a tenth of the refinement estimate of their own sequence, so the late budget lists them as not
subdominant; they move its fraction of the norm from 4.9726e-8 to 4.9731e-8. At a few frequencies where a
barrier delay is ill-conditioned its state changes (GS 0.47 and 0.49, WH 2.02 and 2.05; RESULTS.md,
section 3). On another computer `compare` therefore reports differences of this kind; they are expected,
and the states do not depend on them. The earlier wormhole results are kept in `results/historical/`
(section 9).

## 9. The supporting studies

The studies behind sections 3–7 are not part of `reproduce`; their results in `results/checks/` are
inputs of the catalogue. Their scripts are in `scripts/studies/` (each states its usage in its first
lines), and the robustness runs use `python -m eco_library robustness`. Some study files combine script
output with blocks written from it by hand; the scripts say which. The wormhole-junction studies
(`docs/JUNCTION.md`, section 5) check the model and are not inputs of the catalogue.

| File | Study | Script |
|---|---|---|
| `transfer-gate-review.json` | margins and independence of the GS/WH frequency-domain check | `scripts/studies/transfer_gate_review.py` |
| `bs-mode-matching-study.json` | BS poles against the matching radius | `scripts/studies/bs_mode_matching_study.py` |
| `qh-kernel-study.json` | QH conventions, poles and kernels, the original and like-for-like tests across planes and hierarchies, negative-lag fractions with their floor labels (section 6) | `scripts/studies/qh_kernel_study.py` |
| `qh-outer-end.json` | the part of the like-for-like difference at E_Pl M = 10^6 that does not fall with the PDE step, against the outer end of the barrier integration (section 6) | `scripts/studies/qh_outer_end.py` |
| `waveform-audit.json` | gates on the waveforms of all entries | `scripts/studies/waveform_audit.py` |
| `edge-robustness-o120.json` | observer moved at the edge points | `scripts/studies/edge_robustness_report.py` |
| `record-length-requirements.json` | record length per entry | `scripts/studies/record_length_requirements.py` |
| `robustness-report-summary.json` | source width and observer at the B0 points | `python -m eco_library robustness`, `scripts/summarize_robustness.py` |
| `long-record-check-wh.json` | WH 2.005 recorded to 1000 M | `scripts/long_record_check.py` |
| `wh-junction-derivation.json` | symbolic derivation of the throat junction (41 checks) | `scripts/studies/wh_junction_derivation.py` |
| `wh-pole-census.json` | every WH pole of both throat coefficients in the search region | `scripts/studies/wh_pole_census.py` |
| `wh-smooth-throat-limit.json` | thin limit of a smooth throat | `scripts/studies/wh_smooth_throat.py` |
| `wh-td-poles.json` | poles extracted from the WH time-domain records | `scripts/studies/wh_td_poles.py` |
| `wh-junction-impact.json` | the results before and after the throat correction, entry by entry | `scripts/studies/wh_junction_impact.py` |
| `wh-junction-literature.json` | the junction against Pani et al. (2009), Cardoso-Franzin-Pani (2016), Chen-Tian-Zhang (2026), Pitre-Schneider-Poisson (2026) and Pani et al. (2018), symbolically (9 checks; JUNCTION.md, "Relation to earlier work") | `scripts/studies/wh_junction_literature.py` |
| `wh-published-table.json` | the 19 published axial frequencies of Yang, Xia and Miao (Table 6) against the even poles of the printed coefficient, those poles continued to the corrected coefficient, and time-domain records with both coefficients at three of the radii (JUNCTION.md, section 5) | `scripts/studies/wh_published_table.py` |
| `wh-stage1-scan.json` | stage 1's wormhole r0 scan run with the corrected coefficient and the code of the historical notebook (read from Git), made before the notebook was corrected, with a control run that reproduces the historical stage-1 tables (JUNCTION.md, section 5) | `scripts/studies/wh_stage1_scan.py` |

`results/historical/` keeps the superseded results unchanged, with their SHA-256 (its README): the
catalogue, wormhole entries and study files made with the earlier throat coefficient, and the original QH
study at E_Pl M = 10^6 (`qh-1e6-study.json`, made by `scripts/studies/qh_kernel_screen.py` and
`scripts/studies/qh_pde_wall.py`).
