# Handoff for independent review: signature atlas, closure pass

Reviewer: please re-derive, do not trust. §0 is the latest pass (a bounded correction and presentation pass after
an independent rerun of commit e4671ca, with a final wording correction after c7593b9 in its item 6); §1–§8 record the
closure pass that answered the review of the first atlas
(seven items). Everything is reproducible with the commands in §7 (Python 3.11.9, NumPy 1.26.4, SciPy 1.15.3,
h5py 3.13.0, Matplotlib 3.10.3, Windows). Inputs: `response-library/results` at catalogue SHA-256 `c62d01fd…3995`,
unchanged (`python -m eco_library audit` → PASS before and after); nothing under `baseline/` or `response-library/`
was modified, and no solver was changed. Rules `signature-rules/5`, package 0.5.0. Test counts are in §7.

**Layout (after fa3eebf).** This record is technical documentation; the findings are in the atlas
[README](../README.md). After the passes below, the code was reorganized into the two stages without any change to the
physics, thresholds, algorithms, classes or claim statuses: the atlas and figure code (`atlas.py`, `figures.py`) moved
from `signatures/eco_signatures/` to the stage-4 package `signature-atlas/eco_atlas/`; the atlas and figure tests
(`test_closure_atlas.py`, `test_closure_figures.py`, `test_closure_levels_atlas.py`, `test_closure_bh_undecided.py`,
and the atlas checks of `test_closure_interp.py`, `test_closure_controls.py` and `test_library_regression.py`) to
`signature-atlas/tests/`; and this file from `signature-atlas/HANDOFF.md` to `signature-atlas/docs/`.
`python -m eco_signatures` now produces the stage-3 results only and `python -m eco_atlas` the atlas and the figures
(§7). The sections below name files where they were when each pass was made.

## 0. Bounded correction and presentation pass (after e4671ca)

An independent rerun of e4671ca passed 2529 tests and 53 subtests, `verify` reproduced all 17 compared outputs
(the nine figures included), the frozen-library audit passed, and comparisons recomputed from the saved QH causal-PDE
runs supported the five long-record packets. Five requests followed. No threshold, solver, protected folder or claim
status changed in answering them.

**1. The long-QH endpoint.** The discrepancy was reproduced. The analysis grid ended at 984.97 M (RECORD_EDGE_M = 15 M
before the 1000 M record end), and `packet_windows` removed RECORD_EDGE_M a second time. The last window therefore
ended at 969.92 M, while the documents said "analysed to 985 M". The second exclusion was not intentional: it made up
for the truncated grid, because the crest envelope's running maximum (one carrier period, about 20 M) needs samples
beyond the last window edge. There is now one convention, `qhlong.endpoints()`, recorded in `qh_long_packets.json`
under `record.endpoints`:

* (a) record coverage, [0, 1000] M: every record read must start at 0 and end within one native step of the declared
  length;
* (b) envelope samples: the analysis grid runs to 999.95 M, the last grid time inside every record read (the earliest
  record end is the construction control `half_dt-medium.npz`);
* (c) packet search: from the QH causal onset t_c(8) = 198 M to 985 M, with no window edge beyond 985 M; the record's
  last 15 M are its one edge zone, excluded once;
* (d) record-edge sensitivity: the envelope variant from the record cut at 985 M, part of the method term of amplitude,
  peak time and FWHM.

The endpoints are derived from the records actually read and the named settings. The true search coverage is
198–985 M; before it was 198–969.92 M. Tests (`LongQHEndpoints` in `tests/test_closure_signatures.py`) check (a)–(d)
from validated record spans. A synthetic separated packet at 978 M is found and its window ends at the search end;
under the old double exclusion it was missed. Boundary cases are covered: a peak at the last grid time inside the
interval and one step beyond it, a maximum before the causal onset, a record short of its declared length or not
starting at 0, and the edge variant equal to the record cut at 985 M. Everything affected was recomputed (`all`,
then `verify`). The changes, with every claim and clause status unchanged (QH-3 UNDETERMINED, packets 1–5 supported):

* Packet 5's window now ends at 984.97 M instead of 969.92 M:
  * amplitude 3.4012e-9 → 3.4039e-9 A_ref (+0.08%), uncertainty 1.7e-11 → 3.1e-11;
  * peak time 932.050 ± 0.589 → 932.115 ± 0.598 M; centroid 927.42 ± 1.82 → 927.46 ± 0.52 M;
  * FWHM 58.28 ± 1.29 → 58.19 ± 0.90 M; ratio to packet 4 0.1432 (± 0.79%) → 0.1433 (± 1.19%);
  * spacing 148.63 ± 0.87 → 148.70 ± 0.88 M;
  * forward prediction 4.70e-4 → 5.10e-4 of max|c| (control sensitivity 2.1e-5, window-edge term 1.3e-5), still within 0.05;
  * support (peak / local uncertainty 276) unchanged.
* The analytic envelope and the whole-record identity see the longer grid:
  * packet 4's peak time 783.415 → 783.416 M, amplitude 2.37567e-8 → 2.37561e-8 A_ref, spacing 148.173 → 148.174 M;
  * the construction-identity mismatch of packets 3, 4 and 5 changes 7.1e-6 → 7.6e-6, 8.1e-6 → 1.46e-5 and
    5.9e-5 → 1.05e-4 (descriptive);
  * packets 1–3 otherwise change by less than 1e-7 relative.
* Packet 2's forward prediction is unchanged (0.0289 + 0.0228 > 0.05: not decisive), and so are the artefact-control
  copies.

**2. QH and the BH ringing.** The atlas gave "record = BH signal + stored correction" as the reason QH keeps the BH
ringing. That describes how the record is stored and is no evidence about the total signal. Mark et al. (2017,
arXiv:1706.06155, v1) were read; the request's "§IV.1" is their §IV A, "New Modes". In their model (a test scalar field,
a Schwarzschild exterior and a reflecting boundary with a reflection coefficient R̃(ω)) the early total waveform is the
BH waveform, ringing at the BH frequencies until the reflections return (§III D). The BH frequencies are not poles of
the full Green's function, because the poles of its two terms cancel (§IV A, Eq. 2.17). Their footnote 2 adds that
showing a complex pole requires examining the transfer function in the complex ω plane. The cancellation is not
carried over: it would need the QH reflectivity continued to complex frequency, and this implementation gives it on
the real axis through |ω| with no validated continuation.

The text is narrowed to what is measured, a finite window of the total. Over 100–198 M, the correction's RMS is below
its assessed RMS numerical floor (PRE_ONSET NOT_RAISED; 198 M is t_c(8)): a window RMS, not a bound on each sample
(item 6). The correction first reaches 1e-6 A_ref at 282.5, 319.3 and 356.1 M (E_Pl M = 10^8, 10^10, 10^12), a
crossing measured on every refinement level with its threshold above the floor (`measures.onset`). Until then the
total equals the BH waveform to better than 1e-6 A_ref. No mode is extracted from the QH total, so nothing is said
about a BH-frequency component after the correction arrives, nor about the poles of the QH Green's function. BHQ-1's
caveat reads both measurements from `signatures.json` (item 6). NARRATIVE §1 and §6 follow; §6 now has separate rows
for the late residual, its modal content and the total signal.

**3. Scope wording** (no evidence rule changed).

* **QH-3.** It no longer says "no echo-train class is assigned from one parameter point". A single record could
  satisfy a waveform classification, but the E0 classes are not applied to this targeted record. QH-3 decides support
  and loop recurrence clause by clause and names the criterion it leaves open: packet 2's forward prediction,
  0.0289 + 0.0228 > 0.05, from the first packet's tail in the comparison window. It also states that one record
  establishes nothing about other E_Pl M, γ or sources.
* **Wormholes.** "Wormholes are not echoes" (NARRATIVE §3) now reads: no clean separated echo train under our criteria
  in the sampled E0 records. NEG-1's own statement already lists its criteria and is limited to the E0 records.
* **QH continuation.** "The prescription has no complex-frequency continuation" and "none is computed or defined" (the
  QH-1, QH-2 and QH-3 caveats, `signatures.json`, `classify`, fig5 and the documents) now read: this implementation has
  no validated complex-frequency continuation of its reflectivity.
* **Kinds of number.** The README and NARRATIVE distinguish assessed uncertainties (estimates, not bounds),
  descriptive finite-resolution comparisons (NON_ASYMPTOTIC level spreads, never uncertainties) and thresholds. No
  rigorous error bound is claimed.

**4. Presentation.**

* **Entry points.** The atlas README covers the question and experiment, what was computed, the findings, literature
  agreement against this study's additions, the open questions, figure captions (total, residual or modal content),
  the scope, the reading order, and what the checkout holds against what regeneration needs. NARRATIVE is the second
  document, and the repository README points to both.
* **Figures.** fig2, fig8 and fig9 were redrawn for document size, with text at least about 0.72 × the figure width
  (points per inch), which stays legible at about 1000 px. Their per-item audit notes are recorded with the figure's
  outcome (`figures_status.json`, "notes") instead of drawn. fig9 marks the search interval and the edge zone and draws
  a compact packet table, adding the peak time with its uncertainty; the full table is in its notes. The figure tests
  read the drawn texts together with those notes.

**5. Validation** (§7). The full test suite passed (2535 tests, 53 subtests). `verify --workers 8` regenerated every
output from the raw inputs and found all 17 compared outputs identical, the nine figures included. The library audit
passed, and `git status -- baseline response-library` is clean.

**6. Final wording correction (after c7593b9).** An independent check of c7593b9 noted that `warnings_.pre_onset()`
compares the correction's RMS over the window with the RMS of its assessed floor (NOT_RAISED: RMS / floor below
PRE_ONSET_TRIGGER_SNR = 1). It is not a pointwise test. NARRATIVE §1, item 2 above and the BHQ-1 caveat said the
correction was "below its numerical floor" over 100–198 M, which reads as a bound on each sample. They now say: over
100–198 M, the correction's RMS is below its assessed RMS numerical floor (RMS / floor 0.41–0.53 against a COMPLETE
floor at the three accepted points). The separately measured statement is kept, and the caveat now names where its
search starts: after 20 M the total stays within 1e-6 A_ref of the BH waveform until the measured crossings.

The caveat generator also printed "not recorded" inside a sentence that still affirmed agreement. It is now
`atlas._qh_total_window`, which makes each statement only at the accepted QH points whose own record supports it:
* the RMS statement needs NOT_RAISED with a recorded window, a quantified floor and RMS / floor below 1;
* the 1e-6 statement needs a crossing measured on every refinement level with its threshold above K_FLOOR × a COMPLETE
  floor.

Every other point is named with its reason (not recorded, NOT_RUN, NOT_APPLICABLE, RAISED, CONFIRMED, CLEARED,
BELOW_FLOOR, FLOOR_UNKNOWN, NOT_FOUND, an incomplete floor, or a NOT_RAISED record whose own numbers do not show it),
and nothing is affirmed there; a malformed record reads as not recorded. The regression tests `test_bhq1_qh_note_*` in
`tests/test_closure_atlas.py` cover complete, missing, malformed, untested, raised, internally inconsistent and
partially available records.

This corrects wording and the generation of a caveat. No waveform, threshold, class, claim status or conclusion
changed. Of the outputs, only the BHQ-1 caveat (`atlas.json`, `CLAIMS.md`) and the recorded hash of `atlas.py`
(`atlas.json`, `figures_status.json`) changed, besides the generation time in `atlas.json`. After it the full test
suite passed (2558 tests, 53 subtests), `verify --workers 8` found all 17 compared outputs identical, the library audit
passed, and `git status -- baseline response-library` is clean.


## 1. How the review was handled

Each item was first reproduced (scratch scripts, and the adversarial tests named below, which mutate evidence and
check the downgrade); then the method was changed, never the narrative alone, and no test asserts a stored JSON value.
Every output was regenerated from the raw inputs and `verify` reproduces it. No threshold was tuned; where a rule was
wrong it was replaced by its principle, named below. An adversarial re-audit of the regenerated outputs (one auditor
per item, then an independent verifier that tries to refute each of that item's findings) was run before handing back (§2, item 8).

## 2. What was corrected

**Item 1, evidence and claim logic.**
* `controls.compare` requires the Re and the Im uncertainty separately, each composed by `evidence.combine` from
  refinement, method and controls terms on both sides; an unknown term makes the row UNQUANTIFIED (the comparison
  within the known terms is kept as a descriptive record), a NON_ASYMPTOTIC ladder is decided on each refinement
  level (LEVEL_DEPENDENT when the levels disagree: not decisive; the levels rule under item 2). Matching is
  one-to-one (Hungarian) in both directions; an unmatched pole is MOVED, NOT_SEEN or NEW, never dropped.
* `rootcheck.check_component` keeps an unknown sigma as None (ROOT_FOUND, never CONFIRMED or TENSION on a zero); a
  component lost in a control leaves the comparison UNQUANTIFIED. The family is ambiguous only when two or more
  parities have roots that the comparison cannot separate from the component; a parity whose root the comparison
  decides BEYOND on some axis on complete terms (root VERIFIED_BY_VARIATION, every component term known, controls
  ASSESSED) has found another pole of its parity, recorded in `other_family_roots`; WITHIN, LEVEL_DEPENDENT or
  incomplete terms never separate a root, so the parity stays ambiguous. The previous rule counted every converging
  parity, so at WH 2.005 the odd solver's root 0.836 − 0.343i (0.33 from the component 0.5796 − 0.1366i, whose even
  root lies 9.6e-6 away) made UNL-1 undetermined. fig2's note on a root check decided on the refinement levels states
  the terms that decision used (the component's method and controls terms, or its known terms on a REFINEMENT_ONLY
  row, plus the root's σ_num).
* CTL-1 has one clause per E0 object pole and per new control object component.
  * A pole not recovered in a control passes only as "not recovered above the control's bracketed injection
    threshold", and only when its whole expected amplitude range lies below that threshold.
  * The range is the pole's E0 amplitude times the excitation ratios (control/E0) of the two matched object poles
    adjacent to it in Re(ω²). For a Gaussian source the log of that ratio is linear in Re(ω²).
  * Outside the matched poles' span, or with fewer than two matched poles, the ratio is not bracketed by any
    measurement and the clause is UNTESTED (`controls._expected_range`). The extreme ratios are never applied to an
    arbitrary frequency.
  * A range that straddles the threshold, or no threshold, is UNTESTED; a range above a COMPLETE threshold is a FAIL.
  * A new control component is judged the same way against E0's recovery threshold.
  * An unobserved component is never read as a changed pole, nor silently passed.
* NEG-1 is decided from each entry's packet evidence (completed search on all three levels against a quantified
  pointwise floor; rejected crest maxima counted as possible packets), not from class labels.
* QH-3 is decided from per-packet clauses, never from a stored class: support against the complete assessed local
  uncertainty, and a forward prediction with its control sensitivity and its comparison-window edge term. It needs two
  supported packets and the raw records.
* Every clause carries an evidence basis; a FAIL needs a COMPLETE basis, a tolerance test fails only when every level
  exceeds the tolerance by more than its uncertainty, a producer's stored PASS/FAIL is never read as decisive, and no
  claim, figure or summary says "absent". The four cases are kept apart: a completed search with nothing above a
  quantified floor (NO_SIGNAL, not recovered above A_thr, NEGATIVE); a failed or unquantified search (FLOOR_UNKNOWN,
  UNQUANTIFIED: UNTESTED); a detected feature (a positive finding only on a COMPLETE floor); a comparison that could
  not be made (UNQUANTIFIED, not comparable: UNTESTED).
* Tests: `tests/test_closure_atlas.py`, `test_closure_classes.py`, `test_closure_controls.py` (Sigma, PoleRows,
  Thresholds, RootCheck), `test_closure_signatures.py`.

**Item 2, numerical uncertainty.**
* Every floor has separate refinement, controls, interpolation (and, for fitted quantities, method) terms, each with
  a state; a floor is COMPLETE only when all are assessed, REFINEMENT_ONLY results are kept and labelled, and an
  unknown term is never zero (`evidence.py`). NON_ASYMPTOTIC level spreads are labelled DESCRIPTIVE_SPREAD.
* Controls: the library's 26 systematic control jobs were re-run with its own block runner for all 16 E0 points
  (`runs/E0-B0..B3`) and for each control experiment (`runs/S3-B0`, `S5-B0`, `O120-B0`); they enter as actual
  control-difference waveforms, only where the re-run reproduces the exported levels to 1e-12 (`numerics.py`). The
  empty `observable_resolution` no longer gives a zero controls RMS: without these runs the term is NOT_ASSESSED.
* Non-QH residual floors: max(e_ECO + e_BH, e_res) sample by sample (no ECO/BH cancellation credited); QH graded on
  the stored correction. Pointwise floors are graded per segment (never 2× a window RMS); identical levels give an
  undefined floor (no spectral line or pulse can be "above" it); a zero floor is not a known floor.
* Scalars (frequencies, damping, delays, amplitude ratios, energies) get their refinement term from their own three
  values and their controls term from the observable recomputed on the control records, in their own units.
* The QH hierarchy delay and shape mismatch (QH-1) now carry, besides refinement, a systematic-controls term (each
  record's own control waveforms applied to that record alone, summed over controls and both records: no correlation
  between the two runs credited), an interpolation term and a method term (delay, 1.9e-4 M: the largest change over the
  window enlarged from ±60 to ±100 M in 0.25 M steps (QH_SHIFT_WINDOW_SCAN), a log-parabolic peak, a normalized
  cross-correlation, a least-squares phase-factor fit, and the estimator's error on an exact copy; mismatch: a
  cubic-spline shift); a control that is not finite where it is read makes the
  term LOST_IN_CONTROL (unknown, never zero). A window that cuts into the packet (±40 M) is not a variant of the
  estimator: its bias (6.5e-3 M) is reported descriptively (`delays._hierarchy_terms`). QH-1 moved from
  REFINEMENT_ONLY to a COMPLETE basis. An unknown other term never enters QH-1 as zero (`atlas._other_terms`, for the
  delay on its estimate or on its levels and for the mismatch): every term known gives a COMPLETE basis; the controls
  NOT_ASSESSED alone keeps the known interpolation and method terms on a REFINEMENT_ONLY basis; any other unknown term
  (method, interpolation, LOST_IN_CONTROL) decides nothing.
* Pulse searches report realized limitations only (FLOOR_UNKNOWN at a crest maximum on an unknown floor,
  LEAKAGE_LIMITED when the local support test rejected a maximum, counted downstream as a possible packet).
* **Levels rule** (`evidence.decide`). A NON_ASYMPTOTIC ladder's level spread max(d_cm, d_mf) is kept in every record
  (DESCRIPTIVE_SPREAD) but never used as an uncertainty, neither in a decision nor in a stated ±. A decision on a
  quantity computed from ladders is made on the Richardson-type estimate when every ladder is CONVERGED (ESTIMATE); on
  each of the three refinement levels, with the other terms alone, when some ladder is NON_ASYMPTOTIC (LEVELS: the same
  index on every input; the outcome the three levels share, else LEVEL_DEPENDENT, which decides nothing); and not at
  all when a ladder is UNQUANTIFIED or another term is unknown. It is applied at every decision site: mode matches
  (SEEN_LEVEL_DEPENDENT), root checks (ROOT_FOUND_LEVEL_DEPENDENT), control pole rows and their known-terms
  comparison, the BH-ringing comparison, the loop-delay rows, BH_DEFICIT, amplitude measures, ratios and packet
  support, BH-likeness, the TRAPPED share, the lifetime qualifier, the WEAK amplitude terms, the GS-2/WH-2 trends and
  the atlas clauses and figures. The GS-1, WH-1 and UNL-1 statements say how many of their comparisons were made on
  the levels (none, 1 of 15 and 2 of 6), and QH-2 reports the forward prediction's peak-time shift and amplitude ratio
  on each level beside the other-terms ±. Effect on the regenerated outputs, compared state by state with the outputs
  before this rule: no class changed, and no claim status changed except UNL-1 (the root-check rule under item 1);
  three control rows changed from DESCRIPTIVE to UNCHANGED (the subtracted Schwarzschild mode at GS O120 and S5, and the
  WH pole 0.5796 − 0.1366i at σ = 5, which agrees on each refinement level within its other terms, so that CTL-1
  clause now passes on a complete basis); the BHQ-1 uncertainties at GS 0.40–0.47 fell to u/|a_BH| = 9.3e-5, 1.3e-5 and
  8.2e-5, as the descriptive spread they had included left them (all three still pass); several statements and
  numbers (GS-2, WH-2, QH-2, QH-3, the TRAPPED and WEAK tables) now name the levels where a ladder is NON_ASYMPTOTIC.
* **BH-likeness is one stored three-way decision** (`ringing.likeness`): `bh_qnm_like_state` is WITHIN, BEYOND or
  LEVEL_DEPENDENT, and the flag `bh_qnm_like` is True exactly when WITHIN. A component whose BH-likeness changes with
  resolution is neither the subtracted mode nor an object pole (`controls.category` bh_likeness_undecided): STELLAR's
  only-BH row, TRAPPED (a), GS-1's dominant component and CTL-1's object-pole and BS clauses decide nothing on it, and
  fig2 draws it as its own kind. Before, it was read as "not BH-like", i.e. as another component.
* **The WEAK amplitude terms are decided symmetrically** (`classify._below`): a late amplitude term fails
  WEAK_DELAYED_CORRECTION only when it is decisively at or above 0.01 A_ref (value − 3σ ≥ 0.01, on every level when
  decided on the levels); a 3σ band that straddles the threshold, an outcome that changes with resolution or an unknown
  uncertainty decides nothing. Before, each of these failed the class.
* Tests: `tests/test_closure_levels_poles.py`, `test_closure_levels_signals.py`, `test_closure_levels_classes.py`,
  `test_closure_levels_atlas.py` (per decision site: a spread that used to decide, a negligible spread, a
  level-dependent case, an unknown term, and all-CONVERGED inputs deciding exactly as before), and
  `test_closure_bh_undecided.py` (the readers of an undecided BH-likeness, and the statements' levels notes);
  `tests/test_closure_floors.py` (including the hierarchy terms), `test_closure_atlas.py` (QH-1 full terms).

**Item 3, long QH** (`qhlong.py`, `scripts/qh_long_record.py`, `scripts/qh_long_controls.py`).
* Packet-local windows between envelope minima over the whole search interval (198–985 M; the endpoint convention
  is in §0), no E0 budget, no assumed count.
* The Jost data are computed at the reconstruction's own FFT nodes (π/dω = 2294 M, alias guard 2x_R + 200 < π/dω):
  on the library's default grid (883 M) the start-plane copies of x_R = 600 fold back into the record (up to 5% of
  packet 5's crest; kept only as a descriptive demonstration). The first handoff's statement that the copies are
  "gone for x_R = 600" was true only of the FFT-node construction.
* x_R artefact controls (descriptive, no budget term): coarse records with the start plane at x_R = 200 (the library's
  production value) and 300, otherwise the production construction, identity-checked like every long record, locate
  the copies of packet 1 where predicted (§4).
* Per-packet terms, kept apart (`qhlong.py` module doc). A packet is supported when its crest, over one carrier
  period around its peak, exceeds K_FLOOR × the local uncertainty there: refinement (the local ladder; on each
  refinement level against the other terms where it is NON_ASYMPTOTIC), construction (9 controls in 5 groups: Jost
  step, computational plane, frequency grid ×3, time step, domains ×3), start condition (improved outgoing-series start
  at r* = 1300, plane-wave start at 1200; r(r*) of the frozen inverse saturates near 1402), the library's independent
  causal PDE at its finest step (dx = 0.0125, against the production fine level; its coarser steps 0.05 and 0.025 give
  the solver's own refinement indicator, reported beside it), interpolation, and the pre-onset non-causal floor of the
  frequency-domain construction (1.2e-11 A_ref, the largest local term of packets 4 and 5). There is no method term in
  the support test. The measured peak times, amplitudes, spacings and ratios add a method term: envelope variants, the
  record-edge cut, and the isolation variants (each valley edge moved by ¼ carrier period, QH_ISOLATION_EDGE_SHIFT_CARRIER,
  an edge at the record end inward only, and the windows between the valleys of the 0.5× and 1.5× crest and analytic
  envelopes); energy and centroid use windows shrunk by 20% at each end. Record identity (settings, checks,
  construction, code hashes) is enforced.
* Identity (L applied to the complete record) and forward prediction (packet k+1 from the record before the valley that
  precedes it) are separate. The prediction's mismatch carries its own control sensitivity and a comparison-window edge
  term: each edge moved by ±1/8 carrier period (QH_FP_EDGE_SHIFT_CARRIER), an edge at the record end inward only.
* Tests: `test_closure_signatures.py` (LongQH*, including LongQHArtefactControls), `test_closure_atlas.py` (qh3_*),
  `test_closure_figures.py` (fig9).

**Item 4, ringing** (`ringing.py`).
* The fit window ends locally: the crest envelope (running max over one carrier period) against MP_FLOOR_FACTOR × the
  pointwise floor, at the first drop; the floor is the partial pointwise floor of L, the end stops at the first
  undefined floor sample, and the floor state is graded on the realized window. An undefined floor at the start is
  FLOOR_UNKNOWN (a failed search), never NO_SIGNAL. GS 0.44's window now ends at a local criterion.
* Method variants (start, end, decimation, rank, order caps) enter ω and the complex amplitude; candidates are selected
  once; stability is one-to-one with an amplitude-and-phase test; tail approximants are flagged.
* Absence statements are injection-calibrated: A_thr is the smallest injected amplitude recovered at every tested
  phase, in the signal's own realized window; a pole is "not recovered above A_thr", never "absent".
* "Minus BH ringing" compares complex amplitudes (sign and phase) with their uncertainties.
* Tests: `tests/test_closure_ringing.py` (synthetic tails, weak, near-degenerate, doublet and amplitude-inconsistent
  components; realized floor).

**Item 5, controls interpretation** (`controls.py`, CTL-1, the atlas documents). Categories are separate (object pole,
subtracted BH mode, tail approximant, other component); BS controls compare the prompt residual, the BH deficit and
the subtracted mode, never "BS poles"; QH computes no mode spectrum (reworded in §0: this implementation has no
validated complex-frequency continuation of its reflectivity); robustness statements are limited to the B0 points and the three experiments; the hierarchy caveats
(γ = 1 fixed, the phase depends on E_Pl M/γ, timing depends on source and conventions, a 0.73 M shift is about 0.09 in
ln(E_Pl M), a 9.6% change, not parameter estimation) are stated in QH-1 and NARRATIVE §8. README.md and NARRATIVE.md
were rewritten: no unique-identification or observability claim, no "absent" or "missing ringing" wording, statuses
as computed.

**Item 6, cavity** (`cavity.py`, `atlas._cav_terms`).
* The first-order checks are evaluated directly at the exact Re(ω) with the library's functions, not interpolated on
  the exported grid. The resonance condition is corrected with the pole's own Im ω. The first atlas used the
  first-order predicted Im ω, and under that definition the reviewer's values are reproduced (WH 2.0005 at
  Mω = 0.389: −0.1666 rad from the grid, −0.1627 rad direct).
* CAV-1 and CAV-2 are decided per pole against K_SIG × three listed terms: the derivative spread over three
  finite-difference steps, the library's reflection tolerance propagated to the quantity, and the pole's σ_num times
  the quantity's sensitivity to the pole. An unknown term leaves the clause UNTESTED.
* Listed beside them, not inside the uncertainty: the grid value with its interpolation shift, and a second-order
  estimate of each tested formula's neglected terms (damping: the second-order root; phase: τ|Re(O1 − O2)|). The
  second-order estimate names the poles where the first-order formula itself is not expected to pass. Example, WH
  2.0005 (Q = 18.5): phase residual −0.1626 rad from the grid, −0.1587 rad direct, second-order estimate 0.14 rad;
  damping ratio 1.0477 grid, 1.0488 direct.
* A pole with Q < 10 is BELOW_Q_GATE (not tested by CAV-1/2) and is named with its exact-loop state.
* The exact loop condition L(ω_n) = 1 is tested by analytic continuation (CAV-3).
  * Each pole starts at its own X_out = min(band radius, CAVITY_EXACT_SCALE/|Im ω|), with CAVITY_EXACT_SCALE = 6.
  * The root's uncertainty is the largest complex distance of the variants' roots (start radius ×1.5, half step)
    from the base root, plus the iteration uncertainty. CAV-3 quotes the residual |1 − L| together with the
    continuation uncertainty of L there.
  * A Newton iteration whose steps stop halving at or above CAVITY_NEWTON_STALL = 1e-8 is NOT_CONVERGED. The
    constant is in `rules.py` and replaces `cavity.NEWTON_STALL`, with the same value.
* No threshold was changed (CAV-2 phase 0.1 rad, CAV-1 10%, Q ≥ 10).

**Item 7, reproducibility.** The long-QH script defaults to x_R = 600 with the FFT-node construction. The
signatures README gives every command that produces a raw run: the E0 block re-runs `runs/E0-B0..B3` (plan and run,
with the labels, budget and run times), the control experiments with their 26 control labels, the long-QH records and
their construction controls, and the x_R = 200/300 artefact controls; each `plan` command was re-run into an empty
folder and reproduces its root's stored plan.json exactly (all seven roots). Every targeted output records the SHA-256
of each raw run it reads (plans, archives, including the control-only archives behind each control record's own
controls term, npz records, code); `load_control` validates experiment, levels, spacing, matched resolution, coverage,
plan digest and every ECO, BH-reference, block-BH and QH-stage check, and a control-only job is validated as strictly
as a production job (`numerics._payload`: the plan's experiment, every check passed, an empty check set failing,
solver status OK, produced under this plan, measured dx and dt; a rejected job is a missing control, never a term).
The atlas refuses inputs that are stale with respect to each other, to the analysis code (SHA-256 of the analysis
modules) or to the raw runs: it re-hashes every raw input recorded in signatures.json (the library's entries index,
each exported entry, the E0 block plans and archives) and in the targeted results. `python -m eco_signatures verify`
regenerates every output from the raw inputs, figures included, into a temporary folder and compares it with the
stored files (JSON value by value, the CSV field by field, CLAIMS.md line by line, each PNG by its bytes, else pixel by
pixel); atlas.json and figures_status.json record the SHA-256 of atlas.py and figures.py, which the analysis-code hash
leaves out. Hashes of source code are of the LF-normalized source and are labelled so (a CRLF checkout has the same
identity); hashes of data files (exports, plans, archives, records) are of their raw bytes. The derived outputs record the
raw-byte SHA-256 of `signatures.json` and of one another, so Git now keeps them byte for byte (`.gitattributes`, as
it already kept the library's results).

**Item 8, the final adversarial re-audit.** The regenerated outputs were then re-audited item by item: one auditor
per review item, and each finding attacked by an independent verifier that tried to refute it from the code and the
raw records. Of 46 findings, 43 were confirmed and fixed in the method, after which everything was regenerated.
Three were refuted:
* the long-QH independent-solver term is the documented finest-step difference, with the solver's refinement
  indicator reported beside it;
* the start-condition variants are taken at the finest level available, and that choice is recorded and reproducible;
* CLAIMS.md and the CSV are generated views of atlas.json and are verified with it.

The confirmed findings, by review item:
* **Item 1.**
  * An unmatched control pole is judged against an injection bracket (A_thr, the first failing amplitude, A_none).
    Its expected amplitude comes from the two matched object poles adjacent in Re(ω²), not from the extreme excitation
    ratios (`controls._limit`, `_expected_range`).
  * An unknown term in a BH-likeness tolerance leaves the tolerance open, never BEYOND.
  * The readings at a frequency are FOUND, UNDECIDED or NOT_FOUND (`ringing.near`); BHQ-1 passes the ECO total only on
    NOT_FOUND.
  * A stored long-QH "supported" is read only together with the numbers that make it.
  * fig8's limit note gives the whole range.
* **Item 2.**
  * Pointwise floors label their refinement term, ESTIMATE or DESCRIPTIVE_SPREAD, and NEG-1 lists the floors searched
    against a descriptive spread.
  * The QH-1 delay's method term is a dense window scan with three estimators, plus the estimator's error on an exact
    copy (QH_SHIFT_WINDOW_SCAN).
  * A ringing floor uses one set of terms for both its value and its label.
  * An interpolation term (the observable refitted or re-detected on the fine record plus its signed interpolation
    estimate) now enters every stable component, the BHQ-1 sum, every packet and every spacing. A COMPLETE basis needs
    it; when it is not assessed the basis is REFINEMENT_ONLY; when it is lost the result is unknown.
  * The atlas rows publish the gated resolution.
* **Item 3.**
  * The forward predictions (E0 and the long record) and the packet isolation carry comparison-window edge terms
    (QH_FP_EDGE_SHIFT_CARRIER, QH_ISOLATION_EDGE_SHIFT_CARRIER).
  * The support test is described as it is computed (item 3 above, §4).
* **Item 4.**
  * A method variant that loses a component makes its method term unknown.
  * An UNQUANTIFIED ladder with three levels is decided on those levels.
  * Each control extraction records why its window ends.
* **Item 5.**
  * controls.json records the control-only archives behind each control record's controls term.
  * Each measure is perturbed only over the span it reads, so the O120 records no longer lose terms to one sample
    outside every window.
  * fig8's controls note is built from controls.json.
  * Control-only jobs are validated like production jobs.
  * CTL-1 judges a matched pair whose category changes, and a category change decides nothing.
  * CTL-1 states its refinement levels.
  * CLAIMS.md carries every caveat.
* **Item 6.**
  * The exact loop root is continued per pole (CAVITY_EXACT_SCALE). Its uncertainty is the largest complex distance of
    a variant's root from the base root, plus the iteration uncertainty.
  * CAV-3 quotes the loop residual together with that uncertainty.
  * CAV-1/2 are decided against K_SIG × their listed terms (derivative spread, the library's reflection tolerance, the
    pole's σ_num). A second-order estimate of each tested formula's neglected terms is listed beside them; it names
    the poles where the first-order formula itself is not expected to pass.
  * Poles with Q < 10 are named as below the gate, with their exact-loop state.
  * The stall criterion is a rules constant, CAVITY_NEWTON_STALL, at the same value 1e-8.
  * Item 6 above now says that the phase correction uses the pole's own Im ω.
* **Item 7.**
  * The atlas re-hashes every raw input recorded in signatures.json.
  * The E0 block commands are in the README.
  * verify compares the figures and figures_status.json, which record the hashes of atlas.py and figures.py.
  * The fallback without `runs/` is stated correctly.
  * The long-QH record check refuses an empty check set or a missing solver status.
  * The requirements pin Matplotlib 3.10.3.
  * Source-code hashes are labelled as LF-normalized.

Effect on the regenerated outputs, compared state by state with the outputs the re-audit examined:
* No entry class changed. One claim status changed: QH-3, from internal consistency to UNDETERMINED.
* Three clauses changed from PASS to UNTESTED:
  * the forward predictions of the second QH packet, in QH-3 (long record) and QH-2 (E0), because of their
    comparison-window edge term (§4, §6);
  * CTL-1's new WH component at σ = 3, whose expected E0 amplitude is no longer extrapolated beyond the measured
    excitation ratios (§5).
* The interpolation term is at most 0.5% of any stable component's method and control terms, and decided
  nothing.
* Numbers that moved:
  * the QH-1 delay's method term, from 1.3–1.4e-5 M to 1.9e-4 M. QH-1 still passes: three times the total, 5.8e-4 M,
    is below the 1e-3 M tolerance.
  * the long-QH method terms, which now include the isolation-window variants: amplitude uncertainties 3.0e-8 to
    1.7e-11 A_ref, spacing uncertainties 0.15–0.87 M (values at e4671ca; after the endpoint correction of §0 the
    last packet's are 3.1e-11 A_ref and 0.88 M, §4).
* The atlas rows now publish the gated resolution (resolved_L_before_gate, resolved_PR_before_gate).

Found in the final check of the regenerated outputs, and fixed:
* Two stored-results oracles (`tests/test_library_regression.py`, `StoredResults`) re-derived the mode rows and the
  BHQ-1 sum without the interpolation term, so they failed on the regenerated outputs by exactly that term (1.8e-10
  and 3.6e-15). They now follow the implemented rule: the term is included when ASSESSED, is unknown when lost, and
  COMPLETE needs it.
* fig5 and fig9 labelled the undecided forward prediction of packet 2 "above tolerance", although its mismatch (0.029)
  is within the tolerance and only its terms carry it beyond. They now say "within tolerance only without its
  terms", and the atlas clause names that case.
* Git would have stored the derived outputs with LF line endings, but they are written with CRLF on Windows and
  atlas.json, figures_status.json, controls.json and unlisted_poles.json record the raw-byte SHA-256 of
  signatures.json. On an LF checkout that hash would not match (a258c32c… recorded, 18957e9b… for the LF bytes),
  and the atlas would refuse its inputs. `.gitattributes` now keeps `signatures/results` and the generated atlas
  files byte for byte, as it already kept the library's results. No output changed.

## 3. Which scientific conclusions survived or changed

| Claim | First atlas | Now | Why |
|---|---|---|---|
| GS-1 time-domain pole = verified GS pole | internal consistency | internal consistency | Re and Im separately, complete basis; largest difference 2.2e-6 (≤ 0.80 σ) |
| GS-2 lower, longer-lived pole with compactness | established | established | decay 9.0, 15.7, 40.0, 285 M; every step beyond 3σ |
| WH-1 verified WH poles recovered | internal consistency | internal consistency | largest difference 7.4e-6 (one of the 15 comparisons made on each refinement level); one verified pole (2.05, 0.561 − 0.230i) not recovered, where the method recovers no injected pole up to 0.01 A_ref (no longer "decayed before 190 M") |
| WH-2 lifetime grows as r0 → 2M | established | established | 170, 754, 7.2e3, 1.5e5 M |
| CAV-1 damping = leakage per round trip | internal consistency | internal consistency | 10/10 within 10%, evaluated directly at Re ω |
| CAV-2 resonance phase | not established | not established | same pole fails (−0.159 rad); its |O1 − O2| estimate (0.14 rad) shows the first-order limit |
| CAV-3 exact loop condition (new) | – | undetermined | 19 of 20 poles; GS 0.40 (Q = 2.0) continuation variant does not converge |
| BHQ-1 BH ringing enters as subtracted signal | established | undetermined | complex-amplitude test: MINUS_BH at 6 entries; uninformative at GS 0.49 and 4 WH (uncertainty > 1e-3 tolerance) |
| BS-1 stellar response | established | undetermined | resolved oscillatory late remainder not modelled by any stable pole; BS class INCONCLUSIVE |
| QH-1 hierarchy = pure delay | internal consistency | internal consistency | now on a complete basis (controls, interpolation, method terms); statement limited to the first packet in ±60 M |
| QH-2 weak delayed packet | established | undetermined | E0 classes INCONCLUSIVE: the trapped-resonance test cannot be evaluated (first-order Q 5.9–9.3 < 10); the forward prediction of the second packet is not decided (the first packet's tail in its window, §6) |
| NEG-1 no clean echo train in E0 | negative | negative | now from packet evidence on all levels |
| CTL-1 poles/classes vs width and observer | established | undetermined | GS/WH object poles unchanged (the WH pole 0.5796 − 0.1366i at σ = 5 on each refinement level, its control ladder in Re being NON_ASYMPTOTIC); BS/QH classes INCONCLUSIVE in E0 (nothing to compare); whether E0 would have recovered the new WH component at σ = 3 is not decided (its excitation ratio is not bracketed) |
| UNL-1 unlisted components are poles | internal consistency | internal consistency | 6 of 6 are roots of the library's pole conditions within 3σ on complete terms (2 of them on each refinement level); at WH 2.005 the even root agrees and the odd solver reaches another odd pole (recorded, not an ambiguity) |
| QH-3 packets to 1000 M | established (clean echo train) | undetermined | five packets supported by the complete per-packet uncertainty; the loop predicts packets 3–5 from the earlier record; its one open criterion is packet 2's forward prediction (§6); the E0 waveform classes are not applied to this one record (§0) |
| UNT-2 modal shifts | untested | untested | no branch proof |

The physical picture of NARRATIVE.md survives (one trapped gravastar pole, long-lived wormhole doublets, a BS late
residual that is the removed BH ringdown, a QH delay set by the reflectivity phase); what changed is the strength of
several statements, which now rest only on the evidence that decides them.

## 4. Long-QH packets supported by the complete assessed uncertainty

E_Pl M = 10^8, γ = 1, E0 source and observer, recorded to 1000 M (x_R = 600, FFT-node Jost data), packets searched
from 198 to 985 M (§0; `results/qh_long_packets.json`, claim QH-3, UNDETERMINED). All five envelope packets are supported. Over one carrier
period around each peak the crest exceeds K_FLOOR = 10 × the complete local uncertainty there, by the factor in the
last column. That uncertainty is refinement, construction controls, start condition, the independent causal PDE at
its finest step, interpolation, and the pre-onset non-causal floor of the construction; there is no method term. The
amplitudes, ratios and spacings carry the same terms except that floor, plus a method term (envelope, record-edge and
isolation-window variants).

| packet | peak time (M) | amplitude (A_ref) | ratio to previous | spacing (M) | peak / local uncertainty |
|---|---|---|---|---|---|
| 1 | 324.70 | 1.1145e-3 ± 3.0e-8 | – | – | 1.3e4 |
| 2 | 484.92 | 1.107e-5 ± 3.2e-8 | 0.00994 (± 0.29%) | 160.2 ± 0.15 | 1.6e4 |
| 3 | 635.24 | 3.20e-7 ± 3.4e-9 | 0.0289 (± 1.3%) | 150.3 ± 0.34 | 8.5e3 |
| 4 | 783.42 | 2.38e-8 ± 6.7e-11 | 0.0742 (± 1.3%) | 148.2 ± 0.47 | 1.8e3 |
| 5 | 932.12 | 3.40e-9 ± 3.1e-11 | 0.143 (± 1.2%) | 148.7 ± 0.88 | 276 |

Where a ladder is NON_ASYMPTOTIC (packet 1's amplitude, packet 2's ratio and the four spacings; also the peak times of
packets 2, 3 and 5) its level spread is descriptive, not an uncertainty: the ± there holds the other terms only, and the
value is the same on the three refinement levels to the digits shown (QH-3 lists them). Every packet's support is
decided on CONVERGED local ladders.

Packets 3–5 are each predicted from the earlier record alone by the loop L = R_b R_QH: max|c − prediction| is
0.0036, 0.0031 and 0.00051 of max|c| in the packet's window on every level, within 0.05 together with the
construction-control sensitivity and the comparison-window edge term (≤ 1.3e-3). Packet 2's forward prediction is not
decided, so QH-3 is UNDETERMINED (§6). The identity c = c_1 + L∗c is reported separately as a check of the
construction, not as a prediction. The artefact controls
locate the start-plane copies of packet 1 where predicted: for x_R = 200 at 531.7 and 732.3 M (predicted 534.7 M and
724.7 M + τ_b, τ_b ≈ 7.6 M), reaching 0.03, 0.66, 10.5 and 1.5 of the crests of packets 2–5; for x_R = 300 at 731.6 and
932.3 M, reaching 0.34, 6.4 and 33 of packets 3–5; packet 1 is untouched (≤ 2e-9). At x_R = 600 those lags exceed the
record. Everything here is internal consistency of the prescription's construction; the independent causal solver
shares the prescription.

## 5. What the source and observer controls establish

At GS 0.44, WH 2.005, BS 0.22 and QH 10^10, for σ = 3 M, σ = 5 M and observer r* = 120 M (compared at retarded time
t − 25 M), each re-run with the library's 26 systematic controls (so every control record has complete late floors):

* **Established there:** the GS object pole is unchanged (relative change ≤ 3.8e-9) and the WH object poles are
  unchanged within 3× the combined uncertainty in Re and Im (relative change ≤ 2.0e-5; 1.4e-4 for the strongly damped
  0.5796 − 0.1366i at σ = 5, whose control ladder in Re is NON_ASYMPTOTIC: there the Re difference, 6.0e-5 on each
  refinement level, is compared with the other terms, 3.5e-3, on every level); the GS and WH classes are unchanged; the BS
  late residual remains the removed BH ringdown (BH_DEFICIT confirmed, f_0 = 0.976–0.997), and the only oscillatory late
  component recovered in its controls is the subtracted Schwarzschild mode.
* **Not established:** the BS and QH classes (INCONCLUSIVE in E0 and in every control, so there is nothing to compare).
  At σ = 3 one new WH object component appears, 0.6438 − 0.1950i at 5.6e-3 A_ref. Whether E0 would have recovered
  it is not decided. E0 recovers injected poles at that frequency from 0.01 A_ref (bracketed: 3.2e-3 fails). Its
  expected E0 amplitude would need the excitation ratio at Re(ω²) = 0.376, outside the span of the matched object
  poles (0.063–0.317, ratios 1.04–2.55), where no measurement brackets it.
* **Descriptive (properties of the injected pulse):** late residual amplitude ×1.25–1.63 (σ = 3), ×0.52–0.67 (σ = 5),
  ×0.98–0.99 (observer); first QH packet shifted by −0.73, +0.31 and +0.06 M with carrier Mω 0.388, 0.363 and 0.376.
* **Scope:** the B0 points and these three experiments only. Object poles are intrinsic, but observed components and
  classifications can depend on excitation, observer and record length; amplitudes depend on both the object and the
  experiment. The edge points (GS 0.49, WH 2.0005), other sources, the QH hierarchy identity under other sources and
  long records of other QH points were not re-run. Nothing here demonstrates parameter-estimation accuracy, unique
  family identification or detector observability.

## 6. Remaining blockers (calculations attempted, evidence)

* **CAV-3 at GS 0.40** (Q = 2.02, Mω = 0.4502 − 0.1114i). The continued loop function gives |1 − L| = 7.3e-9 at the
  library pole. Newton on 1 − L converges for the base continuation (start radius 53.9 M = 6/|Im ω|) and the
  half-step variant, but the start-radius ×1.5 variant (80.8 M) gives |1 − L| = 1.1e-6 at the pole and its Newton steps
  stall at ≈ 2.5e-8 for 12 iterations, above the 1e-8 noise criterion (`rules.CAVITY_NEWTON_STALL`), so the continuation
  spread is not identifiable (scratch probe: per-variant steps). The pole stays untested; the criterion was not
  relaxed.
* **BHQ-1 at GS 0.49 and the four WH points.** The residual's n = 0 amplitude is −1 × the BH's within 3.5e-5, but its
  uncertainty (1.4–2.3e-3 of |a_BH|; controls ≤ 1e-10 A_ref) exceeds the 1e-3 tolerance. It is the method term: the
  spread of the residual's BH-mode amplitude over the start, end, decimation and rank variants is 1.1–4.4e-5 A_ref per
  axis there, against ≤ 1.4e-6 at GS 0.40–0.47 and ≤ 2e-7 for BS. The refinement term is 3.2e-9 A_ref at the WH
  points; at GS 0.49 the residual's a(190) ladders are NON_ASYMPTOTIC, so the comparison is made on each refinement
  level (the levels agree to 2.3e-7 A_ref, a descriptive spread, and each level is uninformative). The large method
  values occur exactly where the late residual also carries long-lived cavity poles (GS 0.49: Q = 48 at Mω = 0.337;
  the WH poles, Q up to 1.4e4).
  Uninformative, not a failure; the tolerance was not widened.
* **BS-1 and the BS class.** After the stable poles (the Schwarzschild mode only) the late residual leaves a resolved
  oscillatory remainder of 0.13–0.24% rms (resolved over 92–100% of the window, largest just after 190 M, 2.6–4.7e4 ×
  the floor). Whether it is tail, prompt leakage or stellar structure is not decided by any stable pole, so "only the
  Schwarzschild mode" is NOT_RUN; the class is INCONCLUSIVE rather than STELLAR_RESPONSE.
* **QH-2 and the QH classes.** TRAPPED_RESONANCE criterion (a) needs the loop's first-order Q on the packet band; it is
  5.9–9.3 (< 10, outside the expansion's validity), and this implementation of the OWA prescription (|ω| in the
  reflectivity) has no validated complex-frequency continuation, so neither TRAPPED_RESONANCE nor
  WEAK_DELAYED_CORRECTION ("not a trapped resonance") can be decided. The loop's forward prediction of the second packet is not decided either: see QH-3 below (the same
  comparison in E0: 0.0289 on every level, 0.0517 with the window start 2.5 M earlier).
* **QH-3 (packet 2's forward prediction).**
  * max|c − prediction| is 0.0289 of max|c| on every level.
  * The stored decomposition: 0.0289 is the direct term c_1 inside the window, that is, the tail of packet 1, which
    the loop prediction does not contain. The data after the cut add 0.0015.
  * The window-edge variants give 0.0517 with the start moved 2.5 M (1/8 carrier period) earlier, further into
    packet 1's tail, and 0.0289 for the other three. The method term is therefore 0.0227, and 0.0289 + 0.0228
    exceeds 0.05: NOT_DECISIVE.
  * For packets 3–5 the previous packet's tail is small in the window, and they pass.
  * Comparing the loop part alone (c − c_1 against L∗c before the cut) would remove the tail. But c_1 is a
    construction quantity, not the earlier record, and that test was not introduced after seeing this result. The
    tolerance and the window rule were not changed.
* **CTL-1.** Seven clauses are undecided; the other 31 pass on a complete basis.
  * Six are the BS and QH class comparisons: INCONCLUSIVE against INCONCLUSIVE, UNTESTED by rule. Resolving them
    needs the BS and QH blockers above.
  * The seventh is the new WH component at σ = 3. Its expected E0 amplitude needs the excitation ratio at
    Re(ω²) = 0.376, outside the matched object poles' span (0.063–0.317), and the ratio was not extrapolated.
    Deciding it needs a matched object pole above that frequency in both experiments.
* **CAV-2** is not a blocker but a negative result of the first-order approximation at one Q = 18.5 pole, kept as a
  FAIL on a complete basis.

## 7. Reproduction

From the repository root, after `python -m pip install -e ".[test]"` (the three stage packages, editable):

```
python -m eco_library audit                                          # PASS: frozen inputs unchanged
git status -- baseline response-library                              # clean
python -m eco_signatures all --workers 8                             # stage 3: the four results (≈ 17 min)
python -m eco_atlas all                                              # stage 4: atlas, CLAIMS.md, figures (≈ 1 min)
python -m eco_signatures verify --workers 8                          # stage 3: regenerate into a temp folder, compare
python -m eco_atlas verify                                           # stage 4: rebuild into a temp folder, compare
python -m pytest -q                                                  # 2565 passed (387 stage 3, 2178 stage 4), 53 subtests
```

The stage-3 commands read the targeted runs in `signatures/runs` (untracked): the E0 systematic-control blocks
`runs/E0-B0..B3`, the control experiments `runs/S3-B0`, `S5-B0`, `O120-B0` (production sequences plus 26 control
jobs each), and the long-QH records `runs/qh-long`, `runs/qh-long-controls`; the atlas re-hashes the same files. The
exact commands that produce them, with their run times, are in [`../../signatures/README.md`](../../signatures/README.md)
("Raw runs"). Without the runs `analyse` records every E0 controls term as NOT_ASSESSED (its signatures.json is then
not the published one), `python -m eco_atlas check` reports the stored results as stale, and `python -m eco_atlas atlas`
and `figures` refuse to build (`StaleInputError`: the recorded raw inputs are missing) rather than compute from stale
data.

## 8. Files to review first

* `signatures/eco_signatures/evidence.py`, `numerics.py`, `measures.py`: floors, terms, states (item 2).
* `ringing.py` (`extract`, `end_detail`, `recoverability`), `signatures.py` (`_ringing`, `_bh_ringing`,
  `minus_bh_state`, `_cavity_pole`): item 4 and the BHQ-1/BS-1 inputs.
* `controls.py` (`load_control`, `compare`, `_expected_range`, `_limit`, `category`), `rootcheck.py`: items 1 and 5.
* `delays.py` (`qh_hierarchy_shift`, `_hierarchy_terms`), `qhlong.py` (packets, terms, `_artefact_controls`),
  `scripts/qh_long_record.py`, `scripts/qh_long_controls.py`: items 2 and 3.
* `cavity.py` (direct evaluation, exact loop condition): item 6.
* `classify.py`, `paths.py` (code hash), `compare.py` and `__main__.py` (`verify`); in stage 4
  `signature-atlas/eco_atlas/atlas.py` (every clause and its basis, the staleness guard) and `figures.py`:
  items 1 and 7.
* Tests: `signatures/tests/test_closure_*.py` (stage 3) and `signature-atlas/tests/` (stage 4); outputs:
  `signatures/results/*.json`, `signature-atlas/atlas.json`, `CLAIMS.md`, `figures/` with `figures_status.json`.

## Appendix: first version (record kept for audit)

**Donor branch** (`claude/signature-analysis` @ e9090e0, read-only). Verified in a scratch export: 190 passed only with
a NumPy-2 shim; as is, under NumPy 1.26.4, 31 failed + 7 errors (all `numpy.trapezoid`). Reused as design
(re-implemented, not copied): three-level ladder with roundoff refusal and non-finite refusal; no-cancellation residual
composition; causal onset t_c(n); interface/barrier plane conventions and L = R_b R_i at a common plane; "modal shift
only with a branch proof"; BH-deficit idea; evidence-table classes with "not run ≠ passed". Replaced, with the reason:

| Donor element | Problem found | Replacement |
|---|---|---|
| scalar observable ladder | an order outside ±0.5 made the observable NOT_CONVERGED (unusable) even at 1e-9 relative change | NON_ASYMPTOTIC with the conservative level spread max(d_cm, d_mf), descriptive only |
| spectral width test vs 2π/T | ignores the taper (Hann is 1.44×2π/T wide) | measured own FWHM of the taper; WINDOW_LIMITED below 1.5× |
| line–pole association max(FWHM/2, 2π/T) | broad lines claimed poles 0.08 away; sidelobes of truncated long-lived lines associated | sidelobe (taper-leakage) rejection; tolerance max(0.5 own width, 0.25 FWHM); one line per pole |
| pulse separation ≥ 1.5× BH prompt width (54 M) | excludes short-period echoes by construction | valley ≤ 0.5 + spacing ≥ 2 carrier periods + duty ≤ 0.5 |
| analytic (Hilbert) envelope for pulses | non-local leakage created "pulses" at 1e-5 of a nearby packet where \|r\| ~ 1e-10 (found on WH 2.0005, BS) | local crest envelope; analytic envelope only for timing |
| single damped sinusoid in windows at the BH ringdown | cannot represent multi-pole WH ringing; wrong time | matrix pencil on the late residual with start/level stability |
| BH-deficit f_E on the full residual | degenerate: a delayed damped sinusoid is a rescaled one (BS: f_0 = 0.992, f_E = 0.98 → wrongly CLEARED) | zero-lag fraction decides; delayed copy fitted to the remainder |

Not ported: baseline adapter/targets, mismatch, detector proxy, pairwise, source-width, stored-K actions.

**Development corrections of the first version** (made before any claim was frozen). 1. Matrix-pencil start
variants whose window holds < 40 M of signal are dropped (≥ 3 must remain): GS 0.40 decays to its floor by 270 M.
2. Crest envelope and control floor in pulses (above). 3. BH-deficit logic (above). 4. Sidelobe rejection and tighter
association (above). 5. Trapping qualifier (decay time of the slowest cavity pole vs 2× the BH n = 0 decay time).
6. CAV split into damping (CAV-1) and phase (CAV-2), both thresholds unchanged; CAV-2 fails for one pole and is
reported so. 7. Test specifications corrected (A_ref expectation, ladder spread, exact one-sided Lorentzian,
realistic level convergence); no code tolerance was loosened to pass a test. In the first targeted step the CTL-1
condition first required poles for QH, which has none by construction; it now judges QH on class and timing.
