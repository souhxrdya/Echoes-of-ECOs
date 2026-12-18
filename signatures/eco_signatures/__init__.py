"""Signature analysis of the ECO response library (stage 3).

The package reads the version-1 response library read-only through :mod:`eco_signatures.adapter`,
measures signatures with explicit numerical evidence, classifies each late response and writes the
per-entry and targeted results in ``signatures/results``.  The signature atlas (stage 4, package
``eco_atlas`` in ``signature-atlas/``) is built from those results.  This package never writes into
``baseline/``, ``response-library/`` or ``signature-atlas/`` (see :mod:`eco_signatures.paths`).
"""

__version__ = "0.6.0"

# Every labelling threshold lives in eco_signatures.rules.  Changing any of them must change this
# string, which is written into every output, so that no label can change silently.
# signature-rules/1 (package 0.1.0): the first atlas and the targeted controls (commits 9fc81c9, fc78cc6);
# /2 (0.2.0) to /4 (0.4.0): intermediate states of the closure pass of the external review, audited in the working
# tree and never committed (/4 added the blocks marked "closure pass" in rules.py, CONTROLS_REPRODUCTION_REL, the
# residual's own refinement term in the pointwise floor and the pulse search's realized-limitation states);
# /5 (0.5.0): that closure pass after its re-audit, as committed.  New or changed against /4 (marked
# "signature-rules/5" in rules.py where a constant is involved):
#   - QH_FP_EDGE_SHIFT_CARRIER: the forward prediction's comparison-window edge (method) term, one shared rule
#     (evidence.forward_status; atlas._fp_terms for QH-2, QH-3 and fig5/fig9);
#   - QH_SHIFT_WINDOW_SCAN: the QH-1 delay's method term (a dense window scan, a normalized cross-correlation, a
#     least-squares phase-factor fit and the estimator's error on an exact copy); QH_SHIFT_WINDOW_VARIANTS is now
#     used only for the descriptive mismatch over enlarged windows;
#   - the CTL-1 limit rule: an injection bracket (A_thr, first failure, A_none) and the expected amplitude from the
#     two matched object poles adjacent in Re(omega^2) (controls._limit, _expected_range); a category change in a
#     matched pair decides nothing;
#   - BH-likeness (ringing.tolerance, likeness): an unknown term (a lost control, a missing method term) leaves an
#     axis's tolerance open above the BH_QNM_LIKE_REL radius (basis UNKNOWN_TERM): never BEYOND, UNQUANTIFIED unless
#     every value lies inside the radius; missing levels decide nothing (UNQUANTIFIED); an UNQUANTIFIED ladder with
#     three levels is decided on them like a NON_ASYMPTOTIC one.  classify, controls.category and
#     signatures._cavity_pole read UNQUANTIFIED as undecided, like LEVEL_DEPENDENT;
#   - ringing.near: the readings FOUND / UNDECIDED / NOT_FOUND at a frequency kept apart (eco_total.found_state;
#     atlas BHQ-1 passes only on NOT_FOUND; recoverability: an undecided component before the injection stops the
#     calibration, an undecided phase is never 'recovered at no phase' for A_none);
#   - a method variant that loses a stable component makes its method term unknown (method_basis
#     METHOD_VARIANT_LOST), never the spread over the variants that kept it;
#   - control-only jobs (numerics._payload) are validated as strictly as production jobs: the plan's experiment,
#     every check passed (an empty check set fails), solver status OK, produced under this plan (plan digest),
#     measured dx and dt; a rejected job is a missing control (its set NOT_ASSESSED), never a term;
#   - provenance: the atlas re-hashes every raw input recorded in signatures.json (the entries index, each export,
#     the E0 block plans and archives) and the control-only archives behind each control record's own controls term
#     (controls.json runs.*.controls_provenance); each control extraction records why its window ends; verify also
#     compares figures_status.json and every figure (bytes, else pixels); atlas.json and figures_status.json record
#     the sha256 of atlas.py and figures.py; source-code hashes are labelled as LF-normalized (paths.SOURCE_HASH);
#   - cavity (CAVITY_NEWTON_STALL, CAVITY_EXACT_SCALE per pole): the exact loop root is continued per pole from its own
#     X_out = min(band radius, CAVITY_EXACT_SCALE / |Im w|); its continuation spread is the largest complex distance of
#     a variant's root (start radius x1.5, half step) from the base root plus the iteration uncertainty, the same in Re
#     and Im; a Newton iteration whose steps stop halving at or above CAVITY_NEWTON_STALL is NOT_CONVERGED (below it the
#     stall is the continuation's noise level and the root counts as converged); the first-order
#     formula's neglected terms are estimated at second order (direct_checks.im_pred_second_order) and CAV-1/2 are
#     decided against K_SIG x (derivative spread + library reflection tolerance + pole sigma_num), each term listed
#     (atlas._cav_terms; an unknown term leaves the clause UNTESTED); a pole below CAVITY_Q_MIN is BELOW_Q_GATE (not
#     tested), named with its exact loop state;
#   - QH_ISOLATION_EDGE_SHIFT_CARRIER: each long-QH packet's isolation is varied by moving its valley edges by 1/4
#     carrier (the record-closed end inward only) and by the 0.5x / 1.5x crest and analytic envelopes
#     (qhlong.isolation_windows); atlas._qh_support reads a stored 'supported' only with the numbers that make it
#     (support state, presence in every construction, every local term known, peak / u >= K_FLOOR);
#   - one term set for a ringing floor and its label (ringing.extract: a term defined on the realized window is added
#     and the end rule rerun until the set is stable; recoverability injects into that floor); each window measure is
#     perturbed only over the range it reads (measures.amplitude_energy spans);
#   - a pointwise floor's refinement term is labelled (states refinement_term: ESTIMATE, or DESCRIPTIVE_SPREAD where a
#     segment is NON_ASYMPTOTIC -- a level difference, not a bound), recorded in pulse, spectral and ringing records and
#     listed in NEG-1; the atlas rows publish the gated resolution (resolved_gated); CLAIMS.md lists every caveat;
#     fig8's control-floor note is built from controls.json;
#   - the interpolation term of the observables fitted or detected on the common grid (signatures.interp_sensitivity:
#     the observable recomputed on the fine record plus its signed interpolation estimate, only over the span it
#     reads): every stable component (sigma_interp_re/im/a190, interp_state), the BHQ-1 sum (|da_res| + |da_BH|),
#     every packet (abs_dt, rel_da) and so every spacing.  It enters each decision on them with the method and
#     control terms; COMPLETE needs it ASSESSED; NOT_ASSESSED leaves it out (REFINEMENT_ONLY, also for the root
#     check and the control comparisons' known terms); LOST_IN_INTERPOLATION or an assessed term without a value is
#     unknown, never zero.
# /6 (0.6.0, 2026-12-18): the library's corrected wormhole throat (response-library/docs/JUNCTION.md) lists one pole
# whose numerical spread is unknown and leaves undecided components that outrank every confirmed pole.  No threshold
# value changed; one convergence test was amended after the first run with the corrected library (the last item).
# New against /5:
#   - adapter._check_modes: a library pole UNQUANTIFIED by the library's rule (every variation converged, all within
#     1e-13 |omega| of the root, sigma_num None) is accepted with its spread unknown, never zero, so every comparison
#     with it decides nothing (SEEN_UNQUANTIFIED); a NOT_CONVERGED or inconsistent row is refused as before;
#   - classify._trapping: a component whose cavity-pole status is unknown and that has a larger |a(190)| or a longer
#     decay time than every confirmed pole leaves the dominant or the slowest cavity pole UNDETERMINED (its fields None,
#     the confirmed pole and the undecided components named); the lifetime qualifier then stands only when the slowest
#     confirmed pole is LONG_LIVED (a lower bound), else UNQUANTIFIED; signatures skips the loop evaluation at an
#     UNDETERMINED pole.  Before, the largest or slowest confirmed pole was reported as the dominant or slowest one;
#   - texts: the WH cavity basis (classify.STRUCTURE) describes the nearly transparent perfect-fluid throat, and a
#     match to an UNQUANTIFIED pole names its evidence (signatures._cavity_pole; matched_mode.mode_sigma_num);
#   - the library's assessment of a QH entry's two independent-PDE tests (catalogue validation_assessment) is checked
#     against the catalogue by the adapter and recorded per entry; an INCONCLUSIVE QH entry whose original test fails
#     by design says so in its LIBRARY_GATE reason (a validation test failed, not the model);
#   - amendment, declared after the first /6 run (rules.CAVITY_NEWTON_ITERATIONS, CAVITY_STALL_WINDOW; the value of
#     CAVITY_NEWTON_STALL is unchanged): cavity.newton_stall decides a variant's convergence from its whole stall, each
#     of its last 6 of 16 steps below 1e-8, instead of the first non-halving step below 1e-8.  That run accepted GS
#     M/a = 0.40's start-radius x1.5 variant on one step that fell below the criterion by roundoff (its noise level is
#     about 1.6e-8), where the /5 run had found it NOT_CONVERGED; each variant's steps and decision are now recorded
#     (exact.newton_by_variant).
RULES_VERSION = "signature-rules/6"
