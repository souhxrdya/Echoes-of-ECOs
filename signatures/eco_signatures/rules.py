"""Threshold register of the signature analysis (``RULES_VERSION`` in ``__init__``).

Every number that decides a status or a class is defined here, with its basis.  None of them is a
response-library validation tolerance, and none replaces one.  ``[CONVENTION]`` marks a choice of this
analysis that is not calibrated against anything external; ``[LIBRARY]`` a value adopted from the
response library's own declared rules (docs/METHOD.md); ``[PHYSICS]`` a value fixed by a stated
physical argument.  The values were fixed before the atlas was computed and must not be tuned to obtain
a class; a change needs a new RULES_VERSION and an entry in the handoff.
"""
from __future__ import annotations

# --- numerical evidence -------------------------------------------------------------------------
ORDER_BAND = 0.5          # [LIBRARY] |p_obs - p_declared| <= 0.5 confirms the declared order
SAFETY_3LEVEL = 1.25      # [LIBRARY] Richardson-type safety factor of the library's estimate
ROUNDOFF_REL = 1e-12      # [CONVENTION] level differences at or below this fraction of the value are
                          # indistinguishable from roundoff: order and error unidentifiable (UNQUANTIFIED)
K_FLOOR = 10.0            # [CONVENTION] a waveform quantity is resolved when it exceeds 10x its numerical
                          # estimate (RMS form) in the window; below that it is reported as an upper bound
K_SIG = 3.0               # [CONVENTION] scalar significance/consistency: |difference| vs 3x the combined
                          # (numerical + method) uncertainty; "consistent" is not "equal"

# --- windows (time at the observer, M) -----------------------------------------------------------
WINDOWS = {                # [LIBRARY] prompt/ringdown/late/full of docs/METHOD.md; P and L1/L2 split here
    "P": (100.0, 150.0, False),
    "R": (150.0, 190.0, False),
    "PR": (100.0, 190.0, False),
    "L": (190.0, 500.0, True),
    "L1": (190.0, 300.0, False),
    "L2": (300.0, 500.0, True),
    "F": (100.0, 500.0, True),
}
RECORD_EDGE_M = 15.0      # [CONVENTION] the last 15 M of a record are an edge zone for envelopes/peaks

# --- causal onset ------------------------------------------------------------------------------
ONSET_N_DEFAULT = 8       # [CONVENTION] t_c(n) = x_s + x_o - 2 x_int - n sigma, theta = exp(-n^2/2)
ONSET_N_REPORTED = (4, 6, 8)

# --- spectra -------------------------------------------------------------------------------------
SPECTRUM_BAND = (0.03, 1.2)   # [PHYSICS] the sigma = 4 M pulse has |psi~|^2 < 1e-15 of its peak above 1.5
N_FFT = 1 << 17               # zero padding (interpolation only; resolution is set by the window)
TAPERS = ("tukey0.25", "rect", "tukey0.1", "tukey0.5", "hann")   # first is the production taper
PEAK_PROMINENCE = 1e-3        # [CONVENTION] peaks with prominence >= 1e-3 of the band maximum
WIDTH_RESOLVED = 1.5          # [CONVENTION] FWHM >= 1.5 x the taper's own FWHM to count as a linewidth
ASSOC_WIDTH0 = 0.5            # [CONVENTION] a line is associated with a pole if |omega_k - Re omega_n| <=
ASSOC_FWHM = 0.25             # max(0.5 x taper FWHM, 0.25 x line FWHM), one line per pole (tightened from the
                              # donor's max(FWHM/2, resolution), which let broad lines claim distant poles)
LEAKAGE_FACTOR = 10.0         # [CONVENTION] a peak whose power is below 10x the taper leakage of a stronger peak
                              # at that offset is a leakage (sidelobe) candidate: never a line, never associated
PEAK_LEVEL_FLOOR = 10.0       # [CONVENTION] a peak counts only if its power exceeds 10^2 x the power of the
                              # numerical error spectrum at that frequency (amplitude factor 10, = K_FLOOR)

# --- late-time ringing (matrix pencil) -----------------------------------------------------------
MP_DT = 0.7               # [CONVENTION] decimated sampling (Nyquist 4.5/M >> band)
MP_STARTS = (190.0, 200.0, 210.0, 220.0, 230.0, 240.0)   # [CONVENTION] window-start variants
MP_MIN_SPAN = 40.0        # [CONVENTION] minimum window length above the floor; start variants with a shorter
                          # window are dropped, and at least MP_MIN_STARTS variants must remain
MP_MIN_STARTS = 3         # [CONVENTION]
MP_FLOOR_FACTOR = 100.0   # [CONVENTION] fit window ends where the residual envelope falls below 100x floor
MP_MAX_ORDER = 24         # [CONVENTION] maximum number of complex exponentials
MP_STABLE_REL = 0.02      # [CONVENTION] a component is stable if Re(omega) agrees within 2% (and Im within
                          # 25% or 1e-3 absolute) across every start variant and every resolution level
MP_IM_STABLE_REL = 0.25
MP_IM_STABLE_ABS = 1e-3

# --- cavity consistency (first-order, see cavity.py) ----------------------------------------------
CAVITY_Q_MIN = 10.0       # [PHYSICS] the first-order expansion about the real axis needs a long-lived pole
CAVITY_RATIO_TOL = 0.10   # [CONVENTION] |Im_pred / Im - 1| <= 0.1
CAVITY_PHASE_TOL = 0.10   # [CONVENTION] |resonance phase residual| <= 0.1 rad
CAVITY_EXACT_SCALE = 6.0  # [CONVENTION] (closure pass, signature-rules/4) complex continuation of L starts at each
                          # pole's X_out = min(band radius, 6/|Im w|): inward growth of the start error e^{2 scale} =
                          # e^12 (e^18 for the 1.5 X_out variant); variants 1.5 X_out and half step give its spread
BH_QNM_LIKE_REL = 1e-3    # [CONVENTION] a component within 1e-3 (relative) of the Schwarzschild n = 0 mode
                          # is treated as the subtracted BH ringdown, not as an ECO pole

# --- pulses and echo trains -----------------------------------------------------------------------
VALLEY = 0.5              # [CONVENTION] two envelope maxima are separated if the valley between them is
                          # at most 0.5 of the smaller peak
MIN_SPACING_PERIODS = 2.0 # [PHYSICS] and their spacing is at least two carrier periods (else the maxima can
                          # be beats or carrier ripple of one packet)
TRAIN_MIN_PULSES = 3      # [PROJECT] a train needs at least 3 separated pulses (2 spacings); one delayed
                          # feature is never a train, two give one spacing and no regularity test
SPACING_SCATTER = 0.25    # [CONVENTION] (max - min)/mean of the spacings
PULSE_MIN_ABOVE_FLOOR = 10.0   # [CONVENTION] = K_FLOOR, on the envelope of the numerical error
PULSE_SUPPORT = 0.5       # [PHYSICS] an envelope maximum is a pulse only if max|r| within half a carrier
                          # period reaches 0.5 of it; otherwise it is Hilbert leakage of a nearby strong
                          # packet (the analytic-signal kernel decays like 1/t)
PULSE_DUTY = 0.5          # [CONVENTION] pulse-like: envelope FWHM <= 0.5 x spacing (a two-mode beat has 2/3)

# --- warnings ---------------------------------------------------------------------------------
DEFICIT_F0 = 0.5          # [CONVENTION] BH-deficit follow-up: zero-lag explained fraction
DEFICIT_FE = 0.5          # [CONVENTION] best single delayed BH-prompt copy explained fraction

# --- classes ---------------------------------------------------------------------------------
WEAK_AMPLITUDE = 1e-2     # [CONVENTION] a delayed correction is "weak" when its peak is below 1e-2 of the BH
                          # prompt peak A_ref

# --- added in signature-rules/2 (atlas closure pass; fixed before the rerun, not tuned to it) -------------
LONG_LIVED_FACTOR = 2.0   # [CONVENTION] "long-lived": slowest cavity pole decays >= 2x slower than the BH n = 0 mode
TAIL_RE_MAX = 0.02        # [PHYSICS] a stable component with Re(omega) < 0.02 (period > 300 M, longer than the late
                          # window) is a non-oscillatory approximant of the power-law tail, never reported as a pole
RECOVERY_OMEGA_REL = 1e-3 # [CONVENTION] an injected component is recovered when a stable component lies within 1e-3
RECOVERY_AMP_FACTOR = 2.0 # (relative) of its frequency with |a(190)| within a factor 2 of the injected amplitude
BH_RINGING_MATCH_REL = 1e-3   # [CONVENTION] BHQ-1: |a_res(190) + a_BH(190)| <= 1e-3 |a_BH(190)| (complex, i.e.
                              # sign and phase) when the numerical uncertainty is smaller than that
QH_SHIFT_DELAY_TOL = 1e-3     # [CONVENTION] QH-1: |measured - predicted hierarchy delay| (M), cross-correlation
QH_SHIFT_MISMATCH_MAX = 1e-5  # [CONVENTION] QH-1: relative L2 mismatch of c_E2(t) and c_E1(t - delay), every level
QH_AMPLITUDE_REL = 1e-3       # [CONVENTION] QH-1: first-packet amplitudes of different E_Pl M agree to 1e-3 relative
LOOP_IDENTITY_MAX = 0.05      # [CONVENTION] identity check: max|c - L*c| <= 5% of max|c| around a later packet
LOOP_TEST_MAX_REL_TOL = 0.5   # [CONVENTION] a spacing-vs-loop-delay test is informative only if its tolerance
                              # K_SIG x uncertainty is at most half the predicted delay; otherwise UNINFORMATIVE
DEFICIT_MIN_DELAY = 20.0      # [CONVENTION] BH-deficit follow-up: delayed copies start at 20 M (moved here from code)
PRE_ONSET_T0 = 100.0          # [LIBRARY] the pre-onset window starts with the library's prompt window (moved here)
PRE_ONSET_MIN_WINDOW = 5.0    # [CONVENTION] a pre-onset window shorter than 5 M is NOT_RUN (moved here from code)

# --- ringing (closure pass) ---------------------------------------------------------------------------
MP_SV_REL = 1e-9              # [CONVENTION] production SVD rank threshold of the matrix pencil (was a literal in ringing.py)
MP_CANDIDATE_SNR = 10.0       # [CONVENTION] a production-run component is a candidate when its own envelope reaches 10x
                              # (= K_FLOOR) the pointwise floor in the fit window; replaces the per-run MP_MIN_AMPLITUDE cut
MP_AMP_STABLE_REL = 0.25      # [CONVENTION] stability also needs |a_run - a_cand| <= 0.25 |a_cand| (complex, at the run's
                              # start: sign and phase), the same relative tolerance as MP_IM_STABLE_REL
MP_FIT_RESIDUAL_MAX = 1e-2    # [CONVENTION] ringing status OK needs the production fit's relative RMS residual <= 1e-2
MP_END_VARIANTS = (40.0, 80.0)    # [CONVENTION] method variants: fit-window end shortened by 40 and 80 M
MP_DT_VARIANTS = (0.35, 1.4)      # [CONVENTION] method variants: decimation step (production MP_DT)
MP_RANK_VARIANTS = (1e-7, 1e-11)  # [CONVENTION] method variants: SVD rank threshold (production MP_SV_REL)
MP_ORDER_VARIANTS = (12,)         # [CONVENTION] method variants: order cap, half the production MP_MAX_ORDER
RECOVERY_AMPLITUDES = tuple(10.0 ** (-0.5 * k) for k in range(4, 17))   # [CONVENTION] injected |a(190)|/A_ref, 1e-2..1e-8
RECOVERY_PHASES = tuple(0.7 + k * 1.5707963267948966 for k in range(4))  # [CONVENTION] four injection phases, pi/2 apart
RECOVERY_SWITCH_ON = (150.0, 5.0) # [CONVENTION] injections switched on by tanh at 150 M (width 5 M): fully on in L

# --- controls (closure pass) ----------------------------------------------------------------------
CONTROL_MOVED_REL = 0.05      # [CONVENTION] CTL-1: an unmatched E0 object pole is MOVED when an unmatched control object
                              # component lies within 5% of it in Re (one-to-one; wider than the MP_STABLE_REL gate)

# --- signatures and long QH (closure pass) --------------------------------------------------------------
PULSE_DEFAULT_CARRIER = 0.375 # [CONVENTION] pulse-search carrier when no spectral line in L is above a quantified floor
                              # (about Re of the BH n = 0 mode); a loop-delay test is then NOT_RUN (carrier not measured)

# --- floors (closure pass) -----------------------------------------------------------------------------
FLOOR_SEGMENTS = ("P", "R", "L1", "L2")   # [CONVENTION] pointwise refinement terms are graded on each of these windows
                                          # (and on the record before P and after L2), never on F as a whole
FLOOR_CREST_M = 16.76         # [CONVENTION] 2 pi / 0.375 (one carrier period): a refinement term at roundoff over this
                              # width is undefined, not zero; also the crest width of the floor at an onset crossing
LOW_ORDER_MIN = 0.694         # [CONVENTION] log2 of the golden ratio: below this observed order the Richardson remainder
                              # d_mf / (2^p - 1) exceeds d_cm, so the levels bound nothing (UNQUANTIFIED, not descriptive)
PULSE_LOCAL_PERIODS = 3.0     # [CONVENTION] the pulse support test uses the analytic envelope of a Tukey(0.5)-tapered
                              # segment of +-3 carrier periods (local), not of the whole record
LIBRARY_WINDOW_BOUNDS = {"prompt": (100.0, 190.0), "ringdown": (150.0, 190.0), "late": (190.0, 500.0),
                         "full": (100.0, 500.0)}   # [LIBRARY] docs/METHOD.md closed windows of the library's L2 norms

# --- classes (closure pass) -------------------------------------------------------------------------------
TRAPPED_MIN_SHARE = 0.5       # [CONVENTION] TRAPPED (a): the late ringing is "carried by" cavity poles when they hold at least half
                              # of the summed |a(190 M)| of the stable oscillatory components (BH-like included), beyond K_SIG
PRE_ONSET_TRIGGER_SNR = 1.0   # [CONVENTION] PRE_ONSET trigger: the pre-onset residual RMS reaches its numerical floor (was a literal)
DEFICIT_MIN_OVERLAP = 1e-12   # [CONVENTION] BH-deficit follow-up: a delay is admissible only if the delayed prompt copy keeps more
                              # than 1e-12 of its energy inside the window (was a literal in warnings_.py)

# --- atlas (closure pass) ---------------------------------------------------------------------------------
REFLECTION_AGREEMENT_REL = 1e-6  # [LIBRARY] reflection coefficients agree to 1e-6 across variants and an independent solver
                                 # (VERIFIED_BY_VARIATION, docs/METHOD.md section 6): per-factor term of the uncertainty of
                                 # a directly evaluated |R_b R_i| beyond its grid-interpolation term (GS-2; was a literal)
DELAY_RESOLVED_FLOOR_M = 1.0     # [LIBRARY] a group delay is RESOLVED when sigma_tau <= 1e-6 max(|tau|, 1 M) (docs/METHOD.md
                                 # section 6): the 1 M floor of the per-delay term of the uncertainty of tau_loop (GS-2)

# --- integrator (closure pass) ---------------------------------------------------------------------------
QH_LOOP_OMEGA = tuple(round(0.05 + 0.025 * k, 3) for k in range(39))   # [CONVENTION] 0.05..1.0 in steps of 0.025 (0.375
                              # included): frequencies at which the QH loop L = R_b R_qh is evaluated directly (no
                              # interpolation) for display and for QH class criterion (a) on the packet band (was a literal)

# --- atlas (closure pass, finish) ----------------------------------------------------------------------
ATLAS_QH_OMEGA = 0.375           # [CONVENTION] frequency at which the atlas reports |R_b R_QH| and tau_loop of the QH loop
                                 # (display only, decides no status: the E0 QH packet carrier, a point of QH_LOOP_OMEGA)

# --- floors (closure pass, finish) -----------------------------------------------------------------------
CONTROLS_REPRODUCTION_REL = 1e-12   # [CONVENTION] a re-run control block is used only if every production level it re-ran
                                    # (ECO/record, BH reference, QH stored correction) reproduces the exported native array to
                                    # max|y_rerun - y_export| <= 1e-12 max|y_export| on the same time grid; observed on E0: at
                                    # most 3.0e-14 (16 entries, every level; cross-platform roundoff), so a margin of about 30

# --- forward prediction (closure pass, re-audit; signature-rules/5, fixed before the rerun) ---------------------
QH_FP_EDGE_SHIFT_CARRIER = 0.125   # [CONVENTION] method term of a QH forward-prediction mismatch: each edge of the
                                   # comparison window moved by +-1/8 of the carrier period 2 pi/0.31 M (about 2.5 M;
                                   # an edge at the record end is moved inward only); the term is the largest
                                   # |mismatch(variant) - mismatch(adopted)| over the variants and levels.  The cut
                                   # (end of the data the prediction uses) stays at the valley

# --- QH-1 uncertainty terms (closure pass, finish) ------------------------------------------------------------
QH_SHIFT_WINDOW_SCAN = (60.0, 100.0, 0.25)   # [CONVENTION] (signature-rules/5, re-audit) method term of the free
                                           # hierarchy delay: the +-60 M cross-correlation window enlarged over these
                                           # half-widths (from, to, step; M), with a log-parabolic peak, a normalized
                                           # cross-correlation, a least-squares phase-factor fit and the estimator's error
                                           # on an exact copy; the largest change is the term.  The +-60 M window itself
                                           # cuts the decaying packet tail at about 5% of the crest; a narrower window
                                           # cuts more of the packet (FWHM about 37 M) and is not a variant (its change
                                           # is reported, descriptive)
QH_SHIFT_WINDOW_VARIANTS = (80.0, 100.0)   # [CONVENTION] mismatch only: enlarged windows whose mismatch is reported
                                           # (descriptive; the mismatch is defined on the packet window)
QH_SHIFT_TRUNCATED_WINDOW = 40.0           # [CONVENTION] descriptive only: the delay change for a +-40 M window is reported

# --- cavity continuation and long-QH packet windows (closure pass, re-audit; signature-rules/5, fixed before the rerun)
CAVITY_NEWTON_STALL = 1e-8   # [CONVENTION] (was cavity.NEWTON_STALL, value unchanged) the noise level of the continued
                             # loop condition's Newton iteration up to which a stalled root counts as converged (decides
                             # LOOP_ROOT vs NOT_CONVERGED in CAV-3; never relaxed to make a root converge).  How a stall
                             # is measured: cavity.newton_stall with the two constants below
# --- cavity Newton stall test (signature-rules/6 amendment, declared after the first run with the corrected library) --
# Up to /5 the first step below CAVITY_NEWTON_STALL that no longer halved was accepted, with that step as the
# iteration uncertainty.  The start-radius x1.5 variants of the GS poles stall at noise levels of about 1e-8 (their
# continuation starts 1.5 x 6/|Im w| out, so start errors grow by up to e^18), and one such step can fall below the
# criterion by roundoff: GS M/a = 0.40's variant (steps from 4e-9 to 4e-8, median 1.6e-8) was NOT_CONVERGED in the /5
# run and accepted after 6 steps in the first /6 run, whose GS 0.40 inputs differed from /5 only at roundoff (1e-14).
# The amended test reads the whole stall: a variant that has no step below tol runs CAVITY_NEWTON_ITERATIONS steps and
# has converged only when each of its last CAVITY_STALL_WINDOW steps is below CAVITY_NEWTON_STALL; the largest of them
# is its iteration uncertainty and their median its recorded stall level.  The criterion's value is unchanged; a
# variant whose noise straddles it is NOT_CONVERGED (UNTESTED), never accepted on one step.
CAVITY_NEWTON_ITERATIONS = 16   # [CONVENTION] Newton steps of a variant that does not reach tol (was at most 12): a start
                             # at the library pole is in the noise regime after at most 3 steps, so the window lies in it
CAVITY_STALL_WINDOW = 6      # [CONVENTION] the last steps that must all lie below CAVITY_NEWTON_STALL
QH_ISOLATION_EDGE_SHIFT_CARRIER = 0.25   # [CONVENTION] method term of a long-QH packet's amplitude, t_peak and fwhm:
                             # the window-local (isolation) envelope is evaluated on the adopted valley-to-valley window,
                             # on the windows with one edge moved by +-1/4 carrier period (2 pi/0.31 M; an edge at the
                             # record end moves inward only) and on the windows between the valleys of the alternative
                             # envelopes (crest envelope over 0.5 and 1.5 carrier periods, analytic-signal envelope);
                             # the term is the largest |variant - value| over these, the log-parabolic and the edge-cut
                             # variants
