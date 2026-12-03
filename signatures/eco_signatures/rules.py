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
MP_MIN_AMPLITUDE = 1e-3   # [CONVENTION] components below 1e-3 of the largest are not reported

# --- cavity consistency (first-order, see cavity.py) ----------------------------------------------
CAVITY_Q_MIN = 10.0       # [PHYSICS] the first-order expansion about the real axis needs a long-lived pole
CAVITY_RATIO_TOL = 0.10   # [CONVENTION] |Im_pred / Im - 1| <= 0.1
CAVITY_PHASE_TOL = 0.10   # [CONVENTION] |resonance phase residual| <= 0.1 rad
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
