"""Declared constants of the stage-5 protocol (METHOD.md).  Changing any of them is a protocol change: the value is
recorded in every results file and the check compares it."""
from __future__ import annotations

import math

from eco_signatures import rules as _rules

PROTOCOL_VERSION = "distinguishability-protocol/3"     # 3: the unknown-mass fit of METHOD.md sec. 5 redefined

# ---------------------------------------------------------------------------------------------------- records
N_SAMPLES = 7428                 # common grid samples used for every record (t <= 519.89 M; GS has one more)
DT = 0.07                        # common-grid spacing (M)
R_STAR_OBS = 95.0                # observer tortoise radius (M)
R_STAR_SRC = 55.0
MODEL_ORDER = ("GS", "WH", "BS", "QH")
EXPECTED_EXCLUDED = ("bs-sigma_c-0.270963-E0", "qh-EplM-1e+06-E0")


def areal_radius(r_star: float) -> float:
    """Schwarzschild areal radius r/M for tortoise radius r*/M (r* = r + 2 ln(r/2 - 1)), by bisection."""
    lo, hi = 2.0 + 1e-12, max(4.0, r_star + 10.0)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid + 2.0 * math.log(mid / 2.0 - 1.0) < r_star:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


R_OBS = areal_radius(R_STAR_OBS)          # 87.4895 M

# ---------------------------------------------------------------------------------------------------- windows
# Stage-3 sample sets: (lo, hi, closed_right).  PR is the amplitude reference and the prompt anchor.
WINDOWS = {k: _rules.WINDOWS[k] for k in ("P", "R", "PR", "L", "F")}
COMPARE = ("P", "R", "L", "F")
ANCHOR = "PR"
EDGE_VARIANTS = {
    "split145": {"P": (100.0, 145.0, False), "R": (145.0, 190.0, False)},
    "split155": {"P": (100.0, 155.0, False), "R": (155.0, 190.0, False)},
    "end450": {"L": (190.0, 450.0, True), "F": (100.0, 450.0, True)},
}

# ---------------------------------------------------------------------------------------------------- optimization
SHIFT_MAX = 5.0                  # production |tau| range (M)
SHIFT_DEMO = (20.0, 50.0)        # demonstrations of what free shifts remove
SHIFT_FRAME = 50.0               # every frame has room for the largest range
PAD_FACTOR = 8                   # frame >= PAD_FACTOR * n_W + 2 margin (variants 4, 16)
PAD_VARIANTS = (4, 16)
BOUNDARY_TOL = 0.5               # x dt: an optimum this close to the range edge is BOUNDARY
SUPPORT_LOSS_FLAG = 0.05         # fraction of a segment's norm moved outside the window (reported)
XATOL = 1e-9                     # bounded refinement tolerance on tau (M)

# ---------------------------------------------------------------------------------------------------- gates
WHITE_GATE = 0.0                 # rectangular gate for white comparisons (ramp length, M)
WHITE_GATE_VARIANT = 5.0
NOISE_RAMP = 5.0                 # Tukey ramps inside the window for noise-weighted comparisons (M)
NOISE_RAMP_VARIANTS = (0.0, 2.5, 10.0)

# ---------------------------------------------------------------------------------------------------- noise weighting
MASSES = (30.0, 60.0, 100.0, 200.0)       # M_sun, both members of a pair at the same mass
T_MSUN = 4.925490947e-6                   # G M_sun / c^3 (s)
F_DET = 10.0                              # detector low-frequency cut (Hz); variant 20 Hz
F_DET_VARIANT = 20.0
F_MAX = 5000.0                            # upper end of the band (Hz) = end of the noise curve
X_MIN = 6.0                               # radiation-zone cut x = omega r_o >= X_MIN
X_MIN_VARIANTS = (4.0, 8.0, None)
OMEGA_RAD = X_MIN / R_OBS                 # 0.0686 / M
CONVERSION = "TI"                         # taper Q, transform, divide by -i omega; "IT" is the variant
NOISE_INTERP = "loglog"                   # variant "linpsd"

# ---------------------------------------------------------------------------------------------------- unknown mass
# b is read on a's clock as b(p + (t - p - tau) / mu), mu = M_b / M_a, tau a source-clock delay (positive delays b),
# before both are cut on the same fixed window samples on a's clock.  The window end is the latest sample at which
# every trial of the domain reads b inside the record minus stage 3's record-edge zone:
# mu_lo (519.89 - 15) - tau_max = 398.912 M, so the last sample is 398.86 M (the bound 398.9 lies between samples).
MASS_FIT = {"window": (190.0, 398.9, True), "mu_lo": 0.8, "mu_hi": 1.25, "tau_max": 5.0, "pivot": 0.0,
            "n_mu": 181, "tau_sub": 1, "interp_order": 3, "record_edge": _rules.RECORD_EDGE_M,
            "merge": 0.25, "match": 1.0, "eps_M": 1e-12, "g_accept": 1e-7,
            "restarts": 4, "polish_steps": 4, "polish_rise": 1e-14, "start_offset": 0.25}
# the windows the longer delay ranges need (same rule): 0.8 x 504.89 - 20 = 383.912, - 50 = 353.912 M
MASS_SHIFT_WINDOWS = {20.0: (190.0, 383.9, True), 50.0: (190.0, 353.9, True)}
MASS_PROMPT_PIVOT = 150.99       # the BH prompt peak (M): the prompt-clock variant bounds the delay there

# ---------------------------------------------------------------------------------------------------- decisions
K_SIG = _rules.K_SIG                      # resolved / decided when beyond K_SIG x uncertainty (stage-3 rule)
ROUNDOFF_REL = _rules.ROUNDOFF_REL


def f_of_momega(m_omega: float, mass: float) -> float:
    """Frequency in Hz of dimensionless M omega at mass M (M_sun)."""
    return m_omega / (2.0 * math.pi * T_MSUN * mass)


def band(mass: float, x_min=X_MIN, f_det=F_DET, r_obs=R_OBS) -> tuple:
    """(f_lo, f_hi) of the noise-weighted analysis band at this mass."""
    f_rad = 0.0 if x_min is None else f_of_momega(x_min / r_obs, mass)
    return max(f_det, f_rad), F_MAX


def as_dict() -> dict:
    """Every declared constant, for the results file."""
    return {
        "protocol_version": PROTOCOL_VERSION, "n_samples": N_SAMPLES, "dt": DT, "r_star_obs": R_STAR_OBS,
        "r_obs": R_OBS, "windows": {k: list(v) for k, v in WINDOWS.items()}, "compare": list(COMPARE),
        "anchor": ANCHOR, "edge_variants": {k: {w: list(b) for w, b in v.items()} for k, v in EDGE_VARIANTS.items()},
        "shift_max": SHIFT_MAX, "shift_demo": list(SHIFT_DEMO), "shift_frame": SHIFT_FRAME, "pad_factor": PAD_FACTOR,
        "pad_variants": list(PAD_VARIANTS), "boundary_tol_dt": BOUNDARY_TOL, "support_loss_flag": SUPPORT_LOSS_FLAG,
        "xatol": XATOL, "white_gate_ramp": WHITE_GATE, "white_gate_variant": WHITE_GATE_VARIANT,
        "noise_ramp": NOISE_RAMP, "noise_ramp_variants": list(NOISE_RAMP_VARIANTS), "masses": list(MASSES),
        "t_msun": T_MSUN, "f_det": F_DET, "f_det_variant": F_DET_VARIANT, "f_max": F_MAX, "x_min": X_MIN,
        "x_min_variants": [None if x is None else x for x in X_MIN_VARIANTS], "omega_rad": OMEGA_RAD,
        "conversion": CONVERSION, "noise_interp": NOISE_INTERP,
        "mass_fit": {k: (list(v) if isinstance(v, tuple) else v) for k, v in MASS_FIT.items()},
        "mass_shift_windows": {str(k): list(v) for k, v in MASS_SHIFT_WINDOWS.items()},
        "mass_prompt_pivot": MASS_PROMPT_PIVOT, "k_sig": K_SIG,
        "bands_hz": {str(int(m)): list(band(m)) for m in MASSES},
    }
