"""Warnings: suspicious patterns that need a follow-up test before a residual is read either way.

States: NOT_RAISED (trigger evaluated and not met), RAISED (trigger met, follow-up inconclusive), CLEARED (benign
reading holds), CONFIRMED (adverse reading holds), NOT_RUN (the trigger could not be evaluated on the evidence it needs:
floor unknown, or incomplete for a positive finding; window too short; a non-finite quantity), NOT_APPLICABLE (no
interface).  A warning never discards a measurement; an unknown is never read as NOT_RAISED, and nothing is confirmed
or cleared on unknown evidence.

Evidence (window-evidence contract).  A trigger is a positive finding (a residual above its floor, a deficit beyond its
uncertainty) and is established only against COMPLETE floors; its negation also stands against a REFINEMENT_ONLY
floor, because the missing term can only raise the floor (NOT_RAISED).  A trigger met only against an incomplete floor
is NOT_RUN, and so is any trigger on an UNQUANTIFIED or non-finite floor.  A follow-up scalar (f_0, f_E_whole) is
decided against its threshold by evidence.decide on the ladder of its own three level values (evidence.scalar_uncertainty
at the residual's declared order), the first-order effect of the (COMPLETE) waveform floors on it being the other term
(the floor term; ``_follow_up``):
* ESTIMATE (the ladder CONVERGED): the fine value with floor term + sigma_num, every level also on the same side of the
  threshold, as before;
* LEVELS (NON_ASYMPTOTIC: the level spread is descriptive, kept in the record, never an uncertainty): every level with
  the floor term alone (CONFIRMED needs f_0 - K_SIG x floor term >= DEFICIT_F0 on every level; the CLEARED branch needs
  f_0 + K_SIG x floor term < DEFICIT_F0 on every level); a decision that changes with resolution is not decisive
  (RAISED, with the level states);
* levels that agree to roundoff (LEVELS_INDISTINGUISHABLE) add no spread beyond the floor term, which is still applied
  (the fine value, every level on the same side);
* a level on which the scalar is undefined, any other UNQUANTIFIED ladder, or a floor that is not COMPLETE: no
  uncertainty, the follow-up undecided (RAISED).
Records keep the ladder (``*_evidence``: a NON_ASYMPTOTIC sigma_num is labelled DESCRIPTIVE_SPREAD), the floor term,
the uncertainty given to the decision (``*_uncertainty``), its refinement mode and, in LEVELS mode, the level states.
The trigger (kappa against the ECO and BH window floors) and PRE_ONSET (window floor, waveform ladder: a Richardson
limit only when CONVERGED) rest on waveform floors, not on scalar ladders, and are unchanged by this rule.

* BH_DEFICIT (window W): kappa_W = ||psi_ECO||_W / ||psi_BH||_W < 1, i.e. less late signal than the BH.
  Trigger: the residual in W is resolved (window evidence, K_FLOOR) and kappa < 1 by more than K_SIG x u_kappa,
  u_kappa = (e_ECO + kappa e_BH) / ||psi_BH||_W, with e_ECO and e_BH the L2 floors of the ECO and BH signals in W (their
  own refinement, control and interpolation terms: window_evidence with signal "eco" / "bh").  (An earlier form,
  (1 + kappa) e_res, used the residual floor for both members; for a stored correction (QH) that floor is the
  correction's own and bounds neither member.)
  Follow-up, on every level: f_0 = cos^2(theta), the fraction of the residual r explained by a multiple c_0 psi_BH at
  zero lag (theta the angle between r and psi_BH), and f_E_whole = remainder_fraction x f_E_of_remainder =
  sin^2(theta) cos^2(phi), the fraction of the whole residual explained by the best single delayed copy g of the BH
  prompt segment (delays >= DEFICIT_MIN_DELAY with a copy overlap above DEFICIT_MIN_OVERLAP; phi the angle between the
  remainder r - c_0 psi_BH and g; None when no delay is admissible).  Floor terms, to first order, with e_r, e_b the L2
  floors of r and psi_BH in W and e_g that of psi_BH in PR (the copy's source): |d f_0| <= |d theta| <= e_r/||r|| +
  e_b/||psi_BH||, and |d f_E_whole| <= |d theta| + |d phi| with |d phi| <= (e_r/||r|| + 2 e_b/||psi_BH||) /
  sqrt(remainder_fraction) + e_g/||g|| (the remainder is a projection of r: it moves by e_r and by twice the relative
  tilt of psi_BH).  Each uncertainty is its floor term plus, for a CONVERGED ladder, its estimate (above).
  CONFIRMED (the residual is mostly the removal of the BH response) if f_0 >= DEFICIT_F0 on every level and
  f_0 - K_SIG sigma >= DEFICIT_F0; CLEARED (a delayed copy, not the BH itself, explains it) if f_0 < DEFICIT_F0 on every
  level with f_0 + K_SIG sigma < DEFICIT_F0, and f_E_whole >= DEFICIT_FE on every level with f_E_whole - K_SIG sigma_E
  >= DEFICIT_FE (sigma as the decision gives it: on the fine value with the estimate, or on every level with the floor
  term alone; see above); RAISED otherwise (levels that disagree, a decision that changes with resolution, an
  unquantified uncertainty, a margin within K_SIG).  The
  zero-lag fraction decides because a delayed copy of a damped sinusoid is a rescaled copy: for a residual made of BH
  ringing, any delay "explains" it as well as zero lag (found in development on BS: f_0 = 0.992, f_E = 0.98 on the full
  residual), so the delayed fit cannot clear a deficit that the zero-lag fit already explains.
  The remainder r - c_0 psi_BH is graded against the floor of W and reported (remainder_resolved): "mostly" means
  f_0 >= 1/2, so a CONFIRMED deficit can coexist with resolved content that is not the BH signal; a class that reads the
  deficit must test that content separately (classify does, through packets and lines).
* PRE_ONSET: residual in [PRE_ONSET_T0, t_c(8)), before any reflection at the interface can arrive.
  Trigger: its RMS reaches PRE_ONSET_TRIGGER_SNR x its numerical floor.  Follow-up on the Richardson-extrapolated
  limit of the residual waveform in that window (only when its own refinement ladder is CONVERGED): CLEARED (numerical)
  if the limit's RMS is within K_SIG x the floor of zero; CONFIRMED (resolution-independent, not attributable to the
  interface) if it reaches K_FLOOR x the floor; RAISED otherwise, and RAISED whenever the levels do not allow an
  extrapolated limit.  Against a REFINEMENT_ONLY floor only NOT_RAISED and CLEARED stand (a higher floor keeps both);
  every other outcome is NOT_RUN there.  NOT_APPLICABLE without an interface; NOT_RUN when the floor is unknown or the
  window is shorter than PRE_ONSET_MIN_WINDOW.
"""
from __future__ import annotations

import math
from typing import Optional

import numpy as np
from scipy.signal import correlate

from . import rules
from .evidence import (COMPLETE, CONVERGED, LEVEL_DEPENDENT, UNQUANTIFIED, decide, ladder, refinement_mode,
                       scalar_uncertainty, window_evidence, window_mask)
from .measures import causal_onset

NOT_RUN, NOT_RAISED, RAISED, CLEARED, CONFIRMED = "NOT_RUN", "NOT_RAISED", "RAISED", "CLEARED", "CONFIRMED"
ABOVE, BELOW, STRADDLES, SPLIT = "ABOVE", "BELOW", "STRADDLES", "LEVELS_SPLIT"      # follow-up decisions
INDISTINGUISHABLE = "LEVELS_INDISTINGUISHABLE"        # refinement mode of levels that agree to roundoff
_LEVEL_KEYS = ("kappa", "f_0", "c_0", "remainder_fraction", "f_E_of_remainder", "f_E_whole", "best_delay",
               "remainder_rms", "r_l2", "b_l2", "copy_l2")


def _finite(*xs) -> bool:
    return all(isinstance(x, (int, float)) and math.isfinite(x) for x in xs)


def _l2(ev, n: int) -> Optional[float]:
    """L2 form of a window floor (RMS x sqrt(n samples)); None when unknown or non-finite."""
    return ev.e_rms * math.sqrt(n) if (ev.quantified and _finite(ev.e_rms)) else None


def _side_rule(threshold: float):
    """ABOVE when q - K_SIG u >= threshold, BELOW when q + K_SIG u < threshold, otherwise STRADDLES."""
    k = rules.K_SIG

    def rule(q, u):
        if q - k * u >= threshold:
            return ABOVE
        if q + k * u < threshold:
            return BELOW
        return STRADDLES
    return rule


def _follow_up(levels, p: float, floor_term: Optional[float], threshold: float) -> dict:
    """Decision of a follow-up scalar (its coarse, medium, fine values) against ``threshold`` (module doc): ``side``
    ABOVE / BELOW (beyond K_SIG x the uncertainty, every level on that side), STRADDLES (within K_SIG), LEVELS_SPLIT
    (the levels lie on both sides of the threshold), LEVEL_DEPENDENT (decided on each level, the decision changes with
    resolution) or None (no uncertainty: the floor term unknown, or the ladder UNQUANTIFIED other than by levels that
    agree to roundoff).  ``evidence`` keeps the ladder (a NON_ASYMPTOTIC sigma_num is descriptive and enters no
    uncertainty), ``uncertainty`` is the u given to the rule (ESTIMATE: floor term + sigma_num; LEVELS and
    LEVELS_INDISTINGUISHABLE: the floor term alone)."""
    ev = scalar_uncertainty(levels, p)
    out = {"evidence": ev.as_dict(), "side": None, "refinement_mode": refinement_mode(ev), "uncertainty": None,
           "level_states": None}
    if floor_term is None or not _finite(floor_term):
        return out
    rule = _side_rule(threshold)
    if ev.state == UNQUANTIFIED and ev.reason.startswith("LEVELS_INDISTINGUISHABLE"):
        # the levels agree to roundoff: no spread beyond the floor term, which is still applied (module doc)
        dec = {"state": rule(ev.values[2], floor_term), "refinement_mode": INDISTINGUISHABLE,
               "uncertainty": floor_term, "level_states": None}
    else:
        dec = decide(rule, ev.values[2], floor_term, [ev], list(ev.values))
    side = dec["state"]
    vals = list(ev.values)
    # every level on the side the decision takes (automatic in LEVELS mode; required as before otherwise)
    if (side == ABOVE and not all(x >= threshold for x in vals)) or \
            (side == BELOW and not all(x < threshold for x in vals)):
        side = SPLIT
    out.update(side=side, refinement_mode=dec["refinement_mode"], uncertainty=dec["uncertainty"],
               level_states=dec["level_states"])
    return out


def _level_dependent_reason(name: str, d: dict) -> str:
    return (f"{name} decided on each refinement level with its floor term alone (its ladder is "
            f"{d['evidence']['state']}: the level spread is descriptive) changes with resolution (level states "
            f"{d['level_states']}): not decisive")


def _deficit_level(entry, m, level: int) -> dict:
    t = entry.t
    a, b = entry.eco[level][m], entry.bh[level][m]
    r = entry.res[level][m]
    rr, bb = float(r @ r), float(b @ b)
    if not (_finite(rr, bb) and rr > 0 and bb > 0):
        return dict.fromkeys(_LEVEL_KEYS)
    c0 = float(r @ b) / bb
    f0 = c0 * c0 * bb / rr
    rem = r - c0 * b
    remf = float(rem @ rem) / rr
    # best delayed copy of the BH prompt segment with delay >= DEFICIT_MIN_DELAY, fitted to the remainder
    g = np.where(window_mask(t, "PR"), entry.bh[level], 0.0)
    full_r = np.zeros_like(t)
    full_r[m] = rem
    num = correlate(full_r, g, mode="full", method="fft")[t.size - 1:]
    den = correlate(m.astype(float), g * g, mode="full", method="fft")[t.size - 1:]
    lags = np.arange(t.size) * (t[1] - t[0])
    ok = (lags >= rules.DEFICIT_MIN_DELAY) & (den > rules.DEFICIT_MIN_OVERLAP * float(g @ g))
    fE = sE = gn = None
    if ok.any() and remf > 0:
        frac = np.where(ok, num ** 2 / np.where(ok, den, 1.0) / float(rem @ rem), -np.inf)
        k = int(np.argmax(frac))
        fE, sE, gn = float(frac[k]), float(lags[k]), float(np.sqrt(den[k]))
    return {"kappa": float(np.linalg.norm(a) / math.sqrt(bb)), "f_0": f0, "c_0": c0, "remainder_fraction": remf,
            "f_E_of_remainder": fE, "f_E_whole": None if fE is None else fE * remf, "best_delay": sE,
            "remainder_rms": float(np.sqrt(np.mean(rem ** 2))), "r_l2": math.sqrt(rr), "b_l2": math.sqrt(bb),
            "copy_l2": gn}


def bh_deficit(entry, name: str = "L") -> dict:
    t = entry.t
    m = window_mask(t, name)
    n = int(m.sum())
    ev = window_evidence(entry, name)
    ev_e, ev_b = window_evidence(entry, name, signal="eco"), window_evidence(entry, name, signal="bh")
    lv = [_deficit_level(entry, m, k) for k in range(3)]
    f = lv[2]
    out = {"name": "BH_DEFICIT", "window": name, "kappa": f["kappa"], "kappa_levels": [x["kappa"] for x in lv],
           "floor": {"state": ev.state, "e_rms": ev.e_rms, "resolved": ev.resolved},
           "floor_eco": {"state": ev_e.state, "e_rms": ev_e.e_rms}, "floor_bh": {"state": ev_b.state, "e_rms": ev_b.e_rms},
           "f_0": f["f_0"], "f_0_levels": [x["f_0"] for x in lv], "c_0": f["c_0"],
           "remainder_fraction": f["remainder_fraction"], "f_E_of_remainder": f["f_E_of_remainder"],
           "f_E_levels": [x["f_E_of_remainder"] for x in lv], "f_E_whole_levels": [x["f_E_whole"] for x in lv],
           "best_delay": f["best_delay"]}
    done = lambda state, why: {**out, "state": state, "reason": why}
    if ev.resolved is None or not _finite(ev.e_rms, ev.signal_rms):
        return done(NOT_RUN, f"residual floor in {name} unknown ({ev.state})")
    if not ev.resolved:
        return done(NOT_RAISED, f"residual in {name} not resolved ({ev.state} floor; a higher floor keeps it so): "
                                "nothing to explain")
    if any(not _finite(x["kappa"]) for x in lv):
        return done(NOT_RUN, "kappa undefined on a level")
    e_a, e_b = _l2(ev_e, n), _l2(ev_b, n)
    if e_a is None or e_b is None:
        return done(NOT_RUN, f"floor of the ECO or BH signal in {name} unknown ({ev_e.state}, {ev_b.state}): kappa "
                             "has no uncertainty")
    u = (e_a + f["kappa"] * e_b) / f["b_l2"]
    out["kappa_uncertainty"] = u
    if not f["kappa"] < 1.0 - rules.K_SIG * u:
        return done(NOT_RAISED, f"kappa = {f['kappa']:.6g} not below 1 by K_SIG x {u:.3g}")
    out["remainder_rms"] = f["remainder_rms"]
    out["remainder_resolved"] = bool(f["remainder_rms"] >= rules.K_FLOOR * ev.e_rms)
    if {ev.state, ev_e.state, ev_b.state} != {COMPLETE}:
        return done(NOT_RUN, f"trigger met only against an incomplete floor (residual {ev.state}, ECO {ev_e.state}, "
                             f"BH {ev_b.state}): a resolved deficit is not established")

    K, F0, FE, p = rules.K_SIG, rules.DEFICIT_F0, rules.DEFICIT_FE, entry.declared_order["residual"]
    d_theta = ev.e_rms * math.sqrt(n) / f["r_l2"] + e_b / f["b_l2"]
    f0d = _follow_up(out["f_0_levels"], p, d_theta, F0)
    out.update(f_0_evidence=f0d["evidence"], f_0_floor_term=d_theta, f_0_uncertainty=f0d["uncertainty"],
               f_0_refinement_mode=f0d["refinement_mode"], f_0_level_states=f0d["level_states"],
               f_0_decision=f0d["side"])
    f0s, s0, side = out["f_0_levels"], f0d["uncertainty"], f0d["side"]
    if side is None:
        return done(RAISED, f"f_0 has no uncertainty (levels {f0d['evidence']['state']}: {f0d['evidence']['reason']})")
    if side == LEVEL_DEPENDENT:
        return done(RAISED, _level_dependent_reason("f_0", f0d))
    if side == ABOVE:
        return done(CONFIRMED, f"the residual is mostly the removal of (a multiple of) the BH signal at zero lag, on "
                               f"every level and beyond {K:g} sigma ({f0d['refinement_mode']})")
    if side != BELOW:
        return done(RAISED, f"f_0 levels {f0s} not on one side of {F0:g} beyond {K:g} x {s0:.3g}")
    fEw = out["f_E_whole_levels"]
    if any(not _finite(x) for x in fEw) or not _finite(f["copy_l2"]):
        return done(RAISED, "f_0 below threshold, but no admissible delayed copy on a level")
    mp = window_mask(t, "PR")
    ev_g = window_evidence(entry, "PR", signal="bh")
    e_g = _l2(ev_g, int(mp.sum())) if ev_g.state == COMPLETE else None
    d_phi = None if e_g is None else ((ev.e_rms * math.sqrt(n) / f["r_l2"] + 2.0 * e_b / f["b_l2"])
                                      / math.sqrt(f["remainder_fraction"]) + e_g / f["copy_l2"])
    fed = _follow_up(fEw, p, None if d_phi is None else d_theta + d_phi, FE)
    out.update(f_E_whole_evidence=fed["evidence"], f_E_floor_term=None if d_phi is None else d_theta + d_phi,
               f_E_whole_uncertainty=fed["uncertainty"], f_E_whole_refinement_mode=fed["refinement_mode"],
               f_E_whole_level_states=fed["level_states"], f_E_whole_decision=fed["side"])
    if fed["side"] is None:
        return done(RAISED, f"f_0 below threshold; the delayed-copy fraction has no uncertainty (levels "
                            f"{fed['evidence']['state']}, BH prompt floor {ev_g.state})")
    if fed["side"] == LEVEL_DEPENDENT:
        return done(RAISED, "f_0 below threshold; " + _level_dependent_reason("the delayed-copy fraction f_E_whole", fed))
    if fed["side"] == ABOVE:
        return done(CLEARED, f"a delayed copy of the BH prompt explains the residual, on every level and beyond {K:g} "
                             f"sigma ({fed['refinement_mode']})")
    return done(RAISED, f"neither the BH at zero lag nor one delayed copy explains the residual beyond {K:g} sigma")


def pre_onset(entry) -> dict:
    tc = causal_onset(entry, rules.ONSET_N_DEFAULT)
    if tc is None:
        return {"name": "PRE_ONSET", "state": "NOT_APPLICABLE", "reason": "no sharp interface"}
    lo, hi = rules.PRE_ONSET_T0, tc
    if hi < lo + rules.PRE_ONSET_MIN_WINDOW:
        return {"name": "PRE_ONSET", "state": NOT_RUN, "t_c8": tc,
                "reason": f"t_c(8) = {tc:.1f} leaves less than {rules.PRE_ONSET_MIN_WINDOW:g} M after {lo:g} M"}
    ev = window_evidence(entry, "P", (lo, hi))
    m = (entry.t >= lo) & (entry.t < hi)
    rms = [float(np.sqrt(np.mean(y[m] ** 2))) for y in entry.res]
    out = {"name": "PRE_ONSET", "window": [lo, hi], "t_c8": tc, "rms_levels": rms, "floor_rms": ev.e_rms,
           "floor_state": ev.state, "snr_num": ev.snr_num}
    done = lambda state, why: {**out, "state": state, "reason": why}
    if not ev.quantified or not (_finite(ev.e_rms, ev.snr_num) and ev.e_rms > 0):
        return done(NOT_RUN, f"floor unknown in the pre-onset window ({ev.state})")
    if ev.snr_num < rules.PRE_ONSET_TRIGGER_SNR:
        return done(NOT_RAISED, f"pre-onset residual below its numerical floor ({ev.state}; a higher floor keeps it so)")
    complete = ev.state == COMPLETE
    lad = ladder([r[m] for r in entry.res], entry.declared_order["residual"])
    out["refinement_state"] = lad.state
    if lad.state != CONVERGED:
        if not complete:
            return done(NOT_RUN, f"above a {ev.state} floor only; levels {lad.state}: trigger not established")
        return done(RAISED, f"above its floor; levels {lad.state} ({lad.reason}): no extrapolated limit")
    r_f, r_m = entry.res[2][m], entry.res[1][m]
    lim = r_f + (r_f - r_m) / (2.0 ** lad.p_obs - 1.0)
    lim_rms = float(np.sqrt(np.mean(lim ** 2)))
    out.update(limit_rms=lim_rms, limit_over_floor=lim_rms / ev.e_rms, p_obs=lad.p_obs)
    if not _finite(lim_rms):
        return done(NOT_RUN, "Richardson limit not finite")
    if lim_rms <= rules.K_SIG * ev.e_rms:
        return done(CLEARED, f"the Richardson limit is within K_SIG x the floor of zero: numerical ({ev.state} floor; "
                             "a higher floor keeps it so)")
    if not complete:
        return done(NOT_RUN, f"the Richardson limit exceeds K_SIG x a {ev.state} floor: CONFIRMED or RAISED needs a "
                             "COMPLETE floor")
    if lim_rms >= rules.K_FLOOR * ev.e_rms:
        return done(CONFIRMED, "the Richardson limit exceeds K_FLOOR x the floor: resolution-independent content")
    return done(RAISED, "the Richardson limit is neither consistent with zero nor resolved")
