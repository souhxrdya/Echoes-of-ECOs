"""Numerical uncertainty of every statistic of a pair (METHOD.md, sec. 7).

The statistic itself, with its optimization redone, is evaluated with
  * every run of the pair at the same level (paired ladder: coarse, medium, fine),
  * one run at a time at coarse and medium, the others fine (member ladders),
  * the fine records plus one run's signed interpolation-error estimate,
  * the fine records plus one of a run's signed control-difference waveforms.
Each three-level ladder is graded by the stage-3 rule (``eco_signatures.evidence.scalar_uncertainty``).  The
refinement term is max(paired, sum of members) when every ladder is CONVERGED (the stage-3 composition: equal
nominal spacing is not evidence that errors cancel); with a NON_ASYMPTOTIC ladder the same composition of level
spreads is descriptive (never called a bound) and a decision must hold on each paired level with it (the stage-3
window-floor convention); otherwise UNQUANTIFIED.  A run whose levels
leave the statistic unchanged to roundoff (a run that cancels exactly, such as the BH stage in QH - BH) contributes
nothing (NO_EFFECT).  Interpolation and control terms are sums of |change| over runs and controls.  A missing term is
never zero: the record is then REFINEMENT_ONLY.
"""
from __future__ import annotations

import math
from typing import Callable, Dict, List, Optional

import numpy as np

from eco_signatures import evidence as ev3

from . import conventions as C
from .inputs import Signal, difference

NO_EFFECT = "NO_EFFECT"
COMPLETE, REFINEMENT_ONLY, UNQUANTIFIED = ev3.COMPLETE, ev3.REFINEMENT_ONLY, ev3.UNQUANTIFIED


def pair_runs(a: Signal, b: Signal) -> list:
    seen = {}
    for r in a.runs + b.runs:
        seen.setdefault(r.rid, r)
    return list(seen.values())


def realizations(a: Signal, b: Signal, fn: Callable) -> dict:
    """Evaluate fn(a_rec, b_rec, d_rec) -> dict on every variant the propagation needs."""
    d = difference(a, b)
    runs = pair_runs(a, b)

    def go(levels=None, perturb=None):
        return fn(a.value(levels, perturb), b.value(levels, perturb), d.value(levels, perturb))

    out = {"nominal": go(), "paired": {}, "member": {}, "interp": {}, "controls": {}, "runs": {}}
    for lv in (0, 1):
        out["paired"][lv] = go({r.rid: lv for r in runs})
    for r in runs:
        out["runs"][r.rid] = {"order": r.order, "controls_state": r.controls_state,
                              "controls_reason": r.controls_reason, "interp": r.interp is not None,
                              "n_controls": len(r.controls)}
        out["member"][r.rid] = {lv: go({r.rid: lv}) for lv in (0, 1)}
        if r.interp is not None:
            # an estimate that is exactly zero (the run's native grid is the common grid) contributes nothing
            out["interp"][r.rid] = None if not np.any(r.interp) else go(perturb={r.rid: r.interp})
        for name, diff in r.controls:
            if not np.any(np.isfinite(diff)):
                out["controls"][(r.rid, name)] = {}          # no finite sample: not assessed (never zero)
            elif np.all(np.isfinite(diff)) and not np.any(diff):
                out["controls"][(r.rid, name)] = None        # the control leaves this run unchanged
            else:
                out["controls"][(r.rid, name)] = go(perturb={r.rid: diff})
    return out


def _same_to_roundoff(vals, ref) -> bool:
    tol = C.ROUNDOFF_REL * max(abs(ref), 1e-300)
    return all(abs(v - ref) <= tol for v in vals)


def summarize(key: str, real: dict) -> dict:
    """The uncertainty record of one scalar key."""
    nom = real["nominal"].get(key, float("nan"))
    rec = {"v": nom}
    if not (isinstance(nom, float) and math.isfinite(nom)):
        rec.update(basis=UNQUANTIFIED, mode=None, u=None, note="undefined")
        return rec
    runs = real["runs"]
    p_decl = min(r["order"] for r in runs.values())
    pv = [real["paired"][0].get(key), real["paired"][1].get(key), nom]
    paired = ev3.scalar_uncertainty(pv, p_decl)
    lads = [paired]
    member_sum, member_state = 0.0, {}
    for rid, lv in real["member"].items():
        vals = [lv[0].get(key), lv[1].get(key), nom]
        if any(v is None or not math.isfinite(v) for v in vals):
            member_state[rid] = UNQUANTIFIED
            lads.append(ev3.scalar_uncertainty(vals, runs[rid]["order"]))
            continue
        if _same_to_roundoff(vals[:2], nom):
            member_state[rid] = NO_EFFECT
            continue
        m = ev3.scalar_uncertainty(vals, runs[rid]["order"])
        member_state[rid] = m.state
        lads.append(m)
        if m.sigma is not None:
            member_sum += m.sigma
    states = [x.state for x in lads]
    members_quantified = all(s in ev3.QUANTIFIED or s == NO_EFFECT for s in member_state.values())
    paired_roundoff = paired.state == ev3.UNQUANTIFIED and _same_to_roundoff(pv[:2], nom)
    if paired_roundoff and all(s == NO_EFFECT for s in member_state.values()):
        ref_state, sigma_ref, mode = "ROUNDOFF", 0.0, ev3.ESTIMATE       # the statistic does not move with resolution
    elif paired_roundoff and members_quantified:
        # the paired levels agree to roundoff but single runs move it: the member sum alone (stage-3
        # MEMBER_BOUND_ONLY, descriptive), decided level by level
        ref_state, sigma_ref, mode = "MEMBER_BOUND_ONLY", member_sum, ev3.LEVELS
    elif all(s == ev3.CONVERGED for s in states):
        ref_state, sigma_ref, mode = ev3.CONVERGED, max(paired.sigma, member_sum), ev3.ESTIMATE
    elif all(s in ev3.QUANTIFIED for s in states):
        ref_state, mode = ev3.NON_ASYMPTOTIC, ev3.LEVELS
        sigma_ref = max(paired.sigma or 0.0, member_sum)                 # descriptive spread only
    else:
        ref_state, sigma_ref, mode = ev3.UNQUANTIFIED, None, None
    # interpolation and controls
    u_int, int_state = 0.0, "ASSESSED"
    for rid, info in runs.items():
        if not info["interp"]:
            int_state = "NOT_ASSESSED"
            continue
        r = real["interp"].get(rid)
        if r is None:
            continue
        v = r.get(key)
        if v is None or not math.isfinite(v):
            int_state = "NOT_ASSESSED"
            continue
        u_int += abs(v - nom)
    u_ctl, ctl_state = 0.0, "ASSESSED"
    for rid, info in runs.items():
        if info["controls_state"] != "ASSESSED":
            ctl_state = "NOT_ASSESSED"
    for (rid, name), r in real["controls"].items():
        if r is None:
            continue
        v = r.get(key) if r else None
        if v is None or not math.isfinite(v):
            ctl_state = "NOT_ASSESSED"
            continue
        u_ctl += abs(v - nom)
    if ref_state == ev3.UNQUANTIFIED:
        basis = UNQUANTIFIED
    elif int_state == "ASSESSED" and ctl_state == "ASSESSED":
        basis = COMPLETE
    else:
        basis = REFINEMENT_ONLY
    u_other = (u_int if int_state == "ASSESSED" else 0.0) + (u_ctl if ctl_state == "ASSESSED" else 0.0)
    # u: the refinement term plus the assessed other terms; with a DESCRIPTIVE_SPREAD refinement term it is a
    # descriptive scale (decisions are then also required on every paired level), never a bound
    u = None if sigma_ref is None else sigma_ref + u_other
    term = None if sigma_ref is None else ("ESTIMATE" if ref_state in (ev3.CONVERGED, "ROUNDOFF")
                                           else "DESCRIPTIVE_SPREAD")
    rec.update(basis=basis, mode=mode, u=u, ref_state=ref_state, refinement_term=term, sigma_ref=sigma_ref,
               sigma_paired=paired.sigma,
               paired_state=paired.state, member_sum=member_sum, members=member_state, u_interp=u_int,
               interp_state=int_state, u_controls=u_ctl, controls_state=ctl_state, u_other=u_other,
               levels=[pv[0], pv[1], nom], p_decl=p_decl)
    return rec


def _decision_u(rec: dict) -> Optional[float]:
    """The uncertainty a decision uses: the refinement term (CONVERGED: max(paired, member sum) Richardson estimate;
    NON_ASYMPTOTIC: the same composition of descriptive level spreads, the stage-3 window-floor convention, never
    called a bound) plus the interpolation and control terms."""
    if rec.get("basis") in (None, UNQUANTIFIED) or rec.get("mode") is None or rec.get("sigma_ref") is None:
        return None
    return float(rec["sigma_ref"]) + float(rec.get("u_other") or 0.0)


def _qs(rec: dict) -> list:
    return [rec["v"]] if rec["mode"] == ev3.ESTIMATE else list(rec["levels"])


def decide_positive(rec: dict, k: float = C.K_SIG) -> Optional[str]:
    """RESOLVED when the statistic exceeds k x its decision uncertainty (on every paired level when the ladder is
    NON_ASYMPTOTIC); UNRESOLVED when it does not on any; LEVEL_DEPENDENT otherwise.  RESOLVED needs a COMPLETE record
    (else NOT_DECISIVE); UNRESOLVED stands on an incomplete one (a missing term can only add)."""
    u = _decision_u(rec)
    if u is None:
        return None
    qs = _qs(rec)
    if not all(isinstance(q, float) and math.isfinite(q) for q in qs):
        return None
    hit = [q > k * u for q in qs]
    st = "RESOLVED" if all(hit) else ("UNRESOLVED" if not any(hit) else "LEVEL_DEPENDENT")
    if st == "RESOLVED" and rec["basis"] != COMPLETE:
        return "NOT_DECISIVE"
    return st


def decide_order(r1: dict, r2: dict, k: float = C.K_SIG) -> Optional[str]:
    """DECIDED when S1 - S2 exceeds k x (u1 + u2) with the same sign on every level used (the fine value when both
    ladders are CONVERGED, every paired level otherwise); UNDECIDED when it does not on any; LEVEL_DEPENDENT otherwise
    (including an ordering that flips between levels).  DECIDED needs both records COMPLETE."""
    u1, u2 = _decision_u(r1), _decision_u(r2)
    if u1 is None or u2 is None:
        return None
    if r1["mode"] == ev3.ESTIMATE and r2["mode"] == ev3.ESTIMATE:
        qs = [r1["v"] - r2["v"]]
    else:
        qs = [a - b for a, b in zip(r1["levels"], r2["levels"])]
    if not all(isinstance(q, float) and math.isfinite(q) for q in qs):
        return None
    # an ordering is a direction: every level must put the same pair first by more than k (u1 + u2)
    u = k * (u1 + u2)
    sts = ["LT" if q < -u else ("GT" if q > u else "UNDECIDED") for q in qs]
    if len(set(sts)) > 1:
        st = "LEVEL_DEPENDENT"
    else:
        st = "UNDECIDED" if sts[0] == "UNDECIDED" else "DECIDED"
    if st == "DECIDED" and not (r1["basis"] == COMPLETE and r2["basis"] == COMPLETE):
        return "NOT_DECISIVE"
    return st
