"""Per-entry signature pipeline: every measurement with its numerical evidence, method spread and scope.

``analyse_entry`` returns a JSON-serialisable record; ``analyse_library`` adds the cross-entry QH tests and
writes ``signatures/results/signatures.json``.  Inconclusive library entries are analysed for display only and
are marked so; they support no claim.

Uncertainty terms are reported separately for every observable: refinement (three levels; NON_ASYMPTOTIC is a
descriptive spread), controls (the observable recomputed on each actual control-difference record, summed; None
when any control loses the observable; NOT_ASSESSED without controls), and method (analysis-choice variants).
None is a rigorous bound and none silently defaults to 0.  A result whose control term is missing is labelled
REFINEMENT_ONLY; consumers decide what such a result may support.

Decisions on laddered scalars follow one rule (evidence.decide).  A NON_ASYMPTOTIC sigma_num is a descriptive level
spread: it stays in every record and never enters a decision as an uncertainty.  ESTIMATE (every ladder involved
CONVERGED): the fine value is decided with the other terms plus the ladders' Richardson-type estimates, as before;
LEVELS (a ladder NON_ASYMPTOTIC, none UNQUANTIFIED): the quantity is recomputed on each refinement level (same index =
same resolution on every input) and decided with the other terms alone, and a decision that changes with resolution
is LEVEL_DEPENDENT (not decisive); an UNQUANTIFIED ladder or an unknown other term decides nothing.  Here this governs
the residual-vs-BH-reference ringing comparison (``_bh_compare``: state LEVEL_DEPENDENT, abs_sum_levels and
tolerance_levels in LEVELS mode) and the loop-delay test (``_loop_delay_row``: row status LEVEL_DEPENDENT, which makes
the aggregate NOT_RUN and is listed in level_dependent_rows).  The QH forward prediction's dt and amplitude-ratio
uncertainties are descriptive (no decision uses them; their refinement modes are labelled), and its status is decided
on every level with the control sensitivity of the mismatch (no refinement sigma enters it).

Stable ringing components carry: matched_mode ({branch_id, state, basis} of the one-to-one match with a verified
library mode in any state, else None); verified_mode (branch_id only when that match is CONSISTENT); unlisted
(oscillatory, not BH-like and matched to no mode); root_check (rootcheck.check_component for unlisted GS/WH
components); cavity_pole, tri-state: True (verified mode, or root check CONFIRMED_POLE), False (BH-like,
non-oscillatory, no cavity, or root check ROOT_NEARBY_TENSION on the complete uncertainty), None (match without a
quantified comparison, in TENSION or SEEN_LEVEL_DEPENDENT; root check NOT_CONFIRMED (a failed search), unquantified,
ROOT_FOUND_LEVEL_DEPENDENT or ambiguous) with its basis; cavity_first_order is a display label of the first-order loop
estimate only (cavity.py), never a pole criterion.  A CONSISTENT comparison on the REFINEMENT_ONLY basis is kept (a
missing control term can only widen its tolerance); a TENSION on that basis is not robust and decides nothing; a
comparison that changes with resolution decides nothing.
"""
from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable, Dict, Optional

import numpy as np
from scipy.optimize import linear_sum_assignment

from . import RULES_VERSION, __version__, cavity, classify, delays, evidence, measures, numerics, pulses, qh, ringing
from . import rootcheck, rules, spectral
from . import warnings_ as warn
from .paths import RESULTS, assert_writable

BS_TEST_POLES = (complex(0.25, -0.01), complex(0.35, -0.03), complex(0.5, -0.08))   # recoverability probes
LOOP_AT = (0.1, 0.2, 0.3, 0.4)      # display frequencies of the loop function (no decision depends on them)


def _f(x):
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, complex):
        return [x.real, x.imag]
    if isinstance(x, np.ndarray):
        return x.tolist()
    raise TypeError(type(x))


def _assign(a, b, tol: float) -> dict:
    """One-to-one assignment of the values a to the values b (Hungarian on |a_i - b_j|), pairs within tol only."""
    if len(a) == 0 or len(b) == 0:
        return {}
    cost = np.abs(np.subtract.outer(np.asarray(a, float), np.asarray(b, float)))
    ri, ci = linear_sum_assignment(np.where(cost <= tol, cost, 1e12))
    return {int(i): int(j) for i, j in zip(ri, ci) if cost[i, j] <= tol}


# ------------------------------------------------------------------ control sensitivity of observables
def control_sensitivity(entry, fn: Callable[[np.ndarray], Dict[str, Optional[float]]]) -> dict:
    """Recompute scalar observables on every actual control-difference record of the residual and compare with the
    same observables of the base record at the control's level.  Returns per key the sum of |differences| over the
    controls (conservative), or None when the observable is undefined on any control or on the base at a control's
    level (unknown, not zero); the per-control values; and, per key, the controls that lost it."""
    cs = numerics.get_controls(entry)
    if cs.state != evidence.ASSESSED:
        return {"state": evidence.NOT_ASSESSED, "reason": cs.reason}
    base_cache, per, lost = {}, {}, {}
    for w in cs.waves:
        lv = w.level
        if lv not in base_cache:
            base_cache[lv] = fn(entry.res[lv])
        b = base_cache[lv]
        c = fn(entry.res[lv] + w.residual_diff)
        for k, v in b.items():
            if v is None or c.get(k) is None:
                lost.setdefault(k, []).append(w.name)
                continue
            per.setdefault(k, {})[w.name] = abs(c[k] - v)
    keys = sorted(set(per) | set(lost))
    return {"state": evidence.ASSESSED, "n_controls": len(cs.waves),
            "sum_abs": {k: None if k in lost else float(sum(per[k].values())) for k in keys},
            "per_control": per,
            "max_control": {k: max(per[k], key=per[k].get) for k in keys if k in per and k not in lost},
            "lost": lost}


def interp_sensitivity(entry, fn: Callable[[np.ndarray], Dict[str, Optional[float]]], signal: str = "res",
                       span: Optional[tuple] = None) -> dict:
    """Interpolation term of scalar observables (re-audit I2-F4), beside control_sensitivity: ``fn`` recomputed on the
    fine record of ``signal`` plus its signed common-grid interpolation estimate (numerics.get_interp_signed; the
    residual's is the ECO estimate minus the BH estimate, as the floors use) and compared with ``fn`` of the fine
    record.  Per key |difference| (``abs``), None where the observable is undefined on either (listed in ``lost``:
    unknown, never zero).  NOT_ASSESSED when there is no estimate or it is not finite over ``span`` (the time range
    ``fn`` reads; outside it the record is left as it is, so no undefined sample is filled in)."""
    ie = numerics.get_interp_signed(entry).get(signal)
    if ie is None:
        return {"state": evidence.NOT_ASSESSED, "reason": f"no interpolation estimate for {signal}"}
    t, ie = entry.t, np.asarray(ie, float)
    m = np.ones(t.shape, bool) if span is None else (t >= span[0]) & (t <= span[1])
    if not np.all(np.isfinite(ie[m])):
        return {"state": evidence.NOT_ASSESSED,
                "reason": "the interpolation estimate is not finite where the observable reads"}
    y = {"res": entry.res, "eco": entry.eco, "bh": entry.bh}[signal][2]
    b, c = fn(y), fn(y + np.where(m, ie, 0.0))
    out, lost = {}, []
    for k, v in b.items():
        if v is None or c.get(k) is None:
            out[k] = None
            lost.append(k)
        else:
            out[k] = float(abs(c[k] - v))
    return {"state": evidence.ASSESSED, "abs": out, "lost": lost, "span": None if span is None else list(span)}


def amplitude_controls(am: dict) -> dict:
    """Summary of the control terms of the amplitude and energy measures, in the layout of control_sensitivity:
    each measure carries its own term (measures.sensitivity: the measure recomputed with every actual control
    waveform acting on the inputs it reads, ECO, BH or residual, in their own units, summed); sum_abs[key] is that
    term when its controls_state is ASSESSED, else None, and every key that is not ASSESSED is listed in ``lost``
    with its state and reason (unknown, never zero).  state ASSESSED when at least one measure was assessed."""
    keys = sorted(k for k, v in am.items() if isinstance(v, dict) and "controls_state" in v)
    st = {k: am[k]["controls_state"] for k in keys}
    if not any(v == evidence.ASSESSED for v in st.values()):
        reasons = sorted({str(am[k].get("controls_reason")) for k in keys})
        return {"state": evidence.NOT_ASSESSED, "reason": "; ".join(reasons), "per_key_state": st}
    return {"state": evidence.ASSESSED, "source": "per-measure control terms (measures.sensitivity)",
            "sum_abs": {k: am[k].get("sigma_controls") if st[k] == evidence.ASSESSED else None for k in keys},
            "lost": {k: [f"{st[k]}: {am[k].get('controls_reason') or am[k].get('controls_lost')}"]
                     for k in keys if st[k] != evidence.ASSESSED},
            "per_key_state": st}


# ------------------------------------------------------------------ spectra
def _peak_rows(res: spectral.SpectrumResult, modes, components, p_decl, ctrl_peaks) -> list:
    rows = []
    for pk in res.peaks:
        if pk.above_floor is False:
            continue
        if pk.above_floor is None:
            rows.append({"omega": pk.omega, "rel_power": pk.rel_power, "floor": "UNQUANTIFIED", "line": False,
                         "note": "no quantified floor: not called a line"})
            continue
        if pk.leakage_candidate:
            rows.append({"omega": pk.omega, "rel_power": pk.rel_power, "leakage_candidate": True, "line": False,
                         "note": "explainable as taper leakage of a stronger peak: not a line"})
            continue
        lv = [spectral.match(pk.omega, ps, 0.5 * res.width0) for ps in res.level_peaks]
        ev = evidence.scalar_uncertainty([None if x is None else x.omega for x in lv], p_decl)
        tw = [spectral.match(pk.omega, ps, w0) for w0, ps in res.taper_peaks.values()]
        tw_w = [x.omega for x in tw if x is not None]
        meth = float(np.ptp(tw_w + [pk.omega])) if len(tw_w) == len(tw) else None
        tol = (rules.ASSOC_WIDTH0 * res.width0 if pk.fwhm is None else      # no measured width: taper width
               max(rules.ASSOC_WIDTH0 * res.width0, rules.ASSOC_FWHM * pk.fwhm))
        mode = min(modes, key=lambda m: abs(m.omega.real - pk.omega), default=None)
        mode_ok = mode is not None and abs(mode.omega.real - pk.omega) <= tol
        comp = min(components, key=lambda c: abs(c["omega"][0] - pk.omega), default=None)
        comp_ok = comp is not None and abs(comp["omega"][0] - pk.omega) <= tol
        cdiff = None
        if ctrl_peaks.get("state") == evidence.ASSESSED:
            vals = [spectral.match(pk.omega, ps, 0.5 * res.width0) for ps in ctrl_peaks["peaks"]]
            cdiff = None if any(v is None for v in vals) else float(sum(abs(v.omega - pk.omega) for v in vals))
        rows.append({"omega": pk.omega, "rel_power": pk.rel_power, "line": True, "leakage_candidate": False,
                     "fwhm": pk.fwhm, "width_state": pk.width_state, "blended": pk.blended, "floor_ratio": pk.floor_ratio,
                     "omega_levels": ev.as_dict(), "sigma_method_taper": meth, "taper_found_in": f"{len(tw_w)}/{len(tw)}",
                     "sigma_controls": cdiff, "controls_state": ctrl_peaks.get("state"),
                     "interp_state": "NOT_INCLUDED",          # re-audit I2-F4: a line position's terms are refinement,
                                                              # taper method and controls; its interpolation term is not
                                                              # computed (a descriptive position, decides no claim)
                     "verified_mode": mode.branch_id if mode_ok else None,
                     "verified_mode_omega": [mode.omega.real, mode.omega.imag] if mode_ok else None,
                     "width_vs_2Im": None if not (mode_ok and pk.width_state == "RESOLVED") else
                     pk.fwhm / (2 * abs(mode.omega.imag)),
                     "time_domain_component": comp["omega"] if comp_ok else None})
    for mid in {r.get("verified_mode") for r in rows if r.get("verified_mode")}:
        claim = [r for r in rows if r.get("verified_mode") == mid]
        best = min(claim, key=lambda r: abs(r["omega"] - r["verified_mode_omega"][0]))
        for r in claim:
            if r is not best:
                r["verified_mode"], r["verified_mode_omega"], r["width_vs_2Im"] = None, None, None
    return rows


def _spectral(entry, modes, components) -> dict:
    out = {}
    err = evidence.error_waveforms(entry, "res")
    cs = numerics.get_controls(entry)
    for name in ("L", "L1", "L2"):
        lo, hi, _ = rules.WINDOWS[name]
        hi = min(hi, float(entry.t[-1]))
        res = spectral.analyse_window(entry.t, entry.res, lo, hi, err=err)
        if cs.state == evidence.ASSESSED:
            cp = {"state": evidence.ASSESSED, "peaks": []}
            for w in cs.waves:
                om, P = spectral.window_power(entry.t, entry.res[w.level] + w.residual_diff, lo, hi, res.taper)
                cp["peaks"].append(spectral.peaks(om, P, res.width0))
        else:
            cp = {"state": evidence.NOT_ASSESSED}
        rows = _peak_rows(res, modes, components, entry.declared_order["residual"], cp)
        end_frac = float(np.max(np.abs(entry.res[2][(entry.t >= hi - 10) & (entry.t <= hi)])) /
                         max(np.max(np.abs(entry.res[2][(entry.t >= lo) & (entry.t <= hi)])), 1e-300))
        lines = [r for r in rows if r.get("line")]
        out[name] = {"window": [lo, hi], "taper": res.taper, "taper_fwhm": res.width0, "floor_state": res.floor_state,
                     "floor_terms": res.floor_terms, "fourier_2pi_over_T": 2 * math.pi / (hi - lo), "peaks": rows,
                     "n_lines_above_floor": len(lines),
                     "n_leakage_candidates": sum(bool(r.get("leakage_candidate")) for r in rows),
                     "n_peaks_associated_with_verified_modes": len({r["verified_mode"] for r in lines if r["verified_mode"]}),
                     "truncation_fraction_at_window_end": end_frac}
    return out


# ------------------------------------------------------------------ ringing
def _component_controls(entry, rr, comps, a_ref: float) -> dict:
    """Control sensitivity of every stable component: Re and Im of omega and of a(T_REF)/A_ref, separately, refitted
    in the production window and settings on each control-difference record and on the base record at the
    control's level (ringing.track: one-to-one, gated by frequency and by complex amplitude at the window start)."""
    if not comps:
        return {"state": "NOT_APPLICABLE"}
    return control_sensitivity(entry, _component_fn(entry, rr, comps, a_ref))


def _component_interp(entry, rr, comps, a_ref: float) -> dict:
    """Interpolation term of every stable component (re-audit I2-F4): the same refit on the fine record plus its
    signed interpolation estimate over the fit window (``interp_sensitivity``)."""
    if not comps:
        return {"state": "NOT_APPLICABLE"}
    s0, end = rr.window
    return interp_sensitivity(entry, _component_fn(entry, rr, comps, a_ref), "res", (s0 - 1.0, end + 1.0))


def _component_fn(entry, rr, comps, a_ref: float):
    """Re and Im of omega and of a(T_REF)/A_ref of every stable component (keys re<i>, im<i>, ar<i>, ai<i>), refitted
    on a record in the production window and settings (ringing.track); None for a component the refit loses."""
    def fn(y):
        hit = ringing.track(entry.t, y, rr.window, comps, a_ref)
        out = {}
        for i, d in enumerate(hit):
            a = None if d is None else d.at(ringing.T_REF) / a_ref
            out.update({f"re{i}": None if d is None else d.omega.real, f"im{i}": None if d is None else d.omega.imag,
                        f"ar{i}": None if a is None else a.real, f"ai{i}": None if a is None else a.imag})
        return out
    return fn


def _attach_controls(c: dict, i: int, ctrl: dict) -> None:
    if ctrl.get("state") == evidence.ASSESSED:
        sa, lost = ctrl["sum_abs"], ctrl["lost"]
        c["sigma_controls_re"], c["sigma_controls_im"] = sa.get(f"re{i}"), sa.get(f"im{i}")
        c["sigma_controls_a190"] = [sa.get(f"ar{i}"), sa.get(f"ai{i}")]
        c["controls_lost_in"] = sorted({n for k in (f"re{i}", f"im{i}") for n in lost.get(k, [])})
        c["controls_state"] = "LOST_IN_CONTROL" if c["controls_lost_in"] else evidence.ASSESSED
    else:
        c["sigma_controls_re"] = c["sigma_controls_im"] = None
        c["sigma_controls_a190"] = [None, None]
        c["controls_state"] = ctrl.get("state", evidence.NOT_ASSESSED)


def _attach_interp(c: dict, i: int, itp: dict) -> None:
    """Component i's interpolation term (``_component_interp``; re-audit I2-F4): sigma_interp_re/im and
    sigma_interp_a190 with interp_state ASSESSED; LOST_IN_INTERPOLATION when the refit loses the component (the term is
    unknown, never zero); otherwise the producer's state (NOT_ASSESSED, NOT_APPLICABLE) and no term."""
    if itp.get("state") == evidence.ASSESSED:
        a = itp["abs"]
        c["sigma_interp_re"], c["sigma_interp_im"] = a.get(f"re{i}"), a.get(f"im{i}")
        c["sigma_interp_a190"] = [a.get(f"ar{i}"), a.get(f"ai{i}")]
        lost = any(k in itp["lost"] for k in (f"re{i}", f"im{i}", f"ar{i}", f"ai{i}"))
        c["interp_state"] = "LOST_IN_INTERPOLATION" if lost else evidence.ASSESSED
    else:
        c["sigma_interp_re"] = c["sigma_interp_im"] = None
        c["sigma_interp_a190"] = [None, None]
        c["interp_state"] = itp.get("state", evidence.NOT_ASSESSED)


def _cavity_pole(c: dict, has_cavity: bool) -> tuple:
    """Tri-state cavity_pole and its basis (module doc)."""
    m = c["matched_mode"]
    if m is not None and m["state"] == "CONSISTENT":
        return True, f"consistent with the verified library pole {m['branch_id']}"
    if c["bh_qnm_like"]:
        return False, "BH-like: the subtracted Schwarzschild n = 0 ringdown"
    if c["non_oscillatory"]:
        return False, f"non-oscillatory (Re w < {rules.TAIL_RE_MAX:g}): tail approximant"
    if m is not None and m["state"] == "SEEN_LEVEL_DEPENDENT":
        return None, (f"matched the verified pole {m['branch_id']}, but the comparison, decided on each refinement level "
                      "(a NON_ASYMPTOTIC ladder: its spread is descriptive), changes with resolution: not decisive")
    if m is not None:
        pole = ("the library pole whose spread is unknown (UNQUANTIFIED: its variants agree to roundoff)"
                if "mode_sigma_num" in m and m["mode_sigma_num"] is None else "the verified pole")
        return None, (f"matched {pole} {m['branch_id']} in state {m['state']}: the comparison does not "
                      "decide whether it is that pole, a changed pole or another component")
    if not has_cavity:
        return False, "no reflecting surface: no cavity"
    rc = c.get("root_check")
    bst = c.get("bh_qnm_like_state")
    if bst in (evidence.LEVEL_DEPENDENT, evidence.UNQUANTIFIED) and (rc or {}).get("state") != "CONFIRMED_POLE":
        return None, ("whether it is the subtracted Schwarzschild n = 0 ringdown "
                      + ("changes with resolution (BH-likeness decided on each refinement level)"
                         if bst == evidence.LEVEL_DEPENDENT else
                         "is not decided (an unknown term or missing refinement levels leave its BH-likeness open)")
                      + ": not decisive, and no verified root of the pole condition identifies it")
    if rc is None:
        return None, "unlisted component without a root check"
    st = rc.get("state")
    if st == "CONFIRMED_POLE":
        return True, (f"unlisted; the library's pole condition has a verified root consistent with it "
                      f"(basis {rc.get('basis', 'COMPLETE')})")
    if st == "ROOT_NEARBY_TENSION":
        return False, "unlisted; the root the library's solver reaches from it differs beyond the complete uncertainty"
    if st == "NOT_CONFIRMED":
        return None, ("unlisted; the library's solver seeded at the component converges in no family: a failed "
                      "search, not evidence that no root is there")
    if st == "ROOT_FOUND_LEVEL_DEPENDENT":
        return None, ("unlisted; a root was found, but its comparison with the component, decided on each refinement "
                      "level (a NON_ASYMPTOTIC ladder: its spread is descriptive), changes with resolution: not decisive")
    return None, f"unlisted; root check {st}"


def _bh_sum_controls(entry, a_ref: float, rwin, bwin, r_c: dict, b_c: dict) -> dict:
    """Control sensitivity of s = a_res(T_REF) + a_BH(T_REF) at the BH n = 0 frequency.  A control changes the
    residual (res + residual_diff) and, when it acts on the BH run, the BH reference itself (bh + diff); the
    residual's BH-like component r_c and the reference's b_c are tracked (ringing.track) at the control's level in
    their own production windows and |ds| is summed over the controls.  A control on which either component is lost
    makes the term unknown (None)."""
    cs = numerics.get_controls(entry)
    if cs.state != evidence.ASSESSED:
        return {"state": evidence.NOT_ASSESSED, "reason": cs.reason, "sum_abs": None}

    def a_at(y, win, comp):
        d = ringing.track(entry.t, y, win, [comp], a_ref)[0]
        return None if d is None else d.at(ringing.T_REF) / a_ref
    base, per, lost = {}, {}, []
    for w in cs.waves:
        lv = w.level
        if lv not in base:
            base[lv] = (a_at(entry.res[lv], rwin, r_c), a_at(entry.bh[lv], bwin, b_c))
        r0, b0 = base[lv]
        r1 = a_at(entry.res[lv] + w.residual_diff, rwin, r_c)
        b1 = a_at(entry.bh[lv] + w.diff, bwin, b_c) if w.member == "bh" else b0
        if None in (r0, b0, r1, b1):
            lost.append(w.name)
            continue
        per[w.name] = abs((r1 + b1) - (r0 + b0))
    return {"state": evidence.ASSESSED, "n_controls": len(cs.waves), "per_control": per, "lost": lost,
            "sum_abs": None if lost else float(sum(per.values()))}


def _bh_sum_interp(entry, a_ref: float, rwin, bwin, r_c: dict, b_c: dict) -> dict:
    """Interpolation term of s = a_res(T_REF) + a_BH(T_REF) (re-audit I2-F4): the residual's BH-like component and the
    reference's own refitted on each fine record plus its own signed interpolation estimate over its window
    (``interp_sensitivity``); |da_res| + |da_BH| (no cancellation between the two credited).  NOT_ASSESSED without an
    estimate; LOST_IN_INTERPOLATION (unknown) when a refit loses its component."""
    def a_fn(win, comp):
        def fn(y):
            d = ringing.track(entry.t, y, win, [comp], a_ref)[0]
            return {"a": None if d is None else d.at(ringing.T_REF) / a_ref}
        return fn
    r = interp_sensitivity(entry, a_fn(rwin, r_c), "res", (rwin[0] - 1.0, rwin[1] + 1.0))
    b = interp_sensitivity(entry, a_fn(bwin, b_c), "bh", (bwin[0] - 1.0, bwin[1] + 1.0))
    if r["state"] != evidence.ASSESSED or b["state"] != evidence.ASSESSED:
        return {"state": evidence.NOT_ASSESSED, "reason": r.get("reason") or b.get("reason"), "sum_abs": None}
    dr, db = r["abs"].get("a"), b["abs"].get("a")
    if dr is None or db is None:
        return {"state": "LOST_IN_INTERPOLATION", "sum_abs": None,
                "reason": "a refit on the record plus its interpolation estimate loses the component"}
    return {"state": evidence.ASSESSED, "residual": dr, "bh_reference": db, "sum_abs": float(dr + db)}


def minus_bh_state(abs_sum: float, abs_bh: float, u: Optional[float]) -> str:
    """MINUS_BH / DIFFERENT / UNINFORMATIVE / UNQUANTIFIED for |a_res + a_BH| against the tolerance
    BH_RINGING_MATCH_REL |a_BH| and K_SIG x the uncertainty u (see ``_bh_compare``).  It is the rule of one decision:
    ``_bh_compare`` applies it once on the fine values (ESTIMATE, u including the CONVERGED refinement estimates) or
    once per refinement level (LEVELS, u the method and controls terms alone); u is never a descriptive level spread."""
    if u is None:
        return "UNQUANTIFIED"
    tol = rules.BH_RINGING_MATCH_REL * abs_bh
    if abs_sum > max(rules.K_SIG * u, tol):
        return "DIFFERENT"
    return "MINUS_BH" if rules.K_SIG * u <= tol else "UNINFORMATIVE"


_A190_PARTS = (("residual", "re", "a190_re"), ("residual", "im", "a190_im"), ("bh", "re", "a190_re"),
               ("bh", "im", "a190_im"))


def _bh_compare(r_c: dict, b_c: dict, ctl: dict, itp: Optional[dict] = None) -> dict:
    """The comparison record of s = a_res(T_REF) + a_BH(T_REF) (``_bh_ringing``) from the residual's BH-like component
    ``r_c``, the BH reference's own n = 0 component ``b_c``, the control sensitivity ``ctl`` of s
    (``_bh_sum_controls``) and its interpolation term ``itp`` (``_bh_sum_interp``; None: not assessed).

    Terms other than refinement: the method terms of both amplitudes, Re and Im added (no ECO/BH cancellation assumed),
    plus the control sensitivity of s and its interpolation term (basis COMPLETE with both); without either, the
    terms that are assessed (basis REFINEMENT_ONLY); an interpolation term lost in its refit is unknown
    (UNQUANTIFIED).  Refinement (evidence.decide on the four a(T_REF) ladders, Re and Im of both amplitudes): ESTIMATE
    (all four CONVERGED) adds their Richardson-type estimates and decides on the fine values, as before; LEVELS (one
    NON_ASYMPTOTIC, none UNQUANTIFIED) recomputes s_l = a_res,l + a_BH,l and |a_BH,l| on each refinement level and
    decides each with the other terms alone (the descriptive spreads stay in ``refinement_ladders``, never in u): the
    shared state, else LEVEL_DEPENDENT (not decisive); a ladder UNQUANTIFIED or an unknown method term: UNQUANTIFIED.
    ``uncertainty`` is the u given to the rule (``uncertainty_refinement_method`` the same without the controls term)."""
    ar, ab = complex(*r_c["a190_over_A_ref"]), complex(*b_c["a190_over_A_ref"])
    s = ar + ab
    comp = {"residual": r_c, "bh": b_c}
    lads = [comp[who][key] for who, _, key in _A190_PARTS]
    u_meth = evidence.combine(*r_c["a190_sigma_method"], *b_c["a190_sigma_method"])
    u_ctl = ctl.get("sum_abs")
    u_other = u_meth if u_ctl is None else evidence.combine(u_meth, u_ctl)
    itp = itp or {"state": evidence.NOT_ASSESSED, "sum_abs": None}
    i_st, u_itp = itp.get("state"), itp.get("sum_abs")
    if i_st == "LOST_IN_INTERPOLATION":
        u_other = None                                       # an unknown term, never zero
    elif i_st == evidence.ASSESSED:
        u_other = None if u_itp is None else evidence.combine(u_other, u_itp)
    lv = [evidence.ladder_levels(x) for x in lads]
    q_levels = None if any(x is None for x in lv) else [
        (complex(lv[0][k], lv[1][k]) + complex(lv[2][k], lv[3][k]), abs(complex(lv[2][k], lv[3][k]))) for k in range(3)]
    rule = lambda q, u: minus_bh_state(abs(q[0]), q[1], u)
    dec = evidence.decide(rule, (s, abs(ab)), u_other, lads, q_levels)
    mode = dec["refinement_mode"]
    if mode is None or u_meth is None or u_other is None:
        basis = "UNQUANTIFIED"
    else:
        basis = "COMPLETE" if (u_ctl is not None and i_st == evidence.ASSESSED) else "REFINEMENT_ONLY"
    if mode == evidence.ESTIMATE:
        u_rm = evidence.combine(u_meth, *(evidence.decision_sigma(x) for x in lads))
    else:
        u_rm = u_meth if mode == evidence.LEVELS else None
    cmp = {"residual_a190": [ar.real, ar.imag], "bh_a190": [ab.real, ab.imag],
           "ratio": [(ar / ab).real, (ar / ab).imag], "sum": [s.real, s.imag], "abs_sum": abs(s),
           "tolerance": rules.BH_RINGING_MATCH_REL * abs(ab), "uncertainty": dec["uncertainty"],
           "uncertainty_refinement_method": None if dec["uncertainty"] is None else u_rm,
           "uncertainty_method": u_meth, "refinement_mode": mode,
           "refinement_ladders": {f"{who}_{part}": {k: (comp[who][key] or {}).get(k) for k in
                                                     ("state", "sigma_num", "sigma_kind", "levels", "p_obs")}
                                  for who, part, key in _A190_PARTS},
           "controls": {k: v for k, v in ctl.items() if k != "per_control"}, "interpolation": itp, "basis": basis,
           "state": dec["state"] if dec["state"] is not None else "UNQUANTIFIED",
           "rule": (f"MINUS_BH if |s| <= {rules.BH_RINGING_MATCH_REL:g}|a_BH| and K_SIG u <= that; DIFFERENT if "
                    "|s| > max(K_SIG u, tolerance); else UNINFORMATIVE.  Refinement: ESTIMATE (every a(190) ladder "
                    "CONVERGED) adds their estimates to u; LEVELS (a ladder NON_ASYMPTOTIC: a descriptive spread) "
                    "decides on each refinement level with u = method (+ controls) terms, LEVEL_DEPENDENT when the "
                    "levels disagree")}
    if mode == evidence.LEVELS and dec["q_levels"] is not None:
        cmp.update(abs_sum_levels=[abs(q[0]) for q in dec["q_levels"]],
                   tolerance_levels=[rules.BH_RINGING_MATCH_REL * q[1] for q in dec["q_levels"]],
                   level_states=dec["level_states"])
    return cmp


def _bh_ringing(entry, a_ref: float, rr, comps) -> dict:
    """The residual's BH-like ringing against the BH reference's own, as complex amplitudes at T_REF (sign and
    phase).  s = a_res + a_BH is the ECO total's component at the BH n = 0 frequency.  MINUS_BH: |s| <=
    BH_RINGING_MATCH_REL |a_BH| with K_SIG x uncertainty below that tolerance; DIFFERENT: |s| above both K_SIG x
    uncertainty and the tolerance; otherwise UNINFORMATIVE (``minus_bh_state``).  Uncertainty: method terms of both
    amplitudes, Re and Im added (no ECO/BH cancellation assumed), plus the control sensitivity of s itself; without
    the control term the result is labelled REFINEMENT_ONLY.  Refinement (``_bh_compare``): the CONVERGED estimates of
    the four a(190) ladders join u (ESTIMATE); with a NON_ASYMPTOTIC ladder the comparison is made on every refinement
    level with the other terms alone (LEVELS; LEVEL_DEPENDENT when the levels disagree); an UNQUANTIFIED ladder leaves
    it UNQUANTIFIED.  Each reading at the n = 0 frequency (residual, BH reference, ECO total) is kept in its three
    cases (ringing.near: FOUND, NOT_FOUND, UNDECIDED: a component whose BH-likeness is LEVEL_DEPENDENT or UNQUANTIFIED
    is a detected feature that is not decided, never 'none found'): eco_total.found_state and .undecided, the
    residual's and the reference's states, and a not_compared_reason that says which."""
    tot = ringing.extract(entry, a_ref, signal="eco", variants=False)
    bhx = ringing.extract(entry, a_ref, signal="bh")
    r_n, b_n = ringing.near(comps, ringing.BH_QNM), ringing.near(bhx.stable, ringing.BH_QNM)
    e_n = ringing.near(tot.stable, ringing.BH_QNM)
    r_c, b_c, e_c = r_n["component"], b_n["component"], e_n["component"]
    cmp, why = None, None
    if r_c is None or b_c is None:
        part, rd = ("the residual", r_n) if r_c is None else ("the BH reference", b_n)
        und = ", ".join(f"{u['omega'][0]:.6g}{u['omega'][1]:+.6g}i ({u['state']})" for u in rd["undecided"])
        why = (f"no stable BH-like component in {part}" if rd["state"] == "NOT_FOUND" else
               f"no stable component in {part} is decided BH-like: the BH-likeness of {und} is not decided "
               "(LEVEL_DEPENDENT: it changes with resolution; UNQUANTIFIED: an unknown term or missing levels)")
    else:
        cmp = _bh_compare(r_c, b_c, _bh_sum_controls(entry, a_ref, rr.window, bhx.window, r_c, b_c),
                          _bh_sum_interp(entry, a_ref, rr.window, bhx.window, r_c, b_c))
    recov = ringing.recoverability(entry, a_ref, "eco", ringing.BH_QNM)
    und_rows = lambda n: [{"omega": u["omega"], "state": u["state"], "accepted": u["accepted"]} for u in n["undecided"]]
    return {"residual_vs_bh_reference": cmp, "not_compared_reason": why,
            "residual_bh_mode_reading": r_n["state"], "bh_reference_bh_mode_reading": b_n["state"],
            "eco_total": {"status": tot.status, "window": list(tot.window), "floor_state": tot.floor_state,
                          "window_end": tot.window_end,
                          "found": None if e_c is None else e_c["omega"],
                          "found_amplitude": None if e_c is None else e_c["amplitude_at_start_over_A_ref"],
                          "found_state": e_n["state"], "undecided": und_rows(e_n),
                          "recoverability": recov},
            "bh_reference_extraction": {"status": bhx.status, "window": list(bhx.window),
                                        "floor_state": bhx.floor_state, "window_end": bhx.window_end},
            "bh_reference_amplitude": None if b_c is None else b_c["amplitude_at_start_over_A_ref"]}


def _ringing(entry, a_ref: float) -> dict:
    rr = ringing.extract(entry, a_ref, signal="res")
    out = rr.as_dict()
    comps = out["stable_components"]
    ctrl = _component_controls(entry, rr, comps, a_ref)
    itp = _component_interp(entry, rr, comps, a_ref)
    out["controls"] = {k: v for k, v in ctrl.items() if k not in ("sum_abs", "per_control")}
    out["interpolation"] = {k: v for k, v in itp.items() if k != "abs"}
    for i, c in enumerate(comps):
        _attach_controls(c, i, ctrl)
        _attach_interp(c, i, itp)
        c["non_oscillatory"] = bool(c["tail_like"])
        c["bh_qnm_like_state"] = ringing.bh_likeness_state(c)      # WITHIN / BEYOND / LEVEL_DEPENDENT / UNQUANTIFIED
        c["bh_qnm_like"] = c["bh_qnm_like_state"] == evidence.WITHIN
    # after the control terms are attached; one-to-one, keyed by the component's index
    mode_cmp = ringing.compare_with_modes(comps, entry.modes, rejected=rr.rejected)
    by_idx = {r["component_index"]: r for r in mode_cmp if r.get("component_index") is not None}
    lp = cavity.loop(entry.reflectivity) if entry.reflectivity is not None else None
    cand = [i for i, c in enumerate(comps) if not (c["non_oscillatory"] or c["bh_qnm_like"])]
    direct = (dict(zip(cand, cavity.direct_checks(entry, [complex(*comps[i]["omega"]) for i in cand])))
              if lp is not None and cand else {})
    for i, c in enumerate(comps):
        w = complex(*c["omega"])
        row = by_idx.get(i)
        c["matched_mode"] = (None if row is None else
                             {"branch_id": row["branch_id"], "state": row["state"], "basis": row.get("basis"),
                              "mode_sigma_num": row["mode_sigma_num"]})
        c["verified_mode"] = row["branch_id"] if row is not None and row["state"] == "CONSISTENT" else None
        c["unlisted"] = not (c["bh_qnm_like"] or c["non_oscillatory"]) and row is None
        g = cavity.compare(lp, w) if i in direct else None
        d = direct.get(i)
        c["cavity_check"] = g                       # exported-grid values: display only
        c["cavity_direct"] = None if d is None else {**d, "interpolation_shift": cavity.interpolation_shift(g, d)}
        c["cavity_first_order"] = cavity.first_order_label(d, c["quality"])
        c["root_check"] = (rootcheck.check_component(entry.model, entry.value, c)
                           if c["unlisted"] and entry.model in ("GS", "WH") else None)
        c["cavity_pole"], c["cavity_pole_basis"] = _cavity_pole(c, lp is not None)
    # A verified pole without a component is a negative finding only when the extraction completed against a quantified
    # floor (atlas._ringing_clause): otherwise no search ran there, and the row is NOT_ANALYSED, never NOT_SEEN (a
    # completed search that found nothing), and gets no injection calibration.
    searched = rr.status == "OK" and rr.floor_state in (evidence.COMPLETE, evidence.REFINEMENT_ONLY)
    for row in mode_cmp:                         # an unseen verified pole: injection limit at its frequency
        if row["state"] == "NOT_SEEN" and not searched:
            row["state"] = "NOT_ANALYSED"
            row["not_analysed_reason"] = f"ringing extraction {rr.status} (floor {rr.floor_state})"
            row.pop("not_seen_reason", None)
        elif row["state"] == "NOT_SEEN":
            rec = ringing.recoverability(entry, a_ref, "res", complex(*row["mode"]))
            row["recoverability"] = {k: rec.get(k) for k in ("state", "A_thr_over_A_ref", "threshold_bracketed",
                                                             "A_first_failed_over_A_ref", "floor_state", "window")}
    out["mode_comparison"] = mode_cmp
    out["bh_like"] = ringing.bh_like(comps)
    out["bh_ringing"] = _bh_ringing(entry, a_ref, rr, comps)
    if entry.model == "BS":
        out["bs_recoverability"] = [ringing.recoverability(entry, a_ref, "res", w) for w in BS_TEST_POLES]
    return out


# ------------------------------------------------------------------ cavity
def _cavity(entry) -> Optional[dict]:
    """GS/WH loop function L = R_b R_i: per verified mode the grid display values, the first-order estimates
    evaluated directly at the exact Re(omega) for every mode (no Q gate; the label marks Q < CAVITY_Q_MIN as outside
    the approximation's domain) with their derivative spread, |O1 - O2| approximation estimate and interpolation
    shift, and the exact loop condition L(omega) = 1 by analytic continuation (cavity.exact_roots, root_state with
    the mode's own sigma_num in Re and Im).  That sigma_num is the library's variation spread of a verified pole, a
    non-laddered input (the same constant on every refinement level: an "other" term of evidence.decide), not a level
    spread of this package; no ladder of this package enters the decision."""
    if entry.reflectivity is None:
        return None
    lp = cavity.loop(entry.reflectivity)
    ws = [m.omega for m in entry.modes]
    direct = cavity.direct_checks(entry, ws)
    exact = cavity.exact_roots(entry, ws)
    rows = []
    for m, d, ex in zip(entry.modes, direct, exact):
        g = cavity.compare(lp, m.omega)
        rows.append({"branch_id": m.branch_id, "evidence": m.evidence, "omega": [m.omega.real, m.omega.imag],
                     "quality": m.quality, "decay_time": m.decay_time, "sigma_num": m.sigma_num, "grid": g,
                     "first_order": {**d, "interpolation_shift": cavity.interpolation_shift(g, d)},
                     "first_order_label": cavity.first_order_label(d, m.quality),
                     "exact": ex, "exact_state": cavity.root_state(ex, m.sigma_num, m.sigma_num)})
    Ri = entry.reflectivity.interface
    return {"plane": entry.reflectivity.plane, "resolved_fraction": float(lp["ok"].mean()),
            "max_abs_Ri_minus_1": float(np.max(np.abs(np.abs(Ri.R) - 1))),
            "loop_at": {f"{r['omega']:g}": r for r in cavity.loop_at(entry, LOOP_AT)},
            "modes": rows}


# ------------------------------------------------------------------ QH packets in E0
QH_ENV_OMEGA = 0.31          # crest-envelope width for QH packets: one period at the reddened carrier


def _qh_forward_one(t, c, t1, t2, EplM, width):
    """Second packet predicted from the record before the valley between packets 1 and 2 only (C_2 = L C_1)."""
    env = pulses.crest_envelope(c, width)
    i1, i2 = int(np.searchsorted(t, t1)), int(np.searchsorted(t, t2))
    cut = i1 + int(np.argmin(env[i1:i2]))
    pred = qh.predict_next_packet(t, c, t1, float(t[cut]), EplM)["c2_pred"]
    m = (t >= t[cut]) & (t <= t[-1] - rules.RECORD_EDGE_M)
    ep = pulses.crest_envelope(pred, width)
    ap, am = pulses.envelope(pred), pulses.envelope(c)
    kp, km = int(np.argmax(np.where(m, ep, 0))), int(np.argmax(np.where(m, env, 0)))
    jp, jm = int(np.argmax(np.where(m, ap, 0))), int(np.argmax(np.where(m, am, 0)))
    tp, _ = pulses._parabola(t, ap, jp)                 # analytic-envelope maxima, parabolically refined
    tm, _ = pulses._parabola(t, am, jm)
    # comparison-window edge variants (rules.QH_FP_EDGE_SHIFT_CARRIER; the cut fixed): the start +-d, the end at the
    # record edge moved inward only
    d = rules.QH_FP_EDGE_SHIFT_CARRIER * 2 * math.pi / QH_ENV_OMEGA
    t_end = float(t[-1] - rules.RECORD_EDGE_M)

    def mm(lo, hi):
        w = (t >= lo - 1e-9) & (t <= hi + 1e-9)
        mx = float(np.max(np.abs(c[w]))) if w.any() else 0.0
        return float(np.max(np.abs((c - pred)[w])) / mx) if mx > 0 else float("nan")
    edges = {"start-": mm(t[cut] - d, t_end), "start+": mm(t[cut] + d, t_end), "end-": mm(t[cut], t_end - d)}
    return {"t_cut": float(t[cut]), "dt": float(tp - tm), "dt_crest": float(t[kp] - t[km]),
            "t_measured": float(tm), "t_predicted": float(tp),
            "t_measured_crest": float(t[km]), "t_predicted_crest": float(t[kp]),
            "amplitude_ratio": float(ep[kp] / env[km]),
            "max_mismatch": float(np.max(np.abs((c - pred)[m])) / np.max(np.abs(c[m]))),
            "max_mismatch_edge_variants": edges,
            "relative_L2_mismatch": float(np.linalg.norm((c - pred)[m]) / np.linalg.norm(c[m]))}


def _qh_forward(entry, pu) -> Optional[dict]:
    """Forward prediction of the second E0 packet from the first (only data before the valley), on all levels.
    Status (shape tolerance, the rule of the long-record packets): PASS when max|c - L c_1| + its control sensitivity
    (when assessed) + its method term <= LOOP_IDENTITY_MAX max|c| after the cut on every level; FAIL when every level
    exceeds it by more than those terms (controls assessed); otherwise NOT_DECISIVE.  The method term is the largest
    change of the mismatch over the comparison-window edge variants (rules.QH_FP_EDGE_SHIFT_CARRIER: the start moved by
    +-1/8 carrier period, the end at the record edge inward only; the cut fixed) on any level; unknown, it decides
    nothing (NOT_DECISIVE, UNQUANTIFIED).  The timing offset and the amplitude ratio are reported with their
    uncertainties as descriptive quantities: the prediction neglects the response's direct (non-loop) part after
    the cut, a physical term, so a test at numerical precision would test that neglect, not the loop.  No decision
    uses uncertainty_dt or uncertainty_amplitude_ratio: they add the ladder's sigma_num whatever its state, and
    refinement_mode_dt / refinement_mode_amplitude_ratio label it (LEVELS: a NON_ASYMPTOTIC ladder, whose descriptive
    level spread such an uncertainty then contains; None: unquantified).  The status uses no refinement sigma (the
    mismatch is tested on every level).  Internal consistency of the production correction with its own loop
    L = R_b R_QH, not an independent benchmark."""
    ps = pu["pulses"]
    if len(ps) < 2:
        return None
    t, EplM = entry.t, entry.params["EplM"]
    width = int(round(2 * math.pi / QH_ENV_OMEGA / (t[1] - t[0])))
    t1, t2 = ps[0]["t"], ps[1]["t"]
    lv = [_qh_forward_one(t, entry.res[k], t1, t2, EplM, width) for k in range(3)]
    p = entry.declared_order["residual"]
    f = lv[2]
    ev_dt = evidence.scalar_uncertainty([x["dt"] for x in lv], p).as_dict()
    ev_ar = evidence.scalar_uncertainty([x["amplitude_ratio"] for x in lv], p).as_dict()
    ctrl = control_sensitivity(entry, lambda y: {k: v for k, v in _qh_forward_one(t, y, t1, t2, EplM, width).items()
                                                  if k in ("dt", "amplitude_ratio", "max_mismatch")})
    # method: the crest-envelope estimator (sample-quantised: +- dt/2) against the refined analytic one
    meth = abs(f["dt_crest"] - f["dt"]) + 0.5 * float(t[1] - t[0])
    sa = ctrl["sum_abs"] if ctrl.get("state") == evidence.ASSESSED else {}
    u_dt = evidence.combine(ev_dt["sigma_num"], meth, sa.get("dt"))
    u_ar = evidence.combine(ev_ar["sigma_num"], sa.get("amplitude_ratio"))
    mism = [x["max_mismatch"] for x in lv]
    c_mm = sa.get("max_mismatch")
    fin = lambda x: x is not None and math.isfinite(x)
    m_lv = [max(abs(v - x["max_mismatch"]) for v in x["max_mismatch_edge_variants"].values())
            if all(fin(v) for v in x["max_mismatch_edge_variants"].values()) and fin(x["max_mismatch"]) else None
            for x in lv]
    u_meth = None if any(x is None for x in m_lv) else max(m_lv)
    status, basis = evidence.forward_status(mism, c_mm, u_meth, rules.LOOP_IDENTITY_MAX)   # the shared rule
    return {**f, "levels": lv, "max_mismatch_levels": mism, "max_mismatch_controls": c_mm,
            "max_mismatch_method": u_meth, "max_mismatch_method_levels": m_lv,
            "dt_levels": ev_dt, "amplitude_ratio_levels": ev_ar, "sigma_method_dt": meth,
            "controls": {k: v for k, v in ctrl.items() if k not in ("max_control", "per_control")},
            "uncertainty_dt": u_dt, "uncertainty_amplitude_ratio": u_ar,
            "refinement_mode_dt": evidence.refinement_mode(ev_dt),
            "refinement_mode_amplitude_ratio": evidence.refinement_mode(ev_ar),
            "uncertainty_kind": "DESCRIPTIVE", "status": status, "basis": basis,
            "rule": (f"max|c - L c_1| + control sensitivity (when assessed) + method term <= "
                     f"{rules.LOOP_IDENTITY_MAX:g} max|c| after the cut on every level (FAIL only when every level "
                     "exceeds by more than those terms; an unknown method term decides nothing); the method term is the "
                     f"largest mismatch change over the comparison-window edges moved by +-{rules.QH_FP_EDGE_SHIFT_CARRIER:g} "
                     "carrier period; dt and the amplitude ratio are descriptive (their uncertainties decide nothing; "
                     "with refinement mode LEVELS they contain a descriptive level spread)"),
            "note": "uses only the record before the valley between packets 1 and 2 (forward prediction); "
                    "internal consistency with the implemented loop, not an independent benchmark"}


def _qh_identity(entry, pu) -> Optional[dict]:
    ps = pu["pulses"]
    if len(ps) < 2:
        return None
    lc = delays.qh_loop_consistency(entry, ps[0]["t"], ps[1]["t"] - ps[0]["t"])
    lc["status"] = "PASS" if lc["second_packet_suppression"] <= rules.LOOP_IDENTITY_MAX else "FAIL"
    lc["note"] = ("identity check: L applied to the complete record (c - L*c = c_1 for a geometric series); it uses "
                  "the second packet itself and is not a prediction")
    return lc


def _pulse_controls(entry, carrier, t_from, prod_times) -> dict:
    """Packet times and amplitudes re-detected on every control-difference record (same floor, same level as the
    control), assigned one-to-one to the base packets of that level and through them to the production packets
    (``prod_times``).  Per production packet: sum of |dt| and |da|/a over the controls, or None when any control
    loses, splits or cannot be assigned to that packet (unknown, not zero).  A control that changes the packet
    structure is listed."""
    from .evidence import local_floor
    cs = numerics.get_controls(entry)
    if cs.state != evidence.ASSESSED:
        return {"state": evidence.NOT_ASSESSED, "reason": cs.reason}
    width = int(round(carrier / (entry.t[1] - entry.t[0])))
    lf = local_floor(entry, "res", width)
    if lf.total is None:
        return {"state": "FLOOR_UNKNOWN"}
    t_to = float(entry.t[-1]) - rules.RECORD_EDGE_M
    zero = np.zeros_like(entry.t)
    tol = 0.5 * rules.MIN_SPACING_PERIODS * carrier
    n = len(prod_times)
    base, rows, changed, unknown = {}, [], [], set()
    sum_dt, sum_da = [0.0] * n, [0.0] * n
    for w in cs.waves:
        lv = w.level
        if lv not in base:
            base[lv] = pulses.detect(entry.t, entry.res[lv], zero, carrier, t_from, t_to, lv, lf.total).pulses
        b = base[lv]
        c = pulses.detect(entry.t, entry.res[lv] + w.residual_diff, zero, carrier, t_from, t_to, lv, lf.total).pulses
        to_prod = _assign([p.t for p in b], prod_times, tol)
        from_prod = {k: j for j, k in to_prod.items()}
        hit = _assign([p.t for p in b], [q.t for q in c], tol)
        dts, das = [None] * n, [None] * n
        for i in range(n):
            j = from_prod.get(i)
            if j is None or j not in hit:
                unknown.add(i)
                continue
            p, q = b[j], c[hit[j]]
            dts[i], das[i] = abs(q.t - p.t), abs(q.a - p.a) / p.a
            sum_dt[i] += dts[i]
            sum_da[i] += das[i]
        if len(c) != len(b) or len(hit) != len(b):
            changed.append(w.name)
        rows.append({"control": w.name, "level": lv, "n_base": len(b), "n_control": len(c), "dt": dts, "da_rel": das})
    return {"state": evidence.ASSESSED, "n_controls": len(cs.waves), "per_control": rows,
            "sum_abs_dt": [None if i in unknown else sum_dt[i] for i in range(n)],
            "sum_rel_da": [None if i in unknown else sum_da[i] for i in range(n)],
            "packets_unknown_under_controls": sorted(unknown), "packet_structure_changed_by": changed}


def _pulse_interp(entry, carrier, t_from, prod_times) -> dict:
    """Interpolation term of the packet times and amplitudes (re-audit I2-F4): the packets re-detected on the fine
    record plus its signed interpolation estimate (the floor and settings of ``_pulse_controls``), assigned one-to-one
    to the production packets; per packet |dt| and |da|/a, None when the packet is lost, split or not assigned (unknown,
    not zero).  NOT_ASSESSED when the estimate is missing or not finite over the search span."""
    from .evidence import local_floor
    t = entry.t
    width = int(round(carrier / (t[1] - t[0])))
    lf = local_floor(entry, "res", width)
    if lf.total is None:
        return {"state": "FLOOR_UNKNOWN"}
    t_to = float(t[-1]) - rules.RECORD_EDGE_M
    span = (t_from - carrier, t_to + carrier)
    m = (t >= span[0]) & (t <= span[1])
    ie = numerics.get_interp_signed(entry).get("res")
    if ie is None or not np.all(np.isfinite(np.asarray(ie, float)[m])):
        return {"state": evidence.NOT_ASSESSED, "reason": "no finite interpolation estimate over the search span"}
    zero = np.zeros_like(t)
    det = lambda y: pulses.detect(t, y, zero, carrier, t_from, t_to, 2, lf.total).pulses
    b, c = det(entry.res[2]), det(entry.res[2] + np.where(m, ie, 0.0))
    tol = 0.5 * rules.MIN_SPACING_PERIODS * carrier
    n = len(prod_times)
    from_prod = {k: j for j, k in _assign([p.t for p in b], prod_times, tol).items()}
    hit = _assign([p.t for p in b], [q.t for q in c], tol)
    dt, da, unknown = [None] * n, [None] * n, []
    for i in range(n):
        j = from_prod.get(i)
        if j is None or j not in hit:
            unknown.append(i)
            continue
        p, q = b[j], c[hit[j]]
        dt[i], da[i] = float(abs(q.t - p.t)), float(abs(q.a - p.a) / p.a)
    return {"state": evidence.ASSESSED, "abs_dt": dt, "rel_da": da, "packets_unknown": unknown,
            "packet_structure_changed": len(c) != len(b) or len(hit) != len(b), "span": list(span)}


def _loop_rule(tau: float):
    """Decision of a spacing-minus-delay difference d with uncertainty u: UNINFORMATIVE when K_SIG u exceeds
    LOOP_TEST_MAX_REL_TOL x tau (the tolerance is comparable to the delay itself: no test), else PASS when |d| <=
    K_SIG u, FAIL otherwise."""
    def rule(d, u):
        if rules.K_SIG * u > rules.LOOP_TEST_MAX_REL_TOL * tau:
            return "UNINFORMATIVE"
        return "PASS" if abs(d) <= rules.K_SIG * u else "FAIL"
    return rule


def _loop_delay_row(sp: dict, tau: float, s_tau: float, c: Optional[float], ci: Optional[float]) -> dict:
    """One spacing (a pulses spacing ladder with value and sigma_method) against the loop delay tau (spread s_tau),
    with the control term c and the interpolation term ci of the spacing (None: unknown).  Decided by evidence.decide
    on the spacing's ladder with the other terms u_other = sigma_method + s_tau + c + ci: ESTIMATE (CONVERGED) adds
    its sigma_num, as before; LEVELS
    (NON_ASYMPTOTIC: a descriptive spread, kept as sigma_num) decides each level's spacing minus tau with u_other alone,
    LEVEL_DEPENDENT when the levels disagree; an UNQUANTIFIED ladder or an unknown term: NOT_RUN.  The
    refinement-and-method-only status is the same decision without the controls term."""
    rule = _loop_rule(tau)
    lv = evidence.ladder_levels(sp)
    ql = None if lv is None else [x - tau for x in lv]
    d = sp["value"] - tau
    full = evidence.decide(rule, d, evidence.combine(sp.get("sigma_method"), s_tau, c, ci), [sp], ql)
    rm = evidence.decide(rule, d, evidence.combine(sp.get("sigma_method"), s_tau), [sp], ql)
    return {"spacing": sp["value"], "loop_delay": tau, "difference": d,
            "sigma_num": sp.get("sigma_num"), "sigma_kind": sp.get("sigma_kind"), "refinement_state": sp.get("state"),
            "sigma_method": sp.get("sigma_method"), "sigma_loop": s_tau, "sigma_controls": c, "sigma_interp": ci,
            "refinement_mode": full["refinement_mode"], "uncertainty": full["uncertainty"],
            "status": full["state"] or "NOT_RUN", "difference_levels": full["q_levels"],
            "level_states": full["level_states"], "uncertainty_refinement_method": rm["uncertainty"],
            "status_refinement_method_only": rm["state"] or "NOT_RUN",
            "level_states_refinement_method_only": rm["level_states"]}


def _loop_aggregate(rows: list) -> tuple:
    """(status, level_dependent_rows) of the loop-delay test: FAIL if any row fails; NOT_RUN if any row is NOT_RUN or
    LEVEL_DEPENDENT (the indices of the latter are listed); UNINFORMATIVE if any row is; PASS otherwise."""
    sts = [r["status"] for r in rows]
    ld = [i for i, s in enumerate(sts) if s == evidence.LEVEL_DEPENDENT]
    status = ("FAIL" if "FAIL" in sts else "NOT_RUN" if ("NOT_RUN" in sts or ld) else
              "UNINFORMATIVE" if "UNINFORMATIVE" in sts else "PASS")
    return status, ld


def _loop_delay_test(entry, sig) -> Optional[dict]:
    """Every packet spacing against the object's own loop delay at the packet carrier (GS/WH: tau_b + tau_i
    evaluated directly at the measured dominant late frequency, spread over its taper band; QH: the packet-weighted
    group delay of L = R_b R_QH and its dispersion).  None when fewer than two packets were found; NOT_RUN when the
    carrier is not measured (no line above a quantified floor) or a term is unknown (a control that lost a packet
    makes its spacings NOT_RUN); the refinement-and-method-only status is reported beside it.  Each row is decided by
    ``_loop_delay_row`` (a NON_ASYMPTOTIC spacing ladder on its levels; LEVEL_DEPENDENT rows make the test NOT_RUN and
    are listed in level_dependent_rows)."""
    pu = sig["pulses"]
    if not pu.get("search_state", "").startswith("COMPLETED") or pu["n_separated"] < 2:
        return None
    if "spacings" not in pu:
        return {"status": "NOT_RUN", "reason": "packet count differs between levels: no level evidence for spacings",
                "summary": None}
    w_dom = pu["dominant_omega_L"]
    if entry.model in ("GS", "WH"):
        if pu.get("dominant_omega_default"):
            return {"status": "NOT_RUN", "summary": None,
                    "reason": "no spectral line above a quantified floor in L: the carrier, and so the loop delay at "
                              "it, is not measured"}
        w0 = sig["spectral"]["L"]["taper_fwhm"]
        band = cavity.loop_at(entry, w_dom + 0.5 * w0 * np.array([-1.0, -0.5, 0.0, 0.5, 1.0]))
        if not all(r["resolved"] for r in band):
            return {"status": "NOT_RUN", "reason": "exported coefficients not RESOLVED across the carrier band",
                    "summary": None}
        tau = band[2]["tau_loop"]
        s_tau = float(np.ptp([r["tau_loop"] for r in band]))
        basis = (f"tau_b + tau_i evaluated directly at the dominant late frequency {w_dom:.4f} (spread over +-half "
                 f"the taper FWHM; L-window floor {sig['spectral']['L']['floor_state']})")
    elif entry.model == "QH":
        idc = (sig.get("qh_loop") or {}).get("identity_check")
        if idc is None:
            return {"status": "NOT_RUN", "reason": "no loop identity data", "summary": None}
        tau, s_tau = idc["loop_weighted_tau"], idc["loop_tau_dispersion"]
        basis = "group delay of L = R_b R_QH weighted by |C|^2 |L|^2 (weighted standard deviation as its spread)"
    else:
        return {"status": "NOT_RUN", "reason": "no loop function: BS has no reflecting surface", "summary": None}
    ctrl, itp = pu.get("controls", {}), pu.get("interpolation", {})
    rows = []
    for i, sp in enumerate(pu["spacings"]):
        if ctrl.get("state") == evidence.ASSESSED:
            a, b = ctrl["sum_abs_dt"][i], ctrl["sum_abs_dt"][i + 1]
            c = None if (a is None or b is None) else a + b
        else:
            c = None
        dts = itp.get("abs_dt") or [] if itp.get("state") == evidence.ASSESSED else []
        ci = (dts[i] + dts[i + 1]) if (i + 1 < len(dts) and dts[i] is not None and dts[i + 1] is not None) else None
        rows.append(_loop_delay_row(sp, tau, s_tau, c, ci))
    status, ld = _loop_aggregate(rows)
    return {"status": status, "basis": basis, "loop_delay": tau, "rows": rows, "level_dependent_rows": ld,
            "controls_state": ctrl.get("state", evidence.NOT_ASSESSED),
            "interp_state": itp.get("state", evidence.NOT_ASSESSED),
            "rule": (f"PASS if |spacing - tau| <= {rules.K_SIG:g} u, FAIL otherwise; UNINFORMATIVE if "
                     f"{rules.K_SIG:g} u > {rules.LOOP_TEST_MAX_REL_TOL:g} tau.  u = method + loop spread + controls "
                     "+ interpolation, "
                     "plus the spacing's refinement estimate when CONVERGED (ESTIMATE); a NON_ASYMPTOTIC spacing is "
                     "decided on each level without its descriptive spread (LEVELS; LEVEL_DEPENDENT rows make the test "
                     "NOT_RUN)"),
            "summary": [[r["spacing"], r["loop_delay"], r["uncertainty"], r["status"]] for r in rows]}


# ------------------------------------------------------------------ entry
def analyse_entry(entry) -> dict:
    t = entry.t
    a_ref = entry.A_ref
    wins = evidence.all_windows(entry)
    cs = numerics.get_controls(entry)
    sig = {"entry_id": entry.entry_id, "model": entry.model, "params": entry.params, "value": entry.value,
           "label": entry.label, "state": entry.state, "reasons": entry.reasons,
           "validation_assessment": entry.validation_assessment,
           "usable_for_claims": entry.usable_for_claims, "residual_source": entry.residual_source,
           "provenance": entry.provenance, "adapter_checks": entry.checks,
           "controls_provenance": {"state": cs.state, "reason": cs.reason, **cs.provenance,
                                   "rerun_reproduces_export_max_rel": cs.reproduction,
                                   "reproduction_tolerance": cs.reproduction_tolerance,
                                   "reproduction_failures": cs.reproduction_failures},
           "scope": {"experiment": "E0 only (sigma 4 M, r*_s 55, r*_o 95, record 520 M)",
                     "not_covered": entry.not_covered, "coverage": entry.coverage,
                     "independent_method": entry.independent_method.get("state"),
                     "prescription_domain": entry.prescription_domain},
           "windows": {k: v.as_dict() for k, v in wins.items()}}
    sig["amplitudes"] = measures.amplitude_energy(entry)
    sig["amplitudes"]["controls"] = amplitude_controls(sig["amplitudes"])
    sig["onset"] = measures.onset(entry)
    sig["ringing"] = _ringing(entry, a_ref) if entry.model != "QH" else {
        "status": "NOT_APPLIED", "stable_components": [],
        "note": "no mode spectrum is computed for QH: this implementation gives the reflectivity on the real axis "
                "(through |omega|) and has no validated continuation of it to complex frequency; its late signal is "
                "analysed as delayed packets"}
    comps = sig["ringing"].get("stable_components", [])
    sig["spectral"] = _spectral(entry, entry.modes, comps)
    sig["cavity"] = _cavity(entry)
    lines = [p for p in sig["spectral"]["L"]["peaks"] if p.get("line")]
    w_dom = max(lines, key=lambda p: p["rel_power"])["omega"] if lines else rules.PULSE_DEFAULT_CARRIER
    tc8 = measures.causal_onset(entry, rules.ONSET_N_DEFAULT)
    t_from = rules.WINDOWS["P"][0]
    pa = pulses.analyse(entry, 2 * math.pi / w_dom, tc8, t_from=t_from)
    sig["pulses"] = pa.as_dict(a_ref, entry.declared_order["residual"])
    sig["pulses"]["dominant_omega_L"] = w_dom
    sig["pulses"]["dominant_omega_default"] = not lines
    sig["pulses"]["dominant_omega_basis"] = ("strongest spectral line above floor in L" if lines else
                                             f"no line above a quantified floor in L: default carrier "
                                             f"{rules.PULSE_DEFAULT_CARRIER:g}")
    sig["pulses"]["controls"] = _pulse_controls(entry, 2 * math.pi / w_dom, t_from,
                                                [p["t"] for p in sig["pulses"]["pulses"]])
    sig["pulses"]["interpolation"] = _pulse_interp(entry, 2 * math.pi / w_dom, t_from,
                                                   [p["t"] for p in sig["pulses"]["pulses"]])
    sig["delays"] = {"tau_corr": delays.tau_corr(t, entry.res[2], entry.bh[2])}
    sig["warnings"] = {f"BH_DEFICIT_{w}": warn.bh_deficit(entry, w) for w in ("L", "L1", "L2")}
    sig["warnings"]["PRE_ONSET"] = warn.pre_onset(entry)
    if entry.model == "QH":
        lp = qh.loop(np.array(rules.QH_LOOP_OMEGA), entry.params["EplM"])
        sig["qh_loop"] = {"omega": lp["omega"].tolist(), "absL": lp["absL"].tolist(),
                          "abs_R_qh": np.abs(lp["R_qh0"]).tolist(), "abs_R_b": np.abs(lp["Rb0"]).tolist(),
                          "tau_qh": lp["tau_qh"].tolist(), "tau_b": lp["tau_b"].tolist(),
                          "tau_loop": lp["tau_loop"].tolist()}
        idc = _qh_identity(entry, sig["pulses"])
        if idc is not None:
            sig["qh_loop"]["identity_check"] = idc
            sig["qh_loop"]["forward_prediction"] = _qh_forward(entry, sig["pulses"])
    sig["loop_delay_test"] = _loop_delay_test(entry, sig)
    sig["class"] = classify.classify(entry, sig)
    tq = sig["class"].get("trapping")
    if tq and sig.get("cavity"):
        # None when that pole is UNDETERMINED (classify._trapping: an undecided component may be it)
        for key, pole in (("at_dominant_pole", tq["dominant_pole"]), ("at_slowest_pole", tq["slowest_pole"])):
            sig["cavity"][key] = None if pole is None else cavity.loop_at(entry, [pole[0]])[0]
    sig["modes"] = [{"branch_id": m.branch_id, "family": m.family, "omega": [m.omega.real, m.omega.imag],
                     "sigma_num": m.sigma_num, "evidence": m.evidence, "exhaustive": m.exhaustive,
                     "bh_counterpart": m.bh_counterpart} for m in entry.modes]
    sig["modes_status"] = entry.modes_status
    return sig


def _analyse_one(eid):
    from . import adapter
    lib = adapter.load_library(run_library_audit=False, only=[eid])
    return eid, json.loads(json.dumps(analyse_entry(lib.entries[eid]), default=_f))


def analyse_library(lib, write: bool = True, path: Optional[Path] = None, workers: int = 1) -> dict:
    from .paths import code_sha256
    out = {"version": __version__, "rules_version": RULES_VERSION, "code_sha256": code_sha256(),
           "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
           "library": {"catalogue_sha256": lib.catalogue_sha256, "entries_index_sha256": lib.index_sha256,
                       "cross_checks": lib.cross_checks},
           "entries": {}}
    ids = sorted(lib.entries)
    if workers > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(workers) as ex:
            for eid, sig in ex.map(_analyse_one, ids):
                out["entries"][eid] = sig
    else:
        for eid in ids:
            out["entries"][eid] = json.loads(json.dumps(analyse_entry(lib.entries[eid]), default=_f))
    qhs = lib.by_model("QH")
    shifts = []
    for a, b in zip(qhs, qhs[1:]):
        p = out["entries"][b.entry_id]["pulses"]["pulses"]
        if p:
            s = delays.qh_hierarchy_shift(a, b, p[0]["t"])
            s.update(pair=[a.entry_id, b.entry_id], supports_claims=a.usable_for_claims and b.usable_for_claims)
            shifts.append(s)
    out["qh_hierarchy_shifts"] = shifts
    if write:
        target = assert_writable(path or RESULTS / "signatures.json")
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(out, indent=1, default=_f, allow_nan=False) + "\n", encoding="utf8")
    return out
