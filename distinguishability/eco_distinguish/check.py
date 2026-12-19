"""Verify the stored stage-5 results (``python -m eco_distinguish check``).

Fresh clone (no raw runs needed):
  * the protocol constants, production settings and computational code are those that produced the file (the code and
    METHOD.md are compared with either line ending, since git may check them out with CRLF);
  * the inputs are the same: library fingerprints (with the library's own audit), signatures.json, the noise curve;
  * the pair sets are complete and the two INCONCLUSIVE entries appear nowhere but in the exclusion list;
  * every stored nominal value of the 105 production pairs is recomputed from the library's fine records, and a fixed
    sample of the method-variant values as well;
  * the unknown-mass fits of the 26 pairs are recomputed on the fine records (every labelled minimum, nominal value,
    numerical check and numerical term) and on the three comparison-grid levels read from the native records (every
    level's search, tracking and grid term), their stored records obey the rules of METHOD.md sec. 5 (MARK, the
    stored differences, label order and counts, boundary flags, the uncertainty arithmetic u = sigma_ref + u_interp +
    u_controls + u_num + u_grid, every grid term regraded from its stored differences, every decision, the stability
    precedence, identifiability redone from the stored local model, and the location class), and every question
    variant is recomputed for a third of the pairs.  Without --raw the section-7 terms sigma_ref, u_interp and
    u_controls of a fit are taken as stored (their realizations need the raw control runs): the check says so;
  * the derived findings (analysis) are recomputed from the stored records and compared;
  * the figures are those of this results file (manifest) and, with the same matplotlib, redraw identically;
  * the located C* (results/cstar.json) and the other matched points, C*(2.05), C*(2.0005) and C*(2.02)
    (results/cstar-wh<r0>.json), are recomputed from the frozen library's GS pole and compared, and their E0 records
    and pairs are checked (cstar_rows);
  * the parity test at pole level (results/parity.json) is recomputed from the library's WH pole census and its
    GS and WH solvers, and compared; its own checks must all have passed;
  * the dominant WH pole between the sampled throats (results/dominance.json): the validation of the record chain
    passed with this code, the seven records load through the stage-3 adapter (the library's export audit) and match
    their build files and signatures, and the reading is recomputed from them (dominance_rows; --raw recomputes the
    records' stage-3 signatures with their control runs, and the validation's stage-3 comparison).
Recomputed values are compared at 10^-8 relative (tau and phi at 10^-6), and recomputed numerical and grid terms to
10^-6 of themselves or within 16 resolutions of their statistic (_close_term).  The command line runs its workers
with single-threaded BLAS, the setting of the stored results, so on the machine that made them the recomputation
reproduces their stored digits; another thread count or CPU moves the optima of flat objectives within that allowance.
With --raw (needs the stage-3 raw control runs in signatures/runs): the full uncertainty records of a sample of pairs,
of one unknown-mass record with every realization, and the nominal values of the source-control pairs are
recomputed as well.  A check that cannot run says so: it is
never reported as passed.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import pickle
import tempfile
from pathlib import Path
from typing import Optional

from . import analysis
from . import conventions as C
from . import evaluate as ev
from . import inputs as inp_mod
from . import massfit as mf
from . import noise, study

ABS_ANGLE = 1e-6          # tau (M) and phi (rad): optimizer location tolerance
REL = 1e-8                # every other statistic


class Report:
    def __init__(self):
        self.rows = []

    def add(self, name, state, detail=""):
        self.rows.append((name, state, detail))
        print(f"  [{state}] {name}" + (f": {detail}" if detail else ""), flush=True)

    @property
    def ok(self):
        return all(s in ("PASS", "SKIPPED") for _, s, _ in self.rows)


def _close(key: str, stored, new) -> bool:
    if stored is None or new is None or (isinstance(new, float) and not math.isfinite(new)):
        return (stored is None) and (new is None or not math.isfinite(new))
    stat = key.split(":")[-1]
    if stat.startswith("phi"):                                       # an angle: compared modulo 2 pi
        return abs((stored - new + math.pi) % (2 * math.pi) - math.pi) <= ABS_ANGLE
    if stat.startswith(("tau", "dtau")):
        return abs(stored - new) <= ABS_ANGLE + REL * abs(new)
    if stat.startswith(("boundary",)):
        return bool(stored) == bool(new)
    return abs(stored - new) <= REL * abs(new) + 1e-13


def _cmp_stats(stored: dict, new: dict, tag: str, bad: list):
    for k, c in stored.items():
        sv = analysis.val(stored, k)
        nv = new.get(k)
        if nv is not None and not isinstance(nv, (bool,)) and isinstance(nv, float):
            nv = float(f"{nv:.10g}") if math.isfinite(nv) else None
        if not _close(k, sv, nv):
            bad.append(f"{tag} {k}: stored {sv}, recomputed {nv}")


TERM_REL = 1e-6          # a recomputed numerical or grid term, relative to itself
TERM_RESOLUTIONS = 16    # ... or this many resolutions of its statistic (_close_term)


def _finite_number(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def _resolution(st: dict, key: str, value) -> float:
    """The finest change the method resolves in a statistic: the larger of its optimizer floor f (its largest change
    under the optimizer checks, stored with its grid term) and the grading's roundoff scale ROUNDOFF_REL times the
    statistic's scale (massfit.grade_grid grades a change below either as FLOOR or ROUNDOFF).  The scale is max|S| over
    the stored grid levels and value; a delay or a phase, whose zero is a convention, has no relative precision, so
    its scale is at least the extent of its domain (tau_max for a delay, pi for a phase)."""
    g = (((st.get("detail") or {}).get(key) or {}).get("grid")) or {}
    scale = max([abs(x) for x in list(g.get("levels") or []) + [value] if _finite_number(x)] + [0.0])
    stat = key.split(":")[-1]
    if stat.startswith(("tau", "dtau")):
        scale = max(scale, C.MASS_FIT["tau_max"])
    elif stat.startswith("phi"):
        scale = max(scale, math.pi)
    res = C.ROUNDOFF_REL * scale
    f = g.get("floor")
    return max(res, f) if _finite_number(f) else res


def _close_term(stored, new, res: float = 0.0) -> bool:
    """A numerical or comparison-grid term (u_num, u_grid) recomputed: the same to TERM_REL of itself, or within
    TERM_RESOLUTIONS resolutions ``res`` of its statistic (_resolution).  Where the objective is flat, another
    summation order (another BLAS thread count or CPU) moves an optimum within its resolution: OpenBLAS splits the dot
    products of the finest comparison grid (11,936 nodes) between threads, and the minima it locates in the QH-BH
    valleys move with it.  A term adds at most three differences of optima, one of them scaled by the ladder's
    1.25 / (1 - 4^-p) <= 1.43, so 16 resolutions cover every optimum moving by up to two.  Recomputed with 2, 4 and 8
    BLAS threads against the stored single-threaded results (2026-12-18), the nominal fits were bit-identical and the
    finest-grid minima moved by at most 1.2e-12 M in tau; 9, 8 and 7 of the 1,206 terms moved beyond TERM_REL, all
    grid terms of the QH-BH fits, by at most 0.55 of one resolution.  With one thread none moved."""
    if stored is None or new is None:
        return stored is None and new is None
    return abs(stored - new) <= TERM_REL * max(abs(stored), abs(new)) + 1e-15 + TERM_RESOLUTIONS * (res or 0.0)


def _clean(x):
    return json.loads(study.dumps(x))


def _dec_from_stored(c: dict) -> Optional[str]:
    """The decision of a stored record re-derived from its stored v, u, lv, grid levels and basis (massfit._decide):
    with a descriptive grid term the value must also clear 3u on each comparison-grid level."""
    if c.get("u") is None:
        return None
    qs = list(c["lv"]) if c.get("lv") is not None else [c["v"]]
    if c.get("gs") in mf.DESCRIPTIVE_GRID:
        qs += list(c.get("gl") or [None])
    if not all(isinstance(q, (int, float)) and not isinstance(q, bool) for q in qs):
        return None
    hit = [q > C.K_SIG * c["u"] for q in qs]
    st = "RESOLVED" if all(hit) else ("UNRESOLVED" if not any(hit) else "LEVEL_DEPENDENT")
    if st == "RESOLVED" and c.get("b") != "COMPLETE":
        return "NOT_DECISIVE"
    if st == "RESOLVED" and not all(q > C.MASS_FIT["eps_M"] for q in qs):
        return "UNRESOLVED"
    return st


def _v(c):
    return c.get("v") if isinstance(c, dict) else c


STORED_REL = 5e-10        # every stored float is rounded to 10 significant digits (study._clean)


def _sum_close(total, parts) -> bool:
    """total = sum(parts) to the precision of stored values (each rounded to 10 significant digits)."""
    if total is None or any(x is None for x in parts):
        return False
    return abs(total - sum(parts)) <= 4 * STORED_REL * (abs(total) + sum(abs(x) for x in parts)) + 1e-300


def _rel_close(a, b, rel: float = 1e-7) -> bool:
    if a is None or b is None:
        return a is None and b is None
    return abs(a - b) <= rel * max(abs(a), abs(b)) + 1e-300


def _grid_static(tag: str, k: str, c: dict, det: dict, fit: dict, bad: list) -> None:
    """A stored grid term against its stored evidence: the differences against the levels, the state and the ladder
    term regraded by massfit.grade_grid, AT_BOUND against the stored boundary flags, u_grid = ladder term + the
    bridge's excess over the interpolation part (the bridge itself, a difference far below the stored precision of
    the values, is verified by the recomputation only)."""
    g = det.get("grid")
    if not isinstance(g, dict):
        bad.append(f"{tag} {k}: no comparison-grid evidence in the detail")
        return
    if c.get("gs") != g.get("state") or c.get("gl") != g.get("levels") or not _rel_close(c.get("u_grid"), g.get("u"),
                                                                                         4 * STORED_REL):
        bad.append(f"{tag} {k}: the stored grid state, levels or term differ from the detail")
    lv, d = g.get("levels"), g.get("d")
    bk = mf._bound_key(k)
    held = g.get("held") or []
    if bk is not None:
        flag = bk.split(":")[-1]
        nominal_held = bool(_v(fit["stats"].get(bk)))
        rows = fit.get("grid") or {}
        if nominal_held != ("nominal" in held) or any(
                flag in rows.get(lv, {}) and bool(rows[lv][flag]) != (lv in held) for lv in rows):
            bad.append(f"{tag} {k}: the levels held at the bound do not follow from the stored flags")
    if (g.get("state") == "AT_BOUND") != bool(held):
        bad.append(f"{tag} {k}: AT_BOUND is not 'held at its bound somewhere'")
    if g.get("state") == "AT_BOUND":
        if g.get("u") is not None:
            bad.append(f"{tag} {k}: AT_BOUND with a term")
        return
    if d is not None and lv is not None and all(isinstance(x, (int, float)) for x in list(lv) + list(d)):
        wrap = mf._is_angle(k)
        for i in range(2):
            x = lv[i] - lv[i + 1]
            x = (x + math.pi) % (2 * math.pi) - math.pi if wrap else x
            if abs(d[i] - x) > 4 * STORED_REL * (abs(lv[i]) + abs(lv[i + 1]) + abs(d[i])):
                bad.append(f"{tag} {k}: grid difference {i + 1} is not that of the stored levels")
    again = mf.grade_grid(lv, d, g.get("floor"))
    if again["state"] != g.get("state") and not (g.get("state") == "UNQUANTIFIED" and again["state"] != "UNQUANTIFIED"
                                                 and g.get("bridge") is None):
        bad.append(f"{tag} {k}: grid state {g.get('state')} does not follow from its differences ({again['state']})")
        return
    if g.get("state") != "UNQUANTIFIED":
        if not _rel_close(g.get("u_ladder"), again["u"]):
            bad.append(f"{tag} {k}: grid ladder term {g.get('u_ladder')} does not follow from its differences "
                       f"({again['u']})")
        ex = None if g.get("bridge") is None else max(0.0, abs(g["bridge"]) - (g.get("interp_part") or 0.0))
        got = g.get("bridge_excess")
        if ex is None or got is None or (not _rel_close(got, ex, 1e-6) and abs(got - ex) > 1e-15) or \
                not _sum_close(g.get("u"), [g.get("u_ladder"), got]):
            bad.append(f"{tag} {k}: u_grid is not the ladder term plus the bridge's excess")
    elif g.get("u") is not None:
        bad.append(f"{tag} {k}: an UNQUANTIFIED grid term carries a value")


def _u_static(tag: str, k: str, c: dict, det: dict, bad: list) -> None:
    """u = sigma_ref + u_other and u_other = the assessed u_interp, u_controls, u_num and u_grid (stored precision);
    a term that is missing is named in ``missing`` and leaves the record short of COMPLETE."""
    if c.get("u") is None:
        return
    parts, missing = [], set(c.get("missing") or [])
    for name, term, state in (("interp", "u_interp", "interp_state"), ("controls", "u_controls", "controls_state"),
                              ("numerical", "u_num", "numerical_state"), ("grid", "u_grid", "grid_state")):
        if det.get(state) == "ASSESSED":
            if det.get(term) is None:
                bad.append(f"{tag} {k}: {term} assessed without a value")
                return
            parts.append(det[term])
        elif name not in missing:
            bad.append(f"{tag} {k}: {term} not assessed and not named missing")
    if missing and c.get("b") == "COMPLETE":
        bad.append(f"{tag} {k}: COMPLETE with missing terms {sorted(missing)}")
    if not _sum_close(det.get("u_other"), parts) or not _sum_close(c["u"], [det.get("sigma_ref"), det.get("u_other")]):
        bad.append(f"{tag} {k}: u {c['u']} is not sigma_ref + u_interp + u_controls + u_num + u_grid")
    for term in ("u_num", "u_grid"):
        if not _rel_close(c.get(term), det.get(term), 4 * STORED_REL):
            bad.append(f"{tag} {k}: stored {term} differs from its detail")


CHECK_ROW_KEYS = ("M_fit", "mu", "tau", "phi", "M_1", "margin")       # the statistics a stored check row holds


def _checks_static(tag: str, s: dict, det_all: dict, chk: dict, bad: list) -> None:
    """Every numerical check is stored, and for each statistic a check row holds, u_num and the optimizer's floor (the
    grid detail's 'floor') are those of the stored check values: massfit.numerical_term and massfit.optimizer_floor
    redone from the stored values, to the rounding of the values they difference."""
    if sorted(chk) != sorted(mf.CHECKS):
        bad.append(f"{tag}: numerical checks {sorted(chk)} stored, {sorted(mf.CHECKS)} required")
        return
    for q in CHECK_ROW_KEYS:
        key = f"w:Lu:{q}"
        c, S = s.get(key), _v(s.get(key))
        vals = {n: chk[n].get(q) for n in mf.CHECKS}
        if not isinstance(c, dict) or S is None or not all(mf._finite(x) for x in vals.values()):
            continue
        tol = 8 * STORED_REL * (abs(S) + max(abs(x) for x in vals.values())) + 1e-300
        if c.get("u_num") is not None:
            again = mf.numerical_term(key, {key: S}, {n: {key: x} for n, x in vals.items()})
            if again is None or abs(again - c["u_num"]) > tol:
                bad.append(f"{tag} {key}: stored u_num {c['u_num']} is not that of the stored checks ({again})")
        floor = (((det_all.get(key) or {}).get("grid") or {}).get("floor"))
        if floor is not None:
            d = {n: abs(mf._wrap(vals[n] - S) if mf._is_angle(key) else vals[n] - S) for n in mf.OPTIMIZER_CHECKS}
            if abs(mf.optimizer_floor(d) - floor) > tol:
                bad.append(f"{tag} {key}: stored optimizer floor {floor} is not that of the stored checks "
                           f"({mf.optimizer_floor(d)})")


def mass_static(doc: dict) -> list:
    """Rules every stored unknown-mass record must satisfy, checked without recomputation (METHOD.md sec. 5): the fit
    lies below mu = 1 and every mark (MARK, its state redone from its rows); the stored differences are the differences
    of the stored values; label 0 is the stored minimum, the labels are in order and their counts agree; the boundary
    flags follow from the location; the uncertainty arithmetic and every grid term follow from the stored evidence;
    every decided statistic carries its decision and the decision follows from the record; the stability state follows
    from the tracking (with the deeper minima of the stored rows counted); identifiability redone from the stored local
    model; the location class follows; the support table admits the production window; every variant's mapped location
    and its one-step displacement flag follow from its own values."""
    eps = C.MASS_FIT["eps_M"]
    bad = []
    fits = doc.get("mass_fit") or {}
    if not fits:
        return ["no unknown-mass records"]
    for pid, r in fits.items():
        s = r["stats"]
        g = lambda k: _v(s.get(f"w:Lu:{k}"))
        tag = pid.split("|", 1)[1]
        m_fit, m1 = g("M_fit"), g("M_1")
        if m_fit is None or m1 is None:
            bad.append(f"{tag}: M_fit or M_1 missing")
            continue
        if m_fit > m1 + eps:
            bad.append(f"{tag}: M_fit {m_fit} above M_1 {m1} (MARK)")
        if g("dM_1") is None or abs(g("dM_1") - (m1 - m_fit)) > 1e-12 + 1e-9 * m1:
            bad.append(f"{tag}: dM_1 is not M_1 - M_fit")
        marks = list(r.get("marks") or {})
        for name in marks:
            mfv = g(f"M_{name}")
            if mfv is None or g(f"dM_{name}") is None or g(f"d1M_{name}") is None:
                bad.append(f"{tag}: the records at mark {name} are missing")
            elif m_fit > mfv + eps:
                bad.append(f"{tag}: M_fit above M_{name} (MARK)")
            elif abs(g(f"dM_{name}") - (mfv - m_fit)) > 1e-12 + 1e-9 * mfv or \
                    abs(g(f"d1M_{name}") - (m1 - mfv)) > 1e-12 + 1e-9 * m1:
                bad.append(f"{tag}: the differences at mark {name} are not those of the stored values")
        lab = r["labels"]
        if not lab or any(lab[i]["M"] > lab[i + 1]["M"] for i in range(len(lab) - 1)):
            bad.append(f"{tag}: labels missing or not in order of M")
            continue
        if abs(lab[0]["M"] - m_fit) > eps + 1e-9 * m_fit:
            bad.append(f"{tag}: label 0 ({lab[0]['M']}) is not M_fit ({m_fit})")
        if g("n_minima") != len(lab):
            bad.append(f"{tag}: {g('n_minima')} nominal minima stored, {len(lab)} labels")
        mu, tau = g("mu"), g("tau")
        if mu is None or tau is None:
            bad.append(f"{tag}: the location is missing")
        else:
            bt = C.MASS_FIT["tau_max"] - abs(tau) <= 1e-6 * C.DT
            bm = min(abs(math.log(mu / C.MASS_FIT["mu_lo"])), abs(math.log(mu / C.MASS_FIT["mu_hi"]))) <= 1e-6 * mf.HX
            if bool(g("boundary_tau")) != bt or bool(g("boundary_mu")) != bm:
                bad.append(f"{tag}: boundary flags do not follow from (mu, tau) = ({mu}, {tau})")
        # every record: decisions present and following, the uncertainty arithmetic, the grid term
        det_all = r.get("detail") or {}
        decided = {f"w:Lu:{k}" for k, dd in mf.stat_keys(r.get("marks")) if dd}
        for k, c in list(s.items()) + [(f"w:Lu:gap_{l['label']}", l.get("gap")) for l in lab[1:]]:
            if not isinstance(c, dict):
                continue
            if (k in decided or k.startswith("w:Lu:gap_")) and c.get("u") is not None and "dec" not in c:
                bad.append(f"{tag} {k}: decided statistic without a decision")
            if "dec" in c and c["dec"] != _dec_from_stored(c):
                bad.append(f"{tag} {k}: decision {c['dec']} does not follow from its record "
                           f"({_dec_from_stored(c)})")
            if c.get("u") is not None and c.get("u_num") is None and "numerical" not in (c.get("missing") or []):
                bad.append(f"{tag} {k}: no numerical term and not marked missing")
            if c.get("u") is not None and c.get("u_grid") is None and "grid" not in (c.get("missing") or []):
                bad.append(f"{tag} {k}: no comparison-grid term and not marked missing")
            if c.get("u") is not None and "gs" not in c:
                bad.append(f"{tag} {k}: no comparison-grid state")
            if c.get("gs") == "AT_BOUND" and (c.get("u") is not None or c.get("b") != "UNQUANTIFIED"):
                bad.append(f"{tag} {k}: a coordinate held at its bound carries an uncertainty")
            if k in det_all:
                _u_static(tag, k, c, det_all[k], bad)
                if c.get("u") is not None or c.get("gs") == "AT_BOUND":
                    _grid_static(tag, k, c, det_all[k], r, bad)
            elif c.get("u") is not None or c.get("gs") is not None:
                bad.append(f"{tag} {k}: no stored detail for the record")
        # the numerical checks: all stored, and u_num and the optimizer floor follow from their stored values
        _checks_static(tag, s, det_all, r.get("checks") or {}, bad)
        # comparison-grid levels and label counts
        grid = r.get("grid") or {}
        if sorted(grid, key=int) != [str(x) for x in mf.GRID_LEVELS]:
            bad.append(f"{tag}: comparison-grid levels {sorted(grid)} stored, {list(mf.GRID_LEVELS)} required")
        for lv, row in grid.items():
            if len(row.get("states") or []) != len(lab):
                bad.append(f"{tag} grid {lv}: {len(row.get('states') or [])} label states for {len(lab)} labels")
        st = r["stability"]
        s0 = st.get("label0_states") or {}
        if sum(s0.values()) != r.get("n_fits"):
            bad.append(f"{tag}: label-0 states count {sum(s0.values())} fits, n_fits {r.get('n_fits')}")
        for lv, row in grid.items():
            x = (row.get("states") or [None])[0]
            if x is not None and s0.get(x, 0) < 1:
                bad.append(f"{tag} grid {lv}: label 0 {x} not counted in the stability record")
        if any((l.get("not_matched") or 0) > (r.get("n_fits") or 0) for l in lab[1:]):
            bad.append(f"{tag}: a label is unmatched in more fits than were made")
        rows_deeper = sum(x.get("n_deeper") or 0 for x in list((r.get("checks") or {}).values()) + list(grid.values()))
        if rows_deeper > (st.get("n_deeper") or 0):
            bad.append(f"{tag}: {rows_deeper} deeper minima in the stored rows, {st.get('n_deeper')} counted")
        row_margins = [x.get("margin") for x in list((r.get("checks") or {}).values()) + list(grid.values())
                       if isinstance(x.get("margin"), (int, float))]
        if row_margins and (st.get("lowest_margin") is None or
                            min(row_margins) < st["lowest_margin"] - 4 * STORED_REL * abs(min(row_margins))):
            bad.append(f"{tag}: a stored row's margin lies below the stored lowest margin")
        again = mf.stability_state(len(lab), s0, st["lowest_margin"], st["lowest_margin_where"],
                                   s.get("w:Lu:margin"), max(st.get("n_deeper") or 0, rows_deeper))
        if again[0] != st["state"]:
            bad.append(f"{tag}: stability {st['state']} does not follow from its record ({again[0]})")
        flat = st.get("barrier_to_nearest") is not None and st["barrier_to_nearest"] <= eps
        if bool(st.get("flat")) != flat:
            bad.append(f"{tag}: FLAT flag does not follow from the stored barrier")
        # MARK
        mc = r["mark_check"]
        bym = mc.get("by_mark") or {}
        if sorted(bym) != sorted(["1"] + marks):
            bad.append(f"{tag}: MARK rows {sorted(bym)} for the marks {sorted(['1'] + marks)}")
        if mf.mark_state(bym) != mc["state"]:
            bad.append(f"{tag}: MARK state {mc['state']} does not follow from its rows ({mf.mark_state(bym)})")
        if mc["state"] == "FAIL":
            bad.append(f"{tag}: MARK check FAIL (the free fit lies above a comparison it contains)")
        for name in ["1"] + marks:
            row, dv = bym.get(name) or {}, g(f"dM_{name}")
            if dv is not None and row.get("min_dM") is not None and row["min_dM"] > dv + 4 * STORED_REL * abs(dv):
                bad.append(f"{tag}: MARK row {name} lies above the nominal difference")
        # identifiability and the location class
        idn = r.get("identifiability") or {}
        u_fit = (s.get("w:Lu:M_fit") or {}).get("u")
        delta = None if u_fit is None else C.K_SIG * u_fit
        if not _rel_close(idn.get("delta"), delta, 4 * STORED_REL):
            bad.append(f"{tag}: identifiability allowance {idn.get('delta')} is not 3 u(M_fit) ({delta})")
        if idn.get("hessian_scaled") is not None and idn.get("mu") is not None:
            at = (bool(idn["at_bound"]["mu"]), bool(idn["at_bound"]["tau"]))
            if at != (bool(g("boundary_mu")), bool(g("boundary_tau"))) or not _close("w:Lu:mu", mu, idn["mu"]) or \
                    not _close("w:Lu:tau", tau, idn["tau"]):
                bad.append(f"{tag}: the identifiability model is not at the stored location")
            redo = mf.identify(idn["hessian_scaled"], idn["gradient_scaled"], idn["mu"], idn["tau"], at,
                               idn.get("delta"))
            if redo["identified"] != idn.get("identified") or any(
                    not _rel_close(redo[q], idn.get(q), 1e-6) for q in ("half_width_mu_rel", "half_width_tau")
                    if redo[q] is None or math.isfinite(redo[q])):
                bad.append(f"{tag}: identifiability does not follow from its stored local model")
            ident = redo["identified"]
        else:
            ident = None
        bnd = {q: bool(g(f"boundary_{q}")) for q in ("mu", "tau")}
        ba = r.get("boundary_any") or {}
        for q in ("mu", "tau"):
            if (bnd[q] or any(row.get(f"boundary_{q}") for row in grid.values())) and not ba.get(q):
                bad.append(f"{tag}: boundary_any {q} does not include a stored bound")
        loc = r.get("location") or {}
        want = mf.location_state(bnd, ba, st["state"], flat, ident, mf.location_missing(s))
        if loc.get("state") != want[0]:
            bad.append(f"{tag}: location {loc.get('state')} does not follow from its record ({want[0]})")
    sup = (doc.get("mass_support") or {}).get("settings", {})
    prod = sup.get("production")
    if not prod or not prod["supported"] or prod["window"] != list(C.MASS_FIT["window"]) or \
            prod["window_end_cap"] < C.MASS_FIT["window"][1]:
        bad.append("the support table does not admit the production window")
    for pid, rows in ((doc.get("mass_variants") or {}).get("pairs") or {}).items():
        lab0 = fits.get(pid, {}).get("labels", [None])[0]
        for name, v in rows.items():
            if v.get("state") == "UNSUPPORTED":
                if (sup.get(name) or {}).get("supported", False):
                    bad.append(f"{name} {pid}: unsupported here, supported in the support table")
                continue
            ms = mf.mass_variants()[name]
            mu, tau = v["mu"], v["tau"]
            # every stored value is rounded to 10 significant digits (study._clean), a relative error of at most r;
            # the tolerance is twice that error propagated through the mapping, stored mapped value included
            r = 5e-10
            mu_err = abs(mu)
            tau_err = abs(tau)
            if ms.swap:
                mu, tau = 1.0 / v["mu"], -v["tau"] / v["mu"]
                mu_err, tau_err = abs(mu), 2.0 * abs(tau)
            if ms.pivot != 0.0:
                tau = v["tau"] + ms.pivot * (1.0 - v["mu"])
                tau_err = abs(v["tau"]) + abs(ms.pivot) * abs(v["mu"])
            if abs(mu - v["mu_production_coordinates"]) > 2 * r * (mu_err + abs(v["mu_production_coordinates"])) or \
                    abs(tau - v["tau_production_coordinates"]) > 2 * r * (tau_err + abs(v["tau_production_coordinates"])):
                bad.append(f"{name} {pid}: mapped location does not follow from the variant's own")
            elif lab0 is not None and v.get("within_one_step") != (
                    mf.scaled_distance({"mu": mu, "tau": tau}, lab0) <= C.MASS_FIT["match"]):
                bad.append(f"{name} {pid}: one-step displacement flag does not follow from the locations")
    return bad


def _cmp_mass(st: dict, r: dict, pid: str, bad: list) -> None:
    """A stored unknown-mass entry against the fine-record recomputation (massfit.nominal_part)."""
    r = _clean(r)
    tag = pid.split("|", 1)[1]
    if len(st["labels"]) != len(r["labels"]):
        bad.append(f"{tag}: {len(st['labels'])} stored minima, {len(r['labels'])} recomputed")
        return
    for x, y in zip(st["labels"], r["labels"]):
        for q in ("mu", "tau", "phi", "M", "boundary_mu", "boundary_tau"):
            if not _close(f"w:Lu:{q}", x[q], y[q]):
                bad.append(f"{tag} label {x['label']} {q}: stored {x[q]}, recomputed {y[q]}")
    for k, v in list(r["values"].items()) + list(r["nominal_keys"].items()):
        if k.startswith("w:Lu:gap_"):
            c = st["labels"][int(k.rsplit("_", 1)[1])].get("gap")
        else:
            c = st["stats"].get(k)
        if not _close(k, _v(c), v):
            bad.append(f"{tag} {k}: stored {_v(c)}, recomputed {v}")
        res = _resolution(st, k, _v(c))
        if k in r["u_num"] and isinstance(c, dict) and "u" in c and \
                not _close_term(c.get("u_num"), r["u_num"][k], res):
            bad.append(f"{tag} {k} u_num: stored {c.get('u_num')}, recomputed {r['u_num'][k]} (resolution {res:.3g})")
        if k in r.get("u_grid", {}) and isinstance(c, dict) and "u" in c and \
                not _close_term(c.get("u_grid"), r["u_grid"][k], res):
            bad.append(f"{tag} {k} u_grid: stored {c.get('u_grid')}, recomputed {r['u_grid'][k]} "
                       f"(resolution {res:.3g})")
    if "grid" not in r:
        bad.append(f"{tag}: the comparison-grid levels were not recomputed")
    for lv, row in r.get("grid", {}).items():
        srow = (st.get("grid") or {}).get(lv)
        if srow is None:
            bad.append(f"{tag} grid {lv}: not stored")
            continue
        for q, v in row.items():
            if q in ("states", "n_appearing", "n_deeper", "n_unconverged", "search_failed"):
                if srow.get(q) != v:
                    bad.append(f"{tag} grid {lv} {q}: stored {srow.get(q)}, recomputed {v}")
            elif not _close(f"w:Lu:{q}", srow.get(q), v):
                bad.append(f"{tag} grid {lv} {q}: stored {srow.get(q)}, recomputed {v}")
    for n, row in r["checks"].items():
        for q, v in row.items():
            sv = st["checks"][n][q]
            if q in ("label0", "n_deeper", "not_matched"):
                if sv != v:
                    bad.append(f"{tag} check {n} {q}: stored {sv}, recomputed {v}")
            elif not _close(f"w:Lu:{q}", sv, v):
                bad.append(f"{tag} check {n} {q}: stored {sv}, recomputed {v}")
    for key in [k for k in r if k.startswith("branches_")]:
        a_, b_ = st.get(key) or [], r[key]
        if len(a_) != len(b_) or any(not _close(f"w:Lu:{q}", x[q], y[q]) for x, y in zip(a_, b_) for q in x):
            bad.append(f"{tag} {key}: stored {len(a_)} branches, recomputed {len(b_)}, or values differ")


def _cmp_variants(stored: dict, new: dict, bad: list) -> None:
    for pid, rows in _clean(new).items():
        for name, row in rows.items():
            sr = stored[pid][name]
            for k, x in row.items():
                if k == "second":
                    same = (x is None) == (sr[k] is None) and (x is None or all(
                        _close(f"w:Lu:{q}", sr[k][q], x[q]) for q in x))
                elif isinstance(x, (str, bool)) or x is None or isinstance(sr.get(k), (str, bool)):
                    same = sr.get(k) == x
                else:
                    same = _close(f"w:Lu:{k}", sr.get(k), x)
                if not same:
                    bad.append(f"{name} {pid} {k}: stored {sr.get(k)}, recomputed {x}")


def _sha256_variants(path) -> set:
    """SHA-256 of a source file as it is, with LF and with CRLF line endings. Git (core.autocrlf) may check the same
    committed file out with either, so a recorded hash names the same source when it is any of these; an edited file
    matches none. This follows eco_signatures.paths.source_sha256_variants."""
    raw = Path(path).read_bytes()
    lf = raw.replace(b"\r\n", b"\n")
    return {study.sha256_bytes(x) for x in (raw, lf, lf.replace(b"\n", b"\r\n"))}


def changed_sources(recorded: dict) -> list:
    """The computing modules and METHOD.md whose recorded SHA-256 matches no line-ending variant of the file now, and
    any name that is recorded but no longer hashed, or hashed but not recorded."""
    files = {n: study.PKG_DIR / n for n in study.COMPUTE_MODULES}
    files["METHOD.md"] = study.METHOD_FILE
    return sorted(n for n in set(files) | set(recorded)
                  if n not in files or recorded.get(n) not in _sha256_variants(files[n]))


def cstar_rows(rep: Report, raw: bool, workers: int, curve, t=None) -> None:
    """The E0 record at a target's matched point and its pair: for C*, results/cstar-record and the pair (GS C*,
    WH 2.005) in results/cstar_pair.json; for the other targets, results/cstar-record-wh<r0> and
    results/cstar_pair-wh<r0>.json.  The driver's validation on GS 0.47 (rebuild-gs-0.47.json) serves every target
    and is checked with C*."""
    from . import cstar as cs, cstar_pair as cp, cstar_record as cr
    t = t or cs.DEFAULT
    n, w = t.name, t.short
    clean = lambda x: json.loads(study.dumps(x))
    bfile, cfile, pfile, sfile = cr.build_file(t), cs.out_file(t), cp.pair_file(t), cp.signature_file(t)
    if not bfile.exists():
        rep.add(f"{n} record (results/{cr.record_dir(t).name})", "FAIL", "build.json missing")
        return
    build = json.loads(bfile.read_text(encoding="utf8"))
    try:
        lib = cr.load_record(run_library_audit=True, controls=False, t=t)
        (eid, rec), = lib.entries.items()
        target = json.loads(cfile.read_text(encoding="utf8"))["for_the_e0_record"]["compactness"]
        bad = [m for m, ok in (
            ("entry id", eid == build["entry_id"]), ("state", rec.state == build["state"] == "ACCEPTED_V1"),
            (f"compactness is {cfile.name}'s", float(rec.value) == build["compactness"] == target),
            (f"{cfile.name} is the one used", build["inputs"]["cstar_json_sha256"] == cr._sha256(cfile)),
            ("block", build["block"] == t.block),
            ("usable for claims", bool(rec.usable_for_claims))) if not ok]
        rep.add(f"{n} record loads through the stage-3 adapter (library export audit) and matches its build file",
                "FAIL" if bad else "PASS", ", ".join(bad))
    except Exception as exc:
        rep.add(f"{n} record loads through the stage-3 adapter", "FAIL", f"{type(exc).__name__}: {exc}")
        return
    here = cr._source_sha256(Path(cr.__file__))
    rep.add(f"{n} record made by this driver (build.json)",
            "PASS" if build["inputs"]["cstar_record_py_sha256_lf"] == here else "FAIL")
    if t == cs.DEFAULT and cr.REBUILD_FILE.exists():
        rb = json.loads(cr.REBUILD_FILE.read_text(encoding="utf8"))
        same = rb["inputs"]["cstar_record_py_sha256_lf"] == here
        rep.add("driver validated on GS 0.47 by this driver: the library's own assembly reproduced bit for bit, the "
                "published entry's states reproduced (rebuild-gs-0.47.json; cstar-record --rebuild re-runs it)",
                "PASS" if same and rb["state"] == "PASS" else "FAIL",
                "" if same else "made by another version of cstar_record.py")
    elif t == cs.DEFAULT:
        rep.add("driver validated on GS 0.47", "FAIL", "rebuild-gs-0.47.json missing")
    if not pfile.exists():
        rep.add(f"{n} pair (results/{pfile.name})", "FAIL", "file missing")
        return
    doc = json.loads(pfile.read_text(encoding="utf8"))
    if cs.target_of(doc) != t:
        rep.add(f"{n} pair (results/{pfile.name})", "FAIL", f"the file is the pair of {cs.target_of(doc).short}")
        return
    diff = sorted(k for k, v in cp.code_hashes().items() if doc["code_sha256"].get(k) != v)
    rep.add(f"{n} pair: computational code unchanged since the run (either line ending)", "FAIL" if diff else "PASS",
            ", ".join(diff))
    sig_ok = doc["inputs"]["record_signature_sha256"] == cr._sha256(sfile) and \
        doc["inputs"]["signatures_json_sha256"] == study.sha256_bytes(study.SIGNATURES_JSON.read_bytes()) and \
        doc["inputs"]["results_sha256"] == study.sha256_bytes(study.RESULTS_FILE.read_bytes()) and \
        doc["inputs"]["record_catalogue_sha256"] == lib.catalogue_sha256
    rep.add(f"{n} pair: inputs are the stored record, its signature, signatures.json and the main results",
            "PASS" if sig_ok else "FAIL")
    print(f"  recomputing the {n} pairs on the fine records ...", flush=True)
    inp, _, _ = cp.load(run_library_audit=False, controls=False, t=t)
    payload = pickle.dumps({"inputs": inp, "curve": curve})
    jobs = study.pair_jobs(inp, ev.PRODUCTION)
    res = study._run_jobs(study._job_nominal, jobs, payload, workers, f"{n} nominal")
    bad = []
    for j, r in zip(jobs, res):
        _cmp_stats(doc["pairs"][j["id"]]["stats"], r["values"], j["id"], bad)
    rep.add(f"{n} pair: stored nominal values of the {len(jobs)} pairs recomputed", "FAIL" if bad else "PASS",
            f"{len(bad)} differ; first: {bad[:3]}" if bad else "")
    cons = clean(cp.consistency(doc))
    rep.add(f"{n} pair: the pairs the main results also hold are equal to them (recomputed from both files)",
            "PASS" if cons == doc["consistency"] and cons["state"] == "PASS" else "FAIL",
            f"{len(cons['compared'])} records compared")
    sigs = cp.signatures(json.loads(sfile.read_text(encoding="utf8")), doc["entries"]["cstar"], t)
    again = clean(cp.findings(doc, sigs))
    rep.add(f"{n} pair: findings recomputed from the stored records", "PASS" if again == doc["findings"] else "FAIL")
    marks = cp.mass_marks(jobs, sigs)
    rep.add(f"{n} pair: the frequency-aligning marks recomputed from the stage-3 signatures (orientation "
            "M_b / M_a = Re w_b / Re w_a)", "PASS" if clean(marks) == doc.get("mass_marks") else "FAIL")
    prof = (doc.get("mass_profile") or {}).get("pairs") or {}
    pj = [{"id": j["id"], "a": j["a"], "b": j["b"], "marks": marks[j["id"]]["marks"],
           "map": j["id"] == f"ECO_ECO|{doc['entries']['cstar']}|{t.entry}"} for j in jobs if j["id"] in marks]
    pres = study._run_jobs(cp._job_profile, pj, payload, workers, f"{n} mass profile") if pj else []
    bad = []
    for r in pres:
        st = prof.get(r["id"])
        if st is None:
            bad.append(f"{r['id']}: no stored profile")
            continue
        cp._diff(clean({k: v for k, v in r.items() if k != "id"}),
                 {k: v for k, v in st.items() if k != "fit_reproduced"}, r["id"], bad)
    ok = len(pres) == len(marks) == len(prof) and not bad and \
        all(p["fit_reproduced"]["state"] == "PASS" for p in prof.values())
    rep.add(f"{n} pair: mass profiles recomputed on the fine level (the grid's profile, its minima, the tau branches "
            "at mu = 1 and the marks, the (mu, tau) map); each reproduces its stored fit", "PASS" if ok else "FAIL",
            f"{len(bad)} differ; first: {bad[:3]}" if bad else "")
    mj = [{"id": j["id"], "a": j["a"], "b": j["b"], "marks": marks.get(j["id"], {}).get("marks")} for j in jobs]
    mres = study._run_jobs(study._job_mass_nominal, mj, payload, workers, f"{n} mass fit")
    bad = []
    for j, r in zip(mj, mres):
        _cmp_mass(doc["mass_fit"][j["id"]], r, j["id"], bad)
    bad += mass_static(doc)
    rep.add(f"{n} pair: unknown-mass fits recomputed on the fine records and the three comparison-grid levels "
            f"({len(mj)} pairs, with the marks), and their rules", "FAIL" if bad else "PASS",
            f"{len(bad)} differ; first: {bad[:3]}" if bad else "")
    rep.add(f"{n} pair: unknown-mass support table recomputed (every array's finite support, the window caps, late "
            "content)", "PASS" if clean(study.mass_support(inp)) == doc.get("mass_support") else "FAIL")
    mvar = study.mass_question_variants()
    vj = study.mass_variant_jobs(mj, mvar, doc["mass_fit"])
    vr = study._run_jobs(study._job_mass_variant, vj, payload, workers, f"{n} mass variants")
    bad = []
    _cmp_variants(doc["mass_variants"]["pairs"], study.mass_variant_table(vj, vr)["pairs"], bad)
    rep.add(f"{n} pair: unknown-mass variants recomputed ({len(vj)} pair-variants)", "FAIL" if bad else "PASS",
            f"{bad[:3]}" if bad else "")
    bad = []
    for pid, am in (doc.get("rescaled_amplitudes") or {}).items():
        _, ea, eb = pid.split("|")
        al = {n: (x["mu"], x["tau"], x["kind"]) for n, x in am["alignments"].items()}
        cp._diff(clean(cp.rescaled_amplitudes(inp, ea, eb, al)), am, pid, bad)
    rep.add(f"{n} pair: residual amplitude ratios recomputed under each labelled alignment "
            f"({len(doc.get('rescaled_amplitudes') or {})} pairs, three levels)", "FAIL" if bad or not
            doc.get("rescaled_amplitudes") else "PASS", f"{bad[:3]}" if bad else "")
    if not raw:
        rep.add(f"{n} pair: uncertainty records and the record's stage-3 signature (--raw)", "SKIPPED",
                "pass --raw (needs the record's raw block root and signatures/runs)")
        return
    try:
        # the same call as cstar_pair.compute: the record's adapter checks include the library's export audit
        inp, rec_lib, _ = cp.load(run_library_audit=True, controls=True, t=t)
        (cid, rec), = rec_lib.entries.items()
        missing = sorted(r.rid for r in inp.runs.values() if r.controls_state != "ASSESSED")
        if missing:
            raise RuntimeError("control runs missing for " + ", ".join(missing))
        sig = cp.record_signature(rec)
        stored_sig = json.loads(sfile.read_text(encoding="utf8"))
        rep.add(f"{n} record's stage-3 signature recomputed (analyse_entry with its control runs)",
                "PASS" if sig == stored_sig else "FAIL",
                "" if sig == stored_sig else "differs in " + ", ".join(
                    sorted(k for k in set(sig) | set(stored_sig) if sig.get(k) != stored_sig.get(k))))
        sample = [j for j in study.pair_jobs(inp, ev.PRODUCTION)
                  if j["id"] in (f"ECO_ECO|{cid}|{t.entry}", f"ECO_BH|{cid}|BH")]
        ures = study._run_jobs(study._job_uncertainty, sample, pickle.dumps({"inputs": inp, "curve": curve}), workers,
                               f"{n} uncertainty")
        bad = []
        for j, r in zip(sample, ures):
            new = clean({k: study._compact(v, k) for k, v in r["records"].items() if study._stored(k)})
            if new != doc["pairs"][j["id"]]["stats"]:
                bad.append(j["id"])
        rep.add(f"{n} pair: uncertainty records recomputed ({n} vs {w}, {n} vs BH)", "FAIL" if bad else "PASS",
                ", ".join(bad))
        payload_c = pickle.dumps({"inputs": inp, "curve": curve})
        pid = f"ECO_ECO|{cid}|{t.entry}"
        mj = [{"id": j["id"], "a": j["a"], "b": j["b"], "marks": marks[pid]["marks"]} for j in sample if j["id"] == pid]
        mres = study._run_jobs(study._job_massfit, mj, payload_c, workers, f"{n} mass-fit uncertainty")
        same = bool(mres) and clean(study.mass_entry(mj[0], mres[0])) == doc["mass_fit"][pid]
        rep.add(f"{n} pair: unknown-mass record recomputed with every realization ({n} vs {w}: the fit, mu = 1 and "
                "the frequency-aligning marks, with their comparison-grid levels and terms)", "PASS" if same else "FAIL")
    except Exception as exc:
        rep.add(f"{n} pair: uncertainty records and the record's stage-3 signature (--raw)", "FAIL",
                f"{type(exc).__name__}: {exc}")


def _dominance_signature(job: tuple) -> dict:
    """One dominance record's stage-3 signature recomputed with its control runs, in a worker process."""
    import warnings
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    from . import whrecord as wr
    rec_dir, root = job
    (_, rec), = wr.load_record(Path(rec_dir), Path(root), run_library_audit=True, controls=True).entries.items()
    return wr.signature(rec)


def dominance_rows(rep: Report, raw: bool, workers: int = 1) -> None:
    """The dominant WH pole between the sampled throats (results/dominance.json): the validation of the record chain
    (results/dominance/validation-wh2.0005.json), the seven records with their build files and stage-3 signatures,
    and the reading recomputed from them.  With --raw, every record's signature and the validation's stage-3
    comparison are recomputed from the raw block roots (distinguishability/runs/dominance).

    Each record's signature is recomputed where `dominance` made it: in a process of its own, which starts with the
    BLAS threads that pin_worker_threads gives worker processes (one, unless set).  The stored digits depend on that
    setting: recomputed with eight threads, a signature differs in the rounding of 973 of its numbers (largest
    relative difference 0.99, in quantities at the noise floor such as an interpolation uncertainty of 3e-16) and in
    two texts (which control gives one maximum; a printed order of 0.39 for 0.38), with every state the same; with
    one thread it is identical (measured on 2026-12-19 on wh2.001).  The validation's comparison is recomputed in
    this process, as `dominance` made it in its own."""
    from . import cstar_record as cr, dominance as dm, parity, whrecord as wr
    as_written = lambda x: json.loads(cr._dumps(x))   # these files keep every digit (cstar_record._write_json)
    code = {"whrecord_py_sha256_lf": cr._source_sha256(Path(wr.__file__)),
            "cstar_record_py_sha256_lf": cr._source_sha256(Path(cr.__file__)),
            "library_catalogue_sha256": cr._sha256(cr.LIBRARY_RESULTS / "catalogue.json")}
    if (cr.B1_RERUN / "plan.json").exists():         # stage 3's B1 run, the validation's source (not tracked)
        code["b1_rerun_plan_sha256"] = cr._sha256(cr.B1_RERUN / "plan.json")
    what = "dominance: the record chain validated on block B1's own WH 2.0005 archives by this code (the archives, " \
           "the library's own assembly, the published entry and the stored stage-3 record; dominance --validate)"
    if not wr.VALIDATION_FILE.exists():
        rep.add(what, "FAIL", "validation file missing")
    else:
        val = json.loads(wr.VALIDATION_FILE.read_text(encoding="utf8"))
        bad = [k for k, v in {**code, "signatures_json_sha256": cr._sha256(wr.SIGNATURES_JSON)}.items()
               if val["inputs"].get(k) != v]
        bad += [f"{k} {val[k]['state']}" for k in ("archives", "mirror", "reproduction", "stage3")
                if val[k]["state"] != "PASS"]
        rep.add(what, "FAIL" if bad or val["state"] != "PASS" else "PASS", ", ".join(bad))
    bad = []
    for k, r0 in wr.throats():
        rd = wr.record_dir(r0)
        try:
            b = json.loads((rd / "build.json").read_text(encoding="utf8"))
            sig = json.loads((rd / "signature.json").read_text(encoding="utf8"))
            lib = wr.load_record(rd, wr.layout(k).root, run_library_audit=True, controls=False)
            (eid, rec), = lib.entries.items()
            bad += [f"{rd.name}: {m}" for m, ok in (
                ("entry id", eid == b["entry_id"] == sig["entry_id"]),
                ("state", rec.state == b["state"] == sig["state"]),
                ("throat", float(rec.value) == b["r0_over_M"] == r0 and b["k"] == k),
                ("block", b["block"] == wr.block(k)),
                ("usable for claims", bool(rec.usable_for_claims) is sig["usable_for_claims"] is
                 b["stage3_adapter"]["usable_for_claims"]),
                ("signature is the stored one", b["signature_sha256"] == cr._sha256(rd / "signature.json")),
                ("stopped root-check searches as built", wr.stopped_searches(sig) ==
                 b["stage3_analysis"]["searches_stopped"]),
                ("made by this code", all(b["inputs"].get(x) == v for x, v in code.items()))) if not ok]
        except Exception as exc:
            bad.append(f"{rd.name}: {type(exc).__name__}: {exc}")
    rep.add(f"dominance: the {len(wr.GRID_K)} records load through the stage-3 adapter (library export audit) and "
            "match their build files and signatures", "FAIL" if bad else "PASS", "; ".join(bad[:4]))
    if not dm.OUT_FILE.exists():
        rep.add("dominance: the reading (results/dominance.json)", "FAIL", "file missing")
        return
    doc = json.loads(dm.OUT_FILE.read_text(encoding="utf8"))
    cur = {"dominance_py_sha256_lf": cr._source_sha256(Path(dm.__file__)), **code,
           "signatures_json_sha256": cr._sha256(wr.SIGNATURES_JSON), "parity_json_sha256": cr._sha256(parity.OUT_FILE),
           "validation_sha256": cr._sha256(wr.VALIDATION_FILE) if wr.VALIDATION_FILE.exists() else None}
    for _, r0 in wr.throats():
        rd = wr.record_dir(r0)
        for f in ("build.json", "signature.json"):
            cur[f"{rd.name}/{f}_sha256"] = cr._sha256(rd / f) if (rd / f).exists() else None
    bad = [k for k, v in cur.items() if doc["inputs"].get(k) != v]
    rep.add("dominance: made by this code from the stored records, the validation, the parity file and "
            "signatures.json", "FAIL" if bad else "PASS", ", ".join(bad))
    try:
        again = as_written(dm.reread())
        bad = [k for k in ("throats", "summary") if again[k] != doc[k]]
    except Exception as exc:
        bad = [f"{type(exc).__name__}: {exc}"]
    rep.add("dominance: the reading recomputed from the stored records and signatures (dominant component, its pole "
            "and delta, the runner-up and the margin at 11 throats)", "FAIL" if bad else "PASS", ", ".join(bad))
    what = "dominance: the records' stage-3 signatures and the validation's stage-3 comparison recomputed with " \
           "their control runs (--raw)"
    if not raw:
        rep.add(what, "SKIPPED", "pass --raw (needs the raw block roots in distinguishability/runs/dominance)")
        return
    bad = []
    try:
        jobs = []
        for k, r0 in wr.throats():
            rd, root = wr.record_dir(r0), wr.layout(k).root
            if not (root / "plan.json").exists():
                bad.append(f"{rd.name}: raw root missing")
            else:
                jobs.append((str(rd), str(root)))
        if jobs:
            from concurrent.futures import ProcessPoolExecutor
            n = max(1, min(workers, 4, len(jobs)))         # four at a time, as dominance made them
            print(f"  recomputing the stage-3 signatures of {len(jobs)} records in {n} worker processes ...",
                  flush=True)
            with ProcessPoolExecutor(max_workers=n) as pool:
                for (rd, _), sig in zip(jobs, pool.map(_dominance_signature, jobs)):
                    if sig != json.loads((Path(rd) / "signature.json").read_text(encoding="utf8")):
                        bad.append(f"{Path(rd).name}: signature differs")
        lay = wr.validation_layout()
        out_dir = lay.lib / "record"
        if not (out_dir / "catalogue.json").exists():
            bad.append("validation: rebuilt record missing")
        else:
            print("  recomputing the validation's stage-3 comparison ...", flush=True)
            (_, rec), = wr.load_record(out_dir, lay.root, run_library_audit=True, controls=True).entries.items()
            stored = json.loads(wr.VALIDATION_FILE.read_text(encoding="utf8"))["stage3"]
            if as_written(wr.stage3_check(wr.signature(rec))) != stored:
                bad.append("validation: stage-3 comparison differs")
    except Exception as exc:
        bad.append(f"{type(exc).__name__}: {exc}")
    rep.add(what, "FAIL" if bad else "PASS", "; ".join(bad[:4]))


def run(results: Path, raw: bool = False, workers: int = 1) -> bool:
    rep = Report()
    results = Path(results)
    print(f"checking {results}")
    if not results.exists():
        rep.add("results file", "FAIL", "missing")
        return False
    doc = json.loads(results.read_text(encoding="utf8"))
    clean = lambda x: json.loads(study.dumps(x))

    # protocol, settings, code
    rep.add("protocol constants", "PASS" if doc["protocol"] == clean(C.as_dict()) else "FAIL")
    rep.add("production settings", "PASS" if doc["production_settings"] == clean(ev.PRODUCTION.describe()) else
            "FAIL")
    diff = changed_sources(doc["code_sha256"])
    rep.add("computational code and METHOD.md unchanged since the run (either line ending)", "FAIL" if diff else
            "PASS", ", ".join(diff))
    rep.add("complete production run (not --quick)", "FAIL" if doc.get("quick") else "PASS")

    # inputs
    sig_sha = study.sha256_bytes(study.SIGNATURES_JSON.read_bytes())
    rep.add("signatures.json is the analysed one", "PASS" if sig_sha == doc["inputs"]["signatures_json_sha256"] else
            "FAIL")
    try:
        curve = noise.load_curve()
        same = curve.sha256 == doc["inputs"]["noise_curve"]["sha256"]
        rep.add("noise curve (SHA-256 against its provenance record)", "PASS" if same else "FAIL")
    except Exception as exc:
        rep.add("noise curve", "FAIL", str(exc))
        curve = None
    print("  loading the library (with its audit) ...", flush=True)
    e0 = inp_mod.load_e0(run_library_audit=True)
    lib = doc["inputs"]["library"]
    rep.add("library fingerprints", "PASS" if (e0.provenance["catalogue_sha256"] == lib["catalogue_sha256"] and
                                                e0.provenance["index_sha256"] == lib["index_sha256"]) else "FAIL")
    ents = [e.entry_id for e in e0.ordered()]
    rep.add("14 accepted entries in the stored order",
            "PASS" if ents == [e["entry_id"] for e in doc["inputs"]["entries"]] and len(ents) == 14 else "FAIL")
    rep.add("exclusions", "PASS" if sorted(doc["inputs"]["excluded"]) == sorted(C.EXPECTED_EXCLUDED) else "FAIL")

    # completeness and exclusions
    sets = {}
    for p in doc["pairs"].values():
        sets[p["set"]] = sets.get(p["set"], 0) + 1
    rep.add("pair sets (14 ECO-BH, 91 ECO-ECO, 91 residual)",
            "PASS" if sets == {"ECO_BH": 14, "ECO_ECO": 91} and len(doc["residual_pairs"]) == 91 else "FAIL",
            str(sets))
    body = json.dumps({k: v for k, v in doc.items() if k != "inputs"})
    leaked = [x for x in C.EXPECTED_EXCLUDED if x in body]
    rep.add("excluded entries appear in no statistic or map", "FAIL" if leaked else "PASS", ", ".join(leaked))
    states, carried = {}, []
    for pid, p in doc["pairs"].items():
        for k, c in p["stats"].items():
            if isinstance(c, dict) and "b" in c:
                states[c["b"]] = states.get(c["b"], 0) + 1
                if c["b"] == "UNQUANTIFIED" and ("u" in c or c.get("dec") is not None):
                    carried.append(f"{pid} {k}")
    incomplete = {s: n for s, n in states.items() if s not in ("COMPLETE", "UNQUANTIFIED")}
    rep.add("every uncertainty term assessed (no REFINEMENT_ONLY record)", "FAIL" if incomplete else "PASS",
            str(states))
    rep.add("records the stage-3 ladder rule leaves UNQUANTIFIED carry no uncertainty and no decision",
            "FAIL" if carried else "PASS",
            f"{len(carried)} carry one; first: {carried[:3]}" if carried else f"{states.get('UNQUANTIFIED', 0)} records")
    rep.add("evidence tally equals the records", "PASS" if states == doc["analysis"]["evidence"]["basis"] else "FAIL")

    # nominal recomputation
    blas = {k: os.environ.get(k) for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")}
    print(f"  worker processes start with {blas}. With single-threaded BLAS on the machine that made the results, the "
          "recomputation reproduces their stored digits; another thread count or CPU moves the optima of flat "
          "objectives within check's allowance (_close_term)", flush=True)
    print("  recomputing every production pair on the fine records ...", flush=True)
    payload = pickle.dumps({"inputs": e0, "curve": curve})
    jobs = study.pair_jobs(e0, ev.PRODUCTION)
    res = study._run_jobs(study._job_nominal, jobs, payload, workers, "nominal")
    bad = []
    for j, r in zip(jobs, res):
        _cmp_stats(doc["pairs"][j["id"]]["stats"], r["values"], j["id"], bad)
    rep.add("stored nominal values of the 105 pairs recomputed", "FAIL" if bad else "PASS",
            f"{len(bad)} differ; first: {bad[:3]}" if bad else "")
    # variant sample
    tables = doc["variants"]["tables"]
    var = ev.variants()
    vjobs = []
    for name in sorted(tables)[::3]:
        for pid in sorted(tables[name]["values"])[::9]:
            kind, a, b = pid.split("|")
            vjobs.append({"id": pid, "a": ("T", a), "b": ("B", a) if b == "BH" else ("T", b),
                          "settings": var[name]})
    vres = study._run_jobs(study._job_nominal, vjobs, payload, workers, "variant sample")
    bad = []
    for j, r in zip(vjobs, vres):
        tab = tables[j["settings"].name]
        row = tab["values"][j["id"]]
        for col, sv in zip(tab["columns"], row):
            nv = r["values"].get(col)
            nv = None if nv is None or not math.isfinite(nv) else float(f"{nv:.7g}")
            if not ((sv is None and nv is None) or (sv is not None and nv is not None and
                                                     abs(sv - nv) <= 1e-6 * abs(nv) + 1e-13)):
                bad.append(f"{j['settings'].name} {j['id']} {col}: {sv} vs {nv}")
    rep.add(f"method-variant values recomputed (sample of {len(vjobs)} pair-variants)", "FAIL" if bad else "PASS",
            f"{bad[:3]}" if bad else "")

    # the unknown-mass fit (METHOD.md sec. 5)
    rep.add("unknown-mass settings, checks and variants", "PASS" if doc.get("mass_settings") ==
            clean(study.mass_settings_doc()) else "FAIL")
    mjobs = study.mass_jobs(doc, e0)
    rep.add(f"unknown-mass pairs ({len(mjobs)}: each entry against its BH, each entry's nearest other-family "
            "competitor)", "PASS" if [j["id"] for j in mjobs] == list(doc["mass_fit"]) else "FAIL")
    bad = mass_static(doc)
    rep.add("unknown-mass records obey their rules (MARK, stored differences, label order and counts, boundary flags, "
            "the uncertainty arithmetic, every comparison-grid term regraded from its stored differences, decisions, "
            "stability precedence, identifiability, location class, support, variant locations)",
            "FAIL" if bad else "PASS", f"{len(bad)} violations; first: {bad[:3]}" if bad else "")
    rep.add("unknown-mass section-7 terms (sigma_ref, u_interp, u_controls) recomputed", "SKIPPED",
            "taken as stored: their realizations need the stage-3 raw runs; --raw recomputes the whole record of "
            "WH 2.05 vs BH and of each matched point against its WH entry only. The rules above check that u is "
            "their stored sum with u_num and u_grid, and the recomputation below checks u_num and u_grid themselves")
    rep.add("unknown-mass support table recomputed (every array's finite support, the window caps, late content)",
            "PASS" if clean(study.mass_support(e0)) == doc.get("mass_support") else "FAIL")
    print("  recomputing the unknown-mass fits and their checks on the fine records ...", flush=True)
    mres = study._run_jobs(study._job_mass_nominal, mjobs, payload, workers, "mass fit")
    bad = []
    for j, r in zip(mjobs, mres):
        _cmp_mass(doc["mass_fit"][j["id"]], r, j["id"], bad)
    rep.add(f"unknown-mass fits recomputed on the fine records ({len(mjobs)} pairs: every labelled minimum, nominal "
            "value, numerical check, numerical term and tau branch) and on the three comparison-grid levels from the "
            "native records (every level's search, labels and values, and every grid term)", "FAIL" if bad else "PASS",
            f"{len(bad)} differ; first: {bad[:3]}" if bad else "")
    mv, mvar = doc.get("mass_variants") or {}, study.mass_question_variants()
    rep.add(f"unknown-mass variant settings ({len(mvar)})",
            "PASS" if mv.get("settings") == clean({k: v.describe() for k, v in mvar.items()}) and
            sorted(mv.get("pairs", {})) == sorted(doc["mass_fit"]) and
            all(sorted(rows) == sorted(mvar) for rows in mv.get("pairs", {}).values()) else "FAIL")
    pids = set(sorted(doc["mass_fit"])[::3])
    vj = study.mass_variant_jobs([j for j in mjobs if j["id"] in pids], mvar, doc["mass_fit"])
    vr = study._run_jobs(study._job_mass_variant, vj, payload, workers, "mass variant sample")
    bad = []
    _cmp_variants(mv["pairs"], study.mass_variant_table(vj, vr)["pairs"], bad)
    rep.add(f"unknown-mass variant values recomputed (every variant, {len(pids)} pairs)", "FAIL" if bad else "PASS",
            f"{bad[:3]}" if bad else "")

    # analysis
    sig = json.loads(study.SIGNATURES_JSON.read_text(encoding="utf8"))
    base = {k: v for k, v in doc.items() if k != "analysis"}
    again = clean(analysis.analyse(clean(base), None, sig))
    rep.add("derived findings recomputed from the stored records", "PASS" if again == doc["analysis"] else "FAIL")

    # figures
    from . import figures
    man_p = figures.FIG_DIR / "manifest.json"
    if not man_p.exists():
        rep.add("figures", "FAIL", "no manifest")
    else:
        man = json.loads(man_p.read_text(encoding="utf8"))
        rsha = hashlib.sha256(results.read_bytes()).hexdigest()
        rep.add("figures drawn from this results file", "PASS" if man["results_sha256"] == rsha else "FAIL")
        from . import cstar as cs
        for t in cs.TARGETS.values():
            pf = results.parent / f"cstar_pair{t.slug}.json"
            psha = hashlib.sha256(pf.read_bytes()).hexdigest() if pf.exists() else None
            rep.add(f"the {t.name} figure drawn from the stored {t.name} pair file",
                    "PASS" if man.get(f"cstar_pair{t.slug}_sha256") == psha and psha is not None else "FAIL")
        from . import parity
        psha = hashlib.sha256(parity.OUT_FILE.read_bytes()).hexdigest() if parity.OUT_FILE.exists() else None
        rep.add("the parity figure drawn from the stored parity file",
                "PASS" if man.get("parity_sha256") == psha and psha is not None else "FAIL")
        from . import dominance
        dsha = hashlib.sha256(dominance.OUT_FILE.read_bytes()).hexdigest() if dominance.OUT_FILE.exists() else None
        rep.add("the dominance figure drawn from the stored dominance file",
                "PASS" if man.get("dominance_sha256") == dsha and dsha is not None else "FAIL")
        stale = [n for n, m in man["figures"].items()
                 if not (figures.FIG_DIR / n).exists() or
                 hashlib.sha256((figures.FIG_DIR / n).read_bytes()).hexdigest() != m["sha256"]]
        rep.add("figure files match the manifest", "FAIL" if stale else "PASS", ", ".join(stale))
        import matplotlib
        if matplotlib.__version__ != man.get("matplotlib"):
            rep.add("figures redraw identically", "SKIPPED",
                    f"matplotlib {matplotlib.__version__} here, {man.get('matplotlib')} in the manifest")
        else:
            with tempfile.TemporaryDirectory() as td:
                m2 = figures.make_all(results, Path(td))
            diff = [n for n in man["figures"] if m2["figures"].get(n, {}).get("sha256") != man["figures"][n]["sha256"]]
            rep.add("figures redraw identically", "FAIL" if diff else "PASS", ", ".join(diff))

    # the follow-up: C* and the other matched points (pole only; tracked inputs, so a fresh clone runs it), their
    # records and pairs
    from . import cstar
    for t in cstar.TARGETS.values():
        f = cstar.out_file(t)
        what = f"{t.name} recomputed from the library's GS pole (results/{f.name})"
        if not f.exists():
            rep.add(what, "FAIL", "file missing")
        else:
            bad = cstar.compare(json.loads(f.read_text(encoding="utf8")), cstar.compute(verbose=False, t=t))
            rep.add(what, "FAIL" if bad else "PASS", "; ".join(bad[:4]))
        cstar_rows(rep, raw, workers, curve, t)

    # the parity pattern at pole level (tracked inputs, so a fresh clone runs it)
    from . import parity
    what = "the parity test at pole level recomputed from the library's poles (results/parity.json)"
    if not parity.OUT_FILE.exists():
        rep.add(what, "FAIL", "file missing")
    else:
        stored = json.loads(parity.OUT_FILE.read_text(encoding="utf8"))
        bad = [f"stored check {k}: {v}" for k, v in stored["checks"].items() if v != "PASS"]
        bad += parity.compare(stored, parity.compute(verbose=False, workers=workers))
        rep.add(what, "FAIL" if bad else "PASS", "; ".join(bad[:4]))

    # the dominant pole between the sampled throats (tracked records; --raw recomputes their signatures)
    dominance_rows(rep, raw, workers)

    # raw checks
    missing = sorted({r.rid for r in e0.runs.values() if r.controls_state != "ASSESSED"})
    if not raw:
        rep.add("uncertainty records and source controls (--raw)", "SKIPPED",
                "needs the raw control runs in signatures/runs" if missing else "pass --raw to run them")
    elif missing:
        rep.add("uncertainty records and source controls (--raw)", "FAIL",
                "raw control runs missing for " + ", ".join(missing[:4]))
    else:
        sample = [j for j in jobs if j["id"] in {
            "ECO_BH|qh-EplM-1e+10-E0|BH", "ECO_BH|wh-r0_over_M-2.005-E0|BH", "ECO_BH|gs-compactness-0.47-E0|BH",
            "ECO_ECO|gs-compactness-0.47-E0|wh-r0_over_M-2.05-E0", "ECO_ECO|bs-sigma_c-0.18-E0|qh-EplM-1e+08-E0"}]
        ures = study._run_jobs(study._job_uncertainty, sample, payload, workers, "uncertainty sample")
        bad = []
        for j, r in zip(sample, ures):
            stored = doc["pairs"][j["id"]]["stats"]
            new = clean({k: study._compact(v, k) for k, v in r["records"].items() if study._stored(k)})
            for k, c in stored.items():
                n = new.get(k)
                if isinstance(c, dict):
                    if not isinstance(n, dict) or n.get("b") != c.get("b") or n.get("dec") != c.get("dec") or \
                            not _close(k, c.get("u"), n.get("u")) and not (
                            c.get("u") and n.get("u") and abs(c["u"] - n["u"]) <= 1e-6 * abs(c["u"])):
                        bad.append(f"{j['id']} {k}: {c} vs {n}")
        rep.add(f"uncertainty records recomputed ({len(sample)} pairs)", "FAIL" if bad else "PASS",
                f"{len(bad)} differ; first: {bad[:2]}" if bad else "")
        mpid = "ECO_BH|wh-r0_over_M-2.05-E0|BH"
        mj = [j for j in study.mass_jobs(doc, e0) if j["id"] == mpid]
        mres = study._run_jobs(study._job_massfit, mj, payload, workers, "mass-fit uncertainty")
        same = bool(mres) and clean(study.mass_entry(mj[0], mres[0])) == doc["mass_fit"][mpid]
        rep.add("unknown-mass record recomputed with every realization (WH 2.05 vs BH: uncertainty records with "
                "their section-7 terms, the comparison-grid levels and terms, tracking, stability, identifiability, "
                "location)", "PASS" if same else "FAIL")
        bad = []
        for tag, rec in doc["source_controls"].items():
            if rec.get("state") != "ASSESSED":
                bad.append(f"{tag} not assessed in the stored file")
                continue
            ci = inp_mod.load_source_control(tag)
            cj = study.pair_jobs(ci, ev.PRODUCTION)
            cres = study._run_jobs(study._job_nominal, cj, pickle.dumps({"inputs": ci, "curve": curve}), workers, tag)
            for j, r in zip(cj, cres):
                _cmp_stats(rec["pairs"][j["id"]]["stats"], r["values"], f"{tag} {j['id']}", bad)
        rep.add("source-control nominal values recomputed", "FAIL" if bad else "PASS", f"{bad[:3]}" if bad else "")
    print("RESULT:", "PASS" if rep.ok else "FAIL")
    return rep.ok
