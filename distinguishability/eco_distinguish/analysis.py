"""Derived findings, recomputed from the stored pair records alone (``python -m eco_distinguish check`` repeats it).

* nearest competitor of every entry (another accepted entry or its own BH) under each view, and whether it is
  DECIDED against the runner-up (uncertainty.decide_order);
* closest pairs per view (cross-family, within-family, per family pair) and how the orderings of different
  statistics agree (descriptive Kendall tau over the 91 ECO-ECO pairs, the population recorded with each value; the
  14 ECO-BH pairs are not ranked with them; no uncertainty, no threshold);
* QH: how much of the QH-BH similarity over F is set by the prompt; the free-shift demonstration for QH pairs;
* survival of the nearest competitors and closest pairs under every method variant (descriptive);
* source dependence at the four B0 points (S3, S5, O120 against E0);
* the unknown-mass fit (METHOD.md sec. 5): the minimum, stability, location, boundary and robustness;
* the stage-3 observables that separate the closest pairs, one at a time (features.py).
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional

from . import conventions as C
from . import features
from . import uncertainty as unc

FAMILIES = C.MODEL_ORDER


def views() -> Dict[str, str]:
    """Named views: label -> stored statistic key."""
    v = {
        "D_SC:F": "w:F:D_SC", "M_SC:F": "w:F:M_SC", "M_tauphi:F": "w:F:M_tauphi",
        "M_SC:P": "w:P:M_SC", "M_SC:R": "w:R:M_SC", "M_tauphi:R": "w:R:M_tauphi",
        "D_SC:L": "w:L:D_SC", "M_SC:L": "w:L:M_SC", "M_tauphi:L": "w:L:M_tauphi", "M_PA:L": "w:L:M_PA",
        "M_tauphi50:L": "w:L:M_tauphi50",
    }
    for m in C.MASSES:
        for stat, w in (("M_tauphi", "F"), ("M_SC", "F"), ("D_SC", "F"), ("M_PA", "L"), ("M_tauphi", "L")):
            v[f"n{m:g}:{stat}:{w}"] = f"n{m:g}:{w}:{stat}"
    return v


# the views whose nearest competitors and orderings are compared with each other
ORDER_VIEWS = ["D_SC:F", "M_SC:F", "M_tauphi:F", "M_PA:L", "M_tauphi:L", "D_SC:L", "M_tauphi50:L",
               "n30:M_tauphi:F", "n60:M_tauphi:F", "n100:M_tauphi:F", "n200:M_tauphi:F", "n60:D_SC:F",
               "n60:M_PA:L"]


def rec_of(stats: dict, key: str) -> Optional[dict]:
    """A stored statistic as a record (a nominal-only statistic is stored as a bare number)."""
    c = stats.get(key)
    if c is None:
        return None
    if not isinstance(c, dict):
        return {"v": c}
    return c if c.get("v") is not None else None


def val(stats: dict, key: str):
    c = rec_of(stats, key)
    return None if c is None else c["v"]


def full(c: Optional[dict]) -> Optional[dict]:
    """A stored record as the record uncertainty.decide_* reads.  The stored u is the decision uncertainty (refinement
    term plus the assessed other terms); a CONVERGED record enters a level-by-level decision with its fine value on
    every level and its estimate."""
    if not c or c.get("v") is None:
        return None
    if c.get("b") in (None, unc.UNQUANTIFIED) or c.get("u") is None:
        return {"v": c["v"], "basis": c.get("b") or unc.UNQUANTIFIED, "mode": None, "sigma_ref": None,
                "u_other": None, "levels": None, "u": None}
    lv = c.get("lv")
    return {"v": c["v"], "basis": c["b"], "mode": "LEVELS" if lv else "ESTIMATE", "sigma_ref": c["u"],
            "u_other": 0.0, "levels": list(lv) if lv else [c["v"]] * 3, "u": c["u"]}


def _entries(doc: dict) -> List[dict]:
    return doc["inputs"]["entries"]


def short(eid: str, ents: Optional[List[dict]] = None) -> str:
    """Display label of an entry id (or BH)."""
    if eid == "BH":
        return "BH"
    base = eid.split("@")[0]
    model = base.split("-")[0].upper()
    val = base.split("-")[-2]
    if model == "QH":
        val = "1e" + str(int(round(math.log10(float(val)))))
    return f"{model} {val}"


def model_of(eid: str) -> str:
    return "BH" if eid == "BH" else eid.split("-")[0].upper()


def _rows_for(pairs: dict, eid: str, key: str, pool: str = "all") -> list:
    rows = []
    for pid, p in pairs.items():
        if p["set"] == "ECO_BH":
            if p["a"] != eid:
                continue
            other = "BH"
        elif p["set"] == "ECO_ECO":
            if eid not in (p["a"], p["b"]):
                continue
            other = p["b"] if p["a"] == eid else p["a"]
        else:
            continue
        if pool == "cross" and (other == "BH" or model_of(other) == model_of(eid)):
            continue
        if pool == "eco" and other == "BH":
            continue
        c = rec_of(p["stats"], key)
        if c is None:
            continue
        rows.append((float(c["v"]), other, pid, c))
    rows.sort(key=lambda r: (r[0], r[1]))
    return rows


def nearest(pairs: dict, eid: str, key: str, pool: str = "all") -> Optional[dict]:
    rows = _rows_for(pairs, eid, key, pool)
    if not rows:
        return None
    v, other, pid, c = rows[0]
    out = {"competitor": other, "pair": pid, "v": v, "u": c.get("u"), "basis": c.get("b")}
    if len(rows) > 1:
        v2, o2, pid2, c2 = rows[1]
        out.update(runner_up=o2, v_runner_up=v2, u_runner_up=c2.get("u"),
                   order=unc.decide_order(full(c2), full(c)))
    return out


def nearest_other_family_pairs(results: dict, e0) -> List[str]:
    """Pair ids of each entry's nearest other-family competitor under M_tauphi(L; 5 M) (the mass-fit pairs)."""
    pairs = results["pairs"]
    ids = [e.entry_id for e in e0.ordered()] if hasattr(e0, "ordered") else [e["entry_id"] for e in e0]
    out = []
    for eid in ids:
        n = nearest(pairs, eid, "w:L:M_tauphi", "cross")
        if n is not None and n["pair"] not in out:
            out.append(n["pair"])
    return out


def _kendall(x: list, y: list) -> Optional[float]:
    from scipy.stats import kendalltau
    pts = [(a, b) for a, b in zip(x, y) if a is not None and b is not None]
    if len(pts) < 3:
        return None
    t = kendalltau([p[0] for p in pts], [p[1] for p in pts]).statistic
    return None if t is None or not math.isfinite(t) else float(t)


def closest(pairs: dict, key: str, which: str, k: int = 5) -> list:
    """The k smallest pairs of a set ('cross', 'within', 'eco_bh') with consecutive ordering decisions."""
    rows = []
    for pid, p in pairs.items():
        if which == "eco_bh":
            if p["set"] != "ECO_BH":
                continue
        else:
            if p["set"] != "ECO_ECO":
                continue
            same = model_of(p["a"]) == model_of(p["b"])
            if (which == "within") != same:
                continue
        c = rec_of(p["stats"], key)
        if c is None:
            continue
        rows.append((float(c["v"]), pid, c))
    rows.sort(key=lambda r: (r[0], r[1]))
    out = []
    for i, (v, pid, c) in enumerate(rows[:k]):
        p = pairs[pid]
        row = {"pair": pid, "a": p["a"], "b": p["b"] or "BH", "v": v, "u": c.get("u"), "basis": c.get("b"),
               "dec": c.get("dec")}
        if i + 1 < len(rows):
            row["order_vs_next"] = unc.decide_order(full(rows[i + 1][2]), full(c))
        out.append(row)
    return out


def family_pair_closest(pairs: dict, key: str) -> dict:
    out = {}
    for i, fa in enumerate(FAMILIES):
        for fb in FAMILIES[i:]:
            rows = []
            for pid, p in pairs.items():
                if p["set"] != "ECO_ECO":
                    continue
                ms = {model_of(p["a"]), model_of(p["b"])}
                if ms != {fa, fb}:
                    continue
                c = rec_of(p["stats"], key)
                if c is None:
                    continue
                rows.append((float(c["v"]), pid, c))
            if not rows:
                continue
            rows.sort(key=lambda r: (r[0], r[1]))
            v, pid, c = rows[0]
            row = {"pair": pid, "v": v, "u": c.get("u"), "dec": c.get("dec"), "n_pairs": len(rows)}
            if len(rows) > 1:
                row["runner_up"] = rows[1][1]
                row["order"] = unc.decide_order(full(rows[1][2]), full(c))
            out[f"{fa}-{fb}"] = row
    return out


def _nuisances(p: dict, w: str, space: str = "w") -> dict:
    s = p["stats"]
    g = lambda k: val(s, f"{space}:{w}:{k}")
    out = {k: g(k) for k in ("tau", "phi", "A", "boundary", "support", "norm_a", "norm_b", "dtau_PA", "dA_PA")}
    return {k: v for k, v in out.items() if v is not None}


# ------------------------------------------------------------------------------------------------ sections
def eco_bh_table(pairs: dict, ents: List[dict]) -> dict:
    out = {}
    for e in ents:
        p = pairs.get(f"ECO_BH|{e['entry_id']}|BH")
        if p is None:
            continue
        row = {}
        for w in C.COMPARE:
            for stat in ("D_SC", "M_SC", "M_tauphi", "M_PA", "D_PA"):
                c = rec_of(p["stats"], f"w:{w}:{stat}")
                if c is not None:
                    row[f"{stat}:{w}"] = {"v": c.get("v"), "u": c.get("u"), "dec": c.get("dec"), "b": c.get("b")}
            row[f"nuisances:{w}"] = _nuisances(p, w)
        # where the ECO-BH difference lies: P, R and L partition F, so the squared shares add up to one
        g = lambda k: val(p["stats"], k)
        dF = g("w:F:D_SC")
        row["difference_share"] = None if not dF else {w: (g(f"w:{w}:D_SC") / dF) ** 2 for w in ("P", "R", "L")}
        row["bh_norm_share_L"] = None if not g("w:F:norm_b") else (g("w:L:norm_b") / g("w:F:norm_b")) ** 2
        for m in C.MASSES:
            for w in ("P", "R", "L", "F"):
                for stat in ("D_SC", "M_SC", "M_tauphi", "M_PA"):
                    c = rec_of(p["stats"], f"n{m:g}:{w}:{stat}")
                    if c is not None:
                        row[f"n{m:g}:{stat}:{w}"] = {"v": c.get("v"), "u": c.get("u"), "dec": c.get("dec")}
        out[e["entry_id"]] = row
    return out


def qh_prompt(pairs: dict, ents: List[dict], signatures: Optional[dict]) -> dict:
    out = {"entries": {}}
    for e in ents:
        if e["model"] != "QH":
            continue
        p = pairs.get(f"ECO_BH|{e['entry_id']}|BH")
        if p is None:
            continue
        s = p["stats"]
        g = lambda k: val(s, k)
        row = {}
        for space in ["w"] + [f"n{m:g}" for m in C.MASSES]:
            nbF, nbL = g(f"{space}:F:norm_b"), g(f"{space}:L:norm_b")
            dF, dL = g(f"{space}:F:D_SC"), g(f"{space}:L:D_SC")
            dP, dR = g(f"{space}:P:D_SC"), g(f"{space}:R:D_SC")
            row[space] = {
                "M_SC:F": g(f"{space}:F:M_SC"), "M_SC:L": g(f"{space}:L:M_SC"),
                "M_tauphi:F": g(f"{space}:F:M_tauphi"), "M_tauphi:L": g(f"{space}:L:M_tauphi"),
                "dec_P": (rec_of(s, f"{space}:P:D_SC") or {}).get("dec"),
                "dec_R": (rec_of(s, f"{space}:R:D_SC") or {}).get("dec"),
                "dec_L": (rec_of(s, f"{space}:L:D_SC") or {}).get("dec"),
                "bh_norm_share_L": None if not nbF else (nbL / nbF) ** 2,
                "residual_norm_share_L": None if not dF else (dL / dF) ** 2,
                "residual_norm_share_PR": None if not dF or dP is None or dR is None else (dP ** 2 + dR ** 2) / dF ** 2,
                # ||R||_F^2 / ||B||_F^2: the QH correction against the BH over the whole record
                "residual_over_bh_norm_sq_F": None if not nbF or dF is None else (dF / nbF) ** 2,
            }
        out["entries"][e["entry_id"]] = row
    if signatures is not None:
        h = signatures.get("qh_hierarchy_shifts") or []
        out["hierarchy_delay_per_factor_100"] = {
            "predicted": h[0].get("delay_predicted") if h else None,
            "measured_xcorr": [x.get("delay_measured_xcorr") for x in h]}
    return out


def shift_demo(pairs: dict, ents: List[dict], residual_pairs: Optional[dict] = None) -> dict:
    """What free shifts remove.  QH totals: the BH part of the late window fixes the alignment.  QH residuals (the
    delayed packets alone): a shift range longer than the hierarchy delay slides one packet onto the next."""
    out = {"qh_pairs": {}, "qh_residual_pairs": {}, "summary": {}}
    for pid, p in (residual_pairs or {}).items():
        if model_of(p["a"]) == model_of(p["b"]) == "QH" and "L" in p.get("windows_defined", []):
            s = p["stats"]
            row = {}
            for suf, dlt in (("", C.SHIFT_MAX), ("20", 20.0), ("50", 50.0)):
                row[f"{dlt:g}"] = {"M_tauphi": val(s, f"w:L:M_tauphi{suf}"), "tau": val(s, f"w:L:tau{suf}"),
                                   "boundary": val(s, f"w:L:boundary{suf}")}
            row["D_SC:L"] = val(s, "w:L:D_SC")
            row["norm_a:L"], row["norm_b:L"] = val(s, "w:L:norm_a"), val(s, "w:L:norm_b")
            out["qh_residual_pairs"][pid] = row
    for pid, p in pairs.items():
        if p["set"] != "ECO_ECO":
            continue
        if model_of(p["a"]) == model_of(p["b"]) == "QH":
            s = p["stats"]
            row = {}
            for suf, dlt in (("", C.SHIFT_MAX), ("20", 20.0), ("50", 50.0)):
                row[f"{dlt:g}"] = {"M_tauphi": val(s, f"w:L:M_tauphi{suf}"),
                                   "tau": val(s, f"w:L:tau{suf}"),
                                   "support": val(s, f"w:L:support{suf}"),
                                   "boundary": val(s, f"w:L:boundary{suf}")}
            row["D_SC:L"] = val(s, "w:L:D_SC")
            out["qh_pairs"][pid] = row
    for w in C.COMPARE:
        n_b, n_drop, n_tot = 0, 0, 0
        for pid, p in pairs.items():
            if p["set"] not in ("ECO_ECO", "ECO_BH"):
                continue
            s = p["stats"]
            m5, m50 = val(s, f"w:{w}:M_tauphi"), val(s, f"w:{w}:M_tauphi50")
            if m5 is None or m50 is None:
                continue
            n_tot += 1
            n_b += int(bool(val(s, f"w:{w}:boundary")))
            n_drop += int(m50 < 0.5 * m5)
        out["summary"][w] = {"pairs": n_tot, "boundary_at_5M": n_b, "halved_by_50M": n_drop}
    return out


# The Kendall rankings compare the 91 ECO-ECO pairs only: the 14 ECO-BH pairs are each entry's distance from the BH
# (section 2 of RESULTS.md), not a pair of two sampled responses.
KENDALL_SET = "ECO_ECO"


def ordering(pairs: dict, ents: List[dict]) -> dict:
    vw = views()
    out = {"nearest": {}, "nearest_cross": {}, "changes": {}, "kendall": {}}
    for e in ents:
        eid = e["entry_id"]
        out["nearest"][eid] = {lab: nearest(pairs, eid, vw[lab]) for lab in ORDER_VIEWS}
        out["nearest_cross"][eid] = {lab: nearest(pairs, eid, vw[lab], "cross") for lab in ORDER_VIEWS}
    for i, la in enumerate(ORDER_VIEWS):
        for lb in ORDER_VIEWS[i + 1:]:
            ch = [e["entry_id"] for e in ents
                  if (out["nearest"][e["entry_id"]][la] or {}).get("competitor") !=
                  (out["nearest"][e["entry_id"]][lb] or {}).get("competitor")]
            out["changes"][f"{la}|{lb}"] = ch
    eco = [pid for pid, p in pairs.items() if p["set"] == KENDALL_SET]
    out["kendall_population"] = {"set": KENDALL_SET, "n_pairs": len(eco), "n_used": {}}
    for i, la in enumerate(ORDER_VIEWS):
        for lb in ORDER_VIEWS[i + 1:]:
            x = [val(pairs[pid]["stats"], vw[la]) for pid in eco]
            y = [val(pairs[pid]["stats"], vw[lb]) for pid in eco]
            out["kendall"][f"{la}|{lb}"] = _kendall(x, y)
            out["kendall_population"]["n_used"][f"{la}|{lb}"] = sum(1 for a, b in zip(x, y)
                                                                    if a is not None and b is not None)
    return out


def closest_section(pairs: dict) -> dict:
    vw = views()
    out = {}
    for lab in ORDER_VIEWS + ["M_SC:P", "M_SC:R", "M_tauphi:R"]:
        k = vw[lab]
        out[lab] = {"cross": closest(pairs, k, "cross"), "within": closest(pairs, k, "within"),
                    "eco_bh": closest(pairs, k, "eco_bh"), "family_pairs": family_pair_closest(pairs, k)}
    return out


def survival(doc: dict, ents: List[dict]) -> dict:
    """Does each method variant change the nearest competitor of an entry or the closest cross-family pair of a view?
    Descriptive: the variants carry no uncertainty and are never added to it."""
    tables = (doc.get("variants") or {}).get("tables") or {}
    vw = views()
    pairs = doc["pairs"]
    out = {"views": {}}
    for lab in ORDER_VIEWS:
        key = vw[lab]
        prod_near = {e["entry_id"]: (nearest(pairs, e["entry_id"], key) or {}).get("competitor") for e in ents}
        prod_cross = (closest(pairs, key, "cross", 1) or [{}])[0].get("pair")
        rec = {"production_closest_cross": prod_cross, "variants": {}}
        for vname, tab in tables.items():
            if key not in tab["columns"]:
                continue
            j = tab["columns"].index(key)
            fake = {pid: {"set": pairs[pid]["set"], "a": pairs[pid]["a"], "b": pairs[pid]["b"],
                          "stats": {key: row[j]}} for pid, row in tab["values"].items() if pid in pairs}
            changed = [e["entry_id"] for e in ents
                       if (nearest(fake, e["entry_id"], key) or {}).get("competitor") != prod_near[e["entry_id"]]]
            cc = (closest(fake, key, "cross", 1) or [{}])[0].get("pair")
            rel = []
            for pid, row in tab["values"].items():
                pv = val(pairs.get(pid, {}).get("stats", {}), key)
                if pv and row[j] is not None:
                    rel.append(abs(row[j] / pv - 1.0))
            rec["variants"][vname] = {"nearest_changed": changed, "closest_cross": cc,
                                      "closest_cross_changed": cc != prod_cross,
                                      "median_rel_change": _median(rel), "max_rel_change": max(rel) if rel else None}
        if rec["variants"]:
            out["views"][lab] = rec
    return out


def _median(x: list) -> Optional[float]:
    if not x:
        return None
    s = sorted(x)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def source_dependence(doc: dict, ents: List[dict]) -> dict:
    sc = doc.get("source_controls") or {}
    from eco_signatures import controls as ctl3
    b0 = dict(ctl3.B0)
    b0_ids = set(b0.values())
    vw = views()
    labs = ["D_SC:F", "M_SC:F", "M_tauphi:F", "D_SC:L", "M_tauphi:L", "M_PA:L", "n60:M_tauphi:F",
            "n200:M_tauphi:F"]
    out = {"b0": b0, "experiments": {}}
    # E0 restricted to the four B0 points
    e0_pairs = {pid: p for pid, p in doc["pairs"].items()
                if p["a"] in b0_ids and (p["b"] is None or p["b"] in b0_ids)}
    exps = {"E0": {"state": "ASSESSED", "pairs": e0_pairs, "n_ref": doc["inputs"]["n_ref"]}}
    for tag, rec in sc.items():
        if rec.get("state") != "ASSESSED":
            exps[tag] = {"state": rec.get("state"), "reason": rec.get("reason")}
            continue
        ren = {}
        for pid, p in rec["pairs"].items():
            a = p["a"].split("@")[0]
            b = None if p["b"] is None else p["b"].split("@")[0]
            nid = f"{p['set']}|{a}|{b or 'BH'}"
            ren[nid] = {"set": p["set"], "a": a, "b": b, "stats": p["stats"]}
        exps[tag] = {"state": "ASSESSED", "pairs": ren, "n_ref": rec.get("n_ref"),
                     "retarded_time_shift_M": (rec.get("provenance") or {}).get("retarded_time_shift_M")}
    for tag, ex in exps.items():
        if ex.get("state") != "ASSESSED":
            out["experiments"][tag] = {"state": ex.get("state"), "reason": ex.get("reason")}
            continue
        pairs = ex["pairs"]
        eb, near = {}, {}
        for model, eid in b0.items():
            p = pairs.get(f"ECO_BH|{eid}|BH")
            eb[eid] = {lab: {k2: (rec_of(p["stats"], vw[lab]) or {}).get(k2) for k2 in ("v", "u", "dec")}
                       for lab in labs} if p else None
            near[eid] = {lab: nearest(pairs, eid, vw[lab]) for lab in labs}
        out["experiments"][tag] = {"state": "ASSESSED", "n_ref": ex.get("n_ref"), "eco_bh": eb, "nearest": near,
                                   "retarded_time_shift_M": ex.get("retarded_time_shift_M")}
    # does the source (or observer) change the nearest competitor among the four points?
    ch = {}
    if out["experiments"].get("E0", {}).get("state") == "ASSESSED":
        base = out["experiments"]["E0"]["nearest"]
        for tag, ex in out["experiments"].items():
            if tag == "E0" or ex.get("state") != "ASSESSED":
                continue
            ch[tag] = {lab: [eid for eid in b0.values()
                             if (ex["nearest"][eid][lab] or {}).get("competitor") !=
                             (base[eid][lab] or {}).get("competitor")] for lab in labs}
    out["nearest_changes_vs_E0"] = ch
    return out


def _rec(stats: dict, key: str) -> dict:
    c = rec_of(stats, key) or {}
    return {k: c.get(k) for k in ("v", "u", "u_num", "u_grid", "gs", "gl", "b", "dec", "lv", "rt", "missing")
            if c.get(k) is not None}


GRID_STATS = ("M_fit", "M_1", "dM_1", "margin", "mu", "tau", "phi", "A")


def mass_grid(r: dict) -> dict:
    """The comparison-grid study of one fit (METHOD.md sec. 5, 'Comparison grid'): per level its own lowest minimum,
    M_1, label 0's location and the labels' states; per statistic its levels, state and term u_grid."""
    s = r["stats"]
    stats = {}
    for q in GRID_STATS + tuple(f"{x}_{n}" for n in (r.get("marks") or {}) for x in ("M", "dM", "d1M", "tau")):
        c = rec_of(s, f"w:Lu:{q}") or {}
        g = (r.get("detail") or {}).get(f"w:Lu:{q}", {}).get("grid") or {}
        stats[q] = {"levels": c.get("gl"), "state": c.get("gs"), "u_grid": c.get("u_grid"), "u": c.get("u"),
                    "p_obs": g.get("p_obs"), "bridge": g.get("bridge"), "bridge_excess": g.get("bridge_excess")}
    levels = r.get("grid") or {}
    lost = {lv: [k for k, st in enumerate(row["states"]) if st != "MATCHED"] for lv, row in levels.items()}
    return {"levels": levels, "stats": stats,
            "label0_tracked_on_every_level": bool(levels) and all(row["states"] and row["states"][0] == "MATCHED"
                                                                  for row in levels.values()),
            "labels_lost": {lv: v for lv, v in lost.items() if v},
            "n_deeper": sum(row.get("n_deeper") or 0 for row in levels.values()),
            "n_appearing": sum(row.get("n_appearing") or 0 for row in levels.values()),
            "search_failed": sorted(lv for lv, row in levels.items() if row.get("search_failed"))}


def _count(d: dict, key) -> None:
    d[str(key)] = d.get(str(key), 0) + 1


def mass_pair(doc: dict, pid: str) -> dict:
    """One unknown-mass fit (METHOD.md sec. 5) as its five separate reports: the minimum against zero (with the mu = 1
    comparator and the paired reduction), winning-basin stability, location and identifiability, the boundary, and
    the robustness to the question variants (sec. 8)."""
    r = doc["mass_fit"][pid]
    s = r["stats"]
    lab = r["labels"]
    st = r["stability"]
    near = st.get("nearest_label")
    m1, dm1 = val(s, "w:Lu:M_1"), val(s, "w:Lu:dM_1")
    idn = r["identifiability"]
    eq = (doc.get("pairs") or {}).get(pid)
    out = {
        "set": r["set"], "a": r["a"], "b": r["b"],
        "minimum": {"M_fit": _rec(s, "w:Lu:M_fit"), "M_1": _rec(s, "w:Lu:M_1"), "dM_1": _rec(s, "w:Lu:dM_1"),
                    "reduction_relative_to_M_1": None if not m1 or dm1 is None else dm1 / m1,
                    "equal_mass_M_tauphi_L": None if eq is None else _rec(eq["stats"], "w:L:M_tauphi"),
                    "tau_1": val(s, "w:Lu:tau_1"), "boundary_tau_1": val(s, "w:Lu:boundary_tau_1"),
                    "branches_1": r.get("branches_1")},
        "stability": {"state": st["state"], "why": st["why"], "margin": _rec(s, "w:Lu:margin"),
                      "lowest_margin": st.get("lowest_margin"), "lowest_margin_where": st.get("lowest_margin_where"),
                      "label0_states": st.get("label0_states"), "n_deeper": st.get("n_deeper"),
                      "n_minima": val(s, "w:Lu:n_minima"),
                      "nearest": None if near is None else {**{k: lab[near][k] for k in ("label", "mu", "tau", "M")},
                                                            "gap": lab[near].get("gap"),
                                                            "barrier": st.get("barrier_to_nearest"),
                                                            "flat": st.get("flat")},
                      "labels_not_always_matched": [{"label": l["label"], "not_matched": l["not_matched"]}
                                                    for l in lab[1:] if l.get("not_matched")]},
        "location": {"state": (r.get("location") or {}).get("state"), "why": (r.get("location") or {}).get("why"),
                     "mu": _rec(s, "w:Lu:mu"), "tau": _rec(s, "w:Lu:tau"), "phi": _rec(s, "w:Lu:phi"),
                     "A": _rec(s, "w:Lu:A"), "identified": idn.get("identified"), "identified_why": idn.get("why"),
                     "half_width_mu_rel": idn.get("half_width_mu_rel"), "half_width_tau": idn.get("half_width_tau"),
                     "allowance_dM": idn.get("delta"), "eigenvalues_scaled": idn.get("eigenvalues_scaled"),
                     "at_bound": idn.get("at_bound")},
        "boundary": {"mu": bool(val(s, "w:Lu:boundary_mu")), "tau": bool(val(s, "w:Lu:boundary_tau")),
                     "mu_any_realization": r["boundary_any"]["mu"], "tau_any_realization": r["boundary_any"]["tau"]},
        "mark_check": r["mark_check"]["state"],
        "checks": r["checks"],
        "grid": mass_grid(r),
    }
    mv = (doc.get("mass_variants") or {}).get("pairs", {}).get(pid)
    if mv:
        out["robustness"] = mass_variant_summary(mv, val(s, "w:Lu:M_fit"))
    return out


def mass_section(doc: dict) -> dict:
    """The unknown-mass fit of every pair (mass_pair) and tallies of the five reports.  The pairs were selected at
    equal mass and are not claimed to be the closest pairs after the fit."""
    fits = doc.get("mass_fit") or {}
    out = {"pairs": {}, "tallies": {"M_fit": {}, "dM_1": {}, "margin": {}, "stability": {}, "location": {},
                                    "identified": {}, "boundary_mu": {}, "boundary_tau": {}, "boundary_both": {},
                                    "boundary_any": {}, "mark_check": {}, "grid_M_fit": {}, "grid_dM_1": {},
                                    "grid_margin": {}, "label0_on_every_grid_level": {},
                                    "within_one_step_all": {}}}
    T = out["tallies"]
    for pid in fits:
        p = mass_pair(doc, pid)
        out["pairs"][pid] = p
        _count(T["M_fit"], p["minimum"]["M_fit"].get("dec"))
        _count(T["dM_1"], p["minimum"]["dM_1"].get("dec"))
        _count(T["margin"], p["stability"]["margin"].get("dec"))
        _count(T["stability"], p["stability"]["state"])
        _count(T["location"], p["location"]["state"])
        _count(T["identified"], p["location"]["identified"])
        _count(T["boundary_mu"], p["boundary"]["mu"])
        _count(T["boundary_tau"], p["boundary"]["tau"])
        _count(T["boundary_both"], (p["boundary"]["mu"] or p["boundary"]["mu_any_realization"]) and
               (p["boundary"]["tau"] or p["boundary"]["tau_any_realization"]))
        _count(T["boundary_any"], p["boundary"]["mu_any_realization"] or p["boundary"]["tau_any_realization"])
        _count(T["mark_check"], p["mark_check"])
        _count(T["grid_M_fit"], p["minimum"]["M_fit"].get("gs"))
        _count(T["grid_dM_1"], p["minimum"]["dM_1"].get("gs"))
        _count(T["grid_margin"], p["stability"]["margin"].get("gs"))
        _count(T["label0_on_every_grid_level"], p["grid"]["label0_tracked_on_every_level"])
        if "robustness" in p:
            _count(T["within_one_step_all"], p["robustness"]["within_one_step_all"])
    sup = doc.get("mass_support")
    if sup:
        out["support"] = {k: {q: v[q] for q in ("window", "n_samples", "window_end_cap", "supported")}
                          for k, v in sup["settings"].items()}
        out["late_content"] = sup.get("late_content")
    return out


CONTROLLED = {"tau20": "ctl_tau20", "tau50": "ctl_tau50"}


def mass_variant_summary(rows: dict, m_fit: Optional[float]) -> dict:
    """The question variants of one pair (METHOD.md sec. 8) against the production fit, each with its own search: the
    minimum, its change, the location mapped to the production coordinates (the swap fits M_a / M_b with b as the
    reference; the prompt clock bounds the delay at the prompt peak), and whether its optimum is displaced from the
    production optimum by at most one grid step in each coordinate (a displacement, not a test of a basin).  A longer
    delay range is compared with its control on the same shorter window (paired); the control's own change is the
    window's effect.  Descriptive: never added to the uncertainty."""
    per = {}
    for name, v in rows.items():
        if v.get("state") == "UNSUPPORTED":
            per[name] = {"state": "UNSUPPORTED", "reason": v.get("reason")}
            continue
        per[name] = {"M_fit": v["M_fit"], "mu": v["mu_production_coordinates"],
                     "tau": v["tau_production_coordinates"], "boundary_mu": v["boundary_mu"],
                     "boundary_tau": v["boundary_tau"], "M_1": v["M_1"], "n_minima": v["n_minima"],
                     "rel_change": None if not m_fit else v["M_fit"] / m_fit - 1.0,
                     "within_one_step": v.get("within_one_step")}
    for q, c in CONTROLLED.items():
        if q in per and c in per and per[q].get("M_fit") is not None and per[c].get("M_fit") is not None:
            per[q]["vs_control"] = {"dM": per[q]["M_fit"] - per[c]["M_fit"],
                                    "rel": per[q]["M_fit"] / per[c]["M_fit"] - 1.0 if per[c]["M_fit"] else None,
                                    "within_one_step_of_control": abs(math.log(per[q]["mu"] / per[c]["mu"])) <=
                                    math.log(C.MASS_FIT["mu_hi"] / C.MASS_FIT["mu_lo"]) / (C.MASS_FIT["n_mu"] - 1)
                                    and abs(per[q]["tau"] - per[c]["tau"]) <= C.DT}
    qs = {k: x for k, x in per.items() if x.get("M_fit") is not None and k not in CONTROLLED.values()}
    worst = max(qs, key=lambda k: abs(qs[k]["rel_change"])) if qs and m_fit else None
    return {"per_variant": per,
            "M_range": [min(x["M_fit"] for x in qs.values()), max(x["M_fit"] for x in qs.values())] if qs else None,
            "mu_range": [min(x["mu"] for x in qs.values()), max(x["mu"] for x in qs.values())] if qs else None,
            "largest_change": None if worst is None else {"variant": worst, "rel_change": qs[worst]["rel_change"]},
            "within_one_step_all": all(bool(x.get("within_one_step")) for x in qs.values()) if qs else None,
            "displaced": sorted(k for k, x in qs.items() if x.get("within_one_step") is False),
            "unsupported": sorted(k for k, x in per.items() if x.get("state") == "UNSUPPORTED")}


def feature_section(doc: dict, signatures: Optional[dict], order: dict, close: dict) -> dict:
    if signatures is None:
        return {"state": "NOT_ASSESSED", "reason": "signatures.json not available"}
    sig = signatures["entries"]
    pairs = doc["pairs"]
    sel = []
    for eid, row in order["nearest_cross"].items():
        for lab in ("M_tauphi:F", "M_tauphi:L", "M_PA:L"):
            n = row.get(lab)
            if n and n["pair"] not in sel:
                sel.append(n["pair"])
    for lab in ("M_tauphi:F", "M_tauphi:L", "D_SC:F"):
        for r in close[lab]["cross"][:3]:
            if r["pair"] not in sel:
                sel.append(r["pair"])
        fp = close[lab]["family_pairs"].get("GS-WH")
        if fp and fp["pair"] not in sel:
            sel.append(fp["pair"])
    feats = {eid: features.entry_features(e) for eid, e in sig.items() if e.get("usable_for_claims")}
    out = {"needs": features.NEEDS, "entries": {}, "pairs": {}}
    for eid, f in feats.items():
        out["entries"][eid] = {"components": f["components"], "class": f["class"],
                               "dominant_mode": f.get("dominant_mode"),
                               **{k: (None if f.get(k) is None else {"v": f[k]["v"], "u": f[k].get("u")})
                                  for k, _, _ in features.OBSERVABLES if k not in ("class", "x_interface")},
                               "x_interface": f.get("x_interface")}
    for pid in sel:
        p = pairs[pid]
        if p["b"] is None or p["a"] not in feats or p["b"] not in feats:
            continue
        out["pairs"][pid] = features.compare(feats[p["a"]], feats[p["b"]])
    # every GS-WH pair: how close their dominant late components are, one quantity at a time.  A mass rescaling
    # b -> mu (time dilated by mu) divides b's frequencies by mu: mu_freq_match = Re w_b / Re w_a would align the two
    # dominant frequencies, but it leaves the quality factor unchanged.
    dom = []
    for a in [e for e in feats if model_of(e) == "GS"]:
        for b in [e for e in feats if model_of(e) == "WH"]:
            fa, fb = feats[a], feats[b]
            if fa.get("dominant_re") is None or fb.get("dominant_re") is None:
                continue
            ra, rb = fa["dominant_re"]["v"], fb["dominant_re"]["v"]
            qa, qb = fa["dominant_Q"]["v"], fb["dominant_Q"]["v"]
            rows = {r["observable"]: r for r in features.compare(fa, fb)}
            dom.append({"a": a, "b": b, "re": [ra, rb], "im": [fa["dominant_im"]["v"], fb["dominant_im"]["v"]],
                        "Q": [qa, qb], "re_rel_diff": (ra - rb) / (0.5 * (ra + rb)),
                        "Q_rel_diff": (qa - qb) / (0.5 * (qa + qb)), "mu_freq_match": rb / ra,
                        "states": {k: rows[k].get("state") for k in ("dominant_re", "dominant_im", "dominant_Q",
                                                                     "onset_1e-3", "A_res_L")},
                        "onset_diff": rows["onset_1e-3"].get("difference")})
    dom.sort(key=lambda r: abs(r["re_rel_diff"]))
    out["gs_wh_dominant"] = dom
    return out


def residual_section(doc: dict) -> dict:
    """Residual vs residual (diagnostic): where a normalized comparison is defined, and the closest pairs."""
    rp = doc.get("residual_pairs") or {}
    out = {"n_pairs": len(rp), "normalized_defined": {w: sum(1 for p in rp.values() if w in p.get("windows_defined", []))
                                                      for w in C.COMPARE}, "closest": {}}
    for w in ("L", "F"):
        for stat in ("M_tauphi", "D_SC"):
            rows = []
            for pid, p in rp.items():
                c = rec_of(p["stats"], f"w:{w}:{stat}")
                if c is not None:
                    rows.append((float(c["v"]), pid, c))
            rows.sort(key=lambda r: (r[0], r[1]))
            res = []
            for i, (v, pid, c) in enumerate(rows[:6]):
                p = rp[pid]
                row = {"pair": pid, "a": p["a"], "b": p["b"], "v": v, "u": c.get("u"), "dec": c.get("dec"),
                       "same_family": model_of(p["a"]) == model_of(p["b"]), "tau": val(p["stats"], f"w:{w}:tau")}
                if i + 1 < len(rows):
                    row["order_vs_next"] = unc.decide_order(full(rows[i + 1][2]), full(c))
                res.append(row)
            out["closest"][f"{stat}:{w}"] = res
    return out


def evidence_tally(doc: dict) -> dict:
    """How many stored records reached each evidence basis and decision (production pairs), and which records of the
    compared views carry no uncertainty (UNQUANTIFIED: no decision is taken on them)."""
    vw = views()
    keys = {vw[lab] for lab in ORDER_VIEWS}
    basis, dec, rt = {}, {}, {}
    unq = []
    for pid, p in doc["pairs"].items():
        for k, c in p["stats"].items():
            if not isinstance(c, dict):
                continue
            basis[c.get("b")] = basis.get(c.get("b"), 0) + 1
            if "dec" in c or k.split(":")[-1].startswith(("M_", "D_")):
                dec[str(c.get("dec"))] = dec.get(str(c.get("dec")), 0) + 1
            if c.get("rt"):
                rt[c["rt"]] = rt.get(c["rt"], 0) + 1
            if k in keys and c.get("b") == unc.UNQUANTIFIED:
                unq.append({"pair": pid, "key": k, "v": c.get("v")})
    return {"basis": basis, "decisions": dec, "level_by_level": rt, "unquantified_in_compared_views": unq}


def analyse(doc: dict, e0=None, signatures: Optional[dict] = None) -> dict:
    ents = _entries(doc)
    pairs = doc["pairs"]
    order = ordering(pairs, ents)
    close = closest_section(pairs)
    return {
        "views": views(),
        "eco_bh": eco_bh_table(pairs, ents),
        "ordering": order,
        "closest": close,
        "qh_prompt": qh_prompt(pairs, ents, signatures),
        "shift_demo": shift_demo(pairs, ents, doc.get("residual_pairs")),
        "evidence": evidence_tally(doc),
        "residual": residual_section(doc),
        "survival": survival(doc, ents),
        "source_dependence": source_dependence(doc, ents),
        "mass_fit": mass_section(doc),
        "features": feature_section(doc, signatures, order, close),
    }
