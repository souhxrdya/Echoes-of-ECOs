"""The stage-5 computation: every pair, its uncertainty, the method variants, the source controls and the unknown-mass
fit, written as one results file (METHOD.md).  ``python -m eco_distinguish run``."""
from __future__ import annotations

import hashlib
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

from . import __version__
from . import conventions as C
from . import evaluate as ev
from . import inputs as inp_mod
from . import massfit as mf
from . import noise, uncertainty as unc

PKG_DIR = Path(__file__).resolve().parent
STAGE_DIR = PKG_DIR.parent
REPO = STAGE_DIR.parent
RESULTS_DIR = STAGE_DIR / "results"
RESULTS_FILE = RESULTS_DIR / "distinguishability.json"
SIGNATURES_JSON = REPO / "signatures" / "results" / "signatures.json"
METHOD_FILE = STAGE_DIR / "METHOD.md"

# Statistics that carry an uncertainty record; every other statistic is stored as its nominal value (a number).
UNC_WHITE = ("D_SC", "M_SC", "M_tauphi", "M_PA", "D_PA", "tau", "phi", "A", "dtau_PA", "dA_PA")
UNC_WHITE_L = ("M_tauphi20", "M_tauphi50", "tau20", "tau50")       # the free-shift demonstration (L)
UNC_WHITE_PR = ("M_tauphi", "tau", "phi", "A")                       # the prompt anchor
UNC_NOISE = ("D_SC", "M_SC", "M_tauphi", "M_PA")
# Keys whose full uncertainty breakdown (refinement, members, controls, interpolation) is stored.
DETAIL_KEYS = ("w:F:D_SC", "w:L:D_SC", "w:F:M_tauphi", "w:L:M_tauphi", "n60:F:M_tauphi")
# Keys stored for the source controls and for residual pairs.
SOURCE_WHITE = ("D_SC", "M_SC", "M_tauphi", "M_PA", "tau", "phi")
SOURCE_NOISE = ("D_SC", "M_SC", "M_tauphi", "M_PA")
RESIDUAL_WHITE = ("D_SC", "M_SC", "M_tauphi", "tau", "phi", "A", "norm_a", "norm_b", "boundary",
                  "M_tauphi20", "M_tauphi50", "tau20", "tau50", "phi20", "phi50", "A20", "A50", "boundary20",
                  "boundary50", "support50")
RESIDUAL_ALWAYS = ("D_SC", "norm_a", "norm_b")
# Noise-weighted statistics stored without uncertainty (nominal), in F, L and the anchor window PR.
NOISE_NOMINAL = ("tau", "phi", "A", "norm_a", "norm_b", "boundary")
# Statistics kept for every method variant (nominal, fine records): the keys whose orderings are compared.
VAR_COLUMNS = ("w:F:D_SC", "w:F:M_SC", "w:F:M_tauphi", "w:L:D_SC", "w:L:M_tauphi", "w:L:M_PA", "w:P:M_SC",
               "w:R:M_tauphi") + tuple(f"n{m:g}:F:M_tauphi" for m in C.MASSES) + (
               "n60:F:D_SC", "n60:L:M_PA", "n60:L:M_tauphi")


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


# The modules a result depends on (figures, check and the command line do not change a number).
COMPUTE_MODULES = ("__init__.py", "conventions.py", "core.py", "noise.py", "inputs.py", "evaluate.py",
                   "massfit.py", "uncertainty.py", "features.py", "analysis.py", "study.py")


def code_hashes() -> dict:
    out = {n: sha256_bytes((PKG_DIR / n).read_bytes()) for n in COMPUTE_MODULES}
    out["METHOD.md"] = sha256_bytes(METHOD_FILE.read_bytes())
    return out


def _uncertain(key: str) -> bool:
    sp, w, stat = key.split(":")
    if sp == "w":
        if w == "PR":
            return stat in UNC_WHITE_PR
        return stat in UNC_WHITE or (w == "L" and stat in UNC_WHITE_L)
    return w != "PR" and stat in UNC_NOISE


def _stored(key: str) -> bool:
    """Every white statistic is stored; noise-weighted ones with uncertainty, plus a few nominal ones."""
    sp, w, stat = key.split(":")
    if sp == "w" or _uncertain(key):
        return True
    return w in ("F", "L", "PR") and stat in NOISE_NOMINAL + (("M_tauphi",) if w == "PR" else ())


def _source_key(key: str) -> bool:
    sp, w, stat = key.split(":")
    if sp == "w":
        return w in C.COMPARE and stat in SOURCE_WHITE
    return w in ("F", "L") and stat in SOURCE_NOISE


# ------------------------------------------------------------------------------------------------ workers
_W: dict = {}


def _init(payload: bytes):
    import pickle
    import warnings
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    _W.clear()
    _W.update(pickle.loads(payload))
    _W["ctx"] = {}


def _ctx(settings: ev.Settings) -> ev.Context:
    c = _W["ctx"].get(settings)
    if c is None:
        inp = _W["inputs"]
        c = ev.make_context(inp.t, inp.runs["BH"].levels[2], settings, _W.get("curve"))
        _W["ctx"][settings] = c
    return c


def _signals(job: dict):
    E = _W["inputs"].entries
    ka, kb = job["a"], job["b"]
    return getattr(E[ka[1]], ka[0]), getattr(E[kb[1]], kb[0])


def _job_uncertainty(job: dict) -> dict:
    a, b = _signals(job)
    settings = job["settings"]
    ctx = _ctx(settings)
    wins = job.get("windows")
    fn = (lambda x, y, d: ev.evaluate(x, y, d, ctx, wins))
    t0 = time.time()
    real = unc.realizations(a, b, fn)
    recs, detail = {}, {}
    for key, v in real["nominal"].items():
        if _uncertain(key):
            recs[key] = unc.summarize(key, real)
            if key in DETAIL_KEYS:
                detail[key] = {k: recs[key].get(k) for k in (
                    "ref_state", "refinement_term", "sigma_ref", "sigma_paired", "paired_state", "member_sum",
                    "members", "u_interp", "interp_state", "u_controls", "controls_state", "u_other", "levels")}
        else:
            recs[key] = {"v": v}
    return {"id": job["id"], "records": recs, "detail": detail, "runs": real["runs"], "seconds": time.time() - t0,
            "n_evaluations": 3 + 2 * len(real["member"]) + sum(1 for x in real["interp"].values() if x is not None)
            + sum(1 for x in real["controls"].values() if x is not None)}


def _job_nominal(job: dict) -> dict:
    a, b = _signals(job)
    ctx = _ctx(job["settings"])
    d = inp_mod.difference(a, b)
    r = ev.evaluate(a.value(), b.value(), d.value(), ctx)
    return {"id": job["id"], "variant": job["settings"].name, "values": r}


def _job_massfit(job: dict) -> dict:
    """The unknown-mass fit of one pair (METHOD.md sec. 5): the nominal search, every realization and every numerical
    check with the labelled minima tracked (massfit.analyse_pair)."""
    a, b = _signals(job)
    t0 = time.time()
    r = mf.analyse_pair(a, b, _W["inputs"].t, job.get("marks"))
    r["id"] = job["id"]
    r["seconds"] = time.time() - t0
    return r


def _job_mass_nominal(job: dict) -> dict:
    """The unknown-mass fit on the fine records alone, with the comparison-grid levels read from the native records
    (the check's recomputation)."""
    a, b = _signals(job)
    return {"id": job["id"], **mf.nominal_part(a.value(), b.value(), _W["inputs"].t, job.get("marks"),
                                               sources=(a.native(), b.native()))}


def _job_mass_variant(job: dict) -> dict:
    """A question or control variant of the unknown-mass fit on the fine records (METHOD.md sec. 8)."""
    a, b = _signals(job)
    return {"id": job["id"], "variant": job["variant"],
            "row": mf.variant_row(a.value(), b.value(), _W["inputs"].t, job["mass_settings"], job.get("prod"))}


def _run_jobs(fn, jobs: List[dict], payload: bytes, workers: int, label: str) -> List[dict]:
    t0 = time.time()
    out = []
    if workers <= 1:
        _init(payload)
        for i, j in enumerate(jobs):
            out.append(fn(j))
    else:
        with ProcessPoolExecutor(max_workers=workers, initializer=_init, initargs=(payload,)) as pool:
            for r in pool.map(fn, jobs, chunksize=1):
                out.append(r)
    print(f"  {label}: {len(jobs)} jobs in {time.time() - t0:.0f} s", flush=True)
    return out


# ------------------------------------------------------------------------------------------------ pair lists
def pair_jobs(inp: inp_mod.Inputs, settings: ev.Settings, sets=("ECO_BH", "ECO_ECO")) -> List[dict]:
    ents = inp.ordered()
    jobs = []
    if "ECO_BH" in sets:
        for e in ents:
            jobs.append({"id": f"ECO_BH|{e.entry_id}|BH", "set": "ECO_BH", "a": ("T", e.entry_id),
                         "b": ("B", e.entry_id), "settings": settings})
    if "ECO_ECO" in sets:
        for i, ea in enumerate(ents):
            for eb in ents[i + 1:]:
                jobs.append({"id": f"ECO_ECO|{ea.entry_id}|{eb.entry_id}", "set": "ECO_ECO",
                             "a": ("T", ea.entry_id), "b": ("T", eb.entry_id), "settings": settings})
    return jobs


def residual_gate(signatures: dict, eid: str, w: str) -> Optional[bool]:
    try:
        return signatures["entries"][eid]["windows"][w]["resolved_gated"]
    except KeyError:
        return None


def residual_jobs(inp: inp_mod.Inputs, signatures: dict) -> tuple:
    ents = inp.ordered()
    jobs, gates = [], {}
    for i, ea in enumerate(ents):
        for eb in ents[i + 1:]:
            pid = f"RES_RES|{ea.entry_id}|{eb.entry_id}"
            g = {w: (residual_gate(signatures, ea.entry_id, w), residual_gate(signatures, eb.entry_id, w))
                 for w in ("PR",) + C.COMPARE}
            gates[pid] = g
            jobs.append({"id": pid, "set": "RES_RES", "a": ("R", ea.entry_id), "b": ("R", eb.entry_id),
                         "settings": replace(ev.PRODUCTION, name="residual", noise=False), "windows": list(C.COMPARE),
                         "gates": g})
    return jobs, gates


# ------------------------------------------------------------------------------------------------ checks
def preregistration_checks(e0: inp_mod.Inputs, o120: Optional[inp_mod.Inputs]) -> dict:
    """The BH-only checks that fixed the low-frequency conventions (METHOD.md, sec. 6) and the coverage table."""
    dt = float(e0.t[1] - e0.t[0])
    out = {"coverage": {}}
    for m in C.MASSES:
        lo, hi = C.band(m)
        out["coverage"][f"{m:g}"] = {
            "band_hz": [lo, hi], "band_momega": [2 * math.pi * C.T_MSUN * m * lo, 2 * math.pi * C.T_MSUN * m * hi],
            "f_bh_fundamental_hz": C.f_of_momega(0.37367, m), "f_lowest_listed_mode_hz": C.f_of_momega(0.18692, m),
            "f_radiation_cut_hz": C.f_of_momega(C.OMEGA_RAD, m)}
    bh = e0.runs["BH"]
    nz = {"integral_Q_dt_r95": [float(np.sum(x) * dt) for x in bh.levels]}
    if o120 is not None:
        bh2 = o120.runs["BH"]
        r120 = C.areal_radius(120.0)
        nz["integral_Q_dt_r120"] = [float(np.sum(x) * dt) for x in bh2.levels]
        nz["ratio"] = nz["integral_Q_dt_r120"][2] / nz["integral_Q_dt_r95"][2]
        nz["near_zone_prediction_(r95/r120)^2"] = (C.R_OBS / r120) ** 2
        nz["areal_radii"] = [C.R_OBS, r120]
    else:
        nz["integral_Q_dt_r120"] = None
        nz["note"] = "the O120 record needs the raw runs (signatures/runs): not assessed here"
    out["near_zone_integral"] = nz
    return out


# ------------------------------------------------------------------------------------------------ main
def _compact(rec: dict, key: str):
    """The stored form of one record: a bare number for a nominal-only statistic; otherwise v, u (refinement term plus
    the assessed other terms), basis b, the paired levels lv and the refinement term rt when the ladder is not
    CONVERGED (decisions are then taken level by level), the missing terms, and for M_ and D_ statistics the decision
    against zero."""
    if "basis" not in rec:
        return rec["v"]
    out = {"v": rec["v"], "b": rec["basis"]}
    if rec.get("mode") is None or rec.get("u") is None:
        return out
    out["u"] = rec["u"]
    if rec["mode"] != unc.ev3.ESTIMATE:
        out["lv"] = rec.get("levels")
        out["rt"] = rec.get("ref_state")
    miss = [k for k, s_ in (("interp", rec.get("interp_state")), ("controls", rec.get("controls_state")))
            if s_ != "ASSESSED"]
    if miss:
        out["missing"] = miss
    if key.split(":")[-1].startswith(("M_", "D_")):
        out["dec"] = unc.decide_positive(rec)
    return out


def run(workers: int = 1, out_file: Path = RESULTS_FILE, quick: bool = False, allow_incomplete: bool = False) -> dict:
    import pickle
    t_start = time.time()
    print("loading the E0 library through the stage-3 adapter (with the library audit)", flush=True)
    e0 = inp_mod.load_e0(run_library_audit=not quick)
    missing_ctl = sorted({r.rid for r in e0.runs.values() if r.controls_state != "ASSESSED"})
    if missing_ctl and not allow_incomplete:
        raise SystemExit("the systematic control runs are not available for " + ", ".join(missing_ctl) +
                         " (signatures/runs; see the root README).  A complete result needs them; pass "
                         "--allow-incomplete --out <file> to write a REFINEMENT_ONLY result elsewhere.")
    if (missing_ctl or quick) and Path(out_file).resolve() == RESULTS_FILE.resolve():
        raise SystemExit("an incomplete or quick result is never written over the stored results file: pass --out")
    signatures = json.loads(SIGNATURES_JSON.read_text(encoding="utf8"))
    curve = noise.load_curve()
    payload = pickle.dumps({"inputs": e0, "curve": curve})
    results: dict = {}

    # production pairs with uncertainty
    jobs = pair_jobs(e0, ev.PRODUCTION)
    if quick:
        jobs = jobs[:3] + [j for j in jobs if j["set"] == "ECO_ECO"][:2]
    print(f"production pairs ({len(jobs)}) with uncertainty", flush=True)
    prod = _run_jobs(_job_uncertainty, jobs, payload, workers, "production")
    pairs = {}
    for job, r in zip(jobs, prod):
        pairs[job["id"]] = {"set": job["set"], "a": job["a"][1], "b": None if job["set"] == "ECO_BH" else job["b"][1],
                            "stats": {k: _compact(v, k) for k, v in r["records"].items() if _stored(k)},
                            "detail": r["detail"], "runs": sorted(r["runs"]), "n_evaluations": r["n_evaluations"]}
    results["pairs"] = pairs

    # residual-vs-residual diagnostic
    rjobs, gates = residual_jobs(e0, signatures)
    if quick:
        rjobs = rjobs[:2]
    print(f"residual pairs ({len(rjobs)})", flush=True)
    rres = _run_jobs(_job_uncertainty, rjobs, payload, workers, "residual")
    rp = {}
    for job, r in zip(rjobs, rres):
        stats = {}
        for k, v in r["records"].items():
            w, stat = k.split(":")[1], k.split(":")[2]
            if w not in C.COMPARE or stat not in RESIDUAL_WHITE:
                continue
            # D_SC and the norms are always defined; a normalized comparison only where both residuals are resolved
            if stat in RESIDUAL_ALWAYS or all(job["gates"][w][i] is True for i in (0, 1)):
                stats[k] = _compact(v, k)
        rp[job["id"]] = {"set": "RES_RES", "a": job["a"][1], "b": job["b"][1], "gates": job["gates"],
                         "windows_defined": [w for w in C.COMPARE if all(job["gates"][w][i] is True for i in (0, 1))],
                         "stats": stats}
    results["residual_pairs"] = rp

    # method variants (fine records, nominal)
    var = ev.variants()
    vjobs = []
    for name, s in var.items():
        for j in pair_jobs(e0, s):
            vjobs.append(dict(j, id=j["id"]))
    if quick:
        vjobs = [j for j in vjobs if j["id"] in pairs]
    print(f"method variants ({len(var)} x {len(vjobs) // max(len(var), 1)} pairs)", flush=True)
    vres = _run_jobs(_job_nominal, vjobs, payload, workers, "variants")
    cols = _variant_columns()
    vt: Dict[str, dict] = {}
    for r in vres:
        name = r["variant"]
        if name not in vt:
            vt[name] = {"columns": [c for c in cols if c in r["values"]], "values": {}}
        vt[name]["values"][r["id"]] = [_round(r["values"].get(c)) for c in vt[name]["columns"]]
    results["variants"] = {"settings": {k: s.describe() for k, s in var.items()}, "tables": vt}

    # source controls (S3, S5, O120) at the four B0 points
    sc = {}
    o120 = None
    for tag in ("S3", "S5", "O120"):
        try:
            ci = inp_mod.load_source_control(tag)
        except Exception as exc:                      # raw runs missing: recorded, never silently skipped
            sc[tag] = {"state": "NOT_ASSESSED", "reason": f"{type(exc).__name__}: {exc}"}
            continue
        if tag == "O120":
            o120 = ci
        cpay = pickle.dumps({"inputs": ci, "curve": curve})
        cj = pair_jobs(ci, ev.PRODUCTION)
        if quick:
            cj = cj[:2]
        print(f"source control {tag} ({len(cj)} pairs)", flush=True)
        cres = _run_jobs(_job_uncertainty, cj, cpay, workers, tag)
        sc[tag] = {"state": "ASSESSED", "provenance": ci.provenance, "n_ref": None,
                   "pairs": {j["id"]: {"set": j["set"], "a": j["a"][1], "b": None if j["set"] == "ECO_BH" else
                                       j["b"][1], "stats": {k: _compact(v, k) for k, v in r["records"].items()
                                                            if _source_key(k)}}
                             for j, r in zip(cj, cres)}}
        sc[tag]["n_ref"] = ev.make_context(ci.t, ci.runs["BH"].levels[2], replace(ev.PRODUCTION, noise=False)).n_ref
    results["source_controls"] = sc

    # unknown-mass fit (METHOD.md sec. 5), with its uncertainty and its checks
    mjobs = mass_jobs(results, e0)
    if quick:
        mjobs = mjobs[:2]
    print(f"unknown-mass fit ({len(mjobs)} pairs)", flush=True)
    mres = _run_jobs(_job_massfit, mjobs, payload, workers, "mass fit")
    results["mass_fit"] = {j["id"]: mass_entry(j, r) for j, r in zip(mjobs, mres)}
    mvar = mass_question_variants()
    print(f"unknown-mass variants ({len(mvar)} x {len(mjobs)} pairs)", flush=True)
    vjobs_m = mass_variant_jobs(mjobs, mvar, results["mass_fit"])
    vres_m = _run_jobs(_job_mass_variant, vjobs_m, payload, workers, "mass variants")
    results["mass_variants"] = mass_variant_table(vjobs_m, vres_m)
    results["mass_support"] = mass_support(e0)

    # assemble
    ctx = ev.make_context(e0.t, e0.runs["BH"].levels[2], ev.PRODUCTION, curve)
    doc = {
        "version": __version__,
        "protocol": C.as_dict(),
        "production_settings": ev.PRODUCTION.describe(),
        "mass_settings": mass_settings_doc(),
        "code_sha256": code_hashes(),
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "quick": bool(quick),
        "inputs": {
            "library": e0.provenance,
            "signatures_json_sha256": sha256_bytes(SIGNATURES_JSON.read_bytes()),
            "noise_curve": curve.summary(),
            "entries": [{"entry_id": e.entry_id, "model": e.model, "value": e.value, "label": e.label,
                         "block": e.block} for e in e0.ordered()],
            "excluded": e0.excluded,
            "runs": {r.rid: {"order": r.order, "controls_state": r.controls_state, "controls": [n for n, _ in
                     r.controls], "interp": r.interp is not None} for r in e0.runs.values()},
            "checks": e0.checks,
            "n_ref": ctx.n_ref, "n_ref_noise": {f"{m:g}": v for m, v in ctx.n_ref_noise.items()},
            "frames": {w: {"i0": f.i0, "n": f.n, "nf": f.nf, "bounds": list(f.bounds)} for w, f in ctx.frames.items()},
        },
        "checks": preregistration_checks(e0, o120),
        **results,
    }
    doc["elapsed_s"] = time.time() - t_start
    out_file = Path(out_file)
    out_file.parent.mkdir(parents=True, exist_ok=True)
    out_file.write_bytes(dumps(doc).encode("utf8"))          # the computed records first, then the derived findings
    doc = json.loads(out_file.read_text(encoding="utf8"))      # analysis reads exactly what is stored
    from . import analysis
    doc["analysis"] = analysis.analyse(doc, None, signatures)
    out_file.write_bytes(dumps(doc).encode("utf8"))
    print(f"wrote {out_file} ({out_file.stat().st_size / 1e6:.2f} MB) in {doc['elapsed_s']:.0f} s", flush=True)
    return doc


def mass_jobs(results: dict, e0) -> List[dict]:
    """The unknown-mass pairs: each entry against its BH, then each entry's nearest other-family competitor under the
    equal-mass M_tauphi(L; 5 M) (METHOD.md sec. 5)."""
    from . import analysis
    mjobs = []
    for e in e0.ordered():
        mjobs.append({"id": f"ECO_BH|{e.entry_id}|BH", "a": ("T", e.entry_id), "b": ("B", e.entry_id)})
    for pid in analysis.nearest_other_family_pairs(results, e0):
        _, ea, eb = pid.split("|")
        if not any(j["id"] == pid for j in mjobs):
            mjobs.append({"id": pid, "a": ("T", ea), "b": ("T", eb)})
    return mjobs


def mass_question_variants() -> dict:
    """The question and control variants (the numerical ones run inside every pair's record as its checks)."""
    return {k: v for k, v in mf.mass_variants().items() if v.kind != "numerical"}


def mass_settings_doc() -> dict:
    return {"production": mf.MASS_PRODUCTION.describe(), "constants": dict(C.MASS_FIT),
            "checks": {k: mf.mass_variants()[k].describe() for k in mf.CHECKS},
            "variants": {k: v.describe() for k, v in mass_question_variants().items()}}


def mass_variant_jobs(mjobs: List[dict], mvar: dict, fits: Optional[dict] = None) -> List[dict]:
    out = []
    for name, ms in mvar.items():
        for j in mjobs:
            prod = None
            if fits and j["id"] in fits and fits[j["id"]]["labels"]:
                lab = fits[j["id"]]["labels"][0]
                prod = {"mu": lab["mu"], "tau": lab["tau"]}
            out.append({"id": j["id"], "a": j["a"], "b": j["b"], "mass_settings": ms, "variant": name, "prod": prod})
    return out


def mass_variant_table(vjobs: List[dict], vres: List[dict]) -> dict:
    """The stored form of the unknown-mass variants: their settings, and per pair and variant the variant's own fit."""
    out = {"settings": {k: v.describe() for k, v in mass_question_variants().items()}, "pairs": {}}
    for j, r in zip(vjobs, vres):
        out["pairs"].setdefault(j["id"], {})[j["variant"]] = r["row"]
    return out


def mass_entry(job: dict, r: dict) -> dict:
    """The stored form of one unknown-mass fit."""
    kind, ea, eb = job["id"].split("|")
    keep = ("stats", "detail", "labels", "stability", "identifiability", "boundary_any", "location", "mark_check",
            "branches_1", "checks", "grid", "runs", "n_fits", "ell")
    out = {"set": kind, "a": ea, "b": None if eb == "BH" else eb, **{k: r[k] for k in keep}}
    for k, v in r.items():
        if k.startswith("branches_") and k != "branches_1":
            out[k] = v
    if job.get("marks"):
        out["marks"] = dict(job["marks"])
    return out


def last_finite_time(inp: inp_mod.Inputs) -> float:
    """The earliest end, over every array a fit can use (each level, control and interpolation estimate of every run),
    of its leading run of finite samples."""
    t = inp.t
    ends = []
    for r in inp.runs.values():
        arrays = list(r.levels) + [d for _, d in r.controls] + ([r.interp] if r.interp is not None else [])
        for x in arrays:
            x = np.asarray(x, dtype=float)
            bad = np.flatnonzero(~np.isfinite(x[:t.size]))
            ends.append(float(t[bad[0] - 1]) if bad.size else float(t[min(x.size, t.size) - 1]))
    return min(ends)


def mass_support(inp: inp_mod.Inputs) -> dict:
    """The support derivation (METHOD.md sec. 5) and how much late energy each entry keeps inside Lu."""
    out = mf.support_table(inp.t, last_finite_time(inp), mass_question_variants())
    out["late_content"] = {
        e.entry_id: {"R": mf.late_content(e.R.value(), inp.t), "T": mf.late_content(e.T.value(), inp.t)}
        for e in inp.ordered()}
    return out


def reanalyse(path: Path = RESULTS_FILE) -> dict:
    """Recompute the analysis section of a stored results file from its own records (no recomputation of pairs)."""
    from . import analysis
    path = Path(path)
    doc = json.loads(path.read_text(encoding="utf8"))
    doc.pop("analysis", None)
    signatures = json.loads(SIGNATURES_JSON.read_text(encoding="utf8"))
    doc["analysis"] = analysis.analyse(json.loads(dumps(doc)), None, signatures)
    path.write_bytes(dumps(doc).encode("utf8"))
    return doc


def _variant_columns() -> List[str]:
    return list(VAR_COLUMNS)


def _round(x, digits: int = 7):
    return None if x is None or not math.isfinite(x) else float(f"{x:.{digits}g}")


def _clean(x):
    if isinstance(x, dict):
        return {str(k): _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    if isinstance(x, (np.floating,)):
        x = float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    if isinstance(x, float):
        return float(f"{x:.10g}") if math.isfinite(x) else None      # 10 significant digits are stored
    return x


def dumps(doc: dict) -> str:
    return json.dumps(_clean(doc), indent=None, separators=(",", ":"), sort_keys=False) + "\n"
