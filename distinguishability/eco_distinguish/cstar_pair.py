"""Step 4 of RESULTS.md section 14: the pair (GS C*, WH 2.005), with the mass fitted; and the same for the other
targets of eco_distinguish.cstar, the pairs (GS C*(r0), WH r0) for r0 = 2.05, 2.0005 and 2.02 (``cstar-pair
--target r0``, results/cstar_pair-wh<r0>.json; every rule below is the same, with WH r0 and its record in place of
WH 2.005 and C*'s).

At C* the GS dominant late pole has WH 2.005's quality factor within its uncertainty, so after the mass rescaling that
aligns their frequencies the two dominant poles also agree in damping within their uncertainties (an agreement within
uncertainty, not an exact equality of the complex poles).  This module asks whether the pair still separates.

Inputs:
* the E0 record at C* (results/cstar-record), read through stage 3's adapter with the library's own export audit.
  Its control waveforms come from its raw block root, through stage 3's ``controls_root`` hook.
* the frozen library's GS 0.47 and WH 2.005 entries.
* stage 3's signature analysis (eco_signatures.signatures.analyse_entry, unchanged) gives the record's observables
  (results/cstar-record/signature.json).  GS 0.47 and WH 2.005 keep theirs from signatures.json.

The computation is the main study's (eco_distinguish.study), restricted to these three entries:
* every ECO-BH and ECO-ECO pair with its uncertainty;
* the residual pairs;
* the method variants (nominal);
* the unknown-mass fit (METHOD.md sec. 5) for each ECO-ECO pair and each entry against the BH, with its uncertainty;
* the one-observable feature comparisons.
For the three ECO-ECO pairs this module also records (METHOD.md secs. 5, 8, 9):
* the nominal search's grid as a profile (the minimum over tau at every mu node), its distinct minima and the tau
  branches at mu = 1 and at the marks; for (C*, WH 2.005) the (mu, tau) map itself (every second node, 6 digits);
  its lowest minimum must reproduce the stored fit (``mass_profile/fit_reproduced``);
* the free fit, mu = 1 and the frequency-aligning ratio mu_f with its stage-3 uncertainty (mu_f (1 -+ delta)), each
  with tau, phi and M re-optimized on every realization, and the paired differences M_f - M_fit and M_1 - M_f;
* the declared question variants of the fit (fine records, descriptive), and the support table of their windows
  with each entry's late content inside Lu;
* the residual amplitude ratios of the second member over the reference's windows (descriptive, the three paired
  levels), labelled by the alignment they use: equal mass, the dilation alone (tau = 0) at mu_f and at mu*, and the
  fitted alignment (mu*, tau*).  They are diagnostics of windows fixed on the reference's clock, not mass-free.
"""
from __future__ import annotations

import hashlib
import json
import math
import pickle
import time
from pathlib import Path
from typing import Optional

import numpy as np

from . import analysis
from . import conventions as C
from . import core
from . import evaluate as ev
from . import features
from . import inputs as inp_mod
from . import massfit as mf
from . import noise, study
from . import uncertainty as unc
from . import cstar_record as cr
from .cstar import DEFAULT, Target, target_of

PAIR_FILE = study.RESULTS_DIR / "cstar_pair.json"
SIGNATURE_FILE = cr.RECORD_DIR / "signature.json"
GS_047 = "gs-compactness-0.47-E0"
WH = DEFAULT.entry
FROZEN = (GS_047, WH)
# statistics shown in the findings (the main study stores many more; all are in ``pairs``)
TABLE_KEYS = ("w:F:D_SC", "w:F:M_tauphi", "w:P:M_tauphi", "w:R:M_tauphi", "w:L:D_SC", "w:L:M_tauphi",
              "w:L:M_SC", "n60:F:M_tauphi", "n60:L:M_tauphi")
CONSISTENCY_RTOL = 1e-9          # the stored results keep 10 significant digits
REPRODUCE_RTOL = 1e-12           # the profile's refinement of the grid minimum against the stored fit (same code path)


def _compactness(eid: str) -> float:
    return float(eid.split("-")[2])


def pair_file(t: Target = DEFAULT) -> Path:
    return study.RESULTS_DIR / f"cstar_pair{t.slug}.json"


def signature_file(t: Target = DEFAULT) -> Path:
    return cr.record_dir(t) / "signature.json"


def frozen(t: Target = DEFAULT) -> tuple:
    """The frozen library entries of the pair: GS 0.47 and the target."""
    return GS_047, t.entry


def gs_bracket(cid: str, entries) -> str:
    """The stored GS point that brackets C* with GS 0.47: the nearest one on the other side of C*."""
    c, c47 = _compactness(cid), _compactness(GS_047)
    side = [e for e in entries if e.startswith("gs-compactness-") and e != cid
            and (_compactness(e) - c) * (c47 - c) < 0]
    return min(side, key=lambda e: abs(_compactness(e) - c))


def _sha(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _source_sha(path) -> str:
    return hashlib.sha256(Path(path).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def code_hashes() -> dict:
    """LF-normalized sha256 of every module the pair result depends on."""
    names = study.COMPUTE_MODULES + ("cstar_record.py", "cstar_pair.py")
    return {n: _source_sha(study.PKG_DIR / n) for n in names}


def load(run_library_audit: bool = True, controls: bool = True, t: Target = DEFAULT):
    """(Inputs of the three entries, the target's record, the frozen library subset)."""
    from eco_signatures import adapter
    rec_lib = cr.load_record(run_library_audit=run_library_audit, controls=controls, t=t)
    lib = adapter.load_library(run_library_audit=run_library_audit, only=list(frozen(t)))
    recs = list(rec_lib.entries.values()) + [lib.entries[e] for e in frozen(t)]
    prov = {"record_catalogue_sha256": rec_lib.catalogue_sha256, "record_index_sha256": rec_lib.index_sha256,
            "library_catalogue_sha256": lib.catalogue_sha256, "library_index_sha256": lib.index_sha256,
            "library_audit_run": bool(run_library_audit)}
    inp = inp_mod.build(recs, "E0", prov)
    return inp, rec_lib, lib


def record_signature(rec) -> dict:
    """Stage 3's signature record of the C* entry (analyse_entry, unchanged), as JSON."""
    from eco_signatures import signatures as s3
    return json.loads(json.dumps(s3.analyse_entry(rec), default=s3._f))


def _clean(x):
    return json.loads(study.dumps(x))


# ------------------------------------------------------------------------------------------------ mass profile
AMP_WINDOWS = {"PR": C.WINDOWS["PR"], "L": C.WINDOWS["L"], "Lu": C.MASS_FIT["window"]}


def _round6(x) -> list:
    return [float(f"{v:.6g}") if math.isfinite(v) else None for v in np.asarray(x, dtype=float)]


def _every_second(n: int) -> list:
    i = list(range(0, n, 2))
    return i if i[-1] == n - 1 else i + [n - 1]


def _job_profile(job: dict) -> dict:
    """Worker job (fine level): the nominal search with its grid, as the profile min over tau of M at every mu node
    with the tau where it is reached, the distinct minima, the tau branches at mu = 1 and at each mark, and for
    job["map"] the (mu, tau) map on every second node (the domain's edges kept)."""
    a, b = study._signals(job)
    t = study._W["inputs"].t
    f = mf.fit(a.value(), b.value(), t, keep_grid=True)
    G = f["grid"]
    M = np.asarray(G["M"])
    marks = [("1", 1.0)] + list((job.get("marks") or {}).items())
    out = {"id": job["id"], "mu": [float(x) for x in G["mu"]], "M_min_over_tau": [float(x) for x in M.min(axis=1)],
           "tau_at_min": [float(G["tau"][j]) for j in M.argmin(axis=1)],
           "basins": [{q: m[q] for q in ("mu", "tau", "M", "phi", "boundary_mu", "boundary_tau")} for m in f["basins"]],
           "branches": {name: [{q: r[q] for q in ("tau", "M", "phi", "boundary_tau")}
                               for r in mf.row_minima(f["obj"], mu)] for name, mu in marks}}
    if job.get("map"):
        i, j = _every_second(M.shape[0]), _every_second(M.shape[1])
        out["map"] = {"mu": [float(G["mu"][k]) for k in i], "tau": [float(G["tau"][k]) for k in j],
                      "M": [_round6(M[k, j]) for k in i], "note": "every second node of the production grid, 6 digits"}
    return out


def fit_reproduced(profile: dict, fit_labels: list) -> dict:
    """The profile's lowest minimum against the fit's label 0 (the same search on the same records, raw values)."""
    p, f = profile["basins"][0], fit_labels[0]
    rel = {k: _rel(p[k], f[k]) for k in ("mu", "tau", "M", "phi")}
    return {"state": "PASS" if max(rel.values()) <= REPRODUCE_RTOL else "FAIL", "relative_difference": rel,
            "rule": f"relative {REPRODUCE_RTOL:g} (the same search on the same records)"}


def rescaled_amplitudes(inp, a_id: str, b_id: str, alignments: dict) -> dict:
    """A_res_W = max |R| / A_ref over the reference's windows W, for the reference a (on its own clock) and for b read
    on a's clock with each alignment (mu, tau): b's residual peak over W and b's A_ref (the peak of b's BH record over
    stage 3's window PR = [100, 190) M) are both taken over a's windows mapped to b's clock, t -> (t - tau) / mu
    (core.rescaled_window_peak; at mu = 1, tau = 0 exactly stage 3's definitions).  The amplitude scaling (strain
    proportional to M) cancels in the ratio.  The three paired levels.  None where a mapped window leaves b's usable
    support (never extrapolated).  Descriptive."""
    t = inp.t

    def peak(e, levels, w, mu, tau):
        lo, hi, closed = AMP_WINDOWS[w]
        plo, phi_, pcl = C.WINDOWS["PR"]
        try:
            ref = core.rescaled_window_peak(e.B.value(levels), t, (plo - tau, phi_ - tau, pcl), mu)
            return core.rescaled_window_peak(e.R.value(levels), t, (lo - tau, hi - tau, closed), mu) / ref
        except core.SupportError:
            return None

    ea, eb = inp.entries[a_id], inp.entries[b_id]
    runs = unc.pair_runs(ea.R, eb.R) + [r for r in unc.pair_runs(ea.B, eb.B)]
    lv = lambda k: {r.rid: k for r in runs}
    out = {"a": a_id, "b": b_id, "windows": {w: list(x) for w, x in AMP_WINDOWS.items()},
           "alignments": {n: {"mu": m, "tau": x, "kind": kind} for n, (m, x, kind) in alignments.items()},
           "by_window": {}}
    for w in AMP_WINDOWS:
        out["by_window"][w] = {
            "a_levels": [peak(ea, lv(k), w, 1.0, 0.0) for k in (0, 1, 2)],
            "b_levels": {n: [peak(eb, lv(k), w, m, x) for k in (0, 1, 2)] for n, (m, x, _) in alignments.items()}}
    return out


def _rel(a, b) -> float:
    if a == b:
        return 0.0
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return abs(a - b) / max(abs(a), abs(b))
    return float("inf")


def _diff(a, b, path: str, out: list) -> None:
    """Differences beyond CONSISTENCY_RTOL between two stored-form records."""
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out.append(f"{path}/{k}: present on one side only")
            else:
                _diff(a[k], b[k], f"{path}/{k}", out)
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b)):
            _diff(x, y, f"{path}[{i}]", out)
    elif isinstance(a, bool) or isinstance(b, bool) or not (isinstance(a, (int, float)) and isinstance(b, (int, float))):
        if a != b:
            out.append(f"{path}: {a!r} != {b!r}")
    elif _rel(a, b) > CONSISTENCY_RTOL:
        out.append(f"{path}: {a!r} != {b!r}")


def signatures(sig_c: dict, cid: str, t: Target = DEFAULT) -> dict:
    """Stage 3's signature records of the record (sig_c) and of the library entries the findings use: GS 0.47,
    the target and the stored GS point that brackets the matched point with GS 0.47."""
    stored = json.loads(study.SIGNATURES_JSON.read_text(encoding="utf8"))
    keep = frozen(t) + (gs_bracket(cid, stored["entries"]),)
    return {"entries": {cid: sig_c, **{e: stored["entries"][e] for e in keep}}}


def compute(workers: int = 1, run_library_audit: bool = True, verbose: bool = True, t: Target = DEFAULT) -> tuple:
    """(the pair document, the record's stage-3 signature)."""
    say = print if verbose else (lambda *a, **k: None)
    t0 = time.time()
    say(f"loading the {t.name} record and GS 0.47, {t.short} through the stage-3 adapter", flush=True)
    inp, rec_lib, _ = load(run_library_audit, controls=True, t=t)
    (cid, rec), = rec_lib.entries.items()
    missing_ctl = sorted(r.rid for r in inp.runs.values() if r.controls_state != "ASSESSED")
    if missing_ctl:
        raise SystemExit("control waveforms missing for " + ", ".join(missing_ctl) + ": the record's raw block root "
                         f"(distinguishability/runs/cstar{t.slug}, {cr.command(t)}) and stage 3's raw "
                         "runs (signatures/runs) are needed")
    say("stage-3 signature analysis of the record", flush=True)
    sig_c = record_signature(rec)
    sigs = signatures(sig_c, cid, t)
    curve = noise.load_curve()
    payload = pickle.dumps({"inputs": inp, "curve": curve})

    # the main study's computations, restricted to the three entries (study.run)
    jobs = study.pair_jobs(inp, ev.PRODUCTION)
    prod = study._run_jobs(study._job_uncertainty, jobs, payload, workers, "production")
    pairs = {}
    for job, r in zip(jobs, prod):
        pairs[job["id"]] = {"set": job["set"], "a": job["a"][1], "b": None if job["set"] == "ECO_BH" else job["b"][1],
                            "stats": {k: study._compact(v, k) for k, v in r["records"].items() if study._stored(k)},
                            "detail": r["detail"], "runs": sorted(r["runs"]), "n_evaluations": r["n_evaluations"]}
    rjobs, _ = study.residual_jobs(inp, sigs)
    rres = study._run_jobs(study._job_uncertainty, rjobs, payload, workers, "residual")
    rp = {}
    for job, r in zip(rjobs, rres):
        stats = {}
        for k, v in r["records"].items():
            w, stat = k.split(":")[1], k.split(":")[2]
            if w not in study.C.COMPARE or stat not in study.RESIDUAL_WHITE:
                continue
            if stat in study.RESIDUAL_ALWAYS or all(job["gates"][w][i] is True for i in (0, 1)):
                stats[k] = study._compact(v, k)
        rp[job["id"]] = {"set": "RES_RES", "a": job["a"][1], "b": job["b"][1], "gates": job["gates"],
                         "windows_defined": [w for w in study.C.COMPARE
                                             if all(job["gates"][w][i] is True for i in (0, 1))],
                         "stats": stats}
    var = ev.variants()
    vjobs = [dict(j, id=j["id"]) for s in var.values() for j in study.pair_jobs(inp, s)]
    vres = study._run_jobs(study._job_nominal, vjobs, payload, workers, "variants")
    cols = study._variant_columns()
    vt = {}
    for r in vres:
        name = r["variant"]
        if name not in vt:
            vt[name] = {"columns": [c for c in cols if c in r["values"]], "values": {}}
        vt[name]["values"][r["id"]] = [study._round(r["values"].get(c)) for c in vt[name]["columns"]]
    marks = mass_marks(jobs, sigs)
    mjobs = [{"id": j["id"], "a": j["a"], "b": j["b"], "marks": marks.get(j["id"], {}).get("marks")} for j in jobs]
    mres = study._run_jobs(study._job_massfit, mjobs, payload, workers, "mass fit")
    raw = {r["id"]: r for r in mres}
    pjobs = [{"id": j["id"], "a": j["a"], "b": j["b"], "marks": marks[j["id"]]["marks"],
              "map": j["id"] == f"ECO_ECO|{cid}|{t.entry}"} for j in jobs if j["id"] in marks]
    pres = study._run_jobs(_job_profile, pjobs, payload, workers, "mass profile")
    profile = {"what": "the nominal search's grid: min over tau of M at every mu node, the distinct minima, the tau "
                       f"branches at mu = 1 and at the marks; the (mu, tau) map for ({t.name}, {t.short})",
               "pairs": {r["id"]: {k: v for k, v in r.items() if k != "id"} for r in pres}}
    for pid, p in profile["pairs"].items():
        p["fit_reproduced"] = fit_reproduced(p, raw[pid]["labels"])
    mv = study.mass_question_variants()
    vjobs_m = study.mass_variant_jobs(mjobs, mv, {pid: {"labels": r["labels"]} for pid, r in raw.items()})
    vres_m = study._run_jobs(study._job_mass_variant, vjobs_m, payload, workers, "mass variants")
    mvar = study.mass_variant_table(vjobs_m, vres_m)
    amps = {}
    for pid in marks:
        _, ea, eb = pid.split("|")
        w = raw[pid]["labels"][0]
        mu_f = marks[pid]["marks"]["f"]
        amps[pid] = rescaled_amplitudes(inp, ea, eb, {
            "equal_mass": (1.0, 0.0, "equal mass (stage 3's definitions)"),
            "dilation_f": (mu_f, 0.0, "dilation only, at the frequency-aligning ratio mu_f"),
            "dilation_fit": (w["mu"], 0.0, "dilation only, at the fitted mu*"),
            "fitted": (w["mu"], w["tau"], "fitted alignment (mu*, tau*)")})
    feats = {}
    for j in jobs:
        if j["set"] == "ECO_ECO":
            fa, fb = (features.entry_features(sigs["entries"][k[1]]) for k in (j["a"], j["b"]))
            feats[j["id"]] = {"rows": features.compare(fa, fb),
                              "components": {"a": fa["components"], "b": fb["components"]}}
    ctx = ev.make_context(inp.t, inp.runs["BH"].levels[2], ev.PRODUCTION, curve)
    doc = {
        "version": "cstar-pair/2",
        "question": f"RESULTS.md section 14, step 4: does the GS-WH pair still separate at {t.name}, where after the "
                    "mass rescaling that aligns their dominant late frequencies the dominant poles also agree in "
                    "damping within their uncertainties?",
        "entries": {"cstar": cid, "gs_0.47": GS_047, f"wh_{t.key}": t.entry},
        "inputs": {**inp.provenance,
                   "record_build_sha256": _sha(cr.build_file(t)),
                   "record_signature_sha256": None,
                   "signatures_json_sha256": _sha(study.SIGNATURES_JSON),
                   "results_sha256": _sha(study.RESULTS_FILE),
                   "noise_curve": curve.summary(), "n_ref": ctx.n_ref,
                   "runs": {r.rid: {"order": r.order, "controls_state": r.controls_state,
                                    "controls": [n for n, _ in r.controls]} for r in inp.runs.values()},
                   "checks": inp.checks},
        "code_sha256": code_hashes(),
        "production_settings": ev.PRODUCTION.describe(),
        "pairs": pairs, "residual_pairs": rp,
        "variants": {"settings": {k: s.describe() for k, s in var.items()}, "tables": vt},
        "mass_settings": study.mass_settings_doc(),
        "mass_marks": marks,
        "mass_fit": {j["id"]: study.mass_entry(j, r) for j, r in zip(mjobs, mres)},
        "mass_profile": profile,
        "mass_variants": mvar,
        "mass_support": study.mass_support(inp),
        "rescaled_amplitudes": amps,
        "features": feats,
    }
    doc = _clean(doc)
    doc["consistency"] = consistency(doc)
    doc["findings"] = findings(doc, sigs)
    doc["elapsed_s"] = round(time.time() - t0)
    say(f"done in {doc['elapsed_s']} s", flush=True)
    return doc, sig_c


def consistency(doc: dict) -> dict:
    """The recomputed records that the main results also hold must equal them (stored precision)."""
    stored = json.loads(study.RESULTS_FILE.read_text(encoding="utf8"))
    out, worst = {}, []
    for section in ("pairs", "residual_pairs", "mass_fit", "mass_variants"):
        mine = doc[section]["pairs"] if section == "mass_variants" else doc[section]
        theirs = stored[section]["pairs"] if section == "mass_variants" else stored[section]
        for pid, rec in mine.items():
            if pid not in theirs:
                continue
            a, b = dict(rec), dict(theirs[pid])
            for key in ("n_evaluations",):                 # bookkeeping, not a result
                a.pop(key, None)
                b.pop(key, None)
            if section == "mass_fit":                      # the marks are evaluated here only, after the same fit
                a, b = _without_marks(a), _without_marks(b)
            diffs = []
            _diff(a, b, f"{section}/{pid}", diffs)
            out[f"{section}/{pid}"] = diffs
            worst += diffs
    for name, table in doc["variants"]["tables"].items():
        st = stored["variants"]["tables"].get(name)
        for pid, row in table["values"].items():
            if st and pid in st["values"]:
                diffs = []
                _diff(dict(zip(table["columns"], row)), dict(zip(st["columns"], st["values"][pid])),
                      f"variants/{name}/{pid}", diffs)
                out[f"variants/{name}/{pid}"] = diffs
                worst += diffs
    return {"rule": f"equal to the stored main results at relative {CONSISTENCY_RTOL:g} (10 significant digits "
                    "are stored)", "state": "PASS" if out and not worst else "FAIL", "compared": sorted(out),
            "differences": worst}


def _without_marks(rec: dict) -> dict:
    names = set((rec.get("marks") or {}))
    out = {k: v for k, v in rec.items() if k not in ("marks", "mark_check") and
           not (k.startswith("branches_") and k[len("branches_"):] in names)}
    for sec in ("stats", "detail"):
        out[sec] = {k: v for k, v in rec[sec].items() if not any(k.endswith("_" + n) and not k.endswith("_1")
                                                                  for n in names)}
    return out


def _row(rec):
    if rec is None:
        return None
    if isinstance(rec, (int, float)):
        return {"v": rec}
    return {k: rec.get(k) for k in ("v", "u", "b", "dec") if k in rec}


def _mrow(rec):
    """A record with its paired levels when the refinement term is a descriptive spread."""
    r = _row(rec)
    if isinstance(rec, dict) and r is not None:
        r.update({k: rec[k] for k in ("lv", "rt", "missing") if k in rec})
    return r


MARK_WHY = ("the mass ratio mu_f = Re w_b / Re w_a that makes b's dominant late frequency, read on a's clock, equal "
            "to a's (stage 3's measurements, nominal values at full precision); its stage-3 uncertainty is carried by "
            "the values at mu_f (1 -+ delta), delta = u_a / Re w_a + u_b / Re w_b")


def mass_marks(jobs: list, sigs: dict) -> dict:
    """The frequency-aligning mass ratio of each ECO-ECO pair whose two dominant late components stage 3 measured, as
    the marks of the fit: f = mu_f and f_lo, f_hi = mu_f (1 -+ delta)."""
    out = {}
    for j in jobs:
        if j["set"] != "ECO_ECO":
            continue
        dom = _dominant(sigs["entries"][j["a"][1]], sigs["entries"][j["b"][1]])
        if dom is None:
            continue
        mu = dom["mu_freq_match"]
        d = dom["mu_rel_u"]
        marks = {"f": mu} if d is None else {"f": mu, "f_lo": mu * (1.0 - d), "f_hi": mu * (1.0 + d)}
        out[j["id"]] = {"mu_f": mu, "delta": d, "why": MARK_WHY, "orientation": "M_b / M_a = Re w_b / Re w_a",
                        "marks": marks}
    return out


def _dominant(sig_a: dict, sig_b: dict) -> Optional[dict]:
    """The dominant late components of two entries, as stage 3 measured them (analysis.feature_section's
    gs_wh_dominant row): mu_freq_match = Re w_b / Re w_a is the mass ratio M_b / M_a at which b, read on a's clock as
    b(t / mu), has a's dominant frequency."""
    fa, fb = features.entry_features(sig_a), features.entry_features(sig_b)
    if fa.get("dominant_re") is None or fb.get("dominant_re") is None:
        return None
    ra, rb = fa["dominant_re"]["v"], fb["dominant_re"]["v"]
    qa, qb = fa["dominant_Q"]["v"], fb["dominant_Q"]["v"]
    rows = {r["observable"]: r for r in features.compare(fa, fb)}
    ua, ub = fa["dominant_re"].get("u"), fb["dominant_re"].get("u")
    return {"re": [ra, rb], "im": [fa["dominant_im"]["v"], fb["dominant_im"]["v"]], "Q": [qa, qb],
            "re_u": [ua, ub],
            "re_rel_diff": (ra - rb) / (0.5 * (ra + rb)), "Q_rel_diff": (qa - qb) / (0.5 * (qa + qb)),
            "mu_freq_match": rb / ra,
            "mu_rel_u": None if ua is None or ub is None else ua / ra + ub / rb,
            "rows": {k: {q: rows[k].get(q) for q in ("a", "b", "u_a", "u_b", "difference", "state")}
                     for k in ("dominant_re", "dominant_im", "dominant_Q")}}


def side_by_side(doc: dict, pid: str) -> dict:
    """mu = 1, the frequency-aligning ratio mu_f (and mu_f (1 -+ delta)) and the free fit of one pair, on the same window,
    convention, support and optimization, each with its uncertainty record, the tau branches and the boundary flags."""
    r = doc["mass_fit"][pid]
    s = r["stats"]
    rec = lambda k: analysis._rec(s, f"w:Lu:{k}")
    m1 = analysis.val(s, "w:Lu:M_1")
    out = {"mu_1": {"mu": 1.0, "M": rec("M_1"), "tau": rec("tau_1"), "phi": rec("phi_1"),
                    "boundary_tau": analysis.val(s, "w:Lu:boundary_tau_1"), "branches": r.get("branches_1")},
           "fit": {"mu": rec("mu"), "M": rec("M_fit"), "tau": rec("tau"), "phi": rec("phi"), "A": rec("A"),
                   "boundary_mu": analysis.val(s, "w:Lu:boundary_mu"),
                   "boundary_tau": analysis.val(s, "w:Lu:boundary_tau"),
                   "competitors": [{q: l.get(q) for q in ("label", "mu", "tau", "M", "gap", "not_matched")}
                                   for l in r["labels"][1:4]],
                   "stability": r["stability"]["state"], "identified": r["identifiability"].get("identified"),
                   "location": (r.get("location") or {}).get("state")},
           "reduction_fit_vs_mu_1": {"dM_1": rec("dM_1"), "relative": None if not m1 else
                                     analysis.val(s, "w:Lu:dM_1") / m1}}
    for name in (r.get("marks") or {}):
        mu = r["marks"][name]
        mf_ = analysis.val(s, f"w:Lu:M_{name}")
        out[f"mu_{name}"] = {"mu": mu, "M": rec(f"M_{name}"), "tau": rec(f"tau_{name}"), "phi": rec(f"phi_{name}"),
                             "boundary_tau": analysis.val(s, f"w:Lu:boundary_tau_{name}"),
                             "branches": r.get(f"branches_{name}"),
                             "change_from_mu_1": {"d1M": rec(f"d1M_{name}"),
                                                  "relative": None if not m1 or mf_ is None else (m1 - mf_) / m1},
                             "above_fit": rec(f"dM_{name}")}
    out["mark_check"] = r["mark_check"]
    return out


def pair_id(pairs: dict, x: str, y: str) -> str:
    """The stored id of the ECO-ECO pair of the entries x and y.  The main study orders each pair by model, then by
    parameter (inputs.Inputs.ordered), and its first member a is the fit's reference: for (GS C*, GS 0.47) that
    member depends on where C* lies."""
    for pid in (f"ECO_ECO|{x}|{y}", f"ECO_ECO|{y}|{x}"):
        if pid in pairs:
            return pid
    raise KeyError(f"no stored pair of {x} and {y}")


def gs_pair_label(pid: str, cid: str, name: str = DEFAULT.name) -> str:
    """The label of the pair (GS C*, GS 0.47), its reference member first (C* is ``name``)."""
    return f"GS {name} vs GS 0.47" if pid.split("|")[1] == cid else f"GS 0.47 vs GS {name}"


def findings(doc: dict, sigs: dict) -> dict:
    """What the pair records say, read with the main study's own decisions (no new threshold)."""
    stored = json.loads(study.RESULTS_FILE.read_text(encoding="utf8"))
    t = target_of(doc)
    wh, main, at47 = t.entry, f"GS {t.name} vs {t.short}", f"GS 0.47 vs {t.short}"
    cid = doc["entries"]["cstar"]
    cg = pair_id(doc["pairs"], cid, GS_047)
    cg_label = gs_pair_label(cg, cid, t.name)
    gb = gs_bracket(cid, sigs["entries"])
    gb_label = f"{analysis.short(gb)} vs {t.short}"
    ids = {main: f"ECO_ECO|{cid}|{wh}",
           at47: f"ECO_ECO|{GS_047}|{wh}",
           f"{gb_label} (stored)": f"ECO_ECO|{gb}|{wh}",
           cg_label: cg}
    table = {}
    for label, pid in ids.items():
        rec = doc["pairs"].get(pid) or stored["pairs"].get(pid)
        table[label] = {k: _row(rec["stats"].get(k)) for k in TABLE_KEYS}
    mass = {}
    for pid in doc["mass_fit"]:
        _, ea, eb = pid.split("|")
        mass[f"{analysis.short(ea)} vs {analysis.short(eb)}"] = analysis.mass_pair(doc, pid)
    sbs = {label: side_by_side(doc, ids[label]) for label in (main, at47, cg_label) if ids[label] in doc["mass_fit"]}
    pid = ids[main]
    rec = doc["pairs"][pid]["stats"]
    resolved = sorted(k for k, v in rec.items() if isinstance(v, dict) and v.get("dec") == "RESOLVED")
    unresolved = sorted(k for k, v in rec.items() if isinstance(v, dict) and v.get("dec") in
                        ("UNRESOLVED", "LEVEL_DEPENDENT", "NOT_DECISIVE"))
    rows = doc["features"][pid]["rows"]
    tally = {}
    for r in rows:
        tally.setdefault(r["state"], []).append(r["observable"])
    comps = doc["features"][pid]["components"]
    dominant = {}
    for label, a in ((main, cid), (at47, GS_047), (gb_label, gb)):
        dominant[label] = _dominant(sigs["entries"][a], sigs["entries"][wh])
    _, ga, gb = cg.split("|")
    dominant[cg_label] = _dominant(sigs["entries"][ga], sigs["entries"][gb])
    profile, amplitudes = {}, {}
    for label in (main, at47, cg_label):
        p = doc["mass_profile"]["pairs"].get(ids[label])
        if p is None:
            continue
        profile[label] = {"n_minima": len(p["basins"]), "lowest": p["basins"][0],
                          "profile_M_range": [min(p["M_min_over_tau"]), max(p["M_min_over_tau"])],
                          "fit_reproduced": p["fit_reproduced"]["state"]}
        am = doc["rescaled_amplitudes"][ids[label]]
        amplitudes[label] = {"alignments": am["alignments"],
                             "by_window": {w: {"a": r["a_levels"][2], **{n: v[2] for n, v in r["b_levels"].items()}}
                                           for w, r in am["by_window"].items()}}
    return {"pair_statistics": table, "mass_fit": mass, "side_by_side": sbs, "dominant_late_component": dominant,
            "mass_profile": profile, "rescaled_amplitudes": amplitudes,
            "cstar_pair_decisions": {"RESOLVED": resolved, "not_resolved": unresolved,
                                     "rule": "dec of the main study: RESOLVED when the statistic exceeds K_SIG x its "
                                             "decision uncertainty on every level used, with a COMPLETE record"},
            "cstar_pair_features": {"rows": rows, "by_state": tally},
            "late_components": {f"GS {t.name}": comps["a"], t.short: comps["b"]},
            "record_state": {"state": sigs["entries"][cid].get("state"),
                             "usable_for_claims": sigs["entries"][cid].get("usable_for_claims"),
                             "controls": (sigs["entries"][cid].get("controls_provenance") or {}).get("state")}}


def write(workers: int = 1, run_library_audit: bool = True, out_file: Optional[Path] = None,
          t: Target = DEFAULT) -> dict:
    doc, sig_c = compute(workers, run_library_audit, t=t)
    sig_file = signature_file(t)
    cr._write_json(sig_file, sig_c)
    doc["inputs"]["record_signature_sha256"] = _sha(sig_file)
    out_file = cr.writable(out_file or pair_file(t))
    out_file.write_bytes(study.dumps(doc).encode("utf8"))
    print(f"wrote {out_file} and {sig_file}", flush=True)
    return doc
