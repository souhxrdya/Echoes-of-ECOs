"""Which WH pole dominates the late response between the sampled throats (RESULTS.md section 14, "The dominant pole
between the sampled throats"; fig13).

Stage 3 finds the dominant late component of the four WH entries at WH-even-4 (r0/M = 2.0005), WH-even-2 (2.005) and
WH-odd-1 (2.02, 2.05), and the parity test (parity.py, results/parity.json) finds WH-odd-1 the only WH pole within
parity.TAU of the GS-axial-0 pole with its Q at equal mass.  Whether the dominant frequencies of a WH response and of
its matched GS pole nearly coincide at a throat therefore turns on which pole dominates there, which needs a record.
This module reads the library's E0 records at seven throats between the sampled ones (made by whrecord.py) and names
their dominant components.

Rule, declared on 2026-12-19 before any record at a new throat was made:

* Throats.  Seven points of the parity test's grid, x = r0/M - 2 = 5e-5 * 10^(k/10), inside the library's WH interval
  and between its sampled throats: k = 13, 16, 18 (between 2.0005 and 2.005), 22, 24, 25 (between 2.005 and 2.02)
  and 28 (between 2.02 and 2.05), with r0/M as results/parity.json writes it (whrecord.THROATS).
* Records.  At each, the library's E0 record of the WH point, made with the library's own code as the C* records are
  for GS, and its stage-3 signature (whrecord.py, which lists the steps and their deviations from the library's
  pipeline).  A record supports a result only if its library state is ACCEPTED_V1 and stage 3's adapter loads it as
  usable for claims.
* Validation, before any new throat is run: the same chain on block B1's own WH and BH archives must reproduce WH
  2.0005 (whrecord.validate: the archives' identity, the library's own assembly on the complete block, the published
  entry under the library's comparison rule, and the stored stage-3 record's stable components).  If any part fails,
  no new throat is run.  The first validation failed on the version of the WH model definition in the entry's
  identity; the assembly was corrected and validated again before any throat ran (whrecord.py, "Change").
* Dominant component.  Of the stable late components of stage 3's ringing analysis (analyse_entry, with its root
  checks bounded since the Amendment below), the one with the largest starting amplitude |a(190 M)| / A_ref that is
  not BH-QNM-like (features.dominant_component, as for the four targets); the runner-up is the next in that order.
* Its pole.  Only a component that stage 3 finds a cavity pole (cavity_pole True) is named: its verified mode (a
  CONSISTENT match with one of the library's WH rows at r0) or, unlisted, its root check's CONFIRMED_POLE root, named
  by the parity test's pole at the same r0 within parity.SAME_ROOT of it.  Any other component is UNNAMED; its nearest
  parity pole is given for orientation only.
* Margin.  Whether the dominant component's |a(190)| exceeds the runner-up's is decided with stage 3's rule
  (eco_signatures.evidence.decide) on their difference, with the uncertainty terms of |a(190)| that stage 3 uses
  (classify._amp_terms: the refinement ladders of Re and Im a(190), and the method, control and interpolation terms,
  of both components, summed) and stage 3's significance factor rules.K_SIG = 3: DECIDED if the difference exceeds
  K_SIG times its uncertainty (on every refinement level, with the other terms alone, when a ladder is
  NON_ASYMPTOTIC), NOT_DECIDED if not, LEVEL_DEPENDENT if the decision changes with resolution, UNDETERMINED if a
  term is unknown (never zero).
* Reading.  At each throat the dominant pole, its delta at equal mass from results/parity.json and whether
  |delta| < parity.TAU; with the four sampled throats (their stored stage-3 records, read the same way) the sequence of
  dominant poles from 2.0005 to 2.05.  Descriptive: no further threshold.

Amendment, made on 2026-12-19 after the records at the six other throats had been made and read.  At k = 16 stage 3's
analysis did not finish: one root check's search ran away from its component (whrecord.py, "Amendment").  Every
record's signature, and the validation's, is now computed with each root-check search bounded at |M omega| =
whrecord.ROOT_SEARCH_BOUND = 10.  A stopped search (SEARCH_STOPPED) decides nothing, so its component is not named:
the bound can only withhold a name.  The validation and the seven records were made again with it.
"""
from __future__ import annotations

import subprocess
import sys
import time
from pathlib import Path

from . import __version__
from . import cstar_record as cr
from . import features, parity
from . import whrecord as wr
from .cstar import quality

OUT_FILE = cr.STAGE_DIR / "results" / "dominance.json"
PARALLEL_PER_THROAT = 2                              # runner workers per throat; throats run side by side


def inputs() -> dict:
    out = {"dominance_py_sha256_lf": cr._source_sha256(Path(__file__)),
           **wr.validation_inputs(),
           "parity_json_sha256": cr._sha256(parity.OUT_FILE),
           "validation_sha256": cr._sha256(wr.VALIDATION_FILE)}
    for _, r0 in wr.throats():
        rd = wr.record_dir(r0)
        out[f"{rd.name}/build.json_sha256"] = cr._sha256(rd / "build.json")
        out[f"{rd.name}/signature.json_sha256"] = cr._sha256(rd / "signature.json")
    return out


# ------------------------------------------------------------------------------------------------ reading
def _library_rows(entry: dict) -> dict:
    return {r["branch_id"]: complex(*r["omega"]) for r in (entry.get("modes") or {}).get("rows") or []}


def name_of(c: dict, poles_here: list, rows: dict) -> dict:
    """The pole a stable component is (name, how it was found), or why it is not named; with its nearest parity pole
    for orientation."""
    w = complex(*c["omega"])
    near = min(poles_here, key=lambda p: abs(complex(*p["omega"]) - w), default=None)
    out = {"omega": [w.real, w.imag], "Q": quality(w), "amplitude": c.get("amplitude_at_start_over_A_ref"),
           **wr.states(c), "name": None, "how": None,
           "nearest_parity_pole": None if near is None else near["name"],
           "nearest_distance": None if near is None else abs(complex(*near["omega"]) - w)}
    rcs = (c.get("root_check") or {}).get("state")
    pole, how = None, f"not a confirmed cavity pole (cavity_pole {c.get('cavity_pole')}" + \
        (f"; root check {rcs})" if rcs else ")")
    if c.get("cavity_pole") is True:
        vm, rc = c.get("verified_mode"), c.get("root_check") or {}
        if vm and vm in rows:
            pole, how = rows[vm], f"verified mode {vm.split('@')[0]}"
        elif rc.get("state") == "CONFIRMED_POLE":
            pole, how = complex(*rc["root"]), "root check CONFIRMED_POLE"
        else:
            how = "a cavity pole without a library row or a confirmed root here"
    if pole is not None:
        hit = [p for p in poles_here if abs(complex(*p["omega"]) - pole) <= parity.SAME_ROOT]
        if len(hit) == 1:
            out.update(name=hit[0]["name"], pole_omega=[pole.real, pole.imag],
                       distance_to_parity_pole=abs(complex(*hit[0]["omega"]) - pole))
        else:
            how += f"; {len(hit)} parity poles within {parity.SAME_ROOT:g} of it"
    out["how"] = how
    return out


def margin(a: dict, b) -> dict:
    """Stage 3's decision on |a(190)| of the dominant component minus the runner-up's (see Margin)."""
    from eco_signatures import classify as cl, evidence as ev, rules
    if b is None:
        return {"state": "NO_RUNNER_UP"}
    (ar, ai), ao = cl._amp_terms(a)
    (br, bi), bo = cl._amp_terms(b)
    q = a["amplitude_at_start_over_A_ref"] - b["amplitude_at_start_over_A_ref"]
    lv = [ev.ladder_levels(x) for x in (ar, ai, br, bi)]
    q_levels = None if any(v is None for v in lv) else \
        [abs(complex(lv[0][i], lv[1][i])) - abs(complex(lv[2][i], lv[3][i])) for i in range(3)]
    k = rules.K_SIG
    d = ev.decide(lambda x, u: "DECIDED" if x > k * u else "NOT_DECIDED", q, ev.combine(*ao, *bo),
                  (ar, ai, br, bi), q_levels)
    return {"state": d["state"] or "UNDETERMINED", "k_sig": k, "refinement_mode": d["refinement_mode"], "difference": q,
            "uncertainty": d["uncertainty"], "q_levels": d["q_levels"], "level_states": d["level_states"],
            "other_terms": {"dominant": ao, "runner_up": bo}}


def read_throat(sig: dict, r0: float, catalogue_entry: dict, par: dict) -> dict:
    """The dominant component of one record, its pole and delta, the runner-up and the margin."""
    poles_here = [p for p in par["poles"] if p["r0_over_M"] == r0]
    rows = _library_rows(catalogue_entry)
    comps = wr.components(sig)
    named = [name_of(c, poles_here, rows) for c in comps]
    cand = sorted((i for i, c in enumerate(comps) if not c.get("bh_qnm_like")),        # features' own order
                  key=lambda i: -abs(features._num(comps[i].get("amplitude_at_start_over_A_ref")) or 0.0))
    dom = features.dominant_component(sig)
    if (dom is None) != (not cand) or (dom is not None and dom is not comps[cand[0]]):
        raise RuntimeError(f"r0/M = {r0}: the order of the components disagrees with features.dominant_component")
    out = {"r0_over_M": r0, "components": named, "dominant": None, "runner_up": None, "margin": None}
    if not cand:
        return out
    first = named[cand[0]]
    pole = next((p for p in poles_here if p["name"] == first["name"]), None) if first["name"] else None
    m = (pole or {}).get("match") or {}
    out["dominant"] = {**first, "index": cand[0], "delta": m.get("delta"),
                       "near": None if m.get("delta") is None else abs(m["delta"]) < parity.TAU,
                       "matched": bool(m), "pole_Q": None if pole is None else pole["Q"]}
    if len(cand) > 1:
        second = named[cand[1]]
        out["runner_up"] = {**second, "index": cand[1], "amplitude_ratio": second["amplitude"] / first["amplitude"]}
    out["margin"] = margin(comps[cand[0]], comps[cand[1]] if len(cand) > 1 else None)
    return out


def read_all(par: dict = None) -> list:
    """The reading at the four sampled throats (stored stage-3 records) and at the seven new ones (their records)."""
    par = par or cr._read(parity.OUT_FILE)
    lib_entries = {e["entry_id"]: e for e in cr._read(cr.LIBRARY_RESULTS / "catalogue.json")["entries"]}
    rows = []
    for r0 in parity.CENSUS_RADII:
        eid = f"wh-r0_over_M-{r0:.6g}-E0"
        sig = wr.stored_signature(eid)
        rows.append({"source": "stored stage-3 record (signatures/results/signatures.json)", "entry_id": eid,
                     "k": None, "library_state": sig["state"], "usable_for_claims": sig["usable_for_claims"],
                     "searches_stopped": wr.stopped_searches(sig), **read_throat(sig, r0, lib_entries[eid], par)})
    for k, r0 in wr.throats():
        rd = wr.record_dir(r0)
        b, sig = cr._read(rd / "build.json"), cr._read(rd / "signature.json")
        if (sig["entry_id"], sig["state"]) != (b["entry_id"], b["state"]):
            raise RuntimeError(f"{rd.name}: the signature and the build disagree on the entry or its state")
        stopped = wr.stopped_searches(sig)
        if stopped != b["stage3_analysis"]["searches_stopped"]:
            raise RuntimeError(f"{rd.name}: the signature and the build disagree on the stopped root-check searches")
        rows.append({"source": f"record made here (results/dominance/{rd.name})", "entry_id": sig["entry_id"],
                     "k": k, "library_state": sig["state"], "usable_for_claims": sig["usable_for_claims"],
                     "searches_stopped": stopped,
                     **read_throat(sig, r0, cr._read(rd / "catalogue.json")["entries"][0], par)})
    return sorted(rows, key=lambda r: r["r0_over_M"])


def summary(rows: list) -> dict:
    name = lambda r: (r["dominant"]["name"] or "UNNAMED") if r["dominant"] else "NO_COMPONENT"
    seq = [{"r0_over_M": r["r0_over_M"], "dominant": name(r),
            "margin": (r["margin"] or {}).get("state"), "near": (r["dominant"] or {}).get("near"),
            "supports_a_result": r["library_state"] == "ACCEPTED_V1" and r["usable_for_claims"] is True}
           for r in rows]
    return {"sequence": seq,
            "dominant_counts": {n: sum(str(s["dominant"]) == n for s in seq) for n in sorted({str(s["dominant"])
                                                                                               for s in seq})},
            "near_at": [s["r0_over_M"] for s in seq if s["near"]],
            "margin_states": {m: sum(str(s["margin"]) == m for s in seq) for m in sorted({str(s["margin"])
                                                                                          for s in seq})},
            "root_searches_stopped": [{"r0_over_M": r["r0_over_M"], **s} for r in rows for s in r["searches_stopped"]]}


# ------------------------------------------------------------------------------------------------ the study
NEEDS_B1 = ("the validation needs block B1's archives in signatures/runs/E0-B1, stage 3's copy of the library's B1 "
            "run (python -m eco_signatures runs make --only E0-B1)")


def b1_available() -> bool:
    return (cr.B1_RERUN / "plan.json").exists() and (cr.B1_RERUN / "COPIED_FROM.json").exists()


def stored_validation():
    """The stored validation if it passed with the current code and inputs, else None."""
    if not (b1_available() and wr.VALIDATION_FILE.exists()):
        return None
    val = cr._read(wr.VALIDATION_FILE)
    return val if val["state"] == "PASS" and val["inputs"] == wr.validation_inputs() else None


def require_validation() -> dict:
    """No record at a new throat without a passed validation by the current code (the rule's Validation)."""
    if not b1_available():
        raise RuntimeError(NEEDS_B1)
    val = stored_validation()
    if val is None:
        raise RuntimeError("no passed validation by the current code: run python -m eco_distinguish dominance "
                           "--validate first")
    return val


def make_records(workers: int = 8, budget: float = 14400., verbose: bool = True) -> dict:
    """The validation (unless a stored PASS with the current inputs exists), then the seven records, side by side in
    separate processes with PARALLEL_PER_THROAT runner workers each (a record with its build file and the current
    inputs is kept)."""
    say = (lambda *a: print(*a, flush=True)) if verbose else (lambda *a: None)
    t0 = time.time()
    if not b1_available():
        raise RuntimeError(NEEDS_B1)
    val = stored_validation() or wr.validate(workers, verbose)
    if val["state"] != "PASS":
        raise RuntimeError("the validation failed: no new throat is run (results/dominance/validation-wh2.0005.json)")
    todo = [k for k, r0 in wr.throats() if not (wr.record_dir(r0) / "build.json").exists()
            or cr._read(wr.record_dir(r0) / "build.json")["inputs"] != wr.inputs()]
    side_by_side = max(1, workers // PARALLEL_PER_THROAT)
    wr.RUNS.mkdir(parents=True, exist_ok=True)
    procs, failed = [], []
    try:
        while todo or procs:
            while todo and len(procs) < side_by_side:
                k = todo.pop(0)
                log = cr.writable(wr.RUNS / f"{wr.block(k)}.log")
                fh = open(log, "a", encoding="utf8")
                say(f"  throat k = {k}: started ({time.time() - t0:.0f} s; log {log})")
                procs.append((k, fh, log, subprocess.Popen(
                    [sys.executable, "-m", "eco_distinguish", "dominance", "--throat", str(k),
                     "--workers", str(PARALLEL_PER_THROAT), "--budget", str(budget)],
                    cwd=cr.STAGE_DIR, stdout=fh, stderr=subprocess.STDOUT)))
            time.sleep(5)
            for item in list(procs):
                k, fh, log, p = item
                if p.poll() is None:
                    continue
                fh.close()
                procs.remove(item)
                say(f"  throat k = {k}: exit code {p.returncode} ({time.time() - t0:.0f} s)")
                if p.returncode != 0:
                    failed.append(f"k = {k} (see {log})")
    finally:
        for k, fh, log, p in procs:
            p.terminate()
            fh.close()
    if failed:
        raise RuntimeError("throats without a record: " + "; ".join(failed) + "; run the same command again")
    return val


def compute(workers: int = 8, budget: float = 14400., verbose: bool = True) -> dict:
    t0 = time.time()
    val = make_records(workers, budget, verbose)
    rows = read_all()
    return {"what": "which WH pole dominates the late E0 response at seven throats between the four sampled ones, "
                    "from records made with the library's own code and read with stage 3's analysis (RESULTS.md "
                    "section 14)",
            "version": __version__,
            "computed_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "inputs": inputs(),
            "rule": {"declared": "2026-12-19, before any record at a new throat was made (module docstring; "
                                 "RESULTS.md section 14)",
                     "amended": "2026-12-19, after the records at six throats had been made and read: every "
                                "root-check search bounded at |M omega| = %g; a stopped search decides nothing "
                                "(whrecord.py and the module docstring, Amendment)" % wr.ROOT_SEARCH_BOUND,
                     "stage3_analysis": wr.STAGE3_ANALYSIS,
                     "throats_k": list(wr.GRID_K), "throats_r0_over_M": [r0 for _, r0 in wr.throats()],
                     "dominant": "features.dominant_component: the largest |a(190)| / A_ref among the stable "
                                 "components that are not BH-QNM-like",
                     "named": "cavity_pole True: verified mode or root check CONFIRMED_POLE, named by the parity "
                              "test's pole within %g" % parity.SAME_ROOT,
                     "margin": "eco_signatures.evidence.decide on |a(190)| of the dominant minus the runner-up, with "
                               "classify._amp_terms of both",
                     "near": "|delta| < %g (parity.TAU)" % parity.TAU,
                     "supports_a_result": "library state ACCEPTED_V1 and usable for claims"},
            "validation": {"file": wr.VALIDATION_FILE.name, "state": val["state"],
                           "parts": {k: val[k]["state"] for k in ("archives", "mirror", "reproduction", "stage3")}},
            "throats": rows,
            "summary": summary(rows),
            "not_done": ["other experiments (source width, observer position) at the new throats",
                         "throats outside the library's WH interval [2.0005, 2.05]",
                         "GS records at the matched points of the new throats"],
            "wall_seconds": time.time() - t0}


def write(workers: int = 8, budget: float = 14400.) -> dict:
    doc = compute(workers, budget)
    cr._write_json(OUT_FILE, doc)
    print(f"wrote {OUT_FILE}", flush=True)
    return doc


def reread() -> dict:
    """The reading and its summary recomputed from the stored records (no raw runs): what check compares with."""
    rows = read_all()
    return {"throats": rows, "summary": summary(rows)}
