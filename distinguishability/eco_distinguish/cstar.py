"""C*: the GS compactness at which the dominant GS pole has the quality factor of WH 2.005's dominant late component.

Steps 1 and 2 of the follow-up in RESULTS.md section 14: a pole calculation, with no time evolution and no library
entry.  ``python -m eco_distinguish cstar`` writes ``results/cstar.json``; ``python -m eco_distinguish check``
recomputes it and compares.

Method
* The pole is the frozen library's own.  eco_library.modes, imported read-only, supplies the GS residual (the regular
  de Sitter interior against the outgoing complex-contour exterior, at the shell), its root solver, tolerance and
  search region, its continuation routine, and the GS-axial-0 seed of the frozen baseline at M/a = 0.47.  The library
  continues this seed to M/a = 0.44 in steps of 0.005; that path labels GS 0.44's dominant late component.
* The seed is continued from 0.47 to 0.465 in steps of 0.0005, ten times finer than the library's path.  Each root is
  re-solved from the previous one and kept only if the library's solver accepts it (residual tolerance, search
  region).  The finer track must meet the root of the library's own first step, 0.47 -> 0.465.
* Branch identity.  Around the tracked root at 0.47, at C* and at 0.465, the zeros of the Wronskian inside a circle of
  radius 0.02 are counted with the argument principle.  The library's residual is the Wronskian times a positive
  normalisation, so it has the Wronskian's phase.  A count of 1 means that no other root comes within 0.02, more than
  ten times the largest step of the track.
* The target Q_T is the stage-3 quality factor of WH 2.005's dominant late component, with its stage-3 uncertainty
  u_T (signatures.json, read as stage 5 reads it).  C* solves Q_GS(C) = Q_T on the bracketing step of the track with
  Brent's method.  Each Q there comes from a root re-solved from the linear prediction between the bracket's roots.
  C*(Q_T - u_T) and C*(Q_T + u_T) give the interval; C* for the library's own WH-even-2 pole at r0 = 2.005 is a
  cross-check.
* At C* the file records the root, its residual, its spread under the library's numerical-setting variants
  (sigma_num), dQ/dC, the shell radius a/M = 1/C*, and the mass ratio that matches the frequency.  Q does not change
  with the mass, so at C* the single ratio M_WH/M_GS = Re(M omega)_WH / Re(M omega)_GS matches both the frequency and
  the damping.  In the convention of the stage-5 mass fit (the second record of a pair dilated by mu, METHOD.md
  section 5), with WH second, this ratio is mu.
"""
from __future__ import annotations

import cmath
import hashlib
import json
import math
import time
from pathlib import Path

from scipy.optimize import brentq

from . import __version__
from . import features
from .study import RESULTS_DIR, SIGNATURES_JSON

OUT_FILE = RESULTS_DIR / "cstar.json"
TARGET_ENTRY = "wh-r0_over_M-2.005-E0"
BRANCH = "GS-axial-0"
START, STEP, N_STEPS = 0.47, 0.0005, 10          # 0.47 -> 0.465, ten times finer than the library's 0.005
LIBRARY_STEP = 0.005
WINDING_RADII = (0.02,)
WINDING_POINTS = 32                              # initial points on a circle; refined, then halved once to confirm
MAX_PHASE_STEP = math.pi / 4
C_XTOL = 1e-14
H_DERIVATIVE = 1e-5
DIGITS_FOR_E0 = 8                                # decimals of the compactness suggested for the E0 record


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _sha256_lf(path: Path) -> str:
    """SHA-256 of a source file with CRLF read as LF (git may check it out with either)."""
    return hashlib.sha256(Path(path).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def inputs() -> dict:
    """The files C* depends on.  The data files are stored byte for byte (.gitattributes); the sources are text."""
    from eco_library import modes, paths as lp
    return {"signatures_json_sha256": _sha256(SIGNATURES_JSON),
            "library_catalogue_sha256": _sha256(lp.RESULTS / "catalogue.json"),
            "baseline_seeds_csv_sha256": _sha256(modes.SEEDS_CSV),
            "baseline_notebook_sha256": _sha256(lp.NOTEBOOK),
            "library_modes_py_sha256_lf": _sha256_lf(Path(modes.__file__)),
            "cstar_py_sha256_lf": _sha256_lf(Path(__file__))}


def quality(w: complex) -> float:
    return w.real / (2.0 * abs(w.imag))


def pole(c: float, guess: complex):
    """The library's GS root at compactness c from a starting guess; an unaccepted root is an error, never a value."""
    from eco_library import modes
    w, res, ok = modes.solve(lambda z: modes.gs_residual(z, c), guess, modes.TOLERANCE["GS"])
    if not ok:
        raise RuntimeError(f"the library's solver does not accept the GS root at M/a = {c!r}: {w}, residual {res}")
    return w, res


def winding(f, centre: complex, radius: float, n0: int = WINDING_POINTS, max_step: float = MAX_PHASE_STEP,
            max_points: int = 4096) -> dict:
    """Winding number of f around |z - centre| = radius (argument principle): the number of zeros minus poles inside.
    The circle is refined until no phase step between neighbouring points exceeds max_step, and the count is accepted
    only once one more halving of every interval keeps every step below max_step.  That guards against a phase that
    turns by a multiple of 2 pi between samples.  If this needs more than max_points points, the count is None
    (undetermined), never a number."""
    thetas = [2.0 * math.pi * k / n0 for k in range(n0)]
    vals = [f(centre + radius * cmath.exp(1j * t)) for t in thetas]
    confirming = False
    while True:
        steps = [cmath.phase(vals[(k + 1) % len(vals)] / vals[k]) for k in range(len(vals))]
        bad = [k for k, s in enumerate(steps) if abs(s) > max_step]
        if not bad and confirming:
            break
        split = bad if bad else list(range(len(vals)))   # resolved: halve every interval once to confirm
        confirming = not bad
        if len(vals) + len(split) > max_points:
            return {"count": None, "points": len(vals), "reason": "phase not resolved on the circle"}
        for k in reversed(split):
            t0 = thetas[k]
            t1 = thetas[k + 1] if k + 1 < len(thetas) else 2.0 * math.pi
            thetas.insert(k + 1, 0.5 * (t0 + t1))
            vals.insert(k + 1, f(centre + radius * cmath.exp(1j * thetas[k + 1])))
    raw = sum(steps) / (2.0 * math.pi)
    return {"count": int(round(raw)), "raw": raw, "points": len(vals), "max_phase_step": max(abs(s) for s in steps),
            "min_abs": min(abs(v) for v in vals)}


def target() -> dict:
    """The stage-3 dominant late component of WH 2.005, as stage 5 reads it (features.entry_features)."""
    sig = json.loads(SIGNATURES_JSON.read_text(encoding="utf8"))["entries"][TARGET_ENTRY]
    f = features.entry_features(sig)
    q = f["dominant_Q"]
    if q is None or q["u"] is None:
        raise RuntimeError(f"{TARGET_ENTRY}: no quantified dominant late Q in signatures.json")
    return {"entry": TARGET_ENTRY, "component": f["dominant_mode"],
            "omega": [f["dominant_re"]["v"], f["dominant_im"]["v"]], "Q": q["v"], "u_Q": q["u"],
            "basis": q["basis"], "refinement_state": q["lad"]["state"]}


def _catalogue_rows() -> dict:
    from eco_library import paths as lp
    cat = json.loads((lp.RESULTS / "catalogue.json").read_text(encoding="utf8"))
    return {r["branch_id"]: r for e in cat["entries"] for r in (e.get("modes") or {}).get("rows") or []}


def compute(verbose: bool = True) -> dict:
    from eco_library import modes
    say = print if verbose else (lambda *a, **k: None)
    t0 = time.time()
    tgt = target()
    rows = _catalogue_rows()
    wh_lib = complex(*rows[tgt["component"]]["omega"])
    gs_lib = complex(*rows[f"{BRANCH}@M/a={START}->{START}"]["omega"])
    tgt["library_pole"] = {"branch_id": tgt["component"], "omega": [wh_lib.real, wh_lib.imag], "Q": quality(wh_lib)}

    # the track, ten times finer than the library's path
    seed = next(s["omega"] for s in modes.frozen_seeds("GS") if f"GS-{s['family']}-{s['index']}" == BRANCH)
    cs = [round(START - STEP * k, 10) for k in range(N_STEPS + 1)]
    track, w_prev = [], seed
    for c in cs:
        w, res = pole(c, w_prev)
        track.append({"compactness": c, "omega": [w.real, w.imag], "Q": quality(w), "residual": res,
                      "step_displacement": None if not track else abs(w - w_prev)})
        w_prev = w
    say(f"  track {cs[0]} -> {cs[-1]}: Q {track[0]['Q']:.6f} -> {track[-1]['Q']:.6f}")
    lib_tracks, _ = modes.continue_modes(lambda c, z: modes.gs_residual(z, c), [START, START - LIBRARY_STEP],
                                         {BRANCH: seed}, modes.TOLERANCE["GS"])
    lib_465 = lib_tracks[BRANCH][-1]
    if not lib_465["accepted"] or abs(lib_465["parameter"] - cs[-1]) > 1e-12:
        raise RuntimeError(f"the library's first step to {cs[-1]} is not accepted: {lib_465}")
    w_465_lib = complex(*lib_465["omega"])
    w_465 = complex(*track[-1]["omega"])

    # bracket and solve
    k = next(i for i in range(N_STEPS) if track[i + 1]["Q"] < tgt["Q"] < track[i]["Q"])
    c_hi, w_hi = track[k]["compactness"], complex(*track[k]["omega"])
    c_lo, w_lo = track[k + 1]["compactness"], complex(*track[k + 1]["omega"])

    def predict(c):
        return w_lo + (w_hi - w_lo) * (c - c_lo) / (c_hi - c_lo)

    def solve_c(q_target):
        return brentq(lambda c: quality(pole(c, predict(c))[0]) - q_target, c_lo, c_hi, xtol=C_XTOL, rtol=1e-15)

    c_star = solve_c(tgt["Q"])
    c_minus, c_plus = solve_c(tgt["Q"] - tgt["u_Q"]), solve_c(tgt["Q"] + tgt["u_Q"])
    c_libpole = solve_c(quality(wh_lib))
    w_star, r_star = pole(c_star, predict(c_star))
    dq = (quality(pole(c_star + H_DERIVATIVE, w_star)[0]) -
          quality(pole(c_star - H_DERIVATIVE, w_star)[0])) / (2.0 * H_DERIVATIVE)
    var = modes.variation(lambda z, **v: modes.gs_residual(z, c_star, **v), w_star, modes.TOLERANCE["GS"],
                          modes.CONTOUR_VARIANTS)
    say(f"  C* = {c_star:.12f} (interval {min(c_minus, c_plus):.10f} to {max(c_minus, c_plus):.10f})")

    # branch identity
    wind = []
    for c, w in ((START, complex(*track[0]["omega"])), (c_star, w_star), (cs[-1], w_465)):
        for r in WINDING_RADII:
            out = winding(lambda z, c=c: modes.gs_residual(z, c), w, r)
            wind.append({"compactness": c, "radius": r, **out})
    say(f"  winding counts: {[x['count'] for x in wind]}")

    w_t = complex(*tgt["omega"])
    c_e0 = round(c_star, DIGITS_FOR_E0)
    w_e0, _ = pole(c_e0, w_star)
    doc = {
        "what": "C*: the GS compactness M/a at which the GS-axial-0 pole has the quality factor of WH 2.005's "
                "dominant late component (RESULTS.md section 14, steps 1 and 2; pole only, no time evolution)",
        "version": __version__,
        "computed_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "inputs": inputs(),
        "method": {"library": "eco_library.modes (read-only): gs_residual, solve, TOLERANCE['GS'], REGION, "
                              "frozen_seeds('GS'), continue_modes, variation with CONTOUR_VARIANTS",
                   "branch": BRANCH, "start": START, "step": STEP, "n_steps": N_STEPS,
                   "library_path_step": LIBRARY_STEP, "residual_tolerance": modes.TOLERANCE["GS"],
                   "c_solver": f"brentq on the bracketing step, xtol {C_XTOL}", "dQ_dC": "central difference, "
                   f"h = {H_DERIVATIVE}", "winding_radii": list(WINDING_RADII),
                   "winding_rule": f"argument principle from {WINDING_POINTS} points, refined until no phase step "
                                   f"exceeds {MAX_PHASE_STEP:.4f} rad and confirmed by halving every interval once"},
        "target": tgt,
        "seed_check": {"compactness": START, "catalogue_root": [gs_lib.real, gs_lib.imag],
                       "difference": abs(complex(*track[0]["omega"]) - gs_lib)},
        "track": track,
        "library_path_check": {"compactness": cs[-1], "library_root": [w_465_lib.real, w_465_lib.imag],
                               "difference": abs(w_465 - w_465_lib)},
        "c_star": {"value": c_star, "interval": [min(c_minus, c_plus), max(c_minus, c_plus)],
                   "half_width": 0.5 * abs(c_plus - c_minus), "from_library_wh_pole": c_libpole,
                   "omega": [w_star.real, w_star.imag], "Q": quality(w_star), "residual": r_star,
                   "sigma_num": var["sigma_num"], "evidence": var["evidence"], "dQ_dC": dq,
                   "shell_radius_over_M": 1.0 / c_star,
                   "mass_ratio_M_WH_over_M_GS": w_t.real / w_star.real,
                   "damping_ratio_check": w_t.imag / w_star.imag,
                   "bracket": [c_lo, c_hi]},
        "branch_identity": {"winding": wind,
                            "max_step_displacement": max(s["step_displacement"] for s in track[1:]),
                            "displacement_start_to_c_star": abs(w_star - complex(*track[0]["omega"]))},
        "for_the_e0_record": {"compactness": c_e0, "Q": quality(w_e0), "Q_minus_target": quality(w_e0) - tgt["Q"],
                              "note": f"C* rounded to {DIGITS_FOR_E0} decimals; every compactness in the interval "
                                      "matches the target within its stage-3 uncertainty"},
        "not_done": ["the E0 record at C* (an entry of the frozen response library, with its BHGS reference, three "
                     "refinement levels and the library's controls)",
                     "stage 5 on the pair (GS C*, WH 2.005) with the mass fitted"],
    }
    say(f"  done in {time.time() - t0:.0f} s")
    return doc


def dumps(doc: dict) -> str:
    return json.dumps(doc, indent=1, ensure_ascii=False) + "\n"


def write(out_file: Path = OUT_FILE) -> dict:
    doc = compute()
    Path(out_file).write_bytes(dumps(doc).encode("utf8"))
    print(f"wrote {out_file}")
    return doc


def compare(stored: dict, new: dict) -> list:
    """Differences between a stored and a recomputed C* document beyond roundoff (empty: they agree)."""
    bad = []

    def near(tag, a, b, tol):
        if a is None or b is None or abs(a - b) > tol:
            bad.append(f"{tag}: stored {a}, recomputed {b}")

    if stored["inputs"] != new["inputs"]:
        bad.append("inputs: " + ", ".join(k for k in new["inputs"] if stored["inputs"].get(k) != new["inputs"][k]))
    for k in ("entry", "component", "basis", "refinement_state"):
        if stored["target"][k] != new["target"][k]:
            bad.append(f"target {k}")
    near("target Q", stored["target"]["Q"], new["target"]["Q"], 1e-12)
    near("target u_Q", stored["target"]["u_Q"], new["target"]["u_Q"], 1e-15)
    if len(stored["track"]) != len(new["track"]):
        bad.append("track length")
    for s, n in zip(stored["track"], new["track"]):
        near(f"track root at {n['compactness']}", 0.0, abs(complex(*s["omega"]) - complex(*n["omega"])), 1e-10)
    sc, nc = stored["c_star"], new["c_star"]
    for k in ("value", "from_library_wh_pole"):
        near(f"C* {k}", sc[k], nc[k], 1e-10)
    for i in (0, 1):
        near(f"C* interval[{i}]", sc["interval"][i], nc["interval"][i], 1e-10)
    near("root at C*", 0.0, abs(complex(*sc["omega"]) - complex(*nc["omega"])), 1e-10)
    near("Q at C*", sc["Q"], nc["Q"], 1e-8)
    near("dQ/dC", sc["dQ_dC"], nc["dQ_dC"], 1e-4 * abs(nc["dQ_dC"]))
    near("mass ratio", sc["mass_ratio_M_WH_over_M_GS"], nc["mass_ratio_M_WH_over_M_GS"], 1e-10)
    if sc["evidence"] != nc["evidence"]:
        bad.append(f"evidence: stored {sc['evidence']}, recomputed {nc['evidence']}")
    if [w["count"] for w in stored["branch_identity"]["winding"]] != [w["count"] for w in new["branch_identity"]
                                                                       ["winding"]]:
        bad.append("winding counts")
    near("E0 compactness", stored["for_the_e0_record"]["compactness"], new["for_the_e0_record"]["compactness"], 0.0)
    return bad
