"""C*: the GS compactness at which the dominant GS pole has the quality factor of a WH entry's dominant late
component.

The first target is WH 2.005 (C*, results/cstar.json).  Since 2026-12-18 there is a second, WH 2.05 (C*(2.05),
results/cstar-wh2.05.json): after the wormhole throat correction it is the WH member of the closest GS-WH pair, and
its dominant late component is the odd pole WH-odd-1, which the throat coefficient does not change.  The other two
WH entries followed the same day: WH 2.0005 (C*(2.0005), results/cstar-wh2.0005.json) and WH 2.02 (C*(2.02),
results/cstar-wh2.02.json).  Every rule below is the same for all four targets (``TARGETS``).

Steps 1 and 2 of the follow-up in RESULTS.md section 14: a pole calculation, with no time evolution and no library
entry.  ``python -m eco_distinguish cstar [--target 2.05|2.0005|2.02]`` writes the target's file;
``python -m eco_distinguish check`` recomputes all of them and compares.

Method
* The pole is the frozen library's own.  eco_library.modes, imported read-only, supplies the GS residual (the regular
  de Sitter interior against the outgoing complex-contour exterior, at the shell), its root solver, tolerance and
  search region, its continuation routine, and the GS-axial-0 seed of the frozen baseline at M/a = 0.47.  The library
  continues this seed in steps of 0.005 to its other GS points (down to 0.44 and 0.40, up to 0.49); those paths label
  their dominant late components.
* The seed is continued from 0.47 towards the target's Q in steps of 0.0005, ten times finer than the library's path:
  downwards if Q_T is below the Q of the root at 0.47, upwards otherwise.  The track is extended by ten steps (one
  library step) at a time until one of its steps brackets Q_T, and never beyond 29 library steps (M/a 0.325 or
  0.499; the gravastar needs M/a < 1/2).  Each root is re-solved from the previous one and kept only if the library's
  solver accepts it (residual tolerance, search region).  At every library step it passes, the finer track must meet
  the root of the library's own path from 0.47 (for example 0.47 -> 0.465, or 0.47 -> 0.475 -> 0.48).
  (Correction, 2026-12-18: the first version tracked 0.47 -> 0.465 only, which bracketed the target of the
  historical wormhole records; the corrected wormhole throat, response-library/docs/JUNCTION.md, moved the target.)
* Branch identity.  Around the tracked root at 0.47, at C* and at the end of the track, the zeros of the Wronskian
  inside a circle are counted with the argument principle.  The library's residual is the Wronskian times a positive
  normalisation, so it has the Wronskian's phase.  The radius is 0.02, or 0.8 |Im omega| where that is smaller: the
  library's exterior solution is defined only for Im omega < 0, so the circle stays at least 0.2 |Im omega| below the
  real axis, as the radius 0.02 did at 0.47 (the root there has |Im omega| = 0.025).  (Correction, 2026-12-18: the
  fixed radius 0.02 crossed the real axis at the less damped roots towards the corrected target.)  A count of 1 means
  that no other root comes within that radius; the file records each radius and the smallest one's ratio to the
  largest step of the track.
* The target Q_T is the stage-3 quality factor of the target's dominant late component, with its stage-3 uncertainty
  u_T (signatures.json, read as stage 5 reads it).  C* solves Q_GS(C) = Q_T on the bracketing step of the track with
  Brent's method.  Each Q there comes from a root re-solved from the linear prediction between the bracket's roots.
  C*(Q_T - u_T) and C*(Q_T + u_T) give the interval; C* for the library's own pole of the same branch at the
  target's r0 is a cross-check.
* (Added 2026-12-18 for WH 2.0005.)  The library's pole catalogue is not exhaustive: at r0/M = 2.0005 it lists
  WH-even-0 to WH-odd-3, and stage 3 finds the dominant late component above them, unlisted.  Such a component is
  accepted as a target only if stage 3's root check confirmed it as a pole of the library's own WH condition (state
  CONFIRMED_POLE, basis COMPLETE, root VERIFIED_BY_VARIATION).  Its library pole is then that root, re-solved here
  with the library's wh_residual of the check's parity, solve and variation (TOLERANCE['WH'], CONTOUR_VARIANTS)
  from stage 3's root.  It must be accepted by the solver, VERIFIED_BY_VARIATION, and within its own sigma_num of
  stage 3's root.  It has no branch label (``library_pole.branch_id`` is None) and serves the same cross-check.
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
from dataclasses import dataclass
from pathlib import Path

from scipy.optimize import brentq

from . import __version__
from . import features
from .study import RESULTS_DIR, SIGNATURES_JSON



@dataclass(frozen=True)
class Target:
    """A WH entry whose dominant late component's quality factor the GS pole is matched to, and the names of its
    matched point's files: its C* file, E0 record and raw runs, block and pair file (cstar_record, cstar_pair)."""
    key: str                 # r0/M as written in the library's entry id
    entry: str
    slug: str                # suffix of the target's file names; "" keeps the first target's names
    block: str               # the library block name of the target's E0 record
    name: str                # the matched point in labels

    @property
    def short(self) -> str:
        return f"WH {self.key}"


TARGETS = {"2.005": Target("2.005", "wh-r0_over_M-2.005-E0", "", "CSTAR", "C*"),
           "2.05": Target("2.05", "wh-r0_over_M-2.05-E0", "-wh2.05", "CSTAR2", "C*(2.05)"),
           "2.0005": Target("2.0005", "wh-r0_over_M-2.0005-E0", "-wh2.0005", "CSTAR3", "C*(2.0005)"),
           "2.02": Target("2.02", "wh-r0_over_M-2.02-E0", "-wh2.02", "CSTAR4", "C*(2.02)")}
DEFAULT = TARGETS["2.005"]
OUT_FILE = RESULTS_DIR / "cstar.json"
TARGET_ENTRY = DEFAULT.entry
BRANCH = "GS-axial-0"
START, STEP = 0.47, 0.0005                       # ten times finer than the library's 0.005
LIBRARY_STEP = 0.005
BLOCK_STEPS = 10                                 # the track grows by one library step at a time
MAX_LIBRARY_STEPS = 29                           # 0.47 -> 0.325 or 0.499 at most (M/a < 1/2)
WINDING_RADII = (0.02,)
WINDING_IM_FRACTION = 0.8                        # radius at most 0.8 |Im omega|: the circle stays below the real axis
WINDING_POINTS = 32                              # initial points on a circle; refined, then halved once to confirm
MAX_PHASE_STEP = math.pi / 4
C_XTOL = 1e-14
H_DERIVATIVE = 1e-5
DIGITS_FOR_E0 = 8                                # decimals of the compactness suggested for the E0 record


def out_file(t: Target = DEFAULT) -> Path:
    return RESULTS_DIR / f"cstar{t.slug}.json"


def target_of(doc: dict) -> Target:
    """The target of a stored C* or C*-pair document."""
    entries = set((doc.get("entries") or {}).values()) | {(doc.get("target") or {}).get("entry")}
    found = [t for t in TARGETS.values() if t.entry in entries]
    if len(found) != 1:
        raise ValueError(f"no single C* target in {sorted(e for e in entries if e)}")
    return found[0]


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


def target(t: Target = DEFAULT) -> dict:
    """The stage-3 dominant late component of the target, as stage 5 reads it (features.entry_features).  A component
    the library's catalogue does not list must be a pole confirmed by stage 3's root check (see Method);
    ``unlisted_root`` then holds that check."""
    sig = json.loads(SIGNATURES_JSON.read_text(encoding="utf8"))["entries"][t.entry]
    f = features.entry_features(sig)
    q = f["dominant_Q"]
    if q is None or q["u"] is None:
        raise RuntimeError(f"{t.entry}: no quantified dominant late component in signatures.json")
    out = {"entry": t.entry, "component": f["dominant_mode"],
           "omega": [f["dominant_re"]["v"], f["dominant_im"]["v"]], "Q": q["v"], "u_Q": q["u"],
           "basis": q["basis"], "refinement_state": q["lad"]["state"]}
    if f["dominant_mode"] is None:
        rc = (features.dominant_component(sig) or {}).get("root_check") or {}
        if (rc.get("state"), rc.get("basis"), rc.get("root_evidence")) != ("CONFIRMED_POLE", "COMPLETE",
                                                                          "VERIFIED_BY_VARIATION"):
            raise RuntimeError(f"{t.entry}: the dominant late component is not in the library's catalogue, and stage "
                               "3's root check did not confirm it as a pole of the library's WH condition")
        out["unlisted_root"] = {"r0_over_M": float(sig["params"]["r0_over_M"]), "family": rc["family"],
                                "root": rc["root"], "root_sigma_num": rc["root_sigma_num"], "state": rc["state"],
                                "basis": rc["basis"], "axis_states": rc["axis_states"]}
    return out


def unlisted_pole(rc: dict):
    """The library pole of an unlisted target component: stage 3's confirmed root of the library's WH condition,
    re-solved here from that root with the library's own residual, solver and variation (see Method)."""
    from eco_library import modes
    r0, fam, guess = rc["r0_over_M"], rc["family"], complex(*rc["root"])
    w, res, ok = modes.solve(lambda z: modes.wh_residual(z, r0, fam), guess, modes.TOLERANCE["WH"])
    var = modes.variation(lambda z, **v: modes.wh_residual(z, r0, fam, **v), w, modes.TOLERANCE["WH"],
                          modes.CONTOUR_VARIANTS)
    diff = abs(w - guess)
    if not ok or var["evidence"] != "VERIFIED_BY_VARIATION" or diff > var["sigma_num"]:
        raise RuntimeError(f"the unlisted {fam} root at r0/M = {r0} is not reproduced: accepted {ok}, "
                           f"{var['evidence']}, |difference from stage 3's root| {diff:.3g}")
    return w, {"branch_id": None, "listed": False, "family": fam, "r0_over_M": r0, "omega": [w.real, w.imag],
               "Q": quality(w), "residual": res, "evidence": var["evidence"], "sigma_num": var["sigma_num"],
               "stage3_root": rc["root"], "difference_from_stage3_root": diff,
               "rule": "stage 3's confirmed root of the library's WH condition (eco_library.modes.wh_residual of "
                       "this parity, production throat), re-solved here from it with solve and variation: accepted "
                       "by the solver, VERIFIED_BY_VARIATION and within its sigma_num of stage 3's root"}


def _catalogue_rows() -> dict:
    from eco_library import paths as lp
    cat = json.loads((lp.RESULTS / "catalogue.json").read_text(encoding="utf8"))
    return {r["branch_id"]: r for e in cat["entries"] for r in (e.get("modes") or {}).get("rows") or []}


def compute(verbose: bool = True, t: Target = DEFAULT) -> dict:
    from eco_library import modes
    say = print if verbose else (lambda *a, **k: None)
    t0 = time.time()
    tgt = target(t)
    rows = _catalogue_rows()
    if tgt["component"] is not None:
        wh_lib = complex(*rows[tgt["component"]]["omega"])
        tgt["library_pole"] = {"branch_id": tgt["component"], "omega": [wh_lib.real, wh_lib.imag],
                               "Q": quality(wh_lib)}
    else:
        wh_lib, tgt["library_pole"] = unlisted_pole(tgt["unlisted_root"])
    gs_lib = complex(*rows[f"{BRANCH}@M/a={START}->{START}"]["omega"])

    # the track, ten times finer than the library's path, towards the target's Q
    seed = next(s["omega"] for s in modes.frozen_seeds("GS") if f"GS-{s['family']}-{s['index']}" == BRANCH)
    w0, r0 = pole(START, seed)
    direction = 1 if tgt["Q"] > quality(w0) else -1
    track = [{"compactness": START, "omega": [w0.real, w0.imag], "Q": quality(w0), "residual": r0,
              "step_displacement": None}]

    def brackets(i):
        return (track[i]["Q"] - tgt["Q"]) * (track[i + 1]["Q"] - tgt["Q"]) < 0

    w_prev = w0
    while not any(brackets(i) for i in range(len(track) - 1)):
        if len(track) - 1 >= MAX_LIBRARY_STEPS * BLOCK_STEPS:
            raise RuntimeError(f"Q_T = {tgt['Q']} is not reached within {MAX_LIBRARY_STEPS} library steps of {START}")
        for _ in range(BLOCK_STEPS):
            c = round(START + direction * STEP * len(track), 10)
            w, res = pole(c, w_prev)
            track.append({"compactness": c, "omega": [w.real, w.imag], "Q": quality(w), "residual": res,
                          "step_displacement": abs(w - w_prev)})
            w_prev = w
    cs = [s["compactness"] for s in track]
    n_library = (len(track) - 1) // BLOCK_STEPS
    say(f"  track {cs[0]} -> {cs[-1]}: Q {track[0]['Q']:.6f} -> {track[-1]['Q']:.6f}")
    lib_path = [round(START + direction * LIBRARY_STEP * j, 10) for j in range(n_library + 1)]
    lib_tracks, _ = modes.continue_modes(lambda c, z: modes.gs_residual(z, c), lib_path, {BRANCH: seed},
                                         modes.TOLERANCE["GS"])
    lib_steps = [s for s in lib_tracks[BRANCH] if "step_displacement" in s]
    path_rows = []
    for j, c in enumerate(lib_path[1:], start=1):
        step = next((s for s in lib_steps if abs(s["parameter"] - c) <= 1e-12), None)
        if step is None or not step["accepted"]:
            raise RuntimeError(f"the library's step to {c} is not accepted: {step}")
        mine = complex(*track[j * BLOCK_STEPS]["omega"])
        if abs(track[j * BLOCK_STEPS]["compactness"] - c) > 1e-12:
            raise RuntimeError("track and library path are not aligned")
        lib_w = complex(*step["omega"])
        path_rows.append({"compactness": c, "library_root": [lib_w.real, lib_w.imag],
                          "difference": abs(mine - lib_w)})
    w_end = complex(*track[-1]["omega"])

    # bracket and solve
    k = next(i for i in range(len(track) - 1) if brackets(i))
    (c_lo, w_lo), (c_hi, w_hi) = sorted([(track[k]["compactness"], complex(*track[k]["omega"])),
                                         (track[k + 1]["compactness"], complex(*track[k + 1]["omega"]))],
                                        key=lambda x: x[0])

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
    for c, w in ((START, complex(*track[0]["omega"])), (c_star, w_star), (cs[-1], w_end)):
        for r_req in WINDING_RADII:
            r = min(r_req, WINDING_IM_FRACTION * abs(w.imag))
            out = winding(lambda z, c=c: modes.gs_residual(z, c), w, r)
            wind.append({"compactness": c, "radius": r, "radius_requested": r_req, **out})
    say(f"  winding counts: {[x['count'] for x in wind]}")

    w_t = complex(*tgt["omega"])
    c_e0 = round(c_star, DIGITS_FOR_E0)
    w_e0, _ = pole(c_e0, w_star)
    doc = {
        "what": f"{t.name}: the GS compactness M/a at which the GS-axial-0 pole has the quality factor of "
                f"{t.short}'s dominant late component (RESULTS.md section 14, steps 1 and 2; pole only, no time "
                "evolution)",
        "version": __version__,
        "computed_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "inputs": inputs(),
        "method": {"library": "eco_library.modes (read-only): gs_residual, solve, TOLERANCE['GS'], REGION, "
                              "frozen_seeds('GS'), continue_modes, variation with CONTOUR_VARIANTS",
                   "branch": BRANCH, "start": START, "step": STEP, "direction": direction,
                   "n_steps": len(track) - 1, "block_steps": BLOCK_STEPS, "max_library_steps": MAX_LIBRARY_STEPS,
                   "track_rule": "from START towards Q_T (down if Q_T is below Q at START, up otherwise), extended "
                                 "by block_steps at a time until a step brackets Q_T",
                   "library_path_step": LIBRARY_STEP, "residual_tolerance": modes.TOLERANCE["GS"],
                   "c_solver": f"brentq on the bracketing step, xtol {C_XTOL}", "dQ_dC": "central difference, "
                   f"h = {H_DERIVATIVE}", "winding_radii": list(WINDING_RADII),
                   "winding_radius_rule": f"min(requested radius, {WINDING_IM_FRACTION:g} |Im omega|): the library's "
                                          "exterior solution is defined only for Im omega < 0, so the circle stays "
                                          f"at least {1 - WINDING_IM_FRACTION:.1g} |Im omega| below the real axis",
                   "winding_rule": f"argument principle from {WINDING_POINTS} points, refined until no phase step "
                                   f"exceeds {MAX_PHASE_STEP:.4f} rad and confirmed by halving every interval once"},
        "target": tgt,
        "seed_check": {"compactness": START, "catalogue_root": [gs_lib.real, gs_lib.imag],
                       "difference": abs(complex(*track[0]["omega"]) - gs_lib)},
        "track": track,
        "library_path_check": {"path": lib_path, "points": path_rows,
                               "max_difference": max(r["difference"] for r in path_rows)},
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
                            "min_radius_over_max_step": (min(x["radius"] for x in wind) /
                                                         max(s["step_displacement"] for s in track[1:])),
                            "displacement_start_to_c_star": abs(w_star - complex(*track[0]["omega"]))},
        "for_the_e0_record": {"compactness": c_e0, "Q": quality(w_e0), "Q_minus_target": quality(w_e0) - tgt["Q"],
                              "note": f"{t.name} rounded to {DIGITS_FOR_E0} decimals; every compactness in the "
                                      "interval matches the target within its stage-3 uncertainty"},
        "not_done": [f"the E0 record at {t.name} (an entry of the frozen response library, with its BHGS reference, "
                     "three refinement levels and the library's controls)",
                     f"stage 5 on the pair (GS {t.name}, {t.short}) with the mass fitted"],
    }
    say(f"  done in {time.time() - t0:.0f} s")
    return doc


def dumps(doc: dict) -> str:
    return json.dumps(doc, indent=1, ensure_ascii=False) + "\n"


def write(out: Path = None, t: Target = DEFAULT) -> dict:
    doc = compute(t=t)
    out = Path(out) if out else out_file(t)
    out.write_bytes(dumps(doc).encode("utf8"))
    print(f"wrote {out}")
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
    near("library pole", 0.0, abs(complex(*stored["target"]["library_pole"]["omega"]) -
                                  complex(*new["target"]["library_pole"]["omega"])), 1e-10)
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
