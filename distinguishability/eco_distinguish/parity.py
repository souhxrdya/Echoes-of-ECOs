"""The parity pattern of the four matched points, tested at pole level (RESULTS.md section 14, "The parity pattern at
pole level"; fig12).

At the four matched points the dominant WH and GS frequencies nearly coincide at equal mass only where the WH pole is
odd (finding 10).  This module asks the same of the poles themselves, between and beyond the four sampled throats.  It
makes no time-domain record and says nothing about which pole dominates a response.

Rule, declared on 2026-12-19 before any pole other than the four targets' dominant poles was matched:

* WH poles.  The axial ell = 2 poles of the library's production throat (eco_library.modes.wh_residual), of both
  reflection parities, in the library's search region (0.05 <= Re M omega <= 1, -0.6 <= Im M omega < 0).  At the
  library's four radii r0/M = 2.0005, 2.005, 2.02 and 2.05 they are all the roots of its pole census
  (response-library/results/checks/wh-pole-census.json, complete in the region there), each solved again with the
  library's solver from its census value.  Each is continued in s = ln(r0/M - 2) to both neighbouring census radii,
  and from the outer two to the ends of the grid x = r0/M - 2 = 5e-5 * 10^(k/10), k = 0 ... 40 (one decade beyond the
  sampled throats on each side), to which x = 0.02 is added.  A step is at most MAX_LOG_STEP in s.  Each root is
  solved with the library's solve from its last accepted value, with the exterior solution's contour angle of the
  pole census, min(1.56, max(0.65, 0.35 - arg(M omega))) rad: the library's default of 0.65 rad wherever
  -arg(M omega) <= 0.30 (Q >= 1.6164), and rotated past the root below.  A root that solve does not reach is solved
  again for (Re, ln|Im|) M omega, which keeps every trial point below the real axis, where the exterior solution is
  defined (the near-real roots need it).  A trial point where the residual cannot be evaluated or overflows counts
  as failed, as in the library's solve.  A step is accepted when every root passes the library's test, a
  normalised residual at most TOLERANCE['WH'], and moved less than a third of its distance to the nearest other root
  of its parity; otherwise it is halved, at most MAX_HALVINGS times, after which the roots that fail end their
  tracks (reported).  A root solved outside the region has left it, and its track ends there.  (Method fix,
  2026-12-19: the first run, whose results other than its checks were not read, used the default angle everywhere,
  and four tracks above 2.05 ended with rejected steps at Q = 0.658, where -arg(M omega) reaches it, far below the
  Q that can be matched.)  A root arriving at a census radius must be one census root there, and a pole reached
  from both neighbouring census radii must be the same root from both, within SAME_ROOT.  The poles are named by
  parity and by their rank j in Re M omega among all census roots at the fiducial 2.0005, as the catalogue names its
  four (WH-even-0, WH-odd-1, WH-even-2, WH-odd-3); j >= 4 are not in the catalogue.  The tested set is complete at
  the census radii only.  Between them it is the census poles continued, and a pole that enters the region below
  2.0005 or above 2.05 is not tested.
* GS branch.  GS-axial-0 from the frozen seed at M/a = 0.47, continued as cstar does (steps of 0.0005) down to 0.325
  and up to 0.49, then to 0.499 (cstar's range) with steps of 5 % of 1/2 - M/a, since the root moves faster there.
  Q must increase strictly along it, and its values at the two ends bound the quality factors that can be matched.
* Matched point.  For a WH pole of quality factor Q in that range, C_m solves Q_GS(C_m) = Q by Brent's method on the
  bracketing step, with the GS root solved from the linear prediction between the step's roots (as cstar).  Equal Q
  is equal arg(M omega), so mu = Re omega_WH / Re omega_GS(C_m) is the mass ratio M_WH / M_GS at which the two poles
  coincide, and delta = mu - 1 is their relative distance at equal mass.
* "Nearly coincide" is |delta| < TAU = 0.5 %, between the larger odd offset (0.12 %) and the smaller even one (2.7 %)
  at the four matched points.  Two rules are tested.  R1 (parity, finding 10): the pattern holds at a matched pole
  that is odd with |delta| < TAU, or even with |delta| >= TAU.  R2 (one branch): it holds at WH-odd-1 with
  |delta| < TAU, and at any other pole with |delta| >= TAU.  R2 was added because the census already shows an odd
  pole, WH-odd-3 at 2.0005, with Q = 18.46, near WH 2.02's dominant 18.52, at a frequency 4.95 % higher.  A rule holds
  on the tested set if it holds at every matched pole.  A pole whose Q lies outside the GS range is not matched and
  counts for neither.  Descriptive, with no threshold: at each grid point, whether delta increases with j over the
  matched poles.
* Numerical uncertainty.  Each matched WH pole and its GS pole are solved again under the library's numerical variants
  (modes.variation, CONTOUR_VARIANTS): sigma_num; for an UNQUANTIFIED root the roundoff level 1e-13 |M omega| stands
  in.  u_delta propagates both to first order, with the slope of ln Re omega_GS against Q on the bracketing step: an
  estimate, not a bound.  A matched pole with |delta| within 3 u_delta of TAU, or without a usable sigma_num, is
  UNDECIDED under both rules.
* Checks, before the result is read.  At the four sampled radii the targets' dominant poles are census poles, and
  their matched compactness equals the stored C* files' from_library_wh_pole within 1e-10.  The GS track agrees with
  the library's continuation (continue_modes) at the library's steps of 0.005 from 0.47, down to 0.325 and up to
  0.49, within SAME_ROOT, and every one of those steps is accepted.  At those points and at every fifth step above
  0.49, no other root lies within min(0.02, 0.8 |Im M omega|) of the track's root (winding number 1, as cstar).
"""
from __future__ import annotations

import cmath
import json
import math
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from scipy.optimize import brentq, root

from . import __version__
from . import cstar
from .study import RESULTS_DIR

OUT_FILE = RESULTS_DIR / "parity.json"
PRESCRIPTION = "perfect-fluid-shell"                 # the library's production throat
PARITIES = ("even", "odd")
CENSUS_RADII = (2.0005, 2.005, 2.02, 2.05)
FIDUCIAL = 2.0005
GRID_START, GRID_PER_DECADE, GRID_POINTS = 5e-5, 10, 41      # x = r0/M - 2 from 5e-5 to 0.5
GRID_EXTRA = (0.02,)
MAX_LOG_STEP = 0.1                                   # in ln(r0/M - 2); the library's own WH paths take 0.2
MAX_HALVINGS = 6
SAME_ROOT = 1e-6
GS_MIN, GS_LINEAR_TOP, GS_MAX = 0.325, 0.49, 0.499
GS_REL_STEP = 0.05                                   # above 0.49: steps of 5 % of 1/2 - M/a
LIBRARY_PATH_TOP = 0.49
WINDING_EVERY = 5                                    # above 0.49, every fifth step of the track
TAU = 0.005
CSTAR_TOL = 1e-10
ROUNDOFF = 1e-13                                     # modes.variation's roundoff level, relative
OUTSIDE = "left the region"


# ------------------------------------------------------------------------------------------------ inputs and grid
def census_file() -> Path:
    from eco_library import paths as lp
    return lp.RESULTS / "checks" / "wh-pole-census.json"


def inputs() -> dict:
    """The files the test depends on, with the stored C* files its checks compare with."""
    from eco_library import modes, paths as lp, throat
    out = {"wh_pole_census_json_sha256": cstar._sha256(census_file()),
           "baseline_seeds_csv_sha256": cstar._sha256(modes.SEEDS_CSV),
           "baseline_notebook_sha256": cstar._sha256(lp.NOTEBOOK),
           "library_modes_py_sha256_lf": cstar._sha256_lf(Path(modes.__file__)),
           "library_throat_py_sha256_lf": cstar._sha256_lf(Path(throat.__file__)),
           "cstar_py_sha256_lf": cstar._sha256_lf(Path(cstar.__file__)),
           "parity_py_sha256_lf": cstar._sha256_lf(Path(__file__))}
    for t in cstar.TARGETS.values():
        out[f"{cstar.out_file(t).name}_sha256"] = cstar._sha256(cstar.out_file(t))
    return out


def _x(r0: float) -> float:
    return round(r0 - 2.0, 12)


def grid() -> list:
    """x = r0/M - 2 of the grid points, ascending: ten per decade from 5e-5 to 0.5, 0.02 and the census radii."""
    xs = {float(f"{GRID_START * 10 ** (k / GRID_PER_DECADE):.10g}") for k in range(GRID_POINTS)}
    return sorted(xs | set(GRID_EXTRA) | {_x(r) for r in CENSUS_RADII})


def r0_of(x: float) -> float:
    """r0/M at a grid point; a census radius exactly as the census writes it."""
    for r in CENSUS_RADII:
        if abs(x - _x(r)) < 1e-15:
            return r
    return round(2.0 + x, 12)


def census() -> dict:
    """{(r0/M, parity): census roots by ascending Re} of the production throat; complete in the region at each."""
    doc = json.loads(census_file().read_text(encoding="utf8"))
    out = {}
    for r in CENSUS_RADII:
        for p in PARITIES:
            rec = doc["census"][PRESCRIPTION][str(r)][p]
            roots = sorted((complex(*x["omega"]) for x in rec["roots"]), key=lambda w: w.real)
            if not rec["complete"] or len(roots) != rec["count"]:
                raise RuntimeError(f"the census at r0/M = {r} ({p}) is not complete")
            out[(r, p)] = roots
    return out


def fiducial_names(cen: dict) -> dict:
    """{(parity, rank in its parity): WH-<parity>-<j>} at the fiducial; j is the rank in Re among all its roots."""
    ranked = sorted((w.real, p, k) for p in PARITIES for k, w in enumerate(cen[(FIDUCIAL, p)]))
    return {(p, k): f"WH-{p}-{j}" for j, (_, p, k) in enumerate(ranked)}


def _local(p: str, r: float, k: int) -> str:
    return f"{p}@{r}#{k}"


def gs_path(direction: int) -> list:
    """The GS track's compactness values after the start, in the order they are reached."""
    if direction < 0:
        n = int(round((cstar.START - GS_MIN) / cstar.STEP))
        return [round(cstar.START - cstar.STEP * k, 10) for k in range(1, n + 1)]
    n = int(round((GS_LINEAR_TOP - cstar.START) / cstar.STEP))
    path, gap = [round(cstar.START + cstar.STEP * k, 10) for k in range(1, n + 1)], 0.5 - GS_LINEAR_TOP
    while True:
        gap *= 1.0 - GS_REL_STEP
        if round(0.5 - gap, 12) >= GS_MAX:
            return path + [GS_MAX]
        path.append(round(0.5 - gap, 12))


def library_path(direction: int) -> list:
    """The library's own path from 0.47 in its steps of 0.005, down to 0.325 or up to 0.49."""
    span = cstar.START - GS_MIN if direction < 0 else LIBRARY_PATH_TOP - cstar.START
    n = int(round(span / cstar.LIBRARY_STEP))
    return [round(cstar.START + direction * cstar.LIBRARY_STEP * k, 10) for k in range(n + 1)]


# ------------------------------------------------------------------------------------------------ worker jobs
def _gs_seed():
    from eco_library import modes
    return next(s["omega"] for s in modes.frozen_seeds("GS") if f"GS-{s['family']}-{s['index']}" == cstar.BRANCH)


def _gs_track(direction: int) -> list:
    w, res = cstar.pole(cstar.START, _gs_seed())
    out = [{"compactness": cstar.START, "omega": [w.real, w.imag], "Q": cstar.quality(w), "residual": res,
            "step_displacement": None}]
    for c in gs_path(direction):
        w2, res = cstar.pole(c, w)
        out.append({"compactness": c, "omega": [w2.real, w2.imag], "Q": cstar.quality(w2), "residual": res,
                    "step_displacement": abs(w2 - w)})
        w = w2
    return out


def _library_track(direction: int) -> list:
    from eco_library import modes
    tracks, _ = modes.continue_modes(lambda c, z: modes.gs_residual(z, c), library_path(direction),
                                     {cstar.BRANCH: _gs_seed()}, modes.TOLERANCE["GS"])
    return [{"parameter": s["parameter"], "omega": s["omega"], "accepted": s["accepted"]}
            for s in tracks[cstar.BRANCH] if "step_displacement" in s]


def _winding(job: dict) -> dict:
    from eco_library import modes
    c, w = job["compactness"], complex(*job["omega"])
    r = min(cstar.WINDING_RADII[0], cstar.WINDING_IM_FRACTION * abs(w.imag))
    return {"compactness": c, "radius": r, **cstar.winding(lambda z: modes.gs_residual(z, c), w, r)}


def _edge_distance(w: complex) -> float:
    from eco_library import modes
    g = modes.REGION
    return min(w.real - g["re_min"], g["re_max"] - w.real, w.imag - g["im_min"], g["im_max"] - w.imag)


DEFAULT_ANGLE = 0.65                                 # the exterior solution's default contour angle (rad)


def census_angle(w: complex) -> float:
    """The contour angle of the library's pole census at w (scripts/studies/wh_pole_census.py, angle_for)."""
    return min(1.56, max(DEFAULT_ANGLE, -cmath.phase(w) + 0.35))


def _plain(f, guess: complex, tol: float):
    from eco_library import modes
    return modes.solve(f, guess, tol)[:2]


def _log_im(f, guess: complex, tol: float):
    """f solved for (Re, ln|Im|): every trial point lies below the real axis."""
    def at(v):
        return complex(v[0], -math.exp(v[1]))

    def fun(v):
        try:
            r = f(at(v))
        except (ValueError, ArithmeticError):
            return [10.0 + abs(v[0]), 10.0 + abs(v[1])]
        return [r.real, r.imag]

    sol = root(fun, [guess.real, math.log(-guess.imag)], tol=tol * 1e-2)
    try:
        w = at(sol.x)
        return w, abs(f(w))
    except (ValueError, ArithmeticError):
        return guess, math.inf


SOLVES = ("solve", "solve for (Re, ln|Im|)")


def _solve(residual, guess: complex, tol: float):
    """(root, |residual|, solved, how): residual(z, **numeric), which takes the exterior solution's settings, with
    the census's contour angle, solved by the library's solve from the guess and, for a root it does not reach, for
    (Re, ln|Im|).  An overflow counts as a point where the residual cannot be evaluated.  solved is the library's
    test, a finite residual at most tol (the caller tests the region)."""
    def f(z):
        try:
            return residual(z, angle=census_angle(z))
        except ArithmeticError as e:
            raise ValueError(f"residual not evaluated at {z}: {e}") from e

    for how, method in zip(SOLVES, (_plain, _log_im)):
        w, res = method(f, guess, tol)
        if math.isfinite(res) and res <= tol:
            return w, res, True, how
    return w, res, False, how


def _track(job: dict) -> dict:
    """One parity's census roots at one census radius, continued in ln(r0/M - 2) through the job's grid points."""
    from eco_library import modes
    parity, r_from, tol = job["parity"], job["from"], modes.TOLERANCE["WH"]

    how = Counter()

    def solve(r0, w):
        w, res, ok, h = _solve(lambda z, **v: modes.wh_residual(z, r0, parity, **v), w, tol)
        how[h if ok else "not solved"] += 1
        if ok and census_angle(w) > DEFAULT_ANGLE:
            how["of which with the contour rotated past the root"] += 1
        return w, res, ok

    alive, residual, start = {}, {}, []
    for name, w0 in job["roots"]:
        w0 = complex(*w0)
        w, res, ok = solve(r_from, w0)
        ok = ok and modes.in_region(w)
        same = bool(ok and abs(w - w0) <= SAME_ROOT)
        start.append({"name": name, "census": [w0.real, w0.imag], "omega": [w.real, w.imag], "residual": res,
                      "accepted": ok, "difference": abs(w - w0), "same_root": same})
        if same:
            alive[name], residual[name] = w, res
    points, ended, steps, retries = [], {}, 0, 0
    s = math.log(r_from - 2.0)
    for x in job["targets"]:
        s_t, r_t = math.log(x), r0_of(x)
        while alive and s != s_t:
            span = abs(s_t - s)
            for halving in range(MAX_HALVINGS + 1):
                size = min(MAX_LOG_STEP / 2 ** halving, span)
                s_new = s_t if size >= span else s + math.copysign(size, s_t - s)
                r0 = r_t if s_new == s_t else 2.0 + math.exp(s_new)
                trial = {k: solve(r0, w) for k, w in alive.items()}
                solved = {k: t for k, t in trial.items() if math.isfinite(t[1]) and t[1] <= tol}
                failed = [k for k in trial if k not in solved]
                for k, t in solved.items():
                    near = min((abs(t[0] - u[0]) for j, u in solved.items() if j != k), default=math.inf)
                    if abs(t[0] - alive[k]) >= near / 3.0:
                        failed.append(k)
                if not failed:
                    break
                retries += 1
            else:
                for k in failed:
                    ended[k] = {"x_last": math.exp(s), "reason": f"step rejected after {MAX_HALVINGS} halvings",
                                "edge_distance": _edge_distance(alive[k]), "trial_r0_over_M": r0,
                                "trial_omega": [trial[k][0].real, trial[k][0].imag], "trial_residual": trial[k][1]}
                    del alive[k]
                continue
            steps += 1
            for k, (w, res, _) in trial.items():
                if modes.in_region(w):
                    alive[k], residual[k] = w, res
                else:
                    ended[k] = {"x_last": math.exp(s), "reason": OUTSIDE, "outside_r0_over_M": r0,
                                "outside_omega": [w.real, w.imag]}
                    del alive[k]
            s = s_new
        if not alive:
            break
        points.append({"x": x, "r0_over_M": r_t,
                       "roots": {k: {"omega": [w.real, w.imag], "residual": residual[k]} for k, w in alive.items()}})
    return {"parity": parity, "from": r_from, "direction": job["direction"], "start": start, "points": points,
            "ended": ended, "steps": steps, "retries": retries, "solves": dict(how)}


def _variation_row(var: dict) -> dict:
    return {"evidence": var["evidence"], "sigma_num": var["sigma_num"],
            "variants": [[v["omega"][0], v["omega"][1], v["residual"], v["converged"]] for v in var["variants"]]}


def _sigma(var: dict, w: complex):
    if var["evidence"] == "VERIFIED_BY_VARIATION":
        return var["sigma_num"]
    return ROUNDOFF * abs(w) if var["evidence"] == "UNQUANTIFIED" else None


def _match(job: dict) -> dict:
    """The matched GS point of one WH pole, delta and its numerical estimate."""
    from eco_library import modes
    r0, parity, w = job["r0_over_M"], job["parity"], complex(*job["omega"])
    var_wh = modes.variation(lambda z, **v: modes.wh_residual(z, r0, parity, **v), w, modes.TOLERANCE["WH"],
                             modes.CONTOUR_VARIANTS)
    q = cstar.quality(w)
    (c_lo, w_lo, q_lo), (c_hi, w_hi, q_hi) = [(b[0], complex(*b[1]), b[2]) for b in job["bracket"]]

    def predict(c):
        return w_lo + (w_hi - w_lo) * (c - c_lo) / (c_hi - c_lo)

    c_m = brentq(lambda c: cstar.quality(cstar.pole(c, predict(c))[0]) - q, c_lo, c_hi, xtol=cstar.C_XTOL,
                 rtol=1e-15)
    g, res_g = cstar.pole(c_m, predict(c_m))
    var_gs = modes.variation(lambda z, **v: modes.gs_residual(z, c_m, **v), g, modes.TOLERANCE["GS"],
                             modes.CONTOUR_VARIANTS)
    delta = w.real / g.real - 1.0
    s_wh, s_gs = _sigma(var_wh, w), _sigma(var_gs, g)
    slope = (math.log(w_hi.real) - math.log(w_lo.real)) / (q_hi - q_lo)
    u = None
    if s_wh is not None and s_gs is not None:
        s_q = q * s_wh * (1.0 / w.real + 1.0 / abs(w.imag))
        u = (1.0 + delta) * math.hypot(s_wh / w.real + abs(slope) * s_q, s_gs / g.real)
    return {"compactness": c_m, "gs_omega": [g.real, g.imag], "gs_Q": cstar.quality(g), "gs_residual": res_g,
            "bracket": [c_lo, c_hi], "mu": w.real / g.real, "delta": delta, "u_delta": u,
            "dlnReGS_dQ": slope, "wh_variation": _variation_row(var_wh), "gs_variation": _variation_row(var_gs)}


def _run(job: dict):
    kind = job["kind"]
    if kind == "wh":
        return _track(job)
    if kind == "gs":
        return _gs_track(job["direction"])
    if kind == "library":
        return _library_track(job["direction"])
    if kind == "winding":
        return _winding(job)
    if kind == "match":
        return _match(job)
    raise ValueError(kind)


def _pool(jobs: list, workers: int) -> list:
    if workers <= 1:
        return [_run(j) for j in jobs]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(_run, jobs, chunksize=1))


# ------------------------------------------------------------------------------------------------ assembly
def verdicts(name: str, parity: str, delta: float, u) -> dict:
    if u is None or abs(abs(delta) - TAU) <= 3.0 * u:
        return {"R1": "UNDECIDED", "R2": "UNDECIDED"}
    near = abs(delta) < TAU
    return {"R1": "CONSISTENT" if near == (parity == "odd") else "INCONSISTENT",
            "R2": "CONSISTENT" if near == (name == "WH-odd-1") else "INCONSISTENT"}


def _rank(name: str):
    tail = name.rsplit("-", 1)[-1]
    return int(tail) if tail.isdigit() else None


def _identities(cen: dict, tracks: list) -> tuple:
    """Join the census roots that the tracks connect: {local name: pole name}, the arrival rows, the conflicts."""
    names, parent = fiducial_names(cen), {}

    def find(a):
        while parent.get(a, a) != a:
            a = parent[a]
        return a

    for r in CENSUS_RADII:
        for p in PARITIES:
            for k in range(len(cen[(r, p)])):
                parent[_local(p, r, k)] = _local(p, r, k)
    arrivals, conflicts = [], []
    for t in tracks:
        if not t["points"] or t["points"][-1]["r0_over_M"] not in CENSUS_RADII or \
                t["points"][-1]["r0_over_M"] == t["from"]:
            continue
        end, p = t["points"][-1]["r0_over_M"], t["parity"]
        taken = {}
        for k, v in t["points"][-1]["roots"].items():
            w = complex(*v["omega"])
            d = [abs(w - c) for c in cen[(end, p)]]
            kk = min(range(len(d)), key=d.__getitem__)
            ok = d[kk] <= SAME_ROOT
            arrivals.append({"from": t["from"], "parity": p, "root": k, "at": end, "difference": d[kk],
                             "census_root": _local(p, end, kk) if ok else None})
            if not ok:
                conflicts.append(f"{k} arrives at r0/M = {end} {d[kk]:.3g} from the nearest census root")
                continue
            if kk in taken:
                conflicts.append(f"{k} and {taken[kk]} arrive at the same census root at r0/M = {end}")
            taken[kk] = k
            parent[find(k)] = find(_local(p, end, kk))
    chains = {}
    for a in parent:
        chains.setdefault(find(a), []).append(a)
    label = {}
    for members in chains.values():
        radii = [float(m.split("@")[1].split("#")[0]) for m in members]
        if len(set(radii)) != len(radii):
            conflicts.append(f"one pole holds two census roots at one radius: {sorted(members)}")
        fid = [m for m in members if m.split("@")[1].startswith(f"{FIDUCIAL}#")]
        if fid:
            p, k = fid[0].split("@")[0], int(fid[0].split("#")[1])
            name = names[(p, k)]
        else:
            first = min(members, key=lambda m: float(m.split("@")[1].split("#")[0]))
            name = f"WH-{first.split('@')[0]}@{first.split('@')[1]}"
        for m in members:
            label[m] = name
    return label, arrivals, conflicts


def _poles(cen: dict, tracks: list, label: dict) -> tuple:
    """Each pole at each grid point that a track reaches, with the agreement between the tracks that reach it."""
    found = {}
    for t in tracks:
        src = f"from {t['from']} ({'down' if t['direction'] < 0 else 'up'})"
        for st in t["start"]:
            if st["same_root"]:
                found.setdefault((_x(t["from"]), label[st["name"]]), {})["census"] = \
                    (complex(*st["omega"]), st["residual"], t["parity"], st["name"])
        for pt in t["points"]:
            for k, v in pt["roots"].items():
                found.setdefault((pt["x"], label[k]), {})[src] = (complex(*v["omega"]), v["residual"], t["parity"], k)
    poles, conflicts = [], []
    for (x, name), got in sorted(found.items()):
        vals = list(got.values())
        spread = max((abs(a[0] - b[0]) for a in vals for b in vals), default=0.0)
        if spread > SAME_ROOT:
            conflicts.append(f"{name} at x = {x}: the tracks reaching it differ by {spread:.3g}")
        best = got["census"] if "census" in got else min(vals, key=lambda v: v[1])
        w = best[0]
        poles.append({"x": x, "r0_over_M": r0_of(x), "name": name, "parity": best[2], "omega": [w.real, w.imag],
                      "Q": cstar.quality(w), "residual": best[1], "sources": sorted(got), "spread": spread})
    return poles, conflicts


def _summary(poles: list, q_range: list) -> dict:
    matched = [p for p in poles if p.get("match")]
    rules = {}
    for rule in ("R1", "R2"):
        n = Counter(p["match"]["verdict"][rule] for p in matched)
        state = "DOES_NOT_HOLD" if n["INCONSISTENT"] else ("UNDECIDED" if n["UNDECIDED"] else "HOLDS")
        rules[rule] = {"state": state, "counts": {k: n[k] for k in ("CONSISTENT", "INCONSISTENT", "UNDECIDED")},
                       "inconsistent": [f"{p['name']} at r0/M = {p['r0_over_M']}" for p in matched
                                        if p["match"]["verdict"][rule] == "INCONSISTENT"]}
    unmatched = Counter(("below" if p["Q"] < q_range[0] else "above") for p in poles if not p.get("match"))

    def stats(sel):
        if not sel:
            return None
        lo = min(sel, key=lambda p: abs(p["match"]["delta"]))
        hi = max(sel, key=lambda p: abs(p["match"]["delta"]))
        return {"n": len(sel), "abs_delta_min": abs(lo["match"]["delta"]), "at_min": [lo["name"], lo["r0_over_M"]],
                "abs_delta_max": abs(hi["match"]["delta"]), "at_max": [hi["name"], hi["r0_over_M"]],
                "positive": sum(p["match"]["delta"] > 0 for p in sel),
                "near": sum(abs(p["match"]["delta"]) < TAU for p in sel),
                "Q_range": [min(p["Q"] for p in sel), max(p["Q"] for p in sel)],
                "x_range": [min(p["x"] for p in sel), max(p["x"] for p in sel)]}

    regions = {"below 2.0005": lambda x: x < _x(CENSUS_RADII[0]),
               "2.0005 to 2.05": lambda x: _x(CENSUS_RADII[0]) <= x <= _x(CENSUS_RADII[-1]),
               "above 2.05": lambda x: x > _x(CENSUS_RADII[-1])}
    by_x, ordered = {}, Counter()
    for p in matched:
        if _rank(p["name"]) is not None:
            by_x.setdefault(p["x"], []).append(p)
    for x, sel in by_x.items():
        if len(sel) > 1:
            d = [q["match"]["delta"] for q in sorted(sel, key=lambda q: _rank(q["name"]))]
            ordered["increasing" if all(b > a for a, b in zip(d, d[1:])) else "not increasing"] += 1
    return {"poles": len(poles), "matched": len(matched), "not_matched": dict(unmatched), "rules": rules,
            "by_parity": {p: stats([q for q in matched if q["parity"] == p]) for p in PARITIES},
            "by_pole": {n: stats([q for q in matched if q["name"] == n])
                        for n in sorted({q["name"] for q in matched}, key=lambda n: (_rank(n) is None, _rank(n), n))},
            "by_region": {k: {p: stats([q for q in matched if f(q["x"]) and q["parity"] == p]) for p in PARITIES}
                          for k, f in regions.items()},
            "delta_increases_with_j": {"grid_points": dict(ordered)}}


def compute(verbose: bool = True, workers: int = 1) -> dict:
    say = (lambda *a: print(*a, flush=True)) if verbose else (lambda *a: None)
    t0 = time.time()
    xs, cen = grid(), census()
    jobs = [{"kind": "gs", "direction": -1}]
    for i, r in enumerate(CENSUS_RADII):
        lo = _x(CENSUS_RADII[i - 1]) if i > 0 else -math.inf
        hi = _x(CENSUS_RADII[i + 1]) if i + 1 < len(CENSUS_RADII) else math.inf
        for p in PARITIES:
            roots = [(_local(p, r, k), [w.real, w.imag]) for k, w in enumerate(cen[(r, p)])]
            jobs.append({"kind": "wh", "parity": p, "from": r, "direction": -1, "roots": roots,
                         "targets": sorted((x for x in xs if lo <= x < _x(r)), reverse=True)})
            jobs.append({"kind": "wh", "parity": p, "from": r, "direction": 1, "roots": roots,
                         "targets": sorted(x for x in xs if _x(r) < x <= hi)})
    jobs += [{"kind": "gs", "direction": 1}] + [{"kind": "library", "direction": d} for d in (-1, 1)]
    out = _pool(jobs, workers)
    say(f"  tracks: {len(jobs)} jobs in {time.time() - t0:.0f} s")
    tracks = [r for j, r in zip(jobs, out) if j["kind"] == "wh"]
    gs = {j["direction"]: r for j, r in zip(jobs, out) if j["kind"] == "gs"}
    lib = {j["direction"]: r for j, r in zip(jobs, out) if j["kind"] == "library"}
    track = list(reversed(gs[-1])) + gs[1][1:]
    q_range = [track[0]["Q"], track[-1]["Q"]]

    # checks of the GS track
    lib_rows = []
    for d in (-1, 1):
        for c in library_path(d)[1:]:
            st = next((s for s in lib[d] if abs(s["parameter"] - c) <= 1e-12), None)
            mine = next(p for p in track if abs(p["compactness"] - c) <= 1e-12)
            lib_rows.append({"compactness": c, "accepted": bool(st and st["accepted"]),
                             "difference": abs(complex(*mine["omega"]) - complex(*st["omega"])) if st else None})
    above = [p for p in track if p["compactness"] > GS_LINEAR_TOP]
    marks = {round(c, 10) for d in (-1, 1) for c in library_path(d)} | \
        {p["compactness"] for p in above[WINDING_EVERY - 1::WINDING_EVERY]} | {GS_MAX}
    wjobs = [{"kind": "winding", "compactness": p["compactness"], "omega": p["omega"]} for p in track
             if p["compactness"] in marks]

    # the poles, their identities across census radii and their matched points
    label, arrivals, id_conflicts = _identities(cen, tracks)
    poles, conflicts = _poles(cen, tracks, label)
    mjobs = []
    for p in poles:
        if q_range[0] < p["Q"] < q_range[1]:
            i = next(i for i in range(len(track) - 1) if track[i]["Q"] <= p["Q"] < track[i + 1]["Q"])
            mjobs.append({"kind": "match", "r0_over_M": p["r0_over_M"], "parity": p["parity"], "omega": p["omega"],
                          "bracket": [[s["compactness"], s["omega"], s["Q"]] for s in track[i:i + 2]]})
    out = _pool(wjobs + mjobs, workers)
    say(f"  windings and matches: {len(wjobs) + len(mjobs)} jobs in {time.time() - t0:.0f} s")
    windings, matches = out[:len(wjobs)], out[len(wjobs):]
    it = iter(matches)
    for p in poles:
        if q_range[0] < p["Q"] < q_range[1]:
            m = next(it)
            m["verdict"] = verdicts(p["name"], p["parity"], m["delta"], m["u_delta"])
            p["match"] = m

    # the four targets' dominant poles
    dominant = []
    for t in cstar.TARGETS.values():
        doc = json.loads(cstar.out_file(t).read_text(encoding="utf8"))
        lp = complex(*doc["target"]["library_pole"]["omega"])
        hit = [p for p in poles if p["x"] == _x(float(t.key)) and abs(complex(*p["omega"]) - lp) <= SAME_ROOT]
        row = {"target": t.short, "matched_point": t.name, "library_pole": [lp.real, lp.imag],
               "c_from_library_wh_pole": doc["c_star"]["from_library_wh_pole"],
               "stage3_mu_minus_1": doc["c_star"]["mass_ratio_M_WH_over_M_GS"] - 1.0}
        if len(hit) == 1 and hit[0].get("match"):
            m = hit[0]["match"]
            row.update({"pole": hit[0]["name"], "compactness": m["compactness"], "delta": m["delta"],
                        "difference": abs(m["compactness"] - row["c_from_library_wh_pole"])})
        row["state"] = "PASS" if row.get("difference") is not None and row["difference"] <= CSTAR_TOL else "FAIL"
        dominant.append(row)

    ends = Counter(e["reason"] for t in tracks for e in t["ended"].values())
    checks = {
        "census_roots_solved_again": all(s["same_root"] for t in tracks for s in t["start"]),
        "arrivals_are_census_roots": not id_conflicts and all(a["census_root"] for a in arrivals),
        "tracks_agree": not conflicts,
        "tracks_end_only_at_the_region": set(ends) <= {OUTSIDE},
        "gs_Q_increasing": all(b["Q"] > a["Q"] for a, b in zip(track, track[1:])),
        "library_path": all(r["accepted"] and r["difference"] <= SAME_ROOT for r in lib_rows),
        "winding_one": all(w["count"] == 1 for w in windings),
        "dominant_poles": all(r["state"] == "PASS" for r in dominant)}
    doc = {
        "what": "the parity pattern of the four matched points tested at pole level: for each WH pole of the "
                "library's production throat between and beyond the four sampled throats, the GS-axial-0 pole with "
                "its Q and their distance at equal mass (RESULTS.md section 14; pole only, no time evolution)",
        "version": __version__,
        "computed_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "inputs": inputs(),
        "rule": {"declared": "2026-12-19, before any pole other than the four targets' dominant poles was matched "
                             "(module docstring; RESULTS.md section 14)",
                 "tau": TAU, "R1": "odd: |delta| < tau; even: |delta| >= tau",
                 "R2": "WH-odd-1: |delta| < tau; every other pole: |delta| >= tau",
                 "undecided": "|delta| within 3 u_delta of tau, or no usable sigma_num",
                 "delta": "Re omega_WH / Re omega_GS(C_m) - 1, C_m: Q_GS(C_m) = Q_WH",
                 "naming": "WH-<parity>-<j>, j the rank in Re among all census roots at r0/M = 2.0005",
                 "prescription": PRESCRIPTION, "census_radii": list(CENSUS_RADII), "grid_x": xs,
                 "max_log_step": MAX_LOG_STEP, "max_halvings": MAX_HALVINGS, "same_root": SAME_ROOT,
                 "gs_range": [GS_MIN, GS_MAX], "gs_steps": f"{cstar.STEP} to {GS_LINEAR_TOP}, then "
                                                           f"{GS_REL_STEP:g} (1/2 - M/a)",
                 "u_delta": "first-order propagation of sigma_num of both roots (roundoff level 1e-13 |omega| for "
                            "UNQUANTIFIED): an estimate, not a bound"},
        "checks": {k: "PASS" if v else "FAIL" for k, v in checks.items()},
        "gs_track": track,
        "gs_Q_range": q_range,
        "gs_library_path": lib_rows,
        "gs_winding": windings,
        "wh_tracks": [{k: t[k] for k in ("parity", "from", "direction", "start", "ended", "steps", "retries",
                                         "solves")} for t in tracks],
        "wh_solves": dict(sum((Counter(t["solves"]) for t in tracks), Counter())),
        "track_endings": dict(ends),
        "arrivals": arrivals,
        "conflicts": id_conflicts + conflicts,
        "poles": poles,
        "dominant_poles": dominant,
        "summary": _summary(poles, q_range),
        "not_done": ["which pole dominates a response between the sampled throats (that needs time-domain records)",
                     "poles that enter the region below r0/M = 2.0005 or above 2.05",
                     "other GS branches than GS-axial-0, and Q outside the GS track's range"],
        "wall_seconds": time.time() - t0,
    }
    say(f"  done in {time.time() - t0:.0f} s; checks: "
        + ", ".join(f"{k} {v}" for k, v in doc["checks"].items()))
    return doc


def write(out: Path = None, workers: int = 1) -> dict:
    doc = compute(workers=workers)
    out = Path(out) if out else OUT_FILE
    out.write_bytes(cstar.dumps(doc).encode("utf8"))
    print(f"wrote {out}")
    return doc


def compare(stored: dict, new: dict) -> list:
    """Differences between a stored and a recomputed parity document beyond roundoff (empty: they agree)."""
    bad = []
    if stored["inputs"] != new["inputs"]:
        bad.append("inputs: " + ", ".join(k for k in new["inputs"] if stored["inputs"].get(k) != new["inputs"][k]))
    if stored["rule"] != new["rule"]:
        bad.append("rule")
    if stored["checks"] != new["checks"]:
        bad.append(f"checks: stored {stored['checks']}, recomputed {new['checks']}")
    if len(stored["gs_track"]) != len(new["gs_track"]):
        bad.append("GS track length")
    for s, n in zip(stored["gs_track"], new["gs_track"]):
        if abs(complex(*s["omega"]) - complex(*n["omega"])) > 1e-10:
            bad.append(f"GS track root at {n['compactness']}")
    sp = {(p["x"], p["name"]): p for p in stored["poles"]}
    np_ = {(p["x"], p["name"]): p for p in new["poles"]}
    if set(sp) != set(np_):
        bad.append(f"pole set: {len(set(sp) ^ set(np_))} differ")
    for key in sorted(set(sp) & set(np_)):
        s, n = sp[key], np_[key]
        if abs(complex(*s["omega"]) - complex(*n["omega"])) > 1e-9:
            bad.append(f"{key}: root")
        if bool(s.get("match")) != bool(n.get("match")):
            bad.append(f"{key}: matched in one only")
        elif s.get("match"):
            sm, nm = s["match"], n["match"]
            if abs(sm["compactness"] - nm["compactness"]) > 1e-10 or abs(sm["delta"] - nm["delta"]) > 1e-9:
                bad.append(f"{key}: matched point or delta")
            if sm["verdict"] != nm["verdict"]:
                bad.append(f"{key}: verdict")
    for k in ("poles", "matched", "not_matched", "rules", "delta_increases_with_j"):
        if stored["summary"][k] != new["summary"][k]:
            bad.append(f"summary {k}")
    return bad
