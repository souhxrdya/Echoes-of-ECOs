"""Predictions for matter, compactness and orbits that were not used before.  l = 2 (damping also for l = 3).

    python withheld.py waves      waves of the hole for four new orbits (kept in runs/, not tracked)
    python withheld.py predict    from the static response, the frequency of the f mode and M/R alone; the damping of the star is neither used nor shown
    python withheld.py check      the complete stars

The rest of the response is taken from the axial response of a uniform star and of a polytrope (n = 1, or n = 1/2 above M/R = 0.2) of the same M/R: real matter lies between them.
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from stars import WORKERS, load, rests, save
from interior.waves import Encounter, Exterior, Grid, OneLevel, hole, quadrupole, tail, through
from ladder import Body, RUNS, rational, twin

ORBITS = [(7., 0.), (8.2, .15), (5.9, .45), (10., .75)]
CASES = [("GNH3", .145), ("BGN1H1", .16), ("WFF1", .19), ("FPS", .21), ("ALF4", .27)]


def orbits(R):
    return [k for k, (rp, _) in enumerate(ORBITS) if rp > 1.08*R]


def exterior(r, grid):
    e = Exterior(r).f["polar"]
    return np.column_stack([grid.finer(e[:, k]) for k in range(4)])


def predict(args):
    name, c = args
    q, three = Body(name, c), Body(name, c, 3)
    B, w = q.B, q.z.real                                                     # what is used of the star, with M/R
    out = dict(matter=name, c=c, B=B, frequency=w, B3=three.B, frequency3=three.z.real)
    models = [OneLevel(q.lam0, w, q.R, f) for f in rests(c)]
    out["damping"] = [m.gamma for m in models]
    out["damping3"] = [OneLevel(three.lam0, three.z.real, q.R, f, 3, guess=1e-5).gamma for f in rests(c, 3)]
    out["closed"] = [quadrupole(B, w)*tail(w), quadrupole(three.B, three.z.real, 3)*tail(three.z.real, 3)]
    middle = float(np.mean(out["damping"]))
    z, grid = np.load(RUNS/"withheld.npz")["z"], Grid([(w, middle)])
    e, t = exterior(q.R, grid), -grid.w**2
    waves = [Encounter(z[k], grid) for k in orbits(q.R)]
    one, two = ([x.change({"polar": through(m(t), e)}) for x in waves] for m in models)
    out["orbits"] = [ORBITS[k] for k in orbits(q.R)]
    out["size"] = [[grid.energy(v)/grid.energy(x.psi) for v, x in zip(r, waves)] for r in (one, two)]
    out["model against model"] = [grid.energy(a - b)/grid.energy(b) for a, b in zip(one, two)]
    obj, m = twin(B, w, c)                                                    # gravastar with the same two numbers
    out["gravastar"] = dict(object=obj, mode=[m.real, -m.imag])
    return out


def check(p):
    q, three = Body(p["matter"], p["c"]), Body(p["matter"], p["c"], 3)
    obj, m = tuple(p["gravastar"]["object"]), p["gravastar"]["mode"]
    z, grid = np.load(RUNS/"withheld.npz")["z"], Grid([(q.z.real, -q.z.imag), tuple(m)])
    e, t = exterior(q.R, grid), -grid.w**2
    waves = [Encounter(z[k], grid) for k in orbits(q.R)]
    exact = [x.change({"polar": through(q.polar(t), e)}) for x in waves]
    out = dict(matter=p["matter"], c=p["c"], damping=-q.z.imag, ratio=[g/-q.z.imag for g in p["damping"]], ratio3=[g/-three.z.imag for g in p["damping3"]],
               closed=[p["closed"][0]/-q.z.imag, p["closed"][1]/-three.z.imag], orbits=p["orbits"])
    out["size"] = [grid.energy(v)/grid.energy(x.psi) for v, x in zip(exact, waves)]
    out["error"] = [[grid.energy(x.change({"polar": b}) - v)/grid.energy(v) for x, v in zip(waves, exact)]
                    for b in (through(OneLevel(q.lam0, p["frequency"], q.R, f)(t), e) for f in rests(p["c"]))]
    b = through(rational(obj)(t), exterior(1/obj[1], grid))
    out["gravastar"] = [grid.energy(x.change({"polar": b}) - v)/grid.energy(v) for x, v in zip(waves, exact)]
    return out


if __name__ == "__main__":
    what, t0 = sys.argv[1], time.time()
    with ProcessPoolExecutor(WORKERS) as pool:
        if what == "waves":
            np.savez(RUNS/"withheld.npz", z=hole(pool, ORBITS))
        elif what == "predict":
            rows = list(pool.map(predict, CASES))
            for r in rows:
                print(r["matter"], r["c"], f"B {r['B']:.5g} w {r['frequency']:.6f}  damping between {r['damping'][1]:.4e} and {r['damping'][0]:.4e};  l = 3: {r['damping3'][1]:.4e} and {r['damping3'][0]:.4e};  closed formula {r['closed'][0]:.4e}, {r['closed'][1]:.4e}")
                print("    orbits", r["orbits"], "R/Psi", np.round(r["size"][0], 4), "model against model", np.round(r["model against model"], 4), "gravastar", r["gravastar"])
            save("withheld_prediction", rows)
        else:
            rows = list(pool.map(check, load("withheld_prediction")))
            for r in rows:
                print(r["matter"], r["c"], "damping predicted/true", np.round(r["ratio"], 4), " l = 3:", np.round(r["ratio3"], 4), " closed formula", np.round(r["closed"], 4), "R/Psi", np.round(r["size"], 4))
                print("    orbits", r["orbits"], "error", *[np.round(x, 4) for x in r["error"]], "gravastar", np.round(r["gravastar"], 4))
            save("withheld_check", rows)
    print(f"{time.time() - t0:.0f} s")
