"""Predictions for matter, compactness and orbits that were not used before.  l = 2 (damping also for l = 3).

    python withheld.py waves      waves of the hole for four new orbits (kept in runs/, not tracked)
    python withheld.py predict    from the static response, the frequency of the f mode and M/R alone; the damping of the star is neither used nor shown (never writes over the committed file)
    python withheld.py check      the complete stars
    python withheld.py again      the same five stars with a better reference star, after the check
    python withheld.py predict2   five other stars with the better reference star, before their check (never writes over the committed file)
    python withheld.py check2     the complete stars
    python withheld.py why        after the check: what the p modes, which the model leaves out, contribute to its error, and what the reference star says about them

First set: the rest of the response is the axial response of a uniform star and of a polytrope (n = 1, or n = 1/2 above M/R = 0.2) of the same M/R, on the assumption that real matter lies between
them.  The check refuted this above M/R = 0.2.  Second set: the rest is the axial response of the polytrope with the same M/R and the same static response; its index follows from the two numbers.

The frequency of the f mode is an input, so the checks take it from the star they compare with, also for the gravastar with the same numbers.  The committed predictions were made before the layers of nuclear matter were made to meet exactly (interior/matter.py).
Their input frequencies differ from the present ones by up to 2.3e-5, which is not small against the width of a line; their damping rates differ by up to 1.1e-4 and are used as committed.
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from stars import HERE, WORKERS, load, reference, rests, save, with_response
from interior.star import Axial, Polar, Response
from interior.waves import Encounter, Exterior, Grid, OneLevel, hole, quadrupole, tail, through
from ladder import Body, RUNS, in_lines, rational, standin, twin

ORBITS = [(7., 0.), (8.2, .15), (5.9, .45), (10., .75)]
CASES = [("GNH3", .145), ("BGN1H1", .16), ("WFF1", .19), ("FPS", .21), ("ALF4", .27)]
SECOND = [("PS", .13), ("BPAL12", .17), ("H7", .18), ("BBB2", .235), ("AP1", .28)]
# allowed relative errors of the second set, fixed before its check from results/reference.json and the repeated first set, for M/R up to 0.25 and above
ALLOWED = {"damping": (.005, .010), "damping, l = 3": (.005, .010), "waves": (.005, .010), "frequency from B alone": (.001, .001)}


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
    obj, m = twin(q.B, q.z.real, p["c"])
    z, grid = np.load(RUNS/"withheld.npz")["z"], Grid(q.lines() + [(m.real, -m.imag)])
    e, t = exterior(q.R, grid), -grid.w**2
    waves = [Encounter(z[k], grid) for k in orbits(q.R)]
    exact = [x.change({"polar": through(q.polar(t), e)}) for x in waves]
    out = dict(matter=p["matter"], c=p["c"], damping=-q.z.imag, ratio=[g/-q.z.imag for g in p["damping"]], ratio3=[g/-three.z.imag for g in p["damping3"]],
               closed=[p["closed"][0]/-q.z.imag, p["closed"][1]/-three.z.imag], orbits=p["orbits"], p_modes=q.lines()[1:], p_levels=q.shares())
    out["size"] = [grid.energy(v)/grid.energy(x.psi) for v, x in zip(exact, waves)]
    out["error"] = [[grid.energy(x.change({"polar": b}) - v)/grid.energy(v) for x, v in zip(waves, exact)]
                    for b in (through(OneLevel(q.lam0, q.z.real, q.R, f)(t), e) for f in rests(p["c"]))]
    b = through(rational(obj)(t), exterior(1/obj[1], grid))
    out["gravastar"] = [grid.energy(x.change({"polar": b}) - v)/grid.energy(v) for x, v in zip(waves, exact)]
    return out


def predict2(args):
    name, c = args
    q, three = Body(name, c), Body(name, c, 3)
    B, w = q.B, q.z.real                                                     # what is used of the star, with M/R
    index, star = reference(c, B)
    rest, rest3 = (Response(Axial(Polar(star, l, 24))) for l in (2, 3))
    m = OneLevel(q.lam0, w, q.R, rest)
    z, grid = np.load(RUNS/"withheld.npz")["z"], Grid([(w, m.gamma)])
    waves, b = [Encounter(z[k], grid) for k in orbits(q.R)], through(m(-grid.w**2), exterior(q.R, grid))
    return dict(matter=name, c=c, B=B, frequency=w, B3=three.B, frequency3=three.z.real, index=index, damping=m.gamma,
                damping3=OneLevel(three.lam0, three.z.real, q.R, rest3, 3, guess=1e-5).gamma, frequency_from_B_alone=with_response(("n=0.5", B, 2))["mode"][0],
                orbits=[ORBITS[k] for k in orbits(q.R)], size=[grid.energy(x.change({"polar": b}))/grid.energy(x.psi) for x in waves])


def check2(p):
    q, three = Body(p["matter"], p["c"]), Body(p["matter"], p["c"], 3)
    z, grid = np.load(RUNS/"withheld.npz")["z"], Grid(q.lines())
    e, t = exterior(q.R, grid), -grid.w**2
    waves = [Encounter(z[k], grid) for k in orbits(q.R)]
    exact = [x.change({"polar": through(q.polar(t), e)}) for x in waves]
    b = through(OneLevel(q.lam0, q.z.real, q.R, Response(Axial(Polar(reference(p["c"], p["B"])[1], 2, 24))))(t), e)
    error = [grid.energy(x.change({"polar": b}) - v)/grid.energy(v) for x, v in zip(waves, exact)]
    off = {"damping": p["damping"]/-q.z.imag - 1, "damping, l = 3": p["damping3"]/-three.z.imag - 1, "waves": max(error), "frequency from B alone": p["frequency_from_B_alone"]/q.z.real - 1}
    return dict(matter=p["matter"], c=p["c"], damping=-q.z.imag, off=off, within={k: bool(abs(v) <= ALLOWED[k][p["c"] > .25]) for k, v in off.items()},
                orbits=p["orbits"], size=[grid.energy(v)/grid.energy(x.psi) for v, x in zip(exact, waves)], error=error)


def why(p):
    q, z, k = Body(p["matter"], p["c"]), np.load(RUNS/"withheld.npz")["z"], orbits(1/p["c"])
    rest, foreseen = standin(p["c"], p["B"])
    lines, weak = q.lines(), [j for j in q.polar.weak if q.polar.w[j] < .8]
    first = [j for j in weak if q.polar.w[j] > q.polar.w[q.polar.fluid]][:1]
    grid = Grid(lines + foreseen)
    e, t = exterior(q.R, grid), -grid.w**2
    also = lambda levels: lambda s: rest(s) - sum(q.polar.g[j]/(q.polar.w[j]**2 + s) for j in levels)                # noqa: E731
    models = [OneLevel(q.lam0, q.z.real, q.R, f) for f in (rest, also(first), also(weak))]
    out = dict(matter=p["matter"], c=p["c"], index=p["index"], p_modes=lines[1:], p_levels=q.shares(), p_modes_of_reference=foreseen, orbits=[ORBITS[i] for i in k], error=[], with_first_p_level=[], with_p_levels=[], p_lines=[], p_lines_of_reference=[])
    for i in k:
        x = Encounter(z[i], grid)
        exact = x.change({"polar": through(q.polar(t), e)})
        n = grid.energy(exact)
        for name, m in zip(("error", "with_first_p_level", "with_p_levels"), models):
            out[name].append(grid.energy(x.change({"polar": through(m(t), e)}) - exact)/n)
        for name, m in (("p_lines", lines[1:]), ("p_lines_of_reference", foreseen)):
            out[name].append(in_lines(x, grid, m)**.5/n)
    return out


def again(args):
    return check2(predict2(args))


def record(name, rows):
    """The two files of predictions belong to the commits 763eacd and f756a9a, made before the exact calculation.  An existing file stays as it is; what comes out now is only compared with it."""
    if not (HERE/"results"/f"{name}.json").exists():
        return save(name, rows)
    off = [float(np.max(np.abs(np.divide(b["damping"], a["damping"]) - 1))) for a, b in zip(load(name), rows)]
    print(f"{name}.json is a record and was not touched; damping rates now against then:", " ".join(f"{x:.1e}" for x in off))


def show(r):
    if "off" in r:
        print(r["matter"], r["c"], " ".join(f"{k} {v:+.2e} ({'within' if r['within'][k] else 'OUTSIDE'});" for k, v in r["off"].items()), "waves", np.round(r["error"], 5), "R/Psi", np.round(r["size"], 4), flush=True)
    else:
        print(r["matter"], r["c"], f"B {r['B']:.5g} w {r['frequency']:.6f} ({r['frequency_from_B_alone']:.6f} from B alone) index {r['index']:.3f} damping {r['damping']:.5e}, l = 3 {r['damping3']:.5e} R/Psi", np.round(r["size"], 4), flush=True)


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
            record("withheld_prediction", rows)
        elif what in ("again", "predict2", "check2"):
            f, todo, name = {"again": (again, CASES, "withheld_again"), "predict2": (predict2, SECOND, "withheld_prediction_2"),
                             "check2": (check2, load("withheld_prediction_2") if what == "check2" else None, "withheld_check_2")}[what]
            rows = list(pool.map(f, todo))
            for r in rows:
                show(r)
            (record if what == "predict2" else save)(name, rows)
        elif what == "why":
            rows = list(pool.map(why, load("withheld_prediction_2")))
            for r in rows:
                print(r["matter"], r["c"], "p modes", np.round(r["p_modes"], 7).tolist(), "of the reference", np.round(r["p_modes_of_reference"], 7).tolist())
                print("    orbits", r["orbits"], *[f"{n} {np.round(r[n], 5)}" for n in ("error", "p_lines", "p_lines_of_reference", "with_first_p_level", "with_p_levels")])
            save("withheld_why", rows)
        else:
            rows = list(pool.map(check, load("withheld_prediction")))
            for r in rows:
                print(r["matter"], r["c"], "damping predicted/true", np.round(r["ratio"], 4), " l = 3:", np.round(r["ratio3"], 4), " closed formula", np.round(r["closed"], 4), "R/Psi", np.round(r["size"], 4))
                print("    orbits", r["orbits"], "error", *[np.round(x, 4) for x in r["error"]], "gravastar", np.round(r["gravastar"], 4))
            save("withheld_check", rows)
    print(f"{time.time() - t0:.0f} s")
