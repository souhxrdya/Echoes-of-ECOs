"""One number for a close encounter: a reflecting sphere with the static response of the object in place of the object (DERIVATION.md, section 11).

    python sphere.py scan        the objects and orbits with which the law was found
    python sphere.py freeze      predictions for other objects and orbits (once, before the next command)
    python sphere.py withheld    the exact waves for them, compared with the committed predictions

R is the wave of the object minus that of the hole.  All sizes are those of the energy norm, int w^2 |.|^2 dw summed over the harmonics of one parity.
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial

import numpy as np

from study import HERE, WORKERS, committed, save                             # first: another stage on the path has a study.py too
from encounter.objects import edge, response, stable, transfer
from encounter.radial import Waves
from encounter.sphere import radius, same_response, second_order
from encounters import Grid, _shape, base_panels, nodes, panels_for_objects, radiation

SCAN = {"orbits": [(4.2, 0.), (5., 0.), (6., 0.), (8., 0.), (12., 0.), (24., 0.)],
        "polar": [("GS", .20, .5), ("GS", .20, 1.), ("GS", .20, 1.6), ("GS", .30, .5), ("GS", .30, .75), ("GS", .30, .9), ("GS", .30, 1.5), ("GS", .30, 2.5),
                  ("GS", .40, .7), ("GS", .40, .95), ("GS", .40, 1.2), ("GS", .40, 2.), ("GS", .40, 5.), ("GS", .4273, 1.4), ("GS", .4273, 3.), ("GS", .4273, 8.),
                  ("GS", .455, 2.), ("GS", .455, 8.), ("GS", .49, 20.)],
        "axial": [("GS", .20), ("GS", .30), ("GS", .40), ("GS", .4273), ("GS", .455), ("GS", .49), ("STAR", .30), ("STAR", .40), ("WH", 2.1), ("WH", 2.25)]}
WITHHELD = {2: {"orbits": [(4.5, 0.), (5., .5), (6.5, .15), (10., .1), (20., 0.), (30., 0.)],
                "polar": [("GS", .25, .5), ("GS", .25, 1.3), ("GS", .35, .7), ("GS", .35, 1.2), ("GS", .35, 3.), ("GS", .38, 2.5), ("GS", .43, 4.), ("GS", .45, 6.)],
                "axial": [("GS", .25), ("GS", .35), ("GS", .44), ("STAR", .25), ("STAR", .35)]},
            3: {"orbits": [(4.5, 0.), (10., .1)], "polar": [("GS", .35, 3.)], "axial": [("GS", .35), ("STAR", .25)]}}
LARGEST, INNERMOST = .05, 2.05                                               # a prediction is made for estimates up to LARGEST and r_B from INNERMOST on
CLOSE, DISTANT = (0., 2.), (.75, 1.25)                                       # difference over estimate for periastra below 10M and from there on


def label(obj):
    return " ".join([obj[0]] + [f"{x:g}" for x in obj[1:]])


def _pair(objects, l, parity, exact, args):
    """b of the spheres and, if exact, of the objects at the nodes of one panel, as panels_for_objects expects it."""
    out = {}
    for w in nodes(args[0]):
        wave = Waves(l, w)
        for obj in objects:
            out.setdefault((obj, "sphere"), []).append((transfer(same_response(obj, l, parity), wave, parity),))
            if exact:
                out.setdefault((obj, "exact"), []).append((transfer(obj, wave, parity),))
    return {k: np.array(v) for k, v in out.items()}


def _constants(l, parity, obj):
    b = response(obj, l, parity)[0]
    norms = second_order(obj, l, parity) if obj[0] != "WH" else (None,)*3
    return b, radius(b, l, parity), norms, parity == "axial" or stable(obj, l)


def waves(pool, objects, orbits, l, parity, exact=True):
    """For every object and orbit with the body outside the object: size of R for its sphere, the second-order estimate of the difference and, if exact, the size
    of R for the object itself and the true difference."""
    constants = dict(zip(objects, pool.map(partial(_constants, l, parity), objects)))
    work = partial(_pair, objects, l, parity, exact)
    out = {obj: {"edge": edge(obj), "B": q[0], "r_B": q[1], "N": q[2][0], "I": q[2][1], "delta": q[2][2], "no growing mode": q[3], "orbits": {}} for obj, q in constants.items()}
    for scale in sorted({min(1., (12/rp)**1.5) for rp, _ in orbits}, reverse=True):       # beyond 12M the frequencies shrink with those of the orbit
        some = [q for q in orbits if min(1., (12/q[0])**1.5) == scale]
        base = [(a*scale, b*scale) for a, b in base_panels(l)]
        grid = Grid(panels_for_objects(pool, l, work=work, base=base), l, base)
        of = {k: np.concatenate([v[k][:, 0] for _, _, v in grid.fine]) for k in grid.fine[0][2]}
        z = radiation(pool, [_shape(*q) for q in some], l, base)
        pick = (l + grid.m) % 2 == (parity == "axial")
        for j, (rp, v) in enumerate(some):
            far, near = (np.sum(np.abs(grid.finer(z[:, j, pick, k]))**2, axis=1)*grid.weight*grid.w**2 for k in (0, 1))
            size = lambda q: float(np.sqrt(np.sum(near*np.abs(q)**2)/np.sum(far)))        # noqa: E731
            for obj in objects:
                if rp <= edge(obj):
                    continue
                mirror, delta = of[obj, "sphere"], out[obj]["delta"]
                cell = out[obj]["orbits"][f"{rp:g}|{v:g}"] = {"periastron": rp, "R/Psi of the sphere": size(mirror)}
                if delta is not None:
                    cell["estimated difference"] = abs(delta)*size(grid.w**2*mirror)/size(mirror)
                if exact:
                    cell["R/Psi"], cell["difference"] = size(of[obj, "exact"]), size(of[obj, "exact"] - mirror)/size(of[obj, "exact"])
    return {f"l={l} {parity} {label(obj)}": row for obj, row in out.items()}


def show(rows):
    for name, q in rows.items():
        delta = "" if q["delta"] is None else f" N/I {q['N']/q['I']:.3f} delta {q['delta']:+.3f}"
        print(f"{name:24s} B {q['B']:9.3f} r_B {q['r_B']:.4f} edge {q['edge']:.3f}{delta} | "
              + "  ".join(f"{k}: {100*c.get('R/Psi', c['R/Psi of the sphere']):.2g}% " + (f"{c['difference']:.4f}" if "difference" in c else "")
                          + (f" ({c['estimated difference']:.4f})" if "estimated difference" in c else "") for k, c in q["orbits"].items()), flush=True)


def scan():
    out = {}
    with ProcessPoolExecutor(WORKERS) as pool:
        for parity in ("polar", "axial"):
            rows = waves(pool, SCAN[parity], SCAN["orbits"], 2, parity)
            show(rows)
            out.update(rows)
    save("sphere_scan.json", out)


def every(exact):
    out = {}
    with ProcessPoolExecutor(WORKERS) as pool:
        for l, cases in WITHHELD.items():
            for parity in ("polar", "axial"):
                out.update(waves(pool, cases[parity], cases["orbits"], l, parity, exact))
    return out


def freeze():
    if (HERE/"results"/"sphere_predictions.json").exists():
        raise SystemExit("the predictions exist already")
    rows = every(False)
    for q in rows.values():
        for c in q["orbits"].values():
            claimed = q["r_B"] >= INNERMOST and c["estimated difference"] <= LARGEST and q["no growing mode"]
            limits = CLOSE if c["periastron"] < 10 else DISTANT
            c["predicted difference"] = [q*c["estimated difference"] for q in limits] if claimed else None
    show(rows)
    save("sphere_predictions.json", rows)


def withheld():
    predicted, rows, tally = committed("sphere_predictions.json"), every(True), {}
    for name, q in rows.items():
        for k, c in q["orbits"].items():
            limits = c["predicted difference"] = predicted[name]["orbits"][k]["predicted difference"]
            c["verdict"] = "no prediction" if limits is None else "within" if limits[0] <= c["difference"] <= limits[1] else "outside"
            tally[c["verdict"]] = tally.get(c["verdict"], 0) + 1
    show(rows)
    print(tally)
    save("sphere_withheld.json", {"tally": tally, "cases": rows})


if __name__ == "__main__":
    globals()[sys.argv[1]]()
