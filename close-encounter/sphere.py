"""One number for a close encounter: a reflecting sphere with the static response of the object in place of the object (DERIVATION.md, section 11).

    python sphere.py scan        the objects and orbits with which the law was found
    python sphere.py freeze      predictions for other objects and orbits (once, before the next command)
    python sphere.py withheld    the exact waves for them, compared with the committed predictions
    python sphere.py sizes       size of R for spheres of several radii on parabolic orbits: one table for all objects to which the law applies
    python sphere.py same        waves in time of three different objects with the same static response, for the figure
    python sphere.py evolved     objects and their spheres in the time domain, two of them the cases in which the predictions failed

R is the wave of the object minus that of the hole.  All sizes are those of the energy norm, int w^2 |.|^2 dw summed over the harmonics of one parity.
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial

import numpy as np
from scipy.optimize import brentq

from study import HERE, WORKERS, _evolve, bodies, committed, save, spectrum  # first: another stage on the path has a study.py too
from encounter.objects import _near, edge, response, stable, static, transfer
from encounter.radial import Waves, tortoise
from encounter.sphere import radius, same_response, second_order, with_norm
from encounters import Grid, _shape, base_panels, in_time, nodes, panels_for_objects, radiation
from radiation import measure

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
    return " ".join([obj[0]] + [f"{x:g}" for x in obj[1:] if x is not None])


def _pair(objects, l, parity, rates, args):
    """b at the nodes of one panel, as panels_for_objects expects it.  rates None: only for the spheres.  Otherwise also for the objects, for the spheres with
    both static numbers B and N, and the difference in first order: w^2 (N - I) phi^2/(Y^2 W) with the wave phi of the sphere and the static field Y at the edge,
    rates = (N - I)/Y^2."""
    out = {}
    for w in nodes(args[0]):
        wave = Waves(l, w)
        for obj in objects:
            mirror = transfer(same_response(obj, l, parity), wave, parity)
            out.setdefault((obj, "sphere"), []).append((mirror,))
            if rates is not None:
                out.setdefault((obj, "exact"), []).append((transfer(obj, wave, parity),))
            if rates and rates[obj] is not None:
                _, inn, _, away, _ = _near(wave, obj, parity)
                out.setdefault((obj, "first"), []).append((rates[obj]*(w*(inn + mirror*away)[0])**2/wave.wronskian(),))
                out.setdefault((obj, "two"), []).append((with_norm(obj, wave, parity),))
    return {k: np.array(v) for k, v in out.items()}


def _constants(l, parity, obj):
    b, healthy = response(obj, l, parity)[0], obj[0] != "GS" or parity == "axial" or stable(obj, l)
    if obj[0] not in ("GS", "STAR"):                                        # throat or wall: no interior whose norm could be computed here
        return b, radius(b, l, parity), (None,)*3, healthy, None
    norms, (u, _, d, _) = second_order(obj, l, parity), static(l, edge(obj), parity)
    return b, radius(b, l, parity), norms, healthy, (norms[0] - norms[1])/(u + b*d)**2


def waves(pool, objects, orbits, l, parity, exact=True):
    """For every object and orbit with the body outside the object: size of R for its sphere, the estimate of the difference and, if exact, the size of R for the
    object itself, the true difference and its first order."""
    constants = dict(zip(objects, pool.map(partial(_constants, l, parity), objects)))
    work = partial(_pair, objects, l, parity, {obj: q[4] for obj, q in constants.items()} if exact else None)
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
                    r = of[obj, "exact"]
                    cell["R/Psi"], cell["difference"] = size(r), size(r - mirror)/size(r)
                    if delta is not None:
                        cell["difference in first order"] = size(of[obj, "first"])/size(r)
                        cell["difference with two numbers"] = size(r - of[obj, "two"])/size(r)
    return {f"l={l} {parity} {label(obj)}": row for obj, row in out.items()}


def show(rows):
    for name, q in rows.items():
        delta = "" if q["delta"] is None else f" N/I {q['N']/q['I']:.3f} delta {q['delta']:+.3f}"
        print(f"{name:24s} B {q['B']:9.3f} r_B {q['r_B']:.4f} edge {q['edge']:.3f}{delta} | "
              + "  ".join(f"{k}: {100*c.get('R/Psi', c['R/Psi of the sphere']):.2g}% " + (f"{c['difference']:.4f}" if "difference" in c else "")
                          + (f" ({c['estimated difference']:.4f}" + (f", {c['difference in first order']:.4f})" if "difference in first order" in c else ")")
                             if "estimated difference" in c else "") for k, c in q["orbits"].items()), flush=True)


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


def sizes(radii=(2.1, 2.25, 2.5, 3., 3.5), distances=(4.02, 4.2, 4.5, 5., 5.5, 6., 7., 8., 10., 12., 16., 20.)):
    """R/Psi of polar waves."""
    spheres = [("WALL", float(tortoise(r)), None) for r in radii]
    out = {}
    with ProcessPoolExecutor(WORKERS) as pool:
        rows = waves(pool, spheres, [(rp, 0.) for rp in distances], 2, "polar", exact=False)
    for r, q in zip(radii, rows.values()):
        out[f"{r:g}"] = {"B": q["B"], "R/Psi": {k.split("|")[0]: c["R/Psi of the sphere"] for k, c in q["orbits"].items()}}
        print(r, f"B {q['B']:.4g}", "  ".join(f"{k}: {100*v:.3g}%" for k, v in out[f"{r:g}"]["R/Psi"].items()), flush=True)
    save("sphere_sizes.json", out)


def _shell_for(c, b):
    """The gravastar of compactness c whose shell gives the static response b; B falls from infinity to its lowest value over the stable range of v^2."""
    excess = lambda q: response(("GS", c, q), 2, "polar")[0] - b            # noqa: E731
    low = (2 + c)/(2 - 4*c)*(1 - 1e-6)
    if excess(low) > 0:
        raise ValueError("no stable shell of this compactness has so large a response")
    while excess(low) < 0:
        low *= .8
    return "GS", c, brentq(excess, low, low/.8)


def same(orbit=(4.2, 0.)):
    """Gravastars of different size with one static response, against each other and their common sphere: three stiff shells, and a set that contains a soft one."""
    u, out = np.arange(-60., 100.01, .5), {"periastron": orbit[0], "velocity": orbit[1], "u": np.arange(-60., 100.01, .5).tolist()}
    with ProcessPoolExecutor(WORKERS) as pool:
        for b, sizes in ((-60., (.27, .29, .31)), (-30., (.25, .30, .35))):
            objects = [_shell_for(c, b) for c in sizes]
            rows = waves(pool, objects, [orbit], 2, "polar")
            show(rows)
            grid = Grid(panels_for_objects(pool, work=partial(_pair, objects, 2, "polar", {})))
            z = radiation(pool, [_shape(*orbit)])
            horizon, of = grid.finer(z[:, 0, :, 1]), {k: np.concatenate([v[k] for _, _, v in grid.fine]) for k in grid.fine[0][2]}
            out["hole"] = in_time(grid, u, grid.finer(z[:, 0, :, 0]))
            out[f"B={b:g}"] = {"r_B": radius(b, 2, "polar"), "sphere": in_time(grid, u, of[objects[0], "sphere"]*horizon),
                               "objects": [{**{k: q[k] for k in ("edge", "delta")}, "v^2": obj[2], **q["orbits"][f"{orbit[0]:g}|{orbit[1]:g}"],
                                            "wave": in_time(grid, u, of[obj, "exact"]*horizon)} for obj, q in zip(objects, rows.values())]}
    save("sphere_same.json", out)


def evolved():
    """Object, sphere and hole followed in time to null infinity.  The transforms of the two R are compared with b(w) times the wave at the horizon, for the same body,
    which is smeared and switched on and off.  Also: the share of the energy of R above w = 0.4."""
    frequencies, orbits, hole, out = (.05, .1, .2, .3, .4, .5, .6, .7), [(4.2, 0.), (5., .5)], ("BH",), {}
    cases = {"polar": (("GS", .30, 1.5), ("GS", .45, 6.)), "axial": (("GS", .30), ("GS", .44))}
    with ProcessPoolExecutor(WORKERS) as pool:
        z = radiation(pool, [_shape(*q) for q in orbits])
        for parity, objects in cases.items():
            grid = Grid(panels_for_objects(pool, work=partial(_pair, objects, 2, parity, None)))
            pick, share = grid.m % 2 == (parity == "axial"), {}
            for obj in objects:
                mirror = np.concatenate([v[obj, "sphere"][:, 0] for _, _, v in grid.fine])
                for j, q in enumerate(orbits):
                    power = np.sum(np.abs(grid.finer(z[:, j, pick, 1]))**2, axis=1)*grid.weight*np.abs(grid.w*mirror)**2
                    share[obj, q] = float(np.sum(power[grid.w > .4])/np.sum(power))
            pairs = {obj: (obj, same_response(obj, 2, parity)) for obj in objects}
            runs = [hole] + [q for both in pairs.values() for q in both]
            runs = dict(zip(runs, pool.map(_evolve, [(q, parity, orbits, "base") for q in runs])))
            act, wave = bodies({"orbits": orbits}, parity), [Waves(2, w) for w in frequencies]
            horizon = np.array([[body.windowed(w)[0]/w.wronskian() for *_, body in act] for w in wave])
            for obj, both in pairs.items():
                time = [spectrum(measure.subtract(runs[q], runs[hole]), frequencies) for q in both]
                exact = [np.array([[transfer(q, w, parity)] for w in wave])*horizon for q in both]
                error = np.max([np.max(np.abs(t - e), axis=0)/np.max(np.abs(e), axis=0) for t, e in zip(time, exact)], axis=0)
                apart = [np.abs(q[0] - q[1])/np.abs(q[0]) for q in (time, exact)]
                for j, (rp, v, m, _) in enumerate(act):
                    key = f"{parity} {label(obj)} | {rp:g}|{v:g} | m={m}"
                    out[key] = {"frequencies": frequencies, "difference in time": apart[0][:, j].tolist(), "difference": apart[1][:, j].tolist(), "transform error": float(error[j]),
                                "share of the energy above 0.4": share[obj, (rp, v)]}
                    print(f"{key:36s} share above 0.4 {share[obj, (rp, v)]:.4f}, transforms within {error[j]:.0e}; object against sphere", " ".join(f"{a:.4f}/{b:.4f}" for a, b in zip(apart[0][:, j], apart[1][:, j])), flush=True)
    save("sphere_evolved.json", out)


if __name__ == "__main__":
    globals()[sys.argv[1]]()
