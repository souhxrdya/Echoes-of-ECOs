"""Encounters of a small body with a compact object: predictions, evolutions, and what the object changes.

    python study.py develop                 cases used to set up the method
    python study.py freeze                  predictions for the withheld cases (once, before they are evolved)
    python study.py withheld axial|polar    the evolutions, compared with the committed predictions

Results go to results/.  At most three processes; set OMP_NUM_THREADS=1.
"""
import json
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.interpolate import make_interp_spline

from encounter.evolve import Body, Evolution
from encounter.objects import decaying, response, stable, transfer
from encounter.orbit import Orbit
from encounter.radial import Waves, tortoise
from radiation import measure

HERE = Path(__file__).resolve().parent
WORKERS = 3
OBSERVERS = (12., 34.)                                                      # x of the recorded points
FREQUENCIES = (.02, .05, .1, .15, .2, .25, .3, .4)                          # where complete transforms are compared
AFTER = [(1200, .25), (800, .5), (400, 1.), (300, 2.), (300, 4.)]           # steps once the body has stopped acting
STEP = .25
VARIANTS = {"base": {}, "elements": {"degree": 20, "size": 1.6}, "time step": {"halve": True},
            "slices": {"reach": 68., "x_in": 1.2, "far": 3e5}}
HARMONICS = {"axial": (1,), "polar": (2, 0)}
DEVELOPMENT = {"orbits": [(4.4, .1)],
               "axial": {"GS 0.4273": ("GS", .4273), "wall -7.3": ("WALL", -7.3, 3.)},
               "polar": {"GS 0.30": ("GS", .30, .9), "wall -7.3": ("WALL", -7.3, 3.)}}
WITHHELD = {"orbits": [(4.15, 0.), (5.3, .25), (7.2, 0.)],
            "axial": {"GS 0.435": ("GS", .435), "WH 2.25": ("WH", 2.25), "wall -5.1": ("WALL", -5.1, 2.2)},
            "polar": {"GS 0.33": ("GS", .33, .8), "sphere 0.4": ("WALL", .4, None), "wall -5.1": ("WALL", -5.1, 2.2)}}


def save(name, content):
    path = HERE/"results"/name
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(content, indent=1) + "\n", encoding="utf-8", newline="\n")
    print("wrote", path.relative_to(HERE))


def load(name):
    return json.loads((HERE/"results"/name).read_text(encoding="utf-8"))


def bodies(cases, parity, l=2):
    return [(rp, v, m, Body(Orbit.unbound(rp, v), l, m)) for rp, v in cases["orbits"] for m in HARMONICS[parity]]


def pair(z):
    return [float(np.real(z)), float(np.imag(z))]


# ------------------------------------------------------------------------------------------------------------ predictions
def predict(cases):
    """From static solutions along the orbit: q0 = B J, q1 = alpha J - B J1, with J = int int D S and J1 = int int t D S.

    The second moment at null infinity is (2/15) q0, the third -(2/5) q1 after the logarithm, the integrals at a fixed place are
    int R dt = D q0/5 and int t R dt = -D q1/5.  ``target``: precision that a measured number has to reach to count.
    ``transform``: b(w) times the wave at the horizon of the hole."""
    out = {}
    for parity in ("axial", "polar"):
        waves = [Waves(2, w) for w in FREQUENCIES]
        sources = bodies(cases, parity)
        static = [body.windowed(None, static=lambda r: decaying(2, r, parity)) for *_, body in sources]
        size = [sizes(body, parity) for *_, body in sources]
        at_hole = [[body.windowed(w)[0]/w.wronskian() for w in waves] for *_, body in sources]
        places = decaying(2, _radius(np.array(OBSERVERS)), parity)[0]
        for name, obj in cases[parity].items():
            if parity == "polar" and obj[0] == "GS" and not stable(obj):
                raise ValueError(f"{name} has a growing mode")
            b, a = response(obj, 2, parity)
            alpha = (64 - a)/5
            passed = [transfer(obj, w, parity) for w in waves]
            for (rp, v, m, _), (j, j1), (s, s1), horizon in zip(sources, static, size, at_hole):
                q0, q1 = b*j, alpha*j - b*j1
                s0, s1 = max(abs(b), 1)*s, max(abs(alpha), 1)*s + max(abs(b), 1)*s1
                numbers = {"m0": [0., 0.], "m1": [0., 0.], "q0": pair(q0), "q1": pair(q1)}
                target = {"m0": 1e-9*s0, "m1": 1e-6*s0, "q0": 1e-4*s0, "q1": 1e-3*s1}
                for x, d in zip(OBSERVERS, places):
                    numbers.update({f"M0({x:g})": pair(q0*d/5), f"M1({x:g})": pair(-q1*d/5)})
                    target.update({f"M0({x:g})": 1e-7*s0*d/5, f"M1({x:g})": 1e-7*s1*d/5})
                out["|".join((parity, name, f"{rp:g}", f"{v:g}", str(m)))] = {
                    "B": b, "A": a, "J": pair(j), "J1": pair(j1), "numbers": numbers, "target": target,
                    "transform": [pair(t*h) for t, h in zip(passed, horizon)]}
    return out


def _radius(x):
    from radiation.evolve import radius
    return radius(x)[0]


def sizes(body, parity):
    """int |a D + b D'| dt and int |t (a D + b D') + c D| dt: what q0/B and q1 would be without cancellation along the orbit."""
    from encounter.evolve import window
    from encounter.orbit import panels, strength
    t, h = panels(np.linspace(-body.end, body.end, 111)*(1 - 1e-15))
    dt, t = (h[:, None]*np.polynomial.legendre.leggauss(t.shape[1])[1]).ravel(), t.ravel()
    r, v, _ = body.at(t)
    a, b, c = strength(body.orbit, body.l, body.m, r, v)
    d, dd = decaying(body.l, r, parity)
    w = window(t, body.full, body.end)[0]*dt
    return float(np.sum(w*np.abs(a*d + b*dd))), float(np.sum(w*np.abs(t*(a*d + b*dd) + c*d)))


# ------------------------------------------------------------------------------------------------------------- evolutions
def _evolve(args):
    obj, parity, orbits, variant = args
    options = dict(VARIANTS[variant])
    halve = options.pop("halve", False)
    options = {"degree": 18, "size": 2., "far": 1e5, **options}
    act = [body for *_, body in bodies({"orbits": orbits}, parity)]
    problem = Evolution(obj, parity, record=OBSERVERS, **options)
    stages = [(2*n, dt/2) for n, dt in AFTER] if halve else AFTER
    step = STEP/2 if halve else STEP
    u, far, near, _ = problem.drive(act, step, stages)
    split = lambda z: np.stack([z.real, z.imag], axis=-1).reshape(*z.shape[:-1], -1)      # noqa: E731   columns re, im, re, im ...
    n = len(u) - 1 - sum(k for k, _ in stages)
    return u, split(far), split(near), [(n, 2*max(b.end for b in act)/n)] + stages, problem.scri


def spectrum(run, frequencies=FREQUENCIES):
    """int exp(i w u) R du of the whole record for the columns re, im of every body."""
    x, g = np.polynomial.legendre.leggauss(8)
    u, far, _, stages, _ = run
    total, i = 0., 0
    for n, dt in stages:
        s = u[i:i+n+1]
        q = (s[:-1, None] + dt/2*(1 + x)).ravel()
        v = make_interp_spline(s, far[i:i+n+1], k=7)(q)*np.tile(g, n)[:, None]*dt/2
        total = total + np.exp(1j*np.outer(frequencies, q)) @ v
        i += n
    return total[:, ::2] + 1j*total[:, 1::2]


def compare(cases, parity, predictions, label):
    """Evolve every object and the hole in all variants and set the measured numbers beside the predicted ones."""
    start = time.time()
    objects = {"hole": ("BH",), **cases[parity]}
    jobs = [(obj, parity, cases["orbits"], v) for obj in objects.values() for v in VARIANTS]
    with ProcessPoolExecutor(WORKERS) as pool:
        runs = dict(zip([(n, v) for n in objects for v in VARIANTS], pool.map(_evolve, jobs)))
    print(f"{len(jobs)} evolutions, {time.time() - start:.0f} s", flush=True)
    keys, table = [(rp, v, m) for rp, v in cases["orbits"] for m in HARMONICS[parity]], {}
    for name in cases[parity]:
        extra = {v: measure.subtract(runs[name, v], runs["hole", v]) for v in VARIANTS}
        found = measure.measured({v: measure.running(r) for v, r in extra.items()})
        rounding(found, extra["base"])
        waves = {v: spectrum(r) for v, r in extra.items()}
        spread = sum(np.abs(w - waves["base"]) for w in waves.values())
        for k, (rp, v, m) in enumerate(keys):
            key = "|".join((parity, name, f"{rp:g}", f"{v:g}", str(m)))
            p = predictions[key]
            value, error = found["value"][:, 2*k:2*k+2].copy(), found["uncertainty"][:, 2*k:2*k+2].copy()
            if parity == "polar":                                          # T(polar) = T(axial) (1 - s/2)
                value[5] += value[4]/2
                error[5] += error[4]/2
            columns = [0, 1, 4, 5, 6, 7, 8, 9]
            rows = {}
            for i, n in zip(columns, p["numbers"]):
                target = p["target"][n]
                rows[n] = {"measured": value[i].tolist(), "uncertainty": error[i].tolist(), "end": found["end"][i, 2*k:2*k+2].tolist(),
                           "verdict": [measure.verdict(value[i, c], error[i, c], p["numbers"][n][c], target) for c in (0, 1)]}
            exact = np.array([complex(*z) for z in p["transform"]])
            table[key] = {"numbers": rows, "transform": [pair(z) for z in waves["base"][:, k]],
                          "transform uncertainty": spread[:, k].tolist(),
                          "transform error": (np.abs(waves["base"][:, k] - exact)/np.max(np.abs(exact))).tolist()}
    save(label, table)
    show(label, predictions)


def rounding(found, run):
    """The field at a fixed place has died out in the last fifth of the record; what is left there is rounding.  Its size, taken
    over the whole record, is added to the uncertainty of the two time integrals (rows 6, 7 and 8, 9)."""
    u, _, near, _, scri = run
    late = u > u[-1] - .2*(u[-1] - u[0])
    level = np.sqrt(np.mean(near[late]**2, axis=0))
    for i in range(near.shape[1]):
        for k in (0, 1):
            found["uncertainty"][6+2*i+k] += level[i]*(found["end"][6+2*i+k] + scri)**(k + 1)/(k + 1)


def show(label, predictions):
    count = {}
    for key, row in load(label).items():
        p = predictions[key]["numbers"]
        parts = []
        for n in ("q0", "q1", "M0(12)", "M1(12)"):
            z, e = row["numbers"][n], p[n]
            d = max(abs(z["measured"][c] - e[c]) for c in (0, 1))/(np.hypot(*e) or 1)
            parts.append(f"{n} {d:.0e}")
        for n, z in row["numbers"].items():
            for v in z["verdict"]:
                count[v] = count.get(v, 0) + 1
        bad = [f"{n}[{'re' if c == 0 else 'im'}] {v}" for n, z in row["numbers"].items() for c, v in enumerate(z["verdict"]) if v != "agreement"]
        print(f"{key:32s} relative differences: {'  '.join(parts)}  transform {max(row['transform error']):.0e}", "|", ", ".join(bad))
    print(count)


def committed(name):
    path = f"results/{name}"
    known = subprocess.run(["git", "ls-files", "--error-unmatch", path], cwd=HERE, capture_output=True).returncode == 0
    if not known or subprocess.run(["git", "diff", "--quiet", "HEAD", "--", path], cwd=HERE).returncode:
        raise SystemExit(f"{path} must be committed and unchanged before these cases are evolved")
    return load(name)


def develop():
    predictions = predict(DEVELOPMENT)
    save("development_predictions.json", predictions)
    for parity in ("axial", "polar"):
        compare(DEVELOPMENT, parity, predictions, f"development_{parity}.json")


def freeze():
    if (HERE/"results"/"predictions.json").exists():
        raise SystemExit("the predictions exist already")
    save("predictions.json", predict(WITHHELD))


def withheld(parity):
    compare(WITHHELD, parity, committed("predictions.json"), f"withheld_{parity}.json")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
