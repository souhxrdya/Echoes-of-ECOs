"""Which encounter shows an object without a horizon best?  Orbits that approach capture, l = 2.

    python whirl.py waves      waves of the hole for 24 orbits, two speeds at infinity (kept in runs/, not tracked)
    python whirl.py approach   change of the wave against the distance from capture, the value for the unstable circular orbit and the growth formula
    python whirl.py speeds     value for the unstable circular orbit against the speed at infinity
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.integrate import quad

from stars import HERE, WORKERS, save
from interior.waves import hole, lowest
from ladder import first_level, rational
from encounter.objects import transfer
from encounter.orbit import source
from encounter.radial import Waves
from encounters import Grid, _shape, base_panels, critical

OBJECTS = {"C=0.40 v2=0.9": ("GS", .40, .9), "C=0.35 v2=0.7": ("GS", .35, .7), "C=0.30 v2=0.9": ("GS", .30, .9)}
STEPS = [2., 1., .5, .2, .1, .05, .02, .01, .005, .002, .001, .0003]
SPEEDS = [0., .51]
RUNS = HERE/"runs"


class Circle:
    """Energy and momentum of the unstable circular orbit; enough for the source at rest in r."""
    e = 0.

    def __init__(self, r):
        k = np.sqrt(1 - 3/r)
        self.energy, self.momentum, self.r, self.omega = (1 - 2/r)/k, np.sqrt(r)/k, r, r**-1.5


def circling(obj, v, l=2):
    """Per unit time on the circular orbit: energies (without the common factor) of the hole's wave and of the change, their ratio in amplitude, and b of m = 2."""
    o, e = Circle(critical(v)), np.zeros(2)
    for m in range(1, l + 1):
        w = m*o.omega
        q, p, at = Waves(l, w), "axial" if (l + m) % 2 else "polar", np.array([o.r])
        z_in, z_out = (complex(source(o, l, m, w, at, 0., *f)[0])/q.wronskian() for f in (q.inn(at, p), q.out(at, p)))
        b = transfer(obj, q, p)
        e += w*w*np.array([abs(z_in)**2, abs(b*z_out)**2])
    return dict(speed=v, radius=o.r, frequency=2*o.omega, power=e, ratio=np.sqrt(e[1]/e[0]), b=abs(b))


def turns(p, e):
    """Angle swept on the whole unbound orbit, in units of 2 pi."""
    return quad(lambda c: np.sqrt(p/(p - 6 - 2*e*np.cos(c))), 0, np.arccos(-1/e), limit=400)[0]/np.pi


def beat(limit, duration, resonance):
    """R/Psi of a resonance w - i g driven at 2 Omega_c for a finite time."""
    k, g = -resonance.imag - 1j*(limit["frequency"] - resonance.real), -resonance.imag
    return float(limit["ratio"]*np.sqrt(max(1 - np.real((1 - np.exp(-k*duration))/k**2)*abs(k)**2/(g*duration), 0.)))


def _b(args):
    w, objs = args
    q = Waves(2, w)
    return [[transfer(o, q, p) for p in ("axial", "polar")] for o in objs]


def approach(pool):
    """Energy of the wave of the hole and of the change for every orbit; the lines are 0.003 and wider, so the coarse panels are halved twice."""
    z = np.load(RUNS/"whirl.npz")["z"]
    base = base_panels(2)
    fine = [((a + (b - a)*k/4, a + (b - a)*(k + 1)/4), i, None) for i, (a, b) in enumerate(base) for k in range(4)]
    grid = Grid(fine)
    b = np.array(list(pool.map(_b, [(w, list(OBJECTS.values())) for w in grid.w], chunksize=8)))
    out = {}
    for n, (name, obj) in enumerate(OBJECTS.items()):
        out[name], lam = [], rational(obj)
        z0 = lowest(lam, 2, 1/obj[1], first_level(lam, 1/obj[1]))
        for s, v in enumerate(SPEEDS):
            limit = circling(obj, v)
            rows = []
            for k, step in enumerate(STEPS):
                x = z[s*len(STEPS) + k]
                psi, hor = grid.finer(x[..., 0]), grid.finer(x[..., 1])
                pick = np.column_stack([b[:, n, 0 if m % 2 else 1] for m in grid.m])
                e = [2/(2*np.pi)*np.sum(grid.weight*grid.w**2 @ np.abs(f)**2) for f in (psi, pick*hor)]
                rows.append(dict(step=step, turns=turns(*_shape(critical(v) + step, v)), energy=e, ratio=float(np.sqrt(e[1]/e[0]))))
            t = [2*np.pi*r["turns"]/(limit["frequency"]/2) for r in rows[-2:]]
            growth = (rows[-1]["energy"][0] - rows[-2]["energy"][0])/(t[1] - t[0])                 # energy per time of circling
            for r in rows:
                r["duration"] = r["energy"][0]/growth
                r["formula"] = beat(limit, r["duration"], z0)
            out[name].append(dict(speed=v, mode=[z0.real, -z0.imag], limit=limit, growth_over_power=growth/limit["power"][0], rows=rows))
    return out


if __name__ == "__main__":
    what, t0 = sys.argv[1], time.time()
    RUNS.mkdir(exist_ok=True)
    with ProcessPoolExecutor(WORKERS) as pool:
        if what == "waves":
            np.savez(RUNS/"whirl.npz", z=hole(pool, [(critical(v) + s, v) for v in SPEEDS for s in STEPS]))
        elif what == "speeds":
            speeds = np.linspace(0, .9, 91)
            flat = list(pool.map(circling, *zip(*[(o, float(v)) for o in OBJECTS.values() for v in speeds]), chunksize=8))
            rows = {n: flat[i*len(speeds):(i + 1)*len(speeds)] for i, n in enumerate(OBJECTS)}
            for n, r in rows.items():
                k = int(np.argmax([x["ratio"] for x in r]))
                print(n, "largest", r[k])
            save("whirl_speeds", rows)
        elif what == "approach":
            data = approach(pool)
            for n, r in data.items():
                for x in r:
                    print(n, "v", x["speed"], "limit", round(float(x["limit"]["ratio"]), 4), "growth/power", round(float(x["growth_over_power"]), 5), " ".join(f"{y['turns']:.2f}:{y['ratio']:.4f}/{y['formula']:.4f}" for y in x["rows"]))
            save("whirl_approach", data)
    print(f"{time.time() - t0:.0f} s")
