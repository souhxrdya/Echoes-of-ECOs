"""A star as a set of masses and springs in the time domain: the hole, the star and its gravastar followed to null infinity with the same body.

    python in_time.py run        three evolutions, about 3000 M after periastron
    python in_time.py compare    against the waves computed at real frequencies
    python in_time.py surface    a stiff gravastar and the stable surface with its three static numbers (limits.py wall), closer orbit; what the surface leaves out
    python in_time.py pmode      two stars after a fast encounter: amplitude of the p mode against equation (11), without any grid in frequency

The surface of the star obeys Psi_x = lambda(t) Psi with t = d^2/dt^2.  All levels up to w = TOP become oscillators q_n'' + w_n^2 q_n = sqrt(g_n) Psi, and
Psi_x = (kappa + n d^2/dt^2) Psi - sum sqrt(g_n) q_n.  Because every g_n is positive, the system conserves energy up to what the waves carry away.
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from stars import HERE, WORKERS, load, save
from interior.waves import Encounter, Exterior, Grid, mode, through, transform
from ladder import ORBITS, Body, RUNS, drive, rational
from encounter.evolve import Body as Mover, Evolution
from encounter.orbit import Orbit
from encounter.radial import Waves, tortoise
from encounters import INV, P, base_panels, nodes

ORBIT, TOP, STEP, AFTER = (7.5, 0.), 3.3, .25, [(1600, .25), (800, .5), (400, 1.), (300, 2.), (300, 4.)]
CASE = ("SLy", .1766)


def springs(name, c):
    """Levels, kappa and n of a star, the error of that description on the band, and the radius."""
    q = Body(name, c)
    t, g = q.polar.inside.levels(TOP**2)
    w, g = np.sqrt(-t.real), g.real
    keep = g > 1e-9*w*w                                                     # weaker ones do nothing and are not resolved
    w, g = w[keep], g[keep]
    rest = lambda s: float(q.polar.inside(s).real) + np.sum(g/(w*w + s))    # noqa: E731
    s = .3**2
    kappa, n = rest(0.), (rest(s) - rest(-s))/(2*s)
    band = -np.linspace(.01, .5, 25)**2
    error = max(abs(rest(s) - kappa - n*s) for s in band)*q.R
    return dict(R=q.R, w=w.tolist(), g=g.tolist(), kappa=kappa, n=n, error=error)


class Star(Evolution):
    """The exterior with a set of oscillators at its left end."""

    def __init__(self, star, parity="polar", **options):
        super().__init__(("ROBIN", float(tortoise(star["R"])), star["kappa"], np.inf), parity, **options)
        from scipy.sparse import bmat, diags
        k, n = len(star["w"]), self.n
        M, K = self.M.tolil(), self.K.tolil()
        M[0, 0] += star["n"]
        side = np.zeros((k, n))
        side[:, 0] = -np.sqrt(star["g"])
        self.M = bmat([[diags(np.ones(k)), None], [None, M]]).tocsr()
        self.K = bmat([[diags(np.square(star["w"])), side], [side.T, K]]).tocsr()
        self.D = bmat([[diags(np.zeros(k)), None], [None, self.D]]).tocsr()
        self.probe = np.hstack([np.zeros((len(self.probe), k)), self.probe])
        self.x, self.n, self.shifted = np.concatenate([np.full(k, self.x[0]), self.x]), n + k, k


def evolve(args):
    kind, what, orbit, after = args
    options = dict(degree=18, size=2., far=1e5, record=(12.,))
    problem = Star(what, **options) if kind == "star" else Evolution(what, "polar", **options)
    u, far, _, _ = problem.drive([Mover(Orbit.unbound(*orbit), 2, 2)], STEP, after)
    return u, far[:, 0]


def source(w):
    """Waves at the horizon of the hole for the smeared body, m = 2 and -2."""
    q = Waves(2, w)
    return [Mover(Orbit.unbound(*ORBIT), 2, m).windowed(q)[0]/q.wronskian() for m in (2, -2)]


def field(grid, r, u):
    """The harmonic m = 2 in time from its transform and that of m = -2."""
    a = transform(grid, r, u)
    return a[:, 0] + np.conj(a[:, 1])


def compare():
    d, q = np.load(RUNS/"in_time.npz"), Body(*CASE)
    pair = next(r for r in load("twins") if (r["matter"], r["c"]) == CASE)
    with ProcessPoolExecutor(WORKERS) as pool:
        horizon = np.array(list(pool.map(source, np.concatenate([nodes(p) for p in base_panels(2)]), chunksize=6)))
    obj, m = tuple(pair["twin"]), pair["twin_mode"]
    grid = Grid(q.lines() + [tuple(m)])
    force, t = np.column_stack([grid.finer(horizon[:, k]) for k in (0, 1)]), -grid.w**2
    u = d["u"]
    keep = (u > -150) & (u < 2500)
    u, change = u[keep], {}
    for name, lam, r in (("star", q.polar, q.R), ("gravastar", rational(obj), 1/obj[1])):
        e = Exterior(r).f["polar"]
        e = np.column_stack([grid.finer(e[:, k]) for k in range(4)])
        change[name] = (d[name] - d["hole"])[keep], field(grid, through(lam(t), e)[:, None]*force, u)
    size = lambda f: float(np.sqrt(np.sum(np.abs(np.gradient(f, u))**2*np.gradient(u))))                 # noqa: E731
    top = np.max(np.abs(change["star"][0]))
    # In the evolution the body is switched on and off far away.  The wave of the hole shown with the results is that of the whole orbit, above w = 0.002.
    whole = Encounter(drive()[[tuple(o) for o in ORBITS].index(ORBIT)], grid)
    whole = field(grid, whole.psi[:, [list(grid.m).index(m) for m in (2, -2)]], u)
    out = {"u": [float(u[0]), float(u[-1])], "largest change over largest wave of the hole": float(top/np.max(np.abs(whole)))}
    for name, (a, b) in change.items():
        out[f"{name}, time against frequency: largest difference, rate"] = [float(np.max(np.abs(a - b))/top), size(a - b)/size(a)]
    for k, name in enumerate(("time", "frequency")):
        a, b = change["star"][k], change["gravastar"][k]
        out[f"star against gravastar, {name}: largest difference, rate"] = [float(np.max(np.abs(a - b))/top), size(a - b)/size(a)]
    out["growth"] = {k: float(np.max(np.abs(d[k][-200:]))/np.max(np.abs(d[k]))) for k in ("star", "gravastar", "hole")}
    pick = (u > -100) & (u < 400)
    out["waves"] = {"u": u[pick][::2], "hole": np.round(whole[pick][::2].real, 6), "peak": float(np.max(np.abs(whole))), "star": np.round(change["star"][0][pick][::2].real, 6), "gravastar": np.round(change["gravastar"][0][pick][::2].real, 6)}
    for k, v in out.items():
        if k != "waves":
            print(k, v)
    save("in_time", out)


def pmode(cases=(("SLy", .15), ("n=1", .15)), orbit=(7.5, .6), after=((1600, .25), (1600, .5))):
    """A line of width g holds the energy (11) if the mode rings with the amplitude 2 g |a_in Psi_H|, m = 2 with exp(-iwu), m = -2 with exp(iwu)."""
    with ProcessPoolExecutor(WORKERS) as pool:
        runs = list(pool.map(evolve, [("hole", ("BH",), orbit, after)] + [("star", springs(*x), orbit, after) for x in cases]))
    u, hole = runs[0]
    whole, out = drive()[[tuple(o) for o in ORBITS].index(orbit)], []
    for case, (_, wave) in zip(cases, runs[1:]):
        lines = Body(*case).lines()
        k = (u > 250) & (u < u[-1] - 5)                                      # the body is switched off, the hole silent
        z = np.array([complex(w, -g) for w, g in lines[:3]])
        A = np.hstack([np.exp(-1j*np.outer(u[k], z)), np.exp(1j*np.outer(u[k], np.conj(z)))])
        a, *_ = np.linalg.lstsq(A, (wave - hole)[k], rcond=None)
        (w, g), grid = lines[1], Grid(lines)
        q, n = Waves(2, w), int(np.argmin(np.abs(grid.w - w)))
        force = [abs(Mover(Orbit.unbound(*orbit), 2, m).windowed(q)[0]/q.wronskian()) for m in (2, -2)]
        true = np.abs(Encounter(whole, grid).horizon[n, [list(grid.m).index(m) for m in (2, -2)]])
        out.append(dict(star=case, orbit=orbit, mode=[w, g], amplitude=[float(abs(a[1])), float(abs(a[4]))], formula=[float(2*g*abs(q.a_in)*f) for f in force],
                        ratio=[float(abs(a[j])/(2*g*abs(q.a_in)*f)) for j, f in zip((1, 4), force)], against_f_mode=float(abs(a[1]/a[0])),
                        left_over=float(np.linalg.norm(A @ a - (wave - hole)[k])/np.linalg.norm((wave - hole)[k])), switched_over_whole_orbit=[float(f/v) for f, v in zip(force, true)]))
        print(out[-1])
    save("p_mode_in_time", out)


def ringing(u, f, start, end, stride=4):
    """Frequency and decay rate of f = a exp(-iwu - gu) + b exp(iwu - gu), from the recursion that three equally spaced values of f obey."""
    k = np.nonzero((u >= start) & (u < end))[0][::stride]
    x, y = u[k], f[k]
    c = np.linalg.lstsq(np.column_stack([y[1:-1], y[:-2]]), y[2:], rcond=None)[0]
    z = np.log(np.roots([1, -c[0], -c[1]]).astype(complex))/np.mean(np.diff(x))
    return [float(np.mean(np.abs(z.imag))), float(-np.mean(z.real))]


def band(u, f, top, start=-60., ramp=60.):
    """Norm of the rate of f after the start, frequencies below top only."""
    x = np.arange(start, u[-1], 1.)
    y = (np.interp(x, u, f.real) + 1j*np.interp(x, u, f.imag))*np.sin(np.pi/2*np.clip((x - start)/ramp, 0, 1))**2
    w = np.linspace(-top, top, 601)
    return float(np.sqrt(np.sum(np.abs(w*(np.exp(1j*w[:, None]*x) @ y))**2)))


def surface(obj=("GS", .30, 1.5), orbit=(5., 0.)):
    row = next(r for r in load("stable_wall") if tuple(r["object"]) == obj)
    s, after = row["surfaces"]["surface from the third number"], AFTER[:3]
    with ProcessPoolExecutor(WORKERS) as pool:
        runs = list(pool.map(evolve, [("hole", ("BH",), orbit, after), ("gravastar", obj, orbit, after), ("star", dict(R=s["r"], w=[], g=[], kappa=s["stiffness"], n=s["inertia"]), orbit, after)]))
    u, hole = runs[0]
    a, b = (r[1] - hole for r in runs[1:])
    size = lambda f, k=slice(None): float(np.sqrt(np.sum((np.abs(np.gradient(f, u))**2*np.gradient(u))[k])))    # noqa: E731
    z = mode(rational(obj), 2, 1/obj[1], row["level"] - 1e-3j)
    top, late = lambda f: float(np.max(np.abs(f))), u > 0                   # noqa: E731   the force is switched on smoothly long before u = 0; its pulse arrives earlier
    out = {"object": obj, "orbit": orbit, "surface": s, "end": float(u[-1]), "change over the wave of the hole": size(a)/size(hole), "difference over the change": size(a - b)/size(a),
           "difference over the change, u > 0": size(a - b, late)/size(a, late), "largest difference over largest wave": top(a - b)/top(hole), "largest difference over largest change": top(a - b)/top(a),
           "difference over the change, |w| < 0.6, u > -60": band(u, a - b, .6)/band(u, a, .6), "difference rings with": ringing(u, a - b, 40., 140.),
           "mode of the gravastar next to its first level": [z.real, -z.imag],
           "largest value in the last 200 M over the largest": [float(np.max(np.abs(f[u > u[-1] - 200]))/np.max(np.abs(f))) for f in (a, b)],
           "frequency domain, all m": dict(zip(("change over the wave of the hole", "difference over the change"),
                                               (x[[tuple(o) for o in row["orbits"]].index(orbit)] for x in (row["size"], row["models"]["surface from the third number"]))))}
    for k, v in out.items():
        print(k, v)
    save("surface_in_time", out)


if __name__ == "__main__":
    t0 = time.time()
    if sys.argv[1] == "run":
        pair = next(r for r in load("twins") if (r["matter"], r["c"]) == CASE)
        star = springs(*CASE)
        print("oscillators", len(star["w"]), "error of lambda R on the band", star["error"], "n/R", star["n"]/star["R"])
        with ProcessPoolExecutor(WORKERS) as pool:
            runs = list(pool.map(evolve, [("hole", ("BH",), ORBIT, AFTER), ("star", star, ORBIT, AFTER), ("gravastar", tuple(pair["twin"]), ORBIT, AFTER)]))
        np.savez(RUNS/"in_time.npz", u=runs[0][0], hole=runs[0][1], star=runs[1][1], gravastar=runs[2][1])
        save("springs", star)
    elif sys.argv[1] in ("surface", "pmode"):
        {"surface": surface, "pmode": pmode}[sys.argv[1]]()
    else:
        compare()
    print(f"{time.time() - t0:.0f} s")
