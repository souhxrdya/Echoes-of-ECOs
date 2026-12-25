"""Long inspirals into objects with a surface near the horizon, and what a fit that knows only black-hole templates makes of them.  Usage: python inspiral.py depth | reflectivity | limit | rotating | caught | library

The body has mass q (object: 1).  Phases are those of the l = m = 2 wave, twice the orbital phase, against the same inspiral into a hole.  A fit is allowed to absorb what other unknown numbers of the
binary can imitate: a start time, a start phase, a shift of the frequency and one of its rate, i.e. {1, Om, t Om, phase}.  All statements are about the model: test body, linear waves, equatorial
circular orbits.  They are not detection forecasts."""
import store
import sys
from multiprocessing import Pool

import numpy as np
from circular import Pair, place
from encounter.objects import response, stable, transfer
from encounter.radial import shift
from kerr import Mode
from lines import Lines, Orbits, energy_slope, follow
from scipy.integrate import cumulative_simpson, cumulative_trapezoid
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize_scalar
from surfaces import centre, gravastar, mirror, partial, thermal

HARMONICS = [(l, m) for l in range(2, 7) for m in range(1, l + 1)]
RINGING = [(2, 2), (2, 1), (3, 3), (3, 2)]                                  # more than 0.2 % of the heating somewhere
LENGTH = 6e6


def outer(q):
    """Radius from which the inspiral to r = 6.1 takes LENGTH."""
    w = Orbits(12., 6.1, HARMONICS, nodes=24)
    t = cumulative_trapezoid(energy_slope(w.om)/(w.far.sum(0) + w.hole.sum(0))/q, w.om, initial=0)
    return float(np.interp(t[-1] - LENGTH, t, w.om))**(-2/3) if t[-1] > LENGTH else 12.


def smooth(o, q, heat):
    """Time and orbital phase against frequency for the heating  heat x F_H  without lines."""
    s = energy_slope(o.om)/(o.far.sum(0) + heat*o.hole.sum(0))/q
    return cumulative_simpson(s, x=o.om, initial=0), cumulative_simpson(s*o.om, x=o.om, initial=0)


def against(o, q, path):
    """Phase of the wave against the hole for (time, phase), what remains after the fit, and the strength of heating that a template with  heat x F_H  finds."""
    th, ph = smooth(o, q, 1.)
    tn, pn = smooth(o, q, 0.)
    t = np.linspace(0, min(path[0][-1], th[-1], tn[-1])*(1 - 1e-6), 3000)
    hole, om = CubicSpline(th, ph)(t), CubicSpline(th, o.om)(t)
    a = np.stack([np.ones_like(t), om, t*om, hole], 1)
    a = a/np.abs(a).max(0)
    none, mine = 2*(CubicSpline(tn, pn)(t) - hole), 2*(CubicSpline(*path)(t) - hole)
    rest = lambda y, b: y - b @ np.linalg.lstsq(b, y, rcond=None)[0]        # noqa: E731
    b = np.c_[a, none/np.abs(none).max()]
    c = np.linalg.lstsq(b, mine, rcond=None)[0]
    return {"at the end": mine[-1], "after the fit": np.abs(rest(mine, a)).max(), "no heating, at the end": none[-1], "no heating, after the fit": np.abs(rest(none, a)).max(),
            "fitted heating": 1 - c[-1]/np.abs(none).max(), "left with fitted heating": np.abs(mine - b @ c).max()}


def _run(job):
    q, eps, size = job
    o = _run.table[q]
    lines = {HARMONICS.index(h): Lines(o, HARMONICS.index(h), partial(place(eps), -size) if size < 1 else mirror(place(eps))) for h in RINGING}
    d = follow(o, lines, q=q, step=100.)
    two = lines[HARMONICS.index((2, 2))]
    row = {"q": q, "eps": eps, "|K|": size, "l = m = 2 lines passed": int(two.inside.sum()), "time": d[-1, 0], "energy taken over M": q*q*d[-1, 3]}
    row |= against(o, q, (np.r_[0, d[:, 0]], np.r_[0, d[:, 2]]))
    if size < 1:                                                            # what a template with the heating (1 - |K|^2) F_H predicts
        row["(1 - |K|^2) F_H, at the end"] = against(o, q, smooth(o, q, 1 - size**2))["at the end"]
    return row


def _table(q):
    return q, Orbits(outer(q), 6.1, HARMONICS, nodes=24)


def _start(table):
    _run.table = table


def _all(jobs, qs):
    with Pool(store.WORKERS) as pool:
        table = dict(pool.map(_table, qs))
    with Pool(store.WORKERS, _start, (table,)) as pool:
        return pool.map(_run, jobs, chunksize=4)


def depth():
    """Perfect mirrors at random depths: how the phase differs from that of a hole, against the number of lines passed."""
    rng = np.random.default_rng(3)
    qs = (3e-5, 1e-5, 3e-6)
    rows = _all([(q, 10**-float(v), 1.) for q in qs for v in 8*(90/8)**rng.uniform(0, 1, 48)], qs)      # as many objects with 1 or 2 lines as with 5 or 10
    store.save("inspiral_depth", rows)
    for q in qs:
        few = np.array([[r["l = m = 2 lines passed"], r["at the end"], r["after the fit"], r["fitted heating"], r["left with fitted heating"]] for r in rows if r["q"] == q])
        some = next(r for r in rows if r["q"] == q)
        print("q", q, "without heating", round(some["no heating, at the end"], 2), round(some["no heating, after the fit"], 3))
        for a, b in ((0, 1), (2, 3), (4, 6), (7, 99)):
            s = few[(few[:, 0] >= a) & (few[:, 0] <= b)]
            if len(s):
                print(f"  lines {a}-{b}: {len(s)} objects, |phase| {np.abs(s[:, 1]).min():.2f} ... {np.abs(s[:, 1]).max():.2f}, after the fit {s[:, 2].min():.3f} ... {s[:, 2].max():.3f}, median {np.median(s[:, 2]):.3f}, "
                      f"fitted heating {np.min(s[:, 3]):.2f} ... {np.max(s[:, 3]):.2f}, median {np.median(s[:, 3]):.2f}")


def reflectivity():
    """One depth, amplitude reflectivity from 1e-3 to 1."""
    sizes = (1e-3, 1e-2, .03, .1, .3, .5, .7, .9, .97, .99, .999, .9999, 1.)
    rows = _all([(q, eps, k) for q in (1e-5,) for eps in (1e-20, 1e-44) for k in sizes], (1e-5,))
    store.save("inspiral_reflectivity", rows)
    for r in rows:
        print(f"eps {r['eps']:.0e} |K| {r['|K|']:<7} phase {r['at the end']:+9.4f} after fit {r['after the fit']:.4f} fitted heating {r['fitted heating']:+.3f}"
              f" | template (1-|K|^2) {r.get('(1 - |K|^2) F_H, at the end', r['no heating, at the end']):+.4f}")


def limit():
    """How many lines can count at all.  If the published hoop argument holds, a surface at 2 M (1 + eps) that keeps the energy E of trapped waves ends inside its own horizon unless eps > E/M.  E is about
    what the hole would have swallowed; this gives a smallest eps and a largest number of lines for every mass ratio."""
    qs = (1e-4, 3e-5, 1e-5, 3e-6, 1e-6)
    with Pool(store.WORKERS) as pool:
        tables = dict(pool.map(_table, qs))
    two, rows = HARMONICS.index((2, 2)), []
    for q in qs:
        o = tables[q]
        energy = q*np.trapz(o.hole.sum(0)*o.slope/(o.far.sum(0) + o.hole.sum(0)), o.om)
        row = {"q": q, "from r": float(o.om[0]**(-2/3)), "swallowed by the hole over M": energy}
        for name, k in (("mirror", mirror(place(energy))), ("gravastar", gravastar(energy)), ("wormhole, twice the delay of the mirror", mirror(2*place(energy)))):
            row[f"l = m = 2 lines, {name}"] = int(Lines(o, two, k).inside.sum())
        lines = Lines(o, two, mirror(place(energy)))
        row["steps, mirror"] = []
        for w, d in zip(lines.w[lines.inside], lines.spacing[lines.inside]):
            far, hole, slope = (np.interp(w/2, o.om, y) for y in (o.far.sum(0), o.hole[two], o.slope))
            rate = 2*q*far/slope
            row["steps, mirror"].append({"frequency": w, "step": hole/far*d, "time gained": hole/far*d/rate, "duration": rate**-.5, "mu": hole/far*d/np.sqrt(rate)})
        rows.append(row)
    with Pool(store.WORKERS, _start, (tables,)) as pool:
        for row, r in zip(rows, pool.map(_run, [(r["q"], r["swallowed by the hole over M"], 1.) for r in rows], chunksize=1)):
            row["phase, mirror"] = r
            print(row)
    store.save("inspiral_limit", rows)


# ------------------------------------------------------------------------------------------------------------------- rotating objects
MAIN = [(2, 2), (2, 1), (3, 3), (3, 2), (4, 4), (4, 3), (5, 5), (5, 4), (6, 6), (6, 5)]


def _mode(job):
    m = Mode(*job)
    return m.far, m.hole, m.through


class Rotating:
    """Equatorial circular orbits around a hole of spin a, in the form that lines.follow understands; ``table`` holds loss to infinity, loss into the hole and T^2 for all modes and nodes."""

    def __init__(self, a, om, table, points=4001):
        self.a, self.modes, self.om = a, MAIN, np.linspace(om[0], om[-1], points)
        fine = lambda y: CubicSpline(om, y)(self.om)                         # noqa: E731
        self.far = np.array([np.exp(fine(np.log(t[:, 0]))) for t in table])
        self.hole, self.through = (np.array([fine(t[:, i]) for t in table]) for i in (1, 2))
        self.turn = np.zeros_like(self.far)
        x = (1/self.om - a)**(2/3)
        v = x**-.5
        e = (1 - 2*v**2 + a*v**3)/np.sqrt(1 - 3*v**2 + 2*a*v**3)
        self.r, self.slope = x, -np.gradient(e, self.om, edge_order=2)


def spins(pool, which, outer=12., above=.05, nodes=16):
    """Orbits between r = outer and just outside the innermost stable one for several spins."""
    grids = {a: np.linspace(1/(outer**1.5 + a), 1/((isco(a) + above)**1.5 + a), nodes) for a in which}
    jobs = [(a, float((1/w - a)**(2/3)), l, m) for a in which for l, m in MAIN for w in grids[a]]
    found = np.array(pool.map(_mode, jobs, chunksize=4)).reshape(len(which), len(MAIN), nodes, 3)
    return {a: Rotating(a, grids[a], found[i]) for i, a in enumerate(which)}


class Comb:
    """Evenly spaced lines for a rotating object whose surface returns the share k of the amplitude; r* = -depth/2 of the surface; the phase of the barrier is unknown here: ``offset`` in cycles."""

    def __init__(self, orbits, i, depth, k, offset=0., beyond=6):
        l, m = orbits.modes[i]
        w = m*orbits.om
        d = 2*np.pi/depth
        first, last = int(np.floor(w[0]/d)) - beyond, int(np.ceil(w[-1]/d)) + beyond
        self.w = (np.arange(first, last + 1) + offset)*d
        self.spacing = np.full(len(self.w), d)
        size = np.log(k) + np.log1p(-np.interp(self.w, w, orbits.through[i]))/2
        self.width = -size*d/(2*np.pi)
        g = np.exp(np.log(k) + np.log1p(-orbits.through[i])/2 + 2j*np.pi*(w/d - offset))
        steady = (1j*d/np.pi/(w[:, None] - self.w + 1j*self.width)).sum(1)
        self.steady = (1 + g)/(1 - g)
        self.rest, self.sign = self.steady - steady, np.sign(orbits.hole[i])
        self.push = np.sqrt(abs(orbits.hole[i])[:, None]*self.spacing/(2*np.pi))
        self.inside = (self.w > w[0]) & (self.w < w[-1])


def far_away(a, eps):
    """-r* of a surface at (1 + eps) times the horizon radius, leading order: half the delay of a round trip."""
    p = 1 + np.sqrt(1 - a*a)
    return 2*p/(2*np.sqrt(1 - a*a))*np.log(1/eps)


def isco(a):
    z = 1 + (1 - a*a)**(1/3)*((1 + a)**(1/3) + (1 - a)**(1/3))
    y = np.sqrt(3*a*a + z*z)
    return 3 + y - np.sign(a)*np.sqrt((3 - z)*(3 + z + 2*y))


def loudest(a):
    """Largest share of energy that the rotating hole adds to a wave with l = m = 2, over all frequencies below 2 Om_H: a surface that returns more than 1 - gain is unstable by itself."""
    if a <= 0:
        return 0.
    top = 2*a/(2*(1 + np.sqrt(1 - a*a)))
    gain = lambda w: Mode(a, (2/w - a)**(2/3), 2, 2).through                 # noqa: E731
    return -minimize_scalar(gain, bounds=(.7*top, .985*top), method="bounded", options={"xatol": 1e-4*top}).fun


def rotating():
    """Where a line gives energy to the orbit instead of taking it, how strong this is, and which mass ratios and reflectivities lead to capture."""
    data = store.load("heating_passage")
    widths, edges = np.array(data["half-width"]), np.array(data["|mu| above which the orbit is caught"])
    with Pool(store.WORKERS) as pool:
        tables = spins(pool, (.3, .5, .7, .9, -.7))
        gain = dict(zip(tables, pool.map(loudest, tables)))
    rows = []
    for a, o in tables.items():
        for r in (np.linspace(isco(a) + .05, 10., 7)):
            i = np.argmin(abs(o.r - r))
            h, far = o.hole[0, i]/o.far[:, i].sum(), o.far[:, i].sum()
            row = {"a": a, "r": float(o.r[i]), "F_H/F_inf, l = m = 2 over all": h, "F_H/F_inf, all": o.hole[:, i].sum()/far, "T^2": o.through[0, i], "returned amplitude: least 1 - |K| that is stable":
                   1 - np.sqrt(1 - gain[a]), "largest 1 - |K| that can hold the orbit": -2*h if h < 0 else None}
            for eps in (1e-10, 1e-44):
                d = np.pi/far_away(a, eps)
                row[f"largest q that is held, eps {eps:.0e}"] = (abs(h)*d/edges[0])**2*o.slope[i]/(2*far) if h < 0 else None       # half-width zero: |mu| = edge at w-dot = 2 q F_inf/slope
            rows.append(row)
            print(" ".join(f"{v:.4g}" if v is not None else "-" for v in row.values()))
    store.save("inspiral_rotating", rows)


def _caught(job):
    o, eps, q, k, offset = job
    a = o.a
    lines = {j: Comb(o, j, 2*far_away(a, eps), k, offset) for j in (0, 1, 2)}
    t = cumulative_simpson(o.slope/(o.far.sum(0) + o.hole.sum(0))/q, x=o.om, initial=0)
    whole = t[-1]
    d = follow(o, lines, q=q, step=max(5., whole/4e5), longest=1.6*whole, tides=False, points=4000)
    end = bool(d[-1, 1] < o.om[-1]*(1 - 1e-9))
    j, n = np.linspace(0, len(d) - 1, 400).astype(int), np.argmin(abs(2*d[-1, 1] - lines[0].w))
    h, d2 = np.interp(d[-1, 1], o.om, o.hole[0]/o.far.sum(0)), lines[0].spacing[0]
    rate = 2*q*np.interp(d[-1, 1], o.om, o.far.sum(0)/o.slope)
    return {"a": a, "eps": eps, "q": q, "|K|": k, "caught": end, "time of the inspiral into the hole": whole, "2 Omega at the end": 2*d[-1, 1], "r at the end": float((1/d[-1, 1] - a)**(2/3)),
            "distance to the nearest l = m = 2 line over its half-width": float((2*d[-1, 1] - lines[0].w[n])/lines[0].width[n]), "there: |mu|": float(abs(h)*d2/np.sqrt(rate)),
            "half-width": float(lines[0].width[n]/np.sqrt(rate)), "energy in the trapped waves over M": float(q*q*d[-1, 4]), "2 |F_H/F_inf|": float(2*abs(h)), "path": [[float(f"{t/whole:.5g}"), float(f"{2*w:.6g}")] for t, w in d[j, :2]],
            "path, hole": [[float(f"{x/whole:.5g}"), float(f"{2*w:.6g}")] for x, w in zip(t[::20], o.om[::20])]}


def caught():
    """Inspirals into rotating objects with the lines of l = m = 2, (2, 1) and (3, 3); all objects are stable by themselves (``loudest``)."""
    cases = ((.7, 1e-10, 1e-6, .997), (.7, 1e-10, 1e-5, .997), (.7, 1e-10, 1e-4, .997), (.7, 1e-10, 1e-6, .98), (.9, 1e-10, 1e-6, .965), (.9, 1e-10, 1e-4, .965), (.9, 1e-10, 1e-6, .94),
             (.7, 1e-44, 1e-7, .997), (.7, 1e-44, 1e-6, .997), (.9, 1e-44, 1e-7, .965))
    with Pool(store.WORKERS) as pool:
        t = spins(pool, (.9, .7), outer=8., above=.1)
        least = dict(zip(t, pool.map(loudest, t)))
        assert all(k*k < 1 - least[a] for a, _, _, k in cases)
        rows = pool.map(_caught, [(t[a], eps, q, k, .3) for a, eps, q, k in cases], chunksize=1)
    for r in rows:
        print({k: v for k, v in r.items() if not k.startswith("path")})
    store.save("inspiral_caught", rows)


# ------------------------------------------------------------------------------------------------------------------- the objects of response-library
OWN = [("GS", .40), ("GS", .44), ("GS", .47), ("GS", .49), ("WH", 2.0005), ("WH", 2.005), ("WH", 2.02), ("WH", 2.05)]
HORIZONS = (1e6, 1e8, 1e10, 1e12, 1e44)                                     # E_Planck M: the four entries of the library, and the natural size for a million suns
LAST = 2*6**-1.5                                                            # frequency of l = m = 2 at the last stable orbit


def _loop(obj, p, parity):
    """g = rho K, exact at any compactness: K belongs to the field outside, continued to the horizon as if the hole were there."""
    x = p.barrier(parity)[0]*p.a_in*transfer(obj, p, parity)
    return x/(1 + x)


def _own(w):
    p = Pair(2, float(w), 12., 2.009)
    return [_loop(o, p, "axial") for o in OWN]


def _soft_shell(c):
    """A gravastar whose shell has the sound speed v (v^2 = dp/dsigma): v^2 at the edge of stability, and v^2 for which the first polar line lies at the last stable orbit."""
    a, b = 1e-3, 1/(2*(1/c - 2))                                            # unstable, stable
    while b - a > 1e-12*b:
        m = (a + b)/2
        a, b = (a, m) if stable(("GS", c, m)) else (m, b)
    p = Pair(2, LAST, 12., 2.009)
    f = lambda y: float(np.angle(_loop(("GS", c, b*(1 + y)), p, "polar")))   # noqa: E731
    y = np.geomspace(1e-3, 1., 60)
    z = [f(v) for v in y]
    i = next(i for i in range(len(y) - 1) if z[i]*z[i+1] < 0 and abs(z[i] - z[i+1]) < 1)
    return b, b*(1 + brentq(f, y[i], y[i+1]))


PANI = {2: ((.49997, .1339), (.49998, .1276), (.49999, .1180), (.499995, .1096), (.499999, .0941)), 3: ((.49997, .1508), (.49998, .1429), (.49999, .1310))}      # arXiv:1001.3031, table I


def gravastar_lines():
    """First polar line of a gravastar near the horizon in closed form up to the phase of the barrier: against the published modes, and for much smaller distances, where a power law fitted to them had been used."""
    w = {l: np.geomspace(.006 if l == 2 else .12, .17, 24 if l == 2 else 8) for l in PANI}
    rows = []
    for l in PANI:
        f = CubicSpline(np.log(w[l]), [np.angle(-Pair(l, float(v)).barrier("polar")[0])/v for v in w[l]])      # arg(-rho)/w is flat

        def line(e):
            size = np.sqrt(4*(1 + e)**3)
            return brentq(lambda v: v*f(np.log(v)) - 2*v*centre(e) - 2*sum(np.arctan(v*size/j) for j in range(1, l + 1)) - 2*np.pi, w[l][0], w[l][-1], xtol=1e-14)
        rows += [{"l": l, "M/R": mu, "published": known, "here": line(1/(2*mu) - 1)} for mu, known in PANI[l]]
        if l == 2:
            far = [{"1/2 - M/R": d, "line": line(2*d/(1 - 2*d)), "power law fitted at 1e-5": rows[2]["here"]*(d/1e-5)**.1073} for d in (1e-5, 1e-10, 1e-20, 1e-30, 1e-40, 1e-48)]
    return rows, far


def entrance():
    """Largest eps at which the first line of l = m = 2 lies below the last stable orbit, for surfaces that return polar waves like axial ones."""
    late = np.angle(-Pair(2, LAST).barrier("polar")[0])
    de_sitter = lambda e: -2*LAST*centre(e) - 2*sum(np.arctan(LAST*np.sqrt(4*(1 + e)**3)/j) for j in (1, 2))      # noqa: E731
    turn = {"wall": lambda e: late - 2*LAST*place(e), "gravastar": lambda e: late + de_sitter(e), "wormhole": lambda e: 2*late - 4*LAST*place(e)}
    return {name: float(np.exp(brentq(lambda v: f(np.exp(v)) - 2*np.pi, -30., -3.))) for name, f in turn.items()}


def steady(o, q, k):
    """Time and orbital phase against frequency with the exact loss of a steady state, for lines much broader than the root of the rate."""
    loss = o.far.sum(0) + o.hole.sum(0)
    for h in RINGING:
        i = HARMONICS.index(h)
        g = np.exp(o.size[i] + 1j*o.phase[i])*k(h[1]*o.om)
        loss = loss + 2*o.hole[i]*np.real(np.exp(1j*o.turn[i])*g/(1 - g))
    s = energy_slope(o.om)/loss/q
    return cumulative_simpson(s, x=o.om, initial=0), cumulative_simpson(s*o.om, x=o.om, initial=0)


def library():
    """Gravastars and wormholes: where their lines lie, and the jump at the one line in reach of a circular orbit.  Quantum horizons: inspirals of LENGTH, against the hole."""
    w, qs, two = np.arange(.01, .601, .005), (3e-5, 1e-5, 3e-6), HARMONICS.index((2, 2))
    with Pool(store.WORKERS) as pool:
        g = np.array(pool.map(_own, w, chunksize=8)).T
        shells = pool.map(_soft_shell, [c for name, c in OWN if name == "GS"], chunksize=1)
        tables = dict(pool.map(_table, qs, chunksize=1))
    surfaces, horizons = [], []
    for n, (obj, y) in enumerate(zip(OWN, g)):
        name, x = obj
        row = {"object": f"gravastar, M/R = {x}" if name == "GS" else f"wormhole, r0 = {x}", "static k": response(obj)[0]/12}
        late = -2*np.arctan(w/shift(2))*(1 if name == "GS" else 2)          # rho of polar waves over rho of axial ones; a wormhole has two barriers
        for parity, turn in (("axial", 0.), ("polar waves returned like axial ones", late)):
            th = np.unwrap(np.angle(y)) + turn
            th = CubicSpline(w, th - 2*np.pi*np.round((th[0] - (th[1] - th[0])/(w[1] - w[0])*w[0])/(2*np.pi)))       # arg g = 0 at zero frequency
            up = [i for i in range(len(w) - 1) if np.floor(th(w[i+1])/2/np.pi) > np.floor(th(w[i])/2/np.pi)]
            lines = [brentq(lambda v: th(v) - 2*np.pi*np.floor(th(w[i+1])/2/np.pi), w[i], w[i+1]) for i in up]
            row[f"lines below 0.6, {parity}"] = lines
            if lines and lines[0] < LAST:
                o = tables[1e-5]
                far, hole, slope = (float(np.interp(lines[0]/2, o.om, v)) for v in (o.far.sum(0), o.hole[two], o.slope))
                step, rate = hole/far*2*np.pi/float(th(lines[0], 1)), 2e-5*far/slope
                row[f"l = m = 2, {parity}"] = {"r": (2/lines[0])**(2/3), "step over frequency": step/lines[0], "time gained, q 1e-5": step/rate, "duration, q 1e-5": rate**-.5, "mu, q 1e-5": step/np.sqrt(rate)}
        if name == "GS":
            row["v^2 of the shell: edge of stability, first polar line at the last stable orbit"] = shells[n]
        surfaces.append(row)
        print(row)
    for size in HORIZONS:
        for q in qs:
            o, k = tables[q], thermal(size)
            g = np.exp(o.size[two] + 1j*o.phase[two])*k(2*o.om)
            turns, width = np.unwrap(np.angle(g)), -np.log(abs(g))/np.gradient(np.unwrap(np.angle(g)), 2*o.om)
            horizons.append({"E M": size, "q": q, "lines of l = m = 2 in the band": (turns[-1] - turns[0])/(2*np.pi), "returned amplitude": [abs(g).max(), abs(g).min()],
                             "least half-width over the root of the rate": float((width/np.sqrt(2*q*(o.far.sum(0) + o.hole.sum(0))/o.slope)).min())} | against(o, q, steady(o, q, k)))
            print(horizons[-1])
    known, far = gravastar_lines()
    print(known, far, entrance())
    store.save("inspiral_library", {"surfaces": surfaces, "eps below which a line of l = m = 2 is in the band": entrance(), "gravastars, published modes": known,
                                    "gravastars, far beyond": far, "quantum horizons": horizons})


if __name__ == "__main__":
    globals()[sys.argv[1]]()
