"""Waves of an encounter with stars that share their static responses.  l = 2, mass of the star 1, energy norm.

    python passage.py waves     waves of the hole for all orbits and their neighbours (once; kept in runs/, not tracked)
    python passage.py compare   the matched stars on the same orbits: size of the difference, when it appears, energy in every line
    python passage.py fit       best imitation of the star with two lines by any object with one line, on any neighbouring orbit, for any mass, clock and azimuth
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import store                                                                 # noqa: F401  before numpy
import numpy as np

from fluid import Axial, Fluid, HERE, Response, modes, outside
from bodies import matched
from store import WORKERS, load, save
from interior.waves import INV, P, Encounter, Exterior, Grid, base_panels, hole, rate_in_time, through
from encounters import neighbours
from ladder import in_lines

ORBITS = {"polytrope": [(12., 0.), (16., 0.)], "crust": [(6.5, 0.), (7.5, 0.), (9., 0.), (12., 0.), (7.5, .3), (7.5, .6)], "heavy": [(8., 0.), (10., 0.), (12., 0.)]}
FITTED = {"polytrope": (12., 0.), "crust": (7.5, 0.), "heavy": (8., 0.)}
TIMES = np.arange(-400., 3000.1, 4.)
UNTIL = (0, 100, 300, 1000, 3000)
RUNS = HERE/"runs"


def orbits():
    out = []
    for name in ORBITS:
        out += [q for q in ORBITS[name] + neighbours(*FITTED[name])[0] if q not in out]
    return out


def waves():
    with np.load(RUNS/"waves.npz") as f:
        return {tuple(q): z for q, z in zip(f["orbits"].tolist(), f["z"])}


class Body:
    """Responses and narrow lines of a star."""

    def __init__(self, star, tau=np.inf):
        p = Fluid(star, 2, tau=tau)
        self.R, self.polar, self.axial = p.R, Response(p), Response(Axial(p))
        z, share, self.B = modes(p, min(.78, 6*star.c**1.5))
        keep = (share > 1e-7) & (-z.imag < .1*z.real)                        # the heavily damped wave modes are no lines
        self.z, self.share = z[keep], share[keep]
        self.lines = [(x.real, -x.imag) for x in self.z]


def passing(body, grid, polar=None):
    """b for both parities on the grid."""
    t, e = -grid.w**2, Exterior(body.R)
    e = {p: np.column_stack([grid.finer(e.f[p][:, k]) for k in range(4)]) for p in e.f}
    return {"polar": through((polar or body.polar)(t), e["polar"]), "axial": through(body.axial(t), e["axial"])}


def in_time(grid, r, times=TIMES):
    return rate_in_time(grid, r, times)


def share_until(difference, whole, times=TIMES):
    a, b = (np.cumsum(np.sum(np.abs(q)**2, 1)) for q in (difference, whole))
    return {s: float(np.sqrt(a[k]/b[k])) for s in UNTIL for k in [np.searchsorted(times, s)]}


def compare(name):
    smooth, two = matched(name)
    bodies = {"smooth": Body(smooth), "rapid": Body(two, 0), "slow": Body(two)}
    z, grid = waves(), Grid([q for b in bodies.values() for q in b.lines])
    b = {k: passing(v, grid) for k, v in bodies.items()}
    rows, curves = [], {}
    for orbit in ORBITS[name]:
        x = Encounter(z[orbit], grid)
        r = {k: x.change(v) for k, v in b.items()}
        size, whole = grid.energy(r["smooth"]), grid.energy(x.psi + r["smooth"])
        rate = {k: in_time(grid, v) for k, v in [("hole", x.psi)] + list(r.items())}
        row = dict(orbit=orbit, change_over_hole=size/grid.energy(x.psi), change_over_whole=size/whole)
        for k, q in bodies.items():
            lines = [in_lines(x, grid, [line]) for line in q.lines]
            row[k] = dict(energy_of_change=grid.energy(r[k])**2/size**2, lines=[e/size**2 for e in lines])
            if k != "smooth":
                row[k].update(of_change=grid.energy(r[k] - r["smooth"])/size, of_whole_until=share_until(rate[k] - rate["smooth"], rate["hole"] + rate["smooth"]),
                              of_change_until=share_until(rate[k] - rate["smooth"], rate["smooth"]))
        rows.append(row)
        if orbit == FITTED[name]:
            curves = {k: v[:, 4] for k, v in rate.items()}
    np.savez(RUNS/f"curves_{name}.npz", times=TIMES, **curves)
    k = (TIMES >= -200) & (TIMES <= 1600)
    save(f"passage_curves_{name}", dict(orbit=FITTED[name], times=TIMES[k].tolist(), **{q: [[float(f"{x:.5g}") for x in part] for part in (v[k].real, v[k].imag)] for q, v in curves.items()}))             # m = 2
    return dict(pair=name, stars={k: dict(R=q.R, B=q.B, lines=q.lines, shares=q.share.tolist()) for k, q in bodies.items()}, rows=rows)


class Scaled:
    """Smooth functions of the coarse panels at any frequency."""

    def __init__(self, base):
        self.base, self.ends = base, np.array([a for a, _ in base] + [base[-1][1]])

    def __call__(self, f, w):
        k = np.clip(np.searchsorted(self.ends, w, side="right") - 1, 0, len(self.base) - 1)
        c = np.einsum("ij,kj...->ki...", INV, f.reshape(len(self.base), P, *f.shape[1:]))
        a, b = self.ends[k], self.ends[k + 1]
        v = np.polynomial.legendre.legvander((2*w - a - b)/(b - a), P - 1)
        out = np.einsum("kj,kj...->k...", v, c[k])
        out[(w > self.ends[-1]) | (w < self.ends[0])] = 0
        return out


def fit(name):
    """Psi + b Psi_H of the star with two lines against (1 + a) exp(i w t0 - i m phi0) (Psi + b' Psi_H)(w (1 + mu); r_p, v^2).
    b' belongs to a response with one level: that of the smooth star with free strength, position and offset.  Least squares in the time domain up to a last time."""
    from scipy.optimize import least_squares
    smooth, two = matched(name)
    q, target = Body(smooth), Body(two)
    z = waves()
    near, h, dv2 = neighbours(*FITTED[name])
    parts = [z[o] for o in near]
    hole_wave = parts[0]
    d_rp = (parts[1] - parts[2])/(2*h)
    d_v2 = (-3*parts[0] + 4*parts[3] - parts[4])/(2*dv2) if FITTED[name][1] == 0 else (parts[3] - parts[4])/(2*dv2)
    k = q.polar.fluid
    w1, g1 = q.polar.w[k], q.polar.g[k]
    out = Exterior(q.R)
    at = Scaled(base_panels(2))
    times = np.arange(-400., 3000.1, 8.)
    grid = Grid(target.lines)
    whole = rate_in_time(grid, Encounter(hole_wave, grid).psi + Encounter(hole_wave, grid).change(passing(target, grid)), times)

    def line(w0, g, c):
        """Mode of the response with these parameters."""
        lam = lambda t: q.polar(t, (k,)) + c - g/(w0**2 + t)                 # noqa: E731
        x = complex(w0*.93)
        for _ in range(60):
            f = lambda y: lam(-y*y) - outside(2, y, q.R)                     # noqa: E731
            e = 1e-6*abs(w0 - x) + 1e-10
            step = f(x)*2*e/(f(x + e) - f(x - e))
            x -= step
            if abs(step) < 1e-12*abs(x):
                break
        return x, lam

    def model(p):
        a, mu, t0, phi0, drp, dv, s, g, c = p*scale
        x, lam = line(w1*(1 + s), g1*(1 + g), c/q.R)
        if not (-x.imag > 1e-6*x.real > 0 and mu > -.5):                     # no line, or one that grows: no grid can be made for it
            return None
        others = [((w.real)/(1 + mu), -w.imag/(1 + mu)) for w in [x] + list(q.z[1:])]
        grid = Grid(others)
        w = grid.w*(1 + mu)
        band = (w >= at.ends[0]) & (w <= at.ends[-1])                        # nothing is known beyond the band of the waves, and nothing is radiated there
        e = {k: np.column_stack([at(out.f[k][:, j], w) for j in range(4)]) + ~band[:, None] for k in out.f}
        b = {"polar": through(lam(-w*w), e["polar"]), "axial": through(q.axial(-w*w), e["axial"])}
        f = at(hole_wave + drp*d_rp + dv*d_v2, w)
        y = np.array(f[..., 0])
        for j, m in enumerate(grid.m):
            y[:, j] += b[("axial", "polar")[(2 + m + 1) % 2]]*f[:, j, 1]
        y = (1 + a)*np.exp(1j*(w[:, None]*t0 - grid.m*phi0))*y
        return rate_in_time(grid, y, times)

    scale = np.array([.1, .01, 1., .1, h, dv2, .01, .1, .1])               # steps of the derivatives: 1e-4 of these
    rows, start = [], np.zeros(9)
    for last in (300., 1000., 3000.):
        use = times <= last
        norm = np.linalg.norm(whole[use])

        def miss(p):
            y = model(p)
            d = (y - whole)[use]/norm if y is not None else np.full(whole[use].shape, 10/np.sqrt(whole[use].size) + 0j)                       # as bad as ten times the wave
            return np.concatenate([d.real.ravel(), d.imag.ravel()])
        before = float(np.linalg.norm(miss(np.zeros(9))))
        best = None
        for shift in ([start] if last == 300. else [start] + [np.eye(9)[6]*(x.real/q.z[0].real - 1)/scale[6] for x in target.z[:2]]):
            s = least_squares(miss, shift, x_scale="jac", max_nfev=25, ftol=1e-5, xtol=1e-7, diff_step=1e-4)
            if best is None or s.cost < best.cost:
                best = s
        start = best.x
        x = line(w1*(1 + best.x[6]*scale[6]), g1*(1 + best.x[7]*scale[7]), best.x[8]*scale[8]/q.R)[0]
        rows.append(dict(until=last, before=before, after=float(np.sqrt(2*best.cost)), parameters=dict(zip(("amplitude", "mass", "clock", "azimuth", "periastron", "v^2", "level", "strength", "offset"), (best.x*scale).tolist())),
                         line=[x.real/(1 + best.x[1]*scale[1]), -x.imag/(1 + best.x[1]*scale[1])]))
        print(name, rows[-1], flush=True)
    return dict(pair=name, orbit=FITTED[name], rows=rows)


if __name__ == "__main__":
    what, t0 = sys.argv[1], time.time()
    RUNS.mkdir(exist_ok=True)
    if what == "waves":
        with ProcessPoolExecutor(WORKERS) as pool:
            np.savez(RUNS/"waves.npz", z=hole(pool, orbits()), orbits=np.array(orbits()))
    elif what == "compare":
        with ProcessPoolExecutor(WORKERS) as pool:
            rows = list(pool.map(compare, ORBITS))
        for r in rows:
            for k, s in r["stars"].items():
                print(r["pair"], k, f"R {s['R']:.4f} B {s['B']:.6f}", [f"{w:.6f} {g:.3e} ({x:.4f})" for (w, g), x in zip(s["lines"], s["shares"])])
            for q in r["rows"]:
                print("  ", q["orbit"], f"change/hole {q['change_over_hole']:.4f} change/whole {q['change_over_whole']:.4f}")
                for k in ("smooth", "rapid", "slow"):
                    print(f"      {k:6s} energy of the change {q[k]['energy_of_change']:.4f}, in lines", np.round(q[k]["lines"], 4), {s: round(v, 4) for s, v in q[k].get("of_whole_until", {}).items()})
        save("passage", rows)
    elif what == "fit":
        with ProcessPoolExecutor(WORKERS) as pool:
            save("passage_fit", list(pool.map(fit, ORBITS)))
    print(f"{time.time() - t0:.0f} s")
