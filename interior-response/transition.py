"""A phase transition inside a star adds an oscillation that neither the static response nor the f mode reveals.  l = 2, polar waves.

    python transition.py benchmark   two incompressible layers at small compactness against their exact Newtonian modes
    python transition.py stars       stars with a transition: modes, models that ignore the new oscillation, energy in its line
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.linalg import eig
from scipy.optimize import brentq

from stars import WORKERS, save, static_response
from interior.matter import MATTER, Hybrid, Star, find
from interior.star import Polar
from interior.waves import Encounter, Exterior, Grid, OneLevel, mode, outside, through, window
from ladder import ORBITS, Body, drive, in_lines, standin
from encounter.radial import Waves

SECOND = 1/4.92549e-6                                                        # in solar masses
CASES = {"MS1, jump 0.5": (("MS1", 5e14, .5, .7), 1.35), "MS1, jump 1.0": (("MS1", 4e14, 1., 1.), 1.6), "SLy, jump 0.3": (("SLy", 7.5e14, .3, .7), 1.8)}


def newton(l, a, jump):
    """omega^2 R^3/M of two incompressible layers, core radius a R and density ratio 1 + jump: potential flow A r^l inside, B r^l + C r^(-l-1) outside."""
    k, mass = 4*np.pi/(2*l + 1), 4*np.pi/3*(1 + jump*a**3)
    ga = 4*np.pi/3*(1 + jump)*a
    inner, outer = np.array([l*a**(l - 1), 0, 0]), np.array([0, l*a**(l - 1), -(l + 1)*a**(-l - 2)])
    edge = np.array([0, l, -(l + 1)])                                        # radial displacements at a (both sides) and at the surface
    at_a, at_1 = -k*(a*jump*inner + edge*a**l), -k*(a*jump*inner*a**(l + 1) + edge)                    # potentials of the displaced surfaces
    left = np.array([[0, 1, 1], (1 + jump)*np.array([a**l, 0, 0]) - np.array([0, a**l, a**(-l - 1)]), np.zeros(3)])
    right = np.array([at_1 + mass*edge, jump*(at_a + ga*inner), inner - outer])
    w = eig(right, left, right=False)
    w = np.sort(w[np.isfinite(w)].real)
    return w[np.abs(w) < 1e6]/mass


def layers(jump, ratio, c):
    """The same from the relativistic code at compactness c: the real parts of the modes and all strengths."""
    x = np.array([1.5*c, .55])                                              # central enthalpy, share of it at the jump
    make = lambda x: Star(Hybrid(MATTER["uniform"], x[0]*x[1], jump, np.inf), x[0])                    # noqa: E731
    off = lambda s: np.array([s.c/c - 1, s.marks[-1]/s.radius - ratio])       # noqa: E731
    for _ in range(30):
        f = off(make(x))
        if np.max(np.abs(f)) < 1e-11:
            break
        J = np.column_stack([(off(make(x*(1 + 1e-4*e))) - f)/1e-4 for e in np.eye(2)])
        x = x*(1 - np.linalg.solve(J, f))
    p = Polar(make(x), 2, 16)
    t, g = p.levels(16*c/p.R**2)
    miss, unit, out = lambda w: (p(-w*w) - outside(2, w, p.R)).real, np.sqrt(c/p.R**2), []             # noqa: E731
    for k, a in enumerate(t.real):                                          # one mode below every level
        out.append((brentq(miss, np.sqrt(-1.0001*t.real[k-1] if k else -.05*a), np.sqrt(-a)*(1 - 1e-5), xtol=1e-16)/unit)**2)
    return out, g.real


def benchmark():
    rows = []
    for jump, ratio in ((.5, .6), (2., .5)):
        a, b = (np.array(layers(jump, ratio, c)[0]) for c in (.002, .001))
        rows.append(dict(jump=jump, core=ratio, code=2*b - a, newton=newton(2, ratio, jump), strengths=layers(jump, ratio, .002)[1]))
    return rows


def complex_mode(q, k):
    """The mode of level k: -g/(w^2 + t) + rest(t) = outgoing solution."""
    w2, g, z = q.polar.w[k]**2, q.polar.g[k], q.polar.w[k] + 0j
    for _ in range(40):
        t = -z*z if z.imag else -w2*(1 + 0j)
        old, z = z, np.sqrt(w2 - g/(q.polar(t, (k,)) - outside(2, z if z.imag else z.real, q.R)))
        z = complex(abs(z.real), -abs(z.imag))
        if abs(z - old) < 1e-15*abs(z):
            break
    return z


def star(args):
    label, ((low, density, jump, v2), centre) = args
    m = Hybrid.at(MATTER[low], density, jump, v2)
    s = Star(m, centre*m.ht)
    q = Body(label, s.c, star=s)
    k = q.extra[0]
    z = complex_mode(q, k)
    waves = drive()
    allowed = [i for i, (rp, _) in enumerate(ORBITS) if rp > 1.08*q.R]
    grid = Grid(q.lines())
    e = Exterior(q.R).f["polar"]
    e, t = np.column_stack([grid.finer(e[:, j]) for j in range(4)]), -grid.w**2
    x = [Encounter(waves[i], grid) for i in allowed]
    exact = [y.change({"polar": through(q.polar(t), e)}) for y in x]
    even = standin(q.c, q.B)[0]
    w2, g = q.polar.w[k]**2, q.polar.g[k]
    models = {"static, frequency": OneLevel(q.lam0, q.z.real, q.R, even)}
    for _ in range(6):                                                      # the level is moved until the frequency of its mode is right
        two = OneLevel(q.lam0, q.z.real, q.R, lambda t, a=w2: even(t) - g/(a + t))
        found = mode(two, 2, q.R, z)
        w2 += z.real**2 - found.real**2
    models["static, two frequencies, share"] = two
    row = dict(star=label, mass=s.mass, c=s.c, core=s.marks[0]/s.radius, B=q.B, f_mode=[q.z.real, -q.z.imag], new_mode=[z.real, -z.imag], kHz=[v.real/s.mass*SECOND/2e3/np.pi for v in (q.z, z)],
               seconds=[s.mass/SECOND/-v.imag for v in (q.z, z)], share_of_static=(g/w2)/(q.polar.g[q.polar.fluid]/q.polar.w[q.polar.fluid]**2),
               carried=[next(p for _, p, j in q.polar.modes if j == n) for n in (q.polar.fluid, k)], negative=float(min(q.polar.g)), orbits=[ORBITS[i] for i in allowed],
               size=[grid.energy(r)/grid.energy(y.psi) for r, y in zip(exact, x)], error={}, gamma={n: v.gamma/-q.z.imag for n, v in models.items()})
    for n, v in models.items():
        row["error"][n] = [grid.energy(y.change({"polar": through(v(t), e)}) - r)/grid.energy(r) for y, r in zip(x, exact)]
    a = Waves(2, z.real)
    line = [4*np.pi*-z.imag*abs(a.a_in)**2*z.real**2*np.sum(np.abs(y.horizon[np.argmin(np.abs(grid.w - z.real))][::2])**2) for y in x]
    row["energy in the new line"] = [v/grid.energy(r)**2 for v, r in zip(line, exact)]
    row["p_lines"] = [in_lines(y, grid, [v for v in q.lines()[1:] if abs(v[0]/z.real - 1) > 1e-3])**.5/grid.energy(r) for y, r in zip(x, exact)]
    times = np.arange(-200., 3000.1, 2.)
    v = models["static, frequency"]
    row["first 3000 M"] = [float(window(grid, y.change({"polar": through(v(t), e)}) - r, r, times)[-1]) for y, r in zip(x, exact)]
    # the star without a transition that has the same mass and static response
    f = lambda c: np.log(static_response(float(Polar(find(MATTER["SLy"], c), 2, 18)(0.).real), 2, 1/c)/q.B)                                    # noqa: E731
    o = Body("SLy", float(brentq(f, .7*s.c, 1.35*s.c if s.c < .2 else .3, xtol=1e-10)))
    row["SLy star with the same response"] = dict(c=o.c, mode=[o.z.real, -o.z.imag], frequency=o.z.real/q.z.real - 1, damping=o.z.imag/q.z.imag - 1)
    return row


if __name__ == "__main__":
    what, t0 = sys.argv[1], time.time()
    if what == "benchmark":
        rows = benchmark()
    else:
        with ProcessPoolExecutor(WORKERS) as pool:
            rows = list(pool.map(star, CASES.items()))
    for r in rows:
        for k, v in r.items():
            print(f"{k:34s}", v if not isinstance(v, dict) else "")
            if isinstance(v, dict):
                for a, b in v.items():
                    print(f"      {a:32s}", np.round(b, 6) if not isinstance(b, str) else b)
    save({"benchmark": "two_layers", "stars": "transition"}[what], rows)
    print(f"{time.time() - t0:.0f} s")
