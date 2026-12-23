"""Independent checks.  Each command writes its part of results/checks.json and takes about a minute or less.

    python checks.py solver      waves against the 30-digit solver of radiative-response; path of integration; energy balance of objects
    python checks.py bound       fluxes of a bound orbit against published 12-digit values
    python checks.py parabola    energy of parabolic orbits against two published tables
    python checks.py hyperbola   energy of hyperbolic orbits against two published tables
    python checks.py star        energy with a star in place of the hole against a published ratio
    python checks.py shell       stability of the gravastar for polar waves: criterion, counted growing modes, growth rates
    python checks.py love        response of a gravastar with a stiff shell near the horizon against the published formulas
    python checks.py growth      the same instability in the time domain
    python checks.py vibration   frequency and damping of the shell, and the energy it takes from the passing wave
    python checks.py low         low-frequency limit for complete orbits
    python checks.py distant     distant orbits against the quadrupole formula with an induced moment
    python checks.py rigid       objects with the same static response and different edges; the low-frequency form with two numbers; other equivalent walls
    python checks.py scattering  fast distant encounters against published formulas: energy added by tides, energy absorbed by the hole
    python checks.py late        exact late field of the withheld cases, and what the reading of PROTOCOL.md makes of it
"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache
from math import factorial

import numpy as np
from mpmath import mp, mpc, mpf
from scipy.optimize import brentq

from study import HARMONICS, HERE, WITHHELD, WORKERS, bodies, load          # first: another stage on the path has a study.py too
from encounters import OBJECTS
from encounter.evolve import Evolution, window
from encounter.objects import decaying, edge, exact, inner, response, shell, stable, static, transfer
from encounter.orbit import Orbit, amplitudes, flux, panels, running, strength
from encounter.radial import Path, Waves, _asymptotic, _frobenius, potential, shift, superpotential, tortoise
from encounter.sphere import radius as sphere_radius, same_response
from radiation.evolve import radius
from radiation.moments import Universal


def save(part, content):
    path = HERE/"results"/"checks.json"
    whole = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    whole[part] = content
    path.write_text(json.dumps(dict(sorted(whole.items())), indent=1) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(content, indent=1))


def number(x, digits=3):
    return float(f"{x:.{digits}g}")


# ---------------------------------------------------------------------------------------------------------------- waves
def solver():
    mp.dps = 30
    worst = 0.
    for l, w, r in ((2, .01, 3.1), (2, .3, 2.6), (2, .7, 9.), (3, .05, 4.), (3, .5, 2.4)):
        wave = Waves(l, w)
        for part, ref in ((wave.out, exact.outgoing(l, mpc(0, -mpf(w)))), (wave.inn, exact.horizon(l, mpc(0, -mpf(w))))):
            u, du = part(np.array([r]))
            v, dv = (complex(z) for z in ref.values([mpf(r)])[0])
            worst = max(worst, abs(u[0]/v - 1), abs(du[0]/dv - 1))
    path = 0.
    for rp, v in ((4.2, 0.), (6., .3), (3.6, .6)):
        o = Orbit.unbound(rp, v)
        for w in (.02, .3):
            one, two = o.waves(2, w), Waves(2, w, 150., 1.01*o.depth(w, 150.))
            for m in (2, 1, 0, -1):
                path = max(path, np.max(np.abs(amplitudes(two, o, m)/amplitudes(one, o, m) - 1)))
    lost = 0.
    for obj, parity in ((("GS", .4273), "axial"), (("GS", .4273, .9), "polar"), (("WALL", -7.3, None), "polar"), (("STAR", .25), "axial"), (("WH", 2.25), "axial")):
        for w in (.05, .2, .4):
            wave = Waves(2, w)
            a_out = wave.a_out*((2 + 1j*w)/(2 - 1j*w) if parity == "polar" else 1)
            if obj[0] != "WH":
                lost = max(lost, abs(abs(transfer(obj, wave, parity) + a_out)**2/abs(wave.a_in)**2 - 1))
    slow = {}
    for name, obj, parity in (("gravastar 0.4273", ("GS", .4273), "axial"), ("gravastar 0.30, v^2 = 0.9", ("GS", .30, .9), "polar"), ("wall -5.1", ("WALL", -5.1, 2.2), "polar")):
        b, a = response(obj, 2, parity)
        row = []
        for w in (4e-3, 2e-3):
            wave = Waves(2, w)
            u, du, _, _ = static(2, 6., parity)
            v, dv = wave.out(np.array([6.]), parity)
            c = ((du*v - u*dv)/5)[0]
            row.append(number(abs(5*transfer(obj, wave, parity)*c*c/wave.wronskian() - (b - 1j*w*(64 - a)/5))))
        slow[f"{name}, {parity}"] = {"B": b, "alpha": (64 - a)/5, "5 b c^2/W - (B + alpha s) at w = 0.004, 0.002": row}
    save("solver", {"largest relative difference to the 30-digit solver": number(worst), "largest change of an amplitude with another path of integration": number(path),
                    "largest relative violation of energy conservation": number(lost), "low-frequency response": slow})


# ------------------------------------------------------------------------------------------------------- published values
BOUND = {(2, 0): (1.27486196317e-8, 1.66171571270e-8), (2, 1): (1.15338054092e-6, 3.08063328605e-7), (2, 2): (1.55967717209e-4, 1.84497995136e-6),
         (3, 1): (9.66848921204e-10, 2.47099909183e-9), (3, 2): (6.17859627641e-7, 1.29412677182e-8), (3, 3): (3.71507683858e-5, 8.07017762262e-8)}


def _bound(args):
    """Fluxes of one (l, m) and -m for p = 8.75455, e = 0.764124; a negative frequency of m is a positive one of -m."""
    l, m = args
    o = Orbit(8.75455, .764124)
    period = 2*o.time
    total = np.zeros(2)
    for sign in (1, -1) if m else (1,):
        for n in range(-60, 75):
            w = sign*m*2*o.angle/period + n*2*np.pi/period
            if w > 1e-6:
                z = amplitudes(o.waves(l, w), o, sign*m)/(Waves(l, w).wronskian()*period)
                total += flux(l)*w*w*np.abs(z[::-1])**2
    return 2*total                                                          # the opposite frequency, with -m


def bound():
    with ProcessPoolExecutor(WORKERS) as pool:
        found = list(pool.map(_bound, BOUND))
    save("bound", {f"l={l} m={m}": {"infinity": v[0], "published": p[0], "relative difference": number(v[0]/p[0] - 1),
                                    "horizon": v[1], "published at the horizon": p[1], "relative difference at the horizon": number(v[1]/p[1] - 1)}
                   for ((l, m), p), v in zip(BOUND.items(), found)})


def _energy(args):
    p, e, l, w, ms = args
    o = Orbit(p, e)
    wave = o.waves(l, w)
    return sum(flux(l)/np.pi*w*w*np.abs(amplitudes(wave, o, m)/wave.wronskian())**2 for m in ms)


def _integrate(pool, p, e, l, top, count, n, ms, low=3e-3):
    x, g = np.polynomial.legendre.leggauss(count)
    unit = (p/(1 + e))**-1.5
    edges = np.concatenate([[0.], np.geomspace(low*unit, top, n)])
    w = np.concatenate([(a + b)/2 + (b - a)/2*x for a, b in zip(edges[:-1], edges[1:])])
    k = np.concatenate([(b - a)/2*g for a, b in zip(edges[:-1], edges[1:])])
    return k @ np.array(list(pool.map(_energy, [(p, e, l, y, ms) for y in w], chunksize=4)))


def _hyperbola(energy, momentum):
    """p and e of the unbound orbit with this energy > 1 and angular momentum per unit mass."""
    roots = np.roots([energy**2 - 1, 2, -momentum**2, 2*momentum**2]).real
    near, other = max(roots), min(roots)
    e = (near - other)/(-near - other)
    return near*(1 + e), e


def _total(pool, p, e, top):
    """Energy at the horizon and at infinity, summed over l up to top and the rest estimated from the ratio of the last two; and that rest."""
    unit = (p/(1 + e))**-1.5
    part = np.array([_integrate(pool, float(p), float(e), l, unit*(9 if l == 2 else 11)*(l/2)**.6, 8, 8 if p < 20 else 7, range(-l, l + 1)) for l in range(2, top + 1)])
    rest = part[-1]**2/part[-2]/(1 - part[-1]/part[-2])
    return *(part.sum(axis=0) + rest), rest[1], part[:, 1]


def parabola():
    """Parabolic orbits: energy at infinity against tables of 2025 (Warburton) and 2004 (Martel), at the horizon against the latter."""
    published = {10: (1.4266e-1, 1.4712e-1, 1.7072e-3), 12: (5.5688e-2, 5.8467e-2, 2.2778e-4), 14: (2.7657e-2, 2.9303e-2, 4.4999e-5),
                 30: (1.3623e-3, 1.4374e-3, 3.9949e-8), 40: (4.7204e-4, 4.9549e-4, 3.8422e-9), 50: (2.1121e-4, 2.1993e-4, 6.8343e-10)}
    out = {}
    with ProcessPoolExecutor(WORKERS) as pool:
        for p, (new, old, old_horizon) in published.items():
            horizon, total, rest, _ = _total(pool, p, 1., {10: 8, 12: 7, 14: 6}.get(p, 4))
            newton = 64*np.pi/5*425/96*p**-3.5
            first = (-1247/336 - 9181/672 + 809/128 + 8609/5376)/(425/96)
            out[f"p={p}"] = {"energy": number(total, 6), "estimated rest": number(rest), "table of 2025 / this - 1": number(new/total - 1), "table of 2004 / this - 1": number(old/total - 1),
                             "energy at the horizon": number(horizon, 5), "table of 2004 / this - 1, horizon": number(old_horizon/horizon - 1),
                             "(energy/Newton - 1 - first correction) p^1.5": number((total/newton - 1 - first/p)*p**1.5, 4)}
            print(p, out[f"p={p}"], flush=True)
    save("parabola", out)


def hyperbola():
    """Orbits with E = 1.005 against a table of 2024 (Faggioli and others) and one entry of the table of 2025, which belongs to L = 6.0397
    although the p and e printed beside it are those of L = 4.7397."""
    out = {}
    with ProcessPoolExecutor(WORKERS) as pool:
        for momentum, old, new, top in ((6.0397, 1.477e-3, 1.4859e-3, 4), (4.7397, 1.381e-2, None, 6), (4.2397, 6.680e-2, None, 8)):
            p, e = _hyperbola(1.005, momentum)
            horizon, total, rest, part = _total(pool, p, e, top)
            row = {"p": number(p, 6), "e": number(e, 6), "periastron": number(p/(1 + e), 5), "energy": number(total, 6), "estimated rest": number(rest),
                   "shares of l = 2, 3, ...": [number(q/total) for q in part], "energy at the horizon": number(horizon, 5), "table of 2024 / this - 1": number(old/total - 1)}
            if new:
                row["table of 2025 / this - 1"] = number(new/total - 1)
            out[f"E=1.005 L={momentum}"] = row
            print(momentum, row, flush=True)
    save("hyperbola", out)


def _star(args):
    (p, e), w, names = args
    o = Orbit(p, e)
    wave = o.waves(2, w)
    b = [transfer(q, wave) for q in names]
    total = 0.
    for m in (1, -1):
        horizon, far = amplitudes(wave, o, m)/wave.wronskian()
        total = total + flux(2)/np.pi*w*w*np.abs([far] + [far + z*horizon for z in b])**2
    return total


def star():
    """Tominaga, Saijo and Maeda (1999): axial waves with l = 2, E = 2, L = 12, stars of uniform density and a hole."""
    energy, momentum = 2., 12.
    roots = np.roots([energy**2 - 1, 2, -momentum**2, 2*momentum**2]).real
    r1, r2 = min(roots), max(roots)
    e = (r2 - r1)/(-r1 - r2)
    shape = r2*(1 + e), e
    x, g = np.polynomial.legendre.leggauss(10)
    edges = np.concatenate([[0.], np.geomspace(4e-3, .2, 4), np.linspace(.3, 1.5, 8)])
    names = [("STAR", 1/5), ("STAR", 1/4)]
    jobs, k = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        jobs += [(shape, (a + b)/2 + (b - a)/2*y, names) for y in x]
        k += list((b - a)/2*g)
    with ProcessPoolExecutor(WORKERS) as pool:
        hole, five, four = np.array(k) @ np.array(list(pool.map(_star, jobs, chunksize=4)))
    save("star", {"hole": number(hole, 6), "R = 5M / hole": number(five/hole, 5), "published ratio 5M": number(2.501/5.687, 5), "R = 4M / hole": number(four/hole, 5),
                  "published ratio 4M": number(3.541/5.687, 5), "published hole / this": number(5.687e-2/hole, 5), "pi/2": number(np.pi/2, 5)})


# ----------------------------------------------------------------------------------------------- stability of the shell
def _metric(a, s, inside, q, p, l=2):
    """K, dK/dr, H, dH/dr, dH1/dt at the shell from Psi = q, dPsi/dx = p; the reconstruction that solves the linearized Einstein equations."""
    n = (l - 1)*(l + 2)/2
    if inside:
        f = lambda r: 1 - 2*r*r/a**3                                        # noqa: E731
        big, small, v = (lambda r: (n + 1)/r), (lambda r: 1/(r*f(r))), (lambda r: f(r)*2*(n + 1)/r**2)
        level = lambda r: n + 0*r                                           # noqa: E731
    else:
        f = lambda r: 1 - 2/r                                               # noqa: E731
        level = lambda r: n + 3/r                                           # noqa: E731
        big = lambda r: (n*(n + 1)*r*r + 3*n*r + 6)/(r*r*(n*r + 3))         # noqa: E731
        small, v = (lambda r: (n*(1 - 3/r) - 3/r**2)/(r*f(r)*level(r))), (lambda r: potential(l, r, "polar"))
    # Psi on a small circle around the shell from the equation, then derivatives of the combinations by complex Cauchy integrals.  The
    # circle is small compared with the distance to the zero of f, outside at r = 2, inside at r = (a^3/2)^(1/2)
    h = .06*min(a - 2, np.sqrt(a**3/2) - a)
    z = h*np.exp(2j*np.pi*np.arange(16)/16)
    psi, dpsi = _around(a, z, f, v, s, q, p)
    r = a + z
    k = dpsi + big(r)*psi
    first = lambda y: np.mean(y/z)                                          # noqa: E731   first derivative at the centre
    # dK/dr on the circle from the polynomial through its values
    c = np.fft.fft(k)/16/h**np.arange(16)
    slope = np.array([sum(j*c[j]*x**(j - 1) for j in range(1, 12)) for x in z])
    metric_h = f(r)*(level(r)/f(r)**2*((n + 1)/r*psi - k) + r/f(r)*slope)
    h1 = s*s*(r*dpsi/f(r) + r*small(r)*psi)
    return np.mean(k), first(k), np.mean(metric_h), first(metric_h), np.mean(h1), f(a), np.real(np.imag(f(a + 1e-20j))/1e-20)


def _around(a, z, f, v, s, q, p, steps=12):
    """Psi and dPsi/dx at a + z by Runge-Kutta steps along straight lines."""
    y, d = np.array([q + 0*z, p + 0*z]), z/steps

    def rate(r, y):
        return np.array([y[1]/f(r), (v(r) + s*s)*y[0]/f(r)])
    for i in range(steps):
        r = a + i*d
        k1 = rate(r, y)
        k2 = rate(r + d/2, y + d/2*k1)
        k3 = rate(r + d/2, y + d/2*k2)
        k4 = rate(r + d, y + d*k3)
        y = y + d/6*(k1 + 2*k2 + 2*k3 + k4)
    return y


def _published(a, s, v2, inside, q, p):
    """K and the combination that Pani et al. (2009), equations (3.30)-(3.32), require to be continuous."""
    k, dk, h, dh, h1, f, df = _metric(a, s, inside, q, p)
    return k, 2/a**2*h - df*h - 2*f*dh + 4*h1 + 2*f*(1 + 2*v2)*dk


def _outside(l, s, radii):
    """Decaying polar solution at complex s for decreasing radii."""
    w, r = 1j*s, np.array(radii)
    far = max((30 + l*l)/abs(s), 1.05*radii[0])
    u, du = Path(l, w, 1, far, *_asymptotic(l, w, far), .999*radii[-1] + .001*2)(r)
    g, dg = superpotential(l, r)
    v = (1 - 2/r)*(l*(l + 1)/r**2 - 6/r**3)
    return (du + g*u)/(shift(l) - s), ((v + s*s)*u + dg*u + g*du)/(shift(l) - s)


COMPACT = (.10, .20, .25, .30, .35, .40, .4273, .455, .48)
SPEEDS = (-1., .05, .1, .2, .3, .5, .7, 1., 1.2, 2., 10., np.inf)


def _count(args):
    """For one l and one compactness: zeros of the matching condition with positive real part for every sound speed, from the change of phase
    around half of the right half-plane; and the largest change between two neighbouring points.  The contour is refined until that is below 1."""
    l, c = args
    size, a = 3.5 if l == 2 else 6.7, 1/c
    # out ~ exp(-s x) and the regular solution ~ exp(s y), y the travel time from the centre: a factor without zeros, real at both ends, takes both out
    y = np.arctanh(np.sqrt(2*c))/np.sqrt(2*c**3)

    def point(q):
        """The contour: up the line Re s = 0.003 for q < 1, then along the arc."""
        return complex(3e-3, size*q*q) if q <= 1 else size*np.exp(1j*np.pi/2*(2 - q))

    def values(q):
        s = point(q)
        z, dz = _outside(l, s, [a])
        left, scale = _centre(c, l, s)
        return [_condition(("GS", c, v), l, s, z[0], dz[0], left, scale)*np.exp(s*(tortoise(a) - y)) for v in SPEEDS]
    q = np.concatenate([np.linspace(0, 1, 41), np.linspace(1, 2, 15)[1:]])
    f = np.array([values(x) for x in q])
    for _ in range(14):
        turn = np.max(np.abs(np.angle(f[1:]/f[:-1])), axis=1)
        wide = np.flatnonzero(turn > 1)
        if not len(wide):
            break
        new = (q[wide] + q[wide+1])/2
        f = np.insert(f, wide + 1, np.array([values(x) for x in new]), axis=0)
        q = np.insert(q, wide + 1, new)
    turn = np.angle(f[1:]/f[:-1])
    whole = np.sum(turn, axis=0) - np.angle(f[-1]) + np.angle(f[0])          # both ends are real up to the small real part of the line
    return [int(round(-x/np.pi)) for x in np.sum(turn, axis=0)], float(np.max(np.abs(turn))), float(np.max(np.abs(whole/np.pi - np.round(whole/np.pi))))


def _centre(c, l, s):
    """Logarithmic derivative and value of the regular solution at the shell.  Its power series loses |s| y/2.3 digits off the real axis."""
    y = np.arctanh(np.sqrt(2*c))/np.sqrt(2*c**3)
    if abs(s.imag)*y < 12:
        return _regular(c, l, s), _scale(c, l, s)
    with mp.workdps(int(18 + abs(s)*y/2.3)):
        lam, z2 = l*(l + 1), 2*mpf(c)
        sig2 = mpc(s)**2/(2*mpf(c)**3)
        m, p, q, z, u, du = l + 1, mpf(1), mpf(0), mpf(1), mpf(1), mpf(l + 1)
        while True:
            m += 2
            p, q = ((2*(m - 2)**2 + sig2 - lam)*p - (m - 4)*(m - 3)*q)/(m*(m - 1) - lam), p
            z *= z2
            u, du = u + p*z, du + m*p*z
            if abs(m*p*z) < mpf(10)**-17*abs(u) and m > abs(s)*y:
                return complex((1 - 2*c)*du*c/u), complex(u)


def _condition(obj, l, s, q, p, left, scale):
    """Zero when the outgoing solution (value q, derivative p at the shell) fits the regular one inside (logarithmic derivative left, value
    scale): K the same on both sides, mass (s^2 + spring) (q - q_inside) = K.  Without poles."""
    within, without, mass, spring = shell(obj, l)
    left, stiff = left + within, mass*(s*s + spring)
    return (left*stiff*q - (p + without*q)*(stiff + left))*scale


def _regular(c, l, s):
    return inner(("GS", c), l, s)


def _scale(c, l, s):
    """The regular solution itself at the shell: makes the matching condition free of poles."""
    lam, a = l*(l + 1), 1/c
    sig2, z2 = s*s/(2*c**3), 2*c
    m, p, q, z, u = l + 1, 1., 0., 1., 1.
    while True:
        m += 2
        p, q = ((2*(m - 2)**2 + sig2 - lam)*p - (m - 4)*(m - 3)*q)/(m*(m - 1) - lam), p
        z *= z2
        u = u + p*z
        if abs(p*z) < 1e-17*abs(u):
            return u


def growth_rate(obj, l=2):
    """The positive roots of the matching condition between M s = 0.002 and 6."""
    def condition(s):
        q, p = _outside(l, s, [1/obj[1]])
        return float(np.real(_condition(obj, l, s, q[0], p[0], _regular(obj[1], l, s), _scale(obj[1], l, s)))*np.exp(s*tortoise(1/obj[1])))
    grid = np.geomspace(2e-3, 6, 36)
    values = [condition(s) for s in grid]
    return [brentq(condition, x, y, xtol=1e-12) for x, y, f, g in zip(grid[:-1], grid[1:], values[:-1], values[1:]) if f*g < 0]


def lowest_speed(c, l=2):
    """Smallest and largest v^2 for which the shell of a gravastar of this compactness has no growing mode."""
    a, n = 1/c, (l - 1)*(l + 2)/2
    within, without, mass, _ = shell(("GS", c, .5), l)
    _, _, d, dd = static(l, a, "polar")
    limit = 1/(1/(dd/d + without) - 1/(float(np.real(_regular(c, l, 0.))) + within))
    g = lambda v2: mass*2*(n + 1)*((a - 2)*(n*a + 2)*v2 - 1) - limit*a**3*(n*a + 1 - 2*(a - 2)*v2)      # noqa: E731
    return -g(0.)/(g(1.) - g(0.)), (n*a + 1)/(2*(a - 2))


# (v^2, compactness) on the two lines of Fig. 7 of Pani et al. (2009), taken from the curves in the arXiv file: "vanishing point" of the weakly
# damped modes (dashed), and the line below which an instability is extrapolated (solid)
VANISHING = ((0.0684, 0.1611), (0.0846, 0.1896), (0.1092, 0.2230), (0.2583, 0.3373), (0.4074, 0.3860), (0.5565, 0.4118), (0.7056, 0.4281), (0.8547, 0.4397), (1.0131, 0.4491))
EXTRAPOLATED = ((1.0149, 0.1176), (1.3149, 0.2133), (1.6149, 0.2749), (1.9299, 0.3186), (2.1501, 0.3417), (2.3500, 0.3586), (2.5599, 0.3736), (2.7601, 0.3859), (2.9800, 0.3988))


def silent(v2, l=2):
    """Largest compactness at which the shell can vibrate without radiating: at the frequency of the shell alone the regular solution
    inside has K = 0, and Psi = 0 outside."""
    def inside(c):
        within, _, _, spring = shell(("GS", c, v2), l)
        left, scale = _centre(c, l, 1j*np.sqrt(spring))
        return float(np.real((left + within)*scale))
    grid = [c for c in np.arange(.495, .003, -.003) if shell(("GS", c, v2), l)[3] > 0]
    before = inside(grid[0])
    for upper, lower in zip(grid[:-1], grid[1:]):
        now = inside(lower)
        if now*before < 0:
            return brentq(inside, lower, upper, xtol=1e-13)
        before = now
    raise ValueError("none")


def _signs(l):
    """Smallest P/q and q a of the stability criterion at 50 values of the compactness: it needs P > q > 0."""
    out = []
    for c in np.concatenate([np.linspace(.02, .49, 48), [.495, .499]]):
        within, without, _, _ = shell(("GS", c, .5), l)
        _, _, d, dd = static(l, 1/c, "polar")
        q = dd/d + without
        out.append(((float(np.real(_regular(c, l, 0.))) + within)/q, q/c))
    return np.min(out, axis=0)


def _no_response(c):
    """v^2 inside the stable range at which B = 0; and B just inside both edges."""
    low, high = lowest_speed(c)
    b = lambda v2: response(("GS", c, v2), 2, "polar")[0]                    # noqa: E731
    ends = low + 1e-4*(high - low), high - 1e-4*(high - low)
    return [number(brentq(b, *ends, xtol=1e-9), 6), number(b(ends[0])), number(b(ends[1]))]


def shell_stability():
    worst = 0.
    for c in (.2, .35, .4273, .47):
        for v2 in (-2., .1, .6, .9, 3., 1e7):
            for s in (.3, 1.7, .2 - .4j, -.33j):
                a = 1/c
                u = _scale(c, 2, s)
                inside = _published(a, s, v2, True, u, u*_regular(c, 2, s))
                one, two = _published(a, s, v2, False, 1., 0.), _published(a, s, v2, False, 0., 1.)
                q, p = np.linalg.solve(np.array([[one[0], two[0]], [one[1], two[1]]]), inside)
                worst = max(worst, abs(inner(("GS", c, v2), 2, s, "polar")/(p/q) - 1))
    cases = ((.40, .1), (.4273, .1), (.455, .5), (.48, 1.), (.49, 1.), (.40, np.inf), (.4273, np.inf), (.455, np.inf), (.40, .9), (.4273, .9))
    jobs = [(l, c) for l in (3, 2) for c in COMPACT]
    with ProcessPoolExecutor(WORKERS) as pool:
        roots = pool.map(growth_rate, [("GS", *q) for q in cases])
        signs = pool.map(_signs, (2, 3, 4, 6))
        found = dict(zip(jobs, pool.map(_count, jobs)))
        roots, signs = list(roots), np.min(list(signs), axis=0)
    step = max(q[1] for q in found.values())
    counted = {l: [[found[l, c][0][k] for c in COMPACT] for k in range(len(SPEEDS))] for l in (2, 3)}
    same = all(counted[l][k][j] == (0 if stable(("GS", c, v2), l) else 1) for l in counted for k, v2 in enumerate(SPEEDS) for j, c in enumerate(COMPACT))
    critical = {f"v^2 = {v2:g}": number(brentq(lambda c: lowest_speed(c)[0] - v2, .02, .4999), 5) for v2 in (.1, .5, 1.)}
    lower = [brentq(lambda c: lowest_speed(c)[0] - v2, .02, .4999) - c0 for v2, c0 in VANISHING]
    quiet = [silent(v2) - c0 for v2, c0 in EXTRAPOLATED]
    speeds = [.8, .85, .9, 1., 1.1, 1.2, 1.4, 1.6, 1.8, 2., 2.25, 2.5, 2.75, 3.]
    lines = {"compactness": [number(c, 4) for c in np.linspace(.02, .494, 80)], "v^2": speeds, "without radiation": [number(silent(v), 6) for v in speeds]}
    lines["lowest"], lines["highest"] = ([number(lowest_speed(c)[k], 6) for c in lines["compactness"]] for k in (0, 1))
    v2 = EXTRAPOLATED[1][0]
    centre = silent(v2)
    around = {f"{d:+g}": number(-mode(("GS", centre + d, v2), float(np.sqrt(shell(("GS", centre + d, v2), 2)[3]))).imag) for d in (-.02, -.005, 0., .005, .02)}
    rates = {f"compactness {c:g}, v^2 = {v2:g}": [number(x, 6) for x in r] for (c, v2), r in zip(cases, roots)}
    save("shell", {"closed form against the published matching conditions, largest relative difference": number(worst),
                   "number of growing modes": {f"l={l}": {f"v^2 = {v:g}": row for v, row in zip(SPEEDS, table)} for l, table in counted.items()}, "compactness": COMPACT,
                   "criterion agrees with every count": bool(same), "largest change of phase between two points": number(step), "largest stable compactness, l=2": critical,
                   "stable range of v^2, l=2": {f"{c:g}": [number(x, 4) for x in lowest_speed(c)] for c in (.10, .20, .30, .35, .40, .4273, .44, .45, .455, .48, .49, .499)},
                   "smallest P/q and q a, l = 2, 3, 4, 6": [number(x) for x in signs],
                   "stable range: v^2 with B = 0, B at the lower and at the upper edge": {f"{c:g}": _no_response(c) for c in (.20, .30, .40, .4273, .455)},
                   "growth rates M s": rates,
                   "lowest stable v^2 as a line, minus the published vanishing point (compactness)": [number(x) for x in lower],
                   "line without radiation, minus the published extrapolated line (compactness)": [number(x) for x in quiet],
                   "lines": lines,
                   f"damping rate at v^2 = {v2:g}, against the distance in compactness from the line at {centre:.6f}": around})


def growth():
    """A smooth pulse on gravastars whose shell is unstable: growth of the field in the time domain against the root above."""
    out = {}
    for c, v2, end, dt in ((.40, .1, 120., .25), (.48, 1., 120., .1), (.40, np.inf, 45., .05), (.4273, .9, 120., .25)):
        problem = Evolution(("GS", c, v2), "polar", reach=30., record=(6.,), degree=18)
        pulse = (lambda x: np.exp(-(x - 12)**2/4), lambda x: -(x - 12)/2*np.exp(-(x - 12)**2/4)*(-1))
        u, far, near, _, _ = problem.run([pulse], [(int(end/dt), dt)])
        y = np.abs(near[:, 0, 0])
        late = slice(int(.7*len(y)), None)
        slope = float(np.polyfit(np.arange(len(y))[late]*dt, np.log(y[late]), 1)[0])
        out[f"compactness {c:g}, v^2 = {v2:g}"] = {"rate in the evolution": number(slope, 5), "roots": [number(x, 5) for x in growth_rate(("GS", c, v2))], "field at the end": number(y[-1])}
    save("growth", out)


def love():
    """B/12 of a gravastar with a stiff shell, d(pressure)/d(density) infinite, against the published limits of the Love numbers near the horizon
    (Cardoso et al. 2017, table I): 16/[5(23 - 6 ln 2 + 9 ln xi)] and 32/[5(43 - 12 ln 2 + 18 ln xi)], xi = R/2M - 1.  Static solutions in closed form."""
    def closed(r):
        """U, U', D, D' for axial and for polar waves with l = 2."""
        r = mpf(r)
        f = 1 - 2/r
        u, du = r**3, 3*r*r*f
        d = 5*u*(-mp.log(f)/32 - 1/(16*r) - 1/(16*r*r) - 1/(12*r**3) - 1/(8*r**4))
        dd = 3*f/r*d - 5/u
        g, dg = superpotential(2, r)
        v = f*(6/r**2 - 6/r**3)
        return {"axial": (u, du, d, dd), "polar": tuple(z/2 for z in (du + g*u, (v + dg)*u + g*du, dd + g*d, (v + dg)*d + g*dd))}
    with mp.workdps(30):
        same = max(abs(float(x) - y)/abs(y) for parity, q in closed(3.3).items() for x, y in zip(q, static(2, 3.3, parity)))
        rows = {}
        for xi in (1e-2, 1e-3, 1e-4, 1e-5):
            obj, solutions, log = ("GS", 1/(2*(1 + xi)), np.inf), closed(2*(1 + mpf(xi))), np.log(xi)
            for parity, limit in (("polar", 16/(5*(23 - 6*np.log(2) + 9*log))), ("axial", 32/(5*(43 - 12*np.log(2) + 18*log)))):
                u, du, d, dd = solutions[parity]
                k = float(np.real(inner(obj, 2, 0., parity)))
                rows.setdefault(parity, {})[f"xi = {xi:g}"] = [number(float((du - k*u)/(k*d - dd))/12, 6), number(limit, 6)]
    save("love", {"static solutions, closed form against series at r = 3.3": number(same), **{f"{p}: B/12, published limit": q for p, q in rows.items()}})


# ------------------------------------------------------------------------------------------------- vibration of the shell
def mode(obj, guess, l=2):
    """Complex frequency w - i g of the vibration of the shell, by the secant method on the condition without poles."""
    a = 1/obj[1]

    def difference(s):
        q, p = _outside(l, s, [a])
        return _condition(obj, l, s, q[0], p[0], *_centre(obj[1], l, s))
    s0, s1 = -1j*guess*(1 + 3e-4), -1j*guess*(1 - 4e-4) - 1e-4
    f0, f1 = difference(s0), difference(s1)
    for _ in range(40):
        s0, s1, f0 = s1, s1 - f1*(s1 - s0)/(f1 - f0), f1
        if abs(s1 - s0) < 1e-14:
            break
        f1 = difference(s1)
    return 1j*s1


def vibration():
    """A narrow vibration at w_s with damping rate g takes from the wave at the horizon of the hole the band 4 pi g/T^2:
    energy = 4 pi g/T^2 dE_horizon/dw at w_s.  Compared with the energy of R of the main table (polar part)."""
    table = json.loads((HERE/"results"/"encounters.json").read_text(encoding="utf-8"))["encounters"]
    out = {}
    for name, obj, guess in (("gravastar 0.30", ("GS", .30, .9), .46), ("gravastar 0.40", ("GS", .40, .9), .312), ("gravastar 0.4273", ("GS", .4273, .9), .24), ("gravastar 0.33 (v^2 = 0.8)", ("GS", .33, .8), .40)):
        z = mode(obj, guess)
        wave = Waves(2, z.real)
        band = 4*np.pi*-z.imag*abs(wave.a_in)**2
        row = {"frequency": number(z.real, 6), "damping rate": number(-z.imag, 4), "transmission T^2": number(1/abs(wave.a_in)**2, 4), "band": number(band, 4), "B": number(response(obj, 2, "polar")[0], 5)}
        if name in ("gravastar 0.40", "gravastar 0.4273"):
            for key in ("4.02|0", "4.2|0", "5|0", "6|0", "8|0"):
                o = Orbit.unbound(*map(float, key.split("|")))
                w = o.waves(2, z.real)
                density = sum(flux(2)/np.pi*z.real**2*abs(amplitudes(w, o, m)[0]/w.wronskian())**2 for m in (-2, 0, 2))
                cell = table[key]["objects"][name]
                row[f"energy over that at the horizon, orbit {key}"] = {"formula": number(band*density/table[key]["energy at the horizon"], 4),
                                                                       "whole R": number(cell["energy of R over energy at the horizon"], 4)}
        out[name] = row
    save("vibration", out)


# ------------------------------------------------------------------------------------------------ complete orbits, w -> 0
def _tidal(o, l, m, parity):
    """J = int (a D + b D') exp(-i m phi) dt and J1 = int [t (a D + b D') + c D] exp(-i m phi) dt over the complete orbit."""
    r, t, phi, dt, speed = o.r.ravel(), o.t.ravel(), o.phi.ravel(), o.weight.ravel(), o.speed.ravel()
    y = np.linspace(o.split**-.5, 1e-7**.5, 60)                             # y = r^(-1/2) carries the orbit to infinity
    yy, h = panels(y)
    far = yy**-2.
    rate, turn = o.rates(far)
    jac = -2*yy**-3.
    tt, _ = running(rate*jac, h, o.time)
    pp, _ = running(turn*jac, h, o.angle)
    ww = h[:, None]*np.polynomial.legendre.leggauss(yy.shape[1])[1]*rate*jac
    r, t, phi, dt, speed = (np.concatenate([x, z.ravel()]) for x, z in ((r, far), (t, tt), (phi, pp), (dt, ww), (speed, 1/rate)))
    d, dd = decaying(l, r, parity)
    j = j1 = 0.
    for sign in (1, -1):
        a, b, c = strength(o, l, m, r, sign*speed)
        e = np.exp(-1j*sign*m*phi)*dt
        j = j + np.sum(e*(a*d + b*dd))
        j1 = j1 + np.sum(e*(sign*t*(a*d + b*dd) + c*d))
    return j, j1


def low():
    """Z_out/c = J - s J1 + ... as w -> 0 (s = -i w), c = W[U, out]/5: orbit without window or width.  For polar waves of a parabolic orbit the
    tidal field falls as t^-2 only; then the first correction is -|w| times a constant instead.  And the net tidal kick J of parabolic orbits,
    whose part with m = l vanishes in Newtonian gravity for every l."""
    kick = {}
    for rp in (4.1, 4.4, 5., 6., 8., 11., 15., 30., 100.):
        o = Orbit.unbound(rp, 0.)
        two, none, one, three, first = (_tidal(o, l, m, parity)[0].real for l, m, parity in ((2, 2, "polar"), (2, 0, "polar"), (2, 1, "axial"), (3, 3, "polar"), (3, 1, "polar")))
        kick[f"r_p={rp:g}"] = {"J(m=0)": number(none, 5), "J(m=2)/J(m=0)": number(two/none, 4), "J(m=1)": number(one, 5), "l=3: J(m=3)/J(m=1)": number(three/first, 4)}
    out = {"net tidal kick, parabolic orbits": kick}
    for rp, v in ((5., .3), (5., 0.)):
        o = Orbit.unbound(rp, v)
        for m in (1, 0, 2):
            parity = "axial" if m == 1 else "polar"
            j, j1 = _tidal(o, 2, m, parity)
            rows = {}
            for w in (4e-3, 2e-3, 1e-3, 5e-4):
                wave = o.waves(2, w)
                u, du, _, _ = static(2, 4., parity)
                f, df = wave.out(np.array([4.]), parity)
                c = ((du*f - u*df)/5)[0]
                z = amplitudes(wave, o, m)[0]/c
                rows[f"{w:g}"] = [number(float(q), 6) for q in (z.real, z.imag, ((z - j)/w).real, ((z - j)/w).imag)]
            out[f"r_p={rp:g} v={v:g} m={m}"] = {"J": number(j.real, 8), "J1 (imaginary part)": number(j1.imag, 6) if v or m == 1 else "does not converge", "Z/c re, im, (Z/c - J)/w re, im": rows}
    save("low", out)


# ------------------------------------------------------------------------------------------------------- distant orbits
def _parabola(power, m, order):
    """int |d^n/dt^n (r^power exp(-i m phi))|^2 dt/(pi 2^(1/2)) for a parabola with periastron 1, exactly.  With r = 1 + T^2, exp(i phi) = (1 + i T)/(1 - i T)
    and dt = 2^(1/2) (1 + T^2) dT every derivative is a sum of products of powers of 1 + i T and 1 - i T; int (1 + i T)^-a (1 - i T)^-b dT is a beta integral."""
    f = {(power - m, power + m): Fraction(1)}
    for _ in range(order):
        g = {}
        for (x, y), c in f.items():
            for key, v in (((x - 2, y - 1), c*x), ((x - 1, y - 2), -c*y)):
                g[key] = g.get(key, 0) + v
        f = g
    total = Fraction(0)
    for (x, y), c in f.items():
        for (u, v), d in f.items():
            a, b = -(x + v + 1), -(y + u + 1)
            if a > 0 and b > 0:
                total += c*d*Fraction(2*factorial(a + b - 2), factorial(a - 1)*factorial(b - 1)*2**(a + b - 1))
    return total/2**order


def _distant(args):
    rp, w, objects = args
    o = Orbit(2.*rp, 1.)
    wave, out = o.waves(2, w), []
    for parity, ms in (("polar", (-2, 0, 2)), ("axial", (-1, 1))):
        z = np.array([amplitudes(wave, o, m)/wave.wronskian() for m in ms])
        horizon, far = flux(2)/np.pi*w*w*np.sum(np.abs(z)**2, axis=0)
        out += [far, horizon] + [abs(transfer(q, wave, parity))**2*horizon for q in objects]
    return out


def distant():
    """Parabolic orbits far out, l = 2.  The tide of the body induces the quadrupole Q_ij = (B/6) n_i n_j/r^3 (trace removed) beside its own r^2 n_i n_j,
    for axial waves the current quadrupole (B/4) n_i L_j/r^4 beside r n_i L_j.  The quadrupole formula then gives R/Psi r_p^5/|B|, and (16/45) (dE_ij/dt)^2
    the energy absorbed by the hole.  All four limits without any free number."""
    polar = lambda power, order: _parabola(power, 2, order)/2 + _parabola(power, 0, order)/6       # noqa: E731
    squares = polar(-3, 3)/polar(2, 3), _parabola(-4, 1, 3)/_parabola(1, 1, 3)
    limits = [float(polar(2, 3))*np.pi*2**.5/5, float(polar(-3, 1))*np.pi*2**.5*16/5, float(squares[0])**.5/6, float(squares[1])**.5/4]
    objects = {n: q for n, q in OBJECTS.items() if n in ("gravastar 0.30", "sphere r=2.5")}
    x, g = np.polynomial.legendre.leggauss(8)
    radii, rows = np.array([30., 60., 120., 240.]), []
    with ProcessPoolExecutor(WORKERS) as pool:
        for rp in radii:
            edges = np.concatenate([[0.], np.geomspace(3e-3, 16., 8)])*rp**-1.5
            w = np.concatenate([(a + b)/2 + (b - a)/2*x for a, b in zip(edges[:-1], edges[1:])])
            k = np.concatenate([(b - a)/2*g for a, b in zip(edges[:-1], edges[1:])])
            e = (k @ np.array(list(pool.map(_distant, [(rp, y, list(objects.values())) for y in w], chunksize=4)))).reshape(2, -1)
            size = [[np.sqrt(e[i, 2+j]/e[i, 0])*rp**5/abs(response(q, 2, parity)[0]) for j, q in enumerate(objects.values())] for i, parity in enumerate(("polar", "axial"))]
            rows.append([e[0, 0]*rp**3.5, e[0, 1]*rp**7.5] + size[0] + size[1])
    rows = np.array(rows)
    found = np.linalg.solve(np.column_stack([np.ones(4), 1/radii, radii**-1.5, radii**-2.]), rows)[0]
    names = ["energy at infinity r_p^3.5", "energy at the horizon r_p^7.5"] + [f"R/Psi r_p^5/|B|, {p}, {n}" for p in ("polar", "axial") for n in objects]
    exact = [limits[0], limits[1], limits[2], limits[2], limits[3], limits[3]]
    save("distant", {"periastron": radii.tolist(), "square of 6 R/Psi r_p^5/|B|, polar": str(squares[0]), "square of 4 R/Psi r_p^5/|B|, axial": str(squares[1]),
                     **{n: {"quadrupole formula": number(q, 7), "here": [number(v, 6) for v in row], "extrapolated / formula - 1": number(f/q - 1)}
                        for n, q, row, f in zip(names, exact, rows.T, found)}})


def _wall(r, b):
    """A rigid object without losses: edge at r, polar static response b.  None if U + b D has a zero at or outside r (U/D increases with r): it then has a growing mode."""
    u, du, d, dd = static(2, r, "polar")
    return None if u + b*d < 1e-6 else ("ROBIN", float(tortoise(r)), float((du + b*dd)/(u + b*d)), np.inf)


def _rigid(args):
    """Polar waves of a parabolic orbit at one frequency: energy at infinity and at the horizon, b of every object, W/(5 c^2) with c = W[U, out]/5 read at several radii.
    ("TWIN", x) is the wall where the Regge-Wheeler function vanishes instead of the Zerilli-Moncrief function."""
    rp, w, objects, radii = args
    o = Orbit(2.*rp, 1.)
    wave = o.waves(2, w)
    horizon, far = np.sum(np.abs(np.array([amplitudes(wave, o, m)/wave.wronskian() for m in (-2, 0, 2)]))**2, axis=0)
    u, du = np.array([static(2, r, "polar")[:2] for r in radii]).T
    v, dv = wave.out(np.array(radii), "polar")
    turn = (2 + 1j*w)/(2 - 1j*w)                                            # Chandrasekhar's map between the two kinds of waves
    b = [turn*transfer(("WALL", q[1], None), wave, "axial") if q[0] == "TWIN" else transfer(q, wave, "polar") for q in objects]
    return [far, horizon] + b + list(5*wave.wronskian()/(du*v - u*dv)**2)


def rigid():
    """The sphere r = 2.5M against rigid objects with the same static response and other edges, and the exact rate at which b changes with the edge.
    Then the form of b with two numbers, static response and absorption, against the radius at which it is matched to the outgoing wave.
    Then the equivalent sphere of four gravastars, with the wall on either of the two master functions."""
    sphere, star = OBJECTS["sphere r=2.5"], OBJECTS["gravastar 0.30"]
    own, other = response(sphere, 2, "polar")[0], response(star, 2, "polar")[0]
    edges, radii, distances = (2.6, 2.75, 3., 10/3), (2.3, 2.6, 3., 4., 7.), (4.2, 5., 6., 8., 12., 24.)
    stars, moved, reading, walls = [("GS", .30, .9), ("GS", .30, 1.5), ("GS", .40, 2.), ("GS", .4273, 3.)], [], {}, {}
    twins = [("TWIN", float(tortoise(sphere_radius(response(q, 2, "polar")[0], 2, "axial")))) for q in stars]
    objects = [sphere, star] + [_wall(r, own) for r in edges] + stars + [same_response(q, 2, "polar") for q in stars] + twins
    x, g = np.polynomial.legendre.leggauss(8)
    with ProcessPoolExecutor(WORKERS) as pool:
        for rp in distances:
            corners = 16*rp**-1.5*np.linspace(0, 1, 13)**1.5
            corners[0] = 1e-4*corners[-1]
            w = np.concatenate([(a + b)/2 + (b - a)/2*x for a, b in zip(corners[:-1], corners[1:])])
            k = np.concatenate([(b - a)/2*g for a, b in zip(corners[:-1], corners[1:])])*w*w
            f = np.array(list(pool.map(_rigid, [(rp, y, objects, radii) for y in w], chunksize=4)))
            near, b, c = k*f[:, 1].real, f[:, 2:2 + len(objects)], f[:, 2 + len(objects):]
            size = lambda q: float(np.sqrt(np.sum(near*np.abs(q)**2)))       # noqa: E731
            moved.append([number(size(b[:, 2 + j] - b[:, 0])/size(b[:, 0])) for j in range(len(edges))])
            reading[f"r_p={rp:g}"] = {name: {f"{r:g}": number(size(b[:, j] - c[:, i]*(v - 12.8j*w))/size(b[:, j])) for i, r in enumerate(radii)}
                                      for j, (name, v) in enumerate((("sphere r=2.5", own), ("gravastar 0.30", other)))}
            n, k = 2 + len(edges), len(stars)
            walls[f"r_p={rp:g}"] = {f"gravastar {q[1]:g}, v^2={q[2]:g}": [number(size(b[:, n + j*k + i] - b[:, n + i])/size(b[:, n + i])) for j in (1, 2)] for i, q in enumerate(stars)}
    slopes = []
    for w in (.05, .2, .4):
        wave, h = Waves(2, w), 1e-3
        for r, v in ((2.6, own), (3., own), (10/3, other)):
            at = float(tortoise(r))
            q = [transfer(_wall(float(radius(np.array([at + j*h]))[0][0]), v), wave, "polar") for j in (-2, -1, 1, 2)]
            u, du, d, dd = static(2, r, "polar")
            f, df = (p[0] for p in wave.out(np.array([r]), "polar"))
            slope = -w*w*wave.wronskian()*(u + v*d)**2/(df*(u + v*d) - f*(du + v*dd))**2
            slopes.append(abs((q[0] - 8*q[1] + 8*q[2] - q[3])/(12*h)/slope - 1))
    wave = Waves(2, 2*6**-1.5)                                              # l = m = 2 on the innermost stable circular orbit, the largest frequency of an inspiral
    inspiral = {f"gravastar {q[1]:g}, v^2={q[2]:g}": number(abs(transfer(same_response(q, 2, "polar"), wave, "polar")/transfer(q, wave, "polar") - 1)) for q in stars}
    save("rigid", {"periastron": list(distances),
                   "polar response of the sphere r = 2.5M with another edge: relative difference of R": {f"{r:.4g}": row for r, row in zip(edges, np.array(moved).T.tolist())},
                   "error of the form with two numbers, against the radius where it is matched": reading,
                   "error of the equivalent sphere: wall on the Zerilli-Moncrief and on the Regge-Wheeler function": walls,
                   "error of the equivalent sphere at M omega = 0.136, the end of a circular inspiral": inspiral,
                   "slope d b/d x_e against -w^2 W Y^2/W[out, Y]^2, largest relative difference": number(max(slopes))})


def _published_loss(g):
    """Functions E^E and E^B of the Lorentz factor in the energy that tides add to the radiation of a scattering, leading order in G:
    arXiv:2204.06556, equation (21) and table I.  The sign of 28288 g^4 is not that of the text at hand but follows from their expansion (26)."""
    with mp.workdps(40):
        g = mpf(g)
        r, out = mp.sqrt(g*g - 1), []
        one = mp.polyval([937, 1551, -2463, -5645, 20415, 65965, -349541, 535057, -360356, 92160], g)/(2*(g + 1)**3*r)
        two = (g - 1)*mp.polyval([1559, 3716, -1630, -11660, 28288, 155292, -543442, 535212, -180775], g)/(4*(g + 1)**3*r)
        for f1, f2 in ((one, 30*r*(21*g**4 - 14*g*g + 9)), (two, 210*r**3*(1 + 3*g*g))):
            out.append(float(f1 + f2*mp.log((g + 1)/2) - f2*g*(2*g*g - 3)/(4*(g*g - 1))*mp.acosh(g)/r))
        return out


def _passing(b, v):
    """The unbound orbit with impact parameter b and velocity v at infinity."""
    energy = 1/np.sqrt(1 - v*v)
    return Orbit(*_hyperbola(energy, b*v*energy))


def _interference(args):
    b, v, w, objects = args
    o = _passing(b, v)
    wave, out, inside = o.waves(2, w), [], 0.
    for parity, ms in (("polar", (-2, 0, 2)), ("axial", (-1, 1))):
        z = np.array([amplitudes(wave, o, m)/wave.wronskian() for m in ms])
        out += [flux(2)/np.pi*w*w*np.sum(2*np.real(np.conj(z[:, 1])*transfer(q, wave, parity)*z[:, 0])) for q in objects]
        inside += flux(2)/np.pi*w*w*np.sum(np.abs(z[:, 0])**2)
    return out + [inside]


def scattering():
    """Fast and distant encounters: the energy that the object adds, 2 Re <Psi, R>, over (15 pi/64) (B/72)/b^7, against the published functions,
    and the energy at the horizon, over (5 pi/16)/b^7, against (g^2 - 1)^(1/2) (21 g^4 - 14 g^2 + 1), arXiv:2411.03382, equation (75)."""
    objects = {n: q for n, q in OBJECTS.items() if n in ("gravastar 0.30", "sphere r=2.5")}
    x, h = np.polynomial.legendre.leggauss(8)
    impact, out = np.array([100., 200., 400., 800.]), {}
    names = [(parity, n) for parity in ("polar", "axial") for n in objects] + [("horizon", "hole")]
    size = np.array([response(objects[n], 2, parity)[0]/72*15*np.pi/64 for parity, n in names[:-1]] + [5*np.pi/16])
    with ProcessPoolExecutor(WORKERS) as pool:
        for v in (.3, .6, .9):
            g, rows = 1/np.sqrt(1 - v*v), []
            for b in impact:
                edges = np.concatenate([[0.], np.geomspace(1e-2, 14., 8)])*g*v/b
                w = np.concatenate([(p + q)/2 + (q - p)/2*x for p, q in zip(edges[:-1], edges[1:])])
                k = np.concatenate([(q - p)/2*h for p, q in zip(edges[:-1], edges[1:])])
                rows.append(k @ np.array(list(pool.map(_interference, [(b, v, y, list(objects.values())) for y in w], chunksize=4)))*b**7/size)
            rows = np.array(rows)
            found = np.linalg.solve(np.vander(1/impact, increasing=True), rows)[0]
            short = np.linalg.solve(np.vander(1/impact[1:], increasing=True), rows[1:])[0]
            for i, (parity, n) in enumerate(names):
                exact = np.sqrt(g*g - 1)*(21*g**4 - 14*g*g + 1) if parity == "horizon" else _published_loss(g)[parity == "axial"]
                out[f"v = {v:g}, {parity}, {n}"] = {"published": number(exact, 6), "here at b = 100, 200, 400, 800": [number(q, 6) for q in rows[:, i]], "extrapolated": number(found[i], 6),
                                                    "extrapolated / published - 1": number(found[i]/exact - 1), "without b = 100": number(short[i]/exact - 1)}
                print(v, parity, n, out[f"v = {v:g}, {parity}, {n}"], flush=True)
    save("scattering", out)


# ---------------------------------------------------------------------------------------------------- the exact late field
class Cut:
    """Both solutions at s = -kappa on the upper (side = 1) or lower (-1) lip of the branch cut."""

    def __init__(self, l, kappa, side, parity):
        self.l, self.s, self.parity, w = l, -kappa, parity, -1j*kappa
        far, join = -1j*side*max(45/kappa, 60.), complex(60.)               # a ray on which the asymptotic series is safe
        _, phi, dphi = Path(l, w, 1, far, *_asymptotic(l, w, far), join).last
        self.line = Path(l, w, 1, join, phi, dphi, complex(2.01))
        self.regular = Path(l, w, -1, complex(2.5), *_frobenius(l, w), join)

    def __call__(self, r, sign):
        """sign = 1: ~ exp(-s x) at infinity; -1: ~ exp(s x) at the horizon.  Value and x derivative."""
        r, s = np.asarray(r, complex), self.s
        u, du = (self.line if sign == 1 else self.regular)(r)
        if self.parity == "axial":
            return u, du
        g, dg = superpotential(self.l, r)
        v = (1 - 2/r)*(self.l*(self.l + 1)/r**2 - 6/r**3)
        norm = shift(self.l) - sign*s
        return (du + g*u)/norm, ((v + s*s)*u + dg*u + g*du)/norm


GAUSS, WEIGHTS = np.polynomial.hermite_e.hermegauss(8)


@lru_cache(None)
def _tracks(parity):
    """The withheld bodies along their orbits: time, source with weights, places on which the source is spread."""
    out = []
    for *_, body in bodies(WITHHELD, parity):
        t, h = panels(np.linspace(-body.end, body.end, int(np.ceil(body.end/4)) + 1)*(1 - 1e-15))
        dt, t = (h[:, None]*np.polynomial.legendre.leggauss(t.shape[1])[1]).ravel(), t.ravel()
        r, v, phi = body.at(t)
        w = window(t, body.full, body.end)[0]*np.exp(-1j*body.m*phi)*dt
        out.append((t, *(w*q for q in strength(body.orbit, body.l, body.m, r, v)), radius((tortoise(r)[:, None] + body.sigma*GAUSS).ravel())[0]))
    return out


def _lip(args):
    """int exp(-s u) R du at s = -kappa for all withheld objects and bodies of one parity: (object, body)."""
    kappa, side, parity = args
    cut = Cut(2, kappa, side, parity)
    source = []
    for t, a, b, c, near in _tracks(parity):
        u, du = (q.reshape(len(t), len(GAUSS)) @ WEIGHTS/np.sqrt(2*np.pi) for q in cut(near, 1))
        source.append(np.sum(np.exp(-cut.s*t)*((a - cut.s*c)*u + b*du)))
    (u,), (du,) = cut(np.array([2.6]), -1)
    (v,), (dv,) = cut(np.array([2.6]), 1)
    passed = []
    for obj in WITHHELD[parity].values():
        r = np.array([edge(obj)])
        (i,), (di,) = cut(r, -1)
        (o,), (do,) = cut(r, 1)
        k = -2*(r[0] - 2)/r[0]**2 - do/o if obj[0] == "WH" else inner(obj, 2, cut.s, parity)
        passed.append(-i/o if np.isinf(k) else -(di - k*i)/(do - k*o))
    return np.outer(passed, source)/(du*v - u*dv)


def late():
    """The field after the last wave of the ringdown is an integral along the branch cut, without any evolution.  The rule that reads q0 and q1
    from a finite record is applied to it at the ends the evolutions used: what remains is the error of the rule, which knows two orders of the tail."""
    x, g = np.polynomial.legendre.leggauss(12)
    edges = np.array([0, 1e-6, 1e-5, 5e-5, 2e-4, 6e-4, 1.5e-3, 3e-3, 6e-3, .012, .022, .036, .055])     # the field at u needs kappa ~ 4/u
    kappa = np.concatenate([(a + b)/2 + (b - a)/2*x for a, b in zip(edges[:-1], edges[1:])])
    weight = np.concatenate([(b - a)/2*g for a, b in zip(edges[:-1], edges[1:])])
    universal, predictions, out = Universal(2), load("predictions.json"), {}
    with ProcessPoolExecutor(WORKERS) as pool:
        for parity in ("axial", "polar"):
            lips = np.array(list(pool.map(_lip, [(k, side, parity) for side in (1, -1) for k in kappa], chunksize=4)))
            upper, lower = lips[:len(kappa)], np.conj(lips[len(kappa):])
            measured = load(f"withheld_{parity}.json")
            keys = [(rp, v, m) for rp, v in WITHHELD["orbits"] for m in HARMONICS[parity]]
            for i, name in enumerate(WITHHELD[parity]):
                for j, (rp, v, m) in enumerate(keys):
                    key = "|".join((parity, name, f"{rp:g}", f"{v:g}", str(m)))
                    row, p = measured[key]["numbers"], predictions[key]["numbers"]
                    for c, part in enumerate((upper[:, i, j] + lower[:, i, j], (upper[:, i, j] - lower[:, i, j])/1j)):
                        q0, q1 = p["q0"][c], p["q1"][c]
                        if m == 0 and c == 1:
                            continue
                        jump = -np.imag(part/2)/np.pi*weight                # R(u) = sum of jump exp(-kappa u)
                        first = q1 - q0/2 if parity == "polar" else q1
                        for n in ("q0", "q1"):
                            end = row[n]["end"][c]
                            y = end + np.concatenate([[0], np.geomspace(1, 60*end, 60)])
                            u = ((y[:-1] + y[1:])[:, None]/2 + np.diff(y)[:, None]/2*x).ravel()
                            du = (np.diff(y)[:, None]/2*g).ravel()
                            rest = (np.exp(-np.outer(u, kappa)) @ jump - universal.tail(q0, first, u))*du
                            e0, e1 = np.linalg.solve(universal._matrix(end), [-np.sum(u**2*rest), -np.sum(u**3*rest)])
                            z = row[n]
                            out[f"{key} {n}{'im' if c else 're'}"] = [number(q) for q in (z["measured"][c] - p[n][c], e0 if n == "q0" else e1 + (e0/2 if parity == "polar" else 0),
                                                                                         z["uncertainty"][c], predictions[key]["target"][n], end)] + [z["verdict"][c]]
    before = [abs(q[0])/q[2] for q in out.values()]
    after = [abs(q[0] - q[1])/q[2] for q in out.values()]
    print("largest difference in units of the uncertainty: %.2f, with the exact late field %.2f; above 1: %d and %d of %d"
          % (max(before), max(after), sum(b > 1 for b in before), sum(a > 1 for a in after), len(out)))
    save("late", {"columns": ["measured - predicted", "the rule applied to the exact late field - predicted", "uncertainty", "target", "end of the record", "verdict"], **out,
                  "largest difference over uncertainty": [number(max(before)), number(max(after))]})


if __name__ == "__main__":
    start = time.time()
    {"shell": shell_stability}.get(sys.argv[1], globals().get(sys.argv[1]))()
    print(f"{time.time() - start:.0f} s")
