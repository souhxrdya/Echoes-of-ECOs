"""How much a slow tide can lose to reactions of the matter: an upper limit that the density profile alone fixes.  DERIVATION.md, section 1.

    python tide.py newton      Newtonian stars (ritz.py): the sum rule, the half disc, the limit at finite frequency
    python tide.py modes       general relativity: what all buoyancy modes carry together
    python tide.py disc        general relativity: random laws of viscosity and relaxation
    python tide.py whole       general relativity: the friction of random laws up to a frequency w1 against the integrated limit
    python tide.py jump        general relativity: a density jump with a finite conversion time against the formula with one pole
    python tide.py stars       neutron stars of 1 to 2 solar masses: largest dissipative tidal deformability and largest phase shift
    python tide.py viscosity   one star, bulk viscosity from small to large: the published linear law and what happens beyond it
    python tide.py finite      Newtonian stars: the largest loss by bulk viscosity where the tide is no longer slow
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import store                                                                 # noqa: F401  before numpy
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq, minimize_scalar

import ritz
from bodies import KM, SATURATION, SECOND, matched, of_mass
from fluid import MATTER, Fluid, Hybrid, Star, find, poles
from reacting import Reacting, answer, diffusing, relaxing, stiff, viscous
from store import WORKERS, save

PHASE = 75/1024/18                                                           # d(phase)/d(ln w) = -PHASE m_A^2/(m_B M) Im B(w)


class Smooth:
    """Random positive profile whose logarithm is a polynomial: up to `spread` decades to either side."""

    def __init__(self, rng, spread=1.5):
        c = rng.uniform(-1, 1, 4)
        self.c, self.kept = spread*c/np.sum(np.abs(c)), {}

    def __call__(self, x):
        key = (len(x), float(x[1]))
        if key not in self.kept:
            self.kept[key] = 10**np.polynomial.chebyshev.chebval(2*np.clip(x, 0, 1) - 1, self.c)
        return self.kept[key]


def random_law(rng, w, kind, slowest=1.5, spread=1.5):
    """c^2 - c_e^2 as a function of s (local rate), radius and c_e^2; Y(x): largest w T.  kind 0: bulk viscosity, 1: one relaxing reaction, 2: three."""
    if kind == 0:
        a, f = 10**rng.uniform(-3, 3), Smooth(rng)                           # zeta/(rho + p) falls with c_e^2 towards the surface; a constant one piles up in a layer there that no grid resolves
        return (lambda s, x, c2: s*a*f(x)*c2), None
    parts = [(10**rng.uniform(-2, slowest)/w, 10**rng.uniform(-2, .5), Smooth(rng, spread), Smooth(rng, .5)) for _ in range(1 if kind == 1 else 3)]

    def law(s, x, c2):
        out = 0
        for T, a, f, g in parts:
            y = s*T*f(x)
            out = out + a*c2*g(x)*y/(1 + y)
        return out
    return law, lambda x: max(np.max(w*T*f(x)) for T, a, f, g in parts)


def verdict(z, Y):
    """How far z = [B(w) - B_e(w)]/(w^2 N kappa) reaches in the disc |z|^2 <= Re z + Y Im z, and its imaginary part against the largest one."""
    return abs(z)**2/(z.real + Y*z.imag), z.imag/((Y + np.sqrt(1 + Y*Y))/2)


# Newtonian

def newton(_=None, count=600):
    out = {}
    for profile in (ritz.polytrope, ritz.parabola):
        q = ritz.Ritz(profile)
        f = q.flows()
        kappa, cap, E = f["Ks"] - f["Kb"], f["Ks"] - f["B"]**2/f["S1"], f["S1"]/f["B"]
        row = dict(f, kappa=kappa, cap=cap, mean=E, Ks_static=ritz.volume_preserving(profile))
        # all modes of frozen stratification
        row["frozen"] = []
        for name, more in (("0.01", .01*q.ce2), ("0.1", .1*q.ce2), ("1", q.ce2), ("10", 10*q.ce2), ("0.1, core only", .1*q.ce2*np.exp(-(q.r/.35)**2)), ("0.3, envelope only", .3*q.ce2/(1 + np.exp(-(q.r - .7)/.04)))):
            H = q.C + q.form(more*q.rho, q.div)
            lam, X = eigh((H + H.T)/2, q.M)
            b, up = q.N*(q.p @ q.M @ X)**2, lam > 1e-9
            low = {str(w): float(np.sum(b[up & (lam < w*w)]/lam[up & (lam < w*w)]**2)/(cap/(1 - 2*w*w/E))) for w in (.2, .3, .5, .7)}
            row["frozen"].append(dict(stratification=name, S0=float(np.sum(b[up]/lam[up])/f["B"]), Sm1=float(np.sum(b[up]/lam[up]**2)/f["Ks"]), low_over_limit=low, highest_buoyancy_mode=float(np.sqrt(lam[up & (lam < .8*E)].max()))))
        # half disc
        rng, w = np.random.default_rng(11), 2e-2
        Be, worst, most = q.B(-1j*w), [0.]*3, [0.]*3
        for i in range(count):
            law, Y = random_law(rng, w, i % 3)
            a, b = verdict((q.B(-1j*w, law(-1j*w, q.r, q.ce2)) - Be)/w**2/kappa, 0. if Y is None else Y(q.r))
            worst[i % 3], most[i % 3] = max(worst[i % 3], a), max(most[i % 3], b)
        row["disc"] = dict(cases=count, w=w, largest=worst, imaginary_part_over_limit=most)
        # the whole friction: B(0) - B(s) at a small rate s of growth; the part below w1 by integration over ln w, below w = 1e-3 the integrand is proportional to w
        row["friction"], (x, g) = [], np.polynomial.legendre.leggauss(12)
        ends = np.linspace(np.log(1e-3), np.log(.7), 41)
        for w1 in (.3, .5):
            ends = np.sort(np.append(ends, np.log(w1)))
        u, dx = (ends[:-1, None] + ends[1:, None] + np.diff(ends)[:, None]*x)/2, np.diff(ends)[:, None]*g/2
        for i in range(24):
            law, Y = random_law(rng, .1, i % 3, .5)
            s1 = 1e-5
            y = q.solve(s1, law(s1, q.r, q.ce2))
            total = q.N*(y @ q.M @ y + y @ q.form(law(s1, q.r, q.ce2)*q.rho, q.div) @ y/s1**2)
            v = np.array([q.B(-1j*w, law(-1j*w, q.r, q.ce2)).imag/w**2 for w in np.exp(u.ravel())]).reshape(u.shape)
            part = np.append(v[0, 0], np.sum(v*dx, 1)).cumsum()
            low = {str(w1): float(2/np.pi*part[1 + np.argmin(np.abs(ends[1:] - np.log(w1)))]/(cap/(1 - 2*w1*w1/E))) for w1 in (.3, .5, .7)}
            row["friction"].append(dict(kind=i % 3, total=float(total/f["Ks"]), low_over_limit=low))
        t = [x["total"] for x in row["friction"]]
        print(profile.__name__, {k: round(row[k], 8) for k in ("B", "S1", "Ks", "Ks_static", "Kb", "kappa", "cap", "mean")})
        for x in row["frozen"]:
            print("   frozen", x)
        print("   disc", row["disc"], "\n   whole friction / (pi/2 N K_s):", min(t), max(t), " part below w1 over its limit, largest:", {w1: round(max(x["low_over_limit"][w1] for x in row["friction"]), 4) for w1 in ("0.3", "0.5", "0.7")})
        out[profile.__name__] = row
    return out


# general relativity

GROWTH = (.01, .02, .03, .06)                                                # growth rates over w0 from which values at rest are extrapolated
CRUST = (.03, .06, .1, .2)                                                   # in the soft matter of a crust smaller ones are not resolved


def at_rest(f, x):
    """Value at zero of a function of x^2 known at three rates."""
    y = np.square(x)
    return float(sum(f[i]*np.prod([y[j]/(y[j] - y[i]) for j in range(3) if j != i]) for i in range(3)))


def between(soft, hard, growth=GROWTH):
    """N K(hard) - N K(soft) from fields that grow as exp(x w0 t), extrapolated from the first three rates, and the change if the last three are used."""
    w0 = soft.R**-1.5
    f = [(answer(soft, 1j*x*w0) - answer(hard, 1j*x*w0)).real/(x*w0)**2 for x in growth]
    return at_rest(f[:3], growth[:3]), abs(at_rest(f[1:], growth[1:]) - at_rest(f[:3], growth[:3]))


def kappa(star, growth=GROWTH, n=30):
    """B, N kappa, the unit of frequency w0 = R^(-3/2) and the error of N kappa: matter in equilibrium against matter that is not compressed and keeps its phase."""
    e = Reacting(star, 2, n, law=lambda s: 1.)
    k, error = between(e, Reacting(star, 2, n, extra=stiff()), growth)
    return answer(e, 1e-4*e.R**-1.5).real, k, e.R**-1.5, error


def one_star_modes(args):
    name, h = args
    star = Star(MATTER[name], h, 1e-12)
    B, k, w0, _ = kappa(star)
    rows = []
    for f in (.003, .01, .03, .1, .3):
        w, b = poles(Fluid(star, 2, 32, frozen=lambda c2, x: (1 + f)*c2), 1.7*w0)
        part = (b/w**4)[w < .8*w0][::-1][:7]/k                               # the seven strongest; each further one carries about a fifth of the one before, and rounding errors grow
        rows.append(dict(stratification=f, sum=float(part.sum()), parts=part, highest=float(w[w < .8*w0].max()/w0)))
    return dict(matter=name, c=star.c, B=B, kappa=k*w0**2/B, rows=rows)


def modes(pool):
    out = list(pool.map(one_star_modes, [("n=1", .05), ("n=1", .2), ("n=1", .5), ("n=0.5", .2), ("n=1.5", .1)]))
    for r in out:
        print(r["matter"], f"M/R {r['c']:.3f}  kappa w0^2/B {r['kappa']:.5f}   sum over the buoyancy modes / kappa:", "  ".join(f"{x['stratification']}: {x['sum']:.4f} (last {x['parts'][-1]:.1g})" for x in r["rows"]))
    return out


def one_disc(args):
    kind_of_star, h, seed, count, w, growth = args
    star = matched(kind_of_star)[1] if h is None else Star(MATTER[kind_of_star], h, 1e-12)
    rng, out = np.random.default_rng(seed), []
    nn = (24, 32) if h is not None else (20, 28)
    base = [Reacting(star, 2, n, law=lambda s: 1.) for n in nn]
    B, k, w0, _ = kappa(star, growth)
    w = w*w0
    Be = [answer(p, w) for p in base]
    for i in range(count):
        law, Y = random_law(rng, w, i % 3, .5, .7)                           # times up to a few ten periods: with less friction buoyancy modes of high order appear that the grid does not resolve
        c2 = lambda p: np.where(np.isfinite(p.cs2), p.cs2, 0.)              # noqa: E731
        core = (lambda p: 1.) if growth == GROWTH else (lambda p: 1/(1 + (3e-3*p.p[0]/np.maximum(p.p, 1e-30))**2))    # a crust does not react  # noqa: E731
        extra = lambda s, p: law(s*p.lapse[0]/p.lapse, p.r/p.R, c2(p)*core(p))           # noqa: B023, E731
        jump, delay = None, 0.
        if h is None:                                                        # density jump: conversion with a finite time as well
            T = 10**rng.uniform(-4, 1)/w0
            jump = relaxing(T)
        z = [(answer(Reacting(star, 2, n, extra=extra, law=jump), w) - b)/w**2/k for n, b in zip(nn, Be)]
        y = 0. if Y is None else max(Y(p.r/p.R)*float(np.max(p.lapse[0]/p.lapse)) for p in base[:1])
        out.append((i % 3, y, z[-1], abs(z[1] - z[0]), *verdict(z[-1], y)))
    good = [x for x in out if x[3] < 5e-3]                                   # the two grids agree
    most = lambda i: [float(max(x[i] for x in good if x[0] == q)) for q in range(3)]                                  # noqa: E731
    return dict(star=kind_of_star, c=star.c, w=w/w0, jump=h is None, cases=count, resolved=len(good), largest=most(4), imaginary_part_over_limit=most(5), least_imaginary_part=float(min(x[2].imag for x in good)),
                sample=[[x[0], x[1], x[2].real, x[2].imag, x[3]] for x in out])


def disc(pool):
    out = list(pool.map(one_disc, [("polytrope", None, 4, 60, 5e-3, GROWTH), ("crust", None, 5, 60, 3e-2, CRUST), ("heavy", None, 6, 60, 3e-2, CRUST), ("n=1", .05, 1, 75, 1e-2, GROWTH), ("n=1", .2, 2, 75, 1e-2, GROWTH), ("n=1", .5, 3, 75, 1e-2, GROWTH)]))
    for r in out:
        print(r["star"], f"M/R {r['c']:.3f}", f"{r['cases']} laws, {r['resolved']} resolved; |z|^2/(Re z + Y Im z) at most", np.round(r["largest"], 5), " Im z over its limit", np.round(r["imaginary_part_over_limit"], 4), f" least Im z {r['least_imaginary_part']:.2g}")
    return out


def one_whole(args):
    """(2/pi) int_0^w1 Im B dw/w^3 over its limit cap/(1 - 2 w1^2/E) for random laws; every second one also with a jump that converts at a finite rate, if there is one."""
    kind_of_star, h, seed, count, growth = args
    star = matched(kind_of_star)[1] if h is None else Star(MATTER[kind_of_star], h, 1e-12)
    n, rng, (x, g) = 16 if kind_of_star == "polytrope" else 24, np.random.default_rng(seed), np.polynomial.legendre.leggauss(6)
    B, k, w0, _ = kappa(star, growth)
    cap, mean, _ = ceiling(star, k, w0)
    low = [1e-3, .01, .04] if growth == GROWTH else [.03, .06]                # in the soft matter of a crust lower frequencies are not resolved
    ends = np.log(np.array(low + [.1, .2, .3, .4, .5, .6, .7])*w0)
    u, dx = (ends[:-1, None] + ends[1:, None] + np.diff(ends)[:, None]*x)/2, np.diff(ends)[:, None]*g/2
    rows = []
    for i in range(count):
        law, _ = random_law(rng, .1*w0, i % 3, .5, .7)
        core = (lambda p: 1.) if growth == GROWTH else (lambda p: 1/(1 + (3e-3*p.p[0]/np.maximum(p.p, 1e-30))**2))    # noqa: E731
        extra = lambda s, p: law(s*p.lapse[0]/p.lapse, p.r/p.R, np.where(np.isfinite(p.cs2), p.cs2, 0.)*core(p))      # noqa: B023, E731
        p = Reacting(star, 2, n, extra=extra, law=relaxing(10**rng.uniform(-4, 1)/w0) if h is None else None)
        v = np.array([answer(p, w).imag/w**2 for w in np.exp(u.ravel())]).reshape(u.shape)
        part = np.append(v[0, 0], np.sum(v*dx, 1)).cumsum()                  # below the first frequency Im B is taken as proportional to w^3
        rows.append([float(2/np.pi*part[1 + np.argmin(np.abs(np.exp(ends[1:])/w0 - w1))]/(cap/(1 - 2*(w1*w0)**2/mean))) for w1 in (.3, .5, .7)])
    return dict(star=kind_of_star, c=star.c, cap=cap*w0**2/B, mean=np.sqrt(mean)/w0, part_over_limit=rows, largest=np.max(rows, 0))


def whole(pool):
    out = list(pool.map(one_whole, [("polytrope", None, 21, 12, GROWTH), ("crust", None, 22, 9, CRUST), ("n=1", .2, 23, 12, GROWTH), ("n=1", .5, 24, 12, GROWTH)]))
    for r in out:
        print(r["star"], f"M/R {r['c']:.3f}: {len(r['part_over_limit'])} laws; friction below 0.3, 0.5, 0.7 w0 over its limit, largest:", np.round(r["largest"], 3), f" cap {r['cap']:.5f} B/w0^2, mean mode {r['mean']:.3f} w0")
    return out


def one_jump(name):
    star = matched(name)[1]
    slow, fast = Reacting(star), Reacting(star, law=lambda s: 1.)
    w0, B = slow.R**-1.5, answer(fast, 1e-4*slow.R**-1.5).real
    k = between(fast, slow)[0]
    w = 2e-2*w0                                                              # one calculation fixes the rate w_g^2 at which the flow through the boundary starts
    z = (answer(Reacting(star, law=relaxing(1.)), w) - answer(fast, w))/w**2/k
    wg2 = float(-w/(1/z).imag)
    rows = []
    for w in (.03*w0, .1*w0, .3*w0):
        rapid, s = answer(fast, w), -1j*w
        whole = (answer(slow, w) - rapid)/w**2/k                             # no conversion at all: 1 for w -> 0
        for name_, law, st in (("relaxation", relaxing, lambda s, T: s*T), ("diffusion", diffusing, lambda s, T: np.sqrt(s*T))):
            for T in (.01, .1, 1., 10., 100.):
                one = 1/(1 + s*s/wg2/st(s, T))
                rows.append(dict(law=name_, tau=T, w=w/w0, z=(answer(Reacting(star, law=law(T)), w) - rapid)/w**2/k, one_pole=one, times_slow_star=whole*one))
    return dict(star=name, c=star.c, B=B, kappa_jump=k*w0**2/B, kappa_all=kappa(star, GROWTH if name == "polytrope" else CRUST)[1]*w0**2/B, wg=np.sqrt(wg2)/w0, w0=w0, rows=rows)


def jump(pool):
    out = list(pool.map(one_jump, ("polytrope", "crust", "heavy")))
    for r in out:
        off = lambda key: " ".join(f"{max(abs(x['z'] - x[key]) for x in r['rows'] if abs(x['w'] - w) < 1e-9):.4f}" for w in (.03, .1, .3))          # noqa: B023, E731
        print(r["star"], f"kappa of the jump {r['kappa_jump']:.5f} B/w0^2, of all matter {r['kappa_all']:.5f}, w_g {r['wg']:.3f} w0;  largest deviation from one pole at 0.03, 0.1, 0.3 w0: {off('one_pole')}, times the answer of the slow star: {off('times_slow_star')};",
              " largest Im z", max((round(x["z"].imag, 4), x["law"], x["tau"], round(x["w"], 2)) for x in r["rows"]))
    return out


MASSES = (1., 1.2, 1.4, 1.6, 1.85, 2.)


def one_matter(name):
    """The limits for stars of the masses MASSES made of one kind of matter."""
    out = []
    if name.startswith("2 n0"):
        m = Hybrid.at(MATTER[name.split()[-1]], 2*SATURATION, .8, 1.)
        make = lambda mass: of_mass(m, mass)                                 # noqa: E731
    else:
        m, h = MATTER[name], np.geomspace(.05, 1.2, 40)
        M = np.array([Star(m, x, 1e-8).mass for x in h])
        top = int(np.argmax(M))

        def make(mass):
            j = next(i for i in range(top) if M[i] < mass <= M[i+1])
            return Star(m, brentq(lambda x: Star(m, x, 1e-11).mass - mass, h[j], h[j+1], xtol=1e-10), 1e-12)
    for mass in MASSES:
        try:
            out.append(limits(name, mass, make(mass)))
        except (ValueError, StopIteration):                                  # no such star
            pass
    return out


def ceiling(star, k, w0):
    """cap and E of the limit for all friction up to a frequency, from N kappa and the f and p modes of matter in equilibrium, as in Newtonian gravity; third value: their static response."""
    m, b = poles(Fluid(star, 2, 20), 8*w0)
    S0, S1 = float(np.sum(b/m**2)), float(np.sum(b))
    return k + float(np.sum(b/m**4)) - S0**2/S1, S1/S0, S0


def limits(name, mass, star):
    B, k, w0, error = kappa(star, CRUST)
    unit = SECOND/mass                                                       # one second in units of the mass
    w = lambda f: 2*np.pi*f/unit                                             # noqa: E731
    cap, mean, _ = ceiling(star, k, w0)
    return dict(matter=name, mass=mass, R=KM*mass/star.c, c=star.c, Lambda=B/18, kappa=k*w0**2/B, error=error/k, cap=cap*w0**2/B, w0_hertz=w0*unit/2/np.pi, mean_hertz=np.sqrt(mean)*unit/2/np.pi,
                Xi={str(f): k*w(f)/36 for f in (30, 100, 500)},              # w Xi = Im B/18 <= w^2 N kappa/36: bulk viscosity, leading order in w
                phase_smooth={str(f): PHASE*k*w(f)**2/4 for f in (100, 500)},                                         # two equal stars, Im B at its largest value at every frequency
                phase_any={str(f): PHASE*w(f)**2*np.pi/2*cap/(1 - 2*w(f)**2/mean) for f in (100, 500)})               # two equal stars, all friction at the last frequency


def stars(pool):
    out = []
    for rows in pool.map(one_matter, ("2 n0, 0.8, SLy", "2 n0, 0.8, H4", "WFF1", "APR4", "SLy", "MPA1", "H4", "MS1")):
        for r in rows:
            out.append(r)
            print(f"{r['matter']:15s} {r['mass']:.2f}  R {r['R']:.2f} km  Lambda {r['Lambda']:7.1f}  kappa {r['kappa']:.5f} (+- {100*r['error']:.1f} per cent) cap {r['cap']:.5f}  w0 {r['w0_hertz']:.0f} Hz, mean mode {r['mean_hertz']:.0f} Hz  Xi at most", " ".join(f"{v:.3g}" for v in r["Xi"].values()), " phase, viscosity:", " ".join(f"{v:.2g}" for v in r["phase_smooth"].values()), " any friction:", " ".join(f"{v:.2g}" for v in r["phase_any"].values()))
    return out


def one_viscosity(args):
    name, h, z0, power, w = args
    star = find(MATTER[name], h) if h < .2 else Star(MATTER[name], h, 1e-12)
    p = Reacting(star, 2, 30, extra=lambda s, p: s/p.lapse*z0*(p.p/p.p[0])**power/(p.rho + p.p + 1e-300))
    return complex(answer(p, w))


def viscosity(pool):
    out = {}
    for name, c in (("n=1", .16), ("SLy", .188)):
        star = find(MATTER[name], c)
        B, k, w0, _ = kappa(star, GROWTH if name.startswith("n=") else CRUST)
        e = Reacting(star, 2, 30)
        mean = lambda f: float(sum(np.linalg.solve(D[1:, 1:], (dr*(f*e.r**2)[i*(e.n + 1):(i + 1)*(e.n + 1)])[1:])[-1] for i, (D, dr) in enumerate(e.pieces))*3/e.R**3)                  # noqa: E731
        grid = np.geomspace(1e-9, 1e3, 73)
        for power in (2., 4.):
            shape, rho = mean((e.p/e.p[0])**power), 3/(4*np.pi*e.R**3)
            for w in (.02*w0, .1*w0):
                val = np.array(list(pool.map(one_viscosity, [(name, c, z, power, w) for z in grid], chunksize=6)))
                im = val.imag
                p2 = float(im[0]/B/w/(grid[0]*shape)*e.R**-1*rho)            # lag = p2 <zeta>/(C <e>), Im B = B w lag
                j = int(np.argmax(im))
                g_cgs = 6.1765e17*2.99792458e10**2*4.92549095e-6             # G = c = M = 1 to g/(cm s) for one solar mass: rho c^2 M
                out[f"{name} {power:g} {w/w0:.2f}"] = dict(matter=name, c=star.c, power=power, w=w/w0, w0=w0, B=B, kappa=k*w0**2/B, zeta=grid*shape, imag=im/(k*w*w), p2=p2, zeta_at_largest=float(grid[j]*shape), largest=float(im[j]/(k*w*w)),
                                                           Xi_largest=float(im[j]/18/w), unit=g_cgs, R=e.R)
                r = out[f"{name} {power:g} {w/w0:.2f}"]
                M = 1.38
                print(f"{name} C {star.c:.3f} zeta ~ (p/p_c)^{power:g}, w = {w/w0:.2f} w0 = 2 pi {w*SECOND/M/2/np.pi:.0f} Hz at {M} solar masses: p2 = {p2:.4g}; Im B largest at <zeta> = {r['zeta_at_largest']*g_cgs/M:.3g} g/(cm s), there Xi = {r['Xi_largest']:.3g} (limit {k*w/36:.3g}); "
                      f"linear law at the published limit 4.57e31: Xi = {im[0]/18/w/(grid[0]*shape)*(4.57e31*M/g_cgs):.3g}, true {np.interp(np.log(4.57e31*M/g_cgs), np.log(grid*shape), im/18/w):.3g}")
    return out


def one_finite(args):
    """Largest Im z at the frequency w over the strength of the viscosity, for five profiles.  To leading order it is at most 1/2."""
    profile, w = args
    q = ritz.Ritz(profile)
    f = q.flows()
    x = q.solve(1e-4, np.ones(len(q.r))) - q.solve(1e-4)                     # flow without compression minus flow without rotation
    U, V, (rho, drho, _, _) = q.U @ x, q.V @ x, profile(q.r)
    slope = np.polynomial.legendre.Legendre.fit(q.r, q.r*V, 45, domain=[0, 1]).deriv()(q.r)
    shapes = {"best at rest": rho**2/drho**2*np.maximum((U - slope)/U, 0), "zeta ~ rho": np.ones(len(q.r)), "zeta ~ rho^2": rho/rho.max(), "zeta ~ rho c^2": q.ce2/q.ce2.max(), "constant zeta": rho.max()/np.maximum(rho, 1e-9)}
    Be, out = q.B(-1j*w), {}
    for name, shape in shapes.items():                                       # shape: zeta/rho
        g = lambda t: -((q.B(-1j*w, -1j*w*np.exp(t)*shape) - Be)/w**2/(f["Ks"] - f["Kb"])).imag                       # noqa: B023, E731
        t = np.linspace(np.log(1e-3*w), np.log(1e4*w), 60)
        i = int(np.clip(np.argmin([g(a) for a in t]), 1, 58))
        out[name] = float(-minimize_scalar(g, bounds=(t[i-1], t[i+1]), method="bounded", options=dict(xatol=1e-6)).fun)
    return dict(star=profile.__name__, w=w, largest=out)


def finite(pool):
    out = list(pool.map(one_finite, [(profile, w) for profile in (ritz.polytrope, ritz.parabola) for w in (.03, .1, .15, .2, .3, .4, .5)]))
    for r in out:
        print(f"{r['star']:10s} w = {r['w']:.2f} w0: largest Im z", "  ".join(f"{k}: {v:.4f}" for k, v in r["largest"].items()))
    return out


if __name__ == "__main__":
    t0 = time.time()
    with ProcessPoolExecutor(WORKERS) as pool:
        for what in sys.argv[1:]:
            save("tide_" + what, {"newton": newton, "modes": modes, "disc": disc, "whole": whole, "jump": jump, "stars": stars, "viscosity": viscosity, "finite": finite}[what](pool))
            print(f"{time.time() - t0:.0f} s", flush=True)
