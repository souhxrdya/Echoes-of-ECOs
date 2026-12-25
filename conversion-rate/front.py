"""Conversion of neutron matter into strange quark matter at a moving boundary, and the free energy it needs.  DERIVATION.md, section 3.

Behind the boundary the fraction a = (n_d - n_s)/(2 n_Q) obeys   a_t + v a_y = D a_yy - (a^3 + gamma a)/tau,   -D a_y(0) = v (1 - a(0)):  every converted neutron brings one unit of (d - s)/2.
Units here: D = tau = 1; free energies in n_Q^2/chi (chi = dn_K/dmu_K), so mu_K = a, and epsilon = chi (mu_neutron matter - mu_quark matter)/n_Q is what one baryon gains at the boundary.

    correct     a* - a*^2/2 = epsilon     a neutron becomes u d d in the matter at the boundary; k a* - a*^2/2 if a converted baryon brings k units
    published   a*^2/2      = epsilon     Alford, Han and Schwenzer (2015), equations (35) to (39): the matter at the boundary is favourable as it is; what diffusion carries away is not counted

    python front.py budget     steady fronts: heat they produce against the free energy they are given
    python front.py swing      a boundary under an oscillating pressure, solved in time, for both conditions
    python front.py weak       the same in a neutron star: converted part against amplitude and temperature
    python front.py rmode      the dissipation by which r modes were predicted to stop growing
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import store                                                                 # before numpy
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

import kinetics
from bodies import SATURATION
from fluid import MATTER, Fluid, Hybrid, Star
from kinetics import LIGHT
from store import WORKERS, save


def start(eps, law):
    """a at the boundary for the free energy epsilon per baryon; negative epsilon: conversion backwards."""
    if law == "correct":
        return 2*eps/(1 + np.sqrt(np.maximum(1 - 2*eps, 0.)))                # smaller root of a - a^2/2 = eps
    return np.sign(eps)*np.sqrt(2*np.abs(eps))


def steady(a0, gamma, k=1.):
    """Speed v of the steady front with a(0) = a0 and the heat it produces per converted baryon, by friction of diffusion and of the reaction; k: K charge that a converted baryon brings.
    Unknown: q = -a'/a as a function of x = ln a; coming from the quiet matter far behind the front every solution runs into the right one."""
    low = np.log(1e-9*a0)

    def run(v, full=False):
        g = lambda x: np.exp(2*x) + gamma                                    # rate of the reaction over a  # noqa: E731
        rest = lambda x: (np.sqrt(v*v + 4*g(x)) - v)/2                       # noqa: E731
        f = lambda x, y: [-v + g(x)/y[0] - y[0], y[0]*np.exp(2*x), np.exp(2*x)*g(x)/y[0]]                             # noqa: E731
        s = solve_ivp(f, (low, np.log(a0)), [rest(low), 0., 0.], method="LSODA", rtol=1e-11, atol=1e-30)
        return s.y[1:, -1] if full else s.y[0, -1]*a0 - v*(k - a0)
    guess = np.sqrt(a0**4/2 + gamma*a0**2)/k
    v = brentq(run, .3*guess, 5*guess/(1 - a0/k), rtol=1e-13)
    return v, float(np.sum(run(v, True))/v)


def budget(_):
    rows = []
    for k in (1., .75):                                                      # a neutron in quark matter; quark matter turning into nuclear matter with half of its baryons neutrons
        for gamma, a0 in ((g, a) for g in (1e-6, 1e-3, 1e-1) for a in (1e-4, 1e-3, 1e-2, .1, .3, .6)):
            v, heat = steady(a0, gamma, k)
            rows.append(dict(k=k, gamma=gamma, a0=a0, v=v, small=float(np.sqrt(a0**4/2 + gamma*a0**2)/k), heat=heat, correct=k*a0 - a0*a0/2, published=a0*a0/2, heat_over_published=heat/(a0*a0/2)))
            r = rows[-1]
            print(f"k {k:g} gamma {gamma:g} a* {a0:g}: v {v:.6g} (small a*: {r['small']:.6g}); heat per baryon {heat:.10g}, free energy given by the correct condition {r['correct']:.10g}, by the published one {r['published']:.3g}: heat/given = {r['heat_over_published']:.4g}")
    return rows


def swing(args):
    """epsilon(t) = e0 sin wt - z/(2 L): z is the depth of matter converted so far.  Returns c = z/(ideal z), first harmonic over the last of `cycles`, and the free energy given and turned into heat in it."""
    e0, w, gamma, L, law, points, cycles = args
    reach, first = 15/np.sqrt(w), .06/max(np.sqrt(w), np.sqrt(gamma), start(e0, law))                                 # how far an oscillation gets, and the finest layer
    k = brentq(lambda k: k/np.sinh(k) - min(.9, first*points/reach), 1e-3, 40)
    y = reach*np.sinh(k*np.linspace(0, 1, points))/np.sinh(k)
    h, mid = np.diff(y), (y[1:] + y[:-1])/2
    cell = np.append(mid[1:], y[-1]) - np.append(mid[0], mid[1:])           # around the points 1 ... N-1
    delta = 1e-3*e0
    late = np.angle(linear(w, gamma, L)) if law == "correct" else 0.         # start where the boundary passes its mean position: nothing has to die out

    def edge(t, z):
        e = e0*np.sin(w*t + late) - z/(2*L)
        return e, start(e, law) if law == "correct" else np.sqrt(2)*e/(e*e + delta**2)**.25

    def parts(t, q):
        a, z = q[:-1], q[-1]
        e, a0 = edge(t, z)
        full = np.append(a0, a)
        d = np.diff(full)/h                                                  # slope at the middles
        s0 = d[0] - (d[1] - d[0])/(mid[1] - mid[0])*mid[0]                   # at the boundary
        return e, full, d, -s0/(1 - a0)

    def rhs(t, q):
        e, full, d, v = parts(t, q)
        a = q[:-1]
        flow = np.append(d[1:], 0.) - d
        return np.append(flow/cell - v*np.gradient(full, y)[1:] - a**3 - gamma*a, v)

    period = 2*np.pi/w
    t = np.linspace((cycles - 1)*period, cycles*period, 801)
    s = solve_ivp(rhs, (0, cycles*period), np.zeros(points), method="BDF", t_eval=t, rtol=1e-7, atol=1e-9*e0, max_step=period/100)
    z = s.y[-1]
    dt = np.diff(t)
    mean = lambda f: float(np.sum((f[1:] + f[:-1])/2*dt))                    # noqa: E731
    first = 2/period*(mean(z*np.sin(w*t + late)) + 1j*mean(z*np.cos(w*t + late)))        # z = Im(z0 e^{iwt}); below its complex conjugate, for e^{-iwt}
    given, heat = [], []
    for ti, q in zip(t, s.y.T):
        e, full, d, v = parts(ti, q)
        given.append(e*v)
        heat.append(np.sum(d*d*h) + np.sum((full[1:]**4 + gamma*full[1:]**2)*cell) + (full[0]**4 + gamma*full[0]**2)*mid[0])
    return complex(np.conj(first)/(2*L*e0)), mean(np.array(given)), mean(np.array(heat))


def linear(w, gamma, L):
    s = -1j*w
    return 1/(1 + 2*L*s/np.sqrt(s + gamma))


def study_swing(pool):
    gamma, w, L = 1e-2, 1e-2, 150.
    jobs = [(e0, w, gamma, L, law, 90, 4) for law in ("correct", "published") for e0 in np.geomspace(1e-5, .3, 10)]
    fine = [(1e-3, w, gamma, L, "correct", 90, 20), (1e-3, w, gamma, L, "correct", 180, 4), (1e-3, w, gamma, L, "published", 180, 4)]
    out = list(pool.map(swing, jobs + fine))
    rows = [dict(e0=j[0], law=j[4], c=c, given=a, heat=b) for j, (c, a, b) in zip(jobs, out)]
    print("linear theory: c =", linear(w, gamma, L))
    for r in rows:
        print(f"{r['law']:9s} amplitude {r['e0']:.2e}: c = {r['c']:.4f}  heat over free energy given {r['heat']/r['given']:.4f}")
    check = [dict(law=j[4], points=j[5], cycles=j[6], c=c, ratio=b/a) for j, (c, a, b) in zip(fine, out[len(jobs):])]
    print("more cycles, more points, amplitude 1e-3:", check)
    return dict(gamma=gamma, w=w, L=L, linear=linear(w, gamma, L), rows=rows, finer=check)


# in a star

def star_units(b, T, mu=400., alpha=.5):
    """The scales of the front at the boundary b (kinetics.boundary) and the temperature T in MeV: length sqrt(D tau_Q) in cm, time tau_Q in s, gamma, and L in units of the length.
    z is counted as depth of dense matter, so that 2 L s/sqrt(s + gamma) = s tau of kinetics.py."""
    D, G, tau, x = kinetics.strange(T, mu, alpha)
    length = np.sqrt(D*tau)
    n = b["n"]/b["ratio"]*1e39
    lag = kinetics.time_of(x/n, b)                                           # tau*sqrt(D (s + G)) in cm
    return length, tau, G*tau, lag/2/length


def weak(pool):
    """Strangeness at the boundary of the star "crust": part of the ideal conversion against temperature and amplitude, for a line at 2140 Hz."""
    b = {r["name"]: r for r in store.load("kinetics_boundaries")}["crust"]
    w, out, jobs = 2*np.pi*2140/b["lapse"], [], []
    for T in (1e7, 1e8, 1e9, 1e10):
        length, tau, gamma, L = star_units(b, T*kinetics.KELVIN)
        for A in (1e-3, .1, 1., 10., 50.):                                   # free energy per baryon at the largest pressure, MeV
            jobs.append((A/(2*400./3), w*tau, gamma, L, "correct", 90, 2))
            out.append(dict(T=T, A=A, wt=w*tau, gamma=gamma, L=L, linear=linear(w*tau, gamma, L)))
    for r, (c, given, heat_) in zip(out, pool.map(swing, jobs)):
        r.update(c=c, ratio=heat_/given)
        print(f"T {r['T']:.0e} K  affinity {r['A']:g} MeV: |c| = {abs(c):.3g}, phase {np.degrees(np.angle(c)):.1f} degrees (linear {abs(r['linear']):.3g}, {np.degrees(np.angle(r['linear'])):.1f}), heat over free energy given {r['ratio']:.4f}")
    return out


def example():
    """The hybrid star of the paper as far as it is given there: transition at 4 n0, energy density up by 20 per cent, core with the largest sound speed and 0.56 of the radius; spin 600 Hz.  Matter of low density: SLy."""
    matter = Hybrid.at(MATTER["SLy"], 4*SATURATION, .2, 1.)
    edge = lambda h: (lambda x: x.marks[0]/x.radius)(Star(matter, h, 1e-10))                                         # noqa: E731
    h = np.linspace(matter.ht*1.01, matter.ht*2.5, 40)
    x = np.array([edge(v) for v in h])
    i = int(np.argmax(x > .56))
    star = Star(matter, brentq(lambda v: edge(v) - .56, h[i-1], h[i]), 1e-12)
    b = kinetics.boundary(star, star.mass, "example")
    p = Fluid(star, 2)
    moment = sum(float(np.linalg.solve(D[1:, 1:], (dr*(p.rho*p.r**6)[i*(p.n + 1):(i + 1)*(p.n + 1)])[1:])[-1]) for i, (D, dr) in enumerate(p.pieces))
    return b, moment/p.R**4                                                  # integral of rho r^6 over M R^4


def rmode(_):
    """Power lost at the boundary by an r mode (l = m = 2) of the amplitude alpha, over alpha^2, against the power it gains by radiating gravitational waves; erg/s."""
    b, J = example()
    spin, G, c = 2*np.pi*600, 6.6743e-8, LIGHT
    w, M, R, g = 2*spin/3, b["mass"]*1.98841e33, b["R_km"]*1e5, b["g"]
    Rb, gain = b["r"]*R, 1/b["ratio"]                                        # gain: n_Q/n_N at equal chemical potential
    C = np.sqrt(105/(756*np.pi))*spin**2*Rb**3/R                             # change of the enthalpy, times alpha sin^2 cos
    radiated = 2**17*np.pi/(3**8*5**2)*G/c**7*(M*R**3*J*spin**4)**2
    e = b["n"]*1e39*b["mu"]*kinetics.MEV                                     # rho + p of the lighter matter
    u, du = np.polynomial.legendre.leggauss(24)
    u, du = (u + 1)/2, du/2                                                  # cos(theta) over one hemisphere
    shape = (1 - u*u)*u
    out = dict(b, J=J, spin=600., radiated=radiated, displacement_cm=C*shape.max()/g, rows=[])
    for T in (1e7, 1e8, 1e9, 1e10):
        D, rate, tau, x = kinetics.strange(T*kinetics.KELVIN)
        l = x*b["n"]*1e39*gain/(2*(gain - 1)*g*e/c**2/kinetics.MEV)                                      # their l_Q, cm
        sides = [(gain, D, tau, rate*tau, l), (3., 1e-2*D, 1e2*tau, rate*tau, l)]                                     # quark side; nuclear side with their ratios of 1e-2 and 1e2

        def lost(X):
            """Closed integral of sin(phi) dy for the published law; X: displacement of the ideal boundary in cm."""
            q = [(k*np.sqrt(d*gm/(t*L*X))/w, X/(2*gm*L)) for k, d, t, gm, L in sides]

            def f(phi, y):
                s = np.sin(phi) - y[0]
                A, n = q[0] if s > 0 else q[1]
                v = np.sign(s)*A*np.sqrt(n*s*s + s*s/np.sqrt(s*s + 1e-10))
                return [v, np.sin(phi)*v]
            o = solve_ivp(f, (0, 6*np.pi), [0., 0.], method="LSODA", rtol=1e-7, atol=1e-9, t_eval=[4*np.pi, 6*np.pi])                                    # noqa: B023
            return o.y[1, 1] - o.y[1, 0]
        s = -1j*w
        delay = s*kinetics.time_of(kinetics.strangeness(s, T*kinetics.KELVIN, b), b)
        true = np.pi*(1/(1 + delay)).imag
        both = np.pi*(1/(1 + delay/(1 + np.sqrt(1e-2*(s + 1e-2*rate)/(s + rate))))).imag                              # hyperons on the other side take part: their ratios, equal susceptibilities
        X = C*shape/g
        table = np.geomspace(1e-15*X.max(), X.max(), 61)
        V = np.array([lost(v) for v in table])
        for alpha in np.geomspace(1e-14, 1, 29):
            work = lambda V: w/2/np.pi*4*np.pi*Rb**2*(gain - 1)*e/c**2*g*float(np.sum(du*X*X*V))                      # noqa: E731
            out["rows"].append(dict(T=T, alpha=alpha, published=work(np.interp(np.log(alpha*X), np.log(table), V)), correct=work(true), both_sides=work(both)))
        rows = [r for r in out["rows"] if r["T"] == T]
        k = next((i for i, r in enumerate(rows) if r["published"] > radiated), None)
        print(f"T {T:.0e} K: gravitational waves {radiated:.3g} erg/s; published law: largest loss {max(r['published'] for r in rows):.3g}, exceeds the waves from alpha ~ {rows[k]['alpha'] if k is not None else None}; correct law {rows[0]['correct']:.3g} at every alpha up to 1, or {rows[0]['correct']/radiated:.2g} of the waves; {rows[0]['both_sides']/rows[0]['correct']:.3f} times as much if strangeness diffuses on both sides")
    print({k: v for k, v in out.items() if k != "rows"})
    return out


if __name__ == "__main__":
    t0 = time.time()
    with ProcessPoolExecutor(WORKERS) as pool:
        for what in sys.argv[1:]:
            save("front_" + what, {"budget": budget, "swing": study_swing, "weak": weak, "rmode": rmode}[what](pool))
            print(f"{time.time() - t0:.0f} s", flush=True)
