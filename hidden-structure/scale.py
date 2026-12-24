"""The pairs at the same physical mass.  Matter without a scale of its own (polytropes, constant sound speed) can be scaled: rho -> a^2 rho, p -> a^2 p leaves the enthalpy, the sound speed and M/R alone and turns M, R into M/a, R/a.
So each star is brought to 1.4 solar masses by its own a; B_l/M^(2l+1) and w M stay, and stars that share the first share B_l itself.  Checked here by integrating the scaled matter in physical units with the usual equation for y = r H'/H
and its jump at a density step, code that has nothing in common with the rest of this folder.

    python scale.py"""

from concurrent.futures import ProcessPoolExecutor

import store                                                                 # noqa: F401  before numpy
import numpy as np
from scipy.integrate import solve_ivp

from bodies import KM, PAIRS, SECOND, matched
from fluid import Fluid, Star, modes, outside                                # noqa: F401
from multipoles import responses
from order import response                                                   # interior-response
from store import WORKERS, save

SUN, G, LIGHT = 1.98841e33, 6.6743e-8, 2.99792458e10
DENSITY = SUN/(G*SUN/LIGHT**2)**3                                            # g/cm^3 of one solar mass per (length of one solar mass)^3
ELLS = (2, 3, 4)


def direct(star, a):
    """Mass, radius and B_l (l = 2, 3, 4) of the star with its matter scaled by a, in units of the solar mass, by integration in r."""
    l = np.array(ELLS)

    def rate(r, y, law):
        p, rho, c2 = (float(v) for v in law(np.array(max(y[0], 1e-13))))        # at h = 0 itself (rho + p)/c_s^2 is 0/0
        p, rho, m, q = a*a*p, a*a*rho, y[1], y[2:]
        el, pull = 1/(1 - 2*m/r), (m + 4*np.pi*r**3*p)/(r*(r - 2*m))
        Q = 4*np.pi*el*(5*rho + 9*p + (rho + p)/c2) - l*(l + 1)*el/r**2 - 4*pull**2
        return np.concatenate([[-pull, 4*np.pi*r*r*rho], -(q*q + q*el*(1 + 4*np.pi*r*r*(p - rho)) + r*r*Q)/r])
    p0, rho0, _ = (float(v) for v in star.matter(np.array(star.centre)))
    r = 1e-3*star.radius/a
    y = np.concatenate([[star.centre - 2*np.pi/3*a*a*(rho0 + 3*p0)*r*r, 4*np.pi/3*a*a*rho0*r**3], l*1.])
    ends = [r] + [m/a for m in star.marks] + [None]
    surface = lambda r, y, law: y[0]                                         # noqa: E731
    surface.terminal = True
    for i in range(len(ends) - 1):
        law = star.laws[i]
        last = ends[i+1] is None
        s = solve_ivp(rate, (ends[i], 2*star.radius/a if last else ends[i+1]), y, args=(law,), events=surface if last else None, method="DOP853", rtol=1e-12, atol=1e-14)
        r, y = float(s.t[-1]), s.y[:, -1]
        inside, beyond = (float(f(np.array(max(y[0], 0.)))[1])*a*a for f in (law, star.laws[i+1] if not last else lambda h: (0., 0., 0.)))
        y[2:] -= 4*np.pi*r**3*(inside - beyond)/(y[1] + 4*np.pi*r**3*a*a*float(law(np.array(max(y[0], 0.)))[0]))
    x = r/y[1]
    u = np.sqrt(1 - 2/x)*(y[2:] + 2*(x - 1)/(x - 2))
    return y[1], r, np.array([response(int(k), float(v), x) for k, v in zip(l, u)])*y[1]**(2*l + 1)


def inertia(star):
    """Moment of inertia over M^3 from the dragging of inertial frames (Hartle 1967): (r^4 j w')' + 4 r^3 j' w = 0 with j'/j = -4 pi r (rho + p)/(1 - 2m/r); outside w = Omega - 2J/r^3."""
    def rate(r, y, law):
        p, rho, _ = (float(v) for v in law(np.array(max(y[0], 1e-13))))
        f = 4*np.pi*r*(rho + p)/(1 - 2*y[1]/r)
        return [-(y[1] + 4*np.pi*r**3*p)/(r*(r - 2*y[1])), 4*np.pi*r*r*rho, y[3], f*y[3] - 4/r*y[3] + 4/r*f*y[2]]
    p, rho, _ = (float(v) for v in star.matter(np.array(star.centre)))
    r, c = 1e-3*star.radius, 8*np.pi/5*(rho + p)
    y = [star.centre - 2*np.pi/3*(rho + 3*p)*r*r, 4*np.pi/3*rho*r**3, 1 + c*r*r, 2*c*r]
    for law, end in zip(star.laws, list(star.marks) + [star.radius*(1 - 1e-13)]):
        s = solve_ivp(rate, (r, end), y, args=(law,), method="DOP853", rtol=1e-12, atol=1e-14)
        r, y = end, s.y[:, -1]
    J = r**4*y[3]/6
    return float(J/(y[2] + 2*J/r**3)/star.mass**3)


def profile(star, a, n=90):
    """Radius in km and density in g/cm^3, both sides of every place where the matter changes its law."""
    ends, km, rho = [1e-4*star.radius] + list(star.marks) + [star.radius], [], []
    for i, (p, q) in enumerate(zip(ends[:-1], ends[1:])):
        if star.marks and star.matter.soft and i == len(ends) - 2:
            r = q - (q - p)*np.geomspace(1, 1e-4, n)                         # the density falls to zero
        else:
            r = np.linspace(p, q, max(8, int(n*(q - p)/star.radius)))
        r[0], r[-1] = p*(1 + 1e-9), q*(1 - 1e-9)
        h, _ = star.profile(r)
        km += (r/a*KM).tolist()
        rho += (star.laws[i](h)[1]*a*a*DENSITY).tolist()
    return dict(km=[float(f"{x:.6g}") for x in km], density=[float(f"{x:.6g}") for x in rho])


def heaviest(matter, start):
    """The largest mass on all branches of the sequence, in units of the solar mass; the first branch can hold it."""
    h = start*np.geomspace(.2, 12, 125)
    return float(max(Star(matter, float(x), 1e-7).mass for x in h if x < 2.5))


def one(args):
    pair, name = args
    star = matched(pair)[name == "two phases"]
    a = star.mass/1.4 if pair == "polytrope" else 1.
    M, R, B = direct(star, a)
    own, (_, R_l) = responses(star, ELLS)[0]*M**(2*np.array(ELLS) + 1), responses(star, range(2, 13))
    unit, h = a*a*DENSITY, np.array([star.centre] + ([star.matter.ht*(1 + 1e-12), star.matter.ht*(1 - 1e-12)] if name == "two phases" else []) + [1e-12])
    rho = [float(star.matter(np.array(x))[1])*unit for x in h]
    z, share, _ = modes(Fluid(star, 2, 18), min(2.2*star.c, .3))
    z, share = z[share > .01], share[share > .01]
    return dict(pair=pair, star=name, scale=a, mass=M, km=R*KM, c=star.c, B_direct=B.tolist(), B_other_code=own.tolist(), Lambda=(B/M**np.array([5, 7, 9])/np.array([18, 50, 262.5])).tolist(),
                density=rho, central_pressure_over_density=float(star.matter(np.array(star.centre))[0]/star.matter(np.array(star.centre))[1]), core_km=star.marks[-1]/a*KM if name == "two phases" else None,
                hertz=(z.real/M*SECOND/2/np.pi).tolist(), seconds=(M/SECOND/-z.imag).tolist(), share=share.tolist(), heaviest=heaviest(star.matter, star.centre)/a, inertia=inertia(star), R_km=(R_l*M*KM).tolist(), profile=profile(star, a))


if __name__ == "__main__":
    with ProcessPoolExecutor(WORKERS) as pool:
        out = list(pool.map(one, [(pair, name) for pair in PAIRS for name in ("smooth", "two phases")]))
    for r in out:
        B, own = np.array(r["B_direct"]), np.array(r["B_other_code"])
        print(f"{r['pair']:9s} {r['star']:10s} M {r['mass']:.10f} R {r['km']:.3f} km; B_2..4 {B}, over the string equation - 1: {np.abs(B/own - 1).max():.0e}; Lambda", np.round(r["Lambda"], 2), "density in g/cm^3 (centre, above and below the transition, surface)",
              " ".join(f"{x:.3g}" for x in r["density"]), "; lines", "  ".join(f"{f:.1f} Hz {t:.4g} s ({s:.3f})" for f, t, s in zip(r["hertz"], r["seconds"], r["share"])), f"; largest mass {r['heaviest']:.3f}")
    for a, b in zip(out[::2], out[1::2]):
        print(a["pair"], "second star over the first - 1: B_l", " ".join(f"{v:+.1e}" for v in np.array(b["B_direct"])/np.array(a["B_direct"]) - 1), f"; moment of inertia/M^3 ({a['inertia']:.6f}, {b['inertia']:.6f}) {b['inertia']/a['inertia'] - 1:+.2e}")
    save("scale", out)
