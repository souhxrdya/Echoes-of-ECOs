"""Cold matter as functions of the enthalpy h = int dp/(rho + p), zero at the surface, and the static stars built from it."""
from functools import partial

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


class Polytrope:
    """p = K rho0^(1 + 1/n), rho = rho0 + n p with the rest-mass density rho0.  K = 1 fixes the unit of length."""
    breaks, soft = (), True                                                 # soft: the sound speed vanishes at the surface

    def __init__(self, n):
        self.n = n

    def __call__(self, h):
        n = self.n
        q = np.expm1(np.maximum(h, 0.))/(n + 1)                             # p/rho0
        rho0 = q**n
        p = q*rho0
        rho = rho0 + n*p
        return p, rho, (1 + 1/n)*p/np.where(rho0 > 0, rho + p, 1.)


class Linear:
    """p = v2 (rho - 1): constant sound speed, density 1 at the surface.  v2 = 1/3: quark matter; 1: stiffest causal matter; inf: uniform density."""
    breaks, soft = (), False

    def __init__(self, v2):
        self.v2 = v2

    def __call__(self, h):
        h = np.asarray(h, float)
        if np.isinf(self.v2):
            return np.expm1(h), np.ones_like(h), np.full_like(h, np.inf)
        rho = (np.exp(h*(1 + 1/self.v2)) + self.v2)/(1 + self.v2)
        return self.v2*(rho - 1), rho, np.full_like(h, self.v2)


class Pieces:
    """Piecewise polytropes for neutron-star matter with the crust of Read et al. (2009), tables II and III.  Lengths in solar masses."""
    soft = True
    TABLE = {"SLy": (34.384, 3.005, 2.988, 2.851), "APR4": (34.269, 2.830, 3.445, 3.348), "ENG": (34.437, 3.514, 3.130, 3.168), "MPA1": (34.495, 3.446, 3.572, 2.887),
             "MS1": (34.858, 3.224, 3.033, 1.325), "H4": (34.669, 2.909, 2.246, 2.144), "ALF2": (34.616, 4.070, 2.411, 1.890),
             "WFF1": (34.031, 2.519, 3.791, 3.660), "BGN1H1": (34.623, 3.258, 1.472, 2.464), "FPS": (34.283, 2.985, 2.863, 2.600), "GNH3": (34.648, 2.664, 2.194, 2.304),
             "ALF4": (34.314, 3.009, 3.438, 1.803),                         # these five and the next only for withheld.py
             "PS": (34.671, 2.216, 1.640, 2.365), "BPAL12": (34.358, 2.209, 2.201, 2.176), "H7": (34.559, 2.621, 2.048, 2.006), "BBB2": (34.331, 3.418, 2.835, 2.832),
             "AP1": (33.943, 2.442, 3.256, 2.908)}

    def __init__(self, name):
        logp1, g1, g2, g3 = self.TABLE[name]
        c, sun, G = 2.99792458e10, 1.98841e33, 6.6743e-8
        k1 = 10**logp1/c**2/10**(14.7*g1)
        k2 = 10**logp1/c**2/10**(14.7*g2)
        k3 = k2*1e15**(g2 - g3)
        crust_k, crust_g = [6.80110e-9, 1.06186e-6, 5.32697e1, 3.99874e-8], [1.58425, 1.28733, .62223, 1.35692]
        g, k = np.array(crust_g + [g1, g2, g3]), np.array(crust_k + [k1, k2, k3])
        rho = (k[:-1]/k[1:])**(1/(g[1:] - g[:-1]))                          # where neighbouring layers meet; the densities printed for the crust are rounded and leave jumps of up to 2e-4
        unit = sun/(G*sun/c**2)**3                                          # density of one solar mass per solar-mass length cubed
        self.g, self.k = g, k*unit**(g - 1)
        rho /= unit
        a = [0.]
        for i, r in enumerate(rho):                                         # energy density (1 + a) rho0 + p/(g - 1), continuous
            e = [self.k[j]*r**(g[j] - 1)/(g[j] - 1) for j in (i, i + 1)]
            a.append(a[i] + e[0] - e[1])
        self.a = np.array(a)
        self.h = np.array([np.log(1 + a[i] + g[i]/(g[i] - 1)*self.k[i]*r**(g[i] - 1)) for i, r in enumerate(rho)])
        self.breaks = tuple(self.h)

    def layer(self, i, h):
        """The law of layer i, counted from the surface."""
        h = np.asarray(h, float)
        g, k, a = self.g[i], self.k[i], self.a[i]
        rho0 = np.where(h > 0, np.maximum((np.expm1(np.maximum(h, 1e-300)) - a)*(g - 1)/(g*k), 1e-300)**(1/(g - 1)), 0.)
        p = k*rho0**g
        rho = (1 + a)*rho0 + p/(g - 1)
        return p, rho, g*p/np.where(rho0 > 0, rho + p, 1.)

    def __call__(self, h):
        return self.layer(np.searchsorted(self.h, h), h)

    def near(self, h):
        """The law of the layer where h lies, for use up to both of its ends: the sound speed jumps there, and rounding must not decide which value a node gets."""
        return partial(self.layer, int(np.searchsorted(self.h, h)))


class Hybrid:
    """A first-order phase transition: matter `low` up to the enthalpy ht, then a density jump and constant sound speed (squared: v2).  Slow conversion: matter keeps its phase when it moves."""

    def __init__(self, low, ht, jump, v2):
        """jump: relative increase of the energy density at the transition."""
        self.low, self.ht, self.v2, self.soft = low, ht, v2, low.soft
        p, rho, _ = (float(v) for v in low(np.array(ht)))
        self.pt, self.w = p, rho*(1 + jump) + p
        self.breaks = tuple(b for b in low.breaks if b < ht) + (ht,)

    @classmethod
    def at(cls, low, density, jump, v2):
        """The transition at an energy density of `low` given in g/cm^3 (matter in solar units only)."""
        unit = 1.98841e33/(6.6743e-8*1.98841e33/2.99792458e10**2)**3
        return cls(low, brentq(lambda h: float(low(np.array(h))[1])*unit - density, 1e-3, 1.), jump, v2)

    def core(self, h):
        k = 1 + 1/self.v2
        w = self.w*np.exp(k*(np.asarray(h, float) - self.ht))
        p = self.pt + (w - self.w)/k
        return p, w - p, np.full_like(p, self.v2)

    def near(self, h):
        """The law on the side of the transition where h lies."""
        return self.core if h > self.ht else self.low.near(h) if hasattr(self.low, "near") else self.low

    def __call__(self, h):
        h = np.asarray(h, float)
        a, b = self.core(np.maximum(h, self.ht)), self.low(np.minimum(h, self.ht))
        return tuple(np.where(h > self.ht, x, y) for x, y in zip(a, b))


MATTER = {"n=0.5": Polytrope(.5), "n=1": Polytrope(1), "n=1.5": Polytrope(1.5), "uniform": Linear(np.inf), "causal": Linear(1.), "quark": Linear(1/3), **{k: Pieces(k) for k in Pieces.TABLE}}


class Star:
    """Static star with a given central enthalpy, in the units of the matter; c = mass/radius."""

    def __init__(self, matter, centre, tol=1e-13):
        self.matter, self.centre = matter, centre
        p, rho, _ = matter(np.array(centre))

        def slope(z, y, law):                                               # z = sqrt(centre - h) is regular at the centre
            r, m = y
            p, rho, _ = law(np.array(centre - z*z))
            dr = 2*z*r*(r - 2*m)/(m + 4*np.pi*r**3*p)
            return [dr, 4*np.pi*r*r*rho*dr]
        z = 1e-3*np.sqrt(centre)
        r = z*np.sqrt(3/(2*np.pi*(rho + 3*p)))
        ends = [z] + [np.sqrt(centre - b) for b in sorted(matter.breaks, reverse=True) if b < centre] + [np.sqrt(centre)]
        y, marks, self.laws = [r, 4*np.pi/3*rho*r**3], [], []
        for a, b in zip(ends[:-1], ends[1:]):
            self.laws.append(matter.near(centre - ((a + b)/2)**2) if hasattr(matter, "near") else matter)
            y = solve_ivp(slope, (a, b), y, method="DOP853", rtol=tol, atol=1e-3*tol, args=(self.laws[-1],)).y[:, -1]
            marks.append(y[0])
        self.radius, self.mass = y
        self.c = self.mass/self.radius
        self.marks = marks[:-1]                                             # radii at which the matter changes its law

    def law(self, r):
        """The law of the matter at the radius r."""
        return self.laws[int(np.searchsorted(self.marks, r))]

    def profile(self, r):
        """Enthalpy and mass inside at increasing radii."""
        matter = self.matter
        p, rho, _ = matter(np.array(self.centre))

        def slope(q, y, law):
            p, rho, _ = law(np.array(max(y[0], 0.)))
            return [-(y[1] + 4*np.pi*q**3*p)/(q*(q - 2*y[1])), 4*np.pi*q*q*rho]
        start, k = 2e-3*self.radius, 2*np.pi/3*(rho + 3*p)
        h, m = self.centre - k*r**2, 4*np.pi/3*rho*r**3
        q, y = start, [self.centre - k*start**2, 4*np.pi/3*rho*start**3]
        for i in np.nonzero(r > start)[0]:
            for s in [x for x in self.marks if q < x < r[i]*(1 - 1e-14)] + [r[i]]:
                if s > q*(1 + 1e-15):
                    y, q = solve_ivp(slope, (q, s), y, method="DOP853", rtol=1e-13, atol=1e-16, args=(self.law((q + s)/2),)).y[:, -1], s
            h[i], m[i] = y
        h = np.maximum(h, 0.)
        if abs(r[-1] - self.radius) < 1e-12*self.radius:
            h[-1] = 0.
        return h, m


def find(matter, target, of="c", low=None, top=1.5):
    """The least dense star whose compactness (of = "c") or mass (of = "mass") has a given value."""
    def off(h, tol):
        return getattr(Star(matter, h, tol), of) - target
    a = low or (.08 if matter.breaks else .02)
    fa = off(a, 1e-6)
    while a < top:
        b = 1.12*a
        fb = off(b, 1e-6)
        if fa < 0 <= fb:
            x = brentq(lambda x: off(x, 1e-7), a, b, xtol=1e-9)
            x0, x1 = x - 1e-6, x + 1e-6
            f0, f1 = off(x0, 1e-13), off(x1, 1e-13)
            for _ in range(8):                                              # secant steps with the accurate integration
                if f1 == f0 or abs(x1 - x0) < 1e-15*abs(x1):
                    break
                x0, f0, x1 = x1, f1, x1 - f1*(x1 - x0)/(f1 - f0)
                f1 = off(x1, 1e-13)
            return Star(matter, x1)
        if fb < fa:
            break
        a, fa = b, fb
    raise ValueError(f"no star with {of} = {target}")
