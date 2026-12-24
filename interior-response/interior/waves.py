"""Waves of an encounter with an object given by lambda(t) at a radius r, from the waves of a hole for the same orbit.

R(w) = b(w) Psi_H(w),  b = -(inn' - lambda inn)/(out' - lambda out) at r; inn, out: solutions of the hole, Psi_H: its wave at the horizon.
The waves of the hole are smooth and live on the coarse panels of close-encounter/encounters.py; panels are halved towards narrow lines of the object.
"""
import numpy as np
from scipy.special import spherical_jn

from . import HERE                                                          # puts close-encounter on the path
from study import load as _                                                 # noqa: F401  (first: other stages have a study.py too)
from encounters import INV, P, X, G, _shape, base_panels, nodes, radiation
from encounter.radial import Waves, potential, superpotential
from checks import _outside

PARITIES = ("axial", "polar")


class Exterior:
    """inn, inn', out, out' at one radius and a_in, a_out on the coarse grid, for both parities."""

    def __init__(self, r, l=2):
        self.l, self.r, self.base = l, r, base_panels(l)
        self.w = np.concatenate([nodes(p) for p in self.base])
        self.f = {p: [] for p in PARITIES}
        at = np.array([float(r)])
        for w in self.w:
            q = Waves(l, w)
            for p in PARITIES:
                (u, du), (v, dv) = q.inn(at, p), q.out(at, p)
                self.f[p].append((u[0], du[0], v[0], dv[0]))
        self.f = {p: np.array(v) for p, v in self.f.items()}


class Grid:
    """Panels narrow enough for lines at (frequency, width)."""

    def __init__(self, lines, l=2, least=.8):
        self.l, self.base = l, base_panels(l)
        todo, out = [(a, b, i) for i, (a, b) in enumerate(self.base)], []
        while todo:
            a, b, i = todo.pop()
            if any(b - a > max(least*g, .6*max(a - w, w - b, 0.)) for w, g in lines):
                todo += [(a, (a + b)/2, i), ((a + b)/2, b, i)]
            else:
                out.append((a, b, i))
        self.fine = sorted(out)
        self.w = np.concatenate([(a + b)/2 + (b - a)/2*X for a, b, _ in self.fine])
        self.weight = np.concatenate([(b - a)/2*G for a, b, _ in self.fine])
        self.m = np.arange(-l, l + 1)

    def finer(self, f):
        """Values on the coarse nodes to the fine ones."""
        out = []
        for a, b, i in self.fine:
            p, q = self.base[i]
            t = (2*((a + b)/2 + (b - a)/2*X) - p - q)/(q - p)
            out.append(np.polynomial.legendre.legvander(t, P - 1) @ (INV @ f[i*P:(i+1)*P]))
        return np.concatenate(out)

    def energy(self, r):
        """sqrt of int w^2 |r|^2 dw summed over m."""
        r = r if r.ndim > 1 else r[:, None]
        return np.sqrt(np.sum(self.weight*self.w**2 @ np.abs(r)**2))


def through(lam, e):
    """b of an object with lambda on the grid of the exterior values e = (inn, inn', out, out')."""
    return -(e[:, 1] - lam*e[:, 0])/(e[:, 3] - lam*e[:, 2])


def outside(l, w, r, parity="polar"):
    """Psi_x/Psi at r of the outgoing solution at complex frequency w (polar), from the solution that decays for growing modes; axial by the superpotential."""
    v, dv = _outside(l, -1j*w, np.array([float(r)]))
    if parity == "polar":
        return dv[0]/v[0]
    g, dg = superpotential(l, r)                                            # polar = (d + g) axial/c, inverse: axial ~ (-d + g) polar
    return (dg*v[0] + g*dv[0] - (potential(l, r, "polar") - w*w)*v[0])/(g*v[0] - dv[0])


def mode(lam, l, r, guess, parity="polar", tol=1e-13):
    """Complex frequency at which the object radiates without a source."""
    def miss(z):
        return lam(-z*z) - outside(l, z, r, parity)
    z0, z1 = guess, guess*(1 + 1e-6)
    f0, f1 = miss(z0), miss(z1)
    for _ in range(60):
        if f1 == f0:
            break
        z0, f0, z1 = z1, f1, z1 - f1*(z1 - z0)/(f1 - f0)
        if abs(z1 - z0) < tol*abs(z1):
            break
        f1 = miss(z1)
    return z1


def lowest(lam, l, r, level, parity="polar"):
    """The mode that belongs to the first level: lambda falls to minus infinity there and crosses the real part of the outgoing solution once before.  Not for responses with a level below the given one: see resonances()."""
    from scipy.optimize import brentq
    miss = lambda w: float(np.real(lam(-w*w) - outside(l, w, r, parity)))   # noqa: E731
    w = brentq(miss, .02*level, level*(1 - 1e-9), xtol=1e-9)
    steep = (miss(w*(1 + 1e-4)) - miss(w*(1 - 1e-4)))/(2e-4*w)
    return mode(lam, l, r, w + 1j*np.imag(outside(l, w, r, parity))/steep, parity)


def resonances(p):
    """Outgoing modes of a star with the response p (star.Response): (complex frequency, part of the static response that it carries, level above it), in order of frequency, up to the mode above the strongest level.
    Only frequencies well below the top of the potential barrier (0.37 for l = 2): beyond it lie the modes of the space-time, for which the parts have no meaning.

    One mode lies below every level.  A mode carries 2 (2l-1)!! (2l+1)!! gamma/(w^(2l+2) T(w)) of B, up to one factor for all modes of a star.  The strengths of the levels, which belong to a clamped surface,
    do not say which mode is the strong one where two are close: in the star with a sharp transition of hidden-structure/bodies.py the two levels carry 1 and 99 per cent, the two modes 32 and 68."""
    from scipy.optimize import brentq
    l, r, out = p.l, p.R, []
    miss = lambda w: float(p(-w*w)) - outside(l, w, r).real                 # noqa: E731
    for j in range(min(int(np.argmax(p.g/p.w**2)) + 2, len(p.w))):
        low, level = p.w[j-1] if j else 0., p.w[j]
        a, b = low + 1e-7*(level - low) if j else 1e-2*level, level - 1e-9*(level - low)
        if miss(a) > 0 > miss(b):
            w = brentq(miss, a, b, xtol=1e-15, rtol=1e-13)
            d = 1e-4*min(w - low, level - w)
            z = w + 1j*outside(l, w, r).imag/((miss(w + d) - miss(w - d))/(2*d))
        else:                                                               # closer to its level than the bracket
            z = level*(1 - 1e-9) - 1e-14j
        for _ in range(60):
            h = 1e-6*abs(level - z) + 1e-12*abs(z)
            up, down, here = (p(-x*x) - outside(l, x, r) for x in (z + h, z - h, z))
            z, step = z - here*2*h/(up - down), abs(here*2*h/(up - down))
            if step < 1e-13*abs(z):
                break
        if out and z.real > .15*l:
            break
        out.append((complex(z), -z.imag/(z.real**(2*l + 2)*tail(z.real, l)), j))
    total = sum(m[1] for m in out)
    return [(z, float(share/total), j) for z, share, j in out]


class Level:
    """lambda = lam0 + a t/(c + t) + n t through the static value lam0 and one complex mode w; n: slope of everything else."""

    def __init__(self, lam0, w, r, n=0., l=2):
        t = -w*w
        d = outside(l, w, r) - lam0 - n*t
        m = np.array([[(1/t).real, -(1/d).real], [(1/t).imag, -(1/d).imag]])
        self.c, self.a = np.linalg.solve(m, [-1., 0.])
        self.lam0, self.n = lam0, n

    @classmethod
    def with_slope(cls, lam0, w, r, slope, l=2):
        """The same with d lambda/dt = slope at t = 0 instead of n."""
        def miss(n):
            q = cls(lam0, w, r, n, l)
            return q.a/q.c + n - slope
        from scipy.optimize import brentq
        ns = np.linspace(0, slope, 201)
        f = np.array([miss(n) for n in ns])
        k = np.nonzero(f[:-1]*f[1:] < 0)[0]
        return cls(lam0, w, r, brentq(miss, ns[k[0]], ns[k[0] + 1]), l)

    def __call__(self, t):
        return self.lam0 + self.a*t/(self.c + t) + self.n*t


class OneLevel:
    """A star known by its static response and the real part of its mode: a smooth rest (a function of t) plus one level.  The damping comes out."""

    def __init__(self, lam0, w, r, rest, l=2, guess=3e-4):
        d0 = rest(0.) - lam0                                                # g/w1^2 of the level at t = 0

        def solve(gamma):
            z = w - 1j*gamma
            t = -z*z
            d = rest(t) - outside(l, z, r)                                  # g/(w1^2 + t)
            return (d0/d - 1)/t                                             # 1/w1^2, must be real
        x0, x1 = guess*w, 1.1*guess*w                                       # nearly linear in gamma
        f0, f1 = (np.imag(solve(x)) for x in (x0, x1))
        for _ in range(60):
            if f1 == f0 or abs(x1 - x0) < 1e-13*abs(x1):
                break
            x0, f0, x1 = x1, f1, x1 - f1*(x1 - x0)/(f1 - f0)
            f1 = np.imag(solve(x1))
        self.gamma = float(x1)
        self.w2 = 1/solve(self.gamma).real
        self.g, self.rest = d0*self.w2, rest

    def __call__(self, t):
        return self.rest(t) - self.g/(self.w2 + t)


class Encounter:
    """Waves of a hole for one orbit on a grid: Psi (infinity) and Psi_H (horizon) for all m."""

    def __init__(self, z, grid):
        self.grid = grid
        self.psi, self.horizon = grid.finer(z[..., 0]), grid.finer(z[..., 1])

    def change(self, b):
        """R for b = {parity: values on the grid}; a parity that is missing contributes nothing."""
        g = self.grid
        out = np.zeros_like(self.horizon)
        for k, m in enumerate(g.m):
            p = PARITIES[(g.l + m + 1) % 2]
            if p in b:
                out[:, k] = b[p]*self.horizon[:, k]
        return out


def quadrupole(B, w, l=2):
    """Damping of a mode that carries the whole static response, waves as in flat space."""
    odd = lambda n: np.prod(np.arange(1., n + 1, 2))                        # noqa: E731
    return B*w**(2*l + 2)/(2*odd(2*l - 1)*odd(2*l + 1))


def tail(w, l=2):
    """Power of an oscillating l-pole in the field of the mass 1 over that in flat space, leading order for low frequency: |Gamma(l + 1 - 2iw)|^2 e^(2 pi w)/l!^2."""
    e = 2*w
    return np.prod([1 + (e/k)**2 for k in range(1, l + 1)])*2*np.pi*e/(1 - np.exp(-2*np.pi*e))


def transform(grid, f, u):
    """int f exp(-i w u) dw/(2 pi) at the times u, f given on the grid (nodes, m).  Exact at any time for the polynomial on each panel, through
    int exp(-i z x) P_n(x) dx = 2 (-i)^n j_n(z) on [-1, 1]; the plain sum over the nodes fails for u > 24/(width of the panel), here from u = 300 on."""
    u, n = np.asarray(u, float), np.arange(P)
    out = np.zeros((len(u), f.shape[1]), complex)
    for k, (a, b, _) in enumerate(grid.fine):
        z = u*(b - a)/2
        j = spherical_jn(n[:, None], np.abs(z))*np.where(z < 0, (-1.)**n[:, None], 1)
        out += np.exp(-1j*u*(a + b)/2)[:, None]*(b - a)*((j*(-1j)**n[:, None]).T @ (INV @ f[k*P:(k+1)*P]))
    return out/(2*np.pi)


def rate_in_time(grid, r, u):
    """d/du of the wave at the times u for all m; negative frequencies from r_m(-w) = (-1)^m conj(r_-m(w))."""
    a = transform(grid, -1j*grid.w[:, None]*r, u)
    return a + (-1.)**grid.m*np.conj(a[:, ::-1])


def window(grid, difference, reference, u):
    """sqrt of the energy of the difference over that of the reference from u[0] up to every later time."""
    a, b = (np.sum(np.abs(rate_in_time(grid, r, u))**2, 1) for r in (difference, reference))
    return np.sqrt(np.cumsum(a)/np.maximum(np.cumsum(b), 1e-300))


def hole(pool, orbits, l=2):
    """Waves of the hole for orbits given by (periastron, speed at infinity): (orbit, frequency, m, 2)."""
    return radiation(pool, [_shape(*o) for o in orbits], l).transpose(1, 0, 2, 3)
