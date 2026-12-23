"""Objects, initial data and the predictions derived from them (static solutions only, no time evolution)."""
import numpy as np
from mpmath import mp, mpf

from . import exact
from .moments import Universal

OBSERVERS = (6., 34.)                                                       # finite-radius records: inside and outside the source


class Pulse:
    """Sums of Gaussians: g and pi are lists of (amplitude, centre, width, n), n = 1 for the x derivative.

    Every Gaussian is cut nine widths from its centre, where it is 3e-18.
    """

    def __init__(self, g, pi):
        self.terms = g, pi

    def __call__(self, which, x, lib=np):
        total = 0*x
        for a, c, w, n in self.terms[which]:
            y = (x - c)/w
            total = total + a*lib.exp(-y*y/2)*(-y/w if n else 1)
        return total

    def functions(self):
        return tuple(lambda x, i=i: self(i, x) for i in (0, 1))

    def sampled(self):
        """The pulse for the high-precision solver, on a grid with four points per width."""
        terms = self.terms[0] + self.terms[1]
        a, b = min(c - 9*w for _, c, w, _ in terms), max(c + 9*w for _, c, w, _ in terms)
        step = min(w for _, _, w, _ in terms)/4
        f = [lambda x, i=i: self(i, x, mp) if self.terms[i] else mpf(0) for i in (0, 1)]
        return exact.Data(f[0], f[1], a, b, int((b - a)/step) + 1)

    def integrals(self, l=2, beta=-3):
        """J_Pi, J_g (weight D), Q_Pi, Q_g (weight U) by the trapezoid rule."""
        return self.sampled().static_integrals(l, beta)


class Bump:
    """Ingoing pulse exp(1 - 1/(1 - y^2)), y = (x - centre)/half_width: strictly compact support."""

    def __init__(self, centre, half_width):
        self.place = centre, half_width

    def functions(self):
        c, h = self.place

        def g(x):
            q = np.maximum(1 - ((x - c)/h)**2, 1e-3)                        # exp(-1/q) is below 1e-400 there
            return np.exp(1 - 1/q)

        def dg(x):
            y = (x - c)/h
            q = np.maximum(1 - y*y, 1e-3)
            return -2*y/(h*q*q)*np.exp(1 - 1/q)
        return g, dg

    def sampled(self):
        return exact.Data(*exact.bump(*self.place), 200)

    def integrals(self, l=2, beta=-3):
        return self.sampled().static_integrals(l, beta)


def orthogonal(first, second, weight):
    """first - c second with zero static integral of the given kind (0: weight D, 2: weight U)."""
    j = [Pulse([], [t]).integrals()[weight] for t in (first, second)]
    return [first, (-float(j[0]/j[1])*second[0], *second[1:])]


def ingoing(c, w, sign=1):
    return Pulse([(1., c, w, 0)], [(float(sign), c, w, 1)])


def imitation(r):
    """Boundary at areal radius r whose first two response coefficients are those of the hole: B = 0, A = 64."""
    u, du, _, _ = exact.static(2, mpf(r))
    return "ROBIN", float(exact.x_of_r(mpf(r))), float(du/u), float(u*u/64)


PULSES = {"in": ingoing(17., 1.4), "out": ingoing(21., 1.8, -1), "kick": Pulse([], [(-1., 12., 1., 0)]),
          "zero": Pulse(orthogonal((1., 14., 1.2, 0), (1., 24., 1.3, 0), 0), orthogonal((1., 15., 1.3, 0), (1., 23., 1.2, 0), 0)),
          "no_impulse": Pulse([], orthogonal((1., 9., .7, 0), (1., 15., 1.2, 0), 2)),
          "still": Pulse([(1., 12., 1., 0)], []),
          "E0": ingoing(55., 4.), "near": Bump(30., 10.)}                   # the two data sets of boundary-tests

DEVELOPMENT = {"wall r=4 zeta=2": ("WALL", 4., 2.), "wall r=4 zeta=0.5": ("WALL", 4., .5), "GS 0.455": ("GS", .455),
               "imitation r=4": imitation(4.)}
WITHHELD = {"GS 0.4273": ("GS", .4273), "WH 2.337": ("WH", 2.337), "wall -7.3 Dirichlet": ("WALL", -7.3, None),
            "wall -4.6 zeta=3.2": ("WALL", -4.6, 3.2), "wall -4.6 zeta=0.37": ("WALL", -4.6, .37), "imitation r=3": imitation(3.)}
# Partly reflecting surfaces close to the horizon, amplitude reflectivity 1/2 and -1/2 (zeta = (1 + R)/(1 - R)).
MEMBRANES = {"membrane x=-20 R=0.5": ("WALL", -20., 3.), "membrane x=-20 R=-0.5": ("WALL", -20., 1/3)}


def coefficients(obj, integrals, l=2, reference=("BH",)):
    """Response coefficients and the predictions for object minus reference; integrals = pulse.integrals(l)."""
    b, a = exact.response(obj, l)
    b0, a0 = exact.response(reference, l)
    alpha = (a0 - a)/(2*l + 1)
    jp, jg = integrals[:2]
    q0, q1 = (b - b0)*jp, alpha*jp + (b - b0)*jg
    un = Universal(l)
    d = {f"{x:g}": float(exact.static(l, exact.r_of_x(mpf(x)))[2]/(2*l + 1)) for x in OBSERVERS}
    return {"B": float(b), "A": float(a), "alpha": float(alpha), "J_Pi": float(jp), "J_g": float(jg), "q0": float(q0), "q1": float(q1),
            f"moment_{l}": un.first*float(q0), f"moment_{l+1}_without_log": un.next*float(q1), "tail": 2*un.next*float(q0),
            "tail_if_q0_vanishes": un.late*float(q1),
            "finite_radius": {x: {"M0": w*float(q0), "M1": -w*float(q1)} for x, w in d.items()}}


def single(obj, integrals):
    """(q0, q1) for the complete field of one object, l = 2: int (U + B D) pi and int (U + B D) g - (A/5) int D pi."""
    b, a = exact.response(obj)
    jp, jg, qp, qg = integrals
    return {"B": float(b), "A": float(a), "J_Pi": float(jp), "q0": float(qp + b*jp), "q1": float(qg + b*jg - a/5*jp)}
