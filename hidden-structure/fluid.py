"""Response of a star whose equilibrium and whose reaction to a disturbance are separate inputs.  Mass 1, t = s^2 = -w^2.

The equilibrium fixes rho(p).  What a disturbance does is a second question: matter may keep its composition (adiabatic sound speed above the slope dp/drho of the equilibrium: buoyancy),
and at a density jump it may or may not change its phase.  slow: it keeps its phase, the boundary moves with the matter.  rapid: the boundary stays at the pressure of the transition, matter flows through it.
A finite conversion time tau connects the two.

Unknowns and conventions of interior-response/interior/star.py, which this extends: H1, K, W, V of Lindblom and Detweiler; everything is linear in t (for tau = 0 or infinite)."""
import os
import sys
from pathlib import Path

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(v, "1")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"interior-response"))

import numpy as np
from scipy.linalg import eig
from scipy.optimize import brentq

from stars import nodes_for, static_response                                 # noqa: E402
from interior.matter import MATTER, Hybrid, Linear, Pieces, Polytrope, Star, find      # noqa: E402, F401
from interior.star import Axial, Polar, Response                             # noqa: E402, F401
from interior.waves import outside, tail                                     # noqa: E402
from encounter.objects import static                                         # noqa: E402, F401

H, K, W, V = range(4)


class Fluid(Polar):
    """frozen(c2, x): squared sound speed at fixed composition for the equilibrium value c2 at x = r/R (None: the same).  tau: conversion time at density jumps (inf: slow, 0: rapid)."""

    def __init__(self, star, l=2, n=None, frozen=None, tau=np.inf, **more):
        self.frozen, self.tau = frozen, tau
        super().__init__(star, l, n or nodes_for(star.matter), **more)

    def _matrices(self):
        equilibrium = self.cs2
        if self.frozen is not None:
            self.cs2 = np.where(np.isfinite(equilibrium), self.frozen(np.where(np.isfinite(equilibrium), equilibrium, 1.), self.r/self.R), np.inf)
        super()._matrices()
        n1, N, w = self.n + 1, len(self.r), self.rho + self.p
        if self.frozen is not None:
            self._buoyancy(equilibrium)
        self.jumps = []
        for i in range(1, len(self.pieces)):
            j = i*n1
            if abs(w[j] - w[j-1]) > 1e-6*w[j]:
                self.jumps.append((4*(N - 1) + W if i == len(self.pieces) - 1 and self.star.matter.soft else 4*j + W, j))
        if self.tau == 0:
            for row, j in self.jumps:                                       # tangential displacement continuous instead of the radial one
                self.A[row], self.B[row] = 0., 0.
                self.A[row, 4*j + V], self.A[row, 4*(j - 1) + V] = 1., -1.

    def _change(self):
        """Rows of the Lagrangian change of the pressure over -(rho + p), constant and proportional to t, as in Polar."""
        l, r, m, p, w = self.l, self.r, self.m, self.p, self.rho + self.p
        nn = (l - 1)*(l + 2)/2
        mr = np.where(r > 0, m/np.where(r > 0, r, 1.), 0.)
        q = 4*np.pi*r*r*p
        el, enu = 1/(1 - 2*mr), (1 - 2/self.R)*np.exp(-2*self.h)
        nu1 = np.where(r > 0, 2*el*(mr + q)/np.where(r > 0, r, 1.)**2, 8*np.pi/3*(self.rho + 3*p))
        half, den = np.sqrt(el), 3*mr + nn + 4*np.pi*r*r*(p - w)
        c0 = np.array([-l*(l + 1)*(mr + q)/2, nn - el*(mr + q)*(3*mr - 1 + q), 4*np.pi*r*r*w*nu1/half, 0*r])/den
        c1 = np.array([-r*r/(el*enu), r*r/enu, 0*r, -8*np.pi*r*r*w/enu])/den
        X0, X1 = c0/2, c1/2
        X0[W] += nu1/2/half
        X1[V] -= 1/enu
        return X0, X1, el, enu, nu1

    def _buoyancy(self, equilibrium):
        """Where the two sound speeds differ the flow is not irrotational: t (r V' - ...) + e^nu (r nu'/2) (1/c_e^2 - 1/c_f^2) X = 0 with X = -(change of the pressure)/(rho + p)."""
        l, r, n1 = self.l, self.r, self.n + 1
        X0, X1, el, enu, nu1 = self._change()
        moving = np.isfinite(equilibrium) & (equilibrium > 0)               # at a soft surface the equation reduces to the one without buoyancy
        for i, (D, dr) in enumerate(self.pieces):
            js = np.arange(i*n1, (i + 1)*n1)
            for a, j in enumerate(js):
                if (i and a == 0) or j == 0 or not moving[j] or abs(1 - equilibrium[j]/self.cs2[j]) < 1e-14:            # continuity between domains, centre
                    continue
                pull, line = r[j]**2*nu1[j]/2*(1 - equilibrium[j]/self.cs2[j])*enu[j], np.zeros(self.A.shape[1])
                line[4*js + V] = r[j]*D[a]
                line[4*j + V] -= dr[a]*(r[j]**2*nu1[j] - l)
                line[4*j + H] -= dr[a]*r[j]**2
                line[4*j + W] += dr[a]*np.sqrt(el[j])
                rows = np.zeros((2, self.A.shape[1]))
                rows[1] = equilibrium[j]*line
                rows[0, 4*j:4*j+4] += dr[a]*pull*X0[:, j]
                rows[1, 4*j:4*j+4] += dr[a]*pull*X1[:, j]
                self.A[4*j + V], self.B[4*j + V] = rows/np.sum(np.max(np.abs(rows), 1))

    def static(self):
        """lambda(0).  With buoyancy the equations are singular at t = 0 itself (the surface condition appears twice): the limit t -> 0 from two small values.
        Not too small: in a crust the slowest oscillations are not resolved and spoil the solution at t < 1e-5/R^3."""
        if self.frozen is None:
            return float(self(0.).real)
        d = 1e-4/self.R**3
        return float(2*self(d).real - self(2*d).real)

    def at(self, z):
        """lambda at the complex frequency z, also for a finite conversion time."""
        if self.tau in (0, np.inf) or not self.jumps:
            return complex(self(-z*z))
        t, s, w = -z*z, -1j*z, self.rho + self.p
        X0, X1, _, enu, _ = self._change()
        A, B = self.A, self.B
        self.A, self.B = A.astype(complex), B
        try:
            for row, j in self.jumps:                                       # t e^-nu [V] = (change of the pressure) [1/w] s tau/(1 + s tau)
                self.A[row], self.B[row] = 0., 0.
                self.A[row, 4*j + V], self.A[row, 4*(j - 1) + V] = t/enu[j], -t/enu[j]
                self.A[row, 4*j:4*j+4] += w[j]*(X0[:, j] + t*X1[:, j])*(1/w[j] - 1/w[j-1])*s*self.tau/(1 + s*self.tau)
            return complex(self(t))
        finally:
            self.A, self.B = A, B


def odd(n):
    return float(np.prod(np.arange(1., n + 1, 2)))


def light_time(p):
    """Time light needs from the centre to the surface."""
    f, n1 = np.sqrt(1/(1 - 2*np.divide(p.m, p.r, out=np.zeros_like(p.r), where=p.r > 0))/((1 - 2/p.R)*np.exp(-2*p.h))), p.n + 1
    return float(sum(np.linalg.solve(D[1:, 1:], (dr*f[i*n1:(i + 1)*n1])[1:])[-1] for i, (D, dr) in enumerate(p.pieces)))


def poles(p, top, low=0.):
    """The response to a slowly varying tide, B(t) = sum of b_j/(w_j^2 + t), from one eigenvalue problem: outside the body Psi = U + B D with the static fields U and D.
    Returns w_j and b_j > 0 for low < w_j < top.  Against the outgoing waves this leaves out terms of the order (w R)^2 in the frequencies and the damping.
    Static fields outside also give standing gravitational waves, which no star has: the lowest lies at 4.49/T in empty space (first zero of j_1; T: light_time) and at 4.54/T or above in stars.  Poles above 4.4/T are left out."""
    n, (u, du, d, dd), top = len(p.psi), static(p.l, p.R, "polar"), min(top, 4.4/light_time(p))
    size = u*dd - du*d
    t0 = 2/p.R**3                                                            # expansion about a small positive t, where nothing is singular
    A, B = p.A + t0*p.B, p.B.copy()
    A[p.free], B[p.free] = 0., 0.
    A[p.free, -n:] = (p.psi*dd - p.dpsi[0]*d)/size                          # the applied field is 1
    scale = np.max(np.abs(A), 0)
    e = np.zeros(len(A))
    e[p.free] = 1.
    first = np.linalg.solve(A/scale, np.column_stack([B/scale, e]))
    c, left, S = eig(first[:, :-1], left=True, right=True)
    pick = np.abs(c) > 1/(2*top)**2                                          # c = 1/(w^2 + t0)
    part = (left.conj().T @ first[:, -1])[pick]/np.sum(left.conj()*S, 0)[pick]
    c, S = c[pick], S[-n:, pick]/scale[-n:, None]
    b = ((p.dpsi[0]*u - p.psi*du)/size @ S)*part/c
    good = (c.real > 0) & (np.abs(c.imag) < 1e-5*np.abs(c.real)) & (c.real < 1/t0)
    w, b = np.sqrt(1/c.real[good] - t0), b.real[good]
    k = np.argsort(w)
    k = k[(w[k] > low) & (w[k] < top)]
    return w[k], b[k]


def moments(w, b):
    """Static response, strength, and the next two moments of the distribution of strength over w^2; the mean of w^2 weighted with the static response and its relative variance."""
    S = [float(np.sum(b*w**(2.*k))) for k in (-1, 0, 1, 2)]
    return S, S[1]/S[0], S[0]*S[2]/S[1]**2 - 1


def crossing(p, below, level, g):
    """The outgoing mode between two neighbouring levels (frequencies); g: strength of the upper one."""
    l, R = p.l, p.R
    miss = lambda x: (complex(p(-x*x)) - outside(l, x, R)).real             # noqa: E731
    a, b = (below + 1e-7*(level - below) if below else 1e-2*level), level - 1e-9*(level - below)
    if miss(a) > 0 > miss(b):
        x = brentq(miss, a, b, xtol=1e-15, rtol=1e-14)
        d = 1e-4*min(x - below, level - x)
        z = x + 1j*outside(l, x, R).imag/((miss(x + d) - miss(x - d))/(2*d))
    else:                                                                   # the mode is closer to its level than the bracket
        z = level*(1 - 1e-9) - 1e-14j
    f = lambda y: complex(p(-y*y)) - outside(l, y, R)                       # noqa: E731
    for _ in range(60):
        h = 1e-6*abs(level - z) + 1e-12*abs(z)
        step = f(z)*2*h/(f(z + h) - f(z - h))
        z -= step
        if abs(step) < 1e-13*abs(z):
            break
    return z


def modes(p, top=.3, low=0.):
    """All outgoing modes between low and top: (complex frequencies, shares of the static response, B).  The response -g/(w^2 + t) falls between neighbouring levels, so one mode lies below every level.
    share: 2 (2l-1)!! (2l+1)!! gamma/(w^(2l+2) T(w)) over B, the part of B that a mode of this damping carries.  low: buoyancy has infinitely many modes near w = 0."""
    l = p.l
    t, g = p.levels((1.5*top)**2)
    good = (t.real < 0) & (np.abs(t.imag) < 1e-6*np.abs(t.real))
    w, g = np.sqrt(-t.real[good]), g.real[good]
    k = np.argsort(w)
    w, g = w[k], g[k]
    z = [crossing(p, w[j-1] if j else 0., w[j], g[j]) for j in range(len(w)) if w[j] > low]
    z = np.array([x for x in z if low < x.real < top and -x.imag < x.real/2])       # near and above top the search can run off to a root far from the real axis
    B = static_response(p.static() if isinstance(p, Fluid) else float(p(0.).real), l, p.R)
    return z, carried(z, l)/B, B


def carried(z, l=2):
    """The part of B that belongs to outgoing modes at z."""
    return 2*odd(2*l - 1)*odd(2*l + 1)*-z.imag/(z.real**(2*l + 2)*np.array([tail(x, l) for x in z.real]))


def centre(z, share):
    """Total share and the frequency at the centre of gravity: sqrt of the mean w^2 weighted with the shares."""
    return float(share.sum()), float(np.sqrt(np.sum(share*z.real**2)/share.sum()))
