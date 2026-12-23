"""Moments of the radiation field: what a finite record gives, and how the two response coefficients are read from it.

For object minus hole with identical compact data,  int exp(-s u) R(u) du = s^l T(s) (q0 + q1 s + O(s^2 ln s))/(2l+1)!!,

    q0 = B J_Pi ,    q1 = alpha J_Pi + B J_g ,    alpha = (A_hole - A)/(2l+1) ,
    T  = 1 - 2 s (ln 4s - b_l) + s^2 (2 (ln 4s - b_l)^2 - 4 nu_2 ln s + const) + ...            (M = 1, the same for every object).

The non-analytic terms fix the late radiation, and with it the approach of the truncated moments to their limits.
"""
import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.special import digamma, factorial, factorial2


class Universal:
    """Constants of the tail for multipole l and spin (2 for gravitational waves); they do not depend on the object."""

    def __init__(self, l=2, spin=2):
        s2, lam = spin**2, l*(l + 1)
        self.l = l
        self.b = digamma(l + 1) + 0.5 - s2/(2*lam)
        self.nu2 = (-2 - s2/lam + ((l + 1)**2 - s2)**2/((2*l + 1)*(2*l + 2)*(2*l + 3))
                    - (l*l - s2)**2/((2*l - 1)*2*l*(2*l + 1)))/(2*l + 1)
        self.first = (-1)**l*factorial(l)/factorial2(2*l + 1)               # m_l = first q0
        self.next = -(l + 1)*self.first                                     # m_{l+1}(U) = next (q1 + 2 q0 (ln(U/4) - e))
        self.e = 1/(l + 1) - 0.5 + s2/(2*lam)
        self.late = 2*(l + 2)*(l + 1)*self.first                            # coefficient of u^-(l+3)
        self.d = 1/(l + 1) + 1/(l + 2) - 0.5 + s2/(2*lam) - self.nu2

    def tail(self, q0, q1, u):
        """R at late retarded time, two orders."""
        return u**(-self.l - 2.)*(2*self.next*q0 + self.late/u*(q1 + 2*q0*(np.log(u/4) - self.d)))

    def _matrix(self, end):
        log = np.log(end/4)
        return np.array([[self.first - 2*self.next/end - self.late/end**2*(log - self.d + 0.5), -self.late/(2*end**2)],
                         [2*self.next*(log - self.e) - 2*self.late/end*(log - self.d + 1), self.next - self.late/end]])

    def truncated(self, q0, q1, end):
        """The moments of order l and l+1 of a record that stops at u = end."""
        return self._matrix(end) @ [q0, q1]

    def coefficients(self, ml, mnext, end):
        """(q0, q1) from the two truncated moments; uses the mass and the clock, nothing about the object."""
        return np.linalg.solve(self._matrix(end), [ml, mnext])


def integrate(t, y, stages, orders, ends):
    """Integrals of t^k y from the first time to each of ``ends`` (rows) for the orders k; splines of degree 7 on every stage."""
    nodes, weights = np.polynomial.legendre.leggauss(8)
    ends, total, i = np.asarray(ends, float), np.zeros(len(orders)), 0
    out = np.full((len(ends), len(orders)), np.nan)
    for n, dt in stages:
        s = t[i:i+n+1]
        q = s[:-1, None] + dt/2*(1 + nodes)
        v = make_interp_spline(s, y[i:i+n+1], k=7)(q)*weights*dt/2
        sums = np.cumsum(np.vstack([total, np.column_stack([np.sum(q**k*v, axis=1) for k in orders])]), axis=0)
        inside = (ends >= s[0]) & (ends <= s[-1])
        if inside.any():
            out[inside] = make_interp_spline(s, sums, k=7)(ends[inside])
        total, i = sums[-1], i + n
    return out


def transform(t, y, stages, s, end):
    """int exp(-s t) y dt up to t = end for every s."""
    nodes, weights = np.polynomial.legendre.leggauss(8)
    total, i = np.zeros(len(s)), 0
    for n, dt in stages:
        steps = min(n, int(round((end - t[i])/dt)))
        if steps < 1:
            break
        a = t[i:i+n+1]
        q = a[:steps, None] + dt/2*(1 + nodes)
        v = make_interp_spline(a, y[i:i+n+1], k=7)(q)*weights*dt/2
        total = total + np.array([np.sum(np.exp(-k*q)*v) for k in s])
        i += n
    return total


def origin(s, values):
    """Value and slope at s = 0 of the polynomial through ``values`` at the points s."""
    p = np.polynomial.Polynomial.fit(s, values, len(s) - 1)
    return p(0.), p.deriv()(0.)
