"""Circular orbits in the equatorial plane of a rotating hole (M = 1, spin a, a < 0 against the rotation): loss to infinity and into the hole, and the share of the energy that a wave from the
hole's side loses through the barrier, all from the radial Teukolsky equation for s = -2.

    Delta^2 d/dr(R'/Delta) = V R ,   R_in -> Delta^2 exp(-i int K/Delta) at the horizon ,   R_up -> r^3 exp(i int K/Delta) at infinity ,   K = (r^2 + a^2) w - a m .

With the phase split off, both solutions are smooth:  R_in = Delta^2 exp(-i..) P,  R_up = exp(i..) Q,

    Delta P'' + (3 Delta' - 2 i K) P' + (4 - lam - 10 i w r) P = 0 ,      Delta Q'' + (2 i K - Delta') Q' - (lam + 6 i w r) Q = 0 .

Source terms and energy fluxes as in Hughes, Phys. Rev. D 61, 084004 (2000), and Teukolsky and Press (1974).
"""
import store                                                                 # noqa: F401
from functools import lru_cache
from math import factorial

import numpy as np
from scipy.integrate import solve_ivp

S = -2


@lru_cache(None)
def _polynomial(l, m):
    """Spin-weighted spherical harmonic as sum of c cos(th/2)^p sin(th/2)^q, normalized over cos(theta)."""
    terms, lead = [], (-1)**m*np.sqrt((2*l + 1)/2*factorial(l + m)*factorial(l - m)/factorial(l + S)/factorial(l - S))
    for k in range(l - S + 1):
        if 0 <= k + S - m <= l + S:
            c = factorial(l - S)//factorial(k)//factorial(l - S - k)*(factorial(l + S)//factorial(k + S - m)//factorial(l - k + m))
            terms.append(((-1)**(l - k - S)*c*lead, 2*k + S - m, 2*l - 2*k - S + m))
    return terms


def _harmonic(l, m, th):
    c, s = np.cos(th/2), np.sin(th/2)
    y = sum(k*c**p*s**q for k, p, q in _polynomial(l, m))
    dy = sum(k*(q*c**(p + 1)*s**(q - 1)*(q > 0) - p*c**(p - 1.)*s**(q + 1)*(p > 0))/2 for k, p, q in _polynomial(l, m))
    return y, dy


@lru_cache(None)
def _cosines(m, top):
    """Matrix elements of cos(theta) between the harmonics l = max(2, |m|) ... top."""
    x, w = np.polynomial.legendre.leggauss(top + 8)
    y = np.array([_harmonic(l, m, np.arccos(x))[0] for l in range(max(2, abs(m)), top + 1)])
    return (y*w*x) @ y.T, (y*w*x*x) @ y.T


def spheroidal(l, m, c):
    """Separation constant E and S, S', S'' at the equator for a w = c."""
    top = l + 14
    ls = np.arange(max(2, abs(m)), top + 1)
    one, two = _cosines(m, top)
    e, v = np.linalg.eigh(np.diag(ls*(ls + 1.)) - c*c*two + 2*c*S*one)
    i = l - ls[0]
    v = v[:, i]*np.sign(v[i, i])
    y, dy = np.array([_harmonic(k, m, np.pi/2) for k in ls]).T
    s, ds = v @ y, v @ dy
    return e[i], s, ds, (m*m + S*S - e[i])*s                                 # second derivative from the angular equation


class Mode:
    """One harmonic of a circular orbit of radius r; far and hole contain both signs of m."""

    def __init__(self, a, r, l, m):
        om = 1/(r**1.5 + a)
        self.w = w = m*om
        horizon = 1 + np.sqrt(1 - a*a)
        self.k = k = w - m*a/(2*horizon)
        e, s, ds, dds = spheroidal(l, m, a*w)
        lam = e - 2*a*m*w + a*a*w*w - 2
        gap = 2*np.sqrt(1 - a*a)
        big = lambda x: (x*x + a*a)*w - a*m                                  # noqa: E731
        delta = lambda x: (x - horizon)*(x - horizon + gap)                  # noqa: E731
        # inside solution: series at the horizon, then integration outwards
        p, k0 = [1. + 0j], big(horizon)
        for n in range(60):
            last = p[n-1] if n else 0.
            p.append(-((n*(n - 1) + (6 - 4j*w*horizon)*n + 4 - lam - 10j*w*horizon)*p[n] - 2j*w*(n + 4)*last)/(gap*n*(n + 1) + (3*gap - 2j*k0)*(n + 1)))
        y0 = 0.3*gap
        start = [sum(c*y0**n for n, c in enumerate(p)), sum(n*c*y0**(n - 1) for n, c in enumerate(p) if n)]
        inner = solve_ivp(lambda x, u: [u[1], -((6*(x - 1) - 2j*big(x))*u[1] + (4 - lam - 10j*w*x)*u[0])/delta(x)], (horizon + y0, r), start, method="DOP853", rtol=1e-11, atol=1e-300).y[:, -1]
        # outside solution: r^3 sum q_n r^-n far away, then inwards
        far = max(40/w, 60.)
        q = [1. + 0j]
        for n in range(1, 40):
            # coefficient of r^(4 - n): Delta Q'' + (2iK - Delta') Q' - (lam + 6 i w r) Q with K = w r^2 + (a^2 w - a m)
            t = (3 - (n - 1))
            c = t*(t - 1) - 2*t - lam
            total = c*q[n-1]
            if n > 1:
                t = 3 - (n - 2)
                total += (-2*t*(t - 1) + (2j*(a*a*w - a*m) + 2)*t)*q[n-2]
            if n > 2:
                t = 3 - (n - 3)
                total += a*a*t*(t - 1)*q[n-3]
            q.append(-total/(2j*w*(3 - n) - 6j*w))
            if max(abs(q[-1])*far**-n, abs(q[-2])*far**(1 - n)) < 1e-16:     # single terms can vanish
                break
        start = [sum(c*far**(3 - n) for n, c in enumerate(q)), sum((3 - n)*c*far**(2 - n) for n, c in enumerate(q))]
        outer = solve_ivp(lambda x, u: [u[1], -((2j*big(x) - 2*(x - 1))*u[1] - (lam + 6j*w*x)*u[0])/delta(x)], (far, r), start, method="DOP853", rtol=1e-11, atol=1e-300).y[:, -1]
        d, dd, kk, dk = delta(r), 2*(r - 1), big(r), 2*w*r

        def full(value, slope, power, sign):
            """R, R', R'' from the smooth factor."""
            g = (power*dd + 1j*sign*kk)/d
            one = slope + g*value
            f = d**power
            v = -(kk*kk + 2j*dd*kk)/d + 8j*w*r + lam
            return f*value, f*one, (dd*one + v*value)*f/d
        rin, rup = full(*inner, 2, -1), full(*outer, 0, 1)
        wronskian = (rin[0]*rup[1] - rin[1]*rup[0])/d
        # source of the circular orbit
        v2, spin = 1/r, a*r**-1.5
        root = np.sqrt(1 - 3*v2 + 2*spin)
        en, lz = (1 - 2*v2 + spin)/root, np.sqrt(r)*(1 - 2*spin + a*a*v2*v2)/root
        tdot = (en*((r*r + a*a)**2 - d*a*a) - 2*a*r*lz)/d/r**2               # dt/dtau
        rho = -1/r
        x, y = en*(r*r + a*a) - a*lz, 1j*(a*en - lz)
        cnn, cnm, cmm = x*x/(4*r**6*tdot), rho*x*y/(2*np.sqrt(2)*r**4*tdot), rho*rho*y*y/(2*r*r*tdot)
        l2 = ds - (m - a*w)*s                                                # L_2 S at the equator, cot = 0
        l12 = dds - (m - a*w)*ds - 2*s - (m - a*w)*l2                        # L_1 L_2 S; d(2 cot)/dth = -2 there
        ik = 1j*kk/d
        slope = (dk*d - kk*dd)/d**2                                          # d(K/Delta)/dr
        nn0 = -2*r**4*cnn/d**2*(l12 + 2j*a*rho*l2)
        nm0 = 2*np.sqrt(2)*r**3*cnm/d*(ik - 2*rho)*l2                        # rho is real at the equator
        mm0 = r*r*cmm*s*(-ik*ik + 2*rho*ik + 1j*slope)
        nm1 = 2*np.sqrt(2)*r**3*cnm/d*l2
        mm1 = 2*r*r*cmm*s*(rho - ik)
        mm2 = -r*r*cmm*s
        z = lambda R: np.sqrt(2*np.pi)/wronskian*(R[0]*(nn0 + nm0 + mm0) - R[1]*(nm1 + mm1) + R[2]*mm2)      # noqa: E731
        eps = gap/2/(4*horizon)
        c2 = ((lam + 2)**2 + 4*m*a*w - 4*a*a*w*w)*(lam**2 + 36*m*a*w - 36*a*a*w*w) + (2*lam + 3)*(96*a*a*w*w - 48*m*a*w) + 144*w*w*(1 - a*a)
        alpha = 256*(2*horizon)**5*k*(k*k + 4*eps**2)*(k*k + 16*eps**2)*w**3/c2
        self.far, self.hole = 2*abs(z(rin))**2/(4*np.pi*w*w), 2*alpha*abs(z(rup))**2/(4*np.pi*w*w)
        self.through = alpha*c2/(256*w**8)/abs(wronskian/(2*w))**2
