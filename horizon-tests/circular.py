"""A small body on a circular orbit around an object with the outside of a Schwarzschild hole: what it loses to gravitational waves, exactly in the test-body limit.  G = c = 1, mass 1 for the
object and for the body.

Near the horizon a wave of frequency w is  psi = exp(-i w x) + K exp(i w x),  x = r + 2 ln(r/2 - 1).  K(w) is all the outside can learn about the object; K = 0 for a hole.  With
rho(w)  reflection of the potential barrier for waves that come from the object,  z = int S out dx  the coupling of the body to the outgoing solution,  F_H  what the hole swallows,

    loss of the orbit = loss around the hole + 2 F_H Re[zeta K/(1 - rho K)] ,        zeta = (z/|z|)^2 (|a_in|/a_in)^2 .                                   (DERIVATION.md, section 1)
"""
import store                                                                 # noqa: F401  (first: threads and path)
from functools import lru_cache

import numpy as np
from encounter.orbit import Orbit, flux, strength
from encounter.radial import Path, Waves, _asymptotic, _frobenius, shift, tortoise


class Pair(Waves):
    """The outgoing and the ingoing solution on the real axis up to r = reach, without the complex rays of the parent class."""

    def __init__(self, l, w, reach=12., inside=2.3):
        self.l, self.w = l, w
        far = max(26/w + l*l/w, 1.2*reach)
        self.real = Path(l, w, 1, far, *_asymptotic(l, w, far), inside)
        self.regular = Path(l, w, -1, 2.5, *_frobenius(l, w), 1.05*reach)
        u, du = self.real(np.array([reach]))
        i, di = self.regular(np.array([reach]))
        a, b = u[0], du[0]
        n = -2j*w                                                           # = a conj(b) - b conj(a); the difference loses all digits where |out| is large (l > 6, small w)
        self.a_in, self.a_out = (a*di[0] - b*i[0])/n, (i[0]*np.conj(b) - di[0]*np.conj(a))/n

    def out(self, r, parity="axial", ray=0):
        return self._parity(r, *self.real(r), parity, 1)

    def inn(self, r, parity="axial", ray=0):
        return self._parity(r, *self.regular(r), parity, -1)

    def barrier(self, parity="axial"):
        """rho and the transmitted share of the energy."""
        g = shift(self.l)
        turn = 1 if parity == "axial" else (g + 1j*self.w)/(g - 1j*self.w)
        return -np.conj(self.a_out*turn)/self.a_in, 1/abs(self.a_in)**2


class Harmonic:
    """One harmonic (l, m) of a circular orbit of radius r; the numbers contain both signs of m."""

    def __init__(self, r, l=2, m=2):
        self.r, self.l, self.m, self.w = r, l, m, m*r**-1.5
        self.parity = "axial" if (l + m) % 2 else "polar"
        self.pair = p = Pair(l, self.w, max(12., 1.02*r))
        a, b, _ = (np.real(v) for v in strength(Orbit(r, 0.), l, m, r, 0.))
        z, y = ((a*u + b*du)[0] for u, du in (f(np.array([r]), self.parity) for f in (p.out, p.inn)))
        self.z, self.y, self.wronskian, self.scale = z, y, p.wronskian(), 2*flux(l)*self.w**2
        self.far, self.hole = self.scale*abs(y/self.wronskian)**2, self.scale*abs(z/self.wronskian)**2
        self.rho, self.through = p.barrier(self.parity)
        self.zeta = (z/abs(z))**2*(abs(p.a_in)/p.a_in)**2

    def change(self, K):
        """Loss of the orbit around the object minus that around the hole, from the work done on the body."""
        return 2*self.hole*np.real(self.zeta*K/(1 - self.rho*K))

    def fluxes(self, K):
        """What goes to infinity and what stays in the object, from the field itself."""
        a = self.pair.a_in
        b = K/a/(1 - self.rho*K)
        down = self.z/self.wronskian*(1 + b*self.rho*a)
        return self.scale*abs((self.y + b*self.z)/self.wronskian)**2, self.scale*abs(down)**2*(1 - abs(K)**2)


@lru_cache(None)
def binding(om):
    """dE/dOmega of the orbit, negative outside the innermost stable one."""
    r = om**(-2/3)
    return (1 - 6/r)/(2*r*r*(1 - 3/r)**1.5)*(-2/3)*om**(-5/3)


def place(eps):
    """x of the radius 2 (1 + eps) for small eps."""
    return 2 + 2*np.log(eps)


__all__ = ["Harmonic", "Pair", "binding", "place", "tortoise"]
