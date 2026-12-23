"""Waves of real frequency on the Schwarzschild exterior in double precision, for real and complex radius.  M = 1.

Axial waves obey u'' = (V - w^2) u with the Regge-Wheeler potential; polar waves follow from them by
Z = (d/dx + W) u,  W = c + 6 (r-2)/(r^2 (n r + 6)),  n = (l-1)(l+2),  c = n (n+2)/12   (Chandrasekhar), without a second integration.

    out(r)  -> exp(+i w x)                       at infinity
    inn(r)  -> exp(-i w x)                       at the horizon,   inn = a_in conj(out) + a_out out  (axial)

x = r + 2 ln(r/2 - 1).  exp(+-i w x) times a smooth function is carried by Taylor series from an asymptotic series at large
|w r| (out) or a Frobenius series at the horizon (inn), always in the direction in which the wanted solution does not decay.
"""
import numpy as np

TERMS = 44


def tortoise(r):
    return r + 2*np.log(r/2 - 1)


class Path:
    """phi with u = exp(i sign w x) phi, stored as Taylor series on consecutive steps between given points."""

    def __init__(self, l, w, sign, r, phi, dphi, target):
        self.w, self.sign, self.centres, self.coefficients, self.ends = w, sign, [], [], []
        lam, t = l*(l + 1), 2j*sign*w
        while True:
            c = _taylor(lam, t, r, phi, dphi)
            left = target - r
            size = min(0.3*abs(r - 2), 1.5/abs(w))
            here = r + left/abs(left)*size if abs(left) > size else target
            self.centres.append(r), self.coefficients.append(c), self.ends.append(here)
            phi, dphi = _horner(np.array(c)[None, :], np.array([here - r]))
            phi, dphi, r = phi[0], dphi[0], here
            if r == target:
                break
        self.last = r, phi, dphi
        self.start, self.direction = self.centres[0], (target - self.centres[0])/abs(target - self.centres[0])
        self.position = np.array([abs(e - self.start) for e in self.ends])
        self.centres, self.coefficients = np.array(self.centres), np.array(self.coefficients)

    def __call__(self, r):
        """u and du/dx at points on the path."""
        r = np.asarray(r)
        if np.max(np.abs(r - self.start)) > self.position[-1]*(1 + 1e-9):
            raise ValueError("point beyond the end of the path")
        i = np.minimum(np.searchsorted(self.position, np.abs(r - self.start)*(1 - 1e-13)), len(self.ends) - 1)
        phi, dphi = _horner(self.coefficients[i], r - self.centres[i])
        k = 1j*self.sign*self.w
        e = np.exp(k*tortoise(r))
        return e*phi, e*((1 - 2/r)*dphi + k*phi)


def _taylor(lam, t, r, phi, dphi):
    """r^2 (r-2) phi'' + (2 r + t r^3) phi' - (lam r - 6) phi = 0 around r."""
    p0, p1, p2 = r*r*(r - 2), 3*r*r - 4*r, 3*r - 2
    q0, q1, q2 = 2*r + t*r**3, 2 + 3*t*r*r, 3*t*r
    w0 = 6 - lam*r
    c = [phi, dphi]
    for k in range(TERMS - 2):
        a = w0*c[k] + q0*(k + 1)*c[k+1] + p1*(k + 1)*k*c[k+1]
        if k:
            a += -lam*c[k-1] + q1*k*c[k] + p2*k*(k - 1)*c[k]
        if k > 1:
            a += q2*(k - 1)*c[k-1] + (k - 1)*(k - 2)*c[k-1]
        if k > 2:
            a += t*(k - 2)*c[k-2]
        c.append(-a/(p0*(k + 2)*(k + 1)))
    return c


def _horner(c, d):
    f, df = np.zeros(len(d), complex), np.zeros(len(d), complex)
    for k in range(c.shape[1] - 1, 0, -1):
        f, df = f*d + c[:, k], df*d + k*c[:, k]
    return f*d + c[:, 0], df


def _asymptotic(l, w, r):
    """phi of the outgoing solution and its derivative at large |w r|."""
    lam, s = l*(l + 1), -1j*w
    a, b, phi, dphi, n, size = 1., 0., 1. + 0j, 0j, 0, [1., 1.]
    while max(size) > 1e-17:
        n += 1
        a, b = -((n*(n - 1) - lam)*a - (2*n*(n - 2) - 6)*b)/(2*s*n), a
        term = a/r**n
        if n > 2*abs(w*r):
            raise ArithmeticError("asymptotic series too short")
        phi, dphi, size = phi + term, dphi - n*term/r, [size[1], abs(term)]
    return phi, dphi


def _frobenius(l, w, y=0.5):
    """phi of the ingoing solution exp(-i w x) phi and its derivative at r = 2 + y."""
    lam, s, c = l*(l + 1), -1j*w, [1. + 0j]
    for n in range(1, 40):
        a = ((n - 1)*(n - 2)*4 + (n - 1)*(2 + 24*s) - 2*lam + 6)*c[n-1]
        if n > 1:
            a += ((n - 2)*(n - 3) + 12*s*(n - 2) - lam)*c[n-2]
        if n > 2:
            a += 2*s*(n - 3)*c[n-3]
        c.append(-a/(4*n*(n - 1) + n*(4 + 16*s)))
    f, df = _horner(np.array(c)[None, :], np.array([y]))
    return f[0], df[0]


class Waves:
    """Both solutions for one l and one frequency w > 0, for the parities "axial" and "polar"."""

    def __init__(self, l, w, corner=None, depth=0., inside=2.01):
        self.l, self.w = l, w
        self.corner = corner or max(60., 3/w)                               # the rays r = corner +- i t start here
        far = max(26/w + l*l/w, 1.05*self.corner)
        self.depth = max(far, depth)                                        # and end at t = depth
        self.real = Path(l, w, 1, far, *_asymptotic(l, w, far), inside)
        self.regular = Path(l, w, -1, 2.5, *_frobenius(l, w), self.corner)
        up = self.corner + 1j*self.depth
        self.up = Path(l, w, 1, up, *_asymptotic(l, w, up), complex(self.corner))
        k = 1j*w                                                            # values of phi at the corner for the ray downwards
        u, du = self.real(np.array([self.corner]))
        e, f = np.exp(k*tortoise(self.corner)), 1 - 2/self.corner
        phi = u[0]/e
        self.down = Path(l, w, 1, complex(self.corner), phi, (du[0]/e - k*phi)/f, self.corner - 1j*self.depth)
        i, di = self.regular(np.array([self.corner]))
        a, b = u[0], du[0]
        n = a*np.conj(b) - b*np.conj(a)                                     # = -2 i w
        self.a_in, self.a_out = (a*di[0] - b*i[0])/n, (i[0]*np.conj(b) - di[0]*np.conj(a))/n

    def out(self, r, parity="axial", ray=0):
        """The outgoing solution and its x derivative on the real axis (ray = 0) or on the ray above (1) or below (-1) it."""
        return self._parity(r, *{0: self.real, 1: self.up, -1: self.down}[ray](r), parity, 1)

    def inn(self, r, parity="axial", ray=0):
        """The solution regular at the horizon; on the rays from conj(out(conj r)) and out(r)."""
        if ray == 0:
            return self._parity(r, *self.regular(r), parity, -1)
        u, du = self.out(r, "axial", ray)
        v, dv = (np.conj(z) for z in self.out(np.conj(r), "axial", -ray))
        return self._parity(r, self.a_in*v + self.a_out*u, self.a_in*dv + self.a_out*du, parity, -1)

    def wronskian(self):
        """inn' out - inn out', the same for both parities."""
        return -2j*self.w*self.a_in

    def _parity(self, r, u, du, parity, sign):
        if parity == "axial":
            return u, du
        l, w, f = self.l, self.w, 1 - 2/r
        g, dg = superpotential(l, r)
        norm = shift(l) + 1j*sign*w
        v = f*(l*(l + 1)/r**2 - 6/r**3)
        return (du + g*u)/norm, ((v - w*w)*u + dg*u + g*du)/norm


def shift(l):
    n = (l - 1)*(l + 2)
    return n*(n + 2)/12


def superpotential(l, r):
    """W and dW/dx."""
    n = (l - 1)*(l + 2)
    q = r*r*(n*r + 6)
    return shift(l) + 6*(r - 2)/q, 6*(1 - 2/r)*(1/q - (r - 2)*(3*n*r*r + 12*r)/q**2)


def potential(l, r, parity="axial"):
    if parity == "axial":
        return (1 - 2/r)*(l*(l + 1)/r**2 - 6/r**3)
    g, dg = superpotential(l, r)
    return g*g + dg - shift(l)**2
