"""Newtonian star in units G = M = R = 1, independent of the relativistic solver: the displacement is expanded in polynomials (Ritz), gravity is a double integral.

    (s^2 M + C + A(s)) x = M p,     B(s) = N p.M.x,     N = 4 pi (l+1)(l+2)/[(l-1) l (2l+1)]

C: energy of a displacement of matter in equilibrium, A(s) = int rho (c^2(s) - c_e^2) (div xi)^2: the extra stiffness while reactions lag behind."""
import store                                                                 # noqa: F401  before numpy
import numpy as np
from numpy.polynomial import legendre as Le
from numpy.polynomial.legendre import Legendre, leggauss
from scipy.integrate import solve_ivp


def polytrope(r):
    """n = 1: density, its derivative, squared sound speed of equilibrium, gravity."""
    x = np.pi*r
    return np.pi/4*np.sinc(r), np.pi/4*(np.cos(x) - np.sinc(r))/r, np.sinc(r), (np.sinc(r) - np.cos(x))/r


def parabola(r):
    """Density proportional to 1 - r^2 (Tolman)."""
    c = 15/(8*np.pi)
    rho, drho, g = c*(1 - r*r), -2*c*r, 4*np.pi*c*(r/3 - r**3/5)
    return rho, drho, rho*g/-drho, g


class Ritz:
    def __init__(self, profile=polytrope, l=2, size=22, points=160):
        self.l, L = l, l*(l + 1)
        x, w = leggauss(points)
        self.r = r = (x + 1)/2
        self.W = W = w/2*r*r
        self.rho, drho, self.ce2, self.g = profile(r)
        y, f = 2*r*r - 1, [Legendre.basis(k) for k in range(size)]
        g = np.array([r**(l - 1)*q(y) for q in f]).T
        dg = np.array([(l - 1)*r**(l - 2)*q(y) + r**(l - 1)*q.deriv()(y)*4*r for q in f]).T
        at0 = np.array([q(-1.) for q in f])
        T = np.linalg.qr(np.column_stack([np.concatenate([at0, -l*at0]), np.eye(2*size)]))[0][:, 1:]                  # regular at the centre: U = l V there
        T, zero = T[:, :2*size - 1], 0*g
        self.U, self.V, dU = np.hstack([g, zero]) @ T, np.hstack([zero, g]) @ T, np.hstack([dg, zero]) @ T
        self.div = dU + (2*self.U - L*self.V)/r[:, None]
        self.change = -(self.rho[:, None]*self.div + drho[:, None]*self.U)   # Eulerian change of the density
        self.M = self.form(self.rho, self.U) + L*self.form(self.rho, self.V)
        C = self.form(self.ce2/self.rho, self.change) - 4*np.pi/(2*l + 1)*self.attraction()
        self.C = (C + C.T)/2
        self.p = np.linalg.lstsq(np.vstack([self.U, self.V]), np.concatenate([l*r**(l - 1), r**(l - 1)]), rcond=None)[0]
        self.N = 4*np.pi*(l + 1)*(l + 2)/((l - 1)*l*(2*l + 1))

    def form(self, weight, f):
        return f.T @ ((weight*self.W)[:, None]*f)

    def attraction(self):
        """Double integral of the density changes with r_<^l/r_>^(l+1); the inner one from the integrals of Legendre polynomials."""
        x, l, deg = 2*self.r - 1, self.l, len(self.r) - 1
        P = Le.legvander(x, deg + 1)
        c = (P[:, :-1]*(2*np.arange(deg + 1) + 1)/2).T*(2*self.W/self.r**2) @ (self.change*(self.r**(l + 2))[:, None])
        k = np.arange(1, deg + 1)
        inner = np.column_stack([x + 1, (P[:, 2:] - P[:, :-2])/(2*k + 1)]) @ c/2
        G = self.change.T @ ((self.W*self.r**(-l - 1.))[:, None]*inner)
        return G + G.T

    def solve(self, s, more=None):
        """Displacement for a tidal field of unit size; more: c^2 - c_e^2 on the points self.r."""
        H = s*s*self.M + self.C
        if more is not None:
            H = H + self.form(more*self.rho, self.div)
        return np.linalg.solve(H, self.M @ self.p)

    def B(self, s, more=None):
        return self.N*(self.p @ self.M @ self.solve(s, more))

    def flows(self):
        """Static response, total strength, and N K for the two flows that bring the static state about: volume preserving (s) and irrotational (b)."""
        s, b = self.solve(1e-4, np.ones(len(self.r))), self.solve(1e-4)
        return dict(B=float(self.B(1e-6)), S1=float(self.N*(self.p @ self.M @ self.p)), Ks=float(self.N*(s @ self.M @ s)), Kb=float(self.N*(b @ self.M @ b)))


def volume_preserving(profile=polytrope, l=2, points=400):
    """N K_s from the static field alone: matter follows its equipotential, U = psi/g, and V comes from div = 0."""
    x, w = leggauss(points)
    r, w, L, e = (x + 1)/2, w/2, l*(l + 1), 1e-3
    slope = lambda q: (lambda a: -a[1]/a[3])(profile(np.minimum(q, 1 - 1e-12)))                                       # drho/dh, regular at the surface
    a = -4*np.pi*slope(1e-3)/(2*(2*l + 3))                                   # psi = r^l (1 + a r^2 + ...)
    sol = solve_ivp(lambda q, y: [y[1], -2*y[1]/q + L*y[0]/q**2 - 4*np.pi*slope(q)*y[0]], (e, 1), [e**l*(1 + a*e*e), l*e**(l - 1)*(1 + a*e*e*(l + 2)/l)], rtol=1e-12, atol=1e-16, dense_output=True, method="DOP853")
    A = (2*l + 1)/(sol.y[1, -1] + (l + 1)*sol.y[0, -1])
    rho, _, _, g = profile(r)
    psi, dpsi = np.where(r > e, A*sol.sol(np.maximum(r, e)), A*np.array([r**l, l*r**(l - 1)]))
    dg = 4*np.pi*rho - 2*g/r
    U, dU = psi/g, dpsi/g - psi*dg/g**2
    V = (r*dU + 2*U)/L
    return float(4*np.pi*(l + 1)*(l + 2)/((l - 1)*l*(2*l + 1))*np.sum(w*r*r*rho*(U**2 + L*V**2)))


if __name__ == "__main__":
    print("12 k_2 of n = 1 in closed form:", 12*(15 - np.pi**2)/(2*np.pi**2))
    for profile in (polytrope, parabola):
        for l in (2, 3):
            for size in (16, 22):
                print(profile.__name__, l, size, {k: round(v, 12) for k, v in Ritz(profile, l, size).flows().items()}, "volume preserving flow from the static field:", volume_preserving(profile, l))
