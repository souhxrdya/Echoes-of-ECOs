"""Response of a relativistic star whose matter reacts at a finite rate.  Mass 1, s = -i w (growing fields: s > 0), l = 2 unless stated.

The equilibrium is that of hidden-structure/fluid.py.  Two things can take time:

    extra(s, p)   c^2(s) - c_e^2 at the nodes of the star p: how much stiffer than in equilibrium matter is while its reactions lag behind.  Relaxation in the time T from frozen matter: (c_f^2 - c_e^2) sT/(1 + sT);
                  bulk viscosity zeta: s zeta/(rho + p).  Buoyancy follows from the same function.
    law(s)        c, the part of the ideal conversion that takes place at density jumps: 0 slow, 1 rapid, 1/(1 + s tau) for the conversion time tau.

s is the rate at infinity; a local time T belongs to s T/lapse."""
import store                                                                 # noqa: F401  before numpy
import numpy as np

from fluid import H, K, V, W, Fluid, static


class Reacting(Fluid):
    def __init__(self, star, l=2, n=None, extra=None, law=None):
        super().__init__(star, l, n)
        self.extra, self.law = extra, law
        self.lapse = np.sqrt((1 - 2/self.R)*np.exp(-2*self.h))

    def matrix(self, s):
        """Complex matrix of the equations at the rate s, with the rows of W, V and of the jumps replaced where matter reacts."""
        t, l, r, n1, N = s*s, self.l, self.r, self.n + 1, len(self.r)
        X0, X1, el, enu, nu1 = self._change()
        X, w, half = X0 + t*X1, self.rho + self.p, np.sqrt(el)               # X: Lagrangian change of the pressure over -(rho + p)
        M = self.A + t*self.B.astype(complex)
        if self.extra is not None:
            ce, more = self.cs2, np.asarray(self.extra(s, self), complex)*np.ones(N)
            moving = np.isfinite(ce) & (ce > 0) & (more != 0)
            P = r*r*half*X.astype(complex)
            P[W] -= r*r*nu1/2
            P[V] += r*r*half*t/enu - l*(l + 1)*half
            P[W] -= l + 1
            P[K] += r*r*half
            soft = self.star.matter.soft
            for i, (D, dr) in enumerate(self.pieces):
                js, last = np.arange(i*n1, (i + 1)*n1), i == len(self.pieces) - 1
                for a, j in enumerate(js):
                    if j == 0 or not moving[j]:
                        continue
                    if a or not i or (last and soft):                        # elsewhere continuity stands in the place of the equation of W
                        line = np.zeros(4*N, complex)
                        line[4*js + W] = r[j]*D[a]
                        line[4*j:4*j+4] -= dr[a]*P[:, j]
                        line *= ce[j] + more[j]
                        line[4*j:4*j+4] -= dr[a]*r[j]**2*half[j]*X[:, j]
                        M[4*j + W] = line/np.max(np.abs(line))
                    if a or not i:                                           # t (r V' - ...) + e^nu (r nu'/2) (1/c_e^2 - 1/c^2) X = 0
                        line = np.zeros(4*N, complex)
                        line[4*js + V] = r[j]*D[a]
                        line[4*j + V] -= dr[a]*(r[j]**2*nu1[j] - l)
                        line[4*j + H] -= dr[a]*r[j]**2
                        line[4*j + W] += dr[a]*half[j]
                        line *= t*ce[j]
                        line[4*j:4*j+4] += dr[a]*r[j]**2*nu1[j]/2*more[j]/(ce[j] + more[j])*enu[j]*X[:, j]
                        M[4*j + V] = line/np.max(np.abs(line))
        if self.law is not None:                                             # t e^-nu [V] = (change of the pressure) [1/w] (1 - c)
            c = self.law(s)
            for row, j in self.jumps:
                M[row] = 0.
                M[row, 4*j + V], M[row, 4*(j - 1) + V] = t/enu[j], -t/enu[j]
                M[row, 4*j:4*j+4] += w[j]*X[:, j]*(1/w[j] - 1/w[j-1])*(1 - c)
                M[row] /= np.max(np.abs(M[row]))
        return M

    def at(self, z):
        """lambda = d ln Psi/dx at the surface for the complex frequency z; x: tortoise coordinate."""
        s = -1j*z
        M, k, dpsi = self.matrix(s), len(self.psi), self.dpsi[0] + s*s*self.dpsi[1]
        M[self.free] = 0.
        M[self.free, -k:] = self.psi + 1j*self.R/3*dpsi
        e = np.zeros(len(M), complex)
        e[self.free] = 1.
        size = np.max(np.abs(M), 0)
        self.fields = y = np.linalg.solve(M/size, e)/size
        return complex((dpsi @ y[-k:])/(self.psi @ y[-k:]))


def answer(p, z):
    """B(z): what the matter answers to a tide of the frequency z, with the static fields outside.  Its imaginary part comes from friction inside alone.  Left out are terms of the relative order (w R)^2, which are real."""
    u, du, d, dd = static(p.l, p.R, "polar")
    lam = p.at(z)
    return (lam*u - du)/(dd - lam*d)


def relaxing(tau):
    return lambda s: 1/(1 + s*tau)


def diffusing(tau):
    """Conversion limited by diffusion: the resistance falls as 1/sqrt(s)."""
    return lambda s: 1/(1 + np.sqrt(s*tau))


def viscous(x):
    """Bulk viscosity: x(r/R) = zeta/(rho + p), as measured locally."""
    return lambda s, p: s/p.lapse*x(p.r/p.R)


def stiff(size=1e6):
    """Matter that is not compressed at all."""
    return lambda s, p: np.where(np.isfinite(p.cs2) & (p.cs2 > 0), size, 0.)
