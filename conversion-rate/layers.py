"""Two homogeneous layers that cannot be compressed, in Newtonian gravity: the simplest star with a density jump at which matter converts.  DERIVATION.md, section 4.  Units G = M = R = 1.

The flow in each layer has a potential, xi = grad chi, so six numbers describe an oscillation: chi of the core, two for chi of the envelope, the shifts eta of the boundary and x of the surface, and the converted mass m per area.
Every formula of ringing.py can be checked here, and here the two lines are all there is: the outer field alone gives the whole effect of any conversion law.

    python layers.py             the relations between lines, shares and shifts; the solver for relativistic stars against this model
"""
import store                                                                 # noqa: F401  before numpy
import numpy as np
from scipy.linalg import eig

from crossing import star_with
from ringing import Levels, numbers, strongest
from store import save


class Layers:
    def __init__(self, a, ratio, l=2):
        """a: radius of the core, ratio: density of the core over that of the envelope."""
        self.a, self.l = a, l
        self.r1 = 3/(4*np.pi)/(1 + (ratio - 1)*a**3)
        self.r2 = ratio*self.r1
        self.g = 4*np.pi/3*self.r2*a
        self.N = 4*np.pi*(l + 1)*(l + 2)/((l - 1)*l*(2*l + 1))

    def equations(self, c):
        """(A + s^2 S) y = f for y = (chi of the core, chi of the envelope growing and falling, eta, x, m)."""
        a, l, r1, r2, g, k = self.a, self.l, self.r1, self.r2, self.g, 4*np.pi/(2*self.l + 1)
        own = lambda r, b: -k*b*b*min(r, b)**l/max(r, b)**(l + 1)            # potential of a shell at b with unit surface density  # noqa: E731
        phi = lambda r: np.array([0, 0, 0, own(r, a)*(r2 - r1), own(r, 1.)*r1, 0])                                    # noqa: E731
        core, env = np.array([a**l, 0, 0, 0, 0, 0]), np.array([0, a**l, a**(-l - 1.), 0, 0, 0])
        eta, x, m = np.eye(6)[3:]
        A = np.array([np.array([l*a**(l - 1), 0, 0, 0, 0, 0]) - eta + m/r2,
                      np.array([0, l*a**(l - 1), -(l + 1)*a**(-l - 2.), 0, 0, 0]) - eta + m/r1,
                      np.array([0, l, -(l + 1), 0, 0, 0]) - x,
                      (r2 - r1)*(phi(a) + g*eta),
                      c*r1*(phi(a) + g*eta) + (1 - c)*g*m,                   # c times the pressure that is missing at the boundary
                      phi(1.) + x]).astype(complex)
        S = np.array([0*x, 0*x, 0*x, r2*core - r1*env, c*r1*env, np.array([0, 1, 1, 0, 0, 0])])
        return A, S, np.array([0, 0, 0, (r2 - r1)*a**l, c*r1*a**l, 1.])

    def B(self, z, c):
        A, S, f = self.equations(c)
        y = np.linalg.solve(A - z*z*S, f)
        return self.N*(y[3]*(self.r2 - self.r1)*self.a**(self.l + 2) + y[4]*self.r1)

    def lines(self, c):
        """Frequencies for a constant c, and the strengths b in B = sum b/(w^2 - z^2) + rest."""
        A, S, f = self.equations(c)
        t = eig(A, S, right=False)
        w = np.sort_complex(np.sqrt(t[np.isfinite(t) & (np.abs(t) < 1e6) & (np.abs(t) > 1e-9)]))
        b = [np.mean([(v*v - (v*(1 + e))**2)*self.B(v*(1 + e), c) for e in (1e-5, -1e-5)]) for v in w]
        return w, np.array(b)

    def impedance(self, z):
        """F = c/(1 - c) for which z is a resonance."""
        d = [np.linalg.det(A - z*z*S) for A, S, _ in (self.equations(0.), self.equations(1.))]
        return -d[0]/d[1]


def relations(a, ratio, l=2):
    """Lines w and shares q of the slow star, their shifts W per unit of c, and what follows from them."""
    p = Layers(a, ratio, l)
    w, b = p.lines(0.)
    w, q, fast = w.real, (b/w**2).real/float(p.B(0., 0.).real), p.lines(1.)[0].real
    W = ((p.lines(1e-5)[0] - p.lines(-1e-5)[0]).real/2e-5)[:2]
    wg2 = float((1 + p.impedance(1e-3)).real*1e-6)
    level = Levels(w, W, wg2)
    z = np.array([.37 - .11j, 1.9 - .4j, 3.1 + .2j])
    return dict(a=a, ratio=ratio, l=l, lines=w, shares=q, W_over_w=W/w, wg=wg2**.5, rapid=fast[fast > 1e-3], rapid_from_three_numbers=level.rapid(), rapid_from_shares=float(np.sqrt(np.sum(q*w**2))),
                W_times_shares=float(W[0]/w[0]*q[0]/(W[1]/w[1]*q[1])), impedance_error=float(max(abs(level.inverse(v)*p.impedance(v) - 1) for v in z)))


def relativistic(a=.5, ratio=2.2, compactness=(.004, .008)):
    """The same star from the solver for relativistic stars, made of matter in which sound travels at the speed of light, extrapolated to no compactness."""
    rows = []
    for c in compactness:
        star = star_with(a, ratio - 1, c)
        z, share, W, wg2 = numbers(star)
        rows.append(np.concatenate([np.real(z)/c**1.5, share, np.real(W)/np.real(z), [np.sqrt(wg2)/c**1.5, np.max(strongest(star, 0)[0].real*(strongest(star, 0)[1] > .5))/c**1.5]]))
    return 2*rows[0] - rows[1], rows


if __name__ == "__main__":
    out = [relations(*x) for x in ((.5, 2.2, 2), (.7, 1.9, 2), (.35, 4., 2), (.6, 3., 3))]
    for r in out:
        print({k: (np.round(v, 6) if not isinstance(v, (int, str)) else v) for k, v in r.items()})
    r, (limit, rows) = out[0], relativistic()
    here = np.concatenate([r["lines"], r["shares"], r["W_over_w"], [r["wg"], r["rapid"][0]]])
    for name, x, y, z in zip(("line 1", "line 2", "share 1", "share 2", "W/w 1", "W/w 2", "w_g", "rapid line"), here, limit, rows[0]):
        print(f"{name:10s} two layers {x:.6f}   relativistic solver, M/R -> 0 {y:.6f}   (M/R = 0.004: {z:.6f})")
    save("layers", dict(relations=out, two_layers=here, relativistic_limit=limit))
