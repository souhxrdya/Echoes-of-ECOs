"""Two homogeneous layers that cannot be compressed, in Newtonian gravity: the simplest star with a density jump at which matter converts.  DERIVATION.md, section 4.  Units G = M = R = 1.

The flow in each layer has a potential, xi = grad chi, so six numbers describe an oscillation: chi of the core, two for chi of the envelope, the shifts eta of the boundary and x of the surface, and the converted mass m per area.
Every formula of ringing.py can be checked here, and here the two lines are all there is: the outer field alone gives the whole effect of any conversion law.

    python layers.py             the relations between lines, shares and shifts; the solver for relativistic stars against this model; section 1.4: bodies with two boundaries of different resistance against the limit (7)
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


class Several:
    """Any number of homogeneous layers (radii a, densities rho falling outwards, units free), every boundary with its own resistance.  Unknown: chi in every layer (growing, falling), the shifts of the boundaries and of the surface, the converted masses."""

    def __init__(self, a, rho, l=2):
        self.a, self.rho, self.l, n = np.array(a), np.array(rho), l, len(a)
        self.n, self.d = n, self.rho - np.append(self.rho[1:], 0)
        self.g = np.array([4*np.pi/3*np.sum(self.d*np.minimum(self.a, r)**3)/r**2 for r in self.a])

    def B(self, s, R):
        """Answer at the rate s, up to a constant factor, and the determinant.  R: s times the resistance of every boundary; 0: rapid, None: no conversion at all."""
        a, rho, l, n = self.a, self.rho, self.l, self.n
        M, q, k = np.zeros((4*n - 1,)*2, complex), np.zeros(4*n - 1, complex), 0
        shift, mass = 2*n + np.arange(n), 3*n + np.arange(n - 1)

        def chi(i, r, slope=False):
            v = np.zeros(4*n - 1, complex)
            v[2*i], v[2*i + 1] = (l*r**(l - 1), -(l + 1)*r**(-l - 2.)) if slope else (r**l, r**(-l - 1.))
            return v

        def pressure(i, j):                                                  # change of the pressure at the boundary j, seen from the layer i, moving along with it
            v, r = -rho[i]*s*s*chi(i, a[j]), a[j]
            v[shift] += rho[i]*4*np.pi/(2*l + 1)*self.d*a*a*np.minimum(a, r)**l/np.maximum(a, r)**(l + 1)
            v[shift[j]] -= rho[i]*self.g[j]
            return v, -rho[i]*r**l
        for j in range(n - 1):
            (x, qx), (y, qy) = pressure(j, j), pressure(j + 1, j)
            M[k], q[k], k = x - y, qx - qy, k + 1
            for i in (j, j + 1):                                             # the same mass leaves one layer and enters the other
                M[k] = -rho[i]*chi(i, a[j], True)
                M[k, shift[j]] += rho[i]
                M[k, mass[j]], k = -1, k + 1
            gain = 1/rho[j + 1] - 1/rho[j]
            M[k], q[k] = (0*x, 0) if R is None else (-gain*x, -gain*qx)
            M[k, mass[j]] += 1 if R is None else R[j]
            k += 1
        M[k], q[k] = pressure(n - 1, n - 1)
        M[k + 1] = -chi(n - 1, a[-1], True)
        M[k + 1, shift[-1]] += 1
        M[k + 2, 1] = 1                                                      # regular at the centre
        size = np.abs(M).max(1)
        y = np.linalg.solve(M/size[:, None], q/size)
        return complex(np.sum(self.d*y[shift]*a**(l + 2.))), np.linalg.slogdet(M/size[:, None])[0].real


def two_boundaries(bodies, seed=3):
    """Largest |z|^2/(Re z + Y Im z), z = (B - B_rapid)/(B_slow - B_rapid) at frequencies up to the lowest slow line, for constant resistances (Y = 0) and for diffusion (Y = 1); and the largest Im z of the first kind."""
    rng, cases, most, ratio = np.random.default_rng(seed), 0, 0., {"constant": 0., "diffusion": 0.}
    while cases < 96*bodies:
        l, a, rho = int(rng.integers(2, 5)), [*np.sort(rng.uniform(.25, .92, 2)), 1.], np.sort(rng.uniform(.3, 4, 3))[::-1]
        if a[1] - a[0] < .06 or min(rho[0]/rho[1], rho[1]/rho[2]) < 1.05:
            continue
        p, w = Several(a, rho, l), np.linspace(.02, 6, 500)
        sign = np.array([p.B(-1j*x, None)[1] for x in w])
        first = w[1:][sign[1:]*sign[:-1] < 0]
        if not len(first):
            continue
        for x in (first[0] - w[1] + w[0])*rng.uniform(.05, .98, 4):
            slow, rapid = p.B(-1j*x, None)[0], p.B(-1j*x, (0., 0.))[0]
            for kind, phase, Y in (("constant", -1j, 0.), ("diffusion", np.sqrt(-1j), 1.)):
                for R in 10**rng.uniform(-3, 3, (12, 2)):
                    z = (p.B(-1j*x, phase*R)[0] - rapid)/(slow - rapid)
                    ratio[kind], cases = max(ratio[kind], abs(z)**2/(z.real + Y*z.imag)), cases + 1
                    most = max(most, z.imag) if kind == "constant" else most
    return dict(bodies=bodies, cases=cases, largest_ratio=ratio, largest_imaginary_part=most)


if __name__ == "__main__":
    out = [relations(*x) for x in ((.5, 2.2, 2), (.7, 1.9, 2), (.35, 4., 2), (.6, 3., 3))]
    for r in out:
        print({k: (np.round(v, 6) if not isinstance(v, (int, str)) else v) for k, v in r.items()})
    r, (limit, rows) = out[0], relativistic()
    here = np.concatenate([r["lines"], r["shares"], r["W_over_w"], [r["wg"], r["rapid"][0]]])
    for name, x, y, z in zip(("line 1", "line 2", "share 1", "share 2", "W/w 1", "W/w 2", "w_g", "rapid line"), here, limit, rows[0]):
        print(f"{name:10s} two layers {x:.6f}   relativistic solver, M/R -> 0 {y:.6f}   (M/R = 0.004: {z:.6f})")
    two = two_boundaries(75)
    print(f"two boundaries, {two['cases']} cases in {two['bodies']} bodies up to the lowest slow line: |z|^2/(Re z + Y Im z) at most 1 + {max(two['largest_ratio'].values()) - 1:.1g}, largest Im z for constant resistances {two['largest_imaginary_part']:.4f}")
    save("layers", dict(relations=out, two_layers=here, relativistic_limit=limit, two_boundaries=two))
