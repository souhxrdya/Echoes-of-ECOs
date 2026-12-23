"""Axial waves followed in the time domain to future null infinity.  M = 1 (or flat space, mass = 0).

Slices t = tau + h(x): h = 0 where the object and the initial data are, h' -> 1 outside, h' -> -1 towards a horizon or the
far side of a wormhole.  With the compactified coordinate rho, G = d rho/dx, H = h', |H| = 1 - G and P = d Psi/d tau,

    (2 - G) P_tau = (G Psi_rho - H P)_rho - H P_rho - W Psi ,      W = V/G .

Outgoing waves keep unit speed and their wavelength, and u = t - x = tau - rho, so the value at the last point is the
radiation field at retarded time tau - S.  On continuous spectral elements the weak form is

    M P' = -K Psi + (Q - C) P ,     M, K symmetric,  Q antisymmetric,  C >= 0 at the two ends,

so the energy (P.M.P + Psi.K.Psi)/2 can only decrease.  No condition is imposed at null infinity.  Time steps use the
L-stable rational approximation of the exponential of order 2 s - 1.
"""
import numpy as np
from mpmath import mp, mpf
from scipy.linalg import lapack
from scipy.sparse import csr_matrix
from scipy.special import lambertw


def radius(x, mass=1):
    """r and f = 1 - 2 mass/r at the tortoise coordinate x."""
    x = np.asarray(x, float)
    if mass == 0:
        return x, np.ones_like(x)
    w = lambertw(np.exp(x/2 - 1)).real
    return 2*(1 + w), w/(1 + w)


class Problem:
    """Object on the left, future null infinity on the right.

    obj: ("BH",) ("GS", compactness) ("WH", r0) ("WALL", x_w, zeta) ("ROBIN", x_w, mu, zeta); ("NONE",) is flat space with
    a regular origin.  Slices bend outside x_out and, for a horizon or a far side, inside x_in (the distance beyond the throat
    for a wormhole).  ``size``: element length; ``far``: radius up to which the elements near null infinity are refined.
    """

    def __init__(self, obj, x_out, x_in=2., size=2., degree=16, far=1e4, l=2, beta=-3, mass=1, record=()):
        self.obj, self.degree, self.lam, self.beta, self.mass = obj, degree, l*(l + 1), beta, mass
        self.pieces, self.point = [], None                                  # (element edges, coefficient function)
        self.damping = [None, 1.]                                           # C at the left end (None: value fixed to zero)
        self.robin = 0.
        kind = obj[0]
        if kind == "BH":
            r, f = map(float, radius(x_in))
            edges = np.linspace(x_in - r, x_in, max(2, int(np.ceil(r/size))) + 1)
            self.pieces.append((edges, lambda q: self._horizon(q, x_in, r, f)))
            start, self.damping[0] = x_in, 1.
        elif kind == "WH":
            r0 = obj[1]
            start = r0 + 2*np.log(r0/2 - 1)
            bend = start + x_in
            if radius(bend)[0]**2/radius(bend)[1] > 40:                     # deep throat: bend only outside r = 3 (see _outside)
                bend = 1.62 + x_in/2
            far_side = [(2*start - e[::-1], (lambda c: lambda q: _mirror(c(2*start - q)))(c))
                        for e, c in self._outside(start, bend, size, far)]
            self.pieces += far_side[::-1]
            self.point, self.damping[0] = -2*(r0 - 2)/r0**2, 1.
        elif kind == "GS":
            a = 1/obj[1]
            k = np.sqrt(2/a**3)
            depth, start = np.arctanh(k*a)/k, a + 2*np.log(a/2 - 1)
            self.pieces.append((np.linspace(start - depth, start, int(np.ceil(depth/min(size, 1.))) + 1),
                                lambda q: (np.ones_like(q), np.zeros_like(q), self.lam*k**2/np.sinh(k*(q - start + depth))**2)))
        elif kind == "NONE":
            start = 0.
        else:
            start = obj[1]
            self.damping[0] = None if obj[-1] is None else 1/obj[-1]
            self.robin = obj[2] if kind == "ROBIN" else 0.
        self.flat = (2*start - bend if kind == "WH" else start, x_out)         # where the slices are t = const
        self.joint = sum(len(e) - 1 for e, _ in self.pieces)                # elements left of the common exterior
        self.pieces += self._outside(start, x_out, size, far)
        self._assemble(record)

    # ------------------------------------------------------------------------------------------------ slices
    def _outside(self, start, x_out, size, far):
        r, f = map(float, radius(x_out, self.mass))
        k = r*r/f                                                           # rho = S - k/r beyond x_out
        if self.mass and r < 3 and k/27 > 1.5:                              # largest G; the slices are spacelike for 0 < G < 2
            raise ValueError("the slices must bend further out")
        self.scri = x_out + r/f
        d = [r/f]
        while d[-1] > 2.5*size:
            d.append(d[-1] - size)
        while d[-1] > k/far:
            d.append(d[-1]/2)

        def layer(q, scri=self.scri):
            y = (scri - q)/k
            g = k*y*y*(1 - 2*self.mass*y)
            return g, 1 - g, (self.lam + 2*self.mass*self.beta*y)/k

        def plain(q):
            r, f = radius(q, self.mass)
            return np.ones_like(q), np.zeros_like(q), f*(self.lam/r**2 + 2*self.mass*self.beta/r**3)
        return [(np.linspace(start, x_out, max(1, int(np.ceil((x_out - start)/size))) + 1), plain),
                (self.scri - np.array(d + [0.]), layer)]

    def _horizon(self, q, x_in, r_in, f_in):
        r = r_in + f_in*(q - x_in)
        g = (1 - 2/r)/f_in
        return g, g - 1, f_in*(self.lam/r**2 + 2*self.beta/r**3)

    # ------------------------------------------------------------------------------------------------ matrices
    def _assemble(self, record):
        p = self.degree
        nodes = np.concatenate([[-1.], np.polynomial.legendre.Legendre.basis(p).deriv().roots(), [1.]])
        points, weights = np.polynomial.legendre.leggauss(p + 8)
        self.nodes, self.bary = nodes, 1/np.array([np.prod(4/2*(t - np.delete(nodes, i))) for i, t in enumerate(nodes)])
        val = self._basis(points)
        diff = (self.bary[None, :]/self.bary[:, None])
        with np.errstate(divide="ignore"):
            diff = diff/(nodes[:, None] - nodes[None, :])
        np.fill_diagonal(diff, 0)
        np.fill_diagonal(diff, -diff.sum(1))
        der = val @ diff
        edges = np.concatenate([self.pieces[0][0][:1]] + [e[1:] for e, _ in self.pieces])
        coef = [c for e, c in self.pieces for _ in e[1:]]
        self.edges, n = edges, len(coef)*p + 1
        rows, cols, m, k, q_ = [], [], [], [], []
        self.x = np.empty(n)
        for i, c in enumerate(coef):
            a, b = edges[i], edges[i+1]
            j, half = np.arange(p + 1) + i*p, (b - a)/2
            self.x[j] = (a + b)/2 + half*nodes
            g, h, w = c((a + b)/2 + half*points)
            ij = np.meshgrid(j, j, indexing="ij")
            rows.append(ij[0].ravel()), cols.append(ij[1].ravel())
            m.append(((val.T*(weights*half*(2 - g))) @ val).ravel())
            k.append(((der.T*(weights*g/half)) @ der + (val.T*(weights*half*w)) @ val).ravel())
            s = (der.T*(weights*h)) @ val
            q_.append((s - s.T).ravel())
        make = lambda v: csr_matrix((np.concatenate(v), (np.concatenate(rows), np.concatenate(cols))), (n, n)).tolil()
        m, k, d = make(m), make(k), make(q_)
        if self.point is not None:
            k[self.joint*p, self.joint*p] += self.point
        d[n-1, n-1] -= self.damping[1]
        self.first = 0
        if self.damping[0] is None:
            self.first = 1
        else:
            d[0, 0] -= self.damping[0]
            k[0, 0] += self.robin
        i = self.first
        self.M, self.K, self.D = (t.tocsr()[i:, i:] for t in (m, k, d))
        self.x, self.n = self.x[i:], n - i
        self.probe = np.array([self._weights_at(x) for x in record]).reshape(len(record), self.n)

    def _basis(self, t):
        t = np.atleast_1d(t)
        d = t[:, None] - self.nodes[None, :]
        hit = np.abs(d) < 1e-14
        c = self.bary/np.where(hit, 1, d)
        c = c/c.sum(1)[:, None]
        return np.where(hit.any(1)[:, None], hit, c)

    def _weights_at(self, x):
        i = min(np.searchsorted(self.edges, x) - 1, len(self.edges) - 2)
        a, b = self.edges[i], self.edges[i+1]
        w = np.zeros(self.n + self.first)
        w[i*self.degree + np.arange(self.degree + 1)] = self._basis((2*x - a - b)/(b - a))[0]
        return w[self.first:]

    # ------------------------------------------------------------------------------------------------ evolution
    def run(self, data, stages, order=6):
        """Evolve Psi = g, d Psi/dt = pi for every pair (g, pi) of functions of x in ``data``, which must be negligible where the
        slices bend.  stages: (number of steps, dt), ...

        Returns retarded time u and arrays whose last axis is the data set: Psi at null infinity, Psi at the recorded points
        (time, point, set), the energy radiated and the energy absorbed up to each time, and the energy at each stage end.
        """
        flat = (self.x >= self.flat[0]) & (self.x <= self.flat[1])
        y, v = (np.column_stack([np.where(flat, d[i](self.x), 0.) for d in data]) for i in (0, 1))
        inner = self.damping[0] if self.damping[0] else 0.
        out, rec, flux, tau, energy = [y[-1]], [self.probe @ y], [(v[-1]**2, inner*v[0]**2)], [0.], [self.energy(y, v)]
        for steps, dt in stages:
            solver = [(dt/z, c, self._factor(dt/z)) for z, c in factors(order)]
            for _ in range(steps):
                for q, c, lu in solver:                                     # y += 2 Re c (1 - dt L/z)^-1 dt L y
                    ry, rv = dt*v, dt*(self.D @ v - self.K @ y)
                    w = lapack.zgbtrs(lu[0], self.degree, self.degree, rv - q*(self.K @ ry), lu[1])[0]
                    y = y + 2*(c*(ry + q*w)).real
                    v = v + 2*(c*w).real
                tau.append(tau[-1] + dt)
                out.append(y[-1]), rec.append(self.probe @ y), flux.append((v[-1]**2, inner*v[0]**2))
            energy.append(self.energy(y, v))
        return np.array(tau) - self.scri, np.array(out), np.array(rec), np.array(flux), np.array(energy)

    def energy(self, y, v):
        return 0.5*np.sum(v*(self.M @ v) + y*(self.K @ y), axis=0)

    def _factor(self, q):
        a = (self.M - q*self.D + q*q*self.K).tocoo()
        p = self.degree
        ab = np.zeros((3*p + 1, self.n), complex)
        ab[2*p + a.row - a.col, a.col] = a.data
        lu, piv, info = lapack.zgbtrf(ab, p, p)
        if info:
            raise ArithmeticError("singular step matrix")
        return lu, piv


def _mirror(c):
    return c[0], -c[1], c[2]


_FACTORS = {}


def factors(s):
    """The [s-1/s] approximant of exp(z), s even, as a product of 1 + 2 Re[c z/(1 - z/b)]: poles b and coefficients c.

    Written as increments the factors have coefficients of order one and lose nothing when the field changes slowly.
    """
    if s not in _FACTORS:
        with mp.workdps(40):
            f = mp.factorial
            den = [f(2*s - 1 - j)*f(s)/(f(2*s - 1)*f(j)*f(s - j))*(-1)**j for j in range(s + 1)]
            num = [f(2*s - 1 - j)*f(s - 1)/(f(2*s - 1)*f(j)*f(s - 1 - j)) for j in range(s)]
            upper = lambda c: sorted((z for z in mp.polyroots(c[::-1], maxsteps=500, extraprec=200)
                                      if mp.im(z) > -mpf(10)**-20), key=mp.im)
            out = []
            for b, a in zip(upper(den), upper(num)):                        # the first zero is real, the others are pairs
                single = abs(mp.im(a)) < mpf(10)**-20
                e = (-1/a if single else -2*mp.re(1/a)) + 2*mp.re(1/b)
                k = (0 if single else 1/abs(a)**2) - 1/abs(b)**2
                out.append((complex(b), complex(e/2, (e*mp.re(b) + k*abs(b)**2)/(2*mp.im(b)))))
            _FACTORS[s] = out
    return _FACTORS[s]
