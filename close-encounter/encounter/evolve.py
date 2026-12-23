"""Encounters in the time domain: a small body as source, its waves followed to future null infinity.

Slices, spectral elements and the rational exponential are those of radiative-response/radiation/evolve.py, imported and not changed.
New here: the Zerilli potential, the shell of a gravastar for polar waves, and the source.  The body is spread over a Gaussian of width
sigma in x and switched on and off smoothly while it is far away,

    S = w(t) [a g(x - x_p) - b g'(x - x_p)] exp(-i m phi) - d/dt [w(t) c g(x - x_p) exp(-i m phi)] ,

which is as good a source as any for a linear equation.  ``windowed`` gives the same source in the frequency domain, so that both
calculations can be compared without any allowance for the window or the width.
"""
import numpy as np
from mpmath import mp, mpf
from scipy.integrate import solve_ivp
from scipy.linalg import lapack
from scipy.sparse import lil_matrix

from .objects import shell                                                   # noqa: F401  (also puts radiative-response on the path)
from .orbit import panels, strength
from .radial import potential, tortoise
from radiation.evolve import Problem, factors, radius                        # noqa: E402

STAGES = 6


def _radau(s):
    """Radau IIA: nodes, eigenvalues with positive imaginary part, and what multiplies the sources and the old field."""
    with mp.workdps(40):
        p = [mpf(1)]                                                        # d^(s-1)/dx^(s-1) of x^(s-1) (x-1)^s
        for k in range(s):
            p = [(p[i-1] if i else 0) - (p[i] if i < len(p) else 0) for i in range(len(p) + 1)]
        p = [mpf(0)]*(s - 1) + p
        for k in range(s - 1):
            p = [i*c for i, c in enumerate(p)][1:]
        c = sorted(mp.re(z) for z in mp.polyroots(p[::-1], maxsteps=500, extraprec=200))
        v = mp.matrix(s, s)
        q = mp.matrix(s, s)
        for i in range(s):
            for j in range(s):
                v[i, j], q[i, j] = c[i]**j, c[i]**(j + 1)/(j + 1)
        a = q*mp.inverse(v)
        val, vec = mp.eig(a)
        inv = mp.inverse(vec)
        keep = [k for k in range(s) if mp.im(val[k]) > 0]
        old = [mp.fsum(inv[k, j] for j in range(s)) for k in keep]
        return (np.array([float(z) for z in c]), np.array([complex(val[k]) for k in keep]),
                np.array([[complex(inv[k, j]*vec[s-1, k]) for j in range(s)] for k in keep]),
                np.array([complex(o*vec[s-1, k]) for o, k in zip(old, keep)]))


NODES, POLES, FORCE, OLD = _radau(STAGES)


def window(t, full, end):
    """1 for |t| < full, 0 for |t| > end, smooth to all orders; and its derivative."""
    y = np.clip((np.abs(t) - full)/(end - full), 1e-9, 1 - 1e-9)
    z = np.clip(1/(1 - y) - 1/y, -500, 500)
    w = 1/(1 + np.exp(z))
    inside = (np.abs(t) > full) & (np.abs(t) < end)
    slope = np.where(inside, -w*(1 - w)*(1/(1 - y)**2 + 1/y**2)/(end - full)*np.sign(t), 0.)
    return np.where(np.abs(t) <= full, 1., np.where(np.abs(t) >= end, 0., w)), slope


class Body:
    """A body of unit mass on an unbound orbit.  It acts fully inside r = near and not at all outside r = far."""

    def __init__(self, orbit, l, m, near=28., far=45., sigma=0.25):
        self.orbit, self.l, self.m, self.far, self.sigma = orbit, l, m, far, sigma
        self.parity = "axial" if (l + m) % 2 else "polar"
        e2, l2 = orbit.energy**2, orbit.momentum**2

        def force(r):
            f, g = 1 - 2/r, 2/r**2
            u2, du2 = e2 - f*(1 + l2/r**2), -g*(1 + l2/r**2) + 2*f*l2/r**3
            return (f*g*u2 + f*f*du2/2)/e2
        self.force = force
        passing = [lambda t, y, r=r: y[0] - r for r in (near, far)]
        passing[1].terminal = True
        path = solve_ivp(lambda t, y: [y[1], force(y[0]), (1 - 2/y[0])*orbit.momentum/(orbit.energy*y[0]**2)], (0, 1e5),
                         [orbit.periastron, 0., 0.], method="DOP853", rtol=1e-13, atol=1e-13, dense_output=True, events=passing)
        self.path, self.full, self.end = path.sol, float(path.t_events[0][0]), float(path.t_events[1][0])

    def at(self, t):
        """r, dr/dt, phi."""
        r, v, phi = self.path(np.abs(t))
        return r, v*np.sign(t), phi*np.sign(t)

    def spread(self, t):
        """x_p and the factors of g(x - x_p) and g'(x - x_p)."""
        r, v, phi = self.at(t)
        a, b, c = strength(self.orbit, self.l, self.m, r, v)
        w, dw = window(t, self.full, self.end)
        f = 1 - 2/r
        e = np.exp(-1j*self.m*phi)
        first, second = w*a, w*(c*v/f - b)
        if self.parity == "axial":                                          # c = constant dr/dt/(r - 2)
            turn = f*self.orbit.momentum/(self.orbit.energy*r**2)
            k = c*(r - 2)/np.where(v == 0, 1, v) if np.all(v != 0) else strength(self.orbit, self.l, self.m, r, 1.)[2]*(r - 2)
            rate = k*(self.force(r)/(r - 2) - v*v/(r - 2)**2)
            first = first - dw*c - w*(rate - 1j*self.m*turn*c)
        return tortoise(r), first*e, second*e

    def windowed(self, waves, static=None):
        """Z_out and Z_in of this source at the frequency of ``waves``; with static = (D, dD/dx) as functions of r instead
        the integrals int int D S and int int t D S."""
        n = int(np.ceil(2*self.end/4))
        t, h = panels(np.linspace(-self.end, self.end, n + 1)*(1 - 1e-15))
        r, v, phi = self.at(t.ravel())
        dt = (h[:, None]*np.polynomial.legendre.leggauss(t.shape[1])[1]).ravel()
        t = t.ravel()
        a, b, c = strength(self.orbit, self.l, self.m, r, v)
        weight = window(t, self.full, self.end)[0]*np.exp(-1j*self.m*phi)*dt
        z, g = np.polynomial.hermite_e.hermegauss(16)
        near = radius((tortoise(r)[:, None] + self.sigma*z).ravel())[0]

        def smooth(pair):
            return [q.reshape(len(r), 16) @ g/np.sqrt(2*np.pi) for q in pair]
        if static is not None:
            u, du = smooth(static(near))
            return np.sum(weight*(a*u + b*du)), np.sum(weight*(t*(a*u + b*du) + c*u))
        w, phase = waves.w, weight*np.exp(1j*waves.w*t)
        out = []
        for part in (waves.out, waves.inn):
            u, du = smooth(part(near, self.parity))
            out.append(np.sum(phase*((a + 1j*w*c)*u + b*du)))
        return np.array(out)


class Evolution(Problem):
    """One object and one parity; the slices are t = const as far as the body acts."""

    def __init__(self, obj, parity="axial", l=2, reach=56., record=(), **options):
        self.parity, self.ell = parity, l
        if parity == "polar" and obj[0] == "WH":
            raise NotImplementedError("polar waves of a wormhole depend on the matter at its throat")
        super().__init__(obj[:2] if obj[0] == "GS" else obj, reach, l=l, record=record, **options)
        self.object = obj
        if parity == "polar" and obj[0] == "GS":
            self._split()

    # ------------------------------------------------------------------------------------------------ polar waves
    def _polar(self, r):
        """V/f of polar waves."""
        n = self.lam/2 - 1
        return 2*(n*n*(n + 1)*r**3 + 3*n*n*r*r + 9*n*r + 9)/(r**3*(n*r + 3)**2)

    def _outside(self, start, x_out, size, far):
        (inner_edges, plain), (outer_edges, layer) = super()._outside(start, x_out, size, far)
        if self.parity == "axial":
            return [(inner_edges, plain), (outer_edges, layer)]
        r, f = map(float, radius(x_out))
        k, scri, n = r*r/f, self.scri, self.lam/2 - 1

        def polar_plain(q):
            r, f = radius(q)
            return np.ones_like(q), np.zeros_like(q), f*self._polar(r)

        def polar_layer(q):
            y = (scri - q)/k
            g = k*y*y*(1 - 2*y)
            return g, 1 - g, 2*(n*n*(n + 1) + 3*n*n*y + 9*n*y*y + 9*y**3)/((n + 3*y)**2*k)
        return [(inner_edges, polar_plain), (outer_edges, polar_layer)]

    def _horizon(self, q, x_in, r_in, f_in):
        g, h, w = super()._horizon(q, x_in, r_in, f_in)
        return (g, h, w) if self.parity == "axial" else (g, h, f_in*self._polar(r_in + f_in*(q - x_in)))

    def _split(self):
        """Two values of Psi at the shell, coupled by its mass and spring."""
        p, j = self.degree, self.joint*self.degree - self.first
        a, b = self.edges[self.joint-1], self.edges[self.joint]
        points, weights = np.polynomial.legendre.leggauss(p + 8)
        t = np.append(self.nodes[:-1], 1.)
        last = np.array([np.prod((x - t[:-1])/(1 - t[:-1])) for x in points])
        slope = np.array([last[i]*np.sum(1/(x - t[:-1])) for i, x in enumerate(points)])
        _, _, w = self.pieces[0][1]((a + b)/2 + (b - a)/2*points)
        left = {"M": np.sum(weights*last**2)*(b - a)/2, "K": np.sum(weights*slope**2)*2/(b - a) + np.sum(weights*w*last**2)*(b - a)/2, "D": 0.}
        within, without, mass, spring = shell(self.object, self.ell)
        extra = {"M": (mass, mass, mass), "K": (mass*spring + within, mass*spring - without, mass*spring), "D": (0., 0., 0.)}
        n = self.n + 1
        for name in "MKD":
            old = getattr(self, name).tocoo()
            new = lil_matrix((n, n))
            up = lambda i, other: i + ((i > j) | ((i == j) & (other > j)))  # noqa: E731   the right half moves up by one
            row, col = up(old.row, old.col), up(old.col, old.row)
            keep = ~((old.row == j) & (old.col == j))
            for r, c, v in zip(row[keep], col[keep], old.data[keep]):
                new[r, c] += v
            whole = getattr(self, name)[j, j]
            new[j, j] = left[name] + extra[name][0]
            new[j+1, j+1] = whole - left[name] + extra[name][1]
            new[j, j+1] = new[j+1, j] = -extra[name][2]
            setattr(self, name, new.tocsr())
        probe = np.zeros((len(self.probe), n))
        probe[:, :j], probe[:, j+1:] = self.probe[:, :j], self.probe[:, j:]
        self.probe, self.n = probe, n                                       # recorded points lie outside the shell
        self.x = np.insert(self.x, j, self.x[j])
        self.shifted = 1

    # ------------------------------------------------------------------------------------------------ source
    def _loads(self, body, t):
        """int phi_i S(t, x) dx at the times t: first node and an array (time, node)."""
        x, first, second = body.spread(t)
        reach, p, s = 8.5*body.sigma, self.degree, body.sigma
        lo = max(np.searchsorted(self.edges, x.min() - reach) - 1, self.joint)
        hi = min(np.searchsorted(self.edges, x.max() + reach), len(self.edges) - 1)
        if self.edges[hi] > self.flat[1] + 1e-9:
            raise ValueError("the body acts where the slices bend")
        a, b = self.edges[lo:hi], self.edges[lo+1:hi+1]
        q = (a + b)[:, None]/2 + (b - a)[:, None]/2*self._points
        z = (q[None] - x[:, None, None])/s
        g = np.exp(-z*z/2)/(np.sqrt(2*np.pi)*s)
        values = (first[:, None, None] - second[:, None, None]*z/s)*g*(b - a)[:, None]/2*self._weights
        part = values @ self._values                                       # (time, element, node of the element)
        out = np.zeros((len(t), (hi - lo)*p + 1), complex)
        for e in range(hi - lo):
            out[:, e*p:e*p+p+1] += part[:, e]
        n = lo*p - self.first + getattr(self, "shifted", 0)
        return (n, out) if n >= 0 else (0, out[:, -n:])                     # a wall with Psi = 0 has no node of its own

    def drive(self, bodies, dt=0.25, stages=()):
        """Zero field before the first body acts; steps dt while they act, then stages (number of steps, dt).

        Returns retarded time, the complex field at null infinity (time, body), at the recorded points (time, point, body), and
        for a horizon the field there."""
        end = max(b.end for b in bodies)
        self._points, self._weights = np.polynomial.legendre.leggauss(self.degree + 8)
        self._values = self._basis(self._points)
        steps = int(np.ceil(2*end/dt - 1e-9))
        dt, k = 2*end/steps, len(bodies)
        y, v = np.zeros((self.n, 2*k)), np.zeros((self.n, 2*k))
        tau, out, rec, left = [-end], [y[-1]], [self.probe @ y], [y[0]]
        solver = [self._factor(dt*z) for z in POLES]
        for i in range(steps):
            force = np.zeros((STAGES, self.n, 2*k))
            for j, body in enumerate(bodies):
                times = -end + dt*(i + NODES)
                if times[0] >= body.end or times[-1] <= -body.end:
                    continue
                n, f = self._loads(body, np.clip(times, -body.end, body.end))
                force[:, n:n+f.shape[1], 2*j], force[:, n:n+f.shape[1], 2*j+1] = f.real, f.imag
            rate = self.D @ v - self.K @ y
            dy, dv = np.zeros_like(y), np.zeros_like(v)
            for z, weights, old, lu in zip(POLES, FORCE, OLD, solver):
                q = dt*z
                ry = q*old*v
                w = lapack.zgbtrs(lu[0], self.degree, self.degree,
                                  q*(old*rate + np.tensordot(weights, force, 1)) - q*(self.K @ ry), lu[1])[0]
                dy += 2*(ry + q*w).real
                dv += 2*w.real
            y, v = y + dy, v + dv
            tau.append(tau[-1] + dt), out.append(y[-1]), rec.append(self.probe @ y), left.append(y[0])
        for steps, step in stages:
            solver = [(step/z, c, self._factor(step/z)) for z, c in factors(STAGES)]
            for _ in range(steps):
                for q, c, lu in solver:
                    ry, rv = step*v, step*(self.D @ v - self.K @ y)
                    w = lapack.zgbtrs(lu[0], self.degree, self.degree, rv - q*(self.K @ ry), lu[1])[0]
                    y = y + 2*(c*(ry + q*w)).real
                    v = v + 2*(c*w).real
                tau.append(tau[-1] + step), out.append(y[-1]), rec.append(self.probe @ y), left.append(y[0])
        pair = lambda z: np.array(z)[..., ::2] + 1j*np.array(z)[..., 1::2]   # noqa: E731
        return np.array(tau) - self.scri, pair(out), pair(rec), pair(left)
