"""Response of a perfect-fluid star at its surface: lambda(t) = d ln Psi/dx for the solution regular at the centre, t = s^2 = -w^2.

Polar waves: Psi is the Zerilli-Moncrief function.  Unknowns H1, K, W, V of Lindblom and Detweiler (1983) and Detweiler and Lindblom (1985); for barotropic matter the
flow is irrotational, which gives V' without dividing by w, so the equations stay regular in the static limit.  Axial waves: the matter does not move.
Everything is linear in t: collocation on several domains gives one matrix A + t B per star.  Units: mass of the star 1.
"""
from functools import cached_property

import numpy as np
from numpy.polynomial import chebyshev
from scipy.linalg import eig


def nodes(n):
    """n + 1 Chebyshev points on [0, 1] and the matrix that differentiates."""
    k = np.arange(n + 1)
    x = np.cos(np.pi*k/n)[::-1]
    c = np.where((k == 0) | (k == n), 2., 1.)*(-1.)**k
    d = np.outer(c, 1/c)/(x[:, None] - x[None, :] + np.eye(n + 1))
    return (x + 1)/2, 2*(d - np.diag(d.sum(1)))


def over(a, r, centre=0.):
    """a/r with its value at r = 0."""
    return np.where(r > 0, a/np.where(r > 0, r, 1.), centre)


class Interior:
    """(A + t B) y = 0 with one free row; psi, dpsi: rows that give Psi and Psi_x (constant part, part times t) from the last unknowns."""

    def solve(self, t):
        """All fields for Psi + i (R/3) Psi_x = 1 at the surface, and Psi, Psi_x there."""
        k = len(self.psi)
        M = (self.A + t*self.B).astype(complex)
        dpsi = self.dpsi[0] + t*self.dpsi[1]
        M[self.free] = 0.
        M[self.free, -k:] = self.psi + 1j*self.R/3*dpsi
        e = np.zeros(len(M), complex)
        e[self.free] = 1.
        size = np.max(np.abs(M), 0)
        y = np.linalg.solve(M/size, e)/size
        return y, self.psi @ y[-k:], dpsi @ y[-k:]

    def __call__(self, t):
        _, u, du = self.solve(t)
        return du/u

    def levels(self, top):
        """Levels t with |t| < top, where Psi = 0 at the surface, and their strengths g: lambda = ... - g/(t - t_n) near each.  From one eigenvalue problem."""
        A, B, n = self.A.copy(), self.B.copy(), len(self.psi)
        A[self.free], B[self.free] = 0., 0.
        A[self.free, -n:] = self.psi                                        # Psi = 1 at the surface: the solution has poles at the levels
        size = np.max(np.abs(A), 0)
        first = np.linalg.solve(A/size, np.column_stack([B/size, np.eye(len(A))[:, self.free]]))
        c, left, S = eig(first[:, :-1], left=True, right=True)
        pick = np.abs(c) > 1/top
        part = (left.conj().T @ first[:, -1])[pick]/np.sum(left.conj()*S, 0)[pick]             # share of each eigenvector in the solution
        c, S = c[pick], S[-n:, pick]/size[-n:, None]
        t = -1/c
        g = -(self.dpsi[0] @ S + t*(self.dpsi[1] @ S))*part/c
        k = np.argsort(np.abs(t))
        return t[k], g[k]


class Polar(Interior):
    def __init__(self, star, l=2, n=24, cuts=(.35, .75, .95)):
        """cuts: domain boundaries as fractions of the radius, in addition to those of the matter.  In the last domain R - r = u^2 if the sound speed vanishes at R."""
        self.star, self.l, self.n = star, l, n
        self.R = a = 1/star.c
        ends = [0.]
        for e in sorted([c*a for c in cuts] + [x/star.mass for x in star.marks]):
            if e - ends[-1] > 1e-4*a and a - e > 1e-4*a:                     # no domain thinner than this
                ends.append(e)
        ends.append(a)
        self.x, self.d = nodes(n)
        self.pieces, r = [], []                                             # (matrix d/dq, dr/dq) of each domain
        for i, (p, q) in enumerate(zip(ends[:-1], ends[1:])):
            if i == len(ends) - 2 and star.matter.soft:
                u = 1 - self.x
                r.append(q - (q - p)*u**2), self.pieces.append((-self.d, -2*(q - p)*u))
            else:
                r.append(p + (q - p)*self.x), self.pieces.append((self.d, np.full(n + 1, q - p)))
        self.r = r = np.concatenate(r)
        once, back = np.unique(r, return_inverse=True)
        h, m = star.profile(once*star.mass)
        self.h, self.m = h[back], m[back]/star.mass
        parts = [star.law(star.mass*(p + q)/2)(self.h[i*(n + 1):(i + 1)*(n + 1)]) for i, (p, q) in enumerate(zip(ends[:-1], ends[1:]))]
        p, rho, self.cs2 = (np.concatenate(v) for v in zip(*parts))
        self.p, self.rho = p*star.mass**2, rho*star.mass**2
        self._matrices()

    def _matrices(self):
        l, r, m, p, rho, N, n1 = self.l, self.r, self.m, self.p, self.rho, len(self.r), self.n + 1
        nn, w = (l - 1)*(l + 2)/2, rho + p
        mr, gr = over(m, r), over(m + 4*np.pi*r**3*p, r)
        el, enu = 1/(1 - 2*mr), (1 - 2/self.R)*np.exp(-2*self.h)            # e^lambda, e^nu
        nu1 = np.where(r > 0, 2*el*over(gr, r)*over(1., r), 8*np.pi/3*(rho + 3*p))              # nu'/r
        half = np.sqrt(el)
        H, K, W, V = range(4)
        # H0 = (c0 + t c1) . (H1, K, W, V) from the algebraic relation divided by r
        den = 3*mr + nn + 4*np.pi*r*r*(p - w)
        c0 = np.array([-l*(l + 1)*gr/2, nn - el*gr*(3*mr - 1 + 4*np.pi*r*r*p), 4*np.pi*r*r*w*nu1/half, 0*r])/den
        c1 = np.array([-r*r/(el*enu), r*r/enu, 0*r, -8*np.pi*r*r*w/enu])/den
        # r y' = (P + t Q) y; in the equation of W the part with 1/c_s^2 is r^2 e^(lambda/2) (X0 + t X1)/c_s^2
        P, Q = np.zeros((4, 4, N)), np.zeros((4, 4, N))
        P[H], Q[H] = el*c0, el*c1
        P[H, H] -= l + 1 + 2*mr*el + 4*np.pi*r*r*el*(p - rho)
        P[H, K] += el
        P[H, V] -= 16*np.pi*w*el
        P[K], Q[K] = c0, c1
        P[K, H] += l*(l + 1)/2
        P[K, K] -= l + 1 - r*r*nu1/2
        P[K, W] -= 8*np.pi*w*half
        P[W], Q[W] = r*r*half*c0/2, r*r*half*c1/2
        P[W, W] -= l + 1
        P[W, V] -= l*(l + 1)*half
        P[W, K] += r*r*half
        P[V, V] += r*r*nu1 - l
        P[V, H] += r*r
        P[V, W] -= half
        X0, X1 = c0/2, c1/2                                                 # Lagrangian change of the pressure over -(rho + p)
        X0[W] += nu1/2/half
        X1[V] -= 1/enu
        finite = np.isfinite(self.cs2)
        c2 = np.where(finite, self.cs2, 1.)
        S = np.where(finite, r*r*half, 0.)
        A, B = np.zeros((4*N, 4*N)), np.zeros((4*N, 4*N))
        for i, (D, dr) in enumerate(self.pieces):
            js = np.arange(i*n1, (i + 1)*n1)
            for f in range(4):
                scale = c2[js] if f == W else np.ones(n1)
                for a, j in enumerate(js):
                    row = 4*j + f
                    A[row, 4*js + f] += scale[a]*r[j]*D[a]
                    A[row, 4*j:4*j+4] -= dr[a]*(scale[a]*P[f, :, j] + (S[j]*X0[:, j] if f == W else 0.))
                    B[row, 4*j:4*j+4] -= dr[a]*(scale[a]*Q[f, :, j] + (S[j]*X1[:, j] if f == W else 0.))
        for i in range(1, len(self.pieces)):                                # continuity instead of the equations at the inner end of a domain
            j = i*n1
            for f in range(4):
                singular = f == W and i == len(self.pieces) - 1 and self.star.matter.soft
                row = 4*(N - 1) + W if singular else 4*j + f                 # where c_s = 0 the equation of W at the surface gives way instead
                A[row], B[row] = 0., 0.
                A[row, 4*j + f], A[row, 4*(j - 1) + f] = 1., -1.
                if f == V and abs(w[j] - w[j-1]) > 1e-6*w[j]:               # density jump: matter may slide, the change of the pressure is continuous
                    A[row], B[row] = 0., 0.
                    for k, sign in ((j, 1.), (j - 1, -1.)):
                        A[row, 4*k:4*k+4], B[row, 4*k:4*k+4] = sign*w[k]*X0[:, k]/w[j], sign*w[k]*X1[:, k]/w[j]
        A[K], B[K] = 0., 0.                                                 # at the centre the equations of K and V repeat the other two
        A[K, 4*(N - 1):], B[K, 4*(N - 1):] = X0[:, -1], X1[:, -1]            # surface: no change of the pressure
        A[V], B[V] = 0., 0.                                                 # free row for the size of the solution
        # Psi = r^2/(n r + 3) (r^l K - f r^l H1) and Psi_x from the equations outside
        a, f = self.R, 1 - 2/self.R
        g0 = np.array([-l*(l + 1)/a/2, nn - (3/a - 1)/a/f, 0., 0.])/(3/a + nn)
        dh, dk = g0/f, g0.copy()                                            # f r H1' and r K' contain the same term with t, which cancels in Psi_x
        dh[H] -= l + 1 + 2/(a*f)
        dh[K] += 1/f
        dk[H] += l*(l + 1)/2
        dk[K] -= l + 1 - 1/(a*f)
        size, grow = a**(l + 2)/(nn*a + 3), a**(l + 1)/(nn*a + 3)*(l + 2 - nn*a/(nn*a + 3))
        self.psi = size*np.array([-f, 1., 0., 0.])
        self.dpsi = f*(grow*np.array([-f, 1., 0., 0.]) - size*np.array([2/a**2, 0., 0., 0.]) + size*(dk - f*dh)/a), np.zeros(4)
        rows = np.max(np.abs(A), 1) + np.max(np.abs(B), 1)
        rows[V] = 1.
        self.A, self.B, self.free = A/rows[:, None], B/rows[:, None], V


class Axial(Interior):
    """Psi_xx = (V + t) Psi, V = e^nu (l(l+1)/r^2 - 6 m/r^3 + 4 pi (rho - p)), on the nodes and the background of a Polar object."""

    def __init__(self, polar):
        l, r, N, n1 = polar.l, polar.r, len(polar.r), polar.n + 1
        mr, enu = over(polar.m, r), (1 - 2/polar.R)*np.exp(-2*polar.h)
        f = np.sqrt(enu*(1 - 2*mr))                                         # dr/dx
        pot = enu*(l*(l + 1) - 6*mr + 4*np.pi*r*r*(polar.rho - polar.p))    # r^2 V
        A, B = np.zeros((2*N, 2*N)), np.zeros((2*N, 2*N))                    # Psi = r^(l+1) y0, Psi_x = r^l y1
        for i, (D, dr) in enumerate(polar.pieces):
            js = np.arange(i*n1, (i + 1)*n1)
            for a, j in enumerate(js):
                if dr[a] == 0:                                              # surface node of a domain in u: d/du = 0
                    A[2*j, 2*js], A[2*j+1, 2*js+1] = D[a], D[a]
                    continue
                A[2*j, 2*js] += r[j]*D[a]
                A[2*j, 2*j] += dr[a]*(l + 1)
                A[2*j, 2*j+1] -= dr[a]/f[j]
                A[2*j+1, 2*js+1] += r[j]*D[a]
                A[2*j+1, 2*j+1] += dr[a]*l
                A[2*j+1, 2*j] -= dr[a]*pot[j]/f[j]
                B[2*j+1, 2*j] -= dr[a]*r[j]**2/f[j]
            if i:
                j = i*n1
                A[2*j:2*j+2], B[2*j:2*j+2] = 0., 0.
                A[2*j, [2*j, 2*j-2]], A[2*j+1, [2*j+1, 2*j-1]] = (1., -1.), (1., -1.)
        self.R, self.l, self.free = polar.R, l, 1                           # the centre gives one condition only
        A[1], B[1] = 0., 0.
        self.psi, self.dpsi = np.array([1., 0.]), (np.array([0., 1/self.R]), np.zeros(2))
        rows = np.max(np.abs(A), 1) + np.max(np.abs(B), 1)
        rows[1] = 1.
        self.A, self.B = A/rows[:, None], B/rows[:, None]


class Response:
    """lambda(t) = - sum over levels g/(w^2 + t) + a smooth rest, for -top^2 < t < 0: fast to evaluate.
    fluid: the level just above the outgoing mode that carries most of the static response; weak: the other oscillations of the fluid."""

    def __init__(self, inside, top=.84, order=36):
        self.inside, self.R, self.l = inside, inside.R, inside.l
        t, g = inside.levels((1.3*top)**2)
        self.w, self.g = np.sqrt(-t.real), g.real
        self.purity = float(max([0.] + [max(abs(a.imag/a.real), abs(b.imag/b.real)) for a, b in zip(t, g)]))
        x = np.cos(np.pi*(np.arange(order) + .5)/order)
        self.low, self.high = -top**2, 1e-3
        at = self.low + (self.high - self.low)*(x + 1)/2
        self.rest = chebyshev.chebfit(x, np.array([inside(z).real for z in at]) + self._sum(at), order - 1)

    @cached_property
    def modes(self):
        from .waves import resonances
        return resonances(self)

    @cached_property
    def fluid(self):
        return max(self.modes, key=lambda m: m[1])[2] if len(self.g) else None

    @property
    def mode(self):
        """Complex frequency of the outgoing mode that carries most of the static response."""
        return max(self.modes, key=lambda m: m[1])[0]

    @cached_property
    def weak(self):
        return tuple(j for j in range(len(self.w)) if j != self.fluid and self.g[j] < .05*self.w[j]**3)

    def _sum(self, t, skip=()):
        return sum(g/(w*w + t) for j, (g, w) in enumerate(zip(self.g, self.w)) if j not in skip)

    def __call__(self, t, skip=()):
        t = np.asarray(t)
        return chebyshev.chebval(2*(t - self.low)/(self.high - self.low) - 1, self.rest) - self._sum(t, skip)
