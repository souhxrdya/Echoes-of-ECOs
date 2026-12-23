"""Laplace-domain response with arbitrary precision (mpmath) for any l >= spin.  M = 1, x = r + 2 ln(r/2 - 1).

u'' = (V + s^2) u with V = (1 - 2/r)(l(l+1)/r^2 + 2 beta/r^3), beta = 1 - spin^2 (axial gravitational waves: beta = -3), is
solved by power series in the areal radius r: exp(s x) times a Frobenius series at the horizon, exp(-s x) times an
asymptotic series at large |s r|, Taylor series in between.  Nothing is shared with ``eco_boundary.frequency``.

    v(s, x) -> exp(-s x)                                     outgoing solution, unit amplitude at null infinity
    H(s) = int exp(-s u) R(u) du = kappa(s) int v (Pi + s g) dx          radiation field of object minus hole
    kappa = (l_hole - l_obj)/((l_obj - l_out)(l_hole - l_out) v^2)       logarithmic derivatives at one point

Objects: ("BH",) ("GS", compactness) ("WH", r0) ("WALL", x_w, zeta) with Psi_x = Psi_t/zeta (zeta None: Psi = 0) and
("ROBIN", x_w, mu, zeta) with Psi_x = mu Psi + Psi_t/zeta.
"""
from mpmath import mp, mpc, mpf

mp.dps = 50


def x_of_r(r):
    return r + 2*mp.log(r/2 - 1)


def r_of_x(x):
    """Areal radius for real x: Newton iteration for y = ln(r/2 - 1) in 2(1 + e^y) + 2y = x."""
    x = mpf(x)
    y = x/2 - 1 if x < 2 else mp.log(x/2)
    for _ in range(200):
        e = mp.exp(y)
        step = (2*(1 + e) + 2*y - x)/(2*e + 2)
        y -= step
        if abs(step) < mpf(10)**(3 - mp.dps)*(1 + abs(y)):
            return 2*(1 + mp.exp(y))
    raise ArithmeticError("no convergence")


# --------------------------------------------------------------------------------- power series of the radial equation
class Wave:
    """phi in u = exp(sign s x) phi, carried through the r plane by Taylor series."""

    def __init__(self, l, beta, s, sign, r, phi, dphi):
        self.lam, self.beta, self.s, self.sign = l*(l + 1), beta, s, sign
        self.r, self.phi, self.dphi = r, phi, dphi
        self.log = mp.log(r/2 - 1)                                          # ln(r/2 - 1), continuous along the path

    def _taylor(self, terms):
        # r^2(r-2) phi'' + (2r + 2 sign s r^3) phi' - (lam r + 2 beta) phi = 0, expanded at the current point
        r, t = self.r, 2*self.sign*self.s
        p = (r**3 - 2*r**2, 3*r**2 - 4*r, 3*r - 2, 1)
        q = (2*r + t*r**3, 2 + 3*t*r**2, 3*t*r, t)
        w0, w1 = -self.lam*r - 2*self.beta, -self.lam
        c = [self.phi, self.dphi]
        for k in range(terms):
            a = w0*c[k] + (w1*c[k-1] if k else 0)
            for j in range(min(3, k) + 1):
                a += q[j]*(k - j + 1)*c[k-j+1]
                if j:
                    a += p[j]*(k - j + 2)*(k - j + 1)*c[k-j+2]
            c.append(-a/(p[0]*(k + 2)*(k + 1)))
        return c

    def values(self, points):
        """(u, du/dx) at each point; successive points may lie anywhere, the path is a polygon through them."""
        out, i = [], 0
        while i < len(points):
            here = self.r
            reach = abs(here - 2)*mpf("0.3")
            size = min(reach, abs(points[i] - here)) if abs(points[i] - here) > reach else reach
            c = self._taylor(int(2.05*mp.dps + 3.2*float(abs(2*self.s*size))) + 12)
            if abs(points[i] - here) > reach:
                d = points[i] - here
                self._go(c, here + d/abs(d)*reach)
                continue
            while i < len(points) and abs(points[i] - here) <= reach:
                r = points[i]
                log = self.log + mp.log((r/2 - 1)/(here/2 - 1))
                phi, dphi = _horner(c, r - here)
                e = mp.exp(self.sign*self.s*(r + 2*log))
                out.append((e*phi, e*((1 - 2/r)*dphi + self.sign*self.s*phi)))
                i += 1
            self._go(c, points[i-1])
        return out

    def _go(self, c, r):
        self.phi, self.dphi = _horner(c, r - self.r)
        self.log += mp.log((r/2 - 1)/(self.r/2 - 1))
        self.r = r


def _horner(c, d):
    f = df = 0*d
    for k in range(len(c) - 1, 0, -1):
        f, df = f*d + c[k], df*d + k*c[k]
    return f*d + c[0], df


def horizon(l, s, beta=-3):
    """Solution regular at the horizon, u -> exp(s x), started at r = 5/2 from its Frobenius series in y = r - 2."""
    c, lam = [mpf(1)], l*(l + 1)
    for n in range(1, int(1.75*mp.dps) + 12):
        a = ((n - 1)*(n - 2)*4 + (n - 1)*(2 + 24*s) - 2*lam - 2*beta)*c[n-1]
        if n > 1:
            a += ((n - 2)*(n - 3) + 12*s*(n - 2) - lam)*c[n-2]
        if n > 2:
            a += 2*s*(n - 3)*c[n-3]
        c.append(-a/(4*n*(n - 1) + n*(4 + 16*s)))
    return Wave(l, beta, s, 1, mpf("2.5"), *_horner(c, mpf("0.5")))


def outgoing(l, s, beta=-3, start=1):
    """v with v -> exp(-s x).  For complex s the series starts where s r > 0; the path follows this ray inward, where v is the
    stable solution, and turns to real r at |s r| = 2 (turning at large |s r| would amplify errors by exp(2 |s r|))."""
    s = mp.mpmathify(s)
    turned = mp.im(s) != 0 or mp.re(s) < 0
    radius = max(start*(mpf("1.4")*mp.dps + 10)/abs(s), mpf(60))
    turn = mp.arg(s) if turned else mpf(0)                                  # r = radius exp(-i arg s)
    r = radius*mp.exp(-1j*turn) if turned else radius
    lam, a, b = l*(l + 1), mpf(1), mpf(0)                                   # a_{n-1}, a_{n-2} of phi = sum a_n r^-n
    phi, dphi, n, size = mpf(1), mpf(0), 0, [mp.inf, mp.inf]
    while max(size) > mpf(10)**(-mp.dps - 5):                               # two terms: single coefficients can vanish
        n += 1
        a, b = -((n*(n - 1) - lam)*a - (2*n*(n - 2) + 2*beta)*b)/(2*s*n), a
        t = a/r**n
        if n > 2*radius*abs(s):
            raise ArithmeticError("the asymptotic series is too short; increase start")
        phi, dphi, size = phi + t, dphi - n*t/r, [size[1], abs(t)]
    wave = Wave(l, beta, s, -1, r, phi, dphi)
    if turned:
        wave.log = mp.log(radius/2) - 1j*turn + mp.log(1 - 2/r)             # principal value on the ray, then continuous
        size = min(radius, max(mpf(6), 2/abs(s)))
        wave.values([size*mp.exp(-1j*turn)] + [size*mp.exp(-1j*turn*(1 - mpf(k)/16)) for k in range(1, 16)] + [mpc(size)])
    return wave


# --------------------------------------------------------------------------------------------------- static solutions
def static(l, r, beta=-3):
    """U, U', D, D' (x derivatives): U ~ r^(l+1) regular at the horizon, D ~ r^-l, U' D - U D' = 2l + 1."""
    r, lam = mpf(r), l*(l + 1)
    ratio = lambda m: mpf(2*(m + 1)*(m - 1) + 2*beta)/(m*(m - 1) - lam)      # c_m / c_{m+1}
    c, u, du = mpf(1), r**(l + 1), (l + 1)*r**l
    for m in range(l, 0, -1):
        c *= ratio(m)
        u, du = u + c*r**m, du + c*m*r**(m - 1)
    start = max(r, mpf(12))
    c, d, dd, m = mpf(1), start**-l, -l*start**(-l - 1), -l
    while True:
        m -= 1
        c *= ratio(m)
        t = c*start**m
        d, dd = d + t, dd + m*t/start
        if abs(t) < mpf(10)**(-mp.dps - 5)*abs(d):
            break
    d, dd = Wave(l, beta, mpf(0), 1, start, d, dd).values([r])[0] if start != r else (d, (1 - 2/r)*dd)
    return u, (1 - 2/r)*du, d, dd


# --------------------------------------------------------------------------------------------------- the inner boundary
def edge(obj):
    """Areal radius where the common Schwarzschild exterior begins."""
    return {"BH": lambda: mpf(2), "GS": lambda: 1/mpf(obj[1]), "WH": lambda: mpf(obj[1])}.get(obj[0], lambda: r_of_x(obj[1]))()


def inner(obj, l, s, beta=-3):
    """Logarithmic derivative (x) of the object's solution at its edge; mp.inf for Psi = 0."""
    kind = obj[0]
    if kind == "GS":                       # de Sitter: series in z = k r with Psi_yy = (s^2 + (1 - z^2) l(l+1)/r^2) Psi
        c, lam = mpf(obj[1]), l*(l + 1)
        k, z2 = mp.sqrt(2*c**3), 2*c                                        # k^2 = 2/a^3, z = k a
        sig2, a, b, z, m = (s/k)**2, mpf(1), mpf(0), mpf(1), l + 1
        f, df = mpf(1), mpf(m)
        while True:
            m += 2
            a, b = ((2*(m - 2)**2 + sig2 - lam)*a - (m - 4)*(m - 3)*b)/(m*(m - 1) - lam), a
            z *= z2
            f, df = f + a*z, df + m*a*z
            if abs(m*a*z) < mpf(10)**(-mp.dps - 3)*abs(f):
                break
        return (1 - z2)*df/(f/c)                                            # d/dy = (1 - z^2) d/dr, r = 1/c
    if kind == "WH":
        r0 = mpf(obj[1])
        v, dv = outgoing(l, s, beta).values([r0])[0] if s != 0 else static(l, r0, beta)[2:]
        return -2*(r0 - 2)/r0**2 - dv/v
    if kind == "WALL":
        return mp.inf if obj[2] is None else s/mpf(obj[2])
    if kind == "ROBIN":
        return mpf(obj[2]) + s/mpf(obj[3])
    raise ValueError(obj)


def response(obj, l=2, beta=-3):
    """(B, A): the static solution of the object is U + B D; u^2 d(u'/u)/ds = A for it at s = 0."""
    if obj[0] == "BH":
        return mpf(0), static(l, mpf(2) + mpf(10)**(-mp.dps), beta)[0]**2
    r = edge(obj)
    u, du, d, dd = static(l, r, beta)
    k = inner(obj, l, mpf(0), beta)
    b = -u/d if k == mp.inf else (du - k*u)/(k*d - dd)
    absorbs = obj[0] in ("WALL", "ROBIN") and obj[-1] is not None
    return b, (u + b*d)**2/mpf(obj[-1]) if absorbs else mpf(0)


# --------------------------------------------------------------------------------------------------- object minus hole
class Data:
    """Initial data g, Pi on x in [a, b], sampled for the trapezoid rule (they must vanish smoothly at both ends)."""

    def __init__(self, g, pi, a, b, points):
        self.h = (mpf(b) - a)/points
        x = [b - k*self.h for k in range(points + 1)]                       # inwards, the direction of integration
        self.r, self.g, self.pi = [r_of_x(t) for t in x], [g(t) for t in x], [pi(t) for t in x]

    def static_integrals(self, l=2, beta=-3):
        """J_Pi, J_g with weight D and Q_Pi, Q_g with weight U."""
        t = [static(l, r, beta) for r in self.r]
        total = lambda f, k: self.h*mp.fsum(a*b[k] for a, b in zip(f, t))
        return total(self.pi, 2), total(self.g, 2), total(self.pi, 0), total(self.g, 0)


def bump(centre, half_width, ingoing=True):
    """exp(1 - 1/(1 - y^2)), y = (x - centre)/half_width, with Pi = dg/dx (ingoing) or Pi = the bump and g = 0."""
    c, h = mpf(centre), mpf(half_width)

    def g(x):
        q = 1 - ((x - c)/h)**2
        return mp.exp(1 - 1/q) if q > 0 else mpf(0)

    def dg(x):
        y = (x - c)/h
        q = 1 - y**2
        return mp.exp(1 - 1/q)*(-2*y/q**2)/h if q > 0 else mpf(0)
    return (g, dg, c - h, c + h) if ingoing else (lambda x: mpf(0), g, c - h, c + h)


def kernel(obj, l, s, beta=-3, wave=None):
    """kappa(s) and the outgoing solution, evaluated at the object's edge (or just outside)."""
    r = edge(obj)
    r = max(r, mpf("2.2"))
    v, dv = (wave or outgoing(l, s, beta)).values([r])[0]
    b, db = horizon(l, s, beta).values([r])[0]
    k = inner(obj, l, s, beta)
    r0 = edge(obj)
    if r0 < r:                                                              # carry the object's solution to r
        u = Wave(l, beta, s, 1, r0, *_start(k, s, r0)).values([r])[0]
        k = u[1]/u[0]
    out, hole = dv/v, db/b
    return (-1/(hole - out) if k == mp.inf else (hole - k)/((k - out)*(hole - out)))/v**2


def _start(k, s, r0):
    """phi, dphi/dr at r0 of u = exp(s x) phi with u'/u = k (up to a factor)."""
    return (mpf(0), mpf(1)) if k == mp.inf else (mpf(1), (k - s)/(1 - 2/r0))


def radiated(obj, data, l, s, beta=-3):
    """H(s), the transform of the radiation field of object minus hole at null infinity."""
    wave = outgoing(l, s, beta)
    v = wave.values(data.r)
    overlap = data.h*mp.fsum(a[0]*(p + s*g) for a, p, g in zip(v, data.pi, data.g))
    return kernel(obj, l, s, beta, wave)*overlap


def passage(l, s, beta=-3, r=6):
    """c(s) = (U'v - Uv')/(2l + 1) at the radius r: amplitude of the decaying static solution in a wave exp(-s x) at infinity."""
    v, dv = outgoing(l, mpf(s), beta).values([mpf(r)])[0]
    u, du, _, _ = static(l, r, beta)
    return (du*v - u*dv)/(2*l + 1)
