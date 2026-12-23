"""Retarded response in the frequency domain (M = 1, exp(-i omega t)).

For initial data (g, Pi) the transform at Im(omega) > 0 is

    Psi(omega, x_o) = u_out(x_o) / W  *  int u_in(x) (Pi - i omega g) dx,     W = u_in' u_out - u_in u_out',

with u_in obeying the object's inner condition and u_out -> exp(i omega x) at infinity.  Nothing here uses the
library's time-domain or pole solvers.  All functions are vectorised over omega.

Objects: ("BH",)  ("GS", compactness)  ("WH", r0)  ("WALL", x_w, zeta), where the wall imposes Psi = 0 (zeta None) or
Psi_x = Psi_t / zeta (zeta = 1 absorbs like a horizon, zeta -> infinity reflects everything).
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import wrightomega

from .static import potential, r_of_x, x_of_r

RTOL, ATOL = 1e-12, 1e-15


class Source:
    """Initial data (g, Pi) with support [a, b]; ingoing means Pi = dg/dx."""

    def __init__(self, g, dg, a, b, label, pi=None):
        self.g, self.dg, self.a, self.b, self.label = g, dg, float(a), float(b), label
        self.pi = dg if pi is None else pi

    def scaled(self, factor, shift=0.):
        """The same pulse after x -> factor x + shift (used for a body of another mass)."""
        inv = lambda x: (x - shift)/factor
        return Source(lambda x: self.g(inv(x)), lambda x: self.dg(inv(x))/factor,
                      factor*self.a + shift, factor*self.b + shift, self.label)


def gaussian(centre=55., width=4., carrier=0., phase=0., reach=9.):
    def g(x):
        u = x - centre
        return np.exp(-.5*(u/width)**2)*np.cos(carrier*u + phase)

    def dg(x):
        u = x - centre
        return np.exp(-.5*(u/width)**2)*(-u/width**2*np.cos(carrier*u + phase) - carrier*np.sin(carrier*u + phase))
    return Source(g, dg, centre - reach*width, centre + reach*width, f"gauss(x={centre:g},w={width:g},k={carrier:g},p={phase:.3g})")


def bump(centre=55., half_width=12.):
    """Infinitely smooth pulse with compact support."""
    def parts(x):
        u = (np.asarray(x, float) - centre)/half_width
        inside = np.abs(u) < 1 - 1e-9
        q = np.where(inside, 1 - np.where(inside, u, 0.)**2, 1.)
        return u, inside, q

    def g(x):
        u, inside, q = parts(x)
        return np.where(inside, np.exp(1 - 1/q), 0.)

    def dg(x):
        u, inside, q = parts(x)
        return np.where(inside, np.exp(1 - 1/q)*(-2*u/q**2)/half_width, 0.)
    return Source(g, dg, centre - half_width, centre + half_width, f"bump(x={centre:g},h={half_width:g})")


# ---------------------------------------------------------------------------------------------- outgoing solution
def _series(w, r, terms=140):
    """phi and dphi/dr of u_out = exp(i w x) phi from the asymptotic series, summed to its smallest term."""
    a0, a1 = np.ones_like(w), np.zeros_like(w)            # a_{m-1}, a_{m-2}, already divided by r^m
    phi, dphi, live, last = a0.copy(), np.zeros_like(w), np.ones(w.shape, bool), np.full(w.shape, np.inf)
    for m in range(1, terms):
        a = ((m*(m - 1) - 6)*a0/r - (2*m*(m - 2) - 6)*a1/r**2)/(2j*w*m)
        live &= (np.abs(a) < last) | (m < 6)
        phi, dphi = np.where(live, phi + a, phi), np.where(live, dphi - m*a/r, dphi)
        last, a1, a0 = np.abs(a), a0, a
    return phi, dphi


def outgoing(w, x):
    """u_out and du_out/dx at the point x (scalar, real).  Below the real axis the path is turned into the complex plane."""
    w = np.atleast_1d(np.asarray(w, complex))
    r0 = complex(r_of_x(float(x)))
    reach = np.maximum(45/np.abs(w), abs(r0))
    turn = np.exp(1j*np.maximum(0, -np.angle(w)))
    end = r0 + np.where(reach > abs(r0), reach, 0)*turn
    length = x_of_r(end) - x
    phi, dr = _series(w, end)
    d = dr*(1 - 2/end)                                                     # d phi / dx
    moving = np.abs(length) > 0
    if moving.any():
        wm, lm = w[moving], length[moving]

        def rhs(tau, y):
            p, q = np.split(y, 2)
            z = wrightomega((x + lm*tau)/2 - 1)
            r = 2*(1 + z)
            return np.concatenate((q*lm, (z/(1 + z)*6*(r - 1)/r**3*p - 2j*wm*q)*lm))
        s = solve_ivp(rhs, (1., 0.), np.concatenate((phi[moving], d[moving])), method="DOP853", rtol=RTOL, atol=ATOL)
        if not s.success:
            raise ArithmeticError(s.message)
        phi[moving], d[moving] = np.split(s.y[:, -1], 2)
    e = np.exp(1j*w*x)
    return e*phi, e*(d + 1j*w*phi)


def carry(w, u, du, x0, x1, weight=None):
    """Integrate u'' = (V - w^2) u from x0 to x1; optionally also int u*weight(x) dx along the way."""
    w = np.atleast_1d(np.asarray(w, complex))
    n, w2 = len(w), w*w
    y = np.concatenate((u, du) if weight is None else (u, du, np.zeros(n, complex)))
    if x0 == x1:
        return (u, du) if weight is None else (u, du, np.zeros(n, complex))

    def rhs(x, y):
        v = float(potential(x)) - w2
        if weight is None:
            return np.concatenate((y[n:], v*y[:n]))
        return np.concatenate((y[n:2*n], v*y[:n], y[:n]*weight(x)))
    s = solve_ivp(rhs, (x0, x1), y, method="DOP853", rtol=RTOL, atol=ATOL*np.max(np.abs(y)), max_step=2.)
    if not s.success:
        raise ArithmeticError(s.message)
    return tuple(np.split(s.y[:, -1], 2 if weight is None else 3))


# ---------------------------------------------------------------------------------------------- inner condition
def inner_start(obj, w):
    """(x, u, du/dx) of the solution selected by the object, at the inner edge of its exterior."""
    w = np.atleast_1d(np.asarray(w, complex))
    kind = obj[0]
    if kind == "BH":                       # exp(-i w x) sum c_n (r-2)^n, evaluated at r = 2.5
        y, c = .5, [np.ones_like(w)]
        # r^3 (f (f u')' ) with u = exp(-i w x) phi:  r^2(r-2) phi'' + (2 r - 2 i w r^3) phi' - (6 r - 6) phi = 0
        for n in range(1, 70):
            a = c[n-1]
            total = ((n-1)*(n-2)*4 + (n-1)*2 - 2j*w*12*(n-1) - 6)*a
            if n > 1:
                total = total + ((n-2)*(n-3) - 2j*w*6*(n-2) - 6)*c[n-2]
            if n > 2:
                total = total - 2j*w*(n-3)*c[n-3]
            c.append(-total/(4*n*(n-1) + 4*n - 16j*w*n))
        phi = sum(a*y**n for n, a in enumerate(c))
        dphi = sum(n*a*y**(n-1) for n, a in enumerate(c) if n)
        r = 2 + y
        x, f = x_of_r(r), 1 - 2/r
        e = np.exp(-1j*w*x)
        return x, e*phi, e*(f*dphi - 1j*w*phi)
    if kind == "GS":                       # de Sitter interior: (d - 2H coth)(d - H coth) sin(w x), odd at the centre
        a = 1/obj[1]
        h = np.sqrt(2/a**3)
        y = np.arctanh(a*h)
        c, sh2, xi = 1/np.tanh(y), 1/np.sinh(y)**2, y/h
        s, k = np.sin(w*xi)/w, np.cos(w*xi)
        w2 = w*w
        # u = (3 H^2 coth^2 - H^2 - w^2) S - 3 H coth S',  S = sin(w x)/w
        q = 3*h*h*c*c - h*h - w2
        u = q*s - 3*h*c*k
        du = -6*h**3*c*sh2*s + q*k + 3*h*h*sh2*k + 3*h*c*w2*s
        return x_of_r(a), u, du
    if kind == "WH":                       # mirror image of the outgoing solution, then the shell's jump
        r0 = obj[1]
        x0 = x_of_r(r0)
        far = 12.
        u, du = outgoing(w, far)
        u, du = carry(w, u, du, far, x0)
        jump = -2*(r0 - 2)/r0**2
        return x0, u, -du + jump*u
    if kind == "WALL":
        x_w, zeta = obj[1:]
        one, zero = np.ones_like(w), np.zeros_like(w)
        return (x_w, zero, one) if zeta is None else (x_w, one, -1j*w/zeta)
    if kind == "STAR":                     # regular centre: y^3 (1 + c y^2), then the star's potential up to the joint
        from .star import R_JOIN, interior
        centre, extra = interior(obj[1])
        y0, y1, n = .2, x_of_r(R_JOIN) - centre, len(w)
        c = (float(extra(0.)) - w*w)/14
        s = solve_ivp(lambda y, u: np.concatenate((u[n:], (6/y**2 + float(extra(y)) - w*w)*u[:n])), (y0, y1),
                      np.concatenate((y0**3 + c*y0**5, 3*y0**2 + 5*c*y0**4)), method="DOP853", rtol=RTOL, atol=1e-18, max_step=.1)
        return (x_of_r(R_JOIN), *np.split(s.y[:, -1], 2))
    raise ValueError(obj)


# ---------------------------------------------------------------------------------------------- response
def response(obj, source, x_o, w):
    """Transform of the total field at x_o; the source must end before x_o.

    The Wronskian is formed next to the object: far away both solutions of a damped mode are exponentially large and
    their difference would be lost to rounding.
    """
    if source.b > x_o:
        raise ValueError("the observer must lie outside the source")
    w = np.atleast_1d(np.asarray(w, complex))
    x0, u, du = inner_start(obj, w)
    if source.a < x0:
        raise ValueError("the source reaches the object")
    x_m = max(x0, min(12., source.a))
    u, du = carry(w, u, du, x0, x_m)
    v, dv = outgoing(w, x_m)
    wronskian = du*v - u*dv
    u, du = carry(w, u, du, x_m, source.a)
    integral = carry(w, u, du, source.a, source.b, lambda x: float(source.pi(x)) - 1j*w*float(source.g(x)))[2]
    return outgoing(w, x_o)[0]/wronskian*integral


def residual_transform(obj, source, x_o, w, x_m=None):
    """Transform of object minus black hole, from the exact factorisation

        R(omega) = dG(x_m, x_m; omega) * h(x_o) * int h(x) (Pi - i omega g) dx,      h = u_out/u_out(x_m),

    where x_m is any point between object and source.  dG is formed from the two inner solutions next to the object,
    so no large signals are subtracted.
    """
    w = np.atleast_1d(np.asarray(w, complex))
    x0, u, du = inner_start(obj, w)
    x_m = max(1., x0) if x_m is None else x_m
    u, du = carry(w, u, du, x0, x_m)
    y0, b, db = inner_start(("BH",), w)
    b, db = carry(w, b, db, y0, x_m)
    v, dv = outgoing(w, x_o)
    at_observer = v
    v, dv = carry(w, v, dv, x_o, source.b)
    v, dv, integral = carry(w, v, dv, source.b, source.a, lambda x: float(source.pi(x)) - 1j*w*float(source.g(x)))
    v, dv = carry(w, v, dv, source.a, x_m)
    l_obj, l_hole, l_out = du/u, db/b, dv/v
    dg = (l_hole - l_obj)/((l_obj - l_out)*(l_hole - l_out))
    return dg*at_observer/v*(-integral)/v


def signal(obj, source, x_o, t, w_max=2.4, eps=.008, period=4000., transform=None):
    """Time signal from the transform on the line Im(omega) = eps (error of the periodic images: exp(-eps*period))."""
    dw = 2*np.pi/period
    w = dw*np.arange(int(np.ceil(w_max/dw)) + 1) + 1j*eps
    h = (transform or response)(obj, source, x_o, w)
    h[0] *= .5
    t = np.asarray(t, float)
    out = np.empty_like(t)
    for part in np.array_split(np.arange(len(t)), max(1, len(t)//256)):
        out[part] = np.real(np.exp(-1j*np.outer(t[part], w)) @ h)
    return out*dw/np.pi


# ---------------------------------------------------------------------------------------------- scattering
def reflection(obj, w, x_m=12.):
    """Outgoing over ingoing amplitude at infinity for real w > 0 (phases relative to exp(-+ i w x))."""
    w = np.atleast_1d(np.asarray(w, complex))
    x0, u, du = inner_start(obj, w)
    u, du = carry(w, u, du, x0, x_m)
    v, dv = outgoing(w, x_m)
    vi, dvi = np.conj(v), np.conj(dv)
    return (vi*du - dvi*u)/(u*dv - du*v)


def transfer(obj, mass, w, r_in, r_out):
    """Outgoing field at areal radius r_out divided by ingoing field at r_in, for a body of the given mass.

    w > 0, r_in and r_out are in common units (those in which ``mass`` is given); the times on both spheres are the
    asymptotic Killing time, so the physical travel time is included.
    """
    m = mass*np.asarray(w, float)
    a, _ = outgoing(m, x_of_r(r_out/mass))
    b, _ = outgoing(m, x_of_r(r_in/mass))
    return reflection(obj, m)*a/np.conj(b)


def half_grid(w_max, dw):
    """Midpoint frequencies (k + 1/2) dw; signals built from them repeat with period 2 pi/dw and alternating sign."""
    return dw*(np.arange(int(np.ceil(w_max/dw))) + .5)


def to_time(spectrum, w, t):
    """y(t) = (1/pi) Re int_0^inf Y(w) exp(-i w t) dw by the midpoint rule."""
    t = np.asarray(t, float)
    dw = w[1] - w[0]
    out = np.empty_like(t)
    for part in np.array_split(np.arange(len(t)), max(1, len(t)//256)):
        out[part] = np.real(np.exp(-1j*np.outer(t[part], w)) @ spectrum)
    return out*dw/np.pi


# ---------------------------------------------------------------------------------------------- poles
def wronskian(obj, w, x_m=12.):
    """W normalised by the size of the two solutions at x_m; zero at a quasinormal frequency."""
    w = np.atleast_1d(np.asarray(w, complex))
    x0, u, du = inner_start(obj, w)
    u, du = carry(w, u, du, x0, x_m)
    v, dv = outgoing(w, x_m)
    return (du*v - u*dv)/(np.sqrt(abs(du)**2 + abs(w*u)**2)*np.sqrt(abs(dv)**2 + abs(w*v)**2))


def _mismatch(obj, z, x_m):
    x0, u, du = inner_start(obj, z)
    u, du = carry(z, u, du, x0, x_m)
    v, dv = outgoing(z, x_m)
    return (du*v - u*dv)/v


def pole(obj, guess, tol=1e-13, accept=1e-9, x_m=12.):
    """Secant iteration on W for one guess or an array of guesses.

    Returns the roots and the last step of each, the size at which the iteration settled.  A step above
    ``accept`` (relative) is an error, not a root.
    """
    b = np.atleast_1d(np.asarray(guess, complex)).copy()
    a = b*(1 - 1e-5)
    fa, fb = _mismatch(obj, a, x_m), _mismatch(obj, b, x_m)
    best, last = b.copy(), np.full(len(b), np.inf)
    for _ in range(25):
        with np.errstate(all="ignore"):
            step = fb*(b - a)/(fb - fa)
        step = np.where(np.isfinite(step), step, 0.)
        a, fa, b = b, fb, b - step
        better = (np.abs(step) < last)
        best, last = np.where(better, b, best), np.where(better, np.abs(step), last)
        if np.all((last < tol*np.abs(best)) | (~better & (last < accept*np.abs(best)))):
            break
        fb = _mismatch(obj, b, x_m)
    if np.any(last > accept*np.abs(best)):
        raise ArithmeticError(f"{obj}: no convergence from {np.asarray(guess)} (steps {last})")
    return (complex(best[0]), float(last[0])) if np.ndim(guess) == 0 else (best, last)


def amplitudes(obj, source, x_o, z, points=16):
    """A_n = -i Res for the simple poles z: the response contains 2 Re[A_n exp(-i z_n t)].

    Each residue is the mean over a small circle that contains no other pole; all circles are evaluated together.
    """
    z = np.atleast_1d(np.asarray(z, complex))
    apart = np.abs(z[:, None] - z[None, :]) + np.where(np.eye(len(z)), np.inf, 0)
    radius = np.minimum(.03*np.abs(z), .3*apart.min(axis=1))
    circle = radius[:, None]*np.exp(2j*np.pi*(np.arange(points) + .5)/points)
    values = response(obj, source, x_o, (z[:, None] + circle).ravel()).reshape(circle.shape)
    return -1j*np.mean(values*circle, axis=1)


def count_poles(obj, re=(.05, 1.2), im=(-.35, .03), spacing=.004):
    """Number of zeros of W in a rectangle, from the change of its argument along the boundary."""
    corners = [re[0]+1j*im[0], re[1]+1j*im[0], re[1]+1j*im[1], re[0]+1j*im[1], re[0]+1j*im[0]]
    path = np.concatenate([a + (b-a)*np.arange(int(np.ceil(abs(b-a)/spacing)))/int(np.ceil(abs(b-a)/spacing))
                           for a, b in zip(corners, corners[1:])] + [[corners[0]]])
    values = np.concatenate([wronskian(obj, part) for part in np.array_split(path, max(1, len(path)//200))])
    steps = np.angle(values[1:]/values[:-1])
    return float(steps.sum()/(2*np.pi)), float(np.abs(steps).max())


def find_poles(obj, re=(.05, 1.1), im=(-.32, .02), x_m=12.):
    """All poles in the rectangle, with an independent count.

    A secant iteration runs from every point of a grid at once (with an extra row next to the real axis for narrow
    resonances); each limit is then polished by ``pole``.  Returns (poles sorted by damping, number of zeros from the
    argument principle, largest phase step on that contour).  A list is complete only if the two numbers agree.
    """
    raw = lambda z: _mismatch(obj, z, x_m)
    rows = np.concatenate(([-.002, -.012], np.arange(-.04, im[0], -.05)))
    z = (np.arange(re[0], re[1] + .02, .025)[None, :] + 1j*rows[:, None]).ravel()
    old, f_old = z, raw(z)
    z = z*(1 + 1e-3)
    limits = []
    with np.errstate(all="ignore"):
        for _ in range(14):
            f = raw(z)
            step = f*(z - old)/(f - f_old)
            step *= np.minimum(1, .05/np.abs(step))                          # stay in the neighbourhood
            old, f_old, z = z, f, z - step
            keep = np.isfinite(z) & (np.abs(z) > .02) & (z.real > 0) & (np.abs(z.imag) < .6) & (z.real < 1.6)
            done = keep & (np.abs(step) < 1e-7*np.abs(z))
            limits.extend(z[done])
            keep &= ~done
            old, f_old, z = old[keep], f_old[keep], z[keep]
            if not len(z):
                break
    found = []
    for c in limits:
        if all(abs(c - q) > 1e-5*abs(q) for q in found):
            found.append(c)
    found = [c for c in found if re[0] < c.real < re[1] and im[0] < c.imag < im[1]]
    found = list(pole(obj, np.array(found), x_m=x_m)[0]) if found else []
    count, phase = count_poles(obj, re, im)
    return sorted(found, key=lambda c: -c.imag), count, phase
