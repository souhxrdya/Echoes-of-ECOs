"""The same waves in the time domain, without any frequency-domain formula:  psi_tt - psi_xx + V psi = source  on a uniform grid with dt = dx = h.

    psi(t + h, x) = c(x) [psi(t, x + h) + psi(t, x - h)] - psi(t - h, x) ,     c = 1/(1 + h^2 V/2) ,

is exact where V = 0 and of second order elsewhere.  The body moves through circular orbits with a prescribed slow change of its frequency, or with one that reacts to the energy the object takes;
its source  a delta(x - X) + b delta'(x - X)  is spread over a kernel without second moment.  The hole and the object are followed together.  Two fields each, driven by cos and sin of the phase,
give work and energy without the oscillation at twice the frequency.
"""
import store                                                                 # noqa: F401
import numba as nb
import numpy as np
from circular import place, tortoise
from encounter.orbit import Orbit, flux, strength
from scipy.interpolate import CubicSpline
from surfaces import centre

LEFT = {"open": 0, "hard": -1, "soft": 1, "absorbing": 2}


def radius(x):
    """r and f = 1 - 2/r at tortoise coordinate x, accurate near the horizon."""
    y = np.where(x < 2, x/2 - 1, np.log(np.maximum(x, 2.)/2))               # y = ln(r/2 - 1)
    for _ in range(100):
        e = np.exp(y)
        y = y - (2*(1 + e) + 2*y - x)/(2*e + 2)
    return 2*(1 + np.exp(y)), np.exp(y)/(1 + np.exp(y))


def outside(l, x, parity):
    """Regge-Wheeler or Zerilli potential."""
    r, f = radius(x)
    if parity == "axial":
        return f*(l*(l + 1)/r**2 - 6/r**3)
    n = (l - 1)*(l + 2)/2
    return f*(2*n*n*(n + 1)*r**3 + 6*n*n*r*r + 18*n*r + 18)/(r**3*(n*r + 3)**2)


def grid(kind, l, h, far, parity="axial"):
    """x of the first point, c, kind of the left end.  kinds:
    ("BH",)  ("hard", x)  ("soft", x)  ("absorbing", x, k): ratio k of returned to incoming wave  ("GS", eps)  ("WH", eps)"""
    name = kind[0]
    if name == "WH":                                                        # both outsides
        throat = place(kind[1])
        half = int(round((far - throat)/h))
        x = throat + h*np.arange(-half, half + 1)
        return x[0], 1/(1 + h*h*outside(l, throat + abs(x - throat), parity)/2), LEFT["open"]
    if name == "GS":                                                        # psi_yy = l (l + 1)/(size sinh(y/size))^2 psi inside, y from the centre
        size, x0, shell = np.sqrt(4*(1 + kind[1])**3), centre(kind[1]), place(kind[1])
        x = x0 + h*np.arange(int(round((far - x0)/h)) + 1)
        y = x - x0
        inside = x < shell
        v = np.zeros_like(x)
        v[~inside] = outside(l, x[~inside], parity)
        v[inside] = l*(l + 1)/(size*np.sinh(np.maximum(y[inside], h/2)/size))**2
        c = 1/(1 + h*h*v/2)
        j = np.arange(1, 40)                                                # near the centre: exact for the static solution y^(l + 1)
        c[j] = 2*j**(l + 1.)/((j + 1)**(l + 1.) + (j - 1)**(l + 1.))/(1 + h*h*(v[j] - l*(l + 1)/(j*h)**2)/2)
        return x0, c, LEFT["hard"]
    x0 = -60. if name == "BH" else kind[1]
    x = x0 + h*np.arange(int(round((far - x0)/h)) + 1)
    return x0, 1/(1 + h*h*outside(l, x, parity)/2), LEFT[{"BH": "open"}.get(name, name)]


@nb.njit(fastmath=True, cache=True)
def _inside(new, now, old, c):
    for j in range(1, len(c) - 1):
        new[j] = (now[j+1] + now[j-1])*c[j] - old[j]


@nb.njit(cache=True)
def _advance(f, a, b, d, c, left, ratio):
    """One step of both fields of one system: old a, now b, new d."""
    n = len(c)
    for p in range(2):
        g = f[p]
        _inside(g[d], g[b], g[a], c)
        g[d, n-1] = g[b, n-2]
        if left == 0:
            g[d, 0] = g[b, 1]
        elif left == 1:
            g[d, 0] = 2*g[b, 1] - g[a, 0]
        elif left == 2:                                                     # psi_x = psi_t (1 - k)/(1 + k): k = 1 soft, k = -1 hard
            y = (1 - ratio)/(1 + ratio)
            g[d, 0] = (2*g[b, 1] - (1 - y)*g[a, 0])/(1 + y)


@nb.njit(cache=True)
def _push(f, a, d, c, x0, h, X, A, B, drive, width):
    """Adds the source and returns the power it gives to the field."""
    middle, half, norm, power = int(round((X - x0)/h)), int(8*width/h), 1/(np.sqrt(2*np.pi)*width), 0.
    for j in range(middle - half, middle + half + 1):
        u = (x0 + j*h - X)/width
        s = norm*np.exp(-u*u/2)*(A*(1.5 - u*u/2) + B*u*(2.5 - u*u/2)/width)  # kernel and minus its derivative
        for p in range(2):
            f[p, d, j] += s*h*h*drive[p]*c[j]
            power += s*drive[p]*(f[p, d, j] - f[p, a, j])/2
    return power


@nb.njit(cache=True)
def _march(c0, c1, x0, x1, h, left, ratio, steps, every, w, last, rate, gain, table, first, dw, ramp, width, top, scale, memory, inertia):
    f0, f1 = np.zeros((2, 3, len(c0))), np.zeros((2, 3, len(c1)))
    a, b, d = 0, 1, 2
    out = np.zeros((steps//every + 1, 7))
    phase = given = hole = lost = away = felt = once = 0.
    near = seat = w
    n = len(c1)
    k = 0
    for i in range(steps):
        t = i*h
        if inertia:
            near += (w - near)*h/inertia
            seat += (near - seat)*h/inertia
        else:
            seat = w
        q = (seat - first)/dw
        m = int(q)
        if w > last or m < 0:
            break
        q -= m
        X, A, B = (1 - q)*table[m, 0] + q*table[m+1, 0], (1 - q)*table[m, 1] + q*table[m+1, 1], (1 - q)*table[m, 2] + q*table[m+1, 2]
        z = 1.
        if t < ramp:
            z = t/ramp
            z = z**3*(10 - 15*z + 6*z*z)
        drive = (np.cos(phase)*z, np.sin(phase)*z)
        _advance(f0, a, b, d, c0, 0, 0.)
        _advance(f1, a, b, d, c1, left, ratio)
        p0, p1 = _push(f0, a, d, c0, x0, h, X, A, B, drive, width)*scale, _push(f1, a, d, c1, x1, h, X, A, B, drive, width)*scale
        s0 = ((f0[0, d, 0] - f0[0, a, 0])**2 + (f0[1, d, 0] - f0[1, a, 0])**2)/(4*h*h)*scale
        e = ((f1[0, d, n-1] - f1[0, a, n-1])**2 + (f1[1, d, n-1] - f1[1, a, n-1])**2)/(4*h*h)*scale
        hole += s0*h
        lost += p1*h
        away += e*h
        taken = s0 + p1 - p0                                                # what the object takes: the hole's share and the extra work
        given += taken*h
        phase += w*h
        if memory:
            once += (taken - once)*h/memory
            felt += (once - felt)*h/memory
        else:
            felt = taken
        w += (rate + (gain*felt if t > ramp else 0.))*h
        if i % every == every - 1:
            kept = 0.
            for p in range(2):
                g = f1[p]
                for j in range(1, top):
                    kept += (g[d, j] - g[a, j])**2 + (g[b, j+1] - g[b, j-1])**2 + 8*(1/c1[j] - 1)*g[b, j]**2
            out[k] = t, w, hole, given, kept/(8*h)*scale, lost, away
            k += 1
        a, b, d = b, d, a
    return out[:k]


def sweep(kind, l, m, start, stop, time, gain=0., h=0.25, far=150., width=0.75, points=4000, ramp=400., longest=None, memory=0., inertia=0.):
    """The frequency m Omega grows from m start^-1.5 to m stop^-1.5 at the constant rate that takes ``time``, plus gain times the power taken by the object.  Columns: time, frequency, energy taken by
    the hole, energy taken by the object, energy between its left end and x = 2 (r about 2.7), all energy lost by the body, energy to infinity."""
    parity = "axial" if (l + m) % 2 else "polar"
    w0, w1 = m*start**-1.5, m*stop**-1.5
    rate = (w1 - w0)/time
    x0, c0, _ = grid(("BH",), l, h, far, parity)
    x1, c1, left = grid(kind, l, h, far, parity)
    w = np.linspace(w0*0.98, w1*1.001, 4001)
    r = (w/m)**(-2/3)
    some = np.real([strength(Orbit(q, 0.), l, m, q, 0.)[:2] for q in r[::40]])
    table = np.stack([tortoise(r), *(CubicSpline(w[::40], some[:, i])(w) for i in (0, 1))], 1)
    steps = int((longest or time)/h)
    return _march(c0, c1, x0, x1, h, left, kind[2] if kind[0] == "absorbing" else 0., steps, max(1, steps//points), w0, w1*(1 - 1e-12), rate, gain, table, w[0], w[1] - w[0],
                  ramp, width, int((2 - x1)/h), 2*flux(l), memory, inertia)
