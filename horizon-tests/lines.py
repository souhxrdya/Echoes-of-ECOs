"""A circular orbit that shrinks past the trapped waves of an object whose surface lies near the horizon.

With  g = rho K  (one round trip between surface and barrier)  the hole's loss F_H is replaced by  F_H Re[1 + (zeta/rho) (W - 1)],  W = (1 + g)/(1 - g).  W is a sum over lines, one for every
frequency at which the phase of g is a multiple of 2 pi:

    W = sum_n (i D_n/pi)/(w - w_n + i y_n) + smooth rest ,     D_n = 2 pi/(d arg g/dw)  spacing,   y_n = -ln|g| D_n/2 pi  half-width.

If the frequency changes, every line obeys  db/dt = [i (w - w_n) - y_n] b + sqrt(F_H D_n/2 pi)  and takes the power  2 sqrt(F_H D_n/2 pi) Re b  (DERIVATION.md, section 3).
"""
import store                                                                 # noqa: F401
import numba as nb
import numpy as np
from circular import Harmonic
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq


def energy_slope(om):
    """-dE/dOmega of the orbit per mass of the body."""
    r = om**(-2/3)
    return (1 - 6/r)/(3*r*r*(1 - 3/r)**1.5)*om**(-5/3)


class Orbits:
    """Loss of circular orbits around the hole between two radii, harmonic by harmonic, on a fine grid of orbital frequencies."""

    def __init__(self, outer, inner, modes, nodes=28, points=4001):
        om = np.linspace(outer**-1.5, inner**-1.5, nodes)
        self.om = np.linspace(om[0], om[-1], points)
        self.modes, self.far, self.hole, self.turn, self.phase, self.size = modes, [], [], [], [], []
        for l, m in modes:
            h = [Harmonic(o**(-2/3), l, m) for o in om]
            fine = lambda y: CubicSpline(om, y)(self.om)                     # noqa: E731
            self.far.append(np.exp(fine(np.log([a.far for a in h]))))
            self.hole.append(np.exp(fine(np.log([a.hole for a in h]))))
            self.turn.append(fine(np.unwrap([np.angle(a.zeta/a.rho) for a in h])))
            self.phase.append(fine(np.unwrap([np.angle(a.rho) for a in h])))
            self.size.append(-np.exp(fine(np.log([a.through for a in h])))/2)      # ln|rho| = ln(1 - T^2)/2, T^2 small
        self.far, self.hole, self.turn, self.phase, self.size = map(np.array, (self.far, self.hole, self.turn, self.phase, self.size))
        self.size = np.log1p(2*self.size)/2
        self.slope = energy_slope(self.om)


class Lines:
    """The trapped waves of one harmonic for a given K(w)."""

    def __init__(self, orbits, i, k, beyond=6):
        l, m = orbits.modes[i]
        w = m*orbits.om
        kw = k(w)
        phase, size = np.unwrap(np.angle(kw)) + orbits.phase[i], np.log(np.abs(kw)) + orbits.size[i]
        phase = phase - 2*np.pi*np.round((phase[0] - self._start(phase, w))/(2*np.pi))
        theta, slope = CubicSpline(w, phase), CubicSpline(w, size)
        ends = theta(w[0]), theta(w[-1])
        first, last = int(np.ceil(ends[0]/2/np.pi)) - beyond, int(np.floor(ends[1]/2/np.pi)) + beyond
        self.n = np.arange(first, last + 1)
        here = []
        for n in self.n:                                                    # beyond the ends the phase goes on as a straight line
            t = 2*np.pi*n
            if t < ends[0]:
                x, a, b = w[0] + (t - ends[0])/theta(w[0], 1), theta(w[0], 1), slope(w[0])
            elif t > ends[1]:
                x, a, b = w[-1] + (t - ends[1])/theta(w[-1], 1), theta(w[-1], 1), slope(w[-1])
            else:
                x = brentq(lambda y: theta(y) - t, w[0], w[-1], xtol=1e-15)
                a, b = theta(x, 1), slope(x)
            here.append((x, 2*np.pi/a, -b/a))
        self.w, self.spacing, self.width = np.array(here).T
        self.inside = (self.w > w[0]) & (self.w < w[-1])
        g = np.exp(size + 1j*phase)
        steady = (1j*self.spacing/np.pi/(w[:, None] - self.w + 1j*self.width)).sum(1)
        self.steady = (1 + g)/(1 - g)
        self.rest = self.steady - steady
        self.sign = np.sign(orbits.hole[i])
        self.push = np.sqrt(abs(orbits.hole[i])[:, None]*self.spacing/(2*np.pi))

    @staticmethod
    def _start(phase, w):
        """Phase at the first point counted from zero frequency, where arg g = 0 for a surface that rejects static fields."""
        return (phase[1] - phase[0])/(w[1] - w[0])*w[0]


@nb.njit(cache=True)
def _follow(o, stop, d, first, rows, m, wn, y, b, q, rate, step, steps, every):
    """Exact solution of the equations of the lines over steps of constant frequency; the frequency is taken at the middle of the step."""
    n, out, k = len(wn), np.zeros((steps//every + 1, 6)), 0
    t = phi = taken = 0.
    speed, value, mean = rate, np.zeros(rows.shape[1]), np.zeros(n, np.complex128)
    if q:
        speed = q*(rows[0, -3] + rows[0, -2])/rows[0, -1]
    for i in range(steps):
        x = (o + speed*step/2 - first)/d
        j = min(max(int(x), 0), len(rows) - 2)
        value[:] = rows[j]*(1 - x + j) + rows[j+1]*(x - j)
        power, kept = value[-2], 0.
        for v in range(n):
            push, turn, a = value[v], value[n+v] + 1j*value[2*n+v], 1j*(m[v]*(o + speed*step/2) - wn[v]) - y[v]
            e, rest = np.exp(a*step), -push/a
            mean[v] = rest + (b[v] - rest)*(e - 1)/(a*step)
            b[v] = rest + (b[v] - rest)*e
            power += 2*(turn*push*mean[v]).real
            kept += abs(b[v])**2
        if q:
            speed = q*(value[-3] + power)/value[-1]
        phi += (o + speed*step/2)*step
        o += speed*step
        t += step
        taken += power*step
        if i % every == every - 1 or o >= stop:
            out[k] = t, o, phi, taken, kept, speed
            k += 1
        if o >= stop or k == len(out) or o < first:
            break
    return out[:k]


def follow(orbits, lines, time=None, q=None, step=50., tides=True, points=4000, longest=None):
    """Follow the orbit through the grid of ``orbits``: with a constant rate of change of the frequency during ``time``, or driven by its own loss with mass ratio q.  ``lines``: {harmonic number:
    Lines}, the other harmonics lose what they lose around the hole.  Columns: time, orbital frequency, phase of the orbit, energy taken by the object (per mass of the body), energy in the lines,
    rate of change of the orbital frequency."""
    om = orbits.om
    keys = list(lines)
    wn, y = np.concatenate([lines[i].w for i in keys]), np.concatenate([lines[i].width for i in keys])
    m = np.concatenate([np.full(len(lines[i].w), orbits.modes[i][1]) for i in keys]).astype(float)
    push = np.concatenate([lines[i].push for i in keys], 1)
    phase = [np.exp(1j*orbits.turn[i]) if tides else np.ones(len(om), complex) for i in keys]
    turn = np.concatenate([np.repeat((lines[i].sign*c)[:, None], len(lines[i].w), 1) for i, c in zip(keys, phase)], 1)
    base = orbits.hole.sum(0)
    for i, c in zip(keys, phase):                                           # what does not resonate: 1 + (zeta/rho)(rest - 1)
        base = base + orbits.hole[i]*np.real(c*(lines[i].rest - 1))
    rows = np.concatenate([push, turn.real, turn.imag, np.stack([orbits.far.sum(0), base, orbits.slope], 1)], 1)
    b = 1j*push[0]/(m*om[0] - wn + 1j*y)                                    # as if the orbit had always been here
    rate = (om[-1] - om[0])/time if time else 0.
    if longest is None:
        longest = time or 1.5*np.trapz(orbits.slope/orbits.far.sum(0), om)/q
    steps = int(np.ceil(longest/step))
    return _follow(om[0], om[-1]*(1 - 1e-13), om[1] - om[0], om[0], np.ascontiguousarray(rows), m, wn, y, b.astype(complex), q or 0., rate, step, steps, max(1, steps//points))
