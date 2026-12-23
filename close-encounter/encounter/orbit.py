"""Equatorial geodesics around the object, and the radiation a small body on such an orbit excites.  M = 1, mass of the body 1.

r = p/(1 + e cos chi), periastron at chi = 0, t = 0, phi = 0; e < 1 bound, e = 1 parabolic, e > 1 hyperbolic.  The master functions are
those of Cunningham, Price and Moncrief (axial, l + m odd) and of Zerilli and Moncrief (polar, l + m even) in the normalization
of Martel and Poisson (2005).  With  (d_t^2 - d_x^2 + V) Psi = S  the two numbers that matter at frequency w are

    Z_out = int dt exp(i w t) int dx S out ,      Z_in = int dt exp(i w t) int dx S inn .

Psi of the hole is Z_in/W at null infinity and Z_out/W at the horizon, W the Wronskian.  An unbound orbit is followed on the real
axis to r = corner and from there along r = corner +- i t, + for the outgoing and - for the incoming half, where the integrand
falls exponentially.
"""
import numpy as np
from scipy.special import lpmv, gammaln

from .radial import Waves

NODES = 24
_x, _w = np.polynomial.legendre.leggauss(NODES)
_v = np.polynomial.legendre.legvander(_x, NODES)
_c = _v[:, :NODES]*_w[:, None]*(np.arange(NODES) + 0.5)                      # Legendre coefficients of the nodal values
_up = np.empty((NODES, NODES))                                               # int_-1^x P_k
_up[:, 0] = _x + 1
for _k in range(1, NODES):
    _up[:, _k] = (_v[:, _k+1] - _v[:, _k-1])/(2*_k + 1)
RUNNING = _up @ _c.T                                                         # integral from the start of the panel to every node


def panels(edges):
    """Nodes and half-widths of Gauss-Legendre panels; edges may be complex."""
    a, b = np.asarray(edges)[:-1], np.asarray(edges)[1:]
    h = (b - a)/2
    return (a + b)[:, None]/2 + h[:, None]*_x, h


def running(values, h, start):
    """Integral of the nodal values from the first edge to every node, and to the last edge."""
    whole = h*(values @ _w)
    before = start + np.concatenate([[0], np.cumsum(whole)[:-1]])
    return before[:, None] + h[:, None]*(values @ RUNNING.T), start + whole.sum()


class Orbit:
    def __init__(self, p, e):
        if p <= 6 + 2*e:
            raise ValueError("the orbit falls in")
        self.p, self.e = p, e
        self.energy = np.sqrt(((p - 2)**2 - 4*e*e)/(p*(p - 3 - e*e)))
        self.momentum = p/np.sqrt(p - 3 - e*e)
        self.periastron = p/(1 + e)
        gap = np.sqrt(p - 6 - 2*e)                                          # width in chi of the circling near periastron
        if e < 1:
            self.split, last = p/(1 - e) if e else p, np.pi
        else:
            self.split = max(4*self.periastron, 30.)
            last = np.arccos((p/self.split - 1)/e)
        n = max(12, int(24*min(e, 8)))
        edges = [0.]
        while edges[-1] < last:
            edges.append(edges[-1] + min(0.6*np.hypot(gap, edges[-1]), last/n))
        edges = np.array(edges)*last/edges[-1]
        chi, h = panels(edges)
        c = 1 + e*np.cos(chi)
        root = np.sqrt(gap*gap + 2*e*(1 - np.cos(chi)))
        self.rate = p*p*np.sqrt((p - 2)**2 - 4*e*e)/((p - 2*c)*c*c*root)    # dt/dchi
        self.t, self.time = running(self.rate, h, 0.)
        self.phi, self.angle = running(np.sqrt(p)/root, h, 0.)
        self.r, self.weight = p/c, h[:, None]*_w*self.rate                  # dt of every node
        self.speed = p*e*np.sin(chi)/(c*c)/self.rate                        # dr/dt

    @classmethod
    def unbound(cls, periastron, velocity):
        """Orbit with the given periastron and velocity at infinity."""
        gamma2 = 1/(1 - velocity**2)
        l2 = periastron**2*(gamma2/(1 - 2/periastron) - 1)
        if velocity == 0:
            return cls(2*periastron, 1.)
        # e from E^2(p, e) = gamma2 with p = periastron (1 + e)
        roots = np.roots([gamma2 - 1, 2, -l2, 2*l2])
        r1 = min(roots.real)                                                 # = p/(1 - e) < 0
        e = (periastron - r1)/(-r1 - periastron)
        return cls(periastron*(1 + e), e)

    def depth(self, w, corner):
        """Length of the rays beyond which the integrand is below exp(-40): |integrand| ~ exp(-w (dt/dr -+ dx/dr) |Im r|)."""
        return 40/(w*(self.rates(corner)[0] - 1/(1 - 2/corner)))

    def waves(self, l, w):
        """Waves that reach as far as this orbit needs."""
        corner = max(60., 3/w, 1.05*self.split)
        return Waves(l, w, corner, 1.01*self.depth(w, corner) if self.e >= 1 else 0.)

    def rates(self, r):
        """dt/dr and dphi/dr on the outgoing half, analytic in r."""
        e2, l2 = self.energy**2, self.momentum**2
        ur = np.sqrt(e2 - (1 - 2/r)*(1 + l2/r**2))
        return self.energy/((1 - 2/r)*ur), self.momentum/(r**2*ur)

    def stretch(self, edges, t0, phi0):
        """r, t, phi, dt and dr/dt at the nodes of panels in r that begin at (t0, phi0), and the last t and phi."""
        r, h = panels(edges)
        dt, dphi = self.rates(r)
        t, t1 = running(dt, h, t0)
        phi, phi1 = running(dphi, h, phi0)
        return (r, t, phi, h[:, None]*_w*dt, 1/dt), t1, phi1


def harmonic(l, m):
    """Y_lm and its theta derivative on the equator at phi = 0."""
    if m < 0:
        return tuple((-1)**m*v for v in harmonic(l, -m))

    def y(m):
        if m > l:
            return 0.
        return np.sqrt((2*l + 1)/(4*np.pi)*np.exp(gammaln(l - m + 1) - gammaln(l + m + 1)))*lpmv(m, l, 0.)
    return y(m), np.sqrt((l - m)*(l + m + 1))*y(m + 1)


def source(orbit, l, m, w, r, speed, u, du):
    """int dx S X exp(i m phi) at the moment when the body is at r with dr/dt = speed; u, du: X and dX/dx there."""
    a, b, c = strength(orbit, l, m, r, speed)
    return a*u + b*du + 1j*w*c*u


def strength(orbit, l, m, r, speed):
    """a, b, c in  S = [a delta(x - x_p) - b delta'(x - x_p)] exp(-i m phi) - d/dt [c delta(x - x_p) exp(-i m phi)]."""
    energy, momentum, f = orbit.energy, orbit.momentum, 1 - 2/r
    y, dy = harmonic(l, m)
    if (l + m) % 2:                                                          # S = -(2 r/n) f (d_r P_t - d_t P_r), integrated by parts
        k = 32*np.pi/(l*(l + 1)*(l - 1)*(l + 2))*momentum/r**2*dy
        return k*f, k*r, k*r*speed/f
    lam = (l - 1)*(l + 2)/2                                                  # Hopper and Evans (2010), equations (5.8), (B1), (B2)
    big, up = lam + 3/r, speed*energy/f                                      # up = dr/dtau
    qtt, qrr = 8*np.pi*energy/(r*r*f)*y, 8*np.pi*f/(energy*r*r)*up**2*y
    qr = 16*np.pi/(l*(l + 1))*momentum/energy*f/r**2*up*(-1j*m)*y
    flat = 8*np.pi*momentum**2/energy*f/r**4*y
    sharp = 32*np.pi/((l - 1)*l*(l + 1)*(l + 2))*momentum**2/energy*f/r**2*(l*(l + 1)/2 - m*m)*y
    g = (((lam + 1)*(lam*r + 6)*r + 3)*qrr - f*f*(lam*(lam + 1)*r*r + 6*lam*r + 15)*qtt)/((lam + 1)*r*big**2) \
        + 2*f/big*qr + r*f*f/((lam + 1)*big)*flat - f/r*sharp
    d = r*r*f*(f*f*qtt - qrr)/((lam + 1)*big)
    return -g/f - 2*d/(f*r)**2, d/f**2, 0.


def amplitudes(waves, orbit, m):
    """Z_out and Z_in for one frequency; for a bound orbit the integrals over one radial period."""
    l, w = waves.l, waves.w
    parity = "axial" if (l + m) % 2 else "polar"
    pieces = [((orbit.r, orbit.t, orbit.phi, orbit.weight, orbit.speed), 0)]
    if orbit.e >= 1:
        steps = int(np.ceil(max(np.log(waves.corner/orbit.split)/0.35, 1)))
        edges = [orbit.split]
        for e in orbit.split*(waves.corner/orbit.split)**(np.arange(1, steps + 1)/steps):
            turns = w*(e - edges[-1])*max(orbit.rates(e)[0], orbit.rates(edges[-1])[0])
            edges += list(np.linspace(edges[-1], e, int(np.ceil(turns/6)) + 1)[1:])
        part, t1, phi1 = orbit.stretch(edges, orbit.time, orbit.angle)
        pieces.append((part, 0))
        for ray in (1, -1):
            part, _, _ = orbit.stretch(waves.corner + 1j*ray*np.linspace(0, orbit.depth(w, waves.corner), 15), t1, phi1)
            pieces.append((part, ray))
    total = np.zeros(2, complex)
    for (r, t, phi, dt, speed), ray in pieces:
        x = [part(r.ravel(), parity, ray) for part in (waves.out, waves.inn)]
        for sign in ((1, -1) if ray == 0 else (ray,)):
            phase = np.exp(1j*sign*(w*t - m*phi))*dt
            for k, (u, du) in enumerate(x):
                total[k] += np.sum(phase*source(orbit, l, m, w, r, sign*speed, u.reshape(r.shape), du.reshape(r.shape)))
    return total


def flux(l):
    """(l+2)!/(l-2)!/(64 pi): energy per unit time = flux(l) |dPsi/dt|^2, summed over m."""
    return (l - 1)*l*(l + 1)*(l + 2)/(64*np.pi)
