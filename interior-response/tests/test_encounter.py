"""Identities behind the waves: exact difference, energy of a line, bounds with a gap, finite circling, stable replacement of the loaded wall.  About a minute."""
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from stars import static_response
from interior.waves import Exterior, Grid, Level, through, transform
from encounter.objects import transfer
from encounter.radial import Waves, potential
from ladder import Body, rational
from limits import absorption, static_field
from whirl import beat


class Waves_(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.outside = Exterior(4.)

    def test_gravastar(self):
        """b from lambda at the surface against the matching of close-encounter/."""
        obj = ("GS", .25, .5)
        lam = rational(obj)
        for k in (30, 90, 150):
            w = self.outside.w[k]
            for p in ("polar", "axial"):
                mine = through(rational(obj, p)(np.array([-w*w])), self.outside.f[p][k:k+1])[0]
                self.assertAlmostEqual(abs(mine/transfer(obj, Waves(2, w), p) - 1), 0, delta=1e-8)
        self.assertGreater(static_response(lam(0.).real, 2, 4.), 0)

    def test_difference(self):
        """Exact difference of two responses, equation (2)."""
        e, a, b = self.outside.f["polar"], .3, -.2 + .1j
        w = e[:, 1]*e[:, 2] - e[:, 0]*e[:, 3]
        np.testing.assert_allclose(through(b, e) - through(a, e), -w*(b - a)/((e[:, 3] - a*e[:, 2])*(e[:, 3] - b*e[:, 2])), rtol=1e-9)

    def test_line(self):
        """Energy in a narrow line, equation (11), with Psi_H = 1."""
        z = .15 - 2e-5j
        lam, grid = Level(.1, z, 4., .5), Grid([(z.real, -z.imag)])
        e = np.column_stack([grid.finer(self.outside.f["polar"][:, k]) for k in range(4)])
        near = np.abs(grid.w - z.real) < .01
        b = through(lam(-grid.w**2), e)
        found = np.sum((grid.weight*grid.w**2*np.abs(b)**2)[near])
        self.assertAlmostEqual(found/(4*np.pi*-z.imag*abs(Waves(2, z.real).a_in)**2*z.real**2), 1, delta=.01)


    def test_modes_of_a_star(self):
        """The grid of a star resolves its narrow p modes: each adds the energy (11), and finer panels change nothing."""
        q = Body("n=1", .15)
        lines, outside, size = q.lines(), Exterior(q.R).f["polar"], []
        self.assertGreater(len(lines), 2)
        for least in (.8, .4):
            grid = Grid(lines, least=least)
            e, t = np.column_stack([grid.finer(outside[:, k]) for k in range(4)]), -grid.w**2
            b = through(q.polar(t), e)
            size.append(grid.energy(b))
            for w, g in lines[1:3]:
                j = int(np.argmin(np.abs(q.polar.w - w)))
                near = np.abs(grid.w - w) < 300*g                           # elsewhere the f mode moves if the level is taken away
                added = np.sum((grid.weight*grid.w**2*np.abs(b - through(q.polar(t, [j]), e))**2)[near])
                self.assertAlmostEqual(added/(4*np.pi*g*abs(Waves(2, w).a_in)**2*w**2), 1, delta=.01)
        self.assertAlmostEqual(size[1]/size[0], 1, delta=1e-7)


class Interior(unittest.TestCase):
    def test_gap(self):
        """What lies beyond the last known level: bounds (13) and the disc at complex t for random positive strengths."""
        rng = np.random.default_rng(2)
        for _ in range(200):
            x, p = 1 + rng.exponential(3, 6), rng.dirichlet(np.ones(6))
            w2 = rng.uniform(.01, .95)
            r = np.sum(p*x/(x - w2))
            self.assertTrue(1 <= r <= 1/(1 - w2) + 1e-12)
            t = rng.uniform(.1, 5)*np.exp(1j*rng.uniform(.1, 3))
            c, end = np.sum(p*x/(x + t)), 1/(1 + t)                          # between the arc from 1 to 1/(1 + t) and its chord
            self.assertLessEqual(abs(c - (.5 + .5j/np.tan(np.angle(t)))), .5/np.sin(np.angle(t)) + 1e-12)
            self.assertGreaterEqual(((c - 1)*np.conj(end - 1)).imag, -1e-12)

    def test_circling(self):
        """Formula (16) against the integral over the spectrum of a finite wave train and a resonance."""
        g, d, T = .02, .07, 90.
        w = np.linspace(-60, 60, 1200001)
        full = np.sum((T*np.sinc(w*T/2/np.pi))**2/((w - d)**2 + g*g))*(w[1] - w[0])/(2*np.pi)
        limit = dict(ratio=1., frequency=.3)
        self.assertAlmostEqual(beat(limit, T, complex(.3 + d, -g))**2*T/(g*g + d*d)/full, 1, delta=1e-5)

    def test_replacement(self):
        """A surface with inertia at r_s carries the static response and the norm of the object: the waves between r_s and the edge give lambda and its slope back."""
        B, slope, edge, rs = -20., 1.4, 3., 2.5
        y, dy = static_field(B, edge)
        q = np.linspace(rs, edge, 20001)
        f = static_field(B, q)[0]**2/(1 - 2/q)
        inside = slope*y**2 - np.sum((f[1:] + f[:-1])/2)*(q[1] - q[0])
        u, du = static_field(B, rs)
        lam = []
        for t in (-1e-4, 1e-4):
            v = solve_ivp(lambda r, z: [z[1]/(1 - 2/r), (potential(2, r, "polar") + t)*z[0]/(1 - 2/r)], (rs, edge), [1., du/u + inside/u**2*t], rtol=1e-12, atol=1e-14).y[:, -1]
            lam.append(v[1]/v[0])
        self.assertAlmostEqual((lam[0] + lam[1])/2, dy/y, delta=1e-6)
        self.assertAlmostEqual((lam[1] - lam[0])/2e-4, slope, delta=1e-5)

    def test_late_times(self):
        """The transform to time holds at any time: a Gaussian line, whose transform is known, and a narrow resonance against a much finer grid."""
        grid = Grid([])
        u = np.array([-400., 0., 150., 700., 5000.])
        f = transform(grid, np.exp(-(grid.w - .39)**2/.005)[:, None], u)[:, 0]
        exact = np.sqrt(.005/np.pi)/2*np.exp(-.39j*u - .005*u**2/4)
        np.testing.assert_allclose(f, exact, atol=1e-7)
        line = lambda g: (1/(g.w - .1 + 1e-4j))[:, None]                     # noqa: E731
        coarse, fine = (transform(g, line(g), u) for g in (Grid([(.1, 1e-4)]), Grid([(.1, 1e-4)], least=.2)))
        np.testing.assert_allclose(coarse, fine, atol=1e-6)

    def test_absorption(self):
        """A partly reflecting surface absorbs (1 - rho)/(1 + rho) of what the hole does at low frequency and as much as the hole on average over its resonances."""
        low, mean = absorption((-100., None))["ratio"], absorption((-100., .05))["ratio"]
        for rho in (.5, -.5, .9):
            self.assertAlmostEqual(low[str(rho)]*(1 + rho)/(1 - rho), 1, delta=.02)
            self.assertAlmostEqual(mean[str(rho)], 1, delta=.05)


if __name__ == "__main__":
    unittest.main()
