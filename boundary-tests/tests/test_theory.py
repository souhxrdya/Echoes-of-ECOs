"""Both moment identities in closed form for a sphere in flat space, the case l = 0 where the second one fails, and the
map from the static master field to the metric."""
import unittest

import sympy as sp

w, s, a, x1, xo, z, g = sp.symbols("w s a x_1 x_o zeta gamma", positive=True)


def outgoing(x):
    return sp.exp(sp.I*w*x)*(1 + 3*sp.I/(w*x) - 3/(w*x)**2)


def regular(x):
    return (3/(w*x)**2 - 1)*sp.sin(w*x) - 3/(w*x)*sp.cos(w*x)


def moments(residual):
    """Coefficients of s^0 and s^1 of the Laplace transform, s = -i w."""
    expansion = sp.series(sp.simplify(residual.subs(w, sp.I*s)), s, 0, 2).removeO()
    expansion = sp.expand(expansion)
    return sp.simplify(expansion.coeff(s, 0)), sp.simplify(expansion.coeff(s, 1))


class FlatSphere(unittest.TestCase):
    """Data Pi = delta(x - x1), g = gamma delta(x - x1); U = x^3, D = x^-2, N = 1/(5 xo^2 x1^2), J_g/J_Pi = gamma."""
    N = 1/(5*xo**2*x1**2)

    def residual(self, kappa):
        x = sp.symbols("x", positive=True)
        jump = sp.simplify(sp.diff(regular(x), x)*outgoing(x) - regular(x)*sp.diff(outgoing(x), x))
        return kappa*outgoing(xo)*outgoing(x1)*(1 - sp.I*w*g)/jump

    def test_reflecting_sphere(self):
        zeroth, first = moments(self.residual(-regular(a)/outgoing(a)))
        b = -a**5                                                             # U + B D = 0 at x = a
        self.assertEqual(sp.simplify(zeroth - b*self.N), 0)
        self.assertEqual(sp.simplify(first - self.N*g*b), 0)                  # nothing absorbs, here or in the reference

    def test_absorbing_sphere(self):
        x = sp.symbols("x", positive=True)
        slope = lambda f: sp.diff(f(x), x).subs(x, a) + sp.I*w/z*f(a)          # u' = -i w u/zeta at x = a
        zeroth, first = moments(self.residual(-slope(regular)/slope(outgoing)))
        b = sp.Rational(3, 2)*a**5                                             # zero slope of U + B D at x = a
        absorbed = (a**3 + b/a**2)**2/z
        self.assertEqual(sp.simplify(zeroth - b*self.N), 0)
        self.assertEqual(sp.simplify(first - self.N*(g*b - absorbed/5)), 0)

    def test_monopole_is_excluded(self):
        """For l = 0 the decaying solution is constant: the integral is static, the first moment depends on the observer."""
        residual = -sp.sin(w*a)/w*sp.exp(sp.I*w*(xo + x1 - a))
        zeroth, first = moments(residual)
        self.assertEqual(sp.simplify(zeroth + a), 0)
        self.assertEqual(sp.simplify(first - a*(xo + x1 - a)), 0)


class Metric(unittest.TestCase):
    def test_static_master_solutions_give_vacuum_metrics(self):
        """h0 = f d(r Psi)/dr solves the static axial vacuum equation h0'' = (6 r - 4) h0/(r^2 (r - 2)) for every static Psi."""
        r = sp.symbols("r", positive=True)
        psi, f = sp.Function("psi")(r), 1 - 2/r
        wave = f*sp.diff(f*sp.diff(psi, r), r) - f*(6/r**2 - 6/r**3)*psi
        second = sp.solve(wave, sp.diff(psi, r, 2))[0]
        third = sp.diff(second, r).subs(sp.diff(psi, r, 2), second)
        h0 = f*sp.diff(r*psi, r)
        left = sp.diff(h0, r, 2) - (6*r - 4)*h0/(r**2*(r - 2))
        self.assertEqual(sp.simplify(left.subs(sp.diff(psi, r, 3), third).subs(sp.diff(psi, r, 2), second)), 0)
        self.assertEqual(sp.simplify(h0.subs(psi, r**3).doit() - 4*r**2*(r - 2)), 0)


if __name__ == "__main__":
    unittest.main()
