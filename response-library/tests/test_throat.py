"""The wormhole throat junction (eco_library.throat, docs/JUNCTION.md): coefficient, limits, algebra, conventions.

Analytic properties of the perfect-fluid-shell coefficient, identity of both prescriptions with the notebook's code,
the throat algebra in its pole-free form against the notebook's wh_seam_transfer, and the sign convention of the jump
checked against the frozen time-domain solver on a flat line.
"""
import json
import math
import unittest
import warnings
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from eco_library import modes, throat, transfer
from eco_library.baseline_runtime import load_frozen_runtime
from eco_library.solvers import run_td

RADII = (2.0005, 2.005, 2.02, 2.05)
CENSUS = Path(__file__).resolve().parents[1]/"results"/"checks"/"wh-pole-census.json"


class CoefficientTests(unittest.TestCase):
    def test_values_at_the_library_points(self):
        expected = {2.0005: -2.498750468594633e-4, 2.005: -2.487547e-3, 2.02: -9.802960e-3, 2.05: -2.379536e-2}
        for r0, lam in expected.items():
            self.assertAlmostEqual(throat.throat_lambda(r0)/lam, 1., places=6)
            self.assertAlmostEqual(throat.throat_lambda(r0, "yxm-printed"), 2*(r0-1)/r0**2, places=15)

    def test_shell_identity_and_limits(self):
        for r0 in (2.0005, 2.05, 3., 4., 10., 1e3):
            s = throat.shell(r0)
            lam = throat.throat_lambda(r0)
            self.assertAlmostEqual(lam, 4*math.pi*math.sqrt(s["f0"])*s["sigma"], places=14)
            self.assertAlmostEqual(lam, -2*s["f0"]/r0, places=14)          # -[R']/r0, [R'] = 2 f0
            self.assertLess(lam, 0.)
            # the background shell: sigma < 0 (exotic), p > 0
            self.assertLess(s["sigma"], 0.)
            self.assertGreater(s["p"], 0.)
        self.assertAlmostEqual(throat.throat_lambda(2+1e-9)/(-1e-9/2), 1., places=6)   # -> -(r0-2M)/(2M^2)
        grid = np.linspace(2.01, 20., 20000)
        values = np.array([throat.throat_lambda(r) for r in grid])
        self.assertAlmostEqual(grid[np.argmin(values)], 4., places=2)                      # minimum at r0 = 4M
        self.assertAlmostEqual(values.min(), -.25, places=7)
        self.assertAlmostEqual(throat.throat_lambda(1e6)*1e6, -2., places=5)                # -> -2/r0

    def test_the_two_prescriptions_differ_by_the_dropped_pressure_term(self):
        """2/r0 (delta T_13 = 0, Yang-Xia-Miao A.21) = Lambda_fluid + 16 pi sqrt(f0) p; the printed value is neither."""
        for r0 in RADII + (3., 5.):
            s = throat.shell(r0)
            self.assertAlmostEqual(throat.throat_lambda(r0)+16*math.pi*math.sqrt(s["f0"])*s["p"], 2/r0, places=14)
            self.assertGreater(abs(throat.throat_lambda(r0, "yxm-printed")-2/r0), 1e-3)

    def test_refuses_unknown_prescriptions_and_radii(self):
        with self.assertRaises(ValueError):
            throat.throat_lambda(2.05, "printed")
        for bad in (2., 1.5, float("nan")):
            with self.assertRaises(ValueError):
                throat.throat_lambda(bad)


class AlgebraTests(unittest.TestCase):
    w = np.linspace(.001, 2.5, 4001)

    def test_flux_parity_and_eigenvalues_on_the_real_axis(self):
        for r0 in RADII:
            for prescription in throat.PRESCRIPTIONS:
                lam = throat.throat_lambda(r0, prescription)
                r, t = throat.throat_coefficients(self.w, lam)
                np.testing.assert_allclose(np.abs(r)**2+np.abs(t)**2, 1., atol=1e-14)
                np.testing.assert_allclose(r-t, -1., atol=1e-14)                 # odd parity: Psi(0) = 0
                np.testing.assert_allclose(throat.even_eigenvalue(self.w, lam), r+t, atol=1e-14)
                # the jump itself: Psi = e^{iwx} + r e^{-iwx} (x<0), t e^{iwx} (x>0)
                np.testing.assert_allclose(1j*self.w*t-(1j*self.w*(1-r)), lam*t, atol=1e-13)

    def test_isolated_throat_pole_cancels_in_the_interface_coefficient(self):
        for r0 in RADII:
            lam = throat.throat_lambda(r0)
            z0 = -1j*lam/2                                                   # 2 i z0 = Lambda, upper half plane
            self.assertGreater(z0.imag, 0.)
            for R_far in (.3-.2j, -.7+.1j):
                value = throat.interface_reflection(z0, lam, R_far)
                self.assertTrue(np.isfinite(value))
                self.assertAlmostEqual(complex(value), -(1+2*R_far)/R_far, places=12)     # the limit at 2iz = Lambda
                near = z0+1e-3*abs(lam)
                r, t = throat.throat_coefficients(near, lam)
                naive = r+t**2*R_far/(1-r*R_far)
                self.assertAlmostEqual(abs(throat.interface_reflection(near, lam, R_far)-naive)/abs(naive), 0., places=9)
                self.assertLess(abs(throat.interface_reflection(z0+1e-9*abs(lam), lam, R_far)-value)/abs(value), 1e-7)

    def test_pole_free_forms_equal_the_frozen_formula(self):
        rng = np.random.default_rng(3)
        z = self.w+1j*.006
        R_far = .9*np.exp(2j*math.pi*rng.random(z.size))
        for r0 in RADII:
            for prescription in throat.PRESCRIPTIONS:
                lam = throat.throat_lambda(r0, prescription)
                r, t = throat.throat_coefficients(z, lam)
                np.testing.assert_allclose(throat.interface_reflection(z, lam, R_far), r+t**2*R_far/(1-r*R_far),
                                           rtol=1e-11)


class FrozenEquivalenceTests(unittest.TestCase):
    def test_production_prescription_is_the_notebook_coefficient(self):
        rt = load_frozen_runtime()
        cfg = rt["Config"](dx=.2)
        for r0 in RADII:
            *_, meta = rt["wormhole_grid"](r0, cfg=cfg, dx=.2, x_left=-20., x_right=20.)
            self.assertEqual(meta["throat_Lambda"], throat.throat_lambda(r0))

    def test_both_residuals_are_the_notebook_residual(self):
        """The notebook's residual uses the production coefficient by default and the printed one when given it (its
        check against the published table)."""
        frozen = modes.runtime()["wh_pole_residual"]
        for w in (.25-.0001j, .4254-.0269j, .7-.2j):
            for parity in ("even", "odd"):
                self.assertEqual(modes.wh_residual(w, 2.005, parity), frozen(complex(w), 2.005, parity, 2, 1.))
                self.assertEqual(modes.wh_residual(w, 2.005, parity, "yxm-printed"),
                                 frozen(complex(w), 2.005, parity, 2, 1., throat.throat_lambda(2.005, "yxm-printed")))

    def test_seam_transfer_reproduces_the_notebook_one_for_both_coefficients(self):
        """Away from z = -i Lambda/2 the notebook's form (with the factor 1/(2iz - Lambda)) and the library's pole-free
        form agree for either sign of Lambda."""
        rt = transfer.runtime()
        z = np.linspace(.02, 1.5, 120)+1j*.006
        seam = transfer.seam_of("WH", {"r0_over_M": 2.005})
        sc = rt["make_seam_scattering"](z, seam, 95.-seam, -65., step=.025, outer_X=400.)
        for prescription in (throat.PRODUCTION, "yxm-printed"):
            lam = throat.throat_lambda(2.005, prescription)
            frozen = rt["wh_seam_transfer"](sc, sc, lam)
            ours = throat.seam_transfer(sc, lam, rt["_scattering_return"])
            for key in ("K", "R_eff", "loop", "first", "K_even", "K_odd", "loop_even", "loop_odd",
                        "even_pole_denominator", "odd_pole_denominator", "r_delta", "t_delta", "opposite_first"):
                np.testing.assert_allclose(ours[key], frozen[key], rtol=1e-10, atol=1e-14,
                                           err_msg=f"{prescription} {key}")

    def test_parity_decomposition_of_the_production_transfer(self):
        """The one-sided source is the half-sum of the even and odd parity solutions: K = (K_even + K_odd)/2."""
        rt = transfer.runtime()
        for r0 in (2.005, 2.02):
            z = np.linspace(0., 1.5, 151)+1j*abs(throat.throat_lambda(r0))/2    # through 2 i z = Lambda at z = 0
            seam = transfer.seam_of("WH", {"r0_over_M": r0})
            sc = rt["make_seam_scattering"](z, seam, 95.-seam, -65., step=.025, outer_X=400.)
            out = throat.seam_transfer(sc, throat.throat_lambda(r0), rt["_scattering_return"])
            self.assertTrue(np.all(np.isfinite(out["K"])) and np.all(np.isfinite(out["K_even"])))
            np.testing.assert_allclose(out["K"], .5*(out["K_even"]+out["K_odd"]), rtol=1e-10, atol=1e-13)


class TimeDomainConventionTests(unittest.TestCase):
    """The frozen evolve_wave applies Psi_x(0+) - Psi_x(0-) = Lambda Psi(0) with the sign of eco_library.throat.

    On a flat line a left-moving pulse f(t + x) hits the junction; the reflected wave g(t - x) obeys
    g' = -(Lambda/2)(f + g) and the transmitted wave is f + g.  For Lambda > 0 the kernel decays; an isolated
    attractive junction (Lambda < 0) has the growing mode e^{|Lambda| t/2} (the upper-half-plane pole of r).  In the
    wormhole the exterior potentials remove it (docs/JUNCTION.md section 6); here it fixes the sign."""

    @staticmethod
    def evolve(lam, dx=.05, t_max=70., xs=25., sigma=2., xo=20.):
        rt = load_frozen_runtime()
        n = int(round(60/dx))
        x = dx*np.arange(-n, n+1)
        with warnings.catch_warnings():       # the isolated attractive junction grows (and is flagged) by design
            warnings.simplefilter("ignore", UserWarning)
            t, rec, meta = rt["evolve_wave"](x, np.zeros_like(x), t_max=t_max, cfl=.35, pulse_center=xs, pulse_width=sigma,
                                             extraction_points={"right": xo, "left": -xo}, left_bc="outgoing",
                                             sample_every=1, interface_jump={"x": 0., "Lambda": lam},
                                             initial_direction="left")
        f = lambda s: np.exp(-(s-xs)**2/(2*sigma**2))
        sol = solve_ivp(lambda s, g: -.5*lam*(f(s)+g), (0., t_max), [0.], rtol=1e-12, atol=1e-15,
                        dense_output=True)
        g = lambda s: np.where(s > 0, sol.sol(np.maximum(s, 0.))[0], 0.)
        right = f(t+xo)+g(t-xo)
        left = f(t-xo)+g(t-xo)
        return t, rec, right, left, meta

    def test_repulsive_and_attractive_junctions_follow_the_analytic_solution(self):
        for lam in (.3, -.3):
            t, rec, right, left, meta = self.evolve(lam)
            scale = max(1., float(np.max(np.abs(left))))
            self.assertLess(float(np.max(np.abs(rec["right"]-right)))/scale, 2e-5, msg=lam)
            self.assertLess(float(np.max(np.abs(rec["left"]-left)))/scale, 2e-5, msg=lam)
            if lam < 0:
                late = (t > 55.) & (t < 68.)
                rate = np.polyfit(t[late], np.log(np.abs(rec["left"][late])), 1)[0]
                self.assertAlmostEqual(rate, abs(lam)/2, places=3)

    def test_the_opposite_sign_convention_is_excluded(self):
        t, rec, right, left, _ = self.evolve(-.3)
        _, _, right_flipped, left_flipped, _ = self.evolve(.3)
        self.assertGreater(float(np.max(np.abs(rec["left"]-left_flipped))), .5)


class TimeDomainMetadataTests(unittest.TestCase):
    """A time-domain record names the coefficient it used, and only that one: scope, formula and reference."""

    def test_each_prescription_is_described_by_its_own_metadata(self):
        for prescription in throat.PRESCRIPTIONS:
            meta = run_td("WH", {"r0_over_M": 2.05}, dx=.5, t_end=10., throat_prescription=prescription)["metadata"]
            described = throat.describe(prescription)
            self.assertEqual(meta["throat_prescription"], prescription)
            self.assertEqual(meta["throat_Lambda"], throat.throat_lambda(2.05, prescription))
            self.assertEqual(meta["throat_formula"], described["formula"])
            self.assertIn(described["model"], meta["throat_reference"])
            if prescription == throat.PRODUCTION:
                self.assertIn("perfect-fluid shell", meta["model_scope"])
                self.assertNotIn("HISTORICAL", meta["model_scope"])
            else:
                self.assertIn("HISTORICAL", meta["model_scope"])
                self.assertIn(described["formula"], meta["model_scope"])
                self.assertNotIn("-2(r0-2M)", meta["model_scope"])


class CensusSeedTests(unittest.TestCase):
    """The production starting points are the census selection (two lowest-Re roots per parity at r0/M = 2.0005)."""

    def test_production_even_seeds_are_the_census_selection(self):
        census = json.loads(CENSUS.read_text(encoding="utf8"))
        self.assertTrue(census["all_complete"])
        lowest = census["lowest_two_per_parity"]
        fluid = [complex(*w) for w in lowest[throat.PRODUCTION]["2.0005"]["even"]]
        for key, w in zip(("WH-even-0", "WH-even-2"), fluid):
            self.assertLess(abs(modes.WH_PRODUCTION_EVEN_SEEDS[key]-w), 1e-9*abs(w), msg=key)

    def test_historical_seeds_are_the_census_selection_of_their_prescription(self):
        lowest = json.loads(CENSUS.read_text(encoding="utf8"))["lowest_two_per_parity"]
        frozen = modes.wh_seeds("yxm-printed")
        for key, parity, n in (("WH-even-0", "even", 0), ("WH-odd-1", "odd", 0), ("WH-even-2", "even", 1),
                               ("WH-odd-3", "odd", 1)):
            self.assertLess(abs(frozen[key]-complex(*lowest["yxm-printed"]["2.0005"][parity][n])), 1e-9, msg=key)
        for key, n in (("WH-odd-1", 0), ("WH-odd-3", 1)):     # the odd condition does not contain Lambda
            self.assertLess(abs(frozen[key]-complex(*lowest[throat.PRODUCTION]["2.0005"]["odd"][n])), 1e-9, msg=key)

    def test_baseline_selection_is_the_production_census_selection(self):
        """The corrected stage-1 notebook selects the census's two lowest roots per parity (its own solver, rtol 1e-9)."""
        lowest = json.loads(CENSUS.read_text(encoding="utf8"))["lowest_two_per_parity"][throat.PRODUCTION]["2.0005"]
        baseline = {f"WH-{s['family']}-{s['index']}": s["omega"] for s in modes.frozen_seeds("WH")}
        for key, parity, n in (("WH-even-0", "even", 0), ("WH-odd-1", "odd", 0), ("WH-even-2", "even", 1),
                               ("WH-odd-3", "odd", 1)):
            w = complex(*lowest[parity][n])
            self.assertLess(abs(baseline[key]-w), 1e-9*abs(w), msg=key)

    def test_production_seeds_solve_the_production_condition(self):
        for key, w in modes.wh_seeds().items():
            self.assertLess(abs(modes.wh_residual(w, modes.WH_FIDUCIAL, key.split("-")[1])), 1e-6, msg=key)


if __name__ == "__main__":
    unittest.main()
