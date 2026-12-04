"""The interpolation term as the atlas reads it (re-audit I2-F4): a stable component's terms and the packet amplitude's
uncertainty, each against the stage-3 rule it must agree with (ringing.component_terms; classify's packet terms).
The stage-3 side of the term is tested in signatures/tests/test_closure_interp.py.  Synthetic inputs only."""
import unittest

from eco_atlas import atlas
from eco_signatures import ringing


def _c(its="ASSESSED", itp=4e-9, cs="ASSESSED"):
    """A stable component as signatures._ringing stores it (the same record as test_closure_interp._c)."""
    lad = {"state": "CONVERGED", "sigma_num": 1e-8, "levels": [0.4, 0.4, 0.4], "p_obs": 2.0}
    return {"omega": [0.4, -0.05], "re": dict(lad), "im": dict(lad), "sigma_method_re": 1e-9, "sigma_method_im": 1e-9,
            "controls_state": cs, "sigma_controls_re": 2e-9, "sigma_controls_im": 2e-9, "interp_state": its,
            "sigma_interp_re": itp, "sigma_interp_im": itp}


def _pulses(itp):
    """A pulse record with one packet (the same record as test_closure_interp.PacketAmplitudeInterp.pu)."""
    p = {"t": 300.0, "amplitude_over_A_ref": 1e-3, "sigma_method_amplitude_over_A_ref": 1e-9,
         "a_levels": {"state": "CONVERGED", "sigma_num": 1e-9, "levels": [1e-3] * 3, "p_obs": 2.0}}
    out = {"search_state": "COMPLETED", "pulses": [p], "controls": {"state": "ASSESSED", "sum_rel_da": [1e-6]}}
    if itp is not None:
        out["interpolation"] = itp
    return out


class ComponentTerms(unittest.TestCase):
    def test_the_atlas_reads_the_same_terms(self):
        u, basis = atlas._comp_terms(_c(), "re")
        self.assertEqual(basis, "COMPLETE")
        self.assertAlmostEqual(u, 7e-9, delta=1e-24)
        u, basis = atlas._comp_terms(_c(its="NOT_ASSESSED"), "re")
        self.assertEqual(basis, "REFINEMENT_ONLY")
        self.assertAlmostEqual(u, 3e-9, delta=1e-24)
        for c in (_c(its="LOST_IN_INTERPOLATION"), _c(itp=None), _c(cs="LOST_IN_CONTROL")):
            self.assertEqual(atlas._comp_terms(c, "re"), (None, "UNQUANTIFIED"))
        self.assertEqual(atlas.comp_basis(_c()), "COMPLETE")
        self.assertEqual(atlas.comp_basis(_c(its="NOT_ASSESSED")), "REFINEMENT_ONLY")
        self.assertEqual(atlas.comp_basis(_c(its="LOST_IN_INTERPOLATION")), "UNQUANTIFIED")
        for kw in ({}, {"its": "NOT_ASSESSED"}, {"its": "LOST_IN_INTERPOLATION"}, {"itp": None}):
            self.assertEqual(atlas._comp_terms(_c(**kw), "re"), ringing.component_terms(_c(**kw), "re"), kw)


class PacketAmplitudeInterp(unittest.TestCase):
    def test_atlas_amplitude_sigma(self):
        u, basis = atlas._amp_sigma({"pulses": _pulses({"state": "ASSESSED", "rel_da": [0.01]})}, 0)
        self.assertEqual(basis, "COMPLETE")
        self.assertAlmostEqual(u, 1e-9 + 1e-9 + 1e-6 * 1e-3 + 0.01 * 1e-3, delta=1e-18)
        for itp in (None, {"state": "NOT_ASSESSED"}):
            self.assertEqual(atlas._amp_sigma({"pulses": _pulses(itp)}, 0)[1], "REFINEMENT_ONLY")
        self.assertEqual(atlas._amp_sigma({"pulses": _pulses({"state": "ASSESSED", "rel_da": [None]})}, 0),
                         (None, "UNQUANTIFIED"))


if __name__ == "__main__":
    unittest.main()
