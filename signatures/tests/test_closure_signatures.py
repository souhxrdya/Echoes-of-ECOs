"""Adversarial tests of the closure-pass rules in signatures.py, cavity.py and qhlong.py.

Each test feeds the case that used to slip through (an unknown treated as zero, a large uncertainty passing as a
match, a changed pole called absent, a stale or mislabelled long-QH record accepted) and checks the honest state.
"""
import hashlib
import json
import math
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

from eco_signatures import cavity, evidence, numerics, paths, qhlong, rules, signatures


def _comp(**kw):
    c = {"omega": [0.3, -0.01], "quality": 15.0, "bh_qnm_like": False, "non_oscillatory": False,
         "matched_mode": None, "root_check": None}
    c.update(kw)
    return c


class MinusBH(unittest.TestCase):
    def test_unknown_uncertainty_is_not_a_match(self):
        self.assertEqual(signatures.minus_bh_state(0.0, 1.0, None), "UNQUANTIFIED")

    def test_large_uncertainty_is_uninformative_not_minus_bh(self):
        # |s| is within K_SIG u, but K_SIG u exceeds the registered tolerance: no MINUS_BH statement
        self.assertEqual(signatures.minus_bh_state(1e-3, 1.0, 1e-2), "UNINFORMATIVE")

    def test_precise_match(self):
        self.assertEqual(signatures.minus_bh_state(1e-5, 1.0, 1e-5), "MINUS_BH")

    def test_significant_difference(self):
        self.assertEqual(signatures.minus_bh_state(0.1, 1.0, 1e-3), "DIFFERENT")
        # above the tolerance but inside K_SIG u: not DIFFERENT
        self.assertEqual(signatures.minus_bh_state(2e-3, 1.0, 1e-3), "UNINFORMATIVE")


class CavityPoleTriState(unittest.TestCase):
    def test_states(self):
        cp = lambda **kw: signatures._cavity_pole(_comp(**kw), True)[0]
        self.assertIs(cp(matched_mode={"branch_id": "o1", "state": "CONSISTENT"}), True)
        # a matched pole in tension is a changed-or-different pole: undecided, never "not a pole"
        self.assertIsNone(cp(matched_mode={"branch_id": "o1", "state": "TENSION"}))
        self.assertIsNone(cp(matched_mode={"branch_id": "o1", "state": "SEEN_UNQUANTIFIED"}))
        self.assertIs(cp(root_check={"state": "CONFIRMED_POLE"}), True)
        self.assertIs(cp(root_check={"state": "CONFIRMED_POLE", "basis": "REFINEMENT_ONLY"}), True)
        # a solver that converges nowhere is a failed search, not a search that found no root
        self.assertIsNone(cp(root_check={"state": "NOT_CONFIRMED"}))
        self.assertIs(cp(root_check={"state": "ROOT_NEARBY_TENSION", "basis": "COMPLETE"}), False)
        self.assertIsNone(cp(root_check={"state": "ROOT_FOUND_COMPARISON_UNQUANTIFIED"}))
        self.assertIsNone(cp(root_check={"state": "AMBIGUOUS_FAMILY"}))
        self.assertIsNone(cp())                                        # unlisted, no root check: unknown
        self.assertIs(cp(bh_qnm_like=True), False)
        self.assertIs(cp(non_oscillatory=True), False)
        self.assertIs(signatures._cavity_pole(_comp(), False)[0], False)   # no reflecting surface


class RootState(unittest.TestCase):
    ex = {"state": "COMPUTED", "offset": [1e-9, 1e-9], "spread": [1e-10, 1e-10]}

    def test_unknowns_pass_through(self):
        self.assertEqual(cavity.root_state(None, 1e-6, 1e-6), "NOT_RUN")
        self.assertEqual(cavity.root_state({"state": "NOT_CONVERGED"}, 1e-6, 1e-6), "NOT_CONVERGED")
        self.assertEqual(cavity.root_state(self.ex, None, 1e-6), "UNQUANTIFIED")

    def test_real_and_imaginary_separately(self):
        self.assertEqual(cavity.root_state(self.ex, 1e-6, 1e-6), "LOOP_ROOT")
        ex = {**self.ex, "offset": [1e-9, 1e-4]}                        # Re fine, Im far outside its tolerance
        self.assertEqual(cavity.root_state(ex, 1e-6, 1e-6), "NOT_A_LOOP_ROOT")

    def test_one_step_below_the_criterion_is_not_convergence(self):
        # signature-rules/6 amendment: the steps of GS M/a = 0.40's start-radius x1.5 variant in the first /6 run.  Its
        # sixth step (9.8e-9) fell below CAVITY_NEWTON_STALL while not halving, which /5 accepted; the noise level of
        # the stall is about 1.6e-8, so the amended test refuses it
        steps = [5.5e-8, 2.3e-8, 2.4e-8, 2.2e-8, 4.3e-9, 9.8e-9, 5.4e-9, 1.5e-8, 1.3e-8, 2.4e-8, 3.4e-8, 4.0e-8,
                 9.4e-9, 1.8e-8, 1.1e-8, 1.8e-8]
        d = cavity.newton_stall(steps, 1e-12)
        self.assertEqual((d["state"], d["rule"]), ("NOT_CONVERGED", "STALL"))
        self.assertIsNone(d["iteration_uncertainty"])
        self.assertGreater(d["stall_level"], rules.CAVITY_NEWTON_STALL)
        self.assertEqual(d["largest_window_step"], 4.0e-8)
        # a window with a single step above the criterion is refused as well
        d = cavity.newton_stall([3e-9] * 15 + [1.2e-8], 1e-12)
        self.assertEqual(d["state"], "NOT_CONVERGED")
        self.assertLess(d["stall_level"], rules.CAVITY_NEWTON_STALL)    # recorded, but not what decides

    def test_stall_below_the_criterion_converges_with_its_largest_step(self):
        steps = [4e-9, 2e-11] + [5e-11, 9e-11, 1.4e-11, 5.1e-11, 5.7e-11, 5.5e-11, 7.8e-11] * 2
        d = cavity.newton_stall(steps, 1e-12)
        self.assertEqual((d["state"], d["rule"]), ("CONVERGED", "STALL"))
        w = steps[-rules.CAVITY_STALL_WINDOW:]
        self.assertEqual(d["iteration_uncertainty"], max(w))
        self.assertEqual(d["stall_level"], float(np.median(w)))

    def test_step_below_tol_converges_at_once(self):
        d = cavity.newton_stall([2.6e-13, 4.4e-18], 1e-12)
        self.assertEqual((d["state"], d["rule"], d["iteration_uncertainty"]), ("CONVERGED", "TOL", 2.6e-13))

    def test_incomplete_or_non_finite_iteration_is_not_convergence(self):
        self.assertEqual(cavity.newton_stall([1e-10] * (rules.CAVITY_NEWTON_ITERATIONS - 1), 1e-12)["rule"],
                         "INCOMPLETE")
        self.assertEqual(cavity.newton_stall([1e-10] * 15 + [float("nan")], 1e-12)["state"], "NOT_CONVERGED")
        self.assertEqual(cavity.newton_stall([], 1e-12)["state"], "NOT_CONVERGED")

    def test_first_order_label_domain(self):
        d = {"im_ratio": 1.0, "phase_residual": 0.0}
        self.assertTrue(cavity.first_order_label(d, 3.0).startswith("BELOW_Q_GATE"))
        self.assertEqual(cavity.first_order_label(d, 30.0), "CONSISTENT")
        self.assertEqual(cavity.first_order_label(None, 30.0), "NOT_APPLICABLE")
        self.assertIsNone(cavity.interpolation_shift(None, d))


class ControlSensitivity(unittest.TestCase):
    def _entry(self):
        t = np.linspace(0, 1, 11)
        return types.SimpleNamespace(res=[t * 0, t * 0, t * 0], t=t)

    def test_lost_observable_is_unknown_not_partial_sum(self):
        e = self._entry()
        w1 = types.SimpleNamespace(name="c1", level=2, residual_diff=np.full(11, 1.0))
        w2 = types.SimpleNamespace(name="c2", level=2, residual_diff=np.full(11, 2.0))
        cs = numerics.ControlSet("ASSESSED", "", [w1, w2])
        orig = numerics.get_controls
        numerics.get_controls = lambda entry: cs
        try:
            out = signatures.control_sensitivity(e, lambda y: {"x": None if y[0] > 1.5 else float(y[0]),
                                                                "y": float(y[0])})
        finally:
            numerics.get_controls = orig
        self.assertIsNone(out["sum_abs"]["x"])                       # c2 lost it: unknown, not 1.0
        self.assertEqual(out["lost"]["x"], ["c2"])
        self.assertAlmostEqual(out["sum_abs"]["y"], 3.0)

    def test_not_assessed(self):
        orig = numerics.get_controls
        numerics.get_controls = lambda entry: numerics.ControlSet("NOT_ASSESSED", "no controls")
        try:
            out = signatures.control_sensitivity(self._entry(), lambda y: {"x": 1.0})
        finally:
            numerics.get_controls = orig
        self.assertEqual(out["state"], evidence.NOT_ASSESSED)
        self.assertNotIn("sum_abs", out)


class OneToOne(unittest.TestCase):
    def test_assign(self):
        self.assertEqual(signatures._assign([100.0, 101.0], [100.4], 2.0), {0: 0})   # never both to one
        self.assertEqual(signatures._assign([100.0], [105.0], 2.0), {})


class PulseControls(unittest.TestCase):
    def test_lost_packet_makes_its_term_unknown(self):
        t = np.linspace(0, 500, 5001)
        e = types.SimpleNamespace(t=t, res=[t * 0] * 3)
        P = lambda tt, a: types.SimpleNamespace(t=tt, a=a)
        base = [P(200.0, 1.0), P(300.0, 0.5), P(400.0, 0.2)]
        ctrl = [P(200.1, 1.01), P(400.2, 0.2)]                       # the control loses the second packet
        calls = {"n": 0}

        def detect(t_, r, err, carrier, t_from, t_to, lv, floor):
            calls["n"] += 1
            return types.SimpleNamespace(pulses=base if calls["n"] == 1 else ctrl)
        w = types.SimpleNamespace(name="c1", level=2, residual_diff=np.zeros_like(t))
        orig = (numerics.get_controls, evidence.local_floor, signatures.pulses.detect)
        numerics.get_controls = lambda entry: numerics.ControlSet("ASSESSED", "", [w])
        evidence.local_floor = lambda entry, signal, width: types.SimpleNamespace(total=np.zeros_like(t))
        signatures.pulses.detect = detect
        try:
            out = signatures._pulse_controls(e, 2 * math.pi / 0.4, 100.0, [200.0, 300.0, 400.0])
        finally:
            numerics.get_controls, evidence.local_floor, signatures.pulses.detect = orig
        self.assertIsNone(out["sum_abs_dt"][1])
        self.assertAlmostEqual(out["sum_abs_dt"][0], 0.1, places=9)
        self.assertAlmostEqual(out["sum_abs_dt"][2], 0.2, places=9)
        self.assertEqual(out["packet_structure_changed_by"], ["c1"])


class LongQHHelpers(unittest.TestCase):
    def test_grouped_construction_term(self):
        per = {v: 1.0 for v in qhlong.CONSTRUCTION}
        self.assertAlmostEqual(qhlong._grouped(per), float(len(qhlong.CONSTRUCTION_GROUPS)))
        per["lowfreq"] = None
        self.assertIsNone(qhlong._grouped(per))                       # unknown is never zero

    def test_fwhm(self):
        t = np.linspace(-50, 50, 2001)
        s = 7.0
        env = np.exp(-t ** 2 / (2 * s * s))
        j = int(np.argmax(env))
        self.assertAlmostEqual(qhlong._fwhm(env, t, j, 0, t.size - 1), 2 * math.sqrt(2 * math.log(2)) * s, places=3)
        self.assertIsNone(qhlong._fwhm(env, t, j, j - 5, j + 5))         # window too narrow: unknown


class ForwardPredictionRule(unittest.TestCase):
    """Re-audit QH3-FP-WINDOW-EDGE / QH2-E0-FP-CUT: the forward prediction is graded by one rule
    (evidence.forward_status) with its comparison-window edge term; an unknown term is never zero."""

    def test_shared_status_rule(self):
        fs, tol = evidence.forward_status, 0.05
        self.assertEqual(fs([0.03] * 3, 0.002, 0.001, tol), ("PASS", "COMPLETE"))
        self.assertEqual(fs([0.048] * 3, 0.001, 0.002, tol), ("NOT_DECISIVE", "COMPLETE"))   # passes without the edge term
        self.assertEqual(fs([0.06] * 3, 0.002, 0.001, tol), ("FAIL", "COMPLETE"))
        self.assertEqual(fs([0.06, 0.01, 0.01], 0.002, 0.001, tol), ("NOT_DECISIVE", "COMPLETE"))  # one level alone
        self.assertEqual(fs([0.03] * 3, None, 0.001, tol), ("PASS", "REFINEMENT_ONLY"))      # controls not assessed
        self.assertEqual(fs([0.2] * 3, None, 0.001, tol), ("NOT_DECISIVE", "REFINEMENT_ONLY"))  # never FAIL without it
        self.assertEqual(fs([0.0495] * 3, None, 0.001, tol), ("NOT_DECISIVE", "REFINEMENT_ONLY"))
        for meth in (None, float("nan"), float("inf"), True):                               # an unknown edge term
            self.assertEqual(fs([0.001] * 3, 0.0, meth, tol), ("NOT_DECISIVE", "UNQUANTIFIED"), meth)
        self.assertEqual(fs([0.001] * 3, float("nan"), 0.001, tol), ("NOT_DECISIVE", "UNQUANTIFIED"))  # a failed term
        for lv in ([0.03, None, 0.03], [0.03, float("nan"), 0.03], [0.03] * 2, None):
            self.assertEqual(fs(lv, 0.0, 0.001, tol), ("NOT_RUN", "UNQUANTIFIED"), lv)

    def test_long_record_edge_variants(self):
        """Each comparison-window edge is moved by +-1/8 carrier period with the cut fixed; an end closed by the last
        analysable time moves inward only (the window cannot be extended past it)."""
        d = rules.QH_FP_EDGE_SHIFT_CARRIER * qhlong.CARRIER
        calls = []

        def fake(tg, c, t_cut, lo, hi, n_fft):
            calls.append((t_cut, lo, hi))
            return 0.01 + 1e-3 * (lo - 500.0) / d
        with mock.patch.object(qhlong, "_fp_mismatch", fake):
            out = qhlong._fp_edge_variants(None, None, 480.0, 500.0, 600.0, 64, t_last=700.0)
            self.assertEqual(set(out), {"start-", "start+", "end-", "end+"})
            self.assertEqual({c[0] for c in calls}, {480.0})                       # the cut never moves
            self.assertEqual(sorted((round(lo, 9), round(hi, 9)) for _, lo, hi in calls),
                             sorted((round(a, 9), round(b, 9)) for a, b in ((500.0 - d, 600.0), (500.0 + d, 600.0),
                                                                             (500.0, 600.0 - d), (500.0, 600.0 + d))))
            closed = qhlong._fp_edge_variants(None, None, 480.0, 500.0, 600.0, 64, t_last=600.0)
            self.assertEqual(set(closed), {"start-", "start+", "end-"})

    def _e0(self, mism, edges, ctl=None):
        entry = types.SimpleNamespace(t=np.arange(0.0, 100.0, 0.1), params={"EplM": 1e8}, res=[0, 1, 2],
                                      declared_order={"residual": 2.0})

        def one(t, y, t1, t2, EplM, width):
            return {"t_cut": 20.0, "dt": 0.1, "dt_crest": 0.1, "t_measured": 30.0, "t_predicted": 30.1,
                    "t_measured_crest": 30.0, "t_predicted_crest": 30.1, "amplitude_ratio": 1.0,
                    "max_mismatch": mism[y], "max_mismatch_edge_variants": edges[y], "relative_L2_mismatch": mism[y]}
        sens = ({"state": "NOT_ASSESSED"} if ctl is None else
                {"state": evidence.ASSESSED, "sum_abs": {"dt": 0.0, "amplitude_ratio": 0.0, "max_mismatch": ctl}})
        with mock.patch.object(signatures, "_qh_forward_one", one), \
                mock.patch.object(signatures, "control_sensitivity", lambda *a, **k: sens):
            return signatures._qh_forward(entry, {"pulses": [{"t": 10.0}, {"t": 30.0}]})

    def test_e0_forward_prediction_carries_its_edge_term(self):
        ok = {"start-": 0.031, "start+": 0.030, "end-": 0.029}
        f = self._e0([0.03] * 3, [ok] * 3, ctl=0.001)
        self.assertEqual((f["status"], f["basis"]), ("PASS", "COMPLETE"))
        self.assertAlmostEqual(f["max_mismatch_method"], 0.001, delta=1e-12)
        self.assertEqual(len(f["max_mismatch_method_levels"]), 3)
        # the edge term decides: within the tolerance on the levels and controls alone, not with the edge term
        wide = {"start-": 0.0495, "start+": 0.0470, "end-": 0.0475}
        f = self._e0([0.0475] * 3, [wide] * 3, ctl=0.001)
        self.assertEqual(f["status"], "NOT_DECISIVE")
        self.assertAlmostEqual(f["max_mismatch_method"], 0.002, delta=1e-12)
        # an edge variant that is not finite on one level: the method term is unknown and decides nothing
        bad = [ok, {**ok, "end-": float("nan")}, ok]
        f = self._e0([0.01] * 3, bad, ctl=0.0)
        self.assertEqual((f["status"], f["basis"], f["max_mismatch_method"]), ("NOT_DECISIVE", "UNQUANTIFIED", None))
        # controls not assessed: a PASS on the levels and the edge term only (REFINEMENT_ONLY), an excess never a FAIL
        self.assertEqual(self._e0([0.03] * 3, [ok] * 3)["basis"], "REFINEMENT_ONLY")
        hi = {"start-": 0.2, "start+": 0.2, "end-": 0.2}
        self.assertEqual(self._e0([0.2] * 3, [hi] * 3)["status"], "NOT_DECISIVE")


def _grid(t_end: float = 1000.0, last: float = None, step: float = 0.07):
    """The analysis grid of a record covering [0, t_end] whose last native sample is ``last`` (qhlong.endpoints (b))."""
    e = qhlong.endpoints({"rec": (0.0, t_end + step if last is None else last, step)}, t_end)
    return qhlong.DT * np.arange(e["n_grid"] + 1)


class LongQHRecordIdentity(unittest.TestCase):
    """qhlong._load must refuse records that are not what they claim (stale code, other grid, other settings)."""

    def _record(self, d: Path, mutate=None):
        tr = 0.07 * np.arange(int(1000.0 / 0.07) + 2)
        corr = 1e-3 * np.sin(0.3 * tr) * np.exp(-((tr - 300) / 50) ** 2)
        bh = np.exp(-((tr - 140) / 4) ** 2)
        nfft = qhlong.NFFT["medium"]
        cur = qhlong.current_code()
        detail = {"checks": {"finite": {"passed": True}, "stability": True}, "solver_status": "OK",
                  "params": dict(qhlong.PARAMS), "settings": {**qhlong.EXPECTED, "dx": 0.1}, "level": "medium",
                  "construction": {"jost_grid": "fft_nodes", "omega_max": 1.5, "omega_grid_n": qhlong.OMEGA_GRID_N,
                                   "d_omega": 2 * math.pi / (nfft * 0.07), "nfft": nfft, "nfft_used": nfft,
                                   "alias_guard": {"passed": True}, "fft_node_max_relative_offset": 1e-13},
                  "code": {"script_sha256": cur["record_script_sha256"],
                           **{k: cur[k] for k in qhlong.LIBRARY_FILES}}}
        psi = bh + corr
        if mutate:
            psi = mutate(detail, psi)
        p = d / "rec.npz"
        np.savez(p, t=tr, psi=psi, bh=bh, correction=corr, detail=np.array(json.dumps(detail)))
        return p

    def _check(self, mutate, msg):
        t = _grid()
        with tempfile.TemporaryDirectory(dir=paths.EXTRA_RUNS) as d:
            p = self._record(Path(d), mutate)
            if msg is None:
                out = qhlong._load(p, t, qhlong.EXPECTED, "medium")
                self.assertTrue(np.all(np.isfinite(out["corr"])))
            else:
                with self.assertRaisesRegex(ValueError, msg):
                    qhlong._load(p, t, qhlong.EXPECTED, "medium")

    def test_valid_record_loads(self):
        paths.EXTRA_RUNS.mkdir(parents=True, exist_ok=True)
        self._check(None, None)

    def test_line_endings_do_not_change_code_identity(self):
        # git (core.autocrlf) converts line endings on checkout: the same source with LF or CRLF is the same code,
        # an edited source is not
        paths.EXTRA_RUNS.mkdir(parents=True, exist_ok=True)
        lf = qhlong.LIBRARY_FILES["quantum_horizon_sha256"].read_bytes().replace(b"\r\n", b"\n")
        for variant in (lf, lf.replace(b"\n", b"\r\n")):
            def as_checked_out(d, psi, h=hashlib.sha256(variant).hexdigest()):
                d["code"]["quantum_horizon_sha256"] = h
                return psi
            self._check(as_checked_out, None)

        def edited(d, psi):
            d["code"]["quantum_horizon_sha256"] = hashlib.sha256(lf + b"# edited\n").hexdigest()
            return psi
        self._check(edited, "other code")

    def test_refusals(self):
        paths.EXTRA_RUNS.mkdir(parents=True, exist_ok=True)

        def stale(d, psi):
            d["code"]["script_sha256"] = "0" * 64
            return psi

        def default_grid(d, psi):
            d["construction"]["jost_grid"] = "library default"
            return psi

        def guard(d, psi):
            d["construction"]["alias_guard"]["passed"] = False
            return psi

        def plane(d, psi):
            d["settings"]["scattering_x_right"] = 200.0
            return psi

        def check(d, psi):
            d["checks"]["finite"] = None
            return psi

        self._check(stale, "stale")
        self._check(default_grid, "construction")
        self._check(guard, "alias guard")
        self._check(plane, "settings differ")
        self._check(check, "checks not passed")
        self._check(lambda d, psi: psi + 1e-12, "stage \\+ correction")

    def test_unknown_is_never_passed(self):
        """re-audit F6: an empty or missing check set, a check that is truthy but not True, and a production record
        without a solver status (or with another one) are refused; only the qh_long_controls.py records (variant set)
        may omit the status."""
        paths.EXTRA_RUNS.mkdir(parents=True, exist_ok=True)

        def setter(**kw):
            def f(d, psi):
                for k, v in kw.items():
                    if v is KeyError:
                        d.pop(k, None)
                    else:
                        d[k] = v
                return psi
            return f

        self._check(setter(checks={}), "no checks recorded")
        self._check(setter(checks=KeyError), "no checks recorded")
        self._check(setter(checks=[True]), "no checks recorded")
        self._check(setter(checks={"finite": "yes", "stability": True}), "checks not passed")
        self._check(setter(checks={"finite": {"passed": 1}}), "checks not passed")
        self._check(setter(solver_status=KeyError), "solver status '<not recorded>', not OK")
        self._check(setter(solver_status="FAILED"), "solver status 'FAILED', not OK")
        self.assertEqual(qhlong._failed_checks(None), ["<no checks recorded>"])
        self.assertEqual(qhlong._failed_checks({"a": True, "b": {"passed": True}}), [])


class LongQHArtefactControls(unittest.TestCase):
    """The x_R artefact controls are descriptive and identity-checked like every long record: a missing file is
    NOT_AVAILABLE, a record whose settings declare another x_R is refused, and on the real coarse runs the copies of
    packet 1 lie at the predicted lags 2 (x_R - 95) and 2 x_R + tau_b."""

    def _coarse(self, d: Path, x_r: float) -> Path:
        def coarse(det, psi):
            nfft = qhlong.NFFT["coarse"]
            det["settings"].update(dx=0.2, scattering_x_right=x_r)
            det["level"] = "coarse"
            det["construction"].update(nfft=nfft, nfft_used=nfft, d_omega=2 * math.pi / (nfft * 0.14))
            return psi
        return LongQHRecordIdentity._record(LongQHRecordIdentity(), d, coarse)

    def test_missing_mislabelled_and_reported(self):
        from unittest import mock
        paths.EXTRA_RUNS.mkdir(parents=True, exist_ok=True)
        t = _grid()
        end = 1000.0 - rules.RECORD_EDGE_M
        prod = {"coarse": {"corr": np.zeros_like(t)}}
        with mock.patch.dict(qhlong.ARTEFACT_CONTROLS, {200.0: paths.EXTRA_RUNS / "absent.npz"}, clear=True):
            self.assertEqual(qhlong._artefact_controls(t, prod, 1.0, [], 324.7, end)["x_R = 200"]["state"],
                             "NOT_AVAILABLE")
        with tempfile.TemporaryDirectory(dir=paths.EXTRA_RUNS) as d:
            p = self._coarse(Path(d), 300.0)
            with mock.patch.dict(qhlong.ARTEFACT_CONTROLS, {200.0: p}, clear=True):
                with self.assertRaisesRegex(ValueError, "settings differ"):
                    qhlong._artefact_controls(t, prod, 1.0, [], 324.7, end)
            with mock.patch.dict(qhlong.ARTEFACT_CONTROLS, {300.0: p}, clear=True):
                r = qhlong._artefact_controls(t, prod, 1.0, [], 324.7, end)["x_R = 300"]
        self.assertEqual((r["state"], r["x_R"], r["level"]), ("REPORTED", 300.0, "coarse"))
        self.assertEqual(r["predicted_copies_of_packet_1"], {"start_plane_copy_M": 324.7 + 410.0,
                                                             "far_copy_M_before_tau_b": 324.7 + 600.0})
        self.assertTrue(r["maxima_of_the_difference"] and len(r["sha256"]) == 64)

    def test_real_artefact_runs_locate_the_copies(self):
        files = list(qhlong.ARTEFACT_CONTROLS.values()) + [qhlong.PROD["coarse"], qhlong.PROD["fine"]]
        if not all(p.exists() for p in files):
            self.skipTest("artefact or production records not present (README: targeted runs)")
        e = qhlong.endpoints({p.name: qhlong.native_span(p) for p in files}, qhlong.EXPECTED["t_end"])
        t, end = qhlong.DT * np.arange(e["n_grid"] + 1), e["packet_search_M"][1]
        prod = {lv: qhlong._load(qhlong.PROD[lv], t, qhlong.EXPECTED, lv) for lv in ("coarse", "fine")}
        aref = float(np.max(np.abs(prod["fine"]["bh"][(t >= 100) & (t < 190)])))
        wins = qhlong.packet_windows(t, prod["fine"]["corr"], int(round(qhlong.CARRIER / qhlong.DT)), end)
        out = qhlong._artefact_controls(t, prod, aref, wins, 324.6984, end)
        for key in ("x_R = 200", "x_R = 300"):
            r = out[key]
            ts = [c["t_M"] for c in r["maxima_of_the_difference"]]
            pred = r["predicted_copies_of_packet_1"]
            self.assertTrue(any(abs(x - pred["start_plane_copy_M"]) < 10.0 for x in ts), (key, ts))
            self.assertTrue(any(0.0 < x - pred["far_copy_M_before_tau_b"] < 20.0 for x in ts), (key, ts))  # tau_b > 0
            self.assertLess(r["per_packet"][0]["max_difference_over_packet_crest"], 1e-6)   # packet 1 is untouched


class LongQHEndpoints(unittest.TestCase):
    """The long record's endpoints (qhlong module doc, Endpoints): (a) the record coverage from the records' declared
    length, validated; (b) the envelope samples to the last grid time inside every record; (c) the packet search
    interval [T_ONSET, t_end - RECORD_EDGE_M], the record's one edge zone excluded once; (d) the record-edge
    sensitivity cut at the end of (c).  The analysis used to end its grid at a literal 985 M and then remove
    RECORD_EDGE_M again, so packets were searched only to 970 M while 985 M was stated."""

    T_END = 1000.0
    SPANS = {"fine": (0.0, 999.985, 0.035), "medium": (0.0, 1000.02, 0.07), "half_dt": (0.0, 999.95, 0.07),
             "independent": (0.0, 1000.0, 0.025)}            # the native spans of the real records (native_span)
    WIDTH = int(round(qhlong.CARRIER / qhlong.DT))

    def _ends(self, **extra):
        return qhlong.endpoints({**self.SPANS, **extra}, self.T_END)

    def _record(self, centres, ends=None, sigma=6.0):
        """Separated Gaussian packets (carrier 2 pi / CARRIER) on the analysis grid of ``ends``; each packet's largest
        |c| sample is its centre, a grid time, so its crest-envelope plateau is centred there."""
        ends = ends or self._ends()
        t = qhlong.DT * np.arange(ends["n_grid"] + 1)
        c = np.zeros_like(t)
        for i, m in enumerate(centres):
            m = t[int(round(m / qhlong.DT))]
            c += 0.8 ** i * np.exp(-0.5 * ((t - m) / sigma) ** 2) * np.cos(2 * np.pi / qhlong.CARRIER * (t - m))
        return t, c, ends

    def test_endpoints_from_validated_coverage_and_named_settings(self):
        e = self._ends()
        self.assertEqual(e["record_coverage_M"], [0.0, self.T_END])                                      # (a)
        self.assertTrue(999.95 - qhlong.DT < e["envelope_samples_M"][1] <= 999.95)                       # (b)
        self.assertEqual(e["earliest_record_end"]["record"], "half_dt")
        self.assertEqual(e["packet_search_M"], [qhlong.T_ONSET, self.T_END - rules.RECORD_EDGE_M])        # (c)
        self.assertEqual(e["packet_search_M"][1], 985.0)                                                # once, not 970
        self.assertEqual(e["edge_sensitivity_cut_M"], e["packet_search_M"][1])                           # (d)
        with self.assertRaisesRegex(ValueError, "do not cover"):
            self._ends(short=(0.0, 990.0, 0.07))                 # stops short of its declared length
        with self.assertRaisesRegex(ValueError, "do not cover"):
            self._ends(late=(5.0, 1000.0, 0.07))                 # does not start at 0
        # a record ending within one native step of t_end is accepted, and the grid stays inside it (no extrapolation)
        self.assertLessEqual(self._ends(x=(0.0, 999.94, 0.07))["envelope_samples_M"][1], 999.94)

    def test_separated_packet_near_978_is_found_and_ends_at_the_search_end(self):
        t, c, e = self._record([330, 480, 630, 780, 930, 978])
        wins = qhlong.packet_windows(t, c, self.WIDTH, e["packet_search_M"][1])
        peaks = [float(t[k]) for _, _, k in wins]
        self.assertEqual(len(wins), 6, peaks)
        self.assertAlmostEqual(peaks[-1], 978.0, delta=qhlong.DT)
        k_end = qhlong.search_end_index(t, e["packet_search_M"][1])
        self.assertTrue(985.0 - qhlong.DT < t[k_end] <= 985.0)
        self.assertEqual(wins[-1][1], k_end)                     # the last window ends at the search end
        self.assertLess(wins[-2][1], wins[-1][2])                # 930's window closes at the valley before 978
        # what the old analysis did: the grid cut at 985 M and the search ending RECORD_EDGE_M earlier (970 M) misses
        # the packet; so does a search to 985 M on an envelope cut at 985 M, whose crest plateau (one carrier period
        # wide, to about 988 M) then reaches the end of the samples and is no maximum
        n = int(np.searchsorted(t, 985.0, side="right"))
        self.assertEqual(len(qhlong.packet_windows(t[:n], c[:n], self.WIDTH, t[n - 1] - rules.RECORD_EDGE_M)), 5)
        self.assertEqual(len(qhlong.packet_windows(t[:n], c[:n], self.WIDTH, 985.0)), 5)

    def test_inclusion_and_exclusion_at_the_search_end(self):
        e = self._ends()
        t0, _, _ = self._record([], e)
        k_end = qhlong.search_end_index(t0, e["packet_search_M"][1])
        for k_pk, inside in ((k_end, True), (k_end + 1, False), (k_end - 100, True), (k_end + 100, False)):
            t, c, _ = self._record([330, 480, float(t0[k_pk])], e)
            wins = qhlong.packet_windows(t, c, self.WIDTH, e["packet_search_M"][1])
            got = [k for _, _, k in wins]
            self.assertEqual(k_pk in got, inside, (float(t[k_pk]), [float(t[k]) for k in got]))
            self.assertEqual(len(wins), 3 if inside else 2)
            self.assertTrue(all(hi <= k_end for _, hi, _ in wins))         # no window edge beyond the search end
            if not inside and k_pk == k_end + 1:
                # a separated maximum just beyond the search end is no packet; the window before it closes at the
                # valley between the two, not at the search end
                self.assertLess(wins[-1][1], k_end)
        # the start of the interval: a maximum before the causal onset is no packet, the first window starts there
        t, c, _ = self._record([150, 330], e)
        wins = qhlong.packet_windows(t, c, self.WIDTH, e["packet_search_M"][1])
        self.assertEqual(len(wins), 1)
        self.assertAlmostEqual(float(t[wins[0][0]]), qhlong.T_ONSET, delta=qhlong.DT)
        # a search interval outside the grid is refused
        with self.assertRaisesRegex(ValueError, "not inside the grid"):
            qhlong.packet_windows(t, c, self.WIDTH, qhlong.T_ONSET - 50.0)

    def test_record_edge_variant_is_the_record_cut_at_the_search_end(self):
        t, c, e = self._record([330, 480, 630, 780, 930, 978])
        lo, hi, _ = qhlong.packet_windows(t, c, self.WIDTH, e["packet_search_M"][1])[-1]
        cut = e["edge_sensitivity_cut_M"]
        o = qhlong.observables(t, c, lo, hi, self.WIDTH, edge_cut=cut)
        ke = qhlong.search_end_index(t, cut) + 1
        o_cut = qhlong.observables(t[:ke], c[:ke], lo, min(hi, ke - 1), self.WIDTH, edge_cut=cut)
        self.assertAlmostEqual(o["edge_variant"]["amplitude"], o_cut["amplitude"], places=12)
        self.assertAlmostEqual(o["edge_variant"]["t_peak"], o_cut["t_peak"], places=9)
        self.assertIn(o["edge_variant"]["amplitude"], o["variants"]["amplitude"])     # a method variant (d)
        self.assertNotEqual(o["edge_variant"]["amplitude"], o["amplitude"])            # the samples beyond it matter

    def test_stored_result_follows_the_convention(self):
        """The stored long-QH result states its endpoints and its packets obey them (a rule check re-derived from the
        stored endpoints; no stored value is asserted)."""
        p = paths.RESULTS / "qh_long_packets.json"
        if not p.exists():
            self.skipTest("results/qh_long_packets.json not present")
        q = json.loads(p.read_text(encoding="utf8"))
        e = q["record"]["endpoints"]
        s0, s1 = e["packet_search_M"]
        self.assertEqual(s1, e["record_coverage_M"][1] - e["record_edge_M"])
        self.assertEqual(e["edge_sensitivity_cut_M"], s1)
        self.assertLessEqual(s1, e["envelope_samples_M"][1])
        for pk in q["packets"]:
            lo, hi = pk["window"]
            self.assertTrue(s0 - 1e-9 <= lo < hi <= s1 + 1e-9, pk["window"])
            self.assertTrue(lo <= pk["observables"]["t_peak"]["value"] <= hi)
        self.assertGreater(q["packets"][-1]["window"][1], s1 - qhlong.DT)     # the last window reaches the search end


class ExactLoopCondition(unittest.TestCase):
    """A verified GS pole is a root of 1 - L; a frequency displaced far beyond its sigma is not, although Newton
    converges back to the same root (the offset decides, not the convergence)."""

    def test_gs_pole_and_displaced_frequency(self):
        from eco_signatures import adapter
        # GS M/a = 0.49: every continuation variant reaches tol.  (Until signature-rules/6 this used GS 0.44, whose
        # start-radius x1.5 variant stalls at a noise level of about 1e-8, so its pole is now NOT_CONVERGED.)
        eid = "gs-compactness-0.49-E0"
        e = adapter.load_library(run_library_audit=False, only=[eid]).entries[eid]
        m = e.modes[0]
        shifted = m.omega + complex(0.0, -50 * m.sigma_num - 1e-6)
        ex = cavity.exact_roots(e, [m.omega, shifted])
        self.assertEqual(cavity.root_state(ex[0], m.sigma_num, m.sigma_num), "LOOP_ROOT")
        self.assertEqual(cavity.root_state(ex[1], m.sigma_num, m.sigma_num), "NOT_A_LOOP_ROOT")
        self.assertLess(ex[0]["abs_1_minus_L_at_omega"], ex[1]["abs_1_minus_L_at_omega"])


if __name__ == "__main__":
    unittest.main()
