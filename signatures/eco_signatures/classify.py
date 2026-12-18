"""Evidence-based classes of the late response.

Every criterion is three-valued: PASS, FAIL or NOT_RUN (the measurement it needs could not be made, or was made on
evidence too weak for the finding: unknown floor, failed extraction, unmeasurable width, missing uncertainty, a
positive finding on a REFINEMENT_ONLY floor).  NOT_APPLICABLE marks a criterion that is inapplicable by
construction (no spacing with fewer than two packets, no causal onset without an interface, no mode spectrum for
QH); a criterion whose subject a search did not find (no packet found: "none found", never "absent") is NOT_RUN, or
FAIL where the class needs that subject.  Rows with role "supporting" are reported and do not decide.  A class PASSES when every deciding criterion
passes (or does not apply), FAILS when any fails, and is UNDETERMINED otherwise.  A criterion that was not run never
counts as passed, and never as failed; a negated criterion ("not a trapped resonance", "no echo train") passes only
on evaluated negative evidence.

Evidence gates (shared contract).  A window finding is read with its floor state (evidence.window_evidence):
COMPLETE findings stand; under REFINEMENT_ONLY (a floor term, typically the library controls, not assessed) a
positive finding (resolved, a packet, a line above the floor, a stable component) is NOT_RUN while a negative one
stands, because adding the missing term can only raise the floor; UNQUANTIFIED is NOT_RUN either way.  A packet
count found against a REFINEMENT_ONLY floor is bounded above by the fine level's candidate count, not by itself: a
higher floor removes candidates, and removing one can un-merge its neighbours.  A leakage-limited pulse search (a crest
maximum above the floor threshold rejected by the support test; pulses module doc) bounds a count only with every
rejected maximum counted as a possible packet, and its spacing scatter and a pulse-like verdict decide nothing (a
possible packet adds a spacing); 'not pulse-like' stands (a narrower spacing cannot make a pulse pulse-like).
Warnings gate the rows that read the
same evidence: PRE_ONSET CONFIRMED fails, and RAISED suspends (NOT_RUN), every "after t_c(8)" row; BH_DEFICIT RAISED
in L suspends the late-residual rows of TRAPPED and WEAK; only BH_DEFICIT CONFIRMED supports STELLAR.

Refinement evidence of a decision (one rule, evidence.decide).  A scalar's refinement term enters a test as an
uncertainty only when its ladder is CONVERGED (the Richardson-type estimate, added to the other terms: method,
controls, interpolation).  A NON_ASYMPTOTIC sigma_num is a descriptive level spread: it stays in every record and
never enters a test as an uncertainty, in either direction (it neither widens a margin into an indecision or a
failure nor narrows one).  The quantity is then recomputed on each refinement level (coarse, medium, fine; the same
index on every input, a non-laddered input the same on every level) and tested with the other terms alone; the
decision is the outcome the three levels share, and an outcome that changes with resolution decides nothing.  An
UNQUANTIFIED or missing ladder, or an unknown other term, decides nothing.  The decisions made here on laddered
scalars: TRAPPED (a)'s amplitude share (the a(190) ladders of every stable oscillatory component), the lifetime
qualifier (the Im ladder of the slowest cavity pole), each late amplitude term of WEAK_DELAYED_CORRECTION (the
measure's own ladder, a packet's a_levels); a component whose mode comparison changed with resolution
(SEEN_LEVEL_DEPENDENT) or whose root check decided nothing is an unknown cavity pole.  BH-likeness is decided in
ringing (likeness) under the same rule and stored by signatures as bh_qnm_like_state (WITHIN / BEYOND /
LEVEL_DEPENDENT / UNQUANTIFIED), beside the flag bh_qnm_like (True exactly when WITHIN).  A LEVEL_DEPENDENT state
(accepted on some refinement level and not on another) or an UNQUANTIFIED one (an unknown term or missing levels leave
it open; an unknown term only widens the tolerance, so it is never read as BEYOND) is read here as undecided
(``_bh_likeness`` None): neither the BH mode nor another component, so STELLAR's only-BH row is NOT_RUN on it, and
TRAPPED (a) counts it as an unknown cavity pole unless it is no cavity pole either way.  No other
criterion reads a refinement sigma: windows and pulse searches read their floors' states (waveform floors,
evidence.local_floor), the loop-delay row the status of signatures._loop_delay_test, the warnings their own states,
and spacing scatter, pulse-likeness and the packet times against t_c(8) or 190 M are fine-level tests with no
uncertainty term.

Classes, strongest first (thresholds in rules.py):

CLEAN_ECHO_TRAIN        cavity structure; pulse search completed against a COMPLETE floor; >= TRAIN_MIN_PULSES
                        separated, pulse-like packets, count stable across levels, spacing scatter <= SPACING_SCATTER,
                        first packet after t_c(8); every spacing consistent with the loop delay of the object's own
                        reflection coefficients (GS/WH: cavity loop R_b R_i; QH: barrier x OWA loop).
TRAPPED_RESONANCE       cavity structure; late residual resolved; (a) the late ringing is carried by stable
                        time-domain components that are cavity poles: ringing extraction OK on a COMPLETE floor with
                        fit residual <= MP_FIT_RESIDUAL_MAX, a stable oscillatory non-BH component with
                        cavity_pole True (tri-state: True a verified mode or a confirmed root of the loop condition,
                        None unknown, e.g. a SEEN_UNQUANTIFIED or SEEN_LEVEL_DEPENDENT match, or a BH-likeness that
                        is not decided), and cavity poles holding >= TRAPPED_MIN_SHARE of the stable
                        oscillatory amplitude at 190 M (K_SIG margin, unknown poles counted both ways; on every
                        refinement level when an a(190) ladder is NON_ASYMPTOTIC); no echo train (converged negative
                        evidence); first feature after t_c(8).  (b) >= 2 late spectral
                        lines associated with verified modes is supporting evidence only.  "Long-lived" is not part of
                        the definition: what separates this class from an echo train is that reflections overlap into
                        ringing carried by a few poles (round trip comparable to the packet), not its lifetime against
                        the BH ringdown, and gating on the lifetime would leave a late residual measured to be carried
                        by a verified cavity pole (GS 0.40, 0.44) in no class.  The lifetime of the slowest cavity pole
                        against LONG_LIVED_FACTOR x the BH decay time is a qualifier with its uncertainty (long-lived,
                        short-lived, unresolved (also when the outcome changes with resolution), unquantified).
                        QH: this implementation has no validated complex-frequency continuation of the prescription
                        (its reflectivity is given on the real axis through |omega|) and runs no stable-component
                        extraction, so (a) reads the first-order quality factor of the loop,
                        Q = Re w tau_loop / (2 |ln|L||), on the tabulated frequencies inside the packet band (dominant L
                        line +- half its FWHM, at least the taper FWHM): PASS when Q >= CAVITY_Q_MIN on all of them (the
                        expansion is valid and admits a long-lived pole); NOT_RUN otherwise, because below CAVITY_Q_MIN
                        the expansion is outside its validity domain and implies neither a long- nor a short-lived pole.
                        The alternative, the first-order decay time tau/|ln|L|| against LONG_LIVED_FACTOR x tau_BH, rests
                        on the same invalid expansion and, for a round trip of ten carrier periods, measures the echo
                        spacing rather than trapping (QH 1e8 on its packet band: Q 5.9-6.2, decay 2.6-3.0 tau_BH, for a
                        loop that returns 0.4-0.6% of a packet); it is reported as a descriptive value only.
STELLAR_RESPONSE        no photon-sphere cavity and no sharp interface; residual resolved in P or R; late residual
                        resolved; no separated packet after the prompt packet (completed, count-stable search to
                        t_end - RECORD_EDGE_M); no late (L, L1, L2) spectral line other than the BH mode; the only
                        oscillatory stable late component is the Schwarzschild n = 0 mode (ringing OK on a COMPLETE
                        floor, every test pole CALIBRATED with a known A_thr; a component whose BH-likeness changes
                        with resolution decides nothing); the late residual is BH-ringdown removal (BH_DEFICIT
                        confirmed in L).
WEAK_DELAYED_CORRECTION cavity structure; residual resolved in L; a delayed packet exists and the first packet is
                        after t_c(8); at most two separated packets (completed search, count stable across levels);
                        every late amplitude term + K_SIG sigma below WEAK_AMPLITUDE x A_ref (A_res_L, A_res_PR when
                        t_c(8) < 190 M, every packet), each decided on its own ladder with its other terms (A_res_*:
                        controls + interpolation; a packet: method + controls).  Decided symmetrically: the row FAILs only
                        on a term decisively at or above WEAK_AMPLITUDE (value - K_SIG sigma >= WEAK_AMPLITUDE, on
                        every level when decided on the levels) and PASSes only when every term is below by that
                        margin; a term whose K_SIG band straddles WEAK_AMPLITUDE, whose outcome changes with
                        resolution or whose uncertainty is unknown decides nothing; not a trapped resonance
                        (criterion (a) evaluated and failed).
NO_RESOLVED_DEVIATION   every window below K_FLOOR x its floor (P, R, PR, L, L1, L2, F), no packet on any level of a
                        completed search, no late (L, L1, L2) spectral line above the floor.
INCONCLUSIVE(reason)    LIBRARY_GATE (entry not accepted by the library); UNDETERMINED (a class that would decide neither
                        passes nor fails; would_upgrade_if names what was not run); CONFLICTING (two classes pass, or a
                        regular pulse-like train fails only the loop-delay test: names the spacings, tau_loop and
                        uncertainties); NO_CLASS (every class fails at least one evaluated criterion).

Structure (cavity or not) decides admissibility only; it is stated with its basis.
"""
from __future__ import annotations

import math
from typing import List, Optional

from . import rules
from .evidence import ASSESSED, BEYOND, LEVEL_DEPENDENT, LEVELS, combine, decide, decision_sigma, ladder_levels
from .ringing import BH_QNM, bh_likeness_state

PASS, FAIL, NOT_RUN, NA = "PASS", "FAIL", "NOT_RUN", "NOT_APPLICABLE"
UNDETERMINED = "UNDETERMINED"
SUPPORTING = "supporting"
COMPLETE, REFINEMENT_ONLY = "COMPLETE", "REFINEMENT_ONLY"
SEARCH_COMPLETE, SEARCH_REFINEMENT_ONLY = "COMPLETED", "COMPLETED_REFINEMENT_ONLY"
TAU_BH = 1.0 / abs(BH_QNM.imag)                  # decay time of the Schwarzschild l = 2, n = 0 mode
LOOP_ROW = "every spacing consistent with the loop delay"
LATE_LINE_WINDOWS = ("L", "L1", "L2")
# a matched verified mode whose comparison decided nothing (ringing.compare_with_modes), and the root-check states of
# an unlisted component that decide nothing (rootcheck.check_component): the cavity pole is unknown, never 'not a pole'
UNDECIDED_MATCH = ("SEEN_UNQUANTIFIED", "SEEN_LEVEL_DEPENDENT")
UNDECIDED_ROOT = ("NOT_CONFIRMED", "AMBIGUOUS_FAMILY", "ROOT_FOUND_COMPARISON_UNQUANTIFIED",
                  "ROOT_FOUND_LEVEL_DEPENDENT")
LONG_LIVED, SHORT_LIVED, UNRESOLVED, UNQUANTIFIED = "LONG_LIVED", "SHORT_LIVED", "UNRESOLVED", "UNQUANTIFIED"
BELOW, NOT_BELOW, STRADDLES = "BELOW", "NOT_BELOW", "STRADDLES"   # one late amplitude term against WEAK_AMPLITUDE

STRUCTURE = {
    "GS": {"cavity": True, "basis": "shell radius a = M/C <= 2.5 M lies inside the exterior photon-sphere barrier "
           "(r = 3M); the regular de Sitter centre reflects totally (|R_interface| = 1 on the exported grid)"},
    "WH": {"cavity": True, "basis": "throat r0 < 3M lies inside the photon-sphere barrier on each side; the "
           "perfect-fluid throat is nearly transparent at the cavity frequencies, so the barrier of the opposite "
           "exterior closes the cavity (the exported R_interface = r + t^2 R_far/(1 - r R_far) contains both; "
           "response-library/docs/JUNCTION.md)"},
    "QH": {"cavity": True, "basis": "Schwarzschild exterior (photon-sphere barrier) with the OWA reflectivity "
           "|R| = exp(-4 pi |omega|) at the near-horizon boundary"},
    "BS": {"cavity": False, "basis": "mini boson star: no photon sphere (compactness well below 1/3; library "
           "background) and no sharp interface (interface_kind NO_SHARP_INTERFACE)"},
}


def _crit(name, status, value=None, note="", role=None):
    c = {"criterion": name, "status": status, "value": value, "note": note}
    if role is not None:
        c["role"] = role
    return c


def tri(x: Optional[bool]) -> str:
    return NOT_RUN if x is None else (PASS if x else FAIL)


def class_status(table: List[dict]) -> str:
    st = [c["status"] for c in table if c.get("role") != SUPPORTING]
    if FAIL in st:
        return FAIL
    if NOT_RUN in st:
        return UNDETERMINED
    return PASS


def _any(*states) -> str:
    """OR of criteria: PASS if one passes, FAIL if every applicable one fails, NOT_RUN otherwise."""
    s = [x for x in states if x != NA]
    if PASS in s:
        return PASS
    if not s:
        return NA
    return FAIL if all(x == FAIL for x in s) else NOT_RUN


def _all(*states) -> str:
    """AND of criteria: FAIL if one fails, NOT_RUN if one was not run, PASS otherwise."""
    if FAIL in states:
        return FAIL
    return NOT_RUN if NOT_RUN in states else PASS


def _neg(status: str) -> str:
    """'not <criterion>' from an evaluated status: PASS <-> FAIL; anything else NOT_RUN."""
    return {PASS: FAIL, FAIL: PASS}.get(status, NOT_RUN)


def _finite(*xs) -> bool:
    return all(isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x) for x in xs)


# ------------------------------------------------------------------ evidence readers
def gated(finding: Optional[bool], state: Optional[str]) -> Optional[bool]:
    """A finding read with the state of its floor (window-evidence contract): COMPLETE -> as found; REFINEMENT_ONLY
    -> only a negative finding stands (the missing term can only raise the floor); anything else -> unknown."""
    if finding is None:
        return None
    if state == COMPLETE:
        return bool(finding)
    if state == REFINEMENT_ONLY and not finding:
        return False
    return None


def window_resolved(win: Optional[dict]) -> Optional[bool]:
    return None if not win else gated(win.get("resolved"), win.get("state"))


class _Packets:
    """The pulse search read as evidence: COMPLETED findings stand; against a REFINEMENT_ONLY floor a count is only
    bounded above by the fine level's candidate count (see the module doc).  A leakage-limited search (pulses:
    sensitivity_state LEAKAGE_LIMITED, a crest maximum above the floor threshold rejected by the support test) bounds
    a count only with each rejected maximum counted as a possible packet (the largest number rejected on a level); an
    unrecorded number leaves the bound open, never zero."""

    def __init__(self, pu: dict):
        self.pu = pu
        self.state = pu.get("search_state")
        self.complete = self.state == SEARCH_COMPLETE
        self.searched = self.complete or self.state == SEARCH_REFINEMENT_ONLY
        c = pu.get("count_per_level")
        self.counts = list(c) if (self.searched and c is not None and len(c) == 3) else None
        n = pu.get("n_separated")
        self.n = n if (self.searched and isinstance(n, int)) else None
        self.n_cand = pu.get("n_candidates")
        self.equal = None if self.counts is None else len(set(self.counts)) == 1
        self.leakage = pu.get("sensitivity_state") == "LEAKAGE_LIMITED"
        rej = pu.get("n_rejected_hilbert_leakage")
        known = (isinstance(rej, (list, tuple)) and len(rej) == 3
                 and all(isinstance(x, int) and not isinstance(x, bool) and x >= 0 for x in rej))
        self.n_rejected = (max(rej) if known else None) if self.leakage else 0   # None: unknown, never zero
        self.zero = self.counts is not None and self.n == 0 and not any(self.counts) and self.n_rejected == 0

    def at_most(self, k: int) -> Optional[bool]:
        """At most k separated packets, count equal on every level (converged evidence); rejected maxima of a
        leakage-limited search counted as possible packets."""
        if self.counts is None or self.n is None or not self.equal:
            return None
        if self.complete and self.n > k:
            return False
        if self.n > k or self.n_rejected is None:
            return None
        n = self.n if self.complete else self.n_cand
        return True if (isinstance(n, int) and n + self.n_rejected <= k) else None

    def at_least(self, k: int) -> Optional[bool]:
        """At least k separated packets on the fine level (a positive finding: COMPLETE floor only)."""
        if self.n is None:
            return None
        if self.complete:
            return self.n >= k
        if self.n >= k:
            return None
        return False if (isinstance(self.n_cand, int) and self.n_cand < k) else None


def _after_onset(pk: _Packets, pre: Optional[str], tc8: Optional[float], none_found: tuple) -> tuple:
    """(status, note) of 'first packet (feature) after t_c(8)'.  ``none_found`` is returned when a completed search
    found no packet on any level (zero candidates stay zero under any higher floor; a search finding, not absence)."""
    if pre == "CONFIRMED":
        return FAIL, "PRE_ONSET CONFIRMED: resolution-independent residual before t_c(8)"
    if tc8 is None:
        return NA, "no causal onset (no sharp interface)"
    if not pk.searched:
        return NOT_RUN, f"pulse search {pk.state}"
    if pk.zero:
        return none_found
    if pre == "RAISED":
        return NOT_RUN, "PRE_ONSET RAISED: the pre-onset residual is above its floor and not resolved either way"
    if not pk.complete:
        return NOT_RUN, "packet found only against a REFINEMENT_ONLY floor"
    if not pk.n and not any(pk.counts or []) and pk.leakage:
        return NOT_RUN, (f"no packet accepted; crest maxima rejected by the support test (per level "
                         f"{pk.pu.get('n_rejected_hilbert_leakage')}) may be packets")
    if not pk.n:
        return NOT_RUN, f"no packet on the fine level, packets on others {pk.counts}"
    first = pk.pu["pulses"][0]["t"]
    return tri(pk.pu.get("first_pulse_after_onset")), f"first packet at {first:.1f} M, t_c(8) = {tc8:.1f} M"


def _late_resolved(win: dict, deficit_state: Optional[str]) -> tuple:
    """(status, note) of 'late residual resolved (L)': the gated window finding, suspended by BH_DEFICIT RAISED."""
    st = tri(window_resolved(win))
    if st == PASS and deficit_state == "RAISED":
        return NOT_RUN, "BH_DEFICIT RAISED in L: the late residual is not read until its follow-up decides"
    return st, f"window state {win.get('state')}"


def _bh_line(p: dict, sp: dict) -> bool:
    """A late line at the Schwarzschild n = 0 frequency (the association rule of signatures._peak_rows)."""
    tol = max(rules.ASSOC_WIDTH0 * (sp.get("taper_fwhm") or 0.0), rules.ASSOC_FWHM * (p.get("fwhm") or 0.0))
    return abs(p["omega"] - BH_QNM.real) <= tol


def _bh_likeness(c: dict) -> Optional[bool]:
    """BH-likeness of a stable component as tri-state evidence, read from the decision signatures stores
    (bh_qnm_like_state, from ringing.likeness; decided here alike when absent from a hand-built component).  True:
    the flag bh_qnm_like (state WITHIN: accepted on the CONVERGED estimate, or on every refinement level otherwise).
    False: a tail approximant, or state BEYOND (rejected on the estimate or on every level: outside the registered
    disc and outside every known widening).  None (undecided): any other state, LEVEL_DEPENDENT (accepted on some
    refinement level and not on another) or UNQUANTIFIED (an unknown term, which can only widen the tolerance, or
    missing levels leave it open: ringing.likeness never reads an unknown term as BEYOND)."""
    if c.get("bh_qnm_like"):
        return True
    if c.get("non_oscillatory") or c.get("tail_like"):
        return False
    return False if _bh_state(c) == BEYOND else None


def _bh_state(c: dict) -> Optional[str]:
    """The BH-likeness decision of a component: the one signatures stores (bh_qnm_like_state), else decided here alike
    (ringing.bh_likeness_state)."""
    st = c.get("bh_qnm_like_state")
    return bh_likeness_state(c) if st is None else st


def _no_late_lines(sig: dict, excuse=lambda p, sp: False) -> tuple:
    """(status, value, note) of 'no late (L, L1, L2) spectral line above the floor', ignoring lines ``excuse``
    accepts: FAIL for a line on a COMPLETE floor; NOT_RUN for an unknown floor, a peak without a quantified floor or a
    line found only on a REFINEMENT_ONLY floor; PASS otherwise."""
    found, unknown = [], []
    for w in LATE_LINE_WINDOWS:
        sp = (sig.get("spectral") or {}).get(w)
        fs = None if not sp else sp.get("floor_state")
        if fs not in (COMPLETE, REFINEMENT_ONLY):
            unknown.append(f"{w}: floor {fs}")
            continue
        for p in sp.get("peaks") or []:
            if excuse(p, sp):
                continue
            if p.get("floor") == "UNQUANTIFIED":
                unknown.append(f"{w}: peak at {p['omega']:.4f} without a quantified floor")
            elif p.get("line"):
                (found if fs == COMPLETE else unknown).append(f"{w}: line at {p['omega']:.4f} ({fs} floor)")
    st = FAIL if found else (NOT_RUN if unknown else PASS)
    return st, {"lines": found, "unknown": unknown}, ""


# ------------------------------------------------------------------ TRAPPED criterion (a)
def _pole(c: dict, mode_cmp: list) -> Optional[bool]:
    """cavity_pole as tri-state evidence.  A component matched one-to-one to a verified mode whose comparison decided
    nothing (SEEN_UNQUANTIFIED: unquantified; SEEN_LEVEL_DEPENDENT: quantified, but the comparison changes with
    resolution), or an unlisted component whose root check decided nothing (UNDECIDED_ROOT), is unknown, never 'not a
    pole', even when the pipeline wrote False (a stale flag).  A True flag stands: signatures._cavity_pole writes it
    only for a CONSISTENT match or a CONFIRMED_POLE root."""
    v = c.get("cavity_pole")
    if v is True:
        return True
    if (c.get("matched_mode") or {}).get("state") in UNDECIDED_MATCH or any(
            r.get("state") in UNDECIDED_MATCH and r.get("component") == c.get("omega") for r in mode_cmp):
        return None
    if (c.get("root_check") or {}).get("state") in UNDECIDED_ROOT:
        return None
    return False if v is False else None


def _amp_terms(c: dict) -> tuple:
    """(ladders, other terms) of the uncertainty of |a(190)| of a stable component (A_ref units; |d|a|| <= |dRe| +
    |dIm|): the refinement ladders of Re and Im of a(190), and [method Re, method Im, controls Re, controls Im,
    interpolation Re, interpolation Im] (the control and interpolation terms only when the component's controls_state /
    interp_state is ASSESSED; None is unknown, never zero; re-audit I2-F4)."""
    pad = lambda xs: (list(xs or ()) + [None, None])[:2]
    m = pad(c.get("a190_sigma_method"))
    k = pad(c.get("sigma_controls_a190")) if c.get("controls_state") == ASSESSED else [None, None]
    i = pad(c.get("sigma_interp_a190")) if c.get("interp_state") == ASSESSED else [None, None]
    return (c.get("a190_re"), c.get("a190_im")), m + k + i


def _share_q(amp: list, sig: list, poles: list) -> Optional[tuple]:
    """(share, share counting unknown poles as poles, the uncertainty of each) of the stable oscillatory amplitudes
    ``amp`` with per-component uncertainties ``sig``: s = N / (N + rest), |ds| <= (rest dN + N d rest) / D^2, unknown
    poles counted as non-poles for the share and as poles for the second value.  None when a value or a term is
    missing or the total amplitude is not positive."""
    if not _finite(*amp, *sig) or not sum(amp) > 0:
        return None
    D = float(sum(amp))
    part = lambda xs, want: float(sum(x for x, p in zip(xs, poles) if p is want))
    N, U = part(amp, True), part(amp, None)
    dN, dU, dR = part(sig, True), part(sig, None), part(sig, False)
    return (N / D, (N + U) / D, ((D - N) * dN + N * (dU + dR)) / D ** 2,
            ((D - N - U) * (dN + dU) + (N + U) * dR) / D ** 2)


def _share_rule(q: tuple, _u) -> str:
    """PASS when the share clears TRAPPED_MIN_SHARE by K_SIG x its uncertainty with unknown poles counted as
    non-poles; FAIL when it stays below by that margin with them counted as poles; NOT_RUN otherwise.  The share's
    uncertainty is propagated from every component's amplitude terms, each weighted by the share's derivative, so q
    carries it (``_share_q``) and the additive u of evidence.decide is not read (u_other 0: no further term)."""
    lo, hi, u_lo, u_hi = q
    k, thr = rules.K_SIG, rules.TRAPPED_MIN_SHARE
    if lo - k * u_lo >= thr:
        return PASS
    if hi + k * u_hi < thr:
        return FAIL
    return NOT_RUN


def _share(osc: list, poles: list) -> tuple:
    """(status, value, note) of the amplitude share of cavity poles among the stable oscillatory components at 190 M
    (``_share_rule``), decided on the refinement evidence of the a(190) ladders (Re and Im) of every one of them
    (evidence.decide): all CONVERGED, on the stored amplitudes with refinement + method + controls + interpolation per
    component; some NON_ASYMPTOTIC (a descriptive spread, never an uncertainty), on each refinement level with
    |a_l| = |Re a_l + i Im a_l| per component and the method, control and interpolation terms alone, the outcome the
    three levels share, else NOT_RUN (the outcome changes with resolution).  An UNQUANTIFIED or missing ladder, an
    unknown method spread, or controls or interpolation not assessed or lost decide nothing."""
    amp = [c.get("amplitude_at_start_over_A_ref") for c in osc]
    if not _finite(*amp) or not sum(amp) > 0:
        return NOT_RUN, None, "component amplitude missing"
    D = float(sum(amp))
    N = float(sum(a for a, p in zip(amp, poles) if p is True))
    U = float(sum(a for a, p in zip(amp, poles) if p is None))
    val = {"share": N / D, "share_counting_unknown_as_poles": (N + U) / D, "uncertainty": None,
           "basis": "refinement + method + controls + interpolation of Re and Im of a(190), summed",
           "refinement_mode": None}
    lost = [c["omega"] for c in osc if c.get("controls_state") == "LOST_IN_CONTROL"]
    if lost:
        return NOT_RUN, val, f"components {lost} were lost in a control record"
    parts = [_amp_terms(c) for c in osc]
    other = [combine(*o) for _, o in parts]
    if any(o is None for o in other):
        return NOT_RUN, val, ("an amplitude uncertainty term is unknown (method spread, or controls or interpolation "
                              "not assessed)")
    q_fine = _share_q(amp, [combine(decision_sigma(l[0]), decision_sigma(l[1]), *o) for l, o in parts], poles)
    lv = [(ladder_levels(l[0]), ladder_levels(l[1])) for l, _ in parts]
    q_levels = None if any(r is None or i is None for r, i in lv) else [
        _share_q([abs(complex(r[j], i[j])) for r, i in lv], other, poles) for j in range(3)]
    d = decide(_share_rule, q_fine, 0.0, [x for l, _ in parts for x in l], q_levels)
    mode, st = d["refinement_mode"], d["state"]
    val["refinement_mode"] = mode
    if mode == LEVELS:
        val["basis"] = ("method + controls + interpolation of Re and Im of a(190), summed, on each refinement level: "
                        "an a(190) ladder is NON_ASYMPTOTIC (its level spread is descriptive, not an uncertainty)")
        if d["q_levels"] is not None:
            ql = d["q_levels"]
            val.update(share_levels=[q[0] for q in ql], share_counting_unknown_as_poles_levels=[q[1] for q in ql],
                       uncertainty_levels=[q[2] for q in ql], uncertainty=ql[2][2], level_states=d["level_states"])
    elif st is not None:
        val["uncertainty"] = q_fine[2]
    k, thr = rules.K_SIG, rules.TRAPPED_MIN_SHARE
    on = " on every refinement level" if mode == LEVELS else ""
    if st is None:
        why = {None: "an a(190) refinement ladder is UNQUANTIFIED or missing",
               LEVELS: "an a(190) level is missing, or the total amplitude vanishes on a level"}.get(
            mode, "a refinement estimate or an amplitude is not finite")
        return NOT_RUN, val, "no decision: " + why
    if st == LEVEL_DEPENDENT:
        return NOT_RUN, val, f"the share test changes with resolution (per level {d['level_states']}): not decisive"
    if st == PASS:
        return PASS, val, "decided on every refinement level (method + control terms)" if mode == LEVELS else ""
    if st == FAIL:
        return FAIL, val, "the late ringing is mostly carried by components that are not cavity poles" + on
    return NOT_RUN, val, f"share within {k:g} sigma of {thr:g}, or unknown poles could decide it" + on


def _trapped_a(ring: dict) -> list:
    """Criterion (a) for GS/WH/BS as three deciding rows: extraction, cavity poles, amplitude share.  A BH-like
    component is not a cavity pole; one whose BH-likeness is not decided (``_bh_likeness`` None) is a cavity
    pole only if it is not the BH mode, so its pole status is unknown (None) unless it is not a cavity pole either way
    (``_pole`` False): a True flag never decides on it."""
    rstat, fstate, fit = ring.get("status"), ring.get("floor_state"), ring.get("fit_relative_residual")
    comps = ring.get("stable_components") or []
    mode_cmp = ring.get("mode_comparison") or []
    if rstat == "OK" and not _finite(fit):
        a1, n1 = NOT_RUN, "fit residual not reported"
    elif rstat == "OK" and fit > rules.MP_FIT_RESIDUAL_MAX:
        a1, n1 = NOT_RUN, f"fit residual {fit:.2e}: the late residual is not represented by its components"
    elif rstat == "OK" and fstate != COMPLETE:
        a1, n1 = NOT_RUN, f"components found against a {fstate} floor: a positive finding is not established"
    elif rstat == "OK":
        a1, n1 = PASS, ""
    elif rstat == "NO_SIGNAL" and fstate in (COMPLETE, REFINEMENT_ONLY):
        a1, n1 = FAIL, "no late ringing above MP_FLOOR_FACTOR x its local floor over MP_MIN_SPAN (stands on any floor)"
    else:
        a1, n1 = NOT_RUN, f"ringing extraction {rstat}"
    rows = [_crit(f"(a) ringing extraction OK on a complete floor, fit residual <= {rules.MP_FIT_RESIDUAL_MAX:g}",
                  a1, {"status": rstat, "floor_state": fstate, "fit_relative_residual": fit}, n1)]
    osc = [c for c in comps if not c.get("non_oscillatory")]
    bhl = [_bh_likeness(c) for c in osc]
    poles = [False if b else _pole(c, mode_cmp) for c, b in zip(osc, bhl)]
    poles = [None if (b is None and p is True) else p for b, p in zip(bhl, poles)]
    own = [p for p, b in zip(poles, bhl) if not b]
    undecided = [c["omega"] for c, p, b in zip(osc, poles, bhl) if b is None and p is None]
    if a1 != PASS:
        a2, n2 = NOT_RUN, "needs a successful extraction"
    elif True in own:
        a2, n2 = PASS, ""
    elif None in own:
        a2, n2 = NOT_RUN, ("cavity-pole status unknown for a component (a mode comparison or root check that decided "
                           "nothing: unquantified, or changing with resolution" +
                           (f"; or the BH-likeness of {undecided}, which is not decided (it changes with resolution, "
                            "or a term is unknown): a cavity pole only if it is not the BH mode" if undecided else "") + ")")
    else:
        a2, n2 = FAIL, "no oscillatory non-BH stable component is a cavity pole"
    rows.append(_crit("(a) stable late components that are cavity poles", a2,
                      [[c["omega"], p] for c, p, b in zip(osc, poles, bhl) if not b], n2))
    a3, v3, n3 = _share(osc, poles) if a2 == PASS else (NOT_RUN, None, "needs a cavity pole")
    rows.append(_crit(f"(a) cavity poles carry >= {rules.TRAPPED_MIN_SHARE:g} of the stable oscillatory amplitude at "
                      "190 M", a3, v3, n3))
    return rows


def _qh_loop_band(sig: dict) -> tuple:
    """(status, value, note) of QH criterion (a): first-order Q of the loop on the packet band (see the module doc)."""
    lp = sig.get("qh_loop")
    spL = (sig.get("spectral") or {}).get("L") or {}
    lines = [p for p in spL.get("peaks") or [] if p.get("line")]
    if not lp:
        return NOT_RUN, None, "no QH loop tabulation"
    if not lines or spL.get("floor_state") != COMPLETE:
        return NOT_RUN, None, "no spectral line above a complete floor in L: no measured packet carrier"
    dom = max(lines, key=lambda p: p["rel_power"])
    fw = dom.get("fwhm") if (dom.get("width_state") == "RESOLVED" and _finite(dom.get("fwhm"))) else 0.0
    half = 0.5 * max(spL.get("taper_fwhm") or 0.0, fw)
    band = [dom["omega"] - half, dom["omega"] + half]
    rows = []
    for w, a, tau in zip(lp["omega"], lp["absL"], lp["tau_loop"]):
        if band[0] <= w <= band[1]:
            ok = 0 < a <= 1 and tau > 0
            q = None if not ok else (math.inf if a == 1 else w * tau / (2 * abs(math.log(a))))
            dec = None if not (ok and a < 1) else tau / abs(math.log(a)) / TAU_BH
            rows.append([w, a, tau, q, dec])
    val = {"band": band, "carrier": dom["omega"],
           "rows [omega, |L|, tau_loop, first-order Q, first-order decay time / tau_BH (descriptive)]": rows}
    if not rows:
        return NOT_RUN, val, "no tabulated loop frequency inside the packet band"
    if any(r[3] is None for r in rows):
        return NOT_RUN, val, "|L| or tau_loop not usable (|L| > 1 or tau <= 0)"
    if all(r[3] >= rules.CAVITY_Q_MIN for r in rows):
        return PASS, val, "first-order expansion valid across the band"
    return NOT_RUN, val, (f"first-order Q < {rules.CAVITY_Q_MIN:g} in the band: outside the validity domain of the "
                          "expansion, and this QH implementation has no validated complex-frequency continuation")


def _lifetime(slow: dict, subject: str = "slowest cavity pole") -> dict:
    """The lifetime qualifier of the slowest cavity pole (``subject`` names it in the text): q = its decay time / tau_BH against LONG_LIVED_FACTOR with a
    K_SIG margin (LONG_LIVED q - K u >= f, SHORT_LIVED q + K u < f, else UNRESOLVED), decided on the refinement
    evidence of its Im ladder (evidence.decide; the ladder carried to q: levels (1/|Im_l|)/tau_BH, the CONVERGED
    estimate times d(1/|Im|)/dIm = 1/Im^2).  CONVERGED: u = (refinement + method + controls + interpolation) / Im^2 /
    tau_BH; NON_ASYMPTOTIC (a descriptive spread): each level q_l with u = (method + controls + interpolation) / Im^2 /
    tau_BH, the state the three levels share, else UNRESOLVED (it changes with resolution); UNQUANTIFIED when the
    ladder is UNQUANTIFIED or missing or the method, control or interpolation term is unknown (the control and
    interpolation terms count only when ASSESSED; re-audit I2-F4)."""
    im = slow["omega"][1]
    ratio = slow["decay_time"] / TAU_BH
    k, f = rules.K_SIG, rules.LONG_LIVED_FACTOR
    to_ratio = lambda s: s / (im * im) / TAU_BH                 # d(1/|Im|)/dIm = 1/Im^2
    lad = slow.get("im") or {}
    lv = ladder_levels(lad)
    r_lad = {"state": lad.get("state"),
             "sigma_num": to_ratio(lad["sigma_num"]) if _finite(lad.get("sigma_num")) else None,
             "levels": None if (lv is None or 0.0 in lv) else [1.0 / abs(x) / TAU_BH for x in lv]}
    other = combine(slow.get("sigma_method_im"),
                    slow.get("sigma_controls_im") if slow.get("controls_state") == ASSESSED else None,
                    slow.get("sigma_interp_im") if slow.get("interp_state") == ASSESSED else None)
    rule = lambda q, u: LONG_LIVED if q - k * u >= f else (SHORT_LIVED if q + k * u < f else UNRESOLVED)
    d = decide(rule, ratio, None if other is None else to_ratio(other), [r_lad], r_lad["levels"])
    st, mode = d["state"], d["refinement_mode"]
    on = " on every refinement level, its refinement spread descriptive" if mode == LEVELS else ""
    if st is None:
        why = "; ".join(x for x in (
            "" if mode is not None else f"its Im refinement ladder is {lad.get('state') or 'missing'}",
            "" if other is not None else "its method, control or interpolation term is unknown",
            "its Im levels are incomplete" if (mode == LEVELS and other is not None) else "") if x)
        state, q = UNQUANTIFIED, (f"lifetime unquantified ({subject} decays {ratio:.3g}x the BH decay time; "
                                  f"its uncertainty is unknown: {why or 'not finite'})")
    elif st == LEVEL_DEPENDENT:
        state, q = UNRESOLVED, (f"lifetime unresolved ({ratio:.3g}x the BH decay time; against {f:g} it changes with "
                                f"resolution, per level {d['level_states']})")
    elif st == LONG_LIVED:
        state, q = st, (f"long-lived ({subject} decays {ratio:.3g}x slower than the BH ringdown, "
                        f">= {f:g} beyond {k:g} sigma{on})")
    elif st == SHORT_LIVED:
        state, q = st, (f"short-lived ({subject} decays {ratio:.3g}x the BH ringdown time, below "
                        f"{f:g} beyond {k:g} sigma{on})")
    else:
        state, q = st, f"lifetime unresolved ({ratio:.3g}x the BH decay time, within {k:g} sigma of {f:g}{on})"
    basis = (None if d["uncertainty"] is None else
             "method + controls + interpolation (the Im ladder is NON_ASYMPTOTIC: decided on each refinement level)"
             if mode == LEVELS else "refinement (CONVERGED estimate) + method + controls + interpolation")
    return {"state": state, "qualifier": q, "ratio": ratio, "uncertainty": d["uncertainty"], "refinement_mode": mode,
            "uncertainty_basis": basis, "levels": d["q_levels"], "level_states": d["level_states"]}


def _trapping(cav_poles: list, ring: dict, status: str, unknown: list = ()) -> dict:
    """Descriptive block of the cavity poles (dominant by |a(190)|, slowest by decay time) with the lifetime
    qualifier (``_lifetime``).  slowest_over_bh_decay_time_sigma is the uncertainty the qualifier was decided with
    (lifetime_refinement_mode ESTIMATE: refinement + method + controls + interpolation; LEVELS: the same without the
    refinement, the levels and their states beside it); None when unknown.

    ``unknown`` are the oscillatory components whose cavity-pole status is unknown (``_pole`` None: an undecided mode
    comparison or root check, or an undecided BH-likeness).  One with a larger |a(190)| or a longer decay time than
    every confirmed pole may be the dominant or the slowest cavity pole, so that pole is UNDETERMINED: its fields are
    None and the confirmed pole and the undecided components are named beside them (an unknown is never 'not a pole').
    The lifetime qualifier is then that of the slowest confirmed pole when it is LONG_LIVED (the slowest cavity pole
    decays at least as slowly), and UNQUANTIFIED otherwise."""
    dom = max(cav_poles, key=lambda c: c["amplitude_at_start_over_A_ref"])
    slow = max(cav_poles, key=lambda c: c["decay_time"])
    dom_u = [c["omega"] for c in unknown if c["amplitude_at_start_over_A_ref"] > dom["amplitude_at_start_over_A_ref"]]
    slow_u = [c["omega"] for c in unknown if c["decay_time"] > slow["decay_time"]]
    lt = _lifetime(slow, "slowest confirmed cavity pole" if slow_u else "slowest cavity pole")
    if slow_u and lt["state"] != LONG_LIVED:
        lt = {**lt, "state": UNQUANTIFIED,
              "qualifier": (f"lifetime unquantified (a component whose cavity-pole status is unknown decays more slowly "
                            f"than every confirmed cavity pole: {slow_u}; the slowest confirmed one is "
                            f"{lt['state'] or 'unquantified'})")}
    return {"dominant_pole": None if dom_u else dom["omega"],
            "dominant_decay_time": None if dom_u else dom["decay_time"],
            "dominant_sigma": None if dom_u else _pole_sigma(dom),
            "dominant_state": UNDETERMINED if dom_u else "DETERMINED",
            "dominant_confirmed_pole": dom["omega"], "dominant_undecided_components": dom_u,
            "slowest_pole": None if slow_u else slow["omega"],
            "slowest_decay_time": None if slow_u else slow["decay_time"],
            "slowest_sigma": None if slow_u else _pole_sigma(slow),
            "slowest_state": UNDETERMINED if slow_u else "DETERMINED",
            "slowest_confirmed_pole": slow["omega"], "slowest_confirmed_decay_time": slow["decay_time"],
            "slowest_undecided_components": slow_u,
            "lifetime_of": "slowest confirmed cavity pole (a lower bound)" if slow_u else "slowest cavity pole",
            "slowest_over_bh_decay_time": lt["ratio"], "slowest_over_bh_decay_time_sigma": lt["uncertainty"],
            "slowest_over_bh_decay_time_sigma_basis": lt["uncertainty_basis"],
            "slowest_over_bh_decay_time_levels": lt["levels"], "lifetime_refinement_mode": lt["refinement_mode"],
            "lifetime_level_states": lt["level_states"],
            "lifetime_state": lt["state"], "qualifier": lt["qualifier"], "ringing_status": ring.get("status"),
            "class_status": status}


# ------------------------------------------------------------------ amplitudes
def _measure_other(a: dict) -> Optional[float]:
    """The non-refinement uncertainty of an amplitude measure (measures.per_level, A_ref units): its control and
    interpolation terms when both are ASSESSED, else None (unknown, never zero: a term not assessed, a control that
    lost the measure, or a record without per-measure terms)."""
    if a.get("controls_state") != ASSESSED or a.get("interp_state") != ASSESSED:
        return None
    return combine(a.get("sigma_controls"), a.get("sigma_interp"))


def _below(value, other: Optional[float], lad) -> dict:
    """One late amplitude term against WEAK_AMPLITUDE, decided on its refinement ladder ``lad`` (evidence.decide;
    ``other`` its non-refinement terms), symmetrically like the TRAPPED share and the lifetime qualifier: BELOW
    (value + K_SIG u < W), NOT_BELOW (decisively not weak: value - K_SIG u >= W), STRADDLES (its K_SIG band contains
    W), on the estimate or on every refinement level (LEVEL_DEPENDENT when the levels disagree), or None (no
    decision: an unknown term or an UNQUANTIFIED ladder, whatever the value; a missing value).  Only NOT_BELOW is a
    negative finding: a fine value at or above W with an unknown uncertainty, or with coarser levels below it, is not
    one (a comparison that could not be made is not read as a failure)."""
    W, K = rules.WEAK_AMPLITUDE, rules.K_SIG
    rule = lambda q, u: BELOW if q + K * u < W else (NOT_BELOW if q - K * u >= W else STRADDLES)
    d = decide(rule, value, other, [lad], ladder_levels(lad))
    if not _finite(value):
        d["state"] = None
    lv = lad if isinstance(lad, dict) else {}
    d.update(ladder_state=lv.get("state"), ladder_sigma_num=lv.get("sigma_num"))   # kept: descriptive when NA
    return d


def _packet_control(pu: dict, i: int) -> Optional[float]:
    """Relative control term of packet i's amplitude: the sum over every control (sum_rel_da); None if a control lost,
    split or could not be assigned to the packet, or controls were not assessed."""
    pc = pu.get("controls") or {}
    if pc.get("state") != ASSESSED:
        return None
    if "sum_rel_da" in pc:
        s = pc["sum_rel_da"] or []
        return s[i] if i < len(s) else None
    rows = pc.get("per_control") or []
    vals = [(r.get("da_rel") or [])[i] if i < len(r.get("da_rel") or []) else None for r in rows]
    return combine(*vals) if rows else None


def _packet_interp(pu: dict, i: int) -> Optional[float]:
    """Relative interpolation term of packet i's amplitude (signatures._pulse_interp, re-audit I2-F4); None when the
    packet was lost in the refit or the term was not assessed (unknown, never zero)."""
    pi = pu.get("interpolation") or {}
    if pi.get("state") != ASSESSED:
        return None
    s = pi.get("rel_da") or []
    return s[i] if i < len(s) else None


def _late_amplitude_terms(sig: dict) -> list:
    """(name, value, decision) of every late amplitude the delayed correction can peak in, each decided against
    WEAK_AMPLITUDE (``_below``): A_res_L and, when part of [100, 190) lies after t_c(8), A_res_PR (each on its own
    ladder with its control + interpolation terms), and every packet (its a_levels ladder with its method term,
    |analytic - crest envelope| amplitude, its control term and its interpolation term: the terms of atlas._amp_terms;
    any unknown decides nothing)."""
    am, pu = sig["amplitudes"], sig["pulses"]
    tc8 = ((sig.get("onset") or {}).get("t_c") or {}).get("8")
    keys = ["A_res_L"] + (["A_res_PR"] if (tc8 is None or tc8 < rules.WINDOWS["L"][0]) else [])
    terms = []
    for k in keys:
        a = am.get(k) or {}
        terms.append((k, a.get("value"), _below(a.get("value"), _measure_other(a), a)))
    for i, p in enumerate(pu.get("pulses") or []):
        a, rel, reli = p.get("amplitude_over_A_ref"), _packet_control(pu, i), _packet_interp(pu, i)
        other = (None if (rel is None or reli is None or not _finite(a)) else
                 combine(p.get("sigma_method_amplitude_over_A_ref"), rel * a, reli * a))
        terms.append((f"packet at {p['t']:.1f} M", a, _below(a, other, p.get("a_levels"))))
    return terms


# ------------------------------------------------------------------ classes
def classify(entry, sig: dict) -> dict:
    model = entry.model
    cav = STRUCTURE[model]["cavity"]
    win = sig["windows"]
    pu = sig["pulses"]
    ring = sig.get("ringing") or {}
    warn = sig.get("warnings") or {}
    out = {"structure": STRUCTURE[model], "tables": {}, "class_status": {}, "weaker_satisfied": [],
           "would_upgrade_if": []}
    if not entry.usable_for_claims:
        # a QH entry whose original independent-PDE test fails by design (library validation_assessment): the
        # INCONCLUSIVE state records that test, not a failed model (response-library/docs/VALIDATION.md section 6)
        by_design = (getattr(entry, "validation_assessment", None) or {}).get("classification") == \
            "ORIGINAL_TEST_FAILED_BY_DESIGN"
        out.update(label="INCONCLUSIVE", reason="LIBRARY_GATE: " + (
            "a validation test failed, not the model (library assessment ORIGINAL_TEST_FAILED_BY_DESIGN); "
            if by_design else "") + "; ".join(entry.reasons))
        return out

    pk = _Packets(pu)
    n = pk.n
    loop_test = sig.get("loop_delay_test")
    pre = (warn.get("PRE_ONSET") or {}).get("state")
    deficit = (warn.get("BH_DEFICIT_L") or {}).get("state")
    tc8 = ((sig.get("onset") or {}).get("t_c") or {}).get("8", pu.get("t_onset_reference"))
    need = lambda x: x if pk.searched else NOT_RUN

    # ---- CLEAN_ECHO_TRAIN
    scatter = pu.get("spacing_scatter")
    stable = None if (pk.counts is None or pk.zero) else pk.equal     # a zero count on every level is vacuous
    after = _after_onset(pk, pre, tc8, (NOT_RUN, "no packet found"))
    # a crest maximum rejected by the support test may be a packet (leakage-limited search): it would add a spacing,
    # which can make an irregular train regular or a pulse-like one not pulse-like (a narrower spacing), never the
    # reverse of the latter; so with rejected maxima scatter decides nothing and only 'not pulse-like' stands
    leak_note = (f"crest maxima rejected by the support test (per level {pu.get('n_rejected_hilbert_leakage')}) may be "
                 "packets that change the spacing") if pk.leakage else ""
    pl = pu.get("pulse_like")
    clean = [
        _crit("cavity structure", PASS if cav else FAIL),
        _crit("pulse search completed against a complete floor", PASS if pk.complete else NOT_RUN, pk.state,
              "" if pk.complete else "a train is a positive finding: it needs a COMPLETE floor"),
        _crit(">= 3 separated packets", tri(pk.at_least(rules.TRAIN_MIN_PULSES)), n),
        _crit("pulse-like (FWHM <= 0.5 spacing)",
              need(NA if (n or 0) < 2 else (NOT_RUN if (pk.leakage and pl is True) else tri(pl))), pl,
              leak_note if (pk.leakage and pl is True) else ""),
        _crit("spacing scatter <= 0.25", need(NA if scatter is None else NOT_RUN if pk.leakage else
                                             (PASS if scatter <= rules.SPACING_SCATTER else FAIL)), scatter,
              leak_note if (pk.leakage and scatter is not None) else ""),
        _crit("count stable across levels", need(tri(stable)), pk.counts,
              "no packet on any level: nothing to compare" if pk.zero else ""),
        _crit("first packet after t_c(8)", after[0], None, after[1]),
        _crit(LOOP_ROW, need(NA if (n or 0) < 2 else (NOT_RUN if loop_test is None else
                                                     {"PASS": PASS, "FAIL": FAIL}.get(loop_test.get("status"), NOT_RUN))),
              None if loop_test is None else loop_test.get("summary"),
              "" if loop_test is None else str(loop_test.get("status"))),
    ]
    out["tables"]["CLEAN_ECHO_TRAIN"] = clean
    clean_st = class_status(clean)
    loop_conflict = clean[-1]["status"] == FAIL and all(c["status"] == PASS for c in clean[:-1])

    # ---- TRAPPED_RESONANCE
    if model == "QH":
        a_st, a_val, a_note = _qh_loop_band(sig)
        a_rows = [_crit(f"(a) loop admits a long-lived pole on the packet band (first-order Q = Re w tau_loop / "
                        f"(2|ln|L||) >= {rules.CAVITY_Q_MIN:g}, valid only there)", a_st, a_val, a_note)]
        b_st, b_note = NA, ("no mode spectrum is computed: this QH implementation has no validated complex-frequency "
                            "continuation of its reflectivity")
    else:
        a_rows = _trapped_a(ring)
        spL = (sig.get("spectral") or {}).get("L") or {}
        n_assoc = spL.get("n_peaks_associated_with_verified_modes")
        if not getattr(entry, "modes", None):
            b_st, b_note = NA, "no verified modes to associate"
        elif spL.get("floor_state") not in (COMPLETE, REFINEMENT_ONLY) or not isinstance(n_assoc, int):
            b_st, b_note = NOT_RUN, f"spectral floor {spL.get('floor_state')}, association count {n_assoc}"
        elif n_assoc >= 2:
            b_st, b_note = (PASS, "") if spL["floor_state"] == COMPLETE else (NOT_RUN, "lines on a REFINEMENT_ONLY floor")
        else:
            b_st, b_note = FAIL, ""
    a_status = _all(*[c["status"] for c in a_rows])
    if clean_st == PASS:
        no_train = FAIL, "the echo-train criteria pass"
    elif loop_conflict:
        no_train = NOT_RUN, "CONFLICTING: a regular pulse-like train fails only the loop-delay test"
    elif pk.at_most(rules.TRAIN_MIN_PULSES - 1):
        no_train = PASS, f"at most {rules.TRAIN_MIN_PULSES - 1} separated packets on every level {pk.counts}"
    elif pk.complete and pk.equal and (n or 0) >= rules.TRAIN_MIN_PULSES and (
            pu.get("pulse_like") is False or
            (scatter is not None and scatter > rules.SPACING_SCATTER and not pk.leakage)):
        # an irregular spacing decides nothing when a rejected maximum may be a packet (it would add a spacing)
        no_train = PASS, "packets not pulse-like (every width measured) or irregularly spaced"
    else:
        no_train = NOT_RUN, "no converged negative evidence against an echo train"
    feature_none_found = {"NOT_RAISED": (PASS, "no packet; pre-onset residual below its numerical floor"),
                          "CLEARED": (PASS, "no packet; pre-onset residual numerical (PRE_ONSET CLEARED)"),
                          "NOT_APPLICABLE": (NA, "no packet and no interface")}.get(
        pre, (NOT_RUN, f"no packet, and PRE_ONSET {pre}: the first feature is not located"))
    feature = _after_onset(pk, pre, tc8, feature_none_found)
    late = _late_resolved(win["L"], deficit)
    trapped = [
        _crit("cavity structure", PASS if cav else FAIL),
        _crit("late residual resolved (L)", late[0], win["L"].get("snr_num"), late[1]),
        *a_rows,
        _crit("(b) >= 2 late spectral lines associated with verified modes (supporting only)", b_st,
              None if model == "QH" else ((sig.get("spectral") or {}).get("L") or {}).get(
                  "n_peaks_associated_with_verified_modes"), b_note, SUPPORTING),
        _crit("no echo train", no_train[0], pk.counts, no_train[1]),
        _crit("first feature after t_c(8)", feature[0], None, feature[1]),
    ]
    out["tables"]["TRAPPED_RESONANCE"] = trapped
    trapped_st = class_status(trapped)

    # ---- STELLAR_RESPONSE
    rstat, fstate = ring.get("status"), ring.get("floor_state")
    comps = ring.get("stable_components") or []
    bh_of = [(c, _bh_likeness(c)) for c in comps if not c.get("non_oscillatory")]
    late_non_bh = [c for c, b in bh_of if b is False]          # decided: not the BH mode
    bh_undecided = [c for c, b in bh_of if b is None]          # BH-likeness not decided: neither
    has_bh = any(c.get("bh_qnm_like") for c in comps)
    rec = ring.get("bs_recoverability") or []
    calibrated = bool(rec) and all(r.get("state") == "CALIBRATED" and r.get("A_thr_over_A_ref") is not None for r in rec)
    remainder = ring.get("unmodelled_remainder") or {}
    if rstat != "OK" or fstate != COMPLETE:
        only_bh, ob_note = NOT_RUN, f"ringing extraction {rstat} on a {fstate} floor"
    elif late_non_bh:
        only_bh, ob_note = FAIL, "another oscillatory stable component"
    elif bh_undecided:
        only_bh, ob_note = NOT_RUN, (f"the BH-likeness of {[c['omega'] for c in bh_undecided]} is not decided "
                                     f"(bh_qnm_like_state {[_bh_state(c) for c in bh_undecided]}: "
                                     "LEVEL_DEPENDENT accepted on some refinement level and not on another, UNQUANTIFIED "
                                     "an unknown term or missing levels): not decisive")
    elif not has_bh:
        only_bh, ob_note = NOT_RUN, "no BH-like component extracted"
    elif not calibrated:
        only_bh, ob_note = NOT_RUN, ("'no other pole recovered' is not calibrated (every injected test pole needs a "
                                     "known A_thr)")
    elif remainder.get("oscillatory") is not False and remainder.get("resolved_fraction"):
        # the stable poles leave resolved structure: oscillatory (or of unknown character) late signal not modelled
        # by any stable pole, so "only the BH mode" is neither shown nor refuted
        only_bh, ob_note = NOT_RUN, (f"resolved remainder after the stable poles (oscillatory "
                                     f"{remainder.get('oscillatory')}, max crest/floor "
                                     f"{remainder.get('max_crest_over_floor')})")
    else:
        only_bh, ob_note = PASS, ""
    if not pk.searched or not pk.equal:
        prompt_only, po_note = NOT_RUN, f"pulse search {pk.state}, counts {pk.counts}"
    else:
        t0 = pu["pulses"][0]["t"] if (n and pu.get("pulses")) else None
        late_pk = (n or 0) >= 2 or (t0 is not None and t0 >= rules.WINDOWS["L"][0])
        if late_pk:
            prompt_only, po_note = ((FAIL, f"separated packet(s) at {[round(p['t'], 1) for p in pu['pulses']]} M")
                                    if pk.complete else (NOT_RUN, "packets found only against a REFINEMENT_ONLY floor"))
        elif pk.at_most(1):
            prompt_only, po_note = PASS, f"search window {pu.get('search_window')}"
        else:
            prompt_only, po_note = NOT_RUN, "count not bounded against a REFINEMENT_ONLY floor"
    lines_st, lines_val, _ = _no_late_lines(sig, _bh_line)
    late_s = tri(window_resolved(win["L"]))
    stellar = [
        _crit("no photon-sphere cavity, no sharp interface", PASS if not cav else FAIL),
        _crit("residual resolved in P or R", _any(tri(window_resolved(win["P"])), tri(window_resolved(win["R"])))),
        _crit("late residual resolved (L)", late_s, win["L"].get("snr_num"), f"window state {win['L'].get('state')}"),
        _crit("no separated packet after the prompt packet", prompt_only, pk.counts, po_note),
        _crit("no late spectral line other than the BH mode (L, L1, L2)", lines_st, lines_val),
        _crit("only oscillatory late component is the Schwarzschild n = 0 mode", only_bh,
              {"other_oscillatory": [c["omega"] for c in late_non_bh],
               "bh_likeness_undecided": [[c["omega"], _bh_state(c)] for c in bh_undecided],
               "non_oscillatory_tail_approximants": [c["omega"] for c in comps if c.get("non_oscillatory")],
               "not_recovered_above_A_thr": [[r.get("omega"), r.get("A_thr_over_A_ref"), r.get("state")] for r in rec],
               "unmodelled_remainder": ring.get("unmodelled_remainder")},
              ob_note),
        _crit("late residual is BH-ringdown removal (BH_DEFICIT confirmed in L)",
              PASS if deficit == "CONFIRMED" else (FAIL if deficit in ("CLEARED", "NOT_RAISED") else NOT_RUN), deficit),
    ]
    out["tables"]["STELLAR_RESPONSE"] = stellar
    stellar_st = class_status(stellar)

    # ---- WEAK_DELAYED_CORRECTION
    terms = _late_amplitude_terms(sig)
    W = rules.WEAK_AMPLITUDE
    by_state = lambda *sts: [n for n, _, d in terms if d["state"] in sts]
    if by_state(NOT_BELOW):
        weak_amp, wa_note = FAIL, f"value - K_SIG sigma at or above {W:g} A_ref (decisively not weak): " \
                                  f"{by_state(NOT_BELOW)}"
    elif by_state(None, LEVEL_DEPENDENT, STRADDLES):
        weak_amp, wa_note = NOT_RUN, "; ".join(x for x in (
            f"no decision (a term unknown, or its ladder UNQUANTIFIED): {by_state(None)}" if by_state(None) else "",
            f"changes with resolution: {by_state(LEVEL_DEPENDENT)}" if by_state(LEVEL_DEPENDENT) else "",
            f"K_SIG band straddles {W:g} A_ref: {by_state(STRADDLES)}" if by_state(STRADDLES) else "") if x)
    else:
        weak_amp, wa_note = PASS, ""
    weak_val = {"terms [name, value, sigma]": [[n, v, d["uncertainty"]] for n, v, d in terms],
                "term_decisions": [{"name": n, "state": d["state"], "refinement_mode": d["refinement_mode"],
                                    "sigma": d["uncertainty"], "level_values": d["q_levels"],
                                    "level_states": d["level_states"], "ladder_state": d["ladder_state"],
                                    "ladder_sigma_num": d["ladder_sigma_num"]} for n, _, d in terms],
                "sigma_basis": "the uncertainty each term was decided with: refinement (CONVERGED estimate) + other "
                               "terms; on the levels (refinement_mode LEVELS) the other terms alone, the ladder's "
                               "NON_ASYMPTOTIC sigma_num being a descriptive level spread",
                "peak": max((v for _, v, _ in terms if v is not None), default=None)}
    first_pk = _after_onset(pk, pre, tc8, (FAIL, "no delayed packet: the class needs one"))
    at_most2 = pk.at_most(2)
    weak = [
        _crit("cavity structure", PASS if cav else FAIL),
        _crit("residual resolved in L", late[0], win["L"].get("snr_num"), late[1]),
        _crit("first packet after t_c(8)", first_pk[0], None, first_pk[1]),
        _crit("at most two separated packets (completed search, count stable across levels)",
              FAIL if (pk.complete and pk.counts and min(pk.counts) > 2) else tri(at_most2), pk.counts),
        _crit(f"peak + 3 sigma below {W:g} A_ref", weak_amp, weak_val, wa_note),
        _crit("not a trapped resonance", _neg(a_status), None, f"TRAPPED criterion (a): {a_status}"),
    ]
    out["tables"]["WEAK_DELAYED_CORRECTION"] = weak
    weak_st = class_status(weak)

    # ---- NO_RESOLVED_DEVIATION
    wr = {k: window_resolved(v) for k, v in win.items()}
    w_st = FAIL if True in wr.values() else (NOT_RUN if (None in wr.values() or not {"P", "R", "L"} <= set(wr)) else PASS)
    if pk.complete and n:
        p_st = FAIL
    elif pk.zero:
        p_st = PASS
    else:
        p_st = NOT_RUN
    l_st, l_val, _ = _no_late_lines(sig)
    out["tables"]["NO_RESOLVED_DEVIATION"] = [
        _crit(f"every window below {rules.K_FLOOR:g}x its floor", w_st, wr),
        _crit("no packet on any level of a completed search", p_st, pk.counts, f"pulse search {pk.state}"),
        _crit("no late spectral line above the floor (L, L1, L2)", l_st, l_val),
    ]
    nrd_st = class_status(out["tables"]["NO_RESOLVED_DEVIATION"])

    cav_poles = [c for c in comps if c.get("cavity_pole") is True]
    if cav_poles:
        unknown = [c for c in comps if not c.get("non_oscillatory") and _bh_likeness(c) is not True
                   and _pole(c, ring.get("mode_comparison") or []) is None]
        out["trapping"] = _trapping(cav_poles, ring, trapped_st, unknown)

    order = [("CLEAN_ECHO_TRAIN", clean_st), ("TRAPPED_RESONANCE", trapped_st), ("STELLAR_RESPONSE", stellar_st),
             ("WEAK_DELAYED_CORRECTION", weak_st), ("NO_RESOLVED_DEVIATION", nrd_st)]
    out["class_status"] = dict(order)
    names = [k for k, _ in order]
    passing = [k for k, st in order if st == PASS]
    undetermined = [k for k, st in order if st == UNDETERMINED]
    not_run = sorted({f"{k}: {c['criterion']}" for k, tab in out["tables"].items() if k in undetermined
                      for c in tab if c["status"] == NOT_RUN and c.get("role") != SUPPORTING})
    if loop_conflict:
        out.update(label="INCONCLUSIVE", reason=(
            f"CONFLICTING: {n} separated, pulse-like, regularly spaced packets pass every other echo-train criterion "
            f"but the loop-delay test fails ([spacing, tau_loop, uncertainty, status] = {loop_test.get('summary')})"))
        out["would_upgrade_if"] = [f"CLEAN_ECHO_TRAIN: {LOOP_ROW}"]
    elif len(passing) > 1:
        out.update(label="INCONCLUSIVE", reason=f"CONFLICTING: {', '.join(passing)} all pass although their "
                                                "definitions exclude each other")
        out["conflicting_classes"] = passing
    elif passing:
        label = passing[0]
        blocked = [k for k in names[:names.index(label)] if k in undetermined]
        if not blocked:
            out.update(label=label, reason="")
        else:
            out.update(label="INCONCLUSIVE", reason=f"UNDETERMINED: {label} passes but the stronger "
                                                    f"{', '.join(blocked)} cannot be excluded (criteria not run)")
            out["would_upgrade_if"] = not_run
    elif undetermined:
        out.update(label="INCONCLUSIVE", reason=f"UNDETERMINED: {', '.join(undetermined)} neither passes nor fails")
        out["would_upgrade_if"] = not_run
    else:
        out.update(label="INCONCLUSIVE", reason="NO_CLASS: every class fails at least one evaluated criterion")
        out["would_upgrade_if"] = sorted({f"{k}: {c['criterion']}" for k, tab in out["tables"].items() for c in tab
                                          if c["status"] == FAIL and c.get("role") != SUPPORTING})
    out["criteria_not_run"] = not_run
    return out


def _pole_sigma(c) -> dict:
    """A pole's uncertainty terms as stored (a descriptive record: no decision reads it): the refinement sigma_num of
    Re and Im with their ladder states (a NON_ASYMPTOTIC sigma_num is a descriptive level spread, not an uncertainty),
    the method spreads and the control terms."""
    re, im = c.get("re") or {}, c.get("im") or {}
    return {"num": [re.get("sigma_num"), im.get("sigma_num")], "num_state": [re.get("state"), im.get("state")],
            "method": [c.get("sigma_method_re"), c.get("sigma_method_im")],
            "controls": [c.get("sigma_controls_re"), c.get("sigma_controls_im")],
            "controls_state": c.get("controls_state"),
            "interpolation": [c.get("sigma_interp_re"), c.get("sigma_interp_im")], "interp_state": c.get("interp_state")}
