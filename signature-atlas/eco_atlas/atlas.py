"""The signature atlas: per-entry summary, traceable claims, trends and the open items.

Every claim is a list of clauses, each evaluated on computed fields of ``signatures.json`` (or of a targeted
result file) as PASS, FAIL or UNTESTED and each carrying the evidence basis of its own inputs; the statement,
numbers and caveats are generated from the same fields.  Nothing is asserted by hand: a clause whose input is
missing, unquantified or not computed is UNTESTED, never PASS.  Status values:

ESTABLISHED                  every clause passes on the complete accepted population, with quantified
                             numerical evidence (refinement, controls, interpolation; Richardson-type
                             estimates, not rigorous bounds) and the stated margins;
INTERNAL_CONSISTENCY         every clause passes, and the clauses compare two computations of the same frozen
                             equations (time-domain extraction vs complex-plane root, production record vs the
                             real-axis prescription): not an independent physics benchmark;
NEGATIVE                     a search with a stated criterion and a quantified floor was completed on every
                             accepted entry it names and found nothing;
<KIND>_REFINEMENT_ONLY       as ESTABLISHED, INTERNAL_CONSISTENCY or NEGATIVE (e.g. ESTABLISHED_REFINEMENT_ONLY),
                             but at least one clause rests on refinement and interpolation terms only (the
                             library's systematic controls were not assessed for it);
NOT_ESTABLISHED              at least one clause fails;
UNDETERMINED                 no clause fails, but at least one could not be evaluated (named in the claim) or rests
                             on unquantified evidence;
UNTESTED                     the record or control the statement needs does not exist, or is stale;
LIMITATION                   display-only or scope statements (inconclusive entries, missing methods).

Each claim also carries ``evidence_basis``: the weakest basis of its clauses (COMPLETE, REFINEMENT_ONLY or
UNQUANTIFIED; a clause without a basis counts as UNQUANTIFIED, never as COMPLETE).  Window evidence follows one
rule: on a REFINEMENT_ONLY floor a negative finding (not resolved, no packet, nothing found) is usable and a positive
one is not (the missing control term can only raise the floor); on an UNQUANTIFIED floor neither is.  A comparison
that agrees within known uncertainty terms still agrees when an unknown non-negative term is added; a disagreement
may not, so a tension without the controls term is UNTESTED.  Likewise a tolerance test (|x| + u <= tol, u the
uncertainty of x) passes on the basis of its inputs and fails only on a COMPLETE basis (for a quantity tested on each
refinement level, only when every level exceeds tol by more than u).  A producer's stored PASS or FAIL is never read
as decisive: the clause is decided from the producer's numbers, and a stored status that disagrees with them is
UNTESTED.  A component found in a control record is a positive finding against that record's floor (controls
NOT_ASSESSED: REFINEMENT_ONLY), so a changed, moved or new pole of a control fails only against a COMPLETE control
floor; a warning state decides as its producer graded it (the raw follow-up value is never compared without its
uncertainty).  Refinement evidence follows one rule (evidence.decide): the sigma_num of a NON_ASYMPTOTIC ladder is a
descriptive level spread, kept in the records and never used as an uncertainty.  A pointwise floor whose window has a
NON_ASYMPTOTIC segment carries the larger level difference there as its refinement term (``refinement_term``
DESCRIPTIVE_SPREAD in the floor's states): a search against it is a search against a descriptive spread, not against a
guaranteed bound, and the claims that read such floors list them.  A decision on a quantity computed
from ladders that are all CONVERGED uses their Richardson-type estimates (refinement_mode ESTIMATE, as before); with a
NON_ASYMPTOTIC ladder (none UNQUANTIFIED) the quantity is taken on each of the three refinement levels (same index =
same resolution) and decided with the other terms alone (LEVELS); an outcome that changes with resolution (a
producer's SEEN_LEVEL_DEPENDENT, ROOT_FOUND_LEVEL_DEPENDENT or LEVEL_DEPENDENT, or a level-wise decision of the atlas
itself) is UNTESTED, and an UNQUANTIFIED or missing ladder, missing levels or an unknown other term decide nothing
(UNTESTED).  Scope of every claim:
experiment E0 only (sigma 4 M, r*_s 55, r*_o 95, 520 M) unless it says otherwise, axial l = 2, the four discrete
parameter points per family (no statement about values between them), and each model's own scope (GS thin shell
axial subclass; WH thin-shell Schwarzschild wormhole, not Damour-Solodukhin; BS fixed-background axial test field;
QH OWA reflection prescription, not a spacetime).  No claim is a statement about identifying an object or about
observability: there is no detector, noise or parameter estimation in this stage.
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import textwrap
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

from eco_signatures import RULES_VERSION, __version__, paths, rules
from eco_signatures.classify import LOOP_ROW, SUPPORTING, _bh_likeness, _Packets
from eco_signatures.evidence import (ESTIMATE, LEVEL_DEPENDENT, LEVELS, combine, decide, decision_sigma, ladder_levels,
                                     refinement_mode)
from eco_signatures.measures import ONSET_T_MIN
from eco_signatures.paths import RESULTS
from eco_signatures.ringing import BH_QNM
from eco_signatures.ringing import component_sigma as _component_sigma
from eco_signatures.ringing import component_terms as _component_terms

from . import paths as atlas_paths
from .paths import ATLAS, assert_writable

SCOPE = ("E0 only (unit left-going Gaussian, sigma = 4 M, r*_s = 55 M, r*_o = 95 M, record 520 M); axial l = 2, "
         "G = c = M = 1; four discrete parameter points per family, no statement between them")
PASS, FAIL, UNT = "PASS", "FAIL", "UNTESTED"
COMPLETE, REFINEMENT_ONLY, UNQUANTIFIED = "COMPLETE", "REFINEMENT_ONLY", "UNQUANTIFIED"
VERIFIED = "VERIFIED_BY_VARIATION"
TAU_BH = 1 / abs(BH_QNM.imag)
TARGETED = (("controls", "controls.json"), ("unlisted", "unlisted_poles.json"), ("qh_long", "qh_long_packets.json"))
_RANK = {COMPLETE: 0, REFINEMENT_ONLY: 1, UNQUANTIFIED: 2}


class StaleInputError(RuntimeError):
    pass


def _sha(path: Path) -> str:
    """sha256 of a file's bytes (chunked).  Re-hashed on every call: no cache, so a file rewritten within one clock
    tick with the same size is never taken for the recorded one."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _g(x, nd=4):
    return "-" if x is None else f"{x:.{nd}g}"


def _finite(*xs) -> bool:
    return all(isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x) for x in xs)


def _wtxt(w) -> str:
    """A complex frequency [re, im] as text ('unknown' when either part is not a finite number)."""
    ok = isinstance(w, (list, tuple)) and len(w) == 2 and _finite(*w)
    return f"{w[0]:.6g}{w[1]:+.6g}i" if ok else "unknown"


def _rng(vals, nd=3) -> str:
    """'min-max' of the measured values; '-' when none is measured, and the number of unmeasured ones."""
    v = [x for x in vals if _finite(x)]
    out = "-" if not v else (_g(min(v), nd) if min(v) == max(v) else f"{_g(min(v), nd)}-{_g(max(v), nd)}")
    return out + (f" ({len(vals) - len(v)} not measured)" if v and len(v) < len(vals) else "")


def _rel(p) -> str:
    """Repository-relative posix path of p.  A file under a redirected output folder (ECO_SIGNATURES_OUTPUT for the
    stage-3 results, ECO_ATLAS_OUTPUT for the atlas, as in the two ``verify`` commands) is named at its default
    location, so a regenerated atlas records the same paths as the stored one (its hashes say which bytes were read); a
    path outside the repository stays absolute."""
    p = Path(p).resolve()
    for out, default in ((paths.RESULTS, paths.STAGE_ROOT / "results"), (atlas_paths.ATLAS, atlas_paths.ATLAS_ROOT)):
        try:
            p = Path(default).resolve() / p.relative_to(Path(out).resolve())
            break
        except ValueError:
            continue
    try:
        return p.relative_to(paths.REPO_ROOT.resolve()).as_posix()
    except ValueError:
        return p.as_posix()


# ------------------------------------------------------------------------------------------------ verdicts
def worst(*bases) -> str:
    """Weakest evidence basis, COMPLETE < REFINEMENT_ONLY < UNQUANTIFIED.  Anything else (None, a missing or unknown
    label) counts as UNQUANTIFIED, never as COMPLETE; no argument gives UNQUANTIFIED."""
    return max((b if b in _RANK else UNQUANTIFIED for b in bases), key=_RANK.get, default=UNQUANTIFIED)


def C(text, status, value=None, basis=None) -> dict:
    """One clause; ``basis`` is the evidence basis of its inputs (None reads as UNQUANTIFIED)."""
    return {"clause": text, "status": status, "value": value, "basis": basis}


def basis_of(clauses) -> str:
    """Evidence basis of a claim: the weakest basis of its clauses (a clause without one is UNQUANTIFIED)."""
    return worst(*(c.get("basis") for c in clauses))


def verdict(clauses: list, kind: str) -> str:
    """Status of a claim of the given kind (module doc): a FAIL gives NOT_ESTABLISHED, an UNTESTED clause
    UNDETERMINED; when every clause passes, the claim's basis decides: COMPLETE gives the kind, REFINEMENT_ONLY
    <kind>_REFINEMENT_ONLY, anything weaker UNDETERMINED.  The downgrade applies to every kind."""
    if not clauses:
        return "UNTESTED"
    st = [c["status"] for c in clauses]
    if FAIL in st:
        return "NOT_ESTABLISHED"
    if any(x != PASS for x in st):
        return "UNDETERMINED"
    b = basis_of(clauses)
    return kind if b == COMPLETE else (f"{kind}_REFINEMENT_ONLY" if b == REFINEMENT_ONLY else "UNDETERMINED")


def not_passed(clauses) -> list:
    """The clauses that keep a claim from its kind: not PASS, or PASS on unquantified evidence (named as such)."""
    return ([c["clause"] for c in clauses if c["status"] != PASS] +
            [f"{c['clause']} (evidence basis {c.get('basis')})" for c in clauses
             if c["status"] == PASS and worst(c.get("basis")) == UNQUANTIFIED])


def _claim(cid, title, statement, kind, clauses, inputs, calc, numbers, caveats, scope=SCOPE, **extra) -> dict:
    return {"id": cid, "title": title, "statement": statement, "kind": kind, "status": verdict(clauses, kind),
            **extra, "evidence_basis": basis_of(clauses) if clauses else "-", "clauses": clauses,
            "failed_or_untested": not_passed(clauses), "inputs": inputs, "calculation": calc, "numbers": numbers,
            "scope": scope, "caveats": caveats}


def _downgrade(claim: dict, why: str) -> None:
    """Add an UNTESTED clause (a stale or inconsistent input) to a claim that has clauses, and recompute it."""
    if claim["status"] in ("LIMITATION", "UNTESTED") or not claim["clauses"]:
        return
    claim["clauses"] = claim["clauses"] + [C(why, UNT, None, UNQUANTIFIED)]
    claim["status"] = verdict(claim["clauses"], claim.get("kind", "ESTABLISHED"))
    claim["evidence_basis"] = basis_of(claim["clauses"])
    claim["failed_or_untested"] = not_passed(claim["clauses"])


def _tri(text, x, u, tol, basis=COMPLETE) -> dict:
    """Tolerance clause with the uncertainty u of x (any significance factor included): PASS if |x| + u <= tol, on
    the inputs' basis (a pass within incomplete terms is labelled by it); FAIL if |x| - u > tol on a COMPLETE basis
    only (within incomplete terms the missing one may bring |x| back within tol); otherwise, or when x or u is
    unknown, UNTESTED."""
    val = {"value": x, "uncertainty": u, "tolerance": tol}
    if not _finite(x, u):
        return C(text, UNT, val, UNQUANTIFIED)
    b = worst(basis)
    if abs(x) + u <= tol:
        return C(text, PASS, val, b)
    if abs(x) - u > tol:
        return (C(text, FAIL, val, b) if b == COMPLETE else
                C(text + " (beyond the tolerance within incomplete uncertainty terms: not decisive)", UNT, val, b))
    return C(text, UNT, val, b)


def _levels_tol(text, levels, u, tol, basis, missing="", extra=None) -> dict:
    """Tolerance clause 'x <= tol on every level' for a non-negative quantity (a mismatch) measured on the three
    refinement levels, u its uncertainty from the terms other than refinement (None: not computed, so the clause is at
    best REFINEMENT_ONLY; ``missing`` names those terms).  PASS if max(levels) + u <= tol (u None: max(levels) <= tol,
    within the known terms), on the inputs' basis.  FAIL on a COMPLETE basis only, and only when every level exceeds
    tol by more than u (an excess on some levels alone is a refinement effect; without u the missing term may bring
    it back).  Otherwise UNTESTED with the reason (levels within tol that only u carries beyond it are named so,
    never 'above the tolerance'); without three finite levels, or with a non-finite u, UNTESTED
    (UNQUANTIFIED).  u None is the not-assessed convention of a quantity measured on the levels whose only missing
    term is a control sensitivity that was not computed (a forward prediction); a quantity with an unknown method or
    interpolation term, and one tested on the levels of a NON_ASYMPTOTIC ladder in place of its refinement estimate
    (evidence.decide, LEVELS), is never passed u None: an unknown other term decides nothing there (``_other_terms``:
    the QH-1 delay and mismatch)."""
    lv = list(levels) if isinstance(levels, (list, tuple)) else []
    val = {"levels": lv, "uncertainty": u, "tolerance": tol, **(extra or {})}
    if len(lv) != 3 or not _finite(*lv) or not (u is None or _finite(u)):
        return C(text, UNT, val, UNQUANTIFIED)
    b = worst(basis) if u is not None else worst(basis, REFINEMENT_ONLY)
    if (max(lv) if u is None else max(lv) + u) <= tol:
        return C(text, PASS, val, b)
    if b == COMPLETE and min(lv) - u > tol:
        return C(text, FAIL, val, b)
    mx = f"{max(lv):.3g}" + ("" if u is None else f" + {u:.3g}")
    why = (f"max over the levels {mx} above the tolerance {missing or 'on a ' + b + ' basis'}" if b != COMPLETE
           else f"max over the levels {max(lv):.3g} is within the tolerance, but not with its other terms "
                f"(+ {u:.3g})" if max(lv) <= tol
           else f"max over the levels {max(lv):.3g} +- {u:.3g} is not beyond the tolerance on every level")
    return C(f"{text} ({why}: not decisive)", UNT, val, b)


def _fp_terms(fp: dict) -> tuple:
    """(u, basis, why) of a forward-prediction mismatch as QH-2 and QH-3 read it (evidence.forward_status, the
    producers' rule): u = the control sensitivity max_mismatch_controls + the comparison-window edge (method) term
    max_mismatch_method (rules.QH_FP_EDGE_SHIFT_CARRIER), the edge term alone where the control sensitivity was not
    computed (None: then at best REFINEMENT_ONLY); the basis the recorded label, weakened to that (a missing or unknown
    label reads UNQUANTIFIED, never COMPLETE).  ``why`` names an unknown term that decides nothing (u None): an edge
    term unknown or not recorded, or a control sensitivity recorded but not finite (a failed computation, not 'not
    assessed'); None when the terms are usable.  Shared with fig5 and fig9 (figures), which judge as the atlas does."""
    c_mm, meth = fp.get("max_mismatch_controls"), fp.get("max_mismatch_method")
    if meth is None or not _finite(meth):
        return None, UNQUANTIFIED, ("the comparison-window edge term is " + ("not recorded" if meth is None else
                                                                             "not finite") +
                                    ": an unknown method term decides nothing")
    if c_mm is not None and not _finite(c_mm):
        return None, UNQUANTIFIED, "the control sensitivity is recorded but not finite: an unknown term decides nothing"
    b = fp.get("basis") if fp.get("basis") in (COMPLETE, REFINEMENT_ONLY, UNQUANTIFIED) else UNQUANTIFIED
    return (meth if c_mm is None else c_mm + meth), worst(b, COMPLETE if c_mm is not None else REFINEMENT_ONLY), None


def _fp_clause(text: str, fp: dict, extra: dict) -> dict:
    """A forward-prediction mismatch clause (QH-2, QH-3): the mismatch levels against LOOP_IDENTITY_MAX with u = the
    control sensitivity + the comparison-window edge (method) term (_fp_terms).  An unknown or unrecorded method term,
    or a non-finite control sensitivity, decides nothing (UNTESTED, UNQUANTIFIED: _levels_tol is never given u None for
    it); with the method term known and the control sensitivity not computed, levels + method decide a PASS on a
    REFINEMENT_ONLY basis; checked against the producer's stored status."""
    u, b, why = _fp_terms(fp)
    if why:
        return C(f"{text} ({why})", UNT, extra, UNQUANTIFIED)
    cl = _levels_tol(text, fp.get("max_mismatch_levels"), u, rules.LOOP_IDENTITY_MAX, b,
                     "without its control sensitivity (refinement-only basis)"
                     if fp.get("max_mismatch_controls") is None else "", extra)
    return _checked(cl, fp.get("status"))


def _fp_sentence(states: dict, what: str, how: str) -> str:
    """The forward-prediction outcomes as a sentence: ``states`` {label: clause status}; a prediction is stated only
    where its clause passed, a FAIL as exceeding the tolerance, anything else as not decided."""
    by = {k: [lab for lab, st in states.items() if st == k] for k in (PASS, FAIL, UNT)}
    parts = ([f"for {', '.join(by[PASS])} the loop L = R_b R_QH predicts {what} {how}"] if by[PASS] else []) + (
        [f"for {', '.join(by[FAIL])} the forward prediction exceeds that tolerance on every level by more than its "
         "uncertainty"] if by[FAIL] else []) + (
        [f"for {', '.join(by[UNT])} the forward prediction is not decided (with its sensitivity to where the comparison "
         "window starts and ends, the mismatch is not shown within the tolerance)"] if by[UNT] else [])
    return "; ".join(parts)


def _checked(clause: dict, status) -> dict:
    """A clause decided from a producer's numbers, checked against the status the producer stored for the same rule
    (PASS exactly when the clause passes): a stored status that disagrees with its own numbers is an inconsistent
    input, UNTESTED (UNQUANTIFIED).  A missing status leaves the numbers to decide."""
    if status is None or (status == PASS) == (clause["status"] == PASS):
        return clause
    return C(f"{clause['clause']} (stored status {status} disagrees with its own levels)", UNT, clause["value"],
             UNQUANTIFIED)


def table_status(tab) -> str:
    """A class table as one clause status: FAIL if a decisive criterion fails; PASS if every decisive criterion
    passes or is NOT_APPLICABLE and at least one passes; otherwise (NOT_RUN, empty table) UNTESTED.  Rows with role
    classify.SUPPORTING are supporting evidence only and do not decide."""
    dec = [c for c in tab or [] if c.get("role") != SUPPORTING]
    st = [c.get("status") for c in dec]
    if FAIL in st:
        return FAIL
    if not dec or PASS not in st or any(x not in (PASS, "NOT_APPLICABLE") for x in st):
        return UNT
    return PASS


def _wstate(s, w) -> str:
    """Floor state of window w of entry s (UNQUANTIFIED when not recorded)."""
    return worst(((s.get("windows") or {}).get(w) or {}).get("state"))


def _inputs(rows):
    return [{"entry_id": s["entry_id"], "file": (s.get("provenance") or {}).get("file"),
             "file_sha256": (s.get("provenance") or {}).get("file_sha256"), "kind": "library_entry"} for s in rows]


def _catalogue_ids(model):
    cat = json.loads(paths.CATALOGUE.read_text(encoding="utf8"))
    return sorted(e["entry_id"] for e in cat["entries"] if e["model"] == model)


def population(sig, model):
    """Accepted rows of a family (sorted by the varied parameter) and a completeness clause: every catalogue entry
    of the family was analysed, and at least one is accepted (bookkeeping: basis COMPLETE)."""
    present = sorted(e for e, s in sig["entries"].items() if s["model"] == model)
    expected = _catalogue_ids(model)
    rows = sorted([s for s in sig["entries"].values() if s["model"] == model and s["usable_for_claims"]],
                  key=lambda s: s["value"])
    ok = present == expected and bool(rows)
    return rows, C(f"population: all {len(expected)} catalogue {model} entries analysed, {len(rows)} accepted",
                   PASS if ok else UNT, {"expected": expected, "analysed": present,
                                         "accepted": [s["entry_id"] for s in rows]}, COMPLETE)


def _modes(x) -> list:
    """[mode_re, mode_im] of a stored refinement_mode: a list or tuple of two, a dict with "re"/"im", or one string
    for both axes; [None, None] when not recorded (an unknown mode, never ESTIMATE)."""
    if isinstance(x, (list, tuple)) and len(x) == 2:
        return [x[0], x[1]]
    if isinstance(x, dict):
        return [x.get("re"), x.get("im")]
    if isinstance(x, str):
        return [x, x]
    return [None, None]


def _comp_terms(c, part):
    """(u_other, basis) of a stable component's Re or Im ("re"/"im"): the terms other than refinement, as
    ringing.component_terms reads them: the method spread plus the control sensitivity and the interpolation term, each
    when ASSESSED (summed; basis COMPLETE with both, REFINEMENT_ONLY without one).  (None, UNQUANTIFIED) when a term is
    unknown (a missing method term, an ASSESSED control or interpolation term without a value) or the component was
    lost in a control or in its interpolation refit: unknown, never zero.  The refinement term is not part of it:
    ESTIMATE adds a CONVERGED estimate, LEVELS decides on the levels."""
    if c is None:
        return None, UNQUANTIFIED
    u, basis = _component_terms(c, part)
    return (None, UNQUANTIFIED) if u is None else (u, basis)


def comp_sigma(c, part):
    """Re or Im uncertainty of a stable component (ringing.component_sigma) when its ladder for that part is CONVERGED:
    refinement estimate + method, plus the control sensitivity and the interpolation term when each was ASSESSED
    (basis REFINEMENT_ONLY without one).  None when the ladder is not CONVERGED (a NON_ASYMPTOTIC sigma_num is a descriptive
    spread: a decision on the component is made on its levels, ``_pole_trend``), when a needed term is unknown or a
    control lost the component.  An unknown term is never replaced by zero."""
    if c is None or (c.get(part) or {}).get("state") != "CONVERGED":
        return None
    return _component_sigma(c, part)[0]


def comp_basis(c) -> str:
    """Evidence basis of a component's Re and Im evidence: COMPLETE with the controls and interpolation terms,
    REFINEMENT_ONLY without one (``_comp_terms``), UNQUANTIFIED when a term is unknown, the component was lost in a
    control or in its interpolation refit, or a part's refinement
    decides nothing (an UNQUANTIFIED or missing ladder, a CONVERGED one without its estimate, a NON_ASYMPTOTIC one
    without its three levels).  A NON_ASYMPTOTIC ladder with its levels keeps the basis of its other terms: it is
    decided on the levels."""
    if c is None:
        return UNQUANTIFIED
    out = []
    for p in ("re", "im"):
        u, b = _comp_terms(c, p)
        mode = refinement_mode(c.get(p))
        known = mode == LEVELS or (mode == ESTIMATE and decision_sigma(c.get(p)) is not None)
        out.append(b if (u is not None and known) else UNQUANTIFIED)
    return worst(*out)


def _find_comp(s, omega):
    return next((c for c in (s.get("ringing") or {}).get("stable_components", []) if c["omega"] == omega), None)


def trend_clause(text, a, b, sa, sb, sign, basis):
    """Clause 'b - a has the given sign, resolved': PASS if sign*(b-a) > K_SIG (sa+sb), on the basis of the inputs;
    FAIL if the opposite sign is resolved on a COMPLETE basis (within incomplete terms it is not decisive);
    UNTESTED if unresolved or a value or uncertainty is missing."""
    if not _finite(a, b, sa, sb):
        return C(text, UNT, [a, b, sa, sb], UNQUANTIFIED)
    d, tol, bas = sign * (b - a), rules.K_SIG * (sa + sb), worst(basis)
    val = {"from": a, "to": b, "difference": b - a, "tolerance": tol}
    if d > tol:
        return C(text, PASS, val, bas)
    if d < -tol:
        return (C(text, FAIL, val, bas) if bas == COMPLETE else
                C(text + " (opposite trend resolved within incomplete terms: not decisive)", UNT, val, bas))
    return C(text, UNT, val, bas)


_RESOLVED, _OPPOSITE, _UNRESOLVED = "RESOLVED", "OPPOSITE", "UNRESOLVED"


def _trend_record(c) -> dict:
    """Refinement record of a GS-2 / WH-2 trend point's pole (stable component c): the refinement mode of each part
    ([Re, Im]: ESTIMATE, LEVELS or None), the terms other than refinement of each part (``_comp_terms``) and the level
    values of both ladders (beside "sigma", which holds CONVERGED estimates only: a descriptive spread never enters)."""
    if c is None:
        return {"refinement_mode": None, "sigma_other_terms": None, "pole_levels": None}
    return {"refinement_mode": [refinement_mode(c.get(p)) for p in ("re", "im")],
            "sigma_other_terms": [_comp_terms(c, p)[0] for p in ("re", "im")],
            "pole_levels": {p: ladder_levels(c.get(p)) for p in ("re", "im")}}


def _trend_rule_text() -> str:
    return ("where a pole ladder is NON_ASYMPTOTIC its level spread is descriptive, not an uncertainty: the step is then "
            "resolved on each of the three refinement levels against the method and control terms alone, and a step "
            "that changes with resolution decides nothing")


def _step_rule(d, u):
    """A trend step d = sign x (b - a) against K_SIG u: RESOLVED, OPPOSITE (resolved the other way) or UNRESOLVED."""
    return _RESOLVED if d > rules.K_SIG * u else _OPPOSITE if d < -rules.K_SIG * u else _UNRESOLVED


def _decay_levels(lv):
    """Decay times 1/|Im| on the refinement levels of an Im ladder (None when a level is missing or zero)."""
    return None if lv is None or any(x == 0 for x in lv) else [1.0 / abs(x) for x in lv]


def _pole_trend(text, a, b, ca, cb, q, sign, basis) -> dict:
    """GS-2 / WH-2 step clause of a pole quantity between the trend points a and b (records with "pole", "sigma",
    "decay_time"; ca and cb their stable components): q "re" (Re of the pole) or "decay" (the decay time 1/|Im|).
    Refinement (module doc): both ends' ladders of that part CONVERGED (ESTIMATE) -> trend_clause with the components'
    complete sigmas, exactly as before; a NON_ASYMPTOTIC ladder at either end (none UNQUANTIFIED, three finite levels
    each: LEVELS) -> the step on each refinement level (same index = same resolution), d_l = sign (b_l - a_l), against
    K_SIG x the non-refinement terms of both ends (``_comp_terms``: method, plus controls where ASSESSED; for the
    decay time divided by Im^2 of the fine pole): PASS when the step is resolved on every level, FAIL (COMPLETE basis
    only) when the opposite step is resolved on every level, otherwise UNTESTED (LEVEL_DEPENDENT: the step changes with
    resolution).  An UNQUANTIFIED or missing ladder, missing levels or an unknown term: UNTESTED (UNQUANTIFIED)."""
    part = "re" if q == "re" else "im"
    la, lb = (ca or {}).get(part), (cb or {}).get(part)
    mode = refinement_mode(la, lb)
    if mode == ESTIMATE:
        if q == "re":
            return trend_clause(text, a["pole"][0], b["pole"][0], a["sigma"][0], b["sigma"][0], sign, basis)
        return trend_clause(text, a["decay_time"], b["decay_time"], _sd(a), _sd(b), sign, basis)
    va, vb = (a["pole"][0], b["pole"][0]) if q == "re" else (a.get("decay_time"), b.get("decay_time"))
    if mode != LEVELS:
        return C(text + " (a refinement ladder UNQUANTIFIED, missing or without its levels: not decided)", UNT,
                 {"from": va, "to": vb, "refinement_mode": mode}, UNQUANTIFIED)
    lva, lvb = ladder_levels(la), ladder_levels(lb)
    ua, ub = _comp_terms(ca, part)[0], _comp_terms(cb, part)[0]
    if q != "re":
        lva, lvb = _decay_levels(lva), _decay_levels(lvb)
        im2 = lambda x: x["pole"][1] ** 2 if x.get("pole") and _finite(x["pole"][1]) and x["pole"][1] != 0 else None
        ua = None if ua is None or im2(a) is None else ua / im2(a)
        ub = None if ub is None or im2(b) is None else ub / im2(b)
    u = combine(ua, ub)
    ql = None if lva is None or lvb is None else [sign * (y - x) for x, y in zip(lva, lvb)]
    dec = decide(_step_rule, sign * (vb - va) if _finite(va, vb) else None, u, [la, lb], ql)
    bas = worst(basis)
    val = {"from": va, "to": vb, "difference": vb - va if _finite(va, vb) else None, "refinement_mode": LEVELS,
           "difference_levels": None if ql is None else [sign * x for x in ql], "uncertainty_other_terms": u,
           "tolerance": None if u is None else rules.K_SIG * u, "level_states": dec["level_states"]}
    st = dec["state"]
    if st == _RESOLVED:
        return C(text + " (on every refinement level)", PASS, val, bas)
    if st == _OPPOSITE:
        return (C(text + " (opposite step on every refinement level)", FAIL, val, bas) if bas == COMPLETE else
                C(text + " (opposite trend resolved on every refinement level within incomplete terms: not decisive)",
                  UNT, val, bas))
    if st == LEVEL_DEPENDENT:
        return C(text + " (the step changes with resolution: not decisive)", UNT, val, bas)
    if st == _UNRESOLVED:
        return C(text + " (not resolved on the refinement levels)", UNT, val, bas)
    return C(text + " (a term unknown or a level missing: not decided)", UNT, val, UNQUANTIFIED)


def _ringing_clause(lab, r):
    """'extraction OK against a quantified floor' clause, and the floor state of the extraction."""
    fl = r.get("floor_state")
    ok = r.get("status") == "OK" and fl in (COMPLETE, REFINEMENT_ONLY)
    return C(f"{lab}: ringing extraction OK against a quantified floor", PASS if ok else UNT, [r.get("status"), fl],
             worst(fl)), ok, fl


def _match_clause(lab, m, floor=COMPLETE) -> dict:
    """'matched component = verified pole within K_SIG sigma in Re and in Im' from a mode_comparison row, on the
    weaker of the row's basis and the extraction floor (a missing basis is UNQUANTIFIED): CONSISTENT passes on it;
    TENSION fails on a COMPLETE basis and is UNTESTED otherwise (a tension within refinement + method may not
    survive the missing term); SEEN_LEVEL_DEPENDENT (a NON_ASYMPTOTIC component ladder, its comparison decided on each
    refinement level with the other terms, and the outcome changes with resolution) is UNTESTED on the row's basis;
    SEEN_UNQUANTIFIED or any other state is UNTESTED (an unquantified match is neither the pole nor another component).
    The row's refinement_mode ([Re, Im]: ESTIMATE or LEVELS) and level_differences are kept in the clause value."""
    st = m.get("state")
    bas = worst(m.get("basis"), floor)
    known = m.get("mode_sigma_num", 0.0) is not None          # None: a library pole UNQUANTIFIED (spread unknown)
    text = (f"{lab} {m['branch_id']}: matched component = {'verified' if known else 'listed'} pole within "
            f"{rules.K_SIG:g} sigma in Re and in Im")
    val = {k: m.get(k) for k in ("component", "difference", "combined_sigma", "state", "basis", "missing",
                                 "refinement_mode", "level_differences")}
    if st == "CONSISTENT":
        return C(text, PASS, val, bas)
    if st == "TENSION":
        return (C(text, FAIL, val, bas) if bas == COMPLETE else
                C(text + " (tension within incomplete terms: not decisive)", UNT, val, bas))
    if st == "SEEN_LEVEL_DEPENDENT":
        return C(text + " (seen; the comparison changes with resolution: not decisive)", UNT, val, bas)
    return C(text + (" (seen, comparison unquantified" + ("" if known else ": the pole's numerical spread is unknown, "
                                                          "its variants agreeing to roundoff") + ")"
                     if st == "SEEN_UNQUANTIFIED" else ""), UNT, val, UNQUANTIFIED)


def _levels_note(rows) -> str:
    """' (n of N comparisons ... on each refinement level ...)' for the decided comparisons ``rows`` (records with a
    refinement_mode [Re, Im]) of which an axis was decided on each of the three refinement levels (LEVELS: a
    NON_ASYMPTOTIC component ladder, whose level spread is descriptive, never an uncertainty): for those the statement's
    'within K sigma' holds on every level against the other terms alone, not on an extrapolated estimate.  Empty when
    every comparison is on its estimate."""
    n = sum(LEVELS in _modes(r.get("refinement_mode")) for r in rows)
    return "" if not n else (f" ({n} of {len(rows)} comparison{'s' if len(rows) != 1 else ''}: on each of the three "
                             "refinement levels against the other terms alone, a component ladder being NON_ASYMPTOTIC "
                             "(its level spread is descriptive, not an uncertainty))")


def _fp_levels(fp: dict) -> dict:
    """The forward prediction's peak-time shift and amplitude ratio on each refinement level (from the record's
    per-level entries), reported beside a LEVELS value whose +- holds the other terms only; None for a quantity without
    three finite level values (never filled in)."""
    lv = fp.get("levels") if isinstance(fp.get("levels"), list) else []
    out = {}
    for k in ("dt", "amplitude_ratio"):
        vals = [x.get(k) if isinstance(x, dict) else None for x in lv]
        out[f"{k}_levels"] = vals if len(vals) == 3 and _finite(*vals) else None
    return out


def _match_ratio(m):
    """Largest |difference| / sigma over Re and Im of a quantified mode_comparison row (descriptive, for the GS-1
    statement), with the u its rule used on each axis: on an ESTIMATE axis the fine difference over combined_sigma; on
    a LEVELS axis (a NON_ASYMPTOTIC component ladder) the largest level difference over combined_sigma, which then
    holds the other terms only.  None when a number is missing (never read as zero)."""
    cs, d = m.get("combined_sigma") or [], m.get("difference") or []
    if len(cs) != 2 or len(d) != 2 or not all(_finite(x) and x > 0 for x in cs):
        return None
    lvd = m.get("level_differences") if isinstance(m.get("level_differences"), dict) else {}
    out = []
    for k, (part, mode) in enumerate(zip(("re", "im"), _modes(m.get("refinement_mode")))):
        lv = lvd.get(part) if mode == LEVELS else [d[k]]
        if not (isinstance(lv, (list, tuple)) and len(lv) == (3 if mode == LEVELS else 1) and _finite(*lv)):
            return None
        out.append(max(abs(x) for x in lv) / cs[k])
    return max(out)


def _bh_residual_clause(text, rv, fl) -> dict:
    """BHQ-1 clause 'residual n = 0 component = -(the BH reference's own)' from a residual_vs_bh_reference record
    (signatures._bh_compare), on the weaker of its basis and the extraction floor ``fl``.  MINUS_BH and DIFFERENT
    decide only on a COMPLETE basis (the uncertainty includes the controls term and the residual's component is found
    against a COMPLETE floor), each re-read from the record's own numbers.  refinement_mode ESTIMATE (every a(190)
    ladder CONVERGED; a record without a mode reads the same way): MINUS_BH needs |s| and K_SIG u within the tolerance
    on the fine values, as before.  LEVELS (a NON_ASYMPTOTIC ladder: its spread is descriptive, so the comparison was
    made on each refinement level with u from the other terms alone): MINUS_BH needs that on every level
    (abs_sum_levels, tolerance_levels), DIFFERENT |s_l| beyond max(K_SIG u, tolerance_l) on every level; a stored state
    that its own levels do not show is an inconsistent input (UNTESTED, UNQUANTIFIED).  LEVEL_DEPENDENT (the comparison
    changes with resolution), UNINFORMATIVE, UNQUANTIFIED and anything else are UNTESTED."""
    ab = abs(complex(*rv["bh_a190"])) if rv.get("bh_a190") else None
    u, rst, mode = rv.get("uncertainty"), rv.get("state"), rv.get("refinement_mode")
    tol = None if ab is None else rules.BH_RINGING_MATCH_REL * ab
    bas = worst(rv.get("basis"), fl)
    val = {k: rv.get(k) for k in ("ratio", "abs_sum", "uncertainty", "tolerance", "basis", "state", "refinement_mode",
                                  "abs_sum_levels", "tolerance_levels", "level_states")}
    if rst == LEVEL_DEPENDENT:
        return C(text + " (decided on each refinement level of a NON_ASYMPTOTIC a(190) ladder, the comparison changes "
                 "with resolution: not decisive)", UNT, val, bas)
    if mode == LEVELS:
        al, tl = rv.get("abs_sum_levels"), rv.get("tolerance_levels")
        ok = (isinstance(al, list) and isinstance(tl, list) and len(al) == len(tl) == 3 and _finite(*al, *tl)
              and _finite(u))
        minus = ok and all(rules.K_SIG * u <= t and x <= t for x, t in zip(al, tl))
        diff = ok and all(x > max(rules.K_SIG * u, t) for x, t in zip(al, tl))
        if rst in ("MINUS_BH", "DIFFERENT") and not (minus if rst == "MINUS_BH" else diff):
            return C(text + f" (stored state {rst} is not shown on every refinement level by its own numbers)", UNT, val,
                     UNQUANTIFIED)
        if rst in ("MINUS_BH", "DIFFERENT") and bas == COMPLETE:
            return C(text + " (on every refinement level)", PASS if rst == "MINUS_BH" else FAIL, val, bas)
    else:
        minus = rst == "MINUS_BH" and _finite(u, ab, rv.get("abs_sum")) and rules.K_SIG * u <= tol \
            and rv["abs_sum"] <= tol
        if minus and bas == COMPLETE:
            return C(text, PASS, val, bas)
        if rst == "DIFFERENT" and bas == COMPLETE:
            return C(text, FAIL, val, bas)
    why = (" (uninformative: the uncertainty exceeds the tolerance)" if rst == "UNINFORMATIVE" else
           f" ({rst} on a {bas} basis: not decisive)" if rst in ("MINUS_BH", "DIFFERENT") else
           f" (comparison {rst})")
    return C(text + why, UNT, val, bas)


def _qh_total_window(qh) -> str:
    """BHQ-1's note on the QH total (QH is not part of the claim): two separately measured statements, each made only
    at the accepted QH points whose own graded measurement supports it.  Points where a measurement is missing,
    untested or raised are named with the reason, and nothing is affirmed there.

    * The pre-onset test (warnings_.pre_onset) compares the correction's RMS over [PRE_ONSET_T0, t_c(8)) with the RMS
      of its assessed numerical floor.  Only NOT_RAISED with a recorded window, a quantified floor and RMS / floor below
      PRE_ONSET_TRIGGER_SNR supports "the correction's RMS is below its assessed RMS numerical floor".  That is a
      window RMS, not a bound on each sample.  NOT_RUN, NOT_APPLICABLE, CLEARED, RAISED, CONFIRMED and a missing
      record support nothing.
    * The correction's first 1e-6 A_ref crossing (measures.onset) supports "the QH total stays within 1e-6 A_ref of
      the BH waveform until then".  It needs a crossing measured on every refinement level, with its threshold above
      K_FLOOR x a COMPLETE floor (floor_test ABOVE_FLOOR).  A crossing that is missing, not found, below or without its
      floor, or tested against an incomplete floor, supports nothing."""
    if not qh:
        return "there is no accepted QH entry, so nothing is said about the QH total"
    d = lambda x: x if isinstance(x, dict) else {}      # a missing or malformed record reads as not recorded
    pre_ok, pre_no, cr_ok, cr_no = [], [], [], []
    for s in qh:
        lab = str(s.get("label") or s.get("entry_id"))
        w = d(d(s.get("warnings")).get("PRE_ONSET"))
        st, win, r, fs = w.get("state"), w.get("window"), w.get("snr_num"), w.get("floor_state")
        win_ok = isinstance(win, (list, tuple)) and len(win) == 2 and _finite(*win) and win[0] < win[1]
        lacks = [x for x, ok in (("window", win_ok), ("quantified floor", fs in (COMPLETE, REFINEMENT_ONLY)),
                                 ("RMS / floor below 1", _finite(r) and r < rules.PRE_ONSET_TRIGGER_SNR)) if not ok]
        if st == "NOT_RAISED" and not lacks:
            pre_ok.append((lab, (float(win[0]), float(win[1])), float(r), fs))
        else:
            why = (f"NOT_RAISED without a recorded {' or '.join(lacks)}" if st == "NOT_RAISED" else
                   str(st) if st else "not recorded")
            pre_no.append(f"{lab} (pre-onset test {why})")
        row = d(d(d(s.get("onset")).get("measured")).get("1e-06"))
        t6, lv, ft, cfs = row.get("value"), row.get("levels"), row.get("floor_test"), row.get("floor_state")
        on_levels = isinstance(lv, (list, tuple)) and len(lv) > 0 and _finite(*lv)
        if _finite(t6) and on_levels and ft == "ABOVE_FLOOR" and cfs == COMPLETE:
            cr_ok.append((lab, float(t6)))
        else:
            why = ("not recorded" if not row else
                   f"not measured: {ft}" if ft and ft != "ABOVE_FLOOR" else
                   "not measured: floor test not recorded" if not ft else
                   "not measured: no crossing time recorded" if not _finite(t6) else
                   "not measured on every refinement level" if not on_levels else
                   f"tested against a {cfs or 'not recorded'} floor only")
            cr_no.append(f"{lab} (1e-6 A_ref crossing {why})")
    if pre_ok:
        wins = sorted({x[1] for x in pre_ok})
        where = "at every accepted QH point" if not pre_no else "at " + ", ".join(x[0] for x in pre_ok)
        span = (f"{wins[0][0]:g}-{wins[0][1]:g} M" if len(wins) == 1 else
                ", ".join(f"{x[1][0]:g}-{x[1][1]:g} M at {x[0]}" for x in pre_ok))
        pre = (f"over {span} (up to the correction's causal onset t_c(8)), the correction's RMS is below its assessed "
               f"RMS numerical floor {where} (pre-onset test NOT_RAISED, RMS / floor {_rng([x[2] for x in pre_ok], 2)}, "
               f"{'/'.join(sorted({x[3] for x in pre_ok}))} floor; an RMS over the window, not a bound on each sample)"
               + (f"; no such statement is made at {', '.join(pre_no)}" if pre_no else ""))
    else:
        pre = f"nothing is said about the correction before its causal onset ({', '.join(pre_no)})"
    if cr_ok:
        where = "" if not cr_no else " at " + ", ".join(x[0] for x in cr_ok)
        cross = (f"after {ONSET_T_MIN:g} M the QH total stays within 1e-6 A_ref of the BH waveform until the correction "
                 f"first reaches 1e-6 A_ref{where} ({_rng([x[1] for x in cr_ok], 4)} M, a crossing measured on every "
                 "refinement level with its threshold above the floor)"
                 + (f"; no such agreement is stated at {', '.join(cr_no)}" if cr_no else ""))
    else:
        cross = f"no agreement within 1e-6 A_ref is stated ({', '.join(cr_no)})"
    return (f"{pre}; {cross}; these concern a finite window of the total, and the way the QH record is stored (BH "
            "signal + correction) is no evidence about the content of its total after it")


def _quality(m) -> float:
    w = m["omega"]
    return w[0] / (2 * abs(w[1])) if w[1] else math.inf


def _cavity_rows(s):
    """[(verified mode, its cavity row or None)] of an entry (modes from s["modes"]), or None when the entry has no
    cavity block."""
    cav = s.get("cavity")
    if not cav:
        return None
    by_id = {r.get("branch_id"): r for r in cav.get("modes") or []}
    return [(m, by_id.get(m["branch_id"])) for m in s.get("modes") or [] if m.get("evidence") == VERIFIED]


def _amp_terms(s, i, method=True) -> tuple:
    """(a_levels ladder, other terms, basis) of packet i's amplitude (A_ref units): the refinement ladder, and the
    terms other than refinement: method (|analytic - crest envelope|; left out with method=False, for an observable
    that takes its method term from its own variants, see _ratio_method) and, when the entry's controls are ASSESSED,
    the control sensitivity (pulses.controls sum_rel_da x amplitude; None when not recorded: unknown, never zero) and,
    when assessed, the interpolation term (pulses.interpolation rel_da x amplitude; re-audit I2-F4).  Basis COMPLETE
    with both terms, REFINEMENT_ONLY when either is not assessed.  ({}, None, UNQUANTIFIED) when the packet does not
    exist."""
    pu = s.get("pulses") or {}
    ps = pu.get("pulses") or []
    if i >= len(ps):
        return {}, None, UNQUANTIFIED
    p = ps[i]
    meth = (p.get("sigma_method_amplitude_over_A_ref"),) if method else ()
    amp = p.get("amplitude_over_A_ref")

    def rel_term(d, key):
        rel = d.get(key) or []
        return rel[i] * amp if i < len(rel) and _finite(rel[i], amp) else None
    ctl, itp = pu.get("controls") or {}, pu.get("interpolation") or {}
    terms = (meth + ((rel_term(ctl, "sum_rel_da"),) if ctl.get("state") == "ASSESSED" else ())
             + ((rel_term(itp, "rel_da"),) if itp.get("state") == "ASSESSED" else ()))
    full = ctl.get("state") == "ASSESSED" and itp.get("state") == "ASSESSED"
    return p.get("a_levels") or {}, terms, COMPLETE if full else REFINEMENT_ONLY


def _amp_sigma(s, i, method=True):
    """(sigma, basis) of packet i's amplitude (A_ref units) as one uncertainty: the refinement estimate of a CONVERGED
    a_levels ladder plus the other terms (``_amp_terms``).  Basis COMPLETE with the controls term, REFINEMENT_ONLY when
    the controls are not assessed; (None, UNQUANTIFIED) when a term is unknown, and when the ladder is not CONVERGED: a
    NON_ASYMPTOTIC sigma_num is a descriptive spread, never an uncertainty (a decision on it is made on its levels,
    ``_amp_ratio_clause``)."""
    lad, terms, basis = _amp_terms(s, i, method)
    if terms is None:
        return None, UNQUANTIFIED
    num = lad.get("sigma_num") if lad.get("state") == "CONVERGED" else None
    u = combine(num, *terms)
    return u, (basis if u is not None else UNQUANTIFIED)


def _amp_ratio_clause(text, sa, sb, pa, pb, floors) -> tuple:
    """QH-1 clause '|A2/A1 - 1| + K_SIG x its uncertainty <= QH_AMPLITUDE_REL' for the first packets pa (entry sa) and
    pb (entry sb), whose amplitudes are positive and finite; returns (clause, [numerical sigma of A1, of A2]).  The
    method term comes from the ratio's own variants (_ratio_method); the numerical terms of the two packets are summed
    without cancellation credit.  Refinement (module doc): both a_levels ladders CONVERGED (ESTIMATE) -> the fine ratio
    with u = K_SIG (r (u1/A1 + u2/A2) + m_r), u the refinement estimate + control term of each packet, exactly as
    before; a NON_ASYMPTOTIC ladder (LEVELS) -> the ratio on each refinement level, r_l = A2_l / A1_l, tested with u
    from the other terms alone (_levels_tol: PASS when every |r_l - 1| + u is within the tolerance, FAIL on a COMPLETE
    basis only when every level exceeds it by more than u); otherwise, or with a term unknown, UNTESTED."""
    a1, a2 = pa["amplitude_over_A_ref"], pb["amplitude_over_A_ref"]
    r = a2 / a1
    m_r = _ratio_method(pa, pb)
    (la, ta, ba), (lb, tb, bb) = _amp_terms(sa, 0, method=False), _amp_terms(sb, 0, method=False)
    mode = refinement_mode(la, lb)
    bas = worst(ba, bb, *floors)
    extra = {"ratio_method_term": m_r, "refinement_mode": mode,
             "ratio_analytic_minus_1": (None if m_r is None else
                                        pb["amplitude_analytic_over_A_ref"] / pa["amplitude_analytic_over_A_ref"] - 1)}
    if mode == LEVELS:
        oa, ob = (None if ta is None else combine(*ta)), (None if tb is None else combine(*tb))
        u = (None if oa is None or ob is None or m_r is None else rules.K_SIG * (r * (oa / a1 + ob / a2) + m_r))
        lva, lvb = ladder_levels(la), ladder_levels(lb)
        xl = (None if lva is None or lvb is None or min(lva) <= 0 or min(lvb) <= 0 else
              [y / x - 1 for x, y in zip(lva, lvb)])
        extra.update(numerical_sigma_A_ref=[None, None], other_terms_A_ref=[oa, ob], ratio_minus_1_levels=xl)
        text_l = text + " on every refinement level (a NON_ASYMPTOTIC amplitude ladder: its level spread is descriptive)"
        if u is None:       # an unknown term: no decision (never read as zero)
            return C(text_l, UNT, {"levels": None if xl is None else [abs(x) for x in xl], "uncertainty": None,
                                   "tolerance": rules.QH_AMPLITUDE_REL, **extra}, UNQUANTIFIED), [None, None]
        return _levels_tol(text_l, None if xl is None else [abs(x) for x in xl], u, rules.QH_AMPLITUDE_REL, bas,
                           extra=extra), [None, None]
    (ua, ba), (ub, bb) = _amp_sigma(sa, 0, method=False), _amp_sigma(sb, 0, method=False)
    u = (None if mode != ESTIMATE or ua is None or ub is None or m_r is None else
         rules.K_SIG * (r * (ua / a1 + ub / a2) + m_r))
    c_ = _tri(text, r - 1, u, rules.QH_AMPLITUDE_REL, worst(ba, bb, *floors))
    c_["value"].update({"numerical_sigma_A_ref": [ua, ub], **extra})
    return c_, [ua, ub]


def _blind_list(rows) -> str:
    """'label branch at M omega = re-imi' for (label, unseen-pole record) pairs."""
    out = []
    for lab, x in rows:
        w = x.get("mode") or [None, None]
        out.append(f"{lab} {x['branch_id']} at M omega = {_g(w[0], 4)}{_g(w[1], 3)}i" if _finite(*w)
                   else f"{lab} {x['branch_id']}")
    return "; ".join(out)


def _ratio_method(pa: dict, pb: dict):
    """Method term of the amplitude ratio of packet b to packet a: the spread of the ratio over the two amplitude
    definitions of pulses.detect (crest maximum, local analytic maximum), each applied to both packets.  A method term
    is the observable's spread over analysis choices (the observable recomputed with each), so a ratio takes it from
    its own variants; the numerical terms of the two packets (refinement, controls: separate runs) are still summed
    without any cancellation credit.  None when the analytic amplitude of either packet is unknown (never zero)."""
    ca, cb = pa.get("amplitude_over_A_ref"), pb.get("amplitude_over_A_ref")
    xa, xb = pa.get("amplitude_analytic_over_A_ref"), pb.get("amplitude_analytic_over_A_ref")
    if not _finite(ca, cb, xa, xb) or min(ca, cb, xa, xb) <= 0:
        return None
    return abs(cb / ca - xb / xa)


def _other_terms(dtm, what: str = "delay") -> tuple:
    """(u_other, basis, note) of a QH-1 quantity's terms other than refinement (delays.qh_hierarchy_shift delay_terms
    or mismatch_terms: controls, interpolation, method; ``what`` names the quantity in the note), as every QH-1
    decision on it takes them: the measured delay on the fine value of a CONVERGED ladder (with its estimate) or on the
    refinement levels of a NON_ASYMPTOTIC one, and the shifted shape mismatch on its levels (an unknown other term
    decides nothing, never zero, as in evidence.decide):
    every term known (sum_non_refinement)                          -> (that sum, COMPLETE, "");
    only the controls term missing, the controls NOT_ASSESSED, the
    interpolation and method terms known                           -> (interpolation + method, REFINEMENT_ONLY,
                                                                      "without a controls term"): a control that was
                                                                      not assessed is the REFINEMENT_ONLY convention
                                                                      (_comp_terms), the known terms stay in;
    anything else (a method or interpolation term unknown, the delay
    LOST_IN_CONTROL, a controls state not recorded, no record)      -> (None, UNQUANTIFIED, the reason)."""
    dtm = dtm if isinstance(dtm, dict) else {}
    if not dtm:
        return None, UNQUANTIFIED, f"the {what}'s controls, interpolation and method terms not recorded"
    if _finite(dtm.get("sum_non_refinement")):
        return float(dtm["sum_non_refinement"]), COMPLETE, ""
    ctl, itp, meth, cst = dtm.get("controls"), dtm.get("interpolation"), dtm.get("method"), dtm.get("controls_state")
    if ctl is None and cst == "NOT_ASSESSED" and _finite(itp, meth):
        return float(itp + meth), REFINEMENT_ONLY, "without a controls term"
    if cst == "LOST_IN_CONTROL":
        return None, UNQUANTIFIED, f"the {what} was lost in a control, its controls term unknown"
    unknown = [k for k, v in (("controls", ctl), ("interpolation", itp), ("method", meth))
               if not _finite(v) and not (k == "controls" and v is None and cst == "NOT_ASSESSED")]
    why = (f"the {what}'s " + " and ".join(unknown) + (" terms" if len(unknown) > 1 else " term") + " unknown"
           if unknown else f"the {what}'s other terms incomplete")
    return None, UNQUANTIFIED, why + (" (its controls state not recorded)" if "controls" in unknown and not cst else "")


def entry_summary(s: dict) -> dict:
    """One row of the atlas per entry: class, the key observables with their evidence (value, refinement sigma,
    ladder state and p_obs; a NON_ASYMPTOTIC sigma is a descriptive level spread, not an uncertainty: a record, used by
    no decision), and the BH-mode comparison state with its refinement mode (LEVEL_DEPENDENT: it changes with
    resolution).  A search that
    was not completed is None, never an empty finding: the component lists only when the ringing extraction ran
    against a quantified floor (status OK or NOT_MODE_DOMINATED; not NO_SIGNAL, FLOOR_UNKNOWN or NOT_APPLIED), and
    'BH mode found in the ECO total' only when that extraction is OK (as BHQ-1 reads it), False only for a completed
    reading that found none (found_state NOT_FOUND; an undecided or unrecorded reading is None); the statuses are
    listed.  resolved_L / resolved_PR are the gated readings (``WindowEvidence.resolved_gated``: on a REFINEMENT_ONLY
    floor only False stands, an unknown floor is None), the ungated comparison beside them as ``*_before_gate``."""
    ring = s.get("ringing") or {}
    comps = ring.get("stable_components", [])
    searched = ring.get("status") in ("OK", "NOT_MODE_DOMINATED") and ring.get("floor_state") in (COMPLETE,
                                                                                                REFINEMENT_ONLY)
    tq = s["class"].get("trapping") or {}
    am = s.get("amplitudes") or {}
    actl = am.get("controls") or {}
    ctl_sum = (actl.get("sum_abs") or {}) if actl.get("state") == "ASSESSED" else {}
    pu = s.get("pulses") or {}
    bhr = ring.get("bh_ringing") or {}
    tot = bhr.get("eco_total") or {}
    win = s.get("windows") or {}
    warn = s.get("warnings") or {}
    dl = (s.get("delays") or {}).get("tau_corr") or {}
    row = {
        "entry_id": s["entry_id"], "model": s["model"], "parameter": s["label"], "value": s["value"],
        "library_state": s["state"], "supports_claims": s["usable_for_claims"],
        "class": s["class"]["label"], "class_reason": s["class"].get("reason", ""),
        "trapping": tq.get("qualifier")}
    for name, key in (("late_residual_peak", "A_res_L"), ("late_residual_energy", "E_res_frac_L"),
                      ("kappa_L", "kappa_L"), ("prompt_residual_peak", "A_res_PR")):
        a = am.get(key) or {}
        for k in ("sigma_num", "state", "p_obs"):
            row[f"{name}_{k}"] = a.get(k)
        row[f"{name}_sigma_controls"] = ctl_sum.get(key)
    row.update({
        "late_residual_peak_over_A_ref": (am.get("A_res_L") or {}).get("value"),
        "late_residual_energy_over_BH_prompt": (am.get("E_res_frac_L") or {}).get("value"),
        "kappa_L": (am.get("kappa_L") or {}).get("value"),
        "prompt_residual_peak_over_A_ref": (am.get("A_res_PR") or {}).get("value"),
        "amplitude_controls_state": actl.get("state"),
        "residual_onset_1e-3": (((s.get("onset") or {}).get("measured") or {}).get("0.001") or {}).get("value"),
        "causal_onset_t_c8": ((s.get("onset") or {}).get("t_c") or {}).get("8"),
        "snr_num_L": (win.get("L") or {}).get("snr_num"), "floor_state_L": (win.get("L") or {}).get("state"),
        # the gated reading (re-audit I2-F5): a REFINEMENT_ONLY 'resolved' is not shown (a missing term can only raise
        # the floor, so only False stands there); the ungated comparison is kept beside it, labelled
        "resolved_L": (win.get("L") or {}).get("resolved_gated"),
        "resolved_L_before_gate": (win.get("L") or {}).get("resolved"),
        "snr_num_PR": (win.get("PR") or {}).get("snr_num"), "floor_state_PR": (win.get("PR") or {}).get("state"),
        "resolved_PR": (win.get("PR") or {}).get("resolved_gated"),
        "resolved_PR_before_gate": (win.get("PR") or {}).get("resolved"),
        "pulse_search": pu.get("search_state"), "n_separated_packets": pu.get("n_separated"),
        "packet_times": [p["t"] for p in pu.get("pulses", [])], "dominant_late_omega": pu.get("dominant_omega_L"),
        "dominant_late_omega_basis": pu.get("dominant_omega_basis"),
        "dominant_cavity_pole": tq.get("dominant_pole"), "dominant_cavity_pole_sigma": None,
        "dominant_cavity_pole_state": tq.get("dominant_state"),
        "slowest_cavity_pole": tq.get("slowest_pole"), "slowest_decay_time": tq.get("slowest_decay_time"),
        "slowest_cavity_pole_state": tq.get("slowest_state"),
        "ringing_status": ring.get("status"), "ringing_floor_state": ring.get("floor_state"),
        "unlisted_stable_components": [c["omega"] for c in comps if c.get("unlisted")] if searched else None,
        "tail_approximants": [c["omega"] for c in comps if c.get("non_oscillatory")] if searched else None,
        "bh_mode_in_residual": (bhr.get("residual_vs_bh_reference") or {}).get("state"),
        "bh_mode_in_residual_refinement_mode": (bhr.get("residual_vs_bh_reference") or {}).get("refinement_mode"),
        "bh_mode_in_eco_total_status": tot.get("status"), "bh_mode_in_eco_total_floor_state": tot.get("floor_state"),
        "bh_mode_in_eco_total_found": (None if tot.get("status") != "OK" else True if tot.get("found") is not None
                                       else False if tot.get("found_state") == "NOT_FOUND" else None),
        "bh_mode_in_eco_total_A_thr": (tot.get("recoverability") or {}).get("A_thr_over_A_ref"),
        "bh_deficit_L": (warn.get("BH_DEFICIT_L") or {}).get("state"),
        "bh_deficit_f0": (warn.get("BH_DEFICIT_L") or {}).get("f_0"),
        "pre_onset": (warn.get("PRE_ONSET") or {}).get("state"),
        "tau_corr": dl.get("tau_corr_at_omega_c"), "tau_corr_state": dl.get("state"),
        "loop_delay_test": (s.get("loop_delay_test") or {}).get("status"),
        "controls_state": (s.get("controls_provenance") or {}).get("state")})
    if tq.get("dominant_sigma") is not None:
        dom = _find_comp(s, tq.get("dominant_pole"))
        lad = None if dom is None else {p: {"state": (dom.get(p) or {}).get("state"), "p_obs": (dom.get(p) or {}).get("p_obs")}
                                        for p in ("re", "im")}
        row["dominant_cavity_pole_sigma"] = {**tq["dominant_sigma"], "ladders": lad}
    ad = (s.get("cavity") or {}).get("at_dominant_pole")
    if ad:
        row["absL_at_dominant_pole"], row["tau_loop_at_dominant_pole"] = ad.get("absL"), ad.get("tau_loop")
    lp = s.get("qh_loop") or {}
    w_d = rules.ATLAS_QH_OMEGA
    if w_d in (lp.get("omega") or []):
        k = lp["omega"].index(w_d)
        row[f"qh_absL_{w_d:g}"], row[f"qh_tau_loop_{w_d:g}"] = lp["absL"][k], lp["tau_loop"][k]
    return row


# ------------------------------------------------------------------------------------------------ claims
def claims(sig: dict, targeted: dict = None, stale: dict = None, hashes: dict = None) -> list:
    """Every claim of the atlas.  ``targeted`` holds the (non-stale) targeted results; ``stale`` the reasons why a
    targeted result was not used; ``hashes`` the sha256 of each targeted JSON file read."""
    out = []
    targeted, hashes = targeted or {}, hashes or {}

    def add(cid, title, statement, kind, rows, calc, numbers, clauses, caveats="", extra_inputs=None):
        out.append(_claim(cid, title, statement, kind, clauses, _inputs(rows) + (extra_inputs or []), calc, numbers,
                          caveats))

    gs, gs_pop = population(sig, "GS")
    wh, wh_pop = population(sig, "WH")
    bs, bs_pop = population(sig, "BS")
    qh, qh_pop = population(sig, "QH")
    ent = sig["entries"]

    # ---------------- GS-1: late ringing = verified GS pole (waveform route vs complex-plane root)
    cl, nums, ratios, nbasis, nld, decided = [gs_pop], {}, [], Counter(), 0, []
    for s in gs:
        r, lab = s.get("ringing") or {}, s["label"]
        c0, ok, fl = _ringing_clause(lab, r)
        cl.append(c0)
        if not ok:
            continue
        mc = r.get("mode_comparison") or []
        if not mc:
            cl.append(C(f"{lab}: verified GS poles listed for comparison", UNT, s.get("modes_status"), UNQUANTIFIED))
            continue
        matched = [m for m in mc if m.get("state") not in ("NOT_SEEN", "NOT_ANALYSED")]
        cl.append(C(f"{lab}: at least one verified GS pole is matched (one-to-one)", PASS if matched else FAIL,
                    [m["branch_id"] for m in matched], worst(fl)))
        for m in matched:
            cl.append(_match_clause(lab, m, fl))
            nbasis[m.get("basis") or "-"] += m.get("state") in ("CONSISTENT", "TENSION")
            nld += m.get("state") == "SEEN_LEVEL_DEPENDENT"
            if m.get("state") in ("CONSISTENT", "TENSION"):
                decided.append(m)
                z = _match_ratio(m)
                if z is not None:
                    ratios.append(z)
        objs = [c for c in r.get("stable_components", []) if not c.get("non_oscillatory") and not c.get("bh_qnm_like")]
        dom = max(objs, key=lambda c: c["amplitude_at_start_over_A_ref"], default=None)
        text = f"{lab}: the dominant late object component is a verified pole (its one-to-one match agrees)"
        row = None if dom is None else next((m for m in matched if m.get("component") == dom["omega"]), None)
        if dom is not None and _bh_likeness(dom) is None and dom.get("cavity_pole") is not True:
            # the largest candidate may be the subtracted BH mode (its BH-likeness changes with resolution, or an
            # unknown term leaves it open; classify._bh_likeness): which component is the dominant object component is
            # not decided
            cl.append(C(text + " (the largest candidate's BH-likeness is not decided: whether it is the "
                        "subtracted Schwarzschild mode or an object component is not decided)", UNT,
                        {"omega": dom["omega"], "bh_qnm_like_state": dom.get("bh_qnm_like_state")}, UNQUANTIFIED))
        elif row is None:
            # no object component (a negative finding: usable on a REFINEMENT_ONLY floor), or an unmatched dominant
            # component (a positive finding: decisive only against a COMPLETE floor)
            val = None if dom is None else {"omega": dom["omega"], "matched_mode": dom.get("matched_mode")}
            cl.append(C(text, FAIL, val, worst(fl)) if dom is None or worst(fl) == COMPLETE else
                      C(text + " (an unmatched component found against a floor without the controls term)", UNT, val,
                        worst(fl)))
        else:
            mcl = _match_clause(lab, row, fl)
            sfx = mcl["clause"].split(" sigma in Re and in Im", 1)[-1]       # the match clause's reason, if any
            cl.append(C(text + sfx, mcl["status"], {"omega": dom["omega"], **mcl["value"]}, mcl["basis"]))
        nums[s["entry_id"]] = [{k: m.get(k) for k in ("branch_id", "mode", "component", "difference", "combined_sigma",
                                                      "basis", "state", "refinement_mode", "level_differences",
                                                      "recoverability")} for m in mc]
    ncmp = sum(nbasis.values())
    add("GS-1", "GS late ringing is the gravastar cavity pole",
        f"In every accepted GS entry ({', '.join(s['label'] for s in gs)}) the dominant stable damped exponential of "
        "the late BH-subtracted residual (matrix pencil, all start variants and levels) is matched one-to-one to a "
        f"verified GS pole of the library and agrees with it within {rules.K_SIG:g}x the combined uncertainty, "
        f"separately in Re and Im (largest |difference|/sigma = {_g(max(ratios, default=None), 3)})"
        f"{_levels_note(decided)}.",
        "INTERNAL_CONSISTENCY", gs, "ringing.extract, ringing.compare_with_modes", nums, cl,
        "time-domain evolution and complex-plane root solve the same frozen equations by different methods; "
        "agreement is internal consistency, not an independent benchmark; combined uncertainty = component "
        "refinement + method (start, window end, decimation, rank) + the component's control sensitivity where the "
        f"library's controls were assessed ({nbasis.get(COMPLETE, 0)} of {ncmp} comparisons; the others are "
        "REFINEMENT_ONLY) + the library pole's sigma_num; Richardson-type estimates, not bounds.  A NON_ASYMPTOTIC "
        "component ladder has no uncertainty (its level spread is descriptive): such a comparison is made on each of "
        "the three refinement levels with the other terms alone"
        + (f", and {nld} that change with resolution (SEEN_LEVEL_DEPENDENT) decide nothing" if nld else ""))

    # ---------------- GS-2: trend with compactness
    cl, tr, doms = [gs_pop], [], []
    for s in gs:
        tq = s["class"].get("trapping")
        dom = None if not tq else _find_comp(s, tq.get("dominant_pole"))
        ad = (s.get("cavity") or {}).get("at_dominant_pole") or {}
        doms.append(dom)
        tr.append({"entry_id": s["entry_id"], "compactness": s["value"], "pole": None if dom is None else dom["omega"],
                   "pole_state": (tq or {}).get("dominant_state"),
                   "undecided_components": (tq or {}).get("dominant_undecided_components"),
                   "sigma": [comp_sigma(dom, "re"), comp_sigma(dom, "im")], **_trend_record(dom),
                   "decay_time": (dom or {}).get("decay_time"),
                   "absL": ad.get("absL"), "tau_loop": ad.get("tau_loop"), "loop_interp": ad.get("interpolation"),
                   "loop_resolved": ad.get("resolved"),
                   "basis": worst(comp_basis(dom), (s.get("ringing") or {}).get("floor_state")) if dom else UNQUANTIFIED})
    if len(tr) < 2:
        cl.append(C("at least two accepted points", UNT, len(tr), COMPLETE))
    for (a, b), (ca, cb) in zip(zip(tr, tr[1:]), zip(doms, doms[1:])):
        lab = f"{a['compactness']:g} -> {b['compactness']:g}"
        bas = worst(a["basis"], b["basis"])
        if a["pole"] is None or b["pole"] is None:
            cl.append(C(f"{lab}: dominant cavity pole present and determined at both points", UNT,
                        [[x["pole_state"], x["undecided_components"]] for x in (a, b)], UNQUANTIFIED))
            continue
        cl.append(_pole_trend(f"{lab}: Re(dominant pole) decreases", a, b, ca, cb, "re", -1, bas))
        cl.append(_pole_trend(f"{lab}: decay time of the dominant pole grows", a, b, ca, cb, "decay", +1, bas))
        cl.append(trend_clause(f"{lab}: |R_b R_i| at the pole grows", a["absL"], b["absL"], _su(a, "absL"),
                               _su(b, "absL"), +1, bas))
        cl.append(trend_clause(f"{lab}: round-trip delay tau_loop at the pole lengthens", a["tau_loop"], b["tau_loop"],
                               _su(a, "tau_loop"), _su(b, "tau_loop"), +1, bas))
    sre = [x["sigma"][0] for x in tr if x["sigma"][0] is not None]
    add("GS-2", "GS: more compact -> lower, longer-lived cavity pole",
        f"Over the sampled compactness values ({', '.join(format(x['compactness'], 'g') for x in tr)}) the dominant late "
        "pole moves down in frequency and its decay time grows, and at the pole the loop modulus |R_b R_i| grows and "
        f"the round-trip delay lengthens; each step exceeds {rules.K_SIG:g}x the combined uncertainty of its two ends "
        f"({_trend_rule_text()}).",
        "ESTABLISHED", gs, "classify trapping; cavity.loop_at (direct evaluation at Re of the pole)", tr, cl,
        "monotonic over the sampled points only; nothing is claimed between them.  The loop quantities are "
        "evaluated with the library's reflection functions at Re of the pole (tested only where the exported "
        "delays are RESOLVED); their uncertainty is the grid-interpolation difference plus the library's tolerance "
        f"for each of the two coefficients ({rules.REFLECTION_AGREEMENT_REL:g} per factor of |R_b R_i|; "
        f"{rules.REFLECTION_AGREEMENT_REL:g} max(|tau|, {rules.DELAY_RESOLVED_FLOOR_M:g} M) per delay).  The pole's own "
        f"uncertainty in Re (at most {_g(max(sre, default=None), 2)}) is not propagated into the loop values; the loop "
        "clauses carry the pole's evidence basis")

    # ---------------- WH-1: listed modes recovered; one clause per matched pole (verified, or UNQUANTIFIED in the
    # library: its comparison decides nothing)
    cl, nums, decided, unq = [wh_pop], {}, [], []
    for s in wh:
        r, lab = s.get("ringing") or {}, s["label"]
        c0, ok, fl = _ringing_clause(lab, r)
        cl.append(c0)
        if not ok:
            continue
        mc = r.get("mode_comparison") or []
        if not mc:
            cl.append(C(f"{lab}: WH poles listed for comparison", UNT, s.get("modes_status"), UNQUANTIFIED))
            continue
        matched = [m for m in mc if m.get("state") not in ("NOT_SEEN", "NOT_ANALYSED")]
        cl.append(C(f"{lab}: at least one listed WH pole is matched (one-to-one)", PASS if matched else FAIL,
                    [m["branch_id"] for m in matched], worst(fl)))
        cl.extend(_match_clause(lab, m, fl) for m in matched)
        unq += [f"{lab} {m['branch_id'].split('@')[0]}" for m in matched
                if "mode_sigma_num" in m and m["mode_sigma_num"] is None]
        decided += [m for m in matched if m.get("state") in ("CONSISTENT", "TENSION")]
        # a verified pole that is not recovered is an unobserved component: it neither supports nor contradicts the
        # agreement of the matched poles (its excitation amplitude is unknown), so it is recorded with its injection
        # calibration (descriptive), never a clause of this claim
        unseen = []
        for m in mc:
            if m.get("state") != "NOT_SEEN":
                continue
            rec = m.get("recoverability") or {}
            thr = rec.get("A_thr_over_A_ref")
            # A_thr holds on the weaker of its calibration's floor and the extraction's (figures.recoverability_text):
            # as stated on COMPLETE, only too low on REFINEMENT_ONLY, no limit on anything weaker
            tb = worst(fl, rec.get("floor_state")) if rec.get("state") == "CALIBRATED" and _finite(thr) else None
            unseen.append({"branch_id": m["branch_id"], "mode": m.get("mode"), "A_thr_over_A_ref": thr,
                           "calibrated": tb in (COMPLETE, REFINEMENT_ONLY), "threshold_basis": tb,
                           "recoverability": rec.get("state"), "threshold_bracketed": rec.get("threshold_bracketed"),
                           "A_first_failed_over_A_ref": rec.get("A_first_failed_over_A_ref"),
                           "recoverability_floor_state": rec.get("floor_state"),
                           "not_seen_reason": m.get("not_seen_reason"), "nearest_component": m.get("nearest_component")})
        nums[s["entry_id"]] = {"matched": [[m["branch_id"], m.get("state"), m.get("basis")] for m in matched],
                               "not_seen (descriptive)": unseen,
                               "unlisted_stable_components": [c["omega"] for c in r.get("stable_components", [])
                                                              if c.get("unlisted")]}
    unseen = [(s["label"], x) for s in wh for x in (nums.get(s["entry_id"]) or {}).get("not_seen (descriptive)", [])]
    cal = [x for _, x in unseen if x["calibrated"]]
    blind = [(lab, x) for lab, x in unseen if x["recoverability"] == "NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE"]
    other = [(lab, x) for lab, x in unseen if not x["calibrated"] and
             x["recoverability"] != "NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE"]
    nbr = sum(x.get("threshold_bracketed") is True for x in cal)
    nlow = sum(x.get("threshold_basis") == REFINEMENT_ONLY for x in cal)
    tested = [x.get("A_first_failed_over_A_ref") for _, x in blind]
    unq_txt = (f"  {len(unq)} listed pole{'s' if len(unq) > 1 else ''} whose numerical spread is unknown (UNQUANTIFIED in "
               f"the library: its variants agree with it to roundoff; {', '.join(unq)}) {'are' if len(unq) > 1 else 'is'} "
               "matched as well; that comparison decides nothing (an unknown term is never zero)." if unq else "")
    seen_txt = (f"  Listed poles not recovered: {len(unseen)}"
                + (f"; {len(cal)} with a calibrated injection threshold at their frequency (A_thr "
                   f"{_rng([x['A_thr_over_A_ref'] for x in cal], 2)} A_ref; bracketed for {nbr}, otherwise only an upper "
                   "bound on the method's threshold" + (f"; on a REFINEMENT_ONLY floor for {nlow}, where A_thr can only be "
                                                        "too low" if nlow else "")
                   + "): not recovered above that amplitude" if cal else "")
                + (f"; {len(blind)} ({_blind_list(blind)}) where the method recovers no injected pole at any tested "
                   f"amplitude (up to {_rng(tested, 2)} A_ref): unobserved, and the method is blind there" if blind else "")
                + (f"; {len(other)} without a usable injection calibration "
                   f"({'; '.join(lab + ' ' + x['branch_id'] + ': ' + str(x['recoverability']) for lab, x in other)})"
                   if other else "")
                + ".  Not recovered is not 'absent' and does not say why a pole is unseen." if unseen else "")
    add("WH-1", "WH: matched late components agree with the library's even- and odd-parity cavity poles",
        f"In every accepted WH entry ({', '.join(s['label'] for s in wh)}) each verified pole matched one-to-one to a "
        f"stable late component agrees with its complex-plane root within {rules.K_SIG:g}x the combined uncertainty "
        f"in Re and in Im{_levels_note(decided)}.{unq_txt}{seen_txt}  Stable components missing from the (non-exhaustive) "
        "lists are treated in UNL-1.",
        "INTERNAL_CONSISTENCY", wh, "ringing.extract, ringing.compare_with_modes, ringing.recoverability", nums, cl,
        "internal consistency of two computations of the same equations; a pole that is not recovered is an "
        "unobserved component, not a changed or missing pole; no pole is said to be unseen because of the threshold "
        "(that would need its expected amplitude and a bracketed threshold)")

    # ---------------- WH-2: trend with throat radius
    cl, tr, slows = [wh_pop], [], []
    for s in wh:
        tq = s["class"].get("trapping")
        slow = None if not tq else _find_comp(s, tq.get("slowest_pole"))
        win = (s.get("ringing") or {}).get("window")
        slows.append(slow)
        tr.append({"entry_id": s["entry_id"], "r0_over_M": s["value"], "pole": None if slow is None else slow["omega"],
                   "pole_state": (tq or {}).get("slowest_state"),
                   "undecided_components": (tq or {}).get("slowest_undecided_components"),
                   "slowest_confirmed_decay_time": (tq or {}).get("slowest_confirmed_decay_time"),
                   "sigma": [comp_sigma(slow, "re"), comp_sigma(slow, "im")], **_trend_record(slow),
                   "decay_time": (slow or {}).get("decay_time"), "fit_window": win,
                   "e_folds_in_fit_window": (None if (slow is None or not win or not _finite(*win, slow.get("decay_time")))
                                             else (win[1] - win[0]) / slow["decay_time"]),
                   "basis": worst(comp_basis(slow), (s.get("ringing") or {}).get("floor_state")) if slow else UNQUANTIFIED})
    if len(tr) < 2:
        cl.append(C("at least two accepted points", UNT, len(tr), COMPLETE))
    for (a, b), (ca, cb) in zip(zip(tr, tr[1:]), zip(slows, slows[1:])):
        lab = f"r0/M {a['r0_over_M']:g} -> {b['r0_over_M']:g}"
        bas = worst(a["basis"], b["basis"])
        if a["pole"] is None or b["pole"] is None:
            cl.append(C(f"{lab}: slowest cavity pole present and determined at both points", UNT,
                        [[x["pole_state"], x["undecided_components"]] for x in (a, b)], UNQUANTIFIED))
            continue
        cl.append(_pole_trend(f"{lab}: slowest-pole decay time decreases", a, b, ca, cb, "decay", -1, bas))
        cl.append(_pole_trend(f"{lab}: slowest-pole frequency increases", a, b, ca, cb, "re", +1, bas))
    ends = [None if not x["fit_window"] else x["fit_window"][1] for x in tr]
    add("WH-2", "WH: throat closer to 2M -> longer-lived, lower-frequency slowest pole",
        f"Over r0/M = {', '.join(format(x['r0_over_M'], 'g') for x in tr)} the slowest stable late cavity pole has a decay "
        f"time that decreases and a frequency that increases with r0, each step beyond {rules.K_SIG:g}x the combined "
        f"uncertainty of its two ends ({_trend_rule_text()}).",
        "ESTABLISHED", wh, "ringing.extract; classify trapping", tr, cl,
        f"slowest decay times {', '.join(_g(x['decay_time'], 4) for x in tr)} M against fit windows ending at "
        f"{', '.join(_g(x, 4) for x in ends)} M ({', '.join(_g(x['e_folds_in_fit_window'], 3) for x in tr)} e-folds "
        "inside the fit window; '-' where not measured or where the slowest pole is UNDETERMINED, a component whose "
        "cavity-pole status is unknown decaying more slowly than every confirmed pole): where that number is below 1 "
        "the record shows the "
        "frequency and damping, not the decay; monotonic over the sampled points only")

    # ---------------- CAV-1 / CAV-2: first-order cavity estimates for long-lived verified poles
    cl_d, cl_p, td, tp, nums, low_q, over = [gs_pop, wh_pop], [gs_pop, wh_pop], [], [], {}, [], []
    for s in gs + wh:
        lab = f"{s['label']}"
        pairs = _cavity_rows(s)
        if pairs is None or not pairs:
            why = (f"{lab}: cavity block computed" if pairs is None else f"{lab}: verified poles listed")
            for L_ in (cl_d, cl_p):
                L_.append(C(why, UNT, None if pairs is None else s.get("modes_status"), UNQUANTIFIED))
            continue
        long = [(m, r) for m, r in pairs if _quality(m) >= rules.CAVITY_Q_MIN]
        if not long:
            low_q.append(f"{lab} " + "/".join(str((r or {}).get("exact_state") or "no exact evaluation")
                                              for _, r in pairs))
            continue
        for m, r in long:
            key, q = f"{lab} {m['branch_id']}", _quality(m)
            fo = (r or {}).get("first_order")
            if not fo:
                for L_ in (cl_d, cl_p):
                    L_.append(C(f"{key} (Q = {q:.3g}): first-order estimate evaluated", UNT,
                                "no cavity row" if r is None else "no first-order evaluation", UNQUANTIFIED))
                nums[key] = {"Q": q, "omega": m["omega"], "first_order": None}
                continue
            ds, ae = fo.get("derivative_spread") or {}, fo.get("approximation_error_estimate") or {}
            x1 = fo["im_ratio"] - 1 if _finite(fo.get("im_ratio")) else None
            cu = _cav_terms(fo, m)
            td.append(_tri(f"{key} (Q = {q:.3g}): |Im_pred/Im - 1| <= {rules.CAVITY_RATIO_TOL:g} beyond {rules.K_SIG:g}x "
                           "its uncertainty", x1, cu["im_ratio"]["u"], rules.CAVITY_RATIO_TOL))
            tp.append(_tri(f"{key} (Q = {q:.3g}): |phase residual| <= {rules.CAVITY_PHASE_TOL:g} rad beyond "
                           f"{rules.K_SIG:g}x its uncertainty", fo.get("phase_residual"), cu["phase_residual"]["u"],
                           rules.CAVITY_PHASE_TOL))
            td[-1]["value"]["terms"], tp[-1]["value"]["terms"] = cu["im_ratio"]["terms"], cu["phase_residual"]["terms"]
            cl_d.append(td[-1])
            cl_p.append(tp[-1])
            if not (_finite(ae.get("im_ratio"), ae.get("phase")) and ae["im_ratio"] <= rules.CAVITY_RATIO_TOL
                    and ae["phase"] <= rules.CAVITY_PHASE_TOL):
                over.append(key)
            ex = (r or {}).get("exact") or {}
            nums[key] = {"Q": q, "omega": m["omega"], "pole_sigma_num": m.get("sigma_num"),
                         "direct": {k: fo.get(k) for k in ("im_ratio", "phase_residual", "absL", "tau_loop")},
                         "grid": None if not (r or {}).get("grid") else {k: r["grid"].get(k) for k in ("im_ratio", "phase_residual")},
                         "interpolation_shift": fo.get("interpolation_shift"), "derivative_spread": ds,
                         "uncertainty_terms": {k: v["terms"] for k, v in cu.items()},
                         "approximation_error_estimate": ae, "first_order_error": fo.get("first_order_error"),
                         "second_order_error": fo.get("second_order_error"),
                         "exact": {"state": (r or {}).get("exact_state"),
                                   "abs_1_minus_L_at_omega": ex.get("abs_1_minus_L_at_omega")}}
    if not td:
        for L_ in (cl_d, cl_p):
            L_.append(C(f"at least one verified GS/WH pole with Q >= {rules.CAVITY_Q_MIN:g} evaluated", UNT, 0, UNQUANTIFIED))
    npass = lambda L_: sum(c["status"] == PASS for c in L_)
    cav_cav = ("tests the first-order approximation of the loop condition, evaluated at the exact Re(omega) with "
               "the library's reflection functions (direct; the grid values, their interpolation shift, the |O1 - O2| "
               "second-order estimates of the neglected terms and the exact residual |1 - L| are listed beside "
               f"them); uncertainty: {rules.K_SIG:g}x (the spread over three finite-difference steps + the library's "
               f"reflection tolerance r = {rules.REFLECTION_AGREEMENT_REL:g} per coefficient, propagated as for GS-2 "
               "(|R_b R_i|: 2r; tau_loop: r (|tau_loop| + 2 F), F = DELAY_RESOLVED_FLOOR_M; arg L: 2r rad; "
               "d ln|L|/d omega: r (|d ln|L|/d omega| + 2 F)) + the pole's sigma_num times the quantity's sensitivity "
               "to the pole), each term listed per pole.  Where the second-order estimate of the neglected terms of a "
               f"tested formula (damping: the second-order root of ln|L| - y tau - y^2 Re(g2)/2 = 0; phase: "
               f"tau |Re(O1 - O2)|) exceeds the tolerance ({len(over)} of {len(td)} poles: {', '.join(over) or '-'}) the "
               "test is not expected to pass: a limit of the approximation, not of the cavity picture; the exact loop "
               "condition at every verified pole is CAV-3.  Basis COMPLETE: the inputs are the library's verified poles "
               "and its reflection functions (no waveform, so the waveform controls do not enter).  Thresholds fixed in "
               "rules.py, not tuned")
    dom_txt = (f"accepted entries whose verified poles all have Q < {rules.CAVITY_Q_MIN:g} (below the Q gate "
               "CAVITY_Q_MIN: not tested by CAV-1/2; their exact loop condition, CAV-3: "
               f"{'; '.join(low_q) or 'none'})")
    add("CAV-1", "First-order cavity estimate of the damping of long-lived GS/WH poles",
        f"For the verified GS/WH poles with Q >= {rules.CAVITY_Q_MIN:g} ({npass(td)} of {len(td)} pass; {dom_txt}), "
        f"Im(omega) agrees with the first-order estimate ln|R_b R_i| / tau_loop at Re(omega) within "
        f"{100 * rules.CAVITY_RATIO_TOL:g}%, beyond {rules.K_SIG:g}x its uncertainty (derivative spread, library "
        "reflection tolerance, pole sigma_num).",
        "INTERNAL_CONSISTENCY", gs + wh, "cavity.direct_checks (signatures._cavity)", nums, cl_d, cav_cav)
    add("CAV-2", "First-order cavity estimate of the resonance phase of long-lived GS/WH poles",
        "For the same poles arg(R_b R_i) at Re(omega), corrected to first order with the pole's own Im(omega), is a "
        f"multiple of 2 pi within {rules.CAVITY_PHASE_TOL:g} rad, beyond {rules.K_SIG:g}x its uncertainty (derivative "
        f"spread, library reflection tolerance, pole sigma_num; {npass(tp)} of {len(tp)} pass).",
        "INTERNAL_CONSISTENCY", gs + wh, "cavity.direct_checks (signatures._cavity)", nums, cl_p, cav_cav)

    # ---------------- CAV-3: exact loop condition at every verified pole
    cl, pole_cl, nums, res3, unc3, min3, below3 = [gs_pop, wh_pop], [], {}, [], [], [], 0
    for s in gs + wh:
        lab = f"{s['label']}"
        pairs = _cavity_rows(s)
        if pairs is None:
            cl.append(C(f"{lab}: cavity block computed", UNT, None, UNQUANTIFIED))
            continue
        if not pairs:
            cl.append(C(f"{lab}: verified poles listed", UNT, s.get("modes_status"), UNQUANTIFIED))
            continue
        for m, r in pairs:
            key = f"{lab} {m['branch_id']}"
            es, ex = (r or {}).get("exact_state"), (r or {}).get("exact") or {}
            st = {"LOOP_ROOT": PASS, "NOT_A_LOOP_ROOT": FAIL}.get(es, UNT)
            val = {"exact_state": es, "offset": ex.get("offset"), "spread": ex.get("spread"),
                   "sigma_num": m.get("sigma_num"), "abs_1_minus_L_at_omega": ex.get("abs_1_minus_L_at_omega"),
                   "abs_1_minus_L_at_omega_by_variant": ex.get("abs_1_minus_L_at_omega_by_variant"),
                   "L_at_omega_continuation_uncertainty": ex.get("L_at_omega_continuation_uncertainty"),
                   "x_out": ex.get("x_out"),
                   "newton_by_variant": {k: {kk: v.get(kk) for kk in ("state", "rule", "stall_level",
                                                                     "largest_window_step")}
                                         for k, v in (ex.get("newton_by_variant") or {}).items()} or None}
            pole_cl.append(C(f"{key} (Q = {_quality(m):.3g}): the Newton root of 1 - L lies within {rules.K_SIG:g} x "
                             "(pole sigma_num + continuation spread) of the pole, in Re and in Im",
                             st, val, COMPLETE if st != UNT else UNQUANTIFIED))
            cl.append(pole_cl[-1])
            nums[key] = {"omega": m["omega"], "Q": _quality(m), **val}
            if _finite(ex.get("abs_1_minus_L_at_omega")):
                res3.append(ex["abs_1_minus_L_at_omega"])
                cu3 = ex.get("L_at_omega_continuation_uncertainty")
                bv = [v for v in (ex.get("abs_1_minus_L_at_omega_by_variant") or {}).values() if _finite(v)]
                if _finite(cu3):
                    unc3.append(cu3)
                    below3 += ex["abs_1_minus_L_at_omega"] <= cu3
                if bv:
                    min3.append(min(bv))
    res_txt = (f"|1 - L(omega_n)| on the base continuation = {_rng(res3, 2)}, with the continuation uncertainty of "
               f"L(omega_n) (the largest |L_variant - L_base| over the 1.5 X_out and half-step variants) "
               f"{_rng(unc3, 2)}: at {below3} of {len(res3)} poles the residual is at or below that uncertainty, i.e. "
               "start error of the continuation, not a loop residual (smallest value over the three continuations: "
               f"{_rng(min3, 2)})")
    if not pole_cl:
        cl.append(C("at least one verified GS/WH pole evaluated", UNT, 0, UNQUANTIFIED))
    add("CAV-3", "Exact loop condition at every verified GS/WH pole",
        f"At every verified GS/WH pole of the accepted entries ({len(pole_cl)} poles, any Q) the loop function "
        "L = R_b R_i, continued analytically to complex frequency, satisfies L(omega_n) = 1: the Newton root of 1 - L "
        f"lies within {rules.K_SIG:g}x (the pole's sigma_num + the continuation spread) of the pole, separately in Re "
        f"and in Im ({sum(c['status'] == PASS for c in pole_cl)} of {len(pole_cl)}); {res_txt}.",
        "INTERNAL_CONSISTENCY", gs + wh, "cavity.exact_roots, cavity.root_state (signatures._cavity)", nums, cl,
        "the modes (complex-plane roots of the library's pole condition) and the reflection coefficients (continued "
        "analytically from the library's outgoing series and seam integration) come from the same frozen equations "
        "by different computations: internal consistency, not an independent physics benchmark; the continuation "
        f"starts at each pole's own X_out = min(band radius, {rules.CAVITY_EXACT_SCALE:g}/|Im omega|); its spread is "
        "the largest complex distance of the 1.5 X_out and half-step variants' roots from the base root plus the "
        "iteration uncertainty, the same for Re and Im; a variant's Newton iteration counts as converged when a step "
        f"falls below tol, or when each of its last {rules.CAVITY_STALL_WINDOW} of "
        f"{rules.CAVITY_NEWTON_ITERATIONS} steps lies below CAVITY_NEWTON_STALL = {rules.CAVITY_NEWTON_STALL:g} "
        "(cavity.newton_stall, rules.py; signature-rules/6), else the pole is NOT_CONVERGED (UNTESTED); each "
        "variant's stall level (the median of that window) and largest window step are listed with the pole")

    # ---------------- BHQ-1: the Schwarzschild n = 0 ringing in the late ECO signal (GS, WH, BS)
    cl, nums, thr = [gs_pop, wh_pop, bs_pop], {}, []
    for s in gs + wh + bs:
        bh = (s.get("ringing") or {}).get("bh_ringing") or {}
        rv = bh.get("residual_vs_bh_reference")
        tot = bh.get("eco_total") or {}
        rec = tot.get("recoverability") or {}
        lab = f"{s['label']}"
        fl = (s.get("ringing") or {}).get("floor_state")
        text = (f"{lab}: residual n = 0 component = -(BH reference's n = 0 component) (complex amplitude, within "
                f"{rules.BH_RINGING_MATCH_REL:g} |a_BH| with {rules.K_SIG:g}x its uncertainty below that tolerance)")
        if rv is None:
            cl.append(C(text, UNT, bh.get("not_compared_reason"), UNQUANTIFIED))
        else:
            cl.append(_bh_residual_clause(text, rv, fl))
        fl_t = worst(tot.get("floor_state"), rec.get("floor_state"))
        a_thr = rec.get("A_thr_over_A_ref")
        fs, why_t = tot.get("found_state"), ""
        if tot.get("status") != "OK":
            st, b_ = UNT, UNQUANTIFIED
        elif tot.get("found") is not None:
            st, b_ = (FAIL, COMPLETE) if worst(tot.get("floor_state")) == COMPLETE else (UNT, worst(tot.get("floor_state")))
        elif fs != "NOT_FOUND":
            # a component at the n = 0 frequency whose BH-likeness is not decided is a detected feature that is not
            # decided, never 'none found'; a record without the reading is unknown (re-audit ITEM1-F4, I4-F2)
            st, b_ = UNT, UNQUANTIFIED
            why_t = (" (a stable component of the total at the n = 0 frequency whose BH-likeness is not decided: "
                     + ", ".join(_wtxt((u or {}).get("omega")) + f" {(u or {}).get('state')}"
                                 for u in tot.get("undecided") or []) + "; not decisive)" if fs == "UNDECIDED" else
                     f" (the reading of the total at the n = 0 frequency is {fs or 'not recorded'}: unknown, not "
                     "'none found')")
        elif rec.get("state") == "CALIBRATED" and _finite(a_thr) and fl_t != UNQUANTIFIED:
            st, b_ = PASS, fl_t
        else:
            st, b_ = UNT, UNQUANTIFIED
        # A_thr is an injected |a(190)| (ringing.recoverability), so it is compared with |a(190)| of the BH reference's
        # own n = 0 component (not with its amplitude at the start of its fit window)
        a_bh = abs(complex(*rv["bh_a190"])) if (rv and rv.get("bh_a190")) else None
        cl.append(C(f"{lab}: no stable n = 0 component of the total ECO signal recovered above the injection threshold "
                    "A_thr" + why_t, st, {"extraction": tot.get("status"), "found": tot.get("found"),
                                          "found_state": fs, "undecided": tot.get("undecided"),
                                          "A_thr_over_A_ref": a_thr, "recoverability": rec.get("state"),
                                          "floor_state": fl_t, "bh_own_abs_a190_over_A_ref": a_bh}, b_))
        thr.append(a_thr / a_bh if (_finite(a_thr, a_bh) and a_bh > 0) else None)
        nums[s["entry_id"]] = {"residual_vs_bh_reference": rv,
                               "eco_total": {k: tot.get(k) for k in ("status", "window", "found", "found_state",
                                                                     "undecided", "floor_state")},
                               "A_thr_over_A_ref": a_thr, "A_thr_over_bh_own_abs_a190": thr[-1],
                               "threshold_bracketed": rec.get("threshold_bracketed"),
                               "bh_reference_amplitude": bh.get("bh_reference_amplitude"),
                               "bh_own_abs_a190_over_A_ref": a_bh}
    add("BHQ-1", "GS, WH and BS: no Schwarzschild n = 0 ringing of their own recovered after 190 M",
        "In every accepted GS, WH and BS entry the late residual contains the Schwarzschild l = 2, n = 0 mode with "
        "the complex amplitude (sign and phase) of minus the BH reference's own ringing, and the total ECO signal has "
        "no stable component at that frequency recovered above the method's injection threshold A_thr ("
        f"{_rng(thr, 2)} of |a(190)| of the BH's own n = 0 component): the BH ringdown enters the residual as "
        "subtracted "
        "reference signal.",
        "ESTABLISHED", gs + wh + bs, "ringing.extract(signal='res','eco','bh'), ringing.recoverability", nums, cl,
        "'not recovered above the injection threshold A_thr' is a statement about this extraction method in this "
        "window, not absence; the residual-vs-reference comparison decides only with its controls term and a "
        "COMPLETE floor; where an a(190) ladder is NON_ASYMPTOTIC (a descriptive level spread, never an uncertainty) it "
        "is made on each refinement level with the method and control terms alone, and one that changes with "
        "resolution (LEVEL_DEPENDENT) decides nothing; QH is not part of this claim: no mode extraction is made on "
        "the QH total, so nothing is said about a BH mode in its late total signal; " + _qh_total_window(qh))

    # ---------------- BS-1: stellar response
    cl, nums, tps, crit = [bs_pop], {}, {}, []
    for s in bs:
        lab = s["label"]
        tab = ((s.get("class") or {}).get("tables") or {}).get("STELLAR_RESPONSE") or []
        crit = crit or [c.get("criterion") for c in tab if c.get("role") != SUPPORTING]
        wst = [_wstate(s, w) for w in ("P", "R", "L")]
        bas = worst(*wst)
        cl.append(C(f"{lab}: every STELLAR_RESPONSE criterion passes (P, R, L floors quantified)",
                    UNT if bas == UNQUANTIFIED else table_status(tab),
                    {"criteria": [[c.get("criterion"), c.get("status")] for c in tab], "floor_states_P_R_L": wst}, bas))
        rec = (s.get("ringing") or {}).get("bs_recoverability") or []
        if not rec:
            cl.append(C(f"{lab}: injection thresholds computed at the test poles", UNT, None, UNQUANTIFIED))
        for r in rec:
            if not isinstance(r, dict):          # a malformed calibration record: unknown, never a calibrated limit
                cl.append(C(f"{lab}: test-pole injection record readable", UNT, repr(r), UNQUANTIFIED))
                continue
            w, a_ = r.get("omega") or [math.nan, math.nan], r.get("A_thr_over_A_ref")
            cal = r.get("state") == "CALIBRATED" and _finite(a_)
            pre = r.get("component_before_injection")
            tps.setdefault(tuple(w), []).append(a_ if cal and pre is None else None)
            text = (f"{lab}: test pole {w[0]:g}{w[1]:+g}i: nothing recovered there before injection, and the injection "
                    "threshold A_thr is calibrated (not recovered above A_thr; not 'absent')")
            val = {"state": r.get("state"), "A_thr_over_A_ref": a_, "floor_state": r.get("floor_state"),
                   "threshold_bracketed": r.get("threshold_bracketed"), "component_before_injection": pre}
            if pre is not None:      # a component found at the test pole: decisive only against a COMPLETE floor
                cl.append(C(text, FAIL, val, COMPLETE) if worst(r.get("floor_state")) == COMPLETE else
                          C(text, UNT, val, worst(r.get("floor_state"))))
            else:
                cl.append(C(text, PASS if cal else UNT, val, worst(r.get("floor_state")) if cal else UNQUANTIFIED))
        am, dfc = s.get("amplitudes") or {}, (s.get("warnings") or {}).get("BH_DEFICIT_L") or {}
        nums[s["entry_id"]] = {"class": (s.get("class") or {}).get("label"),
                               "prompt_peak": (am.get("A_res_PR") or {}).get("value"),
                               "late_peak": (am.get("A_res_L") or {}).get("value"),
                               "kappa_L": (am.get("kappa_L") or {}).get("value"),
                               "f_0": dfc.get("f_0"), "bh_deficit_L": dfc.get("state"), "floor_states_P_R_L": wst,
                               "late_components": [[c["omega"], "BH n=0" if c.get("bh_qnm_like") else
                                                    "tail" if c.get("non_oscillatory") else
                                                    "BH-likeness not decided"
                                                    if _bh_likeness(c) is None else "other"]
                                                   for c in (s.get("ringing") or {}).get("stable_components", [])],
                               "test_poles_A_thr": [[r.get("omega"), r.get("A_thr_over_A_ref"), r.get("state")] for r in rec]}
    col = lambda k: [v[k] for v in nums.values()]
    tdesc = "; ".join(f"{w[0]:g}{w[1]:+g}i: " + (f"A_thr <= {_g(max(v), 2)} A_ref" if v and None not in v else
                                                 "not calibrated on every entry") for w, v in tps.items()) or "none computed"
    add("BS-1", "BS: prompt stellar response, then only the missing BH ringing",
        f"Each accepted mini boson star ({', '.join(s['label'] for s in bs)}) passes every STELLAR_RESPONSE criterion "
        f"({'; '.join(crit) or 'no criterion recorded'}): prompt residual peak {_rng(col('prompt_peak'))} A_ref in "
        f"[100, 190); zero-lag BH fraction of the late residual f_0 = {_rng(col('f_0'))}; late-window norm "
        f"{_rng(col('kappa_L'), 2)} of the BH's.  At the test poles M omega = {tdesc}, no damped component is "
        "recovered above that threshold.",
        "ESTABLISHED", bs, "classify (STELLAR_RESPONSE table), warnings_.bh_deficit, ringing.recoverability", nums, cl,
        "the BS waveform has no independent-method check (library gap); fixed-background axial test field, not the "
        "coupled polar system; 'not recovered above A_thr' is a method sensitivity in this window, not absence")

    # ---------------- QH-1: hierarchy = pure delay
    sh = [x for x in sig.get("qh_hierarchy_shifts") or [] if x.get("supports_claims")]
    cl, nums1 = [qh_pop], []
    want = [(a["entry_id"], b["entry_id"]) for a, b in zip(qh, qh[1:])]
    have = [tuple(x.get("pair") or ()) for x in sh]
    cl.append(C("every consecutive pair of accepted QH entries compared", PASS if want and set(want) <= set(have) else UNT,
                {"wanted": want, "have": have}, COMPLETE))
    first = {s["entry_id"]: ((s.get("pulses") or {}).get("pulses") or [None])[0] for s in qh}
    full_terms, trunc, wide = [], [], []
    for x in sh:
        a, b = x["pair"]
        sa, sb = ent.get(a) or {}, ent.get(b) or {}
        bl = worst(_wstate(sa, "L"), _wstate(sb, "L"))
        lad = x.get("delay_measured_xcorr_levels") or {}
        xc_ok = x.get("delay_xcorr_state") == "OK" and _finite(x.get("delay_measured_xcorr"), x.get("delay_predicted"))
        d = x["delay_measured_xcorr"] - x["delay_predicted"] if xc_ok else None
        sd = lad.get("sigma_num") if lad.get("state") == "CONVERGED" else None
        mode = refinement_mode(lad)
        lv = ladder_levels(lad)
        dl = [v - x["delay_predicted"] for v in lv] if (mode == LEVELS and xc_ok and lv is not None) else None
        # controls, interpolation and method terms of the delay and of the mismatch (delays.qh_hierarchy_shift), taken
        # alike by every decision (_other_terms): every term known -> COMPLETE; a control that was not assessed leaves
        # the known interpolation and method terms (REFINEMENT_ONLY: a pass within them, an excess not decisive); any
        # other unknown term decides nothing (never zero: evidence.decide).  The delay is decided on the fine value with
        # its CONVERGED estimate (ESTIMATE) or on each refinement level (LEVELS), the mismatch on its levels
        dtm, mtm = x.get("delay_terms") or {}, x.get("mismatch_terms") or {}
        du = dtm.get("sum_non_refinement") if _finite(dtm.get("sum_non_refinement")) else None
        mu = mtm.get("sum_non_refinement") if _finite(mtm.get("sum_non_refinement")) else None
        full_terms.append(du is not None and mu is not None)
        trunc.append(((dtm.get("truncated_window_change_descriptive") or {}).get("change_M")))
        wide.extend(v for v in (mtm.get("window_variants_descriptive") or {}).values() if _finite(v))
        terms = lambda tm: {k: tm.get(k) for k in ("controls", "interpolation", "method")}
        u_o, b_o, why_o = _other_terms(x.get("delay_terms"), "delay")
        if mode == LEVELS:
            # a NON_ASYMPTOTIC delay ladder: its spread is descriptive, so the delay is tested on each refinement level
            # (the prediction is the same on every level) with the other terms alone (_other_terms); an unknown
            # other term decides nothing (never a pass within the remaining terms: evidence.decide gives no state)
            nd = " (a NON_ASYMPTOTIC delay ladder: its level spread is descriptive"
            dla = None if dl is None else [abs(v) for v in dl]
            on_lv = f"<= {rules.QH_SHIFT_DELAY_TOL:g} M on every refinement level{nd}"
            if u_o is None:
                c_ = C(f"{a} -> {b}: |measured delay - 8 ln(E2/E1)| {on_lv}; {why_o}: not decided)", UNT,
                       {"levels": dla, "uncertainty": None, "tolerance": rules.QH_SHIFT_DELAY_TOL}, UNQUANTIFIED)
            else:
                c_ = _levels_tol(f"{a} -> {b}: |measured delay - 8 ln(E2/E1)| + {rules.K_SIG:g}x its uncertainty ("
                                 + ("systematic controls, interpolation, method" if b_o == COMPLETE else
                                    f"interpolation, method; {why_o}") + f") {on_lv})",
                                 dla, rules.K_SIG * u_o, rules.QH_SHIFT_DELAY_TOL, worst(bl, b_o), why_o)
            c_["value"]["delay_difference_levels"] = dl
        elif u_o is None:
            c_ = C(f"{a} -> {b}: |measured delay - 8 ln(E2/E1)| + {rules.K_SIG:g}x its uncertainty <= "
                   f"{rules.QH_SHIFT_DELAY_TOL:g} M ({why_o}: not decided)", UNT,
                   {"value": d, "uncertainty": None, "tolerance": rules.QH_SHIFT_DELAY_TOL}, UNQUANTIFIED)
        elif b_o == COMPLETE:
            c_ = _tri(f"{a} -> {b}: |measured delay - 8 ln(E2/E1)| + {rules.K_SIG:g}x its uncertainty (refinement, "
                      f"systematic controls, interpolation, method) <= {rules.QH_SHIFT_DELAY_TOL:g} M", d,
                      None if not _finite(sd) else rules.K_SIG * (sd + u_o), rules.QH_SHIFT_DELAY_TOL, bl)
        else:
            c_ = _tri(f"{a} -> {b}: |measured delay - 8 ln(E2/E1)| + {rules.K_SIG:g}x its uncertainty (refinement, "
                      f"interpolation, method; {why_o}) <= {rules.QH_SHIFT_DELAY_TOL:g} M", d,
                      None if not _finite(sd) else rules.K_SIG * (sd + u_o), rules.QH_SHIFT_DELAY_TOL, worst(bl, b_o))
        c_["value"].update(refinement_sigma=sd, refinement_mode=mode, other_terms=terms(dtm))
        cl.append(c_)
        u_m, b_m, why_m = _other_terms(x.get("mismatch_terms"), "mismatch")
        mtext = f"{a} -> {b}: shifted shape mismatch"
        if u_m is None:
            lvm = x.get("levels")
            cl.append(C(f"{mtext} + its controls, interpolation and method terms <= {rules.QH_SHIFT_MISMATCH_MAX:g} on "
                        f"every level ({why_m}: not decided)", UNT,
                        {"levels": list(lvm) if isinstance(lvm, (list, tuple)) else lvm, "uncertainty": None,
                         "tolerance": rules.QH_SHIFT_MISMATCH_MAX, "other_terms": terms(mtm)}, UNQUANTIFIED))
        else:
            cl.append(_levels_tol(mtext + (" + its controls, interpolation and method terms" if b_m == COMPLETE else
                                           f" + its interpolation and method terms ({why_m})")
                                  + f" <= {rules.QH_SHIFT_MISMATCH_MAX:g} on every level", x.get("levels"), u_m,
                                  rules.QH_SHIFT_MISMATCH_MAX, worst(bl, b_m), why_m, extra={"other_terms": terms(mtm)}))
        pa, pb = first.get(a), first.get(b)
        text = (f"{a} -> {b}: |A2/A1 - 1| + {rules.K_SIG:g}x its uncertainty <= {rules.QH_AMPLITUDE_REL:g} "
                "(first-packet amplitudes)")
        done = all((sx.get("pulses") or {}).get("search_state") == "COMPLETED" for sx in (sa, sb))
        if pa is None or pb is None or not done or not _finite(pa.get("amplitude_over_A_ref"), pb.get("amplitude_over_A_ref")) \
                or pa["amplitude_over_A_ref"] <= 0 or pb["amplitude_over_A_ref"] <= 0:
            cl.append(C(text, UNT, None if (pa is None or pb is None) else [pa.get("amplitude_over_A_ref"),
                                                                           pb.get("amplitude_over_A_ref")], UNQUANTIFIED))
            ua = ub = None
        else:
            # numerical terms of each packet (refinement, controls) summed; the method term from the ratio's own
            # variants (the same amplitude definition for both packets, _ratio_method); a NON_ASYMPTOTIC amplitude
            # ladder is decided on the refinement levels (_amp_ratio_clause)
            c_, (ua, ub) = _amp_ratio_clause(text, sa, sb, pa, pb,
                                             [(sx.get("pulses") or {}).get("floor_state") for sx in (sa, sb)])
            cl.append(c_)
        nums1.append({**x, "delay_difference": d, "delay_refinement_mode": mode,
                      "first_packet_amplitude_sigma": [ua, ub],
                      "first_packet_amplitude_refinement_mode": [refinement_mode((p_ or {}).get("a_levels"))
                                                                 if p_ else None for p_ in (pa, pb)]})
    a1 = [p["amplitude_over_A_ref"] for p in first.values() if p]
    ctl = targeted.get("controls")
    qsh = [abs(r["qh_first_packet"]["shift"]) for k, r in sorted(((ctl or {}).get("rows") or {}).items())
           if k.split("@")[0] == "QH" and _finite((r.get("qh_first_packet") or {}).get("shift"))]
    hq = (f"The QH source-width and observer controls move the first packet by up to {_g(max(qsh), 2)} M, which "
          f"corresponds to {_g(max(qsh) / 8, 2)} in ln(E_Pl M) (about {_g(100 * (math.exp(max(qsh) / 8) - 1), 2)}% in "
          "E_Pl M) at fixed physics: absolute timing depends on the source and the conventions" if qsh else
          "absolute packet timing also depends on the source and the conventions (no current control available)")
    allt = bool(full_terms) and all(full_terms)
    tr = [v for v in trunc if _finite(v)]
    terms_txt = (
        "The delay and the shape mismatch carry refinement, systematic-control (each record's actual control "
        "waveforms applied to that record alone, summed over the controls and the two records: no correlation between "
        "the two runs is credited), interpolation and method terms (delay: the largest change over the window "
        f"enlarged from +-{_g(rules.QH_SHIFT_WINDOW_SCAN[0])} to +-{_g(rules.QH_SHIFT_WINDOW_SCAN[1])} M in "
        f"{_g(rules.QH_SHIFT_WINDOW_SCAN[2])} M steps, a log-parabolic peak, a normalized cross-correlation, a "
        "least-squares phase-factor fit, and the estimator's error on an exact copy; mismatch: a cubic-spline shift).  "
        "The production +-60 M window already cuts the decaying packet tail at about 5% of the crest; a narrower "
        "window cuts further into the packet and is not a variant"
        + (f" (at +-{_g(rules.QH_SHIFT_TRUNCATED_WINDOW)} M the delay moves by up to {_g(max(tr), 2)} M, reported "
           "only)" if tr else "")
        + ("; over enlarged windows the mismatch grows (up to " + _g(max(wide), 2) + " at +-"
           + _g(max(rules.QH_SHIFT_WINDOW_VARIANTS)) + " M), which takes in content outside the first packet, so the "
           "pure-delay statement is about the first packet in its +-60 M window" if wide else "") + "."
        if allt else
        "The delay and the shape mismatch carry refinement evidence only where their controls, interpolation or "
        "method terms are missing (REFINEMENT_ONLY), so a value above its tolerance is not decisive (UNTESTED).")
    n_lv = sum(LEVELS in (v["delay_refinement_mode"], *v["first_packet_amplitude_refinement_mode"]) for v in nums1)
    add("QH-1", "QH: within the prescription, E_Pl M acts as a pure time delay of 8 ln(E_Pl M/gamma) M",
        "Between consecutive accepted hierarchy values the first correction packet is a delayed copy: measured delay "
        f"(cross-correlation, fine level) 8 ln(E2/E1) M within {rules.QH_SHIFT_DELAY_TOL:g} M beyond {rules.K_SIG:g}x its "
        + ("uncertainty (refinement, systematic controls, interpolation, method), and shape mismatch plus its "
           "controls, interpolation and method terms" if allt else "refinement uncertainty, and shape mismatch")
        + f" below {rules.QH_SHIFT_MISMATCH_MAX:g} on every level after the "
        f"predicted shift; the first-packet amplitude ({_rng(a1, 5)} A_ref) does not depend on E_Pl M within "
        f"{rules.QH_AMPLITUDE_REL:g} beyond {rules.K_SIG:g}x its uncertainty.",
        "INTERNAL_CONSISTENCY", qh, "delays.qh_hierarchy_shift; pulses (first packet)", nums1, cl,
        "a consequence of the implemented prescription with gamma = 1 fixed: |R_QH| = exp(-4 pi |omega|) does not "
        "depend on E_Pl M and the phase 8 omega ln(E_Pl M/gamma) depends only on E_Pl M/gamma.  " + hq + ".  "
        + terms_txt + "  A NON_ASYMPTOTIC delay or first-packet amplitude ladder has no uncertainty (its level spread is "
        "descriptive): the delay or the amplitude ratio is then tested on each of the three refinement levels with the "
        f"other terms alone ({n_lv} of {len(nums1)} pairs); there a delay whose controls were not assessed keeps its "
        "interpolation and method terms (REFINEMENT_ONLY), and one with an other term unknown (method, interpolation, or "
        "lost in a control) is not decided.  This is not parameter "
        "estimation, and no statement about unique identification or observability is made; the QH implementation "
        "computes no mode spectrum (it has no validated complex-frequency continuation of its reflectivity)",
        extra_inputs=_derived("controls", hashes.get("controls")) if qsh else None)

    # ---------------- QH-2: computed classes; recurrence where a second packet is found
    cl, nums, two, w_d, weak_ok, fp_st = [qh_pop], {}, [], rules.ATLAS_QH_OMEGA, [], {}
    for s in qh:
        lab, pu = s["label"], s.get("pulses") or {}
        fl = pu.get("floor_state")
        cls = s.get("class") or {}
        lbl, why = cls.get("label"), cls.get("reason") or ""
        wst = table_status((cls.get("tables") or {}).get("WEAK_DELAYED_CORRECTION"))
        text = f"{lab}: computed class WEAK_DELAYED_CORRECTION (computed: {lbl}" + (f"; {why}" if why else "") + ")"
        st = PASS if lbl == "WEAK_DELAYED_CORRECTION" else (FAIL if wst == FAIL else UNT)
        bas = worst(_wstate(s, "L"), fl)
        # the class's packet bound is a negative finding: in a leakage-limited search (a crest maximum rejected by the
        # support test) classify counts every rejected maximum as a possible packet (classify._Packets); stated here
        if st == PASS and pu.get("sensitivity_state") == "LEAKAGE_LIMITED":
            if _Packets(pu).n_rejected is None:      # an unrecorded number of rejected maxima: the bound is open
                st, bas = UNT, UNQUANTIFIED
                text += " (leakage-limited search without a readable count of rejected maxima: packet bound open)"
            else:
                text += (" (leakage-limited search: crest maxima rejected by the support test, per level "
                         f"{pu.get('n_rejected_hilbert_leakage')}, counted as possible packets in the packet bound)")
        cl.append(C(text, st, {"label": lbl, "reason": why, "WEAK_DELAYED_CORRECTION_table": wst,
                               "sensitivity_state": pu.get("sensitivity_state"),
                               "n_rejected_hilbert_leakage": pu.get("n_rejected_hilbert_leakage"),
                               "effective_threshold_over_stated_max (descriptive)":
                                   pu.get("effective_threshold_over_stated_max")},
                    bas))
        weak_ok.append(st == PASS)
        lp = s.get("qh_loop") or {}
        idc, fp = lp.get("identity_check"), lp.get("forward_prediction")
        n = pu.get("n_separated") or 0
        if n >= 2 and pu.get("search_state") != "COMPLETED":
            cl.append(C(f"{lab}: second packet found against a complete floor", UNT, pu.get("search_state"), worst(fl)))
        elif n >= 2:
            two.append(lab)
            text = (f"{lab}: forward prediction of the second packet from the record before the valley only "
                    f"(max|c - L c_1| + its control sensitivity where assessed + its comparison-window edge term <= "
                    f"{rules.LOOP_IDENTITY_MAX:g} max|c| on every level)")
            if fp is None:
                cl.append(C(text, UNT, None, UNQUANTIFIED))
            else:
                # decided from the mismatch levels with their control sensitivity and window-edge term (_fp_clause)
                cl.append(_fp_clause(text, fp, {
                    **{k: fp.get(k) for k in ("max_mismatch_levels", "max_mismatch_controls", "max_mismatch_method",
                                              "max_mismatch_method_levels", "dt", "uncertainty_dt",
                                              "refinement_mode_dt", "amplitude_ratio", "uncertainty_amplitude_ratio",
                                              "refinement_mode_amplitude_ratio", "status", "basis")},
                    **_fp_levels(fp)}))
                fp_st[lab] = cl[-1]["status"]
        om, absl = lp.get("omega") or [], lp.get("absL") or []
        if len(om) >= 2 and len(absl) == len(om) and _finite(*absl):
            ys = [y for _, y in sorted(zip(om, absl))]
            red = all(y2 < y1 for y1, y2 in zip(ys, ys[1:]))
            cl.append(C(f"{lab}: |R_b R_QH| decreases with frequency over M omega = {min(om):g}-{max(om):g} (each round "
                        "trip reddens a packet)", PASS if red else FAIL, absl, COMPLETE))
        else:
            cl.append(C(f"{lab}: |R_b R_QH| tabulated", UNT, None, UNQUANTIFIED))
        k = om.index(w_d) if w_d in om else None
        nums[s["entry_id"]] = {"class": lbl, "class_reason": why, "n_packets": n, "search_state": pu.get("search_state"),
                               "packet_times": [p["t"] for p in pu.get("pulses", [])],
                               "packet_amplitudes": [p["amplitude_over_A_ref"] for p in pu.get("pulses", [])],
                               f"absL_{w_d:g}": None if k is None else absl[k],
                               "construction_identity (descriptive)": None if idc is None else {kk: idc.get(kk) for kk in (
                                   "second_packet_suppression", "ratio_measured", "ratio_predicted", "status")},
                               "forward_prediction": None if fp is None else {**{kk: fp.get(kk) for kk in (
                                   "t_cut", "dt", "uncertainty_dt", "refinement_mode_dt", "amplitude_ratio",
                                   "uncertainty_amplitude_ratio", "refinement_mode_amplitude_ratio",
                                   "max_mismatch_levels", "max_mismatch_controls", "max_mismatch_method",
                                   "relative_L2_mismatch", "status", "basis")},
                                   **_fp_levels(fp)},
                               "loop_delay_test": (s.get("loop_delay_test") or {}).get("summary")}
    a1 = [v["packet_amplitudes"][0] for v in nums.values() if v["packet_amplitudes"]]
    absl = [v[f"absL_{w_d:g}"] for v in nums.values()]
    n_weak = sum(weak_ok)            # class clauses that pass (a leakage-limited bound without threshold does not)
    classes = "; ".join(f"{s['label']}: {nums[s['entry_id']]['class']}" + (
        f" ({nums[s['entry_id']]['class_reason']})" if nums[s["entry_id"]]["class_reason"] else "") for s in qh)
    add("QH-2", "QH: weak delayed packets" + ("; a second packet is one loop recurrence" if two else ""),
        f"Computed E0 classes of the accepted QH entries: {classes or '-'}.  The claim that each is a "
        f"WEAK_DELAYED_CORRECTION holds for {n_weak} of {len(nums)} (packet counts "
        f"{', '.join(str(v['n_packets']) for v in nums.values()) or '-'}; first-packet amplitude {_rng(a1, 3)} A_ref).  "
        + (f"A second packet is found against a complete floor for {', '.join(two)}; "
           + _fp_sentence({lab: fp_st.get(lab, UNT) for lab in two}, "it",
                          "from the record before the valley alone (forward prediction: max|c - L c_1| + its control "
                          "sensitivity + its comparison-window edge term <= "
                          f"{rules.LOOP_IDENTITY_MAX:g} max|c| on every level)")
           + "; the construction identity c - L*c = c_1 is listed beside it as a check of the construction, not a "
           "prediction.  " if two else "")
        + f"|R_b R_QH| at M omega = {w_d:g} is {_rng(absl, 2)} (the fraction of the amplitude at that frequency kept per "
        "round trip) and decreases with frequency over the tabulated points, so each round trip reddens a packet.",
        "INTERNAL_CONSISTENCY", qh, "pulses.analyse, delays.qh_loop_consistency, signatures._qh_forward, classify",
        nums, cl,
        "the class is the one computed by classify, reported as it is (an INCONCLUSIVE entry is not counted as a "
        "weak correction); two packets give one spacing and no regularity test: no echo-train statement from E0; "
        "the forward prediction and the identity are internal consistency of the prescription's construction; the "
        "forward prediction is decided on its mismatch levels with their control sensitivity and the mismatch's "
        "change when the comparison window's edges move by +-1/8 carrier period (a method term; no refinement sigma "
        "enters), and its dt and amplitude-ratio uncertainties are descriptive (no decision uses them; their refinement "
        "modes are listed: with LEVELS they hold a descriptive level spread); the "
        "QH implementation computes no mode spectrum (it has no validated complex-frequency continuation of its "
        "reflectivity)")

    # ---------------- NEG-1: no clean echo train in E0 (the per-entry reading of classify's packet evidence)
    cl, nums, k_ = [gs_pop, wh_pop, bs_pop, qh_pop], {}, rules.TRAIN_MIN_PULSES
    for s in gs + wh + bs + qh:
        pu, lab = s.get("pulses") or {}, f"{s['label']}"
        pk = _Packets(pu)
        ss, fl, sc = pu.get("search_state") or "", pu.get("floor_state"), pu.get("spacing_scatter")
        clean = ((s.get("class") or {}).get("tables") or {}).get("CLEAN_ECHO_TRAIN") or []
        loop = [c for c in clean if c.get("criterion") == LOOP_ROW]
        rest = [c for c in clean if c.get("criterion") != LOOP_ROW]
        conflict = bool(loop and rest) and loop[0].get("status") == FAIL and all(c.get("status") == PASS for c in rest)
        lt = (s.get("loop_delay_test") or {}).get("status")
        if clean and table_status(clean) == PASS:
            st, key, why, bas = FAIL, "a clean echo train", "every CLEAN_ECHO_TRAIN criterion passes", COMPLETE
        elif not pk.searched:
            st, key, why, bas = UNT, f"pulse search {ss or 'not run'}", f"pulse search {ss or 'not run'}", UNQUANTIFIED
        elif pk.counts is None or pk.n is None:
            st, key, why, bas = UNT, "no packet count", "no packet count on the levels", UNQUANTIFIED
        elif pk.at_most(k_ - 1):
            st, key, why, bas = (PASS, f"at most {k_ - 1} separated packets",
                                 f"at most {k_ - 1} separated packets on every level {pk.counts}", worst(fl))
        elif not pk.complete:
            st, key, why, bas = (UNT, "count not bounded on an incomplete floor",
                                 f"{pk.n} packets ({pk.n_cand} fine-level candidates) against a {fl} floor: a count "
                                 f"above {k_ - 1} is a positive finding", worst(fl))
        elif not pk.equal:
            st, key, why, bas = UNT, "packet counts differ between levels", f"packet counts {pk.counts}", COMPLETE
        elif pu.get("pulse_like") is False:
            st, key, why, bas = (PASS, "packets not pulse-like",
                                 f"packets not pulse-like (an FWHM > {rules.PULSE_DUTY:g} x spacing; every width "
                                 "measured)", COMPLETE)
        elif _finite(sc) and sc > rules.SPACING_SCATTER:
            st, key, why, bas = (PASS, "irregular spacing",
                                 f"irregular spacing (scatter {sc:.2f} > {rules.SPACING_SCATTER:g})", COMPLETE)
        elif conflict:
            st, key, why, bas = (UNT, "CONFLICTING", "CONFLICTING: a regular pulse-like train fails only the loop-delay "
                                 f"test ({(s.get('loop_delay_test') or {}).get('summary')})", COMPLETE)
        else:
            st, key, why, bas = (UNT, "train criteria not all evaluable",
                                 f"train criteria not all evaluable (pulse-like {pu.get('pulse_like')}, scatter {sc}, "
                                 f"loop-delay test {lt})", UNQUANTIFIED)
        # a leakage-limited search (a crest maximum above the floor threshold rejected by the support test; pulses
        # module doc): the count bound already counts every rejected maximum as a possible packet (classify._Packets);
        # an irregular spacing among the accepted packets decides nothing, since a possible packet adds a spacing,
        # while 'not pulse-like' stands (a narrower spacing cannot make a pulse pulse-like)
        lim = pk.leakage
        rej = pu.get("n_rejected_hilbert_leakage")
        if st == PASS and lim and key == "irregular spacing":
            st, key, bas = UNT, "irregular spacing, leakage-limited search", worst(fl)
            why += (f"; crest maxima rejected by the support test (per level {rej}) may be packets that change the "
                    "spacing: not decisive")
        elif st == PASS and lim:
            why += f"; crest maxima rejected by the support test (per level {rej}) counted as possible packets"
        cl.append(C(f"{lab}: no clean echo train", st, why, bas))
        nums[s["entry_id"]] = {"model": s["model"], "search": ss, "count_per_level": pu.get("count_per_level"),
                               "sensitivity_state": pu.get("sensitivity_state"),
                               "n_rejected_hilbert_leakage": rej, "rejected_maxima": pu.get("rejected_maxima"),
                               "potential_leakage_limited_spans (descriptive)": pu.get("leakage_limited_spans"),
                               "effective_threshold_over_stated_max (descriptive)":
                                   pu.get("effective_threshold_over_stated_max"),
                               "n_separated": pu.get("n_separated"), "n_candidates": pu.get("n_candidates"),
                               "search_window": pu.get("search_window"), "pulse_like": pu.get("pulse_like"),
                               "spacing_scatter": sc, "loop_delay_test": lt,
                               "carrier_basis": pu.get("dominant_omega_basis"), "reason_key": key, "reason": why,
                               "floor_refinement_term": (pu.get("floor_terms") or {}).get("refinement_term")}
    reasons = Counter(v["reason_key"] for v in nums.values())
    spread_fl = sorted(s["label"] for s in gs + wh + bs + qh
                       if (((s.get("pulses") or {}).get("floor_terms") or {}).get("refinement_term")
                           == "DESCRIPTIVE_SPREAD"))
    n_lim = sum(v["sensitivity_state"] == "LEAKAGE_LIMITED" for v in nums.values())
    per_model = []
    for model in ("GS", "WH", "BS", "QH"):
        vs = [v for v in nums.values() if v["model"] == model]
        if vs:
            ends = [v["search_window"][1] for v in vs if v.get("search_window")]
            per_model.append(f"{model} {', '.join(str(v['n_separated']) for v in vs)} (search to {_rng(ends, 4)} M)")
    lng = targeted.get("qh_long")
    add("NEG-1", "No accepted entry shows a clean echo train in E0",
        "The pulse search (against the pointwise floor on all three levels) finds no clean echo train (at least "
        f"{k_} separated pulse-like packets, count stable across levels, spacing scatter <= {rules.SPACING_SCATTER:g}, "
        "every spacing consistent with the loop delay, first packet after t_c(8)) in any accepted entry: "
        f"{'; '.join(f'{n} entries: {r}' for r, n in reasons.items()) or '-'}.  Separated packets per entry: "
        f"{'; '.join(per_model) or '-'}."
        + (f"  In {n_lim} of the searches the support test rejected a crest maximum above the floor threshold "
           "(leakage-limited): each rejected maximum is counted as a possible packet in the count bound, and an "
           "irregular spacing there decides nothing (listed per entry)." if n_lim else ""),
        "NEGATIVE", gs + wh + bs + qh, "pulses.analyse, classify (CLEAN_ECHO_TRAIN), signatures._loop_delay_test", nums,
        cl,
        "a statement about the E0 records only; against a REFINEMENT_ONLY floor a packet count is bounded only by the "
        "fine level's candidate count; a regular pulse-like train that fails only the loop-delay test is CONFLICTING "
        "(classify), not a negative finding" + ("; the long QH record is treated separately in QH-3"
                                               if lng is not None else "")
        + (f"; the search floors of {', '.join(spread_fl)} have a NON_ASYMPTOTIC segment, where their refinement term "
           "is the larger level difference (DESCRIPTIVE_SPREAD): a descriptive level spread, not a guaranteed bound, "
           "so 'no packet above the floor' there is a search result against that spread" if spread_fl else ""))

    # ---------------- LIM-1, targeted, UNT-2
    inc = sorted([s for s in ent.values() if not s["usable_for_claims"]], key=lambda s: s["entry_id"])

    def _assessed(s):
        # QH: the library's assessment of its two independent-PDE tests (a failed test is not a failed model)
        va = s.get("validation_assessment") or {}
        return ("" if va.get("classification") in (None, "BOTH_TESTS_PASS") else
                f"; library assessment {va['classification']}: {va['explanation']}")
    out.append({"id": "LIM-1", "title": "Inconclusive library entries are display-only",
                "statement": ("Analysed for display only and supporting no claim: " +
                              "; ".join(f"{s['label']} ({', '.join(s['reasons'])}{_assessed(s)})" for s in inc) + "."
                              if inc else "Every catalogue entry is accepted by the library."),
                "kind": "LIMITATION", "status": "LIMITATION", "evidence_basis": "-", "clauses": [],
                "failed_or_untested": [], "inputs": _inputs(inc), "calculation": "adapter (usable_for_claims)",
                "numbers": {s["entry_id"]: s["reasons"] for s in inc}, "scope": SCOPE, "caveats": ""})
    out.extend(targeted_claims(sig, targeted, stale=stale, hashes=hashes))
    paired = [(e, m["branch_id"]) for e, s in ent.items() for m in s.get("modes", []) if m.get("bh_counterpart")]
    out.append({"id": "UNT-2", "title": "Modal shifts relative to BH overtones",
                "statement": ("No ECO pole in the library is paired with a BH overtone by a branch proof "
                              f"({len(paired)} pairings found), so every modal shift is undefined, not zero."
                              if not paired else f"{len(paired)} library poles carry a BH counterpart; shifts not computed here."),
                "kind": "UNTESTED", "status": "UNTESTED", "evidence_basis": "-",
                "clauses": [C("library poles with a BH counterpart", UNT, paired, UNQUANTIFIED)],
                "failed_or_untested": ["no branch proof"], "inputs": [], "calculation": "signatures.json modes[].bh_counterpart",
                "numbers": {"pairings": paired}, "scope": SCOPE, "caveats": ""})
    return out


def _sd(x):
    """Uncertainty of a decay time 1/|Im w| from the Im uncertainty (d(1/|Im|) = dIm / Im^2)."""
    return None if (x["sigma"][1] is None or not x["pole"]) else x["sigma"][1] / x["pole"][1] ** 2


def _cav_terms(fo: dict, m: dict) -> dict:
    """Uncertainty of the two first-order cavity quantities of CAV-1/CAV-2 (re-audit CAV6-5): u = K_SIG x (the
    derivative spread over three finite-difference steps + the library's reflection tolerance r =
    REFLECTION_AGREEMENT_REL per coefficient, propagated as in _su: |R_b R_i| to 2r, so d ln|L| = 2r/|L|; tau_loop to
    r (|tau_loop| + 2F), F = DELAY_RESOLVED_FLOOR_M; arg L to 2r rad; d ln|L|/d omega to r (|d ln|L|/d omega| + 2F) +
    the pole's sigma_num times the quantity's sensitivity to the pole: damping ratio (ln|L|/tau)/Im w,
    |ratio/Im w| + |d ln|L|/d omega / (tau Im w)|; phase residual arg L + d ln|L|/d omega Im w, |tau_loop| +
    |d ln|L|/d omega|).  {quantity: {"u", "terms"}}; u None when a term is unknown (never zero)."""
    r, F = rules.REFLECTION_AGREEMENT_REL, rules.DELAY_RESOLVED_FLOOR_M
    ds = fo.get("derivative_spread") or {}
    absL, tau, dl, ratio = fo.get("absL"), fo.get("tau_loop"), fo.get("dlnL_domega"), fo.get("im_ratio")
    w_im, sig = (m.get("omega") or [None, None])[1], m.get("sigma_num")
    lib_im = sig_im = lib_ph = sig_ph = None
    if _finite(absL, tau, w_im) and absL > 0 and tau != 0 and w_im != 0:
        lib_im = (2 * r / absL / abs(tau) + abs(math.log(absL)) * r * (abs(tau) + 2 * F) / tau ** 2) / abs(w_im)
        if _finite(sig, ratio, dl):
            sig_im = sig * (abs(ratio / w_im) + abs(dl / (tau * w_im)))
    if _finite(dl, w_im):
        lib_ph = 2 * r + r * (abs(dl) + 2 * F) * abs(w_im)
        if _finite(sig, tau):
            sig_ph = sig * (abs(tau) + abs(dl))
    out = {}
    for k, lib, sg in (("im_ratio", lib_im, sig_im), ("phase_residual", lib_ph, sig_ph)):
        terms = {"derivative_spread": ds.get(k), "library_reflection": lib, "pole_sigma_num": sg}
        u = (rules.K_SIG * sum(terms.values())) if _finite(*terms.values()) else None
        out[k] = {"u": u, "terms": {**terms, "k_sig": rules.K_SIG}}
    return out


def _su(x, k):
    """Uncertainty of a directly evaluated loop quantity: the grid-interpolation term plus the library's tolerance
    for each of the two reflection coefficients, r = rules.REFLECTION_AGREEMENT_REL (|R_b R_i|: r per factor of
    modulus <= 1, i.e. 2r; tau_loop = tau_b + tau_i: r max(|tau_x|, F) per RESOLVED delay, F =
    rules.DELAY_RESOLVED_FLOOR_M, i.e. r (|tau_loop| + 2F) for delays of one sign).
    None where the exported delays are not RESOLVED or a term is missing (never zero)."""
    interp = x.get("loop_interp") or {}
    if x.get("loop_resolved") is not True or not _finite(x.get(k), interp.get(k)):
        return None
    lib = (2 if k == "absL" else abs(x[k]) + 2 * rules.DELAY_RESOLVED_FLOOR_M) * rules.REFLECTION_AGREEMENT_REL
    return interp[k] + lib


# --------------------------------------------------------------------------------------------- targeted
def _derived(name: str, sha) -> list:
    return [{"file": _rel(RESULTS / dict(TARGETED)[name]), "sha256": sha, "kind": "derived"}]


def _raw(files: dict) -> list:
    return [{"file": f, "sha256": h, "kind": "raw_run"} for f, h in sorted(files.items())]


def _converged(p: dict) -> bool:
    """Every ladder of a controls row (E0 and control, Re and Im) CONVERGED."""
    lad = p.get("ladders") or {}
    return bool(lad) and all(((lad.get(side) or {}).get(part) or {}).get("state") == "CONVERGED"
                             for side in ("e0", "control") for part in ("re", "im"))


def _known_terms_ruled(p: dict) -> bool:
    """Whether a controls row's known-terms comparison (``known_terms``) follows the refinement rule: decided with a
    refinement mode on both axes (ESTIMATE: CONVERGED estimates; LEVELS: on the refinement levels, a descriptive
    spread never entering), or, recorded without one (an older layout, whose sigmas may hold a NON_ASYMPTOTIC spread),
    only with every ladder CONVERGED (``_converged``: no descriptive spread can have entered)."""
    kt = p.get("known_terms") or {}
    if "refinement_mode" in kt:
        return all(m in (ESTIMATE, LEVELS) for m in _modes(kt.get("refinement_mode")))
    return _converged(p)


def _limit_usable(p: dict, rec_key: str) -> bool:
    """An ABOVE_LIMIT result is decisive only with a threshold on a COMPLETE floor (controls.limit_usable: on a
    REFINEMENT_ONLY floor a threshold can only be too low)."""
    floor_ok = (p.get(rec_key) or {}).get("floor_state") == COMPLETE
    return floor_ok and p.get("limit_usable", True) is True


def _limit_shown(p: dict, rec_key: str, rng_key: str, below: bool) -> bool:
    """A stored ABOVE/BELOW limit state re-checked against the row's own numbers (a producer's state is never read as
    decisive): ABOVE needs the whole expected amplitude range at or above A_thr (recovered at every phase from there
    up), BELOW at or below A_none (recovered at no phase there and at every smaller tested amplitude; a record without
    A_none never shows BELOW)."""
    rec, rng = p.get(rec_key) or {}, p.get(rng_key)
    x = rec.get("A_none_over_A_ref" if below else "A_thr_over_A_ref")
    if not (isinstance(rng, list) and len(rng) == 2 and _finite(*rng) and x is not None and _finite(x)):
        return False
    return rng[1] <= x if below else rng[0] >= x


def _window_ends(row: dict):
    """{extraction: why its fit window ends} of one control row (controls.extractions: res, eco_total,
    bh_reference), or None when the row records no extractions (unknown, never 'none cut')."""
    ex = row.get("extractions")
    if not isinstance(ex, dict):
        return None
    return {k: ((ex.get(k) or {}).get("window_end") or {}).get("reason") or "not recorded"
            for k in ("res", "eco_total", "bh_reference")}


def _ctl_pole_clause(text: str, p: dict, floor=None) -> dict:
    """A control-vs-E0 pole row as a clause; ``floor`` is the state of the control record's L floor, against which
    its components were found (COMPLETE when the control record carries its own systematic controls, REFINEMENT_ONLY
    when its controls term is NOT_ASSESSED; None reads as UNQUANTIFIED).  Refinement follows the module rule (controls.compare): an axis whose ladders are all CONVERGED is
    compared with their estimates (ESTIMATE), an axis with a NON_ASYMPTOTIC ladder on each of the three refinement
    levels with the other terms alone (LEVELS; its spread is descriptive); the row's refinement_mode and
    level_differences are kept in the clause value.  An agreement passes on the weakest of its terms and that floor:
    UNCHANGED (every term known), or an UNQUANTIFIED row whose known-terms comparison is WITHIN, decided by that rule
    (``_known_terms_ruled``), with no side LOST_IN_CONTROL (the unknown, non-negative controls term can only widen that
    agreement; REFINEMENT_ONLY at best); a known-terms comparison that is OUTSIDE or LEVEL_DEPENDENT decides nothing.  A
    disagreement rests on a component found in the control (a positive finding): CHANGED, or MOVED (a control
    component beyond the matching window) whose comparison is CHANGED, fails only with every term known and a COMPLETE
    control floor; found or compared without the controls term it is UNTESTED.  LEVEL_DEPENDENT (the comparison changes
    with resolution) is UNTESTED, as is a MOVED row compared LEVEL_DEPENDENT.  A matched pair whose category differs
    between E0 and control (e.g. an object pole matched to a component identified as the subtracted mode) decides
    nothing (UNTESTED).  A NOT_SEEN pole is an unobserved component, not a changed pole: NOT_SEEN_BELOW_LIMIT with a
    usable limit whose whole expected control amplitude range is at or below A_none (``_limit_shown``: the control
    recovers an injected pole at that frequency at no phase there, nor at any smaller tested amplitude; a bracket on a
    REFINEMENT_ONLY floor makes recovery too easy, so BELOW stays valid there) passes the statement "not recovered only
    below the control's sensitivity" on the bracket's floor state; NOT_SEEN_ABOVE_LIMIT with a threshold on a COMPLETE
    floor and the whole range at or above A_thr fails (it would have been recovered at every phase);
    NOT_SEEN_UNCALIBRATED (no bracket, no expected range, a range reaching amplitudes recovered at some phases only or
    not tested), a limit state not shown by the row's own numbers, and anything else (a state of an older layout
    included) are UNTESTED."""
    st = p.get("state")
    cb = p.get("controls_basis") or [None, None]
    bas = worst(COMPLETE if all(x == "ASSESSED" for x in cb) else REFINEMENT_ONLY, floor)
    val = {k: p.get(k) for k in ("e0", "control", "difference", "combined_sigma", "state", "comparison_state",
                                 "refinement_mode", "level_differences", "known_terms", "missing", "relative_re_shift",
                                 "nearest_control", "abs_d_omega", "control_recovery", "expected_control_amplitude",
                                 "expected_control_amplitude_range", "expected_amplitude_basis", "limit_usable",
                                 "controls_basis", "category", "control_category", "reason")
           if k in p}
    ld = "the comparison, decided on each refinement level of a NON_ASYMPTOTIC ladder, changes with resolution"
    if p.get("control") is not None and p.get("control_category") not in (None, p.get("category")):
        return C(f"{text} (category changed in the control: E0 {p.get('category')}, control "
                 f"{p.get('control_category')}; the identification depends on the experiment: not decisive)", UNT, val,
                 UNQUANTIFIED)
    if st == "UNCHANGED":
        return C(text, PASS, val, bas)
    if st == LEVEL_DEPENDENT:
        return C(f"{text} ({ld}: not decisive)", UNT, val, bas)
    if st in ("CHANGED", "MOVED"):
        cs = st if st == "CHANGED" else p.get("comparison_state")
        mv = "moved beyond the matching window; " if st == "MOVED" else ""
        if cs == "CHANGED" and bas == COMPLETE:
            return C(f"{text} ({mv}changed beyond the combined uncertainty)", FAIL, val, bas)
        why = (f"{mv}found and compared without the controls term" if cs == "UNQUANTIFIED" else
               f"{mv}found against a control floor without the controls term" if cs == "CHANGED" else
               f"{mv}{ld}" if cs == LEVEL_DEPENDENT else
               f"{mv}comparison {cs or 'not recorded'}")
        return C(f"{text} ({why}: not decisive)", UNT, val, bas)
    if st == "UNQUANTIFIED":
        kt = p.get("known_terms") or {}
        if kt.get("state") == "WITHIN" and _known_terms_ruled(p) and "LOST_IN_CONTROL" not in cb:
            return C(text + " (within the known terms; the unknown controls term can only widen it)", PASS, val,
                     worst(REFINEMENT_ONLY, floor))
        if kt.get("state") == LEVEL_DEPENDENT:
            return C(text + " (within the known terms, " + ld + ": not decisive)", UNT, val, UNQUANTIFIED)
        return C(text, UNT, val, UNQUANTIFIED)
    rk = "expected_control_amplitude_range"
    if st == "NOT_SEEN_ABOVE_LIMIT" and _limit_usable(p, "control_recovery") and _limit_shown(p, "control_recovery",
                                                                                              rk, below=False):
        return C(text + " (not recovered although its whole expected amplitude range lies at or above the control's "
                 "A_thr, where an injected pole is recovered at every phase)", FAIL, val, COMPLETE)
    if st == "NOT_SEEN_BELOW_LIMIT" and p.get("limit_usable") is True and _limit_shown(p, "control_recovery", rk,
                                                                                         below=True):
        fb = (p.get("control_recovery") or {}).get("floor_state")
        b = worst(fb, floor)
        return C(text + " (its whole expected control amplitude range lies at or below A_none, where the control "
                 "recovers an injected pole at that frequency at no phase, nor at any smaller tested amplitude: an "
                 "unobserved component, not a changed pole)", PASS if b != UNQUANTIFIED else UNT, val, b)
    if st in ("NOT_SEEN_ABOVE_LIMIT", "NOT_SEEN_BELOW_LIMIT"):
        return C(text + f" ({st}: the limit state is not shown by the row's own bracket and expected range, or the "
                 "bracket is not usable: not decisive)", UNT, val, UNQUANTIFIED)
    if st and st.startswith("NOT_SEEN"):
        return C(text + f" ({st}: no usable recovery limit; an unobserved component: why it is not recovered is not established)",
                 UNT, val, UNQUANTIFIED)
    return C(text, UNT, val, UNQUANTIFIED)


def _qh_support(p: dict) -> tuple:
    """(supported, note) of a long-QH packet as QH-3 reads qhlong's support test (peak >= K_FLOOR x the complete local
    uncertainty, present in every construction, every term quantified).  The local refinement follows the module rule:
    a CONVERGED local ladder enters the uncertainty (ESTIMATE); a NON_ASYMPTOTIC one is tested on each refinement level
    against the other local terms (LEVELS: every level's peak / uncertainty must reach K_FLOOR, else the stored flag is
    not shown by its own numbers); a support test that changes with resolution (LEVEL_DEPENDENT) decides nothing.  A
    packet recorded without a local refinement mode (an older layout) whose local ladder is NON_ASYMPTOTIC was tested
    against a descriptive spread: not used."""
    mode, lst = p.get("local_refinement_mode"), p.get("local_support_state")
    if p.get("supported") is not True:
        return False, (" (the support test, made on each refinement level of a NON_ASYMPTOTIC local ladder, changes "
                       "with resolution: not decisive)" if lst == LEVEL_DEPENDENT else "")
    if "local_refinement_mode" not in p and p.get("local_refinement_state") == "NON_ASYMPTOTIC":
        return False, (" (recorded without a refinement mode against a NON_ASYMPTOTIC local ladder: a descriptive "
                       "spread may have entered the local uncertainty, not decisive)")
    lv = p.get("peak_over_local_uncertainty_levels")
    if lst == LEVEL_DEPENDENT or (mode == LEVELS and not (isinstance(lv, list) and len(lv) == 3 and _finite(*lv)
                                                           and min(lv) >= rules.K_FLOOR)):
        return False, " (the stored support is not shown on every refinement level by its own numbers)"
    # every mode (re-audit ITEM1-F5): the stored flag is read only with the numbers that make it -- the support state,
    # presence in every construction, every local term known (refinement aside on the levels) and, with the
    # refinement estimate in the uncertainty, peak / uncertainty >= K_FLOOR
    terms, snr = p.get("local_uncertainty_at_peak_over_A_ref"), p.get("peak_over_local_uncertainty")
    known = isinstance(terms, dict) and bool(terms) and all(v is not None for k, v in terms.items()
                                                            if not (mode == LEVELS and k == "refinement"))
    if (lst != "SUPPORTED" or p.get("present_in_all_constructions") is not True or not known
            or (mode != LEVELS and not (_finite(snr) and snr >= rules.K_FLOOR))):
        return False, " (the stored support is not shown by its own numbers)"
    return True, (" (on every refinement level, against the other local terms: a NON_ASYMPTOTIC local ladder)"
                  if mode == LEVELS else "")


def _qh_support_clause(p: dict, t_peak) -> dict:
    """QH-3 clause 'packet supported' (``_qh_support``): PASS on a COMPLETE basis, otherwise UNTESTED (UNQUANTIFIED)."""
    ok, note = _qh_support(p)
    return C(f"packet {p.get('index')} (t_peak = {_g(t_peak, 5)} M) supported: peak >= {rules.K_FLOOR:g}x the complete "
             "local uncertainty, present in every construction, every term quantified" + note,
             PASS if ok else UNT, {k: p.get(k) for k in ("supported", "peak_over_local_uncertainty", "reason",
                                                         "local_refinement_mode", "local_support_state",
                                                         "peak_over_local_uncertainty_levels")},
             COMPLETE if ok else UNQUANTIFIED)


def _pm(x: dict, key: str, nd: int) -> str:
    """'value +- u' of a long-QH spacing (key "uncertainty") or ratio (key "relative_uncertainty", written 'rel. +-')
    record (qhlong._spacing / _ratio), descriptive text: ESTIMATE (both ladders CONVERGED), u the total uncertainty;
    LEVELS (a NON_ASYMPTOTIC ladder: its spread is descriptive, never an uncertainty), u the other terms only, with the
    value on each refinement level beside it; '-' for an unknown u (never zero)."""
    rel = key == "relative_uncertainty"
    v, u = _g(x.get("value"), nd), _g(x.get(key), 2)
    if x.get("refinement_mode") == LEVELS:
        lv = x.get("value_levels")
        lvt = "/".join(_g(y, nd) for y in lv) if isinstance(lv, list) else "-"
        return f"{v} (levels {lvt}) " + (f"(rel. +- {u}, other terms)" if rel else f"+- {u} (other terms)")
    return f"{v} (rel. +- {u})" if rel else f"{v} +- {u}"


def _exp_text(tag: str, row: dict) -> str:
    """The experiment of a control row in words, from its validated experiment dict."""
    from eco_signatures.controls import EXPERIMENT_CHANGES
    exp = row.get("experiment") or {}
    names = {"sigma": "source width sigma", "observer_global_rstar": "observer r*", "source_global_rstar": "source r*"}
    parts = [f"{names.get(k, k)} = {_g(exp.get(k))} M" for k in EXPERIMENT_CHANGES.get(tag, {})]
    sh = row.get("retarded_shift_M")
    return f"{tag} ({', '.join(parts) or 'unrecorded'}" + (f"; compared at retarded time t - {sh:g} M)" if sh else ")")


def targeted_claims(sig: dict, targeted: dict = None, stale: dict = None, hashes: dict = None) -> list:
    """Claims from the targeted additions (not version 1): width/observer controls, unlisted poles, long QH
    record.  Each carries "targeted_addition": true and names its inputs: the accepted E0 entries (kind
    library_entry), the derived targeted JSON (sha256, kind derived), the raw runs it rests on (kind raw_run) and,
    for UNL-1, the library pole solver (kind library_code).  A stale or missing targeted result makes the claim
    UNTESTED with the reasons; a cited E0 entry missing from signatures.json gives an UNTESTED clause, one that is not accepted a
    FAIL."""
    out = []
    stale, hashes, targeted = stale or {}, hashes or {}, targeted or {}
    TA = "targeted addition, not version 1: recomputed with the library's own production code"

    def add(cid, title, statement, kind, entries, calc, numbers, clauses, caveats, extra_inputs=None, scope=None):
        cl, rows = list(clauses), []
        for e in entries:
            s = sig["entries"].get(e)
            if s is None:
                cl.append(C(f"cited E0 entry {e} present in signatures.json", UNT, e, UNQUANTIFIED))
            elif not s["usable_for_claims"]:
                cl.append(C(f"every cited E0 entry is accepted ({e} is not)", FAIL, e, COMPLETE))
            else:
                rows.append(s)
        out.append(_claim(cid, title, statement, kind, cl, _inputs(rows) + (extra_inputs or []), calc, numbers, caveats,
                          scope or SCOPE.replace("E0 only", "E0 points re-run for the stated experiments"),
                          targeted_addition=True))

    def untested(cid, title, name, missing):
        why = (f"{dict(TARGETED)[name]} is stale: " + "; ".join(stale[name])) if stale.get(name) else missing
        out.append({"id": cid, "title": title, "statement": f"Not tested: {why}.", "kind": "UNTESTED",
                    "status": "UNTESTED", "targeted_addition": True, "evidence_basis": "-",
                    "clauses": [C(why, UNT, None, UNQUANTIFIED)], "failed_or_untested": [why], "inputs": [],
                    "calculation": "-", "numbers": {}, "scope": SCOPE, "caveats": ""})

    # ---------------- CTL-1
    ctl = targeted.get("controls")
    title = "B0 points: object poles and classes do not change with source width or observer position"
    if ctl is None:
        untested("CTL-1", title, "controls", "no width or observer variant waveforms (results/controls.json not found)")
    else:
        from eco_signatures.controls import B0, BENIGN_WARNING, EXPERIMENTS
        rows = ctl.get("rows") or {}
        want = {f"{m}@{t}" for m in B0 for t in EXPERIMENTS}
        cl = [C("rows = B0 points x {" + ", ".join(EXPERIMENTS) + "}", PASS if set(rows) == want else UNT,
                sorted(rows), COMPLETE)]
        nums, exps, new_obj, unseen, ldp, decided = {}, {}, [], [], [], []
        for key, row in sorted(rows.items()):
            model, _, tag = key.partition("@")
            exps.setdefault(tag, _exp_text(tag, row))
            s0 = sig["entries"].get(B0.get(model) or "")
            if s0 is None:
                cl.append(C(f"{key}: B0 entry {B0.get(model)} present in signatures.json", UNT, B0.get(model), UNQUANTIFIED))
                continue
            e0c, cc = (s0.get("class") or {}).get("label"), row.get("class_control")
            fl_c = (row.get("control_floor_L") or {}).get("state")
            bas = worst(_wstate(s0, "L"), fl_c)
            text = f"{key}: class unchanged (control {cc} vs current E0 {e0c})"
            if "INCONCLUSIVE" in (e0c, cc) or cc is None or e0c is None:
                cl.append(C(text + " (an INCONCLUSIVE or missing class compares nothing)", UNT, [e0c, cc], UNQUANTIFIED))
            elif row.get("class_e0") not in (None, e0c):
                cl.append(C(text + f" (the file's E0 class {row.get('class_e0')} is not the current one)", UNT,
                            [e0c, row.get("class_e0"), cc], UNQUANTIFIED))
            else:
                cl.append(C(text, PASS if cc == e0c else FAIL, [e0c, cc], bas))
            flips = row.get("flips_on_incomplete_floor")
            if flips is None:
                cl.append(C(f"{key}: window and warning states of E0 and control compared", UNT, None, UNQUANTIFIED))
            elif flips:
                cl.append(C(f"{key}: no resolved flag or warning changes while a floor lacks the controls term", UNT,
                            flips, REFINEMENT_ONLY))
            poles, new = row.get("poles") or [], row.get("new_in_control") or []
            und = ([["e0", p.get("e0")] for p in poles if p.get("category") == "bh_likeness_undecided"] +
                   [["control", p.get("control")] for p in poles if p.get("control") is not None
                    and p.get("control_category") == "bh_likeness_undecided"] +
                   [["control", q.get("control")] for q in new if q.get("category") == "bh_likeness_undecided"])
            if model in ("GS", "WH"):
                ob = [p for p in poles if p.get("category") == "object_pole"]
                if not ob:
                    cl.append(C(f"{key}: E0 object poles present", UNT, None, UNQUANTIFIED))
                if und:
                    # an E0 or control component that may be an object pole on some refinement levels: the object
                    # poles of this row are not all identified, so their comparison is incomplete
                    cl.append(C(f"{key}: every oscillatory late component is identified as the subtracted "
                                "Schwarzschild mode or not (a component's BH-likeness is not decided, LEVEL_DEPENDENT "
                                "or UNQUANTIFIED: it may be an object pole, so the object-pole comparison is "
                                "incomplete)", UNT, und,
                                UNQUANTIFIED))
                for p in ob:
                    w = p["e0"]
                    if LEVEL_DEPENDENT in (p.get("state"), p.get("comparison_state"),
                                           (p.get("known_terms") or {}).get("state")):
                        ldp.append(f"{key} {w[0]:.4f}{w[1]:+.4f}i")
                    if p.get("control") is not None and (p.get("state") in ("UNCHANGED", "CHANGED") or (
                            p.get("state") == "MOVED" and p.get("comparison_state") in ("UNCHANGED", "CHANGED"))):
                        decided.append(p)
                    if (p.get("state") or "").startswith("NOT_SEEN"):
                        unseen.append([key, w, p.get("state"),
                                       p.get("state") == "NOT_SEEN_BELOW_LIMIT" and p.get("limit_usable") is True
                                       and _limit_shown(p, "control_recovery", "expected_control_amplitude_range", True)])
                        cl.append(_ctl_pole_clause(f"{key}: E0 object pole {w[0]:.5f}{w[1]:+.5f}i, not recovered in the "
                                                   "control, lies below the control's sensitivity", p, fl_c))
                    else:
                        cl.append(_ctl_pole_clause(f"{key}: object pole {w[0]:.5f}{w[1]:+.5f}i unchanged within "
                                                   f"{rules.K_SIG:g} sigma (Re and Im)", p, fl_c))
                # an E0 component of another category matched to a control object pole: the object-pole set of the
                # control is not that of E0, and which one holds is not decided (the reverse case is in _ctl_pole_clause)
                for p in poles:
                    if p.get("category") != "object_pole" and p.get("control_category") == "object_pole":
                        w = p.get("e0") or [math.nan, math.nan]
                        cl.append(C(f"{key}: E0 {p.get('category')} {w[0]:.5f}{w[1]:+.5f}i is not an object pole in "
                                    "the control (category changed in the control: the identification depends on the "
                                    "experiment: not decisive)", UNT,
                                    {k: p.get(k) for k in ("e0", "control", "category", "control_category", "state")},
                                    UNQUANTIFIED))
                for q in new:          # one clause per new object pole of the control
                    if q.get("category") != "object_pole":
                        continue
                    w, rec = q.get("control") or [math.nan, math.nan], q.get("e0_recovery") or {}
                    new_obj.append([key, w, q.get("state")])
                    text = (f"{key}: no new object pole in the control that E0 would have recovered "
                            f"({w[0]:.5f}{w[1]:+.5f}i is new)")
                    val = {k: q.get(k) for k in ("control", "amplitude", "state", "expected_e0_amplitude",
                                                 "expected_e0_amplitude_range", "expected_amplitude_basis",
                                                 "e0_recovery", "excitation_ratio", "limit_usable", "nearest_e0",
                                                 "reason")}
                    rk = "expected_e0_amplitude_range"
                    if q.get("state") == "NEW_ABOVE_E0_LIMIT" and _limit_usable(q, "e0_recovery") and _limit_shown(
                            q, "e0_recovery", rk, below=False):
                        # the new component is a positive finding of the control: decisive only against a COMPLETE
                        # control floor (as for the BS components below), the E0 threshold's own floor being COMPLETE
                        cl.append(C(text, FAIL, val, COMPLETE) if worst(fl_c) == COMPLETE else
                                  C(text + " (found in the control against a floor without the controls term: not "
                                    "decisive)", UNT, val, worst(fl_c)))
                    elif q.get("state") == "NEW_BELOW_E0_LIMIT" and q.get("limit_usable") is True and _limit_shown(
                            q, "e0_recovery", rk, below=True):
                        # its whole expected E0 amplitude range lies at or below E0's A_none (no phase recovered there
                        # nor at any smaller tested amplitude; on an incomplete floor recovery is only too easy): E0
                        # would not be expected to recover it, so it is an unobserved component of E0, not a changed pole
                        b = worst((q.get("e0_recovery") or {}).get("floor_state"), fl_c)
                        cl.append(C(text + " (its whole expected E0 amplitude range lies at or below A_none, where E0 "
                                    "recovers an injected pole at that frequency at no phase, nor at any smaller tested "
                                    "amplitude: unobserved in E0, not a changed pole)", PASS if b != UNQUANTIFIED else UNT,
                                    val, b))
                    elif q.get("state") in ("NEW_ABOVE_E0_LIMIT", "NEW_BELOW_E0_LIMIT"):
                        cl.append(C(text + f" ({q.get('state')}: the limit state is not shown by the row's own bracket "
                                    "and expected range, or the bracket is not usable: not decisive)", UNT, val,
                                    UNQUANTIFIED))
                    else:
                        cl.append(C(text + f" ({q.get('state')}: no usable E0 recovery limit: "
                                    f"{q.get('reason') or 'not calibrated'})", UNT, val, UNQUANTIFIED))
            if model == "BS":
                bsr = row.get("bs") or {}
                f0, ds = list(bsr.get("f_0") or []), list(bsr.get("deficit_state") or [])
                text = (f"{key}: late residual still BH-ringdown removal (BH_DEFICIT_L CONFIRMED in E0 and control: "
                        f"zero-lag BH fraction f_0 >= {rules.DEFICIT_F0:g} on every level and beyond {rules.K_SIG:g} "
                        "sigma)")
                val = {"f_0": f0, "deficit_state": ds}
                # decided by the state warnings_.bh_deficit graded with the uncertainty of f_0 (the raw f_0 is the
                # value only; its uncertainty is never taken as zero), as classify's STELLAR row reads it: CONFIRMED on
                # both sides passes; NOT_RAISED or CLEARED on either side fails (a negative finding, kept when a floor
                # is raised: controls.BENIGN_WARNING); RAISED, NOT_RUN (e.g. a deficit met only against the control's
                # floor without the controls term) or a missing state is UNTESTED
                sts = f"deficit states E0 {ds[0]}, control {ds[1]}; f_0 {_fmt(f0)}" if len(ds) == 2 else ""
                if len(ds) != 2:
                    cl.append(C(text + " (deficit states not recorded for E0 and control)", UNT, val, UNQUANTIFIED))
                elif any(x in BENIGN_WARNING for x in ds):
                    cl.append(C(f"{text} ({sts}: no resolved BH-ringdown removal where NOT_RAISED or CLEARED)", FAIL, val,
                                bas))
                elif ds == ["CONFIRMED", "CONFIRMED"]:
                    ok = len(f0) == 2 and _finite(*f0) and min(f0) >= rules.DEFICIT_F0
                    cl.append(C(text, PASS, val, bas) if ok else
                              C(f"{text} ({sts}: the stored f_0 does not show the confirmed deficit)", UNT, val,
                                UNQUANTIFIED))
                else:
                    cl.append(C(f"{text} ({sts}: not decided; RAISED: f_0 not on one side of {rules.DEFICIT_F0:g} "
                                f"beyond {rules.K_SIG:g} sigma, NOT_RUN: no graded follow-up on that floor)", UNT, val,
                                bas))
                # the BS has no pole of its own: its recovered late components are the subtracted Schwarzschild mode
                # (compared, but a property of the reference), tail approximants, or another component
                found_bh = (any(p.get("category") == "subtracted_bh_mode" and p.get("control") is not None for p in poles)
                            or any(q.get("category") == "subtracted_bh_mode" for q in new))
                other = ([p.get("control") for p in poles if p.get("control") is not None
                          and p.get("control_category") in ("object_pole", "other_component")] +
                         [q.get("control") for q in new if q.get("category") in ("object_pole", "other_component")])
                und_c = [w for side, w in und if side == "control"]     # the control's undecided components
                flc = worst(fl_c)      # another component is a positive finding, none a negative one
                text = (f"{key}: the only oscillatory late component recovered in the control is the subtracted "
                        "Schwarzschild mode")
                if other:
                    cl.append(C(text, FAIL, other, flc) if flc == COMPLETE else
                              C(text + " (another component found against a floor without the controls term)", UNT,
                                other, flc))
                elif und_c:
                    cl.append(C(text + " (a component whose BH-likeness is not decided, LEVEL_DEPENDENT or "
                                "UNQUANTIFIED: neither the subtracted mode nor another component, not decisive)", UNT,
                                und_c, UNQUANTIFIED))
                elif not found_bh:
                    cl.append(C(text + " (the subtracted mode itself is not recovered in the control)", UNT, None,
                                UNQUANTIFIED))
                else:
                    cl.append(C(text, PASS if flc != UNQUANTIFIED else UNT, other, flc))
            same = lambda p: p.get("control") is None or p.get("control_category") in (None, p.get("category"))
            cat = lambda c_: [[p.get("e0"), p.get("control"), p.get("state")] for p in poles
                              if p.get("category") == c_ and same(p)]
            nums[key] = {"experiment": row.get("experiment"), "retarded_shift_M": row.get("retarded_shift_M"),
                         "class": [e0c, row.get("class_control")],
                         "object_poles": cat("object_pole"), "subtracted_bh_mode (reference property)":
                         cat("subtracted_bh_mode"), "tail_approximants": cat("tail_approximant"),
                         "other_components": cat("other_component"),
                         "bh_likeness_undecided": cat("bh_likeness_undecided"),
                         "category_changed": [[p.get("e0"), p.get("control"), p.get("category"),
                                               p.get("control_category"), p.get("state")] for p in poles if not same(p)],
                         "new_in_control": [[q.get("control"), q.get("category"), q.get("state")] for q in new],
                         "amplitude_ratios (descriptive)": row.get("amplitude_ratios") or
                         {"A_res_L": row.get("A_res_L_ratio"), "A_res_PR": row.get("A_res_PR_ratio")},
                         "onset_shift (descriptive)": row.get("onset_1e-3_shift"),
                         "qh_first_packet (descriptive)": row.get("qh_first_packet"), "bs": row.get("bs"),
                         "flips_on_incomplete_floor": row.get("flips_on_incomplete_floor"),
                         "not_comparable": row.get("not_comparable"),
                         "extraction_window_ends": _window_ends(row)}
        b0 = [f"{s['label']}" for s in (sig["entries"].get(B0[m]) for m in B0) if s is not None]
        nbr = sum(u[3] for u in unseen)
        newtxt = ", ".join(f"{k} {w[0]:.4f}{w[1]:+.4f}i ({st})" for k, w, st in new_obj) or "none"
        # which control floors carry the controls term (the experiments' own systematic controls, numerics.load_controls)
        fl_rows = {k: (r.get("control_floor_L") or {}).get("state") for k, r in sorted(rows.items())}
        partial = sorted(k for k, v in fl_rows.items() if v != COMPLETE)
        why_ctl = sorted({((rows[k].get("control_floor_L") or {}).get("controls") or {}).get("state") or "not recorded"
                          for k in partial})
        # why each control extraction's fit window ends (re-audit I4-F5): a window cut where the floor becomes
        # unknown (FLOOR_UNKNOWN_SAMPLE) is reported as such, apart from HARD_END and BELOW_THRESHOLD
        ends = {k: _window_ends(r) for k, r in sorted(rows.items())}
        cut = [f"{k} {x}" for k, e in ends.items() for x, why in (e or {}).items() if why == "FLOOR_UNKNOWN_SAMPLE"]
        unrec = sorted(k for k, e in ends.items() if e is None)
        ends_txt = ("; control extractions whose fit window ends where the floor becomes unknown (FLOOR_UNKNOWN_SAMPLE: "
                    f"an unknown floor, not a signal threshold): {', '.join(cut) or 'none'}"
                    + (f" (window ends not recorded for {', '.join(unrec)})" if unrec else ""))
        floors_txt = ("every control record carries its own systematic controls (COMPLETE L floors): the comparisons "
                      "are graded on complete floors" if not partial else
                      f"control records without a complete floor ({', '.join(partial)}; controls term "
                      f"{', '.join(why_ctl)}) have refinement + interpolation floors only (REFINEMENT_ONLY): a "
                      "comparison passes there only within its known terms, a component found only in such a control "
                      "(a changed, moved or new pole, another BS component) decides nothing, a positive warning outcome "
                      "(a confirmed BH deficit) is not graded there, and a window or warning that changes on such a "
                      "floor is not used")
        add("CTL-1", title,
            f"For {'; '.join(exps[t] for t in sorted(exps)) or 'no experiment'}, at the B0 points only "
            f"({', '.join(b0) or '-'}): every E0 object pole of GS and WH is either recovered in each control and "
            f"agrees with its E0 value within {rules.K_SIG:g}x the combined uncertainty in Re and in Im"
            f"{_levels_note(decided)}, or is not recovered there while its whole expected control amplitude range (E0 "
            "amplitude x the excitation ratios of the two matched object poles adjacent to it in Re(omega^2)) lies at or "
            "below the amplitude at and below which the control recovers an injected pole at that frequency at no "
            "tested phase (an unobserved component, not a changed pole); no matched component changes category; no "
            "control shows a new object pole that the E0 analysis would have recovered, an unmatched control component "
            "being decided only when its whole expected E0 amplitude range lies at or above E0's all-phase threshold "
            "or at or below E0's no-phase amplitude (new object components in the controls: "
            f"{newtxt}); every class equals the current E0 "
            "class; the BS late residual remains the removed BH ringdown (BH_DEFICIT_L CONFIRMED in E0 and control: "
            f"f_0 >= {rules.DEFICIT_F0:g} beyond {rules.K_SIG:g} sigma), the only oscillatory late component recovered "
            "in the control being the subtracted Schwarzschild mode (a property of the reference, not a BS pole)."
            + (f"  E0 object poles not recovered in a control: {len(unseen)} ({nbr} with the whole expected amplitude "
               "range at or below the control's no-phase amplitude A_none, i.e. consistent with presence below the "
               "method's sensitivity)." if unseen else "")
            + (f"  Object-pole comparisons that change with resolution (LEVEL_DEPENDENT, not decisive): {len(ldp)} "
               f"({', '.join(ldp)})." if ldp else ""),
            "ESTABLISHED", [B0[m] for m in B0], "controls.load_control, controls.compare", nums, cl,
            TA + "; B0 points and these experiments only (no statement for other points or sources); "
                 + floors_txt + ends_txt + "; a NON_ASYMPTOTIC ladder has no uncertainty (its level spread is descriptive): a "
                 "comparison with one is made on each of the three refinement levels with the other terms alone, one that "
                 "changes with resolution (LEVEL_DEPENDENT) decides nothing, and a comparison within the known terms "
                 "counts only when it was decided that way; a pole not recovered in a control is an unobserved "
                 "component, not a changed pole, "
                 "and the expected amplitude of an unmatched pole assumes that its excitation changes within the range "
                 "measured on the matched object poles; object poles, the subtracted BH mode, tail approximants and "
                 "other components are kept apart; amplitude ratios, onset shifts and QH first-packet shifts are "
                 "listed as descriptive numbers (properties of the injected pulse, not part of the claim)",
            extra_inputs=_derived("controls", hashes.get("controls")) + _raw(_control_run_files(ctl)))

    # ---------------- UNL-1
    unl = targeted.get("unlisted")
    title = "The unlisted stable late components are poles"
    if unl is None:
        untested("UNL-1", title, "unlisted", "results/unlisted_poles.json not found")
    else:
        from eco_signatures.rootcheck import MODES_PY
        current = sorted((e, tuple(c["omega"])) for e, s in sig["entries"].items() if s["model"] in ("GS", "WH")
                         for c in (s.get("ringing") or {}).get("stable_components", []) if c.get("unlisted"))
        rows = unl.get("rows") or []
        have = sorted((r.get("entry_id"), tuple(r.get("component") or ())) for r in rows)
        cl = [C("rows = the unlisted components of the current analysis", PASS if have == current else UNT,
                {"current": current, "file": have}, COMPLETE)]
        used, states = [], Counter()
        for r in rows:
            s = sig["entries"].get(r.get("entry_id"))
            w = r.get("component") or [math.nan, math.nan]
            lab = f"{r.get('entry_id')} {w[0]:.5f}{w[1]:+.5f}i"
            if s is None:
                cl.append(C(f"{lab}: entry present in signatures.json", UNT, r.get("entry_id"), UNQUANTIFIED))
                continue
            if r.get("supports_claims") is not s["usable_for_claims"]:
                cl.append(C(f"{lab}: the row's supports_claims agrees with the current analysis", UNT,
                            [r.get("supports_claims"), s["usable_for_claims"]], UNQUANTIFIED))
            if not s["usable_for_claims"]:       # decided by the current analysis, not by the row's own flag
                continue
            used.append(r)
            rs = r.get("state")
            states[rs or "missing"] += 1
            # CONFIRMED_POLE passes on its own basis (COMPLETE, or REFINEMENT_ONLY: agreement within refinement +
            # method); ROOT_NEARBY_TENSION fails on a COMPLETE basis only (a tension within incomplete terms may not
            # survive the missing one); NOT_CONFIRMED (a failed search, not a proof that no root exists),
            # ROOT_FOUND_COMPARISON_UNQUANTIFIED, ROOT_FOUND_LEVEL_DEPENDENT (a NON_ASYMPTOTIC component ladder: the
            # comparison, made on each refinement level, changes with resolution), AMBIGUOUS_FAMILY or a missing state
            # are UNTESTED.  A decided row recorded without a refinement mode (an older layout) whose component has a
            # ladder that is not CONVERGED may rest on a descriptive spread used as an uncertainty: UNTESTED
            st = {"CONFIRMED_POLE": PASS, "ROOT_NEARBY_TENSION": FAIL}.get(rs, UNT)
            weak = st == FAIL and worst(r.get("basis")) != COMPLETE
            comp_ = _find_comp(s, r.get("component"))
            legacy = (st != UNT and None in _modes(r.get("refinement_mode")) and comp_ is not None
                      and any((comp_.get(p) or {}).get("state") != "CONVERGED" for p in ("re", "im")))
            st = UNT if (weak or legacy) else st
            note = ("; tension within incomplete terms: not decisive)" if weak else
                    "; decided without a refinement mode while a component ladder is not CONVERGED: a descriptive level "
                    "spread may have entered as an uncertainty, not decisive)" if legacy else
                    "; the comparison, made on each refinement level of a NON_ASYMPTOTIC ladder, changes with "
                    "resolution: not decisive)" if rs == "ROOT_FOUND_LEVEL_DEPENDENT" else ")")
            cl.append(C(f"{lab}: a root of the library's pole condition within {rules.K_SIG:g} sigma of the component "
                        f"({rs}" + note, st,
                        {k: r.get(k) for k in ("state", "basis", "family", "root", "root_evidence", "difference",
                                               "component_sigma", "root_sigma_num", "refinement_mode",
                                               "level_differences", "known_terms_state", "missing", "reason",
                                               "other_family_roots")},
                        worst(r.get("basis")) if st != UNT else UNQUANTIFIED))
        if not used:
            cl.append(C("at least one unlisted component of an accepted entry", UNT, 0, UNQUANTIFIED))
        cf = unl.get("computed_from") or {}
        add("UNL-1", title,
            f"Each of the {len(used)} stable late components of accepted GS/WH entries that are missing from the "
            "library's verified lists is a root of the library's exact pole condition (its solver seeded from the "
            "time-domain value, VERIFIED_BY_VARIATION) and equals the time-domain component within "
            f"{rules.K_SIG:g}x the combined uncertainty in Re and in Im (root-check states: "
            f"{', '.join(f'{k} {n}' for k, n in sorted(states.items())) or '-'})"
            f"{_levels_note([r for r in used if r.get('state') in ('CONFIRMED_POLE', 'ROOT_NEARBY_TENSION')])}.",
            "INTERNAL_CONSISTENCY", sorted({r["entry_id"] for r in used}),
            "rootcheck.check_component (eco_library.modes read-only)",
            {f"{r.get('entry_id')} {(r.get('component') or [math.nan])[0]:.4f}": {
                k: r.get(k) for k in ("state", "basis", "family", "root", "root_sigma_num", "difference", "quality",
                                      "refinement_mode", "other_family_roots")}
             for r in rows},
            cl, TA + "; these roots extend the non-exhaustive lists; a NON_ASYMPTOTIC component ladder has no "
                     "uncertainty (its level spread is descriptive): its comparison with the root is made on each of the "
                     "three refinement levels with the other terms, and one that changes with resolution "
                     "(ROOT_FOUND_LEVEL_DEPENDENT) decides nothing; NOT_CONFIRMED is a failed search (the solver "
                     "seeded at the component converges in no family), not a proof that no root exists; a parity whose "
                     "solver converges to a root beyond the complete uncertainty found another pole of that parity "
                     "(other_family_roots), not a root at the component; a "
                     "CONFIRMED_POLE with basis REFINEMENT_ONLY agrees within refinement + method terms (the "
                     "component's controls term was not assessed); the solver and the time-domain extraction solve the "
                     "same frozen equations (internal consistency)",
            extra_inputs=_derived("unlisted", hashes.get("unlisted")) +
            [{"file": _rel(MODES_PY), "sha256": cf.get("modes_sha256"), "kind": "library_code",
              "hash": paths.SOURCE_HASH}],
            scope=SCOPE)

    # ---------------- QH-3
    lng = targeted.get("qh_long")
    rec = (lng or {}).get("record") or {}
    st_, prm = rec.get("settings") or {}, rec.get("params") or {}
    title = (f"QH E_Pl M = {_g(prm.get('EplM'))} recorded to {_g(st_.get('t_end'))} M: packets supported by the "
             "complete uncertainty" if rec else "Long QH record: packets supported by the complete uncertainty")
    pk = (lng or {}).get("packets") or []
    if lng is None:
        untested("QH-3", title, "qh_long", "results/qh_long_packets.json not found")
    elif not pk:
        untested("QH-3", title, "qh_long", "no packet found in the long record")
    else:
        ins = lng.get("inputs") or {}
        probs = _input_problems(ins)
        cl = [C("record identity: every recorded input exists and re-hashes to its recorded sha256", UNT if probs else PASS,
                probs or len(ins), COMPLETE)]
        sup = [p for p in pk if _qh_support(p)[0]]
        first_index = pk[0].get("index")
        fp_st = {}
        tpk = lambda p: ((p.get("observables") or {}).get("t_peak") or {}).get("value")
        for p in pk:
            cl.append(_qh_support_clause(p, tpk(p)))
            if cl[-1]["status"] != PASS or p.get("index") == first_index:
                continue
            fp = p.get("forward_prediction")
            text = (f"packet {p.get('index')}: forward prediction from the earlier record alone (max|c - prediction| "
                    f"<= {rules.LOOP_IDENTITY_MAX:g} max|c| in its window on every level)")
            if not fp:
                cl.append(C(text, UNT, None, UNQUANTIFIED))
                continue
            # the mismatch is tested on the three levels with its sensitivity to the construction controls, start
            # variants, independent solver and interpolation (qhlong max_mismatch_controls) and its comparison-window
            # edge term (max_mismatch_method): decided as QH-2 is (_fp_clause)
            cl.append(_fp_clause(text, fp, {k: fp.get(k) for k in (
                "uses_data_before_M", "comparison_window_M", "max_mismatch_levels", "max_mismatch_controls",
                "max_mismatch_terms", "max_mismatch_method", "max_mismatch_method_levels", "identity_part",
                "post_cut_part", "dt", "uncertainty_dt", "amplitude_ratio", "status", "basis")}))
            fp_st[f"packet {p.get('index')}"] = cl[-1]["status"]
        if len(sup) < 2:
            cl.append(C("at least two supported packets (a recurrence needs two)", UNT, len(sup), COMPLETE))
        # spacings and ratios between consecutive packets that are both supported
        idx = {p.get("index") for p in sup}
        pairs = [p for p in sup if p.get("index") != first_index and isinstance(p.get("index"), int)
                 and p["index"] - 1 in idx]
        sp = [(p.get("spacing_t_peak") or {}) for p in pairs]
        rt = [(p.get("amplitude_ratio_to_previous") or {}) for p in pairs]
        trunc = lambda x: " (truncated window)" if x.get("truncated_window") else ""
        ad = lng.get("aliasing_demonstration") or {}
        open_ = [f"{c['clause'].split(' (')[0]} ({c['status']})" for c in cl if c["status"] != PASS]
        ends = rec.get("endpoints") or {}
        srch = ends.get("packet_search_M") or [None, None]
        add("QH-3", title,
            f"Recorded to {_g(st_.get('t_end'))} M (x_R = {_g(st_.get('scattering_x_right'))}; packets searched from "
            f"{_g(srch[0])} to {_g(srch[1])} M, the record's last {_g(ends.get('record_edge_M'))} M being its edge "
            f"zone), the E_Pl M = {_g(prm.get('EplM'))} correction has "
            f"{len(pk)} envelope packets, of which {len(sup)} ({', '.join(str(p.get('index')) for p in sup) or 'none'}) "
            "are supported by the complete assessed local uncertainty at the packet peak (refinement, or each level "
            "against the other terms where the local ladder is NON_ASYMPTOTIC; construction controls; start condition; "
            "the independent time-domain solver at its finest step; interpolation; the pre-onset non-causal floor of "
            "the frequency-domain construction; each packet in its own window): peak times "
            f"{', '.join(_g(tpk(p), 5) for p in sup) or '-'} M; spacings between consecutive supported packets "
            f"{', '.join(_pm(x, 'uncertainty', 4) + trunc(x) for x in sp) or '-'} M; amplitude ratios "
            f"{', '.join(_pm(x, 'relative_uncertainty', 3) + trunc(x) for x in rt) or '-'}"
            + ("" if not any(x.get("refinement_mode") == LEVELS for x in sp + rt) else
               " (where a ladder is NON_ASYMPTOTIC its level spread is descriptive: the value on each refinement level "
               "is listed and +- holds the other terms only)") + "."
            + (("  Later supported packets: " + (_fp_sentence(
                fp_st, "the packet", "from the earlier record alone (max|c - prediction| + its control sensitivity + "
                f"its comparison-window edge term <= {rules.LOOP_IDENTITY_MAX:g} max|c| in its window on every level)")
                or "no forward prediction recorded")
                + "; the identity c = c_1 + L*c is reported separately as a construction identity, not as a "
                "prediction.") if len(sup) >= 2 else ""),
            "INTERNAL_CONSISTENCY",
            [e for e, s in sig["entries"].items() if s["model"] == "QH" and s.get("params", {}).get("EplM") == prm.get("EplM")]
            or [f"qh-EplM-{_g(prm.get('EplM'))}-E0"],
            "scripts/qh_long_record.py, scripts/qh_long_controls.py, qhlong.analyse",
            {"packets": [{k: p.get(k) for k in ("index", "window", "supported", "reason", "peak_over_local_uncertainty",
                                                "local_refinement_mode", "local_support_state",
                                                "amplitude_over_A_ref", "amplitude_uncertainty_over_A_ref",
                                                "amplitude_refinement_mode", "amplitude_ratio_to_previous",
                                                "spacing_t_peak", "forward_prediction")}
                         | {"t_peak": tpk(p), "construction_identity (descriptive)": p.get("identity_check")} for p in pk],
             "n_packets_found": len(pk), "supported": [p.get("index") for p in sup],
             "record": {"settings": st_, "levels_dx": rec.get("levels_dx"), "endpoints": rec.get("endpoints")},
             "aliasing_demonstration (descriptive)": {k: ad.get(k) for k in ("state", "file", "sha256", "x_R",
                                                                             "max_deviation_over_A_ref", "summary")},
             "x_R artefact controls (descriptive)": {
                 k: {kk: v.get(kk) for kk in ("state", "file", "sha256", "x_R", "level", "predicted_copies_of_packet_1",
                                              "maxima_of_the_difference")}
                 for k, v in (lng.get("artefact_controls") or {}).items() if isinstance(v, dict)}},
            cl, TA + f"; only E_Pl M = {_g(prm.get('EplM'))}, gamma = {_g(prm.get('gamma'))}, source E0; the forward "
                     "prediction and the construction identity are internal consistency of the prescription's "
                     "construction, and the independent causal solver shares the prescription; the forward-prediction "
                     "mismatch is tested on the three levels with its sensitivity to the construction controls, start "
                     "variants, independent solver and interpolation (a record without that sensitivity passes at best "
                     "on a REFINEMENT_ONLY basis); the peak-time shift and amplitude ratio of a prediction are "
                     "descriptive (their refinement modes are labelled; a NON_ASYMPTOTIC spread in their uncertainty "
                     "decides nothing); a NON_ASYMPTOTIC ladder has no uncertainty (its level spread is descriptive): "
                     "the support test then runs on each refinement level against the other local terms (one that "
                     "changes with resolution decides nothing), and a spacing or ratio from such a ladder is listed "
                     "on each level with the other terms only; the "
                     "default-grid record (aliasing demonstration) and the x_R = 200/300 artefact controls (which "
                     "locate the start-plane copies inside the record) are descriptive only and enter no budget; the "
                     "E0 waveform classes are not applied to this targeted record: QH-3 decides packet support and "
                     "loop recurrence (the forward predictions) clause by clause"
                     + (f", and the criteria it leaves open are {'; '.join(open_)}" if open_ else "")
                     + "; it is a statement about this one record and establishes nothing about other E_Pl M, gamma "
                     "or sources (no family-wide statement); the QH implementation computes no mode spectrum (it has "
                     "no validated complex-frequency continuation of its reflectivity)",
            extra_inputs=_derived("qh_long", hashes.get("qh_long")) + _raw(ins),
            scope=f"E_Pl M = {_g(prm.get('EplM'))}, gamma = {_g(prm.get('gamma'))}, E0 source and observer, record to "
                  f"{_g(st_.get('t_end'))} M")
    return out


# ------------------------------------------------------------------------------------------------ build
def _load(name):
    p = RESULTS / name
    return (json.loads(p.read_text(encoding="utf8")), _sha(p)) if p.exists() else (None, None)


def _input_problems(files: dict) -> list:
    """Recorded inputs {path relative to the repository: sha256}: each must exist and re-hash to its value.  An
    empty record, a missing hash or a missing file is a problem (stale), never consistent."""
    if not files:
        return ["no input file hashes recorded"]
    out = []
    for f, h in sorted(files.items()):
        p = paths.REPO_ROOT / f
        if not h:
            out.append(f"{f}: no sha256 recorded")
        elif not p.is_file():
            out.append(f"{f}: recorded input missing")
        elif _sha(p) != h:
            out.append(f"{f}: changed since it was recorded")
    return out


def _control_run_records(ctl: dict) -> list:
    """[(path, sha256)] of the raw control runs recorded in controls.json: each run's plan.json and every archive
    named in its archives block or in archives_sha256, and the control-only archives behind the record's own controls
    term (controls_provenance: its plan and every archive it read; re-audit I5-1).  An archive recorded without its file
    name, a run without archives, or a run without its controls provenance gives an entry that cannot exist, hence a
    stale input."""
    from eco_signatures.controls import EXPERIMENTS
    out = []
    for key, r in sorted((ctl.get("runs") or {}).items()):
        tag = key.split("@")[-1]
        root = _rel(paths.EXTRA_RUNS / EXPERIMENTS.get(tag, f"<unknown experiment {tag}>"))
        out.append((f"{root}/plan.json", r.get("plan_sha256")))
        arcs, hs = r.get("archives") or {}, r.get("archives_sha256") or {}
        for lb in sorted(set(arcs) | set(hs)):
            a = arcs.get(lb) or {}
            out.append((f"{root}/{a.get('archive') or '<archive of ' + lb + ' in ' + key + ' not recorded>'}",
                        a.get("sha256") if lb in arcs else hs[lb]))
        if not arcs and not hs:
            out.append((f"{root}/<no archives recorded for {key}>", None))
        cp = r.get("controls_provenance")
        if not isinstance(cp, dict):
            out.append((f"{root}/<controls provenance of {key} not recorded>", None))
        elif cp.get("root") or cp.get("archives"):
            out += _controls_archive_records(cp, key)
    return out


def _controls_archive_records(cp: dict, key: str) -> list:
    """[(path, sha256)] of a controls provenance block (numerics.load_controls): its root's plan.json and every
    archive it read (archive_files gives each file; one recorded without its file cannot exist, hence stale)."""
    root = cp.get("root") or f"<controls root of {key} not recorded>"
    files = cp.get("archive_files") or {}
    out = [(f"{root}/plan.json", cp.get("plan_sha256"))]
    for lb, h in sorted((cp.get("archives") or {}).items()):
        out.append((f"{root}/{files.get(lb) or '<archive of control job ' + lb + ' in ' + key + ' not recorded>'}", h))
    return out


def _control_run_files(ctl: dict) -> dict:
    """{path: sha256} of the raw control runs (_control_run_records; conflicts in _archive_record_problems)."""
    return dict(_control_run_records(ctl))


def _signatures_raw_records(sig: dict) -> list:
    """[(path, sha256)] of the raw inputs recorded in signatures.json (re-audit F1): the library's entries index, each
    exported entry file (provenance.file, file_sha256) and, for each entry whose controls term read a re-run block
    (controls_provenance), that block's plan.json and every archive it read."""
    lib = sig.get("library") or {}
    out = [(_rel(paths.ENTRIES_INDEX), lib.get("entries_index_sha256"))]
    for eid, s in sorted((sig.get("entries") or {}).items()):
        pv = s.get("provenance") or {}
        out.append((pv.get("file") or f"<export file of {eid} not recorded>", pv.get("file_sha256")))
        cp = s.get("controls_provenance")
        if isinstance(cp, dict) and (cp.get("root") or cp.get("archives")):
            out += _controls_archive_records(cp, eid)
    return out


def _signatures_input_problems(sig: dict) -> list:
    """Problems of the raw inputs recorded in signatures.json: a file recorded with two different sha256, a missing
    hash or file, or a file that no longer re-hashes to its recorded value (each unique file hashed once)."""
    recs = _signatures_raw_records(sig)
    seen = {}
    for f, h in recs:
        seen.setdefault(f, set()).add(h)
    out = [f"{f}: recorded with {len(v)} different sha256" for f, v in sorted(seen.items()) if len(v) > 1]
    return out + _input_problems({f: next(iter(v)) for f, v in seen.items() if len(v) == 1})


def _archive_record_problems(ctl: dict) -> list:
    """Inconsistent run records: an archive whose archives and archives_sha256 entries differ, or one file recorded
    with two different sha256 (e.g. one plan.json in two runs of the same experiment)."""
    out = []
    for key, r in sorted((ctl.get("runs") or {}).items()):
        a, h = r.get("archives") or {}, r.get("archives_sha256") or {}
        out += [f"{key}: archive {lb} recorded with two different sha256" for lb in sorted(set(a) & set(h))
                if (a[lb] or {}).get("sha256") != h[lb]]
    seen = {}
    for f, sha in _control_run_records(ctl):
        seen.setdefault(f, set()).add(sha)
    return out + [f"{f}: recorded with {len(v)} different sha256" for f, v in sorted(seen.items()) if len(v) > 1]


def _construction_code_problems(t: dict) -> list:
    """The long-QH construction code: the recorded hash of every script and library file that produces the long
    records (qhlong.SCRIPTS, qhlong.LIBRARY_FILES) must be present and match the current source, line-ending
    independently as in qhlong's own identity check (raw, LF or CRLF bytes: a checkout's line endings are not a code
    change)."""
    rec = t.get("construction_code")
    if not rec:
        return ["no construction code recorded"]
    try:
        from eco_signatures import qhlong
        files = {**qhlong.SCRIPTS, **qhlong.LIBRARY_FILES}
        out = []
        for k in sorted(set(rec) | set(files)):
            if k not in files:
                out.append(f"construction code {k} is not a current construction file")
            elif rec.get(k) is None:
                out.append(f"construction code {k} not recorded")
            elif rec[k] not in qhlong._source_variants(files[k]):
                out.append(f"construction code {k} differs from the current source")
        return out
    except (OSError, ImportError, AttributeError) as e:
        return [f"the current construction code cannot be hashed ({e})"]


def staleness_report(sig: dict, sig_sha: str, targeted: dict) -> dict:
    """Reasons why the inputs do not belong together, per input ({"signatures": [...], "controls": [...], "unlisted":
    [...], "qh_long": [...]}; empty lists: consistent).  Strict: anything not recorded is a problem.  signatures.json
    must come from the current rules, package version and analysis code, and from the current library catalogue.
    Each targeted JSON must record rules_version, version and code_sha256 in its computed_from block equal to the
    current ones (a top-level copy, where present, must agree too; the code hash covers rules.py and __init__.py);
    controls and unlisted must name this
    signatures.json (sha256) and the current library pole solver (modes.py sha256); the long QH result its current
    construction code; every recorded raw input must exist and re-hash to its recorded value: those of signatures.json
    (the library's entries index, each exported entry file, the E0 re-run blocks' plans and every archive behind an
    E0 controls term), the long-QH records, the control experiments' plans and archives (production, BH reference and
    the control-only archives behind each control record's own controls term) and any computed_from inputs."""
    code = paths.code_sha256()
    rep = {"signatures": [], **{k: [] for k, _ in TARGETED}}
    for k, cur in (("rules_version", RULES_VERSION), ("version", __version__), ("code_sha256", code)):
        if sig.get(k) != cur:
            rep["signatures"].append(f"signatures.json {k} {sig.get(k)!r} is not the current {cur!r}: re-run analyse")
    cat = (sig.get("library") or {}).get("catalogue_sha256")
    if not paths.CATALOGUE.is_file() or cat != _sha(paths.CATALOGUE):
        rep["signatures"].append("signatures.json belongs to a different library catalogue (or the catalogue is missing)")
    rep["signatures"].extend(f"signatures.json: {x}" for x in _signatures_input_problems(sig))
    for name, fname in TARGETED:
        t = (targeted or {}).get(name)
        if t is None:
            continue
        P = rep[name]
        cf = t.get("computed_from") or {}
        for k, cur in (("rules_version", RULES_VERSION), ("version", __version__), ("code_sha256", code)):
            if cf.get(k) is None:
                P.append(f"{fname} records no {k} in computed_from")
            for where, v in (("computed_from", cf.get(k)), ("top-level", t.get(k))):
                if v is not None and v != cur:
                    P.append(f"{fname} {where} {k} {v!r} is not the current {cur!r}: re-run it")
        if name in ("controls", "unlisted"):
            from eco_signatures import rootcheck
            if cf.get("signatures_sha256") != sig_sha:
                P.append(f"{fname} was computed from a different signatures.json: re-run it")
            if cf.get("mismatch_with_signatures_json"):
                P.append(f"{fname} records a mismatch with its signatures.json {cf['mismatch_with_signatures_json']}")
            if cf.get("modes_sha256") is None:
                P.append(f"{fname} records no library pole solver hash (modes_sha256)")
            elif (not rootcheck.MODES_PY.is_file()
                  or cf["modes_sha256"] not in paths.source_sha256_variants(rootcheck.MODES_PY)):
                P.append(f"{fname} was computed with a different library pole solver (modes.py)")
        if cf.get("inputs"):
            P.extend(f"{fname}: {x}" for x in _input_problems(cf["inputs"]))
        if name == "qh_long":
            P.extend(f"{fname}: {x}" for x in _input_problems(t.get("inputs") or {}) + _construction_code_problems(t))
        if name == "controls":
            P.extend(f"{fname}: {x}" for x in _input_problems(_control_run_files(t)) + _archive_record_problems(t))
    return rep


def staleness(sig: dict, sig_sha: str, targeted: dict) -> list:
    """Reasons why the inputs do not belong together (empty list: consistent); see staleness_report."""
    return [p for v in staleness_report(sig, sig_sha, targeted).values() for p in v]


def build(sig_path: Path = None, write: bool = True, strict: bool = True) -> dict:
    """Assemble the atlas from signatures.json and the targeted results.  A signatures.json from other rules or
    another package version is always refused.  strict (default): any stale input (staleness_report) is refused
    (StaleInputError).  Otherwise a stale targeted result is not used (its claims are UNTESTED with the reasons), a
    stale signatures.json adds an UNTESTED clause to every claim, and the reasons are listed under "consistency"."""
    sig_path = Path(sig_path or RESULTS / "signatures.json")
    sig = json.loads(sig_path.read_text(encoding="utf8"))
    bad = [f"{k} {sig.get(k)!r} is not the current {cur!r}" for k, cur in
           (("rules_version", RULES_VERSION), ("version", __version__)) if sig.get(k) != cur]
    if bad:
        raise StaleInputError("signatures.json was produced under other rules or another package version ("
                              + "; ".join(bad) + "): re-run analyse")
    sig_sha = _sha(sig_path)
    targeted, hashes = {}, {}
    for key, name in TARGETED:
        targeted[key], hashes[key] = _load(name)
    rep = staleness_report(sig, sig_sha, targeted)
    probs = [p for v in rep.values() for p in v]
    if probs and strict:
        raise StaleInputError("; ".join(probs))
    stale = {k: v for k, v in rep.items() if k != "signatures" and v}
    cl = claims(sig, {k: (None if k in stale else v) for k, v in targeted.items()}, stale=stale, hashes=hashes)
    if rep["signatures"]:
        for c in cl:
            _downgrade(c, "signatures.json consistent with the current analysis code and catalogue ("
                          + "; ".join(rep["signatures"]) + ")")
    rows = [entry_summary(s) for _, s in sorted(sig["entries"].items(), key=lambda kv: (kv[1]["model"], kv[1]["value"]))]
    atlas = {"atlas_version": __version__, "rules_version": RULES_VERSION,
             "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
             "inputs": {"signatures_json": _rel(sig_path), "signatures_sha256": sig_sha,
                        "analysis_code_sha256": sig.get("code_sha256"),
                        # the claim logic itself (left out of the analysis code hash): sha256 of the LF-normalized
                        # source of atlas.py (line-ending independent, paths.source_sha256; re-audit F4)
                        "atlas_py_sha256_lf": paths.source_sha256(Path(__file__)),
                        "targeted": {dict(TARGETED)[k]: v for k, v in hashes.items() if v is not None},
                        **(sig.get("library") or {})},
             "consistency": probs or "inputs consistent (hashes, rules, version, analysis code and raw inputs)",
             "scope": SCOPE, "status_definitions": __doc__.split("Status values:")[1].split("Each claim also")[0].strip(),
             "entries": rows, "claims": cl}
    if write:
        target = assert_writable(ATLAS / "atlas.json")
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(atlas, indent=1, allow_nan=False) + "\n", encoding="utf8")
        write_tables(atlas)
    return atlas


def _fmt(x, nd=4):
    if x is None:
        return "-"
    if isinstance(x, list):
        return "(" + ", ".join(_fmt(v, nd) for v in x) + ")"
    if isinstance(x, float):
        return f"{x:.{nd}g}"
    return str(x)


def _cell(x) -> str:
    """Text of one Markdown table cell: '|' escaped (unescaped it starts a new column; statements contain |a(190)|,
    |difference| and the like) and line breaks folded into spaces."""
    return " ".join(str(x).replace("|", "\\|").split("\n"))


def _packets(r: dict) -> str:
    """Per-entry 'Packets' cell: the fine-level count, with the search state when the search was not COMPLETED
    against a complete floor (a count there is not a completed negative finding; '-' when none was made)."""
    n, ss = r.get("n_separated_packets"), r.get("pulse_search")
    return _fmt(n) + ("" if ss == "COMPLETED" else f" (search {ss or 'not recorded'})")


UNDETERMINED_COLS = {"dominant_cavity_pole": "dominant_cavity_pole_state", "slowest_decay_time": "slowest_cavity_pole_state"}


def write_tables(atlas: dict) -> None:
    buf = io.StringIO()
    cols = ["entry_id", "model", "value", "library_state", "class", "trapping", "late_residual_peak_over_A_ref",
            "late_residual_peak_sigma_num", "late_residual_peak_state", "late_residual_peak_p_obs",
            "late_residual_peak_sigma_controls", "kappa_L", "kappa_L_state", "prompt_residual_peak_over_A_ref",
            "prompt_residual_peak_sigma_num", "prompt_residual_peak_state", "prompt_residual_peak_p_obs",
            "resolved_PR", "floor_state_PR", "residual_onset_1e-3", "causal_onset_t_c8", "pulse_search", "n_separated_packets",
            "dominant_cavity_pole", "slowest_decay_time", "unlisted_stable_components", "tail_approximants",
            "bh_mode_in_residual", "bh_mode_in_eco_total_A_thr", "bh_deficit_L", "tau_corr", "tau_corr_state",
            "loop_delay_test", "controls_state"]
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(cols)

    def cell(r, c):
        # an UNDETERMINED dominant or slowest cavity pole (classify._trapping) is named, not left blank
        if r.get(UNDETERMINED_COLS.get(c, "")) == "UNDETERMINED":
            return "UNDETERMINED"
        return json.dumps(r.get(c)) if isinstance(r.get(c), (list, dict)) else r.get(c)
    for r in atlas["entries"]:
        w.writerow([cell(r, c) for c in cols])
    assert_writable(ATLAS / "atlas_entries.csv").write_text(buf.getvalue(), encoding="utf8")
    lines = ["# Claim table (generated from atlas.json; do not edit by hand)", "",
             f"Rules {atlas['rules_version']}; scope: {atlas['scope']}.  Inputs: {atlas['consistency']}.", "",
             "| Id | Status | Basis | Claim | Not passed | Inputs |", "|---|---|---|---|---|---|"]
    for c in atlas["claims"]:
        ents = [i["entry_id"].replace("-E0", "") for i in c["inputs"] if "entry_id" in i]
        kinds = Counter(i.get("kind") for i in c["inputs"] if "entry_id" not in i)
        ins = ", ".join(ents[:12]) + (f", ... ({len(ents)} entries)" if len(ents) > 12 else "")
        if kinds:
            ins += ("; " if ins else "") + ", ".join(f"{n} {k} file{'s' if n > 1 else ''}" for k, n in sorted(kinds.items()))
        nf = "; ".join(c["failed_or_untested"][:4]) + (" ..." if len(c["failed_or_untested"]) > 4 else "")
        row = [c["id"], c["status"], c["evidence_basis"], f"**{c['title']}.** {c['statement']}", nf or "-", ins or "-"]
        lines.append("| " + " | ".join(_cell(x) for x in row) + " |")
    lines += ["", "## Caveats", "", "Each claim's caveats as atlas.json states them (scope, conventions, what the claim "
              "does not show).", ""]
    lines += [f"* **{c['id']}.** {' '.join(str(c.get('caveats') or '-').split())}" for c in atlas["claims"]]
    lines += ["", "## Per-entry classes", "",
              "Late residual peaks whose refinement ladder is NON_ASYMPTOTIC are marked (descriptive): their level "
              "spread is not an uncertainty.  Packets: separated packets on the fine level, with the search state where "
              "the search was not COMPLETED against a complete floor (against a REFINEMENT_ONLY floor a packet is not "
              "established and a zero count stands; against an unknown floor neither).", "",
              "| Entry | Library state | Class | Late residual peak / A_ref | "
              "Dominant late cavity pole (M omega) | Slowest decay time (M) | Packets |", "|---|---|---|---|---|---|---|"]
    for r in atlas["entries"]:
        peak = _fmt(r["late_residual_peak_over_A_ref"]) + (" (descriptive)" if r.get("late_residual_peak_state") ==
                                                           "NON_ASYMPTOTIC" else "")
        cls = (str(r["class"]) + (f" ({textwrap.shorten(r['class_reason'], 110, placeholder=' …')})"
                                  if r["class_reason"] else "")
               + (f" — {r['trapping'].split(' (')[0]}" if r["trapping"] else ""))
        und = lambda c, text: ("UNDETERMINED (a component whose cavity-pole status is unknown may be it)"
                               if r.get(UNDETERMINED_COLS[c]) == "UNDETERMINED" else text)
        row = [r["parameter"], r["library_state"], cls, peak,
               und("dominant_cavity_pole", _fmt(r["dominant_cavity_pole"], 6)),
               und("slowest_decay_time", _fmt(r["slowest_decay_time"])), _packets(r)]
        lines.append("| " + " | ".join(_cell(x) for x in row) + " |")
    assert_writable(ATLAS / "CLAIMS.md").write_text("\n".join(lines) + "\n", encoding="utf8")
