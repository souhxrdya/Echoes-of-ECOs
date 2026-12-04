"""Targeted addition (not version 1): are the stable late components that are missing from the library's
verified mode lists poles of the same equations?

Each such component (``unlisted``: oscillatory, not BH-like, matched to no verified mode) seeds the library's own
complex-plane machinery, used read-only: the exact pole condition (``eco_library.modes.gs_residual``;
``wh_residual`` for each parity), its root solver and tolerance (``solve``, ``TOLERANCE``) and its variation test
(``variation`` with ``CONTOUR_VARIANTS``).

The comparison of a root with the component is decided per axis (Re, Im) by evidence.decide (``decide_part``), q =
root - component, rule |q| <= K_SIG u, with u_other = the component's method spread + its control sensitivity and
its interpolation term (each when ASSESSED) + the root's sigma_num.  A CONVERGED refinement ladder adds its Richardson-type estimate and the fine value is
tested (ESTIMATE); a NON_ASYMPTOTIC ladder's sigma_num is a descriptive level spread, kept in the record and never used
as an uncertainty: the root is compared with the component's value on each refinement level using u_other alone, and an
outcome that changes with resolution is LEVEL_DEPENDENT (LEVELS); an UNQUANTIFIED ladder or an unknown term decides
nothing.  A NON_ASYMPTOTIC refinement with its three levels is therefore not an unknown term.  Every row records
``refinement_mode`` [re, im]; a decided row records ``axis_states`` [re, im] (WITHIN / BEYOND / LEVEL_DEPENDENT) and,
when an axis is in LEVELS mode, ``component_levels`` and ``level_differences`` (root - level).  ``component_sigma`` is
per axis the component's uncertainty as the complete decision uses it (ESTIMATE: refinement + method + controls;
LEVELS: method + controls + interpolation; None when a term, the controls one included, is unknown); a REFINEMENT_ONLY
decision records the same on the known terms (a NOT_ASSESSED control or interpolation term left out, an ASSESSED one
kept) as ``component_sigma_known_terms``.  States of ``check_component``:

* NOT_CONFIRMED: the solver seeded at the component converges in no family.  This is a failed search, not a
  search that showed there is no root: signatures._cavity_pole leaves such a component undecided (None);
* AMBIGUOUS_FAMILY: more than one WH parity has a root that the comparison cannot separate from the component (the
  family cannot be assigned).  A family whose root the comparison decides BEYOND on some axis, on complete terms
  (root VERIFIED_BY_VARIATION, every component term known, controls ASSESSED), has found another pole of its parity,
  not a root at the component, and is listed in ``other_family_roots``; WITHIN, LEVEL_DEPENDENT or incomplete terms can
  never separate a root (unknown is never zero), so it keeps the parity ambiguous;
* ROOT_FOUND_COMPARISON_UNQUANTIFIED: exactly one family converges, but the comparison cannot be made: the root is
  not VERIFIED_BY_VARIATION (variants agree to roundoff: UNQUANTIFIED, sigma unidentifiable; or a variant fails:
  NOT_CONVERGED), or a component term is unknown (refinement UNQUANTIFIED, or NON_ASYMPTOTIC without three finite
  levels; method missing; the component LOST_IN_CONTROL or LOST_IN_INTERPOLATION; controls neither ASSESSED nor
  NOT_ASSESSED; an interpolation state not recorded), or a term was NOT_ASSESSED and the known terms decide BEYOND on an
  axis (not robust: the missing term could remove it; ``known_terms_state`` TENSION, basis REFINEMENT_ONLY);
* CONFIRMED_POLE / ROOT_NEARBY_TENSION: the root is VERIFIED_BY_VARIATION and the comparison decides WITHIN on both
  axes / BEYOND on an axis, with every term known (controls and interpolation ASSESSED); basis COMPLETE.  With the
  controls or the interpolation term NOT_ASSESSED and every other term known, WITHIN on both axes of the known terms is
  CONFIRMED_POLE with basis REFINEMENT_ONLY (robust: a missing term can only widen the tolerance; ``known_terms_state``
  CONSISTENT);
* ROOT_FOUND_LEVEL_DEPENDENT: a root is found and quantified, no axis is BEYOND, but an axis decided on the refinement
  levels changes with resolution (basis COMPLETE, or REFINEMENT_ONLY with ``known_terms_state`` LEVEL_DEPENDENT): not
  decisive either way.

``signatures._ringing`` stores ``check_component`` of every unlisted GS/WH component as ``root_check``; ``run``
collects these rows (computing only a missing one) into results/unlisted_poles.json, with a ``computed_from``
block that ties it to the signatures.json, rules, package version, analysis code and library pole solver used.
The roots extend the non-exhaustive lists; they are not part of the version-1 catalogue.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

from . import paths
from .evidence import (ASSESSED, BEYOND, ESTIMATE, LEVEL_DEPENDENT, LEVELS, WITHIN, combine, decide, decision_sigma,
                       ladder_levels, refinement_mode, within_rule)

VERIFIED = "VERIFIED_BY_VARIATION"
MODES_PY = paths.LIBRARY_ROOT / "eco_library" / "modes.py"
PARTS = ("re", "im")


def _modes():
    lib = str(paths.LIBRARY_ROOT)
    if lib not in sys.path:
        sys.path.insert(0, lib)
    from eco_library import modes   # noqa: E402 (read-only use of the library's mode solver)
    return modes


def sigma_terms(comp: dict, part: str) -> dict:
    """Uncertainty terms of a stable component in Re or Im ("re"/"im") as a decision may use them: refinement (the
    ladder's sigma_num when it is CONVERGED, a Richardson-type estimate, else None: a NON_ASYMPTOTIC sigma_num is a
    descriptive level spread, decided on the levels and never summed, an UNQUANTIFIED ladder is unknown; see
    ``refinement_decidable``), method (variant spread), controls (summed control sensitivity, only when
    controls_state is ASSESSED; NOT_ASSESSED, LOST_IN_CONTROL, NOT_APPLICABLE or a missing term give None) and
    interpolation (the refit on the record plus its interpolation estimate, only when interp_state is ASSESSED; re-audit
    I2-F4).  A sum of these values is therefore an ESTIMATE-mode uncertainty or None; ``unknown_terms`` tells which
    None is unknown."""
    return {"refinement": decision_sigma(comp.get(part)), "method": comp.get(f"sigma_method_{part}"),
            "controls": comp.get(f"sigma_controls_{part}") if comp.get("controls_state") == ASSESSED else None,
            "interpolation": comp.get(f"sigma_interp_{part}") if comp.get("interp_state") == ASSESSED else None}


def refinement_decidable(comp: dict, part: str) -> bool:
    """True when a decision can use the refinement evidence of the component's Re or Im: a CONVERGED ladder with its
    estimate (ESTIMATE) or a NON_ASYMPTOTIC one with three finite levels (LEVELS, evidence.decide); False for an
    UNQUANTIFIED, missing or level-less ladder (an unknown term, never zero)."""
    lad = comp.get(part)
    mode = refinement_mode(lad)
    return mode == LEVELS or (mode == ESTIMATE and decision_sigma(lad) is not None)


def component_sigma(comp: dict, part: str):
    """Combined Re or Im uncertainty of a stable component (linear sum of ``sigma_terms``): a number only for a
    CONVERGED ladder with every term known (ESTIMATE); None when a term is unknown, and for a NON_ASYMPTOTIC ladder,
    which has no estimate (a decision on it is made on its levels, ``decide_part``)."""
    t = sigma_terms(comp, part)
    return combine(t["refinement"], t["method"], t["controls"], t["interpolation"])


_SKIPPABLE = {"controls": ("controls_state", ("NOT_ASSESSED",)),
              "interpolation": ("interp_state", ("NOT_ASSESSED", "NOT_APPLICABLE"))}


def not_assessed(comp: dict, term: str) -> bool:
    """True when the component's ``term`` ("controls" / "interpolation") was not assessed (controls NOT_ASSESSED;
    interpolation NOT_ASSESSED or NOT_APPLICABLE): a REFINEMENT_ONLY decision leaves it out.  A term lost in a control
    or in its refit, an ASSESSED term without a value and a state not recorded are unknown, never left out."""
    key, states = _SKIPPABLE[term]
    return comp.get(key) in states


def other_terms(comp: dict, part: str, known_only: bool = False) -> tuple:
    """The non-refinement terms of a decision on the component in Re or Im: (method, controls, interpolation), each
    control or interpolation term a value only when ASSESSED (``sigma_terms``).  ``known_only`` (the REFINEMENT_ONLY
    decision) leaves out a term that was not assessed (``not_assessed``) and keeps every other, so an unknown term
    still decides nothing and a known one is never dropped."""
    t = sigma_terms(comp, part)
    return (t["method"],) + tuple(t[k] for k in ("controls", "interpolation")
                                  if not (known_only and not_assessed(comp, k)))


def decision_sigma_of(comp: dict, part: str, known_only: bool = False):
    """The component's own uncertainty in Re or Im as a decision uses it: ESTIMATE refinement + method + controls +
    interpolation; LEVELS the same without the refinement, which is decided on the levels; None when a term is unknown
    (a control or interpolation term only counts when ASSESSED; ``known_only`` leaves out one that was not assessed,
    ``other_terms``)."""
    t = sigma_terms(comp, part)
    other = other_terms(comp, part, known_only)
    mode = refinement_mode(comp.get(part))
    if mode == ESTIMATE:
        return combine(t["refinement"], *other)
    return combine(*other) if mode == LEVELS else None


def unknown_terms(comp: dict, part: str, prefix: str = "") -> list:
    """Names of the unknown terms of a decision on the component in Re or Im (the controls entry names the controls
    state): the refinement when it is not decidable (``refinement_decidable``: a NON_ASYMPTOTIC ladder with its three
    levels is decided on them and is not unknown), the method, and the controls and the interpolation term unless
    ASSESSED with a value (each entry names the term's state)."""
    t = sigma_terms(comp, part)
    out = [] if refinement_decidable(comp, part) else [f"{prefix}{part}.refinement"]
    if combine(t["method"]) is None:
        out.append(f"{prefix}{part}.method")
    if combine(t["controls"]) is None:
        out.append(f"{prefix}{part}.controls ({comp.get('controls_state')})")
    if combine(t["interpolation"]) is None:
        out.append(f"{prefix}{part}.interpolation ({comp.get('interp_state')})")
    return out


def decide_part(comp: dict, part: str, root_part: float, root_sigma, known_only: bool = False) -> dict:
    """evidence.decide of "the root equals the component" in Re or Im: q = root - component (fine value), q_l = root -
    level on each refinement level (the root is one constant on every level), rule |q| <= K_SIG u, u_other = method +
    controls + interpolation (only an ASSESSED term has a value; ``known_only`` leaves out one that was not assessed,
    ``other_terms``) + the root's sigma_num.  ESTIMATE adds the CONVERGED estimate; LEVELS decides a NON_ASYMPTOTIC
    ladder on its levels with u_other alone; state None when a term is unknown."""
    u_other = combine(*other_terms(comp, part, known_only), root_sigma)
    lad = comp.get(part)
    lv = ladder_levels(lad)
    root_part = float(root_part)
    q = root_part - float(comp["omega"][PARTS.index(part)])
    return decide(within_rule(), q, u_other, [lad], None if lv is None else [root_part - x for x in lv])


def _decisively_apart(trial: dict, comp: dict) -> bool:
    """True when a converged trial's root is inconsistent with the component on complete terms: the root is
    VERIFIED_BY_VARIATION with a sigma_num, every term of the component is known with its controls ASSESSED, and some
    axis decides BEYOND (``decide_part``: on the estimate, or on every refinement level).  WITHIN, LEVEL_DEPENDENT and
    anything less complete cannot separate it (the parity then stays ambiguous)."""
    s = combine(trial.get("sigma_num")) if trial.get("evidence") == VERIFIED else None
    if s is None or comp.get("controls_state") != ASSESSED or any(unknown_terms(comp, p) for p in PARTS):
        return False
    w = complex(*trial["root"])
    return any(decide_part(comp, p, x, s)["state"] == BEYOND for p, x in zip(PARTS, (w.real, w.imag)))


def check_component(model: str, value: float, comp: dict) -> dict:
    modes = _modes()
    seed = complex(*comp["omega"])
    families = [None] if model == "GS" else ["even", "odd"]
    trials = []
    for fam in families:
        if model == "GS":
            res = lambda z, **kw: modes.gs_residual(z, value, **kw)
        else:
            res = lambda z, fam=fam, **kw: modes.wh_residual(z, value, fam, **kw)
        w, r, ok = modes.solve(res, seed, modes.TOLERANCE[model])
        row = {"family": fam or "single", "root": [w.real, w.imag], "residual": r, "converged": ok,
               "distance_to_component": abs(w - seed)}
        if ok:
            var = modes.variation(res, w, modes.TOLERANCE[model], modes.CONTOUR_VARIANTS)
            row.update(evidence=var["evidence"], sigma_num=var["sigma_num"])
        trials.append(row)
    out = {"component": comp["omega"], "component_sigma": [decision_sigma_of(comp, p) for p in PARTS],
           "component_controls_state": comp.get("controls_state"),
           "refinement_mode": [refinement_mode(comp.get(p)) for p in PARTS], "trials": trials}
    conv = [t for t in trials if t["converged"]]
    if not conv:
        out.update(state="NOT_CONFIRMED", reason="the library solver seeded at the component converges in no family")
        return out
    g = conv[0]
    if len(conv) > 1:
        # a parity whose solver converges to a root decisively apart from the component has found another pole of
        # that parity, not a root at the component; only roots the comparison cannot separate make the parity ambiguous
        near = [t for t in conv if not _decisively_apart(t, comp)]
        if len(near) > 1:
            out.update(state="AMBIGUOUS_FAMILY",
                       reason=f"{len(near)} families have roots that the comparison cannot separate from the component: "
                              "the parity is not unique")
            return out
        g = near[0] if near else min(conv, key=lambda t: t["distance_to_component"])
        out["other_family_roots"] = [{k: t[k] for k in ("family", "root", "distance_to_component")}
                                     for t in conv if t is not g]
    w = complex(*g["root"])
    d = w - seed
    out.update(family=g["family"], root=g["root"], root_evidence=g.get("evidence"), root_sigma_num=g.get("sigma_num"),
               difference=[d.real, d.imag], quality=w.real / (2 * abs(w.imag)))
    missing = unknown_terms(comp, "re", "component.") + unknown_terms(comp, "im", "component.")
    root_ok = g.get("evidence") == VERIFIED and combine(g.get("sigma_num")) is not None
    if not root_ok:
        missing.append(f"root ({g.get('evidence')}: no identifiable sigma_num)")
    # with the controls or the interpolation term NOT_ASSESSED and every other term known, the comparison is decided
    # within the known terms (basis REFINEMENT_ONLY): an agreement is robust (a missing term can only widen the
    # tolerance), a tension or a level-dependent outcome is not
    skipped = lambda m: any(f".{k} " in m and not_assessed(comp, k) for k in _SKIPPABLE)
    refinement_only = bool(missing) and root_ok and all(skipped(m) for m in missing)
    if missing and not refinement_only:
        out.update(state="ROOT_FOUND_COMPARISON_UNQUANTIFIED", missing=missing, basis=None)
        return out
    dec = [decide_part(comp, p, x, g["sigma_num"], known_only=refinement_only)
           for p, x in zip(PARTS, (w.real, w.imag))]
    if any(x["refinement_mode"] == LEVELS for x in dec):
        out.update(component_levels={p: ladder_levels(comp.get(p)) for p in PARTS},
                   level_differences={p: x["q_levels"] for p, x in zip(PARTS, dec)})
    states = [x["state"] for x in dec]
    out["axis_states"] = states
    if None in states:        # every term is known, so only a non-finite input gets here: unknown stays unknown
        out.update(state="ROOT_FOUND_COMPARISON_UNQUANTIFIED", basis=None,
                   missing=missing + ["comparison undecided (non-finite root, component or level values)"])
        return out
    verdict = BEYOND if BEYOND in states else LEVEL_DEPENDENT if LEVEL_DEPENDENT in states else WITHIN
    if refinement_only:
        out.update(component_sigma_known_terms=[decision_sigma_of(comp, p, known_only=True) for p in PARTS],
                   missing=missing, basis="REFINEMENT_ONLY",
                   known_terms_state={WITHIN: "CONSISTENT", BEYOND: "TENSION"}.get(verdict, LEVEL_DEPENDENT),
                   state={WITHIN: "CONFIRMED_POLE", BEYOND: "ROOT_FOUND_COMPARISON_UNQUANTIFIED"}.get(
                       verdict, "ROOT_FOUND_LEVEL_DEPENDENT"))
        return out
    out.update(state={WITHIN: "CONFIRMED_POLE", BEYOND: "ROOT_NEARBY_TENSION"}.get(verdict, "ROOT_FOUND_LEVEL_DEPENDENT"),
               basis="COMPLETE")
    return out


def computed_from(sig_sha256: str, sig: dict, strict: bool = True) -> dict:
    """Identity block of a targeted output: the signatures.json it was computed from (file sha256), the rules,
    package version and analysis code (paths.code_sha256) it was computed with, and the library pole solver's
    source (modes.py sha256).  The signatures.json must come from the same rules, version and code: otherwise
    ValueError (strict) or the mismatches are recorded in the block."""
    from . import RULES_VERSION, __version__
    cf = {"signatures_sha256": sig_sha256, "rules_version": RULES_VERSION, "version": __version__,
          "code_sha256": paths.code_sha256(), "modes_sha256": paths.source_sha256(MODES_PY),
          "modes_sha256_hash": paths.SOURCE_HASH}
    bad = [f"{k}: signatures.json {sig.get(k)!r}, current {cf[k]!r}" for k in ("rules_version", "version", "code_sha256")
           if sig.get(k) != cf[k]]
    if bad and strict:
        raise ValueError("signatures.json was not produced by the current analysis (" + "; ".join(bad) + "): re-run analyse")
    if bad:
        cf["mismatch_with_signatures_json"] = bad
    return cf


def run(sig_path: Path = None, write: bool = True, strict: bool = True) -> dict:
    """Rows of every unlisted GS/WH component of signatures.json: its stored ``root_check`` (computed here only
    when missing; ``root_check_source`` says which), with a computed_from block."""
    sig_path = Path(sig_path or paths.RESULTS / "signatures.json")
    raw = sig_path.read_bytes()
    sig = json.loads(raw)
    cf = computed_from(hashlib.sha256(raw).hexdigest(), sig, strict)
    rows = []
    for eid, s in sorted(sig["entries"].items()):
        if s["model"] not in ("GS", "WH"):
            continue
        for comp in s["ringing"].get("stable_components", []):
            if not comp.get("unlisted"):
                continue
            rc, src = comp.get("root_check"), "signatures.json"
            if rc is None:
                rc, src = check_component(s["model"], s["value"], comp), "computed by rootcheck.run"
            elif rc.get("component") != comp["omega"]:
                raise ValueError(f"{eid}: stored root_check belongs to {rc.get('component')}, not {comp['omega']}")
            rows.append({"entry_id": eid, "model": s["model"], "value": s["value"],
                         "supports_claims": s["usable_for_claims"], **rc, "root_check_source": src})
    out = {"note": __doc__.strip().splitlines()[0], "solver": "eco_library.modes (read-only)", "computed_from": cf,
           "rows": rows}
    if write:
        target = paths.assert_writable(paths.RESULTS / "unlisted_poles.json")
        target.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf8")
    return out
