"""Targeted addition (not version 1): are the stable late components that are missing from the library's
verified mode lists poles of the same equations?

Each such component (``unlisted`` in signatures.json) seeds the library's own complex-plane machinery, used
read-only: the exact pole condition (``eco_library.modes.gs_residual``; ``wh_residual`` for each parity),
its root solver and tolerance (``solve``, ``TOLERANCE``) and its variation test (``variation`` with
``CONTOUR_VARIANTS``).  A component is confirmed as a pole when the solver converges (residual below the
library tolerance, inside the searched region), the root is VERIFIED_BY_VARIATION, and it agrees with the
time-domain component within K_SIG x (time-domain numerical + method uncertainty + root sigma_num).  For WH
the parity whose condition converges is reported; the other must not converge to the same root.
The roots extend the non-exhaustive lists; they are not part of the version-1 catalogue.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

from . import paths, rules


def _modes():
    lib = str(paths.LIBRARY_ROOT)
    if lib not in sys.path:
        sys.path.insert(0, lib)
    from eco_library import modes   # noqa: E402 (read-only use of the library's mode solver)
    return modes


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
    good = [t for t in trials if t["converged"] and t.get("evidence") == "VERIFIED_BY_VARIATION"]
    sn_re = (comp["re"]["sigma_num"] or 0.0) + comp["sigma_method_re"]
    sn_im = (comp["im"]["sigma_num"] or 0.0) + comp["sigma_method_im"]
    out = {"component": comp["omega"], "component_sigma": [sn_re, sn_im], "trials": trials}
    if len(good) != 1:
        out["state"] = "NOT_CONFIRMED" if not good else "AMBIGUOUS_FAMILY"
        return out
    g = good[0]
    d = complex(*g["root"]) - seed
    consistent = (abs(d.real) <= rules.K_SIG * (sn_re + g["sigma_num"]) and
                  abs(d.imag) <= rules.K_SIG * (sn_im + g["sigma_num"]))
    out.update(state="CONFIRMED_POLE" if consistent else "ROOT_NEARBY_TENSION", family=g["family"], root=g["root"],
               root_sigma_num=g["sigma_num"], difference=[d.real, d.imag],
               quality=g["root"][0] / (2 * abs(g["root"][1])))
    return out


def run(sig_path: Path = None, write: bool = True) -> dict:
    sig = json.loads(Path(sig_path or paths.RESULTS / "signatures.json").read_text(encoding="utf8"))
    rows = []
    for eid, s in sorted(sig["entries"].items()):
        if s["model"] not in ("GS", "WH"):
            continue
        for comp in s["ringing"].get("stable_components", []):
            if comp.get("unlisted"):
                rows.append({"entry_id": eid, "model": s["model"], "value": s["value"],
                             "supports_claims": s["usable_for_claims"], **check_component(s["model"], s["value"], comp)})
    out = {"note": __doc__.strip().splitlines()[0], "solver": "eco_library.modes (read-only)", "rows": rows}
    if write:
        target = paths.assert_writable(paths.RESULTS / "unlisted_poles.json")
        target.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf8")
    return out
