"""Stage 1's wormhole r0 scan, run again with the corrected throat coefficient.

    python scripts/studies/wh_stage1_scan.py [--workers 2] [--output results/checks/wh-stage1-scan.json]

Stage 1 (baseline/eco-waveform-final.ipynb, cell 33) scans the wormhole at r0/M = 2.0005, 2.005, 2.02 and 2.1: it
evolves a Gaussian pulse, measures the late response against the black hole at the same observer, predicts a loop
delay and the pole spacings in the frequency domain, and classifies each point (waveform_parameter_map.csv,
scan_measurements.csv, scan_resolution_and_extraction.csv in baseline/eco_outputs_final/).  This scan was made before
the notebook was corrected, from the historical stage 1, which hard-codes the printed coefficient of Yang, Xia and
Miao, Lambda = +2(r0 - M)/r0^2.  The script reads that notebook and its stored tables from Git (HISTORICAL_COMMIT, the
commit of git tag wh-junction-yxm-historical; the notebook is checked by its SHA-256).  The corrected notebook in
baseline/ now runs the scan itself; docs/JUNCTION.md compares its tables with this file's corrected run.

This script executes the notebook's own declarations and its own scan loop, taken from the hash-checked notebook by
name, in a fresh namespace, once for each throat prescription:

* "yxm-printed" (control).  No source line is changed.  The wormhole rows it produces are compared with the stored
  stage-1 tables; the differences are recorded.  This tests the extraction of the declarations, the substitutes
  listed below and the software environment, before anything is read from the corrected run.
* "perfect-fluid-shell" (the production prescription, Lambda = -2(r0 - 2M)/r0^2).  Four source lines are replaced
  (PATCHES below): the coefficient in wormhole_grid, in wh_pole_residual and in wormhole_transfer_chain, and the two
  even starting points of wh_continued_pole.  The notebook's even starting points are roots of the printed
  coefficient; they are replaced by the library's production starting points (eco_library.modes.wh_seeds), the two
  lowest-Re even roots of the pole census at r0/M = 2.0005.  The odd starting points do not contain Lambda and are
  kept.

What is taken as it stands and what is substituted (both runs):

* The scan loop is the notebook's `for model, values in (...)` statement of cell 33 with the gravastar element of
  its tuple removed; the radii, grid steps, windows, thresholds and the decision rule are the notebook's.
* `wh` is used by the notebook's statements only through wh.metadata["rstar0"]; it is replaced by an object carrying
  the metadata of wormhole_grid() at the production radius, so the production waveform is not evolved again.
* `boundary_error` enters the criterion "domain" as boundary_error < 1e-3.  It is a black-hole boundary test of
  cell 11 and does not involve the wormhole; its stored value (boundary_tests.csv) is used.
* run_wh_pole_audit (the comparison with published frequencies, cell 22) is not run; it only adds columns and files.

The historical notebook's cavity criterion is `r0 < 3M and x_peak > 0 and Lambda > 0`.  Its last clause is true for
the printed coefficient and false for the corrected one at every radius, so under the rule as written the corrected
wormhole has cavity = False whatever its response.  This was known before the corrected run was made.  Declared then: the
classification is reported (a) by the rule as written and (b) with the cavity criterion reduced to
`r0 < 3M and x_peak > 0`, i.e. the region between the two potential barriers, which exists for either sign of
Lambda; the resonance flag of the notebook, `cavity and a finite pole spacing`, is recomputed with that cavity.  No
other criterion or threshold is changed, and (b) is labelled as a variant, not as stage 1's result.  The corrected
notebook first kept the clause and dropped it on 2026-12-22, after both results had been seen, so its own scan now
uses (b).

Two descriptive quantities are added to the notebook's own, without entering any criterion: the times
2 pi/(difference of Re omega) between poles adjacent in Re omega whatever their parity, and the distance of the
corrected run's poles from the two lowest poles per parity of the library's census
(results/checks/wh-pole-census.json), which was made with other code for the search and the same exterior solution.

A missing value in the notebook's tables (NaN: not resolved by its measure) is stored as null, never as 0.
"""
from __future__ import annotations

import argparse
import ast
import copy
import hashlib
import json
import math
import os
import platform
import sys
import tempfile
import time
import types
import uuid
import warnings
from dataclasses import dataclass, replace
from multiprocessing import Pool
from pathlib import Path
from typing import Any

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from eco_library import modes, throat  # noqa: E402

OUT = ROOT/"results"/"checks"/"wh-stage1-scan.json"
CENSUS = ROOT/"results"/"checks"/"wh-pole-census.json"
PRESCRIPTIONS = ("yxm-printed", "perfect-fluid-shell")
# The historical stage 1 (the notebook and its outputs before the correction), read from Git
HISTORICAL_COMMIT = "6bc7590406e8c8be10e3c715d395295f30d1eacb"
HISTORICAL_NOTEBOOK_SHA256 = "64e873da4b7afbb0f2abec91e4aa077a0493e998854582374af0a7a46c6513b9"


def historical(relpath):
    """The bytes of a file of the historical stage 1 (path from the repository root), or None if it has none."""
    import subprocess
    out = subprocess.run(["git", "show", f"{HISTORICAL_COMMIT}:{relpath}"], cwd=ROOT.parent, capture_output=True)
    return out.stdout if out.returncode == 0 else None


def stage1_table(name):
    """A stored table of the historical stage 1 (baseline/eco_outputs_final/<name>), or None."""
    import io

    import pandas as pd
    raw = historical(f"baseline/eco_outputs_final/{name}")
    return None if raw is None else pd.read_csv(io.BytesIO(raw))

# cell -> (function and class names, tuples of assignment targets), executed in the notebook's order
DECLARATIONS = {
    4: (("Config",), ()),
    6: (("Waveform", "schwarzschild_rstar", "r_from_schwarzschild_rstar", "rw_potential", "d1_4", "d2_4",
         "d2_4_regular_center", "initial_characteristics", "evolve_wave"),
        (("_D1_W0",), ("_D1_W1",), ("_D2_W0",), ("_D2_W1",))),
    8: (("spectrum", "optimized_overlap", "matched_packet_observables"), ()),
    10: (("black_hole_grid", "run_black_hole"),
         (("_BH_CACHE",), ("bh", "bh_horizon", "x_bh", "V_bh", "bh_records"))),
    18: (("rw_peak_radius", "wormhole_grid", "throat_delta_coefficients", "run_wormhole", "matched_source_control",
          "monitor_characteristics"),
         (("_CHAR_SOURCE_CACHE",), ("source_dt",), ("source_t",), ("wh_bh_native", "wh_monitor_records"),
          ("wh_incident",), ("n_packet",), ("wh_packet_parts",))),
    20: (("half_barrier_coefficients_vectorized",),
         (("wgrid",), ("Rhalf", "Thalf", "half_jost_psi0", "half_jost_dpsi0"))),
    22: (("wh_outgoing_cauchy", "wh_pole_residual", "wh_complex_pole", "wh_continued_pole",
          "complex_modes_from_estimates", "wormhole_transfer_chain", "roots_from_phase", "wormhole_qnm_map_for_r0",
          "pulse_train_quality", "family_periods"),
         (("_WH_POLE_TRACK_CACHE",), ("_WH_POLE_TRACK_LOG",), ("m0",), ("dt0",), ("wpacket",), ("Ppacket",),
          ("bandp",), ("wc",), ("packet_bandwidth",), ("Pw",), ("wormhole_qnm_map", "wh_chain"), ("phi_wh",),
          ("tau_w",), ("relevant",))),
    33: (("measurement_grid", "window_peak_frequency", "scan_observe", "wh_predictions", "relative_change",
          "decide"),
         (("SCAN_P",), ("SCAN_L",), ("radii",), ("scan_norm",), ("scan_levels",), ("representatives",), ("raw",),
          ("comparison",), ("result",))),
}
# statements that appear twice in a cell with the same targets and are both executed, in order
REPEATED = {(18, ("wh_incident",)): 2}
# the source lines replaced in the corrected run: declaration -> (text in the notebook, replacement)
PATCHES = {
    "wormhole_grid": ("Lambda=2*(r0-cfg.M)/r0**2", "Lambda=THROAT_LAMBDA(r0/cfg.M)/cfg.M"),
    "wh_pole_residual": ("lam=2*(a-M)/a**2", "lam=THROAT_LAMBDA(a/M)/M"),
    "wormhole_transfer_chain": ("Lambda=2*(r0-CFG.M)/r0**2", "Lambda=THROAT_LAMBDA(r0/CFG.M)/CFG.M"),
    "wh_continued_pole": ("seeds={'even':(.187-.000007j,.347-.00325j),'odd':(.228-.000048j,.389-.01054j)}",
                          "seeds=WH_ANCHOR_SEEDS"),
}
STRING_COLUMNS = ("normalization", "model", "study", "parameter_name", "Echo classification", "failed_criteria",
                  "untested_criteria", "failed_or_unavailable", "comparison", "parity", "method", "map_scope",
                  "qnm_condition", "reason", "fit_windows_M", "frequency_units")


class _NumpyCompatibility:
    """The notebook's np.trapezoid spelling without changing numpy itself (as eco_library.baseline_runtime)."""

    def __getattr__(self, name):
        if name == "trapezoid":
            return np.trapezoid if hasattr(np, "trapezoid") else np.trapz
        return getattr(np, name)


def _targets(node):
    if isinstance(node, ast.Assign) and len(node.targets) == 1:
        t = node.targets[0]
        if isinstance(t, ast.Name):
            return (t.id,)
        if isinstance(t, ast.Tuple) and all(isinstance(e, ast.Name) for e in t.elts):
            return tuple(e.id for e in t.elts)
    return None


def build(prescription, artifact_dir):
    """The notebook's declarations in a fresh namespace, and the wormhole scan loop as a code object."""
    import pandas as pd
    from scipy.integrate import solve_ivp
    from scipy.interpolate import CubicSpline
    from scipy.optimize import minimize_scalar, root
    from scipy.signal import correlate, find_peaks, get_window, hilbert
    from scipy.signal.windows import tukey
    from scipy.special import lambertw

    path = Path("baseline/eco-waveform-final.ipynb")     # in HISTORICAL_COMMIT; names the compiled cells
    raw = historical(path.as_posix())
    actual = hashlib.sha256(raw or b"").hexdigest()
    if actual != HISTORICAL_NOTEBOOK_SHA256:
        raise ValueError(f"historical notebook SHA-256 mismatch: {actual}")
    cells = json.loads(raw)["cells"]
    name = "_eco_stage1_scan_" + uuid.uuid4().hex
    module = types.ModuleType(name)
    ns = module.__dict__
    ns.update(np=_NumpyCompatibility(), pd=pd, math=math, time=time, warnings=warnings, dataclass=dataclass,
              replace=replace, Any=Any, Path=Path, solve_ivp=solve_ivp, CubicSpline=CubicSpline, root=root,
              minimize_scalar=minimize_scalar, correlate=correlate, find_peaks=find_peaks, get_window=get_window,
              hilbert=hilbert, tukey=tukey, lambertw=lambertw, ARTIFACT_DIR=Path(artifact_dir))
    patched = prescription != "yxm-printed"
    if patched:
        seeds = modes.wh_seeds(prescription)
        ns["THROAT_LAMBDA"] = lambda r0_over_M: throat.throat_lambda(r0_over_M, prescription)
        ns["WH_ANCHOR_SEEDS"] = {"even": (seeds["WH-even-0"], seeds["WH-even-2"]),
                                 "odd": (.228-.000048j, .389-.01054j)}
    boundary = stage1_table("boundary_tests.csv")
    ns["boundary_error"] = float(boundary.epsilon_boundary.max())
    manifest, loop = [], None
    sys.modules[name] = module
    try:
        for index, (defs, assigns) in DECLARATIONS.items():
            source = "".join(cells[index]["source"])
            found = {}
            for node in ast.parse(source).body:
                if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
                    key = node.name
                    if key not in defs:
                        continue
                else:
                    key = _targets(node)
                    if key is None or key not in assigns:
                        if (index == 33 and isinstance(node, ast.For) and isinstance(node.target, ast.Tuple)
                                and [getattr(e, "id", None) for e in node.target.elts] == ["model", "values"]):
                            wormhole = [e for e in node.iter.elts if e.elts[0].value == "wormhole"]
                            if len(wormhole) != 1 or loop is not None:
                                raise ValueError("the scan loop of cell 33 is not the reviewed one")
                            loop = copy.deepcopy(node)
                            loop.iter = ast.Tuple(elts=wormhole, ctx=ast.Load())
                            segment = ast.get_source_segment(source, node)
                            manifest.append({"name": "scan loop (for model, values in ...)", "cell_index": index,
                                             "first_line": node.lineno, "last_line": node.end_lineno,
                                             "source_sha256": hashlib.sha256(segment.encode()).hexdigest(),
                                             "change": "the gravastar element of the tuple is removed"})
                        continue
                found[key] = found.get(key, 0) + 1
                segment = ast.get_source_segment(source, node)
                entry = {"name": key if isinstance(key, str) else ", ".join(key), "cell_index": index,
                         "first_line": node.lineno, "last_line": node.end_lineno,
                         "source_sha256": hashlib.sha256(segment.encode()).hexdigest()}
                if patched and key in PATCHES:
                    old, new = PATCHES[key]
                    if segment.count(old) != 1:
                        raise ValueError(f"the line to replace in {key} is not the reviewed one")
                    segment = segment.replace(old, new)
                    node = ast.parse(segment).body[0]
                    entry.update(replaced=old, replacement=new,
                                 patched_source_sha256=hashlib.sha256(segment.encode()).hexdigest())
                manifest.append(entry)
                code = ast.fix_missing_locations(ast.Module(body=[node], type_ignores=[]))
                exec(compile(code, f"{path.name}:cell{index}", "exec"), ns)
                if key == "Config":
                    ns["CFG"] = ns["Config"]()
                    if ns["CFG"].M != 1. or ns["CFG"].ell != 2:
                        raise ValueError("the notebook's configuration is not M = 1, l = 2")
                if key == "run_wormhole":
                    ns["wh"] = types.SimpleNamespace(metadata=ns["wormhole_grid"]()[3])
            wanted = {d: 1 for d in defs} | {a: REPEATED.get((index, a), 1) for a in assigns}
            if found != wanted:
                raise ValueError(f"the reviewed declarations of cell {index} changed: {found} != {wanted}")
        if loop is None:
            raise ValueError("the scan loop of cell 33 was not found")
        if patched and not all(any(m.get("replaced") == old for m in manifest) for old, _ in PATCHES.values()):
            raise ValueError("a source replacement was not applied")
        code = ast.fix_missing_locations(ast.Module(body=[loop], type_ignores=[]))
        exec(compile(code, f"{path.name}:cell33:scan", "exec"), ns)
    finally:
        del sys.modules[name]
    return ns, manifest, actual


def clean(value):
    """JSON value of a table cell: NaN -> None, numpy scalars -> Python."""
    if value is None:
        return None
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        return float(value) if math.isfinite(value) else None
    if isinstance(value, complex):
        return [value.real, value.imag]
    return str(value)


def records(frame):
    return [{k: clean(v) for k, v in row.items()} for row in frame.to_dict(orient="records")]


def variant(ns, row):
    """Classification (b): the notebook's decide() with cavity = (r0 < 3M and x_peak > 0)."""
    crit = {k[5:]: row[k] for k in row if k.startswith("pass_")}       # decide() sets resolved_recurrence itself
    x_peak = ns["wormhole_grid"](row["parameter"])[3]["x_peak"]
    cavity = bool(row["photon_sphere"] and x_peak > 0)
    crit["cavity"] = cavity
    family = [row.get("spectral_time_even"), row.get("spectral_time_odd")]
    resonance = bool(cavity and any(v is not None and np.isfinite(v) for v in family))
    new = {"T_recurrence": row["T_recurrence"]}
    ns["decide"](new, crit, resonance)
    return {"cavity": cavity, "resonance_flag": resonance, "classification": new["Echo classification"],
            "failed_criteria": new["failed_criteria"], "untested_criteria": new["untested_criteria"],
            "T_echo": clean(new["T_echo"])}


def adjacent_spacing_times(rows):
    """2 pi/(difference of Re omega) of the poles adjacent in Re omega, whatever their parity."""
    poles = sorted(rows, key=lambda r: r["omega_R"])
    return [{"between": f"{a['parity']} n={a['overtone']} and {b['parity']} n={b['overtone']}",
             "omega_R_mid": .5*(a["omega_R"] + b["omega_R"]), "time_M": 2*math.pi/(b["omega_R"] - a["omega_R"])}
            for a, b in zip(poles[:-1], poles[1:])]


def census_distance(prescription, branches):
    """Distance of each pole of the run from the census's pole of the same parity and rank, where both exist."""
    lowest = json.loads(CENSUS.read_text(encoding="utf8"))["lowest_two_per_parity"][prescription]
    out = {}
    for name, rows in branches.items():
        r0 = f"{float(name.split('_r0_')[1][:-4]):g}"
        if r0 not in lowest:
            out[r0] = {"state": "NOT_IN_CENSUS"}
            continue
        d = [abs(complex(r["omega_R"], r["omega_I"]) - complex(*lowest[r0][r["parity"]][r["overtone"]]))
             for r in rows]
        out[r0] = {"state": "COMPARED", "poles": len(d), "largest_distance_M_omega": max(d)}
    return out


def run(prescription):
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    import pandas as pd
    started = time.time()
    with tempfile.TemporaryDirectory(prefix="eco-stage1-scan-") as tmp:
        ns, manifest, sha = build(prescription, tmp)
        scan = pd.DataFrame(ns["result"])
        branches = {p.name: pd.read_csv(p) for p in sorted(Path(tmp).glob("wormhole_complex_branches_r0_*.csv"))}
    scan_rows = records(scan)
    for row, full in zip(scan_rows, scan.to_dict(orient="records")):
        row["classification_with_two_barrier_cavity"] = variant(ns, full)
    return {"prescription": prescription, "notebook_sha256": sha, "declarations": manifest,
            "lambda_M": {f"{r['parameter']:g}": throat.throat_lambda(r["parameter"], prescription)
                         for r in scan_rows},
            "boundary_error": ns["boundary_error"],
            "waveform_parameter_map": scan_rows,
            "scan_measurements": records(pd.DataFrame(ns["raw"])),
            "scan_resolution_and_extraction": records(pd.DataFrame(ns["comparison"])),
            "wormhole_complex_branches": {k: records(v) for k, v in branches.items()},
            "adjacent_pole_spacing_times": {k: adjacent_spacing_times(records(v)) for k, v in branches.items()},
            "distance_from_census_poles": census_distance(prescription, {k: records(v) for k, v in branches.items()}),
            "wormhole_complex_pole_continuation": records(pd.DataFrame(ns["_WH_POLE_TRACK_LOG"])),
            "seconds": time.time() - started}


def compare(new_rows, stored, keys):
    """Largest difference of every column between the control's rows and the stored stage-1 rows."""
    import pandas as pd
    new = pd.DataFrame(new_rows)
    if len(new) != len(stored):
        return {"state": "ROW_COUNT_DIFFERS", "rows_new": len(new), "rows_stored": len(stored)}
    new = new.sort_values(list(keys)).reset_index(drop=True)
    stored = stored.sort_values(list(keys)).reset_index(drop=True)
    columns, worst_rel, mismatched = {}, 0., []
    for col in stored.columns:
        if col not in new.columns:
            if stored[col].isna().all():
                columns[col] = {"state": "ALL_MISSING_IN_STORED_AND_NOT_PRODUCED"}
            else:
                columns[col] = {"state": "NOT_IN_NEW"}
                mismatched.append(col)
            continue
        a, b = new[col], stored[col]
        if col in STRING_COLUMNS or b.dtype == object or b.dtype == bool:
            na, nb = a.isna().to_numpy(), b.isna().to_numpy()
            same = bool(np.array_equal(na, nb) and all(str(x) == str(y) for x, y, m in zip(a, b, na) if not m))
            columns[col] = {"kind": "text or flag", "equal": same}
            if not same:
                mismatched.append(col)
            continue
        x, y = pd.to_numeric(a, errors="coerce").to_numpy(float), b.astype(float).to_numpy()
        nx, ny = np.isnan(x), np.isnan(y)
        if not np.array_equal(nx, ny):
            columns[col] = {"kind": "number", "state": "MISSING_VALUES_DIFFER"}
            mismatched.append(col)
            continue
        if nx.all():
            columns[col] = {"kind": "number", "state": "ALL_MISSING_IN_BOTH"}
            continue
        d = np.abs(x[~nx] - y[~nx])
        rel = float(np.max(d/np.maximum(np.abs(y[~nx]), 1e-300)))
        columns[col] = {"kind": "number", "max_abs_difference": float(np.max(d)), "max_relative_difference": rel}
        worst_rel = max(worst_rel, rel)
    return {"state": "COMPARED", "rows": len(new), "columns": columns,
            "largest_relative_difference_of_a_number": worst_rel, "columns_that_differ_in_text_flag_or_missing":
            mismatched}


def control(result):
    out = {}
    stored = stage1_table("waveform_parameter_map.csv")
    out["waveform_parameter_map"] = compare(result["waveform_parameter_map"],
                                            stored[stored.model == "wormhole"],
                                            ("parameter",))
    stored = stage1_table("scan_measurements.csv")
    out["scan_measurements"] = compare(result["scan_measurements"], stored[stored.model == "wormhole"],
                                       ("parameter", "dx_requested", "radius"))
    stored = stage1_table("scan_resolution_and_extraction.csv")
    out["scan_resolution_and_extraction"] = compare(result["scan_resolution_and_extraction"],
                                                    stored[stored.model == "wormhole"],
                                                    ("parameter", "comparison", "dx_a", "radius_a", "dx_b",
                                                     "radius_b"))
    for name, rows in result["wormhole_complex_branches"].items():
        stored = stage1_table(name)
        out[name] = (compare(rows, stored, ("parity", "overtone")) if stored is not None
                     else {"state": "NO_STORED_FILE"})
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--output", type=Path, default=OUT)
    args = ap.parse_args(argv)
    if args.workers > 1:
        with Pool(min(args.workers, len(PRESCRIPTIONS))) as pool:
            results = pool.map(run, PRESCRIPTIONS, chunksize=1)
    else:
        results = [run(p) for p in PRESCRIPTIONS]
    by = {r["prescription"]: r for r in results}
    import pandas
    out = {"what": __doc__.split("\n")[0],
           "source": "baseline/eco-waveform-final.ipynb, cell 33 (the scan) and the declarations listed per run",
           "missing_values": "null = NaN in the notebook's table: not resolved by its measure; never 0",
           "patches": {k: {"replaced": v[0], "replacement": v[1]} for k, v in PATCHES.items()},
           "prescriptions": {k: throat.describe(k) for k in PRESCRIPTIONS},
           "control_against_stage1": control(by["yxm-printed"]),
           "runs": by,
           "is_error_bound": False,
           "provenance": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
                          "pandas": pandas.__version__, "platform": platform.system()}}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n", encoding="utf8",
                           newline="\n")
    for name, c in out["control_against_stage1"].items():
        print(f"control {name}: {c['state']}"
              + (f", largest relative difference {c['largest_relative_difference_of_a_number']:.2e}, differing "
                 f"text/flag/missing columns {c['columns_that_differ_in_text_flag_or_missing']}"
                 if c["state"] == "COMPARED" else ""))
    for p in PRESCRIPTIONS:
        for r in by[p]["waveform_parameter_map"]:
            v = r["classification_with_two_barrier_cavity"]
            print(f"{p:19s} r0/M={r['parameter']:<7g} T_rec={r['T_recurrence']} group delay={r['group_delay']} "
                  f"late residual/BH prompt={r['A_late_residual_over_BH_prompt']:.4g} as written: "
                  f"{r['Echo classification']} (failed: {r['failed_criteria']}); two-barrier cavity: "
                  f"{v['classification']} (failed: {v['failed_criteria']})")
    for p in PRESCRIPTIONS:
        print(p, "poles against the census:", by[p]["distance_from_census_poles"])
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
