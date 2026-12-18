"""What the throat correction changed: the regenerated library against the historical one (docs/JUNCTION.md
section 7, docs/RESULTS.md "Wormhole: corrected throat junction").

The historical library is the one built with the printed throat coefficient Lambda_old = +2(r0 - M)/r0^2
(results/historical/wh-yxm-printed: its catalogue, the four WH entry files and the check files that depended on the
WH records).  The regenerated library uses the perfect-fluid shell, Lambda = -2(r0 - 2M)/r0^2.  This script compares
the two and writes results/checks/wh-junction-impact.json:

* every entry: the state, the reasons, the window norms of the observable, the error budgets and the observed orders,
  old and new;
* the WH entries: the change of the BH-subtracted residual (relative L2 difference of the fine residuals on the common
  grid, per window), the BH reference arrays (unchanged physics: their largest difference), the verified poles, the
  interface reflection (largest change of R_interface and of |R_interface|, the barrier reflection unchanged), the
  transfer gate and the record-length numbers;
* the GS, BS and QH entries: the largest relative difference over every number of the catalogue entry that is not
  provenance (file names, checksums, identities, timestamps), and, with --old-entries-from-git COMMIT, the largest
  difference of every stored array against the entry files of that commit.  The throat coefficient enters no GS, BS
  or QH computation, so these differences show what regenerating the library changes by itself; the historical
  results were computed on another computer (Linux, CPython 3.10.12) than the current ones (docs/VALIDATION.md,
  section 8).

Nothing here is an error bound: the numbers are differences between two computations.

  python scripts/studies/wh_junction_impact.py [--old-entries-from-git 6bc7590] [--output results/checks/wh-junction-impact.json]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
HIST = ROOT/"results"/"historical"/"wh-yxm-printed"
NEW = ROOT/"results"
WINDOWS = {"prompt": (100., 190.), "ringdown": (150., 190.), "late": (190., 500.), "full": (100., 500.)}
PROVENANCE_WORDS = ("sha256", "file", "identity", "archive", "commit", "utc", "timestamp", "path", "hash", "producer",
                    "provenance", "platform", "python", "numpy", "scipy", "h5py", "fingerprint", "generated", "records")


def _sha(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _rel(path: Path) -> str:
    return Path(path).resolve().relative_to(ROOT).as_posix()


def _numbers(obj, path=""):
    """(path, float) for every number in a JSON value, skipping provenance keys."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            if any(w in k.lower() for w in PROVENANCE_WORDS):
                continue
            yield from _numbers(v, f"{path}/{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _numbers(v, f"{path}[{i}]")
    elif isinstance(obj, bool) or obj is None:
        return
    elif isinstance(obj, (int, float)):
        yield path, float(obj)


def _strings(obj, path=""):
    if isinstance(obj, dict):
        for k, v in obj.items():
            if any(w in k.lower() for w in PROVENANCE_WORDS):
                continue
            yield from _strings(v, f"{path}/{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _strings(v, f"{path}[{i}]")
    elif isinstance(obj, (str, bool)) or obj is None:
        yield path, obj


def numeric_difference(old: dict, new: dict, top=5) -> dict:
    a, b = dict(_numbers(old)), dict(_numbers(new))
    common = sorted(set(a) & set(b))
    diffs = []
    for p in common:
        x, y = a[p], b[p]
        if x == y:
            continue
        diffs.append((abs(x-y)/max(abs(x), abs(y), 1e-300), p, x, y))
    diffs.sort(reverse=True)
    sa, sb = dict(_strings(old)), dict(_strings(new))
    changed_text = sorted(p for p in set(sa) & set(sb) if sa[p] != sb[p])
    only_old, only_new = sorted(set(a)-set(b)), sorted(set(b)-set(a))   # numbers held by one version only
    return {"numbers_compared": len(common), "numbers_identical": len(common)-len(diffs),
            "only_old": len(only_old), "only_new": len(only_new),
            "only_old_paths": only_old[:20], "only_new_paths": only_new[:20],
            "max_relative_difference": diffs[0][0] if diffs else 0.,
            "largest": [{"path": p, "old": x, "new": y, "relative": r} for r, p, x, y in diffs[:top]],
            "text_fields_changed": changed_text[:20]}


def window_norms(entry):
    res = entry.get("observable_resolution") or {}
    return {w: {"norm_L2": (res.get(w) or {}).get("norm_L2"),
                "budget_fraction_of_norm": (res.get(w) or {}).get("budget_fraction_of_norm"),
                "state": (res.get(w) or {}).get("state")} for w in WINDOWS}


def orders(entry):
    return {seq: {w: (v.get(w) or {}).get("p_observed") for w in ("late", "full")}
            for seq, v in (entry.get("refinement") or {}).items()}


def mode_rows(entry):
    modes = entry.get("modes") or {}
    return [{"branch": r.get("branch_id", "").split("@")[0], "family": r.get("family"), "omega": r.get("omega"),
             "evidence": r.get("export_evidence") or r.get("numerical_evidence"), "sigma_num": r.get("sigma_num")}
            for r in modes.get("rows") or []]


def residual_change(old_h5: Path, new_h5: Path) -> dict:
    with h5py.File(old_h5, "r") as fo, h5py.File(new_h5, "r") as fn:
        to, tn = fo["arrays/common/t"][:], fn["arrays/common/t"][:]
        if to.shape != tn.shape or np.max(np.abs(to-tn)) > 1e-9:
            raise ValueError(f"{new_h5.name}: the common grids differ")
        ro = fo["arrays/common/eco"][2]-fo["arrays/common/bh"][2]
        rn = fn["arrays/common/eco"][2]-fn["arrays/common/bh"][2]
        out = {}
        for w, (a, b) in WINDOWS.items():
            m = (to >= a) & (to <= b)
            no, nn = float(np.linalg.norm(ro[m])), float(np.linalg.norm(rn[m]))
            out[w] = {"old_norm": no, "new_norm": nn, "relative_difference": float(np.linalg.norm(rn[m]-ro[m])/no)}
        bh = float(np.max(np.abs(fo["arrays/common/bh"][:]-fn["arrays/common/bh"][:])))
        bh_native = max(float(np.max(np.abs(fo[f"arrays/native/bh_{lv}/psi"][:]-fn[f"arrays/native/bh_{lv}/psi"][:])))
                        for lv in ("coarse", "medium", "fine"))
        Ro, Rn = fo["arrays/reflectivity/R_interface/R"][:], fn["arrays/reflectivity/R_interface/R"][:]
        Bo, Bn = fo["arrays/reflectivity/R_barrier/R"][:], fn["arrays/reflectivity/R_barrier/R"][:]
        om = fn["arrays/reflectivity/omega"][:]
        k = int(np.argmax(np.abs(np.abs(Rn)-np.abs(Ro))))
        refl = {"R_interface_max_abs_change": float(np.max(np.abs(Rn-Ro))),
                "abs_R_interface_max_change": float(np.abs(Rn[k])-np.abs(Ro[k])), "at_M_omega": float(om[k]),
                "abs_R_interface_old_range": [float(np.min(np.abs(Ro))), float(np.max(np.abs(Ro)))],
                "abs_R_interface_new_range": [float(np.min(np.abs(Rn))), float(np.max(np.abs(Rn)))],
                "R_barrier_max_abs_change": float(np.max(np.abs(Bn-Bo)))}
    return {"residual_fine": out, "bh_reference_max_abs_difference": {"common": bh, "native": bh_native},
            "reflection": refl}


def array_difference(old_h5: Path, new_h5: Path) -> dict:
    """Largest difference over every array the two files share (relative to the old array's largest value)."""
    rows = {}
    with h5py.File(old_h5, "r") as fo, h5py.File(new_h5, "r") as fn:
        names = []
        fo.visititems(lambda n, o: names.append(n) if isinstance(o, h5py.Dataset) else None)
        for n in names:
            if n not in fn:
                rows[n] = "MISSING_IN_NEW"
                continue
            a, b = fo[n][()], fn[n][()]
            if not (np.issubdtype(np.asarray(a).dtype, np.number) and np.shape(a) == np.shape(b)):
                rows[n] = "IDENTICAL" if np.array_equal(a, b) else "DIFFERENT_NON_NUMERIC_OR_SHAPE"
                continue
            d = float(np.max(np.abs(np.asarray(b)-np.asarray(a)))) if np.size(a) else 0.
            rows[n] = {"max_abs_difference": d, "relative_to_max_abs": d/max(float(np.max(np.abs(a))), 1e-300)}
    numeric = [v["relative_to_max_abs"] for v in rows.values() if isinstance(v, dict)]
    return {"arrays_compared": len(rows), "arrays_bitwise_identical": sum(isinstance(v, dict) and
                                                                         v["max_abs_difference"] == 0. for v in rows.values()),
            "max_relative_difference": max(numeric) if numeric else None,
            "non_numeric": {k: v for k, v in rows.items() if not isinstance(v, dict)}}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--old-entries-from-git", metavar="COMMIT",
                    help="also compare the GS, BS and QH entry files with those of this commit (git show)")
    ap.add_argument("--output", type=Path, default=ROOT/"results"/"checks"/"wh-junction-impact.json")
    args = ap.parse_args(argv)
    old_cat = json.loads((HIST/"catalogue.json").read_text(encoding="utf8"))
    new_cat = json.loads((NEW/"catalogue.json").read_text(encoding="utf8"))
    old = {e["entry_id"]: e for e in old_cat["entries"]}
    new = {e["entry_id"]: e for e in new_cat["entries"]}
    if set(old) != set(new):
        raise SystemExit(f"the catalogues hold different entries: {sorted(set(old) ^ set(new))}")
    out = {"study": "wh-junction-impact", "version": 1, "is_error_bound": False,
           "old": {"catalogue": _rel(HIST/"catalogue.json"), "sha256": _sha(HIST/"catalogue.json"),
                   "throat": "Lambda_old = +2(r0 - M)/r0^2 (prescription yxm-printed)"},
           "new": {"catalogue": _rel(NEW/"catalogue.json"), "sha256": _sha(NEW/"catalogue.json"),
                   "throat": "Lambda = -2(r0 - 2M)/r0^2 (perfect-fluid shell, production)"},
           "windows_M": {k: list(v) for k, v in WINDOWS.items()}, "entries": {}}
    tmp = Path(tempfile.mkdtemp(prefix="wh-impact-")) if args.old_entries_from_git else None
    for eid in sorted(new):
        o, n = old[eid], new[eid]
        row = {"model": n["model"], "state": {"old": o["state"], "new": n["state"]},
               "reasons": {"old": o.get("reasons"), "new": n.get("reasons")},
               "window_norms": {"old": window_norms(o), "new": window_norms(n)},
               "observed_orders": {"old": orders(o), "new": orders(n)}}
        if n["model"] == "WH":
            new_file = NEW/"entries"/f"{eid}.h5"
            old_file = HIST/"entries"/f"{eid}.h5"
            row["arrays"] = {"old_file": _rel(old_file), "old_sha256": _sha(old_file),
                             "new_file": _rel(new_file), "new_sha256": _sha(new_file),
                             **residual_change(old_file, new_file)}
            row["modes"] = {"old": mode_rows(o), "new": mode_rows(n)}
            row["transfer"] = {k: {"state": e.get("transfer", {}).get("state"),
                                   "max_ratio_to_combined_budget_late_full":
                                       (e.get("independent_method") or {}).get("max_ratio_to_combined_budget_late_full")}
                               for k, e in (("old", o), ("new", n))}
            row["record_length"] = {k: {x: (e.get("coverage") or {}).get("record_length", {}).get(x)
                                        for x in ("slowest_decay_time_M", "round_trip_M", "decay_times_in_520M")}
                                    for k, e in (("old", o), ("new", n))}
            row["not_covered"] = {"old": o.get("not_covered"), "new": n.get("not_covered")}
        else:
            row["catalogue_entry_difference"] = numeric_difference(o, n)
            if tmp is not None:
                rel = f"response-library/results/entries/{eid}.h5"
                blob = subprocess.run(["git", "show", f"{args.old_entries_from_git}:{rel}"], cwd=ROOT,
                                      capture_output=True, check=True).stdout
                old_file = tmp/f"{eid}.h5"
                old_file.write_bytes(blob)
                row["entry_file_difference"] = {"old": f"git {args.old_entries_from_git}:{rel}",
                                                "old_sha256": hashlib.sha256(blob).hexdigest(),
                                                **array_difference(old_file, NEW/"entries"/f"{eid}.h5")}
        out["entries"][eid] = row
        print(eid, row["state"], flush=True)
    others = [r for r in out["entries"].values() if r["model"] != "WH"]
    out["summary"] = {
        "states_changed": {k: v["state"] for k, v in out["entries"].items() if v["state"]["old"] != v["state"]["new"]},
        "non_wh_catalogue_max_relative_difference": max(r["catalogue_entry_difference"]["max_relative_difference"]
                                                        for r in others),
        "non_wh_entry_file_max_relative_difference": (max(r["entry_file_difference"]["max_relative_difference"] or 0.
                                                          for r in others) if tmp is not None else None),
        "wh_late_residual_relative_change": {k: v["arrays"]["residual_fine"]["late"]["relative_difference"]
                                             for k, v in out["entries"].items() if v["model"] == "WH"},
        "wh_bh_reference_max_abs_difference": max(v["arrays"]["bh_reference_max_abs_difference"]["native"]
                                                  for v in out["entries"].values() if v["model"] == "WH")}
    src = Path(__file__).read_bytes()
    out["producer"] = {"script": "scripts/studies/wh_junction_impact.py", "sha256": hashlib.sha256(src).hexdigest(),
                       "old_entries_from_git": args.old_entries_from_git}
    args.output.write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False)+"\n", encoding="utf8", newline="\n")
    print(json.dumps(out["summary"], indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
