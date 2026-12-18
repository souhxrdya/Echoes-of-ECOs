"""Read-only adapter: response-library exports (``eco-analysis-export/0.2``) -> analysis records.

The adapter is the only place where library files are opened.  It reads every file in read-only mode,
re-derives what it can from the arrays themselves, and raises :class:`AdapterError` on any
inconsistency instead of repairing it.  It checks, per entry:

* integrity: the file SHA-256, header and manifest checksums against ``entries-index.json``; every array
  checksum, shape and dtype against the file's manifest (an independent reader, not the library's);
  the index belongs to this catalogue (catalogue SHA-256);
* identity: entry id, model, parameters, state and reasons against ``catalogue.json`` (QH also the library's
  assessment of its two independent-PDE tests); the library point id, the analysis parameter hash and the
  experiment fingerprint recomputed from their definitions;
* experiment: exactly E0 (sigma 4 M, r*_s 55, r*_o 95, unit left-going Gaussian, F_in 1, t0 0, the
  stated time and Fourier conventions); areal radii map to the global tortoise coordinates to 1e-9;
  the interface coordinate follows from the parameter (GS shell, WH throat) or the declared QH plane;
* levels: three ECO and three BH records, coarse to fine, measured refinement ratio 2, distinct record
  ids and arrays, every named check passed and solver OK (an accepted entry with an unusable record is
  a contradiction), coverage of [0, 500]; the common grid is t_k = 0.07 k and reproduces the native
  arrays by the library's cubic-spline rule;
* BH reference: the reference sequence and mode per model (GS: BHGS on the gravastar grid; WH, BS: the
  shared BH sequence; QH: the internal BH stage, bitwise equal to the block BH, with the stored
  correction satisfying record = stage + correction exactly), declared orders;
* residual source: ECO - BH on the common grid (GS, WH, BS); the stored correction (QH);
* modes (GS, WH): VERIFIED_BY_VARIATION with sigma_num equal to the spread of the stored variations, or
  UNQUANTIFIED by the library's rule (every variation converged and lies within 1e-13 |omega| of the root: sigma_num
  is None, an unknown term, never zero, so every comparison with that pole decides nothing), no BH counterpart, not
  exhaustive, inside the searched region; none for BS (withdrawn) and QH (none);
* reflectivity (GS, WH): the stated grid, plane at the interface, at least two distinct variants within
  1e-6, delay states recomputed from R, tau and sigma_tau by the library's rule.

Then the library's own ``audit_export`` is run on the same file as a second, library-side audit.
Inconclusive entries are loaded (they may be displayed) but carry ``usable_for_claims = False``.
"""
from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

import h5py
import numpy as np
from scipy.interpolate import CubicSpline

from . import paths

EXPORT_VERSION = "eco-analysis-export/0.2"
CATALOGUE_VERSION = "eco-response-library/1.1"
LEVELS = ("coarse", "medium", "fine")
COMMON_DT = 0.07
MODELS = ("GS", "WH", "BS", "QH")
PARAM_KEYS = {"GS": {"compactness"}, "WH": {"r0_over_M"}, "BS": {"sigma_c"}, "QH": {"EplM", "gamma"}}
MAIN_PARAM = {"GS": "compactness", "WH": "r0_over_M", "BS": "sigma_c", "QH": "EplM"}
ANALYSIS_NAMES = {"GS": {"compactness": "compactness_M_over_a"}, "WH": {"r0_over_M": "r0_over_M"},
                  "BS": {"sigma_c": "sigma_c"}, "QH": {"EplM": "EplM_hierarchy"}}
DECLARED_ORDER = {"GS": 2, "WH": 4, "BS": 4, "QH": 4, "BH": 4}
BH_SEQUENCE = {"GS": "BHGS", "WH": "BH", "BS": "BH", "QH": "INTERNAL"}
STATES = ("ACCEPTED_V1", "INCONCLUSIVE")
E0 = {"F_in": 1.0, "M_ADM": 1.0, "amplitude": 1.0, "ell": 2, "field": "Q_RW", "initial_direction": "left",
      "observer_global_rstar": 95.0, "physical_fourier_convention": "integral psi(t)*exp(+i*omega*t) dt",
      "polarisation": "axial", "pulse_shape": "exp(-(x-xs)^2/(2*sigma^2)); carrier=0", "sigma": 4.0,
      "source_global_rstar": 55.0, "t0": 0.0, "time_convention": "exp(-i*omega*t)", "units": "G=c=M_ADM=1"}
E0_LIBRARY_FINGERPRINT = "57c7498aa5ead7ce1e40c4cc2193dff20d66bb05c3f34eae6c23b0b04805cb22"
QH_SURFACE_PLANE = -40.0
MODE_REGION = (0.05, 1.0, -0.6)          # library modes.py search region: Re in [0.05, 1], -0.6 <= Im < 0
MODE_EVIDENCE = ("VERIFIED_BY_VARIATION", "UNQUANTIFIED")   # library modes.variation (a NOT_CONVERGED row is refused)
UNQUANTIFIED_SPREAD = 1e-13              # library modes.variation: every variant within 1e-13 |omega| -> UNQUANTIFIED
# library catalogue.qh_assessment: how the original and the like-for-like independent-PDE tests of a QH entry combine
QH_ASSESSMENTS = ("BOTH_TESTS_PASS", "ORIGINAL_TEST_FAILED_BY_DESIGN", "LIKE_FOR_LIKE_FAILED", "UNEXPLAINED")
REFLECTIVITY_GRID = 0.01 + 0.0025 * np.arange(597)
VARIANT_AGREEMENT = 1e-6
DELAY_RULE = {"R_min": 1e-3, "gd_rel": 1e-6, "gd_floor": 1.0}   # library reflection.py delay_states
DELAY_CODES = ("RESOLVED", "UNRESOLVED", "PHASE_ILL_CONDITIONED", "UNDEFINED")


class AdapterError(ValueError):
    """Inconsistent or unexpected library metadata; never repaired silently."""


def canonical_json(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value) -> str:
    return hashlib.sha256(canonical_json(value).encode("utf-8")).hexdigest()


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def tortoise(r: float, M: float = 1.0) -> float:
    return r + 2 * M * math.log(r / (2 * M) - 1)


def library_point_id(model: str, params: dict) -> str:
    """schema.RunSpec.point_id rule, applied to every model (interface_export.library_point_id)."""
    return model.lower() + "-" + digest({"model": model, "params": dict(params)})[:16]


def analysis_param_hash(model: str, params: dict) -> str:
    """Request section 6.3 rule: {family, params} with analysis names and 12 significant digits."""
    names = ANALYSIS_NAMES[model]
    canon = {names[k]: format(float(v), ".12g") for k, v in sorted(params.items()) if k in names}
    payload = json.dumps({"family": model, "params": dict(sorted(canon.items()))}, sort_keys=True,
                         separators=(",", ":"))
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


# ------------------------------------------------------------------------------------------ reader
def _attr_str(value) -> str:
    return value.decode() if isinstance(value, bytes) else str(value)


def _read_node(node, manifest: dict):
    kind = _attr_str(node.attrs["node_type"])
    if kind == "array":
        arr = np.asarray(node[()])
        info = {"sha256": hashlib.sha256(np.ascontiguousarray(arr).tobytes()).hexdigest(),
                "shape": list(arr.shape), "dtype": arr.dtype.str}
        if manifest.pop(node.name, None) != info or _attr_str(node.attrs["sha256"]) != info["sha256"]:
            raise AdapterError(f"array checksum, shape or dtype mismatch at {node.name}")
        if not np.all(np.isfinite(arr)):
            raise AdapterError(f"non-finite values at {node.name}")
        return arr
    if kind == "json":
        raw = _attr_str(node.attrs["value"])
        if manifest.pop(node.name, None) != {"json_sha256": hashlib.sha256(raw.encode()).hexdigest()}:
            raise AdapterError(f"metadata checksum mismatch at {node.name}")
        return json.loads(raw)
    if kind == "mapping":
        if manifest.pop(node.name, None) != {"mapping_keys": sorted(node.keys())}:
            raise AdapterError(f"mapping membership mismatch at {node.name}")
        return {k: _read_node(v, manifest) for k, v in node.items()}
    raise AdapterError(f"unknown node type {kind!r} at {node.name}")


def read_export(path) -> tuple:
    """(header, arrays, sums) after verifying header, manifest and every array checksum (read-only)."""
    with h5py.File(path, "r") as fh:
        if _attr_str(fh.attrs.get("schema_version", "")) != EXPORT_VERSION:
            raise AdapterError(f"{Path(path).name}: not an {EXPORT_VERSION} file")
        sums = {}
        for key in ("header", "manifest"):
            raw = _attr_str(fh.attrs[key])
            got = hashlib.sha256(raw.encode()).hexdigest()
            if got != _attr_str(fh.attrs[key + "_sha256"]):
                raise AdapterError(f"{Path(path).name}: {key} checksum mismatch")
            sums[key] = got
        manifest = json.loads(_attr_str(fh.attrs["manifest"]))
        arrays = _read_node(fh["arrays"], manifest)
        if manifest:
            raise AdapterError(f"{Path(path).name}: manifest lists nodes absent from the file: {sorted(manifest)[:3]}")
        header = json.loads(_attr_str(fh.attrs["header"]))
    return header, arrays, sums


# ------------------------------------------------------------------------------------------ records
@dataclass(frozen=True)
class Mode:
    omega: complex
    sigma_num: Optional[float]     # None: the library's UNQUANTIFIED (variants agree to roundoff), unknown, never zero
    branch_id: str
    family: str
    evidence: str
    selected_index: int
    exhaustive: bool = False
    bh_counterpart: Optional[str] = None

    @property
    def quality(self) -> float:
        return self.omega.real / (2 * abs(self.omega.imag))

    @property
    def decay_time(self) -> float:
        return 1.0 / abs(self.omega.imag)


@dataclass(frozen=True, eq=False)
class ReflectionArray:
    kind: str                     # "interface" or "barrier"
    R: np.ndarray
    variants: Dict[str, np.ndarray]
    tau: np.ndarray
    sigma_tau: np.ndarray
    states: np.ndarray            # per-frequency delay state names
    plane: float
    evidence: str

    @property
    def resolved(self) -> np.ndarray:
        return self.states == "RESOLVED"


@dataclass(frozen=True, eq=False)
class Reflectivity:
    omega: np.ndarray
    interface: ReflectionArray
    barrier: ReflectionArray
    plane: float
    convention: str


@dataclass(eq=False)
class EntryRecord:
    entry_id: str
    model: str
    params: dict
    value: float                  # the varied parameter
    state: str
    reasons: list
    block: str
    usable_for_claims: bool
    experiment: dict
    coordinates: dict
    x_interface: Optional[float]
    interface_kind: str
    t: np.ndarray                 # common grid t_k = 0.07 k
    eco: np.ndarray               # (3, n) coarse, medium, fine
    bh: np.ndarray                # (3, n)
    res: np.ndarray               # (3, n) residual observable: ECO - BH, or the QH stored correction
    residual_source: str
    native: dict                  # native arrays by "<role>_<level>"
    dx: tuple                     # actual dx of the ECO levels
    dx_bh: tuple
    ratio: float
    declared_order: dict          # {"eco", "bh", "residual"}
    bh_reference: dict
    record_ids: dict
    modes: List[Mode]
    modes_status: Optional[str]
    modes_withdrawn: Optional[dict]
    reflectivity: Optional[Reflectivity]
    library_windows: dict         # library per-window evidence (verbatim numbers we use for cross-checks)
    coverage: dict
    not_covered: list
    independent_method: dict
    prescription_domain: Optional[dict]
    provenance: dict
    checks: List[str] = field(default_factory=list)   # the checks this adapter ran and passed
    # QH: the library's assessment of its original and like-for-like independent-PDE tests (catalogue 1.1
    # validation_assessment; response-library/docs/VALIDATION.md section 6); None for the other models
    validation_assessment: Optional[dict] = None

    @property
    def label(self) -> str:
        unit = {"GS": "M/a", "WH": "r0/M", "BS": "sigma_c", "QH": "E_Pl M"}[self.model]
        v = f"1e{math.log10(self.value):.0f}" if self.model == "QH" else f"{self.value:g}"
        return f"{self.model} {unit}={v}"

    @property
    def A_ref(self) -> float:
        """BH prompt peak max|psi_BH| on [100, 190) of the fine BH level (the amplitude reference)."""
        m = (self.t >= 100.0) & (self.t < 190.0)
        return float(np.max(np.abs(self.bh[2][m])))


@dataclass(eq=False)
class Library:
    entries: Dict[str, EntryRecord]
    catalogue_sha256: str
    index_sha256: str
    cross_checks: dict

    def by_model(self, model: str, accepted_only: bool = False) -> List[EntryRecord]:
        rows = [e for e in self.entries.values() if e.model == model and (e.usable_for_claims or not accepted_only)]
        return sorted(rows, key=lambda e: e.value)


# ------------------------------------------------------------------------------------------ checks
def _fail(entry_id: str, message: str):
    raise AdapterError(f"{entry_id}: {message}")


def _check_assessment(eid, model, header, cat, checks) -> Optional[dict]:
    """QH: the library's assessment of the original and like-for-like independent-PDE tests, equal to the
    catalogue's and of a known classification; no other model carries one."""
    assessment = header.get("validation_assessment")
    if model == "QH":
        if (not isinstance(assessment, dict) or assessment != cat.get("validation_assessment")
                or assessment.get("classification") not in QH_ASSESSMENTS):
            _fail(eid, "QH validation assessment missing, unknown or different from the catalogue")
        checks.append(f"QH validation assessment {assessment['classification']} equals the catalogue")
    elif assessment is not None:
        _fail(eid, "a validation assessment outside QH")
    return assessment


def _check_experiment(eid: str, header: dict, cat: dict, checks: list) -> None:
    exp = header["experiment"]
    if exp != E0:
        _fail(eid, f"experiment is not E0: {exp}")
    fp = digest(exp)
    lib_fp = header["identities"]["library_experiment_fingerprint"]
    if not (fp == lib_fp == header["identities"]["library_experiment_fingerprint_recomputed"]
            == cat["experiment_fingerprint"] == E0_LIBRARY_FINGERPRINT):
        _fail(eid, "library experiment fingerprint does not recompute or differs from the catalogue")
    checks.append("experiment E0 and its fingerprint recomputed")
    coords = header["coordinates"]
    for key, glob in (("source", exp["source_global_rstar"]), ("observer", exp["observer_global_rstar"])):
        if coords[f"{key}_global"] != glob:
            _fail(eid, f"{key} global coordinate differs from the experiment")
        r = coords[f"{key}_areal_radius_over_M"]
        if abs(tortoise(r) - glob) > 1e-9:
            _fail(eid, f"{key} areal radius {r} does not map to r* = {glob} within 1e-9")
    checks.append("source and observer areal radii map to r* = 55, 95 within 1e-9")


def _check_interface(eid: str, model: str, params: dict, header: dict, checks: list) -> Optional[float]:
    x = header["x_interface_global"]
    if header["coordinates"].get("x_interface_global") != x:
        _fail(eid, "x_interface_global differs between header and coordinates")
    if model == "BS":
        if header["interface_kind"] != "NO_SHARP_INTERFACE" or x is not None:
            _fail(eid, "BS must have no sharp interface")
        checks.append("BS: no sharp interface")
        return None
    if header["interface_kind"] != "SHARP_INTERFACE" or x is None or not math.isfinite(x):
        _fail(eid, "sharp interface coordinate missing")
    expected = {"GS": lambda: tortoise(1.0 / params["compactness"]),
                "WH": lambda: tortoise(params["r0_over_M"]),
                "QH": lambda: QH_SURFACE_PLANE}[model]()
    if abs(x - expected) > 1e-9:
        _fail(eid, f"interface coordinate {x} differs from its definition {expected}")
    checks.append("interface coordinate recomputed from the parameter (GS shell, WH throat) or QH plane")
    return float(x)


def _check_identity(eid: str, model: str, params: dict, header: dict, cat: dict, row: dict, checks: list) -> None:
    ids = header["identities"]
    pid, ph = library_point_id(model, params), analysis_param_hash(model, params)
    if not (pid == ids["library_point_id"] == cat["identity"]["library_point_id"]
            == row["identities"]["library_point_id"]):
        _fail(eid, "library point id does not recompute")
    if not (ph == ids["analysis_param_hash"] == cat["identity"]["analysis_param_hash"]
            == row["identities"]["analysis_param_hash"]):
        _fail(eid, "analysis parameter hash does not recompute")
    if not (ids["entry_identity_sha256"] == cat["identity"]["entry_identity_sha256"] == row["entry_identity_sha256"]):
        _fail(eid, "entry identity differs from the catalogue or index")
    checks.append("library point id and analysis parameter hash recomputed; entry identity matches")


def _check_levels(eid: str, model: str, header: dict, arrays: dict, accepted: bool, checks: list) -> tuple:
    recs = header["levels"]["records"]
    order = [(r["role"], r["level"]) for r in recs]
    if order != [("eco", lv) for lv in LEVELS] + [("bh", lv) for lv in LEVELS]:
        _fail(eid, f"unexpected level records {order}")
    native = arrays["native"]
    ids = [r["record_id"] for r in recs]
    if len(set(ids)) != len(ids):
        _fail(eid, "record ids are not distinct")
    for r in recs:
        key = f"{r['role']}_{r['level']}"
        t, y = native[key]["t"], native[key]["psi"]
        if hashlib.sha256(np.ascontiguousarray(y).tobytes()).hexdigest() != r["psi_sha256"] or \
                hashlib.sha256(np.ascontiguousarray(t).tobytes()).hexdigest() != r["t_sha256"]:
            _fail(eid, f"{key}: header checksum differs from the array")
        if t.shape != y.shape or t.size != r["n_samples"] or not np.all(np.diff(t) > 0):
            _fail(eid, f"{key}: native time grid inconsistent")
        if t[0] != 0.0 or t[-1] < 500.0:
            _fail(eid, f"{key}: record does not cover [0, 500] from t0 = 0")
        spacing = np.diff(t)
        if np.max(np.abs(spacing - spacing.mean())) > 1e-9 * spacing.mean():
            _fail(eid, f"{key}: native samples are not uniform")
        usable = all(r["checks"].values()) and r.get("solver_status") == "OK"
        if usable != r["usable"]:
            _fail(eid, f"{key}: usable flag contradicts its checks")
        if accepted and not usable:
            _fail(eid, f"{key}: accepted entry with an unusable record")
    for role in ("eco", "bh"):
        rr = [r for r in recs if r["role"] == role]
        dx = [r["actual_dx"] for r in rr]
        dts = [r["dt"] for r in rr]
        ratios = [a / b for a, b in zip(dx, dx[1:])] + [a / b for a, b in zip(dts, dts[1:])]
        if any(abs(q - 2.0) > 1e-9 for q in ratios):
            _fail(eid, f"{role}: refinement ratio is not 2: {ratios}")
        psis = [native[f"{role}_{lv}"]["psi"] for lv in LEVELS]
        for i in range(3):
            for j in range(i + 1, 3):
                if psis[i].shape == psis[j].shape and np.array_equal(psis[i], psis[j]):
                    _fail(eid, f"{role}: levels {LEVELS[i]} and {LEVELS[j]} are identical arrays")
    lv = header["levels"]
    if abs(lv["ratio"] - 2.0) > 1e-9 or abs(lv["ratio_bh"] - 2.0) > 1e-9:
        _fail(eid, "declared ratio is not 2")
    dec = lv["declared_order"]
    if dec["eco"] != DECLARED_ORDER[model] or dec["bh"] != 4 or dec["residual"] != min(dec["eco"], dec["bh"]):
        _fail(eid, f"declared orders {dec} differ from the library's declaration")
    checks.append("three ECO and three BH levels, ratio 2, distinct ids and arrays, checks passed, coverage [0, 500]")
    eco_dx = tuple(r["actual_dx"] for r in recs if r["role"] == "eco")
    bh_dx = tuple(r["actual_dx"] for r in recs if r["role"] == "bh")
    return eco_dx, bh_dx, dict(dec), {f"{r['role']}_{r['level']}": r["record_id"] for r in recs}


def _check_common(eid: str, model: str, arrays: dict, checks: list) -> tuple:
    common = arrays["common"]
    t = common["t"]
    if not np.array_equal(t, COMMON_DT * np.arange(t.size)):
        _fail(eid, "common grid is not t_k = 0.07 k")
    if t[-1] < 500.0:
        _fail(eid, "common grid ends before 500 M")
    keys = ["eco", "bh"] + (["correction"] if model == "QH" else [])
    if model != "QH" and "correction" in common:
        _fail(eid, "a non-QH export carries a stored correction")
    for k in keys:
        if common[k].shape != (3, t.size):
            _fail(eid, f"common {k} has shape {common[k].shape}")
    # the common arrays must be the library's cubic-spline resampling of the native arrays
    worst = 0.0
    for k, role in (("eco", "eco"), ("bh", "bh")) + ((("correction", "correction"),) if model == "QH" else ()):
        for i, lv in enumerate(LEVELS):
            nat = arrays["native"][f"{role}_{lv}"]
            y = CubicSpline(nat["t"], nat["psi"], extrapolate=False)(t)
            scale = max(float(np.max(np.abs(nat["psi"]))), 1e-300)
            worst = max(worst, float(np.max(np.abs(y - common[k][i]))) / scale)
    if not worst <= 1e-12:
        _fail(eid, f"common arrays do not reproduce the native arrays by cubic spline ({worst:.2e})")
    checks.append(f"common grid t_k = 0.07 k reproduces the native arrays by cubic spline (max rel. {worst:.1e})")
    return t, common["eco"], common["bh"], common.get("correction")


def _check_reference(eid: str, model: str, header: dict, arrays: dict, eco, bh, corr, checks: list) -> tuple:
    ref = header["bh_reference"]
    res = header["residual"]
    keys = {"solver", "grid", "dt", "domain", "extraction"}
    if set(ref["match"]) != keys:
        _fail(eid, "BH reference match items incomplete")
    if model == "QH":
        if res["source"] != "STORED_CORRECTION" or corr is None:
            _fail(eid, "QH residual source is not the stored correction")
        if ref["analysis_mode"] != "CO_COMPUTED_SAME_SOLVER" or not all(ref["match"].values()):
            _fail(eid, "QH reference is not co-computed with all five items matched")
        if not all(ref["stage_bitwise_equal_to_block_BH_sequence"].values()):
            _fail(eid, "QH BH stage is not bitwise equal to the block BH")
        if any(v != 0.0 for v in ref["identity_max_abs_psi_minus_stage_minus_correction"]):
            _fail(eid, "QH record != stage + correction")
        for lv in LEVELS:
            nat = arrays["native"]
            if not np.array_equal(nat[f"eco_{lv}"]["psi"], nat[f"bh_{lv}"]["psi"] + nat[f"correction_{lv}"]["psi"]):
                _fail(eid, f"QH {lv}: record is not exactly stage + correction")
        scale = max(float(np.max(np.abs(eco))), 1.0)
        if float(np.max(np.abs(eco - bh - corr))) > 1e-13 * scale:
            _fail(eid, "QH record, stage and correction inconsistent on the common grid")
        checks.append("QH: record = BH stage + stored correction exactly; stage bitwise equal to block BH")
        return np.array(corr, copy=True), "STORED_CORRECTION"
    if res["source"] != "ECO_MINUS_MATCHED_BH":
        _fail(eid, "residual source mislabelled")
    if ref["library_reference"] != BH_SEQUENCE[model]:
        _fail(eid, f"BH reference sequence {ref['library_reference']} != {BH_SEQUENCE[model]}")
    if ref["analysis_mode"] != "MATCHED_RESOLUTION" or ref["library_mode"] != "MATCHED_RESOLUTION_NOT_IDENTICAL_GRID":
        _fail(eid, "unexpected BH reference mode")
    checks.append(f"{model}: residual = ECO - matched BH ({BH_SEQUENCE[model]}) level by level, no cancellation credited")
    return eco - bh, "ECO_MINUS_MATCHED_BH"


def _check_modes(eid: str, model: str, header: dict, cat: dict, checks: list) -> List[Mode]:
    if model in ("BS", "QH"):
        if header["modes"] is not None:
            _fail(eid, f"{model} export carries modes")
        if not header["modes_status"]:
            _fail(eid, f"{model} export lacks a modes status")
        if model == "BS" and not header.get("modes_withdrawn"):
            _fail(eid, "BS modes must be marked withdrawn")
        checks.append(f"{model}: no modes ({header['modes_status'][:40]}...)")
        return []
    rows = header["modes"]["rows"]
    if header["modes"]["sha256"] != cat["modes"]["sha256"]:
        _fail(eid, "modes file checksum differs from the catalogue")
    if len(rows) != len(cat["modes"]["rows"]) or not rows:
        _fail(eid, "mode rows differ from the catalogue")
    out = []
    for row, crow in zip(rows, cat["modes"]["rows"]):
        a, lib = row["analysis_mode_arguments"], row["library_row"]
        w = complex(*a["omega"])
        if complex(*crow["omega"]) != w:
            _fail(eid, f"mode {a['branch_id']}: omega differs from the catalogue")
        if a["evidence"] not in MODE_EVIDENCE or a["bh_counterpart"] is not None or a["exhaustive"]:
            _fail(eid, f"mode {a['branch_id']}: evidence, counterpart or exhaustiveness overstated")
        if (a["ell"], a["polarisation"]) != (2, "axial"):
            _fail(eid, f"mode {a['branch_id']}: not ell = 2 axial")
        if not (MODE_REGION[0] <= w.real <= MODE_REGION[1] and MODE_REGION[2] <= w.imag < 0):
            _fail(eid, f"mode {a['branch_id']}: outside the searched region")
        s = a["sigma_num"]
        if not lib["variation"] or not all(v["converged"] for v in lib["variation"]):
            _fail(eid, f"mode {a['branch_id']}: a variation did not converge")
        spread = max(abs(complex(*v["omega"]) - w) for v in lib["variation"])
        if a["evidence"] == "VERIFIED_BY_VARIATION":
            if s is None or not (math.isfinite(s) and s > 0):
                _fail(eid, f"mode {a['branch_id']}: sigma_num must be finite and positive")
            if abs(spread - s) > max(1e-15, 1e-6 * s):
                _fail(eid, f"mode {a['branch_id']}: sigma_num {s} is not the spread {spread} of its variations")
        elif s is not None or spread > UNQUANTIFIED_SPREAD * abs(w):
            _fail(eid, f"mode {a['branch_id']}: UNQUANTIFIED needs sigma_num None and every variation within "
                       f"{UNQUANTIFIED_SPREAD:g} |omega| (spread {spread:.3e})")
        if not lib.get("continuation_accepted", False):
            _fail(eid, f"mode {a['branch_id']}: continuation not accepted")
        out.append(Mode(w, None if s is None else float(s), a["branch_id"], a["family"], a["evidence"],
                        int(a["selected_index"]), False, None))
    if len({m.branch_id for m in out}) != len(out):
        _fail(eid, "mode branch ids are not unique")
    fams = {m.family for m in out}
    if model == "WH" and fams != {"even", "odd"}:
        _fail(eid, f"WH mode families {fams}")
    n_unq = sum(m.sigma_num is None for m in out)
    checks.append(f"{model}: {len(out) - n_unq} modes VERIFIED_BY_VARIATION, sigma_num = variation spread"
                  + (f"; {n_unq} UNQUANTIFIED, variations within {UNQUANTIFIED_SPREAD:g} |omega|, sigma_num unknown"
                     if n_unq else "") + "; no BH counterpart")
    return out


def delay_states(R: np.ndarray, tau: np.ndarray, sigma: np.ndarray) -> np.ndarray:
    """The library's per-frequency delay-state rule (reflection.delay_states), re-implemented."""
    state = np.full(R.shape, "RESOLVED", dtype=object)
    absR = np.abs(R)
    state[absR < DELAY_RULE["R_min"]] = "PHASE_ILL_CONDITIONED"
    with np.errstate(invalid="ignore"):
        bad = (absR >= DELAY_RULE["R_min"]) & ~(sigma <= DELAY_RULE["gd_rel"] * np.maximum(np.abs(tau), DELAY_RULE["gd_floor"]))
    state[bad] = "UNRESOLVED"
    state[~np.isfinite(tau)] = "UNDEFINED"
    return state


def _check_reflectivity(eid: str, model: str, header: dict, arrays: dict, cat: dict, x_int, checks: list):
    if model in ("BS", "QH"):
        if header["reflectivity"] is not None or "reflectivity" in arrays:
            _fail(eid, f"{model} export carries reflectivity arrays")
        checks.append(f"{model}: no exported reflectivity ({header['reflectivity_status'][:30]}...)")
        return None
    meta, data = header["reflectivity"], arrays["reflectivity"]
    if meta["archive_sha256"] != cat["reflection"]["sha256"]:
        _fail(eid, "reflection archive differs from the catalogue")
    omega = data["omega"]
    if omega.shape != REFLECTIVITY_GRID.shape or np.max(np.abs(omega - REFLECTIVITY_GRID)) > 1e-14:
        _fail(eid, "reflectivity grid is not 0.01 + 0.0025 k")
    plane = meta["planes"]["seam_rstar"]
    if abs(plane - x_int) > 1e-9:
        _fail(eid, f"reflection plane {plane} is not the interface {x_int}")
    arrs = {}
    for key, kind in (("R_interface", "interface"), ("R_barrier", "barrier")):
        m, a = meta["arrays"][key], data[key]
        if m["kind"] != kind or m["plane"] != plane:
            _fail(eid, f"{key}: kind or plane mislabelled")
        if m["evidence"] != "VERIFIED_BY_VARIATION" or m["evidence"] != cat["reflection"]["arrays"][key]["evidence"]:
            _fail(eid, f"{key}: evidence is not VERIFIED_BY_VARIATION")
        variants = a["variants"]
        diffs = [float(np.max(np.abs(variants[n] - a["R"]))) for n in m["variant_order"]]
        if len(diffs) < 2 or max(diffs) > VARIANT_AGREEMENT or all(d == 0.0 for d in diffs):
            _fail(eid, f"{key}: variants do not verify the array ({diffs})")
        if m["independent_max_abs_difference"] is not None and m["independent_max_abs_difference"] > VARIANT_AGREEMENT:
            _fail(eid, f"{key}: independent solver disagrees")
        codes = list(m["tau_state_codes"])
        if codes != list(DELAY_CODES):
            _fail(eid, f"{key}: unexpected delay-state codes {codes}")
        states = delay_states(a["R"], a["tau"], a["sigma_tau"])
        stored = np.array([codes[c] for c in a["tau_state_code"]], dtype=object)
        if not np.array_equal(states, stored):
            _fail(eid, f"{key}: delay states do not recompute from R, tau and sigma_tau")
        if {s: int(np.sum(states == s)) for s in codes} != m["tau_states"]:
            _fail(eid, f"{key}: delay-state counts differ")
        arrs[kind] = ReflectionArray(kind, a["R"], dict(variants), a["tau"], a["sigma_tau"], states.astype(str),
                                     float(plane), m["evidence"])
    checks.append(f"{model}: reflectivity grid, plane at the interface, variants within 1e-6, delay states recomputed")
    return Reflectivity(omega, arrs["interface"], arrs["barrier"], float(plane), meta["convention"])


def _library_windows(header: dict) -> dict:
    lw = header["library_window_entries"]
    dec = lw["decision"]
    out = {"norm_convention": lw["norm_convention"], "observable_resolution": lw["observable_resolution"],
           "windows": {}}
    for name, w in dec.get("windows", {}).items():
        out["windows"][name] = {k: w.get(k) for k in ("residual_relative_budget", "eco_relative_estimate",
                                                       "bh_relative_estimate", "residual_refinement_state", "state",
                                                       "non_subdominant_controls_relative_difference")}
    return out


def _library_audit(path: Path, entry: dict) -> List[str]:
    """Run the library's own audit_export on the same file (second, library-side audit)."""
    from eco_library import interface_export as ie   # read-only use of library code
    header, arrays = ie.read_export(path)
    return ie.audit_export(header, arrays, entry)


def load_entry(path: Path, cat: dict, row: dict, run_library_audit: bool = True) -> EntryRecord:
    path = Path(path)
    eid = path.stem
    checks: List[str] = []
    file_sha = sha256_file(path)
    if file_sha != row["file_sha256"] or row["file"] != path.name:
        _fail(eid, "file checksum differs from entries-index.json")
    header, arrays, sums = read_export(path)
    if sums["header"] != row["header_sha256"] or sums["manifest"] != row["manifest_sha256"]:
        _fail(eid, "header or manifest checksum differs from entries-index.json")
    checks.append("file, header, manifest and every array checksum verified (independent reader)")
    if header["version"] != EXPORT_VERSION or header["entry_id"] != eid or cat["entry_id"] != eid:
        _fail(eid, "version or entry id mismatch")
    model = header["model"]
    if model not in MODELS or model != cat["model"] or model != row["model"]:
        _fail(eid, f"model {model} inconsistent")
    params = header["params"]
    if set(params) != PARAM_KEYS[model] or params != cat["params"] or params != row["params"]:
        _fail(eid, "parameters inconsistent with the catalogue or index")
    if model == "QH" and params["gamma"] != 1.0:
        _fail(eid, "QH gamma must be 1 in version 1")
    state = header["catalogue_state"]
    if state not in STATES or state != cat["state"] or header["catalogue_reasons"] != cat["reasons"] \
            or state != row["catalogue_state"]:
        _fail(eid, f"state {state} inconsistent with the catalogue")
    if state == "INCONCLUSIVE" and not cat["reasons"]:
        _fail(eid, "inconclusive entry without reasons")
    if header["block"] != cat["block"]:
        _fail(eid, "block differs from the catalogue")
    checks.append("entry id, model, parameters, state, reasons and block equal the catalogue and index")
    assessment = _check_assessment(eid, model, header, cat, checks)
    _check_experiment(eid, header, cat, checks)
    x_int = _check_interface(eid, model, params, header, checks)
    _check_identity(eid, model, params, header, cat, row, checks)
    accepted = state == "ACCEPTED_V1"
    dx, dx_bh, dec, rec_ids = _check_levels(eid, model, header, arrays, accepted, checks)
    t, eco, bh, corr = _check_common(eid, model, arrays, checks)
    res, source = _check_reference(eid, model, header, arrays, eco, bh, corr, checks)
    modes = _check_modes(eid, model, header, cat, checks)
    refl = _check_reflectivity(eid, model, header, arrays, cat, x_int, checks)
    if run_library_audit:
        problems = _library_audit(path, cat)
        if problems:
            _fail(eid, f"library audit_export reports: {problems}")
        checks.append("library audit_export: no contradictions")
    return EntryRecord(
        entry_id=eid, model=model, params=dict(params), value=float(params[MAIN_PARAM[model]]), state=state,
        reasons=list(cat["reasons"]), block=header["block"], usable_for_claims=accepted,
        experiment=dict(header["experiment"]), coordinates=dict(header["coordinates"]), x_interface=x_int,
        interface_kind=header["interface_kind"], t=np.array(t), eco=np.array(eco), bh=np.array(bh), res=res,
        residual_source=source, native=arrays["native"], dx=dx, dx_bh=dx_bh, ratio=2.0, declared_order=dec,
        bh_reference={k: header["bh_reference"][k] for k in ("analysis_mode", "library_mode", "library_reference", "match")},
        record_ids=rec_ids, modes=modes, modes_status=header["modes_status"],
        modes_withdrawn=header.get("modes_withdrawn"), reflectivity=refl, library_windows=_library_windows(header),
        coverage=header["coverage"], not_covered=list(header["not_covered"]),
        independent_method=header["independent_method"], prescription_domain=header.get("prescription_domain"),
        provenance={"file": f"response-library/results/entries/{path.name}", "file_sha256": file_sha,
                    "header_sha256": sums["header"], "manifest_sha256": sums["manifest"],
                    "catalogue_entry_identity_sha256": header["identities"]["entry_identity_sha256"]},
        checks=checks, validation_assessment=assessment)


def load_library(entries_dir=None, catalogue=None, index=None, run_library_audit: bool = True,
                 only: Optional[List[str]] = None) -> Library:
    """Load and verify every entry (or the ids in ``only``); cross-check the entries against each other."""
    entries_dir = Path(entries_dir or paths.ENTRIES_DIR)
    catalogue = Path(catalogue or paths.CATALOGUE)
    index = Path(index or paths.ENTRIES_INDEX)
    cat = json.loads(catalogue.read_text(encoding="utf8"))
    idx = json.loads(index.read_text(encoding="utf8"))
    cat_sha = sha256_file(catalogue)
    if cat.get("catalogue_version") != CATALOGUE_VERSION:
        raise AdapterError(f"catalogue version {cat.get('catalogue_version')} is not {CATALOGUE_VERSION}")
    if idx.get("version") != EXPORT_VERSION or idx.get("catalogue_sha256") != cat_sha:
        raise AdapterError("entries-index.json does not belong to this catalogue")
    cat_entries = {e["entry_id"]: e for e in cat["entries"]}
    files = {p.stem: p for p in entries_dir.glob("*.h5")}
    if set(files) != set(cat_entries) or set(idx["exports"]) != set(cat_entries):
        raise AdapterError("entry files, index and catalogue list different entries")
    wanted = sorted(cat_entries) if only is None else list(only)
    entries = {eid: load_entry(files[eid], cat_entries[eid], idx["exports"][eid], run_library_audit) for eid in wanted}
    cross = _cross_checks(entries)
    return Library(entries, cat_sha, sha256_file(index), cross)


def _cross_checks(entries: Dict[str, EntryRecord]) -> dict:
    """Checks across entries: one experiment, unique identities, and one shared BH sequence (WH, BS, QH)."""
    out = {}
    pids = [e.provenance["catalogue_entry_identity_sha256"] for e in entries.values()]
    if len(set(pids)) != len(pids):
        raise AdapterError("two entries share an entry identity")
    shared = [e for e in entries.values() if e.model in ("WH", "BS", "QH")]
    if len(shared) >= 2:
        ref = shared[0]
        worst = 0.0
        for e in shared[1:]:
            if e.t.shape == ref.t.shape and np.array_equal(e.t, ref.t):
                worst = max(worst, float(np.max(np.abs(e.bh - ref.bh))))
            else:
                raise AdapterError("WH/BS/QH entries do not share one common grid")
        out["shared_bh_max_abs_difference"] = worst
        if worst > 0.0:
            raise AdapterError(f"the BH reference of WH/BS/QH entries differs between entries ({worst:.2e})")
        out["shared_bh"] = "the BH reference levels of every WH, BS and QH entry are bitwise identical"
    return out
