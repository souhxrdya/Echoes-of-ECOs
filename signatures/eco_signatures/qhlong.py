"""Packet-local validation of the long QH record (targeted addition, not version 1).

Record: QH E_Pl M = 1e8, gamma = 1, experiment E0, to 1000 M (scripts/qh_long_record.py): the library's
run_quantum_horizon with the plane-wave Jost start at x_R = 600 and the Jost data at the reconstruction's own FFT
nodes (d_omega = 2 pi / (nfft dt) = 0.00137, pi / d_omega = 2294 M), so that the weak reflection of the start plane
(lags 2 (x_R - 95) = 1010 M and up to 2 x_R + TAU_B_MAX = 1400 M) stays after the record.  The earlier construction on
the library's default grid (pi / d_omega = 883 M) folded those copies back into the record; it is kept only as a
descriptive demonstration (aliasing_demonstration), never as a budget term.  The x_R artefact controls (coarse
records with the plane-wave start at x_R = 200, the library's production value, and 300, otherwise the production
construction) locate the start-plane copies inside the record (artefact_controls, descriptive, no budget term).
Every statement is made per packet, in
a packet-local window, with separate uncertainty terms; nothing from the E0 budget (windows ending at 500 M) is used
and no packet count is assumed.

Record identity.  A record is refused unless it is what it claims to be: every check passed, solver status OK,
E_Pl M = 1e8 and gamma = 1, the settings of its level or of its variant (declared changes exactly), the FFT-node
construction with its level's nfft and a passed alias guard, coverage of the analysis grid with finite values,
record = stage + correction, and the code identity of the current scripts and library files (a record produced by
another version of qh_long_record.py, qh_long_controls.py, quantum_horizon.py or reflection.py is stale).

Endpoints (``endpoints``), one convention with four separate quantities:
(a) record coverage [0, t_end]: the declared record length (t_end = 1000 M), validated: every record read starts at 0
    and its last native sample lies within one native step of t_end;
(b) envelope samples: the analysis grid (step DT) runs to the last grid time inside every record read (999.95 M), so
    the envelopes near the end of the search interval are built from samples on both sides of it;
(c) packet search interval [T_ONSET, t_end - RECORD_EDGE_M] = [198, 985] M: a packet is a separated envelope maximum
    inside it, and no window edge lies beyond its end.  The record's last RECORD_EDGE_M (15 M) are its one edge zone,
    excluded once, from the record's own end (as for the E0 records, signatures.py and pulses.py);
(d) record-edge sensitivity: the envelope variant recomputed from the record cut at the end of (c), a method variant
    of the amplitude, peak time and FWHM (``observables``, edge_cut).
Before this convention the analysis grid itself ended at 985 M (a literal) and the search removed RECORD_EDGE_M a
second time, so packets were searched only to 970 M while 985 M was stated.

Packet windows.  Packets are the separated maxima of the crest envelope of the production fine correction inside the
search interval (c), the envelope built from the samples (b); window k runs between the envelope minima on either
side (the last to the end of the search interval, or to the valley before a separated maximum beyond it).
Observables per packet: peak amplitude and time of the analytic envelope (refined), energy-weighted centroid time,
local energy, envelope FWHM, and the ratios and spacings to the previous packet.

Uncertainty terms of each observable, kept apart:
* refinement    - the three production levels (evidence.scalar_uncertainty; NON_ASYMPTOTIC = descriptive);
* construction  - each construction control (scripts/qh_long_controls.py) against its own base at the same level,
                  grouped by the construction factor it varies (Jost integration step; computational plane; frequency
                  grid: FFT length x2, low-frequency sampling, spectral cutoff 2.0; time step; domains: right, left,
                  source record).  Variants of one factor measure the same error and are combined by their maximum,
                  the factors are summed; the plain sum over every variant is reported beside it;
* start         - the Jost start condition and radius: the improved outgoing-series start at r* = 1300 (r(r*) of
                  the frozen inverse saturates near 1402) and the plane-wave start at 1200, both alias-free on an FFT
                  grid of twice the length, each against the x_R = 600 production at the same level (the larger);
* independent   - the library's independent causal PDE (no Jost data, no transfer function), finest dx, against the
                  production fine level (a method difference that includes the independent solver's own error,
                  whose refinement indicator is reported beside it);
* interpolation - the observable on the fine record's own time grid against the analysis grid;
* method        - envelope construction and window choice: for amplitude, t_peak and fwhm the log-parabolic
                  envelope, the record cut RECORD_EDGE_M earlier and the window-local (isolation) envelope on the
                  adopted window and on a declared set of other windows (``isolation_windows``: each edge moved by
                  +-QH_ISOLATION_EDGE_SHIFT_CARRIER carrier periods, an edge at the record end inward only, and the
                  windows between the valleys of the alternative envelopes); windows shrunk by 20% at each end for
                  energy and centroid.
A packet is *supported* when its crest exceeds K_FLOOR x the local uncertainty at its peak (refinement +
construction + start + independent + interpolation + the record's pre-onset non-causal floor), it is present in
every construction, and every term is quantified; otherwise the reason is stated.

Refinement in uncertainties and decisions (evidence.decide: a NON_ASYMPTOTIC level spread is descriptive, never an
uncertainty).  Each observable's ``total`` is its decision uncertainty (``_totals``): the refinement estimate plus the
other terms when its ladder is CONVERGED (refinement_mode ESTIMATE, as before); the other terms alone when it is
NON_ASYMPTOTIC (LEVELS: the level values in its refinement record carry the refinement variation, and
total_with_descriptive_spread keeps the sum with the descriptive spread as a record); None when UNQUANTIFIED.  Ratios
and spacings to the previous packet propagate the same way (``_ratio``, ``_spacing``: ESTIMATE, both ladders
CONVERGED, from the totals; LEVELS from the non-refinement totals, with the ratio or spacing on each level in
value_levels).  The local support test (``local_support``) follows the local refinement ladder at the peak: CONVERGED,
crest / (refinement estimate + the other local terms) >= K_FLOOR, as before; NON_ASYMPTOTIC, the crest of each level's
correction over the peak region against K_FLOOR x the other local terms alone, supported only when every level passes
(LEVEL_DEPENDENT otherwise: not supported, not decisive); UNQUANTIFIED, not supported.

Two recurrence checks are kept separate:
* identity   - the loop L applied to the complete record (c = c_1 + L*c) checks the geometric-series structure of the
               construction; it uses the packet itself;
* prediction - packet k+1 predicted from the record before the valley preceding it (earlier packets only), compared in
               window k+1.  The mismatch max|c - prediction| / max|c| is evaluated on every level, and its sensitivity
               (max_mismatch_controls) is the same prediction made on the construction controls (grouped as above),
               the start-condition variants, the independent solver and the fine record's native grid, each against
               its reference.  Status (basis COMPLETE when every term is known): PASS when every level plus that
               sensitivity is within LOOP_IDENTITY_MAX; FAIL only when every level exceeds it by more than the
               sensitivity; otherwise NOT_DECISIVE (with a term unknown, the levels alone decide a PASS on a
               REFINEMENT_ONLY basis).  The peak-time shift and the amplitude ratio are descriptive (they carry the
               direct term and the part of the loop kernel shorter than the distance to the cut); their refinement
               modes are labelled (with LEVELS, uncertainty_dt contains a descriptive level spread; it decides nothing).
Both are internal consistency of the prescription's construction; neither is an independent physical validation.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Dict, Optional

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.signal import find_peaks, hilbert

from . import RULES_VERSION, __version__, paths, rules
from .evidence import (ESTIMATE, LEVEL_DEPENDENT, LEVELS as BY_LEVELS, decide, forward_status, ladder_levels,
                       refinement_mode, scalar_uncertainty)      # BY_LEVELS: the refinement mode; LEVELS below names the levels

ROOT = paths.EXTRA_RUNS
LEVELS = ("coarse", "medium", "fine")
PROD = {lv: ROOT / "qh-long" / f"qh-EplM-1e+08-T1000-{lv}-xR600-fftgrid.npz" for lv in LEVELS}
DEFAULT_GRID_DEMO = ROOT / "qh-long" / "qh-EplM-1e+08-T1000-medium-xR600.npz"   # earlier default-grid construction
ARTEFACT_CONTROLS = {200.0: ROOT / "qh-long" / "qh-EplM-1e+08-T1000-coarse-fftgrid.npz",       # the library's x_R
                     300.0: ROOT / "qh-long" / "qh-EplM-1e+08-T1000-coarse-xR300-fftgrid.npz"}
CTRL_DIR = ROOT / "qh-long-controls"
SCRIPTS = {"record_script_sha256": paths.STAGE_ROOT / "scripts" / "qh_long_record.py",
           "controls_script_sha256": paths.STAGE_ROOT / "scripts" / "qh_long_controls.py"}
LIBRARY_FILES = {"quantum_horizon_sha256": paths.LIBRARY_ROOT / "eco_library" / "quantum_horizon.py",
                 "reflection_sha256": paths.LIBRARY_ROOT / "eco_library" / "reflection.py"}
CONSTRUCTION_GROUPS = {"jost_integration": ("jost_step",), "computational_plane": ("plane50",),
                       "frequency_grid": ("fftgrid2", "lowfreq", "cutoff2"), "time_step": ("half_dt",),
                       "domains": ("right_dom", "left_dom", "source_rec")}
CONSTRUCTION = tuple(v for g in CONSTRUCTION_GROUPS.values() for v in g)
START = ("series1300", "radius1200")
INDEPENDENT = ("0.05", "0.025", "0.0125")
PARAMS = {"EplM": 1e8, "gamma": 1.0}
LEVEL_DX = {"coarse": 0.2, "medium": 0.1, "fine": 0.05}
NFFT = {"coarse": 32768, "medium": 65536, "fine": 131072}     # the library's default length for each level
OMEGA_MAX = 1.5
OMEGA_GRID_N = 1095
TAU_B_MAX = 200.0
DEFAULT_GRID_DOMEGA = 0.0035560859188544   # the library's default QH grid spacing above omega = 0.05 (demonstration)
OBSERVER, SOURCE, SURFACE, SIGMA = 95.0, 55.0, -40.0, 4.0
EXPECTED = {"t_end": 1000.0, "scattering_x_right": 600.0, "surface": SURFACE, "x_left": -480.0, "x_right": 640.0,
            "source_t_end": 1150.0, "source_x_left": -600.0, "cfl": 0.35, "sample_every": 2, "sigma": SIGMA,
            "source_global": SOURCE, "observer_global": OBSERVER, "scattering_step": 0.02}
INDEPENDENT_SETTINGS = {"t_end": 1000.0, "surface": SURFACE, "observer": OBSERVER, "source_global": SOURCE,
                        "sigma": SIGMA, "x_right": 620.0}
CHANGES = {      # what each control run must declare (scripts/qh_long_controls.py VARIANTS)
    "base": {}, "jost_step": {"scattering_step": 0.01}, "plane50": {"surface": -50.0},
    "fftgrid2": {"_nfft_factor": 2}, "lowfreq": {"_low": "default_geometric"}, "cutoff2": {"_omega_max": 2.0},
    "half_dt": {"cfl": 0.175, "sample_every": 4}, "right_dom": {"x_right": 700.0},
    "left_dom": {"x_left": -530.0, "source_x_left": -650.0},
    "source_rec": {"source_t_end": 1300.0, "source_x_left": -700.0, "x_right": 700.0},
    "radius1200": {"scattering_x_right": 1200.0, "x_right": 1240.0, "_nfft_factor": 2},
    "series1300": {"_start": "series", "scattering_x_right": 1300.0, "x_right": 1340.0, "_nfft_factor": 2}}
DT = 0.07
T_ONSET = SOURCE + OBSERVER - 2 * SURFACE - rules.ONSET_N_DEFAULT * SIGMA        # t_c(8) = 198 M
CARRIER = 2 * math.pi / 0.31


def _sha(p: Path) -> str:
    """sha256 of a file's bytes (the binary records)."""
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _src_sha(p: Path) -> str:
    """Line-ending independent sha256 of a source file (LF-normalized): the published code identity."""
    return hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def _source_variants(p: Path) -> set:
    """sha256 of a source file as checked out, with LF and with CRLF line endings: git (core.autocrlf) converts line
    endings on checkout, so a record made from the same source with other line endings is the same code."""
    lf = p.read_bytes().replace(b"\r\n", b"\n")
    return {hashlib.sha256(x).hexdigest() for x in (p.read_bytes(), lf, lf.replace(b"\n", b"\r\n"))}


def current_code() -> dict:
    """LF-normalized sha256 of the scripts and library files that produce the long records (the staleness
    reference; a record's stored hashes are compared line-ending independently, ``_check_identity``)."""
    return {**{k: _src_sha(p) for k, p in SCRIPTS.items()}, **{k: _src_sha(p) for k, p in LIBRARY_FILES.items()}}


def _failed_checks(checks) -> list:
    """A check counts as passed only when it is True or a dict with passed True (None or missing is a failure); a
    missing, empty or non-dict check set fails as a whole ('<no checks recorded>': unknown is never passed; the
    package's one definition, numerics.failed_checks; re-audit F6)."""
    from .numerics import failed_checks
    return failed_checks(checks)


def _check_identity(name: str, d: dict, script_key: str, nfft: Optional[int], low: bool = False,
                    omega_max: float = OMEGA_MAX, production: bool = False) -> None:
    """Code identity (current scripts and library) and, for Jost-based records, the FFT-node construction."""
    code = d.get("code") or {}
    files = {"script_sha256": SCRIPTS[script_key], **LIBRARY_FILES}
    stale = sorted(k for k, f in files.items() if code.get(k) not in _source_variants(f))
    if stale:
        raise ValueError(f"{name}: produced by other code than the current scripts and library (stale: {stale})")
    if nfft is None:
        return
    c = d.get("construction") or {}
    s = d["settings"]
    dt = s["cfl"] * float(d.get("dx", s.get("dx", 0.0))) * s["sample_every"]
    want_dw = 2 * math.pi / (nfft * dt)
    bad = []
    if c.get("jost_grid") != ("fft_nodes_with_default_low" if low else "fft_nodes"):
        bad.append(f"jost_grid {c.get('jost_grid')}")
    if c.get("nfft") != nfft or (production and c.get("nfft_used") != nfft) or (not production and d.get("nfft") != nfft):
        bad.append(f"nfft {c.get('nfft')} / {c.get('nfft_used', d.get('nfft'))} != {nfft}")
    if not (c.get("alias_guard") or {}).get("passed"):
        bad.append("alias guard not passed")
    if c.get("d_omega") is None or abs(c["d_omega"] / want_dw - 1) > 1e-6:
        bad.append(f"d_omega {c.get('d_omega')} != 2 pi / (nfft dt) = {want_dw}")
    if c.get("omega_max") is None or not (omega_max - want_dw <= c["omega_max"] <= omega_max + 1e-12):
        bad.append(f"omega_max {c.get('omega_max')} is not the last node <= {omega_max}")
    off = c.get("fft_node_max_relative_offset" if production else "last_node_relative_offset")
    if off is None or off > 1e-9:
        bad.append(f"FFT nodes and Jost grid differ by {off}")
    if production and c.get("omega_grid_n") != OMEGA_GRID_N:
        bad.append(f"omega_grid_n {c.get('omega_grid_n')} != {OMEGA_GRID_N}")
    if bad:
        raise ValueError(f"{name}: construction is not the declared FFT-node grid: {bad}")


def _load(p: Path, t: np.ndarray, expect_settings: Optional[dict] = None, level: Optional[str] = None,
          variant: Optional[str] = None, identity: bool = True) -> dict:
    """Load one long-QH record and refuse it unless it is what it claims to be (module doc).  ``identity=False``
    skips the code and construction identity (only for the descriptive default-grid demonstration)."""
    z = np.load(p)
    d = json.loads(str(z["detail"]))
    bad = _failed_checks(d.get("checks"))
    if bad:
        raise ValueError(f"{p.name}: checks not passed {bad}")
    if variant is None:
        # a qh_long_record.py record (production, x_R artefact control, default-grid demonstration) records the
        # library's solver status: it must be OK, and a missing status is not OK (re-audit F6)
        if d.get("solver_status") != "OK":
            raise ValueError(f"{p.name}: solver status {d.get('solver_status', '<not recorded>')!r}, not OK")
    elif "solver_status" in d and d["solver_status"] != "OK":
        # a qh_long_controls.py record (variant set) records the library's checks without a solver status: the only
        # records allowed to omit it
        raise ValueError(f"{p.name}: solver status {d.get('solver_status')!r}, not OK")
    if d.get("params") != PARAMS:
        raise ValueError(f"{p.name}: parameters {d.get('params')} are not {PARAMS}")
    s = d["settings"]
    if variant is not None:
        if d.get("variant") != variant:
            raise ValueError(f"{p.name}: variant {d.get('variant')} is not {variant}")
        if variant == "independent":
            if level is not None and abs(float(d.get("dx", -1)) - float(level)) > 1e-12:
                raise ValueError(f"{p.name}: dx {d.get('dx')} is not {level}")
            expect_settings = INDEPENDENT_SETTINGS
        else:
            if d.get("changes") != CHANGES[variant]:
                raise ValueError(f"{p.name}: declared changes {d.get('changes')} are not {CHANGES[variant]}")
            expect_settings = {**EXPECTED, **{k: v for k, v in CHANGES[variant].items() if not k.startswith("_")}}
            if level is not None and (d.get("level") != level or abs(float(d.get("dx", -1)) - LEVEL_DX[level]) > 1e-12):
                raise ValueError(f"{p.name}: level {d.get('level')} / dx {d.get('dx')} is not {level}")
    if expect_settings is not None:
        diff = {k: (s.get(k), v) for k, v in expect_settings.items() if s.get(k) != v}
        if diff:
            raise ValueError(f"{p.name}: settings differ from the claimed record {diff}")
    if variant is None and level is not None and abs(float(s.get("dx", -1)) - LEVEL_DX[level]) > 1e-12:
        raise ValueError(f"{p.name}: dx does not match level {level}")
    if identity:
        if variant is None:
            _check_identity(p.name, {**d, "dx": s.get("dx")}, "record_script_sha256", NFFT[level], production=True)
        elif variant == "independent":
            _check_identity(p.name, d, "controls_script_sha256", None)
        else:
            ch = CHANGES[variant]
            _check_identity(p.name, d, "controls_script_sha256", NFFT[d["level"]] * ch.get("_nfft_factor", 1),
                            low=ch.get("_low") is not None, omega_max=ch.get("_omega_max", OMEGA_MAX))
    if z["t"][0] > t[0] or z["t"][-1] < t[-1]:
        raise ValueError(f"{p.name}: record [{z['t'][0]}, {z['t'][-1]}] does not cover [{t[0]}, {t[-1]}]")
    corr = CubicSpline(z["t"], z["correction"], extrapolate=False)(t)
    if not np.all(np.isfinite(corr)):
        raise ValueError(f"{p.name}: non-finite correction on the analysis grid")
    out = {"corr": corr, "detail": d, "sha256": _sha(p), "file": p.relative_to(paths.REPO_ROOT).as_posix(),
           "raw_correction": np.asarray(z["correction"]), "t_native": np.asarray(z["t"])}
    if "bh" in z.files:
        out["bh"] = CubicSpline(z["t"], z["bh"], extrapolate=False)(t)
        if "psi" in z.files and not np.array_equal(z["psi"], z["bh"] + z["correction"]):
            raise ValueError(f"{p.name}: record != stage + correction")
        n = z["t"]
        e2 = CubicSpline(n[::2], z["correction"][::2], extrapolate=False)(t)
        dev = corr - e2
        dev[~np.isfinite(dev)] = np.nan        # beyond the half-sampled record's end: unknown there
        out["interp"] = np.abs(dev) / 15.0
    return out


def crest(y, width):
    from scipy.ndimage import maximum_filter1d
    return maximum_filter1d(np.abs(y), size=max(int(width) | 1, 1), mode="nearest")


def search_end_index(t, search_end) -> int:
    """Index of the last grid time inside the packet search interval (t <= search_end)."""
    return int(np.searchsorted(t, search_end + 1e-9, side="right")) - 1


def packet_windows(t, c, width, search_end):
    """Separated crest-envelope maxima inside the packet search interval [T_ONSET, search_end] (valley <= VALLEY x
    the smaller peak and spacing >= MIN_SPACING_PERIODS carrier periods) and their valley-to-valley windows:
    [(lo, hi, peak index)].  Endpoints (module doc): the maxima are found on the envelope of every sample from T_ONSET
    to the end of the grid ``t`` (b), so a maximum near search_end is judged with the samples on both sides of it and
    a crest plateau that reaches past search_end is not lost; a maximum is a packet only when it lies inside the search
    interval (c), and no window edge lies beyond search_end: the last window ends there, or at the valley before a
    separated maximum that lies beyond it."""
    env = crest(c, width)
    k_end = search_end_index(t, search_end)
    if k_end <= 0 or t[k_end] < T_ONSET:
        raise ValueError(f"packet search interval [{T_ONSET}, {search_end}] is not inside the grid [{t[0]}, {t[-1]}]")
    idx = np.flatnonzero(t >= T_ONSET)
    pk, _ = find_peaks(env[idx], prominence=0.0, plateau_size=1)
    sep = []
    for k in (int(idx[j]) for j in pk):
        if not sep:
            sep.append(k)
            continue
        j = sep[-1]
        valley = float(np.min(env[j:k + 1]))
        if valley <= rules.VALLEY * min(env[j], env[k]) and (t[k] - t[j]) >= rules.MIN_SPACING_PERIODS * CARRIER:
            sep.append(k)
        elif env[k] > env[j]:
            sep[-1] = k
    inside = [k for k in sep if k <= k_end]                   # maxima beyond search_end are not packets
    bounds = []
    for i, k in enumerate(inside):
        lo = idx[0] if i == 0 else inside[i - 1] + int(np.argmin(env[inside[i - 1]:k + 1]))
        nxt = sep[i + 1] if i + 1 < len(sep) else None         # the next separated maximum, inside or beyond
        hi = k_end if nxt is None else min(k + int(np.argmin(env[k:nxt + 1])), k_end)
        bounds.append((int(lo), int(hi), int(k)))
    return bounds


def _refine(env, t, j):
    """Parabolic and log-parabolic (Gaussian) refinement of the sampled maximum env[j]: (t, a, t_gauss, a_gauss)."""
    if not 0 < j < env.size - 1:
        return float(t[j]), float(env[j]), float(t[j]), float(env[j])
    y0, y1, y2 = env[j - 1], env[j], env[j + 1]
    den = y0 - 2 * y1 + y2
    d = 0.5 * (y0 - y2) / den if den < 0 else 0.0
    tp, ap = t[j] + d * (t[1] - t[0]), y1 - 0.25 * (y0 - y2) * d
    tg, ag = tp, ap
    if min(y0, y1, y2) > 0:
        l0, l1, l2 = np.log([y0, y1, y2])
        dl = l0 - 2 * l1 + l2
        g = 0.5 * (l0 - l2) / dl if dl < 0 else 0.0
        tg, ag = t[j] + g * (t[1] - t[0]), float(np.exp(l1 - 0.25 * (l0 - l2) * g))
    return float(tp), float(ap), float(tg), float(ag)


def _fwhm(env, t, j, lo, hi) -> Optional[float]:
    """Full width at half maximum of env around its maximum j, crossings linearly interpolated inside [lo, hi];
    None when the envelope does not fall to half its maximum on both sides within the window."""
    half = 0.5 * env[j]
    a, b = j, j
    while a > lo and env[a] > half:
        a -= 1
    while b < hi and env[b] > half:
        b += 1
    if env[a] > half or env[b] > half:
        return None
    ta = t[a] + (half - env[a]) / (env[a + 1] - env[a]) * (t[a + 1] - t[a])
    tb = t[b - 1] + (half - env[b - 1]) / (env[b] - env[b - 1]) * (t[b] - t[b - 1])
    return float(tb - ta)


def _isolation(t, c, lo, hi):
    """Window-local (isolation) envelope of [lo, hi]: the analytic signal of the window alone (10% Tukey taper, padded
    4x), its parabolically refined maximum and its FWHM inside the window: (t_peak, amplitude, fwhm)."""
    from scipy.signal.windows import tukey
    seg = slice(lo, hi + 1)
    w = c[seg] * tukey(hi - lo + 1, 0.1)
    loc = np.abs(hilbert(w, 4 * w.size)[: w.size])
    jl = int(np.argmax(loc))
    tl, al, _, _ = _refine(loc, t[seg], jl)
    return tl, al, _fwhm(loc, t[seg], jl, 0, hi - lo)


def isolation_windows(t, c, wins, i, width) -> list:
    """The declared other windows of packet i for its isolation variant (rules.QH_ISOLATION_EDGE_SHIFT_CARRIER):
    each edge of the adopted window moved by +-that many carrier periods (the end of the last window inward only: no
    window edge passes the end of the packet search interval, endpoints (c)), and the window between the valleys,
    next to the same two packet peaks, of each alternative envelope (crest envelope over 0.5 and 1.5 carrier periods,
    analytic-signal envelope; the first window's start and the last window's end are kept).  [(name, lo, hi)],
    windows equal to the adopted one left out."""
    lo, hi, _ = wins[i]
    last = i == len(wins) - 1
    s = int(round(rules.QH_ISOLATION_EDGE_SHIFT_CARRIER * CARRIER / (t[1] - t[0])))
    out = [("start-", lo - s, hi), ("start+", lo + s, hi), ("end-", lo, hi - s)] + ([] if last else [("end+", lo, hi + s)])
    pk = [k for _, _, k in wins]
    envs = {"valleys_crest_0.5": crest(c, max(width // 2, 1)), "valleys_crest_1.5": crest(c, int(round(1.5 * width))),
            "valleys_analytic": np.abs(hilbert(c, 2 * c.size)[: c.size])}
    for name, env in envs.items():
        a = lo if i == 0 else pk[i - 1] + int(np.argmin(env[pk[i - 1]:pk[i] + 1]))
        b = hi if last else pk[i] + int(np.argmin(env[pk[i]:pk[i + 1] + 1]))
        out.append((name, a, b))
    return [(n, int(a), int(b)) for n, a, b in out if 0 <= a < b - 2 and b <= wins[-1][1] and (a, b) != (lo, hi)]


def observables(t, c, lo, hi, width, shrink: float = 0.0, iso_windows=(), *, edge_cut: float) -> Dict[str, float]:
    """Packet observables in the window [lo, hi] (optionally shrunk by ``shrink`` of its length at each end).

    amplitude, t_peak, fwhm: maximum and width of the analytic-signal envelope of the whole record on the grid ``t``
    (padded 2x), parabolically refined.  Envelope variants for the method term: log-parabolic refinement; the analytic
    signal of the window alone (10% Tukey taper), on [lo, hi] and on each of ``iso_windows`` ((name, lo, hi): the
    declared window-edge variants, isolation_windows); the analytic signal of the record cut at ``edge_cut`` (the
    record-edge sensitivity, endpoints (d): the end of the packet search interval, RECORD_EDGE_M before the record
    end).  amplitude_crest / t_crest: the largest |c| sample (descriptive; carrier-phase dependent).  t_centroid and
    energy: energy-weighted mean time and energy of c in the window."""
    n = hi - lo
    lo, hi = lo + int(shrink * n), hi - int(shrink * n)
    seg = slice(lo, hi + 1)
    a = np.abs(c)
    kc = lo + int(np.argmax(a[seg]))
    ana = np.abs(hilbert(c, 2 * c.size)[: c.size])
    j = lo + int(np.argmax(ana[seg]))
    tp, ap, tg, ag = _refine(ana, t, j)
    fw = _fwhm(ana, t, j, lo, hi)
    tl, al, fl = _isolation(t, c, lo, hi)
    var_a, var_t, var_w = [ag, al], [tg, tl], [fl]
    iso = {}
    for name, a_, b_ in iso_windows:
        ti, ai, fi = _isolation(t, c, a_, b_)
        var_a.append(ai)
        var_t.append(ti)
        var_w.append(fi)
        iso[name] = {"window": [float(t[a_]), float(t[b_])], "t_peak": float(ti), "amplitude": float(ai),
                     "fwhm": None if fi is None else float(fi)}
    ke = int(np.searchsorted(t, edge_cut + 1e-9, side="right"))     # the record cut at edge_cut (t <= edge_cut)
    edge = None
    if lo < ke - 2:
        ane = np.abs(hilbert(c[:ke], 2 * ke)[:ke])
        je = lo + int(np.argmax(ane[lo:min(hi, ke - 1) + 1]))
        te, ae, _, _ = _refine(ane, t[:ke], je)
        var_a.append(ae)
        var_t.append(te)
        var_w.append(_fwhm(ane, t[:ke], je, lo, min(hi, ke - 1)))
        edge = {"t_peak": te, "amplitude": ae}
    w2 = c[seg] ** 2
    return {"amplitude": float(ap), "t_peak": float(tp), "fwhm": fw, "amplitude_crest": float(a[kc]),
            "t_crest": float(t[kc]), "t_centroid": float(np.sum(t[seg] * w2) / np.sum(w2)),
            "energy": float(np.sum(w2) * (t[1] - t[0])),
            "variants": {"amplitude": [float(x) for x in var_a], "t_peak": [float(x) for x in var_t], "fwhm": var_w},
            "edge_variant": edge, "isolation_windows": iso}


KEYS = ("amplitude", "t_peak", "t_centroid", "energy", "fwhm")


def _d(a, b) -> Optional[float]:
    return None if (a is None or b is None) else abs(float(a) - float(b))


def _sum(xs) -> Optional[float]:
    xs = list(xs)
    return None if any(x is None for x in xs) else float(sum(xs))


def _max(xs) -> Optional[float]:
    xs = list(xs)
    return None if (not xs or any(x is None for x in xs)) else float(max(xs))


def _grouped(per_variant: dict) -> Optional[float]:
    """Construction term: maximum within each factor group, summed over the groups (None if any is unknown)."""
    return _sum(_max(per_variant[v] for v in g) for g in CONSTRUCTION_GROUPS.values())


def _loop_conv(t, c, EplM, n_fft):
    from . import qh as qhmod
    w = 2 * np.pi * np.fft.rfftfreq(n_fft, t[1] - t[0])
    sel = (w > 1e-3) & (w <= 1.5)
    L = np.zeros(w.shape, complex)
    L[sel] = qhmod.loop(w[sel], EplM)["L"]
    return np.fft.irfft(np.fft.rfft(c, n_fft) * np.conj(L), n_fft)[: t.size]


def _finite_or_none(x) -> Optional[float]:
    """A finite number as float; anything else (NaN, inf, None) is unknown (None), never written as NaN."""
    return float(x) if (x is not None and np.isfinite(x)) else None


def _fp_mismatch(tg, c, t_cut, t_lo, t_hi, n_fft) -> Optional[float]:
    """Forward-prediction mismatch of a record ``c`` on its own uniform grid ``tg``: max|c - L*(c ramp)| / max|c| on
    [t_lo, t_hi], the ramp a smooth 5 M cut ending at t_cut (the rule of the production levels, on any grid)."""
    ramp = np.clip((t_cut - tg) / 5.0, 0, 1)
    pred = _loop_conv(tg, c * ramp, 1e8, n_fft)
    seg = (tg >= t_lo - 1e-9) & (tg <= t_hi + 1e-9)
    mx = float(np.max(np.abs(c[seg]))) if seg.any() else 0.0
    return _finite_or_none(float(np.max(np.abs(c[seg] - pred[seg]))) / mx) if mx > 0 else None


def _fp_edge_variants(tg, c, t_cut, t_lo, t_hi, n_fft, t_last) -> dict:
    """Forward-prediction mismatch with each comparison-window edge moved by +-QH_FP_EDGE_SHIFT_CARRIER carrier
    periods (cut fixed); an edge moved beyond the last analysable time ``t_last`` (the end of the packet search
    interval, endpoints (c)) is not a variant (a window closed there moves inward only).  {name: mismatch or None}."""
    d = rules.QH_FP_EDGE_SHIFT_CARRIER * CARRIER
    out = {}
    for name, lo, hi in (("start-", t_lo - d, t_hi), ("start+", t_lo + d, t_hi), ("end-", t_lo, t_hi - d),
                         ("end+", t_lo, t_hi + d)):
        if hi > t_last + 1e-9:
            continue
        out[name] = _fp_mismatch(tg, c, t_cut, lo, hi, n_fft)
    return out


def _start_paths() -> dict:
    """{variant: (level, path)} of the start-condition variants at the finest level available."""
    out = {}
    for v in START:
        for lv in ("fine", "medium", "coarse"):
            p = CTRL_DIR / f"{v}-{lv}.npz"
            if p.exists():
                out[v] = (lv, p)
                break
    return out


def _start_records(t):
    """Start-condition variants at the finest level available (each is compared with the production record of
    that same level)."""
    return {v: (lv, _load(p, t, level=lv, variant=v)) for v, (lv, p) in _start_paths().items()}


def records_read() -> list:
    """Every record analyse() interpolates onto the analysis grid (the present ones among the optional demonstration
    and artefact controls; a missing required record fails here)."""
    req = (list(PROD.values()) + [CTRL_DIR / "base-medium.npz", CTRL_DIR / "base-coarse.npz"]
           + [CTRL_DIR / f"{v}-medium.npz" for v in CONSTRUCTION] + [p for _, p in _start_paths().values()]
           + [CTRL_DIR / f"independent-dx{h}.npz" for h in INDEPENDENT])
    opt = [p for p in [DEFAULT_GRID_DEMO, *ARTEFACT_CONTROLS.values()] if p.exists()]
    return req + opt


def native_span(p: Path) -> tuple:
    """(first time, last time, step) of a record's native samples."""
    tn = np.asarray(np.load(p)["t"])
    return float(tn[0]), float(tn[-1]), float(tn[1] - tn[0])


def endpoints(spans: dict, t_end: float) -> dict:
    """The long record's endpoints (module doc, Endpoints) from the native spans of the records read ({name: (first,
    last, step)}) and the declared record length t_end (the records' validated setting):
    (a) record coverage [0, t_end], refused unless every record starts at 0 and ends within one native step of t_end;
    (b) envelope samples: the analysis grid DT * arange(n_grid + 1), its end the last grid time inside every record;
    (c) packet search interval [T_ONSET, t_end - RECORD_EDGE_M];
    (d) record-edge sensitivity: the record cut at the end of (c)."""
    if not spans:
        raise ValueError("no records to take the coverage from")
    short = {k: (a, b) for k, (a, b, h) in spans.items() if abs(a) > 1e-9 or b < t_end - h - 1e-9}
    if short:
        raise ValueError(f"records do not cover their declared length [0, {t_end}] M to within one native step: "
                         f"{short}")
    last = min(b for _, b, _ in spans.values())
    n = int(np.floor(last / DT))
    while DT * n > last:                                      # the grid's last time inside every record
        n -= 1
    search_end = t_end - rules.RECORD_EDGE_M
    if not T_ONSET < search_end <= DT * n:
        raise ValueError(f"packet search end {search_end} M is not inside ({T_ONSET}, {DT * n}] M")
    lim = min(spans, key=lambda k: spans[k][1])
    return {"record_coverage_M": [0.0, float(t_end)], "envelope_samples_M": [0.0, float(DT * n)], "n_grid": n,
            "earliest_record_end": {"record": lim, "t_M": spans[lim][1]},
            "packet_search_M": [float(T_ONSET), float(search_end)], "record_edge_M": float(rules.RECORD_EDGE_M),
            "edge_sensitivity_cut_M": float(search_end),
            "convention": ("(a) record coverage: the declared record length, every record read ending within one "
                           "native step of it; (b) envelope samples: the analysis grid to the last grid time inside "
                           "every record read; (c) packet search: separated envelope maxima from the QH causal onset "
                           "to RECORD_EDGE_M before the record end, no window edge beyond it (the record's one edge "
                           "zone, excluded once); (d) record-edge sensitivity: the envelope variant from the record "
                           "cut at the end of (c), part of the method term of amplitude, peak time and FWHM")}


def _local_refinement(c3, pt, p_decl=4):
    """Pointwise refinement estimate at a packet peak (max-abs ladder of the three levels over the peak region):
    CONVERGED -> 1.25 d_mf/(2^p - 1); NON_ASYMPTOTIC -> descriptive level difference; otherwise None."""
    from .evidence import ladder
    lad = ladder([x[pt] for x in c3], p_decl, norm=lambda x: float(np.max(np.abs(x))))
    return lad.state, lad.estimate


def _totals(ref, others: list) -> dict:
    """Decision uncertainty of a packet observable from its refinement ladder ``ref`` (ScalarEvidence) and its other
    terms ``others`` (construction, start, independent, interpolation, method; None = unknown) (module doc): ESTIMATE
    (CONVERGED): total = refinement estimate + others, as before; LEVELS (NON_ASYMPTOTIC): total = the others alone, the
    sum with the descriptive spread kept as total_with_descriptive_spread (a record); UNQUANTIFIED: total None."""
    mode = refinement_mode(ref)
    full = _sum([ref.sigma, *others])
    other = _sum(others)
    return {"refinement_mode": mode, "total": full if mode == ESTIMATE else other if mode == BY_LEVELS else None,
            "total_non_refinement": other, "total_with_descriptive_spread": full if mode == BY_LEVELS else None}


def _pair_terms(oa: dict, ob: dict) -> tuple:
    """(refinement mode, uncertainty term of oa, of ob, level values of oa, of ob) of a quantity computed from two
    packets' observables (``_totals`` records): ESTIMATE (both ladders CONVERGED) uses the totals; LEVELS (one
    NON_ASYMPTOTIC, none UNQUANTIFIED) the non-refinement totals, the refinement variation being carried by the levels;
    otherwise no term (None)."""
    mode = refinement_mode(oa["refinement"], ob["refinement"])
    key = "total" if mode == ESTIMATE else "total_non_refinement" if mode == BY_LEVELS else None
    ta, tb = (None, None) if key is None else (oa[key], ob[key])
    return mode, ta, tb, ladder_levels(oa["refinement"]), ladder_levels(ob["refinement"])


def _ratio(oa: dict, ob: dict) -> dict:
    """ob / oa with its relative uncertainty (the relative terms of both packets summed, ``_pair_terms``) and, when
    every level is known, the ratio on each level (value_levels: its refinement variation, decisive in LEVELS mode)."""
    mode, ta, tb, la, lb = _pair_terms(oa, ob)
    ru = None if (ta is None or tb is None) else ta / abs(oa["value"]) + tb / abs(ob["value"])
    lv = None if (la is None or lb is None or 0.0 in la) else [b / a for a, b in zip(la, lb)]
    return {"value": ob["value"] / oa["value"], "relative_uncertainty": ru, "refinement_mode": mode, "value_levels": lv}


def _spacing(oa: dict, ob: dict) -> dict:
    """ob - oa with its uncertainty (both packets' terms summed, ``_pair_terms``) and the spacing on each level."""
    mode, ta, tb, la, lb = _pair_terms(oa, ob)
    unc = None if (ta is None or tb is None) else ta + tb
    lv = None if (la is None or lb is None) else [b - a for a, b in zip(la, lb)]
    return {"value": ob["value"] - oa["value"], "uncertainty": unc, "refinement_mode": mode, "value_levels": lv}


SUPPORTED, NOT_SUPPORTED, UNDEFINED = "SUPPORTED", "NOT_SUPPORTED", "UNDEFINED"


def _support_rule(q, u):
    if not u > 0:
        return UNDEFINED                     # a zero local uncertainty is not a known uncertainty
    return SUPPORTED if q >= rules.K_FLOOR * u else NOT_SUPPORTED


def local_support(c3, pt, crest_amp: float, others: dict, p_decl: float = 4) -> dict:
    """Local existence test of a packet at its peak (module doc).  ``c3``: the corrections of the three levels; ``pt``:
    the peak region; ``crest_amp``: the fine crest of the packet; ``others``: the local non-refinement terms
    (construction, start, independent, interpolation, non-causal floor; None = unknown).  The local refinement ladder
    (``_local_refinement``) decides how refinement enters (evidence.decide): CONVERGED, crest_amp / (refinement estimate
    + others) >= K_FLOOR (ESTIMATE, as before); NON_ASYMPTOTIC (a descriptive spread), the crest of each level over
    ``pt`` against K_FLOOR x the others alone, the state shared by the levels else LEVEL_DEPENDENT (LEVELS);
    UNQUANTIFIED or an unknown other term: no decision (None).  ``snr`` is crest / uncertainty (LEVELS: the smallest
    over the levels, each in ``snr_levels``)."""
    r_state, r_est = _local_refinement(c3, pt, p_decl)
    crests = [float(np.max(np.abs(c[pt]))) for c in c3]
    vals = list(others.values())
    dec = decide(_support_rule, crest_amp, _sum(vals), [{"state": r_state, "sigma_num": r_est, "levels": crests}],
                 crests)
    mode, u = dec["refinement_mode"], dec["uncertainty"]
    snr = snr_levels = None
    if dec["state"] is not None and u > 0:
        if mode == BY_LEVELS:
            snr_levels = [c / u for c in crests]
            snr = min(snr_levels)
        else:
            snr = crest_amp / u
    return {"refinement_state": r_state, "refinement_estimate": r_est, "refinement_mode": mode, "state": dec["state"],
            "uncertainty": u, "crest_levels": crests, "level_states": dec["level_states"], "snr": snr,
            "snr_levels": snr_levels,
            "total_with_descriptive_spread": _sum([r_est, *vals]) if mode == BY_LEVELS else None}


def _aliasing_demo(t, prod, aref, wins) -> dict:
    """The same record built on the library's default Jost grid (the earlier construction), against the FFT-node
    production at the same level: the deviation per packet window and the alias arithmetic.  Descriptive only; it
    is not a term of any budget."""
    p = DEFAULT_GRID_DEMO
    if not p.exists():
        return {"state": "NOT_AVAILABLE", "file": p.relative_to(paths.REPO_ROOT).as_posix()}
    d = _load(p, t, EXPECTED, "medium", identity=False)
    _check_identity(p.name, d["detail"], "record_script_sha256", None)       # current script and library, code only
    if (d["detail"].get("construction") or {}).get("jost_grid") != "library default":
        raise ValueError(f"{p.name}: not the default-grid construction")
    x_r = float(d["detail"]["settings"]["scattering_x_right"])
    half = math.pi / DEFAULT_GRID_DOMEGA
    lags = {"start_plane_copy": 2 * (x_r - OBSERVER), "far_copy_upper_bound": 2 * x_r + TAU_B_MAX}
    new = prod["medium"]["detail"]["construction"]
    c = prod["medium"]["corr"]
    dev = np.abs(d["corr"] - c)
    rows = []
    for i, (lo, hi, _) in enumerate(wins):
        seg = slice(lo, hi + 1)
        rows.append({"packet": i + 1, "window": [float(t[lo]), float(t[hi])],
                     "max_deviation_over_packet_crest": float(np.max(dev[seg]) / np.max(np.abs(c[seg])))})
    worst = max(rows, key=lambda r: r["max_deviation_over_packet_crest"]) if rows else None
    return {"state": "REPORTED", "file": d["file"], "sha256": d["sha256"], "x_R": x_r,
            "default_grid": {"d_omega": DEFAULT_GRID_DOMEGA, "pi_over_d_omega_M": half},
            "production_grid": {"d_omega": new["d_omega"], "pi_over_d_omega_M": new["alias_guard"]["pi_over_d_omega_M"]},
            "start_plane_lags_M": lags,
            "lags_folded_on_default_grid_M": {k: v - 2 * half for k, v in lags.items() if v > half},
            "per_packet": rows, "max_deviation_over_A_ref": float(np.max(dev) / aref),
            "summary": (None if worst is None else
                        f"the default-grid record deviates from the alias-free production by up to "
                        f"{worst['max_deviation_over_packet_crest']:.2g} of packet {worst['packet']}'s crest; "
                        f"start-plane lags above pi/d_omega = {half:.0f} M fold back by 2 pi/d_omega on that grid")}


def _artefact_controls(t, prod, aref, wins, t_first, search_end) -> dict:
    """The x_R artefact controls: the coarse record with the plane-wave Jost start at x_R = 200 (the library's
    production value) and 300, built exactly as the production otherwise (FFT nodes, alias guard, code identity),
    against the x_R = 600 production at the same level.  The start plane reflects weakly, so every packet acquires
    copies about 2 (x_R - 95) and 2 x_R + tau_b later; the separated maxima of the difference locate them, and each
    production packet window gets the largest difference relative to its crest.  Descriptive only: it shows the
    artefact the production avoids (at x_R = 600 those lags exceed the record) and enters no budget (each packet's
    start-condition term is the series start at 1300 and the plane-wave start at 1200)."""
    c6 = prod["coarse"]["corr"]
    width = int(round(CARRIER / DT))
    env6 = crest(c6, width)
    out = {}
    for x_r, p in ARTEFACT_CONTROLS.items():
        key = f"x_R = {x_r:g}"
        if not p.exists():
            out[key] = {"state": "NOT_AVAILABLE", "file": p.relative_to(paths.REPO_ROOT).as_posix()}
            continue
        d = _load(p, t, {**EXPECTED, "scattering_x_right": x_r}, "coarse")
        diff = d["corr"] - c6
        env = crest(diff, width)
        top = float(np.max(env))
        copies = [{"t_M": float(t[k]), "difference_over_A_ref": float(env[k] / aref),
                   "over_production_envelope": (float(env[k] / env6[k]) if env6[k] > 0 else None)}
                  for (_, _, k) in packet_windows(t, diff, width, search_end) if env[k] >= 1e-3 * top]
        rows = []
        for i, (lo, hi, _) in enumerate(wins):
            seg = slice(lo, hi + 1)
            rows.append({"packet": i + 1, "window": [float(t[lo]), float(t[hi])],
                         "max_difference_over_packet_crest": float(np.max(np.abs(diff[seg])) / np.max(np.abs(c6[seg])))})
        pred = None if t_first is None else {"start_plane_copy_M": t_first + 2 * (x_r - OBSERVER),
                                              "far_copy_M_before_tau_b": t_first + 2 * x_r}
        out[key] = {"state": "REPORTED", "file": d["file"], "sha256": d["sha256"], "x_R": x_r, "level": "coarse",
                    "predicted_copies_of_packet_1": pred, "maxima_of_the_difference": copies, "per_packet": rows,
                    "max_difference_over_A_ref": float(np.max(np.abs(diff)) / aref)}
    return out


def analyse(write: bool = True) -> dict:
    from .paths import code_sha256
    if INDEPENDENT_SETTINGS["t_end"] != EXPECTED["t_end"]:
        raise ValueError("the independent solver's record length differs from the production's")
    ends = endpoints({p.relative_to(paths.REPO_ROOT).as_posix(): native_span(p) for p in records_read()},
                     EXPECTED["t_end"])                    # (a)-(d): module doc, Endpoints
    t = DT * np.arange(ends["n_grid"] + 1)                     # (b) envelope samples
    search_end, edge_cut = ends["packet_search_M"][1], ends["edge_sensitivity_cut_M"]       # (c), (d)
    width = int(round(CARRIER / DT))
    prod = {lv: _load(PROD[lv], t, EXPECTED, lv) for lv in LEVELS}
    aref = float(np.max(np.abs(prod["fine"]["bh"][(t >= 100) & (t < 190)])))
    base_m = _load(CTRL_DIR / "base-medium.npz", t, level="medium", variant="base")
    base_c = _load(CTRL_DIR / "base-coarse.npz", t, level="coarse", variant="base")
    identity = {lv: bool(np.array_equal(b["raw_correction"], prod[lv]["raw_correction"]))
                for lv, b in (("medium", base_m), ("coarse", base_c))}
    if not all(identity.values()):
        raise ValueError(f"the control runner's base does not reproduce the production records bitwise: {identity}")
    cons = {v: _load(CTRL_DIR / f"{v}-medium.npz", t, level="medium", variant=v) for v in CONSTRUCTION}
    start = _start_records(t)
    missing = [v for v in START if v not in start]
    indep = {h: _load(CTRL_DIR / f"independent-dx{h}.npz", t, level=h, variant="independent") for h in INDEPENDENT}
    c3 = [prod[lv]["corr"] for lv in LEVELS]
    c_f = c3[2]
    pre = (t >= rules.PRE_ONSET_T0) & (t < T_ONSET)
    noncausal = float(np.max(np.abs(c_f[pre])))                # pre-onset floor of the frequency-domain construction
    tn, cn = prod["fine"]["t_native"], prod["fine"]["raw_correction"]
    keep = tn <= t[-1] + 1e-9
    tn, cn = tn[keep], cn[keep]
    width_n = int(round(CARRIER / (tn[1] - tn[0])))
    wins = packet_windows(t, c_f, width, search_end)
    k_end = search_end_index(t, search_end)
    demo = _aliasing_demo(t, prod, aref, wins)
    packets = []
    for i, (lo, hi, kpk) in enumerate(wins):
        obs = lambda c, shrink=0.0: observables(t, c, lo, hi, width, shrink, edge_cut=edge_cut)
        lv = [obs(c) for c in c3[:2]] + [observables(t, c_f, lo, hi, width, iso_windows=isolation_windows(
            t, c_f, wins, i, width), edge_cut=edge_cut)]       # the fine level carries the method variants
        q_f = lv[2]
        base = obs(base_m["corr"])
        alt = obs(c_f, 0.2)                                    # isolation: window shrunk by 20% at each end
        nat = observables(tn, cn, int(np.searchsorted(tn, t[lo])), min(int(np.searchsorted(tn, t[hi])), tn.size - 1),
                          width_n, edge_cut=edge_cut)
        cons_obs = {v: obs(cons[v]["corr"]) for v in CONSTRUCTION}
        start_obs = {v: (obs(r["corr"]), obs(prod[l]["corr"])) for v, (l, r) in start.items()}
        ind_obs = {h: obs(indep[h]["corr"]) for h in INDEPENDENT}
        terms = {}
        for key in KEYS:
            ref = scalar_uncertainty([x[key] for x in lv], 4)
            ctrl = {v: _d(cons_obs[v][key], base[key]) for v in CONSTRUCTION}
            st = {v: _d(a_[key], b_[key]) for v, (a_, b_) in start_obs.items()}
            ind = _d(ind_obs["0.0125"][key], q_f[key])
            ind_ref = _d(ind_obs["0.025"][key], ind_obs["0.0125"][key])
            itp = _d(nat[key], q_f[key])
            if key in ("amplitude", "t_peak", "fwhm"):
                meth = _max(_d(v, q_f[key]) for v in q_f["variants"][key])
            else:
                meth = _d(alt[key], q_f[key])
            cons_term = _grouped(ctrl)
            st_term = _max(st.values()) if not missing else None
            terms[key] = {"value": q_f[key], "refinement": ref.as_dict(), "construction": cons_term,
                          "construction_by_variant": ctrl, "construction_sum_all_variants": _sum(ctrl.values()),
                          "start": st_term, "start_terms": st, "independent": ind,
                          "independent_refinement_indicator": ind_ref, "interpolation": itp, "method": meth,
                          **_totals(ref, [cons_term, st_term, ind, itp, meth])}
        # local existence test at the peak: pointwise terms over one carrier period around it
        pt = slice(max(kpk - width // 2, lo), min(kpk + width // 2, hi) + 1)
        loc = lambda y: float(np.max(np.abs(y[pt])))
        cons_loc = {v: loc(cons[v]["corr"] - base_m["corr"]) for v in CONSTRUCTION}
        itp_loc = prod["fine"]["interp"][pt]
        others = {"construction": _grouped(cons_loc),
                  "start": _max(loc(r["corr"] - prod[l]["corr"]) for v, (l, r) in start.items()) if not missing else None,
                  "independent": loc(indep["0.0125"]["corr"] - c_f),
                  "interpolation": float(np.max(itp_loc)) if np.all(np.isfinite(itp_loc)) else None,
                  "noncausal_floor": noncausal}
        crest_amp = q_f["amplitude_crest"]
        sup = local_support(c3, pt, crest_amp, others)
        r_state, r_est, snr = sup["refinement_state"], sup["refinement_estimate"], sup["snr"]
        local = {"refinement": r_est, **others}
        present = all(np.max(np.abs(src[pt])) > 0.5 * crest_amp for src in
                      [cons[v]["corr"] for v in CONSTRUCTION] + [r["corr"] for _, r in start.values()]
                      + [indep["0.0125"]["corr"]])
        supported = bool(present and sup["state"] == SUPPORTED)
        reasons = []
        if not present:
            reasons.append("not present in every construction")
        if r_est is None:
            reasons.append(f"local refinement {r_state}")
        if missing:
            reasons.append(f"start-condition variants missing {missing}")
        unknown = [k_ for k_, v in local.items() if v is None]
        if unknown:
            reasons.append(f"local terms unknown {unknown}")
        if sup["state"] == LEVEL_DEPENDENT:
            reasons.append(f"peak / local uncertainty on the levels {[float(f'{x:.3g}') for x in sup['snr_levels']]} "
                           f"changes with resolution around {rules.K_FLOOR:g} (local refinement {r_state}: each level "
                           "against the other local terms): not decisive")
        elif sup["state"] == UNDEFINED:
            reasons.append("local uncertainty zero: not a known uncertainty")
        elif snr is not None and snr < rules.K_FLOOR:
            used = local if sup["refinement_mode"] == ESTIMATE else others
            dom = max(used, key=lambda k_: used[k_])
            reasons.append(f"peak / local uncertainty {snr:.3g} < {rules.K_FLOOR:g} (largest term: {dom}"
                           + ("" if sup["refinement_mode"] == ESTIMATE else
                              f"; on every level, local refinement {r_state} not in the uncertainty") + ")")
        u_loc, u_loc_d = sup["uncertainty"], sup["total_with_descriptive_spread"]
        packets.append({"index": i + 1, "window": [float(t[lo]), float(t[hi])],
                        "window_closed_by_valley": bool(hi < k_end),   # else closed by the search end (c)
                        "amplitude_over_A_ref": q_f["amplitude"] / aref,
                        "amplitude_uncertainty_over_A_ref": (None if terms["amplitude"]["total"] is None
                                                             else terms["amplitude"]["total"] / aref),
                        "amplitude_refinement_mode": terms["amplitude"]["refinement_mode"],
                        "amplitude_levels_over_A_ref": [x["amplitude"] / aref for x in lv],
                        "crest_over_A_ref": crest_amp / aref, "observables": terms,
                        "fwhm_by_construction": {"production_fine": q_f["fwhm"], **{v: cons_obs[v]["fwhm"]
                                                                                    for v in CONSTRUCTION},
                                                 **{v: a_["fwhm"] for v, (a_, _) in start_obs.items()},
                                                 "independent": ind_obs["0.0125"]["fwhm"]},
                        "edge_variant": q_f["edge_variant"], "isolation_windows": q_f["isolation_windows"],
                        "local_refinement_state": r_state, "local_refinement_mode": sup["refinement_mode"],
                        "local_uncertainty_at_peak_over_A_ref": {k_: (None if v is None else v / aref) for k_, v in local.items()},
                        "local_construction_sum_all_variants_over_A_ref": float(sum(cons_loc.values())) / aref,
                        "local_total_over_A_ref": None if u_loc is None else u_loc / aref,
                        "local_total_with_descriptive_spread_over_A_ref": None if u_loc_d is None else u_loc_d / aref,
                        "local_crest_levels_over_A_ref": [x / aref for x in sup["crest_levels"]],
                        "local_support_state": sup["state"], "local_level_states": sup["level_states"],
                        "peak_over_local_uncertainty": snr,
                        "peak_over_local_uncertainty_levels": sup["snr_levels"], "present_in_all_constructions": present,
                        "supported": supported, "reason": "" if supported else "; ".join(reasons),
                        "edge_energy_fraction": float(np.sum(c_f[max(hi - width, lo):hi + 1] ** 2) / np.sum(c_f[lo:hi + 1] ** 2))})
    # ratios and spacings with propagated uncertainty (sum of both packets' terms; relative for ratios; ESTIMATE from
    # the totals, LEVELS from the non-refinement totals with the value on each level: _ratio, _spacing).  A window
    # not closed by a valley (the last one, ended by the packet search interval) gives a truncated energy and centroid.
    for a, b in zip(packets, packets[1:]):
        for key in ("amplitude", "energy"):
            b[f"{key}_ratio_to_previous"] = {**_ratio(a["observables"][key], b["observables"][key]),
                                             "truncated_window": (not b["window_closed_by_valley"]) and key == "energy"}
        for key in ("t_peak", "t_centroid"):
            b[f"spacing_{key}"] = {**_spacing(a["observables"][key], b["observables"][key]),
                                   "truncated_window": (not b["window_closed_by_valley"]) and key == "t_centroid"}
    # Recurrence.  identity: L applied to the complete record, compared in the window of a later packet (a check of
    # the construction c = c_1 + L*c).  forward prediction: L applied to the record before the valley that precedes
    # the packet, so the packet itself is not used.  Exactly, c - pred = (c - L*c) + L*(c (1 - cut)): the identity
    # residual (the direct term c_1 still present in the window) plus the part of the loop kernel shorter than the
    # distance to the cut; both are reported.  Status: LOOP_IDENTITY_MAX on max|.| in the window, every level.
    n_fft = 1 << 16
    Lc3 = [_loop_conv(t, c, 1e8, n_fft) for c in c3]
    dtn = float(tn[1] - tn[0])
    k_n = max(int(round(DT / dtn)), 1)
    n_fft_n = n_fft * k_n if abs(k_n * dtn - DT) <= 1e-9 * DT else None    # native grid on the same frequency nodes
    for i in range(1, len(packets)):
        lo, hi, _ = wins[i]
        cut = wins[i - 1][1]                                   # valley before packet i+1 (end of window i)
        ramp = np.clip((t[cut] - t) / 5.0, 0, 1)               # smooth 5 M cut
        seg = slice(lo, hi + 1)
        p_i = packets[i]
        lvp = []
        fpm = lambda tg, c, nf=n_fft: _fp_mismatch(tg, c, float(t[cut]), float(t[lo]), float(t[hi]), nf)
        for c, Lc in zip(c3, Lc3):
            pred = _loop_conv(t, c * ramp, 1e8, n_fft)
            po = observables(t, pred, lo, hi, width, edge_cut=edge_cut)
            mo = observables(t, c, lo, hi, width, edge_cut=edge_cut)
            mx = float(np.max(np.abs(c[seg])))
            lvp.append({"dt": po["t_peak"] - mo["t_peak"],
                        "dt_variants": [x - y for x, y in zip(po["variants"]["t_peak"], mo["variants"]["t_peak"])],
                        "amplitude_ratio": po["amplitude"] / mo["amplitude"],
                        "max_mismatch": float(np.max(np.abs(c[seg] - pred[seg]))) / mx,
                        "identity_max_mismatch": float(np.max(np.abs(c[seg] - Lc[seg]))) / mx,
                        "post_cut_term": float(np.max(np.abs(Lc[seg] - pred[seg]))) / mx,
                        "l2_mismatch": float(np.linalg.norm(c[seg] - pred[seg]) / np.linalg.norm(c[seg])),
                        "identity_l2_mismatch": float(np.linalg.norm(c[seg] - Lc[seg]) / np.linalg.norm(c[seg]))})
        f = lvp[2]
        ev_dt = scalar_uncertainty([x["dt"] for x in lvp], 4)
        ev_ar = scalar_uncertainty([x["amplitude_ratio"] for x in lvp], 4)
        meth = max(abs(v - f["dt"]) for v in f["dt_variants"])
        u_dt = None if ev_dt.sigma is None else ev_dt.sigma + meth
        mism = [_finite_or_none(x["max_mismatch"]) for x in lvp]
        ident = [_finite_or_none(x["identity_max_mismatch"]) for x in lvp]
        # uncertainty of the mismatch from the terms other than refinement (the levels are tested one by one): the
        # same forward prediction made on each construction control (against the base at its level, grouped by
        # factor), on each start-condition variant (against the production at its level), on the independent
        # time-domain solver (against the production fine level) and on the fine record's native grid
        # (interpolation).  Each term is |mismatch(variant) - mismatch(reference)|; their sum is the sensitivity.
        mm_base = fpm(t, base_m["corr"])
        mm_cons = {v: _d(fpm(t, cons[v]["corr"]), mm_base) for v in CONSTRUCTION}
        mm_start = {v: _d(fpm(t, r["corr"]), mism[LEVELS.index(l)]) for v, (l, r) in start.items()}
        mm_terms = {"construction": _grouped(mm_cons),
                    "start": _max(mm_start.values()) if not missing else None,
                    "independent": _d(fpm(t, indep["0.0125"]["corr"]), mism[2]),
                    "interpolation": None if n_fft_n is None else _d(fpm(tn, cn, n_fft_n), mism[2])}
        mm_terms = {k: _finite_or_none(v) for k, v in mm_terms.items()}
        u_mm = _sum(mm_terms.values())
        # method term (rules.QH_FP_EDGE_SHIFT_CARRIER): the comparison window's edges moved by +-1/8 carrier period
        # on every level (the cut fixed); the largest |change| over the variants and levels, None if any is unknown
        t_last = search_end                                  # the end of the packet search interval (c)
        edge = [_fp_edge_variants(t, c, float(t[cut]), float(t[lo]), float(t[hi]), n_fft, t_last) for c in c3]
        m_lv = [None if m0 is None or not ev or any(v is None for v in ev.values()) else
                max(abs(v - m0) for v in ev.values()) for m0, ev in zip(mism, edge)]
        u_meth = None if any(x is None for x in m_lv) else _finite_or_none(max(m_lv))
        tol = rules.LOOP_IDENTITY_MAX
        status, fp_basis = forward_status(mism, u_mm, u_meth, tol)     # the shared rule (evidence.forward_status)
        p_i["identity_check"] = {
            "max_mismatch_levels": ident, "l2_mismatch_levels": [_finite_or_none(x["identity_l2_mismatch"]) for x in lvp],
            "status": ("NOT_RUN" if any(x is None for x in ident) else
                       "PASS" if max(ident) <= rules.LOOP_IDENTITY_MAX else "FAIL"),
            "note": "construction identity, not a prediction: L applied to the complete record (uses the packet "
                    "itself).  c - L*c is, by the construction c = c_1 + L*c, the direct term c_1: the mismatch is its "
                    "share of the window"}
        p_i["forward_prediction"] = {
            "uses_data_before_M": float(t[cut]), "max_mismatch_levels": mism,
            "max_mismatch_controls": u_mm, "max_mismatch_terms": mm_terms,
            "max_mismatch_method": u_meth, "max_mismatch_method_levels": m_lv,
            "max_mismatch_edge_variants": edge, "comparison_window_M": [float(t[lo]), float(t[hi])],
            "max_mismatch_construction_by_variant": mm_cons, "max_mismatch_start_by_variant": mm_start,
            "l2_mismatch_levels": [_finite_or_none(x["l2_mismatch"]) for x in lvp],
            "identity_part": f["identity_max_mismatch"], "post_cut_part": f["post_cut_term"],
            "dt": f["dt"], "dt_levels": ev_dt.as_dict(), "sigma_method_dt": meth, "uncertainty_dt": u_dt,
            "refinement_mode_dt": refinement_mode(ev_dt),
            "amplitude_ratio": f["amplitude_ratio"], "amplitude_ratio_levels": ev_ar.as_dict(),
            "refinement_mode_amplitude_ratio": refinement_mode(ev_ar), "status": status,
            "basis": fp_basis,
            "rule": (f"PASS if max over the levels of max|c - prediction| / max|c| + max_mismatch_controls + "
                     f"max_mismatch_method <= {tol:g}; FAIL (COMPLETE basis only) if every level exceeds by more than "
                     "their sum; otherwise NOT_DECISIVE.  max_mismatch_method: the comparison window's edges moved by "
                     f"+-{rules.QH_FP_EDGE_SHIFT_CARRIER:g} carrier period (rules.QH_FP_EDGE_SHIFT_CARRIER); unknown, "
                     "it decides nothing; with only a controls term unknown, levels + method decide a PASS "
                     "(REFINEMENT_ONLY)"),
            "note": "earlier record only.  c - prediction = identity_part (direct term) + post_cut_part (loop kernel "
                    "shorter than the distance to the cut) exactly, so the peak-time shift dt and the amplitude ratio "
                    "are descriptive: they carry these two terms, and uncertainty_dt (refinement + envelope-variant "
                    "spread) is their numerical uncertainty only (a descriptive level spread when refinement_mode_dt "
                    "is LEVELS; no decision uses it)"}
    supported = [p["index"] for p in packets if p["supported"]]
    t_first = (((packets[0].get("observables") or {}).get("t_peak") or {}).get("value") if packets else None)
    art = _artefact_controls(t, prod, aref, wins, t_first, search_end)
    n_contig = 0
    for p in packets:
        if not p["supported"]:
            break
        n_contig += 1
    inputs = {**{prod[l]["file"]: prod[l]["sha256"] for l in prod}, base_m["file"]: base_m["sha256"],
              base_c["file"]: base_c["sha256"],
              **{cons[v]["file"]: cons[v]["sha256"] for v in cons},
              **{r["file"]: r["sha256"] for _, r in start.values()},
              **{indep[h]["file"]: indep[h]["sha256"] for h in indep},
              **({demo["file"]: demo["sha256"]} if demo.get("sha256") else {}),
              **{a["file"]: a["sha256"] for a in art.values() if a.get("sha256")}}
    code = code_sha256()
    out = {"note": __doc__.strip().splitlines()[0], "code_sha256": code,
           "computed_from": {"rules_version": RULES_VERSION, "version": __version__, "code_sha256": code},
           "record": {"params": dict(PARAMS), "experiment": "E0",
                      "settings": prod["fine"]["detail"]["settings"],
                      "levels_dx": [prod[l]["detail"]["settings"].get("dx") for l in LEVELS],
                      "endpoints": {k: v for k, v in ends.items() if k != "n_grid"},
                      "construction": {l: prod[l]["detail"]["construction"] for l in LEVELS}},
           "start_variants": {v: l for v, (l, _) in start.items()}, "start_variants_missing": missing,
           "construction_groups": {k: list(v) for k, v in CONSTRUCTION_GROUPS.items()},
           "aliasing_demonstration": demo,
           "artefact_controls": art,
           "construction_code": current_code(), "construction_code_hash": paths.SOURCE_HASH,
           "production_identity": {"bitwise": identity,
                                   "statement": "the production coarse and medium records are reproduced bitwise by the "
                                                "code-identified control runner (base-coarse, base-medium); the fine "
                                                "record is identified by its sha256, code identity and validated "
                                                "settings and construction"},
           "A_ref": aref, "T_onset": T_ONSET, "noncausal_floor_over_A_ref": noncausal / aref, "packets": packets,
           "n_packets_found": len(packets), "supported_packets": supported, "n_packets_supported_contiguous": n_contig,
           "independent_negative_lag_fraction": indep["0.0125"]["detail"].get("negative_lag_kernel_L2_fraction"),
           "inputs": inputs}
    if write:
        target = paths.assert_writable(paths.RESULTS / "qh_long_packets.json")
        target.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf8")
    return out
