"""Construction controls for the long QH record (targeted addition, not version 1).

The long record is QH E_Pl M = 1e8, gamma = 1, experiment E0, recorded to 1000 M, with the Jost data computed at
the reconstruction's own FFT frequencies (scripts/qh_long_record.py).  This script rebuilds it from the library's
own building blocks, used read-only and in the order of ``eco_library.quantum_horizon.run_quantum_horizon`` (BH
time-domain stage, measured horizon-side source, Jost scattering data, frequency-domain reconstruction), with one
construction choice changed per variant.  The ``base`` variant must reproduce ``qh_long_record.py`` bitwise
(checked by the analysis, coarse and medium).

Variants (settings changed relative to BASE):
  base        the production construction: plane-wave Jost start at x_R = 600, Jost data at the FFT nodes
              0 < omega <= 1.5 (nfft = the library default of the level), pchip exact at its nodes
  jost_step   Jost integration step 0.02 -> 0.01
  plane50     computational plane -40 -> -50 (source remeasured, Jost data recomputed)
  fftgrid2    frequency grid and padding: inverse-FFT length x2 with the Jost data at its (twice as dense) nodes
  lowfreq     low-frequency sampling: below omega = 0.01 the Jost data come from the library's default geometric
              points 1e-4..1e-2 (pchip to the FFT nodes) instead of the FFT nodes themselves
  cutoff2     spectral cutoff: Jost band (and K) to omega = 2.0 instead of 1.5
  half_dt     CFL 0.35 -> 0.175 at the same output cadence (sample_every 2 -> 4)
  right_dom   time-domain right boundary 640 -> 700
  left_dom    left boundaries: BH stage -480 -> -530, measured-source run -600 -> -650
  source_rec  measured-source record 1150 -> 1300 M (source left boundary -700, right boundary 700)
  radius1200  plane-wave Jost start 600 -> 1200 (time-domain right boundary 1240); FFT length x2 so that its
              start-plane delays (up to 2 x 1200 + tau_b) stay below pi/d_omega
  series1300  improved outgoing condition: the Jost solution started at r* = 1300 from the library's optimally
              truncated asymptotic outgoing series (reflection.outgoing_series) where it converges (omega >= 0.02),
              plane wave below; integrated with the frozen seam RK4 (_seam_advance) to the detector and the plane;
              FFT length x2 as for radius1200.  r(r*) of the frozen inverse saturates near r* = 1402, so 1300 is
              the largest start used.
  independent the library's independent causal PDE (quantum_horizon.independent_td): paired diamond scheme with
              the OWA kernel as a causal wall convolution; no Jost data, no transfer function; LEVEL = its dx

Every Jost-based variant passes the alias guard of qh_long_record.py: 2 x_R + 200 M < pi/d_omega.

Usage (repository root):
  python signatures/scripts/qh_long_controls.py VARIANT LEVEL      (LEVEL coarse|medium|fine; independent: dx)
Writes signatures/runs/qh-long-controls/<variant>-<level>.npz (t, psi, bh, correction or the independent
correction, detail = settings, construction, checks, code identity).
"""
import hashlib
import json
import sys
import time as _time
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

ROOT = Path(__file__).resolve().parents[2]
LIB = ROOT / "response-library"
sys.path.insert(0, str(LIB))
from eco_library import reflection                                    # noqa: E402
from eco_library import transfer                                      # noqa: E402
from eco_library import quantum_horizon as qhm                        # noqa: E402
from eco_library.solvers import run_td                                # noqa: E402

DX = {"coarse": 0.2, "medium": 0.1, "fine": 0.05}
NFFT = {"coarse": 32768, "medium": 65536, "fine": 131072}
PARAMS = {"EplM": 1e8, "gamma": 1.0}
BASE = dict(t_end=1000.0, cfl=0.35, source_global=55.0, observer_global=95.0, sigma=4.0, surface=-40.0,
            x_left=-480.0, x_right=640.0, sample_every=2, source_t_end=1150.0, source_x_left=-600.0,
            scattering_step=0.02, scattering_x_right=600.0)
VARIANTS = {
    "base": {}, "jost_step": {"scattering_step": 0.01}, "plane50": {"surface": -50.0},
    "fftgrid2": {"_nfft_factor": 2}, "lowfreq": {"_low": "default_geometric"}, "cutoff2": {"_omega_max": 2.0},
    "half_dt": {"cfl": 0.175, "sample_every": 4},
    "right_dom": {"x_right": 700.0}, "left_dom": {"x_left": -530.0, "source_x_left": -650.0},
    "source_rec": {"source_t_end": 1300.0, "source_x_left": -700.0, "x_right": 700.0},
    "radius1200": {"scattering_x_right": 1200.0, "x_right": 1240.0, "_nfft_factor": 2},
    "series1300": {"_start": "series", "scattering_x_right": 1300.0, "x_right": 1340.0, "_nfft_factor": 2},
}
OMEGA_MAX = 1.5
TAU_B_MAX = 200.0
SERIES_OMEGA_MIN = 0.02
OUT = ROOT / "signatures" / "runs" / "qh-long-controls"


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def code_identity():
    return {"script_sha256": _sha(__file__), "quantum_horizon_sha256": _sha(LIB / "eco_library" / "quantum_horizon.py"),
            "reflection_sha256": _sha(LIB / "eco_library" / "reflection.py")}


def fft_nodes(nfft, dt, omega_max=OMEGA_MAX):
    """The reconstruction's FFT frequencies 0 < omega <= omega_max (same formula as qh_long_record.py)."""
    w = 2 * np.pi * np.fft.rfftfreq(nfft, dt)
    return w[(w > 0) & (w <= omega_max)]


def jost_grid(changes, nfft, dt):
    grid = fft_nodes(nfft, dt, changes.get("_omega_max", OMEGA_MAX))
    if changes.get("_low") == "default_geometric":
        grid = np.unique(np.r_[np.geomspace(1e-4, 1e-2, 36, endpoint=False), grid[grid >= 0.01]])
    return grid


def series_scattering(rt, grid, surface, observer, x_start, step):
    """R_barrier at plane 0, T_infinity, T_detector for the outgoing solution normalised to e^{i w r*} at infinity,
    started from the asymptotic series at x_start (omega >= SERIES_OMEGA_MIN) or a plane wave there (below)."""
    w = np.asarray(grid, float)
    r0 = float(rt["r_from_schwarzschild_rstar"](x_start, 1.0))
    psi = np.exp(1j * w * x_start).astype(complex)
    dpsi = 1j * w * psi
    hi = w >= SERIES_OMEGA_MIN
    S, dS, err, k, bad = reflection.outgoing_series(w[hi].astype(complex), r0)
    if bad.any():
        raise RuntimeError("outgoing series did not converge at the start radius")
    ph = np.exp(1j * w[hi] * x_start)
    psi[hi] = ph * S
    dpsi[hi] = ph * (1j * w[hi] * S + (1 - 2 / r0) * dS)
    adv = transfer.runtime()["_seam_advance"]           # frozen notebook cell 26 (hash-pinned loader)
    pd, dpd = adv(w + 0j, psi, dpsi, x_start, observer, 0.0, 2, 1.0, step)
    ps, dps = adv(w + 0j, pd, dpd, observer, surface, 0.0, 2, 1.0, step)
    A = 0.5 * (ps + dps / (1j * w)) * np.exp(-1j * w * surface)
    B = 0.5 * (ps - dps / (1j * w)) * np.exp(+1j * w * surface)
    return B / A, 1 / A, pd * np.exp(-1j * w * observer) / A, float(np.max(err))


def build(variant, level):
    changes = VARIANTS[variant]
    s = {**BASE, **{k: v for k, v in changes.items() if not k.startswith("_")}}
    dx = DX[level]
    dt = s["cfl"] * dx * s["sample_every"]
    nfft = NFFT[level] * changes.get("_nfft_factor", 1)
    grid = jost_grid(changes, nfft, dt)
    d_omega = float(np.max(np.diff(grid[grid >= 0.01])))
    guard = {"pi_over_d_omega_M": float(np.pi / d_omega), "longest_start_delay_M": 2 * s["scattering_x_right"] + TAU_B_MAX}
    guard["passed"] = bool(guard["longest_start_delay_M"] < guard["pi_over_d_omega_M"])
    if not guard["passed"]:
        raise SystemExit(f"alias guard failed for {variant}: {guard}")
    rt = qhm._runtime()
    bh = run_td("BH", {}, dx=dx, t_end=s["t_end"], cfl=s["cfl"], source_global=s["source_global"],
                observer_global=s["observer_global"], sigma=s["sigma"], x_left=s["x_left"], x_right=s["x_right"],
                sample_every=s["sample_every"])
    time = bh["t"]
    sdt = float(time[1] - time[0])
    sampling = sdt * np.arange(int(np.floor(s["source_t_end"] / sdt)) + 1)
    xs = np.arange(s["source_x_left"], s["x_right"] + .5 * dx, dx)
    vs = rt["rw_potential"](rt["r_from_schwarzschild_rstar"](xs))
    ts, sr, sm = rt["evolve_wave"](xs, vs, t_max=max(s["source_t_end"], float(sampling[-1]) + .2), cfl=s["cfl"],
                                   pulse_center=s["source_global"], pulse_width=s["sigma"],
                                   extraction_points={"observer": s["observer_global"], "monitor": s["surface"]},
                                   left_bc="outgoing", sample_every=s["sample_every"], derivative_points=("monitor",))
    source = {"time": sampling, "field": CubicSpline(ts, sr["monitor"], extrapolate=False)(sampling),
              "derivative": CubicSpline(ts, sr["monitor_dx"], extrapolate=False)(sampling), "surface": s["surface"]}
    series_err = None
    if changes.get("_start") == "series":
        rb, tb, te, series_err = series_scattering(rt, grid, s["surface"], s["observer_global"],
                                                   s["scattering_x_right"], s["scattering_step"])
    else:
        rb, tb, te = rt["barrier_coefficients_vectorized"](grid, 2, 1., xL=s["surface"], xR=s["scattering_x_right"],
                                                           step=s["scattering_step"], extract=s["observer_global"])
    scattering = {"omega": grid, "R_barrier": rb, "T_infinity": tb, "T_detector": te, "surface": s["surface"],
                  "observer": s["observer_global"]}
    resp = qhm.reconstruct(source, time, scattering, **PARAMS, surface=s["surface"], observer=s["observer_global"],
                           nfft=nfft, interpolation="pchip")
    nodes = fft_nodes(nfft, dt, float(grid[-1]) * (1 + 1e-9))
    fft_dev = float(np.max(np.abs(resp["omega"][1:nodes.size + 1] / nodes - 1)))   # time-grid rounding only
    source_return = min(s["source_global"] + s["surface"] - 2 * xs[0] - 8 * s["sigma"],
                        2 * xs[-1] - s["source_global"] - s["surface"] - 8 * s["sigma"])
    flux = float(np.max(abs(abs(rb) ** 2 + abs(tb) ** 2 - 1)))
    checks = {**{k: bool(v.get("passed")) for k, v in bh["checks"].items()},
              "source_stability": bool(sm["stability_pass"]), "source_boundary": bool(source_return > sampling[-1]),
              "barrier_flux": flux < 2e-6, "global_local_identity": resp["global_local_identity_error"] < 1e-12,
              "alias_guard": guard["passed"]}
    construction = {"jost_grid": "fft_nodes" if not changes.get("_low") else "fft_nodes_with_default_low",
                    "omega_max": float(grid[-1]), "omega_grid_n": int(grid.size), "d_omega": d_omega, "nfft": nfft,
                    "alias_guard": guard, "last_node_relative_offset": fft_dev}
    detail = {"variant": variant, "level": level, "dx": dx, "settings": s, "changes": changes, "params": PARAMS,
              "checks": checks, "barrier_flux_max": flux, "series_error_max": series_err,
              "source_return_M": float(source_return), "nfft": resp["nfft"], "omega_grid_n": int(len(grid)),
              "construction": construction, "code": code_identity()}
    return time, bh["psi"] + resp["correction"], bh["psi"], resp["correction"], detail


def independent(dx):
    s = dict(t_end=1000.0, surface=-40.0, observer=95.0, source_global=55.0, sigma=4.0, x_right=620.0)
    res = qhm.independent_td(dx=dx, **s, **PARAMS)
    detail = {"variant": "independent", "level": f"dx{dx:g}", "dx": dx, "settings": s, "params": PARAMS,
              "negative_lag_kernel_L2_fraction": res["negative_lag_kernel_L2_fraction"],
              "right_boundary_return_M": res["right_boundary_return_M"], "kernel_nfft": res["kernel_nfft"],
              "checks": {"right_boundary_causal": res["right_boundary_return_M"] > s["t_end"]}, "code": code_identity()}
    return res["time"], None, None, res["correction"], detail


def main(variant, level):
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = _time.time()
    if variant == "independent":
        t, psi, bh, corr, detail = independent(float(level))
        name = f"independent-dx{float(level):g}"
    else:
        t, psi, bh, corr, detail = build(variant, level)
        name = f"{variant}-{level}"
    detail["wall_seconds"] = round(_time.time() - t0, 1)
    arrays = {"t": t, "correction": corr, "detail": np.array(json.dumps(detail, default=float))}
    if psi is not None:
        arrays.update(psi=psi, bh=bh)
    np.savez(OUT / f"{name}.npz", **arrays)
    print(name, "checks", detail["checks"], "wall", detail["wall_seconds"])


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
