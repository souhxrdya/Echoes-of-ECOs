"""Targeted addition (not version 1): the QH response at E_Pl M = 1e8 recorded to 1000 M.

Question: does the OWA prescription produce a train of >= 3 separated, regularly spaced packets, which the
520 M E0 record cannot show (at most two packets fit)?  The run uses the library's production function
``eco_library.quantum_horizon.run_quantum_horizon`` unchanged, with the E0 experiment and the production
settings (surface -40, scattering step 0.02, CFL 0.35, sample_every 2); the record length and the domains change
so that no boundary return reaches the observer or the source monitor before the record ends (checked by the
function's own boundary checks), the Jost start plane moves out, and the Jost data are computed at the record's
own FFT frequencies:

  t_end 520 -> 1000;  x_left -250 -> -480;  x_right 400 -> 640;  source_t_end 650 -> 1150;
  source_x_left -400 -> -600;  scattering_x_right 200 -> 600;
  Jost grid: the library default (uniform spacing 0.00356 above 0.01) -> the FFT nodes 0 < omega <= 1.5 of the
  reconstruction (spacing 2 pi / (nfft dt) = 0.00137, nfft = 32768 / 65536 / 131072 for coarse / medium / fine,
  the library's default length; 1095 frequencies, identical for all levels).

Why the grid matters.  A plane-wave Jost start at x_R reflects weakly (the l(l+1)/r^2 tail beyond x_R is
neglected), so every packet acquires delayed copies about 2 (x_R - 95) and 2 x_R + tau_b later.  Jost data sampled
with spacing d_omega and interpolated to the FFT grid represent delays only within +-pi/d_omega; longer delays fold
back into the record.  On the default grid (pi/d_omega = 883 M) the x_R = 600 copies (1010 M and about 1370 M)
fold to about -757 M and -397 M and contaminate packets 3-5 (up to about 5% of the fifth packet's crest; measured
against a series start, a nested grid and the library's independent time-domain construction).  At the FFT nodes
no interpolation is needed and pi/d_omega = 2294 M, so the copies stay after 1000 M.  The guard below refuses a
run whose start-plane delays could fold: 2 x_R + TAU_B_MAX must be below pi/d_omega.

Usage (from the repository root):
  python signatures/scripts/qh_long_record.py LEVEL [SCATTERING_X_RIGHT] [--default-grid]
Writes signatures/runs/qh-long/qh-EplM-1e+08-T1000-<level>-xR<value>-fftgrid.npz (t, psi, the BH stage, the stored
correction, the checks, the settings, the construction and the code identity).  ``--default-grid`` reproduces the
earlier construction on the library's default grid (file without the -fftgrid suffix), kept only as the aliasing
demonstration; the guard is then reported, not enforced.  The analysis (eco_signatures.qhlong) reads the
-xR600-fftgrid files for all three levels.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
LIB = ROOT / "response-library"
sys.path.insert(0, str(LIB))
from eco_library.quantum_horizon import run_quantum_horizon  # noqa: E402

DX = {"coarse": 0.2, "medium": 0.1, "fine": 0.05}
NFFT = {"coarse": 32768, "medium": 65536, "fine": 131072}   # the library's default length for each level
SETTINGS = dict(t_end=1000.0, cfl=0.35, source_global=55.0, observer_global=95.0, sigma=4.0, surface=-40.0,
                x_left=-480.0, x_right=640.0, sample_every=2, source_t_end=1150.0, source_x_left=-600.0,
                scattering_step=0.02, scattering_x_right=200.0)
PARAMS = {"EplM": 1e8, "gamma": 1.0}
OMEGA_MAX = 1.5            # the library's Jost band (default grid end); K = 0 above the last Jost frequency
TAU_B_MAX = 200.0          # bound on the barrier delay in the second start-plane copy (2 x_R + tau_b)


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def code_identity():
    return {"script_sha256": _sha(__file__),
            "quantum_horizon_sha256": _sha(LIB / "eco_library" / "quantum_horizon.py"),
            "reflection_sha256": _sha(LIB / "eco_library" / "reflection.py")}


def fft_nodes(nfft: int, dt: float, omega_max: float = OMEGA_MAX) -> np.ndarray:
    """The reconstruction's FFT frequencies 0 < omega <= omega_max (the same formula as the library's spectrum)."""
    w = 2 * np.pi * np.fft.rfftfreq(nfft, dt)
    return w[(w > 0) & (w <= omega_max)]


def alias_guard(x_r: float, d_omega: float) -> dict:
    limit = float(np.pi / d_omega)
    longest = 2.0 * x_r + TAU_B_MAX
    return {"pi_over_d_omega_M": limit, "longest_start_delay_M": longest, "passed": bool(longest < limit)}


def main(level: str, x_r: float = 600.0, default_grid: bool = False) -> None:
    out = ROOT / "signatures" / "runs" / "qh-long"
    out.mkdir(parents=True, exist_ok=True)
    settings = {**SETTINGS, "scattering_x_right": float(x_r)}
    dt = settings["cfl"] * DX[level] * settings["sample_every"]
    if default_grid:
        grid, nfft = None, None
        guard = alias_guard(x_r, 1.49 / 419)
        construction = {"jost_grid": "library default", "alias_guard": guard}
    else:
        nfft = NFFT[level]
        grid = fft_nodes(nfft, dt)
        guard = alias_guard(x_r, float(grid[1] - grid[0]))
        if not guard["passed"]:
            raise SystemExit(f"alias guard: start-plane delays up to {guard['longest_start_delay_M']:g} M exceed "
                             f"pi/d_omega = {guard['pi_over_d_omega_M']:.0f} M")
        construction = {"jost_grid": "fft_nodes", "omega_max": OMEGA_MAX, "omega_grid_n": int(grid.size),
                        "d_omega": float(grid[1] - grid[0]), "nfft": nfft, "alias_guard": guard}
    res = run_quantum_horizon(PARAMS, dx=DX[level], omega_grid=grid, nfft=nfft, **settings)
    if not default_grid:
        w_fft = res["response"]["omega"][1:grid.size + 1]
        dev = float(np.max(np.abs(w_fft / grid - 1)))
        if res["response"]["nfft"] != nfft or dev > 1e-12:
            raise SystemExit(f"the reconstruction's FFT frequencies differ from the Jost grid (max rel. {dev:.1e})")
        construction["fft_node_max_relative_offset"] = dev     # time-grid rounding only; pchip is exact at its nodes
    construction["nfft_used"] = int(res["response"]["nfft"])
    checks = {k: bool(v.get("passed")) if isinstance(v, dict) else bool(v) for k, v in res["checks"].items()}
    detail = json.dumps({"checks": res["checks"], "settings": {**settings, "dx": DX[level]}, "params": PARAMS,
                         "solver_status": res["metadata"]["solver_status"], "construction": construction,
                         "level": level, "code": code_identity()}, default=float)
    tag = ("" if float(x_r) == 200.0 else f"-xR{float(x_r):g}") + ("" if default_grid else "-fftgrid")
    np.savez(out / f"qh-EplM-1e+08-T1000-{level}{tag}.npz", t=res["t"], psi=res["psi"], bh=res["bh_reference"]["psi"],
             correction=res["response"]["correction"], detail=np.array(detail))
    print(level, tag, "checks", checks, "status", res["metadata"]["solver_status"], "guard", guard)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    main(args[0], float(args[1]) if len(args) > 1 else 600.0, "--default-grid" in sys.argv)
