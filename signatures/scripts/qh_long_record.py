"""Targeted addition (not version 1): the QH response at E_Pl M = 1e8 recorded to 1000 M.

Question: does the OWA prescription produce a train of >= 3 separated, regularly spaced packets, which the
520 M E0 record cannot show (at most two packets fit)?  The run uses the library's production function
``eco_library.quantum_horizon.run_quantum_horizon`` unchanged, with the E0 experiment and the production
settings (surface -40, scattering step 0.02, scattering right edge 200, CFL 0.35, sample_every 2); only
the record length and the domains change so that no boundary return reaches the observer or the source
monitor before the record ends (checked by the function's own boundary checks):

  t_end 520 -> 1000;  x_left -250 -> -480;  x_right 400 -> 640;  source_t_end 650 -> 1150;
  source_x_left -400 -> -600.

Usage (from the repository root):
  python signatures/scripts/qh_long_record.py LEVEL [SCATTERING_X_RIGHT]     (LEVEL: coarse|medium|fine)
Writes signatures/runs/qh-long/qh-EplM-1e+08-T1000-<level>[-xR<value>].npz with t, psi, the BH stage, the
stored correction, the checks and the settings.  SCATTERING_X_RIGHT (default 200, the production value) is
the plane where the Jost solution is started as a pure outgoing plane wave; a test of its effect on long
records is the reason for the option (see controls.py).
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "response-library"))
from eco_library.quantum_horizon import run_quantum_horizon  # noqa: E402

DX = {"coarse": 0.2, "medium": 0.1, "fine": 0.05}
SETTINGS = dict(t_end=1000.0, cfl=0.35, source_global=55.0, observer_global=95.0, sigma=4.0, surface=-40.0,
                x_left=-480.0, x_right=640.0, sample_every=2, source_t_end=1150.0, source_x_left=-600.0,
                scattering_step=0.02, scattering_x_right=200.0)
PARAMS = {"EplM": 1e8, "gamma": 1.0}


def main(level: str, x_r: float = 200.0) -> None:
    out = ROOT / "signatures" / "runs" / "qh-long"
    out.mkdir(parents=True, exist_ok=True)
    settings = {**SETTINGS, "scattering_x_right": float(x_r)}
    res = run_quantum_horizon(PARAMS, dx=DX[level], **settings)
    checks = {k: bool(v.get("passed")) if isinstance(v, dict) else bool(v) for k, v in res["checks"].items()}
    detail = json.dumps({"checks": res["checks"], "settings": {**settings, "dx": DX[level]}, "params": PARAMS,
                         "solver_status": res["metadata"]["solver_status"]}, default=float)
    tag = "" if float(x_r) == 200.0 else f"-xR{float(x_r):g}"
    np.savez(out / f"qh-EplM-1e+08-T1000-{level}{tag}.npz", t=res["t"], psi=res["psi"], bh=res["bh_reference"]["psi"],
             correction=res["response"]["correction"], detail=np.array(detail))
    print(level, "checks", checks, "status", res["metadata"]["solver_status"])


if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 200.0)
