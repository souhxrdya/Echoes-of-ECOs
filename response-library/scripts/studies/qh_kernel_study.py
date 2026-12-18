"""The quantum-horizon reflection kernel: conventions, upper-half-plane poles, leading edge and the two validations.

usage: python scripts/studies/qh_kernel_study.py [--workers 4] [--output results/checks/qh-kernel-study.json]

Replaces results/checks/qh-1e6-study.json (kept, unchanged, in results/historical/qh-1e6-study/), whose kernel
fractions at E_Pl M = 1e10 and 1e12 are FFT floors and whose E_Pl M = 1e6 test compared two different kernels.
Every number here is recomputed from the frozen notebook's prescription (eco_library.quantum_horizon); nothing is
fitted.  Sections of the output:

conventions      time dependence exp(-i omega t); K(t) = (1/2 pi) int R(omega) exp(-i omega t) d omega; a causal kernel
                 (K = 0 for t < 0) needs R analytic for Im omega > 0; the library's kernel at a plane x_s is
                 k = irfft(conj(R_local), N) with R_local = R exp(2 i omega x_s), no window.
closed_form      R(omega) = (-i g omega/4 k E')^(-2 i omega/k) 2^(4s) Gamma(1/2+s) Gamma(1-s)/[Gamma(1/2-s) Gamma(1+s)],
                 s = i omega/k, k = 1/4M, E' = E_Pl M e^(-1/2), against the library's real-axis law (both signs).
poles            its continuation into Im omega > 0 has simple poles at omega_m = i k (m + 1/2) (from Gamma(1/2+s));
                 residues by contour integrals of the closed form against the analytic expression
                 Res_m = (k/i) ((-1)^m/m!) (g (m+1/2)/4E')^(2m+1) 2^(-4m-2) Gamma(m+3/2)/(m! Gamma(1/2-m)).
precursor        real-axis (Fourier) inversion closes in the upper half plane for t < 0, so the plane kernel has the
                 leading edge P(t) = sum_m i Res_m exp(k (m+1/2)(t + 2|x_s|)) at negative lags: checked against the
                 library's FFT kernel at E_Pl M = 1e6 (above the FFT floor).
causal_laplace   the Bromwich contour Im omega = c above the first pole gives a causal kernel K_c = K_F - P with P
                 continued to t > 0, which grows as exp(k t/2): computed by FFT on the line c = 0.2 and compared.
kernel_fractions the FFT negative-lag fraction |k(t<0)|/|k| per hierarchy and plane, with the wrap-around floor
                 estimate and label (eco_library.offfiducial.kernel_fraction_evidence), the residue value, and the
                 period scan that shows the floor falling.
plane_scan       waveform-level: production response (full kernel), the frequency-domain response with the PDE's
                 truncated wall kernel, and the independent wall PDE, at several wall planes and hierarchies; the
                 original statistic |P - Q|/|Q|, the like-for-like |C - Q|/|Q| and the leading edge |P - C|.
original_record  the E_Pl M = 1e6 block record of the original test, copied from the historical study file.
"""
from __future__ import annotations

import os
for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_key, "1")

import argparse
import hashlib
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.special import gamma as gamma_fn, loggamma

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT/"scripts"))

from eco_library import offfiducial as off, quantum_horizon as qh  # noqa: E402

KAPPA = .25
HIERARCHIES = (1e6, 3e6, 1e7, 3e7, 1e8, 1e10, 1e12)
PLANES = (-35., -40., -60.)
LATE = (190., 500.)
SCAN = [(1e6, s) for s in (-35., -36., -38., -40., -42., -44.)] + [(3e6, -40.), (1e7, -40.), (1e8, -35.),
                                                                   (1e8, -40.), (1e10, -40.), (1e12, -40.)]
SCAN_DX, SCAN_PDE_DX = .05, .025
HISTORICAL = ROOT/"results"/"historical"/"qh-1e6-study"/"qh-1e6-study.json"


def e_prime(EplM):
    return EplM*math.exp(-.5)


def closed_form(w, EplM, gamma=1.):
    """Analytic continuation of the prescription from omega > 0 (principal logarithm)."""
    w = np.asarray(w, complex)
    s = 1j*w/KAPPA
    log_r = (-2*s*np.log(-1j*gamma*w/(4*KAPPA*e_prime(EplM))) + 4*s*math.log(2.)
             + loggamma(.5+s) + loggamma(1-s) - loggamma(.5-s) - loggamma(1+s))
    return np.exp(log_r)


def residue(m, EplM, gamma=1.):
    """Residue of R at omega_m = i kappa (m + 1/2), from Gamma(1/2 + s) ~ (-1)^m/(m! (s + 1/2 + m))."""
    return ((KAPPA/1j)*((-1)**m/math.factorial(m))*(gamma*(m+.5)/(4*e_prime(EplM)))**(2*m+1)*2.**(-4*m-2)
            * gamma_fn(m+1.5)/(math.factorial(m)*gamma_fn(.5-m)))


def precursor(t, EplM, surface, terms=3):
    """Leading edge of the plane kernel at negative lags: sum_m i Res_m exp(kappa (m+1/2)(t - 2 surface))."""
    t = np.asarray(t, float)
    return sum((1j*residue(m, EplM)).real*np.exp(KAPPA*(m+.5)*(t-2*surface)) for m in range(terms))


def precursor_fraction(EplM, surface, terms=3):
    """|P(t<0)|/|K| in the continuum: |K|^2 = kappa/(2 pi^2) for |R| = exp(-pi|omega|/kappa)."""
    c = [(1j*residue(m, EplM)).real*math.exp(-2*KAPPA*(m+.5)*surface) for m in range(terms)]
    norm2 = sum(c[m]*c[n]/(KAPPA*(m+n+1)) for m in range(terms) for n in range(terms))
    return math.sqrt(norm2)/math.sqrt(KAPPA/(2*math.pi**2))


def plane_kernel(EplM, surface, h, nfft):
    rt = qh._runtime()
    w = 2*np.pi*np.fft.rfftfreq(nfft, h)
    return np.fft.irfft(np.conj(rt["quantum_local_reflection"](w, surface, kappa=KAPPA, EplM=EplM, gamma=1.)), nfft)


def pde_nfft(h, t_end=off.PDE_T_END):
    nt = int(np.ceil(t_end/h))+1
    return 1 << (max(32*nt, 32768)-1).bit_length(), nt


def fraction(EplM, surface, h, factor=1):
    nfft, nt = pde_nfft(h)
    nfft *= factor
    k = plane_kernel(EplM, surface, h, nfft)
    value = float(np.linalg.norm(k[nfft//2+1:])/np.linalg.norm(k))
    evidence = off.kernel_fraction_evidence(qh._runtime(), h, nfft, nt, surface, {"EplM": EplM, "gamma": 1.}, value)
    return {**evidence, "residue_value": precursor_fraction(EplM, surface)}


# ------------------------------------------------------------------------------------------- sections

def conventions():
    return {"time_dependence": "exp(-i omega t) (eco_library.quantum_horizon metadata fft_action)",
            "transform": "K(t) = (1/2 pi) int R(omega) exp(-i omega t) d omega; R(-omega) = conj R(omega) (real K)",
            "causality": "K(t) = 0 for t < 0 iff R is analytic and suitably bounded for Im omega > 0",
            "library_kernel": "k = irfft(conj(R_local), N) on rfftfreq(N, h), R_local = R exp(2 i omega x_s); "
                              "k[j] ~ h K(j h); indices N/2+1..N-1 are the negative lags; no window",
            "production_prescription": "frequency domain on the real axis: the response uses R on the real axis "
                                       "(equivalently the full periodic kernel, all lags)",
            "wall_prescription": "independent PDE: a causal wall at x_s that convolves the incoming wave with k at "
                                 "lags >= 0 only (k[0:nt]); the kernel at negative lags is omitted"}


def closed_form_check():
    w = np.geomspace(1e-4, 8., 4000)
    w = np.r_[-w[::-1], w]
    rt = qh._runtime()
    out = {}
    for E in (1e6, 1e8, 1e10, 1e12):
        lib = rt["quantum_reflection"](w, kappa=KAPPA, gamma=1., EplM=E)
        out[f"{E:g}"] = float(np.max(np.abs(closed_form(w, E)-lib)/np.abs(lib)))
    return {"grid": "omega = +-geomspace(1e-4, 8, 4000)", "max_relative_difference": out,
            "formula": "R = (-i g w/4 k E')^(-2 i w/k) 2^(4s) G(1/2+s) G(1-s)/[G(1/2-s) G(1+s)], s = i w/k, "
                       "E' = E_Pl M e^(-1/2), principal logarithm"}


def pole_check():
    rows = []
    theta = 2*np.pi*np.arange(512)/512
    for E in (1e6, 1e8):
        for m in range(3):
            center, radius = 1j*KAPPA*(m+.5), KAPPA/8
            z = center+radius*np.exp(1j*theta)
            numeric = complex(np.mean(closed_form(z, E)*radius*np.exp(1j*theta)))
            analytic = residue(m, E)
            rows.append({"EplM": E, "m": m, "pole": [0., KAPPA*(m+.5)], "residue_contour": [numeric.real, numeric.imag],
                         "residue_formula": [analytic.real, analytic.imag],
                         "relative_difference": abs(numeric-analytic)/abs(analytic)})
    # no other singularity or zero between the real axis and the first pole: winding number of R on a rectangle
    edge = np.linspace(-1., 1., 40001)
    lower, upper = .01, .2
    path = np.r_[edge+1j*lower, 1.+1j*np.linspace(lower, upper, 4001), edge[::-1]+1j*upper,
                 -1.+1j*np.linspace(upper, lower, 4001)]
    winding = {}
    for E in (1e6, 1e8):
        phase = np.unwrap(np.angle(closed_form(path, E)))
        winding[f"{E:g}"] = float((phase[-1]-phase[0])/(2*np.pi))
    return {"poles": rows, "winding_rectangle": {"re": [-1., 1.], "im": [lower, upper],
                                                 "zeros_minus_poles": winding, "expected": -1,
                                                 "contains": "the pole i kappa/2 only (zeros of R at i kappa (m+1))"}}


def precursor_check(E=1e6, surface=-40., h=.05):
    nfft, _ = pde_nfft(h)
    out = {}
    for factor in (1, 4):
        n = nfft*factor
        k = plane_kernel(E, surface, h, n)
        t = h*(np.arange(n)-n)                  # negative lags of indices n/2+1..n-1
        sel = slice(n//2+1, n)
        mask = (t[sel] >= -60.) & (t[sel] <= -1.)
        kt = k[sel][mask]/h
        p = precursor(t[sel][mask], E, surface)
        out[f"N x {factor}"] = {"nfft": n, "lags_M": [-60., -1.],
                                "max_relative_difference": float(np.max(np.abs(kt-p))/np.max(np.abs(p))),
                                "kernel_at_minus_1M": float(kt[-1]), "precursor_at_minus_1M": float(p[-1])}
    return {"EplM": E, "surface": surface, "dt_M": h, "comparison": out,
            "statement": "the FFT kernel at negative lags is the upper-half-plane residue sum; its sign and growth "
                         "towards t = 0 fix the exp(-i omega t) convention"}


def causal_laplace(E=1e6, surface=-40., h=.05, c=.2):
    nfft, _ = pde_nfft(h)
    w = 2*np.pi*np.fft.rfftfreq(nfft, h)
    t = h*np.arange(nfft)
    t = np.where(np.arange(nfft) > nfft//2, t-nfft*h, t)
    line = (w+1j*c).astype(complex)
    local = closed_form(line, E)*np.exp(2j*line*surface)
    sel = (t >= -60.) & (t <= 60.)
    bromwich = np.exp(c*t[sel])*np.fft.irfft(np.conj(local), nfft)[sel]/h      # R(-z*) = conj R(z) on the line
    fourier = plane_kernel(E, surface, h, nfft)/h
    p0 = (1j*residue(0, E)).real*np.exp(KAPPA*.5*(t[sel]-2*surface))
    predicted = fourier[sel]-p0
    neg = t[sel] < -1.
    peak = float(np.max(np.abs(fourier)))
    return {"EplM": E, "surface": surface, "line_Im_omega": c, "dt_M": h, "nfft": nfft, "lags_M": [-60., 60.],
            "max_abs_bromwich_minus_prediction": float(np.max(np.abs(bromwich-predicted))),
            "max_abs_kernel": peak, "max_abs_bromwich_at_negative_lags": float(np.max(np.abs(bromwich[neg]))),
            "growing_term_at_lag_M": {f"{x:g}": float((1j*residue(0, E)).real*math.exp(KAPPA*.5*(x-2*surface)))
                                      for x in (0., 20., 40., 60.)},
            "lag_where_growing_term_reaches_kernel_peak_M": float(
                2/KAPPA*math.log(peak/((1j*residue(0, E)).real*math.exp(-KAPPA*surface)))),
            "growth_e_folding_M": 2/KAPPA,
            "statement": "Laplace inversion above the pole is causal (zero at negative lags) but equals the "
                         "Fourier kernel minus the leading edge continued to t > 0, which grows as exp(kappa t/2): "
                         "unstable; the production (Fourier) inversion is stable but keeps the leading edge at "
                         "negative lags"}


def kernel_fractions():
    """At h = 0.05; the FFT period N h is the same at every PDE level (N is the next power of two >= 32 nt and
    nt ~ 1/h), so the floor and the fraction are those of the levels 0.025 and 0.0125 too."""
    h = .05
    table = {f"{E:g} x_s={s:g}": fraction(E, s, h) for E in HIERARCHIES for s in PLANES}
    period = {f"{E:g}": {f"N x {f}": {k: v for k, v in fraction(E, -40., h, f).items() if k != "fft"} for f in (1, 4)}
              for E in (1e6, 1e8, 1e10, 1e12)}
    return {"dt_M": h, "period_M": pde_nfft(h)[0]*h, "table": table, "period_scan_x_s=-40": period,
            "rule": "MEASURED iff the FFT value >= qh_kernel_floor_factor x the wrap-around floor estimate "
                    "(eco_library.offfiducial.kernel_fraction_evidence); otherwise UPPER_LIMIT_NUMERICAL_FLOOR",
            "residue_value": "continuum |P(t<0)|/|K| of the residue sum (m = 0, 1, 2)",
            "historical_values": historical_fractions()}


def historical_fractions():
    """The values of the replaced study, each labelled at its own FFT period (computed at h = 0.05: the fraction does
    not depend on h at fixed period, as the stored h = 0.05 and 0.0125 values show)."""
    if not HISTORICAL.exists():
        return None
    old = json.loads(HISTORICAL.read_text(encoding="utf8"))["kernel_negative_lag_fraction_vs_hierarchy_and_plane"]
    out = {}
    for key, row in old.items():
        E = float(key)
        labels = {"neg_h0.0125": fraction(E, -40., .05), "neg_h0.05": fraction(E, -40., .05),
                  "neg_nfft_x4": fraction(E, -40., .05, 4)}
        out[key] = {name: {"stored_value": row[name], "recomputed_value": lab["value"], "label": lab["value_state"],
                           "wrap_around_floor_estimate": lab["wrap_around_floor_estimate"],
                           "residue_value": lab["residue_value"], "period_M": lab["fft"]["period_M"]}
                    for name, lab in labels.items()}
    return out


def scan_point(job):
    E, surface = job
    import qh_causal_control as causal
    started = time.perf_counter()
    res = qh.run_quantum_horizon({"EplM": E}, dx=SCAN_DX, surface=surface, independent_dx=SCAN_PDE_DX)
    t = res["t"]
    wall = causal.wall_kernel(SCAN_PDE_DX, t_end=float(t[-1])+.1, surface=surface, EplM=E)   # the PDE's history
    response = causal.response_with_wall(res["source"], t, res["scattering"], wall, nfft=int(res["response"]["nfft"]))
    production, truncated = res["response"]["correction"], response["correction"]
    pde = res["independent"]["correction_on_output_grid"]
    late = (t >= LATE[0]) & (t <= LATE[1])
    norm = lambda y: float(np.linalg.norm(y[late]))
    same_kernel = (wall["nfft"] == res["independent"]["kernel_nfft"]
                   and abs(wall["negative_lag_L2_fraction"]/res["independent"]["negative_lag_kernel_L2_fraction"]-1) < 1e-12)
    return {"EplM": E, "surface": surface, "production_dx": SCAN_DX, "pde_dx": SCAN_PDE_DX,
            "original_relative": norm(production-pde)/norm(pde),
            "like_for_like_relative": norm(truncated-pde)/norm(pde),
            "leading_edge_relative_to_production": norm(production-truncated)/norm(production),
            "leading_edge_relative_to_pde": norm(production-truncated)/norm(pde),
            "library_raw_late_relative_L2": res["independent"]["raw_late_relative_L2"],
            "analytic_reconstruction_equals_production": bool(np.array_equal(response["analytic_OWA_correction"],
                                                                             production)),
            "same_kernel_in_both": bool(same_kernel),
            "kernel_negative_lag_fraction": res["independent"]["negative_lag_kernel_L2_fraction"],
            "residue_fraction": precursor_fraction(E, surface),
            "wall_V": float(qh._runtime()["rw_potential"](qh._runtime()["r_from_schwarzschild_rstar"](
                np.array([surface])), 2, 1.)[0]),
            "seconds": time.perf_counter()-started}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--output", type=Path, default=ROOT/"results"/"checks"/"qh-kernel-study.json")
    args = ap.parse_args(argv)
    started = time.perf_counter()
    with ProcessPoolExecutor(args.workers) as pool:
        scan = pool.map(scan_point, SCAN)
        out = {"study": "qh-kernel-study", "version": 1, "units": "M = 1", "kappa": KAPPA, "gamma": 1.,
               "conventions": conventions(), "closed_form": closed_form_check(), "poles": pole_check(),
               "precursor": precursor_check(), "causal_laplace": causal_laplace(),
               "kernel_fractions": kernel_fractions()}
        rows = list(scan)
    gate = off.POLICY["qh_independent_late_gate"]
    out["plane_scan"] = {"rows": rows, "late_window_M": list(LATE), "gate": gate,
                         "admissible_planes": "V(x_s) < 1e-8 (eco_library.quantum_horizon.independent_td)",
                         "original_passes": [r["original_relative"] < gate for r in rows],
                         "like_for_like_passes": [r["like_for_like_relative"] < gate for r in rows],
                         "edge_over_residue_fraction": [r["leading_edge_relative_to_pde"]/r["residue_fraction"]
                                                        for r in rows]}
    if HISTORICAL.exists():
        raw = HISTORICAL.read_bytes()
        out["original_record"] = {"file": HISTORICAL.relative_to(ROOT).as_posix(),
                                  "sha256": hashlib.sha256(raw).hexdigest(),
                                  "record": json.loads(raw)["original_record"],
                                  "status": ("retained: the INCONCLUSIVE label of E_Pl M = 1e6 is the record of the "
                                             "original test, which compared different kernels")}
    src = Path(__file__).read_bytes()
    out["producer"] = {"script": "scripts/studies/qh_kernel_study.py", "sha256": hashlib.sha256(src).hexdigest(),
                       "quantum_horizon_sha256": hashlib.sha256((ROOT/"eco_library"/"quantum_horizon.py")
                                                                .read_bytes()).hexdigest(),
                       "offfiducial_sha256": hashlib.sha256((ROOT/"eco_library"/"offfiducial.py")
                                                            .read_bytes()).hexdigest()}
    out["is_error_bound"] = False
    out["wall_seconds"] = time.perf_counter()-started
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False)+"\n", encoding="utf8", newline="\n")
    print(json.dumps({"closed_form": out["closed_form"]["max_relative_difference"],
                      "residues": [r["relative_difference"] for r in out["poles"]["poles"]],
                      "winding": out["poles"]["winding_rectangle"]["zeros_minus_poles"],
                      "precursor": {k: v["max_relative_difference"] for k, v in out["precursor"]["comparison"].items()},
                      "laplace": out["causal_laplace"]["max_abs_bromwich_minus_prediction"]}, indent=1))
    for r in rows:
        print(f"E={r['EplM']:g} x_s={r['surface']:g}: original {r['original_relative']:.4e} like-for-like "
              f"{r['like_for_like_relative']:.4e} edge {r['leading_edge_relative_to_production']:.4e} "
              f"same kernel {r['same_kernel_in_both']} ({r['seconds']:.0f} s)")
    print(f"wrote {args.output} ({out['wall_seconds']:.0f} s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
