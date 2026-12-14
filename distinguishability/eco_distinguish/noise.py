"""The stored Advanced LIGO design curve and the strain-shape weighting of Regge-Wheeler records (METHOD.md, sec. 6).

The curve is LIGO-T1800044-v5 ``aLIGODesign.txt``: an amplitude spectral density (1/sqrt(Hz)) on 3000 log-spaced
frequencies from 5 to 5000 Hz.  S_n = ASD^2.  Frequencies outside the stored range raise: nothing is extrapolated.

Q (the evolved field) is half the time derivative of the CPM function (Martel & Poisson 2005, eq. 5.18) and the strain
is proportional to the CPM function at null infinity (their eqs. 6.12-6.15), so the strain-shape spectrum is
2 Q~(omega) / (-i omega).  Constant factors (angles, distance, the 2) are common to every record and dropped: the
weight applied to |Q~|^2 is 1 / (f^2 S_n(f)) on the band (conversion TI), or 1 / S_n(f) applied to the spectrum of an
explicitly integrated strain (conversion IT).
"""
from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import conventions as C

F_REF = 100.0      # Hz: fixed normalization frequency of the weights (cancels in every statistic)
DATA_DIR = Path(__file__).resolve().parent.parent / "data"
CURVE_FILE = DATA_DIR / "aLIGODesign_T1800044-v5.txt"
PROVENANCE_FILE = DATA_DIR / "aLIGODesign_T1800044-v5.json"


class NoiseCurveError(RuntimeError):
    pass


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


@dataclass(frozen=True)
class NoiseCurve:
    f: np.ndarray
    asd: np.ndarray
    sha256: str
    provenance: dict

    def psd(self, f, method: str = C.NOISE_INTERP) -> np.ndarray:
        """One-sided PSD at f (Hz).  Raises for any f outside the stored range (no extrapolation)."""
        f = np.asarray(f, dtype=float)
        if f.size and (np.min(f) < self.f[0] * (1 - 1e-12) or np.max(f) > self.f[-1] * (1 + 1e-12)):
            raise NoiseCurveError(f"frequency outside the stored curve [{self.f[0]}, {self.f[-1]}] Hz: "
                                  f"[{np.min(f)}, {np.max(f)}]")
        fc = np.clip(f, self.f[0], self.f[-1])
        if method == "loglog":
            return np.exp(2.0 * np.interp(np.log(fc), np.log(self.f), np.log(self.asd)))
        if method == "linpsd":
            return np.interp(fc, self.f, self.asd ** 2)
        raise ValueError(f"unknown noise interpolation {method!r}")

    def summary(self) -> dict:
        i = int(np.argmin(self.asd))
        return {"file": CURVE_FILE.name, "sha256": self.sha256, "n_points": int(self.f.size),
                "f_min_hz": float(self.f[0]), "f_max_hz": float(self.f[-1]), "asd_min": float(self.asd[i]),
                "f_at_asd_min_hz": float(self.f[i]), "quantity": "ASD [1/sqrt(Hz)]; S_n = ASD^2",
                "interpolation": "linear in log ASD vs log f (variant: linear in PSD vs f)",
                "provenance": self.provenance}


def load_curve() -> NoiseCurve:
    """Load and verify the stored curve against its provenance record."""
    prov = json.loads(PROVENANCE_FILE.read_text(encoding="utf8"))
    sha = sha256_file(CURVE_FILE)
    if sha != prov["sha256"]:
        raise NoiseCurveError(f"{CURVE_FILE.name}: sha256 {sha} differs from the provenance record {prov['sha256']}")
    d = np.loadtxt(CURVE_FILE)
    if d.ndim != 2 or d.shape[1] != 2:
        raise NoiseCurveError("the curve must have two columns (frequency, ASD)")
    f, asd = d[:, 0], d[:, 1]
    if d.shape[0] != prov["n_points"] or not np.all(np.diff(f) > 0) or not np.all(asd > 0):
        raise NoiseCurveError("the curve is not strictly increasing in frequency with positive ASD")
    if abs(f[0] - prov["frequency_range_hz"][0]) > 1e-9 or abs(f[-1] - prov["frequency_range_hz"][1]) > 1e-9:
        raise NoiseCurveError("frequency range differs from the provenance record")
    if not (1e-25 < np.min(asd) < 1e-22):
        raise NoiseCurveError("the values are not an amplitude spectral density in 1/sqrt(Hz)")
    return NoiseCurve(f, asd, sha, prov)


def band_mask(freq_hz: np.ndarray, mass: float, x_min=C.X_MIN, f_det=C.F_DET) -> np.ndarray:
    lo, hi = C.band(mass, x_min=x_min, f_det=f_det)
    return (freq_hz >= lo) & (freq_hz <= hi)


def weights(curve: NoiseCurve, omega: np.ndarray, mass: float, conversion: str = C.CONVERSION,
            x_min=C.X_MIN, f_det=C.F_DET, interp: str = C.NOISE_INTERP) -> tuple:
    """(bins, w): the frame bins inside the band and the weight applied to the record's spectrum there.

    ``omega`` are the frame's angular frequencies in 1/M.  TI: w = 1 / (f^2 S_n) acting on Q~ (strain shape
    2 Q~ / (-i omega), constants dropped); IT: w = 1 / S_n acting on the spectrum of an integrated strain."""
    f = omega / (2.0 * np.pi * C.T_MSUN * mass)
    bins = np.flatnonzero(band_mask(f, mass, x_min=x_min, f_det=f_det))
    if bins.size == 0:
        raise NoiseCurveError(f"empty band at {mass} M_sun")
    sn = curve.psd(f[bins], interp)
    # A fixed, frame-independent scale (the weight at F_REF) keeps the numbers near unity; every statistic is a ratio
    # of inner products at the same mass, so it cancels, and frames of different length stay comparable.
    sn_ref = float(curve.psd(np.array([F_REF]), interp)[0])
    if conversion == "TI":
        w = (F_REF ** 2 * sn_ref) / (f[bins] ** 2 * sn)
    elif conversion == "IT":
        w = sn_ref / sn
    else:
        raise ValueError(f"unknown conversion {conversion!r}")
    return bins, w


def integrated_strain(q: np.ndarray, dt: float) -> np.ndarray:
    """h(t) = 2 int_0^t Q dt' from the record start (trapezoid); used only by the IT variant."""
    h = np.empty_like(q)
    h[0] = 0.0
    h[1:] = 2.0 * np.cumsum(0.5 * (q[1:] + q[:-1]) * dt)
    return h


def finite_radius_factor_sq(x) -> np.ndarray:
    """|1 + 3i/x - 3/x^2|^2 = 1 + 3/x^2 + 9/x^4: the outgoing flat-space l = 2 field at x = omega r relative to its
    asymptotic amplitude (squared)."""
    x = np.asarray(x, dtype=float)
    return 1.0 + 3.0 / x ** 2 + 9.0 / x ** 4
