"""Every statistic of one pair of records under one method setting (METHOD.md, secs. 3-6).

``Settings`` is one method variant (production by default); ``Context`` holds its frames, inner-product spaces and
reference norms; ``evaluate(a, b, d, ctx)`` returns a flat dict of scalars for records a, b and their exact
difference d = a - b (formed from runs, so shared runs cancel exactly).

Keys: ``w:<W>:<stat>`` (white) and ``n<mass>:<W>:<stat>`` (noise-weighted).  Statistics:
  D_SC, M_SC                         source clock (no shift, no phase)
  M_tau, tau_tau                     time only, |tau| <= shift_main
  M_tauphi, tau, phi, A, ...         time and phase, |tau| <= shift_main (white also 20 and 50 M demonstrations)
  M_PA, D_PA, dtau_PA, dA_PA         prompt-anchored: (tau, phi, A) fitted on PR, held fixed in W; the free optimum's
                                     delay and amplitude relative to the anchor are kept as separate measurements
  norm_a, norm_b                     window norms over the common reference (white: N_ref; noise: BH PR norm)
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace
from typing import Dict, Optional

import numpy as np

from . import conventions as C
from . import core, noise


@dataclass(frozen=True)
class Settings:
    name: str = "production"
    windows: tuple = tuple(C.WINDOWS.items())
    pad: int = C.PAD_FACTOR
    white_ramp: float = C.WHITE_GATE
    noise_ramp: float = C.NOISE_RAMP
    conversion: str = C.CONVERSION
    x_min: Optional[float] = C.X_MIN
    f_det: float = C.F_DET
    noise_interp: str = C.NOISE_INTERP
    optimizer: str = "brent"
    shift_main: float = C.SHIFT_MAX
    shift_demo: tuple = C.SHIFT_DEMO
    masses: tuple = C.MASSES
    white: bool = True
    noise: bool = True
    anchor: str = C.ANCHOR

    def bounds(self, w: str) -> tuple:
        return dict(self.windows)[w]

    def describe(self) -> dict:
        return {"name": self.name, "windows": {k: list(v) for k, v in self.windows}, "pad": self.pad,
                "white_ramp": self.white_ramp, "noise_ramp": self.noise_ramp, "conversion": self.conversion,
                "x_min": self.x_min, "f_det": self.f_det, "noise_interp": self.noise_interp,
                "optimizer": self.optimizer, "shift_main": self.shift_main, "shift_demo": list(self.shift_demo),
                "masses": list(self.masses), "anchor": self.anchor}


PRODUCTION = Settings()


def _with_windows(**over) -> tuple:
    d = dict(C.WINDOWS)
    d.update(over)
    return tuple(d.items())


def variants() -> Dict[str, Settings]:
    """The declared method variants (METHOD.md, sec. 8); each changes one choice of the production setting."""
    p = PRODUCTION
    v = {
        "white_tukey5": replace(p, name="white_tukey5", white_ramp=C.WHITE_GATE_VARIANT, noise=False),
        "split145": replace(p, name="split145", windows=_with_windows(**C.EDGE_VARIANTS["split145"])),
        "split155": replace(p, name="split155", windows=_with_windows(**C.EDGE_VARIANTS["split155"])),
        "end450": replace(p, name="end450", windows=_with_windows(**C.EDGE_VARIANTS["end450"])),
        "shift20": replace(p, name="shift20", shift_main=20.0, shift_demo=()),
        "shift50": replace(p, name="shift50", shift_main=50.0, shift_demo=()),
        "pad4": replace(p, name="pad4", pad=C.PAD_VARIANTS[0]),
        "pad16": replace(p, name="pad16", pad=C.PAD_VARIANTS[1]),
        "parabolic": replace(p, name="parabolic", optimizer="parabolic"),
        "anchorP": replace(p, name="anchorP", anchor="P"),
    }
    for r in C.NOISE_RAMP_VARIANTS:
        v[f"ramp{r:g}"] = replace(p, name=f"ramp{r:g}", noise_ramp=r, white=False)
    v["IT"] = replace(p, name="IT", conversion="IT", white=False)
    for x in C.X_MIN_VARIANTS:
        k = "xmin_none" if x is None else f"xmin{x:g}"
        v[k] = replace(p, name=k, x_min=x, white=False)
    v["fdet20"] = replace(p, name="fdet20", f_det=C.F_DET_VARIANT, white=False)
    v["linpsd"] = replace(p, name="linpsd", noise_interp="linpsd", white=False)
    return v


@dataclass
class Context:
    settings: Settings
    t: np.ndarray
    frames: Dict[str, core.Frame]
    white: Dict[str, core.Space]
    noisy: Dict[float, Dict[str, core.Space]]
    n_ref: float                              # white BH PR norm (production: 2.35745)
    n_ref_noise: Dict[float, float]
    extra: dict = field(default_factory=dict)


def make_context(t: np.ndarray, bh_ref: np.ndarray, settings: Settings = PRODUCTION, curve=None) -> Context:
    """Frames, spaces and reference norms.  ``bh_ref`` is the fine BH record that defines N_ref."""
    s = settings
    frames = {w: core.make_frame(t, s.bounds(w), pad=s.pad) for w, _ in s.windows}
    white = {w: core.white_space(fr) for w, fr in frames.items()}
    fpr = frames[C.ANCHOR]
    n_ref = white[C.ANCHOR].norm(core.spectrum(fpr, core.segment(fpr, bh_ref, s.white_ramp)))
    noisy, n_ref_noise = {}, {}
    if s.noise:
        curve = curve or noise.load_curve()
        for m in s.masses:
            noisy[m] = {}
            for w, fr in frames.items():
                bins, wt = noise.weights(curve, fr.omega, m, s.conversion, s.x_min, s.f_det, s.noise_interp)
                noisy[m][w] = core.noise_space(fr, bins, wt)
            n_ref_noise[m] = noisy[m][C.ANCHOR].norm(_noise_spectrum(fpr, bh_ref, s, t))
    return Context(s, t, frames, white, noisy, n_ref, n_ref_noise)


def _noise_spectrum(fr: core.Frame, x: np.ndarray, s: Settings, t: np.ndarray) -> np.ndarray:
    """TI: the tapered Q segment (the weight carries 1/f^2).  IT: the explicitly integrated strain from the record
    start, taper-weighted mean removed, then tapered."""
    if s.conversion == "TI":
        return core.spectrum(fr, core.segment(fr, x, s.noise_ramp))
    h = noise.integrated_strain(x, float(t[1] - t[0]))
    seg = h[fr.i0:fr.i0 + fr.n]
    g = core.gate(fr.n, s.noise_ramp, fr.dt)
    seg = (seg - np.sum(g * seg) / np.sum(g)) * g
    return core.spectrum(fr, seg)


def _block(out: dict, pre: str, sp: core.Space, A, B, D, ref: float, shifts: tuple, s: Settings,
           anchor: Optional[dict], white: bool) -> dict:
    na, nb = sp.norm(A), sp.norm(B)
    out[f"{pre}:norm_a"] = na / ref
    out[f"{pre}:norm_b"] = nb / ref
    out[f"{pre}:D_SC"] = math.sqrt(max(sp.inner(D, D), 0.0)) / ref
    out[f"{pre}:M_SC"] = 0.5 * core.normalized_distance_sq(sp, A, B, D) if na > 0 and nb > 0 else float("nan")
    if white:
        r = core.mismatch_opt(sp, A, B, s.shift_main, False, s.optimizer)
        out[f"{pre}:M_tau"], out[f"{pre}:tau_tau"] = r["M"], r["tau"]
        out[f"{pre}:boundary_tau"] = float(r["boundary"])
    main = None
    for k, dlt in enumerate((s.shift_main,) + tuple(shifts)):
        r = core.mismatch_opt(sp, A, B, dlt, True, s.optimizer, with_support=white)
        suf = "" if k == 0 else f"{dlt:g}"
        out[f"{pre}:M_tauphi{suf}"] = r["M"]
        out[f"{pre}:tau{suf}"] = r["tau"]
        out[f"{pre}:phi{suf}"] = r["phi"]
        out[f"{pre}:A{suf}"] = r["A"]
        out[f"{pre}:boundary{suf}"] = float(r["boundary"])
        if white:
            out[f"{pre}:support{suf}"] = r.get("support_loss", float("nan"))
        if k == 0:
            main = r
    if anchor is not None and main is not None:
        fa = core.fixed_alignment(sp, A, B, anchor["tau"], anchor["phi"], anchor["A"], ref)
        out[f"{pre}:M_PA"], out[f"{pre}:D_PA"] = fa["M"], fa["D"]
        out[f"{pre}:dtau_PA"] = main["tau"] - anchor["tau"]
        out[f"{pre}:dA_PA"] = main["A"] / anchor["A"] if anchor["A"] != 0 else float("nan")
    return main


def evaluate(a: np.ndarray, b: np.ndarray, d: np.ndarray, ctx: Context, windows=None) -> Dict[str, float]:
    """All statistics of (a, b) with exact difference d, under ctx.settings.  NaN marks an undefined value."""
    s = ctx.settings
    out: Dict[str, float] = {}
    # the anchor window first; PR is always evaluated (it is also the amplitude reference window)
    rest = [w for w in [C.ANCHOR] + list(windows or C.COMPARE) if w != s.anchor]
    wins = [s.anchor] + list(dict.fromkeys(rest))
    if s.white:
        anchor = None
        for w in wins:
            fr, sp = ctx.frames[w], ctx.white[w]
            A = core.spectrum(fr, core.segment(fr, a, s.white_ramp))
            B = core.spectrum(fr, core.segment(fr, b, s.white_ramp))
            D = core.spectrum(fr, core.segment(fr, d, s.white_ramp))
            r = _block(out, f"w:{w}", sp, A, B, D, ctx.n_ref, s.shift_demo, s, anchor if w != s.anchor else None,
                       True)
            if w == s.anchor:
                anchor = r if (r is not None and math.isfinite(r["M"])) else None
    if s.noise:
        for m in s.masses:
            anchor = None
            for w in wins:
                fr, sp = ctx.frames[w], ctx.noisy[m][w]
                A, B, D = (_noise_spectrum(fr, x, s, ctx.t) for x in (a, b, d))
                r = _block(out, f"n{m:g}:{w}", sp, A, B, D, ctx.n_ref_noise[m], (), s,
                           anchor if w != s.anchor else None, False)
                if w == s.anchor:
                    anchor = r if (r is not None and math.isfinite(r["M"])) else None
    return out


def evaluate_white_only(a, b, d, ctx: Context, windows) -> Dict[str, float]:
    """White statistics only (residual-vs-residual diagnostic)."""
    s = replace(ctx.settings, noise=False)
    c2 = replace(ctx, settings=s)
    return evaluate(a, b, d, c2, windows)
