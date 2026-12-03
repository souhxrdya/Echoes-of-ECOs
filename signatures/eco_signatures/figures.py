"""Atlas figures (PNG, 150 dpi) in ``signature-atlas/figures``.  Units: G = c = M = 1 (times in M,
frequencies as M omega); amplitudes over A_ref, the BH prompt peak max|psi_BH| on [100, 190) M.  Accepted
entries are drawn solid/filled; library-inconclusive entries dashed/hollow and labelled display-only.
Family colours (validated categorical palette, fixed order): GS blue, WH orange, BS aqua, QH yellow;
marker shapes repeat the identity for print and colour-vision deficiency."""
from __future__ import annotations

import json
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from . import cavity, delays, measures, qh, spectral  # noqa: E402
from .paths import ATLAS, RESULTS, assert_writable  # noqa: E402
from .pulses import crest_envelope  # noqa: E402
from .ringing import BH_QNM  # noqa: E402

COL = {"GS": "#2a78d6", "WH": "#eb6834", "BS": "#1baf7a", "QH": "#eda100", "BH": "#52514e"}
MRK = {"GS": "o", "WH": "s", "BS": "^", "QH": "D"}
INK, MUTED, GRID = "#0b0b0b", "#898781", "#e1e0d9"
RAMP = {"GS": ["#86b6ef", "#3987e5", "#1c5cab", "#0d366b"], "WH": ["#f3a27f", "#eb6834", "#b8461a", "#7a2c0e"],
        "BS": ["#7fd6b4", "#1baf7a", "#127a55", "#0b4f37"], "QH": ["#f6c95e", "#eda100", "#b37900", "#7a5300"]}

plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#c3c2b7", "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "figure.facecolor": "white", "axes.titlesize": 9})


def _save(fig, name):
    p = assert_writable(ATLAS / "figures" / name)
    p.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(p, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return p


def fig_residuals(lib, sig):
    fig, axes = plt.subplots(4, 4, figsize=(13, 10), sharex=True, sharey=True)
    for row, model in enumerate(("GS", "WH", "BS", "QH")):
        for col, e in enumerate(lib.by_model(model)):
            ax = axes[row, col]
            s = sig["entries"][e.entry_id]
            t, a = e.t, e.A_ref
            m = t >= 20
            ls = "-" if e.usable_for_claims else "--"
            ax.semilogy(t[m], np.abs(e.bh[2][m]) / a + 1e-30, color=MUTED, lw=0.5, ls=":", label="|BH| / A_ref")
            ax.semilogy(t[m], np.abs(e.res[2][m]) / a + 1e-30, color=COL[model], lw=0.7, ls=ls,
                        label="|residual| / A_ref" if model != "QH" else "|stored correction| / A_ref")
            ax.semilogy(t[m], np.abs(e.res[1][m] - e.res[2][m]) / a + 1e-30, color=INK, lw=0.4, alpha=0.6,
                        label="|medium - fine| / A_ref")
            tc = measures.causal_onset(e, 8)
            if tc:
                ax.axvline(tc, color=INK, lw=0.6, ls="--")
            ax.set_ylim(1e-14, 2)
            cls = s["class"]["label"].replace("_", " ").lower()
            if not e.usable_for_claims:
                cls = "inconclusive (library) - display only"
                ax.set_facecolor("#f4f3ef")
            ax.set_title(f"{e.label}\n{cls}", color=INK if e.usable_for_claims else MUTED)
            if row == 3:
                ax.set_xlabel("t at r* = 95 M  [M]")
            if col == 0:
                ax.set_ylabel("amplitude / A_ref")
    axes[0, 0].legend(fontsize=7, loc="lower left")
    fig.suptitle("Residual observables of the 16 library entries (fine level), numerical indicator |r_m - r_f|, "
                 "and the causal onset t_c(8) (dashed)", fontsize=10)
    fig.tight_layout()
    return _save(fig, "fig1_residuals.png")


def fig_modes(lib, sig):
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))
    for ax, model in zip(axes, ("GS", "WH", "BS")):
        for i, e in enumerate(lib.by_model(model)):
            s = sig["entries"][e.entry_id]
            c = RAMP[model][i]
            for mo in e.modes:
                ax.plot(mo.omega.real, abs(mo.omega.imag), MRK[model], mfc="none", mec=c, ms=9, mew=1.2)
            for comp in s["ringing"].get("stable_components", []):
                w = complex(*comp["omega"])
                if comp.get("bh_qnm_like"):
                    continue
                ax.plot(w.real, abs(w.imag), "x" if comp.get("unlisted") else MRK[model], color=c, ms=5 if not comp.get("unlisted") else 7,
                        alpha=1 if e.usable_for_claims else 0.4)
            ax.plot([], [], MRK[model], color=c, label=e.label + ("" if e.usable_for_claims else " (display only)"))
        ax.plot(BH_QNM.real, abs(BH_QNM.imag), "*", color=COL["BH"], ms=12, label="Schwarzschild n=0")
        ax.set_yscale("log")
        ax.set_xlabel("Re M omega")
        ax.set_ylabel("|Im M omega|  (damping rate x M)")
        ax.set_title(f"{model}")
        ax.legend(fontsize=7, loc="lower right")
    axes[2].text(0.5, 0.5, "BS: no stable late component\nexcept the subtracted BH mode\n(BS poles withdrawn by the library)",
                 transform=axes[2].transAxes, ha="center", color=MUTED)
    fig.tight_layout()
    return _save(fig, "fig2_modes_complex_plane.png")


def fig_cavity(lib, sig):
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.0))
    for ax, model in zip(axes[:2], ("GS", "WH")):
        for i, e in enumerate(lib.by_model(model)):
            lp = cavity.loop(e.reflectivity)
            ok = lp["ok"]
            ax.plot(lp["omega"], np.where(ok, lp["absL"], np.nan), color=RAMP[model][i], lw=1.2, label=e.label)
            for mo in e.modes:
                ax.plot(mo.omega.real, np.interp(mo.omega.real, lp["omega"], lp["absL"]), MRK[model], color=RAMP[model][i], ms=5)
        ax.set_xlim(0.05, 0.8)
        ax.set_xlabel("M omega")
        ax.set_ylabel("|R_barrier R_interface|  (loop modulus, seam plane)")
        ax.set_title(f"{model}: |R_b R_i| (RESOLVED delays); dots = verified poles")
        ax.legend(fontsize=7)
    ax = axes[2]
    for s in sig["entries"].values():
        if not s.get("cavity"):
            continue
        for m in s["cavity"]["modes"]:
            c = m["check"]
            if c is None:
                continue
            hi = m["quality"] >= 10
            ax.loglog(abs(m["omega"][1]), abs(c["im_pred"]), MRK[s["model"]], color=COL[s["model"]],
                      mfc=COL[s["model"]] if hi else "none", ms=6)
    x = np.array([3e-6, 0.3])
    ax.loglog(x, x, color=MUTED, lw=0.8)
    ax.set_xlabel("|Im M omega| of the verified pole")
    ax.set_ylabel("|ln|L| / tau_loop| at Re omega (prediction)")
    ax.set_title("first-order cavity damping (filled: Q >= 10)")
    ax.plot([], [], "o", color=COL["GS"], label="GS")
    ax.plot([], [], "s", color=COL["WH"], label="WH")
    ax.legend(fontsize=7)
    fig.tight_layout()
    return _save(fig, "fig3_cavity.png")


def fig_spectra(lib, sig):
    fig, axes = plt.subplots(1, 4, figsize=(14, 3.6), sharey=True)
    for ax, model in zip(axes, ("GS", "WH", "BS", "QH")):
        for i, e in enumerate(lib.by_model(model)):
            om, P = spectral.window_power(e.t, e.res[2], 190.0, 500.0, "tukey0.25")
            sel = (om > 0.03) & (om < 1.0)
            ax.semilogy(om[sel], P[sel] / P[sel].max(), color=RAMP[model][i], lw=0.9,
                        ls="-" if e.usable_for_claims else "--", label=e.label + ("" if e.usable_for_claims else " (display)"))
            for mo in e.modes:
                ax.axvline(mo.omega.real, ymin=0.92, ymax=1.0, color=RAMP[model][i], lw=1.2)
        ax.axvline(BH_QNM.real, color=COL["BH"], lw=0.6, ls=":")
        ax.set_ylim(1e-8, 2)
        ax.set_xlabel("M omega")
        ax.set_title(f"{model}: late-window [190, 500] M power (Tukey 0.25)")
        ax.legend(fontsize=6, loc="lower left")
    axes[0].set_ylabel("|r~(omega)|^2 / max")
    fig.text(0.5, -0.04, "ticks at top: verified poles; dotted: Schwarzschild n=0 frequency; widths below 1.5x the taper's own "
             "FWHM (0.024) are window-limited, not linewidths", ha="center", color=MUTED)
    fig.tight_layout()
    return _save(fig, "fig4_late_spectra.png")


def fig_qh(lib, sig):
    q = lib.by_model("QH")
    fig, axes = plt.subplots(1, 3, figsize=(14, 3.8))
    ax = axes[0]
    for i, e in enumerate(q):
        ax.plot(e.t, e.res[2] / e.A_ref, color=RAMP["QH"][i], lw=0.8, ls="-" if e.usable_for_claims else "--",
                label=e.label + ("" if e.usable_for_claims else " (display only)"))
    ax.set_xlim(200, 520)
    ax.set_xlabel("t [M]")
    ax.set_ylabel("stored correction / A_ref")
    ax.set_title("QH correction: one delayed packet per hierarchy")
    ax.legend(fontsize=7)
    ax = axes[1]
    ref = next(e for e in q if e.params["EplM"] == 1e8)
    for i, e in enumerate(q):
        d = 8 * math.log(e.params["EplM"] / 1e8)
        ax.plot(e.t - d, e.res[2] / e.A_ref, color=RAMP["QH"][i], lw=0.8, ls="-" if e.usable_for_claims else "--",
                label=f"{e.label} shifted by -8 ln(E/1e8) = {-d:+.2f} M")
    ax.set_xlim(260, 400)
    ax.set_xlabel("t - 8 ln(E_Pl M / 1e8)  [M]")
    ax.set_title("hierarchy = pure delay (shape mismatch <= 6e-7, accepted)")
    ax.legend(fontsize=6)
    ax = axes[2]
    s = sig["entries"][ref.entry_id]
    t, c = ref.t, ref.res[2]
    w = 2 * np.pi * np.fft.rfftfreq(delays.N_FFT_QH, t[1] - t[0])
    sel = (w > 1e-3) & (w <= 1.5)
    L = np.zeros(w.shape, complex)
    L[sel] = qh.loop(w[sel], 1e8)["L"]
    Lc = np.fft.irfft(np.fft.rfft(c, delays.N_FFT_QH) * np.conj(L), delays.N_FFT_QH)[: t.size]
    width = int(round(2 * np.pi / 0.31 / (t[1] - t[0])))
    ax.semilogy(t, crest_envelope(c, width) / ref.A_ref, color=COL["QH"], lw=1.0, label="record (crest envelope)")
    ax.semilogy(t, crest_envelope(Lc, width) / ref.A_ref, color=INK, lw=0.8, ls="--", label="L * record (loop prediction)")
    ax.semilogy(t, crest_envelope(c - Lc, width) / ref.A_ref, color=MUTED, lw=0.8, label="record - L * record")
    ax.set_xlim(250, 520)
    ax.set_ylim(1e-9, 3e-3)
    ax.set_xlabel("t [M]")
    ax.set_ylabel("envelope / A_ref")
    ax.set_title("E_Pl M = 1e8: second packet = one loop recurrence")
    ax.legend(fontsize=7)
    fig.tight_layout()
    return _save(fig, "fig5_qh.png")


def fig_bs(lib, sig):
    b = lib.by_model("BS")
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    ax = axes[0]
    e = next(x for x in b if x.params["sigma_c"] == 0.22)
    m = e.t >= 150
    ax.semilogy(e.t[m], np.abs(e.res[2][m]) / e.A_ref + 1e-30, color=COL["BS"], lw=0.9, label="|BS - BH| / A_ref")
    ax.semilogy(e.t[m], np.abs(e.bh[2][m]) / e.A_ref + 1e-30, color=COL["BH"], lw=0.7, ls=":", label="|BH| / A_ref")
    ax.semilogy(e.t[m], np.abs(e.eco[2][m]) / e.A_ref + 1e-30, color=INK, lw=0.5, alpha=0.6, label="|BS| / A_ref")
    ax.set_ylim(1e-14, 2)
    ax.set_xlabel("t [M]")
    ax.set_ylabel("amplitude / A_ref")
    f0 = sig["entries"][e.entry_id]["warnings"]["BH_DEFICIT_L"]["f_0"]
    ax.set_title(f"BS sigma_c = 0.22: late residual = removed BH ringing (f_0 = {f0:.3f})")
    ax.legend(fontsize=7)
    ax = axes[1]
    for e in b:
        s = sig["entries"][e.entry_id]
        v = s["amplitudes"]["A_res_PR"]["value"]
        ax.plot(e.value, v, MRK["BS"], color=COL["BS"], mfc=COL["BS"] if e.usable_for_claims else "none", ms=8)
        ax.annotate("display only" if not e.usable_for_claims else "", (e.value, v), textcoords="offset points",
                    xytext=(-30, 8), fontsize=7, color=MUTED)
    ax.set_xlabel("central field sigma_c")
    ax.set_ylabel("prompt residual peak / A_ref  ([100, 190) M)")
    ax.set_title("BS prompt modification (four sampled stars)")
    fig.tight_layout()
    return _save(fig, "fig6_bs.png")


def fig_trends(lib, sig):
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
    ax = axes[0]
    for e in lib.by_model("GS"):
        tq = sig["entries"][e.entry_id]["class"].get("trapping")
        if tq:
            ax.semilogy(e.value, tq["slowest_decay_time"], "o", color=COL["GS"], ms=7)
            ax.annotate(f"M omega = {tq['slowest_pole'][0]:.3f}", (e.value, tq["slowest_decay_time"]),
                        textcoords="offset points", xytext=(-40, 8), fontsize=7, color=INK)
    ax.axhline(1 / abs(BH_QNM.imag), color=COL["BH"], ls=":", lw=0.8)
    ax.text(0.40, 1 / abs(BH_QNM.imag) * 1.15, "BH n=0 decay time", fontsize=7, color=MUTED)
    ax.set_xlabel("GS compactness M/a")
    ax.set_ylabel("decay time of the slowest late pole [M]")
    ax.set_title("GS: trapping grows toward M/a = 1/2")
    ax = axes[1]
    for e in lib.by_model("WH"):
        tq = sig["entries"][e.entry_id]["class"].get("trapping")
        if tq:
            ax.loglog(e.value - 2, tq["slowest_decay_time"], "s", color=COL["WH"], ms=7)
    ax.axhline(520, color=MUTED, ls="--", lw=0.8)
    ax.text(6e-4, 600, "record length 520 M", fontsize=7, color=MUTED)
    ax.set_xlabel("WH r0/M - 2")
    ax.set_ylabel("decay time of the slowest late pole [M]")
    ax.set_title("WH: trapping grows as the throat approaches 2M")
    ax = axes[2]
    for e in lib.by_model("QH"):
        s = sig["entries"][e.entry_id]
        p = s["pulses"]["pulses"]
        if p:
            ax.plot(math.log10(e.params["EplM"]), p[0]["t"], "D", color=COL["QH"], mfc=COL["QH"] if e.usable_for_claims else "none", ms=7)
    x = np.array([5.5, 12.5])
    t8 = sig["entries"]["qh-EplM-1e+08-E0"]["pulses"]["pulses"][0]["t"]
    ax.plot(x, t8 + 8 * np.log(10.0) * (x - 8), color=MUTED, lw=0.8, label="slope 8 ln 10 = 18.42 M per decade")
    ax.set_xlabel("log10 E_Pl M")
    ax.set_ylabel("first packet peak time [M]")
    ax.set_title("QH: delay grows as 8 ln(E_Pl M)  (hollow: display only)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    return _save(fig, "fig7_trends.png")


def fig_controls(lib, sig):
    path = RESULTS / "controls.json"
    if not path.exists():
        return None
    ctl = json.loads(path.read_text(encoding="utf8"))
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8))
    exps = list(ctl["experiments"])
    for i, (key, row) in enumerate(sorted(ctl["rows"].items())):
        model, tag = key.split("@")
        x = list(ctl["points"]).index(model) * (len(exps) + 1) + exps.index(tag)
        for p in row["poles"]:
            if p["state"] == "NOT_SEEN":
                continue
            w = complex(*p["e0"])
            rel = math.hypot(*p["difference"]) / abs(w)
            sig_rel = math.hypot(*p["combined_sigma"]) / abs(w)
            axes[0].semilogy(x, rel, MRK[model], color=COL[model], mfc="none" if p.get("bh_qnm_like") else COL[model], ms=6)
            axes[0].semilogy(x + 0.25, 3 * sig_rel, "_", color=MUTED, ms=8)
        axes[1].bar(x, row["A_res_L_ratio"], color=COL[model], width=0.8)
    ticks = [list(ctl["points"]).index(m) * (len(exps) + 1) + exps.index(t) for m in ctl["points"] for t in exps]
    for ax in axes:
        ax.set_xticks(ticks)
        ax.set_xticklabels([m + chr(10) + t for m in ctl["points"] for t in exps], fontsize=7)
    axes[0].set_ylabel("|omega_control - omega_E0| / |omega|")
    axes[0].set_title("late poles: control vs E0 (dash: 3x combined uncertainty; hollow: BH mode)")
    axes[1].axhline(1.0, color=INK, lw=0.6)
    axes[1].set_ylabel("late residual peak, control / E0")
    axes[1].set_title("amplitudes depend on the source (S3: sigma 3, S5: sigma 5; O120: observer 120)")
    fig.tight_layout()
    return _save(fig, "fig8_controls.png")


def fig_qh_long(lib, sig):
    path = RESULTS / "qh_long.json"
    if not path.exists():
        return None
    from . import controls
    lng = json.loads(path.read_text(encoding="utf8"))
    rec = controls.load_qh_long(lib.entries["qh-EplM-1e+08-E0"])
    t, c = rec.t, rec.res[2]
    w = 2 * np.pi * np.fft.rfftfreq(1 << 16, t[1] - t[0])
    sel = (w > 1e-3) & (w <= 1.5)
    L = np.zeros(w.shape, complex)
    L[sel] = qh.loop(w[sel], 1e8)["L"]
    Lc = np.fft.irfft(np.fft.rfft(c, 1 << 16) * np.conj(L), 1 << 16)[: t.size]
    width = int(round(2 * np.pi / 0.31 / (t[1] - t[0])))
    fig, ax = plt.subplots(figsize=(9, 3.8))
    ax.semilogy(t, crest_envelope(c, width) / rec.A_ref, color=COL["QH"], lw=1.0, label="record to 1000 M (crest envelope)")
    ax.semilogy(t, crest_envelope(Lc, width) / rec.A_ref, color=INK, lw=0.7, ls="--", label="L * record (each packet from the previous)")
    ax.semilogy(t, np.abs(rec.res[1] - rec.res[2]) / rec.A_ref + 1e-30, color=MUTED, lw=0.4, label="|medium - fine|")
    for tk in lng["packet_times"]:
        ax.axvline(tk, color=COL["QH"], lw=0.5, ls=":")
    ax.axvline(520, color=MUTED, lw=0.8)
    ax.text(525, 2e-3, "E0 record ends", fontsize=7, color=MUTED)
    ax.set_xlim(250, 1000)
    ax.set_ylim(1e-12, 5e-3)
    ax.set_xlabel("t [M]")
    ax.set_ylabel("envelope / A_ref")
    ax.set_title(f"QH E_Pl M = 1e8 to 1000 M (targeted addition): {lng['n_separated']} packets, class "
                 f"{lng['class']['label'].replace('_', ' ').lower()}")
    ax.legend(fontsize=7, loc="upper right")
    fig.tight_layout()
    return _save(fig, "fig9_qh_long.png")


def make_all(lib, sig=None):
    sig = sig or json.loads((RESULTS / "signatures.json").read_text(encoding="utf8"))
    out = [f(lib, sig) for f in (fig_residuals, fig_modes, fig_cavity, fig_spectra, fig_qh, fig_bs, fig_trends,
                                 fig_controls, fig_qh_long)]
    return [p for p in out if p is not None]
