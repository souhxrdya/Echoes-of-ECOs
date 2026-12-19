"""Figures of the stage-5 results (``python -m eco_distinguish figures``).  Drawn from the stored results file, the
library records (waveform overlays) and the stage-3 signatures file (one-observable table of fig4); no raw runs are
needed.  The family colours and markers are those of the signature atlas (stage 4), so an entry looks the same
across stages; markers and labels carry identity as well.

fig1  each entry against its matched BH, by window: amplitude-sensitive, shape-only and noise-weighted
fig2  pair maps (14 entries and the BH): source clock, shape only, prompt-anchored
fig3  the nearest competitor of every entry under each statistic, with the ordering decision
fig4  GS against WH: the closest pair overlaid with its fitted nuisances, the late components, one observable at a time
fig5  QH against the BH and against each other: where the difference lies and what free time shifts remove
fig6  source width and observer radius at the four B0 points
fig7  method sensitivity of the conclusions, and the unknown-mass fit of the 26 pairs
fig8  the C* pair with the mass fitted: the (mu, tau) map and the profiles (from results/cstar_pair.json)
fig9  the same for the C*(2.05) pair, GS C*(2.05) against WH 2.05 (from results/cstar_pair-wh2.05.json)
fig10 the same for the C*(2.0005) pair, GS C*(2.0005) against WH 2.0005 (from results/cstar_pair-wh2.0005.json)
fig11 the same for the C*(2.02) pair, GS C*(2.02) against WH 2.02 (from results/cstar_pair-wh2.02.json)
fig12 the parity test at pole level: each WH pole's offset from the GS pole of its Q (from results/parity.json)
fig13 the dominant late component of the WH response at the four sampled and seven intermediate throats, its pole
      and that pole's offset (from results/dominance.json and results/parity.json)
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import NullLocator  # noqa: E402
from matplotlib.transforms import offset_copy  # noqa: E402

from . import analysis as an  # noqa: E402
from . import conventions as C  # noqa: E402
from . import core  # noqa: E402
from . import features as ft  # noqa: E402

FIG_DIR = Path(__file__).resolve().parent.parent / "figures"
COL = {"GS": "#2a78d6", "WH": "#eb6834", "BS": "#1baf7a", "QH": "#eda100", "BH": "#52514e"}
MRK = {"GS": "o", "WH": "s", "BS": "^", "QH": "D", "BH": "*"}
RAMP = {"GS": ["#86b6ef", "#3987e5", "#1c5cab", "#0d366b"], "WH": ["#f3a27f", "#eb6834", "#b8461a", "#7a2c0e"],
        "BS": ["#7fd6b4", "#1baf7a", "#127a55"], "QH": ["#f6c95e", "#d99400", "#8a5e00"]}
INK, MUTED, GRID = "#191919", "#666666", "#e1e0d9"
SEQ = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]    # one-hue sequential ramp
SEQ_CMAP = LinearSegmentedColormap.from_list("seq_blue", SEQ)                          # small = light
SEQ_CMAP_R = LinearSegmentedColormap.from_list("seq_blue_r", SEQ[::-1])                # small = dark
DARK_FILL = {"BH", "GS"}                                                                # white text on these fills
STYLE = {"font.size": 9, "axes.edgecolor": "#c3c2b7", "axes.labelcolor": INK, "xtick.color": MUTED,
         "ytick.color": MUTED, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
         "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
         "figure.facecolor": "white", "axes.titlesize": 9.5, "axes.titlelocation": "left", "axes.titlecolor": INK}
WIN_TITLE = {"P": "P = [100, 150) M", "R": "R = [150, 190) M", "L": "L = [190, 500] M", "F": "F = [100, 500] M"}
NEED_TEXT = {"source_clock": "source time", "bh_template": "BH waveform", "mass": "mass",
             "mass_invariant": "not the mass", "amplitude_ratio": "a ratio",
             "window_in_M": "mass (t/M windows)",
             "model_internal": "the model itself"}
VARIANT_TEXT = {"white_tukey5": "white gate: 5 M Tukey", "split145": "P/R boundary 145 M",
                "split155": "P/R boundary 155 M", "end450": "L and F end at 450 M", "shift20": "shift range ±20 M",
                "shift50": "shift range ±50 M", "pad4": "frame padding 4", "pad16": "frame padding 16",
                "parabolic": "optimizer: parabolic peak", "anchorP": "prompt anchor on P", "ramp0": "noise ramp 0 M",
                "ramp2.5": "noise ramp 2.5 M", "ramp10": "noise ramp 10 M", "IT": "strain conversion IT",
                "xmin4": "low cut x ≥ 4", "xmin8": "low cut x ≥ 8", "xmin_none": "no x cut",
                "fdet20": "detector floor 20 Hz", "linpsd": "linear PSD interpolation"}


def _save(fig, out: Path, name: str, manifest: dict, note: str):
    p = out / name
    fig.savefig(p, dpi=150, bbox_inches="tight", metadata={"Software": None})
    plt.close(fig)
    manifest[name] = {"sha256": hashlib.sha256(p.read_bytes()).hexdigest(), "shows": note}


def _ents(doc):
    return doc["inputs"]["entries"]


def _xpos(ents):
    """x positions grouped by family, with a gap between families."""
    xs, x, prev = [], 0.0, None
    for e in ents:
        if prev is not None and e["model"] != prev:
            x += 0.8
        xs.append(x)
        x += 1.0
        prev = e["model"]
    return np.array(xs)


def _label(e):
    return an.short(e["entry_id"])


def _shade(eid, ents):
    fam = [x["entry_id"] for x in ents if x["model"] == an.model_of(eid)]
    r = RAMP[an.model_of(eid)]
    return r[min(fam.index(eid), len(r) - 1)]


def _down_arrow(ax, x, y, c):
    """A downward arrow from (x, y), 14 points long whatever the axis scale or range."""
    tip = offset_copy(ax.transData, fig=ax.figure, x=0, y=-14, units="points")
    ax.annotate("", xy=(x, y), xycoords=tip, xytext=(x, y), textcoords="data", annotation_clip=False,
                arrowprops=dict(arrowstyle="-|>", color=c, lw=1.0, mutation_scale=7, shrinkA=3.5, shrinkB=0),
                zorder=2)


def _point(ax, x, rec, model, size=6, color=None):
    """A statistic with its decision.  RESOLVED: filled, with its uncertainty bar.  UNRESOLVED: hollow at 3u with a
    downward arrow (a plotting position, not a value and not a rigorous upper limit).  No decision (UNQUANTIFIED, LEVEL_DEPENDENT, NOT_DECISIVE): hollow
    at the value, no bar.  An exact zero is marked on the bottom edge."""
    if rec is None or rec.get("v") is None:
        return
    v, u, dec = rec["v"], rec.get("u"), rec.get("dec")
    c, m = color or COL[model], MRK[model]
    if dec == "UNRESOLVED" and u:
        y = C.K_SIG * u
        ax.plot([x], [y], marker=m, ms=size, mfc="white", mec=c, mew=1.2, ls="none", zorder=3)
        _down_arrow(ax, x, y, c)
        return
    if v <= 0:
        ax.plot([x], [0.0], marker=m, ms=size, mfc="white", mec=c, mew=1.2, ls="none", zorder=3, clip_on=False,
                transform=ax.get_xaxis_transform())
        ax.text(x, 0.03, "0", transform=ax.get_xaxis_transform(), ha="center", fontsize=7, color=MUTED)
        return
    filled = dec == "RESOLVED"
    if filled and u and u > 0:
        ax.errorbar([x], [v], yerr=[[min(u, 0.999 * v)], [u]], fmt="none", ecolor=c, elinewidth=1.0, zorder=2)
    ax.plot([x], [v], marker=m, ms=size, mfc=c if filled else "white", mec=c, mew=1.2, ls="none", zorder=3)


def _family_axis(ax, ents, xs):
    ax.set_xticks(xs)
    ax.set_xticklabels([_label(e).split(" ")[1] for e in ents], fontsize=7.3, rotation=90)
    for fam in C.MODEL_ORDER:
        idx = [i for i, e in enumerate(ents) if e["model"] == fam]
        if idx:
            ax.text(np.mean(xs[idx]), -0.29, fam, transform=ax.get_xaxis_transform(), ha="center", va="top",
                    fontsize=8.5, color=INK, weight="bold")


def _decision_legend():
    return [Line2D([], [], marker="o", color=MUTED, mfc=MUTED, ls="none", ms=6,
                   label="filled: resolved from zero (> 3u); bar: u"),
            Line2D([], [], marker="$\\downarrow$", color=MUTED, ls="none", ms=8,
                   label="hollow with arrow: unresolved, drawn at 3u (a plotting position, not a rigorous upper "
                         "limit)"),
            Line2D([], [], marker="o", color=MUTED, mfc="white", ls="none", ms=6,
                   label="hollow alone: no decision (uncertainty not quantified)")]


# ------------------------------------------------------------------------------------------------ fig1
def fig1(doc, out, manifest):
    ents = _ents(doc)
    xs = _xpos(ents)
    pairs = doc["pairs"]
    rows = [("w", "D_SC", "D_SC = ‖ECO − BH‖ / N_ref\nsource clock, amplitude kept"),
            ("w", "M_tauphi", "M_tauphi: |tau| ≤ 5 M, phase free\nshape only"),
            ("n60", "M_tauphi", "M_tauphi, aLIGO-design weighting\nstrain shape at 60 Msun")]
    with plt.rc_context(STYLE):
        fig, axs = plt.subplots(3, 4, figsize=(15, 9.8), sharex=True)
        for r, (sp, stat, ylab) in enumerate(rows):
            for c, w in enumerate(C.COMPARE):
                ax = axs[r, c]
                for x, e in zip(xs, ents):
                    p = pairs.get(f"ECO_BH|{e['entry_id']}|BH")
                    _point(ax, x, an.rec_of(p["stats"], f"{sp}:{w}:{stat}") if p else None, e["model"])
                ax.set_yscale("log")
                ax.set_ylim(bottom=ax.get_ylim()[0] / 10)
                if r == 0:
                    ax.set_title(WIN_TITLE[w], fontsize=10)
                if c == 0:
                    ax.set_ylabel(ylab, fontsize=8.5)
                if r == 2:
                    _family_axis(ax, ents, xs)
        hand = [Line2D([], [], marker=MRK[f], color=COL[f], ls="none", ms=6, label=f) for f in C.MODEL_ORDER]
        fig.legend(handles=hand + _decision_legend(), loc="upper center", ncol=7, bbox_to_anchor=(0.5, 0.962),
                   fontsize=8.2, handletextpad=0.3, columnspacing=1.2)
        fig.suptitle("Each accepted E0 entry against its matched BH record, by window", x=0.01, y=0.995,
                     ha="left", fontsize=11.5, color=INK)
        fig.text(0.01, 0.003, "u: numerical uncertainty (refinement + systematic controls + interpolation); 3u is the "
                 "decision level. Unresolved is not evidence of equality. Noise-weighted row: band from x = omega r_o "
                 "≥ 6 (36.9 Hz at 60 Msun) to 5000 Hz. Sampled parameter points only; nothing is claimed between them.",
                 fontsize=8, color=MUTED)
        fig.subplots_adjust(top=0.9, bottom=0.135, hspace=0.12, wspace=0.22)
        _save(fig, out, "fig1_eco_vs_bh.png", manifest, "every entry against its matched BH, by window")


# ------------------------------------------------------------------------------------------------ fig2
def _matrix(doc, key):
    ents = _ents(doc)
    ids = [e["entry_id"] for e in ents] + ["BH"]
    n = len(ids)
    M = np.full((n, n), np.nan)
    for p in doc["pairs"].values():
        v = an.val(p["stats"], key)
        if v is None:
            continue
        i = ids.index(p["a"])
        j = ids.index(p["b"]) if p["b"] else n - 1
        M[i, j] = M[j, i] = v
    return ids, M


def fig2(doc, out, manifest):
    ents = _ents(doc)
    panels = [("w:F:D_SC", "D_SC(F): source clock, amplitude kept"),
              ("w:F:M_SC", "M_SC(F): source clock, shape"),
              ("w:F:M_tauphi", "M_tauphi(F): time (±5 M) and phase free"),
              ("w:L:D_SC", "D_SC(L): late window, amplitude kept"),
              ("w:L:M_PA", "M_PA(L): late window, prompt-anchored"),
              ("w:L:M_tauphi", "M_tauphi(L): late window, time and phase free")]
    near = doc["analysis"]["ordering"]["nearest"]
    inv = {v: k for k, v in an.views().items()}
    with plt.rc_context(dict(STYLE, **{"axes.grid": False})):
        fig, axs = plt.subplots(2, 3, figsize=(16, 10.0))
        for ax, (key, title) in zip(axs.ravel(), panels):
            ids, M = _matrix(doc, key)
            n = len(ids)
            vals = M[np.isfinite(M) & (M > 0)]
            vmax = float(np.nanmax(vals))
            vmin = max(float(np.nanmin(vals)), vmax * 1e-6)
            im = ax.imshow(np.where(np.isfinite(M), np.maximum(M, vmin), np.nan),
                           cmap=SEQ_CMAP_R, norm=LogNorm(vmin=vmin, vmax=vmax))
            cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, extend="min")
            cb.ax.tick_params(labelsize=7, colors=MUTED)
            labels = [an.short(i) for i in ids]
            ax.set_xticks(range(n))
            ax.set_yticks(range(n))
            ax.set_xticklabels(labels, rotation=90, fontsize=7, color=INK)
            ax.set_yticklabels(labels, fontsize=7, color=INK)
            bounds = np.cumsum([sum(1 for e in ents if e["model"] == f) for f in C.MODEL_ORDER])
            for b in bounds:
                ax.axhline(b - 0.5, color="white", lw=1.8)
                ax.axvline(b - 0.5, color="white", lw=1.8)
            lab = inv.get(key)
            if lab in an.ORDER_VIEWS:
                for i, e in enumerate(ents):
                    nn = near[e["entry_id"]].get(lab)
                    if nn:
                        j = ids.index(nn["competitor"])
                        dec = nn.get("order") == "DECIDED"
                        ax.plot(j, i, marker="o", ms=5.5, mfc="#f2a600" if dec else "white", mec=INK, mew=1.0)
            ax.set_title(title, fontsize=9.5)
        fig.suptitle("Pair maps of the 14 accepted entries and the BH (diagonal blank; darker = more similar)", x=0.01,
                     y=0.985, ha="left", fontsize=11.5, color=INK)
        fig.text(0.01, 0.005, "Dot in row X: X's nearest competitor under that statistic (filled: nearer than the "
                 "runner-up by more than 3 × the summed uncertainties; hollow: undecided). Colour floor at 1e-6 of the "
                 "panel maximum. Sampled points only: similarity is not transitive and defines no clusters.",
                 fontsize=8, color=MUTED)
        fig.subplots_adjust(top=0.945, bottom=0.07, wspace=0.32, hspace=0.2)
        _save(fig, out, "fig2_pair_maps.png", manifest, "pair maps with each entry's nearest competitor")


# ------------------------------------------------------------------------------------------------ fig3
FIG3_VIEWS = [("D_SC:F", "D_SC(F)\nclock, amp."), ("M_SC:F", "M_SC(F)\nclock"), ("M_tauphi:F", "M_tauphi(F)\nshape"),
              ("D_SC:L", "D_SC(L)\nclock, amp."), ("M_PA:L", "M_PA(L)\nanchored"), ("M_tauphi:L", "M_tauphi(L)\nshape"),
              ("M_tauphi50:L", "M_tauphi(L)\n±50 M"), ("n30:M_tauphi:F", "noise F\n30 Msun"),
              ("n60:M_tauphi:F", "noise F\n60 Msun"), ("n100:M_tauphi:F", "noise F\n100 Msun"),
              ("n200:M_tauphi:F", "noise F\n200 Msun"), ("n60:M_PA:L", "noise L, anch.\n60 Msun")]


def fig3(doc, out, manifest):
    ents = _ents(doc)
    near = doc["analysis"]["ordering"]["nearest"]
    gaps = []
    with plt.rc_context(dict(STYLE, **{"axes.grid": False})):
        fig, ax = plt.subplots(figsize=(16, 8.4))
        for i, e in enumerate(ents):
            for j, (lab, _) in enumerate(FIG3_VIEWS):
                nn = near[e["entry_id"]].get(lab)
                if not nn:
                    ax.text(j, i, "-", ha="center", va="center", color=MUTED)
                    continue
                fam = an.model_of(nn["competitor"])
                if e["model"] != "QH" and nn.get("runner_up") and nn.get("v_runner_up") is not None and {
                        fam, an.model_of(nn["runner_up"])} <= {"BH", "QH"}:
                    gaps.append(abs(nn["v_runner_up"] - nn["v"]) / nn["v"])
                dec = nn.get("order") == "DECIDED"
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fc=COL[fam], alpha=0.9 if dec else 0.25,
                                           ec="white", lw=2))
                tc = "white" if (dec and fam in DARK_FILL) else INK
                ax.text(j, i - 0.16, an.short(nn["competitor"]), ha="center", va="center", fontsize=7.6, color=tc,
                        weight="bold" if dec else "normal")
                sub = f"{nn['v']:.2g}"
                if not dec and nn.get("runner_up"):
                    sub += f"  ~ {an.short(nn['runner_up'])}"
                ax.text(j, i + 0.23, sub, ha="center", va="center", fontsize=6.2, color=tc)
        ax.set_xlim(-0.5, len(FIG3_VIEWS) - 0.5)
        ax.set_ylim(len(ents) - 0.5, -0.5)
        ax.set_xticks(range(len(FIG3_VIEWS)))
        ax.set_xticklabels([v[1] for v in FIG3_VIEWS], fontsize=7.8)
        ax.xaxis.tick_top()
        ax.set_yticks(range(len(ents)))
        ax.set_yticklabels([_label(e) for e in ents], fontsize=8.5)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.tick_params(length=0)
        fam = [Patch(fc=COL[f], label=f"competitor {f}") for f in ("BH",) + C.MODEL_ORDER]
        dec_ = [Patch(fc=COL["GS"], alpha=0.9, label="full colour: nearer than the runner-up beyond 3 × (u1 + u2)"),
                Patch(fc=COL["GS"], alpha=0.25, label="pale: undecided against the runner-up (named after ~)")]
        fig.legend(handles=fam, loc="lower center", bbox_to_anchor=(0.5, 0.06), ncol=5, fontsize=8)
        fig.legend(handles=dec_, loc="lower center", bbox_to_anchor=(0.5, 0.03), ncol=2, fontsize=8)
        fig.suptitle("Nearest competitor of each entry (its own BH or another accepted entry) under each statistic",
                     x=0.01, y=0.985, ha="left", fontsize=11.5, color=INK)
        gap = f"; where the nearest and the runner-up are the BH and a QH record, they differ by at most " \
              f"{max(gaps):.1e} of the value" if gaps else ""
        fig.text(0.01, 0.0, "The three QH records are numerically unresolved from the BH in P and R and differ from it "
                 "by one late packet "
                 "(D_SC(L) = 1.1e-3), so for the other entries the BH and the QH records compete at nearly equal "
                 f"values{gap}.", fontsize=8, color=MUTED)
        fig.subplots_adjust(top=0.87, bottom=0.12, left=0.07, right=0.99)
        _save(fig, out, "fig3_nearest_competitors.png", manifest, "nearest competitor per entry and statistic")


# ------------------------------------------------------------------------------------------------ fig4
def _aligned(t, a, b, bounds, tau, phi, amp=1.0, pad_m=12.0):
    """(time, a's gated segment, amp R_phi S_tau b's gated segment) on the production frame of the window."""
    fr = core.make_frame(t, bounds)
    sp = core.white_space(fr)
    A = core.spectrum(fr, core.segment(fr, a, 0.0))
    B = core.spectrum(fr, core.segment(fr, b, 0.0))
    ya = np.fft.irfft(A, fr.nf)
    yb = np.fft.irfft(sp.transform(B, tau, phi, amp), fr.nf)
    tt = t[fr.i0] + (np.arange(fr.nf) - fr.off) * fr.dt
    m = (tt >= bounds[0] - pad_m) & (tt <= bounds[1] + pad_m)
    return tt[m], ya[m], yb[m]


def _fmt(v):
    if v is None:
        return "-"
    if isinstance(v, str):
        return v.lower().replace("_", " ")
    return f"{v:.4g}"


def _feature_rows(doc, pair_ids):
    """Stage-3 observables compared one at a time (features.compare) for each (a, b), from the analysed signatures."""
    from .study import SIGNATURES_JSON
    raw = SIGNATURES_JSON.read_bytes()
    if hashlib.sha256(raw).hexdigest() != doc["inputs"]["signatures_json_sha256"]:
        raise RuntimeError("signatures.json is not the file these results were computed from")
    sig = json.loads(raw.decode("utf8"))["entries"]
    return [{r["observable"]: r for r in ft.compare(ft.entry_features(sig[a]), ft.entry_features(sig[b]))}
            for a, b in pair_ids]


def _label_column(ax, pts, x0=0.3, min_sep=0.04):
    """Labels for a few points in a column ending at axes fraction x0, ordered by height, with leader lines.
    pts: (text, x, y) in data coordinates; the axis limits and scales must be final."""
    inv = ax.transAxes.inverted()
    axp = [inv.transform(ax.transData.transform((x, y))) for _, x, y in pts]
    order = sorted(range(len(pts)), key=lambda i: axp[i][1])
    last = None
    for i in order:
        y = axp[i][1] if last is None else max(axp[i][1], last + min_sep)
        last = y
        ax.annotate(pts[i][0], xy=pts[i][1:], xycoords="data", xytext=(x0, y), textcoords="axes fraction",
                    ha="right", va="center", fontsize=7.5, color=INK,
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6, shrinkA=1, shrinkB=4))


def fig4(doc, out, manifest, e0):
    A = doc["analysis"]
    fp = A["closest"]["M_tauphi:F"]["family_pairs"]["GS-WH"]
    pid = fp["pair"]
    p = doc["pairs"][pid]
    ea, eb = p["a"], p["b"]
    a, b = e0.entries[ea].T.value(), e0.entries[eb].T.value()
    t = e0.t
    g = lambda k: an.val(p["stats"], k)
    feats = A["features"]
    fm = feats["gs_wh_dominant"][0]                       # the GS-WH pair with the closest dominant frequency
    rows_l, rows_r = _feature_rows(doc, [(ea, eb), (fm["a"], fm["b"])])
    # the stored analysis must agree with this recomputation
    stored = {r["observable"]: r.get("state") for r in feats["pairs"].get(pid, [])}
    bad = [k for k, s in stored.items() if rows_l[k].get("state") != s]
    bad += [k for k, s in fm["states"].items() if rows_r[k].get("state") != s]
    if bad:
        raise RuntimeError(f"stored feature decisions differ from a recomputation: {bad}")
    with plt.rc_context(STYLE):
        fig = plt.figure(figsize=(15.5, 11.8))
        gsp = fig.add_gridspec(3, 3, height_ratios=[1, 1, 1.15], width_ratios=[1.3, 1.3, 1], top=0.925, bottom=0.02,
                               hspace=0.42, wspace=0.28)
        ax0 = fig.add_subplot(gsp[0, :2])
        tt, ya, yb = _aligned(t, a, b, C.WINDOWS["F"], g("w:F:tau"), g("w:F:phi"), g("w:F:A"))
        ax0.plot(tt, ya, color=COL["GS"], lw=1.4, label=an.short(ea))
        ax0.plot(tt, yb, color=COL["WH"], lw=1.1, ls="--",
                 label=f"{an.short(eb)} fitted on F: tau = {g('w:F:tau'):+.3f} M, phi = {g('w:F:phi'):+.3f} rad, "
                       f"A = {g('w:F:A'):.3f}")
        ax0.set_xlim(95, 505)
        ax0.set_ylabel("Q at the observer")
        ax0.set_title(f"Full window F, time, phase and amplitude fitted on F: M_tauphi(F) = {g('w:F:M_tauphi'):.4f}; "
                      f"at the source clock D_SC(F) = {g('w:F:D_SC'):.3f}")
        ax0.legend(loc="upper right", fontsize=8)
        ax1 = fig.add_subplot(gsp[1, :2])
        tt, ya, yb = _aligned(t, a, b, C.WINDOWS["L"], g("w:L:tau"), g("w:L:phi"), g("w:L:A"))
        _, _, yc = _aligned(t, a, b, C.WINDOWS["L"], g("w:PR:tau"), g("w:PR:phi"), g("w:PR:A"))
        ax1.plot(tt, ya, color=COL["GS"], lw=1.4, label=an.short(ea))
        ax1.plot(tt, yc, color=MUTED, lw=1.0,
                 label=f"{an.short(eb)} with the prompt (PR) alignment held fixed: M_PA(L) = {g('w:L:M_PA'):.3f}")
        ax1.plot(tt, yb, color=COL["WH"], lw=1.1, ls="--",
                 label=f"{an.short(eb)} refitted on L: tau = {g('w:L:tau'):+.2f} M"
                       f"{' (range edge)' if g('w:L:boundary') else ''}, phi = {g('w:L:phi'):+.2f} rad, "
                       f"A = {g('w:L:A'):.2f}: M_tauphi(L) = {g('w:L:M_tauphi'):.3f}")
        ax1.set_xlim(185, 505)
        ax1.set_ylabel("Q at the observer")
        ax1.set_xlabel("t / M at the observer (source clock)")
        ax1.set_title(f"Late window L, the same pair: refitted on L alone, M_tauphi(L) = {g('w:L:M_tauphi'):.3f} "
                      f"(with |tau| ≤ 50 M: {g('w:L:M_tauphi50'):.3f})")
        ax1.legend(loc="upper right", fontsize=7.8)
        # complex plane: the stable late components of every GS and WH entry
        ax2 = fig.add_subplot(gsp[:2, 2])
        hi = [ea, eb] + [x for x in (fm["a"], fm["b"]) if x not in (ea, eb)]
        res, ims = [], []
        for eid, f in feats["entries"].items():
            fam = an.model_of(eid)
            if fam not in ("GS", "WH"):
                continue
            for c in f["components"]:
                re_, im_ = c["omega"]
                res.append(re_)
                ims.append(-im_)
                if c["bh_qnm_like"]:
                    ax2.plot(re_, -im_, marker="x", color=COL["BH"], ms=7, ls="none", zorder=4)
                    continue
                big = eid in hi
                ax2.plot(re_, -im_, marker=MRK[fam], color=COL[fam], ms=7 if big else 4.5,
                         mfc=COL[fam] if big else "white", mew=1.1, ls="none", alpha=1 if big else 0.8)
        x0, x1 = min(res) * 0.9, max(res) * 1.05
        xq = np.linspace(x0, x1, 50)
        for q in (2, 5, 10, 30, 100):
            ax2.plot(xq, xq / (2 * q), color=GRID, lw=1.0, zorder=0)
            ax2.text(x1, x1 / (2 * q), f" Q={q}", fontsize=7, color=MUTED, va="center")
        ax2.set_yscale("log")
        ax2.set_xlim(x0, x1)
        ax2.set_ylim(0.5 * min(ims), 2.0 * max(ims))
        _label_column(ax2, [(an.short(eid), feats["entries"][eid]["dominant_re"]["v"],
                             -feats["entries"][eid]["dominant_im"]["v"])
                            for eid in hi if feats["entries"][eid].get("dominant_re")])
        ax2.set_xlabel("Re(M omega)")
        ax2.set_ylabel("−Im(M omega)  (damping rate × M)")
        ax2.set_title("Stable late components of the GS (circles) and WH (squares)\nresiduals, stage 3. x: the BH "
                      "mode. Filled and labelled\n(at the dominant component): the table's entries")
        # one observable at a time, two pairs
        ax3 = fig.add_subplot(gsp[2, :])
        ax3.axis("off")
        cells = []
        for name, label, needs in ft.OBSERVABLES:
            if name == "x_interface":
                continue
            rl, rr = rows_l[name], rows_r[name]
            cells.append([label, _fmt(rl.get("a")), _fmt(rl.get("b")), rl.get("state", ""), _fmt(rr.get("a")),
                          _fmt(rr.get("b")), rr.get("state", ""), ", ".join(NEED_TEXT[n] for n in needs)])
        tb = ax3.table(cellText=cells, colLabels=[
            "observable (stage 3, residual)", an.short(ea), an.short(eb), "difference", an.short(fm["a"]),
            an.short(fm["b"]), "difference", "reading it needs"], loc="center", cellLoc="left", colLoc="left",
            colWidths=[0.2, 0.09, 0.09, 0.09, 0.09, 0.09, 0.09, 0.26])
        tb.auto_set_font_size(False)
        tb.set_fontsize(7.4)
        tb.scale(1, 1.32)
        for (r_, c_), cell in tb.get_celld().items():
            cell.set_edgecolor(GRID)
            cell.PAD = 0.04
            if r_ == 0:
                cell.set_text_props(weight="bold", color=INK)
        ax3.set_title(f"Left pair: the closest GS-WH pair under M_tauphi(F). Right pair: the GS-WH pair whose dominant "
                      f"late frequencies are closest (Re differs by {100 * abs(fm['re_rel_diff']):.1f} %; a mass ratio "
                      f"of {fm['mu_freq_match']:.3f} would align them; Q differs by {100 * abs(fm['Q_rel_diff']):.0f} %)."
                      "\nSEPARATES: the difference exceeds 3 × its stage-3 uncertainty. NOT_DECISIVE: refinement "
                      "levels only. UNQUANTIFIED: no uncertainty. MISSING: not measured for an entry, never zero."
                      "\nMass (t/M windows): the peaks are taken in windows fixed in t/M from the source time, so "
                      "reading them needs the mass (they compare the entries at equal mass). A ratio: the overall "
                      "amplitude cancels.",
                      fontsize=8.5)
        fig.suptitle(f"GS against WH: {an.short(ea)} and {an.short(eb)} overlaid with their fitted nuisances, the late "
                     "components, and one observable at a time", x=0.01, y=0.99, ha="left", fontsize=11.5, color=INK)
        _save(fig, out, "fig4_gs_wh.png", manifest, "GS against WH: overlays, nuisances, late components, observables")


# ------------------------------------------------------------------------------------------------ fig5
def fig5(doc, out, manifest, e0):
    ents = [e for e in _ents(doc) if e["model"] == "QH"]
    pairs = doc["pairs"]
    A = doc["analysis"]
    qp = A["qh_prompt"]["entries"]
    sd = A["shift_demo"]
    fe = A["features"]["entries"]
    t = e0.t
    with plt.rc_context(STYLE):
        fig = plt.figure(figsize=(15.5, 9.8))
        gsp = fig.add_gridspec(2, 3, width_ratios=[1.35, 1, 1], top=0.92, bottom=0.06, hspace=0.42, wspace=0.28)
        ax0 = fig.add_subplot(gsp[0, :2])
        bh = e0.runs["BH"].levels[2]
        for w, (lo, hi, _) in C.WINDOWS.items():
            if w in ("P", "R", "L"):
                ax0.axvspan(lo, hi, color={"P": "#f2f1ec", "R": "#e7e6df", "L": "#f7f7f3"}[w], zorder=0, lw=0)
                ax0.text((lo + hi) / 2, 4e-12, w, ha="center", va="center", fontsize=9, color=MUTED, zorder=5,
                         bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none"))
        ax0.semilogy(t, np.abs(bh) + 1e-30, color=COL["BH"], lw=1.0)
        ax0.text(44, 0.5, "|BH record|", ha="right", va="center", fontsize=8.5, color=INK)
        for e in ents:
            eid = e["entry_id"]
            r = e0.entries[eid].R.value()
            ax0.semilogy(t, np.abs(r) + 1e-30, color=_shade(eid, _ents(doc)), lw=1.1)
            fp = (fe.get(eid) or {}).get("first_packet_t")
            if fp:
                ax0.text(fp["v"], 4e-3, _label(e), ha="center", va="bottom", fontsize=7.5, color=INK, rotation=90)
        ax0.text(35, 3e-8, "|QH − BH|: the stored correction of each QH record,\nE_Pl M = 1e8, 1e10, 1e12 (labelled "
                 "at the first packet)", ha="left", va="center", fontsize=8, color=INK)
        ax0.set_ylim(1e-12, 3)
        ax0.set_xlim(0, 520)
        ax0.set_xlabel("t / M at the observer")
        ax0.set_ylabel("|Q|")
        ax0.set_title("The BH record and the QH corrections; each factor 100 in E_Pl M delays the packet by "
                      f"{A['qh_prompt']['hierarchy_delay_per_factor_100']['predicted']:.2f} M (8 ln 100)")
        ax1 = fig.add_subplot(gsp[0, 2])
        for k, e in enumerate(ents):
            pr = pairs[f"ECO_BH|{e['entry_id']}|BH"]
            for j, w in enumerate(C.COMPARE):
                _point(ax1, j + 0.2 * (k - 1), an.rec_of(pr["stats"], f"w:{w}:M_SC"), "QH", 6,
                       color=_shade(e["entry_id"], _ents(doc)))
        ax1.set_yscale("log")
        ax1.set_xticks(range(4))
        ax1.set_xticklabels(list(C.COMPARE))
        ax1.set_xlabel("window")
        ax1.set_title("M_SC(W) of each QH record against the BH\n(E_Pl M = 1e8, 1e10, 1e12 left to right)")
        e10 = [e["entry_id"] for e in ents if "1e+10" in e["entry_id"]][0]
        sh = qp[e10]["w"]
        ax1.text(0.04, 0.5, f"P, R: unresolved (hollow, at 3u).\nThe BH's L window holds {sh['bh_norm_share_L']:.1e} "
                 f"of its F norm²,\nso the late difference is diluted over F:\nM_SC(F) = {sh['M_SC:F']:.1e}, "
                 f"M_SC(L) = {sh['M_SC:L']:.1e}.", transform=ax1.transAxes, fontsize=7.6, color=INK, va="center")
        # what free shifts remove
        ax2 = fig.add_subplot(gsp[1, 0])
        ds = [5.0, 20.0, 50.0]
        hand = []
        for k, (pid, row) in enumerate(sorted(sd["qh_residual_pairs"].items())):
            _, ea, eb = pid.split("|")
            c = RAMP["QH"][k]
            halo = dict(lw=5, ms=11, alpha=0.55) if k == 0 else dict(lw=1.4, ms=6, alpha=1.0)
            tot = sd["qh_pairs"].get(f"ECO_ECO|{ea}|{eb}")
            for rec, ls, mk in ((row, "-", "D"), (tot, "--", "o")):
                if not rec:
                    continue
                ys = [rec[f"{d:g}"]["M_tauphi"] for d in ds]
                ax2.plot(ds, ys, color=c, ls=ls, lw=halo["lw"] if ls == "-" else max(1.0, halo["lw"] - 1),
                         alpha=halo["alpha"], zorder=2)
                for d, y in zip(ds, ys):
                    edge = bool(rec[f"{d:g}"].get("boundary"))
                    ax2.plot([d], [y], marker=mk, ms=halo["ms"] if k == 0 else 6, mfc="white" if edge else c,
                             mec=c, mew=1.2, ls="none", alpha=halo["alpha"], zorder=3)
            hand.append(Line2D([], [], color=c, lw=3, label=f"{an.short(ea)} vs {an.short(eb)}"))
        hand += [Line2D([], [], color=MUTED, ls="-", marker="D", ms=5, label="packets alone (the corrections in L)"),
                 Line2D([], [], color=MUTED, ls="--", marker="o", ms=5, label="whole records"),
                 Line2D([], [], color=MUTED, ls="none", marker="o", mfc="white", ms=6,
                        label="hollow: best shift at the range edge")]
        ax2.set_yscale("log")
        ax2.set_xticks(ds)
        ax2.set_xlabel("allowed |tau| (M)")
        ax2.set_ylabel("M_tauphi(L)")
        ax2.set_title("Mismatch in L against the allowed shift range (the wide\nline is drawn under the others where "
                      "they coincide)")
        ax2.legend(handles=hand, fontsize=7, loc="lower left")
        ax3 = fig.add_subplot(gsp[1, 1:])
        pid = sorted(sd["qh_residual_pairs"])[0]
        _, ea, eb = pid.split("|")
        rs = doc["residual_pairs"][pid]["stats"]
        ra, rb = e0.entries[ea].R.value(), e0.entries[eb].R.value()
        tt, ya, yb0 = _aligned(t, ra, rb, C.WINDOWS["L"], 0.0, 0.0)
        _, _, yb = _aligned(t, ra, rb, C.WINDOWS["L"], an.val(rs, "w:L:tau50"), an.val(rs, "w:L:phi50"),
                            an.val(rs, "w:L:A50"))
        ax3.plot(tt, ya, color=RAMP["QH"][0], lw=4.5, alpha=0.8, label=f"{an.short(ea)} correction in L (wide line)")
        ax3.plot(tt, yb0, color=RAMP["QH"][2], lw=1.0, alpha=0.6, label=f"{an.short(eb)} correction at its own time")
        ax3.plot(tt, yb, color=RAMP["QH"][2], lw=1.2, ls="--",
                 label=f"{an.short(eb)} correction shifted by tau = {an.val(rs, 'w:L:tau50'):+.3f} M "
                       f"(fitted, |tau| ≤ 50 M): M_tauphi = {an.val(rs, 'w:L:M_tauphi50'):.1e}")
        ax3.set_xlim(290, 420)
        m = float(np.max(np.abs(ya)))
        ax3.set_ylim(-1.15 * m, 1.6 * m)
        ax3.set_xlabel("t / M at the observer")
        ax3.set_ylabel("Q")
        ax3.set_title("The corrections of two QH records in L, at their own times and with the fitted shift "
                      "(|tau| ≤ 50 M)")
        ax3.legend(fontsize=7.6, loc="upper right")
        fig.suptitle("QH records against the BH and against each other: where the difference lies, and what free time "
                     "shifts remove", x=0.01, y=0.99, ha="left", fontsize=11.5, color=INK)
        _save(fig, out, "fig5_qh.png", manifest, "QH: where the difference lies and what free shifts remove")


# ------------------------------------------------------------------------------------------------ fig6
def fig6(doc, out, manifest):
    sd = doc["analysis"]["source_dependence"]
    exps = [x for x in ("E0", "S3", "S5", "O120") if sd["experiments"].get(x, {}).get("state") == "ASSESSED"]
    missing = [x for x in ("S3", "S5", "O120") if x not in exps]
    b0 = sd["b0"]
    labs = [("D_SC:F", "D_SC(F)", "D_SC(F)"), ("M_tauphi:F", "M_tauphi(F)", "M_tauphi(F)"),
            ("D_SC:L", "D_SC(L)", "D_SC(L)"), ("M_tauphi:L", "M_tauphi(L)", "M_tauphi(L)"),
            ("M_PA:L", "M_PA(L)", "M_PA(L)"),
            ("n60:M_tauphi:F", "M_tauphi(F), noise-\nweighted, 60 Msun", "M_tauphi(F), noise, 60 Msun")]
    mk = {"E0": "o", "S3": "v", "S5": "^", "O120": "s"}
    names = {"E0": "E0: width 4 M, r* = 95 M", "S3": "S3: width 3 M", "S5": "S5: width 5 M",
             "O120": "O120: r* = 120 M (retarded time)"}
    with plt.rc_context(STYLE):
        fig = plt.figure(figsize=(15.5, 10.2))
        gsp = fig.add_gridspec(2, len(labs), height_ratios=[1.0, 1.2], top=0.86, bottom=0.01, hspace=0.3,
                               wspace=0.38)
        for j, (lab, title, _) in enumerate(labs):
            ax = fig.add_subplot(gsp[0, j])
            for i, (model, eid) in enumerate(b0.items()):
                for k, ex in enumerate(exps):
                    rec = (sd["experiments"][ex]["eco_bh"].get(eid) or {}).get(lab)
                    if not rec or rec.get("v") is None:
                        continue
                    v, u, dec = rec["v"], rec.get("u"), rec.get("dec")
                    y = C.K_SIG * u if dec == "UNRESOLVED" and u else v
                    ax.plot(i + 0.17 * (k - 1.5), y, marker=mk[ex], color=COL[model],
                            mfc=COL[model] if dec == "RESOLVED" else "white", ls="none", ms=5.5)
            ax.set_yscale("log")
            ax.set_xticks(range(len(b0)))
            ax.set_xticklabels([an.short(e) for e in b0.values()], rotation=45, fontsize=7.5)
            ax.set_title(title, fontsize=9)
        hand = [Line2D([], [], marker=mk[x], color=MUTED, ls="none", ms=6, label=names[x]) for x in exps]
        fig.legend(handles=hand, loc="upper center", ncol=4, bbox_to_anchor=(0.5, 0.94), fontsize=8.5)
        ax = fig.add_subplot(gsp[1, :])
        ax.axis("off")
        cells, shade = [], []
        for model, eid in b0.items():
            for lab, _, tlab in labs:
                row = [an.short(eid), tlab]
                for ex in exps:
                    nn = sd["experiments"][ex]["nearest"][eid].get(lab)
                    row.append("-" if not nn else an.short(nn["competitor"]) + (
                        "" if nn.get("order") == "DECIDED" else " (undecided)"))
                cells.append(row)
                shade.append([False, False] + [c.split(" (")[0] != row[2].split(" (")[0] for c in row[2:]])
        tb = ax.table(cellText=cells, colLabels=["entry", "statistic"] + [f"nearest in {x}" for x in exps],
                      loc="center", cellLoc="left", colLoc="left",
                      colWidths=[0.11, 0.21] + [0.68 / max(1, len(exps))] * len(exps))
        tb.auto_set_font_size(False)
        tb.set_fontsize(7.2)
        tb.scale(1, 1.0)
        for (r_, c_), cell in tb.get_celld().items():
            cell.set_edgecolor(GRID)
            if r_ == 0:
                cell.set_text_props(weight="bold", color=INK)
            elif shade[r_ - 1][c_]:
                cell.set_facecolor("#fde2c4")
        note = "" if not missing else f" Not assessed (raw runs missing): {', '.join(missing)}."
        fig.suptitle("Source width and observer radius at the four B0 points: each entry against the BH (top; filled = "
                     "resolved) and the nearest competitor among\nthe four points and the BH (bottom; orange = a "
                     "different competitor from E0)." + note, x=0.01, y=0.995, ha="left", fontsize=10.5, color=INK)
        _save(fig, out, "fig6_source_dependence.png", manifest, "S3, S5 and O120 against E0 at the B0 points")


# ------------------------------------------------------------------------------------------------ fig7
def fig7(doc, out, manifest):
    sv = doc["analysis"]["survival"]["views"]
    views = [v for v in an.ORDER_VIEWS if v in sv]
    order = list(doc["variants"]["settings"])
    variants = sorted({vn for v in views for vn in sv[v]["variants"]}, key=order.index)
    mf = doc["analysis"]["mass_fit"]["pairs"]
    with plt.rc_context(dict(STYLE, **{"axes.grid": False})):
        fig = plt.figure(figsize=(16.5, 8.6))
        gsp = fig.add_gridspec(1, 2, width_ratios=[1.5, 1], top=0.86, bottom=0.13, left=0.13, right=0.95,
                               wspace=0.42)
        ax = fig.add_subplot(gsp[0, 0])
        Mm = np.full((len(variants), len(views)), np.nan)
        for j, v in enumerate(views):
            for i, vn in enumerate(variants):
                r = sv[v]["variants"].get(vn)
                if r and r["median_rel_change"] is not None:
                    Mm[i, j] = max(r["median_rel_change"], 1e-8)
        im = ax.imshow(Mm, cmap=SEQ_CMAP, norm=LogNorm(vmin=1e-6, vmax=1.0), aspect="auto")
        for j, v in enumerate(views):
            for i, vn in enumerate(variants):
                r = sv[v]["variants"].get(vn)
                if not r:
                    continue
                n = len(r["nearest_changed"])
                txt = (str(n) if n else "") + ("*" if r["closest_cross_changed"] else "")
                if txt:
                    ax.text(j, i, txt, ha="center", va="center", fontsize=8, weight="bold",
                            color="white" if (np.isfinite(Mm[i, j]) and Mm[i, j] > 3e-3) else INK)
        ax.set_xticks(range(len(views)))
        ax.set_xticklabels(views, rotation=60, ha="right", fontsize=7.5)
        ax.set_yticks(range(len(variants)))
        ax.set_yticklabels([f"{VARIANT_TEXT.get(vn, vn)}  ({vn})" for vn in variants], fontsize=7.8)
        cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02, extend="min")
        cb.set_label("median |relative change| of the statistic over the 105 pairs", fontsize=8)
        cb.ax.tick_params(labelsize=7, colors=MUTED)
        ax.set_title("Method variants (rows; production settings in METHOD.md) and statistics (columns). Number: "
                     "entries whose\nnearest competitor changes; *: the closest cross-family pair changes; no mark: no "
                     "conclusion changes;\nwhite cell: the variant does not apply to the statistic", fontsize=9)
        ax2 = fig.add_subplot(gsp[0, 1])
        _mass_panel(ax2, mf)
        fig.suptitle("Which conclusions depend on the comparison method, and what an unknown mass removes", x=0.01,
                     y=0.99, ha="left", fontsize=11.5, color=INK)
        _save(fig, out, "fig7_method_and_mass.png", manifest, "method sensitivity and the unknown-mass fit")


def _mass_panel(ax, mf):
    """Figure 7, right: one row per unknown-mass pair (METHOD.md sec. 5), all on Lu = [190, 398.9] M with the delay
    applied to the whole record before the cut.  Open marker: M_1, the minimum over tau and phi at mu = 1; filled
    marker: M_fit, the minimum over mu, tau and phi; band: M_fit over the question variants (METHOD.md sec. 8); ring:
    the winning basin is neither STABLE nor SINGLE; right column: mu* = M_b / M_a and the location's class (report 3:
    interior and identified, interior and not identified, or held at a bound, which is a constraint of the question
    and not a determined mass or delay)."""
    from matplotlib.transforms import blended_transform_factory
    tr = blended_transform_factory(ax.transAxes, ax.transData)
    rows = list(mf.items())
    vals = [x for _, r in rows for x in [r["minimum"]["M_fit"]["v"], r["minimum"]["M_1"]["v"]] +
            ((r.get("robustness") or {}).get("M_range") or []) if x and x > 0]
    xlo = 10 ** np.floor(np.log10(min(vals)))
    xhi = 10 ** np.ceil(np.log10(max(vals)))
    unstable = False
    n_bh = sum(1 for pid, _ in rows if pid.split("|")[2] == "BH")
    ys = [i + 1 if i < n_bh else i + 2 for i in range(len(rows))]      # a row above each group for its label
    for y, (pid, r) in zip(ys, rows):
        _, ea, eb = pid.split("|")
        fam = an.model_of(ea)
        vr = (r.get("robustness") or {}).get("M_range")
        if vr:
            ax.plot([vr[0], vr[1]], [y, y], color=COL[fam], lw=6, alpha=0.25, solid_capstyle="butt")
        x0, x1 = r["minimum"]["M_1"]["v"], r["minimum"]["M_fit"]["v"]
        ax.plot([x0, x1], [y, y], color=MUTED, lw=0.8)
        ax.plot(x0, y, marker=MRK[fam], mfc="white", mec=COL[fam], ms=5.5, mew=1.1, ls="none")
        ax.plot(x1, y, marker=MRK[fam], color=COL[fam], mec="white", mew=0.8, ms=6.2, ls="none")
        if r["stability"]["state"] not in ("STABLE", "SINGLE"):
            unstable = True
            ax.plot(x1, y, marker="o", mfc="none", mec=INK, ms=11, mew=0.8, ls="none")
        ax.text(1.02, y, f"{r['location']['mu']['v']:.3f}  {_location_text(r)}", transform=tr, fontsize=7,
                color=INK, va="center")
    ax.text(1.02, 0, "mu*  location", transform=tr, fontsize=7.5, color=INK, va="center", weight="bold")
    ax.axhline(n_bh + 0.5, color=MUTED, lw=0.6)
    for y0, txt in ((0, "each entry against its BH"),
                    (n_bh + 1, "each entry against its nearest other-family entry (equal-mass M_tauphi(L))")):
        ax.text(0.01, y0, txt, transform=tr, fontsize=7, color=MUTED, va="center", style="italic")
    ax.set_yticks(ys)
    ax.set_yticklabels([f"{an.short(pid.split('|')[1])} – {an.short(pid.split('|')[2])}" for pid, _ in rows],
                       fontsize=7.4)
    ax.set_ylim(ys[-1] + 0.6, -0.6)
    ax.set_xscale("log")
    ax.set_xlim(xlo, xhi)
    ax.grid(True, axis="x", color=GRID, lw=0.6)
    ax.grid(False, axis="y")
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("late-window mismatch on Lu = [190, 398.9] M (b's whole record rescaled and delayed, then cut)")
    hand = [Line2D([], [], marker="o", mfc="white", mec=MUTED, ls="none", ms=5.5,
                   label="M_1: same mass (mu = 1), tau and phi fitted"),
            Line2D([], [], marker="o", color=MUTED, mec="white", ls="none", ms=6.2,
                   label="M_fit: mu, tau and phi fitted"),
            Line2D([], [], color=MUTED, lw=6, alpha=0.25, label="M_fit over the question variants (METHOD.md sec. 8)")]
    if unstable:
        hand.append(Line2D([], [], marker="o", mfc="none", mec=INK, ls="none", ms=11,
                           label="winning basin neither STABLE nor SINGLE"))
    ax.legend(handles=hand, fontsize=7, loc="upper left", bbox_to_anchor=(0.0, -0.075), ncol=2,
              handlelength=1.6, columnspacing=1.2, title="marker shape and colour: the first entry's family",
              title_fontsize=7, alignment="left")
    ax.set_title("Unknown mass: mu = M_b / M_a in [0.8, 1.25], source delay |tau| <= 5 M, phase free; a nonzero\n"
                 "mismatch under these assumptions, not a detection statement; at a bound: the constraint is active\n"
                 "(the bound is not a determined mass ratio or delay)", fontsize=9)


def _round_up(x: float, digits: int = 2) -> str:
    """An uncertainty to `digits` significant digits, rounded up (a rounding never makes it smaller)."""
    e = math.floor(math.log10(abs(x))) - digits + 1
    m = math.ceil(round(x / 10 ** e, 9))
    return f"{m * 10.0 ** e:.{digits - 1}e}"


def _location_text(r) -> str:
    """Report 3's class of one fit in words (METHOD.md sec. 5)."""
    loc = r["location"]["state"]
    if loc == "INTERIOR_IDENTIFIED":
        return "interior, identified"
    if loc == "INTERIOR_UNRESOLVED":
        return "interior, not identified"
    b = r["boundary"]
    on = [q for q in ("mu", "tau") if b[q] or b[f"{q}_any_realization"]]
    return "at the " + " and ".join(on) + (" bounds" if len(on) > 1 else " bound")


# ------------------------------------------------------------------------------------------------ fig8
PAIR_STYLE = (("C*-WH", INK, "-"), ("0.47-WH", COL["WH"], "--"), ("C*-0.47", COL["GS"], ":"))
CSTAR_FIGURES = {"2.005": "fig8_cstar_mass.png", "2.05": "fig9_cstar_wh2.05_mass.png",
                 "2.0005": "fig10_cstar_wh2.0005_mass.png", "2.02": "fig11_cstar_wh2.02_mass.png"}
MARKERS_FIRST = ("2.02",)      # fig11: with the marker entries on top, the wide line labels stay below the dips
M_LEVELS = (0.02, 0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.3, 0.5)        # those below 0.1 only where the map reaches them
M_TICKS = (0.02, 0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1.0)


def fig8(pair, out, manifest):
    """The C* comparisons (RESULTS.md section 14): the (mu, tau) map of M for (GS C*, WH 2.005) with its labelled
    minima, mu = 1 and the frequency-aligning ratio with its stage-3 band; and the profile (the minimum over tau of M
    at each mu node) of the three GS/WH pairs with M_1, M_f and M_fit marked.  For the other targets' pair files the
    same figure is fig9 (GS C*(2.05), WH 2.05), fig10 (GS C*(2.0005), WH 2.0005) and fig11 (GS C*(2.02), WH 2.02)."""
    from .cstar import target_of
    t = target_of(pair)
    n, w = t.name, t.short
    cid = pair["entries"]["cstar"]
    wh, g47 = t.entry, pair["entries"]["gs_0.47"]
    # the study orders each pair by parameter, its first member the reference: (GS C*, GS 0.47) either way round
    cg = next((p for p in (f"ECO_ECO|{cid}|{g47}", f"ECO_ECO|{g47}|{cid}") if p in pair["pairs"]), None)
    pids = {"C*-WH": f"ECO_ECO|{cid}|{wh}", "0.47-WH": f"ECO_ECO|{g47}|{wh}", "C*-0.47": cg}
    names = {"C*-WH": f"GS {n} – {w}", "0.47-WH": f"GS 0.47 – {w}",
             "C*-0.47": f"GS {n} – GS 0.47" if cg and cg.split("|")[1] == cid else f"GS 0.47 – GS {n}"}
    prof = pair["mass_profile"]["pairs"]
    main = pids["C*-WH"]
    mp = prof[main]["map"]
    mu, tau = np.array(mp["mu"]), np.array(mp["tau"])
    M = np.array([[np.nan if v is None else v for v in row] for row in mp["M"]], dtype=float)
    fit = pair["mass_fit"][main]
    mk = pair["mass_marks"][main]["marks"]
    with plt.rc_context(dict(STYLE, **{"axes.grid": False})):
        fig = plt.figure(figsize=(15.5, 6.6))
        gsp = fig.add_gridspec(1, 2, width_ratios=[1.12, 1], wspace=0.22, top=0.80, bottom=0.11, left=0.055,
                               right=0.985)
        ax = fig.add_subplot(gsp[0, 0])
        im = ax.pcolormesh(mu, tau, M.T, cmap=SEQ_CMAP_R, norm=LogNorm(vmin=np.nanmin(M), vmax=np.nanmax(M)),
                           shading="nearest", rasterized=True)
        levels = [v for v in M_LEVELS if v >= 0.1 or v > np.nanmin(M)]
        cs = ax.contour(mu, tau, M.T, levels=levels, colors="white", linewidths=0.6)
        ax.clabel(cs, fontsize=6.5, fmt="%g")
        if "f_lo" in mk:
            ax.axvspan(mk["f_lo"], mk["f_hi"], color="white", alpha=0.25, lw=0)
        ax.axvline(1.0, color="white", lw=1.0, ls="--")
        ax.axvline(mk["f"], color="white", lw=1.0)
        close = abs(mk["f"] - 1.0) < 0.01                    # two lines this close: their labels on either side
        for x, txt in ((1.0, "mu = 1"), (mk["f"], "mu_f")):                 # inside, along the line
            right = close and x == max(1.0, mk["f"])
            ax.text(x + 0.003 if right else x - 0.003, -1.2, txt, rotation=90, ha="left" if right else "right",
                    va="center", fontsize=7.5, color="white", weight="bold")
        for l in fit["labels"][:5]:
            ax.plot(l["mu"], l["tau"], marker="*" if l["label"] == 0 else "o", ms=13 if l["label"] == 0 else 6,
                    color="#eda100" if l["label"] == 0 else "white", mec=INK, mew=0.7, ls="none", clip_on=False)
            ax.annotate(str(l["label"]), (l["mu"], l["tau"]), xytext=(5, -9 if l["tau"] > 0 else 5),
                        textcoords="offset points", fontsize=7.5, color="white", weight="bold")
        ax.set_xlim(mu[0], mu[-1])
        ax.set_ylim(-5.0, 5.0)
        ax.set_xlabel(f"mass ratio mu = M({w}) / M(GS {n})")
        ax.set_ylabel(f"source delay tau of {w} (M of GS {n})")
        cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.015)
        cb.set_label("M on Lu = [190, 398.9] M (phase fitted)", fontsize=8)
        ticks = [v for v in M_TICKS if np.nanmin(M) <= v <= np.nanmax(M)]
        cb.set_ticks(ticks)
        cb.set_ticklabels([f"{v:g}" for v in ticks])
        cb.ax.yaxis.set_minor_locator(NullLocator())
        cb.ax.tick_params(labelsize=7, colors=MUTED)
        f0 = fit["labels"][0]
        ax.set_title(f"GS {n} against {w}: M over the whole domain (every second grid node). Star: the lowest "
                     f"minimum (label 0,\nmu* = {f0['mu']:.6f}, tau* = {f0['tau']:+.3g} M"
                     + (", at the delay bound" if f0["boundary_tau"] else "") + "); circles: the next minima by M; "
                     "band: mu_f with its stage-3\nuncertainty; the frame is the domain's edge", fontsize=8.5, pad=11)
        ax2 = fig.add_subplot(gsp[0, 1])
        ax2.grid(True, color=GRID, lw=0.6)
        for key, color, ls in PAIR_STYLE:
            p = prof.get(pids[key])
            if p is None:
                continue
            ax2.plot(p["mu"], p["M_min_over_tau"], color=color, ls=ls, lw=1.6, label=names[key])
            st = pair["mass_fit"][pids[key]]["stats"]
            v = lambda k: an.val(st, f"w:Lu:{k}")
            ax2.plot(1.0, v("M_1"), marker="o", mfc="white", mec=color, mew=1.2, ms=6.5, ls="none")
            ax2.plot(pair["mass_marks"][pids[key]]["marks"]["f"], v("M_f"), marker="D", mfc="white", mec=color,
                     mew=1.2, ms=6, ls="none")
            ax2.plot(v("mu"), v("M_fit"), marker="*", color=color, mec="white", mew=0.6, ms=12, ls="none")
        ax2.set_yscale("log")
        ax2.set_xlim(C.MASS_FIT["mu_lo"], C.MASS_FIT["mu_hi"])
        ax2.set_xlabel("mass ratio mu = M_b / M_a")
        ax2.set_ylabel("min over |tau| <= 5 M of M on Lu")
        hand = [Line2D([], [], color=c, ls=ls, lw=1.6, label=names[k]) for k, c, ls in PAIR_STYLE if pids[k] in prof]
        hand += [Line2D([], [], marker="o", mfc="white", mec=MUTED, ls="none", ms=6.5, label="M_1 (mu = 1)"),
                 Line2D([], [], marker="D", mfc="white", mec=MUTED, ls="none", ms=6, label="M_f (mu_f)"),
                 Line2D([], [], marker="*", color=MUTED, ls="none", ms=12, label="M_fit (mu*)")]
        if t.key in MARKERS_FIRST:
            hand = hand[-3:] + hand[:-3]
        ax2.legend(handles=hand, fontsize=7.5, loc="lower left", ncol=1)     # below the profiles, left of the dip
        st = fit["stats"]
        v = lambda k: an.val(st, f"w:Lu:{k}")
        u = lambda k: (an.rec_of(st, f"w:Lu:{k}") or {}).get("u")
        three = (f"GS {n} – {w}:\nM_1 = {v('M_1'):.5f} at mu = 1\nM_f = {v('M_f'):.5f} at mu_f = {mk['f']:.6f}\n"
                 f"M_fit = {v('M_fit'):.5f} at mu* = {v('mu'):.6f}")
        ax2.text(0.98, 0.03, three + f"\nu(M_fit) = {_round_up(u('M_fit'))}, rounded up: the fit's numerical "
                 "precision\n(the question variants' spread is separate)", transform=ax2.transAxes, fontsize=7,
                 color=INK, va="bottom", ha="right")
        ax2.set_title("The profile of each GS/WH pair: the lowest M over tau at each mu (fine level, production "
                      "grid);\nmarkers: the stored records at mu = 1, at the frequency-aligning ratio mu_f and at "
                      "the fitted minimum", fontsize=8.5, pad=11)
        fig.suptitle(f"The {n} pair with the mass fitted (RESULTS.md section 14): where the mismatch is lowest, and "
                     "how it changes between mu = 1, mu_f and the fit", x=0.01, y=0.985, ha="left", fontsize=11.5,
                     color=INK)
        _save(fig, out, CSTAR_FIGURES[t.key], manifest, f"the {n} pair: the (mu, tau) map and the mass profiles")


PARITY_COL = {"even": RAMP["WH"][1], "odd": RAMP["WH"][3]}
PARITY_MRK = {"even": "o", "odd": "s"}


def _pole_rank(name):
    tail = name.rsplit("-", 1)[-1]
    return int(tail) if tail.isdigit() else 99


def _spread_log(ys, ratio):
    """Label heights for points at ys on a log axis, moved apart to at least the given ratio, order kept."""
    order = sorted(range(len(ys)), key=lambda i: ys[i])
    out = list(ys)
    for a, b in zip(order, order[1:]):
        out[b] = max(out[b], out[a] * ratio)
    return out


def fig12(par, out, manifest):
    """The parity test at pole level (RESULTS.md section 14): for every WH pole matched to the GS-axial-0 pole with
    its Q, their distance at equal mass |delta| = |mu - 1|, against the pole's Q (left) and along each pole against
    r0/M - 2 (right), with the threshold of the declared rules and the four targets' dominant poles."""
    tau = 100.0 * par["rule"]["tau"]
    matched = [p for p in par["poles"] if p.get("match")]
    names = sorted({p["name"] for p in matched}, key=lambda n: (_pole_rank(n), n))
    dom = []
    for d in par["dominant_poles"]:
        r0 = float(d["target"][3:])                                 # "WH 2.0005" -> 2.0005
        hit = [p for p in matched if p["name"] == d.get("pole") and abs(p["r0_over_M"] - r0) < 1e-12]
        if hit:
            dom.append((d["target"], hit[0]))
    lo, hi = par["gs_Q_range"]
    s = par["summary"]
    with plt.rc_context(STYLE):
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.5, 6.6), gridspec_kw={"wspace": 0.2})
        fig.subplots_adjust(top=0.80, bottom=0.14, left=0.055, right=0.93)
        ends, x0 = [], min(p["x"] for p in par["poles"])
        for n in names:
            pts = sorted((p for p in matched if p["name"] == n), key=lambda p: p["x"])
            c = PARITY_COL[pts[0]["parity"]]
            lw, z, ms = (2.0, 4, 5.0) if n == "WH-odd-1" else (0.9, 2, 3.4)
            d = [100.0 * abs(p["match"]["delta"]) for p in pts]
            for ax, xx in ((ax1, [p["Q"] for p in pts]), (ax2, [p["x"] for p in pts])):
                ax.plot(xx, d, color=c, lw=lw, zorder=z, alpha=1.0 if n == "WH-odd-1" else 0.75)
                for xv, p, dv in zip(xx, pts, d):
                    ax.plot(xv, dv, marker=PARITY_MRK[p["parity"]], ms=ms, mec=c, mew=0.9, ls="none", zorder=z + 1,
                            mfc=c if p["match"]["delta"] > 0 else "white")
            # a line that starts at the grid's first throat is named at its left end, any other at its right end
            ends.append((pts[0]["x"], d[0], n, "right") if pts[0]["x"] == x0 else (pts[-1]["x"], d[-1], n, "left"))
        for side in ("right", "left"):
            group = sorted((e for e in ends if e[3] == side), key=lambda e: e[1])
            ys = _spread_log([e[1] for e in group], 1.22)
            for (xe, ye, n, ha), yl in zip(group, ys):
                xt = xe / 1.15 if ha == "right" else xe * 1.15
                ax2.annotate(n, (xe, ye), xytext=(xt, yl), textcoords="data", fontsize=7, color=INK,
                             va="center", ha=ha,
                             arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.5, shrinkA=0, shrinkB=2)
                             if abs(yl / ye - 1.0) > 0.05 else None)
        ax2.set_xlim(x0 / 9.0, max(p["x"] for p in par["poles"]) * 4.5)
        for t, p in dom:
            v = 100.0 * abs(p["match"]["delta"])
            ax1.plot(p["Q"], v, marker="o", ms=12, mfc="none", mec=INK, mew=1.1, ls="none", zorder=6)
            ax1.annotate(t, (p["Q"], v), xytext=(8, 7), textcoords="offset points", fontsize=7.5, color=INK,
                         bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85), zorder=7)
        for ax in (ax1, ax2):
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.axhline(tau, color=INK, ls="--", lw=0.9, zorder=1)
            ax.set_ylabel("|delta| = |Re omega_WH / Re omega_GS - 1| at equal mass (%)")
        ax1.text(0.99, tau * 1.12, f"tau = {tau:g} %", transform=ax1.get_yaxis_transform(), ha="right", va="bottom",
                 fontsize=7.5, color=INK)
        ax1.set_xlabel("quality factor Q of the WH pole (= Q of its matched GS-axial-0 pole)")
        ax2.set_xlabel("r0/M - 2 of the WH throat")
        for r in par["rule"]["census_radii"]:
            ax2.axvline(r - 2.0, color=MUTED, ls=":", lw=0.9, zorder=0)
            ax2.text(r - 2.0, 1.01, f"{r:g}", transform=ax2.get_xaxis_transform(), ha="center", va="bottom",
                     fontsize=7.5, color=MUTED)
        hand = [Line2D([], [], marker="o", color=PARITY_COL["even"], ls="-", lw=0.9, ms=5, label="even WH pole"),
                Line2D([], [], marker="s", color=PARITY_COL["odd"], ls="-", lw=0.9, ms=5,
                       label="odd WH pole (WH-odd-1: thick)"),
                Line2D([], [], marker="o", color=MUTED, mfc="white", ls="none", ms=5,
                       label="open: delta < 0; filled: delta > 0"),
                Line2D([], [], marker="o", color=INK, mfc="none", ls="none", ms=10,
                       label="the four targets' dominant poles"),
                Line2D([], [], color=INK, ls="--", lw=0.9, label="tau of the declared rules")]
        ax1.legend(handles=hand, fontsize=7.5, loc="upper right")
        ax1.set_title(f"|delta| against Q; a line joins one WH pole across the throats. Matched: Q from {lo:.3g} "
                      f"to {hi:.4g},\nthe range of the GS-axial-0 track from M/a = 0.325 to 0.499", fontsize=8.5,
                      pad=11)
        ax2.set_title("|delta| along each WH pole against the throat. Dotted: the four sampled throats, where the "
                      "census\nmakes the set complete; elsewhere the census poles are continued", fontsize=8.5,
                      pad=18)
        r1, r2 = s["rules"]["R1"], s["rules"]["R2"]
        fig.suptitle("The parity pattern tested at pole level (RESULTS.md section 14): each WH pole against the "
                     "GS-axial-0 pole with the same Q, at equal mass", x=0.01, y=0.985, ha="left", fontsize=11.5,
                     color=INK)
        fig.text(0.01, 0.905, f"R1 (odd poles near, even poles not): {r1['state'].replace('_', ' ')}, "
                 f"{r1['counts']['INCONSISTENT']} of {s['matched']} matched poles inconsistent.   R2 (WH-odd-1 near, "
                 f"every other pole not): {r2['state'].replace('_', ' ')}, {r2['counts']['INCONSISTENT']} "
                 "inconsistent.   Pole level only: which pole dominates a response is not shown.", fontsize=8,
                 color=MUTED)
        _save(fig, out, "fig12_parity_poles.png", manifest, "the parity test at pole level: |delta| against Q and r0")


def _place_labels(ax, renderer, ends, points, pad=4.0):
    """Name labels at line ends (x, y, name), each at the first of a few offsets where it covers no plotted point and
    no other label (display coordinates), with a leader when moved off the end's height; else the first offset.  The
    test uses the text's own box, not the leader's, which always reaches the end it names."""
    from matplotlib.text import Text
    marks = [ax.transData.transform(p) for p in points]
    placed = []
    for x, y, n in sorted(ends, key=lambda e: -e[1]):
        for dy in (0, 9, -9, 18, -18, 27, -27):
            t = ax.annotate(n, (x, y), xytext=(7, dy), textcoords="offset points", fontsize=7, color=INK, va="center",
                            ha="left", arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.5, shrinkA=0, shrinkB=2)
                            if dy else None)
            t.update_positions(renderer)
            bb = Text.get_window_extent(t, renderer)
            free = not any(bb.x0 - pad <= mx <= bb.x1 + pad and bb.y0 - pad <= my <= bb.y1 + pad for mx, my in marks) \
                and not any(bb.overlaps(o) for o in placed)
            if free:
                break
            t.remove()
        else:                                         # no free offset: the first one
            t = ax.annotate(n, (x, y), xytext=(7, 0), textcoords="offset points", fontsize=7, color=INK, va="center",
                            ha="left")
            bb = t.get_window_extent(renderer)
        placed.append(bb)


def fig13(dom, par, out, manifest):
    """The dominant pole between the sampled throats (RESULTS.md section 14): the starting amplitude |a(190 M)| / A_ref
    of the stable late components of the WH records against r0/M - 2, with a line joining each pole that is dominant
    or runner-up at some throat (left), and the offset |delta| at equal mass of the poles that dominate somewhere, from
    the parity test, with the dominant pole at each throat (right)."""
    rows = dom["throats"]
    tau = 100.0 * par["rule"]["tau"]
    xs = [r["r0_over_M"] - 2.0 for r in rows]
    lead = sorted({(r.get(k) or {}).get("name") for r in rows for k in ("dominant", "runner_up")} - {None},
                  key=lambda n: (_pole_rank(n), n))
    winners = sorted({r["dominant"]["name"] for r in rows if r["dominant"] and r["dominant"]["name"]},
                     key=lambda n: (_pole_rank(n), n))
    parity_of = {p["name"]: p["parity"] for p in par["poles"]}
    sampled = [r["r0_over_M"] for r in rows if r["k"] is None]
    lo_x, hi_x = min(xs) / 1.6, max(xs) * 2.6
    with plt.rc_context(STYLE):
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.5, 6.6), gridspec_kw={"wspace": 0.2})
        fig.subplots_adjust(top=0.80, bottom=0.11, left=0.055, right=0.97)
        points, ends = [], {}
        for n in lead:
            c0 = PARITY_COL[parity_of[n]]
            lw, ms = (2.0, 5.0) if n == "WH-odd-1" else (1.0, 4.2)
            seg = []
            for r in rows + [None]:                   # a line joins consecutive throats only: a gap where it is absent
                hit = [c for c in r["components"] if c["name"] == n] if r else []
                if hit:
                    seg.append((r["r0_over_M"] - 2.0, hit[0]["amplitude"]))
                    continue
                if seg:
                    ax1.plot([x for x, _ in seg], [y for _, y in seg], color=c0, lw=lw, zorder=4,
                             marker=PARITY_MRK[parity_of[n]], ms=ms, mec=c0, mfc=c0)
                    ends[n] = seg[-1]                 # labelled at the end of its last stretch
                seg = []
        for r in rows:
            x = r["r0_over_M"] - 2.0
            for c in r["components"]:
                points.append((x, c["amplitude"]))
                if c["name"] in lead:
                    continue
                if c["bh_qnm_like"]:
                    ax1.plot(x, c["amplitude"], marker="*", ms=7, color=COL["BH"], ls="none", zorder=3)
                elif c["name"]:
                    ax1.plot(x, c["amplitude"], marker=PARITY_MRK[parity_of[c["name"]]], ms=3.6, color=MUTED,
                             ls="none", zorder=3)
                else:
                    ax1.plot(x, c["amplitude"], marker="o", ms=4.5, mfc="white", mec=MUTED, ls="none", zorder=3)
        undecided = [r for r in rows if r["dominant"] and (r["margin"] or {}).get("state") != "DECIDED"]
        for r in rows:
            d = r["dominant"]
            if d:
                ring = dict(marker="o", ms=12, mfc="none", mec=INK, mew=1.1, ls="none", zorder=6)
                if r in undecided:
                    ring.update(mec=MUTED, mew=1.0)
                ax1.plot(r["r0_over_M"] - 2.0, d["amplitude"], **ring)
                if d.get("delta") is not None:
                    ax2.plot(r["r0_over_M"] - 2.0, 100.0 * abs(d["delta"]), **ring)
        tracks = []
        for n in winners:
            pts = sorted((p for p in par["poles"] if p["name"] == n and p.get("match")
                          and min(xs) / 1.3 <= p["x"] <= max(xs) * 1.3), key=lambda p: p["x"])
            c0 = PARITY_COL[parity_of[n]]
            lw = 2.0 if n == "WH-odd-1" else 0.9
            ax2.plot([p["x"] for p in pts], [100.0 * abs(p["match"]["delta"]) for p in pts], color=c0, lw=lw,
                     marker=PARITY_MRK[parity_of[n]], ms=3.4, mec=c0, mfc=c0, zorder=2, alpha=0.8)
            tracks.append((pts[-1]["x"], 100.0 * abs(pts[-1]["match"]["delta"]), n))
        for (xe, ye, n), yl in zip(sorted(tracks, key=lambda e: e[1]),
                                   _spread_log([e[1] for e in sorted(tracks, key=lambda e: e[1])], 1.3)):
            ax2.annotate(n, (xe, ye), xytext=(xe * 1.12, yl), textcoords="data", fontsize=7, color=INK,
                         va="center", ha="left")
        ax2.axhline(tau, color=INK, ls="--", lw=0.9, zorder=1)
        ax2.text(0.99, tau * 1.12, f"tau = {tau:g} %", transform=ax2.get_yaxis_transform(), ha="right", va="bottom",
                 fontsize=7.5, color=INK)
        for ax in (ax1, ax2):
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlim(lo_x, hi_x)
            ax.set_xlabel("r0/M - 2 of the WH throat")
            for r0 in sampled:
                ax.axvline(r0 - 2.0, color=MUTED, ls=":", lw=0.9, zorder=0)
                ax.text(r0 - 2.0, 1.01, f"{r0:g}", transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                        fontsize=7.5, color=MUTED)
        ax1.set_ylabel("starting amplitude |a(190 M)| / A_ref of a stable late component")
        ax2.set_ylabel("|delta| = |Re omega_WH / Re omega_GS - 1| at equal mass (%)")
        hand = [Line2D([], [], marker="o", color=PARITY_COL["even"], ls="-", lw=1.0, ms=5,
                       label="even WH pole that is dominant or runner-up at some throat"),
                Line2D([], [], marker="s", color=PARITY_COL["odd"], ls="-", lw=1.0, ms=5,
                       label="odd WH pole that is dominant or runner-up at some throat (WH-odd-1: thick)"),
                Line2D([], [], marker="o", color=MUTED, ls="none", ms=4,
                       label="another named WH pole (circle even, square odd)"),
                Line2D([], [], marker="*", color=COL["BH"], ls="none", ms=7, label="BH-QNM-like component"),
                Line2D([], [], marker="o", mfc="white", mec=MUTED, ls="none", ms=5,
                       label="component not named (not a confirmed cavity pole)"),
                Line2D([], [], marker="o", color=INK, mfc="none", ls="none", ms=10,
                       label="dominant component (margin DECIDED)")]
        if undecided:
            hand.append(Line2D([], [], marker="o", color=MUTED, mfc="none", ls="none", ms=10,
                               label="dominant component, margin not decided"))
        ax1.legend(handles=hand, fontsize=7.2, loc="lower right", frameon=True, framealpha=0.95, facecolor="white",
                   edgecolor="none")
        ax1.set_title("Stable late components of the E0 records; dotted: the four sampled throats (stored stage-3 "
                      "records),\nthe others are records made here with the library's code", fontsize=8.5, pad=18)
        ax2.set_title("|delta| of the poles that dominate somewhere (parity test), and of the dominant pole at each "
                      "throat\n(ringed); below the dashed line the dominant frequencies nearly coincide", fontsize=8.5,
                      pad=18)
        fig.canvas.draw()
        _place_labels(ax1, fig.canvas.get_renderer(), [(x, y, n) for n, (x, y) in ends.items()], points)
        seq, run = [], None
        for r in rows:
            n = (r["dominant"] or {}).get("name") or "unnamed"
            if run and run[0] == n:
                run[2] = r["r0_over_M"]
            else:
                run = [n, r["r0_over_M"], r["r0_over_M"]]
                seq.append(run)
        text = "; ".join(f"{n} at {a:g}" if a == b else f"{n} from {a:g} to {b:g}" for n, a, b in seq)
        fig.suptitle("Which WH pole dominates the late response between the sampled throats (RESULTS.md section 14)",
                     x=0.01, y=0.985, ha="left", fontsize=11.5, color=INK)
        fig.text(0.01, 0.905, f"Dominant: {text}.", fontsize=8, color=MUTED)
        _save(fig, out, "fig13_dominant_pole.png", manifest, "the dominant late component and its pole at 11 throats")


def make_all(results: Path, out: Path = FIG_DIR) -> dict:
    import warnings
    warnings.filterwarnings("ignore")
    from . import inputs
    doc = json.loads(Path(results).read_text(encoding="utf8"))
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    e0 = inputs.load_e0(run_library_audit=False)
    manifest = {}
    fig1(doc, out, manifest)
    fig2(doc, out, manifest)
    fig3(doc, out, manifest)
    fig4(doc, out, manifest, e0)
    fig5(doc, out, manifest, e0)
    fig6(doc, out, manifest)
    fig7(doc, out, manifest)
    from .cstar import TARGETS
    pair_sha = {}
    for t in TARGETS.values():                   # fig8 to fig11, one per target, each from its pair file
        pair_file = Path(results).parent / f"cstar_pair{t.slug}.json"
        pair_sha[f"cstar_pair{t.slug}_sha256"] = None
        if pair_file.exists():
            fig8(json.loads(pair_file.read_text(encoding="utf8")), out, manifest)
            pair_sha[f"cstar_pair{t.slug}_sha256"] = hashlib.sha256(pair_file.read_bytes()).hexdigest()
    parity_file = Path(results).parent / "parity.json"     # fig12, from the parity test's file
    pair_sha["parity_sha256"] = None
    if parity_file.exists():
        fig12(json.loads(parity_file.read_text(encoding="utf8")), out, manifest)
        pair_sha["parity_sha256"] = hashlib.sha256(parity_file.read_bytes()).hexdigest()
    dominance_file = Path(results).parent / "dominance.json"     # fig13, from the dominance file and the parity file
    pair_sha["dominance_sha256"] = None
    if dominance_file.exists() and parity_file.exists():
        fig13(json.loads(dominance_file.read_text(encoding="utf8")),
              json.loads(parity_file.read_text(encoding="utf8")), out, manifest)
        pair_sha["dominance_sha256"] = hashlib.sha256(dominance_file.read_bytes()).hexdigest()
    man = {"results_sha256": hashlib.sha256(Path(results).read_bytes()).hexdigest(),
           **pair_sha, "matplotlib": matplotlib.__version__, "figures": manifest}
    (out / "manifest.json").write_text(json.dumps(man, indent=1) + "\n", encoding="utf8")
    print(f"wrote {len(manifest)} figures to {out}")
    return man
