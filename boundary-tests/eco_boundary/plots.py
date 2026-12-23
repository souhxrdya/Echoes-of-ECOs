"""The six figures, from the stored results only:  python -m eco_boundary.plots"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from . import STUDY
from .study_c import load

BLUE, ORANGE, AQUA, INK, SOFT, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Segoe UI", "Arial", "DejaVu Sans"], "font.size": 9.5, "axes.edgecolor": "#bdbdbd",
                     "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "text.color": INK, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": .8, "axes.axisbelow": True,
                     "lines.linewidth": 2, "lines.solid_capstyle": "round", "legend.frameon": False, "axes.titlesize": 10.5, "axes.titlelocation": "left"})
DOT = dict(markersize=8, markeredgecolor="white", markeredgewidth=1.5, linestyle="none")


def reference(ax, value, label, axis="x", **at):
    (ax.axvline if axis == "x" else ax.axhline)(value, color=SOFT, linewidth=1.5, dashes=(4, 2.7), zorder=1.5)
    ax.annotate(label, color=SOFT, fontsize=8.5, **at)


def finish(fig, name):
    path = STUDY/"figures"/f"{name}.png"
    path.parent.mkdir(exist_ok=True)
    fig.savefig(path, dpi=170, facecolor="white")
    plt.close(fig)
    print("wrote", path.relative_to(STUDY))


def signals():
    d = load("a_demo")
    t = np.array(d["t"]) - d["peak"]
    star = np.array(d["star"])
    fig, ax = plt.subplots(3, 2, figsize=(10, 7), sharex="row", sharey="row", height_ratios=(1, 2.1, 1.3), layout="constrained")
    cases = (("Black hole hit by the same pulse, gain and delay fitted to the ringdown", d["hole_locked"], None, d["locked"]["E_early"]),
             ("Black hole hit by a longer pulse with 1.8 times the energy", d["hole_new_pulse"], d["pulse_new"], d["direct_evolution_error"]["early"]))
    for k, (title, hole, pulse, early) in enumerate(cases):
        a, b, c = ax[:, k]
        a.set_title(title)
        a.plot(d["pulse_t"], d["pulse_original"], color=BLUE)
        if pulse:
            a.plot(d["pulse_t"], pulse, color=ORANGE)
        else:
            a.plot(d["pulse_t"], d["pulse_original"], color=ORANGE, dashes=(3, 2.5))
        a.set_xlabel("time of arrival at the source position (M)")
        for panel in (b, c):
            panel.axvspan(20, 80, color="#f3f3f3", linewidth=0, zorder=0)
        b.plot(t, star, color=BLUE, label="gravastar")
        b.plot(t, hole, color=ORANGE, label="black hole", linewidth=1.6)
        c.plot(t, np.array(hole) - star, color=INK, linewidth=1.6)
        c.set_xlabel("time after the gravastar's peak (M)")
        c.annotate(f"error before the ringdown: {early:.0%}" if early > .01 else f"error before the ringdown: {early:.2%}", (.98, .08), xycoords="axes fraction", ha="right", fontsize=9)
    ax[0, 0].set_ylabel("incident pulse")
    ax[1, 0].set_ylabel("returned signal")
    ax[2, 0].set_ylabel("difference")
    ax[1, 0].legend(loc="lower right")
    ax[1, 1].annotate("ringdown window", (50, .97), xycoords=("data", "axes fraction"), ha="center", va="top", color=SOFT, fontsize=8.5)
    ax[1, 0].set_xlim(-35, 125)
    ax[2, 0].set_xlim(-35, 125)
    finish(fig, "a_signals")


def controls():
    pairs, null = load("a_matrix")["pairs"], load("a_checks")["null"]
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.6), sharex=True, sharey=True, layout="constrained")
    for panel, y, x, title in ((ax[0], "BH", "GS", "Signal of the black hole"), (ax[1], "GS", "BH", "Signal of the gravastar")):
        pulses = sorted({k.split("|")[0].split(":")[1] for k in pairs})
        same = [pairs[f"{y}:{p}|{y}:{q}"] for p in pulses for q in pulses if p != q]
        panel.loglog([v["E_ring"] for v in same], [v["E_early"] for v in same], color=ORANGE, label="same object, another pulse", marker="o", **DOT)
        other = {p: pairs[f"{y}:{p}|{x}:{p}"] for p in pulses}
        panel.loglog([v["E_ring"] for v in other.values()], [v["E_early"] for v in other.values()], color=BLUE, label="other object, same pulse", marker="o", **DOT)
        panel.loglog(null[y]["E_ring"], null[y]["E_early"], color=AQUA, label="same case on two grids", marker="o", **DOT)
        for p in ("E0", "bump"):
            up = y == "GS"
            panel.annotate(p, (other[p]["E_ring"], other[p]["E_early"]), xytext=(0, 8 if up else -16), textcoords="offset points", ha="center", fontsize=9)
        panel.set_title(title)
        panel.set_xlabel("error of the ringdown fit")
    ax[0].set_ylabel("error of the frozen fit before the ringdown")
    ax[0].legend(loc="lower right")
    finish(fig, "a_controls")


def imitation():
    d = load("a_imitation")
    matched = f"{load('a_pair')['C']:.9g}"
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.2), layout="constrained", width_ratios=(1.15, 1))
    names = {"BH by GS": ("gravastar imitates black hole", ORANGE), "GS by BH": ("black hole imitates gravastar", BLUE), "BH by BH": ("black hole imitates itself", AQUA)}
    for key, (label, color) in names.items():
        row = d[matched]["results"][key]["symmetric"]
        x = np.array(sorted(map(int, row)))
        y = np.array([row[str(v)][1] for v in x])
        keep = y > 1e-10
        a.semilogy(x[keep], y[keep], color=color, marker="o", markersize=7, markeredgecolor="white", label=label)
    a.set(xlabel="allowed duration of the incident pulse (M)", ylabel="smallest error of the imitation", ylim=(1e-10, 1), xlim=(8, 100))
    a.set_title("Matched pair, incident energy at most twice the original")
    a.annotate("black hole\nimitates gravastar", (97, 1.6e-3), ha="right", va="bottom", fontsize=9)
    a.annotate("gravastar\nimitates black hole", (68, 3e-6), ha="left", va="bottom", fontsize=9)
    a.annotate("black hole imitates itself\n(other pulse, same object)", (22, 1.4e-9), ha="left", va="bottom", fontsize=9)
    c = np.array(sorted(map(float, d)))
    keys = {float(k): k for k in d}
    for key in ("BH by GS", "GS by BH"):
        label, color = names[key]
        b.semilogy(c, [d[keys[v]]["results"][key]["symmetric"]["24"][1] for v in c], color=color, marker="o", markersize=7, markeredgecolor="white", label=label)
    reference(b, float(matched), "shared ringdown\nfrequency", xy=(float(matched) + .002, 2.2e-1), va="top")
    b.set(xlabel="compactness of the gravastar", ylabel="smallest error of the imitation", ylim=(1e-3, 3e-1))
    b.set_title("Pulse of 24 M: the match of the modes plays no special role")
    b.legend(loc="lower right")
    finish(fig, "a_imitation")


def histories():
    d = load("b_histories")
    show = {"single pulse": ("single pulse", ORANGE, (8, 0), "left"), "three copies (designed)": ("three designed copies", BLUE, (9, -4), "left"),
            "smooth nonnegative, 30 M": ("smooth, designed, 30 M", BLUE, (-4, 10), "center"), "smooth nonnegative, 40 M": ("smooth, designed, 40 M", BLUE, (9, -4), "left"),
            "smooth nonnegative, 60 M": ("smooth, designed, 60 M", BLUE, (9, -4), "left"), "Gaussian envelope, sigma 2 M": ("Gaussian, 2 M", ORANGE, (0, -17), "center"),
            "Gaussian envelope, sigma 5 M": ("Gaussian, 5 M", ORANGE, (-8, 10), "center"), "Gaussian envelope, sigma 10 M": ("Gaussian, 10 M", ORANGE, (9, -4), "left"),
            "exponential decay, tau 5 M": ("exponential, 5 M", ORANGE, (8, 10), "center"), "exponential decay, tau 20 M": ("exponential, 20 M", ORANGE, (-9, 9), "right")}
    fig, ax = plt.subplots(figsize=(8.2, 4.8), layout="constrained")
    for key, (label, color, offset, ha) in show.items():
        x, y = d[key]["late_norm2_over_single"], d[key]["one_mode_error"]
        ax.loglog(x, y, marker="o", color=color, **DOT)
        ax.annotate(label, (x, y), xytext=offset, textcoords="offset points", ha=ha, fontsize=9)
    steady = [k for k in d if k.startswith("constant for one period of slow mode 2")][0]
    x, y = d[steady]["late_norm2_over_single"], d[steady]["one_mode_error"]
    ax.loglog(x, y, marker="o", color=AQUA, **DOT)
    ax.annotate("steady for 20.3 M", (x, y), xytext=(9, -4), textcoords="offset points", fontsize=9)
    for label, color in (("weights designed to cancel both slow modes", BLUE), ("ordinary pulse shapes", ORANGE), ("steady source, duration tuned", AQUA)):
        ax.plot([], [], marker="o", color=color, label=label, **DOT)
    ax.set(xlabel="late signal power, relative to a single pulse", ylabel="part of the late signal that is not one mode", ylim=(2e-5, 3), xlim=(3e-5, 4))
    ax.set_title("Wormhole r0 = 2.005 M: hiding the slow modes costs signal and needs a tuned source")
    ax.legend(loc="center left", bbox_to_anchor=(0, .68))
    finish(fig, "b_histories")


def taper():
    d = load("c_long")
    fig, ax = plt.subplots(figsize=(8.2, 4.6), layout="constrained")
    for key, color, name in (("2.0005", BLUE, "wormhole 2.0005"), ("2.005", ORANGE, "wormhole 2.005")):
        x, row = np.array(d[key]["end"]), d[key]
        ax.semilogy(x, np.abs(np.array(row["predicted"][0]) - row["B"]), color=color, linewidth=1.8, label=f"{name}: predicted from modes and tail")
        ax.semilogy(x[::2], np.abs(np.array(row["observed_dx0.05"][0]) - row["B"])[::2], marker="o", color=color, label=f"{name}: observed", **{**DOT, "markersize": 6, "markeredgewidth": 1})
        reference(ax, row["needed_end"], f"rule for {key}:\n{row['needed_end']:.0f} M", xy=(row["needed_end"] + 5, 2.2e3), va="top")
    ax.set(xlabel="end of the averaging window (M)", ylabel="error of the static coefficient B", ylim=(3e-6, 4e3), xlim=(395, 995))
    ax.set_title("The missing static response is a slow mode cut off too early, and its size is predictable")
    ax.legend(loc="center right")
    finish(fig, "c_taper")


def moments():
    d = load("c_moments")
    rows = [(k.split("|")[0], v["B"], v["M0"], v["M1"] - (v["predicted_M1"] - v["slope"]), v["slope"]) for k, v in d.items() if k.endswith("|E0")]
    rows += [(f"STAR-{k}", v["B"], v["M0"], v["M1"] - (v["predicted_M1"] - v["slope"]), v["slope"]) for k, v in load("c_stars").items()]
    shape = {"GS": ("o", "gravastar"), "WH": ("s", "wormhole"), "STAR": ("D", "diffuse star"), "WALL": ("^", "wall")}
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.4), layout="constrained")
    line = np.array([5e-3, 1e4])
    a.loglog(line, line, color=SOFT, linewidth=1.5, dashes=(4, 2.7))
    a.annotate("equal", (900, 420), color=SOFT, fontsize=8.5)
    for name, B, m0, m1, slope in rows:
        kind = name.split("-")[0]
        absorbs = abs(slope - 12.8) > 1e-9
        color = ORANGE if absorbs else BLUE
        a.loglog(abs(B), abs(m0), marker=shape[kind][0], color=color, **DOT)
        b.semilogx(abs(B), m1, marker=shape[kind][0], color=color, **DOT)
        if absorbs:
            b.plot(abs(B), slope, marker="_", color=INK, markersize=16, markeredgewidth=1.2)
    a.set(xlabel="|B| from the static equation", ylabel="|time integral of the residual| / N")
    a.set_title("Zeroth moment: the static response")
    reference(b, 12.8, "64/5: the absorption that only the horizon has", axis="y", xy=(.02, 14.2), va="bottom")
    b.set(xlabel="|B| from the static equation", ylabel="first moment / N, truncated tail removed", ylim=(-26, 20))
    b.set_title("First moment: the missing absorption")
    b.annotate("partly absorbing walls\n(bars: prediction)", (.09, -10), fontsize=9, va="center")
    for kind, (marker, label) in shape.items():
        a.plot([], [], marker=marker, color=BLUE, label=label, **DOT)
    a.plot([], [], marker="^", color=ORANGE, label="absorbing wall", **DOT)
    a.legend(loc="upper left")
    finish(fig, "c_moments")


if __name__ == "__main__":
    for draw in (signals, controls, imitation, histories, taper, moments):
        draw()
