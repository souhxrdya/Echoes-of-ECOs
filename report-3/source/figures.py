"""The figures of report 3, from the stored results of the seven studies only.  python figures.py FOLDER [NAME ...]"""
import json
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                             # noqa: E402
import numpy as np                                                          # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
BLUE, ORANGE, AQUA, INK, SOFT, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#5f5f5f", "#e6e6e6"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Segoe UI", "Arial", "DejaVu Sans"], "font.size": 8, "axes.edgecolor": "#b5b5b5", "axes.linewidth": .7,
                     "axes.labelcolor": SOFT, "axes.labelsize": 8, "xtick.color": SOFT, "ytick.color": SOFT, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "text.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": .6, "axes.axisbelow": True,
                     "lines.linewidth": 1.5, "lines.solid_capstyle": "round", "legend.frameon": False, "legend.fontsize": 7.5, "legend.handlelength": 1.8, "legend.borderaxespad": .3,
                     "axes.titlesize": 8.6, "axes.titlelocation": "left", "axes.titlepad": 5, "xtick.minor.size": 0, "ytick.minor.size": 0, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "axes.formatter.use_mathtext": True, "mathtext.fontset": "custom", "mathtext.rm": "Segoe UI", "mathtext.it": "Segoe UI:italic", "svg.fonttype": "path"})
DASH = dict(color=SOFT, linewidth=1.1, dashes=(4, 2.7), zorder=1.5)
RING = dict(markeredgecolor="white", markeredgewidth=.8, linestyle="none")
WIDE = 6.7                                                                  # width of the text in inches


def load(study, name):
    return json.loads((ROOT/study/"results"/f"{name}.json").read_text(encoding="utf-8"))


def note(ax, text, xy, coords="data", **more):
    ax.annotate(text, xy, xycoords=coords, **{"color": SOFT, "fontsize": 7.5, **more})


def setting():
    """What is compared: a wave meets the barrier; behind it a horizon or a surface."""
    r = 2 + np.geomspace(1e-10, 40, 500)
    x, V = r + 2*np.log(r/2 - 1), (1 - 2/r)*(6/r**2 - 6/r**3)
    fig, axes = plt.subplots(2, 1, figsize=(WIDE, 2.95), sharex=True, layout="constrained")
    for ax, name in zip(axes, ("Black hole", "Object with a surface just outside the place of the horizon")):
        ax.fill_between(x, 0, V/V.max(), color="#e9eef5", linewidth=0)
        ax.plot(x, V/V.max(), color="#8fa3ba", linewidth=1.1)
        ax.set(xlim=(-47, 38), ylim=(0, 1.62), yticks=[])
        ax.grid(False)
        ax.spines["left"].set_visible(False)
        ax.set_title(name)

    def arrow(ax, a, b, y, color, **more):
        ax.annotate("", (b, y), (a, y), arrowprops=dict(arrowstyle="-|>,head_width=.18,head_length=.4", color=color, linewidth=1.5, shrinkA=0, shrinkB=0, **more))

    for ax in axes:
        arrow(ax, 34, 12, .92, BLUE)
        note(ax, "incoming wave", (23, 1.0), ha="center", color=INK)
        arrow(ax, 12, 34, .42, INK)
        note(ax, "ringdown", (23, .5), ha="center", color=INK)
        note(ax, "barrier\nnear r = 3M", (1.6, 1.08), ha="center")
    a, b = axes
    arrow(a, -7, -44, .55, BLUE)
    note(a, "falls through the horizon and never comes back", (-25, .64), ha="center", color=INK)
    b.plot([-40, -40], [0, 1.1], color=ORANGE, linewidth=3, solid_capstyle="butt")
    note(b, "surface", (-40, 1.17), ha="center", color=INK)
    arrow(b, -7, -39, .78, BLUE)
    arrow(b, -39, -7, .42, ORANGE)
    note(b, "reflected, absorbed in part, or stored as vibration", (-22.4, .87), ha="center", color=INK)
    note(b, "comes back: echo", (-22.4, .5), ha="center", color=INK)
    b.annotate("", (-40, .16), (1.6, .16), arrowprops=dict(arrowstyle="<->,head_width=.14,head_length=.3", color=SOFT, linewidth=.9, shrinkA=0, shrinkB=0))
    note(b, "depth: the echo is late by twice this distance", (-22.4, .19), ha="center")
    b.set_xlabel("distance in light travel time, x / M          (a distant observer is far to the right)")
    return fig


def moments():
    d = load("boundary-tests", "c_moments")
    rows = [(k.split("|")[0], v["B"], v["M0"], v["M1"] - (v["predicted_M1"] - v["slope"]), v["slope"]) for k, v in d.items() if k.endswith("|E0")]
    rows += [(f"STAR-{k}", v["B"], v["M0"], v["M1"] - (v["predicted_M1"] - v["slope"]), v["slope"]) for k, v in load("boundary-tests", "c_stars").items()]
    shape = {"GS": ("o", "gravastar"), "WH": ("s", "wormhole"), "STAR": ("D", "diffuse star"), "WALL": ("^", "reflecting wall")}
    fig, (a, b) = plt.subplots(1, 2, figsize=(WIDE, 2.75), layout="constrained")
    line = np.array([5e-3, 1e4])
    a.loglog(line, line, **DASH)
    note(a, "equal", (700, 230))
    for name, B, m0, m1, slope in rows:
        kind = name.split("-")[0]
        absorbs = abs(slope - 12.8) > 1e-9
        look = dict(marker=shape[kind][0], color=ORANGE if absorbs else BLUE, markersize=5.6, zorder=4 if kind == "WALL" else 3, **RING)
        a.loglog(abs(B), abs(m0), **look)
        b.semilogx(abs(B), m1, **look)
        if absorbs:
            b.plot(abs(B), slope, marker="_", color=INK, markersize=12, markeredgewidth=1)
    a.set(xlabel="|B| from the static equation", ylabel="|∫ΔΨ dt| / N", title="Integral: the static response")
    b.axhline(12.8, **DASH)
    note(b, "64/5: what only the horizon absorbs", (.012, 14.4), va="bottom")
    b.set(xlabel="|B| from the static equation", ylabel="first moment / N, tail removed", ylim=(-26, 21), title="First moment: the missing absorption")
    note(b, "partly absorbing walls\n(bars: prediction)", (.09, -10), color=INK, va="center")
    for kind, (marker, label) in shape.items():
        a.plot([], [], marker=marker, color=BLUE, label=label, markersize=5.6, **RING)
    a.plot([], [], marker="^", color=ORANGE, label="absorbing wall", markersize=5.6, **RING)
    a.legend(loc="upper left", handletextpad=.3)
    return fig


def imitation():
    d = load("boundary-tests", "a_demo")
    t, star = np.array(d["t"]) - d["peak"], np.array(d["star"])
    fig, ax = plt.subplots(3, 2, figsize=(WIDE, 4.1), sharex="row", sharey="row", height_ratios=(1, 2, 1.25), layout="constrained")
    for k, (title, hole, pulse, early) in enumerate((("Same pulse for both, hole fitted to the ringdown", d["hole_locked"], d["pulse_original"], d["locked"]["E_early"]),
                                                     ("Longer pulse with 1.8 times the energy for the hole", d["hole_new_pulse"], d["pulse_new"], d["direct_evolution_error"]["early"]))):
        a, b, c = ax[:, k]
        a.set_title(title)
        a.plot(d["pulse_t"], d["pulse_original"], color=BLUE)
        a.plot(d["pulse_t"], pulse, color=ORANGE, linewidth=1.2, **({} if k else {"dashes": (3, 2.5)}))
        a.set_xlabel("time of arrival at the place of the source, in M")
        for panel in (b, c):
            panel.axvspan(20, 80, color="#f1f1f1", linewidth=0, zorder=0)
        b.plot(t, star, color=BLUE, label="gravastar", linewidth=2)
        b.plot(t, hole, color=ORANGE, label="black hole", linewidth=1.1)
        c.plot(t, np.array(hole) - star, color=INK, linewidth=1.2)
        c.set(xlabel="time after the peak of the gravastar's signal, in M", xlim=(-35, 125))
        note(c, f"error before the ringdown: {100*early:.0f} %" if early > .01 else f"error before the ringdown: {100*early:.2f} %", (.98, .07), "axes fraction", ha="right", color=INK)
    ax[0, 0].set_ylabel("incident")
    ax[1, 0].set_ylabel("returned signal")
    ax[2, 0].set_ylabel("difference")
    ax[1, 0].legend(loc="lower right")
    note(ax[1, 1], "ringdown window", (50, .97), ("data", "axes fraction"), ha="center", va="top")
    ax[1, 0].set_xlim(-35, 125)
    return fig


def sphere():
    d = load("close-encounter", "sphere_same")
    u, top, q = np.array(d["u"]), max(np.abs(d["hole"])), d["B=-60"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(WIDE, 3.0), layout="constrained")
    a.plot(u, 100*np.array(q["sphere"])/top, color="#cdcdcd", linewidth=5, label=f"mirror at r = {q['r_B']:.2f}M")
    for obj, color, dash in zip(q["objects"], (BLUE, ORANGE, AQUA), ((None, None), (5, 2.5), (1.5, 1.8))):
        a.plot(u, 100*np.array(obj["wave"])/top, color=color, linewidth=1.2, dashes=dash, label=f"gravastar, radius {obj['edge']:.2f}M")
    a.set(xlim=(-30, 60), ylim=(-8, 9.5), xlabel="retarded time u / M", ylabel="change of the wave, % of the hole's peak", title="Three objects, one static response, one wave")
    a.legend(loc="upper right", labelspacing=.25)
    points = {}
    for rows, fresh in ((load("close-encounter", "sphere_scan"), False), (load("close-encounter", "sphere_withheld")["cases"], True)):
        for r in rows.values():
            if r["delta"] is None:
                continue
            kind = "soft" if r["B"] > 0 else "near" if r["r_B"] < 2.05 else "stiff"
            points.setdefault((kind, fresh), []).extend((100*c["estimated difference"], 100*c["difference"]) for c in r["orbits"].values())
    for (kind, fresh), p in points.items():
        color = {"stiff": BLUE, "soft": ORANGE, "near": AQUA}[kind]
        look = dict(markerfacecolor=color, markeredgecolor="white", markeredgewidth=.5, markersize=4.6) if fresh else dict(markerfacecolor="none", markeredgecolor=color, markeredgewidth=.8, markersize=3.2)
        b.plot(*np.array(p).T, marker="o", linestyle="none", **look)
    x = np.array([1e-3, 1e3])
    b.plot(x, x, **DASH)
    b.plot([5, 5], [.2, 500], **DASH)
    note(b, "law used\nup to here", (5, .21), xytext=(4, 0), textcoords="offset points", va="bottom")
    b.set(xscale="log", yscale="log", xlim=(3e-3, 500), ylim=(3e-3, 500), xlabel="expected difference from static numbers, % of the change", ylabel="difference between object and mirror, %", title="How well the mirror replaces the object")
    for text, color in (("stiff, B < 0", BLUE), ("yielding, B > 0", ORANGE), ("mirror next to the horizon", AQUA)):
        b.plot([], [], marker="o", markersize=4.6, color=color, label=text, **RING)
    b.legend(loc="upper left", handletextpad=.1, labelspacing=.25)
    note(b, "filled: predicted in advance", (.98, .03), "axes fraction", ha="right", color=INK)
    return fig


def twins():
    w, top = load("interior-response", "in_time")["waves"], None
    u, top = np.array(w["u"]), w["peak"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(WIDE, 2.75), layout="constrained", width_ratios=(1.25, 1))
    a.plot(u, 100*np.array(w["star"])/top, color=BLUE, linewidth=2, label="neutron star, radius 5.66M")
    a.plot(u, 100*np.array(w["gravastar"])/top, color=ORANGE, linewidth=1.1, dashes=(4, 2), label="gravastar, radius 4.08M")
    a.set(xlim=(-60, 400), ylim=(-13, 19), xlabel="retarded time u / M", ylabel="change of the wave, % of the hole's peak", title="Quadrupole waves: nearly the same")
    a.legend(loc="upper right", ncols=1, labelspacing=.25)
    h = load("interior-response", "radii")["higher"]
    b.axhline(1, **DASH)
    for k, color, m, text, at in (("gravastar", ORANGE, "D", "gravastar", (3.2, 1.10)), ("star", BLUE, "o", "neutron star", (4.4, .835))):
        b.plot(h["l"], np.array(h["radii"][k])/h["R"][k], color=color, linewidth=1.2)
        b.plot(h["l"], np.array(h["radii"][k])/h["R"][k], m, ms=4.8, color=color, **RING)
        note(b, text, at, color=INK)
    note(b, "true radius", (1.8, 1.0), xytext=(0, -9), textcoords="offset points")
    b.set(xlabel="multipole l", ylabel="effective radius / true radius", xticks=h["l"], ylim=(.8, 1.22), xlim=(1.6, 10.4), title="Effective radii: opposite order")
    return fig


def hidden():
    d = [r for r in load("hidden-structure", "scale") if r["pair"] == "heavy"]
    f = np.linspace(0, 2700, 6401)
    fig, (a, b) = plt.subplots(1, 2, figsize=(WIDE, 2.95), layout="constrained")
    for r, color, what in zip(d, (BLUE, ORANGE), ("smooth: {:.0f} Hz", "jump: {:.0f}, {:.0f} Hz")):
        share, hertz = np.array(r["share"]), [x for x, s in zip(r["hertz"], r["share"]) if s > .02]
        share = share[share > .02]/share[share > .02].sum()
        y = sum(q/(1 - (f/x)**2) for q, x in zip(share, hertz))
        y[np.abs(y) > 14] = np.nan
        a.plot(f, y, color=color, label=what.format(*hertz))
        for x in hertz:
            a.axvline(x, color=color, linewidth=.7, dashes=(1.5, 2.5))
    a.axhline(0, color="#bdbdbd", linewidth=.7)
    note(a, "same static tide", (30, 1.7), color=INK)
    a.set(xlabel="frequency of the tide in Hz", ylabel="tidal response / static value", ylim=(-9, 9), xlim=(0, 2700), title="Equal slow tides, different lines")
    a.legend(loc="upper left", labelspacing=.25)
    data = load("hidden-structure", "bounds_reach")
    size = lambda r, i: np.array([100*max(abs(v - 1) for v in c["B_over_star"][i]) for c in r["cores"]])            # noqa: E731
    x = np.array([c["r_over_R"] for c in data[0]["cores"]])
    for i, color in enumerate((BLUE, ORANGE, AQUA)):
        every = np.array([size(r, i) for r in data])
        b.fill_between(x, every.min(0), every.max(0), color=color, alpha=.18, linewidth=0)
        b.plot(x, every[0], color=color, linewidth=1.6)
        note(b, f"l = {i + 2}", ((.30, 1.9), (.40, .75), (.515, .22))[i], color=INK, ha=("right", "right", "left")[i])
    mass = {c["r_over_R"]: 100*c["m_over_M"] for c in data[0]["cores"]}
    ticks = (.1, .2, .3, .4, .5, .6, .7, .8)
    b.set_xticks(ticks, [f"{t}\n{mass[t]:.0f} %" if mass[t] >= 1 else f"{t}\n{mass[t]:.1f} %" for t in ticks])
    b.set(yscale="log", xlim=(.1, .8), ylim=(1e-3, 100), xlabel="inner radius / radius of the star; mass inside", ylabel="largest change of the static tide, %", title="What a new arrangement of the inner matter does")
    b.set_yticks((1e-3, 1e-2, .1, 1, 10, 100), ("0.001", "0.01", "0.1", "1", "10", "100"))
    return fig


def lines():
    P = [r for r in load("conversion-rate", "ringing_paths") if r["name"] == "crust"]
    fig, a = plt.subplots(figsize=(3.35, 2.75), layout="constrained")
    for r, color in zip(P, (BLUE, ORANGE)):
        f, g = np.array(r["frequency"])*r["hertz"], np.array(r["damping"])/np.array(r["frequency"])
        a.semilogy(f, g, color=color)
        a.plot(f[0], g[0], "o", ms=6, color=color, **RING, zorder=5)
        for wt in (100, 10, 1, .1):
            at = [float(np.interp(-np.log(wt), -np.log(r["wt"]), q)) for q in (f, np.log(g))]
            if at[0] < 3300:
                a.plot(at[0], np.exp(at[1]), "o", ms=3.6, color=color, **RING, zorder=5)
                note(a, f"{wt:g}", (at[0], np.exp(at[1])), xytext=(4, -2.5), textcoords="offset points", fontsize=7)
        note(a, "slow", (f[0], g[0]), xytext=(-5, -3) if color == BLUE else (5, -3), textcoords="offset points", ha="right" if color == BLUE else "left", color=INK)
    z = P[0]["rapid"][int(np.argmax(P[0]["rapid_shares"]))]
    a.plot(z[0]*P[0]["hertz"], -z[1]/z[0], "o", ms=6, color=INK, **RING, zorder=5)
    note(a, "fast", (z[0]*P[0]["hertz"], -z[1]/z[0]), xytext=(5, -3), textcoords="offset points", ha="left", color=INK)
    a.set(xlabel="frequency in Hz", ylabel="damping rate / frequency", xlim=(1850, 3300), ylim=(8e-5, 2))
    return fig


def heat():
    fig, (a, b) = plt.subplots(1, 2, figsize=(WIDE, 2.95), layout="constrained", width_ratios=(1.12, 1))
    w, hole, hard, soft, _ = np.array(load("horizon-tests", "heating_stairs")["rows"]).T
    for y, color, name in ((hard, BLUE, "surface that reflects like a wall"), (soft, ORANGE, "soft surface (opposite sign)"), (hole, INK, "black hole")):
        a.plot(w, y, color=color, linewidth=1.2 if y is hole else 1.3, label=name)
    a.legend(loc="upper left", labelspacing=.25)
    a.set(xlabel="frequency of the wave, ωM", ylabel="energy taken so far, in units of M q²", xlim=(w[0], w[-1]), ylim=(0, None), title="Energy taken from an inspiral")
    for q, color, name in ((3e-5, BLUE, "3·10$^{-5}$"), (1e-5, ORANGE, "10$^{-5}$"), (3e-6, AQUA, "3·10$^{-6}$")):
        r = [x for x in load("horizon-tests", "inspiral_depth") if x["q"] == q]
        b.plot([x["l = m = 2 lines passed"] for x in r], [x["fitted heating"] for x in r], "o", ms=4.2, color=color, label=f"mass ratio {name}", **RING)
    b.axhline(1, color=INK, linewidth=1)
    b.axhline(0, **DASH)
    note(b, "black hole", (12.8, 1), xytext=(0, 3), textcoords="offset points", ha="right", color=INK)
    note(b, "no heating", (12.8, 0), xytext=(0, -9), textcoords="offset points", ha="right")
    b.set(xlabel="lines passed during the inspiral", ylabel="fitted heating / heating of a hole", xlim=(-.4, 13), title="What a fit finds, 144 mirrors")
    b.legend(loc="lower right", handletextpad=.1, labelspacing=.25)
    return fig


def tide():
    fig, (a, b) = plt.subplots(1, 2, figsize=(WIDE, 2.7), layout="constrained")
    s = load("horizon-tests", "tides_switch")
    t, k = np.array(s["rows"]).T
    a.plot(t, k*1e3, color=BLUE, linewidth=1.3)
    a.axhline(s["static k"]*1e3, color=ORANGE, linewidth=1.3)
    note(a, "static tide", (60, s["static k"]*1e3), xytext=(0, -10), textcoords="offset points", color=INK)
    a.set(xlabel="time in M", ylabel="response to the tide, 1000 k", xlim=(0, 5400), title="A tide is switched on around a mirror")
    x = np.linspace(.02, 2.95, 400)
    b.plot(x, -x/np.tan(x), color=INK, linewidth=1.1)
    note(b, "$-ωL$ cot $ωL$", (2.6, 4.5), xytext=(-5, 0), textcoords="offset points", ha="right", color=INK)
    for name, color, size, text in (("mirror", BLUE, 8, "mirror"), ("gravastar", AQUA, 5.4, "gravastar"), ("wormhole", ORANGE, 3.2, "wormhole")):
        r = [q for q in load("horizon-tests", "tides_range") if q["object"] == name and q["w L"] < 3]
        b.plot([q["w L"] for q in r], [(q["k"][0] if isinstance(q["k"], list) else complex(q["k"]).real)/abs(q["k static"]) for q in r], "o", ms=size, color=color, label=text, **RING)
    b.axhline(-1, **DASH)
    note(b, "constant, as used in forecasts", (2.95, -1), xytext=(0, -9), textcoords="offset points", ha="right")
    b.axhline(0, color="#bdbdbd", linewidth=.7, zorder=1)
    b.set(xlabel="ωL    (2L: delay of the first echo)", ylabel="tidal response / |static value|", xlim=(0, 3), ylim=(-1.7, 6), title="The response changes sign with frequency")
    b.legend(loc="upper left", handletextpad=.1, labelspacing=.25)
    return fig


def caught():
    fig, a = plt.subplots(figsize=(3.35, 2.6), layout="constrained")
    rows = [r for r in load("horizon-tests", "inspiral_caught") if r["a"] == .7 and r["eps"] == 1e-10]
    t, w = np.array(rows[0]["path, hole"]).T
    for (q, k), color, wide, name in (((1e-4, .997), ORANGE, 4.2, "0.3 % lost, mass ratio 10$^{-4}$"), ((1e-6, .98), AQUA, 2.6, "2 % lost, mass ratio 10$^{-6}$"), ((1e-6, .997), BLUE, 1.6, "0.3 % lost, mass ratio 10$^{-6}$")):
        r = next(r for r in rows if r["q"] == q and r["|K|"] == k)
        a.plot(*np.array(r["path"]).T, color=color, linewidth=wide, label=name)
        assert r["caught"] == (color == BLUE)
    a.plot(t, w, color=INK, linewidth=.8, label="black hole")
    a.legend(loc="upper left", labelspacing=.25)
    note(a, "caught", (1.35, .1307), xytext=(0, 4), textcoords="offset points", color=INK, ha="center")
    a.set(xlabel="time / duration of the inspiral into the hole", ylabel="frequency of the wave, ωM", xlim=(0, 1.6), ylim=(.08, .31))
    return fig


FIGURES = {f.__name__: f for f in (setting, moments, imitation, sphere, twins, hidden, lines, heat, caught, tide)}

if __name__ == "__main__":
    out = pathlib.Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    for name in sys.argv[2:] or FIGURES:
        figure = FIGURES[name]()
        figure.savefig(out/f"{name}.svg", facecolor="white")
        figure.savefig(out/f"{name}.png", facecolor="white", dpi=200)       # only for looking at it
        plt.close(figure)
        print("drew", name)
