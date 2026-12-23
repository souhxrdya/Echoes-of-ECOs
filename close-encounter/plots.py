"""The figures, from the stored results only.  python plots.py [NAME ...]"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                             # noqa: E402
import numpy as np                                                          # noqa: E402

HERE = Path(__file__).parent
BLUE, ORANGE, AQUA, INK, SOFT, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Segoe UI", "Arial", "DejaVu Sans"], "font.size": 9.5, "axes.edgecolor": "#bdbdbd",
                     "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "text.color": INK, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": .8, "axes.axisbelow": True,
                     "lines.linewidth": 2, "lines.solid_capstyle": "round", "legend.frameon": False, "axes.titlesize": 10.5, "axes.titlelocation": "left",
                     "xtick.minor.size": 0, "ytick.minor.size": 0, "axes.formatter.use_mathtext": True})
DASH = dict(color=SOFT, linewidth=1.5, dashes=(4, 2.7), zorder=1.5)
RING = dict(markeredgecolor="white", markeredgewidth=1.2, linestyle="none")


def load(name):
    return json.loads((HERE/"results"/f"{name}.json").read_text(encoding="utf-8"))


def note(ax, text, xy, coords="axes fraction", **more):
    ax.annotate(text, xy, xycoords=coords, **{"color": SOFT, "fontsize": 8.5, **more})


def finish(fig, name):
    path = HERE/"figures"/f"{name}.png"
    path.parent.mkdir(exist_ok=True)
    fig.savefig(path, dpi=170, facecolor="white")
    plt.close(fig)
    print("wrote", path.relative_to(HERE))


def waveforms():
    """The wave of the hole and what six objects add to it."""
    d = load("waveforms")
    u, top = np.array(d["u"]), max(np.abs(d["hole"]))
    fig = plt.figure(figsize=(11, 7), layout="constrained")
    grid = fig.add_gridspec(3, 3)
    first = fig.add_subplot(grid[0, :])
    first.plot(u, np.array(d["hole"])/top, color=INK)
    first.set_title(f"Black hole: wave of a body on a parabolic orbit with periastron {d['periastron']:g}M (l = m = 2)")
    first.set_ylabel("$\\Psi$ / peak")
    titles = {"gravastar 0.30": "Gravastar 0.30: wide resonance of the shell", "gravastar 0.40": "Gravastar 0.40: the shell rings on",
              "gravastar 0.4273": "Gravastar 0.4273: the shell rings on", "sphere r=2.5": "Reflecting sphere at 2.5M: changed reflection",
              "surface +1/2": "Near-horizon surface, reflection +1/2: echoes", "surface -1/2": "Near-horizon surface, reflection \N{MINUS SIGN}1/2: echoes"}
    for i, (name, title) in enumerate(titles.items()):
        ax = fig.add_subplot(grid[1 + i//3, i % 3], sharex=first)
        y = 100*np.array(d["objects"][name])/top
        ax.plot(u, y, color=BLUE, linewidth=1.5)
        ax.set_title(title, fontsize=9.5)
        ax.set_ylim(-1.15*max(abs(y)), 1.15*max(abs(y)))
        if i % 3 == 0:
            ax.set_ylabel("R / peak of the hole, per cent")
        if i > 2:
            ax.set_xlabel("retarded time u/M")
    first.set_xlim(-60, 250)
    finish(fig, "waveforms")


COLOR = {"gravastar 0.30": BLUE, "gravastar 0.40": BLUE, "gravastar 0.4273": BLUE, "sphere r=2.5": AQUA, "surface +1/2": ORANGE, "surface -1/2": ORANGE}


def size():
    """Size of the change against periastron: the six objects, and spheres of several radii for all objects without absorption that do not yield."""
    d, spheres = load("encounters")["encounters"], load("sphere_sizes")
    keys = [k for k in d if k.endswith("|0")]
    x = np.array([float(k.split("|")[0]) for k in keys])
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 4.8), layout="constrained", sharey=True)
    end = {}
    for name, color in COLOR.items():
        style = dict(color=color, marker="o", markersize=5, markeredgecolor="white", markeredgewidth=.8)
        if name == "surface -1/2":
            style.update(dashes=(4, 2))
        y = [d[k]["objects"][name]["energy"]["R/Psi"] for k in keys]
        a.plot(x, y, **style)
        end[name] = y[-1]
    mirror = [d[k]["surface at the horizon"]["|R|=1, all echoes"] for k in keys]
    a.plot(x, mirror, color=ORANGE, linewidth=1.5, linestyle=":")
    note(a, "perfect mirror at the\nhorizon, all echoes", (12, mirror[-1]), "data", xytext=(8, 0), textcoords="offset points", va="center", color=INK)
    a.set(yscale="log", ylim=(5e-6, 1.5), ylabel="R/$\\Psi$ (root of the energy ratio)")
    a.set_title("Six objects")
    for name, text, dy in (("gravastar 0.4273", "gravastar 0.4273", 0), ("sphere r=2.5", "sphere r = 2.5M", 3), ("gravastar 0.30", "gravastar 0.30", 0),
                           ("gravastar 0.40", "gravastar 0.40", -2), ("surface +1/2", "surfaces near the\nhorizon, +1/2 and\n\N{MINUS SIGN}1/2 (dashed)", 0)):
        note(a, text, (12, end[name]), "data", xytext=(8, dy), textcoords="offset points", va="center", color=INK)
    for (r, q), color in zip(spheres.items(), ("#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#104281")):
        t = [(float(k), v) for k, v in q["R/Psi"].items() if float(k) <= 12]
        b.plot(*np.array(t).T, color=color)
        note(b, f"$r_B$ = {r}M", t[-1], "data", xytext=(8, 0), textcoords="offset points", va="center", color=INK)
    b.set_title("Any object to which the law of the equivalent sphere applies, polar waves")
    for ax in (a, b):
        ax.plot([3.7, 12.1], [.01, .01], **DASH)
        ax.set(xlim=(3.7, 14.9), xticks=range(4, 13, 2), xlabel="periastron of the parabolic orbit, r$_p$/M")
    note(a, "1 per cent", (3.8, .01), "data", va="top", xytext=(0, -4), textcoords="offset points")
    finish(fig, "size")


def sphere():
    """Waves of three objects with one static response, and the difference between object and sphere against its estimate."""
    d = load("sphere_same")
    u, top, q = np.array(d["u"]), max(np.abs(d["hole"])), d["B=-60"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 4.8), layout="constrained")
    a.plot(u, 100*np.array(q["sphere"])/top, color="#c9c9c9", linewidth=7, label=f"reflecting sphere, r = {q['r_B']:.2f}M")
    for obj, color, dash in zip(q["objects"], (BLUE, ORANGE, AQUA), ((None, None), (5, 2.5), (1.5, 1.8))):
        a.plot(u, 100*np.array(obj["wave"])/top, color=color, linewidth=1.6, dashes=dash, label=f"gravastar, edge at {obj['edge']:.2f}M")
    a.set(xlim=(-30, 60), xlabel="retarded time u/M", ylabel="R / peak of the hole, per cent")
    a.set_title(f"Three objects with B = \N{MINUS SIGN}60, periastron {d['periastron']:g}M")
    a.legend(loc="upper right", fontsize=8.5)
    new, old, kinds = load("sphere_withheld")["cases"], load("sphere_scan"), {}
    for rows, fresh in ((old, False), (new, True)):
        for q in rows.values():
            if q["delta"] is None:
                continue
            kind = "soft" if q["B"] > 0 else "near" if q["r_B"] < 2.05 else "stiff"
            kinds.setdefault((kind, fresh), []).extend((c["estimated difference"], c["difference"]) for c in q["orbits"].values())
    for (kind, fresh), points in kinds.items():
        color = {"stiff": BLUE, "soft": ORANGE, "near": AQUA}[kind]
        look = dict(markerfacecolor=color, markeredgecolor="white", markeredgewidth=.7, markersize=6.5) if fresh else dict(markerfacecolor="none", markeredgecolor=color, markeredgewidth=1.1, markersize=4.5)
        b.plot(*np.array(points).T, marker="o", linestyle="none", **look)
    x = np.array([1e-5, 10.])
    b.plot(x, x, **DASH)
    b.plot([.05, .05], [2e-3, 5], **DASH)
    note(b, "predictions\nup to here", (.05, 2.2e-3), "data", xytext=(5, 0), textcoords="offset points", va="bottom")
    b.set(xscale="log", yscale="log", xlim=(3e-5, 5), ylim=(3e-5, 5), xlabel="estimate from static norms, |$\\delta$| $\\Omega_2$", ylabel="difference between object and sphere, relative to R")
    b.set_title("How well the sphere replaces the object")
    for text, color in (("B < 0", BLUE), ("B > 0", ORANGE), ("B < 0, sphere within 0.05M of the horizon", AQUA)):
        b.plot([], [], marker="o", markersize=6.5, color=color, label=text, **RING)
    b.legend(loc="lower right", fontsize=8.5, handletextpad=.1)
    note(b, "filled: new objects and orbits, computed\nafter the estimates were committed;\nrings: cases used to find the law", (.03, .97), va="top")
    finish(fig, "sphere")


def shell():
    """Where the shell of a gravastar is stable for l = 2, with the two lines published in 2009."""
    sys.path.insert(0, str(HERE))
    from checks import EXTRAPOLATED, VANISHING
    d = load("checks")["shell"]["lines"]
    c, low, high = (np.array(d[k]) for k in ("compactness", "lowest", "highest"))
    fig, ax = plt.subplots(figsize=(7.4, 5), layout="constrained")
    ax.fill_betweenx(c, 0, np.minimum(low, 3), color="#efefef", linewidth=0)
    ax.fill_betweenx(c, np.minimum(high, 3), 3, color="#efefef", linewidth=0)
    ax.plot(low, c, color=BLUE)
    ax.plot(high, c, color=ORANGE)
    ax.plot(d["v^2"], d["without radiation"], color=AQUA)
    ax.plot(*np.array(VANISHING).T, marker="o", color=BLUE, markersize=7, **RING)
    ax.plot(*np.array(EXTRAPOLATED).T, marker="s", color=AQUA, markersize=7, **RING)
    ax.set(xlim=(0, 3), ylim=(.02, .5), xlabel="$v^2$ = d(pressure)/d(density) of the shell", ylabel="compactness M/R")
    ax.set_title("Thin-shell gravastar, l = 2: growing modes in the grey regions")
    note(ax, "one growing mode", (.12, .45), "data", color=INK)
    note(ax, "one growing mode", (2.1, .1), "data", color=INK)
    note(ax, "stable for l = 2", (1.02, .32), "data", color=INK)
    note(ax, "lower edge: the static fields\novercome the spring of the shell", (.30, .335), "data", va="top", xytext=(6, -6), textcoords="offset points", fontsize=8)
    note(ax, "upper edge:\nthe spring changes sign", (1.93, .205), "data", va="top", xytext=(8, -4), textcoords="offset points", fontsize=8)
    note(ax, "vibration without radiation", (2.42, .372), "data", rotation=17, ha="center", va="bottom", fontsize=8)
    note(ax, "symbols: the two lines of Pani et al. (2009);\nsquares were read there as the onset of an instability", (.99, .02), ha="right", va="bottom", fontsize=8)
    finish(fig, "shell")


def evidence():
    """All numbers of the withheld cases and the complete transforms."""
    predictions = load("predictions")
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.6), layout="constrained")
    points = {"agreement": [], "inconclusive": [], "disagreement": []}
    f = np.array([.02, .05, .1, .15, .2, .25, .3, .4])
    for parity, color, shift in (("axial", BLUE, .985), ("polar", ORANGE, 1.015)):
        rows = load(f"withheld_{parity}")
        for key, row in rows.items():
            for name, z in row["numbers"].items():
                t = predictions[key]["target"][name]
                for c in (0, 1) if not key.endswith("|0") else (0,):        # m = 0: the imaginary parts vanish by symmetry
                    points[z["verdict"][c]].append((z["uncertainty"][c]/t, max(abs(z["measured"][c] - predictions[key]["numbers"][name][c])/t, 1e-7)))
        y = np.array([row["transform error"] for row in rows.values()])
        for line in y:
            b.plot(f*shift, line, marker="o", color=color, markersize=5, alpha=.9, **{**RING, "markeredgewidth": .6})
        b.plot(.3, 3e-8 if parity == "axial" else 1.7e-8, marker="o", color=color, markersize=6, **RING)
        note(b, parity, (.3, 3e-8 if parity == "axial" else 1.7e-8), "data", xytext=(7, 0), textcoords="offset points", va="center", color=INK)
    for verdict, color, marker, s in (("agreement", BLUE, "o", 5), ("inconclusive", SOFT, "o", 5), ("disagreement", ORANGE, "D", 8)):
        a.plot(*np.array(points[verdict]).T, marker=marker, color=color, markersize=s, **{**RING, "markeredgewidth": .6})
    x = np.array([1e-7, 1e4])
    a.plot(x, 3*x, **DASH)
    a.axvline(1, **DASH)
    a.set(xscale="log", yscale="log", xlim=(3e-6, 3e2), ylim=(5e-8, 3e2), xlabel="uncertainty / precision target", ylabel="|measured \N{MINUS SIGN} predicted| / precision target")
    count = {k: len(v) for k, v in points.items()}
    a.set_title(f"{sum(count.values())} numbers predicted from static solutions")
    note(a, f"agreement ({count['agreement']})", (3e-3, 6e-6), "data", color=INK)
    note(a, f"inconclusive ({count['inconclusive']})", (1.6, 1e-3), "data", color=INK)
    note(a, f"disagreement ({count['disagreement']})", (points["disagreement"][0][0], points["disagreement"][0][1]), "data", xytext=(-10, 12), textcoords="offset points", ha="right", color=INK)
    note(a, "3 uncertainties", (6e-2, 6e-1), "data", rotation=36, va="center", ha="center", fontsize=8)
    b.set(yscale="log", xlabel="frequency M$\\omega$", ylabel="|time domain \N{MINUS SIGN} frequency domain| / largest")
    b.set_title("Complete transforms of the withheld waves R")
    finish(fig, "evidence")


if __name__ == "__main__":
    for name in sys.argv[1:] or ("waveforms", "size", "sphere", "shell", "evidence"):
        globals()[name]()
