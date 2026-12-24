"""The figures, from the stored results only.  python plots.py [NAME ...]"""
import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                             # noqa: E402
import numpy as np                                                          # noqa: E402

from store import HERE, load                                                # noqa: E402

BLUE, ORANGE, AQUA, INK, SOFT, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Segoe UI", "Arial", "DejaVu Sans"], "font.size": 9.5, "axes.edgecolor": "#bdbdbd",
                     "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "text.color": INK, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": .8, "axes.axisbelow": True,
                     "lines.linewidth": 2, "lines.solid_capstyle": "round", "legend.frameon": False, "axes.titlesize": 10.5, "axes.titlelocation": "left",
                     "xtick.minor.size": 0, "ytick.minor.size": 0, "axes.formatter.use_mathtext": True})
DASH = dict(color=SOFT, linewidth=1.5, dashes=(4, 2.7), zorder=1.5)
RING = dict(markeredgecolor="white", markeredgewidth=1.1, linestyle="none")
MS = 1.4*4.92549095e-3                                                       # one unit of time in milliseconds for 1.4 solar masses


def note(ax, text, xy, coords="data", **more):
    ax.annotate(text, xy, xycoords=coords, **{"color": SOFT, "fontsize": 8.5, **more})


def finish(fig, name):
    path = HERE/"figures"/f"{name}.png"
    path.parent.mkdir(exist_ok=True)
    fig.savefig(path, dpi=170, facecolor="white")
    plt.close(fig)
    print("wrote", path.relative_to(HERE))


def pairs():
    """Densities and effective radii of the three pairs."""
    d = load("scale")
    fig, axes = plt.subplots(3, 2, figsize=(11, 10.6), layout="constrained")
    text = {"polytrope": ("polytrope n = 1 and a star of two phases with $c_s$ = 1", "polytrope", "two phases", (4.6, 2.5), (1.2, 1.6)),
            "crust": ("a neutron star without and a hybrid star with a density jump", "smooth", "hybrid", (3.1, 21.2), (1.2, 17.4)),
            "heavy": ("the same with matter that carries two solar masses", "smooth", "hybrid", (4.6, 12.), (1.2, 10.4))}
    for (a, b), (pair, (title, one, other, at, below)) in zip(axes, text.items()):
        two = [r for r in d if r["pair"] == pair]
        for r, color, ls in zip(two, (BLUE, ORANGE), ("-", (0, (4, 1.6)))):
            a.plot(r["profile"]["km"], np.array(r["profile"]["density"])/1e14, color=color)
            b.plot(np.arange(2, 13), r["R_km"], "o", ms=5, color=color, **RING)
            b.plot(np.arange(2, 13), r["R_km"], color=color, ls=ls, linewidth=1.4)
            b.axhline(r["km"], color=color, linewidth=1, dashes=(1.5, 2.5))
        lam = two[0]["Lambda"]
        a.set(ylabel="energy density in 10$^{14}$ g/cm³", xlim=(0, None), ylim=(0, None), title=f"{two[0]['mass']:.1f} M$_\\odot$: {title}")
        b.set(ylabel="effective radius $R_ℓ$ in km", xlim=(1.6, 12.4), xticks=range(2, 13, 2), title="Λ$_2$ = {}, Λ$_3$ = {}, Λ$_4$ = {} for both".format(*(f"{x:.2f}" if x < 1e4 else f"{x:.0f}" for x in lam)))
        note(a, one, at, color=INK)
        note(a, other, below, color=INK)
        low, high = b.get_ylim()
        for r, name in zip(two, (one, other)):
            upper = r["km"] == max(q["km"] for q in two)
            note(b, f"radius of the {name} star" if name != "polytrope" and name != "two phases" else "radius of the polytrope" if name == "polytrope" else "radius of the star of two phases",
                 (1.75, r["km"] + (.01 if upper else -.01)*(high - low)), ha="left", va="bottom" if upper else "top")
        b.set_ylim(low, high + .06*(high - low))
        note(b, "equal for ℓ = 2, 3, 4", (4.35, two[0]["R_km"][2] - .02*(high - low)), va="top")
    axes[2, 0].set(xlabel="radius in km")
    axes[2, 1].set(xlabel="multipole ℓ")
    finish(fig, "pairs")


def sees():
    """Excess mass inside both stars of the first pair, and what three multipoles see of it."""
    two = [r for r in load("bounds_slopes")["inside"] if r["pair"] == "polytrope"]
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.3), layout="constrained", sharey=True)
    for i, ax in enumerate(axes):
        for r, color in zip(two, (BLUE, ORANGE)):
            ax.plot(r["r"], r["excess"], color=color, linewidth=1.1, dashes=(2.2, 1.8))
            ax.plot(r["r"], r["seen"][i], color=color, linewidth=2.4)
        ax.plot(two[0]["r"][-1], two[0]["seen"][i][-1], "o", ms=8, color=INK, **RING, zorder=5, clip_on=False)
        ax.set(xlim=(2, 10), ylim=(0, 1.02), xlabel="radius r/M", title=f"ℓ = {i + 2}")
    axes[0].set_ylabel("mass over the total mass")
    note(axes[0], "dashed: excess mass, by how much the\ndensity inside r exceeds that at r", (2.15, .93), color=INK, va="top")
    note(axes[0], "solid: what the multipole\nsees of it", (2.15, .76), color=INK, va="top")
    note(axes[0], "star with a jump", (5.35, .49), color=INK, ha="right")
    note(axes[0], "polytrope", (8.45, .745), color=INK, ha="right")
    note(axes[1], "both curves meet outside the stars:\nthe static response is the same", (2.15, .93), color=INK, va="top")
    note(axes[2], "the higher the multipole, the closer\nit follows", (2.15, .93), color=INK, va="top")
    fig.suptitle("Two different interiors that three multipoles cannot tell apart", x=.008, ha="left", fontsize=11.5)
    finish(fig, "sees")


def reach():
    """Greatest change of three static responses if the matter inside a radius is arranged in another way."""
    data = load("bounds_reach")
    size = lambda r, i: np.array([100*max(abs(b - 1) for b in c["B_over_star"][i]) for c in r["cores"]])                                               # noqa: E731
    x = np.array([c["r_over_R"] for c in data[0]["cores"]])
    fig, ax = plt.subplots(figsize=(7.4, 4.6), layout="constrained")
    for i, color in enumerate((BLUE, ORANGE, AQUA)):
        every = np.array([size(r, i) for r in data])
        ax.fill_between(x, every.min(0), every.max(0), color=color, alpha=.18, linewidth=0)
        ax.plot(x, every[0], color=color, linewidth=2.2)
        note(ax, f"ℓ = {i + 2}", ((.31, 1.75), (.41, .19), (.51, .15))[i], color=INK, ha=("right", "left", "left")[i])
    mass = {c["r_over_R"]: 100*c["m_over_M"] for c in data[0]["cores"]}
    ticks = (.1, .2, .3, .4, .5, .6, .7, .8)
    ax.set_xticks(ticks, [f"{t}\n{mass[t]:.0f} %" if mass[t] >= 1 else f"{t}\n{mass[t]:.1f} %" for t in ticks])
    ax.set_yscale("log")
    ax.set(xlim=(.1, .8), ylim=(1e-3, 100), xlabel="radius r over that of the star, and part of the mass inside r", ylabel="greatest change of Λ$_ℓ$ in per cent")
    ax.set_yticks((1e-3, 1e-2, .1, 1, 10, 100), ("0.001", "0.01", "0.1", "1", "10", "100"))
    note(ax, "line: SLy, 1.4 solar masses\nshaded: five kinds of matter", (.79, 2.2e-3), color=INK, ha="right")
    ax.set_title("How deep a static tide can see: the matter inside r is arranged in any other way,\nits mass and everything outside r stay as they are", loc="left", fontsize=10.5)
    finish(fig, "reach")


def inwards():
    """The outer fields of a nuclear star followed inwards as if there were no matter: least radius, and least response of the next multipole."""
    d = load("bounds_inwards")
    x = np.array(d["x"])
    fig, ax = plt.subplots(figsize=(8.2, 5.), layout="constrained")
    ax.axvspan(1, 1.1, color="#f3f3f3", linewidth=0, zorder=0)
    for i, color in enumerate((BLUE, ORANGE, AQUA)):
        ax.plot(x, d["fields"][i], color=color, linewidth=2.3)
        ax.plot(d["true_x"], d["true"][i], color=color, linewidth=1.3, dashes=(3, 2))
        note(ax, f"ℓ = {i + 2}", (1.093, d["fields"][i][int(np.argmin(np.abs(x - 1.093)))] - .028), color=INK, ha="right", va="top")
    for r, at in zip(d["meet"], (d["at"][0][0], d["at"][1][1])):
        ax.plot([r, r], [-.3, at], color=SOFT, linewidth=1, dashes=(2, 2), zorder=1.5)
        ax.plot(r, at, "o", ms=8, color=INK, **RING, zorder=5)
    ax.axvline(1, color=SOFT, linewidth=1)
    note(ax, f"least radius: {d['meet'][0]:.3f} R from Λ$_2$ and Λ$_3$,\n{d['meet'][1]:.3f} R from Λ$_3$ and Λ$_4$", (d["meet"][1] + .005, -.27), color=INK)
    note(ax, "where ℓ = 2 and ℓ = 3 meet, ℓ = 4 lies\nbelow them: this sets a least Λ$_4$", (.908, .02), color=INK)
    ax.plot([d["meet"][0] + .002, .905], [d["at"][0][2], .06], color=SOFT, linewidth=.9)
    ax.axhline(0, color=SOFT, linewidth=1, zorder=1.4)
    for A, color in zip(d["outer"], (BLUE, ORANGE, AQUA)):
        ax.plot(A, 0, "o", ms=7, color=color, **RING, zorder=5)
    note(ax, "radii A$_2$ < A$_3$ < A$_4$ from one\nmultipole each: μ$_ℓ$ = 0", (.753, .02), color=INK)
    note(ax, "dashed: true fields in the star", (.79, .68), color=INK)
    note(ax, "solid: outer fields, followed inwards\nas if there were no matter", (1.006, -.1), color=INK)
    note(ax, "outside", (1.006, 1.0))
    note(ax, "star", (.994, 1.0), ha="right")
    ax.set(xlim=(.75, 1.1), ylim=(-.3, 1.05), xlabel="radius over that of the star", ylabel="slope of the field, μ$_ℓ$ = (d ln f$_ℓ$/ds - ℓ + 1)/3")
    ax.set_title("What the outer field alone says about the radius and the next multipole (SLy, 1.4 solar masses)", loc="left", fontsize=10.5)
    finish(fig, "inwards")


def crossing():
    """The two resonances while the core grows, and what they share."""
    rows = [r for r in load("crossing_core") if r["jump"] == 2.6]
    rows = [r for k, r in enumerate(rows) if k == next(i for i, q in enumerate(rows) if q["core"] == r["core"])]
    rows.sort(key=lambda r: r["core"])
    x = np.array([r["core"] for r in rows])
    w = np.array([r["slow"]["w"] for r in rows])
    s = np.array([r["slow"]["share"] for r in rows])
    centre = np.array([r["slow"]["centre"] for r in rows])
    rapid = np.array([max(zip(r["rapid"]["share"], r["rapid"]["w"]))[1] for r in rows])
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.9), layout="constrained")
    for j, color in ((0, ORANGE), (1, BLUE)):
        a.plot(x, w[:, j], color=color, linewidth=1.2)
        a.scatter(x, w[:, j], s=6 + 90*s[:, j], color=color, edgecolor="white", linewidth=.8, zorder=3)
        b.plot(x, s[:, j], "o-", color=color, ms=5, markeredgecolor="white", markeredgewidth=.9)
    a.plot(x, centre, color=INK, linewidth=1.1, dashes=(1.5, 2.2), zorder=4)
    a.plot(x, rapid, "D", ms=3.6, color=AQUA, **RING, zorder=5)
    b.plot(x, s.sum(1), color=INK, linewidth=1.1, dashes=(1.5, 2.2))
    a.set(xlabel="radius of the core over R", ylabel="frequency Mω", title="Two resonances of a star of two phases (M/R = 0.108, density jump 2.6)", ylim=(.013, .053))
    b.set(xlabel="radius of the core over R", ylabel="part of the static response", ylim=(0, 1.06), title="The static response passes from one to the other")
    note(a, "upper mode", (.2, .0502), color=INK)
    note(a, "lower mode", (.2, .0306), color=INK)
    note(a, "area of the dots: part of B$_2$ that the mode carries\ndotted: root of the mean ω²\ndiamonds: the one strong mode if matter converts at once", (.2, .0145), color=INK)
    note(b, "sum of both", (.6, 1.012), color=INK)
    note(b, "lower mode", (.36, .86), color=INK)
    note(b, "upper mode", (.36, .1), color=INK)
    finish(fig, "crossing")


def needed():
    """Part of the second mode against the density jump, and the jump that interrupts the sequence of masses."""
    points = np.array([p[:3] for p in load("crossing_hybrids")["points"]])
    layers = np.array([[r["jump"]/.5, r["second"]] for r in load("newton_split")["largest"] if r["l"] == 2])
    fig, a = plt.subplots(figsize=(7.6, 5.), layout="constrained")
    k = points[:, 1] > 1e-6
    a.scatter(points[k, 2], points[k, 1], s=17, color=BLUE, edgecolor="white", linewidth=.5, zorder=3)
    a.plot(layers[:, 0], layers[:, 1], color=ORANGE, linewidth=1.8, zorder=2)
    a.axvline(1, **DASH)
    a.set(xscale="log", yscale="log", xlim=(.25, 7), ylim=(1e-6, 1.2), xlabel="density jump over the critical one (1/2 + 3p/2ρ)", ylabel="part of the static response in the second mode",
          title="Two strong modes need a jump that also interrupts the sequence of masses", xticks=[.3, .5, 1, 2, 5], xticklabels=["0.3", "0.5", "1", "2", "5"])
    note(a, "stars with small cores: stable", (.96, .68), ha="right")
    note(a, "unstable if matter converts at once", (1.05, .68))
    note(a, "dots: 751 random hybrid stars of 1.4 solar masses", (.27, .03), color=INK)
    note(a, "largest value for any size of the core:\ntwo uniform layers, Newtonian gravity", (.27, .1), color=INK)
    finish(fig, "needed")


def inspiral():
    """How far estimates of the phase shift by an interface mode are off: with a field that does not answer, and published values."""
    d = load("inspiral")
    core, factor = np.array([r["core"] for r in d["stars"]]), np.array([r["overstated"] for r in d["stars"]])
    x = np.linspace(.2, .93, 400)
    closed = ((1 - 3/5)/(1 - 3*(1 - x**5)/(5*(1 - x**3))))**2                 # two uniform layers, small jump, l = 2
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.6, 5.4), layout="constrained")
    a.plot(x, closed, color=ORANGE, zorder=2)
    a.scatter(core, factor[:, 0], s=34, color=BLUE, edgecolor="white", linewidth=.8, zorder=3)
    a.scatter(core, factor[:, 1], s=26, marker="D", color=AQUA, edgecolor="white", linewidth=.8, zorder=3)
    a.axhline(1, **DASH)
    a.set(yscale="log", xlim=(.2, .95), ylim=(.8, 60), xlabel="radius of the interface over R", ylabel="phase shift with the field held fixed over the complete one",
          title="If the gravitational field does not answer", yticks=[1, 2, 5, 10, 20, 50], yticklabels=["1", "2", "5", "10", "20", "50"])
    note(a, "interface mode, 37 stars of 1.4 solar\nmasses with nuclear envelopes", (.23, 9), color=INK)
    note(a, "two uniform layers, Newtonian,\nsmall jump", (.23, 1.75), color=INK)
    note(a, "f mode of the same stars", (.23, .87), color=INK)
    for color, rows in ((BLUE, [r for r in d["published"] if r["mass"] == 1.4]), (ORANGE, [r for r in d["published"] if r["mass"] == 1.8])):
        jump = [r["jump"] for r in rows]
        b.plot(jump, [r["phase"][0] for r in rows], color=color, zorder=2)
        b.scatter(jump, [r["phase_from_published_time"] for r in rows], s=22, color=color, edgecolor="white", linewidth=.6, zorder=3)
        b.scatter(jump, [r["published"]["phase"] for r in rows], s=46, facecolor="none", edgecolor=color, linewidth=1.5, zorder=3)
    rows = [r for r in d["scattered"] if r["g"] == 2.]
    b.plot([r["jump"] for r in rows], [r["phase"][0] for r in rows], color=AQUA, zorder=2)
    b.scatter([r["jump"] for r in rows], [r["phase"][1] for r in rows], s=40, marker="D", facecolor="none", edgecolor=AQUA, linewidth=1.5, zorder=3)
    b.set(yscale="log", xlim=(.05, 1.2), ylim=(3e-5, 60), xlabel="relative jump of the density", ylabel="phase shift of the waves in radians", title="Published values for complete stars", xticks=[.2, .4, .6, .8])
    note(b, "arXiv:2504.16911,\n1.4 solar masses", (.925, .33), color=INK)
    note(b, "arXiv:2504.16911,\n1.8 solar masses", (.925, .0033), color=INK)
    note(b, "arXiv:2611.22417", (.62, .8), color=INK)
    note(b, "lines: calculated here\nopen marks: published phase shifts\ndots: from the published damping times", (.42, 9), color=INK)
    finish(fig, "inspiral")


def response():
    """Tidal response at finite frequency of a pair with a nuclear envelope, from its resonances."""
    d = [r for r in load("scale") if r["pair"] == "heavy"]
    f = np.linspace(0, 2700, 6401)
    fig, ax = plt.subplots(figsize=(8.4, 4.8), layout="constrained")
    for r, color, what in zip(d, (BLUE, ORANGE), ("smooth star: one strong resonance, {:.0f} Hz", "hybrid star: two, {:.0f} and {:.0f} Hz")):
        share, hertz = np.array(r["share"]), [x for x, s in zip(r["hertz"], r["share"]) if s > .02]
        share = share[share > .02]/share[share > .02].sum()
        y = sum(q/(1 - (f/x)**2) for q, x in zip(share, hertz))
        y[np.abs(y) > 14] = np.nan
        ax.plot(f, y, color=color, label=what.format(*hertz))
        for x in hertz:
            ax.axvline(x, color=color, linewidth=.9, dashes=(1.5, 2.5))
    ax.axhline(0, color="#bdbdbd", linewidth=.9)
    ax.set(xlabel=f"frequency of the tide in Hz ({d[0]['mass']:.1f} solar masses)", ylabel="tidal response over its static value", ylim=(-9, 9), xlim=(0, 2700), title="Equal for slow tides, different at resonance: the pair whose matter carries two solar masses")
    ax.legend(loc="upper left", fontsize=9)
    finish(fig, "response")


def waves():
    """The wave of an encounter with either star, and the differences."""
    d = load("passage_curves_heavy")
    t = np.array(d["times"])*MS
    z = {k: np.array(d[k][0]) + 1j*np.array(d[k][1]) for k in ("hole", "smooth", "rapid", "slow")}
    top = np.abs(z["smooth"]).max()
    fig, (a, b) = plt.subplots(2, 1, figsize=(10.5, 6.6), layout="constrained", sharex=True, height_ratios=(1.25, 1))
    a.plot(t, z["smooth"].real/top, color=BLUE, linewidth=1.3)
    a.plot(t, z["slow"].real/top - 2.4, color=ORANGE, linewidth=1.3)
    a.set(yticks=[], ylabel="change of the wave (m = 2, real part)", title="A small body passes the matched stars (closest approach 8 M, slow at infinity): the wave minus that of a black hole of the same mass")
    a.grid(axis="y", visible=False)
    a.set_ylim(-3.5, 1.55)
    note(a, "smooth star: one line", (t[-1], 1.18), color=INK, ha="right")
    note(a, "hybrid star, matter keeps its phase: two lines that beat", (t[-1], -1.28), color=INK, ha="right")
    b.plot(t, np.abs(z["slow"] - z["smooth"])/top, color=ORANGE)
    b.plot(t, np.abs(z["rapid"] - z["smooth"])/top, color=AQUA)
    b.set(yscale="log", ylim=(1e-4, 4), xlim=(t[0], t[-1]), xlabel="time in ms after the closest approach (1.4 solar masses)", ylabel="difference to the smooth star\nover its largest amplitude")
    note(b, "hybrid star, matter keeps its phase", (3.0, 2.2), color=INK)
    note(b, "hybrid star, matter converts at once", (3.5, 4e-4), color=INK)
    finish(fig, "waves")


def region():
    """What a static fluid can have: two multipoles, three multipoles."""
    third, hybrids, grid, shells = load("bounds_third"), load("crossing_hybrids"), load("bounds_gravastars"), load("newton_elastic")
    mu = np.append(0, np.geomspace(1e-4, .6, 200))
    size = {l: (np.log(1 - mu) - np.log(1 + 3*mu/(2*l - 2)))/(2*l + 1) for l in (2, 3, 4)}       # (18)
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 5.1), layout="constrained")
    lam = np.array([r["Lambda"][:2] for r in third["nuclear"]])
    q = third["fit"]
    least = lambda x: 1.4*np.log(x) + np.log(.05*2**1.4) + sum(k*x**(-(i + 1)/5) for i, k in enumerate(q))              # noqa: E731
    a.axhspan(-85, 0, color="#f1f1f1", zorder=0)
    a.axhline(0, color=INK, linewidth=1.3)
    a.plot(lam[:, 0], 100*(np.exp(np.log(lam[:, 1]) - least(lam[:, 0])) - 1), "o", ms=6, color=BLUE, **RING)
    pair = [r["Lambda"] for r in load("scale") if r["star"] == "smooth"]
    a.plot([x[0] for x in pair], [100*(np.exp(np.log(x[1]) - least(x[0])) - 1) for x in pair], "D", ms=6, color=ORANGE, **RING)
    twins = [(q["B"][0]/18, q["B"][1]/50) for q in json.loads((HERE.parent/"interior-response"/"results"/"radii.json").read_text())["twins"]]
    a.plot([x for x, _ in twins], [100*(np.exp(np.log(y) - least(x)) - 1) for x, y in twins], "s", ms=6, color=AQUA, **RING)
    a.set(xscale="log", xlabel="Λ$_2$", ylabel="Λ$_3$ above the least value of a fluid, per cent", ylim=(-85, 80), title="Two multipoles")
    note(a, "15 kinds of nuclear matter, 1.4 M$_\\odot$", (62, 5), color=INK)
    note(a, "the three matched pairs", (.96, .93), "axes fraction", color=INK, ha="right")
    note(a, "not possible for a static fluid with\n0 ≤ density ≤ mean density inside", (.04, .5), "axes fraction", va="top")
    note(a, "gravastars with the mass, B$_2$ and frequency of a star", (.04, .24), "axes fraction", color=INK)
    x = np.linspace(-.12, .1, 200)
    c = np.interp(np.maximum(x, 0), size[3] - size[2], size[4] - size[3])
    b.fill_between(x, np.where(x < 0, .2, c), -.2, color="#f1f1f1", zorder=0)
    b.plot(x[x >= 0], c[x >= 0], color=INK, linewidth=1.3)
    b.plot([0, 0], [0, .2], color=INK, linewidth=1.3)
    v = np.log(1 + np.array([[r["step32"], r["step43"]] for r in hybrids["nuclear"]]))
    b.plot(*v.T, "o", ms=6, color=BLUE, **RING)
    v = np.log(1 + np.array([[r["step32"], r["step43"]] for r in hybrids["strongest"]]))
    b.plot(*v.T, "D", ms=4.6, color=ORANGE, **RING)
    r = np.log(np.array([g["R_over_R"][:3] for g in grid["rows"]]))
    b.plot(r[:, 1] - r[:, 0], r[:, 2] - r[:, 1], "s", ms=4.2, color=AQUA, **RING)
    r = np.log(np.array([g["radii"][:3] for g in shells["shells"]]))
    b.plot(r[:, 1] - r[:, 0], r[:, 2] - r[:, 1], "x", ms=5, color=SOFT, linestyle="none", markeredgewidth=1.3)
    b.set(xlabel="ln(R$_3$/R$_2$)", ylabel="ln(R$_4$/R$_3$)", xlim=(-.012, .09), ylim=(-.012, .06), title="Three multipoles")
    note(b, "point mass + uniform ball:\nleast R$_4$ in weak gravity", (.0905, .0262), ha="right", color=INK)
    note(b, "nuclear matter", (.0015, .0165), color=INK)
    note(b, "hybrid stars with a second\nresonance above 1 per cent", (.036, .0425), color=INK, ha="right")
    note(b, "gravastars with R$_3$ > R$_2$", (.052, .0035), color=INK)
    note(b, "×  spheres with a solid shell (weak gravity)", (.012, -.0085), color=INK)
    finish(fig, "region")


def surface():
    """High multipoles see the surface."""
    rows = load("bounds_surface")
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.9), layout="constrained")
    shown = {"quark matter, M/R 0.15": (BLUE, "quark matter, M/R = 0.15"), "two phases": (ORANGE, "two phases, $c_s$ = 1"), "polytrope n = 1, M/R 0.1": (AQUA, "polytrope n = 1, M/R = 0.1")}
    for r in rows:
        if r["star"] not in shown:
            continue
        color, text = shown[r["star"]]
        a.plot(r["l"], 100*(1 - np.array(r["R_over_R"])), "o-", ms=5, color=color, markeredgecolor="white", markeredgewidth=.9)
        b.plot(r["l"], r["rate"], "o", ms=5.5, color=color, **RING)
        x = np.geomspace(2, 96, 60)
        b.plot(x, np.interp(np.log(2*x + 1), np.log(2*np.array(r["l"]) + 1), r["expected"]), color=color, linewidth=1.3, dashes=(4, 2.2))
        note(a, text, {"p": (3.1, 21), "t": (2., 3.9), "q": (2., .5)}[r["star"][0]], color=INK)
    a.set(xscale="log", yscale="log", xticks=[2, 4, 8, 16, 32, 64], xticklabels=["2", "4", "8", "16", "32", "64"], xlabel="multipole ℓ", ylabel="1 - R$_ℓ$/R in per cent", ylim=(.03, 40), title="High multipoles approach the true radius")
    b.set(xscale="log", xticks=[2, 4, 8, 16, 32, 64], xticklabels=["2", "4", "8", "16", "32", "64"], xlabel="multipole ℓ", ylabel="(2ℓ + 1) ln(R/R$_ℓ$)/$\\sqrt{1 - 2M/R}$", ylim=(0, 4.8), title="at a rate that shows the density at the surface")
    note(b, "density falls to zero: grows like n ln(2ℓ + 1)", (2.1, 3.95), color=INK)
    note(b, "density jumps to zero: ln(mean density/density at the surface)", (4.6, .88), color=INK)
    note(b, "dashed: expected for large ℓ", (.98, .04), "axes fraction", ha="right", va="bottom")
    finish(fig, "surface")


def window():
    """All reaction laws against the window of the equilibrium; and the way from slow to rapid conversion."""
    w, d = load("laws_window"), load("laws_rate")
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.9), layout="constrained")
    for name, color, m in ((["n=1.5", .05], BLUE, "o"), ("crust", ORANGE, "D")):
        r = next(q for q in w if q["star"] == name)
        s = np.geomspace(2e-3, .99999, 400)
        half = np.sqrt(r["spread"]*(1 - s)/s)
        for e in (-half, half):
            a.plot(1 + e, s, color=color, linewidth=1.3)
        p = np.array([[x, y] for x, y, _ in r["points"] if y > 2e-3])
        a.plot(*p.T, m, ms=5, color=color, **RING)
    a.set(yscale="log", ylim=(2e-3, 1.3), xlim=(0, 3.65), xlabel="ω² over its mean for the star", ylabel="part of the static response", title="Where a resonance can lie whatever the reaction law")
    note(a, "dots: polytrope n = 1.5, M/R = 0.05,\n24 reaction laws", (1.72, .26), color=INK)
    note(a, "diamonds: hybrid star, slow\nand rapid conversion", (1.72, .55), color=INK)
    note(a, "lines: window fixed by the equilibrium", (.98, .02), "axes fraction", ha="right", va="bottom")
    colors, name = {"smaller core": AQUA, "matched": ORANGE, "larger core": BLUE}, {"smaller core": "smaller core", "matched": "matched star", "larger core": "larger core"}
    for t in d["tracks"]:
        z = np.array(t["z"])
        b.plot(z[:, 0], 2*z[:, 1]/z[:, 0], color=colors[t["star"]], linewidth=1.6, label=name.pop(t["star"], None))
        b.plot(z[0, 0], 2*z[0, 1]/z[0, 0], "o", ms=5, color=colors[t["star"]], **RING)
    q = d["coalescence"]["z"]
    b.plot(q[0], 2*q[1]/q[0], "*", ms=11, color=INK, markeredgecolor="white", markeredgewidth=.8)
    b.set(yscale="log", ylim=(1e-4, 4), xlim=(.03, .097), xlabel="frequency Mω", ylabel="width over frequency", title="From slow (dots) to rapid conversion")
    b.legend(loc="lower right", bbox_to_anchor=(.86, .02), fontsize=9)
    note(b, "star symbol: two modes in one\n(core 0.653 R, ωτ = 1.38)", (.0465, .1), color=INK)
    finish(fig, "window")


def foresee():
    """The hidden line foreseen from the visible one: committed predictions against the complete stars."""
    p, c, two = load("foresee_prediction")["stars"], load("foresee_check"), load("second")
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.7), layout="constrained")
    part = np.array([r["slow"][1][2] for r in c])
    a.plot([.0, .14], [.0, .14], **DASH)
    a.plot(part, [1 - q["part_seen"] for q in p], "o", ms=6.5, color=BLUE, **RING)
    a.set(xlabel="part of B$_2$ in the hidden mode, complete star", ylabel="foreseen from the damping of the visible mode", xlim=(0, .14), ylim=(-.03, .14), title="Is there a hidden mode?  The damping of the visible one tells")
    note(a, "ten stars with new nuclear envelopes,\npredictions committed before the check", (.006, .118), color=INK)
    ok = [i for i, r in enumerate(c) if "frequency of the hidden line" in r["off"]]
    b.plot(part[ok], [abs(100*c[i]["off"]["frequency of the hidden line"]) for i in ok], "o", ms=6.5, color=BLUE, **RING)
    b.plot(part, [abs(100*(r["with_the_mean_of_the_star"][1]/r["slow"][1][0] - 1)) for r in c], "D", ms=5.5, color=ORANGE, **RING)
    b.plot([1 - r["part"] for r in two], [abs(100*(r["foreseen"][0]/r["true"][0] - 1)) for r in two], "s", ms=6, color=AQUA, **RING)
    b.axhline(1, **DASH)
    b.set(xscale="log", yscale="log", xlim=(.012, .9), ylim=(.02, 60), xticks=[.02, .05, .1, .2, .5], xticklabels=["0.02", "0.05", "0.1", "0.2", "0.5"], xlabel="part of B$_2$ in the hidden mode", ylabel="error of its frequency, per cent", title="Where is it?  Only as good as the mean of ω² is known")
    note(b, "mean of ω² from smooth stars\nwith the same B$_2$, B$_3$: predictions", (.05, 24), color=INK)
    note(b, "after the fact: mean of ω²\nof the star itself", (.0135, 1.3), color=INK)
    note(b, "after the fact: matched pairs,\nmean of the smooth partner", (.88, .5), color=INK, ha="right")
    note(b, "error allowed beforehand", (.88, 1.08), ha="right")
    finish(fig, "foresee")


if __name__ == "__main__":
    for name in sys.argv[1:] or ("pairs", "sees", "inwards", "reach", "crossing", "needed", "inspiral", "response", "waves", "region", "surface", "window", "foresee"):
        globals()[name]()
