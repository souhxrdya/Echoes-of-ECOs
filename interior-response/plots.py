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
RING = dict(markeredgecolor="white", markeredgewidth=1.1, linestyle="none")


def load(name):
    return json.loads((HERE/"results"/f"{name}.json").read_text(encoding="utf-8"))


def note(ax, text, xy, coords="data", **more):
    ax.annotate(text, xy, xycoords=coords, **{"color": SOFT, "fontsize": 8.5, **more})


def finish(fig, name):
    path = HERE/"figures"/f"{name}.png"
    path.parent.mkdir(exist_ok=True)
    fig.savefig(path, dpi=170, facecolor="white")
    plt.close(fig)
    print("wrote", path.relative_to(HERE))


def damping():
    """Left: what static response and frequency say about the damping.  Right: the error of a model that knows only these two, foreseen and true."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.9), layout="constrained")
    old, stars = load("closed")["stars"], load("stars")
    two = [x for x in old if x["l"] == 2]
    c = [x["c"] for x in two]
    a.plot(c, [x["flat"] for x in two], "o", ms=6, color=ORANGE, **RING)
    a.plot(c, [x["closed"] for x in two], "o", ms=6, color=AQUA, **RING)
    known = {(x["matter"], x["c"]): x["damping"] for x in load("reference")}     # polytropes and uniform stars are their own reference
    a.plot([x["c"] for x in stars], [known.get((x["matter"], x["c"]), x["damping"][0]) for x in stars], "o", ms=6, color=BLUE, **RING)
    a.axhline(1, **DASH)
    note(a, "with the exact outside and the polytrope\nof the same M/R and B, equation (8)", (.052, 1.055), color=INK)
    note(a, "times the tail factor,\nclosed formula (8a)", (.285, .845), color=INK, ha="left")
    note(a, "quadrupole formula", (.115, .5), color=INK, ha="right")
    a.set(xlabel="compactness M/R", ylabel="damping rate from B and frequency / true rate", ylim=(0, 1.2), xlim=(.04, .37), title="Static response and frequency fix the damping of the f mode")

    seen, true = [], []
    for x in load("ladder_stars"):
        seen += [((x["gamma"]["two"] - 1)**2/2 + e*e)**.5 for e in x["p_lines"]]
        true += x["error"]["static, frequency"]
    b.plot(seen, true, "o", ms=6, color=BLUE, **RING)
    seen, true = [], []
    for x in load("transition"):
        seen += [((x["gamma"]["static, frequency"] - 1)**2/2 + e + p*p)**.5 for e, p in zip(x["energy in the new line"], x["p_lines"])]
        true += x["error"]["static, frequency"]
    b.plot(seen, true, "D", ms=6, color=ORANGE, **RING)
    h = [x for x in load("hidden_level") if x["solved"]]
    b.plot([x["from_width"] for x in h], [x["whole"] for x in h], "s", ms=6, color=AQUA, **RING)
    ends = [3e-4, .6]
    b.plot(ends, ends, **DASH)
    b.set(xscale="log", yscale="log", xlim=ends, ylim=ends, xlabel="error foreseen from line widths, equation (12)", ylabel="true error of the change of the wave",
          title="When three numbers are enough, and when not")
    for k, (m, color, text) in enumerate((("o", BLUE, "12 fluid stars; M/R, B and frequency known"), ("D", ORANGE, "3 stars with a phase transition; the same known"), ("s", AQUA, "star with an added weak level; all else equal"))):
        b.plot([], [], m, ms=6, color=color, label=text, **RING)
    b.legend(loc="upper left", fontsize=8.5, labelcolor=INK, handletextpad=.3)
    finish(fig, "damping")


def response():
    """lambda of a star, of its gravastar and of space-time alone."""
    d = load("curves")
    w = np.array(d["w"])
    fig, ax = plt.subplots(figsize=(8, 4.7), layout="constrained")

    def line(name, **style):
        y = np.array(d[name])
        y[np.abs(y) > 9] = np.nan
        ax.plot(w, y, **style)
    line("axial", color=AQUA)
    line("without", color=INK, linewidth=1.2, dashes=(1.5, 2.5))
    line("star", color=BLUE)
    line("gravastar", color=ORANGE, dashes=(4, 2))
    ax.set(xlabel="frequency Mω", ylabel="R λ at the surface of the star", ylim=(-7, 9), xlim=(0, .5),
           title=f"A star (SLy, M/R = {d['c']:g}) and a gravastar with the same static response and f-mode frequency")
    note(ax, "star", (.147, 4.6), color=INK, ha="right")
    note(ax, "gravastar (dashed)", (.158, 6.2), color=INK)
    note(ax, "axial response: space-time alone;\ndots: star without the term of its f mode", (.012, 2.5), color=INK)
    note(ax, "f mode: Ψ = 0 at the surface near Mω = 0.12", (.127, -5.2))
    note(ax, "p mode", (.262, 2.75))
    finish(fig, "response")


def capture():
    """The ratio on the circular orbit against the speed, and the approach to it."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.6), layout="constrained")
    names = {"C=0.40 v2=0.9": BLUE, "C=0.35 v2=0.7": ORANGE, "C=0.30 v2=0.9": AQUA}
    places = {"C=0.40 v2=0.9": (.53, 2.6), "C=0.35 v2=0.7": (.70, 1.72), "C=0.30 v2=0.9": (.7, .13)}
    for (n, rows), color in zip(load("whirl_speeds").items(), names.values()):
        a.plot([x["speed"] for x in rows], [x["ratio"] for x in rows], color=color)
        note(a, "gravastar " + n[2:6], places[n], color=INK)
    a.set(yscale="log", ylim=(.015, 5), xlim=(0, .9), xlabel="speed at infinity", ylabel="R/Ψ on the unstable circular orbit", title="The limit of capture: a resonance in the speed")
    rows = load("whirl_approach")["C=0.40 v2=0.9"]
    for x, color, text, at in ((rows[0], BLUE, "v = 0: off resonance, beats", (3.85, .19)), (rows[1], ORANGE, "v = 0.51: on resonance, grows", (2.2, .64))):
        turns = [y["turns"] for y in x["rows"]]
        b.plot(turns, [y["formula"] for y in x["rows"]], color=color, linewidth=1.5)
        b.plot(turns, [y["ratio"] for y in x["rows"]], "o", ms=6.5, color=color, **RING)
        note(b, text, at, color=INK)
    b.set(xlabel="turns around the object", ylabel="R/Ψ", ylim=(0, 1.45), xlim=(.7, 5.4), title="Gravastar 0.40 near capture: computed (points) and formula (16)")
    finish(fig, "capture")


def ladder():
    """Error for models that know one to four numbers: median and range over the orbits."""
    data = sorted(load("ladder_stars"), key=lambda x: np.median(x["error"]["static, frequency"]))
    fig, ax = plt.subplots(figsize=(8.6, 5.6), layout="constrained")
    kinds = [("static", INK, "o", "B alone"), ("static, frequency, uniform star", ORANGE, "D", "B, frequency and a uniform star"),
             ("static, frequency", BLUE, "o", "B, frequency and the polytrope with this B"), ("static, frequency, damping, slope", AQUA, "s", "four numbers, no star")]
    for k, x in enumerate(data):
        for (name, color, m, _), shift in zip(kinds, (0, .24, 0, -.24)):
            v = x["error"][name]
            ax.plot([min(v), max(v)], [k + shift]*2, color=color, linewidth=1.5, alpha=.55, zorder=2)
            ax.plot(np.median(v), k + shift, m, ms=6.5, color=color, zorder=3, **RING)
    for _, color, m, text in kinds:
        ax.plot([], [], m, ms=6.5, color=color, label=text, **RING)
    ax.set_yticks(range(len(data)), [f"{x['matter']}, {x['c']:g}" for x in data], color=INK)
    ax.set(xscale="log", ylim=(-.6, len(data) - .4), xlabel="error of the change R in the energy norm: median and range over the orbits", title="How many numbers of a star the wave of an encounter needs")
    ax.grid(axis="y", visible=False)
    fig.legend(*ax.get_legend_handles_labels(), loc="outside upper center", ncols=4, fontsize=8.5, labelcolor=INK, handletextpad=.3)
    finish(fig, "ladder")


def twins():
    """The waves in time: the hole, and what star and gravastar add."""
    d = load("in_time")
    w = d["waves"]
    u, top = np.array(w["u"]), w["peak"]
    fig, (a, b, c) = plt.subplots(3, 1, figsize=(9.4, 6.6), sharex=True, layout="constrained", height_ratios=(1, 1.35, .8))
    a.plot(u, np.array(w["hole"])/top, color=INK, linewidth=1.5)
    a.set_title("Black hole: wave of a body on a parabolic orbit with periastron 7.5M (l = m = 2)")
    b.plot(u, np.array(w["star"])/top, color=BLUE, linewidth=2)
    b.plot(u, np.array(w["gravastar"])/top, color=ORANGE, linewidth=1.5, dashes=(4, 2))
    b.set_title("Change of this wave by a neutron star of radius 5.66M (line) and by a gravastar of radius 4.08M (dashed)")
    c.plot(u, (np.array(w["star"]) - np.array(w["gravastar"]))/top, color=AQUA, linewidth=1.5)
    c.set_title("Star minus gravastar, same scale as above")
    c.set_ylim(*(.8/1.35*np.array(b.get_ylim())))                             # the ratio of the heights
    c.set_xlabel("retarded time u/M")
    for ax in (a, b, c):
        ax.set_ylabel("Ψ / peak")
    c.set_xlim(-60, u[-1])                                                     # earlier the change shows how the evolution switches the body on
    finish(fig, "twins")


def radii():
    """Left: the effective radius of every multipole.  Right: stars and gravastars with equal static response, by frequency and octupole."""
    d = load("radii")
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.7), layout="constrained")
    h = d["higher"]
    a.axhline(1, **DASH)
    for k, color, m, text, at in (("gravastar", ORANGE, "D", "gravastar with the same B₂ and frequency", (3.1, 1.09)), ("star", BLUE, "o", "neutron star (SLy, M/R = 0.1766)", (4.2, .835))):
        a.plot(h["l"], np.array(h["radii"][k])/h["R"][k], color=color, linewidth=1.5)
        a.plot(h["l"], np.array(h["radii"][k])/h["R"][k], m, ms=6.5, color=color, **RING)
        note(a, text, at, color=INK)
    note(a, "true surface of the body", (1.75, .981))
    a.set(xlabel="multipole l", ylabel="effective radius / true radius", xticks=h["l"], ylim=(.8, 1.22), xlim=(1.6, 10.4), title="Effective radii reach the surface from below or from above")
    b.axhspan(.7, 1, color="#f4f4f4", zorder=0, linewidth=0)
    b.axhline(1, **DASH)
    for c in sorted({r["star"] for r in d["same_response"]}):
        rows = [r for r in d["same_response"] if r["star"] == c and "body" in r]
        b.plot([r["over_uniform"] for r in rows], [r["radii"][1]/r["radii"][0] for r in rows], color=ORANGE, linewidth=1.5)
    for rows, color, m, text in ((d["two_layers"], AQUA, "s", "two-layer stars, density steps by factors of 1.01 to 21"), (d["stars"], BLUE, "o", "stars of 23 kinds of matter")):
        rows = [r for r in rows if None not in r["radii"][:2]]
        b.plot([r["over_uniform"] for r in rows], [r["radii"][1]/r["radii"][0] for r in rows], m, ms=5.5, color=color, label=text, **RING)
    b.plot([], [], color=ORANGE, linewidth=1.5, label="stable gravastars with the B₂ of five stars")
    b.legend(loc="lower right", fontsize=8.5, labelcolor=INK, handletextpad=.5)
    note(b, "no fluid star with density\nfalling outwards", (.62, .955), color=INK)
    b.set(xlabel="mode frequency / that of the uniform star with the same B₂", ylabel="R₃/R₂", ylim=(.75, 1.13), xlim=(.6, 1.7), title="Equal B₂: a gravastar misses the frequency or the octupole")
    finish(fig, "radii")


FIGURES = {f.__name__: f for f in (damping, response, twins, radii, capture, ladder)}

if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        FIGURES[name]()
