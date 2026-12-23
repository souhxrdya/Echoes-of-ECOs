"""The figures, from the stored results only.  python plots.py [NAME ...]"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                             # noqa: E402
import numpy as np                                                          # noqa: E402

from radiation.moments import Universal                                     # noqa: E402

HERE = Path(__file__).parent
BLUE, ORANGE, AQUA, INK, SOFT, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Segoe UI", "Arial", "DejaVu Sans"], "font.size": 9.5, "axes.edgecolor": "#bdbdbd",
                     "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "text.color": INK, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": .8, "axes.axisbelow": True,
                     "lines.linewidth": 2, "lines.solid_capstyle": "round", "legend.frameon": False, "axes.titlesize": 10.5, "axes.titlelocation": "left",
                     "xtick.minor.size": 0, "ytick.minor.size": 0, "axes.formatter.use_mathtext": True})
DASH = dict(color=SOFT, linewidth=1.5, dashes=(4, 2.7), zorder=1.5)
RING = dict(markersize=8, markeredgecolor="white", markeredgewidth=1.2, linestyle="none")


def load(name):
    return json.loads((HERE/"results"/f"{name}.json").read_text())


def note(ax, text, xy, coords="axes fraction", **more):
    ax.annotate(text, xy, xycoords=coords, **{"color": SOFT, "fontsize": 8.5, **more})


def finish(fig, name):
    path = HERE/"figures"/f"{name}.png"
    path.parent.mkdir(exist_ok=True)
    fig.savefig(path, dpi=170, facecolor="white")
    plt.close(fig)
    print("wrote", path.relative_to(HERE))


def moments():
    """Second and third moment of a withheld object while the record grows."""
    c, p = load("curves"), load("predictions")["object minus hole, l=2"]["GS 0.4273 | in"]
    end, d = np.array(c["ends"]), c["GS 0.4273"]
    m, q, spread = (np.array(d[k]) for k in ("moments", "coefficients", "spread"))
    keep, un = end > 330, Universal(2)
    end, m, q, spread = end[keep], m[keep], q[keep], spread[keep]
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.7), layout="constrained")
    a, b, c = ax
    a.set_title("Second moment, relative to the static prediction")
    a.plot(end, m[:, 2]/(un.first*p["q0"]), color=BLUE, label="raw, record up to U")
    a.plot(end, q[:, 0]/p["q0"], color=ORANGE, label="missing tail accounted for")
    a.axhline(1, **DASH)
    a.set_ylim(.985, 1.02)
    b.set_title("Error of the second moment")
    b.plot(end, abs(m[:, 2]/(un.first*p["q0"]) - 1), color=BLUE, label="raw")
    b.plot(end, abs(q[:, 0]/p["q0"] - 1), color=ORANGE, label="tail accounted for")
    b.plot(end, spread[:, 4]/abs(p["q0"]), color=AQUA, label="its change with grid and time step")
    b.plot(end, 6/end, **DASH)
    note(b, "6M/U", (end[-1], 6/end[-1]), "data", ha="right", va="bottom", xytext=(0, 3), textcoords="offset points")
    b.set_yscale("log")
    c.set_title("Third moment, relative to the static prediction")
    c.plot(end, m[:, 3]/un.next/p["q1"], color=BLUE, label="raw: grows with ln U")
    c.plot(end, q[:, 1]/p["q1"], color=ORANGE, label="logarithm and tail accounted for")
    c.axhline(1, **DASH)
    c.set_ylim(0, 4.6)
    for i, x in enumerate(ax):
        x.set_xscale("log")
        x.set_xticks([400, 1000, 2000, 4000], ["400", "1000", "2000", "4000"])
        x.set_xlabel("end of the record, U (M)")
        x.legend(loc=("upper right", "lower right", "lower left")[i])
    finish(fig, "moments")


def logarithm():
    """P(s) of a withheld object and the constant that is left when the predicted logarithm is removed."""
    d = load("checks")["logarithm"]["GS 0.4273 | in"]
    s, p, slope, rest = (np.array([r[k] for r in d["rows"]]) for k in ("s", "P", "(P - B)/s", "without logarithm"))
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.4, 3.6), layout="constrained")
    a.set_title("Transform of the radiation field, P(s) = 15 H(s)/(s² J)")
    a.plot(s, p, color=BLUE, marker="o", **{**RING, "linestyle": "-"})
    a.axhline(d["B"], **DASH)
    note(a, f"static response B = {d['B']:.4f}".replace("-", "−"), (.97, d["B"]), ("axes fraction", "data"), ha="right", va="bottom", xytext=(0, 4), textcoords="offset points")
    b.set_title("Next order")
    b.plot(s, slope, color=BLUE, marker="o", **{**RING, "linestyle": "-"}, label="(P − B)/s")
    b.plot(s, rest, color=ORANGE, marker="o", **{**RING, "linestyle": "-"}, label="with 2B ln s added")
    b.axhline(d["C"], **DASH)
    note(b, f"static prediction C = {d['C']:.4f}".replace("-", "−"), (.03, d["C"]), ("axes fraction", "data"), va="bottom", xytext=(0, 6), textcoords="offset points")
    b.legend(loc="lower right")
    for x in (a, b):
        x.set_xscale("log")
        x.set_xlabel("s (1/M)")
    finish(fig, "logarithm")


def equal_response():
    """Two walls at r = 4 with the same static response and different absorption."""
    c, p = load("curves"), load("development")["moments"]
    names = ("wall r=4 zeta=2", "wall r=4 zeta=0.5", "first wall minus second wall")
    label = ("weak absorption, ζ = 2", "strong absorption, ζ = 0.5", "first minus second")
    q0, q1 = ([p[f"{n} | in"][q]["predicted"] for n in names[:2]] for q in ("q0", "q1"))
    q0, q1 = [*q0, 0.], [*q1, q1[0] - q1[1]]
    un, end = Universal(2), np.array(c["ends"])
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained", width_ratios=(1.25, 1))
    a.set_title("Radiation field, object minus hole")
    for n, t, colour in zip(names[:2], label, (BLUE, ORANGE)):
        a.plot(c[n]["u"], c[n]["field"], color=colour, label=t, linewidth=1.6)
    a.set_xlim(0, 120)
    a.set_xlabel("retarded time u (M)")
    a.legend(loc="lower right")
    b.set_title("Third moment up to U, change since U = 370")
    keep = (end > 340) & (end < 4500)
    for n, t, colour, x, y in zip(names, label, (BLUE, ORANGE, AQUA), q0, q1):
        value = np.array(c[n]["moments"])[keep, 3]
        style = dict(marker="o", **RING) if n == names[1] else {}
        b.plot(end[keep], value - value[0], color=colour, label=t, **style)
        expected = np.array([un.truncated(x, y, e)[1] for e in end[keep]])
        b.plot(end[keep], expected - expected[0], **{**DASH, "zorder": 3, "linewidth": 1.2})
    note(b, "same response, same logarithm", (.04, .1))
    note(b, "dashed: static prediction", (.04, .03))
    b.set_xscale("log")
    b.set_xticks([400, 1000, 2000, 4000], ["400", "1000", "2000", "4000"])
    b.xaxis.set_minor_formatter("")
    b.set_xlabel("end of the record, U (M)")
    b.legend(loc="lower left", bbox_to_anchor=(0, .15))
    finish(fig, "equal_response")


def tails():
    """Late radiation against the two predicted orders; nothing is fitted."""
    d = load("tails")
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(11.4, 3.9), layout="constrained")
    shown = (("wall - hole, kick", "wall − hole", BLUE), ("two walls with the same B, kick", "two walls with the same B", ORANGE),
             ("wall - hole, data without impulse on D", "wall − hole, data at rest", AQUA))
    a.set_title("Late radiation")
    b.set_title("Measured over predicted (two orders)")
    for key, label, colour in shown:
        u, field, both = (np.array(d[key][k]) for k in ("u", "field", "two orders"))
        ok = (u > 60) & (np.array(d[key]["spread"]) < .05*abs(field))
        a.plot(u[ok], abs(field[ok]), color=colour, label=label)
        late = u > 250
        a.plot(u[late], abs(both[late]), **{**DASH, "zorder": 3, "linewidth": 1.2})
        late = ok & (u > 250)
        b.plot(u[late], field[late]/both[late], color=colour, label=label)
    note(a, "dashed: predicted", (.04, .05))
    b.axhline(1, **DASH)
    b.set_ylim(.85, 1.15)
    c.set_title("Hole alone: where absorption hides")
    u, field, both = (np.array(d["hole alone, no_impulse"][k]) for k in ("u", "field", "two orders"))
    q2 = load("checks")["hole_alone"]["q2"]
    c.plot(u[u > 60], abs(field[u > 60]), color=BLUE, label="measured")
    late = u > 250
    c.plot(u[late], abs(16*q2*u[late]**-6), color=INK, linewidth=1.2, label="next order, 16 q₂ u⁻⁶")
    c.plot(u[late], abs(both[late]), color=ORANGE, label="absorption, (16/5) q₁ u⁻⁵")
    for x in (a, b, c):
        x.set_xscale("log")
        x.set_xticks([100, 300, 1000, 3000] if x is not b else [300, 1000, 3000])
        x.xaxis.set_major_formatter("{x:.0f}")
        x.set_xlabel("retarded time u (M)")
    for x in (a, c):
        x.set_yscale("log")
    a.legend(loc="upper right"), b.legend(loc="lower right"), c.legend(loc="upper right")
    finish(fig, "tails")


def evidence():
    """Every withheld number with a verdict, and the convergence of one case."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.6, 4.3), layout="constrained", width_ratios=(1.35, 1))
    groups = (("moments, rule fixed in advance", BLUE, [(n, k) for n in ("withheld", "withheld_more", "withheld_second", "withheld_third") for k in load(n) if "transform" not in k]),
              ("transform at small s, added later", ORANGE, [(n, k) for n in ("withheld_transform", "withheld_more_transform") for k in load(n)]
               + [(n, k) for n in ("withheld_second", "withheld_third") for k in load(n) if "transform" in k]))
    count = {}
    for label, colour, parts in groups:
        x, y = [], []
        for name, part in parts:
            for rows in load(name)[part].values():
                for r in rows.values():
                    if "verdict" in r:
                        x.append(r["uncertainty"]/r["target"]), y.append(max(abs(r["measured"] - r["predicted"])/r["uncertainty"], 2e-5))
                        count[r["verdict"]] = count.get(r["verdict"], 0) + 1
        a.plot(np.clip(x, None, 1e6), y, "o", color=colour, markersize=4.5, markeredgecolor="white", markeredgewidth=.4, label=label, alpha=.85)
    a.axvline(1, **DASH)
    a.axhline(3, **DASH)
    a.set(xscale="log", yscale="log", xlabel="uncertainty / target fixed in advance", ylabel="|measured − predicted| / uncertainty")
    a.set_ylim(1e-5, 60)
    a.set_title("All withheld numbers")
    note(a, f"{count.get('disagreement', 0)} disagreement", (.02, .97), va="top")
    note(a, "M₁ at x = 34, second reading:\nthe polynomial in s is too crude", (1, 7), "data", ha="right", xytext=(-14, 6), textcoords="offset points")
    note(a, f"{count.get('agreement', 0)} agreements", (.02, .03))
    note(a, f"{count.get('inconclusive', 0)} inconclusive", (.98, .97), ha="right", va="top")
    a.legend(loc="lower right")
    rows, p = load("curves")["resolution, GS 0.4273 minus hole"], load("predictions")["object minus hole, l=2"]["GS 0.4273 | in"]
    fine = next(r for r in rows if r["time step"] < .2)
    by = sorted((r for r in rows if r["time step"] == .25), key=lambda r: r["degree"])
    degree = [r["degree"] for r in by]
    b.set_title("Convergence with the element degree")
    b.plot(degree, [max(abs(np.subtract(r["samples"], fine["samples"]))) for r in by], color=BLUE, marker="o", **{**RING, "linestyle": "-"}, label="waveform, largest change")
    b.plot(degree, [abs(r["q"][0]/p["q0"] - 1) for r in by], color=ORANGE, marker="o", **{**RING, "linestyle": "-"}, label="q₀, relative error at U = 600")
    b.plot(degree, [abs(r["q"][1]/p["q1"] - 1) for r in by], color=AQUA, marker="o", **{**RING, "linestyle": "-"}, label="q₁, relative error at U = 600")
    b.set(yscale="log", xlabel="polynomial degree of the elements")
    b.set_xticks(degree)
    b.legend(loc="upper right")
    finish(fig, "evidence")


def transfer():
    """Ratio of two residuals for three pulses: the data cancel at every frequency."""
    d = load("transfer")
    omega, keys = np.array(d["omega"]), [k for k in d if k != "omega"]
    fig, ax = plt.subplots(1, len(keys), figsize=(10, 3.8), layout="constrained", sharey=True)
    for x, key in zip(ax, keys):
        first, second = key.split(" over ")
        x.set_title({"GS 0.4273": "Gravastar over absorbing wall", "WH 2.337": "Wormhole over absorbing wall"}.get(first, key))
        x.plot(omega, d[key]["kappa"][0], color=INK, linewidth=1.4, label="κ₁/κ₂, no data involved")
        for k, (pulse, label, colour) in enumerate((("in", "ingoing pulse", BLUE), ("out", "outgoing pulse", ORANGE), ("kick", "impulsive pulse", AQUA))):
            x.plot(omega[2*k::6], np.array(d[key][pulse]["modulus"])[2*k::6], color=colour, marker="o", **RING, label=label)
        worst = max(max(d[key][p]["|ratio/kappa - 1|"]) for p in ("in", "out", "kick"))
        note(x, f"largest deviation at 40 frequencies: {worst:.0e}", (.98, .97), ha="right", va="top")
        x.set(yscale="log", xlabel="frequency ω (1/M)", ylim=(.18, 9))
        x.set_yticks([.2, .5, 1, 2, 5], ["0.2", "0.5", "1", "2", "5"])
    ax[0].set_ylabel("|ratio of the two residuals|")
    ax[0].legend(loc="lower right")
    finish(fig, "transfer")


FIGURES = {f.__name__: f for f in (moments, logarithm, equal_response, tails, evidence, transfer)}

if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        FIGURES[name]()
