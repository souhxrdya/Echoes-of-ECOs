"""The figures, from the stored results only.  python plots.py [NAME ...]"""
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                             # noqa: E402

from store import HERE, load                                                # noqa: E402  before numpy
import numpy as np                                                          # noqa: E402

BLUE, ORANGE, AQUA, INK, SOFT, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Segoe UI", "Arial", "DejaVu Sans"], "font.size": 9.5, "axes.edgecolor": "#bdbdbd",
                     "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT, "text.color": INK, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": .8, "axes.axisbelow": True,
                     "lines.linewidth": 2, "lines.solid_capstyle": "round", "legend.frameon": False, "axes.titlesize": 10.5, "axes.titlelocation": "left",
                     "xtick.minor.size": 0, "ytick.minor.size": 0, "axes.formatter.use_mathtext": True})
DASH = dict(color=SOFT, linewidth=1.5, dashes=(4, 2.7), zorder=1.5)
RING = dict(markeredgecolor="white", markeredgewidth=1.1, linestyle="none")


def note(ax, text, xy, coords="data", **more):
    ax.annotate(text, xy, xycoords=coords, **{"color": SOFT, "fontsize": 8.5, **more})


def finish(fig, name):
    path = HERE/"figures"/f"{name}.png"
    path.parent.mkdir(exist_ok=True)
    fig.savefig(path, dpi=170, facecolor="white")
    plt.close(fig)
    print("wrote", path.relative_to(HERE))


def heat():
    """What an object without a horizon takes from a passing body: in packets, on average as much as a hole."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.4), layout="constrained", width_ratios=(1.15, 1))
    w, hole, hard, soft, lines = np.array(load("heating_stairs")["rows"]).T
    for y, color, name in ((hard, BLUE, "surface that reflects like a wall"), (soft, ORANGE, "soft surface: reflects with the other sign"), (hole, INK, "black hole")):
        a.plot(w, y, color=color, linewidth=1.6 if y is hole else 2, label=name)
    a.plot(w, lines, color=INK, linewidth=1, dashes=(1, 2.4))
    a.legend(loc="upper left")
    a.set(xlabel="frequency of the wave, 2Ω M", ylabel="energy taken so far, in units of M (μ/M)²", xlim=(w[0], w[-1]), ylim=(0, None), title="solved in time, surfaces 300 M deep; dots: sum over lines")
    x = np.linspace(.35, 17, 300)
    b.semilogy(x, 2*np.exp(-x)/(1 - np.exp(-x)), **DASH)
    note(b, "limit", (5.6, 2*np.exp(-5.6)), xytext=(6, 4), textcoords="offset points")
    depth = {"mirror at -60": 60, "mirror at -200": 200, "soft surface at -60": 60, "half of the amplitude returned at -60": 60, "gravastar, eps 1e-10": -2 - 2*np.log(1e-10)}
    for names, color, label in ((("mirror at -60", "mirror at -200"), BLUE, "walls"), (("soft surface at -60", "half of the amplitude returned at -60"), ORANGE, "soft surface; half of the amplitude returned"),
                                (("gravastar, eps 1e-10",), AQUA, "gravastar")):
        p = np.array([(2*r["width"]*depth[r["object"]], abs(r["average"] - 1)) for r in load("heating_average") if r["object"] in names])
        b.semilogy(p[:, 0], p[:, 1], "o", ms=7, color=color, label=label, **RING)
    b.set(xlabel="2 × width of the average × depth of the surface", ylabel="|average heating / heating of the hole - 1|", xlim=(0, 17), ylim=(3e-8, 9), title="averaged over frequency, nothing is left of the difference")
    b.legend(loc="lower left", fontsize=8.5)
    finish(fig, "heat")


def tide():
    """The static tide as a sum of replayed pulses, and the Love number against frequency."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.3), layout="constrained")
    s = load("tides_switch")
    t, k = np.array(s["rows"]).T
    a.plot(t, k*1e3, color=BLUE)
    a.axhline(s["static k"]*1e3, color=ORANGE, linewidth=1.6)
    note(a, "static Love number", (60, s["static k"]*1e3), xytext=(0, 5), textcoords="offset points", color=INK)
    a.set(xlabel="time in M", ylabel="response to the tide, 1000 k", xlim=(0, 5400), title="a tide is switched on around a wall 400 M deep")
    x = np.linspace(.02, 2.95, 400)
    b.plot(x, -x/np.tan(x), color=INK, linewidth=1.4)
    note(b, "-ωL cot ωL", (2.62, 4.5), xytext=(-6, 0), textcoords="offset points", ha="right", color=INK)
    for name, color, size in (("mirror", BLUE, 11), ("gravastar", AQUA, 7.5), ("wormhole", ORANGE, 4.5)):
        r = [q for q in load("tides_range") if q["object"] == name and q["w L"] < 3]
        b.plot([q["w L"] for q in r], [complex(q["k"]).real/abs(q["k static"]) if not isinstance(q["k"], list) else q["k"][0]/abs(q["k static"]) for q in r], "o", ms=size, color=color,
               label={"mirror": "wall", "gravastar": "gravastar", "wormhole": "wormhole"}[name], **RING)
    b.axhline(-1, **DASH)
    note(b, "used in published forecasts: constant", (2.95, -1), xytext=(0, -12), textcoords="offset points", ha="right")
    b.axhline(0, color="#bdbdbd", linewidth=.8, zorder=1)
    b.set(xlabel="ωL    (2L: delay of the first echo)", ylabel="Love number / |static value|", xlim=(0, 3), ylim=(-1.7, 6), title="the tidal response changes sign within the band of one echo")
    b.legend(loc="upper left")
    finish(fig, "tide")


def friction():
    """What friction in the shell does to the slow tide."""
    fig, ax = plt.subplots(figsize=(6.6, 4.2), layout="constrained")
    rows = [q for q in load("tides_friction")["rows"] if q["R"] == .01 and q["eps"] == 1e-8]
    number = lambda v: complex(*v) if isinstance(v, list) else complex(v)    # noqa: E731
    x = np.geomspace(1e-4, .3, 300)
    law = x/(x + .01j)                                                      # k/k0 = -i w L/(R - i w L)
    ax.plot(x, law.real, color=INK, linewidth=1.4)
    ax.plot(x, -law.imag, color=INK, linewidth=1.4, dashes=(4, 2.7))
    for name, color, size in (("gravastar", BLUE, 9), ("wormhole", ORANGE, 5)):
        r = [q for q in rows if q["object"] == name]
        y, z = np.array([q["w L"] for q in r]), np.array([number(q["k over static k without friction"]) for q in r])
        ax.plot(y, z.real, "o", ms=size, color=color, label=name, **RING)
        ax.plot(y, -z.imag, "o", ms=size, color=color, **RING)
    ax.axvline(.01, color="#bdbdbd", linewidth=1, zorder=1)
    note(ax, "ωL = R", (.01, 1.02), xytext=(4, 0), textcoords="offset points")
    note(ax, "static tide", (.12, .9), color=INK, ha="center")
    note(ax, "energy taken", (.0009, .16), color=INK, ha="center")
    ax.set(xscale="log", xlabel="ωL    (2L: delay of the first echo)", ylabel="tidal response / static value without friction", ylim=(-.03, 1.09), xlim=(8e-5, .4),
           title="friction R = 0.01 (1 for a hole): below ω = R/L the tide turns into heat")
    ax.legend(loc="center left")
    finish(fig, "friction")


def passage():
    """One line, crossed by an orbit that feels its own loss."""
    p = load("heating_passage")
    mu, fig = np.array(p["mu"]), None
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.3), layout="constrained")
    a.loglog(mu, p["share"]["0.0"], color=INK, linewidth=1.4, label="0")
    for g, color, name in (("0.1", BLUE, "0.1"), ("1.0", ORANGE, "1"), ("10.0", AQUA, "10")):
        a.loglog(mu, p["share"][g], color=color, label=name)
        a.loglog(mu, p["share if every line were in its steady state"][g], color=color, linewidth=1.3, dashes=(4, 2.7))
    a.legend(loc="lower left", title="half-width of the line / √(dω/dt)\ndashed: steady state assumed", title_fontsize=8.5, alignment="left")
    a.set(xlabel="strength of the line,  μ = (F_H/F_inf) D / √(dω/dt)", ylabel="energy taken / F_H D / (dω/dt)", ylim=(.01, 1.4), title="an orbit at rest: how much of its heat a line delivers")
    g, c = np.array(p["half-width"]), np.array(p["|mu| above which the orbit is caught"])
    b.fill_between(g, c, 10, color=BLUE, alpha=.12, linewidth=0)
    b.plot(g, c, color=BLUE)
    b.plot(g, np.pi*g, **DASH)
    b.plot([0], [2*np.pi*.1686], "o", ms=8, color=ORANGE, clip_on=False, zorder=5, **RING)
    note(b, "caught at the line", (.6, 6.8), color=INK, fontsize=10)
    note(b, "passes, delayed", (2.05, 2.6), color=INK, fontsize=10)
    note(b, "steady state", (.95, 2.1))
    note(b, "dot: published for boson clouds", (.26, .3))
    b.set(xlabel="half-width of the line / √(dω/dt)", ylabel="strength |μ|", xlim=(0, 3), ylim=(0, 9), title="a rotating object that gives energy to the orbit")
    finish(fig, "passage")


def inspiral():
    """What a fit with the usual formulas finds."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.3), layout="constrained")
    for q, color, name in ((3e-5, BLUE, "3·10$^{-5}$"), (1e-5, ORANGE, "10$^{-5}$"), (3e-6, AQUA, "3·10$^{-6}$")):
        r = [x for x in load("inspiral_depth") if x["q"] == q]
        a.plot([x["l = m = 2 lines passed"] for x in r], [x["fitted heating"] for x in r], "o", ms=6, color=color, label=f"mass ratio {name}", **RING)
    a.axhline(1, color=INK, linewidth=1.3)
    a.axhline(0, **DASH)
    note(a, "black hole", (12.8, 1), xytext=(0, 5), textcoords="offset points", ha="right", color=INK)
    note(a, "no heating", (12.8, 0), xytext=(0, -12), textcoords="offset points", ha="right")
    a.set(xlabel="number of lines the orbit passes", ylabel="heating found by the fit / heating of the hole", xlim=(-.4, 13), title="144 perfectly reflecting surfaces")
    a.legend(loc="lower right")
    rows = load("inspiral_reflectivity")
    for eps, color, name in ((1e-20, BLUE, "ε = 10$^{-20}$"), (1e-44, ORANGE, "ε = 10$^{-44}$")):
        r = [x for x in rows if x["eps"] == eps]
        b.loglog([x["|K|"] for x in r], [abs(x["at the end"]) for x in r], "o-", ms=6, color=color, label=name, markeredgecolor="white", markeredgewidth=1.1)
    r = [x for x in rows if x["eps"] == 1e-44 and x["|K|"] < 1]
    b.loglog([x["|K|"] for x in r], [abs(x["(1 - |K|^2) F_H, at the end"]) for x in r], **DASH)
    note(b, "usual formula,\nheating (1 - |K|²)", (.02, .022), ha="left", va="top")
    b.set(xlabel="reflected amplitude |K|", ylabel="phase against the black hole in rad", ylim=(5e-5, 400), title="mass ratio 10$^{-5}$, 6·10$^6$ M long")
    b.legend(loc="upper left")
    finish(fig, "inspiral")


def rotating():
    """Orbits held by a rotating object."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.4), layout="constrained")
    rows = [r for r in load("inspiral_caught") if r["a"] == .7 and r["eps"] == 1e-10]
    t, w = np.array(rows[0]["path, hole"]).T
    for (q, k), color, wide in (((1e-4, .997), ORANGE, 5.5), ((1e-6, .98), AQUA, 3.2), ((1e-6, .997), BLUE, 2)):
        r = next(r for r in rows if r["q"] == q and r["|K|"] == k)
        name = f"{100*(1 - k):.1f} % lost, mass ratio 10$^{{{round(np.log10(q))}}}$: " + ("caught" if r["caught"] else "passes")
        a.plot(*np.array(r["path"]).T, color=color, linewidth=wide, label=name)
    a.plot(t, w, color=INK, linewidth=1.1, label="black hole")
    a.legend(loc="upper left", title="amplitude lost at every reflection", title_fontsize=8.5, alignment="left")
    a.set(xlabel="time / duration of the inspiral into the hole", ylabel="frequency of the wave, 2Ω M", xlim=(0, 1.6), title="spin 0.7, surface at 1 + 10$^{-10}$ horizon radii")
    table = load("inspiral_rotating")
    for spin, color in ((.5, AQUA), (.7, BLUE), (.9, ORANGE)):
        r = [x for x in table if x["a"] == spin]
        rr, top, low = (np.array([x[k] for x in r]) for k in ("r", "largest 1 - |K| that can hold the orbit", "returned amplitude: least 1 - |K| that is stable"))
        b.fill_between(rr, low, np.maximum(top, low), where=top >= low*.999, color=color, alpha=.18, linewidth=0, interpolate=True)
        b.semilogy(rr, top, color=color)
        b.semilogy(rr, low, color=color, linewidth=1.3, dashes=(4, 2.7))
        note(b, f"spin {spin}", (rr[0], top[0]), xytext=(4, 7), textcoords="offset points", color=INK)
    note(b, "dashed: below, the object is unstable by itself", (10, 3.6e-5), ha="right", va="top")
    b.set(xlabel="radius of the orbit in M", ylabel="1 - |K|: share of the amplitude that is lost", xlim=(2, 10), ylim=(2e-5, .12), title="absorption for which slow inspirals are held (shaded)")
    finish(fig, "rotating")


FIGURES = {f.__name__: f for f in (heat, tide, friction, passage, inspiral, rotating)}

if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        FIGURES[name]()
