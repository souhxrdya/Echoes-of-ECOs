"""The figures, from the stored results only.  python plots.py [NAME ...]"""
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                             # noqa: E402

from store import HERE, load                                                # noqa: E402  before numpy
import numpy as np                                                          # noqa: E402

from ringing import RELAXATION, Levels                                      # noqa: E402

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


def disc():
    """What bulk viscosity can do to a slow tide."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.4), layout="constrained")
    x = np.linspace(0, np.pi, 200)
    a.plot(.5 - .5*np.cos(x), .5*np.sin(x), color=INK, linewidth=1.6)
    pts = np.array([[s[2], s[3]] for r in load("tide_disc") for s in r["sample"] if s[0] == 0 and s[4] < 5e-3])
    a.plot(pts[:, 0], pts[:, 1], "o", ms=5.5, color=BLUE, **RING)
    a.set(xlabel="Re z        (0: matter in equilibrium, 1: matter not compressed)", ylabel="Im z: loss", xlim=(-.03, 1.03), ylim=(0, .56), aspect="equal", title=f"{len(pts)} random viscosities in six relativistic stars")
    note(a, "largest loss for any viscosity", (.5, .515), ha="center", color=INK)
    r = load("tide_viscosity")["n=1 2 0.10"]
    z, xi = np.array(r["zeta"])*r["unit"]/1.38, np.array(r["imag"])*r["kappa"]*r["B"]*r["w"]**2/18/(r["w"]*r["w0"])
    keep = (z > 1e26) & (z < 1e35)
    b.loglog(z[keep], xi[keep], color=BLUE)
    line = xi[0]*z/z[0]
    k = (z > 1e26) & (line < 4e3)
    b.loglog(z[k], line[k], **DASH)
    b.axhline(1200, color=ORANGE, linewidth=1.4)
    b.set(xlabel="mean bulk viscosity in g cm$^{-1}$ s$^{-1}$", ylabel="dissipative tidal deformability Ξ", xlim=(1e26, 1e35), ylim=(1e-4, 1e4), title="a polytrope of 1.38 solar masses, M/R = 0.16, at 150 Hz")
    note(b, "upper limit from GW170817", (1.6e26, 1500), color=INK, va="bottom")
    note(b, "linear law", (3e30, 24), ha="right")
    note(b, "calculated", (3e32, .75), color=INK)
    finish(fig, "disc")


def reach():
    """Largest loss of neutron stars by reactions, against the published limit."""
    rows = load("tide_stars")
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.3), layout="constrained")
    for hybrid, color, label in ((False, BLUE, "nuclear matter, six kinds"), (True, ORANGE, "with a density jump, two kinds")):
        two = [r for r in rows if r["matter"].startswith("2 n0") == hybrid]
        L = np.array([r["Lambda"] for r in two])
        a.loglog(L, [r["Xi"]["100"] for r in two], "o", ms=7, color=color, label=label, **RING)
        b.loglog(L, [r["phase_any"]["500"] for r in two], "o", ms=7, color=color, label=label, **RING)
    a.axhline(1200, color=INK, linewidth=1.4)
    note(a, "upper limit from GW170817", (.02, 1420), coords=("axes fraction", "data"), color=INK)
    a.set(xlabel="static deformability Λ", ylabel="Ξ by bulk viscosity at 100 Hz, at most", ylim=(1e-3, 4e3), title="stars of 1 to 2 solar masses")
    b.set(xlabel="static deformability Λ", ylabel="phase shift in radians, at most", ylim=(1e-5, 3), title="any reactions, two equal stars, up to 500 Hz")
    a.legend(loc="lower right")
    finish(fig, "reach")


def front():
    """Heat and free energy of a moving boundary."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.3), layout="constrained")
    x = np.geomspace(1e-4, .9, 200)
    a.loglog(x, (2 - x)/x, color=ORANGE)
    a.axhline(1, color=BLUE)
    rows = [r for r in load("front_budget") if r["k"] == 1]
    a.loglog([r["a0"] for r in rows], [r["heat_over_published"] for r in rows], "o", ms=7, color=ORANGE, **RING)
    a.loglog([r["a0"] for r in rows], [r["heat"]/r["correct"] for r in rows], "o", ms=7, color=BLUE, **RING)
    a.set(xlabel="K charge per baryon at the boundary, a*", ylabel="heat produced / free energy supplied", ylim=(.3, 6e4), title="steady fronts")
    note(a, "published condition", (1.1e-3, 3.1e3), color=INK)
    note(a, "a neutron can enter: a* - a*²/2 = ε", (1.2e-4, 1.35), color=INK)
    d = load("front_swing")
    for law, color, text, at in (("published", ORANGE, "published condition", (2e-5, .62)), ("correct", BLUE, "a neutron can enter", (2e-5, .049))):
        r = [q for q in d["rows"] if q["law"] == law]
        b.loglog([q["e0"] for q in r], [np.hypot(*q["c"]) for q in r], color=color)
        b.loglog([q["e0"] for q in r], [np.hypot(*q["c"]) for q in r], "o", ms=7, color=color, **RING)
        note(b, text, at, color=INK)
    b.set(xlabel="amplitude of the pressure, as free energy ε", ylabel="converted part of what equilibrium asks for", ylim=(.02, 1.4), title="oscillating fronts, solved in time")
    finish(fig, "front")


def rates():
    """Conversion time against temperature."""
    rows = [r for r in load("kinetics_rates") if r["name"] == "2 n0, 0.8, H4, 1.4"]
    T = np.array([r["T"] for r in rows])
    fig, ax = plt.subplots(figsize=(8.6, 5.2), layout="constrained")
    ax.axhspan(1e-7, next(r for r in load("ringing_weights") if r["name"] == rows[0]["name"])["rapid_doubling"], color="#f2f2f2", linewidth=0)
    for key, color in (("wt_strangeness", BLUE), ("wt_blocked", ORANGE), ("wt_heat", AQUA)):
        low, high = np.array([r[key] for r in rows]).T
        ax.fill_between(T, low, high, color=color, alpha=.35, linewidth=0)
        ax.plot(T, np.sqrt(low*high), color=color)
    ax.axhline(rows[0]["wt_natural"], **{**DASH, "color": INK})
    ax.set(xscale="log", yscale="log", xlabel="temperature in K", ylabel="ωτ of the boundary for a line at 1.6 kHz", xlim=(1e6, 1e11), ylim=(1e-7, 1e13), title="conversion time over oscillation time, hybrid star of 1.4 solar masses")
    note(ax, "one neutron becomes three quarks", (2.3e7, 1e10), color=INK)
    note(ax, "strangeness has to diffuse away", (1.25e6, 1.1e3), color=INK)
    note(ax, "every particle that arrives converts", (1.5e6, 3.4), color=INK)
    note(ax, "latent heat has to flow away", (2.6e8, 1.6e-2), color=INK)
    note(ax, "friction weaker than the waves: one narrow line", (9e10, 1.7e-7), color=SOFT, ha="right")
    finish(fig, "rates")


def lines():
    """The two lines from slow to rapid conversion."""
    P = load("ringing_paths")
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.6), layout="constrained")
    name = "crust"
    two = [r for r in P if r["name"] == name]
    w = next(r for r in load("ringing_weights") if r["name"] == name)
    level = Levels([x["z"][0] for x in w["lines"]], [x["W"][0] for x in w["lines"]], (w["wg"]*w["w0"])**2)
    for r, color in zip(two, (BLUE, ORANGE)):
        f, g = np.array(r["frequency"])*r["hertz"], np.array(r["damping"])/np.array(r["frequency"])
        a.semilogy(f, g, color=color)
        path = level.path(r["which"], RELAXATION, np.geomspace(3e3, 1e-3, 1500)/level.w[r["which"]])
        y = -path.imag/path.real
        k = (path.real > .3*level.w[0]) & (y < 3)
        a.semilogy(path.real[k]*r["hertz"], y[k], color=INK, linewidth=1, dashes=(2, 2.4), zorder=4)
        a.plot(f[0], g[0], "o", ms=8, color=color, **RING, zorder=5)
        for wt in (100, 10, 1, .1):                                          # along the stored path, which has 90 points
            at = [float(np.interp(-np.log(wt), -np.log(r["wt"]), q)) for q in (f, np.log(g))]
            if at[0] < 3500:
                a.plot(at[0], np.exp(at[1]), "o", ms=5, color=color, **RING, zorder=5)
                note(a, f"{wt:g}", (at[0], np.exp(at[1])), xytext=(6, -3), textcoords="offset points")
    i = int(np.argmax(two[0]["rapid_shares"]))
    z = two[0]["rapid"][i]
    a.plot(z[0]*two[0]["hertz"], -z[1]/z[0], "o", ms=8, color=INK, **RING, zorder=5)
    note(a, "slow", (two[0]["frequency"][0]*two[0]["hertz"], two[0]["damping"][0]/two[0]["frequency"][0]), xytext=(-8, -3), textcoords="offset points", ha="right", color=INK)
    note(a, "slow", (two[1]["frequency"][0]*two[1]["hertz"], two[1]["damping"][0]/two[1]["frequency"][0]), xytext=(8, -3), textcoords="offset points", color=INK)
    note(a, "rapid", (z[0]*two[0]["hertz"], -z[1]/z[0]), xytext=(-8, -3), textcoords="offset points", ha="right", color=INK)
    a.set(xlabel="frequency in Hz", ylabel="damping / frequency", xlim=(1900, 3600), ylim=(8e-5, 2), title="hybrid star of the crust pair; numbers: ωτ")
    text = {"polytrope": "polytrope pair", "crust": "crust pair", "heavy": "heavy pair", "2 n0, 0.8, SLy, 1.4": "hybrid, SLy", "2 n0, 0.8, H4, 1.4": "hybrid, H4"}
    for name, color, ls in zip(text, (BLUE, BLUE, BLUE, ORANGE, ORANGE), ("-", (0, (5, 1.5)), (0, (1.2, 1.4)), "-", (0, (5, 1.5)))):
        rapid = lambda q: q["rapid"][int(np.argmax(q["rapid_shares"]))][0]                                            # noqa: E731
        r = min((q for q in P if q["name"] == name), key=lambda q: abs(q["frequency"][-1]/rapid(q) - 1))             # the one that ends in the strong rapid line
        x, y = np.array([[m["wt"], m["radiated"]] for m in r["marks"]]).T
        b.loglog(x, y, color=color, ls=ls, label=text[name])
    b.set(xlabel="ωτ", ylabel="part of the energy that leaves as waves", xlim=(1e3, 1e-2), ylim=(1e-3, 1.3), title="the line that survives")
    b.legend(loc="lower left")
    finish(fig, "lines")


def sweep():
    """What an inspiral and what the ringing say about the rate."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.4), layout="constrained")
    r = next(q for q in load("ringing_sweep") if "H4" in q["name"])
    shades = {1e6: "#0f3869", 10.: "#1a5aa6", 3.: "#257de0", 1.: "#5a9ce8", .3: "#8fbcf0", 0.: "#bcd7f6"}
    for wt, color in shades.items():
        y = r["phase"][r["wt"].index(wt)]
        x = np.array(r["x"])*r["hertz"]
        a.plot(x, y, color=color)
        note(a, {1e6: "slow", 0.: "rapid"}.get(wt, f"ωτ = {wt:g}"), (x[-1], y[-1]), xytext=(6, -3), textcoords="offset points", color=INK)
    a.set(xlabel="frequency of the tide in Hz", ylabel="phase lost to matter in radians", xlim=(600, 2080), ylim=(-.02, 1.08), title="two equal hybrid stars (H4), whole inspiral up to this frequency")
    for name, ls in (("2 n0, 0.8, SLy, 1.4", "-"), ("2 n0, 0.8, H4, 1.4", (0, (5, 1.5)))):
        q = next(q for q in load("ringing_real") if q["name"] == name)
        for law, color, text in (("strangeness", BLUE, "strangeness"), ("one neutron to three quarks", ORANGE, "one neutron to three quarks")):
            rows = [v for v in q["rows"] if v["law"] == law][::2]            # the weaker line, that of the boundary
            b.loglog([v["T"] for v in rows], [(-v["z"][1]/v["z"][0])/(-v["start"][1]/v["start"][0]) for v in rows], "o", ms=6, color=color, **RING)
            b.loglog([v["T"] for v in rows], [(-v["z"][1]/v["z"][0])/(-v["start"][1]/v["start"][0]) for v in rows], color=color, ls=ls, label=f"{text}, {name.split(', ')[2]}", zorder=1.8)
    b.axhline(1, **DASH)
    b.set(xlabel="temperature in K", ylabel="damping / damping by waves alone", ylim=(.6, 5e4), title="the line of the boundary, 1293 Hz (SLy) and 1470 Hz (H4)")
    b.legend(loc="upper left")
    finish(fig, "sweep")


def foresee():
    """Predicted against calculated damping of six new stars."""
    said, found = load("foresee_prediction")["stars"], load("foresee_outcome")["stars"]
    fig, ax = plt.subplots(figsize=(5.6, 4.9), layout="constrained")
    ax.plot([3e-4, 2e-2], [3e-4, 2e-2], **DASH)
    for kind, color, label in (("relaxation", BLUE, "constant conversion time"), ("diffusion", ORANGE, "limited by diffusion")):
        x = [a[kind]["largest_damping_over_frequency"] + (a["lines"][a["survivor"]][1]/a["lines"][a["survivor"]][0] + b["rapid_waves"])/2 for a, b in zip(said, found)]
        ax.loglog(x, [b[kind]["largest_damping_over_frequency"] for b in found], "o", ms=8, color=color, label=label, **RING)
    ax.set(xlabel="predicted from the slowly converting star, waves added", ylabel="calculated", xlim=(3e-4, 2e-2), ylim=(3e-4, 2e-2), title="largest damping / frequency of the surviving line")
    ax.legend(loc="upper left")
    finish(fig, "foresee")


if __name__ == "__main__":
    for name in sys.argv[1:] or ("disc", "reach", "front", "rates", "lines", "sweep", "foresee"):
        {"disc": disc, "reach": reach, "front": front, "rates": rates, "lines": lines, "sweep": sweep, "foresee": foresee}[name]()
