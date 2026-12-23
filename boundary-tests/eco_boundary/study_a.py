"""Study A: a black hole and a gravastar that share one complex frequency.  Commands: pair, signals, matrix, mass, family, imitate.

All physical quantities are in units of the black hole's mass.  The gravastar has mass eta.
"""
import sys
from functools import lru_cache

import numpy as np

from . import STUDY, evolve as E, fits as Q, frequency as F, static as S
from .study_c import load, save

R_IN, R_OUT = float(S.r_of_x(55.)), float(S.r_of_x(95.))
# pulse family: shape parameters in black-hole units; the first one is the seen E0 pulse, the others are withheld
PULSES = {"E0": ("gauss", 55., 4., 0.), "bump": ("bump", 55., 12., 0.), "packet": ("gauss", 55., 6., .55),
          "narrow": ("gauss", 55., 2., 0.), "wide": ("gauss", 55., 7., 0.), "closer": ("gauss", 45., 4., 0.)}
EARLY, RING, LATE, ALL = (-20., 15.), (20., 80.), (85., 130.), (-20., 130.)


def quality(z):
    return z.real/(-2*z.imag)


def pair():
    row = load("a_pair")
    return row["C"], row["eta"]


def cmd_pair(_):
    """The pair from this study's own pole solver, continuation of the branch and the neighbouring poles."""
    hole, _ = F.pole(("BH",), .3737 - .0890j)
    z, track = .45020 - .111j, []
    for c in np.arange(.40, .4401, .005):                                  # continuation from the library's entry 0.40
        z, _ = F.pole(("GS", float(c)), z)
        track.append([float(c), z.real, z.imag, quality(z)])
    z = complex(track[1][1], track[1][2])                                    # secant iteration on the quality factor
    a, fa, b, fb = track[0][0], track[0][3] - quality(hole), track[1][0], track[1][3] - quality(hole)
    while abs(b - a) > 1e-14:
        a, fa, b = b, fb, b - fb*(b - a)/(fb - fa)
        z, step = F.pole(("GS", b), z)
        fb = quality(z) - quality(hole)
        if fb == fa:
            break
    c = b
    eta = z.real/hole.real
    near = {}
    for obj, scale in ((("BH",), 1.), (("GS", c), eta)):
        p, count, _ = F.find_poles(obj, re=(.05, 1.2), im=(-.62, .02) if obj[0] == "GS" else (-.52, .02))
        near[obj[0]] = {"native": [[q.real, q.imag] for q in p], "common_units": [[q.real/scale, q.imag/scale] for q in p],
                        "found": len(p), "count": round(count)}
    save("a_pair", {"C": c, "eta": eta, "z_BH": [hole.real, hole.imag], "z_GS": [z.real, z.imag], "last_step": step,
                    "mismatch_common": abs(z/eta - hole), "continuation": track, "poles": near})
    print(c, eta, abs(z/eta - hole), near)


# ------------------------------------------------------------------------------------------------- signals
def pulse(which, mass, centre_shift=0.):
    kind, centre, width, carrier = PULSES[which] if isinstance(which, str) else which
    x = float(S.x_of_r(S.r_of_x(centre + centre_shift)/mass))
    if kind == "bump":
        return F.bump(x, width/mass)
    return F.gaussian(x, width/mass, carrier*mass, reach=min(9., (x - 2.)/(width/mass)))


@lru_cache(maxsize=None)
def signal(obj, mass, which, h0=.05, t_end=330.):
    """Total field at areal radius R_OUT (convention b: equal areal radii, equal pulse in tortoise length), extrapolated in h."""
    src, x_o = pulse(which, mass), float(S.x_of_r(R_OUT/mass))
    h = E.nested_step(obj, h0)
    t, y = E.evolve(obj, src, x_o, h, t_end/mass)
    _, y2 = E.evolve(obj, src, x_o, h/2, t_end/mass)
    return mass*t, (4*y2[::2][:len(y)] - y)/3


@lru_cache(maxsize=None)
def spline(obj, mass, which):
    return Q.spline(*signal(obj, mass, which))


def peak(f):
    t = np.arange(90., 250., .05)
    return float(t[np.nanargmax(np.abs(f(t)))])


def compare(y, templates, tp=None):
    """Fit in the ringdown window, freeze, predict the early and late windows; also on the common normalisation."""
    tp = peak(y) if tp is None else tp
    w = {k: Q.window(tp + a, tp + b) for k, (a, b) in dict(early=EARLY, ring=RING, late=LATE, all=ALL).items()}
    norm = {k: float(np.sum(y(v)**2)) for k, v in w.items()}
    minima = Q.fit(y, templates, w["ring"])
    best = minima[0]
    out = {"peak": tp, "E_ring": best["E"], "k": best["k"], "d": best["d"], "bound": best["bound"], "minima": minima}
    for k in ("early", "late"):
        out[f"E_{k}"] = Q.predict(y, templates, w[k], best["d"], best["k"])
        out[f"E_{k}_common"] = out[f"E_{k}"]*norm[k]/norm["all"]
        if len(templates) == 1:
            out[f"E_{k}_range"] = Q.consistent(y, templates, w["ring"], w[k], best["E"])
        out[f"E_{k}_own_fit"] = Q.fit(y, templates, w[k])[0]["E"]
    out["E_ring_common"] = best["E"]*norm["ring"]/norm["all"]
    joint = Q.fit(y, templates, w["all"])[0]
    out["E_joint"], out["joint_k"], out["joint_d"] = joint["E"], joint["k"], joint["d"]
    out["E_no_fit"] = Q.predict(y, templates[:1], w["all"], 0., [1.])
    return out


def cmd_signals(_):
    """Convention a, b, c for the seen pair, time domain against frequency domain, grid by grid; residue prediction of k and d."""
    c, eta = pair()
    t = np.arange(100., 300., .5)
    out, table = {}, {"t": t.tolist()}
    e0 = F.gaussian()
    runs = {"BH": (("BH",), 1., e0, 95.), "GS a": (("GS", c), eta, e0.scaled(1/eta), 95/eta),
            "GS b": (("GS", c), eta, pulse("E0", eta), float(S.x_of_r(R_OUT/eta)))}
    fd, levels, amp = {}, {}, {}
    for label, (obj, m, src, x_o) in runs.items():
        fd[label] = F.signal(obj, src, x_o, t/m)
        levels[label] = []
        for h0 in (.1, .05, .025):
            h = E.nested_step(obj, h0)
            levels[label].append(Q.spline(*(lambda a, b: (m*a, b))(*E.evolve(obj, src, x_o, h, 330/m))))
        y = [f(t) for f in levels[label]]
        extrapolated = (4*y[2] - y[1])/3
        z = complex(*load("a_pair")["z_BH" if obj[0] == "BH" else "z_GS"])
        amp[label] = F.amplitudes(obj, src, x_o, z)[0]
        out[label] = {"max_abs": float(np.abs(fd[label]).max()), "grid_vs_frequency": [float(np.abs(v - fd[label]).max()) for v in y],
                      "extrapolated_vs_frequency": float(np.abs(extrapolated - fd[label]).max()), "amplitude": [amp[label].real, amp[label].imag]}
        table[label] = fd[label].tolist()
        print(label, out[label])
    zb = complex(*load("a_pair")["z_BH"])
    for conv in "ab":
        q = amp["BH"]/amp[f"GS {conv}"]
        options = [((np.angle(q) + n*np.pi)/zb.real, n) for n in range(-3, 4)]
        out[f"residue prediction {conv}"] = [{"d": d, "k": float((-1)**n*abs(q)*np.exp(zb.imag*d))} for d, n in options if abs(d) <= 5]
        rows = []
        for i in range(3):
            y, x = levels["BH"][i], levels[f"GS {conv}"][i]
            f = Q.fit(y, [x], Q.window(170, 230))[0]
            rows.append({"E": f["E"], "k": f["k"][0], "d": f["d"], "locked": Q.predict(y, [x], Q.window(130, 170), f["d"], f["k"])})
        out[f"pilot windows {conv}"] = rows
        print(conv, out[f"residue prediction {conv}"], rows)
    # convention c: the same incident waveform at the reference radius
    w = F.half_grid(2.2, 2*np.pi/1600)
    s = np.sqrt(2*np.pi)*4*np.exp(-8*w**2)
    tt = np.arange(60., 420., .07)
    spec = {"BH": F.transfer(("BH",), 1., w, R_IN, R_OUT)*s, "GS": F.transfer(("GS", c), eta, w, R_IN, R_OUT)*s}
    y = {k: Q.spline(tt, F.to_time(v, w, tt)) for k, v in spec.items()}
    turned = {k: Q.spline(tt, F.to_time(-1j*v, w, tt)) for k, v in spec.items()}
    for a, b in (("BH", "GS"), ("GS", "BH")):
        out[f"convention c: {a} fitted by {b}"] = {"N1": compare(y[a], [y[b]]), "N2 phase free": compare(y[a], [y[b], turned[b]])}
        for k, v in out[f"convention c: {a} fitted by {b}"].items():
            print("c", a, "by", b, k, {q: v[q] for q in ("E_ring", "E_early", "E_late", "E_joint", "k", "d")})
    refl = F.reflection(("BH",), w)
    out["energy returned by BH"] = float(np.sum(abs(refl*s)**2)/np.sum(abs(s)**2))
    table["BH c"], table["GS c"] = y["BH"](t).tolist(), y["GS"](t).tolist()
    save("a_signals", out)
    save("a_waveforms", table)


def cmd_matrix(part):
    """Every ordered pair of (object, pulse); ``part`` selects targets 0-3 so that four processes share the work."""
    import json
    c, eta = pair()
    bodies = {"BH": (("BH",), 1.), "GS": (("GS", c), eta)}
    keys = [(b, p) for b in bodies for p in PULSES]
    rows = {}
    for b, p in keys[int(part)::4]:
        y = spline(*bodies[b], p)
        for b2, p2 in keys:
            r = compare(y, [spline(*bodies[b2], p2)])
            rows[f"{b}:{p}|{b2}:{p2}"] = {k: v for k, v in r.items() if k != "minima"}
        if p in ("E0", "bump"):
            for other in (.396, .412):
                z, _ = F.pole(("GS", other), complex(*load("a_pair")["z_GS"]))
                m = z.real/load("a_pair")["z_BH"][0]
                rows[f"{b}:{p}|GS{other}:{p}"] = {k: v for k, v in compare(y, [spline(("GS", other), m, p)]).items() if k != "minima"}
        print(b, p, flush=True)
    (STUDY/"runs"/f"matrix-{part}.json").write_text(json.dumps(rows))


def cmd_collect(_):
    import json
    rows = {}
    for p in sorted((STUDY/"runs").glob("matrix-*.json")):
        rows.update(json.loads(p.read_text()))
    decision = {}
    for y_body, x_body in (("BH", "GS"), ("GS", "BH")):
        for p in PULSES:
            r = rows[f"{y_body}:{p}|{x_body}:{p}"]
            controls = {k: v for k, v in rows.items() if k.startswith(f"{y_body}:{p}|{y_body}:") and not k.endswith(f":{p}")}
            allowed = {k.split("|")[1]: v["E_early"] for k, v in controls.items() if v["E_ring"] <= r["E_ring"]}
            decision[f"{y_body} by {x_body}, {p}"] = {
                "E_ring": r["E_ring"], "E_early": r["E_early"], "controls_with_smaller_ring_error": allowed,
                "largest_control_early_error": max(allowed.values(), default=None),
                "signature_of_interior": (not allowed) or r["E_early"] > max(allowed.values())}
            print(f"{y_body} by {x_body} {p:7s} ring {r['E_ring']:.3%} early {r['E_early']:.1%} late {r['E_late']:.1%} | controls", {k: f"{v:.0%}" for k, v in allowed.items()})
    save("a_matrix", {"pairs": rows, "decision": decision})


def cmd_mass(part):
    """N3: the template's mass is free inside a prior around the pole-matched value (convention b)."""
    import json
    c, eta = pair()
    y_body, x_body = (("BH",), 1.), (("GS", c), eta)
    if part == "1":
        y_body, x_body = x_body, y_body
    out = {}
    for label, template in (("other object", x_body), ("same object", y_body)):
        for source in ("E0", "bump"):                                       # the target always has the E0 pulse
            y = spline(*y_body, "E0")
            rows = []
            for f in np.unique(np.round(np.concatenate((np.linspace(.75, 1.25, 26), np.linspace(.95, 1.05, 11), np.linspace(.99, 1.01, 9))), 6)):
                r = compare(y, [spline(template[0], template[1]*float(f), source)])
                rows.append([float(f), r["E_ring"], r["E_early"], r["E_late"], r["d"], r["k"][0]])
            rows = np.array(rows)
            best = {}
            for prior in (0., .01, .05, .25):
                sel = rows[np.abs(rows[:, 0] - 1) <= prior + 1e-9]
                i = sel[np.argmin(sel[:, 1])]
                near = sel[sel[:, 1] <= 2*i[1]]
                best[str(prior)] = {"mass_factor": i[0], "E_ring": i[1], "E_early": i[2], "E_late": i[3], "early_range": [near[:, 2].min(), near[:, 2].max()]}
            out[f"{label}, {source} pulse"] = {"scan": rows.tolist(), "best": best}
            print(part, label, source, best, flush=True)
    (STUDY/"runs"/f"mass-{part}.json").write_text(json.dumps(out))


def cmd_family(part):
    """Joint fit of the whole signal by one object with a Gaussian pulse of free width, gain and start time."""
    import json
    c, eta = pair()
    bodies = {"BH": (("BH",), 1.), "GS": (("GS", c), eta)}
    y_body, x_body = (("GS", "BH"), ("BH", "GS"), ("BH", "BH"), ("GS", "GS"))[int(part)]
    out = {}
    for p in ("E0", "bump", "packet"):
        y = spline(*bodies[y_body], p)
        tp = peak(y)
        rows = [[wd, Q.fit(y, [spline(*bodies[x_body], ("gauss", 55., wd, 0.))], Q.window(tp + ALL[0], tp + ALL[1]))[0]["E"]]
                for wd in np.round(np.arange(1.5, 7.01, .25), 3).tolist()]
        i = min(rows, key=lambda r: r[1])
        out[p] = {"width": i[0], "E_joint": i[1], "scan": rows}
        print(y_body, "by", x_body, p, i, flush=True)
    (STUDY/"runs"/f"family-{y_body}-{x_body}.json").write_text(json.dumps(out))


# ------------------------------------------------------------------------------------------------- free incident waveform
STEP = 1.                                                                   # spacing of the cubic B-splines in M


def imitation(target, response, lo, hi, budgets):
    """Smallest relative error over all incident waveforms supported on [lo, hi] with energy at most budget x reference.

    ``response(lag)`` is the template object's output for one incident B-spline.  Minimises error + lambda * energy.
    """
    t, y, reference = target
    tau = np.arange(lo, hi + .5*STEP, STEP)
    a = response(t[:, None] - tau[None, :])
    n = len(tau)
    gram = sum(np.diag(np.full(n - abs(k), v*STEP), k) for v, ks in ((151/315, (0,)), (397/1680, (-1, 1)), (1/42, (-2, 2)), (1/5040, (-3, 3)))
               for k in ks if abs(k) < n)
    low = np.linalg.cholesky(gram)
    u, sv, _ = np.linalg.svd(np.linalg.solve(low, a.T).T, full_matrices=False)
    c, total = u.T @ y, float(y @ y)
    rest = total - float(c @ c)
    lam = 10.**np.arange(-10, 1.01, .05)[:, None]
    energy = np.sum((sv*c/(sv**2 + lam))**2, axis=1)/reference
    error = (rest + np.sum((lam*c/(sv**2 + lam))**2, axis=1))/total
    return [float(error[energy <= b].min()) if np.any(energy <= b) else None for b in budgets]


def cmd_imitate(part):
    import json
    c, eta = pair()
    z_star = complex(*load("a_pair")["z_GS"])
    compactness = [c, .396, .412, .44, .47, .49]
    chosen = compactness[int(part)::3]
    w = F.half_grid(2.2, 2*np.pi/1600)
    s = np.sqrt(2*np.pi)*4*np.exp(-8*w**2)                                  # incident pulse exp(-t^2/32), energy 4 sqrt(pi)
    basis = np.sinc(w*STEP/2/np.pi)**4*STEP
    lag = np.arange(-260., 460., .125)
    t = np.arange(130., 281., .5)
    hole = F.transfer(("BH",), 1., w, R_IN, R_OUT)
    out = {}
    for comp in chosen:
        z = z_star
        for q in np.linspace(c, comp, 1 + int(np.ceil(abs(comp - c)/.01)))[1:]:
            z, _ = F.pole(("GS", float(q)), z)
        m = z.real/load("a_pair")["z_BH"][0]
        star = F.transfer(("GS", comp), m, w, R_IN, R_OUT)
        kernel = {k: Q.CubicSpline(lag, F.to_time(v*basis, w, lag)) for k, v in (("BH", hole), ("GS", star))}
        seen = {k: F.to_time(v*s, w, t) for k, v in (("BH", hole), ("GS", star))}
        rows = {}
        for y, x in (("GS", "BH"), ("BH", "GS")) + ((("BH", "BH"),) if comp == c else ()):
            target = (t, seen[y], 4*np.sqrt(np.pi))
            rows[f"{y} by {x}"] = {
                "symmetric": {str(d): imitation(target, kernel[x], -d/2, d/2, (1, 2, 4, 10)) for d in (12, 16, 20, 24, 28, 32, 40, 48, 64, 96)},
                "before": {str(d): imitation(target, kernel[x], -d, 12, (1, 2, 4, 10)) for d in (12, 20, 28, 36, 48, 60)},
                "after": {str(d): imitation(target, kernel[x], -12, d, (1, 2, 4, 10)) for d in (12, 20, 28, 36, 48, 60)}}
        out[f"{comp:.9g}"] = {"mass": m, "pole": [z.real/m, z.imag/m], "budgets": [1, 2, 4, 10], "results": rows}
        print(comp, m, {k: v["symmetric"]["24"] for k, v in rows.items()}, flush=True)
    (STUDY/"runs"/f"imitate-{part}.json").write_text(json.dumps(out))


def cmd_gather(_):
    import json
    runs = STUDY/"runs"
    merge = lambda pattern: {k: v for p in sorted(runs.glob(pattern)) for k, v in json.loads(p.read_text()).items()}
    save("a_imitation", merge("imitate-*.json"))
    save("a_mass", {n: json.loads((runs/f"mass-{i}.json").read_text()) for i, n in enumerate(("BH target", "GS target"))})
    save("a_family", {p.stem[7:]: json.loads(p.read_text()) for p in sorted(runs.glob("family-*.json"))})


if __name__ == "__main__":
    globals()["cmd_" + sys.argv[1]](sys.argv[2] if len(sys.argv) > 2 else None)
