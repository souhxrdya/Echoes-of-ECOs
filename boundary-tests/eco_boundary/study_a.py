"""Study A: a black hole and a gravastar that share one complex frequency.  Commands: pair, locus, signals, checks,
matrix 0-3, matrix 0-3:15, collect, mass <target>:<other|same>, family 0-3, imitate 0-2, gather, overtones, exact, demo.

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
    n = min(len(y), (len(y2) + 1)//2)
    return mass*t[:n], (4*y2[::2][:n] - y[:n])/3


@lru_cache(maxsize=None)
def spline(obj, mass, which):
    return Q.spline(*signal(obj, mass, which))


def peak(f):
    t = np.arange(90., 250., .05)
    return float(t[np.nanargmax(np.abs(f(t)))])


def fundamental(compactness):
    """Least-damped GS pole, followed from the matched compactness in small extrapolated steps."""
    c, _ = pair()
    z = [complex(*load("a_pair")["z_GS"])]
    path = np.linspace(c, compactness, 1 + max(1, int(np.ceil(abs(compactness - c)/.002))))
    for q in path[1:]:
        guess = z[-1] if len(z) < 2 else 2*z[-1] - z[-2]
        root = F.pole(("GS", float(q)), guess)[0]
        if abs(root - guess) > .01:
            raise ArithmeticError(f"branch jump near compactness {q}")
        z.append(root)
    known = load("poles").get(f"GS-{compactness:g}")
    if known and abs(z[-1] - complex(*known["poles"][0])) > 1e-8:
        raise ArithmeticError("the followed branch is not the least-damped pole of the catalogue")
    return z[-1]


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
            out[f"E_{k}_range"] = Q.consistent(y, templates, w["ring"], w[k], best["E"], best["d"])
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
    """Every ordered pair of (object, pulse); ``part`` selects targets 0-3 so that four processes share the work.

    "0:15" allows delays up to 15 M in every comparison instead of 5 M, so that the pulse that starts 10 M closer can be aligned.
    """
    import json
    index, _, bound = part.partition(":")
    if bound:
        Q.MAX_DELAY = float(bound)
    c, eta = pair()
    bodies = {"BH": (("BH",), 1.), "GS": (("GS", c), eta)}
    keys = [(b, p) for b in bodies for p in PULSES]
    rows = {}
    for b, p in keys[int(index)::4]:
        y = spline(*bodies[b], p)
        for b2, p2 in keys:
            r = compare(y, [spline(*bodies[b2], p2)])
            rows[f"{b}:{p}|{b2}:{p2}"] = {k: v for k, v in r.items() if k != "minima"}
        if p in ("E0", "bump"):
            for other in (.396, .412):
                z = fundamental(other)
                m = z.real/load("a_pair")["z_BH"][0]
                rows[f"{b}:{p}|GS{other}:{p}"] = {k: v for k, v in compare(y, [spline(("GS", other), m, p)]).items() if k != "minima"}
        print(b, p, flush=True)
    (STUDY/"runs"/f"matrix-{part.replace(':', '-')}.json").write_text(json.dumps(rows))


def decide(rows):
    """The decision rule of the protocol for every pulse and both fitting directions."""
    decision = {}
    for y_body, x_body in (("BH", "GS"), ("GS", "BH")):
        for p in PULSES:
            r = rows[f"{y_body}:{p}|{x_body}:{p}"]
            controls = {k: v for k, v in rows.items() if k.startswith(f"{y_body}:{p}|{y_body}:") and not k.endswith(f":{p}")}
            allowed = {k.split("|")[1]: v["E_early"] for k, v in controls.items() if v["E_ring"] <= r["E_ring"]}
            decision[f"{y_body} by {x_body}, {p}"] = {
                "E_ring": r["E_ring"], "E_early": r["E_early"], "controls_with_smaller_ring_error": allowed,
                "largest_control_early_error": max(allowed.values(), default=None),
                "outcome": "no eligible control" if not allowed else
                           "exceeds every control" if r["E_early"] > max(allowed.values()) else "within the controls"}
            print(f"{y_body} by {x_body} {p:7s} ring {r['E_ring']:.3%} early {r['E_early']:.1%} late {r['E_late']:.1%} | controls", {k: f"{v:.0%}" for k, v in allowed.items()})
    return decision


def cmd_collect(_):
    import json
    out = {}
    for label, files in (("", "matrix-?.json"), ("_delay_15", "matrix-?-15.json")):
        rows = {}
        for p in sorted((STUDY/"runs").glob(files)):
            rows.update(json.loads(p.read_text()))
        out["pairs" + label], out["decision" + label] = rows, decide(rows)
        print()
    save("a_matrix", out)


def cmd_mass(part):
    """N3: the template's mass is free inside a prior around the pole-matched value (convention b).

    ``part`` = target:template with target BH|GS and template other|same, so that four processes share the work.
    """
    import json
    c, eta = pair()
    target, which = part.split(":")
    bodies = {"BH": (("BH",), 1.), "GS": (("GS", c), eta)}
    y_body = bodies[target]
    template = bodies[target if which == "same" else {"BH": "GS", "GS": "BH"}[target]]
    y = spline(*y_body, "E0")                                               # the target always has the E0 pulse
    tp = peak(y)
    w = {k: Q.window(tp + a, tp + b) for k, (a, b) in dict(early=EARLY, ring=RING, late=LATE).items()}
    out = {}
    for source in ("E0", "bump"):
        rows = []
        for f in np.unique(np.round(np.concatenate((np.linspace(.75, 1.25, 26), np.linspace(.95, 1.05, 11), np.linspace(.99, 1.01, 9))), 6)):
            x = spline(template[0], template[1]*float(f), source)
            r = Q.fit(y, [x], w["ring"])[0]
            rows.append([float(f), r["E"]] + [Q.predict(y, [x], w[k], r["d"], r["k"]) for k in ("early", "late")] + [r["d"], r["k"][0]])
        rows = np.array(rows)
        best = {}
        for prior in (0., .01, .05, .25):
            sel = rows[np.abs(rows[:, 0] - 1) <= prior + 1e-9]
            i = sel[np.argmin(sel[:, 1])]
            near = sel[sel[:, 1] <= 2*i[1]]
            best[str(prior)] = {"mass_factor": i[0], "E_ring": i[1], "E_early": i[2], "E_late": i[3], "early_range": [near[:, 2].min(), near[:, 2].max()]}
        out[f"{target} by {which} object, {source} pulse"] = {"scan": rows.tolist(), "best": best}
        print(target, which, source, {k: [round(v[q], 5) for q in ("mass_factor", "E_ring", "E_early")] for k, v in best.items()}, flush=True)
    (STUDY/"runs"/f"mass-{target}-{which}.json").write_text(json.dumps(out))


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


def imitation(target, response, lo, hi, budgets, waveform=None):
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
    if waveform is not None:                                                # incident waveform of the best case within this budget
        i = np.flatnonzero(energy <= waveform)[np.argmin(error[energy <= waveform])]
        _, _, vt = np.linalg.svd(np.linalg.solve(low, a.T).T, full_matrices=False)
        coefficients = np.linalg.solve(low.T, vt.T @ (sv*c/(sv**2 + lam[i])))
        fine = np.arange(lo - 2, hi + 2.01, .25)
        u = np.abs(fine[:, None] - tau[None, :])/STEP
        spline3 = np.where(u < 1, 2/3 - u**2 + u**3/2, np.where(u < 2, (2 - u)**3/6, 0.))
        return {"t": fine.tolist(), "s": (spline3 @ coefficients).tolist(), "error": float(error[i]), "energy": float(energy[i])}
    return [float(error[energy <= b].min()) if np.any(energy <= b) else None for b in budgets]


def cmd_imitate(part):
    import json
    c, eta = pair()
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
        z = fundamental(comp)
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
        shape = {}
        if comp == c:
            shape = {"GS by BH": imitation((t, seen["GS"], 4*np.sqrt(np.pi)), kernel["BH"], -16, 16, None, waveform=2.),
                     "BH by GS": imitation((t, seen["BH"], 4*np.sqrt(np.pi)), kernel["GS"], -48, 12, None, waveform=2.)}
        out[f"{comp:.9g}"] = {"incident_waveforms": shape, "mass": m, "pole": [z.real/m, z.imag/m], "budgets": [1, 2, 4, 10], "results": rows}
        print(comp, m, {k: v["symmetric"]["24"] for k, v in rows.items()}, flush=True)
    (STUDY/"runs"/f"imitate-{part}.json").write_text(json.dumps(out))


def cmd_overtones(_):
    """How far back can sums of BH modes (free complex amplitudes) describe each signal?  Convention b, E0 pulse."""
    c, eta = pair()
    poles = {k: [complex(*z) for z in v["common_units"]] for k, v in load("a_pair")["poles"].items()}
    out = {}
    for body, obj, m in (("BH", ("BH",), 1.), ("GS", ("GS", c), eta)):
        y = spline(obj, m, "E0")
        tp = peak(y)
        for start in (0., 5., 10., 15., 20., 25., 30.):
            t = Q.window(tp + start, tp + 80.)
            v = y(t)
            row = {}
            for label, z in (("BH n=0", poles["BH"][:1]), ("BH n=0,1", poles["BH"][:2]), ("BH n=0,1,2", poles["BH"][:3]), ("GS n=0,1", poles["GS"][:2])):
                e = np.exp(-1j*np.outer(t - t[0], z))
                a = np.concatenate((e.real, e.imag), axis=1)
                r = v - a @ np.linalg.lstsq(a, v, rcond=None)[0]
                row[label] = float(r @ r)/float(v @ v)
            out[f"{body} from peak+{start:g}"] = row
            print(body, start, {k: f"{q:.2e}" for k, q in row.items()})
    save("a_overtones", out)


def cmd_locus(part):
    """Where in the plane (compactness, mass ratio) can a GS mode and a BH mode coincide?  part = 0 or 1 (GS branch).

    Equal frequency and equal damping fix the mass ratio twice, eta_Re(C) and eta_Im(C).  They agree where the quality
    factors agree, so each pair of branches gives isolated points and not a curve.
    """
    import json
    row, number = load("a_pair"), int(part)
    hole = [complex(*z) for z in row["poles"]["BH"]["native"]]
    z0 = complex(*row["poles"]["GS"]["native"][number])
    track = {row["C"]: z0}
    for sign, stop in ((-1, .375), (1, .485)):
        c, z = [row["C"]], [z0]
        while (stop - c[-1])*sign > 0:
            q = c[-1] + sign*(.001 if len(c) < 3 else .005)                    # two short steps start the extrapolation
            guess = z[-1] if len(c) < 2 else z[-1] + (z[-1] - z[-2])*(q - c[-1])/(c[-1] - c[-2])
            root = F.pole(("GS", q), guess)[0]
            if abs(root - guess) > .012:
                print("branch", number, "ends at", q, "step", abs(root - guess))
                break
            c.append(q)
            z.append(root)
            track[q] = root
    c = np.array(sorted(track))
    z = np.array([track[q] for q in c])
    fine = np.arange(c[0], c[-1], 1e-4)
    smooth = Q.CubicSpline(c, z)(fine)
    points = []
    for n, b in enumerate(hole):
        gap = np.abs(smooth*np.real(np.conj(smooth)*b)/np.abs(smooth)**2 - b)/abs(b)   # least |z/eta - b|/|b| over eta
        allowed = {str(q): [float(fine[gap < q].min()), float(fine[gap < q].max())] for q in (.01, .03, .1) if np.any(gap < q)}
        best = {"BH_overtone": n, "smallest_distance": float(gap.min()), "at_C": float(fine[gap.argmin()]), "C_within": allowed}
        miss = quality(z) - quality(b)
        for i in np.flatnonzero(miss[:-1]*miss[1:] <= 0):
            a, fa, d, fd, y = c[i], miss[i], c[i + 1], miss[i + 1], z[i + 1]
            for _ in range(12):
                if abs(d - a) < 1e-12 or fd == fa:
                    break
                a, fa, d = d, fd, d - fd*(d - a)/(fd - fa)
                y = F.pole(("GS", float(d)), y)[0]
                fd = quality(y) - quality(b)
            best["coincidence"] = {"C": float(d), "eta": y.real/b.real, "mismatch": abs(y*b.real/y.real - b)}
        points.append(best)
        print("GS branch", number, best)
    (STUDY/"runs"/f"locus-{part}.json").write_text(json.dumps({"C": c.tolist(), "z": [[q.real, q.imag] for q in z], "against": points}))


def cmd_checks(_):
    """Numerical null, time against frequency domain for withheld pulses, gain and delay at late times, another observer."""
    c, eta = pair()
    out = {"null": {}, "frequency": {}, "later windows": [], "observer": {}}
    bodies = {"BH": (("BH",), 1.), "GS": (("GS", c), eta)}
    x_o = lambda m, r: float(S.x_of_r(r/m))
    for name, (obj, m) in bodies.items():                                     # one signal fitted by itself on another grid
        f = []
        for h0 in (.1, .05):
            t, y = E.evolve(obj, pulse("E0", m), x_o(m, R_OUT), E.nested_step(obj, h0), 330./m)
            f.append(Q.spline(m*t, y))
        r = compare(f[1], [f[0]])
        out["null"][name] = {k: r[k] for k in ("E_ring", "E_early", "E_late", "E_joint", "k", "d")}
        print("null", name, out["null"][name], flush=True)
    t = np.arange(100., 300., .5)
    for name, (obj, m) in bodies.items():
        for which in ("bump", "packet"):
            src = pulse(which, m)
            if which == "packet":
                src = F.gaussian(float(S.x_of_r(S.r_of_x(55.)/m)), 6./m, .55*m, reach=6.4*(1 if m == 1 else .99))
            # the bump has a slowly falling spectrum and a gravastar returns all of it, so the cutoff must be high
            fd = F.signal(obj, src, x_o(m, R_OUT), t/m, **(dict(w_max=14., period=1500.) if which == "bump" else {}))
            td = spline(obj, m, which)(t)
            out["frequency"][f"{name} {which}"] = [float(np.abs(fd - td).max()), float(np.abs(fd).max())]
            print("time against frequency domain", name, which, out["frequency"][f"{name} {which}"], flush=True)
    y, x = spline(*bodies["BH"], "E0"), spline(*bodies["GS"], "E0")
    tp = peak(y)
    for a in range(20, 91, 10):
        r = Q.fit(y, [x], Q.window(tp + a, tp + a + 30))[0]
        out["later windows"].append({"start": a, "E": r["E"], "k": r["k"][0], "d": r["d"]})
        print("window from peak +", a, r["E"], r["k"][0], r["d"])
    for x_far in (75., 140.):                                                # observer in the hole's tortoise coordinate
        r_far = float(S.r_of_x(x_far))
        f = {}
        for name, (obj, m) in bodies.items():
            h = E.nested_step(obj, .05)
            q = [E.evolve(obj, pulse("bump", m), x_o(m, r_far), v, 380./m) for v in (h, h/2)]
            n = min(len(q[0][1]), (len(q[1][1]) + 1)//2)
            f[name] = Q.spline(m*q[0][0][:n], (4*q[1][1][::2][:n] - q[0][1][:n])/3)
        r = compare(f["BH"], [f["GS"]])
        out["observer"][str(x_far)] = {k: r[k] for k in ("E_ring", "E_early", "E_late", "E_joint", "k", "d")}
        print("observer", x_far, out["observer"][str(x_far)], flush=True)
    save("a_checks", out)


def cmd_exact(_):
    """The incident wave with which one object returns exactly what the other returns: S' = S T_1/T_2."""
    c, eta = pair()
    w = F.half_grid(1.5, 2*np.pi/3200)
    s = np.sqrt(2*np.pi)*4*np.exp(-8*w**2)
    trans = {"BH": F.transfer(("BH",), 1., w, R_IN, R_OUT), "GS": F.transfer(("GS", c), eta, w, R_IN, R_OUT)}
    t = np.arange(-400., 400., .25)
    size = lambda v: float(np.sum(np.abs(v)**2)/np.sum(np.abs(s)**2))
    zg = complex(*load("a_pair")["z_BH"])
    out = {"t": t[::2].tolist(), "original": F.to_time(s, w, t)[::2].tolist(), "frequency": w[::8].tolist(),
           "gain2": {k: (np.abs(v)**2)[::8].tolist() for k, v in trans.items()}, "norm2_at_observer": {k: size(v*s) for k, v in trans.items()}}
    for y, x in (("GS", "BH"), ("BH", "GS")):
        need = s*trans[y]/trans[x]
        f = F.to_time(need, w, t)
        total = np.cumsum(f**2)/np.sum(f**2)
        span = {str(q): [float(t[np.searchsorted(total, (1 - q)/2)]), float(t[np.searchsorted(total, (1 + q)/2)])] for q in (.9, .99, .999)}
        out[f"{y} by {x}"] = {"waveform": f[::2].tolist(), "energy": size(need), "contains": span,
                              "energy_below_cutoff": {str(q): size(need*(w < q)) for q in (.4, .5, .6, .7, .8, 1.)}}
        print(y, "by", x, "energy", size(need), "time containing", span, out[f"{y} by {x}"]["energy_below_cutoff"])
        if x == "GS":                                                       # poles at conj(z): growth before the pulse
            q = (t > -110) & (t < -45)
            a = np.exp(-1j*np.conj(zg)*(t[q] + 45))
            m = np.stack((a.real, a.imag), 1)
            res = f[q] - m @ np.linalg.lstsq(m, f[q], rcond=None)[0]
            out["precursor_fit_residual"] = float(res @ res)/float(f[q] @ f[q])
            print("one growing mode at the mirrored pole explains the precursor up to", out["precursor_fit_residual"])
    save("a_exact", out)


def cmd_demo(_):
    """One direct evolution: the hole driven by a longer pulse against the gravastar driven by E0 (convention b)."""
    c, eta = pair()
    star, hole = spline(("GS", c), eta, "E0"), spline(("BH",), 1., "E0")
    tp = peak(star)
    t = Q.window(tp - 40, tp + 130, .1)
    early = 12.                                                               # the composite pulse may start this much earlier
    delays = np.arange(0., 36.1, 1.5)
    a, y = np.array([hole(t + early - d) for d in delays]).T, star(t)
    gram = np.exp(-(delays[:, None] - delays[None, :])**2/64.)                # energies in units of the E0 pulse
    rows = []
    for lam in 10.**np.arange(-9, 1, .25):
        q = np.linalg.solve(a.T @ a + lam*gram, a.T @ y)
        rows.append((float(q @ gram @ q), float(np.sum((y - a @ q)**2)/np.sum(y**2)), q))
    energy, error, q = min((r for r in rows if r[0] <= 2.), key=lambda r: r[1])
    runs = [E.evolve(("BH",), pulse("E0", 1.), float(S.x_of_r(R_OUT)), h, 330., tuple(zip(delays, q))) for h in (.05, .025)]
    n = min(len(runs[0][1]), (len(runs[1][1]) + 1)//2)
    direct = Q.spline(runs[0][0][:n] - early, (4*runs[1][1][::2][:n] - runs[0][1][:n])/3)
    w = {k: Q.window(tp + u, tp + v) for k, (u, v) in dict(early=EARLY, ring=RING, late=LATE, all=ALL).items()}
    errors = {k: float(np.sum((star(v) - direct(v))**2)/np.sum(star(v)**2)) for k, v in w.items()}
    locked = compare(star, [hole])
    s = np.arange(tp - 40, tp + 130, .5)
    x = np.arange(-30., 50., .5)
    shape = lambda u: np.exp(-u**2/32)
    save("a_demo", {"energy": energy, "fit_error": error, "direct_evolution_error": errors, "delays": (delays - early).tolist(), "weights": q.tolist(),
                    "locked": {k: locked[k] for k in ("E_ring", "E_early", "E_late", "E_joint", "k", "d")}, "peak": tp, "t": s.tolist(),
                    "star": star(s).tolist(), "hole_locked": (locked["k"][0]*hole(s - locked["d"])).tolist(), "hole_new_pulse": direct(s).tolist(),
                    "pulse_t": x.tolist(), "pulse_original": shape(x).tolist(), "pulse_new": sum(v*shape(x - d + early) for d, v in zip(delays, q)).tolist()})
    print("energy", energy, "fit error", error, "direct evolution", errors, "locked", locked["E_ring"], locked["E_early"])


def cmd_gather(_):
    import json
    runs = STUDY/"runs"
    merge = lambda pattern: {k: v for p in sorted(runs.glob(pattern)) for k, v in json.loads(p.read_text()).items()}
    save("a_imitation", merge("imitate-*.json"))
    save("a_mass", merge("mass-*.json"))
    save("a_locus", {f"GS branch {p.stem[-1]}": json.loads(p.read_text()) for p in sorted(runs.glob("locus-*.json"))})
    save("a_family", {p.stem[7:]: json.loads(p.read_text()) for p in sorted(runs.glob("family-*.json"))})


if __name__ == "__main__":
    globals()["cmd_" + sys.argv[1]](sys.argv[2] if len(sys.argv) > 2 else None)
