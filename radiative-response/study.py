"""Calculations behind the text.  python study.py COMMAND   (results/*.json)

develop, freeze, withheld, withheld_more, freeze_second, withheld_second, freeze_third, withheld_third, tails, curves, extraction, transfer, budget,
recover, audit, old_cut, tally, show NAME"""
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

import numpy as np                                                          # noqa: E402
from mpmath import mp, mpc, mpf                                             # noqa: E402
from scipy.interpolate import make_interp_spline                            # noqa: E402

from radiation import cases, exact, measure                                 # noqa: E402
from radiation.moments import integrate, transform                          # noqa: E402

HERE = Path(__file__).parent
WORKERS = 4


def save(name, content):
    path = HERE/"results"/f"{name}.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(content, indent=1) + "\n", newline="\n")
    print("wrote", path.name, flush=True)


def load(name):
    return json.loads((HERE/"results"/f"{name}.json").read_text())


# ------------------------------------------------------------------------------------------------------- predictions
def _weights(args):
    """Static integrals of a pulse, and int D |pi|, int D |g|: the size against which precision is judged."""
    label, l = args
    pulse = cases.PULSES[label]
    terms = pulse.terms[0] + pulse.terms[1]
    x = np.linspace(min(c - 9*w for _, c, w, _ in terms), max(c + 9*w for _, c, w, _ in terms), 801)
    d = np.interp(x, x[::20], [float(exact.static(l, exact.r_of_x(mpf(t)))[2]) for t in x[::20]])
    return pulse.integrals(l), [float(np.trapz(d*np.abs(pulse(i, x)), x)) for i in (1, 0)]


def predict(objects, pulses, l=2, kind="residual"):
    """Predictions and precision targets, from static solutions only (kind "single": the complete field of one object)."""
    with ProcessPoolExecutor(WORKERS) as pool:
        weights = dict(zip(pulses, pool.map(_weights, [(p, l) for p in pulses])))
    out = {}
    for name, obj in objects.items():
        for label in pulses:
            integrals, (jp, jg) = weights[label]
            if kind == "single":
                c = cases.single(obj, integrals)
                c["target"] = {"q0": 1e-3*max(abs(c["B"]), 1)*jp, "q1": 1e-2*64/5*jp}
            else:
                c = cases.coefficients(obj, integrals, l)
                size = max(abs(c["B"]), 1)*jp, max(abs(c["alpha"]), 1)*jp + max(abs(c["B"]), 1)*jg
                c["target"] = {"q0": 1e-3*size[0], "q1": 1e-2*size[1]}
                c["finite_radius_target"] = {f"{x:g}": {f"M{k}": 1e-5*size[k]*float(exact.static(l, exact.r_of_x(mpf(x)))[2]/(2*l + 1))
                                                        for k in (0, 1)} for x in cases.OBSERVERS}
            out[f"{name} | {label}"] = c
    return out


# ------------------------------------------------------------------------------------------------------- evolutions
def _record(args):
    obj, pulses, l, options = args
    return measure.record(obj, [cases.PULSES[p] for p in pulses], l, **options)


def evolve(objects, pulses, l=2, subtract=True, pair=None, variants=measure.VARIANTS, **more):
    """name -> (first reading, second reading) of the records.  pair: also first minus second object; more: for measure.record."""
    everything = {**objects, **({"hole": ("BH",)} if subtract else {})}
    jobs = [(n, v) for v in ("time step", "elements", "slices", "base") for n in everything]
    with ProcessPoolExecutor(WORKERS) as pool:
        c = pool.submit(measure.passages, l)
        runs = dict(zip(jobs, pool.map(_record, [(everything[n], pulses, l, {**more, **variants[v]}) for n, v in jobs])))
        c = c.result()
        cases_ = {n: (n, "hole") if subtract else (n, None) for n in objects} | ({"pair": pair} if pair else {})
        work = [({v: measure.subtract(runs[a, v], runs[b, v]) if b else runs[a, v] for v in variants}, c, l)
                for a, b in cases_.values()]
        return dict(zip(cases_, pool.map(_read, work)))


def _read(args):
    runs, c, l = args
    return measure.measured({v: measure.running(r, l) for v, r in runs.items()}), measure.measured_small_s(runs, c, l)


def compare(found, predictions, pulses, l=2, reading=0):
    """Measured against predicted numbers, with the verdicts of PROTOCOL.md; reading 0: moments, 1: transform at small s."""
    out = {}
    for name, m in found.items():
        m = m[reading]
        for j, label in enumerate(pulses):
            p = predictions[f"{name} | {label}"]
            rows = {f"moment_{k}": (k, 0., None) for k in range(l)} if reading == 0 else {}
            first = l + 2 if reading == 0 else 0
            rows |= {q: (first + i, p[q], p["target"][q]) for i, q in enumerate(("q0", "q1"))}
            for i, x in enumerate(p.get("finite_radius", {})):
                for k in (0, 1):
                    rows[f"M{k} at x={x}"] = (first + 2 + 2*i + k, p["finite_radius"][x][f"M{k}"], p["finite_radius_target"][x][f"M{k}"])
            table = {}
            for key, (c, expected, target) in rows.items():
                value, bound = float(m["value"][c, j]), float(m["uncertainty"][c, j])
                table[key] = {"measured": value, "uncertainty": bound, "predicted": expected, "record_end": float(m["end"][c, j])}
                if target is not None:
                    table[key] |= {"target": target, "verdict": measure.verdict(value, bound, expected, target)}
            out[f"{name} | {label}"] = table
    return out


def show(table):
    count = {}
    for case, rows in table.items():
        for key, r in rows.items():
            miss = abs(r["measured"] - r["predicted"])
            count[r.get("verdict", "-")] = count.get(r.get("verdict", "-"), 0) + 1
            if not key.startswith("moment"):
                print(f"{case:34s}{key:11s} {r['measured']: .8e} difference {miss:.1e} uncertainty {r['uncertainty']:.1e} target {r['target']:.1e}"
                      f"  end {r['record_end']:.0f} {r['verdict']}")
    print(count)


def tally():
    """Every frozen prediction once: by which reading it was confirmed first."""
    found = {}
    for name in ("withheld", "withheld_more", "withheld_second", "withheld_third", "withheld_transform", "withheld_more_transform"):
        for part, table in load(name).items():
            for case, rows in table.items():
                for key, r in rows.items():
                    if "verdict" in r:
                        found.setdefault((", ".join(part.split(", ")[:2]), case, key), []).append(("transform" in name + part, r["verdict"]))
    count = {"confirmed as fixed in advance": 0, "confirmed with resolved time steps": 0, "confirmed by the second reading only": 0, "never within the target": 0}
    for verdicts in found.values():
        moments = [v for later, v in verdicts if not later]
        kind = 0 if moments[0] == "agreement" else 1 if "agreement" in moments else 2 if any(v == "agreement" for _, v in verdicts) else 3
        count[list(count)[kind]] += 1
        count["disagreement"] = count.get("disagreement", 0) + sum(v == "disagreement" for _, v in verdicts)
    print(len(found), "predictions", count)


def develop():
    pulses = ["in", "out", "kick", "zero"]
    predictions = predict(cases.DEVELOPMENT, pulses)
    print(f"predictions after {time.time() - start:.0f} s", flush=True)
    found = evolve(cases.DEVELOPMENT, pulses)
    save("development", {r: compare(found, predictions, pulses, reading=i) for i, r in enumerate(READINGS)})


FIRST, PAIR = ["in", "out", "kick", "zero"], ("wall -4.6 zeta=3.2", "wall -4.6 zeta=0.37")
LOSSLESS_AND_NOT = {"hole": ("BH",), **cases.WITHHELD}
OCTUPOLE = {k: cases.WITHHELD[k] for k in ("GS 0.4273", *PAIR)}


def freeze():
    """All predictions for objects that have not been evolved."""
    first = predict(cases.WITHHELD, FIRST)
    pair = {}
    for label in FIRST:
        a, b = (first[f"{n} | {label}"] for n in PAIR)
        c = {k: a[k] - b[k] for k in ("alpha", "q0", "q1", "moment_2", "moment_3_without_log", "tail", "tail_if_q0_vanishes")}
        c["finite_radius"] = {x: {m: a["finite_radius"][x][m] - b["finite_radius"][x][m] for m in ("M0", "M1")} for x in a["finite_radius"]}
        for k in ("target", "finite_radius_target"):
            c[k] = b[k]
        pair[f"pair | {label}"] = c
    save("predictions", {"object minus hole, l=2": first, "first wall minus second wall, l=2": pair,
                         "one object alone, l=2": predict(LOSSLESS_AND_NOT, ["no_impulse"], kind="single"),
                         "object minus hole, l=3": predict(OCTUPOLE, ["in", "kick"], 3)})


def committed(name):
    """The predictions must be in the history, unchanged, before anything is evolved."""
    path = f"results/{name}.json"
    known = subprocess.run(["git", "ls-files", "--error-unmatch", path], cwd=HERE, capture_output=True).returncode == 0
    if not known or subprocess.run(["git", "diff", "--quiet", "HEAD", "--", path], cwd=HERE).returncode:
        raise SystemExit(f"{path} is not committed")
    return load(name)


READINGS = ("moments", "transform at small s")


def withheld():
    p = committed("predictions")
    found = evolve(cases.WITHHELD, FIRST, pair=PAIR)
    pair = {"pair": found.pop("pair")}
    for i, name in enumerate(("withheld", "withheld_transform")):
        save(name, {"object minus hole, l=2": compare(found, p["object minus hole, l=2"], FIRST, reading=i),
                    "first wall minus second wall, l=2": compare(pair, p["first wall minus second wall, l=2"], FIRST, reading=i)})


def withheld_more():
    p = committed("predictions")
    alone = evolve(LOSSLESS_AND_NOT, ["no_impulse"], subtract=False)
    third = evolve(OCTUPOLE, ["in", "kick"], 3)
    for i, name in enumerate(("withheld_more", "withheld_more_transform")):
        save(name, {"one object alone, l=2": compare(alone, p["one object alone, l=2"], ["no_impulse"], reading=i),
                    "object minus hole, l=3": compare(third, p["object minus hole, l=3"], ["in", "kick"], 3, reading=i)})


RINGERS = {k: cases.WITHHELD[k] for k in ("WH 2.337", "wall -7.3 Dirichlet")}
OCTUPOLE_WALLS = {k: cases.DEVELOPMENT[k] for k in ("wall r=4 zeta=2", "wall r=4 zeta=0.5")}


def freeze_second():
    save("predictions_second", {"object minus hole, l=3": predict(OCTUPOLE_WALLS, ["in", "kick"], 3)})


def withheld_second():
    """Repetition with resolved ringing, and l = 3 with a stronger signal (PROTOCOL.md, section 6)."""
    p, q = committed("predictions"), committed("predictions_second")
    both = evolve(RINGERS, FIRST, stages=measure.RINGING)
    alone = evolve(RINGERS, ["no_impulse"], subtract=False, stages=measure.RINGING)
    third = evolve(OCTUPOLE_WALLS, ["in", "kick"], 3)
    save("withheld_second", {f"{part}, {r}": compare(found, prediction, pulses, l, i) for i, r in enumerate(READINGS)
                             for part, found, prediction, pulses, l in (
        ("object minus hole, l=2", both, p["object minus hole, l=2"], FIRST, 2),
        ("one object alone, l=2", alone, p["one object alone, l=2"], ["no_impulse"], 2),
        ("object minus hole, l=3", third, q["object minus hole, l=3"], ["in", "kick"], 3))})


def freeze_third():
    save("predictions_third", {"object minus hole, l=2": predict(cases.MEMBRANES, ["in", "kick"])})


def withheld_third():
    """With the usual time steps, which do not resolve the waves between surface and barrier when they are still large, and with steps <= 1."""
    p, out = committed("predictions_third")["object minus hole, l=2"], {}
    for label, stages in (("", measure.STAGES), ("resolved ringing, ", measure.RINGING)):
        found = evolve(cases.MEMBRANES, ["in", "kick"], stages=stages)
        out |= {f"object minus hole, l=2, {label}{r}": compare(found, p, ["in", "kick"], reading=i) for i, r in enumerate(READINGS)}
    save("withheld_third", out)


# ------------------------------------------------------------------------------------------------------- what survives without knowing the data
def transfer():
    """Ratio of the residuals of two objects at real frequencies for three pulses, against kappa_1/kappa_2, which contains no data."""
    names, pulses, omega = ["wall -4.6 zeta=0.37", "GS 0.4273", "WH 2.337"], ["in", "out", "kick"], np.arange(1, 41)/50
    objects = {"hole": ("BH",), **{n: cases.WITHHELD[n] for n in names}}
    jobs = [(n, v) for v in ("base", "elements") for n in objects]
    with ProcessPoolExecutor(WORKERS) as pool:
        kappa = pool.map(_kappa, [(objects[n], w) for n in names for w in omega], chunksize=10)
        runs = dict(zip(jobs, pool.map(_record, [(objects[n], pulses, 2, {"stages": measure.RINGING, **measure.VARIANTS[v]}) for n, v in jobs])))
        kappa = np.array(list(kappa)).reshape(3, -1)
    found = {}
    for n, v in jobs:
        if n != "hole":
            u, field, _, stages, _ = measure.subtract(runs[n, v], runs["hole", v])
            found[n, v] = np.array([transform(u, field[:, j], stages, -1j*omega, u[-1]) for j in range(len(pulses))])
    out = {"omega": omega.tolist()}
    for i, n in enumerate(names[1:], 1):
        ratio, other = (found[n, v]/found[names[0], v] for v in ("base", "elements"))
        out[f"{n} over {names[0]}"] = {"kappa": [abs(kappa[i]/kappa[0]).tolist(), np.angle(kappa[i]/kappa[0]).tolist()], **{
            p: {"modulus": abs(r).tolist(), "phase": np.angle(r).tolist(), "|ratio/kappa - 1|": abs(r*kappa[0]/kappa[i] - 1).tolist(),
                "change with elements": abs(o/r - 1).tolist()} for p, r, o in zip(pulses, ratio, other)}}
    save("transfer", out)


def _kappa(args):
    obj, omega = args
    with mp.workdps(25):
        return complex(exact.kernel(obj, 2, mpc(0, -mpf(float(omega)))))


def budget():
    """How small the two moments are: next to the same integral without cancellation, next to the wave of the hole, and the share of the residual's
    power int R^2 du below a frequency."""
    pulses, limits = ["in", "out", "kick"], (.02, .05, .1)
    objects = {"hole": ("BH",), **{n: cases.WITHHELD[n] for n in ("GS 0.4273", "WH 2.337", "wall -4.6 zeta=0.37")}, "wall r=4 zeta=2": ("WALL", 4., 2.)}
    options = {"stages": [(1600, .25), (3200, .5)]}                         # equal steps while anything rings
    with ProcessPoolExecutor(WORKERS) as pool:
        runs = dict(zip(objects, pool.map(_record, [(o, pulses, 2, options) for o in objects.values()])))
        j = dict(zip(pulses, pool.map(_integrals, pulses)))
    u, hole = runs["hole"][0], runs["hole"][1]
    w, points, weights = np.gradient(u), *np.polynomial.legendre.leggauss(12)
    out = {}
    for n in list(objects)[1:]:
        for i, p in enumerate(pulses):
            field, c, m = runs[n][1][:, i] - hole[:, i], cases.coefficients(objects[n], j[p]), {}
            for k, value in ((2, c["moment_2"]), (3, c["moment_3_without_log"])):
                m[f"moment {k}"] = {"value": value, "over int |u^k R|": abs(value)/float(np.sum(w*abs(u**k*field))),
                                    "over int |u^k Psi_hole|": abs(value)/float(np.sum(w*abs(u**k*hole[:, i])))}
            power, share = float(np.sum(w*field**2)), {}
            for top in limits:                                              # int |R^|^2 d omega/pi over 0 < omega < top
                spectrum = transform(u, field, options["stages"], -.5j*top*(1 + points), u[-1])
                share[f"{top:g}"] = float(np.sum(weights*abs(spectrum)**2)*top/2/np.pi)/power
            out[f"{n} | {p}"] = {**m, "int R^2 du": power, "share below omega": share}
    save("budget", out)


def recover():
    """From the stored withheld (q0, q1), second reading: B_1/B_2 and alpha_1/B_1 - alpha_2/B_2 for every pulse, without J_Pi, J_g."""
    table = {**load("withheld_transform")["object minus hole, l=2"], **load("withheld_second")["object minus hole, l=2, transform at small s"]}
    predicted, out = load("predictions")["object minus hole, l=2"], {}
    names = ["GS 0.4273", "WH 2.337", "wall -7.3 Dirichlet", PAIR[1]]
    for i, first in enumerate(names):
        for second in names[i+1:]:
            rows = {}
            for pulse in ("in", "out", "kick"):
                (a, da, b, db), (c, dc, d, dd) = ([table[f"{n} | {pulse}"][q][k] for q in ("q0", "q1") for k in ("measured", "uncertainty")]
                                                  for n in (first, second))
                rows[pulse] = {"B1/B2": a/c, "uncertainty": abs(a/c)*(abs(da/a) + abs(dc/c)), "alpha1/B1 - alpha2/B2": b/a - d/c,
                               "uncertainty of the difference": abs(db/a) + abs(b*da/a**2) + abs(dd/c) + abs(d*dc/c**2)}
            p, q = (predicted[f"{n} | in"] for n in (first, second))
            out[f"{first}, {second}"] = {"predicted": [p["B"]/q["B"], p["alpha"]/p["B"] - q["alpha"]/q["B"]], **rows}
    save("recovery", out)


# ------------------------------------------------------------------------------------------------------- late tails
def tails():
    """The field at late retarded times against the two predicted orders; no moment and no fit is involved."""
    objects = {"hole": ("BH",), "wall": ("WALL", 4., 2.), "second wall": ("WALL", 4., .5), "star": ("GS", .4273), "imitation": cases.imitation(4.)}
    pulses = ["kick", "still", "no_impulse"]
    variants = ("base", "elements", "slices")
    jobs = [(n, v) for v in variants for n in objects]
    with ProcessPoolExecutor(WORKERS) as pool:
        runs = dict(zip(jobs, pool.map(_record, [(objects[n], pulses, 2, measure.VARIANTS[v]) for n, v in jobs])))
        j = dict(zip(pulses, pool.map(_integrals, pulses)))
    un, out = measure.Universal(2), {}
    for label, first, second, pulse in (("wall - hole, kick", "wall", "hole", "kick"), ("two walls with the same B, kick", "wall", "second wall", "kick"),
                                        ("wall - hole, data without impulse on D", "wall", "hole", "still"),
                                        ("hole alone, no_impulse", "hole", None, "no_impulse"), ("star alone, no_impulse", "star", None, "no_impulse"),
                                        ("imitation - hole, kick", "imitation", "hole", "kick")):
        if second is None:
            c = cases.single(objects[first], j[pulse])
        else:
            a, b = (cases.coefficients(objects[n], j[pulse]) for n in (first, second))
            c = {q: a[q] - b[q] for q in ("q0", "q1")}
        fields = []
        for v in variants:
            u, field = runs[first, v][:2]
            field = field[:, pulses.index(pulse)] - (runs[second, v][1][:, pulses.index(pulse)] if second else 0)
            at = np.unique(np.searchsorted(runs[first, "base"][0], np.geomspace(20, 5000, 60)))
            times = runs[first, "base"][0][at]
            fields.append(make_interp_spline(u, field, k=7)(times) if v == "slices" else field[at])
        spread = sum(abs(f - fields[0]) for f in fields[1:])
        q0, q1 = c["q0"], (0. if abs(c["q1"]) < 1e-10 else c["q1"])
        out[label] = {"q0": q0, "q1": q1, "u": times.tolist(), "field": fields[0].tolist(), "spread": spread.tolist(),
                      "leading": (2*un.next*q0*times**-4. if abs(q0) > 1e-10 else un.late*q1*times**-5.).tolist(),
                      "two orders": un.tail(q0, q1, times).tolist()}
    save("tails", out)


def _integrals(label):
    return cases.PULSES[label].integrals()


# ------------------------------------------------------------------------------------------------------- records at a finite distance
def extraction():
    """The second moment in t - x of evolved records taken at r = 30, 100, 300, over (2/15) q0, next to equation (6) of DERIVATION.md."""
    radii, pulses = (30, 100, 300), ["in", "kick"]
    x = [float(exact.x_of_r(mpf(r))) for r in radii]
    objects = {"hole": ("BH",), "wall r=4 zeta=2": ("WALL", 4., 2.), "GS 0.4273": ("GS", .4273)}
    jobs = [(n, v) for v in ("base", "elements") for n in objects]
    with ProcessPoolExecutor(WORKERS) as pool:
        runs = dict(zip(jobs, pool.map(_record, [(objects[n], pulses, 2, {"observers": x, "reach": 285., **measure.VARIANTS[v]}) for n, v in jobs])))
        j = dict(zip(pulses, pool.map(_integrals, pulses)))
    out = {}
    for n in list(objects)[1:]:
        for i, p in enumerate(pulses):
            c, rows = cases.coefficients(objects[n], j[p]), []
            for k, r in enumerate(radii):
                found = []
                for v in ("base", "elements"):
                    u, _, near, stages, scri = measure.subtract(runs[n, v], runs["hole", v])
                    found.append(integrate(u + scri - x[k], near[:, k, i], stages, (2,), [1000., 1500., 2000.])[:, 0]/c["moment_2"])
                rows.append({"r": r, "ratio": found[0][1], "change with elements": abs(found[1][1] - found[0][1]),
                             "change of the end from 1000 to 2000": found[0][2] - found[0][0],
                             "equation (6)": 1 + (6*np.log(r/2) - 1 + 3*c["q1"]/c["q0"])/r})
            out[f"{n} | {p}"] = rows
    save("extraction", out)


# ------------------------------------------------------------------------------------------------------- waveforms and convergence
def curves():
    """Waveforms and truncated moments with the pulse ``in``, for the figures, and the effect of resolution."""
    strong = "wall r=4 zeta=2", "wall r=4 zeta=0.5"                         # the same static response, B = 641
    objects = {"hole": ("BH",), **{k: cases.WITHHELD[k] for k in ("GS 0.4273", "imitation r=3")}, **{k: cases.DEVELOPMENT[k] for k in strong}}
    jobs = [(n, v) for v in measure.VARIANTS for n in objects]
    steps = [(d, 1) for d in (6, 8, 10, 12, 14, 18, 22)] + [(18, h) for h in (4, 2, .5)]
    with ProcessPoolExecutor(WORKERS) as pool:
        runs = dict(zip(jobs, pool.map(_record, [(objects[n], ["in"], 2, measure.VARIANTS[v]) for n, v in jobs])))
        found = list(pool.map(_resolved, steps))
    out = {"ends": measure.ENDS.tolist()}
    differences = {**{n: (n, "hole") for n in objects if n != "hole"}, "first wall minus second wall": strong, "hole alone": ("hole", None)}
    for name, (a, b) in differences.items():
        diff = {v: measure.subtract(runs[a, v], runs[b, v]) if b else runs[a, v] for v in measure.VARIANTS}
        table = {v: measure.running(r) for v, r in diff.items()}
        u, field = diff["base"][:2]
        near = np.nonzero(u <= 260)[0][::2]
        digits = lambda x: [float(f"{v:.8g}") for v in x]
        out[name] = {"u": np.round(u[near], 8).tolist(), "field": digits(field[near, 0]),
                     "moments": [digits(row) for row in table["base"][:, :4, 0]], "coefficients": [digits(row) for row in table["base"][:, 4:6, 0]],
                     "spread": [digits(row) for row in sum(np.abs(r - table["base"]) for r in table.values())[:, :6, 0]]}
    out["resolution, GS 0.4273 minus hole"] = [{"degree": d, "time step": .25*h, **r} for (d, h), r in zip(steps, found)]
    save("curves", out)


def _resolved(args):
    """(q0, q1) at u = 600 and samples of the residual waveform, for one element degree and one factor on the time step."""
    degree, factor = args
    stages = [(int(1600/factor), .25*factor), (int(600/factor), .5*factor)]
    a, b = (measure.record(obj, [cases.PULSES["in"]], degree=degree, stages=stages) for obj in (("GS", .4273), ("BH",)))
    u, r = a[0], (a[1] - b[1])[:, 0]
    m = measure.integrate(u, r, stages, range(4), [600.])[0]
    return {"moments": m.tolist(), "q": measure.Universal(2).coefficients(*m[2:], 600.).tolist(),
            "samples": [float(v) for v in make_interp_spline(u, r, k=7)([20., 30., 40., 60., 100.])]}


# ------------------------------------------------------------------------------------------------------- the older finite-radius cases
OLD = {"GS-0.455": ("GS", .455), "WALL--13.0-0.6": ("WALL", -13., .6)}, {"WH-2.013": ("WH", 2.013)}
_FINE = {"size": 1., "degree": 26}                                           # the bump is not analytic at its ends and needs more points
AUDIT = {"base": _FINE, "elements": {"size": .8, "degree": 28}, "time step": {**_FINE, "halve": True},
         "slices": {**_FINE, "x_out": 46., "x_in": 1.2, "far": 3e5}}


def audit():
    """Formerly withheld cases of boundary-tests (compact data at 20 < x < 40, observer at 50) with this independent code; the uncertainty
    does not use the static solution.  WH 2.013 still rings at the end: its slowest mode decays by a factor e in 2e4 M."""
    found = {}
    for objects, late in zip(OLD, (2400, 6000)):                            # records of 1700 and 3500 M
        found |= evolve(objects, ["near"], variants=AUDIT, observers=(50.,), reach=25., stages=[(1600, .125), (1600, .25), (late, .5)])
    old = json.loads((HERE.parent/"boundary-tests"/"results"/"c_moments.json").read_text())
    j, w = cases.PULSES["near"].integrals(), float(exact.static(2, exact.r_of_x(mpf(50)))[2]/5)
    out = {}
    for name, obj in {**OLD[0], **OLD[1]}.items():
        c, before = cases.coefficients(obj, j), old[f"{name}|near"]
        w_, lag = w*c["J_Pi"], c["J_g"]/c["J_Pi"]
        row = {"B": c["B"], "alpha": c["alpha"], "boundary-tests": {k: before[k] for k in ("M0", "M0_uncertainty", "M1", "M1_uncertainty")}}
        for reading, m in zip(READINGS, found[name]):
            k = 6 if reading == "moments" else 2
            (b, a), (eb, ea) = (m[q][k:k+2, 0]/w_ for q in ("value", "uncertainty"))
            row[reading] = {"B": b, "B uncertainty": abs(eb), "alpha": -a - lag*b, "alpha uncertainty": abs(ea) + abs(lag*eb),
                            "record_end": float(m["end"][k, 0])}
        out[name] = row
    save("audit", out)


def old_cut():
    """The correction for the late tail in the finite-record predictions of boundary-tests, an integral along the branch cut, in units of the
    static values: number of nodes, length of the cut, distance of the path from the cut, length of the record.  Uses the code of that folder."""
    sys.path.insert(0, str(HERE.parent/"boundary-tests"))
    from eco_boundary import moments as old, study_c
    changes = {**{f"{n} nodes": {"points": n} for n in (12, 24, 40, 100)}, **{f"cut to {t}": {"top": t} for t in (.03, .06, .09, .18)},
               **{f"path at distance {d:.0e}": {"shift": d} for d in (1e-12, 1e-8, 1e-6)}, **{f"record of {e:.0f} M": {"end": e} for e in (600., 2400.)}}
    out = {}
    for obj, data in ((("GS", .455), "E0"), (("WALL", -13., .6), "near"), (("WH", 2.013), "near")):
        source, x_o = study_c.DATA[data]
        n, c = old.data_integrals(source, x_o)

        def correction(points=60, top=.12, shift=1e-300, end=1200.):
            node, weight = np.polynomial.legendre.leggauss(points)
            sigma = .5*top*(node + 1)
            jump = np.imag(old.residual_transform(obj, source, x_o, -1j*sigma + shift))
            delays, weights = old.kaiser_weights(.05, end/3, end, study_c.LONG["beta"])
            zero, first = old.tail_bias((sigma, .5*top*weight*jump/np.pi), end, delays, weights, c)
            return np.array([zero, -first])/n
        base = correction()
        out[f"{study_c.name(obj)}|{data}"] = {"60 nodes, cut to 0.12, 1200 M": base.tolist(),
                                              "change": {k: (correction(**v) - base).tolist() for k, v in changes.items()}}
    save("old_cut", out)


if __name__ == "__main__":
    start = time.time()
    command = sys.argv[1]
    if command == "show":
        for part in load(sys.argv[2]).values():
            show(part)
    else:
        {"develop": develop, "freeze": freeze, "withheld": withheld, "withheld_more": withheld_more,
         "freeze_second": freeze_second, "withheld_second": withheld_second, "freeze_third": freeze_third, "withheld_third": withheld_third,
         "tails": tails, "curves": curves, "extraction": extraction, "transfer": transfer, "budget": budget, "recover": recover, "audit": audit,
         "old_cut": old_cut, "tally": tally}[command]()
    print(f"{time.time() - start:.0f} s")
