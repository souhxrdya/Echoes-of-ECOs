"""Calculations behind the text.  python study.py develop | freeze | withheld | withheld_more | show NAME   (results/*.json)"""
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
from mpmath import mpf                                                      # noqa: E402

from radiation import cases, exact, measure                                 # noqa: E402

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
    obj, pulses, l, variant = args
    return measure.record(obj, [cases.PULSES[p] for p in pulses], l, **measure.VARIANTS[variant])


def evolve(objects, pulses, l=2, subtract=True, pair=None):
    """name -> measured columns; every variant is computed for the object and for the hole.  pair: also first minus second object."""
    everything = {**objects, **({"hole": ("BH",)} if subtract else {})}
    jobs = [(n, v) for v in ("time step", "elements", "slices", "base") for n in everything]
    with ProcessPoolExecutor(WORKERS) as pool:
        runs = dict(zip(jobs, pool.map(_record, [(everything[n], pulses, l, v) for n, v in jobs])))
    pick = (lambda n, v: measure.subtract(runs[n, v], runs["hole", v])) if subtract else (lambda n, v: runs[n, v])
    found = {n: measure.measured({v: measure.running(pick(n, v), l) for v in measure.VARIANTS}) for n in objects}
    if pair:
        found["pair"] = measure.measured({v: measure.running(measure.subtract(runs[pair[0], v], runs[pair[1], v]), l)
                                          for v in measure.VARIANTS})
    return found


def compare(found, predictions, pulses, l=2):
    """Measured against predicted numbers, with the verdicts of PROTOCOL.md."""
    out = {}
    for name, m in found.items():
        for j, label in enumerate(pulses):
            p = predictions[f"{name} | {label}"]
            rows = {f"moment_{k}": (k, 0., None) for k in range(l)}
            rows |= {q: (l + 2 + i, p[q], p["target"][q]) for i, q in enumerate(("q0", "q1"))}
            for i, x in enumerate(p.get("finite_radius", {})):
                for k in (0, 1):
                    rows[f"M{k} at x={x}"] = (l + 4 + 2*i + k, p["finite_radius"][x][f"M{k}"], p["finite_radius_target"][x][f"M{k}"])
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


def develop():
    pulses = ["in", "out", "kick", "zero"]
    predictions = predict(cases.DEVELOPMENT, pulses)
    print(f"predictions after {time.time() - start:.0f} s", flush=True)
    table = compare(evolve(cases.DEVELOPMENT, pulses), predictions, pulses)
    save("development", table)
    show(table)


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


def withheld():
    p = committed("predictions")
    found = evolve(cases.WITHHELD, FIRST, pair=PAIR)
    pair = {"pair": found.pop("pair")}
    save("withheld", {"object minus hole, l=2": compare(found, p["object minus hole, l=2"], FIRST),
                      "first wall minus second wall, l=2": compare(pair, p["first wall minus second wall, l=2"], FIRST)})


def withheld_more():
    p = committed("predictions")
    save("withheld_more", {"one object alone, l=2": compare(evolve(LOSSLESS_AND_NOT, ["no_impulse"], subtract=False),
                                                            p["one object alone, l=2"], ["no_impulse"]),
                           "object minus hole, l=3": compare(evolve(OCTUPOLE, ["in", "kick"], 3), p["object minus hole, l=3"],
                                                             ["in", "kick"], 3)})


if __name__ == "__main__":
    start = time.time()
    command = sys.argv[1]
    if command == "show":
        for part in load(sys.argv[2]).values():
            show(part)
    else:
        {"develop": develop, "freeze": freeze, "withheld": withheld, "withheld_more": withheld_more}[command]()
    print(f"{time.time() - start:.0f} s")
