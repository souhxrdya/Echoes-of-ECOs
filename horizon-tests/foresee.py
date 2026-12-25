"""A prediction made before the calculation.  Usage: python foresee.py predict (once, committed before the check) | verify

Three objects that were not used before.  The prediction knows one number of each, its static tidal response, and nothing about its kind; the rest are properties of the black hole.  From these follow
the frequencies of the trapped waves, the energy the object takes while an orbit sweeps past them, and what happens to an orbit that reacts to this energy: with the sign of an object at rest it jumps
ahead at every line, with the opposite sign (as in a rotating object) it is delayed, and held for good beyond a threshold.  The check solves the wave equation around the real objects in time."""
import store
import sys
from copy import copy
from multiprocessing import Pool

import numpy as np
from circular import place
from field import sweep
from lines import Lines, Orbits, follow
from surfaces import mirror, static_response

TIME, OUTER, INNER = 2e5, 10., 6.1                                          # axial waves, l = 2, m = 1
STRENGTH = (0., 2.5, -.85, -1.6)                                            # mu at the last line in the range
WAIT = 1.4                                                                  # length of the calculation in units of TIME


def objects():
    rng = np.random.default_rng(20261225)
    return [("GS", 10**-rng.uniform(18, 30)), ("WH", 10**-rng.uniform(14, 26)), ("hard", 10**-rng.uniform(28, 44))]


def reacting(o, rate, gain):
    """The same orbits with d(om)/dt = rate + gain x power taken by the object."""
    p = copy(o)
    p.far, p.slope = np.full_like(o.far, rate/gain), np.full_like(o.slope, 1/gain)
    return p


def predict():
    o = Orbits(OUTER, INNER, [(2, 1)])
    rate = (o.om[-1] - o.om[0])/TIME
    rows = []
    for kind in objects():
        k = static_response(kind)/12
        half = 16/15/-k + 13/6                                              # half the delay of slow waves
        lines = Lines(o, 0, mirror(-half))
        seen = lines.w[lines.inside & (lines.w < o.om[-1] - 4*np.sqrt(rate))]
        n = np.flatnonzero(lines.w == seen[-1])[0]
        heat = np.interp(seen[-1], o.om, o.hole[0])
        for mu in STRENGTH:
            gain = mu*rate**1.5/(heat*lines.spacing[n])                          # mu = (gain F_H/rate) D/sqrt(rate)
            out = follow(reacting(o, rate, gain) if mu else o, {0: lines}, **({"q": 1., "longest": WAIT*TIME} if mu else {"time": TIME}), step=5.)
            held = bool(out[-1, 1] < o.om[-1]*(1 - 1e-9)) if mu else False
            rows.append({"static k": k, "lines passed or reached": lines.w[lines.inside], "mu": mu, "gain": gain, "held": held, "time at the end": out[-1, 0], "frequency at the end": out[-1, 1],
                         "energy taken over that of the hole on the same steady sweep": out[-1, 3]/(np.trapz(o.hole[0], o.om)/rate)})
            print(rows[-1])
    store.save("foresee_prediction", {"assumed": "K = -exp(2 i w l) with l = 16/(15 |k|) + 13/6", "tolerance": {"held or passed": "as predicted in all cases", "time at the end": .0025*TIME,
               "frequency at which it is held": .5*np.sqrt(rate), "energy, orbit without reaction": .05}, "rows": rows})


def _check(job):
    kind, mu, gain, longest = job
    real = ("hard", place(kind[1])) if kind[0] == "hard" else kind
    out = sweep(real, 2, 1, OUTER, INNER, TIME, gain=gain, h=.125, longest=longest)
    return out[-1], (out[:, 0], out[:, 1], out[:, 3])


def verify():
    p = store.load("foresee_prediction")
    o = Orbits(OUTER, INNER, [(2, 1)])
    whole = np.trapz(o.hole[0], o.om)/((o.om[-1] - o.om[0])/TIME)
    jobs = [(kind, r["mu"], r["gain"], WAIT*TIME if r["mu"] else TIME) for kind, r in zip([k for k in objects() for _ in STRENGTH], p["rows"])]
    with Pool(store.WORKERS) as pool:
        found = pool.map(_check, jobs, chunksize=1)
    rows, good = [], True
    for (kind, mu, gain, longest), r, (last, path) in zip(jobs, p["rows"], found):
        held = bool(mu and last[0] > longest - 200. and last[1] < o.om[-1]*(1 - 1e-6))
        row = {"object": {"GS": "gravastar", "WH": "wormhole", "hard": "mirror"}[kind[0]], "eps": kind[1], "mu": mu, "held": held, "time at the end": last[0], "frequency at the end": last[1],
               "energy taken over that of the hole on the same steady sweep": last[3]/whole, "predicted": [r["held"], r["time at the end"], r["frequency at the end"],
               r["energy taken over that of the hole on the same steady sweep"]]}
        ok = held == r["held"]
        if held:
            row["mean frequency while held"] = float(np.mean(path[1][path[0] > 1.1*TIME]))
            ok &= abs(last[1] - r["frequency at the end"]) < p["tolerance"]["frequency at which it is held"]
        elif mu:
            ok &= abs(last[0] - r["time at the end"]) < p["tolerance"]["time at the end"]
        else:
            ok &= abs(row["energy taken over that of the hole on the same steady sweep"] - row["predicted"][3]) < p["tolerance"]["energy, orbit without reaction"]
        row["within the tolerance"] = bool(ok)
        good &= ok
        rows.append(row)
        print(row)
    print("all within the tolerance:", bool(good))
    store.save("foresee_outcome", rows)


if __name__ == "__main__":
    {"predict": predict, "verify": verify}[sys.argv[1]]()
