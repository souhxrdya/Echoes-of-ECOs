"""A test with new stars: the lines at any conversion rate, foretold from the slowly converting star alone.  DERIVATION.md, section 4.

    python foresee.py predict    lines, weights and w_g of six stars that were not studied before, and what follows from them; writes results/foresee_prediction.json once and never again
    python foresee.py verify     the same stars calculated with rapid and with finite conversion
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import store                                                                 # noqa: F401  before numpy
import numpy as np

from bodies import SATURATION, of_mass
from crossing import star_with
from fluid import MATTER, Hybrid
from reacting import Reacting, diffusing, relaxing
from ringing import DIFFUSION, N, RELAXATION, Levels, chart, follow, newton, numbers, strongest, widest
from store import HERE, WORKERS, load, save

STARS = {"core 0.50, jump 1.2, M/R 0.14": lambda: star_with(.5, 1.2, .14),
         "core 0.70, jump 0.9, M/R 0.18": lambda: star_with(.7, .9, .18),
         "core 0.35, jump 3.0, M/R 0.12": lambda: star_with(.35, 3., .12),
         "APR4, 2.5 n0, jump 1.0, 1.6": lambda: of_mass(Hybrid.at(MATTER["APR4"], 2.5*SATURATION, 1., 1.), 1.6),
         "MPA1, 3 n0, jump 0.8, 1.9": lambda: of_mass(Hybrid.at(MATTER["MPA1"], 3*SATURATION, .8, 1.), 1.9),
         "MS1, 1.5 n0, jump 1.0, 1.4": lambda: of_mass(Hybrid.at(MATTER["MS1"], 1.5*SATURATION, 1., .5), 1.4)}
KINETICS = {"relaxation": (RELAXATION, relaxing), "diffusion": (DIFFUSION, diffusing)}
TIMES = np.geomspace(1e4, 1e-3, 3000)                                        # w tau of the first line
EXPECTED = dict(rapid_line=.01, largest_damping=.1, where=.15)               # largest relative errors that count as success


def foretell(name):
    star = STARS[name]()
    z, share, W, wg2 = numbers(star)
    level, w0 = Levels(z, W, wg2), star.c**1.5
    survivor = int(np.argmin(np.abs(level.a*level.w)))                       # the line that couples less keeps its strength
    out = dict(name=name, c=star.c, lines=[[v.real, -v.imag] for v in z], shares=share, weights=W.real, wg=np.sqrt(wg2)/w0, survivor=survivor, rapid_line=level.rapid())
    for label, (law, _) in KINETICS.items():
        times = (TIMES if label == "relaxation" else TIMES**2)/level.w[survivor]                     # |s tau(s)| goes through the same values
        path = level.path(survivor, law, times)
        d, where = widest(path, np.abs(law(-1j*path, times)))
        out[label] = dict(largest_damping_over_frequency=d, at=where)        # at: |s tau(s)| = 1/|F|
    return out


def predict(pool):
    file = HERE/"results"/"foresee_prediction.json"
    if file.exists():
        sys.exit("the prediction is on record and is not written again")
    rows = list(pool.map(foretell, STARS))
    save("foresee_prediction", dict(rule="1/F = w^2 [2 W_1/w_1/(w^2 - w_1^2) + 2 W_2/w_2/(w^2 - w_2^2) + Q], Q from w_g; lines: 1/F = s tau(s)", expected=EXPECTED, stars=rows))
    for r in rows:
        print(r)


def calculate(name):
    star = STARS[name]()
    said = next(r for r in load("foresee_prediction")["stars"] if r["name"] == name)
    slow, _ = strongest(star, np.inf)
    fast, part = strongest(star, 0)
    rapid = float(fast[np.argmax(part)].real)
    F = chart(star, .3*slow[0].real, 1.5*slow[1].real, .7*slow[1].real)
    out = dict(name=name, rapid_line=rapid, rapid_waves=float(-fast[np.argmax(part)].imag/rapid), direct=0.)
    for label, (law, full) in KINETICS.items():
        k = said["survivor"]
        times = (TIMES if label == "relaxation" else TIMES**2)/slow[k].real
        w = complex(slow[k])
        a = sum(1/F(y)*(1 - (w/y)**2) for y in (w*(1 + 1e-5), w*(1 - 1e-5)))/2
        z = follow(w, a, lambda y: 1/F(y) - a*y*y/(y*y - w*w), law, times)   # noqa: B023
        x = np.abs(law(-1j*z, times))
        d, where = widest(z, x)
        i = int(np.argmin(np.abs(x - where)))
        out["direct"] = max(out["direct"], float(abs(newton(Reacting(star, 2, N, law=full(times[i])), z[i])/z[i] - 1)))
        out[label] = dict(largest_damping_over_frequency=d, at=where, end=float(z[-1].real))
    return out


def verify(pool):
    said, rows = load("foresee_prediction"), list(pool.map(calculate, STARS))
    limit, good = said["expected"], []
    for a, b in zip(said["stars"], rows):
        waves = [a["lines"][a["survivor"]][1]/a["lines"][a["survivor"]][0], b["rapid_waves"]]
        b["errors"] = dict(rapid_line=a["rapid_line"]/b["rapid_line"] - 1)
        b["survives"] = all(abs(b[k]["end"]/b["rapid_line"] - 1) < 1e-3 for k in KINETICS)
        for k in KINETICS:                                                   # the rule knows conversion only: the waves add their part
            b["errors"][k + ", damping"] = (a[k]["largest_damping_over_frequency"] + np.mean(waves))/b[k]["largest_damping_over_frequency"] - 1
            b["errors"][k + ", place"] = a[k]["at"]/b[k]["at"] - 1
        e = b["errors"]
        b["success"] = bool(b["survives"] and abs(e["rapid_line"]) < limit["rapid_line"] and all(abs(e[k + ", damping"]) < limit["largest_damping"] and abs(e[k + ", place"]) < limit["where"] for k in KINETICS))
        print(f"{b['name']:30s} right line survives: {b['survives']}; errors in per cent:", {k: round(100*v, 2) for k, v in e.items()}, f"; true largest damping/frequency {b['relaxation']['largest_damping_over_frequency']:.4f}, {b['diffusion']['largest_damping_over_frequency']:.4f}; direct check {b['direct']:.0e};", "success" if b["success"] else "FAILED")
    save("foresee_outcome", dict(stars=rows, successes=sum(r["success"] for r in rows)))


if __name__ == "__main__":
    t0 = time.time()
    with ProcessPoolExecutor(WORKERS) as pool:
        {"predict": predict, "verify": verify}[sys.argv[1]](pool)
        print(f"{time.time() - t0:.0f} s")
