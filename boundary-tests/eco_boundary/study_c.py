"""Study C: the static response in the time-integrated residual.  Commands: poles, resolvent, stored, predict, evolve, long.

    python -m eco_boundary.study_c <command> [part]
"""
import json
import sys
from functools import lru_cache

import numpy as np

from . import RESULTS, STUDY, ROOT, evolve as E, frequency as F, moments as M, static as S

SEEN = [("GS", .4), ("GS", .44), ("GS", .47716923), ("GS", .49), ("WH", 2.0005), ("WH", 2.005), ("WH", 2.01), ("WH", 2.02),
        ("WH", 2.05), ("WALL", -10., 3.), ("WALL", -10., .4)]
WITHHELD = [("GS", .455), ("WH", 2.013), ("WALL", -16., None), ("WALL", -13., 2.), ("WALL", -13., .6)]
DATA = {"E0": (F.gaussian(), 95.), "near": (F.bump(30., 10.), 50.)}
LONG = dict(end=1200., start=400., beta=30.)            # taper of the long runs: needs (end-start)/2 * Re z_min > 1.2 beta
PILOT = ((175., 504., 28.), (190., 500., 25.), (180., 500., 26.))


def name(obj):
    return "-".join(str(v) for v in obj)


def save(stem, value):
    RESULTS.mkdir(exist_ok=True)
    path = RESULTS/f"{stem}.json"
    path.write_text(json.dumps(value, indent=1, sort_keys=True)+"\n", encoding="utf-8", newline="\n")
    print("wrote", path.relative_to(STUDY))


def load(stem):
    return json.loads((RESULTS/f"{stem}.json").read_text(encoding="utf-8"))


def poles(obj):
    row = load("poles")[name(obj)]
    if row["found"] != row["count"]:
        raise RuntimeError(f"incomplete pole list for {obj}")
    return np.array([complex(*z) for z in row["poles"]])


def cmd_poles(part):
    """Pole lists with the independent count; ``part`` selects every fourth object so that four processes share them."""
    objects = [("BH",)] + SEEN + WITHHELD + [("WH", 2.006)]
    for obj in objects[int(part)::4]:
        z, count, phase = F.find_poles(obj, im=(-.2, .02))
        row = {"poles": [[c.real, c.imag] for c in z], "found": len(z), "count": round(count),
               "count_error": abs(count - round(count)), "largest_phase_step": phase, "region": "0.05<Re<1.1, -0.2<Im<0.02"}
        (STUDY/"runs"/f"poles-{name(obj)}.json").write_text(json.dumps(row))
        print(obj, len(z), round(count), flush=True)


def cmd_collect(_):
    rows = {p.stem[6:]: json.loads(p.read_text()) for p in sorted((STUDY/"runs").glob("poles-*.json"))}
    bad = [k for k, v in rows.items() if v["found"] != v["count"]]
    if bad:
        raise RuntimeError(f"incomplete pole lists: {bad}")
    save("poles", rows)


def cmd_resolvent(_):
    """B and the slope from dG(x_m, x_m; s) at small real s; no time-domain input."""
    s = np.array([4e-3, 2e-3, 1e-3, 5e-4, 2.5e-4])
    x_m = 8.
    d = S.D(S.r_of_x(x_m))
    v, dv = F.outgoing(1j*s, x_m)
    out = (dv/v).real

    def inner(obj):
        x0, u, du = F.inner_start(obj, 1j*s)
        u, du = F.carry(1j*s, u, du, x0, x_m)
        return (du/u).real
    hole = inner(("BH",))
    rows = {}
    for obj in SEEN + WITHHELD:
        l = inner(obj)
        g = 5*(hole - l)/((l - out)*(hole - out))/d**2                       # = B + s (64 - A)/5 + O(s^2)
        fit = np.linalg.solve(np.vander(s, increasing=True), g)
        b, a = S.response(obj)
        rows[name(obj)] = {"B": b, "A": a, "slope": (64 - a)/5, "resolvent_B": fit[0], "resolvent_slope": fit[1]}
        print(f"{name(obj):16s} B {b:+.9f} {fit[0]-b:+.1e}   slope {(64-a)/5:+.7f} {fit[1]-(64-a)/5:+.1e}")
    save("c_resolvent", rows)


@lru_cache(maxsize=None)
def modes(obj, data):
    """Poles and complex amplitudes of one object for one data set."""
    z = poles(obj)
    return z, (F.amplitudes(obj, *DATA[data], z) if len(z) else np.array([]))


def expected(obj, data, end, delays, weights):
    """Prediction for both averaged integrals in units of N, with the contribution of every mode and of the tail."""
    source, x_o = DATA[data]
    n, c = M.data_integrals(source, x_o)
    b, a = S.response(obj)
    rows, total = [], np.zeros(2)
    for sign, body in ((1, obj), (-1, ("BH",))):
        for q, amp in zip(*modes(body, data)):
            bias = np.array(M.mode_bias(q, sign*amp, end, delays, weights, c))/n
            rows.append({"body": body[0], "pole": [q.real, q.imag], "amplitude": [amp.real, amp.imag], "bias_M0": bias[0], "bias_M1": -bias[1]})
            total += bias
    tail = np.array(M.tail_bias(obj, source, x_o, end, delays, weights, c))/n
    return {"N": n, "offset": c, "B": b, "slope": (64 - a)/5, "modes": rows, "mode_bias": [total[0], -total[1]],
            "tail_bias": [tail[0], -tail[1]], "M0": b + total[0] + tail[0], "M1": (64 - a)/5 - total[1] - tail[1]}


def cmd_stored(_):
    """The pilot's tapers on the library's stored 520 M records, predicted from residues, and the repaired average."""
    import h5py
    rows = []
    for r0 in (2.0005, 2.005, 2.02, 2.05):
        obj = ("WH", r0)
        with h5py.File(ROOT/f"response-library/results/entries/wh-r0_over_M-{r0:g}-E0.h5") as f:
            t, eco = f["arrays/native/eco_fine/t"][()], f["arrays/native/eco_fine/psi"][()]
            tb, hole = f["arrays/native/bh_fine/t"][()], f["arrays/native/bh_fine/psi"][()]
        h, hb = t[1] - t[0], tb[1] - tb[0]
        n, c = M.data_integrals(*DATA["E0"])
        z = poles(obj)[0]

        def both(delays, weights, end):
            x = M.averaged_integrals(t, eco, end, delays, weights, c)
            grid = np.rint((end - delays)/hb)*hb
            y = M.averaged_integrals(tb, hole, 0., -grid, weights, c)        # same endpoints to within half a step
            return (x[0] - y[0])/n, -(x[1] - y[1])/n
        for k, (a, b, beta) in enumerate(PILOT):
            for copies, pattern in ((1, "pilot taper"), (2, "two endpoints"), (3, "three endpoints")):
                shift = np.pi/z.real                                          # half a period of the slowest mode
                end = np.floor(b/h)*h
                start = a + (copies - 1)*shift                                # the averaged taper still starts at a
                d, w = M.kaiser_weights(h, end - np.rint((end - start)/h)*h, end, beta)
                p = np.exp(-z.imag*shift)
                mix = {1: [1.], 2: [p, 1.], 3: [p*p, 2*p, 1.]}[copies]
                full = np.zeros(len(d) + int((copies - 1)*shift/h) + 2)
                for j, m in enumerate(mix):                                   # a shift between samples is split linearly
                    i, part = divmod(j*shift/h, 1.)
                    full[int(i):int(i) + len(d)] += (1 - part)*m*w/sum(mix)
                    full[int(i) + 1:int(i) + 1 + len(d)] += part*m*w/sum(mix)
                delays = h*np.arange(len(full))
                m0, m1 = both(delays, full, end)
                e = expected(obj, "E0", end, delays, full)
                rows.append({"r0": r0, "taper": [a, b, beta], "average": pattern, "shift": float(shift), "observed_M0": m0, "observed_M1": m1,
                             "predicted_M0": e["M0"], "predicted_M1": e["M1"], "B": e["B"], "slope": e["slope"],
                             "mode_bias": e["mode_bias"], "tail_bias": e["tail_bias"], "slowest_mode": [z.real, z.imag]})
                print(f"WH {r0:<7} {k} {pattern:15s} M0/N observed {m0:+.6f} predicted {e['M0']:+.6f} B {e['B']:+.6f} | "
                      f"M1 observed {m1:.4f} predicted {e['M1']:.4f}", flush=True)
    save("c_stored", rows)


def long_weights(h):
    n = int(round((LONG["end"] - LONG["start"])/h))
    end = np.rint(LONG["end"]/h)*h
    d, w = M.kaiser_weights(h, end - n*h, end, LONG["beta"])
    return end, d, w


def cmd_predict(_):
    """Written and committed before the withheld objects are evolved."""
    rows = {}
    end, d, w = long_weights(.05)
    for obj in WITHHELD:
        z = poles(obj)
        need = .5*(LONG["end"] - LONG["start"])*(z[0].real if len(z) else np.inf)/LONG["beta"]
        for data in DATA:
            e = expected(obj, data, end, d, w)
            rows[f"{name(obj)}|{data}"] = {**{k: e[k] for k in ("N", "offset", "B", "slope", "M0", "M1", "mode_bias", "tail_bias")}, "taper_margin": need}
            print(f"{name(obj):16s} {data:5s} M0/N {e['M0']:+.8f}  -M1/N {e['M1']:+.6f}  (modes {e['mode_bias'][0]:+.1e}, tail {e['tail_bias'][0]:+.1e}; margin {need:.2f})")
    save("c_predictions", rows)


def cmd_evolve(part):
    """Three-grid evolutions of the residual; ``part`` = seen|withheld with an index 0-3 (four processes)."""
    which, k = part.split(":")
    for obj in {"seen": SEEN, "withheld": WITHHELD}[which][int(k)::4]:
        for data, (source, x_o) in DATA.items():
            n, c = M.data_integrals(source, x_o)
            r = []
            for h0 in (.2, .1, .05):
                h = E.nested_step(obj, h0)
                end, d, w = long_weights(h)
                t, y, _ = E.evolve_residual(obj, source, x_o, h, end + 2*h)
                m0, m1 = M.averaged_integrals(t, y, end, d, w, c)
                r.append([h, m0/n, -m1/n, E.static_limit(obj, source, x_o, h)/n])
            r = np.array(r)
            once = (4*r[1:, 1:] - r[:-1, 1:])/3
            twice = (16*once[1] - once[0])/15
            row = {"levels": r.tolist(), "M0": twice[0], "M1": twice[1], "grid_static": twice[2],
                   "grid_error": np.abs(twice - once[1]).tolist(), "integral_minus_static": (r[:, 1] - r[:, 3]).tolist()}
            (STUDY/"runs"/f"moments-{name(obj)}-{data}.json").write_text(json.dumps(row))
            print(name(obj), data, twice, flush=True)


def cmd_moments(_):
    """Collect the evolutions, compare with the predictions and apply the protocol's rule."""
    rows = {}
    end, d, w = long_weights(.05)
    held = load("c_predictions")
    for obj in SEEN + WITHHELD:
        for data in DATA:
            run = json.loads((STUDY/"runs"/f"moments-{name(obj)}-{data}.json").read_text())
            key = f"{name(obj)}|{data}"
            e = held[key] if obj in WITHHELD else expected(obj, data, end, d, w)
            floor = max(abs(v) for v in run["integral_minus_static"])        # leakage, tail and rounding actually present
            span = LONG["end"] + e["offset"]
            row = {"withheld": obj in WITHHELD, "B": e["B"], "slope": e["slope"], "predicted_M0": e["M0"], "predicted_M1": e["M1"],
                   "M0": run["M0"], "M1": run["M1"], "grid_static": run["grid_static"], "levels": run["levels"]}
            for k, (m, p) in enumerate((("M0", "predicted_M0"), ("M1", "predicted_M1"))):
                u = run["grid_error"][k] + abs(e["mode_bias"][k]) + abs(e["tail_bias"][k]) + floor*(1 if k == 0 else span)
                diff = run[m] - e[p]
                row[f"{m}_uncertainty"], row[f"{m}_difference"] = u, diff
                size = max(abs(e[p]), 1e-300)
                row[f"{m}_verdict"] = "failure" if abs(diff) > 3*u else "agreement" if abs(diff) <= u and u < .01*size else "undetermined"
            rows[key] = row
            print(f"{key:22s} {'withheld' if row['withheld'] else 'seen':8s} M0/N {row['M0']:+.7f} pred {row['predicted_M0']:+.7f} +- {row['M0_uncertainty']:.0e} {row['M0_verdict']:12s}"
                  f" | {row['M1']:+.5f} pred {row['predicted_M1']:+.5f} +- {row['M1_uncertainty']:.0e} {row['M1_verdict']}")
    save("c_moments", rows)


if __name__ == "__main__":
    globals()["cmd_" + sys.argv[1]](sys.argv[2] if len(sys.argv) > 2 else None)
