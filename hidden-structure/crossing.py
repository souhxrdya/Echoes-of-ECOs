"""Two resonances of stars with a density jump whose boundary moves with the matter, and the single one of the same stars when matter converts at once.

    python crossing.py core        two-phase stars of the same M/R: size of the core at fixed jump, and size of the jump at fixed core
    python crossing.py published   the sequences with n_t = 2 n_s, density jump 0.8 and c_s = 1 above it (Zhao and Lattimer 2022), three nuclear envelopes
    python crossing.py hybrids     random hybrid stars of 1.4 solar masses with nuclear envelopes: static responses against the division of strength (about six minutes)
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from bodies import KM, SATURATION, SECOND, of_mass
from fluid import MATTER, Fluid, Hybrid, Star, find, moments, poles, tail
from multipoles import responses
from store import WORKERS, save


def lines(star, tau=np.inf, n=16, top=2.4):
    """The two strongest resonances in order of frequency: frequency, share of the static response, part of the total strength, damping rate; mean and spread."""
    w, b = poles(Fluid(star, 2, n, tau=tau), top*star.c, .02*star.c**1.5)
    S, mean, spread = moments(w, b)
    k = np.sort(np.argsort(-b/w**2)[:2])
    return dict(w=w[k].tolist(), share=(b[k]/w[k]**2/S[0]).tolist(), strength=(b[k]/S[1]).tolist(), damping=[float(b[j]*w[j]**4/90*tail(w[j])) for j in k], centre=float(np.sqrt(mean)), spread=spread, B=S[0])


def star_with(core, jump, c, v2=1.):
    """Two layers with c_s = 1 outside and v2 inside: core radius over R and compactness are given."""
    make = lambda x: Star(Hybrid(MATTER["causal"], x[0]*x[1], jump, v2), x[0], 1e-11)                                   # noqa: E731
    off = lambda s: np.array([s.c/c - 1, s.marks[-1]/s.radius - core])       # noqa: E731
    x = np.array([1.25*c, .55])
    f = off(make(x))
    for _ in range(40):
        if np.max(np.abs(f)) < 1e-9:
            return make(x)
        step = np.linalg.solve(np.column_stack([(off(make(x*(1 + 1e-5*e))) - f)/1e-5 for e in np.eye(2)]), f)
        k = 1.
        while True:
            y = x*(1 - k*np.clip(step, -.3, .3))
            if 0 < y[1] < .999 and y[0] > 0:
                g = off(make(y))
                if np.max(np.abs(g)) < np.max(np.abs(f)) or k < 1e-3:
                    break
            k /= 2
        x, f = y, g
    raise ValueError("no such star")


def one_core(args):
    core, jump, c = args
    s = star_with(core, jump, c)
    return dict(core=core, jump=jump, c=s.c, slow=lines(s), rapid=lines(s, 0))


def study_core(pool, c=.108):
    jobs = [(float(a), 2.6, c) for a in np.linspace(.2, .95, 26)] + [(.64, j, c) for j in (.05, .1, .3, .6, 1., 1.5, 2., 2.6, 3.5, 5., 7., 10.)]
    rows = list(pool.map(one_core, jobs))
    for r in rows:
        s, q = r["slow"], r["rapid"]
        print(f"core {r['core']:.3f} jump {r['jump']:5.2f}  slow", "  ".join(f"{w/s['centre']:.4f} (share {h:.3f}, strength {g:.3f})" for w, h, g in zip(s["w"], s["share"], s["strength"])),
              f"  rapid {q['w'][int(np.argmax(q['share']))]/q['centre']:.4f} ({max(q['share']):.3f})  centre slow/rapid - 1 {s['centre']/q['centre'] - 1:+.1e}  sqrt(spread) {np.sqrt(s['spread']):.4f}")
    return rows


def one_published(args):
    low, x = args
    m = Hybrid.at(MATTER[low], 2*SATURATION, .8, 1.)
    s = Star(m, m.ht*x, 1e-11)
    unit = s.mass/SECOND
    out = dict(envelope=low, centre_over_transition=x, mass=s.mass, c=s.c, core=s.marks[0]/s.radius if x > 1 else 0.)
    for name, tau in (("slow", np.inf), ("rapid", 0)):
        q = lines(s, tau, top=1.5)
        out[name] = dict(hertz=[w/unit/2/np.pi for w in q["w"]], share=q["share"], seconds=[unit/g for g in q["damping"]], centre=q["centre"]/unit/2/np.pi, spread=q["spread"])
    return out


def study_published(pool):
    x = (.8, .9, .98, 1.01, 1.02, 1.05, 1.08, 1.1, 1.13, 1.15, 1.17, 1.2, 1.25, 1.3, 1.4, 1.6, 1.8, 2.2, 3.)
    rows = list(pool.map(one_published, [(low, v) for low in ("SLy", "H4", "MPA1") for v in x]))
    for r in rows:
        s = r["slow"]
        print(f"{r['envelope']:5s} {r['centre_over_transition']:.2f} M {r['mass']:.4f} core {r['core']:.3f}  slow", "  ".join(f"{f:.0f} Hz ({h:.4f}, {t:.3g} s)" for f, h, t in zip(s["hertz"], s["share"], s["seconds"])),
              f" centre {s['centre']:.1f} Hz (rapid {r['rapid']['centre']:.1f})")
    return rows


def one_hybrid(seed):
    rng = np.random.default_rng(seed)
    low, density, jump, v2 = str(rng.choice(["MS1", "H4", "MPA1", "SLy", "APR4", "ENG", "ALF2"])), float(rng.uniform(.8, 3.2)), float(10**rng.uniform(-.7, .6)), float(rng.uniform(.3, 1.))
    try:
        s = of_mass(Hybrid.at(MATTER[low], density*SATURATION, jump, v2), 1.4, top=.8)
        R, q = responses(s, (2, 3, 4), 1e-10)[1], lines(s, n=14, top=1.1)
    except (ValueError, RuntimeError):
        return None
    f = 1/s.mass*SECOND/2/np.pi
    return dict(envelope=low, density=density, jump=jump, v2=v2, c=s.c, km=s.radius*KM, core=s.marks[0]/s.radius, step32=float(R[1]/R[0] - 1), step43=float(R[2]/R[1] - 1), hertz=[w*f for w in q["w"]], share=q["share"],
                centre=q["centre"]*f, spread=q["spread"])


def one_nuclear(name):
    s = find(MATTER[name], 1.4, of="mass")
    R, q = responses(s, (2, 3, 4))[1], lines(s, n=14, top=1.1)
    return dict(matter=name, c=s.c, km=s.radius*KM, step32=float(R[1]/R[0] - 1), step43=float(R[2]/R[1] - 1), hertz=float(q["w"][int(np.argmax(q["share"]))]/s.mass*SECOND/2/np.pi))


def study_hybrids(pool, count=1100):
    smooth = list(pool.map(one_nuclear, ("SLy", "APR4", "ENG", "MPA1", "MS1", "H4", "ALF2", "WFF1", "FPS", "GNH3", "ALF4", "BBB2", "AP1", "H7", "BGN1H1")))
    rows = [r for r in pool.map(one_hybrid, range(count), chunksize=10) if r]
    a, second = np.array([r["step32"] for r in rows]), np.array([min(r["share"]) if len(r["share"]) > 1 else 0. for r in rows])
    core, jump = np.array([r["core"] for r in rows]), np.array([r["jump"] for r in rows])
    q = np.array([r["step32"] for r in smooth])
    print(f"15 nuclear stars: R_3/R_2 - 1 from {q.min():.4f} to {q.max():.4f}; {len(rows)} hybrid stars")
    out = dict(nuclear=smooth, stars=len(rows), above=[])
    for limit in (.01, .05, .1, .2):
        k = second > limit
        out["above"].append(dict(share=limit, stars=int(k.sum()), step32=[float(a[k].min()), float(a[k].max())], core=[float(core[k].min()), float(core[k].max())], jump=[float(jump[k].min()), float(jump[k].max())]))
        print("weaker resonance above", limit, out["above"][-1])
    k = np.argsort(-second)[:60]
    out["strongest"] = [{x: (float(f"{y:.6g}") if isinstance(y, float) else [float(f"{v:.6g}") for v in y] if isinstance(y, list) else y) for x, y in rows[i].items()} for i in k]
    out["points"] = [[round(float(x), 5), round(float(y), 5)] for x, y in zip(a, second)]
    return out


if __name__ == "__main__":
    with ProcessPoolExecutor(WORKERS) as pool:
        for what in sys.argv[1:]:
            t0 = time.time()
            save("crossing_" + what, globals()["study_" + what](pool))
            print(f"{what}: {time.time() - t0:.0f} s", flush=True)
