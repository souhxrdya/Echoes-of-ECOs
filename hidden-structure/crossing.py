"""Two resonances of stars with a density jump whose boundary moves with the matter, and the single one of the same stars when matter converts at once.

    python crossing.py core        two-phase stars of the same M/R: size of the core at fixed jump, and size of the jump at fixed core
    python crossing.py published   the sequences with n_t = 2 n_s, density jump 0.8 and c_s = 1 above it (Zhao and Lattimer 2022), three nuclear envelopes
    python crossing.py hybrids     random hybrid stars of 1.4 solar masses with nuclear envelopes: static responses against the division of strength (about six minutes)
    python crossing.py heavy       only matter whose heaviest star has at least 2 solar masses: the star of 1 to 2 solar masses with the strongest second resonance (about ten minutes)
    python crossing.py limit       the strongest second resonance that such matter allows at a given mass: c_s = 1 above the transition, the largest jumps that still carry 2 solar masses
    python crossing.py needed      the density jump that an avoided crossing needs in nuclear envelopes, against the one that interrupts the sequence of masses
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import store                                                                 # noqa: F401  before numpy
import numpy as np
from scipy.optimize import brentq

from bodies import KM, SATURATION, SECOND, of_mass
from fluid import MATTER, Fluid, Hybrid, Star, find, moments, poles, tail
from multipoles import responses
from radial import critical, stable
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
    return dict(envelope=low, density=density, jump=jump, v2=v2, c=s.c, km=s.radius*KM, core=s.marks[0]/s.radius, step32=float(R[1]/R[0] - 1), step43=float(R[2]/R[1] - 1), hertz=[w*f for w in q["w"]], share=q["share"], over_contact=[w/s.c**1.5 for w in q["w"]],
                centre=q["centre"]*f, spread=q["spread"], strength=q["B"])


def one_nuclear(name):
    s = find(MATTER[name], 1.4, of="mass")
    R, q = responses(s, (2, 3, 4))[1], lines(s, n=14, top=1.1)
    return dict(matter=name, c=s.c, km=s.radius*KM, step32=float(R[1]/R[0] - 1), step43=float(R[2]/R[1] - 1), hertz=float(q["w"][int(np.argmax(q["share"]))]/s.mass*SECOND/2/np.pi))


def study_hybrids(pool, count=1100):
    smooth = list(pool.map(one_nuclear, ("SLy", "APR4", "ENG", "MPA1", "MS1", "H4", "ALF2", "WFF1", "FPS", "GNH3", "ALF4", "BBB2", "AP1", "H7", "BGN1H1")))
    rows = [r for r in pool.map(one_hybrid, range(count), chunksize=10) if r]
    a, second = np.array([r["step32"] for r in rows]), np.array([min(r["share"]) if len(r["share"]) > 1 else 0. for r in rows])
    core, jump = np.array([r["core"] for r in rows]), np.array([r["jump"] for r in rows])
    over = np.array([r["jump"]/critical(r["envelope"], r["density"]) for r in rows])               # above 1 small cores are unstable for rapid conversion and the sequence of masses is interrupted
    q = np.array([r["step32"] for r in smooth])
    print(f"15 nuclear stars: R_3/R_2 - 1 from {q.min():.4f} to {q.max():.4f}; {len(rows)} hybrid stars")
    out = dict(nuclear=smooth, stars=len(rows), above=[])
    for limit in (.01, .05, .1, .2):
        k = second > limit
        out["above"].append(dict(share=limit, stars=int(k.sum()), step32=[float(a[k].min()), float(a[k].max())], core=[float(core[k].min()), float(core[k].max())], jump=[float(jump[k].min()), float(jump[k].max())], over_critical=[float(over[k].min()), float(over[k].max())]))
        print("weaker resonance above", limit, out["above"][-1])
    k_connected = over < 1
    out["connected"] = dict(stars=int(k_connected.sum()), second=float(second[k_connected].max()))
    print(f"{k_connected.sum()} of the stars have a jump below the critical one; second resonance at most {second[k_connected].max():.5f}")
    k = np.argsort(-second)[:60]
    out["strongest"] = [{x: (float(f"{y:.6g}") if isinstance(y, float) else [float(f"{v:.6g}") for v in y] if isinstance(y, list) else y) for x, y in rows[i].items()} for i in k]
    phase = 75*np.pi/4096*np.array([r["strength"] for r in rows])/18*second/2                        # change of the orbital phase by this resonance in an inspiral with an equal mass, DERIVATION section 7
    place = np.array([r["over_contact"][int(np.argmin(r["share"]))] if len(r["share"]) > 1 else np.inf for r in rows])                # frequency of the weaker resonance over that of the tide when two equal stars touch
    for name, x in (("all", phase), ("reached before contact", np.where(place < 1, phase, 0.))):
        out[f"phase, {name}"] = dict(stars=int(np.sum(x > 0)), median=float(np.median(x[x > 0])), largest=float(x.max()), above={str(v): int(np.sum(x > v)) for v in (.01, .1, 1.)}, largest_connected=float(x[k_connected].max()))
        print(f"change of the orbital phase of an inspiral by the weaker resonance (equal masses, one star), {name}:", out[f"phase, {name}"])
    out["points"] = [[float(f"{v:.5g}") if np.isfinite(v) else None for v in p] for p in zip(a, second, over, phase, place)]    # R_3/R_2 - 1, part of the second resonance, jump over the critical one, change of the orbital phase, frequency over that at contact
    return out


def one_limit(args):
    """One envelope, one density of the transition, c_s = 1 above: the largest jump whose heaviest star has 2 solar masses; second resonance at fixed masses for this jump and smaller ones."""
    low, density = args

    def most(jump):
        matter = Hybrid.at(MATTER[low], density*SATURATION, jump, 1.)
        h = matter.ht*np.geomspace(1.002, max(1.1, .9/matter.ht), 26)
        m = np.array([Star(matter, x, 1e-6).mass for x in h])
        return matter, h, m
    if most(.3)[2].max() < 2.:
        return dict(envelope=low, density=density, jump=None, stars=[])
    a, b = .3, 6.
    if most(b)[2].max() < 2.:
        for _ in range(9):
            c = np.sqrt(a*b)
            a, b = (c, b) if most(c)[2].max() >= 2. else (a, c)
    out = []
    for part in (1., .85, .7):
        matter, h, m = most(a*part)
        for mass in (1., 1.2, 1.4, 1.6, 1.8):
            k = [i for i in range(len(h) - 1) if m[i] < mass <= m[i+1]]
            if k:
                s = Star(matter, brentq(lambda x: Star(matter, x, 1e-7).mass - mass, h[k[-1]], h[k[-1]+1], xtol=1e-9), 1e-9)
                q = lines(s, n=12, top=1.1)
                out.append(dict(mass=mass, jump=a*part, heaviest=float(m.max()), c=s.c, km=s.radius*KM, core=s.marks[0]/s.radius, second=min(q["share"]) if len(q["share"]) > 1 else 0., share=q["share"],
                                hertz=[w*SECOND/s.mass/2/np.pi for w in q["w"]]))
    return dict(envelope=low, density=density, jump=a, stars=out)


def study_limit(pool):
    rows = list(pool.map(one_limit, [(low, float(d)) for low in ("MS1", "H4", "ALF2", "MPA1", "SLy") for d in np.arange(1.1, 3.01, .1)]))
    best = []
    for low in ("MS1", "H4", "ALF2", "MPA1", "SLy"):
        for mass in (1., 1.2, 1.4, 1.6, 1.8):
            q = [dict(envelope=low, density=r["density"], **s) for r in rows if r["envelope"] == low for s in r["stars"] if s["mass"] == mass]
            if q:
                q = max(q, key=lambda s: s["second"])
                best.append(q)
                print(f"{low:5s} {mass:.1f}: largest found {q['second']:.4f} (transition at {q['density']:.1f}, jump {q['jump']:.2f}, heaviest {q['heaviest']:.3f}, M/R {q['c']:.3f}, R {q['km']:.2f} km, core {q['core']:.3f};",
                      "  ".join(f"{f:.0f} Hz ({h:.3f})" for f, h in zip(q["hertz"], q["share"])) + ")")
    return dict(best=best, jumps=[[r["envelope"], r["density"], r["jump"]] for r in rows])


def one_heavy(seed):
    """Random matter; None if no star reaches 2 solar masses.  Of its stars of 1, 1.2, ..., 2 solar masses with a core the two with the largest R_3/R_2 are resolved into resonances
    if R_3/R_2 - 1 > .02 (below, no star of the study above has a second resonance with more than 1 per cent)."""
    rng = np.random.default_rng(50000 + seed)
    low, density, jump, v2 = str(rng.choice(["MS1", "H4", "MPA1", "SLy", "APR4", "ENG", "ALF2"])), float(rng.uniform(.8, 3.)), float(10**rng.uniform(-.7, .6)), float(rng.uniform(.4, 1.))
    try:
        matter = Hybrid.at(MATTER[low], density*SATURATION, jump, v2)
        h = matter.ht*np.geomspace(1.002, max(1.1, 1./matter.ht), 40)
        m = np.array([Star(matter, x, 1e-6).mass for x in h])
        most = max(m.max(), Star(matter, matter.ht*.9999, 1e-6).mass)
        if most < 2.:
            return None
        rows = []
        for mass in (1., 1.2, 1.4, 1.6, 1.8, 2.):
            k = [i for i in range(len(h) - 1) if m[i] < mass <= m[i+1]]
            if k:
                s = Star(matter, brentq(lambda x: Star(matter, x, 1e-7).mass - mass, h[k[-1]], h[k[-1]+1], xtol=1e-9), 1e-9)
                R = responses(s, (2, 3), 1e-7)[1]
                rows.append((float(R[1]/R[0] - 1), mass, s))
        out = []
        for a, mass, s in sorted(rows, key=lambda r: -r[0])[:2]:
            if a < .02:
                break
            q, f = lines(s, n=14, top=1.1), SECOND/s.mass/2/np.pi
            out.append(dict(mass=mass, c=s.c, km=s.radius*KM, core=s.marks[0]/s.radius, step32=a, second=min(q["share"]) if len(q["share"]) > 1 else 0., hertz=[w*f for w in q["w"]], share=q["share"]))
        return dict(envelope=low, density=density, jump=jump, v2=v2, heaviest=float(most), stars=out)
    except (ValueError, RuntimeError):
        return None


def study_heavy(pool, count=900):
    rows = [r for r in pool.map(one_heavy, range(count), chunksize=6) if r]
    best = [max(r["stars"], key=lambda q: q["second"]) if r["stars"] else None for r in rows]
    second = np.array([b["second"] if b else 0. for b in best])
    over = np.array([r["jump"]/critical(r["envelope"], r["density"]) for r in rows])
    above = {str(q): int(np.sum(second > q)) for q in (.01, .02, .05, .1)}
    print(f"{count} kinds of matter, {len(rows)} with a star of at least 2 solar masses, {sum(b is not None for b in best)} of them with R_3/R_2 - 1 > .02 in a star of 1 to 2 solar masses with a core; second resonance above the given part of the static response:", above)
    for q in (.01, .05, .1):
        print(f"    above {q}: jump over the critical one {over[second > q].min():.3f} to {over[second > q].max():.3f}")
    k = np.argsort(-second)[:25]
    for i in k[:14]:
        r, b = rows[i], best[i]
        print(f"{r['envelope']:5s} transition at {r['density']:.2f}, jump {r['jump']:.2f}, c^2 {r['v2']:.2f}, heaviest {r['heaviest']:.3f}; at {b['mass']:.1f}: M/R {b['c']:.3f}, R {b['km']:.2f} km, core {b['core']:.3f}, R_3/R_2 - 1 {b['step32']:.4f},",
              "  ".join(f"{f:.0f} Hz ({h:.3f})" for f, h in zip(b["hertz"], b["share"])))
    return dict(tried=count, heavy=len(rows), steep=sum(b is not None for b in best), above=above, strongest=[{**rows[i], "over_critical": float(over[i]), "stars": [best[i]]} for i in k if best[i]])


def one_needed(args):
    """Nuclear envelope up to a density, core with the squared sound speed v2: jump above which small cores are unstable for rapid conversion and the sequence of masses is interrupted; jump at which the interface of a small
    core oscillates as fast as the star.  Then, for 1/2, 3/4 and the whole of the first jump and for 1.25 times the second, the largest part of B_2 in a second mode among the stars with a core: those that are stable for
    slow and rapid conversion, and those that are stable if conversion is slow (centre up to 4 times the enthalpy of the transition, beyond the heaviest star)."""
    low, density, v2 = args

    def star(jump, x):
        m = Hybrid.at(MATTER[low], density*SATURATION, jump, v2)
        return Star(m, float(m.ht)*x, 1e-11)

    def interface_over_star(jump):
        s = star(jump, 1.02)
        w, b = poles(Fluid(s, 2, 14), min(9*s.c**1.5, 2.4*s.c), .1*s.c**1.5)   # light stars are extended: the interface of a dense core can be far above the f mode
        f = int(np.argmax(b/w**2))
        off = np.log(np.delete(w, f)/w[f])
        return float(off[np.argmin(np.abs(off))])
    ht = float(Hybrid.at(MATTER[low], density*SATURATION, 1., v2).ht)
    a, b = (Star(MATTER[low], ht*x, 1e-11) for x in (1., 1.01))
    if b.mass < a.mass:                                                      # the nuclear star itself is unstable
        return None
    limit = critical(low, density)
    needed = brentq(interface_over_star, .35, 4., xtol=1e-4)
    most = []
    for jump in (.5*limit, .75*limit, limit, 1.25*needed):
        along = []
        for x in np.geomspace(1.02, 4., 24):
            s = star(jump, x)
            if stable(s):
                along.append((sorted([0.] + lines(s, n=12)["share"])[-2], float(x), s.mass, s.marks[0]/s.radius, stable(s, True)))
        rows = [[r for r in along if r[4]], along]
        most.append(dict(jump=jump, **{name: dict(zip(("second", "centre_over_transition", "mass", "core"), max(r)[:4])) if r else None for name, r in zip(("both", "slow"), rows)}))
    return dict(envelope=low, density=density, v2=v2, mass=a.mass, unstable_above=limit, needed=needed, most=most)


def study_needed(pool):
    rows = [r for r in pool.map(one_needed, [(low, density, v2) for v2 in (1., 1/3) for low in ("SLy", "MPA1", "ALF2", "H4", "MS1") for density in (1.5, 2., 3., 4.)]) if r]
    for r in rows:
        print(f"{r['envelope']:5s} up to {r['density']:.1f}, {r['mass']:.3f} solar masses, c_s^2 = {r['v2']:.2f}: unstable above {r['unstable_above']:.3f}, crossing needs {r['needed']:.3f} ({r['needed']/r['unstable_above']:.2f} times); largest part of B_2 in a second mode at 1/2, 3/4 and the whole of the first jump and at 1.25 times the second, stars stable for both kinds of conversion:", " ".join(f"{m['both']['second']:.4f}" if m["both"] else "-" for m in r["most"]),
              " stable for slow conversion:", " ".join(f"{m['slow']['second']:.4f}" for m in r["most"]))
    q = np.array([r["needed"]/r["unstable_above"] for r in rows])
    print(f"{len(rows)} kinds of matter: needed over critical jump {q.min():.3f} to {q.max():.3f}")
    for k, what in enumerate(("1/2 of the critical jump", "3/4", "the critical jump", "1.25 times the needed jump")):
        for name in ("both", "slow"):
            v = np.array([r["most"][k][name]["second"] for r in rows if r["most"][k][name]])
            print(f"    {what}, stable for {'both kinds of' if name == 'both' else 'slow'} conversion: {len(v)} kinds of matter, second mode at most {v.max():.5f} (median {np.median(v):.5f}, smallest {v.min():.5f})")
    return rows


if __name__ == "__main__":
    with ProcessPoolExecutor(WORKERS) as pool:
        for what in sys.argv[1:]:
            t0 = time.time()
            save("crossing_" + what, globals()["study_" + what](pool))
            print(f"{what}: {time.time() - t0:.0f} s", flush=True)
