"""One equilibrium, many reaction laws: what of the tidal response does not depend on how fast matter reacts?  l = 2 unless stated otherwise.

    python laws.py moments    moments of the distribution of strength for different frozen sound speeds and for slow and rapid conversion; higher multipoles
    python laws.py window     every resonance of every law against the window that the equilibrium alone fixes
    python laws.py rate       resonances of the two-phase stars against the conversion time
    python laws.py layer      the density jump as the limit of a thin layer in which the density rises steeply: with one equation of state, and with frozen composition
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import store                                                                 # noqa: F401  before numpy
import numpy as np

from bodies import matched
from fluid import MATTER, Fluid, Hybrid, Star, carried, centre, find, modes, moments, outside, poles, static_response
from store import WORKERS, save

LAWS = {"equilibrium": None, "1.1": lambda c2, x: 1.1*c2, "1.5": lambda c2, x: 1.5*c2, "4": lambda c2, x: 4*c2, "1 + 3 x^2": lambda c2, x: c2*(1 + 3*x*x),
        "3 inside 0.5 R": lambda c2, x: c2*(1 + 1/(1 + np.exp((x - .5)*30)))}                       # frozen over equilibrium squared sound speed


def body(name):
    """(matter, M/R) or one of the two-phase stars."""
    if name in ("polytrope", "crust"):
        return matched(name)[1]
    matter, c = name
    return find(MATTER[matter], c, low=.3*c if c < .05 else None)


def quadrupole_mass(star):
    """12 int r^2 dm / M^3: the value of the total strength S_1 in weak gravity (Reisenegger 1994, his equation 17)."""
    g, w = np.polynomial.legendre.leggauss(60)
    x, v = (np.concatenate([(a + b)/2 + (b - a)/2*q if q is g else (b - a)/2*q for a, b in ((0, .5), (.5, .9), (.9, 1))]) for q in (g, w))
    h, _ = star.profile(x*star.radius)
    return 12*float(np.sum(v*4*np.pi*(x*star.radius)**4*star.matter(h)[1])*star.radius/star.mass**3)


def one_law(args):
    name, l, law, tau, n = args
    s, frozen = body(name), LAWS.get(law)
    p = Fluid(s, l, n, frozen=frozen, tau=tau)
    unit = s.c**1.5
    w, b = poles(p, min(40*unit, 2.6*s.c), .02*unit)
    S, mean, spread = moments(w, b)
    return dict(star=name, l=l, law=law, tau="slow" if tau == np.inf else "rapid", n=n, c=s.c, S=S, B=static_response(p.static(), l, p.R), mean=mean, spread=spread,
                strength=S[1]/quadrupole_mass(s) if l == 2 else None)


def study_moments(pool):
    jobs = [((m, c), 2, law, np.inf, 24) for m, c in (("n=1", .003), ("n=1", .01), ("n=1", .03), ("n=1", .1), ("n=1", .2), ("SLy", .1766)) for law in LAWS]
    jobs += [(name, l, "equilibrium", tau, 24) for name in ("polytrope", "crust") for l in (2, 3, 4) for tau in (np.inf, 0)]
    jobs += [("polytrope", 2, "equilibrium", tau, 30) for tau in (np.inf, 0)]
    rows = list(pool.map(one_law, jobs))
    for r in rows:                                                          # the first row of the same star with the same resolution is the reference
        q = next(x for x in rows if (x["star"], x["l"], x["n"]) == (r["star"], r["l"], r["n"]) and (x["tau"] == "rapid" or not isinstance(r["star"], str)))
        r["against"] = [x/y - 1 for x, y in zip(r["S"], q["S"])]
        r["static_against"] = r["B"]/q["B"] - 1                             # the static response itself, solved at t -> 0 and not summed over the modes
        print(r["star"], "l", r["l"], f"{r['law']:15s} {r['tau']:5s} n {r['n']}  S0 S1 S2 S3 over the reference - 1:", " ".join(f"{x:+.1e}" for x in r["against"]),
              f" static response {r['static_against']:+.1e};  S0/B - 1 {r['S'][0]/r['B'] - 1:+.1e}", f" S1/(12 int r^2 dm) {r['strength']:.5f}" if r["strength"] else "", f" spread {r['spread']:.5f}")
    return rows


def laws_for_window():
    """Reaction laws within causality: frozen sound speeds between the one of equilibrium and that of light, everywhere or in a part of the star."""
    up = lambda f: (lambda c2, x: c2 + f*(1 - c2))                           # noqa: E731
    part = lambda f, a, s: (lambda c2, x: c2 + f*(1 - c2)/(1 + np.exp(s*(x - a)*40)))                                    # noqa: E731
    rng = np.random.default_rng(7)
    out = [up(f) for f in (.01, .1, .5, 1.)] + [part(1., a, 1) for a in (.3, .5, .7, .9)] + [part(1., a, -1) for a in (.3, .6, .9)]
    for _ in range(12):
        k, a = rng.uniform(1, 9, 3), rng.uniform(0, 6.3, 3)
        out.append(lambda c2, x, k=k, a=a: c2 + (1 - c2)*(.5 + np.sin(k[0]*x + a[0])*np.sin(k[1]*x + a[1])*np.cos(k[2]*x + a[2])/2))
    return out


def one_window(args):
    name, k = args
    s = body(name)
    unit = s.c**1.5
    if isinstance(name, str):
        p = Fluid(s, 2, 24, tau=(0, np.inf)[k])
    else:
        p = Fluid(s, 2, 30, frozen=laws_for_window()[k - 1] if k else None)
    w, b = poles(p, 2.6*s.c, .03*unit)
    return dict(star=name, law=k, c=s.c, w=(w/unit).tolist(), b=b.tolist(), S=moments(w, b)[0])


def study_window(pool):
    names = [("n=1", .1), ("n=1.5", .05), ("SLy", .1766)]
    jobs = [(n, k) for n in names for k in range(len(laws_for_window()) + 1)] + [(n, k) for n in ("polytrope", "crust") for k in (0, 1)]
    rows = list(pool.map(one_window, jobs))
    out = []
    for name in dict.fromkeys(r["star"] for r in rows):
        mine = [r for r in rows if r["star"] == name]
        w, b = np.array(mine[0]["w"]), np.array(mine[0]["b"])                # law 0: the matter keeps up with everything
        _, mean, spread = moments(w, b)
        worst, off, points = 0., 0., []
        for r in mine:
            w, b = np.array(r["w"]), np.array(r["b"])
            S, m, _ = moments(w, b)
            share = b/w**2/S[0]
            place = (w**2/mean - 1)*np.sqrt(share/np.maximum(1 - share, 1e-12)/spread)
            keep = share > 1e-5
            worst, off = max(worst, float(np.max(np.abs(place[keep])))), max(off, abs(m/mean - 1))
            points += [[float(x), float(y), r["law"]] for x, y in zip(w[keep]**2/mean, share[keep])]
        strongest = [max((p for p in points if p[2] == r["law"]), key=lambda p: p[1]) for r in mine]
        out.append(dict(star=name, c=mine[0]["c"], mean=mean, spread=spread, laws=len(mine), largest_position=worst, mean_moves=off, points=points,
                        strongest=[min(p[1] for p in strongest), max(abs(p[0] - 1) for p in strongest)]))
        print(name, f"spread {spread:.5f}: {len(mine)} laws, {len(points)} resonances, largest position in the window {worst:.4f}; mean w^2 moves by {off:.1e}; "
              f"smallest share of the strongest {out[-1]['strongest'][0]:.4f}, its w^2 at most {out[-1]['strongest'][1]:.4f} from the mean")
    return out


def one_layer(args):
    """The matched star of two phases with its jump spread over a layer of the squared sound speed soft (0: the jump itself), or the smooth star of a pair, whose layer is not thin.
    frozen: matter in the layer keeps its composition (squared sound speed 1 for it), or at a jump its phase."""
    from bodies import PAIRS
    soft, frozen = args
    if isinstance(soft, str):
        star = matched(soft)[0]
        a, b = (m/star.radius for m in star.marks[:2])
        fluid = Fluid(star, 2, 20, frozen=(lambda c2, x: np.where((x >= a) & (x <= b) & (c2 < .2), 1., c2)) if frozen else None)
    elif soft:
        q = PAIRS["polytrope"]
        h, ht = q["centre"], q["centre"]*q["share"]
        p, rho, _ = (float(v) for v in MATTER["causal"](np.array(ht)))
        thick = np.log((rho*(1 + q["jump"]) + p)/(rho + p))/(1 + 1/soft)     # enthalpy over which rho + p rises as it does at the jump
        star = Star(Hybrid(Hybrid(MATTER["causal"], ht - thick/2, 0., soft), ht + thick/2, 0., 1.), h)
        fluid = Fluid(star, 2, 20, frozen=(lambda c2, x: np.where(c2 < .99, 1., c2)) if frozen else None)
    else:
        star = matched("polytrope")[1]
        fluid = Fluid(star, 2, 20, tau=np.inf if frozen else 0)
    w, b = poles(fluid, 2.4*star.c, .3*star.c**1.5)                         # one eigenvalue problem; a frozen layer has many weak modes of low frequency
    S, mean, _ = moments(w, b)
    share = b/w**2/S[0]
    k = share > 5e-3
    return dict(soft=soft, frozen=frozen, c=star.c, thickness=abs(star.marks[1] - star.marks[0])/star.radius if soft else 0., B=S[0], centre=float(np.sqrt(mean)), w=w[k].tolist(), share=share[k].tolist())


def study_layer(pool):
    rows = list(pool.map(one_layer, [(soft, frozen) for frozen in (False, True) for soft in (.1, .03, .01, .003, .001, 0)] + [(pair, frozen) for pair in ("crust", "heavy") for frozen in (False, True)]))
    for r in rows:
        what = ("frozen composition" if r["frozen"] else "one equation of state") if r["soft"] else ("jump, slow conversion" if r["frozen"] else "jump, rapid conversion")
        name = f"smooth star of the pair {r['soft']}" if isinstance(r["soft"], str) else f"c_e^2 in the layer {r['soft']:.3f}"
        print(f"{name:32s} {what:22s} thickness {r['thickness']:.4f} R, B {r['B']:.2f}, centre {r['centre']:.6f}: ", "  ".join(f"{w:.6f} ({h:.4f})" for w, h in zip(r["w"], r["share"])))
    return rows


def newton(p, z):
    f = lambda y: p.at(y) - outside(2, y, p.R)                               # noqa: E731
    for _ in range(30):
        h = 1e-6*abs(z)
        step = f(z)*2*h/(f(z + h) - f(z - h))
        z -= step
        if abs(step) < 1e-11*abs(z):
            break
    return z


def follow(args):
    """One resonance from slow to rapid conversion."""
    label, parameters, which = args
    h, share, jump, v2 = parameters
    s = Star(Hybrid(MATTER["causal"], h*share, jump, v2), h)
    p = Fluid(s, 2, 12)
    slow, part, _ = modes(p, 2.4*s.c**1.5)
    order = np.sort(np.argsort(-part)[:2])
    z, xs, x, dx, stop = [slow[order[which]]], [np.log(300/z0) for z0 in [slow[order[which]].real]], 0., -.4, np.log(5e-3/slow[order[which]].real)
    x = xs[0]
    p.tau = np.exp(x)
    z[0] = newton(p, z[0])
    while x > stop and len(z) < 160 and z[-1].real > .1*z[0].real:
        guess = z[-1] if len(z) < 2 else z[-1] + (z[-1] - z[-2])/(xs[-1] - xs[-2])*dx
        p.tau = np.exp(x + dx)
        y = newton(p, guess)
        if abs(y - guess) > .25*abs(y - z[-1]) + 5e-4*abs(y) and abs(dx) > 1e-3:                    # too far: halve the step
            dx /= 2
            continue
        if abs(y - z[-1]) > .1*abs(y):                                      # the search has left the resonance
            break
        x += dx
        xs.append(x)
        z.append(y)
        dx = max(1.4*dx, -.4)
    fast, part0, _ = modes(Fluid(s, 2, 12, tau=0), 2.4*s.c**1.5)
    return dict(star=label, c=s.c, which=which, tau=np.exp(xs).tolist(), z=[[y.real, -y.imag] for y in z], slow=[[y.real, -y.imag] for y in slow], slow_shares=part.tolist(),
                rapid=[[y.real, -y.imag] for y in fast], rapid_shares=part0.tolist())


def coalescence(jump=2.6009963596728816, h=0.11570914526553042, v2=1., n=12):
    """Share of the transition and conversion time at which the two resonances of the two-phase star are one: (z_1 - z_2)^2, analytic there, vanishes."""
    def two(x, z):
        """Both roots, each by Newton steps with the other one divided out."""
        s = Star(Hybrid(MATTER["causal"], h*x[0], jump, v2), h)
        p = Fluid(s, 2, n, tau=float(np.exp(x[1])))
        f = lambda y: p.at(y) - outside(2, y, p.R)                           # noqa: E731
        z = list(z)
        for _ in range(40):
            largest = 0.
            for i in (0, 1):
                e = 1e-6*abs(z[i])
                v, slope = f(z[i]), (f(z[i] + e) - f(z[i] - e))/(2*e)
                step = v/(slope - v/(z[i] - z[1-i]))
                step *= min(1., .002/abs(step))
                z[i] -= step
                largest = max(largest, abs(step))
            if largest < 1e-10:
                break
        return s, z
    x, z, path = np.array([.475, np.log(1.2/.0372)]), [.0362 - .002j, .0385 - .0045j], []
    for _ in range(25):
        s, z = two(x, z)
        path.append(float(abs(z[0] - z[1])))
        d, slope = (z[0] - z[1])**2, []
        for e in ((1e-5, 0), (0, 1e-4)):
            _, y = two(x + np.array(e), z)
            slope.append(((y[0] - y[1])**2 - d)/max(e))
        step = np.linalg.solve([[slope[0].real, slope[1].real], [slope[0].imag, slope[1].imag]], [d.real, d.imag])
        x = x - step*min(1., .02/abs(step[0]), .2/abs(step[1]))
        if np.max(np.abs(step)) < 1e-7 or path[-1] < 1e-7:
            break
    m = (z[0] + z[1])/2
    return dict(share=float(x[0]), tau=float(np.exp(x[1])), z=[m.real, -m.imag], w_tau=float(m.real*np.exp(x[1])), c=s.c, core=s.marks[-1]/s.radius, apart=path, nodes=n)


def study_rate(pool):
    h, share = 0.11570914526553042, 0.4300510379002712
    stars = {"matched": (h, share, 2.6009963596728816, 1.), "smaller core": (h, .62, 2.6009963596728816, 1.), "larger core": (h, .33, 2.6009963596728816, 1.)}
    rows = list(pool.map(follow, [(k, v, w) for k, v in stars.items() for w in (0, 1)]))
    for r in rows:
        z, t = np.array(r["z"]), np.array(r["tau"])
        i = int(np.argmax(z[:, 1]/z[:, 0]))
        print(r["star"], f"C {r['c']:.4f}", ("lower", "upper")[r["which"]], f"starts {z[0]}, ends {z[-1]} at w tau {t[-1]*z[0, 0]:.3g}; largest width/frequency {z[i, 1]/z[i, 0]:.4f} at w tau {t[i]*z[0, 0]:.3g};",
              "slow", [f"{a:.6f} ({s:.3f})" for (a, _), s in zip(r["slow"], r["slow_shares"])], "rapid", [f"{a:.6f} ({s:.3f})" for (a, _), s in zip(r["rapid"], r["rapid_shares"])])
    one = coalescence()
    print("the two resonances coalesce:", one)
    return dict(tracks=rows, coalescence=one)


if __name__ == "__main__":
    t0 = time.time()
    with ProcessPoolExecutor(WORKERS) as pool:
        for what in sys.argv[1:]:
            save("laws_" + what, {"moments": study_moments, "window": study_window, "rate": study_rate, "layer": study_layer}[what](pool))
            print(f"{time.time() - t0:.0f} s", flush=True)
