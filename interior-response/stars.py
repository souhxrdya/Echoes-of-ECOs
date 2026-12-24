"""Response of fluid stars at their surface.  Mass 1.

    python stars.py benchmark     Love number, fundamental mode and slope against published values
    python stars.py table         levels, modes, polar against axial response and the damping that follows, l = 2, many kinds of matter
    python stars.py octupole      the same for l = 3 and 4
    python stars.py weak          first order in the compactness against the closed formula
    python stars.py equal         mode of different stars that share the static response
    python stars.py reference     damping from static response, frequency and M/R alone, with the polytrope that has the same M/R and static response
    python stars.py closed        damping from the closed formula, for all stars and gravastars above and for published modes of two other stars
"""
import json
import os
import sys
import time

for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(v, "1")
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import brentq

from interior import HERE
from interior.matter import MATTER, Pieces, Polytrope, Star, find
from interior.star import Axial, Polar, Response
from interior.waves import OneLevel, lowest, quadrupole, tail
from encounter.objects import static

WORKERS = 3


def save(name, data, rows=False):
    """rows: a dictionary of long lists, one entry of a list per line."""
    (HERE/"results").mkdir(exist_ok=True)
    one = lambda v, **k: json.dumps(v, default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x), **k)            # noqa: E731
    text = one(data, indent=1)
    if rows:
        text = "{\n" + ",\n".join(f' "{k}": ' + ("[\n  " + ",\n  ".join(map(one, v)) + "\n ]" if isinstance(v, list) and v else one(v)) for k, v in data.items()) + "\n}"
    (HERE/"results"/f"{name}.json").write_text(text + "\n", encoding="utf-8", newline="\n")


def load(name):
    return json.loads((HERE/"results"/f"{name}.json").read_text(encoding="utf-8"))


def nodes_for(matter):
    return 18 if matter.breaks else 24


def static_response(lam0, l, r):
    """B of U + B D from the logarithmic derivative at r."""
    u, du, d, dd = static(l, float(r), "polar")
    return (du - lam0*u)/(lam0*d - dd)


def moments(star, l):
    """Mass-weighted means of x^(2l-2) and x^(2l), x = r/R."""
    ends = [0.] + [m for m in star.marks if 1e-3*star.radius < m] + [star.radius]
    g, w = np.polynomial.legendre.leggauss(40)
    r = np.concatenate([(a + b)/2 + (b - a)/2*g for a, b in zip(ends[:-1], ends[1:])])
    w = np.concatenate([(b - a)/2*w for a, b in zip(ends[:-1], ends[1:])])
    h, _ = star.profile(r)
    dm = w*4*np.pi*r*r*star.matter(h)[1]
    x = r/star.radius
    return [float(np.sum(dm*x**k)/np.sum(dm)) for k in (2*l - 2, 2*l)]


def first_order(s, q, l=2):
    """Limit of (polar response without fluid levels - axial response) R/C for small C."""
    return -12/((l - 1)*l*(l + 2)) + (l + 1)*(l + 2)*(2*l + 1)/((l - 1)*(2*l + 3))*s - (l + 2)*(l + 3)/l*q


def study(args):
    name, c, l = args
    matter = MATTER[name]
    star = find(matter, c)
    p = Polar(star, l, nodes_for(matter))
    R = p.R
    polar, axial = Response(p), Response(Axial(p))
    k = polar.fluid
    z = lowest(polar, l, R, polar.w[k])
    space = {j for j, (w, g) in enumerate(zip(polar.w, polar.g)) if j != k and g*R > .01*w*w and any(abs(w/v - 1) < .03 for v in axial.w)}      # the axial response has them too
    fluid = tuple(j for j in range(len(polar.w)) if j not in space)
    lam0, d = float(polar(0.)), 1e-5/R**2
    slope = lambda f: float((f(d) - f(-d))/(2*d))                           # noqa: E731
    without = lambda t: polar(t, skip=fluid)                                # noqa: E731
    own = OneLevel(lam0, z.real, R, axial, l)
    others = [OneLevel(lam0, z.real, R, Response(Axial(Polar(find(MATTER[m], c), l, 24))), l) for m in ("uniform", "n=0.5") if m == "uniform" or c <= .3]
    # the f mode from static numbers alone: one level with the static value and slope that the axial response lacks
    d0 = float(axial(0.)) - lam0
    w2 = d0/(slope(polar) - slope(axial))
    from_static = lowest(lambda t: axial(t) - d0*w2/(w2 + t), l, R, np.sqrt(w2))
    hot = np.linspace(0, 1.5, 16)
    s, q = moments(star, l)
    return dict(matter=name, c=c, l=l, B=static_response(lam0, l, R), lam0R=lam0*R, slope_R=slope(polar)/R, mode=[z.real, -z.imag],
                levels=[[w*R, g*R**3] for w, g in zip(polar.w, polar.g)][:12], axial_levels=[w*R for w in axial.w[:3]], fluid=k, space=sorted(space),
                slope_share=float(polar.g[k]/polar.w[k]**4/slope(polar)),
                polar_rest=float(without(0.)*R), axial=float(axial(0.)*R), polar_rest_slope=slope(without)/R, axial_slope=slope(axial)/R,
                band=float(R*np.max(np.abs(without(-(hot/R)**2) - axial(-(hot/R)**2)))),
                damping=[x.gamma/-z.imag for x in [own] + others], from_static=[from_static.real/z.real, from_static.imag/z.imag], moments=[s, q], first_order=first_order(s, q, l)*c)


STARS = [(m, c, 2) for m, cs in (("uniform", (.05, .10, .15, .20, .25, .30, .33)), ("quark", (.10, .15, .20, .25)), ("causal", (.10, .15, .20, .25, .30, .35)),
                                 ("n=0.5", (.05, .10, .15, .20, .25, .30)), ("n=1", (.05, .10, .15, .20)), ("n=1.5", (.05, .10, .13)),
                                 ("SLy", (.12, .15, .1766, .20, .25, .30)), ("APR4", (.15, .20, .25, .30)), ("H4", (.12, .15, .20, .25)), ("MS1", (.12, .15, .20, .25)),
                                 ("ALF2", (.15, .20, .25)), ("ENG", (.15, .20, .25, .30)), ("MPA1", (.15, .20, .25, .30))) for c in cs]


def show(rows):
    for r in rows:
        print(f"{r['matter']:8s} C {r['c']:<6} l {r['l']} B/R^5 {r['B']*r['c']**(2*r['l'] + 1):9.5f} w {r['mode'][0]:.6f} g {r['mode'][1]:.4e}  rest {r['polar_rest']:.4f} axial {r['axial']:.4f} (1st order {r['first_order']:+.4f})  "
              f"band {r['band']:.4f}  from static {r['from_static'][0]:.4f} {r['from_static'][1]:.4f}  damping {' '.join(f'{x:.4f}' for x in r['damping'])}  share {r['slope_share']:.3f}  space {[round(r['levels'][j][0], 3) for j in r['space'] if j < len(r['levels'])]} axial {[round(x, 3) for x in r['axial_levels'][:2]]} negative {sum(g < 0 for _, g in r['levels'])}", flush=True)


def run(name, jobs):
    t = time.time()
    with ProcessPoolExecutor(WORKERS) as pool:
        rows = list(pool.map(study, jobs))
    show(rows)
    save(name, rows)
    print(f"{time.time() - t:.0f} s")


# McLoughlin and Solon, arXiv:2611.33285, table II: k2, their g2/R^7, Re w R, 1e5 gamma R
PUBLISHED = {("n=0.5", .05): (.323807, 70.4679, .233992, .758710), ("n=0.5", .10): (.224908, 24.6037, .330561, 4.77948), ("n=0.5", .15): (.148811, 11.1717, .402253, 12.3347),
             ("n=0.5", .20): (.0920820, 5.51651, .458114, 21.1272), ("n=0.5", .25): (.0514871, 2.76730, .499769, 26.9514), ("n=0.5", .30): (.0239166, 1.33050, .525252, 24.8979),
             ("n=1", .05): (.179190, 28.3972, .275424, 1.12983), ("n=1", .10): (.117101, 9.44134, .389343, 6.89141), ("n=1", .15): (.0707513, 3.99596, .474140, 16.9596),
             ("n=1", .20): (.0372906, 1.75005, .541126, 26.6487), ("n=1.5", .05): (.0917059, 10.3522, .328007, 1.66924), ("n=1.5", .10): (.0531912, 3.09285, .466087, 9.62389),
             ("n=1.5", .13): (.0352425, 1.64245, .532738, 16.5994), ("SLy", .15): (.0898142, 5.51705, .451533, 15.7061), ("SLy", .1766): (.0761666, 4.30595, .474753, 20.3339),
             ("SLy", .20): (.0635330, 3.40248, .492936, 23.9794), ("SLy", .25): (.0381787, 1.94720, .524034, 28.2872), ("SLy", .30): (.0178675, .997925, .541981, 24.1680)}


def benchmark():
    """Largest relative difference from the published numbers; reads the table."""
    out = []
    for r in load("stars"):
        key = (r["matter"], r["c"])
        if r["l"] == 2 and key in PUBLISHED:
            R = 1/r["c"]
            u, _, d, _ = static(2, R, "polar")
            mine = r["B"]/R**5/12, r["slope_R"]*R*(u + r["B"]*d)**2/5/R**7, r["mode"][0]*R, 1e5*r["mode"][1]*R
            out.append(dict(matter=key[0], c=key[1], mine=mine, published=PUBLISHED[key], relative=[a/b - 1 for a, b in zip(mine, PUBLISHED[key])]))
            print(key, " ".join(f"{x:+.1e}" for x in out[-1]["relative"]))
    save("benchmark", out)


def weak(args):
    """Polar response without fluid levels minus axial response over C at three small C, and the limit C -> 0."""
    name, l = args
    d, cs = [], np.array([.005, .01, .02])
    for c in cs:
        p = Polar(find(EXTRA[name], c, low=.3*c, top=.4), l, 22)
        t, g = p.levels(((l + 3.2)/p.R)**2)
        d.append(((p(0.).real + np.sum(g.real/-t.real))*p.R - Axial(p)(0.).real*p.R)/c)
    z = np.array(d)
    for k in range(1, 3):
        z = np.array([(cs[i + k]*z[i] - cs[i]*z[i + 1])/(cs[i + k] - cs[i]) for i in range(len(z) - 1)])
    s, q = moments(find(EXTRA[name], 1e-4, low=2e-5, top=.4), l)
    return dict(matter=name, l=l, c=cs, difference=d, limit=float(z[0]), formula=first_order(s, q, l), moments=[s, q])


def with_response(args):
    """The star of one kind of matter with a given static response, and its mode; None if it does not exist up to the maximum mass."""
    name, B, l = args
    matter = MATTER[name]

    def f(h):
        p = Polar(Star(matter, h, 1e-11), l, 18)
        return np.log(static_response(float(p(0.).real), l, p.R)/B)
    a, b = .05, .0575
    while f(b) > 0:
        a, b = b, 1.15*b
        if Star(matter, b, 1e-11).mass < Star(matter, a, 1e-11).mass:
            return None
    star = Star(matter, brentq(f, a, b, xtol=1e-11))
    polar = Response(Polar(star, l, nodes_for(matter)))
    z = lowest(polar, l, polar.R, polar.w[polar.fluid])
    return dict(matter=name, B=static_response(float(polar(0.)), l, polar.R), l=l, c=star.c, mode=[z.real, -z.imag])


EXTRA = {**MATTER, "n=0.25": Polytrope(.25), "n=0.75": Polytrope(.75)}


# Gao and Steinhoff, arXiv 2611.14243, table I: frequency in Hz, tidal deformability of the mode, damping time in s from the quadrupole formula and from the complete star
OTHERS = {1.2: [(533.7, 8.55e-3, 5.7e7, 5.0e7), (906.8, 2.21e-3, 9.2e6, 7.4e6), (1158.1, 2.91e-3, 1.6e6, 1.2e6), (1351.0, 1.31e-2, 1.4e5, 9.9e4), (1552.7, 1610., .50, .35),
                (1628.6, 2.51e-2, 2.4e4, 1.9e4), (1824.3, 2.14e-3, 1.4e5, 9.9e4)],
          1.5: [(645.3, 1.37e-3, 3.7e7, 3.1e7), (804.0, 9.57e-2, 1.4e5, 1.1e5), (1098.4, 3.97e-4, 5.3e6, 3.8e6), (1424.2, 1.13e-3, 3.9e5, 2.5e5), (1651.8, 3.83e-2, 4.7e3, 2.2e3),
                (1695.7, 405., .38, .23)]}
# Saketh, Ghosh and Andersson, arXiv 2606.14405, table I (matter BSk22): mass, radius in km, real and imaginary part of the f mode per km, strength A of k2(w) at this resonance
SCATTERED = [(1.4, 13.04, .03447, 1.2646e-5, .1036), (1.6, 12.98, .03628, 1.58536e-5, .09187), (1.98, 12.59, .04034, 2.14998e-5, .06781)]
SUN, KM = 4.925490947e-6, 1.476625038                                       # s, km


def reference(c, B):
    """The polytrope with the compactness c and the static response B (l = 2) of a star; stands for a star of which only these two numbers are known.  Returns its index
    (0: uniform density) and the star."""
    low = [None]

    def miss(n):
        star = find(Polytrope(n) if n else MATTER["uniform"], c, low=low[0])
        low[0] = .6*star.centre
        p = Polar(star, 2, 18)
        return np.log(static_response(float(p(0.).real), 2, p.R)/B), star

    def nearest(n, down):
        """The same at n, or at the first of down(n), down(down(n)), ... for which a star this compact exists."""
        for _ in range(30):
            try:
                return n, *miss(n)
            except ValueError:
                n = down(n)
        raise ValueError(f"no polytrope with M/R = {c}")
    n0, f0, star = nearest(.5, lambda n: .7*n)
    n1 = 1.2*n0
    for _ in range(20):
        n1, f1, star = nearest(n1, lambda n: (n0 + n)/2)
        if abs(f1) < 1e-6:
            return n1, star
        n0, f0, n1 = n1, f1, max(n1 - f1*(n1 - n0)/(f1 - f0), 0.)
    raise ValueError(f"no polytrope with M/R = {c} and B = {B}")


def known(args):
    """What follows for a star of the table from M/R and B alone (frequency of the reference polytrope), and from M/R, B and the frequency (damping)."""
    x, c, w = args, args["c"], args["mode"][0]
    n, star = reference(c, x["B"])
    p = Polar(star, 2, 24)
    polar = Response(p)
    z = lowest(polar, 2, p.R, polar.w[polar.fluid])
    m = OneLevel(x["lam0R"]*c, w, 1/c, Response(Axial(p)))
    return dict(matter=x["matter"], c=c, B=x["B"], index=n, frequency=z.real/w, damping=m.gamma/x["mode"][1], both=-z.imag/x["mode"][1], shift_over_width=(z.real - w)/x["mode"][1])


def rests(c, l=2):
    """Axial responses of a uniform star and of a polytrope of the same M/R (used for the first set of withheld.py)."""
    return [Response(Axial(Polar(find(MATTER[m], c), l, 24))) for m in ("uniform", "n=1" if c <= .2 else "n=0.5")]


def unseen(args):
    """Damping of a published star from M/R and the real frequency alone.  The static response is that of the polytrope n = 1/2 with the same frequency."""
    mass, km, w, g, strength = args
    m, c = mass*KM, mass*KM/km
    w, g = w*m, g*m
    f = lambda b: np.log(with_response(("n=0.5", float(np.exp(b)), 2))["mode"][0]/w)                # noqa: E731
    b0 = np.log(11*strength/c**5)
    b1 = b0 + .02
    f0, f1 = f(b0), f(b1)
    while abs(f1) > 1e-7:
        b0, f0, b1 = b1, f1, b1 - f1*(b1 - b0)/(f1 - f0)
        f1 = f(b1)
    B = float(np.exp(b1))
    index, star = reference(c, B)
    u, du, d, dd = static(2, 1/c, "polar")
    two = OneLevel((du + B*dd)/(u + B*d), w, 1/c, Response(Axial(Polar(star, 2, 24))))
    return dict(mass=mass, c=c, w=w, B=B, index=index, damping=two.gamma/g, closed=quadrupole(B, w)*tail(w)/g, flat=quadrupole(B, w)/g, strength_over_k2=12*strength/c**5/B)


def closed():
    """Damping B w^(2l+2)/(2 (2l-1)!! (2l+1)!!) times the tail factor over the true one."""
    out = {"stars": [], "gravastars": [], "published": []}
    for x in load("stars") + load("stars_l3_l4"):
        (w, g), B, l = x["mode"], x["B"], x["l"]
        still = static_response(x["axial"]*x["c"], l, 1/x["c"])             # static response of the star without motion of matter
        out["stars"].append(dict(matter=x["matter"], c=x["c"], l=l, w=w, flat=quadrupole(B, w, l)/g, closed=quadrupole(B, w, l)*tail(w, l)/g, still=still/B, moving=quadrupole(B - still, w, l)*tail(w, l)/g))
    for x in load("twins"):
        w, g = x["twin_mode"]
        out["gravastars"].append(dict(object=x["twin"], w=w, flat=quadrupole(x["twin_B"], w)/g, closed=quadrupole(x["twin_B"], w)*tail(w)/g))
    for m, rows in OTHERS.items():
        for f, lam, flat, true in rows:
            w = 2*np.pi*f*m*SUN
            mine = m*SUN/quadrupole(18*lam, w)
            out["published"].append(dict(mass=m, frequency=f, w=w, published=[flat, true], flat=mine, closed=mine/tail(w)))
    out["fundamental"] = []                                                 # these two modes with the complete outside: M/R, Lambda and the frequency are all that is used
    for m, km in ((1.2, 12.99), (1.5, 12.93)):
        f, lam, _, true = max(OTHERS[m], key=lambda x: x[1])
        w, R = 2*np.pi*f*m*SUN, km/(m*KM)
        u, du, d, dd = static(2, R, "polar")
        lam0 = (du + 18*lam*dd)/(u + 18*lam*d)
        index, star = reference(1/R, 18*lam)
        rest = Response(Axial(Polar(star, 2, 24)))
        out["fundamental"].append(dict(mass=m, c=1/R, w=w, published=true, index=index, predicted=m*SUN/OneLevel(lam0, w, R, rest).gamma, other_rests=[m*SUN/OneLevel(lam0, w, R, r).gamma for r in rests(1/R)]))
        print(out["fundamental"][-1])
    with ProcessPoolExecutor(WORKERS) as pool:
        out["from M/R and frequency"] = list(pool.map(unseen, SCATTERED))
    for x in out["from M/R and frequency"]:
        print("from M/R and frequency alone:", x)
    for x in out["stars"] + out["gravastars"]:
        print(f"{x.get('matter', ''):8s} {x.get('c') or x['object']} l {x.get('l', 2)}  w {x['w']:.5f}  flat {x['flat']:.4f}  closed {x['closed']:.4f}  with B - B_still {x.get('moving', 0):.4f}")
    for x in out["published"]:
        print(f"{x['mass']} {x['frequency']:7.1f} Hz  published {x['published'][0]:.2g} {x['published'][1]:.2g} s   quadrupole formula {x['flat']:.3g}  with tail {x['closed']:.3g}")
    save("closed", out)


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "table":
        run("stars", STARS)
    elif what == "octupole":
        run("stars_l3_l4", [(m, c, l) for l in (3, 4) for m, c in (("uniform", .15), ("uniform", .25), ("n=1", .10), ("n=1", .15), ("SLy", .15), ("SLy", .25), ("H4", .15))])
    elif what == "benchmark":
        benchmark()
    elif what == "closed":
        closed()
    elif what == "equal":
        soft, apart = ("PS", "BPAL12"), ("n=0.5", "n=1", "uniform")
        kinds, values = ("SLy", "APR4", "H4", "MS1", "ALF2", "ENG", "MPA1") + soft + apart, (1e5, 3e4, 1e4, 3e3, 1e3, 3e2, 1e2)
        with ProcessPoolExecutor(WORKERS) as pool:
            rows = [r for r in pool.map(with_response, [(k, B, 2) for B in values for k in kinds]) if r]
        for B in values:
            r = {x["matter"]: x for x in rows if abs(x["B"]/B - 1) < 1e-5}
            real = np.array([x["mode"] for k, x in r.items() if k not in soft + apart])
            middle = (real.max(0) + real.min(0))/2
            print(f"B {B:8.0f} C {min(x['c'] for x in r.values()):.3f}-{max(x['c'] for x in r.values()):.3f}  {len(real)} laws: w {middle[0]:.6f} +- {(np.ptp(real[:, 0])/2/middle[0]):.1e}  gamma {middle[1]:.4e} +- {(np.ptp(real[:, 1])/2/middle[1]):.1e}  others",
                  {k: [f"{y/m - 1:+.1e}" for y, m in zip(r[k]["mode"], middle)] for k in soft + apart if k in r})
        save("stars_equal", rows)
    elif what == "reference":
        jobs = [x for x in load("stars") if x["matter"] in Pieces.TABLE or x["matter"] in ("quark", "causal")]
        with ProcessPoolExecutor(WORKERS) as pool:
            rows = list(pool.map(known, jobs))
        for r in rows:
            print(f"{r['matter']:7s} C {r['c']:.4f} index {r['index']:.4f}  damping {r['damping']:.5f}  the polytrope itself: frequency {r['frequency']:.5f}, damping {r['both']:.5f}")
        save("reference", rows)
    elif what == "weak":
        jobs = [(m, 2) for m in ("uniform", "n=0.25", "n=0.5", "n=0.75", "n=1", "n=1.5")] + [(m, 3) for m in ("uniform", "n=0.5", "n=1")] + [(m, 4) for m in ("uniform", "n=1")]
        with ProcessPoolExecutor(WORKERS) as pool:
            rows = list(pool.map(weak, jobs))
        for r in rows:
            print(f"{r['matter']:8s} l {r['l']}: limit {r['limit']:.5f} formula {r['formula']:.5f}")
        save("weak", rows)
