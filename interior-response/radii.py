"""Which static responses can belong to one fluid body?  R_l: radius of the uniform star with the same mass and the same static response B_l.

    python radii.py newton     random layered Newtonian bodies: R_2 <= R_3 <= R_4 <= R if the density does not rise outwards, and what happens if it does
    python radii.py bodies     relativistic stars of many kinds, layered stars with density jumps of every size and depth, and stable gravastars; after stars.py table and ladder.py twins
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from numpy.polynomial import chebyshev
from scipy.optimize import brentq

from stars import WORKERS, load, nodes_for, save, static_response
from interior.matter import MATTER, Hybrid, Star, find
from interior.star import Polar
from interior.waves import lowest
from ladder import Body, first_level, rational, speed
from encounter.objects import stable

L = (2, 3, 4)
LOW, HIGH = .045, .425                                                       # compactness of the uniform stars used for comparison


def newton(r, rho):
    """R_l, l = 2, 3, 4, of bodies made of uniform layers: outer radii r and densities rho, one body per row.

    y: field of the matter inside r over the applied field at r.  It falls as r^(-2l-1) inside a layer, and 1/(1 + y) falls by s = 3 (density step)/(mean density inside r)/(2l + 1) where the density drops."""
    out = []
    for l in L:
        mass, y, inner = 0., 0., 0.
        for k in range(r.shape[1]):
            mass = mass + rho[:, k]*(r[:, k]**3 - inner**3)
            y = y*(inner/r[:, k])**(2*l + 1)
            step = rho[:, k] - (rho[:, k+1] if k + 1 < r.shape[1] else 0.)
            s = 3*step*r[:, k]**3/mass/(2*l + 1)
            y = (y + s*(1 + y))/(1 - s*(1 + y))
            inner = r[:, k]
        out.append(r[:, -1]*(y*(2*l - 2)/3)**(1/(2*l + 1)))
    return np.array(out).T


def random_bodies(count=20000, seed=5):
    """The smallest R_3/R_2, R_4/R_3 and R/R_4 among random bodies of two to eight layers with falling density."""
    rng, worst, spread = np.random.default_rng(seed), np.full(3, np.inf), 0.
    for n in range(2, 9):
        for power in (1., .2):                                              # layers spread over the radius, or close to the surface
            for size in (.03, .5, 3.):                                      # density steps from small to many powers of ten
                r = np.sort(rng.random((count, n))**power, 1)
                rho = 10**-np.cumsum(rng.exponential(size, (count, n)), 1)
                v = newton(r, rho)
                q = np.column_stack([v[:, 1]/v[:, 0], v[:, 2]/v[:, 1], r[:, -1]/v[:, 2]])
                worst, spread = np.minimum(worst, q.min(0)), max(spread, q[:, 0].max())
    return worst, spread, 7*2*3*count


def layered(centre, steps):
    """Star with an incompressible surface layer; at each enthalpy share*centre, from the surface inwards, the density jumps by the relative amount jump and the squared sound speed becomes v2."""
    matter = MATTER["uniform"]
    for share, jump, v2 in steps:
        matter = Hybrid(matter, centre*share, jump, v2)
    return Star(matter, centre)


def static_responses(star):
    return [static_response(float(Polar(star, l, nodes_for(star.matter))(0.).real), l, 1/star.c) for l in L]


def fluid(body):
    """Compactness, B_l and frequency of the quadrupole mode of (matter, c) or ("layers", central enthalpy, steps)."""
    star = layered(*body[1:]) if body[0] == "layers" else find(MATTER[body[0]], body[1])
    return star.c, static_responses(star), Body(body[0], star.c, star=star).z.real


def still(body):
    """The same without the mode."""
    star = layered(*body[1:])
    return star.c, static_responses(star)


def random_stars(count=400, seed=11):
    """Up to four layers of any thickness and compressibility, density steps from 1 per cent to a factor of 11."""
    rng, out = np.random.default_rng(seed), []
    for _ in range(count):
        n = rng.integers(1, 4)
        steps = zip(np.sort(rng.uniform(.02, .95, n)), 10**rng.uniform(-2, 1, n), rng.choice([np.inf, 1., .5, .2], n))
        out.append(("layers", float(rng.uniform(.05, 1.2)), tuple(tuple(float(v) for v in s) for s in steps)))
    return out


def weak_steps(centre, size=1e-3):
    """Where (18) is closest to equality: a uniform star whose density falls by a tiny step at some depth.  (1 - R_l/R)/size for steps at seven depths; a weak density gradient of any shape is a sum of such steps.
    R_l comes from uniform stars with nearly the same central enthalpy."""
    x = np.cos(np.pi*(np.arange(9) + .5)/9)
    stars = [Star(MATTER["uniform"], centre*(1 + .02*v)) for v in x]
    B, r = np.log([static_responses(s) for s in stars]), np.log([1/s.c for s in stars])
    middle, width, out = B.mean(0), np.ptp(B, axis=0), []
    fit = [chebyshev.chebfit((B[:, k] - middle[k])/width[k], r, 8) for k in range(len(L))]
    for share in (.002, .01, .05, .2, .5, .8, .95):
        star = layered(centre, [(share, size, np.inf)])
        y = (np.log(static_responses(star)) - middle)/width
        out.append(dict(c=star.c, depth=star.marks[0]/star.radius, missing=[(1 - star.c*np.exp(chebyshev.chebval(y[k], fit[k])))/size for k in range(len(L))]))
    return out


def hollow(body):
    """B_l of the gravastar ("GS", c, v^2)."""
    return [static_response(rational(body, "polar", l)(0.).real, l, 1/body[1]) for l in L]


def with_static(args):
    """The gravastar of compactness c with the static response B: its other responses and the frequency of its mode; None if there is no stable one."""
    B, c = args
    v2 = speed(B, c)
    if v2 is None or not stable(("GS", c, v2)):
        return None
    body = ("GS", c, float(v2))
    lam = rational(body)
    return body, hollow(body), lowest(lambda t: complex(lam(t)), 2, 1/c, first_level(lam, 1/c)).real


class Uniform:
    """R_l(B_l) and the frequency of the mode for uniform stars: log(B_l C^(2l+1)) and log(w C^(-3/2)) as polynomials in the compactness C."""

    def __init__(self, pool, n=28):
        x = np.cos(np.pi*(np.arange(n) + .5)/n)
        rows = list(pool.map(fluid, [("uniform", float(c)) for c in LOW + (HIGH - LOW)*(x + 1)/2]))
        values = [[np.log(b[k]*c**(2*l + 1)) for c, b, _ in rows] for k, l in enumerate(L)] + [[np.log(w/c**1.5) for c, _, w in rows]]
        self.fit = [chebyshev.chebfit(x, v, n - 1) for v in values]
        self.rest = max(float(np.abs(f[-3:]).max()) for f in self.fit)

    def value(self, k, c):
        return np.exp(chebyshev.chebval(2*(c - LOW)/(HIGH - LOW) - 1, self.fit[k]))

    def response(self, k, c):
        return self.value(k, c)/c**(2*L[k] + 1)

    def compare(self, w, B):
        """Frequency w over that of the uniform star with the same quadrupole response."""
        r = self.radii(B)[0]
        return w*r**1.5/self.value(-1, 1/r) if r else None

    def radii(self, B):
        """None where no uniform star has the response (negative, or as small as that of a body close to its horizon)."""
        out = []
        for k, b in enumerate(B):
            inside = self.response(k, HIGH) < b < self.response(k, LOW)
            out.append(1/brentq(lambda c: np.log(self.response(k, c)/b), LOW, HIGH, xtol=1e-14) if inside else None)     # noqa: B023
        return out


def partner(args):
    """R_l of a body with the static response B_l, by a direct search among uniform stars; near: a value close to it."""
    l, B, near = args
    f = lambda c: np.log(static_response(float(Polar(find(MATTER["uniform"], c), l, 24)(0.).real), l, 1/c)/B)                                  # noqa: E731
    a, b = .96/near, min(1.04/near, HIGH)
    while f(a) < 0:
        a *= .96
    while f(b) > 0:
        b = min(1.04*b, HIGH)
    return 1/brentq(f, a, b, xtol=1e-9)


def bodies(workers=WORKERS):
    """Stars, layered stars, gravastars on a grid of compactness and sound speed, and gravastars of many sizes with the static response of a given star."""
    stars = sorted({(r["matter"], r["c"]) for r in load("stars")}) + [("GNH3", .145), ("BGN1H1", .16), ("WFF1", .19), ("FPS", .21), ("ALF4", .27), ("PS", .13), ("BPAL12", .17), ("H7", .18), ("BBB2", .235), ("AP1", .28)]
    two = [("layers", centre, ((share, jump, np.inf),)) for centre in (.1, .25, .5, .8, 1.2) for share in (.02, .1, .3, .5, .7, .9) for jump in (.01, .3, 2., 20.)]
    many = random_stars()
    grid = [("GS", float(c), float(v2)) for c in np.arange(.14, .411, .03) for v2 in np.arange(.02, 1.001, .02)]
    grid = [g for g in grid if stable(g)]
    twins = [r for r in load("twins") if r["twin"]]
    pair = [r for r in twins if (r["matter"], r["c"]) == ("SLy", .1766)][0]
    with ProcessPoolExecutor(workers) as pool:
        uniform = Uniform(pool)
        some = [dict(body=b, c=c, B=B, radii=uniform.radii(B), frequency=w, over_uniform=uniform.compare(w, B)) for b, (c, B, w) in zip(stars + two, pool.map(fluid, stars + two))]
        more = [dict(body=b, c=c, B=B, radii=uniform.radii(B)) for b, (c, B) in zip(many, pool.map(still, many, chunksize=8))]
        steps = sum(pool.map(weak_steps, (.1, .25, .5, .8, 1.2, 1.5)), [])
        free = [dict(body=b, c=b[1], B=B, radii=uniform.radii(B)) for b, B in zip(grid, pool.map(hollow, grid, chunksize=8))]
        jobs = [(c, float(uniform.response(0, c)), x) for c in (.10, .15, .20, .25, .30) for x in (.70, .75, .80, .84, .88, .92, .96, 1., 1.05, 1.1, 1.2)]
        same = [dict(star=c, size=x, B=B, found=g) for (c, B, x), g in zip(jobs, pool.map(with_static, [(B, c/x) for c, B, x in jobs]))]
        like = [dict(matter=r["matter"], c=r["c"], body=tuple(r["twin"]), B=B, radii=uniform.radii(B)) for r, B in zip(twins, pool.map(hollow, [tuple(r["twin"]) for r in twins]))]
        star, orders = find(MATTER["SLy"], .1766), (2, 3, 4, 5, 6, 8, 10)
        B = {"star": [static_response(float(Polar(star, l, nodes_for(star.matter))(0.).real), l, 1/star.c) for l in orders],
             "gravastar": [static_response(rational(tuple(pair["twin"]), "polar", l)(0.).real, l, pair["twin_R"]) for l in orders]}
        near = {"star": .88/star.c, "gravastar": 1.05*pair["twin_R"]}
        high = dict(l=orders, R={"star": 1/star.c, "gravastar": pair["twin_R"]}, radii={k: list(pool.map(partner, [(l, b, near[k]) for l, b in zip(orders, B[k])])) for k in B})
    for r in same:
        if r["found"]:
            body, B, w = r.pop("found")
            r.update(body=body, c=body[1], B=B, radii=uniform.radii(B), frequency=w, over_uniform=uniform.compare(w, B))
    return dict(stars=some[:len(stars)], two_layers=some[len(stars):], random=more, weak_steps=steps, gravastars=free, same_response=same, twins=like, higher=high, rest=uniform.rest, from_statics=from_statics(some[:len(stars)]))


def from_statics(rows):
    """The frequency of the quadrupole mode from static numbers: w over that of the uniform star with the same B_2, minus 1, as a (c0 + c1 C + c2 a + c3 C^2) with a = R_3/R_2 - 1 and C = 1/R_2, or as a constant (B_2 alone).
    The coefficients always come from the other kinds of matter.  Largest and mean-square error."""
    a, C = np.array([r["radii"][1]/r["radii"][0] - 1 for r in rows]), np.array([1/r["radii"][0] for r in rows])
    w, kind, out = np.array([r["over_uniform"] for r in rows]) - 1, np.array([r["body"][0] for r in rows]), {}
    for name, A in (("B_2", np.ones((len(w), 1))), ("B_2 and B_3", np.column_stack([a, a*C, a*a, a*C*C]))):
        off = np.concatenate([w[kind == k] - A[kind == k] @ np.linalg.lstsq(A[kind != k], w[kind != k], rcond=None)[0] for k in np.unique(kind)])
        out[name] = [float(np.abs(off).max()), float(np.sqrt(np.mean(off**2)))]
    return out


def tell(data):
    ratio = lambda r, k=0: r["radii"][k+1]/r["radii"][k]                    # noqa: E731
    print(f"last coefficients of the uniform stars {data['rest']:.1e}")
    for name in ("stars", "two_layers", "random", "gravastars"):
        some = data[name]
        full = [r for r in some if None not in r["radii"]]
        size = np.array([r["radii"][0]*r["c"] for r in full])
        a, b = np.array([ratio(r) for r in full]), np.array([ratio(r, 1) for r in full])
        print(f"{name}: {len(some)} bodies up to C = {max(r['c'] for r in some):.3f}, {len(full)} with all three radii; R_3/R_2 {a.min():.7f} to {a.max():.4f}, R_4/R_3 {b.min():.7f} to {b.max():.4f}, R_2/R {size.min():.4f} to {size.max():.6f}")
        if "over_uniform" in some[0]:
            w = np.array([r["over_uniform"] for r in full])
            print(f"   frequency over that of the uniform star with the same B: {w.min():.4f} to {w.max():.4f}")
        elif name == "gravastars":
            print(f"   R_2 > R: {(size > 1).sum()}, of these R_3 < R_2: {((size > 1) & (a < 1)).sum()}; R_2 < R: {(size < 1).sum()}, of these R_3 < R_2: {((size < 1) & (a < 1)).sum()}")
    for name, (most, mean) in data["from_statics"].items():
        print(f"frequency of the mode from {name}, for kinds of matter not used in the fit: within {100*most:.2f} per cent, mean square {100*mean:.3f}")
    x = np.array([s["missing"] for s in data["weak_steps"]])
    print(f"weak steps, C {min(s['c'] for s in data['weak_steps']):.3f} to {max(s['c'] for s in data['weak_steps']):.3f}, r/R {min(s['depth'] for s in data['weak_steps']):.3f} to {max(s['depth'] for s in data['weak_steps']):.4f}:"
          f" (R_3 - R_2)/(R - R_2) {(1 - x[:, 1]/x[:, 0]).min():.5f} to {(1 - x[:, 1]/x[:, 0]).max():.4f}, (R_4 - R_3)/(R - R_3) {(1 - x[:, 2]/x[:, 1]).min():.5f} to {(1 - x[:, 2]/x[:, 1]).max():.4f}")
    print("gravastars with B and frequency of a star: R_3/R_2", [f"{ratio(r):.4f}" for r in data["twins"]], "R_2/R", [f"{r['radii'][0]*r['body'][1]:.4f}" for r in data["twins"]])
    high = data["higher"]
    for k, v in high["radii"].items():
        print(f"SLy 0.1766, {k}: R_l/R for l =", {l: f"{x/high['R'][k]:.4f}" for l, x in zip(high["l"], v)})
    for c in sorted({r["star"] for r in data["same_response"]}):
        rows = [r for r in data["same_response"] if r["star"] == c and "body" in r]
        w, a = np.array([r["over_uniform"] for r in rows]), np.array([ratio(r) for r in rows])
        print(f"gravastars with the B of the uniform star of C = {c}: R_3/R_2 = {np.interp(1, w, a):.4f} at equal frequency, frequency ratio {np.interp(1, a, w):.4f} at R_3 = R_2")


if __name__ == "__main__":
    what, t0 = sys.argv[1], time.time()
    if what == "newton":
        worst, spread, count = random_bodies()
        print(f"{count} random bodies: R_3/R_2 >= {worst[0]:.15f}, R_4/R_3 >= {worst[1]:.15f}, R/R_4 >= {worst[2]:.15f}, largest R_3/R_2 {spread:.3f}")
        r = np.array([[a, 1.] for a in (.5, .9, .99)])
        for low in (.5, .1, 1e-3):
            v = newton(r, np.array([[low, 1.]]*3))
            print(f"density inside / outside {low}: R_3/R_2 {np.round(v[:, 1]/v[:, 0], 4)} for an inner radius of .5, .9 and .99")
        save("radii_newton", dict(bodies=count, smallest=worst, largest=spread))
    else:
        data = bodies()
        tell(data)
        save("radii", data, rows=True)
    print(f"{time.time() - t0:.0f} s")
