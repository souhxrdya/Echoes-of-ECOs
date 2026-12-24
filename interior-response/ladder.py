"""How many numbers of a star does the wave of an encounter need?  l = 2, energy norm unless stated otherwise.

    python ladder.py waves        waves of the hole for eight orbits (once; kept in runs/, not tracked)
    python ladder.py stars        models that know one, two, three or four numbers of a star against the complete star
    python ladder.py twins        gravastars with the static response and the mode frequency of a star
    python ladder.py equal        different stars with one static response
    python ladder.py octupole     one star and its gravastar for l = 3 as well
    python ladder.py curves       lambda of a star, of its gravastar (at the same radius) and without the f mode, against frequency
    python ladder.py resolution   static response, f mode, first p mode and weakest strength of 21 stars with fewer and more nodes
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import brentq

from stars import HERE, WORKERS, load, nodes_for, reference, save, static_response
from interior.matter import MATTER, find
from interior.star import Axial, Polar, Response
from interior.waves import Encounter, Exterior, Grid, Level, OneLevel, hole, lowest, mode, outside, through, window
from encounter.objects import inner, stable, static
from encounter.orbit import flux
from encounter.radial import Waves

ORBITS = [(5.5, 0.), (6.5, 0.), (7.5, 0.), (9., 0.), (12., 0.), (16., 0.), (7.5, .3), (7.5, .6)]
RUNS = HERE/"runs"
CASES = [("uniform", .20), ("causal", .30), ("n=0.5", .25), ("n=1", .15), ("SLy", .15), ("SLy", .1766), ("SLy", .25), ("SLy", .30), ("APR4", .20), ("H4", .15), ("MS1", .15), ("ALF2", .20)]


def drive(l=2):
    return np.load(RUNS/("hole.npz" if l == 2 else f"hole_l{l}.npz"))["z"]


class Body:
    """A star with everything the models need."""

    def __init__(self, name, c, l=2, star=None, nodes=None):
        """A star of the table, or the given one (name and c are labels then)."""
        self.name, self.c = name, c
        star = star or find(MATTER[name], c)
        p = Polar(star, l, nodes or nodes_for(star.matter))
        self.R, self.polar, self.axial = p.R, Response(p), Response(Axial(p))
        self.lam0 = float(self.polar(0.))
        self.B = static_response(self.lam0, l, self.R)
        k = self.polar.fluid
        self.extra = [j for j in self.polar.weak if self.polar.w[j] < self.polar.w[k]]                # oscillations below the f mode
        self.z = lowest(lambda t: self.polar(t, self.extra), l, self.R, self.polar.w[k])
        if self.extra:
            self.z = mode(self.polar, l, self.R, self.z)
        d = 1e-5/self.R**2
        self.slope = float((self.polar(d) - self.polar(-d))/(2*d))

    def lines(self, top=.78):
        """(frequency, width) of all modes in the band.  Every grid has to know them: the line of a p mode is far narrower than the panels, and its energy is lost without a trace if no node hits it."""
        p, out = self.polar, [(self.z.real, -self.z.imag)]
        for j in p.weak:
            w, g = p.w[j], p.g[j]
            if w < top and g/w**2 > 1e-8*p.g[p.fluid]/p.w[p.fluid]**2:
                out.append(narrow(lambda t: p(t, [j]), w, g, p.l, self.R))
        return out

    def shares(self, top=.78):
        """(frequency, share of the static response over that of the f level) of the weak levels in the band."""
        p = self.polar
        return [(p.w[j], p.g[j]/p.w[j]**2/(p.g[p.fluid]/p.w[p.fluid]**2)) for j in p.weak if p.w[j] < top]


def narrow(rest, w, g, l, r):
    """(frequency, width) of the mode that a weak level -g/(w^2 + t) adds to the response rest.  It lies next to the level, at z^2 = w^2 - g/(rest(z) - outside(z)); a search that starts at the
    level may end at a different mode."""
    z = complex(w)
    for _ in range(6):
        z = np.sqrt(w*w - g/(rest(-z*z) - outside(l, z, r)))
    return z.real, -z.imag


def uniform(c):
    return Response(Axial(Polar(find(MATTER["uniform"], c), 2, 24)))


def standin(c, B):
    """Axial response of the polytrope with this compactness and static response, and the weak modes of this polytrope."""
    p = Body("reference", c, star=reference(c, B)[1])
    return p.axial, p.lines()[1:]


def static_edge(B, r):
    u, du, d, dd = static(2, float(r), "polar")
    return (du + B*dd)/(u + B*d)


def errors(grid, waves, exact, model):
    """Energy-norm error of a model over the exact change, for each orbit."""
    return [grid.energy(e.change(model) - e.change(exact))/grid.energy(e.change(exact)) for e in waves]


def star(args):
    name, c = args
    q, z = Body(name, c), drive()
    R = q.R
    allowed = [k for k, (rp, _) in enumerate(ORBITS) if rp > 1.08*R]
    out = Exterior(R)
    like, foreseen = standin(c, q.B)
    grid = Grid(q.lines() + foreseen)
    e = {p: np.column_stack([grid.finer(out.f[p][:, k]) for k in range(4)]) for p in out.f}
    t = -grid.w**2
    waves = [Encounter(z[k], grid) for k in allowed]
    exact = {"polar": through(q.polar(t), e["polar"]), "axial": through(q.axial(t), e["axial"])}
    even = uniform(c)
    n = q.slope - q.polar.g[q.polar.fluid]/q.polar.w[q.polar.fluid]**4
    models = {"static": {"polar": through(q.lam0, e["polar"]), "axial": through(float(q.axial(0.)), e["axial"])}}
    two, crude = (OneLevel(q.lam0, q.z.real, R, f) for f in (like, even))
    models["static, frequency"] = {"polar": through(two(t), e["polar"]), "axial": through(like(t), e["axial"])}
    models["static, frequency, uniform star"] = {"polar": through(crude(t), e["polar"]), "axial": through(even(t), e["axial"])}
    far = 1.15*R                                                            # the same two numbers, a wrong radius, uniform star
    out2 = Exterior(far)
    e2 = {p: np.column_stack([grid.finer(out2.f[p][:, k]) for k in range(4)]) for p in out2.f}
    even2 = uniform(1/far)
    three = OneLevel(static_edge(q.B, far), q.z.real, far, even2)
    models["static, frequency, wrong radius"] = {"polar": through(three(t), e2["polar"]), "axial": through(even2(t), e2["axial"])}
    lv = Level(q.lam0, q.z, R, R/6)
    models["static, frequency, damping"] = {"polar": through(lv(t), e["polar"]), "axial": models["static, frequency"]["axial"]}
    ls = Level.with_slope(q.lam0, q.z, R, q.slope)
    models["static, frequency, damping, slope"] = {"polar": through(ls(t), e["polar"]), "axial": models["static, frequency"]["axial"]}
    size = [grid.energy(x.change(exact))/grid.energy(x.psi) for x in waves]
    row = dict(matter=name, c=c, R=R, B=q.B, mode=[q.z.real, -q.z.imag], n_over_R=n/R, orbits=[ORBITS[k] for k in allowed], size=size,
               axial_share=[(grid.energy(x.change({"axial": exact["axial"]}))/grid.energy(x.change(exact)))**2 for x in waves],
               gamma=dict(two=two.gamma/-q.z.imag, uniform_star=crude.gamma/-q.z.imag, wrong_radius=three.gamma/-q.z.imag),
               error={k: errors(grid, waves, exact, v) for k, v in models.items()})
    row["p_modes"], row["p_levels"] = q.lines()[1:], q.shares()
    total = [grid.energy(x.change({"polar": exact["polar"]})) for x in waves]
    row["line_formula"] = [in_lines(x, grid, q.lines()[:1])/n**2 for x, n in zip(waves, total)]
    row["p_lines"] = [in_lines(x, grid, q.lines()[1:])**.5/n for x, n in zip(waves, total)]            # what the model leaves out, for the star itself
    row["p_lines_of_reference"] = [in_lines(x, grid, foreseen)**.5/n for x, n in zip(waves, total)]     # and as the polytrope with the same M/R and B has it
    return row


def in_lines(x, grid, lines):
    """Energy (11) that an encounter leaves in modes (frequency, width), polar harmonics; the grid has to know the lines."""
    return float(sum(4*np.pi*g*abs(Waves(2, w).a_in)**2*w**2*np.sum(np.abs(x.horizon[np.argmin(np.abs(grid.w - w))][::2])**2) for w, g in lines))


# gravastars with two numbers of a star

def rational(obj, parity="polar", l=2):
    """lambda(t) of a gravastar."""
    def lam(t):
        t = np.asarray(t)
        v = np.array([inner(obj, l, np.sqrt(complex(z)), parity) for z in t.ravel()])
        return v.reshape(t.shape) if t.shape else complex(v[0])
    return lam


def speed(B, c):
    """Squared sound speed of the shell for which a stable gravastar of compactness c has the static response B > 0 (it falls with v^2); None if there is none."""
    R = 1/c
    low = 1/((R - 2)*(2*R + 2))                                              # the spring vanishes
    f = lambda v2: 1/static_response(rational(("GS", c, v2))(0.).real, 2, R) - 1/B                # noqa: E731
    v = low + (min((2*R + 1)/(2*(R - 2)), 1.2) - low)*np.linspace(.001, .97, 40)**2
    y = np.array([f(x) for x in v])
    for i in np.nonzero((y[:-1] < 0) & (y[1:] >= 0))[0]:
        if abs(y[i]) + abs(y[i+1]) < 50/B + .01:
            return brentq(f, v[i], v[i+1], xtol=1e-15)
    return None


def twin(B, w, c0):
    """(c, v^2) of the gravastar with static response B whose mode has the real part w."""
    def miss(c):
        v2 = speed(B, c)
        if v2 is None:
            return None, None
        lam = rational(("GS", c, v2))
        return np.arctan(lam(-w*w).real/3/c) - np.arctan(outside(2, w, 1/c).real/3/c), v2
    last = None
    for c in np.arange(c0, .37, .01):
        m, v2 = miss(c)
        if m is not None and last is not None and last[1]*m < 0 and abs(last[1]) + abs(m) < 1.5:
            q = brentq(lambda x: miss(x)[0], last[0], c, xtol=1e-12)
            for _ in range(4):                                              # the real part of the complex mode instead of the real crossing
                obj = ("GS", float(q), float(miss(q)[1]))
                z = mode(rational(obj), 2, 1/q, w - 1e-4j*w)
                h = 1e-6
                other = ("GS", float(q + h), float(miss(q + h)[1]))
                q -= (z.real - w)*h/(mode(rational(other), 2, 1/(q + h), z).real - z.real)
                if abs(z.real - w) < 1e-12:
                    break
            return obj, z
        last = None if m is None else (c, m)
    return None, None


TIMES = np.arange(-200., 3000.1, 2.)


def compare(q, others):
    """Change of the wave by a star q against that by other objects [(lambda polar, lambda axial, radius, lines)], for all orbits outside all of them."""
    z = drive()
    grid = Grid(q.lines() + [x for *_, lines in others for x in lines])
    far = max([q.R] + [r for _, _, r, _ in others])
    allowed = [k for k, (rp, _) in enumerate(ORBITS) if rp > 1.05*far]
    waves, t = [Encounter(z[k], grid) for k in allowed], -grid.w**2
    out = []
    for polar, axial, r, _ in [(q.polar, q.axial, q.R, None)] + others:
        e = Exterior(r)
        e = {p: np.column_stack([grid.finer(e.f[p][:, k]) for k in range(4)]) for p in e.f}
        out.append({"polar": through(polar(t), e["polar"]), "axial": through(axial(t), e["axial"])})
    rows = []
    for b in out[1:]:
        row = dict(orbits=[ORBITS[k] for k in allowed], size=[grid.energy(x.change(out[0]))/grid.energy(x.psi) for x in waves],
                   error=[grid.energy(x.change(b) - x.change(out[0]))/grid.energy(x.change(out[0])) for x in waves],
                   of_whole=[grid.energy(x.change(b) - x.change(out[0]))/grid.energy(x.change(out[0]) + x.psi) for x in waves], window=[])
        for x in waves:
            f = window(grid, x.change(b) - x.change(out[0]), x.change(out[0]), TIMES)
            row["window"].append([float(f[np.searchsorted(TIMES, s)]) for s in (50, 100, 300, 1000, 3000)])
        rows.append(row)
    return rows


def twins(args):
    name, c = args
    q = Body(name, c)
    obj, z = twin(q.B, q.z.real, c)
    if obj is None:
        return dict(matter=name, c=c, twin=None)
    r = 1/obj[1]
    row = compare(q, [(rational(obj), rational(obj, "axial"), r, [(z.real, -z.imag)])])[0]
    return dict(matter=name, c=c, R=q.R, B=q.B, mode=[q.z.real, -q.z.imag], twin=obj, twin_R=r, twin_B=static_response(rational(obj)(0.).real, 2, r), twin_mode=[z.real, -z.imag],
                stable=stable(obj), gamma=z.imag/q.z.imag, **row)


def same_response(args):
    """Another star with the static response of the 1.4 solar-mass SLy star."""
    name, B = args
    matter = MATTER[name]
    f = lambda c: np.log(static_response(float(Polar(find(matter, c), 2, nodes_for(matter))(0.).real), 2, 1/c)/B)                # noqa: E731
    c0, c1 = .17, .18
    f0, f1 = f(c0), f(c1)
    for _ in range(12):
        c0, f0, c1 = c1, f1, c1 - f1*(c1 - c0)/(f1 - f0)
        if abs(c1 - c0) < 1e-10:
            break
        f1 = f(c1)
    a, b = Body("SLy", .1766), Body(name, float(c1))
    row = compare(a, [(b.polar, b.axial, b.R, b.lines())])[0]
    return dict(matter=name, c=float(c1), B=b.B, reference=dict(matter="SLy", c=.1766, B=a.B, mode=[a.z.real, -a.z.imag]), mode=[b.z.real, -b.z.imag], **row)


def first_level(lam, r):
    """Lowest real frequency at which Psi = 0 at the edge: lambda falls to -inf below a level and returns from +inf above it."""
    x = np.linspace(.05, 4, 800)/r
    v = 1/lam(-x*x).real
    i = np.nonzero((v[:-1] < 0) & (v[1:] > 0))[0][0]
    with np.errstate(divide="ignore", invalid="ignore"):                    # the search may end on the pole itself
        return brentq(lambda y: float(1/lam(-y*y).real), x[i], x[i+1], xtol=1e-14)


def octupole(args):
    """Energies (l = 2 and 3, with their factors) of the hole's wave, of the change by a star and by its gravastar, and of the difference between the two."""
    name, c, obj, l = args
    q, z = Body(name, c, l), drive(l)
    r = 1/obj[1]
    lam = rational(obj, "polar", l)
    m = lowest(lambda t: complex(lam(t)), l, r, first_level(lam, r))
    grid = Grid(q.lines() + [(m.real, -m.imag)], l)
    t, b = -grid.w**2, []
    for polar, axial, a in ((q.polar, q.axial, q.R), (lam, rational(obj, "axial", l), r)):
        e = Exterior(a, l)
        e = {p: np.column_stack([grid.finer(e.f[p][:, k]) for k in range(4)]) for p in e.f}
        b.append({"polar": through(polar(t), e["polar"]), "axial": through(axial(t), e["axial"])})
    rows = []
    for k, (rp, _) in enumerate(ORBITS[:4]):
        if rp > 1.05*q.R:
            x = Encounter(z[k], grid)
            one, two = x.change(b[0]), x.change(b[1])
            rows.append(dict(orbit=ORBITS[k], hole=flux(l)*grid.energy(x.psi)**2, star=flux(l)*grid.energy(one)**2, gravastar=flux(l)*grid.energy(two)**2, difference=flux(l)*grid.energy(one - two)**2))
    return dict(l=l, star=dict(B=q.B, mode=[q.z.real, -q.z.imag]), gravastar=dict(B=static_response(lam(0.).real, l, r), mode=[m.real, -m.imag]), rows=rows)


def multipoles(args):
    """Static responses B_l, l = 2, 3, 4, of a star or gravastar."""
    if args[0] == "GS":
        return [static_response(rational(args, "polar", l)(0.).real, l, 1/args[1]) for l in (2, 3, 4)]
    star = find(MATTER[args[0]], args[1])
    return [static_response(float(Polar(star, l, nodes_for(star.matter))(0.).real), l, 1/args[1]) for l in (2, 3, 4)]


def curves(name, c, obj):
    """R lambda at the surface of the star for its polar and axial response, without the term of the f mode, and for the gravastar, carried outwards from its own surface."""
    q, w = Body(name, c), np.linspace(.004, .5, 249)
    own, out = rational(obj), dict(matter=name, c=c, twin=obj, w=w, star=[], without=[], axial=[], gravastar=[])
    for x in w:
        t, e = -x*x, Waves(2, x)
        at = np.array([1/obj[1], q.R])
        (u, du), (v, dv) = e.inn(at, "polar"), e.out(at, "polar")
        lam = own(t)
        b = -(du[0] - lam*u[0])/(dv[0] - lam*v[0])
        for k, y in (("star", q.polar(t)), ("without", q.polar(t, skip=(q.polar.fluid,))), ("axial", q.axial(t)), ("gravastar", (du[1] + b*dv[1])/(u[1] + b*v[1]))):
            out[k].append(float(np.real(y)*q.R))
    return out


def resolution(args):
    """The same star with fewer and with more nodes per domain than all studies use (the row in the middle)."""
    name, c = args
    rows, usual = [], nodes_for(MATTER[name])
    for n in (usual - 4, usual, usual + 6):
        q = Body(name, c, nodes=n)
        p, low = q.polar, q.polar.weak
        rows.append(dict(nodes=n, B=q.B, mode=[q.z.real, -q.z.imag], p_mode=q.lines()[1] if len(q.lines()) > 1 else None, weakest=min([p.g[j]/p.g[p.fluid] for j in low], default=0.)))
    return dict(matter=name, c=c, rows=rows)


def tell(rows):
    for r in rows:
        print({k: v for k, v in r.items() if k not in ("orbits", "size", "error", "of_whole", "window")})
        if "error" in r:
            for k, o in enumerate(r["orbits"]):
                print("    ", tuple(o), f"R/Psi {r['size'][k]:.3f} error {r['error'][k]:.4f} of the whole wave {r['of_whole'][k]:.4f} up to 50, 100, 300, 1000, 3000 M:", " ".join(f"{x:.4f}" for x in r["window"][k]))


if __name__ == "__main__":
    what, t0 = sys.argv[1], time.time()
    RUNS.mkdir(exist_ok=True)
    with ProcessPoolExecutor(WORKERS) as pool:
        if what == "waves":
            np.savez(RUNS/"hole.npz", z=hole(pool, ORBITS), orbits=np.array(ORBITS))
            np.savez(RUNS/"hole_l3.npz", z=hole(pool, ORBITS[:4], 3), orbits=np.array(ORBITS[:4]))
        elif what == "stars":
            rows = list(pool.map(star, CASES))
            for r in rows:
                print(f"{r['matter']} C {r['c']}  gamma {r['gamma']['two']:.4f} {r['gamma']['wrong_radius']:.4f}  n/R {r['n_over_R']:.3f}")
                print("   orbits", [tuple(o) for o in r["orbits"]], "R/Psi", np.round(r["size"], 3), "axial", np.round(r["axial_share"], 4), "line", np.round(r["line_formula"], 4))
                for k, v in r["error"].items():
                    print(f"   {k:36s}", " ".join(f"{x:.2e}" for x in v))
            save("ladder_stars", rows)
        elif what == "twins":
            rows = list(pool.map(twins, [("uniform", .15), ("uniform", .20), ("n=1", .15), ("SLy", .15), ("SLy", .1766), ("SLy", .25), ("H4", .15), ("APR4", .20)]))
            tell(rows)
            save("twins", rows)
        elif what == "equal":
            B = Body("SLy", .1766).B
            rows = list(pool.map(same_response, [(m, B) for m in ("H4", "MS1", "APR4", "ALF2", "PS", "BPAL12", "n=0.5", "uniform")]))
            tell(rows)
            save("equal", rows)
        elif what == "octupole":
            t = next(r for r in load("twins") if (r["matter"], r["c"]) == ("SLy", .1766))
            rows = list(pool.map(octupole, [("SLy", .1766, tuple(t["twin"]), l) for l in (2, 3)]))
            for r in rows:
                print(r["l"], r["star"], r["gravastar"])
                for x in r["rows"]:
                    print("    ", x["orbit"], {k: float(f"{v:.4g}") for k, v in x.items() if k != "orbit"})
            both = [np.sqrt(sum(r["rows"][k]["difference"] for r in rows)/sum(r["rows"][k]["star"] for r in rows)) for k in range(len(rows[0]["rows"]))]
            print("difference of the two over the change, l = 2 and 3 together", np.round(both, 4))
            save("octupole", dict(multipoles=rows, together=both))
        elif what == "resolution":
            rows = list(pool.map(resolution, CASES[1:] + [("GNH3", .145), ("BGN1H1", .16), ("WFF1", .19), ("FPS", .21), ("ALF4", .27), ("PS", .13), ("BPAL12", .17), ("H7", .18), ("BBB2", .235), ("AP1", .28)]))
            for r in rows:
                fine = r["rows"][-1]
                print(f"{r['matter']:7s} {r['c']:.4f}", *[f"n {x['nodes']}: B {x['B']/fine['B'] - 1:+.1e} w {x['mode'][0]/fine['mode'][0] - 1:+.1e} g {x['mode'][1]/fine['mode'][1] - 1:+.1e}"
                      + (f" p {x['p_mode'][0]/fine['p_mode'][0] - 1:+.1e} {x['p_mode'][1]/fine['p_mode'][1] - 1:+.1e}" if x["p_mode"] else "") + f" weakest {x['weakest']:+.1e};" for x in r["rows"]])
            save("resolution", rows)
        elif what == "curves":
            t = next(r for r in load("twins") if (r["matter"], r["c"]) == ("SLy", .1766))
            row = curves("SLy", .1766, tuple(t["twin"]))
            for k in range(0, len(row["w"]), 24):
                print(f"{row['w'][k]:.3f}", {n: round(row[n][k], 4) for n in ("star", "gravastar", "without", "axial")})
            save("curves", {k: np.round(v, 6) if isinstance(v, (list, np.ndarray)) else v for k, v in row.items()})
    print(f"{time.time() - t0:.0f} s")
