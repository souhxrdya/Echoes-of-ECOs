"""What finitely many static responses can and cannot say.  R_l: radius of the uniform star with the same mass and the same B_l; Lambda_2 = B_2/18, Lambda_3 = B_3/50.

    python bounds.py surface     R_l for l up to 96: approach to the true radius for finite and for vanishing density at the surface
    python bounds.py radius      least radius of any static fluid with given B_2 ... B_l, and range of the next multipole at known radius
    python bounds.py third       least Lambda_3 of a fluid with given Lambda_2: table, fit, and distance of nuclear stars from it; least radius from Lambda_2 and Lambda_3
    python bounds.py fourth      the bounds on R_4 and on the radius from R_2 and R_3 in random relativistic stars with small dense cores (about six minutes)
    python bounds.py slopes      how far the proof of the bounds with three multipoles reaches in general relativity
    python bounds.py gravastars  the grid of gravastars of interior-response against all tests, then against the frequency of fluid stars
"""
import sys
import time
import warnings
from itertools import combinations
from concurrent.futures import ProcessPoolExecutor

import store                                                                 # noqa: F401  before numpy
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, linprog
from scipy.special import gammaln

from bodies import matched
from fluid import MATTER, Fluid, Star, find, modes
from multipoles import responses
from store import WORKERS, load, save
from ladder import first_level, rational                                     # interior-response
from interior.waves import lowest
from order import lowest_response, radius, response, slope_outside, uniform_response
from radii import layered, static_response
from stars import load as earlier

warnings.filterwarnings("ignore", category=RuntimeWarning)
NUCLEAR = ("SLy", "APR4", "ENG", "MPA1", "MS1", "H4", "ALF2", "WFF1", "FPS", "GNH3", "ALF4", "BBB2", "AP1", "H7", "BGN1H1")


# ---------------------------------------------------------------- large l
def surface():
    ells, rows = np.array([2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96]), []
    a, b = matched("polytrope")
    stars = [("quark matter, M/R 0.15", find(MATTER["quark"], .15), 0), ("c_s = 1, M/R 0.3", find(MATTER["causal"], .3), 0), ("two phases", b, 0), ("polytrope n = 0.5, M/R 0.1", find(MATTER["n=0.5"], .1), .5),
             ("polytrope n = 1, M/R 0.1", a, 1), ("polytrope n = 1, M/R 0.2", find(MATTER["n=1"], .2), 1), ("polytrope n = 1.5, M/R 0.05", find(MATTER["n=1.5"], .05), 1.5)]
    for name, s, n in stars:
        _, R = responses(s, ells)
        k, z, mean = 2*ells + 1, np.sqrt(1 - 2*s.c), s.mass/(4*np.pi/3*s.radius**3)
        got = k*np.log(1/s.c/R)/z
        if n == 0:
            want = np.full(len(ells), np.log(mean/float(s.law(.999999*s.radius)(np.array(0.))[1])))
        else:                                                                # density over the mean density: kappa (depth/r)^n
            e = 1e-4
            kappa = float(s.matter(s.profile(np.array([s.radius*(1 - e)]))[0])[1][0])/mean/(e/z)**n
            want = n*np.log(k) - np.log(kappa) - gammaln(n + 1)
        rows.append(dict(star=name, n=n, c=s.c, l=ells.tolist(), R_over_R=(R*s.c).tolist(), rate=got.tolist(), expected=want.tolist()))
        print(f"{name:28s} R_l/R", np.round(R*s.c, 4), "\n      (2l+1) ln(R/R_l)/z", np.round(got, 4), "\n      expected          ", np.round(want, 4))
    return rows


# ---------------------------------------------------------------- any static fluid: u(L) = int L/(L + s) dm(s), dm >= 0, L = (l - 1)(l + 2)
SIGMA = np.concatenate([[0.], np.geomspace(1e-2, 1e7, 900)])


def terms(ells):
    lam = np.array([(l - 1)*(l + 2) for l in ells], float)
    return np.column_stack([lam[:, None]/(lam[:, None] + SIGMA)*np.maximum(1., SIGMA), lam])


def programme(c, **k):
    return linprog(c, bounds=(0, None), method="highs", options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10), **k)


def span(ells, u, further):
    """Least and largest slope of the multipole further."""
    A, c = terms(ells)/u[:, None], terms([further])[0]
    v = [programme(q*c, A_eq=A, b_eq=np.ones(len(u))) for q in (1, -1)]
    return [q*x.fun if x.status == 0 else np.nan for q, x in zip((1, -1), v)]


def misfit(ells, u):
    """Least largest relative misfit of a static fluid to the slopes u at the surface."""
    A = terms(ells)/u[:, None]
    n, one = A.shape[1], np.ones((len(u), 1))
    v = programme(np.eye(n + 1)[-1], A_ub=np.block([[A, -one], [-A, -one]]), b_ub=np.concatenate([one[:, 0], -one[:, 0]]))
    return v.fun if v.status == 0 else np.nan


def least_radius(ells, B, top):
    def off(r):
        u = np.array([slope_outside(int(l), b, r) for l, b in zip(ells, B)])
        return 1. if np.any(u <= 0) else misfit(ells, u) - 1e-6
    lo, hi = 2.0001, top                                                     # every larger radius is possible: vacuum around the body
    for _ in range(22):
        m = (lo + hi)/2
        lo, hi = (m, hi) if off(m) > 0 else (lo, m)
    return hi


def radius_and_next():
    ells, rows = np.arange(2, 11), []
    (a, b), (_, d) = matched("polytrope"), matched("crust")
    for name, s in (("polytrope n = 1, M/R 0.1", a), ("two phases", b), ("SLy, M/R 0.1766", find(MATTER["SLy"], .1766)), ("quark matter, M/R 0.15", find(MATTER["quark"], .15)), ("hybrid with crust", d)):
        B, R = responses(s, ells)
        r, u = 1/s.c, None
        u = np.array([slope_outside(int(l), x, r) for l, x in zip(ells, B)])
        row = dict(star=name, c=s.c, l=ells.tolist(), R_over_R=(R/r).tolist(), least=[least_radius(ells[:k], B[:k], r)/r for k in (1, 2, 3, 5, 9)], up_to=[2, 3, 4, 6, 10], next=[])
        for k in (1, 2, 3, 4):
            lo, hi = span(ells[:k], u[:k], ells[k])
            row["next"].append(dict(known=int(ells[k-1]), further=int(ells[k]), B_over_true=sorted(float(response(int(ells[k]), x, r)/B[k]) for x in (lo, hi))))
        rows.append(row)
        print(f"{name:26s} R_l/R {np.round(R/r, 4)}\n     least radius of a static fluid with B_2 ... B_l, over R:", [f"l = {l}: {x:.4f}" for l, x in zip(row["up_to"], row["least"])],
              "\n     radius known:", [f"B_{q['further']} within {q['B_over_true'][0]:.3f} to {q['B_over_true'][1]:.3f} of the true value" for q in row["next"]], flush=True)
    return rows


# ---------------------------------------------------------------- order of two and three multipoles
def third():
    """ln Lambda_3 of the uniform star against ln Lambda_2, as 7/5 ln Lambda_2 + ln(0.05 2^(7/5)) + a polynomial in Lambda_2^(-1/5)."""
    r = 1/np.linspace(.02, .42, 81)
    a, b = np.array([uniform_response(2, x)/18 for x in r]), np.array([uniform_response(3, x)/50 for x in r])
    newton = 1.4*np.log(a) + np.log(.05*2**1.4)
    x = a**-.2
    fit = np.linalg.lstsq(np.column_stack([x**k for k in range(1, 7)]), np.log(b) - newton, rcond=None)[0]
    off = np.log(b) - newton - sum(q*x**(k + 1) for k, q in enumerate(fit))
    print("uniform stars M/R 0.02 to 0.42: ln Lambda_3 = 7/5 ln Lambda_2 + ln(0.05*2^(7/5)) + sum q_k Lambda_2^(-k/5), q =", [round(float(q), 6) for q in fit], f"largest error {np.abs(off).max():.1e}")
    rows = []
    for name in NUCLEAR:
        s = find(MATTER[name], 1.4, of="mass")
        B, R = responses(s, (2, 3, 4))
        least = uniform_response(3, R[0])
        slope = (np.log(uniform_response(3, R[0]*1.001)) - np.log(uniform_response(3, R[0]/1.001)))/(np.log(uniform_response(2, R[0]*1.001)) - np.log(uniform_response(2, R[0]/1.001)))
        size = R[0]*np.exp(least_size(np.log(R[1]/R[0])))*s.c
        rows.append(dict(matter=name, mass=1.4, c=s.c, Lambda=[B[0]/18, B[1]/50, B[2]/262.5], over_least=B[1]/least - 1, slope=slope, R=R.tolist(), R_over_R=(R*s.c).tolist(), least_radius_over_R=float(size)))
        print(f"{name:7s} 1.4 solar masses: Lambda_2 {B[0]/18:8.2f} Lambda_3 {B[1]/50:9.2f}, {100*(B[1]/least - 1):.2f} per cent above the least value; d ln(least Lambda_3)/d ln Lambda_2 = {slope:.4f}; over the radius: R_2 ... R_4",
              np.round(R*s.c, 4), f"least radius from R_2 and R_3 {size:.4f}")
    q, size = np.array([x["over_least"] for x in rows]), np.array([[x["R_over_R"][0], x["R_over_R"][1], x["least_radius_over_R"]] for x in rows])
    print(f"nuclear matter: {100*q.min():.1f} to {100*q.max():.1f} per cent above the least Lambda_3; R_2, R_3 and the least radius over R from", size.min(0).round(3), "to", size.max(0).round(3))
    return dict(fit=fit.tolist(), largest_error=float(np.abs(off).max()), nuclear=rows)


L3 = np.array([2, 3, 4])


def point(mu, ells=L3):
    """Newton: ln(R_l/R) of a point mass mu in the centre of a uniform ball of mass 1 - mu."""
    return (np.log(1 - mu) - np.log(1 + 3*mu/(2*ells - 2)))/(2*ells + 1)


def same_pair(a, ells=L3):
    """ln(R_l/R) of the body of this kind that has ln(R_l2/R_l1) = a for the first two l."""
    if not a > 0:
        return np.zeros(len(ells)) if a == 0 else np.full(len(ells), np.nan)
    at = lambda t: point(-np.expm1(-t), ells)                                # noqa: E731
    f, hi = lambda t: at(t)[1] - at(t)[0] - a, 1.                            # noqa: E731
    while f(hi) < 0:
        hi *= 2
    return at(brentq(f, 1e-13, hi, xtol=1e-14, rtol=1e-13, maxiter=400))


def curve(a):
    """ln(R_4/R_3) of that body when ln(R_3/R_2) = a: the least value."""
    v = same_pair(a)
    return float(v[2] - v[1])


def least_size(a):
    """ln(R/R_2) of that body when ln(R_3/R_2) = a: the least value."""
    return -float(same_pair(a)[0])


def one_random(seed):
    rng = np.random.default_rng(seed)
    hc, n = 10**rng.uniform(-2, .1), rng.integers(1, 3)
    steps = sorted([[float(1 - 10**rng.uniform(-2.5, -.05)), float(10**rng.uniform(0, 4)), float(rng.choice([1., 1/3, np.inf]))] for _ in range(n)])
    try:
        s = layered(hc, steps)
        if s.c < .01:
            return None
        R = np.log(responses(s, (2, 3, 4), 1e-11)[1])
        a, b = np.diff(R)
    except (RuntimeError, ValueError):
        return None
    return dict(c=s.c, core=s.marks[0]/s.radius, step32=float(a), step43=float(b), over=float(b/curve(a)), size=float(-(np.log(s.c) + R[0])/least_size(a))) if a > 1e-5 else None


def fourth(count=1500):
    with ProcessPoolExecutor(WORKERS) as pool:
        rows = [r for r in pool.map(one_random, range(count), chunksize=8) if r]
    out = dict(random=len(rows), by_compactness=[], earlier={}, curve=[[a, curve(a)] for a in (1e-3, 3e-3, .01, .03, .1, .2, .4)])
    for lo, hi in ((.01, .05), (.05, .1), (.1, .2), (.2, .3), (.3, .45)):
        some = [r for r in rows if lo <= r["c"] < hi]
        out["by_compactness"].append(dict(c=[lo, hi], stars=len(some), smallest=min(r["over"] for r in some), smallest_size=min(r["size"] for r in some)))
        print(f"M/R {lo} to {hi}: {len(some)} stars, smallest ln(R_4/R_3) over the bound {out['by_compactness'][-1]['smallest']:.5f}, smallest ln(R/R_2) over the bound {out['by_compactness'][-1]['smallest_size']:.5f}")
    for name in ("stars", "two_layers", "random"):
        r = np.log(np.array([x["radii"] for x in earlier("radii")[name] if None not in x["radii"]]))
        a, b = r[:, 1] - r[:, 0], r[:, 2] - r[:, 1]
        k = a > 1e-5
        out["earlier"][name] = dict(stars=int(k.sum()), smallest=float(np.min(b[k]/np.array([curve(x) for x in a[k]]))))
        print(name, "of interior-response:", out["earlier"][name])
    return out


SOME = [(n, None) for n in ("SLy", "MS1", "FPS", "H7")] + [("n=1", .1), ("n=1", .2), ("n=1.5", .05), ("quark", .2), ("causal", .3), ("uniform", .4)] + [(n, i) for n in ("polytrope", "crust", "heavy") for i in (0, 1)]


def one_slopes(name):
    """In general relativity the slopes u_l = l - 1 + 3 mu_l obey the equation of the Newtonian mu_l, with the excess mu = (1 - N)/2 + delta/(3X) and m^2 = W exp(3s) (DERIVATION, section 10).  Where does m mu fall outwards, and
    do the slopes at the surface obey the bound with three multipoles?"""
    s = matched(name[0])[name[1]] if name[0] in ("polytrope", "crust", "heavy") else find(MATTER[name[0]], name[1] or 1.4, of="c" if name[1] else "mass")
    ells, n = np.arange(2, 13), 4000
    B, R = responses(s, ells, 1e-11)
    mu, w = (np.array([slope_outside(int(l), v, 1/s.c) for l, v in zip(ells, B)]) - ells + 1)/3, np.log(R*s.c)
    radii = None                                                             # the bounds on the radius and on a third R_l for all pairs and triples; they are equalities for the uniform star
    if s.matter is not MATTER["uniform"]:
        radii = [min(float(w[i]/same_pair(w[j] - w[i], ells[[i, j]])[0]) for i, j in combinations(range(len(ells)), 2)), np.inf]
        for i, j, k in combinations(range(len(ells)), 3):
            v = same_pair(w[j] - w[i], ells[[i, j, k]])
            radii[1] = min(radii[1], float((w[k] - w[j])/(v[2] - v[1])))
    y, over = np.array([float(point(q, np.array([l]))[0]) for q, l in zip(mu, ells)]), []
    for i in [(i, i + 1, i + 2) for i in range(len(ells) - 2)] + [(0, 1, 10), (0, 4, 10), (0, 9, 10)]:
        a, b, c = y[list(i)]
        v = same_pair(b - a, ells[list(i)])
        over.append(float((c - b)/(v[2] - v[1])))
    r = np.linspace(1e-3, 1 - 1e-6, n)*s.radius
    h, m = s.profile(r)
    p, rho, c2 = np.array([[float(v) for v in s.law(q)(np.array(max(g, 1e-14)))] for q, g in zip(r, h)]).T
    z = np.sqrt(1 - 2*m/r)
    X = (m/r + 4*np.pi*r**2*p)/z
    excess = (1 - z + X)/2 + (m/r - 4*np.pi/3*r**2*rho)/X
    grows = 20*np.pi/3*r**2*(rho + 1.5*p) + 4*np.pi/3*r**2*(rho + p)/np.maximum(c2, 1e-300) - 1.25*X**2                                                       # (m mu)'/m
    first = lambda q: float(r[q].min()/s.radius) if q.any() else None        # noqa: E731
    return dict(star=list(name), c=s.c, seen=mu.tolist(), least_over_bound=min(over), radii_over_bound=radii, falls_from=first(grows < 0), above_one_from=first(excess > 1), largest=float(excess.max()))


def through(s, out, ells=(2, 3, 4)):
    """Excess mass m mu and what the multipoles see of it, m mu_l, from the centre to the radius out >= R outside the star; the unit is m(out).  Second value: mu_l(out)."""
    l, edges, grid, mass, seen, start = np.array(ells), [2e-3*s.radius] + list(s.marks) + [s.radius] + ([out*s.mass] if out > 1.0001/s.c else []), [], [], [], np.zeros(len(ells))
    for i, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
        x = np.log(np.unique(np.concatenate([np.geomspace(a, b, 60), np.linspace(a, b, 100)[1:-1]])))
        r = np.exp(x + 1e-9*(b/a - 1)*np.cos(np.linspace(0, np.pi, len(x))))                                                                         # not on the edges themselves
        if i < len(s.laws):
            h, m = s.profile(r)
            p, rho, _ = np.array([[float(v) for v in s.laws[i](np.array(max(g, 1e-14)))] for g in h]).T
            phi = np.log(1 - 2*s.c)/2 - h
        else:
            p, rho, m = 0., 0., np.full(len(r), s.mass)
            phi = np.log(1 - 2*m/r)/2
        z = np.sqrt(1 - 2*m/r)
        X = (m/r + 4*np.pi*r**2*p)/z
        excess, proper = CubicSpline(x, (1 - z + X)/2 + (m/r - 4*np.pi/3*r**2*rho)/X), CubicSpline(x, 1/z)                                            # ds/d ln r = 1/z
        rate = lambda t, y: ((2*l - 2)*(excess(t) - y) - 3*y*(1 + y - 2*excess(t)))*proper(t)                                                        # noqa: B023, E731
        y = solve_ivp(rate, (x[0], x[-1]), start, t_eval=x, rtol=1e-10, atol=1e-13, method="LSODA").y
        length = proper.antiderivative()(x) + (grid[-1][1] if grid else 0.)
        weight = X*np.exp(-phi/2)*r**-.5*np.exp(1.5*length)
        grid.append((r/s.mass, length[-1]))
        mass.append(np.vstack([weight*excess(x), weight*y]))
        seen.append(weight[-1])
        start = y[:, -1]
    return dict(r=np.concatenate([g for g, _ in grid]).tolist(), excess=(np.concatenate([m[0] for m in mass])/seen[-1]).tolist(), seen=(np.concatenate([m[1:] for m in mass], axis=1)/seen[-1]).tolist()), start


def slopes():
    with ProcessPoolExecutor(WORKERS) as pool:
        rows = list(pool.map(one_slopes, SOME))
    for r in rows:
        print(f"{r['star'][0]:9s} {r['star'][1] if r['star'][1] is not None else '':4}  M/R {r['c']:.4f}: mu_l at the surface rises with l: {bool(np.all(np.diff(r['seen']) > 0))}; three slopes, least value over the bound {r['least_over_bound']:.4f}; excess mass",
              "rises everywhere" if r["falls_from"] is None else f"falls from {r['falls_from']:.4f} R on", "" if r["above_one_from"] is None else f"; mu > 1 from {r['above_one_from']:.4f} R on, up to {r['largest']:.4f}",
              f"; effective radii, all pairs and triples of l = 2 ... 12: ln(R/R_l1) and ln(R_l3/R_l2) at least {r['radii_over_bound'][0]:.4f} and {r['radii_over_bound'][1]:.4f} of the least values" if r["radii_over_bound"] else "")
    curves = {}
    for name in ("polytrope", "crust", "heavy"):
        two, ells = matched(name), np.array([2, 3, 4])
        out = max(1/s.c for s in two)
        curves[name], ends = zip(*(through(s, out) for s in two))
        want = [(np.array([slope_outside(int(l), v, out) for l, v in zip(ells, responses(s, ells)[0])]) - ells + 1)/3 for s in two]
        print(f"{name}: mu_2 ... mu_4 at r = {out:.4f} M, outside both stars:", *(np.round(e, 6) for e in ends), f"; from B_l they differ by at most {np.abs(np.array(ends) - np.array(want)).max():.1e}; excess at half that radius",
              [round(float(np.interp(out/2, c["r"], c["excess"])), 4) for c in curves[name]])
    short = lambda q: [float(f"{v:.5g}") for v in q]                         # noqa: E731
    return dict(stars=rows, inside=[dict(pair="polytrope", star=n, r=short(c["r"]), excess=short(c["excess"]), seen=[short(q) for q in c["seen"]]) for n, c in zip(("smooth", "two phases"), curves["polytrope"])])


# ---------------------------------------------------------------- gravastars
def one_gravastar(args):
    c, v2 = args
    body = ("GS", c, v2)
    lam = rational(body)
    return [static_response(rational(body, "polar", l)(0.).real, l, 1/c) for l in range(2, 9)], float(lowest(lambda t: complex(lam(t)), 2, 1/c, first_level(lam, 1/c)).real)


def uniform_frequency(c):
    """Real part of the lowest quadrupole mode of the uniform star, built from its known enthalpy in the centre (up to c = 4/9)."""
    q = np.sqrt(1 - 2*c)
    z, part, _ = modes(Fluid(Star(MATTER["uniform"], float(np.log(1 + (1 - q)/(3*q - 1)))), 2, 20), .3)
    return z[np.argmax(part)].real


def gravastars():
    grid = earlier("radii")["gravastars"]
    low = {l: lowest_response(l) for l in range(2, 9)}
    size = lambda l, b: radius(l, b, 1e4) if b >= low[l] else np.nan         # noqa: E731
    r = np.array([[size(l, b) for l, b in zip((2, 3, 4), x["B"])] for x in grid])
    a, b = np.log(r[:, 1]/r[:, 0]), np.log(r[:, 2]/r[:, 1])
    order = r[:, 1] >= r[:, 0]
    left = order & (b >= np.array([curve(x) for x in a]))
    print(f"{len(grid)} gravastars; B_2 not below that of every star: {np.isfinite(r[:, 0]).sum()}; R_3 >= R_2: {order.sum()}; also R_4 >= R_3: {(order & (b >= 0)).sum()}; also above the bound from R_2 and R_3: {left.sum()}")
    x = np.cos(np.pi*(np.arange(24) + .5)/24)
    lo, hi = np.sqrt(4/9 - .4385), np.sqrt(4/9 - .045)                       # of (4/9 - M/R)^(1/2), in which the frequency of the uniform star is smooth up to the largest M/R
    with ProcessPoolExecutor(WORKERS) as pool:
        c = 4/9 - (lo + (hi - lo)*(x + 1)/2)**2
        w = np.array(list(pool.map(uniform_frequency, c)))
        more = list(pool.map(one_gravastar, [(g["c"], g["body"][2]) for g, k in zip(grid, order) if k], chunksize=4))
    fit = np.polynomial.chebyshev.chebfit(x, np.log(w**2/c**3), 21)
    uniform = lambda c: np.exp(np.polynomial.chebyshev.chebval(2*(np.sqrt(4/9 - c) - lo)/(hi - lo) - 1, fit))                               # w^2/(M/R)^3 # noqa: E731
    rows, ells = [], np.arange(2, 9)
    for i, (B, f) in zip(np.nonzero(order)[0], more):
        c, R = grid[i]["c"], [size(l, v) for l, v in zip(ells, B)]
        rows.append(dict(c=c, v2=grid[i]["body"][2], left=bool(left[i]), R_over_R=[v*c for v in R], w=f, over_uniform=float(f**2*R[0]**3/uniform(1/R[0]))))
        if left[i]:
            rows[-1]["misfit"] = misfit(ells, np.array([slope_outside(int(l), v, 1/c) for l, v in zip(ells, B)]))
    q = [g["over_uniform"] for g in rows]
    test = max(abs(uniform(c)*c**3/uniform_frequency(c)**2 - 1) for c in (.047, .2, .41, .4382))
    stars = [g["over_uniform"]**2 for name in ("stars", "two_layers") for g in earlier("radii")[name] if g["over_uniform"]]
    print(f"w^2 of the mode over that of the uniform star with the same M and B_2: {min(q):.3f} to {max(q):.3f} for the {len(rows)} with R_3 >= R_2 (interpolation of the uniform star good to {test:.1e}); fluid stars of interior-response: {min(stars):.3f} to {max(stars):.3f}")
    m = np.array([g["misfit"] for g in rows if g["left"]])
    print(f"of the {left.sum()} left, {(m < 1e-6).sum()} have B_2 ... B_8 of some static fluid of the same radius; largest misfit {m.max():.1e}")
    print("all seven radii rise:", sum(bool(np.all(np.diff(g["R_over_R"]) > 0)) for g in rows if g["left"]))
    return dict(counts=[len(grid), int(np.isfinite(r[:, 0]).sum()), int(order.sum()), int((order & (b >= 0)).sum()), int(left.sum())], rows=rows, fluids=[min(stars), max(stars)])


if __name__ == "__main__":
    for what in sys.argv[1:]:
        t0 = time.time()
        save("bounds_" + what, dict(surface=surface, radius=radius_and_next, third=third, fourth=fourth, slopes=slopes, gravastars=gravastars)[what]())
        print(f"{what}: {time.time() - t0:.0f} s", flush=True)
