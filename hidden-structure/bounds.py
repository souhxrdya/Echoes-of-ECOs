"""What finitely many static responses can and cannot say.  R_l: radius of the uniform star with the same mass and the same B_l; Lambda_2 = B_2/18, Lambda_3 = B_3/50.

    python bounds.py surface     R_l for l up to 96: approach to the true radius for finite and for vanishing density at the surface
    python bounds.py radius      least radius of any static fluid with given B_2 ... B_l, and range of the next multipole at known radius
    python bounds.py third       least Lambda_3 of a fluid with given Lambda_2: table, fit, and distance of nuclear stars from it; least radius from Lambda_2 and Lambda_3
    python bounds.py fourth      the bounds on R_4 and on the radius from R_2 and R_3 in random relativistic stars with small dense cores (about six minutes)
    python bounds.py slopes      the least radius and the least third multipole that are proved in general relativity: do stars meet the conditions, and how close do they come (about ten minutes)
    python bounds.py masses      the condition of the bounds in general relativity, and the least radii, for neutron stars of 1.0 to 2.0 solar masses
    python bounds.py rising      the order of the radii that the outer field defines, in stars whose density rises outwards somewhere
    python bounds.py inwards     the outer fields of one star followed inwards, for the figure
    python bounds.py reach       how much a static response can change if the matter inside a given radius is arranged in another way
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
from scipy.optimize import brentq, linprog
from scipy.special import gammaln

from bodies import matched
from fluid import MATTER, Fluid, Hybrid, Linear, Star, find, modes
from multipoles import responses
from store import WORKERS, load, save
from ladder import first_level, rational                                     # interior-response
from interior.waves import lowest
from order import dips, lowest_response, radius, response, slope_outside, uniform_response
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


def random_layers(seed):
    rng = np.random.default_rng(seed)
    hc, n = 10**rng.uniform(-2, .1), rng.integers(1, 3)
    return layered(hc, sorted([[float(1 - 10**rng.uniform(-2.5, -.05)), float(10**rng.uniform(0, 4)), float(rng.choice([1., 1/3, np.inf]))] for _ in range(n)]))


def one_random(seed):
    try:
        s = random_layers(seed)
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


HIGH = np.unique(np.concatenate([np.arange(2, 13), np.arange(14, 41, 2), np.arange(44, 141, 4)]))
SOME = [(n, None) for n in ("SLy", "MS1", "FPS", "H7")] + [("n=1", .1), ("n=1", .2), ("n=1.5", .05), ("quark", .2), ("causal", .3), ("uniform", .4)] + [(n, i) for n in ("polytrope", "crust", "heavy") for i in (0, 1)]


def vacuum(r):
    """The excess mu outside a star, r in units of its mass: 1 in weak gravity."""
    z = np.sqrt(1 - 2/r)
    return (1 + z + 1/(r*z))/2


def meeting(ells, B, top, unknown=False):
    """Radius in units of the mass where two outer fields have the same mu_l, so that their slopes d ln f/ds differ by l_2 - l_1: a least radius of the star.  None if there is no such place below top.  Below the surface there is
    one at most; if the radius is unknown, the fields may meet again further out than the largest radius, and the least one counts."""
    f = lambda r: np.diff([(slope_outside(int(l), b, r) - l + 1)/3 for l, b in zip(ells, B)], axis=0)[0]                                                 # noqa: E731
    r = 2 + (top - 2)*np.geomspace(1e-6, 1, 1500)
    v = f(r)
    cross = np.nonzero((v[:-1] < 0) != (v[1:] < 0))[0]
    if len(cross) > 1 and not unknown:
        raise RuntimeError("more than one crossing")
    return brentq(f, r[cross[0]], r[cross[0] + 1], xtol=1e-13) if len(cross) else None


def farthest(l, B, start):
    """Radius in units of the mass outside a star of the radius start where mu_l has caught up with the excess of the vacuum: a largest radius."""
    f, r = lambda r: vacuum(r) - (slope_outside(int(l), B, r) - l + 1)/3, start                                                                            # noqa: E731
    while f(r) > 0:
        r *= 1.05
    return brentq(f, r/1.05, r, xtol=1e-11)


def outer_radius(l, B):
    """A_l of (18i) in units of the mass, for B > 0: the radius where the outer field has the slope u_l = l - 1, that is mu_l = 0.  There is one only, because mu_l rises with r wherever it is zero."""
    f, r = lambda r: slope_outside(int(l), B, r) - l + 1, 4.                                                                                              # noqa: E731
    while f(r) < 0:
        r *= 1.5
    return brentq(f, 2 + 1e-9, r, xtol=1e-12)


def thirds(ells, B, top, unknown=False):
    """(18h) for all l_1 < l_2 < l_3 in ells.  Where the slopes of the outer fields of l_1 and l_2 meet, u_l - l is the same for both; the least B_l3 has the same value there.  First list, per l_1: the least B_l3 over this least
    value, less 1.  Second list: the largest r* of l_1 with any l_2, None if the fields do not meet.  Last: the least mu_l1 = mu_l2 at such a place."""
    low, far, common = [None]*(len(ells) - 2), [2.]*(len(ells) - 2), []
    for i, j in combinations(range(len(ells) - 1), 2):
        r = meeting(ells[[i, j]], [B[i], B[j]], top, unknown)
        far[i] = None if r is None or far[i] is None else max(far[i], r)
        if r is not None:
            u = slope_outside(int(ells[i]), B[i], r) - ells[i]
            v = min(B[k]/response(int(ells[k]), ells[k] + u, r) for k in range(j + 1, len(ells))) - 1
            low[i] = float(v) if low[i] is None else min(low[i], float(v))
            common.append(float(u + 1)/3)
    return low, far, min(common, default=None)


def overtaking(s, ells):
    """The condition of (18g) and (18h) in the star s, with q = (1 + z)/2 + X/(4 + 6p/rho).  from: radius over R from which on the excess mass m mu falls somewhere; excess: least mu - q where it falls (positive: proved); room: per
    multipole the least q - mu_l there (positive: the condition); below: the least mu - mu_l in the whole star; mu: mu_l at the surface; turns: how often the excess mass turns from growing to falling or back; vacuum: the least
    difference between the excess of the vacuum with the same X and mu (not negative: proved)."""
    l, inner = np.array(ells), list(s.marks) + [s.radius]
    a, start = innermost(s)
    start, parts = np.concatenate([start, np.zeros(len(l))]), []
    for low, high in zip([a] + inner, inner):
        law = s.law((low + high)/2)
        x = np.log(np.unique(np.concatenate([np.geomspace(low, high, 60), np.linspace(low, high, 100)[1:-1], high - (high - low)*np.geomspace(1e-6, .1, 25)])))
        y = solve_ivp(outwards, (x[0], x[-1]), start, t_eval=x, rtol=1e-11, atol=1e-13, method="DOP853", args=(law, l)).y
        r = np.exp(x)
        _, z, X, e = local(r, y[0], y[1], law)
        p, rho, c2 = (np.asarray(v, float) for v in law(np.maximum(y[0], 1e-14)))
        q = (1 + z)/2 + X/(4 + 6*p/rho)
        with np.errstate(divide="ignore"):                                   # incompressible matter: c2 infinite
            grows = 20*np.pi/3*r**2*(rho + 1.5*p) + 4*np.pi/3*r**2*(rho + p)/np.maximum(c2, 1e-300) - 1.25*X**2                                             # (18f)
        parts.append(np.vstack([r/s.radius, grows, e - q, (1 + np.sqrt(1 + X**2))/2 - e, q - y[3:], e - y[3:]]))
        start = y[:, -1]
    r, grows, excess, outer, *rest = np.concatenate(parts, axis=1)
    fall, n = grows < 0, len(l)
    least = lambda q: float(q[fall].min()) if fall.any() else None           # noqa: E731
    return {"from": least(r), "turns": int((fall[1:] != fall[:-1]).sum()), "excess": least(excess), "room": [least(q) for q in rest[:n]], "below": [float(q.min()) for q in rest[n:]], "mu": start[3:].tolist(), "vacuum": float(outer.min())}


def one_layers(seed):
    """M/R, the condition of (18g) and (18h), the distance from (18h) and the radii (18i) over R for a random star of layers (as in fourth)."""
    try:
        s = random_layers(seed)
    except (RuntimeError, ValueError):
        return None
    if s.c < .01:
        return None
    ells = np.arange(2, 13)
    v = overtaking(s, ells)
    B = [response(int(l), l - 1 + 3*q, 1/s.c) for l, q in zip(ells, v["mu"])]
    return s.c, v, thirds(ells, B, 1e3, True), [outer_radius(l, b)*s.c for l, b in zip(ells, B)]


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
    high = through(s, 0., HIGH)[1]
    turn = np.nonzero(np.diff(high) < 0)[0]
    least = None if s.matter is MATTER["uniform"] else [meeting(ells[i:i+2], B[i:i+2], 1/s.c) for i in range(len(ells) - 1)]
    return dict(star=list(name), c=s.c, least_radius=least and [v*s.c for v in least], largest_radius=[farthest(l, v, 1/s.c)*s.c for l, v in zip(ells, B)], order_ends_at=int(HIGH[turn[0]]) if len(turn) else None,
                seen=mu.tolist(), least_over_bound=min(over), radii_over_bound=radii, falls_from=first(grows < 0), above_one_from=first(excess > 1), largest=float(excess.max()))


def local(r, h, m, law):
    """Density, z, X and the excess mu = (1 - N)/2 + delta/(3 X) at the radius r; law: that of the matter, None outside."""
    p, rho = (np.asarray(v, float) for v in law(np.maximum(h, 1e-14))[:2]) if law else (0., 0.)
    z = np.sqrt(1 - 2*m/r)
    X = (m/r + 4*np.pi*r**2*p)/z
    return rho, z, X, (1 - z + X)/2 + (m/r - 4*np.pi/3*r**2*rho)/X


def outwards(t, y, law, l):
    """d/d ln r of enthalpy, mass, s (proper length over r) and of mu_l for the multipoles l."""
    r, q = np.exp(t), y[3:]
    rho, z, X, e = local(r, y[0], y[1], law)
    return np.concatenate([[-X/z, 4*np.pi*r**3*rho, 1/z], ((2*l - 2)*(e - q) - 3*q*(1 + q - 2*e))/z])


def innermost(s):
    """A radius well inside the innermost layer, with enthalpy, mass and s = 0 there."""
    a, (p, rho, _) = 3e-3*(list(s.marks) + [s.radius])[0], (float(v) for v in s.matter(np.array(s.centre)))
    return a, [s.centre - 2*np.pi/3*(rho + 3*p)*a*a, 4*np.pi/3*rho*a**3, 0.]


def through(s, out, ells=(2, 3, 4)):
    """Excess mass m mu and what the multipoles see of it, m mu_l, from the centre to the radius out >= R outside the star; the unit is m(out).  Second value: mu_l(out)."""
    l, inner = np.array(ells), list(s.marks) + [s.radius]
    a, start = innermost(s)
    start, grid, mass, seen = np.concatenate([start, np.zeros(len(l))]), [], [], []                                                                      # an error of mu_l at the start dies out
    for low, high in zip([a] + inner, inner + ([out*s.mass] if out > 1.0001/s.c else [])):
        law = s.law((low + high)/2) if high <= s.radius else None
        x = np.log(np.unique(np.concatenate([np.geomspace(low, high, 60), np.linspace(low, high, 100)[1:-1]])))
        y = solve_ivp(outwards, (x[0], x[-1]), start, t_eval=x, rtol=1e-9, atol=1e-11, method="DOP853", args=(law, l)).y
        r = np.exp(x)
        _, _, X, e = local(r, y[0], y[1], law)
        weight = X*np.exp((y[0] + 3*y[2])/2)*r**-.5                          # m = (W e^(3s))^(1/2), up to a constant
        grid.append(r/s.mass)
        mass.append(np.vstack([weight*e, weight*y[3:], weight]))
        seen.append(weight[-1])
        start = y[:, -1]
    mass = np.concatenate(mass, axis=1)/seen[-1]
    return dict(r=np.concatenate(grid).tolist(), excess=mass[0].tolist(), seen=mass[1:-1].tolist(), mass=mass[-1].tolist()), start[3:]


def one_least(star):
    """For nuclear matter at 1.4 solar masses or a star of the pairs, over the radius: the least radius from l, l + 1 = 2, 3 up to 11, 12 and the largest radius from l = 2 ... 11; the distance from (18h); and the conditions."""
    s = matched(star[0])[star[1]] if isinstance(star, tuple) else find(MATTER[star], 1.4, of="mass")
    ells = np.arange(2, 13)
    B = responses(s, ells, 1e-11)[0]
    return dict(least=[meeting(ells[i:i+2], B[i:i+2], 1/s.c)*s.c for i in range(len(ells) - 1)], largest=[farthest(int(l), b, 1/s.c)*s.c for l, b in zip(ells[:-1], B)],
                fourth=thirds(ells[:3], B[:3], 1/s.c)[0][0], third=thirds(ells, B, 1/s.c)[0], outer=[outer_radius(l, b)*s.c for l, b in zip(ells, B)], **overtaking(s, ells))


def slopes(count=600):
    with ProcessPoolExecutor(WORKERS) as pool:
        rows = list(pool.map(one_slopes, SOME))
        some = [r for r in pool.map(one_layers, range(count), chunksize=8) if r]
        nuclear = list(pool.map(one_least, NUCLEAR))
        pairs = list(pool.map(one_least, [(n, k) for n in ("polytrope", "crust", "heavy") for k in (0, 1)]))
    for r in rows:
        print(f"{r['star'][0]:9s} {r['star'][1] if r['star'][1] is not None else '':4}  M/R {r['c']:.4f}: mu_l at the surface rises with l: {bool(np.all(np.diff(r['seen']) > 0))}; three slopes, least value over the bound {r['least_over_bound']:.4f}; excess mass",
              "rises everywhere" if r["falls_from"] is None else f"falls from {r['falls_from']:.4f} R on", "" if r["above_one_from"] is None else f"; mu > 1 from {r['above_one_from']:.4f} R on, up to {r['largest']:.4f}",
              f"; effective radii, all pairs and triples of l = 2 ... 12: ln(R/R_l1) and ln(R_l3/R_l2) at least {r['radii_over_bound'][0]:.4f} and {r['radii_over_bound'][1]:.4f} of the least values" if r["radii_over_bound"] else "")
        print(f"          least radius from l, l + 1 = 2, 3; 3, 4; 11, 12: {[round(r['least_radius'][i], 4) for i in (0, 1, -1)] if r['least_radius'] else 'any'} R; largest from l = 2, 3, 4, 12: {[round(r['largest_radius'][i], 2) for i in (0, 1, 2, -1)]} R;",
              "mu_l rises up to l = 140" if r["order_ends_at"] is None else f"mu_l rises up to l = {r['order_ends_at']}")
    print("least radius from B_2, B_3 and from B_3, B_4 over R at 1.4 solar masses:", {n: np.round(v["least"][:2], 4).tolist() for n, v in zip(NUCLEAR, nuclear)})
    for what, q in (("fifteen kinds of nuclear matter, 1.4 solar masses", nuclear), ("six stars of the pairs", pairs)):
        fall = [v for v in q if v["from"] is not None]
        room = np.array([v["room"] for v in fall])
        print(f"{what}: the excess mass falls in {len(fall)}, turning {sorted({v['turns'] for v in fall})} times, from {min(v['from'] for v in fall):.4f} to {max(v['from'] for v in fall):.4f} R on; there mu exceeds q = (1 + z)/2 + X/(4 + 6p/rho) by at least {min(v['excess'] for v in fall):.4f} and q exceeds mu_l for l = 2, 3, 4 by at least",
              np.round(room.min(0)[:3], 4), "; positive in all of them for l up to", int(np.max(np.arange(2, 13)[(room.min(0) > 0)])), "; mu - mu_l at least", f"{min(min(v['below']) for v in q):.1e}",
              f"; least radius from l, l + 1 at most {max(max(v['least']) for v in q):.4f} R, largest radius from l at least {min(min(v['largest']) for v in q):.4f} R; B_4 is {1 + min(v['fourth'] for v in q):.4f} to {1 + max(v['fourth'] for v in q):.4f} times",
              f"the least value from B_2 and B_3 (18h), any third multipole at least {1 + min(min(v['third']) for v in q):.5f} times; excess of the vacuum with the same X - mu at least {min(v['vacuum'] for v in q):.1e}")
        A = np.array([v["outer"] for v in q])
        print("    A_l/R of (18i) for l = 2, 3, 4, 12:", ", ".join(f"{a:.4f} to {b:.4f}" for a, b in zip(A.min(0)[[0, 1, 2, -1]], A.max(0)[[0, 1, 2, -1]])), "; least ln(A_(l+1)/A_l)", f"{np.diff(np.log(A), axis=1).min():.1e}")
    c, mu, below = np.array([r[0] for r in some]), np.array([r[1]["mu"] for r in some]), np.array([r[1]["below"] for r in some])
    falls = np.array([r[1]["from"] is not None for r in some])
    room = np.array([r[1]["room"] if q else [np.inf]*11 for r, q in zip(some, falls)])
    wrong = np.array([[np.any(m[i + 1:] < m[i]) for i in range(10)] for m in mu])                                                                          # is some mu_l2 at the surface smaller than mu_l1?
    layers = dict(stars=len(c), c=[c.min(), c.max()], excess_mass_falls=int(falls.sum()), least_excess=min(r[1]["excess"] for r, q in zip(some, falls) if q), condition=(room >= 0).sum(0).tolist(), never_overtaken=(below > -1e-9).sum(0).tolist(),
                  out_of_order=int(wrong.any(1).sum()), out_of_order_2_3=int((mu[:, 1] < mu[:, 0]).sum()), out_of_order_although_growing=int(wrong[~falls].any(1).sum()), out_of_order_against_the_theorem=int((wrong & (room[:, :10] >= 0)).sum()),
                  overtaken_against_the_theorem=int(((below < -1e-9) & (room >= 0)).sum()))
    third, far = [np.array([[np.nan if v is None else v for v in r[2][k]] for r in some]) for k in (0, 1)]                                                  # nan: the fields do not meet
    met, small = room[:, :9] >= 0, ~(far*c[:, None] <= 1 + 1e-9)             # small: the star is smaller than some r*
    layers.update(least_vacuum=min(r[1]["vacuum"] for r in some), checked=int(met.sum()), smaller_than_r_star=int(small.any(1).sum()), smaller_than_r_star_l_2=int(small[:, 0].sum()), smaller_against_the_theorem=int((small & met).sum()),
                  third_least=float(third[met].min()), third_least_without_condition=float(np.nanmin(third)))
    A = np.array([r[3] for r in some])                                       # (18i): for every star, with the condition of (18g) or without
    layers.update(outer_least_step=float(np.diff(np.log(A), axis=1).min()), outer_largest=float(A.max()), outer_out_of_order=int((np.diff(A, axis=1) < 0).any(1).sum()), least_common=min(r[2][2] for r in some if r[2][2] is not None))
    print("random stars of layers, l = 2 ... 12:", layers)
    curves = {}
    for name in ("polytrope", "crust", "heavy"):
        two, ells = matched(name), np.array([2, 3, 4])
        out = max(1/s.c for s in two)
        curves[name], ends = zip(*(through(s, out) for s in two))
        want = [(np.array([slope_outside(int(l), v, out) for l, v in zip(ells, responses(s, ells)[0])]) - ells + 1)/3 for s in two]
        print(f"{name}: mu_2 ... mu_4 at r = {out:.4f} M, outside both stars:", *(np.round(e, 6) for e in ends), f"; from B_l they differ by at most {np.abs(np.array(ends) - np.array(want)).max():.1e}; excess at half that radius",
              [round(float(np.interp(out/2, c["r"], c["excess"])), 4) for c in curves[name]])
    short = lambda q: [float(f"{v:.5g}") for v in q]                         # noqa: E731
    return dict(stars=rows, nuclear=dict(zip(NUCLEAR, nuclear)), pairs=pairs, layers=layers, broken=broken(), inside=[dict(pair="polytrope", star=n, r=short(c["r"]), excess=short(c["excess"]), seen=[short(q) for q in c["seen"]]) for n, c in zip(("smooth", "two phases"), curves["polytrope"])])


def one_mass(body):
    """As in one_least, in short, for nuclear matter at the given mass in solar units.  None if the matter does not carry it."""
    name, mass = body
    try:
        s = find(MATTER[name], mass, of="mass")
    except (ValueError, RuntimeError):
        return None
    ells = np.arange(2, 13)
    B = responses(s, ells, 1e-11)[0]
    v, (low, far, _) = overtaking(s, ells), thirds(ells, B, 1/s.c)
    return dict(matter=name, mass=mass, c=s.c, least=[meeting(ells[i:i+2], B[i:i+2], 1/s.c)*s.c for i in (0, 1)], farthest_least=max(far + [meeting(ells[-2:], B[-2:], 1/s.c)])*s.c, largest=min(farthest(int(l), b, 1/s.c)*s.c for l, b in zip(ells[:-1], B)), fourth=thirds(ells[:3], B[:3], 1/s.c)[0][0], third=min(low),
                falls=v["from"], turns=v["turns"], excess=v["excess"], room=v["room"], below=min(v["below"]))


def masses():
    with ProcessPoolExecutor(WORKERS) as pool:
        rows = [r for r in pool.map(one_mass, [(n, m) for m in (1., 1.2, 1.4, 1.6, 1.8, 2.) for n in NUCLEAR]) if r]
    for m in sorted({r["mass"] for r in rows}):
        q = [r for r in rows if r["mass"] == m]
        fall = [r for r in q if r["falls"] is not None]
        room, least = np.array([r["room"] for r in fall]).min(0), np.array([r["least"] for r in q])
        print(f"{m} solar masses, {len(q)} kinds, M/R {min(r['c'] for r in q):.3f} to {max(r['c'] for r in q):.3f}: the excess mass falls in {len(fall)}, turning {sorted({r['turns'] for r in fall})} times, from {min(r['falls'] for r in fall):.4f} R on; the condition holds for l up to",
              int(np.arange(2, 13)[room > 0].max()), "with", np.round(room[:3], 3), f"to spare for l = 2, 3, 4; mu - mu_l at least {min(r['below'] for r in q):.1e}; least radius from B_2, B_3 {least[:, 0].min():.3f} to {least[:, 0].max():.3f} R, from B_3, B_4 {least[:, 1].min():.3f} to {least[:, 1].max():.3f} R,",
              f"from any two at most {max(r['farthest_least'] for r in q):.4f} R; greatest radius at least {min(r['largest'] for r in q):.4f} R; B_4 {1 + min(r['fourth'] for r in q):.4f} to {1 + max(r['fourth'] for r in q):.4f} times its least value, any third multipole at least {1 + min(r['third'] for r in q):.5f} times")
    return rows


def broken():
    """Two causal stars with a dilute envelope that break the condition of (18g), with rho = a + p/v2 outside and b + p inside: the first is smaller than r*(B_2, B_3), in the second the fields of l > 3 are too steep there."""
    out, ells = [], np.arange(2, 13)
    for a, v2, change, b, centre in ((1e-4, 1/15, .01, .5, .5), (3e-4, 1., 3e-4, .1, .9)):
        k = 1 + 1/v2
        h = np.log1p(change*k/a)/k                                           # enthalpy where the matter changes
        s = Star(Hybrid(Linear(v2), h, (b + change)/(a + change/v2) - 1, 1.), h + np.log((b + 2*centre)/(b + 2*change))/2)
        B = responses(s, ells, 1e-11)[0]
        r = meeting(ells[:2], B[:2], 1e3, True)
        out.append(dict(matter=[a, v2, change, b, centre], c=s.c, core=s.marks[0]/s.radius, least_radius=r*s.c, at=[(float(slope_outside(int(l), v, r)) - l + 1)/3 for l, v in zip(ells, B)], **overtaking(s, ells)))
        print(f"causal star with a dilute envelope: M/R {s.c:.5f}, core {out[-1]['core']:.4f} R, mu - mu_2 at least {out[-1]['below'][0]:.4f}; r*(B_2, B_3) = {r*s.c:.5f} R, mu_2, mu_4, mu_12 there", np.round(np.array(out[-1]["at"])[[0, 2, -1]], 5).tolist())
    return out


def one_rising(body):
    s, ells = layered(*body[1:]), np.arange(2, 13)
    B = responses(s, ells, 1e-11)[0]
    return dict(c=s.c, outer=[outer_radius(l, b)*s.c for l, b in zip(ells, B)], vacuum=overtaking(s, ells)["vacuum"])


def rising():
    """(18i) in the stars of order.py (interior-response) whose density rises outwards somewhere, but is nowhere above the mean density inside."""
    with ProcessPoolExecutor(WORKERS) as pool:
        rows = list(pool.map(one_rising, dips()))
    A = np.array([r["outer"] for r in rows])
    print(f"{len(rows)} stars, M/R {min(r['c'] for r in rows):.3f} to {max(r['c'] for r in rows):.3f}: least ln(A_(l+1)/A_l) for l = 2 ... 11 {np.diff(np.log(A), axis=1).min():.1e}, largest A_12/R {A.max():.5f}; excess of the vacuum with the same X - mu at least {min(r['vacuum'] for r in rows):.1e}")
    return rows


def inwards():
    """The outer fields of a star of nuclear matter followed inwards as if there were no matter, against the true ones: the picture behind (18g) and (18h)."""
    s, ells = find(MATTER["SLy"], 1.4, of="mass"), np.array([2, 3, 4])
    B, x = responses(s, ells, 1e-11)[0], np.linspace(.6, 1.2, 121)
    true, mu = through(s, 0., ells)
    r, mass, seen = (np.array(true[k]) for k in ("r", "mass", "seen"))
    keep = (r*s.c > .6) & (np.arange(len(r)) % 3 == 0)
    meet = [meeting(ells[i:i+2], B[i:i+2], 1/s.c) for i in (0, 1)]
    at = [[(float(slope_outside(int(l), b, r)) - l + 1)/3 for l, b in zip(ells, B)] for r in meet]
    print("slopes at the surface", np.round(mu, 4), "; the fields of l = 2, 3 and of 3, 4 meet at", np.round(np.array(meet)*s.c, 4), "R, mu_2, mu_3, mu_4 there", np.round(at, 4).tolist())
    return dict(matter="SLy", c=s.c, x=x.tolist(), vacuum=vacuum(x/s.c).tolist(), fields=[((slope_outside(int(l), b, x/s.c) - l + 1)/3).tolist() for l, b in zip(ells, B)],
                true_x=(r[keep]*s.c).tolist(), true=(seen/mass)[:, keep].tolist(), meet=[q*s.c for q in meet], at=at, outer=[outer_radius(l, b)*s.c for l, b in zip(ells, B)])


# ---------------------------------------------------------------- what lies too deep
def cores(s, x, ells=(2, 3, 4)):
    """The star s with everything inside x R replaced by other matter with the same mass and the same pressure at x R.  Per multipole: B_l over that of s for a core of uniform density and for one with all its mass in the centre,
    the difference of u_l at the surface between the two, and the most it can be, (21b)."""
    l, (a, y), rc = np.repeat(ells, 3), innermost(s), x*s.radius
    y, ends = np.concatenate([y, np.zeros(3*len(ells))]), sorted({a, rc, s.radius, *s.marks})
    for low, high in zip(ends[:-1], ends[1:]):
        law = s.law((low + high)/2)
        if low == rc:
            inside, W, depth = y[1]/s.mass, local(rc, y[0], y[1], law)[2]**2*np.exp(y[0])/rc, y[2]
            y[3::3] = 0.
            y[4::3] = [max(1., (slope_outside(int(k), lowest_response(int(k)), rc/y[1]) - k + 1)/3) for k in ells]                                       # the densest core that is possible
        y = solve_ivp(outwards, (np.log(low), np.log(high)), y, method="DOP853", rtol=1e-11, atol=1e-13, args=(law, l)).y[:, -1]
    u = (l - 1 + 3*y[3:]).reshape(-1, 3)                                     # uniform core, dense core, the star itself
    B = np.array([[response(int(k), v, 1/s.c) for v in row] for k, row in zip(ells, u)])
    most = 3*W*s.radius*(1 - 2*s.c)/s.c**2*np.exp(-2*(np.array(ells) - 1)*(y[2] - depth))                                                                 # W(R) = X^2/R with exp(-Phi) = 1 at R; the core is a little beyond mu_l = 1 at most
    return inside, (B[:, :2]/B[:, 2:]).tolist(), (u[:, 1] - u[:, 0]).tolist(), most.tolist()


def reach():
    out = []
    for name, value, of in (("SLy", 1.4, "mass"), ("APR4", 1.4, "mass"), ("MS1", 1.4, "mass"), ("GNH3", 1.4, "mass"), ("n=1", .1, "c")):
        s = find(MATTER[name], value, of=of)
        rows = []
        for x in np.arange(.1, .81, .05):
            m, B, du, most = cores(s, x)
            rows.append(dict(r_over_R=round(float(x), 2), m_over_M=m, B_over_star=B, change=du, most=most))
        out.append(dict(matter=name, c=s.c, cores=rows))
        for r in rows[2::2]:
            print(f"{name:5s} inside {r['r_over_R']} R ({100*r['m_over_M']:.1f} per cent of the mass): change of B_2, B_3, B_4 in per cent", ", ".join(f"{100*(b - 1):+.2g} to {100*(a - 1):+.2g}" for a, b in r["B_over_star"]),
                  "; largest change of u_l over its bound", [round(a/b, 2) for a, b in zip(r["change"], r["most"])])
    return out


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
        rows[-1]["fourth"], rows[-1]["further"] = thirds(ells[:3], B[:3], 1e3, True)[0][0], thirds(ells, B, 1e3, True)[0]                                                       # (18h); None: the slopes meet nowhere outside, as they do for every star
        if left[i]:
            rows[-1]["misfit"] = misfit(ells, np.array([slope_outside(int(l), v, 1/c) for l, v in zip(ells, B)]))
    q = [g["over_uniform"] for g in rows]
    test = max(abs(uniform(c)*c**3/uniform_frequency(c)**2 - 1) for c in (.047, .2, .41, .4382))
    stars = [g["over_uniform"]**2 for name in ("stars", "two_layers") for g in earlier("radii")[name] if g["over_uniform"]]
    print(f"w^2 of the mode over that of the uniform star with the same M and B_2: {min(q):.3f} to {max(q):.3f} for the {len(rows)} with R_3 >= R_2 (interpolation of the uniform star good to {test:.1e}); fluid stars of interior-response: {min(stars):.3f} to {max(stars):.3f}")
    m = np.array([g["misfit"] for g in rows if g["left"]])
    print(f"of the {left.sum()} left, {(m < 1e-6).sum()} have B_2 ... B_8 of some static fluid of the same radius; largest misfit {m.max():.1e}")
    print("all seven radii rise:", sum(bool(np.all(np.diff(g["R_over_R"]) > 0)) for g in rows if g["left"]))
    keep = lambda q: q is not None and q >= 0                                # noqa: E731
    four, seven = [np.array([test(g) for g in rows]) for test in (lambda g: keep(g["fourth"]), lambda g: all(keep(q) for q in g["further"]))]
    fluid = np.array([g.get("misfit", 1.) < 1e-6 for g in rows])
    outer = np.array([[outer_radius(l, b) for l, b in zip((2, 3, 4), g["B"])] for g in grid])                                                              # (18i), for all of the grid
    proved = dict(outer_order=int((np.diff(outer, axis=1) >= 0).all(1).sum()), outer_order_2_3=int((outer[:, 1] >= outer[:, 0]).sum()), meet=sum(g["fourth"] is not None for g in rows), fourth=int(four.sum()), also_numerical=int((four & [g["left"] for g in rows]).sum()), all_seven=int(seven.sum()), fluid_and_fourth=int((four & fluid).sum()), fluid_and_all_seven=int((seven & fluid).sum()))
    print("with the inequality proved in general relativity, (18h):", proved)
    return dict(counts=[len(grid), int(np.isfinite(r[:, 0]).sum()), int(order.sum()), int((order & (b >= 0)).sum()), int(left.sum())], proved=proved, rows=rows, fluids=[min(stars), max(stars)])


if __name__ == "__main__":
    for what in sys.argv[1:]:
        t0 = time.time()
        save("bounds_" + what, dict(surface=surface, radius=radius_and_next, third=third, fourth=fourth, slopes=slopes, masses=masses, rising=rising, inwards=inwards, reach=reach, gravastars=gravastars)[what]())
        print(f"{what}: {time.time() - t0:.0f} s", flush=True)
