"""Newtonian bodies of uniform layers (sums of uniform balls): where the statements about static responses and moments can be proved and tried out at no cost.  Mass 1.

    python newton.py moments    closed forms of the first four moments against the relativistic solver at small M/R, without and with buoyancy, for slow and for rapid conversion
    python newton.py radii      the equation of one effective radius, its form near uniform density, the excess mass that a multipole sees, and the bounds on further radii from two of them
    python newton.py centre     mean w^2: the bound from M and B_l alone, and its range among stars with the B_2 ... B_l of a polytrope (about two minutes)
    python newton.py split      two incompressible layers: the density jump that an avoided crossing of the two modes needs
    python newton.py elastic    uniform solid spheres and fluid spheres with a solid shell: what rigidity does to the order of the radii
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import store                                                                 # noqa: F401  before numpy
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.optimize import brentq, minimize

from bounds import L3, curve, least_size, same_pair
from store import WORKERS, save


def powers(a, step, ells):
    """R_l^(2l+1) of a body whose density falls by step at the radii a (rising order)."""
    inner = np.append(0., a[:-1])
    mass = np.cumsum(np.cumsum(step[::-1])[::-1]*(a**3 - inner**3))
    out = []
    for l in ells:
        y = 0.                                                               # field of the matter inside over the applied field
        for k in range(len(a)):
            y *= (inner[k]/a[k])**(2*l + 1)
            s = 3*step[k]*a[k]**3/mass[k]/(2*l + 1)
            y = (y + s*(1 + y))/(1 - s*(1 + y))
        out.append(y*(2*l - 2)/3*a[-1]**(2*l + 1))
    return np.array(out)


def log_radii(a, step, ells=L3):
    """ln(R_l/R)."""
    ells = np.asarray(ells)
    return np.log(powers(a/a[-1], step, ells))/(2*ells + 1)


def three_moments(a, step, l=2):
    """S0 = B_l, S1 and S2 of bodies with density steps at a, mass 1."""
    step = step/(4*np.pi/3*np.sum(step*a**3))
    hi, lo = np.maximum.outer(a, a), np.minimum.outer(a, a)
    pair = 2*np.pi*(lo**3*hi**(2*l - 2)/3 + lo**(2*l + 1)/3 - 2*lo**(2*l + 1)/(2*l + 1))
    n = 4*np.pi*(l + 1)*(l + 2)/(l*(l - 1)*(2*l + 1))
    return np.array([(l + 1)*(l + 2)/(l*(l - 1))*3/(2*l - 2)*powers(a, step, [l])[0], n*l*np.sum(step*a**(2*l + 1)), n*l*l*(step @ pair @ step)])


def fourth_moment(a, step, l=2):
    """S3 = n int rho |grad chi|^2, chi = g l r^(l-1) + the potential of the matter that the flow grad(r^l Y) moves; the flow has no change of volume, so no law of reaction enters, also not at a density step."""
    step = step/(4*np.pi/3*np.sum(step*a**3))
    inner, rho = np.append(0., a[:-1]), np.cumsum(step[::-1])[::-1]
    x, v = np.polynomial.legendre.leggauss(8)
    r = (a + inner)[:, None]/2 + (a - inner)[:, None]/2*x
    mass = (np.append(0., np.cumsum(4*np.pi/3*rho*(a**3 - inner**3))[:-1]) - 4*np.pi/3*rho*inner**3)[:, None] + 4*np.pi/3*rho[:, None]*r**3
    below = np.append(0., np.cumsum(step*a**(2*l + 1))[:-1])[:, None]*r**(-l - 1.)
    above = np.cumsum(step[::-1])[::-1][:, None]*r**l
    k = 4*np.pi*l/(2*l + 1)
    chi = l*mass*r**(l - 3.) - k*(below + above)
    dchi = l*(4*np.pi*rho[:, None]*r**(l - 1.) + (l - 3)*mass*r**(l - 4.)) - k*(-(l + 1)*below + l*above)/r
    n = 4*np.pi*(l + 1)*(l + 2)/(l*(l - 1)*(2*l + 1))
    return n*float(np.sum(rho[:, None]*(dchi**2 + l*(l + 1)*(chi/r)**2)*r*r*v*(a - inner)[:, None]/2))


def moments():
    from fluid import Fluid, Hybrid, MATTER, Star, find
    from fluid import moments as sums
    from fluid import poles
    rows = []

    def layers(h):
        return Star(Hybrid(Hybrid(MATTER["uniform"], .3*h, .8, np.inf), .7*h, 1.5, np.inf), h, 1e-12)

    def layered(star, n):
        """Radii and steps of the density: n equal shells, and the jumps where they are."""
        edge = np.unique(np.concatenate([np.linspace(0, 1, n + 1)[1:]*star.radius, star.marks]))
        middle = (edge + np.append(0., edge[:-1]))/2
        h, _ = star.profile(middle)
        rho = np.array([float(star.law(r)(np.array(max(q, 1e-12)))[1]) for r, q in zip(middle, h)])
        return edge/star.mass, rho - np.append(rho[1:], 0.)

    def one(star, law, tau, l):
        top = min(40*star.c**1.5, 2.6*star.c)
        w, b = poles(Fluid(star, l, 30, frozen=law, tau=tau), top, .02*star.c**1.5)
        a, step = layered(star, 1 if star.matter.v2 == np.inf else 1500) if hasattr(star.matter, "v2") else layered(star, 1500)
        return np.array(sums(w, b)[0])/np.append(three_moments(a, step, l), fourth_moment(a, step, l))
    polytrope = lambda h: find(MATTER["n=1"], h, low=.3*h)                   # noqa: E731
    jump = lambda h: Star(Hybrid(MATTER["n=1"], .5*h, 1.2, .6*h), h, 1e-12)  # noqa: E731
    double = lambda c2, x: 2*c2                                              # noqa: E731
    for name, make, law, tau in (("three layers", layers, None, np.inf), ("three layers", layers, None, 0), ("n = 1", polytrope, None, np.inf), ("n = 1, buoyancy", polytrope, double, np.inf),
                                 ("n = 1, jump 1.2", jump, None, np.inf), ("n = 1, jump 1.2", jump, None, 0)):
        for l in (2, 3):
            h = .006 if "jump" in name else .004
            s1, s2 = make(h), make(h/2)
            r1, r2 = one(s1, law, tau, l), one(s2, law, tau, l)
            limit = r2 + (r2 - r1)*s2.c/(s1.c - s2.c)
            rows.append(dict(star=name, conversion="slow" if tau else "rapid", l=l, c=[s1.c, s2.c], ratio=[r1.tolist(), r2.tolist()], limit=limit.tolist()))
            print(f"{name:16s} {rows[-1]['conversion']:5s} l {l}: S0 ... S3 of the relativistic solver over the closed forms at M/R {s2.c:.4f}:", np.round(r2, 5), " extrapolated to 0:", np.round(limit, 6), flush=True)
    return rows


def rate(s, k):
    """d ln R_l/d ln m as a function of s = ln(r/R_l), k = 2l + 1."""
    return np.exp(k*s)/3 - 12*np.sinh(k*s/2)**2/k**2


def radii():
    import sympy as sp
    rng, out = np.random.default_rng(2), {}
    # 1. the equation of one radius: algebra, then layers
    l, th, D, s = sp.symbols("l theta D s", positive=True)
    u = (l + 2 - (l - 1)*th)/(1 + th)                                        # slope at r of the field outside, theta = 3/(2(l-1)) (R_l/r)^(2l+1)
    du = (l - 1)*(l + 2) - u**2 - (2*D - 3)*u                                # string equation, D = d ln m/d ln r
    grow = sp.simplify(sp.simplify(du/sp.diff(u, th))/th + 2*l + 1)/(2*l + 1)/D
    zero = sp.simplify((grow.subs(th, 3*sp.exp(-(2*l + 1)*s)/(2*(l - 1))) - sp.exp((2*l + 1)*s)/3 + 12*sp.sinh((2*l + 1)*s/2)**2/(2*l + 1)**2).rewrite(sp.exp))
    ells = np.array([2, 3, 4, 7])
    k, worst = 2*ells + 1., 0.
    for _ in range(12):
        x = np.sort(rng.random(5))
        x[-1] = 1.
        step = 10**rng.uniform(-2, 1, 5)
        rho = np.cumsum(step[::-1])[::-1]
        y, m = np.full(4, np.log(x[0])), rho[0]*x[0]**3
        for i in range(1, 5):
            more = m + rho[i]*(x[i]**3 - x[i-1]**3)
            y = solve_ivp(lambda t, y, i=i, m=m: rate(np.log(x[i-1]**3 + (np.exp(t) - m)/rho[i])/3 - y, k), (np.log(m), np.log(more)), y, rtol=1e-11, atol=1e-13, method="LSODA").y[:, -1]
            m = more
        worst = max(worst, float(np.max(np.abs(y - log_radii(x, step, ells)))))
    out["equation"] = dict(algebra=str(zero), layers=worst)
    print("equation of R_l: algebra leaves", zero, "; largest difference of ln R_l to the matching of layers", f"{worst:.1e}")
    # 2. near uniform density: ln(R/R_l) = int_0^1 y^(2l) (mean density inside y - density at y)/(density) dy
    x, drop, ells = np.linspace(0, 1, 401)[1:], rng.random(400), np.arange(2, 9)
    drop[-1] = 0.
    want = np.array([np.sum(drop*x**3*(1 - x**(2*l - 2)))/(2*l - 2) for l in ells])
    out["first_order"] = []
    for e in (1e-5, 1e-6):
        got = -log_radii(x, np.append(e*drop[:-1], 1.), ells)/e
        out["first_order"].append([e, float(np.max(np.abs(got/want - 1)))])
    print("law of first order, relative error for steps of the size:", out["first_order"])
    # 3. least R_4 for given R_2, R_3: point mass and uniform ball
    out["curve"] = [[a, curve(a)/a] for a in (1e-3, 3e-3, .01, .03, .1, .2, .4)]
    print("ln(R_4/R_3)/ln(R_3/R_2) of point mass + uniform ball at ln(R_3/R_2):", [(a, round(c, 4)) for a, c in out["curve"]])
    out["variation"] = []
    for mu in (.05, .3, .7, .95):
        x0, e = 1e-4, 1e-5
        core = np.array([mu/x0**3, 1 - mu])
        ref = log_radii(np.array([x0, 1.]), core)
        a0 = ref[1] - ref[0]
        slope = (curve(a0*(1 + 1e-4)) - curve(a0*(1 - 1e-4)))/(2e-4*a0)
        row = []
        for x in (.05, .1, .2, .3, .4, .5, .6, .7, .8, .9, .97):
            up, down = (log_radii(np.array([x0, x, 1.]), np.array([core[0], q*core[1], core[1]])) for q in (e, -e))
            d = (up - down)/(2*e)
            row.append(float(((d[2] - d[1]) - slope*(d[1] - d[0]))/x**3/(1 - x*x)**2))
        out["variation"].append(dict(mu=mu, step32=float(a0), change=row))
        print(f"   point mass {mu}: change of ln R_4 at fixed R_2, R_3 by a small drop at depths 0.05 to 0.97 (>= 0 if the bound holds), scaled: {min(row):.2e} to {max(row):.2e}")
    least, most, count = np.inf, 0., 0
    for _ in range(60000):
        n = rng.integers(2, 7)
        x = np.sort(rng.random(n)**rng.choice([.3, 1, 2]))
        x[-1] = 1.
        v = log_radii(x, 10**rng.uniform(-4, 4, n))
        a = v[1] - v[0]
        if a > 1e-6:
            count += 1
            least = min(least, (v[2] - v[1])/curve(a))
            most = max(most, (v[2] - v[1])/a if a > 1e-3 else 0.)
    out["random"] = dict(stars=count, smallest=float(least), largest_ratio=float(most))
    print(f"{count} random bodies: smallest ln(R_4/R_3) over the bound {least:.9f}; largest ln(R_4/R_3)/ln(R_3/R_2) with ln(R_3/R_2) > 0.001: {most:.2f}")
    out["excess"] = excess(rng)
    return out


def seen(s, ells):
    """The point mass in a uniform ball of mass 1 for which ln(R/R_l) = s: the excess mass that multipole l sees."""
    p, E = 2*np.asarray(ells) - 2, np.exp((2*np.asarray(ells) + 1)*np.asarray(s))
    return p*(E - 1)/(p*E + 3)


def excess(rng, count=20000, shells=300):
    """Checks of DERIVATION, section 10.  e: mass inside r minus that of a ball with the density at r; e_l: the point mass in a uniform ball that gives R_l.  r d e_l/dr = (2l - 2 + 3 e_l/m)(e - e_l).  If the density does not
    rise outwards, e_2 <= e_3 <= ... <= e, and no body with the same R_l1 and R_l2 has a smaller R_l3, l3 > l2, or a smaller radius than a point mass in a uniform ball.  The point mass that gives the moment int r^(2l-2) dm obeys the
    same equation with the rate 2l - 2; it is at most e_l, and equal to it in first order of the contrast."""
    import sympy as sp
    ells = np.arange(2, 13)
    p, z, mu, y = sp.symbols("p z mu y", positive=True)                      # p = 2l - 2, z = e_l/m, mu = e/m, y = exp((2l+1) ln(R/R^))
    k, E = p + 3, (p + 3*z)/(p*(1 - z))                                      # E = exp((2l+1) S_l(z))
    G = lambda E: E/3 - 3/k**2*(E - 2 + 1/E)                                 # noqa: E731
    slope = 1/((p + 3*z)*(1 - z))                                            # dS_l/dz
    nu = 3*(1 - z)
    H = (k - nu)**2*(1 + 3/k)*y/nu + nu*(1 - 3/k)/y
    algebra = [sp.simplify(q) for q in (sp.diff(sp.log(E), z)/k - slope, 3*(1 - mu)*z + (1 - 3*(1 - mu)*G(E))/slope - (p + 3*z)*(mu - z), (p + 3*z)*G(E) - (p + 6*z)/(3*(1 - z)),
                                        (p + 3*z)*k*y*sp.diff(G(E*y), y) - H)]
    r, rho, m, M = sp.symbols("r rho m M", positive=True)                    # M = int r^p dm = 3 (m - e) r^p/k for a ball with the point mass e
    e = m - k/3*M*r**-p
    algebra.append(sp.simplify(r*sp.diff(e, r) + 4*sp.pi*r**3*rho*(sp.diff(e, m) + r**p*sp.diff(e, M)) - p*(m - 4*sp.pi/3*rho*r**3 - e)))
    q, v, x = np.meshgrid(np.linspace(5, 80, 151), np.linspace(.01, 3, 120), np.append(0, np.geomspace(1e-4, 5, 80)), indexing="ij")                        # 2l + 1, 3(1 - z), ln(R/R^)
    bend = 2 + 6*v**2/q**3 + 2*x*(q - v)*(2 + 3/q + 3*v/q**2) + x**2*(q - v)**2*(1 + 3/q) - v**2*np.exp(-2*q*x)*(6/q**3 + 6*x/q**2 - x**2*(1 - 3/q))                 # d^2 H/dk^2 times nu exp(-k x)

    def body():
        n = rng.integers(2, 7)
        a = np.sort(rng.random(n)**rng.uniform(.3, 2))
        a[-1] = 1.
        return a, 10**rng.uniform(-3, 2, n)
    out, d, worst = dict(algebra=[str(q) for q in algebra], least_curvature=float(bend.min())), 1e-4, 0.
    print("excess mass that a multipole sees: algebra leaves", *algebra, f"; least curvature {out['least_curvature']:.6f} (>= 2)")
    for _ in range(shells):                                                  # a thin shell with the density at the surface on top
        a, step = body()
        m, e = np.sum(step*a**3), []
        for t in (0, d, 2*d):
            b = np.append(a[:-1], np.exp(t))
            e.append(np.sum(step*b**3)*seen(-log_radii(b, step, ells), ells))
        want = (2*ells - 2 + 3*e[0]/m)*(m - step[-1] - e[0])
        worst = max(worst, float(np.max(np.abs((4*e[1] - e[2] - 3*e[0])/(2*d) - want))/m))
    order, further, size, used, below, mean = np.inf, np.inf, np.inf, 0, np.inf, np.zeros(len(ells))
    for _ in range(count):
        a, step = body()
        y = log_radii(a, step, ells)
        order = min(order, float(np.min(np.diff(np.append(seen(-y, ells), 1 - step[-1]/np.sum(step*a**3))))))
        mass = 1 - np.sum(step*a**(2*ells[:, None] + 1), axis=1)/np.sum(step*a**3)                                                                      # the point mass that gives int r^(2l-2) dm
        below, mean = min(below, float(np.min(seen(-y, ells) - mass))), np.maximum(mean, (1 - mass)*np.exp(-(2*ells - 2)*y))
        i = np.sort(rng.choice(len(ells), 3, replace=False))
        x = y[i[1]] - y[i[0]]
        if x > 1e-5:
            v, used = same_pair(x, ells[i]), used + 1
            further, size = min(further, float((y[i[2]] - y[i[1]])/(v[2] - v[1]))), min(size, float(y[i[0]]/v[0]))
    a, first = np.array([.3, .6, .8, 1.]), []
    for q in (1e-2, 1e-3, 1e-4):                                             # response against moment for a small contrast
        step = np.array([q, 2*q, q, 1.])
        first.append([q, (seen(-log_radii(a, step, ells), ells)/(1 - np.sum(step*a**(2*ells[:, None] + 1), axis=1)/np.sum(step*a**3)) - 1)[:3].tolist()])
    out.update(equation=worst, smallest_step_of_the_seen_mass=order, bodies=used, further_over_bound=further, radius_over_bound=size, least_above_moment=below, largest_mean=mean.tolist(), contrast=first, rising=[])
    print(f"    equation within {worst:.1e}; smallest step with l {order:.1e}; {used} bodies with falling density, any three of l = 2 ... 12: ln(R_l3/R_l2) over the least value {further:.9f}, ln(R/R_l1) {size:.9f}")
    print(f"    moments int r^(2l-2) dm: smallest (e_l - its point mass)/m {below:.1e}; largest mean w^2 over that of the uniform star with the same M and B_l, l = 2 ... 5: {np.round(mean[:4], 6)}; e_l over that point mass - 1 at the contrast", [(q, float(f"{v[0]:.2g}")) for q, v in first])
    for x in (.01, .03, .1):                                                 # a density that rises outwards: point mass, empty space up to b, shell with the mean density inside
        shell = lambda b: log_radii(np.array([1e-3, b, 1.]), np.array([1e9, -1/b**3, 1/b**3]))                                                         # noqa: E731
        b = brentq(lambda b: np.diff(shell(b))[0] - x, .1, .9999)            # noqa: B023
        v = shell(b)
        out["rising"].append(dict(step32=x, empty_up_to=float(b), over_bound=float((v[2] - v[1])/curve(x)), radius_over_bound=float(-v[0]/least_size(x))))
        print(f"    density that rises outwards but stays at the mean density inside: ln(R_3/R_2) = {x}, empty up to {b:.3f} R: ln(R_4/R_3) is {out['rising'][-1]['over_bound']:.3f}, ln(R/R_2) {out['rising'][-1]['radius_over_bound']:.3f} of the least value for falling densities")
    return out


def extreme(args):
    top, what = args
    grid = np.linspace(.05, 1.6, 40)                                         # radii of the balls: the body may be larger than the polytrope
    fine = np.linspace(1/300, 1, 300)
    drop = -np.diff(np.append(np.sinc(fine), 0.))
    ells = list(range(2, top + 1))
    unit = 4*np.pi/3*np.sum(drop*fine**3)
    target, (S0, S1, S2) = powers(fine, drop, ells), three_moments(fine, drop)
    step = lambda q: q/(4*np.pi/3*grid**3)                                   # noqa: E731

    def value(q):
        a, b, c = three_moments(grid, step(q))
        return b/a/(S1/S0) if "mean" in what else a*c/b**2 - 1
    sign, best, rng = 1 if "least" in what else -1, None, np.random.default_rng(1)
    for _ in range(4):
        q = rng.exponential(size=40)*np.exp(-((grid - .8)/.4)**2) + 1e-6
        r = minimize(lambda q: sign*value(q), q/q.sum(), method="SLSQP", bounds=[(1e-12, 1)]*40,
                     constraints=[dict(type="eq", fun=lambda q: q.sum() - 1), dict(type="eq", fun=lambda q: np.log(powers(grid, step(q), ells)/target))], options=dict(maxiter=300, ftol=1e-12))
        if r.success and (best is None or r.fun < best.fun):
            best = r
    return dict(up_to=top, what=what, value=float(value(best.x)) if best is not None else None, polytrope=1. if "mean" in what else float(S0*S2/S1**2 - 1), unit=unit)


def largest_mean(l):
    """Mean w^2 over that of the uniform star with the same M and B_l: q obeys d q/d ln m = (k/3) exp((2l-2)s) - q (1 + (2l-2) G_l(s)), k = 2l + 1, and starts at 1; it cannot pass the largest zero of the right side."""
    k, s = 2*l + 1., np.concatenate([np.linspace(0, .5, 100001), np.linspace(.5, 5, 10001)])
    return float(np.max(k/3*np.exp((2*l - 2)*s)/(1 + (2*l - 2)*rate(s, k))))


def centre():
    top = {l: largest_mean(l) for l in range(2, 9)}
    print("mean w^2 is at most this many times that of the uniform star with the same M and B_l:", {l: round(q, 6) for l, q in top.items()})
    jobs = [(top, what) for top in (2, 3, 4, 5) for what in ("least mean", "largest mean", "largest spread")]
    with ProcessPoolExecutor(WORKERS) as pool:
        rows = list(pool.map(extreme, jobs))
    for r in rows:
        print(f"B_2 ... B_{r['up_to']} of the polytrope: {r['what']} {r['value']}" + (" (mean w^2 over that of the polytrope)" if "mean" in r["what"] else f" (polytrope {r['polytrope']:.4f})"))
    return dict(largest_mean=top, rows=rows)


def two_layers(a, jump, l=2, field=1):
    """Two incompressible layers without conversion, core of the radius a (R = 1), densities 1 + jump and 1: the two w^2 in units of 4 pi G times the density outside, and their parts of the static response.
    Potential flow; the energy of displaced surfaces in their own field and in that of the star.  field=0 leaves out their own field (Cowling approximation)."""
    r, D = np.array([a, 1.]), np.array([jump, 1.])
    g = np.array([(1 + jump)*a**3, 1 + jump*a**3])/3/r**2
    K = np.diag(D*g*r**2) - field*np.outer(D*r**2, D*r**2)*np.array([[1/a, a**l], [a**l, 1.]])/(2*l + 1)
    flow = np.linalg.inv(np.array([[l*a**(l - 1), -(l + 1)*a**(-l - 2)], [l, -(l + 1)]]))                          # potential r^l and r^(-l-1) from the two displacements
    M = np.array([-a**2*np.array([a**l, a**(-l - 1)]) @ flow, np.array([1., 1.]) @ flow])
    M[0, 0] += (1 + jump)*a**3/l
    w2, x = eigh(K, (M + M.T)/2)
    b = (D*r**(l + 2) @ x)**2/w2
    return w2, b/b.sum()


def threshold(l):
    """Density ratio core/envelope above which the interface of a small core oscillates faster than the surface: (l+1)(x-1)[(2l-2)x + 3] = 2(l-1)[(l+1)x + l]."""
    a, b, c = (l + 1)*(2*l - 2), (l + 1)*3 - (l + 1)*(2*l - 2) - 2*(l - 1)*(l + 1), -3*(l + 1) - 2*l*(l - 1)
    return (-b + np.sqrt(b*b - 4*a*c))/(2*a)


def weak(a, l=2, field=1):
    """Coupling of the interface mode to a tide r^l for a small jump, over jump^2, displacement normalised to one in the kinetic energy (density outside = 1)."""
    n = 2*l + 1
    return a**(n/2)*np.sqrt(l*(l + 1)*(1 - a**n)/n)*(1 - a**3 - 3*field*(1 - a**n)/n)/(1 - 3*field/n)


def split():
    """For which density jumps can two modes share the static response equally?  And how weak is the second mode for a small jump?"""
    out = dict(threshold=[], largest=[], small=[], weak=[])
    a = np.concatenate([np.linspace(.005, .3, 600), np.linspace(.3, .995, 1200)])
    for l in (2, 3, 4, 5, 6):
        def interface_minus_surface(x):
            w2, part = two_layers(.02, x - 1, l)                             # noqa: B023
            return w2[np.argmin(part)] - w2[np.argmax(part)]
        small = brentq(interface_minus_surface, 1.3, 4.)
        out["threshold"].append(dict(l=l, density_ratio=threshold(l), small_core=small))
        print(f"l = {l}: density ratio needed {threshold(l):.6f}, from the two modes of a core of 0.02 R {small:.6f}")
    for l in (2, 3):
        for jump in (.1, .2, .3, .4, .5, .6, .65, .7, .72, .74, .75, .8, .9, 1., 1.05, 1.2, 1.5, 2., 2.6, 4., 7., 10.):
            v = np.array([two_layers(x, jump, l)[1].min() for x in a])
            i = int(np.argmax(v))
            out["largest"].append(dict(l=l, jump=jump, second=float(v[i]), core=float(a[i])))
            print(f"l = {l}, jump {jump}: at most {v[i]:.4f} of the static response in the second mode, core {a[i]:.3f}")
    for l in (2, 3):
        for jump in (.1, .3, .6, 1., 1.5, 2.6, 7.):
            v = [float(two_layers(x, jump, l)[1].min()) for x in (.02, .04, .1, .2, .3)]
            out["small"].append(dict(l=l, jump=jump, core=[.1, .2, .3], second=v[2:], exponent=float(np.log2(v[1]/v[0]))))
            print(f"l = {l}, jump {jump}: a core of 0.1, 0.2, 0.3 R gives {v[2]:.1e}, {v[3]:.1e}, {v[4]:.1e} of the static response to the second mode; for small cores as the power {out['small'][-1]['exponent']:.2f} of the radius")
    fine = np.linspace(.2, .97, 7701)
    for l in (2, 3, 4):
        part = fine**(2*l + 1)*(1 - fine**3 - 3*(1 - fine**(2*l + 1))/(2*l + 1))**2*(2*l + 1)/(2*l - 2)                 # weak^2/w^2 over the response of the uniform star, over jump^3
        fixed, full = weak(fine, l, 0), weak(fine, l)
        k = int(np.argmax(fixed))
        solver = []
        for x, field in ((x, field) for x in (.3, .5, .7, .9) for field in (0, 1)):
            w2, second = two_layers(x, 1e-4, l, field)
            solver.append(float(np.sqrt(second[0]*w2[0]/(1/3 - field/(2*l + 1)))/1e-8/weak(x, l, field) - 1))         # 1/(1/3 - field/(2l+1)): response of the uniform star
        out["weak"].append(dict(l=l, largest_part_over_jump3=float(part.max()), core=float(fine[part.argmax()]), peak_with_fixed_field=float(fine[k]), peak=float(fine[full.argmax()]), complete_over_fixed_field_there=float(full[k]/fixed[k]), solver=solver))
        print(f"l = {l}, small jump: second mode at most {part.max():.5f} jump^3, core {fine[part.argmax()]:.3f}; coupling with the field held fixed largest at {fine[k]:.3f}, the complete one there {full[k]/fixed[k]:.4f} of it and largest at {fine[full.argmax()]:.3f}; formula against the two modes at jump 1e-4: {max(map(abs, solver)):.1e}")
    return out


def solid(l, a, mu):
    """Response of a sphere of uniform density, fluid inside a and solid outside, over that of the fluid sphere.  mu: shear modulus over density x surface gravity x radius.  Static, incompressible.

    With s' = stress - (density x gravity x U - density x potential) the equation of equilibrium is div s' = 0: gravity enters at the surfaces only, and
    U, V (radial and tangential displacement) are sums of the powers l + 1, l - 1, -l, -l - 2 of r."""
    L, k = l*(l + 1), np.array([l + 1, l - 1, -l, -l - 2])
    U, V = np.array([L, l, L, -l - 1.]), np.array([l + 3., 1, 2 - l, 1])     # incompressible: (k + 2) U = L V
    T = (k - 1)*V + U                                                        # tangential and radial stress over mu r^(k-1)
    P = -(k + 2)*T - 6*U + 2*(2*L - 1)*V
    size = np.where(k > 0, 1., a**(1. - k))                                  # each power is of order one where it is largest
    inner, outer = size*a**(k - 1.), size
    A = np.zeros((5, 5))
    A[0, :4], A[1, :4], A[2, :4] = T*inner, P*inner, T*outer
    A[3, :4], A[3, 4] = mu*P*outer + U*outer, -1.                            # no stress at the surface
    A[4, :4], A[4, 4] = -3*U*outer, 2*l + 1.                                 # potential: applied field and field of the surface layer
    return float(np.linalg.solve(A, [0, 0, 0, 0, 2*l + 1.])[4] - 1)*(2*l - 2)/3


def elastic():
    ells = np.arange(2, 13)
    size = lambda q: np.log(q)/(2*ells + 1)                                  # ln(R_l/R)                                      # noqa: E731
    out = dict(sphere=[], shells=[])
    for mu in (1e-3, 1e-2, .1, 1., 10.):
        x = size(np.array([1/(1 + (2*l*l + 4*l + 3)/l*mu) for l in ells]))
        ode = [solid(l, 1e-4, mu)*(1 + (2*l*l + 4*l + 3)/l*mu) - 1 for l in (2, 3, 4)]
        a, b = x[1] - x[0], x[2] - x[1]
        out["sphere"].append(dict(mu=mu, radii=np.exp(x).tolist(), check=ode, over=b/curve(a)))
        print(f"solid sphere, shear modulus {mu:g}: R_l/R", np.round(np.exp(x[:5]), 5), "always rising:", bool(np.all(np.diff(x) > 0)), f" ln(R_4/R_3) over the bound {b/curve(a):.4f};  against Kelvin's formula {np.max(np.abs(ode)):.1e}")
    for d in (.3, .1, .03, .01):
        for mu in (1e-3, 1e-2, .1, 1., 10.):
            x = size(np.array([solid(l, 1 - d, mu) for l in ells]))
            falls = [int(l) for l, q in zip(ells[:-1], np.diff(x)) if q < 0]
            out["shells"].append(dict(thickness=d, mu=mu, radii=np.exp(x).tolist(), falls=falls))
            print(f"solid shell of thickness {d:g}, shear modulus {mu:g}: R_l/R", np.round(np.exp(x[[0, 1, 2, 4, 6, 10]]), 6), " R_(l+1) < R_l first at l =", falls[0] if falls else None)
    step = lambda l, d, mu: np.log(solid(l + 1, 1 - d, mu))/(2*l + 3) - np.log(solid(l, 1 - d, mu))/(2*l + 1)            # noqa: E731
    thick, mus, out["least"] = np.linspace(.02, .98, 97), 10**np.linspace(-3, 1, 161), []
    for l in (2, 3, 4, 5):
        v = np.array([[step(l, d, mu) for mu in mus] for d in thick])
        i, j = np.unravel_index(np.argmin(v), v.shape)
        r = minimize(lambda q: step(l, q[0], np.exp(q[1])), [thick[i], np.log(mus[j])], method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-13))                # noqa: B023
        below = v < 0
        out["least"].append(dict(l=l, ln_ratio=float(r.fun), thickness=float(r.x[0]), mu=float(np.exp(r.x[1])), negative_for_thickness=[float(thick[below.any(1)].min()), float(thick[below.any(1)].max())], negative_up_to_mu=float(mus[below.any(0)].max())))
        q = out["least"][-1]
        print(f"smallest ln(R_{l+1}/R_{l}) of all solid shells: {q['ln_ratio']:.5f} at thickness {q['thickness']:.3f} and shear modulus {q['mu']:.3f}; negative for thickness {q['negative_for_thickness'][0]:.2f} to {q['negative_for_thickness'][1]:.2f} and up to the modulus {q['negative_up_to_mu']:.2f}")
    d, mu = out["least"][0]["thickness"], out["least"][0]["mu"]
    out["shells"].append(dict(thickness=d, mu=mu, radii=np.exp(size(np.array([solid(l, 1 - d, mu) for l in ells]))).tolist(), falls=[2]))
    return out


if __name__ == "__main__":
    for what in sys.argv[1:]:
        t0 = time.time()
        save("newton_" + what, globals()[what]())
        print(f"{what}: {time.time() - t0:.0f} s", flush=True)
