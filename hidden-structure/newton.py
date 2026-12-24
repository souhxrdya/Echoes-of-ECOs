"""Newtonian bodies of uniform layers (sums of uniform balls): where the statements about static responses and moments can be proved and tried out at no cost.  Mass 1.

    python newton.py moments    closed forms of the first three moments against the relativistic solver at small M/R, and the fourth for slow and rapid conversion
    python newton.py radii      the equation of one effective radius, its form near uniform density, and the bound on R_4 from R_2 and R_3
    python newton.py centre     mean w^2: the bound from M and B_l alone, and its range among stars with the B_2 ... B_l of a polytrope (about two minutes)
    python newton.py elastic    uniform solid spheres and fluid spheres with a solid shell: what rigidity does to the order of the radii
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

from bounds import L3, curve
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


def moments():
    from fluid import Fluid, Hybrid, MATTER, Star, find
    from fluid import moments as sums
    from fluid import poles
    rows = []

    def layers(h):
        return Star(Hybrid(Hybrid(MATTER["uniform"], .3*h, .8, np.inf), .7*h, 1.5, np.inf), h, 1e-12)

    def one(name, star, law, tau, l):
        w, b = poles(Fluid(star, l, 26, frozen=law, tau=tau), 40*star.c**1.5, .02*star.c**1.5)
        S = np.array(sums(w, b)[0][:3])                                      # in units of the mass
        if name == "three layers":
            a = np.append(np.sort(star.marks), star.radius)
            rho = np.array([float(star.law((p + q)/2)(np.array(1e-9))[1]) for p, q in zip(np.append(0, a[:-1]), a)])
            want = three_moments(a/star.mass, rho - np.append(rho[1:], 0.), l)
        else:
            x = np.linspace(0, 1, 1201)[1:]
            h, _ = star.profile(np.append(1e-6, x[:-1])*star.radius)
            rho = np.append(star.matter(h)[1], 0.)
            middle = (x + np.append(0, x[:-1]))/2*star.radius
            want = three_moments(middle/star.mass, rho[:-1] - rho[1:], l)
        return S/want
    for name, make, law, tau in (("three layers", layers, None, np.inf), ("three layers", layers, None, 0), ("n = 1", lambda h: find(MATTER["n=1"], h, low=.3*h), None, np.inf), ("n = 1, buoyancy", lambda h: find(MATTER["n=1"], h, low=.3*h), lambda c2, x: 2*c2, np.inf)):
        for l in (2, 3):
            h = .004
            s1, s2 = make(h), make(h/2)
            r1, r2 = one(name, s1, law, tau, l), one(name, s2, law, tau, l)
            limit = r2 + (r2 - r1)*s2.c/(s1.c - s2.c)
            rows.append(dict(star=name, conversion="slow" if tau else "rapid", l=l, c=[s1.c, s2.c], ratio=[r1.tolist(), r2.tolist()], limit=limit.tolist()))
            print(f"{name:16s} {rows[-1]['conversion']:5s} l {l}: S0, S1, S2 of the relativistic solver over the closed forms at M/R {s2.c:.4f}:", np.round(r2, 5), " extrapolated to 0:", np.round(limit, 6), flush=True)
    for h, v2 in ((.02, .012), (.01, .006), (.005, .003)):                  # soft matter: the p modes, which carry a part of the fourth moment, lie within the band
        s = Star(Hybrid(MATTER["n=1"], .5*h, 1.2, v2), h, 1e-12)
        S = []
        for tau in (np.inf, 0):
            w, b = poles(Fluid(s, 2, 30, tau=tau), min(30*s.c**1.5, 2.4*s.c), .02*s.c**1.5)
            S.append(sums(w, b)[0])
        rows.append(dict(star="polytropic envelope, jump 1.2", c=s.c, slow_over_rapid=[x/y - 1 for x, y in zip(*S)]))
        print(f"density jump in soft matter, M/R {s.c:.4f}: S0 ... S3 slow over rapid - 1:", " ".join(f"{x:+.1e}" for x in rows[-1]["slow_over_rapid"]), flush=True)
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
    least, count = np.inf, 0
    for _ in range(60000):
        n = rng.integers(2, 7)
        x = np.sort(rng.random(n)**rng.choice([.3, 1, 2]))
        x[-1] = 1.
        v = log_radii(x, 10**rng.uniform(-4, 4, n))
        a = v[1] - v[0]
        if a > 1e-6:
            count += 1
            least = min(least, (v[2] - v[1])/curve(a))
    out["random"] = dict(stars=count, smallest=float(least))
    print(f"{count} random bodies: smallest ln(R_4/R_3) over the bound {least:.9f}")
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
    return out


if __name__ == "__main__":
    for what in sys.argv[1:]:
        t0 = time.time()
        save("newton_" + what, globals()[what]())
        print(f"{what}: {time.time() - t0:.0f} s", flush=True)
