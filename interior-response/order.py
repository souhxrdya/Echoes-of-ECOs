"""One string for the static fields of all multipoles of a fluid star, and the order R_2 <= R_3 <= ... <= R of its effective radii (derivation, sections 11 and 12).

    python order.py            stars of radii.json, and stars whose density also rises outwards: static responses from the string equation against the spectral code; every step of the proof of the order; after radii.py bodies
    python order.py algebra    the equations (18) and (19) from the static field equation for H by computer algebra (needs sympy)

H = f (X/r) exp(-Phi) turns the static field equation into (W f')' = (l-1)(l+2) W f with W = X^2 exp(-Phi)/r.  Here z = sqrt(1 - 2m/r), X = (m/r + 4 pi r^2 p)/z, and a dash is d/ds with ds = dr/(r z).
u = f'/f is continuous everywhere, also where the density jumps."""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import hyp2f1

from stars import WORKERS, load, save
from interior.matter import MATTER, find
from radii import layered, still

ELL = np.arange(2, 11)


def uniform_slope(l, N):
    """u in a uniform star: a function of N = z - X alone, which falls from 1 in the centre and stays above -1."""
    return l + .5 - 1.5*N - 15*(1 - N*N)/(8*l + 12)*hyp2f1(-.5, 3.5, l + 2.5, (1 - N)/2)/hyp2f1(-1.5, 2.5, l + 1.5, (1 - N)/2)


def outside(l, r):
    """Static fields around the mass 1 that grow like r^l and fall like r^(-l-1), the second in the measure of B, and r d/dr of their logarithms."""
    p = np.polynomial.legendre.Legendre.basis(l).deriv(2)
    unit = np.prod(np.arange(1, 2*l, 2.))/np.prod(np.arange(1, l - 1.))     # p = unit r^(l-2) + ...
    a, F = 2/r, hyp2f1(l + 1, l + 3, 2*l + 2, 2/r)
    fall = l*(l - 1)/((l + 1)*(l + 2))*(1 - a)*r**(-l - 1.)*F
    return p(r - 1)*r*(r - 2)/unit, (2*r - 2)/(r - 2) + r*p.deriv()(r - 1)/p(r - 1), fall, a/(1 - a) - l - 1 - a*(l + 3)/2*hyp2f1(l + 2, l + 4, 2*l + 3, a)/F


def response(l, u, r):
    """B_l from u at the radius r (in units of the mass) outside the body."""
    grow, a, fall, b = outside(l, r)
    y = u/np.sqrt(1 - 2/r) - (2*r - 2)/(r - 2)                              # r H'/H; the second term belongs to l = 1
    return grow*(a - y)/(fall*(y - b))


def slope_outside(l, B, r):
    grow, a, fall, b = outside(l, r)
    return np.sqrt(1 - 2/r)*((grow*a + B*fall*b)/(grow + B*fall) + (2*r - 2)/(r - 2))


def uniform_response(l, r):
    """B_l of the uniform star with the radius r, in closed form."""
    return response(l, uniform_slope(l, (1 - 3/r)/np.sqrt(1 - 2/r)), r)


def lowest_response(l):
    """The limit of the most compact uniform star, r = 9/4, where u = l + 2.  Every fluid star with p >= 0 whose density does not rise outwards has more."""
    return response(l, l + 2., 2.25)


def radius(l, B, top):
    """R_l: radius of the uniform star with the static response B."""
    def off(r):
        return np.log(uniform_response(l, r)/B)
    return top if off(top) < 1e-12 else brentq(off, 2.25*(1 + 1e-13), top, xtol=1e-14, rtol=1e-14)


def inside(star, count=300):
    """Along the star, from close to the centre to the surface, mass 1: s (0 at the surface), z, X, ln W, and u for every multipole."""
    p, rho, c2 = (float(v) for v in star.matter(np.array(star.centre)))
    a = 1e-3*star.radius
    bend = 4*np.pi*((2*rho + 3*p) + .4*(rho + p)/c2)*a*a                    # (ln W)' = 3 - bend there
    y = np.concatenate([[star.centre - 2*np.pi/3*(rho + 3*p)*a*a, 4*np.pi/3*rho*a**3, 0., 0.], ELL - 1 + bend*(ELL - 1)/(2*ELL + 3)])
    strength, out = (ELL - 1.)*(ELL + 2), []

    def geometry(r, y, law):
        p, rho = (np.asarray(v, float) for v in law(np.maximum(y[0], 0.))[:2])
        mu, P = y[1]/r, 4*np.pi*r*r*p
        z = np.sqrt(1 - 2*mu)
        return mu, P, 4*np.pi*r*r*rho, z, (mu + P)/z

    def rate(t, y, law):
        r = np.exp(t)
        mu, P, d, z, X = geometry(r, y, law)
        u = y[4:]
        return np.concatenate([[-X/z, r*d, 1/z, (z + X)/z], (strength - u*u - (3*(z - X) - 2*(3*mu - d)/X)*u)/z])
    ends = [a] + [m for m in star.marks if m > a] + [star.radius]
    for low, high in zip(ends[:-1], ends[1:]):
        law, t = star.law((low + high)/2), np.linspace(np.log(low), np.log(high), max(20, int(count*np.log(high/low)/np.log(star.radius/a))))
        v = solve_ivp(rate, (t[0], t[-1]), y, method="DOP853", rtol=1e-12, atol=1e-14, t_eval=t, args=(law,)).y
        y = v[:, -1]
        _, _, _, z, X = geometry(np.exp(t), v, law)
        out.append(np.vstack([v[2], z, X, 2*np.log(X) - v[3], v[4:]]))
    s, z, X, lnW, *u = np.hstack(out)
    end = np.log(star.radius/star.mass*np.sqrt(1 - 2*star.c))               # exp(Phi) r at the surface
    return s - s[-1], z, X, lnW + v[3, -1] - end, np.array(u)


def uniform_star(l, size, r, s):
    """The same for the uniform star with the radius size, with vacuum around it up to r, where s = 0; and s at its surface."""
    def depth(r):
        return 2*np.log(np.sqrt(r) + np.sqrt(r - 2))
    edge, zs = depth(size) - depth(r), np.sqrt(1 - 2/size)
    core = s < edge
    N = np.tanh(np.arctanh((1 - 3/size)/zs) + edge - np.minimum(s, edge))
    z = np.tanh(np.arctanh(zs) + edge - np.minimum(s, edge))
    X, lnW, u = z - N, np.empty_like(s), np.empty_like(s)
    lnW[core] = (2*np.log(X) - np.log((3*zs - z)/2) - np.log(size*np.sqrt(size*(1 - z*z)/2)))[core]
    u[core] = uniform_slope(l, N[core])
    q = 2*np.cosh((s[~core] + depth(r))/2 - np.log(2)/2)**2                  # radius in the vacuum
    z[~core] = np.sqrt(1 - 2/q)
    X[~core] = 1/(q*z[~core])
    lnW[~core] = 2*np.log(X[~core]) - np.log(q*z[~core])
    u[~core] = slope_outside(l, uniform_response(l, size), q)
    return z, X, lnW, u


def check(body):
    """B_l from the string equation; R_l; and how far each step of the proof is from failing, for every multipole: positive numbers are violations."""
    star = layered(*body[1:]) if body[0] == "layers" else find(MATTER[body[0]], body[1])
    s, z, X, lnW, u = inside(star)
    r = 1/star.c
    B = [response(l, v[-1], r) for l, v in zip(ELL, u)]
    sizes, steps = [radius(l, b, r) for l, b in zip(ELL, B)], []
    for l, size, v in zip(ELL, sizes, u):
        if size < r*(1 - 1e-9):
            z0, X0, lnW0, v0 = uniform_star(l, size, r, s)
            k = 1 + np.max(np.nonzero(X > X0 + 1e-9)[0], initial=-1)          # the first k points lie further in than the outermost one with X = X0
            steps.append([np.max(d, initial=-1.) for d in ((lnW - lnW0)[k:], (z + X - z0 - X0)[k:], (z - X - z0 + X0)[:k], v0 - v)])
    return dict(body=body, c=star.c, B=B, radii=sizes, steps=np.max(steps, 0) if steps else None)


def dips(count=60, seed=3):
    """Random stars of three to five incompressible layers whose density rises outwards somewhere, but is nowhere above the mean density inside: the proof covers them."""
    rng, out = np.random.default_rng(seed), []
    while len(out) < count:
        n = rng.integers(2, 5)
        jumps = np.where(rng.random(n) < .5, -rng.uniform(.05, .9, n), 10**rng.uniform(-1, 1, n))
        body = ("layers", float(rng.uniform(.05, 1.2)), tuple((float(h), float(j), np.inf) for h, j in zip(np.sort(rng.uniform(.02, .95, n)), jumps)))
        star = layered(*body[1:])
        h, m = star.profile(np.append(star.marks, star.radius))
        mean = 3*m[:-1]/(4*np.pi*np.array(star.marks)**3)
        around = np.array([float(law(np.array(x))[1]) for law, x in zip(star.laws[1:], h)])                             # density just outside each layer
        if jumps.min() < 0 and np.all(around <= mean):
            out.append(body)
    return out


def algebra():
    import sympy as sp
    r, l = sp.symbols("r l", positive=True)
    m, p, rho, Phi, f = (sp.Function(n)(r) for n in ("m", "p", "rho", "Phi", "f"))
    mu, P, d = m/r, 4*sp.pi*r**2*p, 4*sp.pi*r**2*rho
    z = sp.sqrt(1 - 2*mu)
    X, g = (mu + P)/z, 1/z**2
    known = {m.diff(r): 4*sp.pi*r**2*rho, p.diff(r): -(rho + p)*X/(r*z), Phi.diff(r): X/(r*z)}

    def D(e):
        return e.diff(r).subs(known)

    def field(H):                                                           # static even field, Hinderer (2008), any l
        by_density = (rho + p)*rho.diff(r)/known[p.diff(r)]
        return D(D(H)) + D(H)*(2/r + g*(2*m/r**2 + 4*sp.pi*r*(p - rho))) + H*(4*sp.pi*g*(5*rho + 9*p + by_density) - l*(l + 1)*g/r**2 - 4*known[Phi.diff(r)]**2)

    def dash(e):
        return r*z*D(e)
    one, W, delta = X/r*sp.exp(-Phi), X**2*sp.exp(-Phi)/r, 3*mu - d
    N, Y = z - X, z + X
    rest = {"l = 1 solved by the displaced star": field(one).subs(l, 1)/one,
            "(18)": field(f*one)/(one*g/r**2) - dash(W*dash(f))/W + (l - 1)*(l + 2)*f,
            "z'": dash(z) + 1 - z**2 - delta, "X'": dash(X) - 2*z*X + X**2 + delta, "(ln W)'": dash(sp.log(W)) - 3*N + 2*delta/X,
            "N'": dash(N) - N**2 + 1 - 2*delta, "Y'": dash(Y) - Y**2 + 1 + 2*X**2}
    for name, e in rest.items():
        print(f"{name}: rest", sp.simplify(sp.expand(sp.simplify(e))))


if __name__ == "__main__":
    if sys.argv[1:] == ["algebra"]:
        sys.exit(algebra())
    t0, d = time.time(), load("radii")
    known = d["stars"] + d["two_layers"] + d["random"][:100]
    more = dips()
    with ProcessPoolExecutor(WORKERS) as pool:
        rows = list(pool.map(check, [r["body"] for r in known] + more, chunksize=8))
        spectral = [r["B"] for r in known] + [B for _, B in pool.map(still, more, chunksize=4)]
    off = np.abs([np.array(a["B"][:3])/b - 1 for a, b in zip(rows, spectral)]).max(0)
    steps = np.max([a["steps"] for a in rows if a["steps"] is not None], 0)
    tested = [np.array(a["radii"])*a["c"] for a in rows if a["steps"] is not None]
    rise = min(np.diff(np.append(x, 1)).min() for x in tested)
    form = {c: [float(uniform_response(l, 1/c)/b - 1) for l, b in zip(ELL, next(r["B"] for r in known if r["body"] == ["uniform", c]))] for c in sorted(r["body"][1] for r in known if r["body"][0] == "uniform")}
    lowest = [float(lowest_response(l)) for l in ELL]
    print(f"{len(rows)} stars, {len(more)} of them with density rising outwards somewhere, B_2, B_3, B_4 from the string equation against the spectral code within", off)
    print(f"{len(tested)} stars that are not uniform, l = 2 to {ELL[-1]}: smallest R_(l+1) - R_l and R - R_{ELL[-1]}, over R: {rise:.2e}")
    print("steps of the proof, largest violation: ln(W/W0) outside s_X {:.1e}, Y - Y0 there {:.1e}, N - N0 inside {:.1e}, v - u everywhere {:.1e}".format(*steps))
    print("closed form of the uniform star against the spectral code:", form)
    print("lower limits of B_l:", dict(zip(ELL.tolist(), lowest)), "; l = 2 exactly", 1296/(5*(308 - 81*np.log(3))))
    save("order", dict(stars=len(rows), rising=len(more), not_uniform=len(tested), l=ELL, against_spectral=off, smallest_rise=rise, steps=dict(zip(("W", "Y", "N", "u"), steps)), uniform=form, lowest=lowest))
    print(f"{time.time() - t0:.0f} s")
