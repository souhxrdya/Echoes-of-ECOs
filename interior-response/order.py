"""The order R_2 <= R_3 <= ... of the effective radii in general relativity (derivation, section 12): the growth of R_l with the radius is a function G_l of three variables, and the order holds for every fluid
star if G_(l+1) >= G_l.  This is checked here on the whole domain, after a check of G_l itself against stars.  Also: one function q(s) gives the static responses of all multipoles (section 13).

    python order.py            after radii.py bodies

Units: the radius considered is r = 1; m is the mass inside, w = 4 pi p.  Comparison body: a uniform core of radius x with the mass m, and around it gas without density whose pressure at r = 1 is w.
y = r H'/H of the static field, taken on the side of zero density.  The domain: mu = m/r, share s of the pressure at which even a uniform inside would collapse, and x from the smallest possible core to 1."""
import time
from concurrent.futures import ProcessPoolExecutor
from math import factorial

import numpy as np
from scipy.integrate import DOP853, solve_ivp
from scipy.special import hyp2f1

from stars import WORKERS, load, save
from interior.matter import MATTER, find
from radii import L, layered, static_responses

TINY = 1e-30                                                                # step of the complex-step derivatives
TOP = 11                                                                    # highest multipole


def rhs(y, l, mu, P, d):
    """r y' at mu = m/r, P = 4 pi r^2 p, d = 4 pi r^2 rho, where the density does not change."""
    e = 1/(1 - 2*mu)
    return -y*y - y*(1 + e*(2*mu + P - d)) + l*(l + 1)*e - e*(5*d + 9*P) + 4*e*e*(mu + P)**2


def matter_term(y, m, w):
    """What the density 4 pi rho = 1 adds to r y' at r = 1, once y is taken on the side of zero density.  The squares of the density cancel."""
    e, k = 1/(1 - 2*m), 1/(m + w)
    return -k*(2*y + 1 + e*(2*m + w)) + e*(y - 5) - 3*k + k*k*w*(3 - e*(m + w))


def march(f, t, h, v, n):
    """n steps h of the eighth-order method of Dormand and Prince."""
    for i in range(n):
        k = []
        for a, c in zip(DOP853.A, DOP853.C):
            k.append(f(t + (i + c)*h, v + h*sum(p*q for p, q in zip(a, k) if p)))
        v = v + h*sum(b*q for b, q in zip(DOP853.B, k) if b)
    return v


def middle(c, q):
    """1 + 2p/(p + rho) at the centre of a uniform ball with m/a = c and 4 pi p a^2 = q at its edge; 3 means infinite pressure."""
    return (3*q + 3*c)/(q + 3*c)/np.sqrt(1 - 2*c)


def start(l, c, q):
    """y - l over r^2 close to the centre of matter with 4 pi rho = 3c and 4 pi p = q."""
    return (-l*(q - c) + 2*l*(l + 1)*c - 15*c - 9*q)/(2*l + 3)


def root(z):
    """Square root of numbers with an infinitesimal imaginary part."""
    a = np.sqrt(z.real)
    return a + .5j*z.imag/a if np.iscomplexobj(z) else a


def core(l, c, q, n):
    """y just outside a uniform ball.  The steps are equal in proper distance."""
    Q = middle(c, q)
    centre = 3*c*(Q - 1)/(3 - Q)
    r, k = .02/np.sqrt(1 + np.abs(centre.real)), np.sqrt(2*c.real)          # r = 1/(k cosh t)

    def f(t, y):
        square = 1/(k*np.cosh(t))**2
        mu = c*square
        z = root(1 - 2*mu)
        return -np.tanh(t)*rhs(y, l, mu, square*3*c*(Q*z - 1)/((3 - Q) + Q*2*mu/(1 + z)), 3*mu)
    first, last = np.arccosh(1/(k*r)), np.arccosh(1/k)
    return march(f, first, (last - first)/n, l + start(l, c, centre)*r*r, n) - 3*c/(c + q)


def fall(r, w, m):
    """r w' in gas without density."""
    return -w*(m/r + r*r*w)/(1 - 2*m/r)


def path(m, x, n):
    """Steps from x to 1 in proper distance: first value and step of t, and r = 2m cosh(t/2)^2."""
    m = m.real
    first, last = 2*np.arccosh(np.sqrt(x/(2*m))), 2*np.arccosh(np.sqrt(1/(2*m)))
    return first, (last - first)/n, lambda t: 2*m*np.cosh(t/2)**2


def inward(m, w, x, n):
    """Pressure in the gas at the radius x."""
    first, h, r = path(m, x, n)
    return march(lambda t, v: np.tanh(t/2)*fall(r(t), v, m), first + n*h, -h, w, n)


def comparison(l, m, w, x, n=60):
    """y at r = 1 of the comparison body, the integral of d(r y')/dy over the gas, and pressure and y at the core."""
    wa = inward(m, w, x, n)
    ya = core(l, m/x, wa*x*x, 2*n)
    first, h, radius = path(m, x, n)

    def f(t, v):
        r = radius(t)
        mu, P = m/r, r*r*v[0]
        return np.tanh(t/2)*np.array([fall(r, v[0], m), rhs(v[1], l, mu, P, 0.), -2*v[1] - 1 - (2*mu + P)/(1 - 2*mu)])
    _, y, total = march(f, first, h, np.array([wa, ya, 0*ya]), n)
    return y, total, wa, ya


def slopes(l, m, w, x, n=60):
    """y at r = 1, its derivatives by m, w and ln x, the last without the factor exp(integral), and the integral."""
    a, b = comparison(l, m + 1j*TINY, w + 0j, x, n), comparison(l, m + 0j, w + 1j*TINY, x, n)
    y, total, wa, ya = (v.real for v in a)
    by_q = b[3].imag/(x*x*b[2].imag)                                        # of y at the core, by q = 4 pi p a^2 and by c = m/a
    by_c = x*(a[3].imag - by_q*x*x*a[2].imag)/TINY
    c, q = m/x, wa*x*x
    return y, a[0].imag/TINY, b[0].imag/TINY, -c*by_c + (fall(x, wa, m) + 2*wa)*x*x*by_q - rhs(ya, l, c, q, 0.), total


def growth(l, m, w, x, n=60):
    """ln G_l, where d ln(R_l)/d ln r = G_l density/(mean density inside)."""
    y, by_m, by_w, by_x, total = slopes(l, m, w, x, n)
    return np.log(3*m*(matter_term(y, m, w) - by_m + (m + w)/(1 - 2*m)*by_w)/by_x) - total


def weak(l, x, ratio):
    """G_l for weak gravity and any ratio pressure/mean density; (19) for ratio = 0."""
    t, b, z = 2*l + 1, 3*ratio*x**3, 3/(1 + 3*ratio)
    T = t - 3 + t*b
    q = 3*x**t/T
    return (z*T*T*(1 - q*q + z*(1 + q)**2/t)/(3*t*x**t) - 3*b)/((t - 3)*(1 + b))


def reserve(m, w, x, n=60):
    """Positive if the pressure in the centre of the comparison body is finite."""
    with np.errstate(all="ignore"):
        inner = inward(m, w, x, n)
        v = 3 - middle(m/x, inner*x*x)
    return np.where(np.isfinite(v) & (inner >= 0) & (inner*x*x < 1e6), v, -1.)


def smallest(m, w, n=60):
    """The smallest core of a comparison body, the first zero of the reserve on the way in."""
    f = np.exp(np.linspace(0, 1, 160)[1:, None]*np.log(2.001*m)[None])
    fine = reserve(m[None] + 0*f, w[None] + 0*f, f, n) > 0
    k, j = np.argmin(fine, 0), np.arange(len(m))
    a, b = f[k, j], np.where(k > 0, f[np.maximum(k - 1, 0), j], 1.)
    for _ in range(60):
        c = np.sqrt(a*b)
        good = reserve(m, w, c, n) > 0
        a, b = np.where(good, a, c), np.where(good, c, b)
    return b


def domain():
    """mu, s and w on a grid."""
    mus = np.concatenate([10**np.linspace(-5, -2, 4), np.linspace(.03, .42, 11), [.43, .44, .444]])
    shares = np.concatenate([[0., .02], np.linspace(.08, .92, 8), [.96, .98, .99, .997, .999, .9999]])
    mu, s = (v.ravel() for v in np.meshgrid(mus, shares, indexing="ij"))
    q = 1 + s*(3*np.sqrt(1 - 2*mu) - 1)
    return mu, s, 3*mu*(q - 1)/(3 - q)


def scan(args):
    """The sizes x; ln G_l on the grid; at the smallest cores the growth of the reserve per ln r at the mean density, over ln(1/x); and the computed ln G_l at x = 1.
    The last is zero, since a uniform body stays uniform; its error of the steps is taken off everywhere, which matters close to x = 1."""
    l, mu, w, n = args
    least = smallest(mu, w, n)
    x = least[:, None]**(1 - np.concatenate([[1e-4, 1e-3, .01, .03], np.linspace(.08, .92, 13), [.96, .99, .999]]))
    zero = growth(l, mu, w, 1 + 0*mu, n)
    g = growth(l, mu[:, None] + 0*x, w[:, None] + 0*x, x, n) - zero[:, None]
    a = least**(1 - 1e-5)

    def left(m, w):
        return 3 - middle(m/a, inward(m, w, a, n)*a*a)
    by_m, by_w = left(mu + 1j*TINY, w + 0j).imag/TINY, left(mu + 0j, w + 1j*TINY).imag/TINY
    c, q = mu/a, inward(mu, w, a, n)*a*a
    by_a = -c*middle(c + 1j*TINY, q + 0j).imag/TINY + (fall(a, q/a**2, mu)*a*a + 2*q)*middle(c + 0j, q + 1j*TINY).imag/TINY   # of the value in the centre per ln x
    rate = 3*mu*(by_m - (mu + w)/(1 - 2*mu)*by_w) - np.exp(growth(l, mu, w, a, n) - zero)*by_a
    return x, g, rate/-np.log(a), np.abs(zero).max()


def common(mu, P, d, c2):
    """q in psi'' = ((l + 1/2)^2 + q) psi, the same for all l, and half of phi.  psi: static field times exp(integral of phi/2), prime: d/ds with ds = dr/(r sqrt(1 - 2 mu)); c2: squared sound speed."""
    z, e = np.sqrt(1 - 2*mu), 1/(1 - 2*mu)
    phi = (1 - mu + P)/z
    by_mu, by_P = d - mu, 2*P - (d + P)*e*(mu + P)                          # changes per ln r
    return -5*d - 9*P - (d + P)/c2 + 4*e*(mu + P)**2 + phi*phi/4 - .25 + (z*(by_P - by_mu) + phi*by_mu)/(2*z), phi/2


def along(star, l, r):
    """At the radii r of a star: y on the side of zero density, mass, pressure, and psi'/psi from the function common to all multipoles (for matter without density jumps)."""
    p, rho, _ = star.matter(np.array(star.centre))
    a = 2e-3*r[0]
    c, q = 4*np.pi/3*rho, 4*np.pi*p
    state = [star.centre - (c + q)*a*a/2, c*a**3, l + start(l, c, q)*a*a - 3*c/(c + q), l + .5]

    def slope(t, v, law):
        r, (h, m, y, k) = np.exp(t), v
        p, rho, c2 = (float(u) for u in law(np.array(max(h, 0.))))
        m, w, d = m/r, 4*np.pi*r*r*p, 4*np.pi*r*r*rho
        return [-(m + w)/(1 - 2*m), 4*np.pi*r**3*rho, rhs(y, l, m, w, 0.) + d*matter_term(y, m, w), ((l + .5)**2 + common(m, w, d, c2)[0] - k*k)/np.sqrt(1 - 2*m) if c2 > 0 else 0.]
    out, t = [], np.log(a)
    for e in np.log(r):
        for s in [x for x in np.log(star.marks) if t < x < e - 1e-13] + [e]:
            state, t = solve_ivp(slope, (t, s), state, method="DOP853", rtol=1e-12, atol=1e-13, args=(star.law(np.exp((t + s)/2)),)).y[:, -1], s
        p = 0. if abs(e - np.log(star.radius)) < 1e-12 else float(star.law(np.exp(e))(np.array(max(state[0], 0.)))[0])
        out.append((state[2], state[1], p, state[3]))
    return np.array(out).T


def sizes(l, y, mu, w):
    """x = R_l/r from y at r: bisection, then Newton."""
    a, b = smallest(mu, w)*(1 + 1e-9), 1 + 0*mu
    for _ in range(14):
        c = (a + b)/2
        above = comparison(l, mu, w, c, 30)[0] > y                          # y falls as the core grows
        a, b = np.where(above, c, a), np.where(above, b, c)
    x = (a + b)/2
    for _ in range(4):
        now, _, _, by_x, total = slopes(l, mu, w, x)
        x = x - (now - y)*x/(by_x*np.exp(total))
    return x


def against(name):
    """R_l(r) inside a star: its growth from neighbouring radii and from G_l; and at the surface, for comparison with radii.json."""
    star = layered(*name[1:]) if name[0] == "layers" else find(MATTER[name[0]], name[1])
    step, shares, out = 1e-4, np.array([.2, .4, .6, .75, .9, .98]), []
    r = np.sort(np.concatenate([shares*star.radius*np.exp(k*step) for k in (-1, 0, 1)] + [[star.radius]]))
    k = 3*np.arange(len(shares)) + 1
    rho = np.array([float(star.law(v)(np.array(u))[1]) for v, u in zip(r[k], star.profile(r[k])[0])])
    for l in L:
        y, m, p, k0 = along(star, l, r)
        mu, w = m/r, 4*np.pi*r*r*p
        x = sizes(l, y, mu, w)
        found = np.log(x[k+1]*r[k+1]/(x[k-1]*r[k-1]))/np.log(r[k+1]/r[k-1])
        D = 4*np.pi*r[k]**3*rho/(3*m[k])
        out.append(dict(l=l, x=x[k], D=D, growth=found, formula=D*np.exp(growth(l, mu[k], w[k], x[k])), surface=x[-1],
                        common=k0[-1]/(np.sqrt(1 - 2*mu[-1])*y[-1] + common(mu[-1], 0., 0., 1.)[1]) - 1))
    return dict(body=name, c=star.c, r=shares, rows=out)


def least_response(l, c=4/9*(1 - 1e-13)):
    """B_l of the most compact uniform star; no fluid star with p >= 0 whose density does not rise outwards has less."""
    r = 1/c
    y = float(core(l, np.array([c]), np.array([0.]), 1000)[0])

    def outer(r):                                                           # static fields outside: r^l and r^(-l-1) for large r
        poly = np.polynomial.legendre.Legendre.basis(l).deriv(2)(r - 1)*r*(r - 2)
        return poly/(factorial(2*l)/2**l/factorial(l)/factorial(l - 2)), (1 - 2/r)*r**(-l - 1.)*hyp2f1(l + 1, l + 3, 2*l + 2, 2/r)
    h = 1e-3
    (f, g), slopes = outer(r), [r*(8*(p - q) - (u - v))/(12*h) for p, q, u, v in zip(outer(r + h), outer(r - h), outer(r + 2*h), outer(r - 2*h))]
    return -(l + 1)*(l + 2)/(l*(l - 1))*(y*f - slopes[0])/(y*g - slopes[1])


if __name__ == "__main__":
    t0 = time.time()
    names = (("SLy", .1766), ("n=1", .2), ("BPAL12", .17), ("layers", .8, ((.3, 2., np.inf),)), ("layers", 1.2, ((.1, 20., np.inf), (.5, .3, 1.))))
    mu, share, w = domain()
    jobs = [(l, n) for n in (120, 60) for l in range(2, TOP + 1) if n == 60 or l < 4]
    with ProcessPoolExecutor(WORKERS) as pool:
        stars = pool.map(against, names)
        rows = dict(zip(jobs, pool.map(scan, [(l, mu, w, n) for l, n in jobs])))
        stars = list(stars)
    known = {tuple(r["body"]): [x*r["c"] for x in r["radii"]] for r in load("radii")["stars"]}
    for a in stars:
        off = max(np.abs(v["growth"]/v["formula"] - 1)[:-1].max() for v in a["rows"])
        rise = min((q["x"]/p["x"] - 1)[p["x"] < 1 - 1e-9].min() for p, q in zip(a["rows"], a["rows"][1:]))
        a["against_radii"] = [v["surface"]/k - 1 for v, k in zip(a["rows"], known[a["body"]])] if a["body"] in known else None
        print(a["body"], f"C {a['c']:.4f}: growth against G_l up to 0.9 R within {off:.1e}; smallest R_(l+1)/R_l - 1 inside {rise:.4f}; surface against radii.json", a["against_radii"],
              "" if a["body"][0] == "layers" else f"; fields from the common function within {max(abs(v['common']) for v in a['rows']):.1e}")

    def exponent(l, n=60):
        return (rows[l + 1, n][1] - rows[l, n][1])/-np.log(rows[l, n][0])
    table = []
    for l in range(2, TOP):
        e, (x, _, edge, zero) = exponent(l), rows[l, 60]
        i, j = np.unravel_index(np.argmin(e), e.shape)
        table.append(dict(l=l, points=e.size, bad=int(np.sum(~np.isfinite(e))), smallest=e.min(), at=[mu[i], share[i], x[i, j]], edge=edge.min(), at_one=zero))
        print(f"l = {l}: ln(G_{l+1}/G_{l})/ln(1/x) >= {e.min():.4f} at {e.size} points ({table[-1]['bad']} without value), smallest at mu {mu[i]:.3g}, share {share[i]:.4g}, x {x[i, j]:.4f};"
              f" reserve at the smallest core grows by at least {edge.min():.4g} ln(1/x); ln G_l at x = 1 within {zero:.1e}")
    change = np.abs(exponent(2)/exponent(2, 120) - 1)
    finer, edges = [change.max(), np.quantile(change, .99)], max(np.abs(rows[l, 60][2]/rows[l, 120][2] - 1).max() for l in (2, 3))
    lx, lb = np.meshgrid(-np.exp(np.linspace(-9, 2.5, 1500)), np.linspace(-7, 32, 1500))
    limit = [float(np.min(np.log(weak(l + 1, np.exp(lx), np.exp(lb))/weak(l, np.exp(lx), np.exp(lb)))/-lx)) for l in range(2, TOP)]
    small = np.array([.3, .6, .9])
    check = max(float(np.abs(np.exp(growth(l, 1e-7 + 0*small, 3e-7*q + 0*small, small))/weak(l, small, q) - 1).max()) for l in (2, 3) for q in (0., 1., 30.))
    test = [least_response(l, .3)/b - 1 for l, b in zip(L, static_responses(find(MATTER["uniform"], .3)))]
    lowest = [least_response(l) for l in L]
    print(f"half the step changes the exponents for l = 2 by at most {finer[0]:.1e} of their value (next to collapse), 99 per cent of them by less than {finer[1]:.1e}, and the growth at the smallest core by {edges:.1e}")
    print("weak gravity: exponents at least", np.round(limit, 4), f"closed form against integration {check:.1e}")
    print("static responses B_2, B_3, B_4 of the most compact uniform star", lowest, "; the same way at C = 0.3 against stars", test)
    save("order", dict(stars=stars, table=table, finer=finer, finer_edge=edges, weak=limit, weak_check=check, least=lowest, least_check=test))
    print(f"{time.time() - t0:.0f} s")
