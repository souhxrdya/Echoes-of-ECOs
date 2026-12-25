"""Static and slow tides of objects whose surface lies near the horizon.  Usage: python tides.py depth | friction | range | switch | budget | thermal"""
import store
import sys

import numba as nb
import numpy as np
from circular import Pair, place, tortoise
from encounter.objects import transfer
from encounter.radial import Waves
from field import grid, radius
from surfaces import centre, gravastar, mirror, static_response, thermal, tide, wormhole

HEAT = 16/15                                                                # k(w) = HEAT i w for the hole, l = 2:  dE/dt = (16/45) (dE_ij/dt)^2


def turning(l, polar=False):
    """x* of the static field:  D -> (2 l + 1) (x* - x)/U(2)  at the horizon.  The polar solution is (1 + c d/dx) times the axial one there, c = 12/((l - 1) l (l + 1) (l + 2))."""
    eps = 1e-13
    u, _, d, _ = tide(l, eps)
    return d*u/(2*l + 1) + place(eps) - (12/((l - 1)*l*(l + 1)*(l + 2)) if polar else 0)


def shelled(name, l, eps, rest, ignored=False):
    """Static response of a gravastar ("GS") or a wormhole ("WH") whose shell is a perfect fluid: every element keeps its angular momentum (rest = 0) or is at rest (rest = 1).

    From the junction conditions for h0 = f d(r psi)/dr, the metric function h_(t phi):  [dh0/dr] = 4 h0/r at a throat and 0 at the shell of a gravastar, or  [dh0/dr] = [f'] h0/f.
    ignored: dh0/dr continuous at the throat, as if the tide did not act on the shell.  Opposite tides on the two sides of a throat have h0 = 0 there in all cases."""
    u, du, d, dd = tide(l, eps)
    r, f = 2*(1 + eps), eps/(1 + eps)
    (a, da), (b, db) = [(f*q + r*s, (l*(l + 1)/r - 4/r**2)*q + 2*s) for q, s in ((u, du), (d, dd))]
    if name == "WH":
        k = 0. if ignored else 2/(r*r*f) if rest else 2/r
        return -(a/b + (da - k*a)/(db - k*b))/2
    q = static_response(("GS", eps), l)
    q = (du + q*dd)/(u + q*d)                                               # psi_x/psi of de Sitter space at the shell, where f' = -4/r^2 inside and 2/r^2 outside
    k = (2*q + l*(l + 1)/r - 4/r**2)/(f + r*q) + rest*6/(r*r*f)
    return -(da - k*a)/(db - k*b)


def depth():
    """Static response of a mirror, a gravastar and a wormhole against  k = -(16/15)/L,  L = l + x*: l is half the delay with which slow waves return, K = -exp(2 i w l)."""
    rows = []
    for l in (2, 3, 4):
        x, u = turning(l), tide(l, 1e-15)[0]
        h = sum(1/j for j in range(1, l + 1))
        for eps in (1e-3, 1e-6, 1e-10, 1e-20, 1e-44, 1e-88):
            for name, delay in (("hard", -place(eps)), ("GS", -centre(eps) - np.sqrt(4*(1 + eps)**3)*h), ("WH", -2*place(eps) + x)):
                b = static_response((name, eps), l)
                law = -u*u/(2*l + 1)/(delay + x)
                rows.append({"object": {"hard": "mirror", "GS": "gravastar", "WH": "wormhole"}[name], "l": l, "eps": eps, "B": b, "delay/2": delay, "law/B - 1": law/b - 1})
    logs = np.log(np.array([1e-3, 1e-6, 1e-10, 1e-20, 1e-44, 1e-88]))
    published = {"mirror": 32/(5*(25 + 12*logs)), "gravastar": 32/(5*(43 - 12*np.log(2) + 18*logs)), "wormhole, static matching": 16/(5*(31 + 12*logs)), "wormhole, slow-motion limit": 16/(5*(25 + 12*logs))}
    ours = {n: [r["B"]/12 for r in rows if r["l"] == 2 and r["object"] == n.split(",")[0]] for n in published}
    out = {"x*": {str(l): turning(l) for l in (2, 3, 4)}, "l = 2, published k over the exact one - 1": {n: published[n]/np.array(ours[n]) - 1 for n in published}, "rows": rows}
    out["shells"] = shells = []
    for l, wall, hole in ((2, 25/12, 31/12), (3, 197/60, 209/60)):
        for eps in (1e-3, 1e-6, 1e-10, 1e-20):
            b, g, w = (static_response((n, eps), l) for n in ("hard", "GS", "WH"))
            shells.append({"l": l, "eps": eps, "wormhole over wall": w/b, "shell keeps its angular momentum": shelled("WH", l, eps, 0)/b, "shell at rest": shelled("WH", l, eps, 1)/b,
                           "shell ignored": shelled("WH", l, eps, 0, True)/b, "published": (wall + np.log(eps))/(hole + np.log(eps))/2,
                           "gravastar over its usual value: shell keeps its angular momentum": shelled("GS", l, eps, 0)/g, "gravastar, shell at rest": shelled("GS", l, eps, 1)/g})
    out["polar"] = polar = []                                               # the same depth with x* of the polar field against the published values, for the factor of k_l that the axial tide has
    for l, factor, wall, star in ((2, 16/15, (8/5, 7, 3), (16/5, 23 - 6*np.log(2), 9)), (3, 16/105, (8/35, 10, 3), (16/35, 31 - 6*np.log(2), 9))):
        for eps in (1e-10, 1e-20):
            h = sum(1/j for j in range(1, l + 1))
            for name, delay, (a, b, c) in (("mirror", -place(eps), wall), ("gravastar", -centre(eps) - np.sqrt(4*(1 + eps)**3)*h, star)):
                k = -factor/(delay + turning(l, True))
                polar.append({"object": name, "l": l, "eps": eps, "k": k, "published over k - 1": a/(b + c*np.log(eps))/k - 1})
    store.save("tides_depth", out)
    for r in polar:
        print(r)
    for r in shells:
        print(r)
    print(out["x*"], [-13/6])
    for n, v in out["l = 2, published k over the exact one - 1"].items():
        print(n, v)
    for r in rows:
        print(r)


def _ingoing(l, w, eps):
    """inn and its x derivative at r = 2 (1 + eps), whole potential."""
    lam, s, c, y = l*(l + 1), -1j*w, [1. + 0j], 2*eps
    for n in range(1, 30):
        a = ((n - 1)*(n - 2)*4 + (n - 1)*(2 + 24*s) - 2*lam + 6)*c[n-1]
        if n > 1:
            a += ((n - 2)*(n - 3) + 12*s*(n - 2) - lam)*c[n-2]
        if n > 2:
            a += 2*s*(n - 3)*c[n-3]
        c.append(-a/(4*n*(n - 1) + n*(4 + 16*s)))
    f, turn = eps/(1 + eps), np.exp(-1j*w*place(eps))
    value = sum(k*y**n for n, k in enumerate(c))
    return turn*value, turn*(-1j*w*value + f*sum(n*k*y**(n - 1) for n, k in enumerate(c) if n))


def _desitter(l, w, eps):
    """The regular axial wave of de Sitter space, exact, at the shell r = 2 (1 + eps) with f continuous: psi_l = (l/a coth(y/a) - d/dy) psi_(l-1), psi_0 = sin(w y)/w."""
    a, q = np.sqrt(4*(1 + eps)**3), 1/np.sqrt(1 + eps)
    y = a/2*np.log((1 + q)**2*(1 + eps)/eps)
    u, du = np.sin(w*y)/w, np.cos(w*y)
    for j in range(1, l + 1):
        u, du = j/q/a*u - du, -j*eps/a**2*u + j/q/a*du - ((j - 1)*j*eps/a**2 - w*w)*u
    return u, du


def rubbed(name, eps, loss, w, l=2):
    """K and the Love number at the frequency w of a gravastar or a wormhole whose shell is a fluid with the viscosity eta = loss/(16 pi).

    H = r psi_x + f psi (that is h0) is continuous at the shell,  r [psi] = Z H,  Z = C/(1 - i w C/loss),  C = 16 pi (sigma + p) r^2/((l - 1)(l + 2) sqrt(f)); without viscosity Z = 0."""
    r, f = 2*(1 + eps), eps/(1 + eps)
    c = (6 if name == "GS" else 4*(3 - r))/f/((l - 1)*(l + 2))
    z = c/(1 - 1j*w*c/loss) if loss else 0.
    i, di = _ingoing(l, w, eps)
    back = lambda q: -(di - q*i)/(np.conj(di) - q*np.conj(i))               # noqa: E731    K from psi_x/psi just outside
    rho = Pair(l, w).barrier()[0]
    if name == "GS":
        u, du = _desitter(l, w, eps)
        h = r*du + f*u
        o = u + z*h/r
        k = back((h - f*o)/r/o)
    else:                                                                   # equal and opposite tides on the two sides, combined so that nothing comes from the other world
        even, odd = back((2*r/z - f)/r) if loss else -i/np.conj(i), back(-f/r)
        s, d = (even + odd)/2, (even - odd)/2
        k = s + rho*d*d/(1 - rho*s)
    return k, HEAT*1j*w*(1 + rho*k)/(1 - rho*k)


def friction():
    """The slow tide with friction in the shell against  k = (16/15) i w/(R - i w L),  R = 16 pi eta."""
    rows, x = [], turning(2)
    for name, eps in (("GS", 1e-8), ("WH", 1e-8), ("GS", 1e-4), ("WH", 1e-4)):
        depth_ = (-centre(eps) - 3*np.sqrt((1 + eps)**3) if name == "GS" else -2*place(eps) + x) + x
        for loss in (0., .001, .01, .1, 1.):
            for y in np.geomspace(1e-4, .3, 12):
                w = y/depth_
                k, love = rubbed(name, eps, loss, w)
                rows.append({"object": {"GS": "gravastar", "WH": "wormhole"}[name], "eps": eps, "R": loss, "L": depth_, "w L": y, "w": w, "|K|": abs(k), "k": love, "law": HEAT*1j*w/(loss - 1j*w*depth_),
                             "k over static k without friction": -love*depth_/HEAT, "heating over that of the hole": love.imag/(HEAT*w)})
    rest = [{"object": n, "eps": e, "k at w = 1e-6 eps": rubbed(n, e, 1., 1e-6*e)[1].real, "static k, shell at rest": shelled(n, 2, e, 1)/12, "static k, no friction": static_response((n, e))/12}
            for n in ("GS", "WH") for e in (1e-3, 1e-4)]
    store.save("tides_friction", {"rows": rows, "strictly static": rest})
    for name in ("gravastar", "wormhole"):
        for loss in (0., .001, .01, .1, 1.):
            r = [q for q in rows if q["object"] == name and q["R"] == loss and q["eps"] == 1e-8]
            print(name, loss, "|K|", round(r[0]["|K|"], 5), "expected", round((1 - loss)/(1 + loss), 5), "| off the law by at most, w L < .03, < .15:",
                  [f"{max(abs(q['k']/q['law'] - 1) for q in r if q['w L'] < top):.1e}" for top in (.03, .15)], "| heating at the smallest frequency:", round(r[0]["heating over that of the hole"], 3))
    for r in rest:
        print(r)


def slow():
    """The Love number as a function of frequency."""
    rows = []
    for name, eps, k in (("mirror", 1e-9, mirror(place(1e-9))), ("gravastar", 1e-4, gravastar(1e-4)), ("wormhole", 1e-5, wormhole(1e-5))):
        b = static_response(({"mirror": "hard", "gravastar": "GS", "wormhole": "WH"}[name], eps))
        long = 64/5/-b
        for y in (.02, .1, .3, .5, .8, 1.2, 1.5, 1.8, 2.5, 3.5):
            w = y/long
            p = Pair(2, w)
            rho = p.barrier()[0]
            wall = Waves(2, w, inside=2.01)
            kind = {"mirror": ("WALL", place(eps), None), "gravastar": ("GS", 1/(2*(1 + eps))), "wormhole": ("WH", 2*(1 + eps))}[name]
            c = transfer(kind, wall)
            exact = c*wall.a_in/(1 - np.conj(wall.a_out)*c)                 # K from the older solver, with the whole potential
            for_ = [HEAT*1j*w*(1 + rho*q)/(1 - rho*q) for q in (exact, complex(k(w)))]
            rows.append({"object": name, "eps": eps, "w L": y, "k static": b/12, "k": for_[0], "k from the surface law": for_[1], "-(16/15) w cot(w L)": -HEAT*w/np.tan(y)})
            print(name, y, for_[0], for_[1].real, rows[-1]["-(16/15) w cot(w L)"], b/12)
    store.save("tides_range", rows)


@nb.njit(cache=True)
def _switch(c, left, h, steps, every, js, jo, t0, rise):
    a, b, d = np.zeros(len(c)), np.zeros(len(c)), np.zeros(len(c))
    out = np.zeros((steps//every, len(jo) + 1))
    for i in range(steps):
        d[1:-1] = c[1:-1]*(b[2:] + b[:-2]) - a[1:-1]
        d[-1] = b[-2]
        d[0] = b[1] if left == 0 else 0.
        y = (i*h - t0)/rise
        d[js] += h*(1 + np.tanh(y))/2*c[js]
        if i % every == 0 and i//every < len(out):
            out[i//every, 0] = i*h
            for k in range(len(jo)):
                out[i//every, k+1] = b[jo[k]]
        a, b, d = b, d, a
    return out


def switch():
    """A body at rest at r = 30 appears within about 200 M, around the hole and around a mirror at x = -400: the answer of the mirror is a train of pulses, one per round trip, whose average is the
    static response.  Response in units of the applied field, the hole's own answer subtracted."""
    h, far, x_w, rise = .25, 5000., -400., 60.
    fields = []
    for kind in (("BH",), ("hard", x_w)):
        x0, c, left = grid(kind, 2, h, far)
        js, jo = int(round((tortoise(30.) - x0)/h)), int(round((tortoise(6.) - x0)/h))
        fields.append(_switch(c, left, h, int(9400/h), 8, js, np.array([jo]), 800., rise))
        spot = float(radius(np.array([x0 + jo*h]))[0][0])
    t, gap, hole = fields[0][:, 0], fields[1][:, 1] - fields[0][:, 1], fields[0][:, 1]
    u, _, d, _ = tide(2, spot/2 - 1)
    k = gap/d/(hole[-1]/u)/12
    b = static_response(("hard", np.exp((x_w - 2)/2)))
    long = 64/5/-b
    peaks = np.array([t[i] for i in range(1, len(t) - 1) if -k[i] > .3*np.abs(k).max() and k[i] <= k[i-1] and k[i] < k[i+1]])
    n = len(peaks) - 1
    whole = (t > peaks[0] - long) & (t < peaks[0] - long + 2*long*n)
    first = t < peaks[0] + long
    out = {"observed at r": spot, "static k": b/12, "average over whole periods": np.trapz(k[whole], t[whole])/(2*long*n), "times between pulses": np.diff(peaks), "2 L": 2*long,
           "area of the first pulse": np.trapz(k[first], t[first]), "area expected, -32/15": -2*HEAT, "columns": ["time", "k"],
           "rows": [[float(f"{a:.6g}"), float(f"{q:.4g}")] for a, q in zip(t[::4], k[::4])]}
    store.save("tides_switch", out)
    print({n: v for n, v in out.items() if n != "rows"})


def budget():
    """Static depth = delay + stored + lost, for random chains of masses, springs and dampers behind a delay:  l = d + sum 1/z + (1/pi) int ln(1/|K|) dw/w^2,  z zeros of K in the right half plane."""
    rng = np.random.default_rng(7)
    rows = []
    for _ in range(300):
        d, links = rng.uniform(0, 5), rng.integers(1, 5)
        num, den = np.poly1d([1.]), np.poly1d([0.])                         # force/displacement of the innermost end: held fast
        for _ in range(links):
            stiff, mass, drag = 10**rng.uniform(-1, 1), 10**rng.uniform(-1, 1), 10**rng.uniform(-2, .5)*(rng.uniform() < .7)
            num, den = num*stiff, num + den*stiff                           # a spring in series, then a mass with friction
            num = num + den*np.poly1d([mass, drag, 0.])
        s = np.poly1d([1., 0.])
        top, bottom = s*den - num, s*den + num                              # K = (s - Y)/(s + Y) = -(1 - 2 l s + ...)
        zeros = top.r[top.r.real > 1e-12]
        depth = np.real(den(0)/num(0))
        stored = np.sum(1/zeros).real
        x, u = np.polynomial.legendre.leggauss(400)
        y = np.linspace(-14, 14, 57)                                        # w = exp(y)
        nodes = np.exp(((y[1:] + y[:-1])/2)[:, None] + (y[1] - y[0])/2*x[:, None].T).ravel()
        weight = np.tile(u*(y[1] - y[0])/2, len(y) - 1)
        lost = np.sum(weight*np.log(np.abs(bottom(1j*nodes)/top(1j*nodes)))/nodes)/np.pi
        rows.append((d + depth, d, stored, lost))
    rows = np.array(rows)
    gap = np.abs(rows[:, 0] - rows[:, 1:].sum(1))/rows[:, 0]
    mostly = [int((rows[:, i] > .5*rows[:, 0]).sum()) for i in (1, 2, 3)]
    limits = [{"share of the energy returned": q*q, "band": band, "depth at least": np.log(1/q)/np.pi*(1/band[0] - 1/band[1]), "|k| at most": HEAT/(np.log(1/q)/np.pi*(1/band[0] - 1/band[1]) - 13/6)}
              for q in (.1, .01, .001) for band in ((.02, .14), (.01, .14), (.05, .14))]
    least = [{"k static": -k, "band": band, "returned amplitude at least": np.exp(-np.pi*(HEAT/k + 13/6)/(1/band[0] - 1/band[1]))} for k in (.05, .03, .02, .01) for band in ((.02, .14), (.05, .14), (.1, .4))]
    store.save("tides_budget", {"least echo of an object with a given static tide": least, "chains": len(rows), "largest error of the sum": gap.max(), "median error": np.median(gap), "mostly delay, stored, lost": mostly, "limits": limits})
    print(gap.max(), np.median(gap), mostly)
    for v in limits + least:
        print(v)


def thermally():
    """The phase of the thermal law against the smallest one that causality allows for |K| = exp(-4 pi w) up to a frequency w_c:  8 w ln(w_c/w)."""
    rows = []
    for size in (1e10, 1e20, 1e38):
        for w in (1e-4, .003, .03, .1, .37, 1., 3.):
            fine = np.geomspace(1e-7, w, 40000)
            phase = np.unwrap(np.angle(thermal(size)(fine)))[-1]
            rows.append({"E M": size, "w": w, "phase": phase, "w_c/(E M)": w*np.exp(phase/(8*w))/size, "delay": 8*(np.log(size*np.exp(-.5)/w) - 1)})
            print(rows[-1])
    store.save("tides_thermal", rows)


if __name__ == "__main__":
    {"range": slow, "thermal": thermally}.get(sys.argv[1], globals().get(sys.argv[1]))()
