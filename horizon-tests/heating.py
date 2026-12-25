"""What a surface instead of a horizon does to the loss of an orbiting body.  Usage: python heating.py balance | average | sweeps | stairs | passage"""
import store
import sys
from multiprocessing import Pool

import numba as nb
import numpy as np
from circular import Harmonic, Pair, place
from field import sweep
from lines import Lines, Orbits, follow
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from surfaces import gravastar, mirror, partial, thermal, wormhole

MODES = [(2, 1), (2, 2), (3, 2), (3, 3), (4, 3), (4, 4)]


# ------------------------------------------------------------------------------------------------------------------- exact loss of a circular orbit
def _balance(seed):
    rng = np.random.default_rng(seed)
    l, m = MODES[rng.integers(len(MODES))]
    h = Harmonic(rng.uniform(6.05, 14.), l, m)
    worst = turn = same = 0.
    for size in (1., rng.uniform(), rng.uniform(), 1 - 10**rng.uniform(-8, -1)):
        k = size*np.exp(2j*np.pi*rng.uniform())
        away, into = h.fluxes(k)
        worst = max(worst, abs(h.change(k) - (away + into - h.far - h.hole))/(h.hole*max(1., 2/abs(1 - h.rho*k))))
    same = abs(h.through*h.far/h.hole/abs(1 - np.conj(h.rho)*h.zeta)**2 - 1)
    turn = abs(np.angle(h.zeta/h.rho))
    return h.r, l, m, worst, same, turn


def balance():
    """Loss from the work on the body, 2 F_H Re[zeta K/(1 - rho K)], against the energy that arrives at infinity and in the object, for random orbits and random K, a perfect mirror among them."""
    with Pool(store.WORKERS) as pool:
        rows = np.array(pool.map(_balance, range(120)))
    store.save("heating_balance", {"cases": 4*len(rows), "largest difference over the change of the loss": rows[:, 3].max(), "largest error of T^2 F_inf/F_H = |1 - rho* zeta|^2": rows[:, 4].max(),
                                   "arg(zeta/rho) for l = m = 2, r > 6": rows[(rows[:, 1] == 2) & (rows[:, 2] == 2), 5].max()})
    print(rows[:, 3].max(), rows[:, 4].max(), rows[(rows[:, 1] == 2) & (rows[:, 2] == 2), 5].max())


# ------------------------------------------------------------------------------------------------------------------- the average over frequency
def spectrum():
    """rho(w) and the transmitted share for l = 2, axial waves."""
    w = np.concatenate([np.geomspace(2e-3, 0.02, 12, endpoint=False), np.linspace(0.02, 1.6, 200)])
    with Pool(store.WORKERS) as pool:
        rho, through = np.array([p.barrier() for p in pool.starmap(Pair, [(2, float(q)) for q in w], chunksize=8)]).T
    fine = np.concatenate([np.geomspace(2e-3, 0.02, 60, endpoint=False), np.arange(0.02, 1.6, 5e-4)])
    of = lambda y: CubicSpline(w, y)(fine)                                   # noqa: E731
    through = np.exp(of(np.log(through.real)))
    return fine, np.sqrt(1 - np.minimum(through, 1 - 1e-12))*np.exp(1j*of(np.unwrap(np.angle(rho)))), through


def mean(k, w, rho, through, centre, width):
    """Lorentzian average of Re W over all frequencies.  With g = q exp(i th), c = (1 + q)/(1 - q) and tan(th/2) = tan(v/2)/c every line becomes flat:  Re W dth = dv  where c is constant."""
    kw = k(w)
    phase = np.unwrap(np.angle(rho*kw))
    slope = np.polyfit(w[:6], phase[:6], 1)[0]
    turn = np.round((phase[0] - slope*w[0])/np.pi)*np.pi                    # phase at zero frequency: a multiple of 2 pi for a surface that rejects static fields, half-way for a soft one
    phase, start = phase - turn, turn % (2*np.pi)
    short = through/(1 + abs(rho)) + (1 - abs(kw))*abs(rho)                 # 1 - q without cancellation
    th, stiff = CubicSpline(np.r_[0., w], np.r_[0., phase]), CubicSpline(np.log(w), np.log((2 - short)/short))
    dense = np.linspace(0, w[-1], 20001)
    back = CubicSpline(th(dense), dense)
    weight = lambda x: width/np.pi*(1/((x - centre)**2 + width**2) + 1/((x + centre)**2 + width**2))      # noqa: E731
    x, u = np.polynomial.legendre.leggauss(200)
    total, end = 0., float(th(w[-1]))
    for n in range(int(end/2/np.pi) + 3):
        middle = 2*np.pi*n - start
        a, b = max(middle - np.pi, 0.), min(middle + np.pi, end)
        if b <= a:
            continue
        c = np.exp(stiff(np.log(np.clip(back(np.clip(middle, 0, end)), w[0], None))))
        va, vb = (2*np.arctan(c*np.tan(np.clip((z - middle)/2, -np.pi/2 + 1e-15, np.pi/2 - 1e-15))) for z in (a, b))
        v = (va + vb)/2 + (vb - va)/2*x
        y = np.clip(back(np.clip(middle + 2*np.arctan(np.tan(v/2)/c), 0, end)), 0, w[-1])
        q = np.exp(stiff(np.log(np.maximum(y, w[0]))))/c
        total += (vb - va)/2*np.sum(u*q*(1 + np.tan(v/2)**2)/(1 + (q*np.tan(v/2))**2)*weight(y)/th(y, 1))
    return total + 1 - (np.arctan((w[-1] - centre)/width) + np.arctan((w[-1] + centre)/width))/np.pi       # above the last frequency nothing is reflected


def average():
    """The Lorentzian average of Re W against its limit for everything that returns nothing before the time 2 d."""
    w, rho, through = spectrum()
    rows = []
    for name, k, d in (("mirror at -60", mirror(-60.), 60.), ("mirror at -200", mirror(-200.), 200.), ("soft surface at -60", lambda q: -mirror(-60.)(q), 60.),
                       ("half of the amplitude returned at -60", partial(-60., .5), 60.), ("gravastar, eps 1e-10", gravastar(1e-10), -place(1e-10)), ("quantum horizon, E M = 1e30", thermal(1e30), None)):
        for centre, width in ((.1, .005), (.1, .01), (.1, .02), (.1, .04), (.3, .02)):
            rows.append({"object": name, "w": centre, "width": width, "average": mean(k, w, rho, through, centre, width), "limit": None if d is None else 2*np.exp(-2*width*d)/(1 - np.exp(-2*width*d))})
            print(rows[-1])
    store.save("heating_average", rows)


# ------------------------------------------------------------------------------------------------------------------- passages in the time domain
KINDS = {"mirror": (("hard", -150.), mirror(-150.)), "soft surface": (("soft", -150.), lambda w: -mirror(-150.)(w)), "returns 0.9": (("absorbing", -150., -.9), partial(-150., -.9)),
         "returns 0.5": (("absorbing", -150., .5), partial(-150., .5)), "gravastar": (("GS", 1e-22), gravastar(1e-22)), "wormhole": (("WH", 1e-17), wormhole(1e-17))}


def _sweep(job):
    name, l, m, time, h = job
    kind, k = KINDS[name]
    o = Orbits(10., 6.1, [(l, m)])
    lines = Lines(o, 0, k, beyond=40 if "0.5" in name else 6)
    model, wave = follow(o, {0: lines}, time=time, step=10.), sweep(kind, l, m, 10., 6.1, time, h=h)
    hole, taken = wave[-1, 2], wave[-1, 3]
    gap = abs(np.interp(model[:, 0], wave[:, 0], wave[:, 3]) - model[:, 3]).max()
    return {"object": name, "l": l, "m": m, "grid": h, "lines passed": lines.w[lines.inside], "half-width of the last": lines.width[lines.inside][-1], "energy taken by the hole": hole,
            "by the object, field": taken/hole, "by the object, lines": model[-1, 3]/hole, "largest difference on the way": gap/hole}


def sweeps():
    """Energy that six objects take while the frequency grows steadily, solved in time without frequency-domain formulas, against the sum over lines; in units of what the hole takes."""
    jobs = [("wormhole", 2, 1, 2e5, .125), ("gravastar", 2, 1, 2e5, .125), ("mirror", 2, 1, 2e5, .125), ("mirror", 2, 2, 2e5, .125), ("mirror", 2, 2, 2e5, .25), ("soft surface", 2, 2, 2e5, .125),
            ("returns 0.9", 2, 2, 2e5, .125), ("returns 0.5", 2, 2, 2e5, .125)]
    with Pool(store.WORKERS) as pool:
        rows = pool.map(_sweep, jobs, chunksize=1)
    for r in rows:
        print(r)
    store.save("heating_sweeps", rows)


def _stairs(kind):
    return sweep(kind, 2, 2, 10., 6.1, 1e6, points=500)


def stairs():
    """A slow passage through many lines, for the figure: mirror and soft surface 300 M away in x."""
    with Pool(2) as pool:
        hard, soft = pool.map(_stairs, [("hard", -300.), ("soft", -300.)], chunksize=1)
    o = Orbits(10., 6.1, [(2, 2)])
    model = follow(o, {0: Lines(o, 0, mirror(-300.))}, time=1e6, step=20., points=500)
    store.save("heating_stairs", {"columns": ["frequency", "hole", "mirror", "soft surface", "mirror from the lines"],
                                  "rows": [[float(f"{v:.6g}") for v in (a[1], a[2], a[3], b[3], np.interp(a[0], model[:, 0], model[:, 3]))] for a, b in zip(hard, soft)]})
    print(hard[-1], soft[-1], model[-1])


# ------------------------------------------------------------------------------------------------------------------- one line, an orbit that feels its own loss
@nb.njit(cache=True)
def passage_run(mu, width, reach, step, longest):
    """b' = (i y - G) b + 1 ,  y' = 1 + (mu/pi) Re b: y detuning and G half-width in units of the root of the rate without the line.  Returns the advance of y over the unperturbed motion averaged
    over the last half of the way out, whether the line was passed, and the slowest motion."""
    y, t, late, weight, slow = -reach, 0., 0., 0., 1.
    b = 1j/(y + 1j*width)
    v = 1 + mu/np.pi*b.real
    while y < reach and t < longest:
        h = min(step, 5*step/max(abs(v), 1e-9))
        a = 1j*(y + v*h/2) - width
        e, rest = np.exp(a*h), -1/a
        mean = rest + (b - rest)*(e - 1)/(a*h)
        b = rest + (b - rest)*e
        v = 1 + mu/np.pi*mean.real
        y += v*h
        t += h
        slow = min(slow, v)
        if y > reach/2:
            late += (y - t + reach)*h
            weight += h
    return late/max(weight, 1e-300), y >= reach, slow


def threshold(width):
    """Smallest |mu| at which a line that gives energy to the orbit holds it."""
    caught = lambda mu: not passage_run(-mu, width, 40., .004, 4000.)[1]     # noqa: E731
    lo, hi = .5, max(4., 8*np.pi*width)
    grid = np.linspace(lo, hi, 200)
    first = next(i for i, g in enumerate(grid) if caught(g))
    lo, hi = grid[first-1], grid[first]
    while hi - lo > 1e-4:
        c = (lo + hi)/2
        lo, hi = (lo, c) if caught(c) else (c, hi)
    return hi


def passage():
    """Share of the energy F_H D/(rate) that one line takes when the orbit reacts, against mu = (F_H/F_inf) D/sqrt(rate) and the half-width; and the threshold for capture with reversed sign."""
    mu, widths = np.geomspace(.01, 1000., 26), (0., .1, 1., 10.)
    share = {}
    for g in widths:
        beyond = 0.
        if g:                                                               # what the tails of a broad line contribute outside the range, averaged like the advance
            part = lambda y: y*np.arctan(y/g) - g/2*np.log(1 + (y/g)**2)     # noqa: E731
            beyond = 1 - ((part(100.) - part(50.))/50 + np.arctan(100./g))/np.pi
        share[str(g)] = [passage_run(m, g, 100., .004, 1e9)[0]/m + beyond for m in mu]
    steady = {str(g): 1/np.sqrt(1 + mu/np.pi/g) for g in widths if g}
    w = np.array([0., .01, .03, .1, .2, .3, .5, .7, 1., 1.5, 2., 3.])
    catch = [threshold(g) for g in w]
    check = [abs(passage_run(m, 0., 100., .002, 1e9)[0]/m/share["0.0"][i] - 1) for i, m in enumerate(mu)]
    store.save("heating_passage", {"mu": mu, "share": share, "share if every line were in its steady state": steady, "largest change with half the step": max(check),
                                   "half-width": w, "|mu| above which the orbit is caught": catch, "the same in the steady state, pi x half-width": np.pi*w})
    for g in widths:
        print(g, np.round(share[str(g)][::5], 4), np.round(steady[str(g)][::5], 4) if g else "")
    print(np.round(mu[::5], 3), max(check))
    print(np.round(catch, 4), np.round(np.pi*w, 3))


if __name__ == "__main__":
    globals()[sys.argv[1]]()
