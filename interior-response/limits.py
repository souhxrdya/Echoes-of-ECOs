"""What a few numbers of the interior fix, what they leave open, and how large the error of a model is before the exact wave is known.  l = 2, polar waves.

    python limits.py forecast    models of gravastars with one level: error foreseen from the axial response against the true error
    python limits.py hidden      a weakly coupled level added to a star, all static and mode numbers kept: when it can be seen and when not
    python limits.py wall        stable objects with two or three static numbers of a gravastar in place of the loaded wall of close-encounter/, which has a growing mode
    python limits.py absorption  a partly reflecting surface against the hole: low frequency, average over the resonances
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, fsolve

from stars import WORKERS, save, static_response
from interior.waves import Encounter, Exterior, Grid, Level, OneLevel, lowest, mode, outside, through, window
from ladder import Body, RUNS, first_level, narrow, rational
from encounter.radial import Waves, potential, shift, superpotential, tortoise
from whirl import SPEEDS, STEPS
from encounters import critical

SOFT = [("GS", .40, .9), ("GS", .4273, .9), ("GS", .35, .7), ("GS", .30, .3), ("GS", .30, .9)]
NEAR = [0, 1, 2, 3]                                                         # 2, 1, 0.5 and 0.2 M above capture, for both speeds


def near_waves(grid):
    z = np.load(RUNS/"whirl.npz")["z"]
    pick = [s*len(STEPS) + k for s in range(len(SPEEDS)) for k in NEAR]
    return [(round(critical(SPEEDS[i//len(STEPS)]) + STEPS[i % len(STEPS)], 4), SPEEDS[i//len(STEPS)]) for i in pick], [Encounter(z[i], grid) for i in pick]


def table(e, grid):
    return np.column_stack([grid.finer(e[:, k]) for k in range(4)])


def slope(lam, r):
    d = 1e-4/r**2
    return float((np.real(lam(d)) - np.real(lam(-d)))/(2*d))


def forecast(obj):
    r = 1/obj[1]
    lam, axial = rational(obj), rational(obj, "axial")
    z = lowest(lam, 2, r, first_level(lam, r))
    grid = Grid([(z.real, -z.imag)])
    e, t = table(Exterior(r).f["polar"], grid), -grid.w**2
    orbits, waves = near_waves(grid)
    lam0, own = float(lam(0.).real), lam(t)
    n = slope(axial, r)
    models = {"static, mode": Level(lam0, z, r, 0.), "static, mode, slope of the axial response": Level(lam0, z, r, n)}
    try:
        models["static, mode, own slope"] = Level.with_slope(lam0, z, r, slope(lam, r))
    except IndexError:
        pass
    two = OneLevel(lam0, z.real, r, lambda s: axial(s) if np.ndim(s) else complex(axial(s)), 2, guess=-z.imag/z.real)
    models["static, frequency, axial response"] = two
    exact = through(own, e)
    size = [x.change({"polar": exact}) for x in waves]
    row = dict(object=obj, r=r, B=static_response(lam0, 2, r), mode=[z.real, -z.imag], axial_slope=n/r, slope=slope(lam, r)/r, gamma=two.gamma/-z.imag, orbits=orbits,
               size=[grid.energy(s)/grid.energy(x.psi) for s, x in zip(size, waves)], error={}, foreseen={})
    for k, m in models.items():
        b = through(m(t), e)
        row["error"][k] = [grid.energy(x.change({"polar": b}) - s)/grid.energy(s) for x, s in zip(waves, size)]
    # the same without the exact object: what the slope of the axial response adds to the first model
    a, b = (through(models[k](t), e) for k in ("static, mode", "static, mode, slope of the axial response"))
    row["foreseen"] = [grid.energy(x.change({"polar": b - a}))/grid.energy(x.change({"polar": a})) for x in waves]
    return row


def hidden(args):
    """A level at w_a with strength g_a added to a star; kappa, w_1 and g_1 of the star's own level are changed so that B and the complex mode stay."""
    name, c, w_a, share = args
    q = Body(name, c)
    lam, R = q.polar, q.R
    k = lam.fluid
    g, w = lam.g[k], lam.w[k]
    g_a = share*w_a**2/R

    def new(p, skip=()):
        return lambda t: lam(t, skip=(k,) + skip) + p[0] - p[2]/(p[1] + t) - g_a/(w_a**2 + t)
    target = outside(2, q.z, R)
    start = np.array([0., w*w, g])

    def miss(x):
        p = start + x*np.array([1/R, w*w, g])
        f = new(p)
        a = complex(f(-q.z**2)) - target
        return [float(f(0.) - q.lam0)*R, a.real*R, a.imag*R/(-q.z.imag/q.z.real)]
    found = fsolve(miss, [0., 0., 0.], xtol=1e-13)
    p = start + found*np.array([1/R, w*w, g])
    f = new(p)
    b0 = lowest(lambda t: complex(f(t)), 2, R, np.sqrt(p[1]))
    steep = g_a/abs(complex(lam(-w_a**2)) - outside(2, w_a, R))              # the mode lies this far below w_a^2 in w^2
    guess = np.sqrt(w_a**2 - steep) - 1j*steep*outside(2, w_a, R).imag/abs(complex(lam(-w_a**2)) - outside(2, w_a, R))/(2*w_a)
    m = mode(lambda t: complex(f(t)), 2, R, guess)
    others = [narrow(new(p, (j,)), lam.w[j], lam.g[j], 2, R) for j in lam.weak if lam.w[j] < .78 and lam.g[j] > 0]                 # the p modes move a little
    grid = Grid(q.lines() + [(m.real, -m.imag)] + others)
    e, t = table(Exterior(R).f["polar"], grid), -grid.w**2
    z = np.load(RUNS/"hole.npz")["z"][1]                                    # parabolic, 6.5 M
    wave = Encounter(z, grid)
    a, b = wave.change({"polar": through(lam(t), e)}), wave.change({"polar": through(f(t), e)})
    times = np.arange(-200., 6000.1, 3.)
    late = window(grid, b - a, a, times)
    at, h = Waves(2, m.real), wave.horizon[np.argmin(np.abs(grid.w - m.real))]
    line = 4*np.pi*-m.imag*abs(at.a_in)**2*m.real**2*np.sum(np.abs(h[::2])**2)
    return dict(matter=name, c=c, level=w_a, share=share, solved=bool(np.max(np.abs(miss(found))) < 1e-10), kept=dict(static=float(f(0.)*R - q.lam0*R), mode=abs(b0 - q.z)/abs(q.z)), mode=[m.real, -m.imag],
                positive=bool(p[2] > 0 and p[1] > 0), whole=grid.energy(b - a)/grid.energy(a), from_width=float(np.sqrt(line)/grid.energy(a)),
                window={str(s): float(late[np.argmin(np.abs(times - s))]) for s in (50, 100, 300, 1000, 3000, 6000)},
                at_level=float(np.max(np.abs(b - a)[:, -1])/np.max(np.abs(a[np.abs(grid.w - m.real) < .01][:, -1]))))


def static_field(B, r):
    """U + B D and its x derivative, polar, l = 2, for arrays r: from the axial solutions r^3 and 5 r^3 int_r^oo dr/(r^5 (r - 2)) by the superpotential."""
    r = np.asarray(r, float)
    f = 1 - 2/r
    i = -np.log(f)/32 - 1/(16*r) - 1/(16*r**2) - 1/(12*r**3) - 1/(8*r**4)
    u, du = r**3 + B*5*r**3*i, f*(3*r**2 + B*(15*r**2*i - 5/(r**2*(r - 2))))
    g, dg = superpotential(2, r)
    return (du + g*u)/shift(2), ((potential(2, r) + dg)*u + g*du)/shift(2)


def wall(obj):
    """Objects with the static response B < 0 and the norm N of a gravastar: the sphere, the loaded wall, and a surface with inertia half way between
    the sphere and the edge or where the third static number puts it."""
    r = 1/obj[1]
    lam = rational(obj)
    lam0 = float(lam(0.).real)
    B, s = static_response(lam0, 2, r), slope(lam, r)
    norm = s*static_field(B, r)[0]**2                                       # inside r
    g, w = np.polynomial.legendre.leggauss(60)

    def left(q):
        """Norm that remains inside the radius q < r (integral in ln(r - 2))."""
        a, b = np.log(q - 2), np.log(r - 2)
        e = np.exp((a + b)/2 + (b - a)/2*g)
        return norm - (b - a)/2*np.sum(w*static_field(B, 2 + e)[0]**2*(2 + e))
    zero = lambda q: float(static_field(B, q)[0])                           # noqa: E731
    r_b = brentq(zero, 2 + 1e-12, r, xtol=1e-14)
    x = lambda q: float(tortoise(q))                                        # noqa: E731
    grid = Grid([])
    orbits, waves = near_waves(grid)
    t = -grid.w**2
    exact = through(lam(t), table(Exterior(r).f["polar"], grid))
    size = [y.change({"polar": exact}) for y in waves]
    k = left(r_b)/float(static_field(B, r_b)[1])**2                         # Psi = - k t Psi_x at the sphere
    out = dict(object=obj, B=B, level=first_level(lam, r), edge=r, sphere=r_b, distance=x(r) - x(r_b), k=k, share_inside_sphere=left(r_b)/norm, models={}, surfaces={})
    e = table(Exterior(r_b).f["polar"], grid)
    tests = {"sphere": -e[:, 0]/e[:, 2], "loaded wall": -(e[:, 0] + k*t*e[:, 1])/(e[:, 2] + k*t*e[:, 3])}
    at = lambda part: 2 + (r_b - 2)**(1 - part)*(r - 2)**part               # noqa: E731   between the sphere and the edge, in ln(r - 2)

    def surface(q):
        """Stiffness and inertia of a surface at q with the static response and the norm."""
        y, dy = (float(v) for v in static_field(B, q))
        return dy/y, left(q)/y**2

    def bend(lam):
        """Half the second derivative with respect to t at t = 0: the third static number."""
        a, b, c = (lam(z) for z in (-3e-3, 0., 3e-3))
        return (a + c - 2*b)/(2*3e-3**2)

    def carried(q):
        """lambda at the edge of that surface."""
        kappa, m = surface(q)

        def lam(t):
            v = solve_ivp(lambda x, z: [z[1]/(1 - 2/x), (potential(2, x, "polar") + t)*z[0]/(1 - 2/x)], (q, r), [1., kappa + m*t], rtol=1e-12, atol=1e-14).y[:, -1]
            return v[1]/v[0]
        return lam
    third = bend(lambda z: float(np.real(lam(z))))
    part = brentq(lambda y: bend(carried(at(y)))/third - 1, .01, .99, xtol=1e-7)
    for name, y in (("surface half way", .5), ("surface from the third number", part)):
        q = at(y)
        kappa, m = surface(q)
        tests[name] = through(kappa + m*t, table(Exterior(q).f["polar"], grid))
        d, dd = (float(v) for v in np.subtract(static_field(1., q), static_field(0., q)))
        out["surfaces"][name] = dict(r=q, part=y, stiffness=kappa, inertia=m, stable=bool(m >= 0 and kappa > dd/d))
    f = lambda s: 1 + k*s*s*float(np.real(outside(2, 1j*s, r_b)))           # noqa: E731   the loaded wall has a mode growing like exp(s u) where this vanishes
    ss = np.linspace(.05, 6, 60)                                            # s = 2, where the exterior solution is singular, is not a node
    v = np.array([f(s) for s in ss])
    i = int(np.nonzero(v[:-1]*v[1:] < 0)[0][0])
    out["growth rate of the loaded wall"] = brentq(f, ss[i], ss[i+1])
    for name, b in tests.items():
        out["models"][name] = [grid.energy(y.change({"polar": b}) - z)/grid.energy(z) for y, z in zip(waves, size)]
    out["orbits"], out["size"] = orbits, [grid.energy(z)/grid.energy(y.psi) for z, y in zip(size, waves)]
    return out


def absorption(args):
    """Energy absorbed by a surface at tortoise coordinate x that reflects the fraction rho, over that of the hole for the same incoming wave, from the flux at the surface:
    at the low frequency 0.04/|x|, or averaged over one spacing of the resonances from start on (64 values: the error of the mean is about 2 rho^64)."""
    x, start = args
    spacing, ratios = np.pi/abs(x), {rho: [] for rho in RHO}
    for w in [.04/abs(x)] if start is None else start + spacing*(np.arange(64) + .5)/64:
        q, near = Waves(2, w, inside=2.0001), 2.0002                         # out = up e^(iwx) + down e^(-iwx) near the horizon
        o, do = (complex(np.ravel(v)[0]) for v in q.out(np.array([near])))
        up, down = ((o + s*do/(1j*w))/2*np.exp(-s*1j*w*float(tortoise(near))) for s in (1, -1))
        u, du = up*np.exp(1j*w*x) + down*np.exp(-1j*w*x), 1j*w*(up*np.exp(1j*w*x) - down*np.exp(-1j*w*x))
        for rho in RHO:
            lam = -1j*w*(1 - rho)/(1 + rho)
            ratios[rho].append(abs(q.wronskian())**2*-lam.imag/(w*abs(du - lam*u)**2))
    return dict(x=x, average_from=start, ratio={str(r): float(np.mean(v)) for r, v in ratios.items()},
                formula={str(r): {"low frequency": (1 - r)/(1 + r), "first pass": 1 - r**2} for r in RHO})


HARD = [("GS", .30, .9), ("GS", .30, 1.5), ("GS", .40, 1.2), ("GS", .40, 2.), ("GS", .4273, 3.), ("GS", .45, 6.)]
RHO = (.5, -.5, .9)
HIDDEN = [("SLy", .1766, w, s) for w in (.05, .15, .20) for s in (1e-1, 1e-2, 1e-3)]


if __name__ == "__main__":
    what, t0 = sys.argv[1], time.time()
    jobs = {"forecast": (forecast, SOFT), "hidden": (hidden, HIDDEN), "wall": (wall, HARD), "absorption": (absorption, [(x, w) for x in (-20., -100.) for w in (None, .05, .10, .15)])}
    with ProcessPoolExecutor(WORKERS) as pool:
        rows = list(pool.map(*jobs[what]))
    for r in rows:
        print({k: v for k, v in r.items() if k not in ("error", "models", "orbits", "size", "foreseen")})
        if "orbits" in r:
            print("   orbits", r["orbits"], "R/Psi", np.round(r["size"], 4))
        for k, v in {**r.get("error", {}), **r.get("models", {}), **({"foreseen for the first": r["foreseen"]} if "foreseen" in r else {})}.items():
            print(f"   {k:45s}", " ".join(f"{x:.2e}" for x in v))
    save({"forecast": "forecast", "hidden": "hidden_level", "wall": "stable_wall", "absorption": "absorption"}[what], rows)
    print(f"{time.time() - t0:.0f} s")
