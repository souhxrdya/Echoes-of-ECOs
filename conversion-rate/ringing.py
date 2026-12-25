"""What a finite conversion time does to the ringing of a star with a density jump.  DERIVATION.md, section 4.

The condition at the jump is linear in c(s), the part of the ideal conversion that takes place.  So the resonances of a star follow, for every kinetics, from one function of the star:  c/(1 - c) = 1/(s tau(s)) = F(z).

    python ringing.py weights    F(z) against direct searches; shift dz = c W of every line for slow conversion, and how much conversion doubles its damping
    python ringing.py paths      both resonances from slow to rapid conversion, and the part of their energy that is radiated
    python ringing.py fates      eleven stars, conversion limited by an interface and by diffusion: which line becomes the rapid one, how broad it gets, and where the other one goes
    python ringing.py real       the lines for the rates of kinetics.py
    python ringing.py sweep      what an inspiral loses to the line of the boundary while its frequency rises through it
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import store                                                                 # noqa: F401  before numpy
import numpy as np
from scipy.optimize import brentq

import kinetics
from bodies import SECOND
from fluid import V, Fluid, outside, poles, static, tail
from reacting import Reacting, answer, diffusing, relaxing
from store import WORKERS, save
from tide import PHASE

NAMES = ("polytrope", "crust", "heavy", "2 n0, 0.8, SLy, 1.4", "2 n0, 0.8, H4, 1.4")
N, CASES = 14, {}                                                            # nodes in every layer


def case(name):
    """Star, its boundary in physical units, and the factor that turns a rate in 1/M into a local rate in 1/s."""
    if name not in CASES:
        star, mass = next((s, m) for k, s, m in kinetics.candidates(name) if k == name)
        b = kinetics.boundary(star, mass, name)
        CASES[name] = star, b, SECOND/mass/b["lapse"]
    return CASES[name]


def secant(f, z):
    """Root of f next to z."""
    y, step = f(z), 1e-6*abs(z)
    for _ in range(40):
        new = f(z + step)
        if new == y:
            break
        z, step, y = z + step, -new*step/(new - y), new
        if abs(step) < 1e-12*abs(z):
            break
    return z + step


def newton(p, z):
    """The resonance next to z: an outgoing wave outside."""
    return secant(lambda y: p.at(y) - outside(2, y, p.R), z)


def radiated(p, z):
    """Part of the energy of the resonance z that leaves as gravitational waves; the rest is lost at the boundary.  Waves: (3/8 pi) of the mean of |dPsi/dt|^2, Psi the function of Zerilli and Moncrief far away.
    Boundary: free energy per baryon times baryons that cross it, both as counted from far away (lapse^2).  The matter follows the pressure push; of it, the part c is relieved by conversion."""
    p.at(z)
    s, y, ((_, j),) = -1j*z, p.fields, p.jumps
    X0, X1, el, _, nu1 = p._change()
    w, r, c = p.rho + p.p, p.r[j], p.law(s)
    push = r**2*w[j]*abs((X0 + s*s*X1)[:, j] @ y[4*j:4*j+4])
    lost = r**2*push**2*(1/w[j] - 1/w[j-1])/(r*nu1[j]/2/np.sqrt(el[j]))*p.lapse[j]*(s*c*np.conj(1 - c)).real
    waves = 3/8/np.pi*z.real*outside(2, z.real, p.R).imag*abs(p.psi @ y[-len(p.psi):])**2
    return float(waves/(waves + lost))


def strongest(star, tau, n=14):
    """The two resonances that carry most of the static response, in order of frequency, and their shares; tau = inf or 0."""
    w, b = poles(Fluid(star, 2, n, tau=tau), 2.6*star.c, .02*star.c**1.5)
    p, share = Reacting(star, 2, n, law=lambda s: 0. if tau else 1.), b/w**2/np.sum(b/w**2)
    k = np.sort(np.argsort(-share)[:2])
    return np.array([newton(p, w[j] - 1j*b[j]*w[j]**4/90*tail(w[j])) for j in k]), share[k]


def impedance(slow, z):
    """F(z) = -D_slow/D_rapid: the determinants of the equations for the two limits, with an outgoing wave outside.  They differ in one row, so F is a ratio of two residues of that row."""
    s = -1j*z
    M, k, dpsi = slow.matrix(s), len(slow.psi), slow.dpsi[0] + s*s*slow.dpsi[1]
    M[slow.free] = 0.
    M[slow.free, -k:] = dpsi - outside(2, z, slow.R)*slow.psi
    (row, j), = slow.jumps
    w, (X0, X1, _, enu, _) = slow.rho + slow.p, slow._change()
    kept = np.zeros(len(M), complex)
    kept[4*j + V], kept[4*(j - 1) + V] = s*s/enu[j], -s*s/enu[j]             # rapid conversion: no jump of V
    moved = np.zeros(len(M), complex)
    moved[4*j:4*j+4] = w[j]*(X0[:, j] + s*s*X1[:, j])*(1/w[j] - 1/w[j-1])
    M[row] = kept
    size = np.max(np.abs(M), 0)
    e = np.zeros(len(M), complex)
    e[row] = 1.
    y = np.linalg.solve(M/size, e)/size                                      # solution of all equations but this one, with (rapid row).y = 1
    return -(1 + moved @ y)


class Rational:
    """Rational interpolation of a function known at the points Z (AAA algorithm; Nakatsukasa, Sete and Trefethen 2018)."""

    def __init__(self, Z, F, tol=1e-11, most=40):
        Z, F = np.asarray(Z, complex), np.asarray(F, complex)
        left, near, R = np.ones(len(Z), bool), [], np.full(len(Z), F.mean())
        for _ in range(most):
            j = int(np.argmax(np.where(left, np.abs((F - R)/F), 0)))
            near.append(j)
            left[j] = False
            C = 1/(Z[left, None] - Z[near])
            w = np.linalg.svd((C - C*F[near]/F[left, None]), full_matrices=False)[2][-1].conj()
            R = F.copy()
            R[left] = C @ (w*F[near])/(C @ w)
            if np.max(np.abs(R/F - 1)) < tol:
                break
        self.z, self.f, self.w, self.error = Z[near], F[near], w, float(np.max(np.abs(R/F - 1)))

    def __call__(self, z):
        d = z - self.z
        if np.any(d == 0):
            return complex(self.f[np.argmin(np.abs(d))])
        return complex(np.sum(self.w*self.f/d)/np.sum(self.w/d))


def chart(star, low, high, deep, count=(13, 8)):
    """F(z) of a star as a function that costs nothing, from low to high in the real part and down to -deep in the imaginary one."""
    p = Reacting(star, 2, N)
    x = (low + high)/2 - (high - low)/2*np.cos(np.pi*(np.arange(count[0]) + .5)/count[0])
    y = deep*(1.05*(1 - np.cos(np.pi*(np.arange(count[1]) + .5)/count[1]))/2 - .05)
    Z = (x[:, None] - 1j*y).ravel()
    return Rational(Z, [impedance(p, z) for z in Z])


# weak conversion

def numbers(star):
    """What a slowly converting star has to tell: its two strongest lines, their shares, their shifts W per unit of c, and the rate w_g^2 at which the flow through the boundary starts in a slow tide."""
    z, share = strongest(star, np.inf)
    W = []
    for x in z:
        own = lambda c, start: newton(Reacting(star, 2, N, law=lambda s: c), start)                                   # noqa: E731
        small = min(1e-4, 1e2*-x.imag/x.real)                                # a narrow line is found from close by only
        w = (own(small, x) - own(-small, x))/2/small
        W.append((own(1e-4, x + 1e-4*w) - own(-1e-4, x - 1e-4*w))/2e-4)
    p = Reacting(star, 2, N)
    x = .05*p.R**-1.5
    return z, share, np.array(W), float(((1 + impedance(p, x))*x*x).real)


def follow(w, a, rest, law, times):
    """The line that starts at w for slow conversion.  1/F = a z^2/(z^2 - w^2) + rest(z); solved is (z^2 - w^2)[s tau(s) - rest] = a z^2, which stays regular even if the line hardly moves."""
    z = [w + a*w/2/law(-1j*w, times[0])]
    for tau in times:
        guess = z[-1] if len(z) < 3 else 2*z[-1] - z[-2]
        z.append(secant(lambda y: (y*y - w*w)*(law(-1j*y, tau) - rest(y)) - a*y*y, guess))                            # noqa: B023
    return np.array(z[1:])


class Levels:
    """1/F = w^2 [2 W_1/w_1/(w^2 - w_1^2) + 2 W_2/w_2/(w^2 - w_2^2) + Q] with Q from w_g: two lines and the slow tide stand for the whole star."""

    def __init__(self, z, W, wg2):
        self.w = np.real(z)
        self.a = 2*np.real(W)/self.w
        self.Q = 1/wg2 + float(np.sum(self.a/self.w**2))

    def inverse(self, z):
        return z*z*(np.sum(self.a/(z*z - self.w**2)) + self.Q)

    def rapid(self):
        """The line between the two slow ones when conversion is rapid."""
        return float(np.sqrt(brentq(lambda t: np.sum(self.a/(t - self.w**2)) + self.Q, *(self.w**2*(1 + np.array([1e-12, -1e-12]))))))

    def path(self, which, law, times):
        """One line for 1/F = s tau(s) = law(s, tau) while tau falls."""
        o = 1 - which
        return follow(complex(self.w[which]), self.a[which], lambda z: z*z*(self.a[o]/(z*z - self.w[o]**2) + self.Q), law, times)


RELAXATION, DIFFUSION = (lambda s, tau: s*tau), (lambda s, tau: np.sqrt(s*tau))


def widest(z, x):
    """Largest damping over frequency along a path and the value of x there."""
    d = -np.imag(z)/np.real(z)
    i = int(np.argmax(d))
    return float(d[i]), float(x[i])


def one_weight(name):
    star, b, rate = case(name)
    z, share, W, wg2 = numbers(star)
    rows, limit = [], Reacting(star, 2, N)
    for x0, part, w in zip(z, share, W):
        test = []
        for label, law in (("relaxation, w tau = 1000", relaxing(1000/x0.real)), ("relaxation, w tau = 100", relaxing(100/x0.real)), ("diffusion, 1/|c| = 1000", diffusing(1e6/x0.real)), ("diffusion, 1/|c| = 100", diffusing(1e4/x0.real))):
            y = newton(Reacting(star, 2, N, law=law), x0 + law(-1j*x0)*w)
            test.append(dict(law=label, shift=y - x0, first_order=law(-1j*x0)*w, impedance=impedance(limit, y), kinetics=law(-1j*y)/(1 - law(-1j*y))))
        rows.append(dict(hertz=float(x0.real*SECOND/b["mass"]/2/np.pi), z=x0, share=float(part), W=w, doubling=float(-x0.imag/abs(w)), tests=test))
    level = Levels(z, W, wg2)
    fast, part = strongest(star, 0)
    zr = fast[np.argmax(part)]                                               # nearly rapid conversion: dz = (1 - c) Wr, 1 - c = -i w tau for a constant tau
    Wr = (newton(Reacting(star, 2, N, law=lambda s: 1 - 1e-4), zr) - newton(Reacting(star, 2, N, law=lambda s: 1 + 1e-4), zr))/2e-4
    arrive = float(zr.real*rate*kinetics.natural(b))                          # w tau if every particle that arrives converts; at least half of 1 - (n1/n2)^(2/3) of it
    return dict(name=name, lines=rows, Wr=Wr, rapid_doubling=float(-zr.imag/abs(Wr)), rapid_natural=[arrive*(1 - b["ratio"]**(2/3))/2, arrive], wg=float(np.sqrt(wg2)/limit.R**-1.5), w0=limit.R**-1.5, part_of_two_lines=float(-np.sum(level.a/level.w**2)*wg2), rapid_from_three_numbers=level.rapid()*SECOND/b["mass"]/2/np.pi, rapid=float(fast[np.argmax(part)].real*SECOND/b["mass"]/2/np.pi))


def weights(pool):
    out = list(pool.map(one_weight, NAMES))
    for r in out:
        print(f"{r['name']:20s} w_g {r['wg']:.4f} w0, of 1/w_g^2 the two lines give {r['part_of_two_lines']:.3f}; rapid line from three numbers {r['rapid_from_three_numbers']:.1f} Hz, true {r['rapid']:.1f} Hz; there friction equals the waves at w tau = {r['rapid_doubling']:.2g}, and a boundary that lets every particle through has {r['rapid_natural'][0]:.2g} to {r['rapid_natural'][1]:.2g}")
        for x in r["lines"]:
            print(f"{r['name']:20s} {x['hertz']:.0f} Hz, share {x['share']:.4f}, damping/frequency by waves {-x['z'].imag/x['z'].real:.3g}; W/w {x['W']/x['z'].real:.4f}; as much damping by conversion as by waves at Im c = {x['doubling']:.3g}")
            for q in x["tests"]:
                print(f"      {q['law']:26s} shift/w {q['shift']/x['z'].real:.3e}  first order {q['first_order']/x['z'].real:.3e}   F(z)/[c/(1 - c)] - 1 = {abs(q['impedance']/q['kinetics'] - 1):.1e}")
    return out


# from slow to rapid

def one_path(name):
    star, b, rate = case(name)
    slow, share = strongest(star, np.inf)
    fast, part = strongest(star, 0)
    F = chart(star, .15*slow[0].real, 1.5*slow[1].real, .9*slow[1].real)
    p, out = Reacting(star, 2, N), []
    for which, start in enumerate(slow):
        w0 = start.real
        find = lambda x, z: secant(lambda y: -1j*y*np.exp(x)*F(y) - 1, z)    # F = 1/(s tau)  # noqa: E731
        x, dx, stop = np.log(3000/w0), -.3, np.log(1e-4/w0)
        z, xs = [find(x, start)], [x]
        while x > stop and len(z) < 4000 and z[-1].real > .15*slow[0].real and -z[-1].imag < .85*slow[1].real:
            guess = z[-1] if len(z) < 2 else z[-1] + (z[-1] - z[-2])/(xs[-1] - xs[-2])*dx
            y = find(x + dx, guess)
            if (abs(y - guess) > .1*abs(y - z[-1]) + 1e-5*abs(y) or abs(y - z[-1]) > .05*abs(y)) and abs(dx) > 1e-5:                    # too far: halve the step
                dx /= 2
                continue
            x += dx
            xs.append(x)
            z.append(y)
            dx = max(1.3*dx, -.3)
        z, xs = np.array(z), np.array(xs)
        kept, marks, direct = np.unique(np.linspace(0, len(z) - 1, 90).astype(int)), [], 0.
        for wt in (1000, 300, 100, 30, 10, 6, 4, 3, 2, 1.5, 1, .7, .4, .2, .1, .03, .01):                             # here also by the direct calculation
            k = int(np.argmin(np.abs(np.exp(xs)*z.real - wt)))
            if abs(np.exp(xs[k])*z[k].real/wt - 1) > .15:
                continue
            p.law = relaxing(np.exp(xs[k]))
            y = newton(p, z[k])
            direct = max(direct, abs(y/z[k] - 1))
            marks.append(dict(wt=float(np.exp(xs[k])*y.real), z=y, radiated=radiated(p, y)))
        out.append(dict(name=name, which=which, wt=(np.exp(xs)*z.real)[kept].tolist(), frequency=z.real[kept].tolist(), damping=(-z.imag)[kept].tolist(), marks=marks, difference_to_direct=float(direct), fit=F.error,
                        hertz=SECOND/b["mass"]/2/np.pi, share=float(share[which]), start=start, rapid=fast, rapid_shares=part))
    return out


def paths(pool):
    out = [r for rows in pool.map(one_path, NAMES) for r in rows]
    for r in out:
        w, g = np.array(r["frequency"]), np.array(r["damping"])
        i = int(np.argmax(g/w))
        print(f"{r['name']:20s} {r['hertz']*w[0]:.0f} Hz ({r['share']:.3f}) -> {r['hertz']*w[-1]:.0f} Hz at w tau {r['wt'][-1]:.2g}; largest damping/frequency {g[i]/w[i]:.3g} at w tau {r['wt'][i]:.2g}; fit {r['fit']:.0e}, against direct {r['difference_to_direct']:.0e}; damping/frequency (radiated part):",
              "  ".join(f"{m['wt']:.2g}: {-m['z'].imag/m['z'].real:.2g} ({m['radiated']:.2g})" for m in r["marks"]), " rapid:", [f"{r['hertz']*v.real:.0f} Hz {-v.imag/v.real:.2g} ({s:.3f})" for v, s in zip(r["rapid"], r["rapid_shares"])])
    return out


# which line survives

def track(F, start, W, law, low, high):
    """A slow line while conversion gets faster, 1/F = law(s) e^x, until x has fallen by 17 or the line leaves the region where F is known; and |s tau(s)| along the path."""
    find = lambda x, z: secant(lambda y: law(-1j*y)*np.exp(x)*F(y) - 1, z)   # noqa: E731
    first = np.log(3000/abs(law(-1j*start)))
    z, x, dx = [find(first, start + W/law(-1j*start)*np.exp(-first))], [first], -.2
    while len(z) < 6000 and x[-1] > first - 17 and low < z[-1].real < high and -z[-1].imag < .55*high:
        guess = z[-1] if len(z) < 2 else z[-1] + (z[-1] - z[-2])/(x[-1] - x[-2])*dx
        y = find(x[-1] + dx, guess)
        if (abs(y - guess) > .1*abs(y - z[-1]) + 1e-5*abs(y) or abs(y - z[-1]) > .04*abs(y)) and abs(dx) > 1e-6:      # too far: halve the step
            dx /= 2
            continue
        x.append(x[-1] + dx)
        z.append(y)
        dx = max(1.3*dx, -.2)
    z = np.array(z)
    return z, np.abs(law(-1j*z)*np.exp(np.array(x)))


def one_fate(name):
    import foresee                                                           # which imports this module
    star = foresee.STARS[name]() if name in foresee.STARS else case(name)[0]
    z, share, W, _ = numbers(star)
    fast, part = strongest(star, 0)
    W, between = W.real, fast[np.argmax(part)]
    F, rows = chart(star, .15*z[0].real, 1.6*z[1].real, .9*z[1].real), []
    ratio = float(W[0]/z[0].real/(W[1]/z[1].real))
    for kind, law, phase, up, down in (("interface", lambda s: s, 90., .5, .5), ("diffusion", np.sqrt, 45., (1 + 2**.5)/2, (2**.5 - 1)/2)):
        first = 0 if ratio < np.tan(np.radians(phase/2))**2 else 1           # (22): the line that should become the rapid one
        for k in (0, 1):
            path, x = track(F, z[k], W[k], law, .16*z[0].real, 1.55*z[1].real)
            most, where = widest(path, x)
            way = float(between.real/z[k].real - 1)                          # (23): the largest damping is a fixed part of this distance
            rows.append(dict(kinetics=kind, line=k, survives=bool(abs(path[-1]/between - 1) < .01), foretold=k == first, end=path[-1], largest=most, at=where,
                             law=abs(way)*(up if way > 0 else down) - (z[k].imag/z[k].real + between.imag/between.real)/2, place=float(abs(W[k]/z[k].real/way))))
    return dict(name=name, lines=z, shares=share, W=W, ratio=ratio, rapid=between, fit=F.error, rows=rows)


def fates(pool):
    import foresee
    out = list(pool.map(one_fate, NAMES + tuple(foresee.STARS)))
    for r in out:
        print(f"{r['name']:30s} shares {r['shares'][0]:.4f}, {r['shares'][1]:.4f}; (|W1|/w1)/(|W2|/w2) = {r['ratio']:.4g}")
        for q in r["rows"]:
            print(f"      {q['kinetics']:9s} line {q['line'] + 1} {'becomes the rapid line' if q['survives'] else 'ends at %.2f, %.2f times it' % ((q['end']/r['rapid'].real).real, (q['end']/r['rapid'].real).imag)}{'' if q['survives'] == q['foretold'] else ': NOT AS FORETOLD'};"
                  f" largest damping/frequency {q['largest']:.4g} at |s tau| = {q['at']:.3g}" + (f"; half the way and the waves {q['law']:.4g}, ratio {q['largest']/q['law']:.2f}, at {q['place']:.3g}" if q["survives"] else ""))
    good = [q for r in out for q in r["rows"] if q["survives"]]
    print(f"as foretold: {sum(q['survives'] == q['foretold'] for r in out for q in r['rows'])} of {sum(len(r['rows']) for r in out)}; damping over the simple law {min(q['largest']/q['law'] for q in good):.3f} to {max(q['largest']/q['law'] for q in good):.3f}")
    return out


# the rates of kinetics.py

def one_real(name):
    star, b, rate = case(name)
    slow, share = strongest(star, np.inf)
    fast, part = strongest(star, 0)
    p, rows, step = Reacting(star, 2, N), [], []
    for x in slow:                                                           # first order in c, for the start of the searches
        c = min(1e-4, 1e2*-x.imag/x.real)
        p.law = lambda s: c                                                  # noqa: B023
        step.append((newton(p, x) - x)/c)
    for T in (1e6, 1e7, 1e8, 1e9, 1e10):
        t = T*kinetics.KELVIN
        for label, R in (("strangeness", lambda s: kinetics.strangeness(s, t, b)), ("one neutron to three quarks", lambda s: kinetics.interface(b, kinetics.blocked(t))),                     # noqa: B023
                         ("one to one", lambda s: kinetics.interface(b) + kinetics.heat(s, t, b)),                                                                                           # noqa: B023
                         ("one to one, least resistance", lambda s: kinetics.interface(b, 2/(1 - b["ratio"]**(2/3))) + kinetics.heat(s, t, b))):                                             # noqa: B023
            p.law = lambda s: 1/(1 + s*rate*kinetics.time_of(R(s*rate), b))                         # noqa: B023
            for x, a, W in zip(slow, share, step):
                c = p.law(-1j*x)
                y = newton(p, x + c*W if abs(c) < .03 else x)
                there = abs(y - x) < .3*abs(x)                               # otherwise the line is gone: too much friction for an oscillation at this place
                rows.append(dict(T=T, law=label, start=x, share=float(a), z=y if there else None, radiated=radiated(p, y) if there else None, c=c))
    return dict(name=name, hertz=SECOND/b["mass"]/2/np.pi, rows=rows, rapid=fast, rapid_shares=part)


def real(pool):
    out = list(pool.map(one_real, NAMES))
    for r in out:
        print(r["name"], " rapid:", [f"{r['hertz']*z.real:.0f} Hz ({a:.3f})" for z, a in zip(r["rapid"], r["rapid_shares"])])
        for law in ("strangeness", "one neutron to three quarks", "one to one", "one to one, least resistance"):
            for k in range(2):
                rows = [x for x in r["rows"] if x["law"] == law][k::2]
                print(f"   {law:28s} {r['hertz']*rows[0]['start'].real:.0f} Hz ({rows[0]['share']:.3f}), waves alone {-rows[0]['start'].imag/rows[0]['start'].real:.3g}:",
                      ";  ".join(f"{x['T']:.0e} K |c| {abs(x['c']):.1e} " + (f"{r['hertz']*x['z'].real:.0f} Hz {-x['z'].imag/x['z'].real:.3g} ({x['radiated']:.3f})" if x["z"] else "no line") for x in rows))
    return out


# an inspiral

def one_sweep(args):
    """Phase in radians that two equal stars lose up to the frequency w, PHASE int Im B dw/w.  B has no singularity above the real axis, so the path of integration may avoid the lines by an arc.
    Three laws give B for all: (B - B_rapid)/(B_slow - B_rapid) = 1/(1 + q c/(1 - c)) with a function q of the star."""
    name, part = args
    star, b, rate = case(name)
    slow, share = strongest(star, np.inf)
    w1 = slow[0].real
    p = [Reacting(star, 2, N, law=lambda s, c=c: c) for c in (0., 1., .5)]
    x, g = np.polynomial.legendre.leggauss(24)
    t, g, low, out, off = np.pi*(x + 1)/2, np.pi*g/2, .1*w1, [], 0.
    for w in SWEPT[part]*w1:
        h = (w - low)/2
        z, dz = low + h*(1 - np.cos(t)) + .5j*h*np.sin(t), h*np.sin(t) + .5j*h*np.cos(t)
        B = np.array([[answer(q, y) for q in p] for y in z])
        q = (B[:, 0] - B[:, 1])/(B[:, 2] - B[:, 1]) - 1
        laws = [B[:, 1] + (B[:, 0] - B[:, 1])/(1 + q/(-1j*z*wt/w1)) if wt else B[:, 1] for wt in SPEEDS]              # c/(1 - c) = 1/(s tau)
        out.append([PHASE*float(np.sum(v/z*dz*g).imag) for v in laws])
        off = max(off, abs(laws[3][5]/answer(Reacting(star, 2, N, law=relaxing(SPEEDS[3]/w1)), z[5]) - 1))
    m, r = poles(Fluid(star, 2, N), 1.3*w1)                                  # B = sum of r/(m^2 - w^2), so a line takes PHASE pi/2 r/m^2
    j = int(np.argmin(np.abs(m/w1 - 1)))
    return dict(name=name, hertz=float(w1*SECOND/b["mass"]/2/np.pi), share=float(share[0]), one_line=float(PHASE*np.pi/2*r[j]/m[j]**2), x=SWEPT[part], phase=out, difference_to_direct=float(off))


SPEEDS = (1e6, 100., 10., 3., 1., .3, .1, 0.)                                # w tau at the line; the first stands for no conversion
SWEPT = (np.linspace(.4, .94, 10), np.array([.97, .985, 1.015, 1.03, 1.06, 1.1, 1.15, 1.2, 1.25, 1.3]))


def sweep(pool):
    half = list(pool.map(one_sweep, [(name, i) for name in NAMES[3:] for i in (0, 1)]))
    out = []
    for a, b in zip(half[::2], half[1::2]):
        r = dict(a, x=np.append(a["x"], b["x"]), wt=SPEEDS, phase=np.vstack([a["phase"], b["phase"]]).T, difference_to_direct=max(a["difference_to_direct"], b["difference_to_direct"]))
        out.append(r)
        print(f"{r['name']:20s} line at {r['hertz']:.0f} Hz with {r['share']:.4f} of B, alone {r['one_line']:.4g} rad; formula against direct calculation {r['difference_to_direct']:.0e}")
        for wt, v in zip(SPEEDS, r["phase"]):
            print(f"    w tau {wt:g}: phase up to 0.7, 0.94, 1.06, 1.3 of its frequency", " ".join(f"{np.interp(y, r['x'], v):.4g}" for y in (.7, .94, 1.06, 1.3)))
    return out


if __name__ == "__main__":
    t0 = time.time()
    with ProcessPoolExecutor(WORKERS) as pool:
        for what in sys.argv[1:]:
            save("ringing_" + what, {"weights": weights, "paths": paths, "fates": fates, "real": real, "sweep": sweep}[what](pool))
            print(f"{time.time() - t0:.0f} s", flush=True)
