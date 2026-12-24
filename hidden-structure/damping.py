"""Damping of all resonances together: a sum that depends on static numbers only.  l = 2, mass of the star 1.

lambda(t) = L(t) - S(t), S = sum of g_k/(w_k^2 + t) over the levels of the fluid, L: the same star with its matter at rest.  With G = 1/(L - outgoing solution) and Gamma(w) = Im G(w), F = 1/(1/S - G) obeys the dispersion relation
    F(0) = (2/pi) int_0^inf Im F dw/w = sum over the narrow lines of 2 gamma/(w Gamma(w)) + what is radiated outside the lines,      F(0) = S(0)/(1 - G(0) S(0)),
and every term is positive (DERIVATION.md, section 5).

    python damping.py        for stars of many kinds and through an avoided crossing (about two minutes)"""
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from bodies import matched
from crossing import star_with
from fluid import MATTER, Axial, Fluid, Response, carried, crossing, find, outside, static_response
from store import WORKERS, save

STARS = [("n=1", .1), ("n=1", .2), ("SLy", .1766), ("SLy", .25), ("MS1", .20), ("causal", .30), "polytrope", "crust"]
CORES = (.50, .56, .60, .62, .64, .66, .70, .76)
TOP = 1.3


def sums(star, tau, n=18):
    p = Fluid(star, 2, n, tau=tau)
    q, still = Response(p, top=1.4), Response(Axial(p), top=1.4)
    levels = [j for j in range(len(q.w)) if not np.any(np.abs(q.w[j]/still.w - 1) < .05)]                               # the axial waves have the other ones too
    S = lambda w: sum(q.g[j]/(q.w[j]**2 - w*w) for j in levels)              # noqa: E731
    G = lambda w: 1/(q(-w*w, levels) - outside(2, w, q.R))                   # noqa: E731
    z = np.array([crossing(q, q.w[j-1] if j else 0., q.w[j], q.g[j]) for j in levels if q.w[j] < min(6*star.c**1.5, .6)])
    z = z[-z.imag < .02*z.real]
    B, s = static_response(float(q(0.)), 2, q.R), S(0.)
    F0 = s/(1 - s/(float(q(0., levels)) - outside(2, 1e-5, q.R).real))
    lines = [float(2*-x.imag/x.real/G(x.real).imag/F0) for x in z]
    x, v = np.polynomial.legendre.leggauss(12)
    ends, rest = np.geomspace(1.5*max(y.real for y, a in zip(z, lines) if a > .01), TOP, 13), 0.
    for a, b in zip(ends[:-1], ends[1:]):
        rest += (b - a)/2*sum(k*(1/(1/S(w) - G(w))).imag/w for k, w in zip(v, (a + b)/2 + (b - a)/2*x))
    rest *= 2/np.pi/F0
    return dict(c=star.c, conversion="slow" if tau else "rapid", B=B, lines=[[y.real, -y.imag] for y in z], parts=lines, outside_lines=float(rest), total=sum(lines) + float(rest), quadrupole=(carried(z)/B).tolist())


def one(args):
    what, tau = args
    if isinstance(what, float):
        star = star_with(what, 2.6, .108)
    else:
        star = matched(what)[1] if isinstance(what, str) else find(MATTER[what[0]], what[1])
    return dict(star=what, **sums(star, tau))


if __name__ == "__main__":
    t0 = time.time()
    jobs = [(s, tau) for s in STARS for tau in ((np.inf, 0) if isinstance(s, str) else (np.inf,))] + [(c, tau) for c in CORES for tau in (np.inf, 0)]
    with ProcessPoolExecutor(WORKERS) as pool:
        rows = list(pool.map(one, jobs))
    for r in rows:
        print(f"{str(r['star']):16s} {r['conversion']:5s} M/R {r['c']:.4f}: lines " + " + ".join(f"{v:.5f}" for v in r["parts"][:4]) + f", outside the lines {r['outside_lines']:.5f}, together {r['total']:.5f};  90 gamma/(w^6 T B) over the lines {sum(r['quadrupole']):.5f}")
    save("damping", rows)
    print(f"{time.time() - t0:.0f} s")
