"""Damping of all resonances together: a sum that depends on static numbers only.  l = 2, mass of the star 1.

lambda(t) = L(t) - S(t), S = sum of g_k/(w_k^2 + t) over the levels of the fluid, L: the same star with its matter at rest.  With G = 1/(L - outgoing solution) and Gamma(w) = Im G(w), F = 1/(1/S - G) obeys the dispersion relation
    F(0) = (2/pi) int_0^inf Im F dw/w = sum over the narrow lines of 2 gamma/(w Gamma(w)) + what is radiated outside the lines,      F(0) = S(0)/(1 - G(0) S(0)),
and every term is positive (DERIVATION.md, section 5).

    python damping.py        for stars of many kinds and through an avoided crossing (about two minutes)"""
import time
from concurrent.futures import ProcessPoolExecutor

import store                                                                 # noqa: F401  before numpy
import numpy as np

from bodies import matched
from crossing import star_with
from fluid import MATTER, Axial, Fluid, Response, carried, crossing, find, outside, static_response
from store import WORKERS, save

STARS = [("n=1", .1), ("n=1", .2), ("SLy", .1766), ("SLy", .25), ("MS1", .20), ("causal", .30), "polytrope", "crust", "heavy"]
CORES = (.50, .56, .60, .62, .64, .66, .70, .76)
TOP = 1.3


def beyond(R):
    """The outgoing solution's Psi'/Psi at R for any array of frequencies up to TOP: Chebyshev interpolation on panels, the imaginary part divided by its power w^5."""
    ends, k = np.geomspace(.004, TOP, 15), 14
    x = np.cos(np.pi*(np.arange(k) + .5)/k)
    inverse, c = np.linalg.inv(np.polynomial.chebyshev.chebvander(x, k - 1)), []
    for lo, hi in zip(ends[:-1], ends[1:]):
        w = (lo + hi)/2 + (hi - lo)/2*x
        v = np.array([outside(2, q, R) for q in w])
        c.append(np.column_stack([inverse @ v.real, inverse @ (v.imag/w**5)]))
    c = np.array(c)

    def f(w):
        i = np.clip(np.searchsorted(ends, w) - 1, 0, len(ends) - 2)
        y = (2*w - ends[i] - ends[i+1])/(ends[i+1] - ends[i])
        p = np.einsum("qk,qkj->qj", np.polynomial.chebyshev.chebvander(y, k - 1), c[i])
        return p[:, 0] + 1j*p[:, 1]*w**5
    return f


def sums(star, tau, n=18):
    p = Fluid(star, 2, n, tau=tau)
    q, still = Response(p, top=1.4), Response(Axial(p), top=1.4)
    levels = [j for j in range(len(q.w)) if not np.any(np.abs(q.w[j]/still.w - 1) < .05)]                               # the axial waves have the other ones too
    out = beyond(q.R)
    S = lambda w: sum(q.g[j]/(q.w[j]**2 - w*w) for j in levels)              # noqa: E731
    G = lambda w: 1/(q(-w*w, levels) - out(w))                               # noqa: E731
    z = np.array([crossing(q, q.w[j-1] if j else 0., q.w[j], q.g[j]) for j in levels])
    z = z[(-z.imag < .02*z.real) & (z.real < TOP)]
    B, s = static_response(float(q(0.)), 2, q.R), S(0.)
    F0 = s/(1 - s/(float(q(0., levels)) - outside(2, 1e-5, q.R).real))
    near = z.real < 6*star.c**1.5
    lines = 2*-z.imag/z.real/G(z.real).imag/F0
    ends = [np.geomspace(.004, TOP, 40)]                                     # the whole integral, with panels that resolve every line
    for x in z:
        d = -x.imag*np.geomspace(.3, .3*x.real/-x.imag, 26)
        ends.append(np.concatenate([x.real - d, [x.real], x.real + d]))
    ends = np.unique(np.concatenate(ends))
    ends = ends[(ends >= .004) & (ends <= TOP)]
    x, v = np.polynomial.legendre.leggauss(12)
    w, dw = ((ends[:-1] + ends[1:])/2)[:, None] + np.diff(ends)[:, None]/2*x, np.diff(ends)[:, None]/2*v
    whole = float(2/np.pi/F0*np.sum(dw*(1/(1/S(w) - G(w.ravel()).reshape(w.shape))).imag/w))
    return dict(c=star.c, conversion="slow" if tau else "rapid", B=B, lines=[[y.real, -y.imag] for y in z[near]], parts=lines[near].tolist(), higher_lines=float(lines[~near].sum()),
                outside_lines=whole - float(lines.sum()), total=whole, quadrupole=(carried(z[near])/B).tolist())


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
        print(f"{str(r['star']):16s} {r['conversion']:5s} M/R {r['c']:.4f}: lines " + " + ".join(f"{v:.5f}" for v in r["parts"][:4]) + f", outside the lines {r['outside_lines']:.5f}, together {r['total']:.6f};  90 gamma/(w^6 T B) over the lines {sum(r['quadrupole']):.5f}")
    save("damping", rows)
    print(f"{time.time() - t0:.0f} s")
