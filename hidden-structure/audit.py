"""The 189 stars of interior-response/results/radii.json again (69 of one phase, 120 with two layers): was the resonance picked there the one that carries the static response, and what do B_2 and B_3 predict?

    python audit.py stars       both conversion laws, both strongest resonances, and the levels that two rules pick (about four minutes)
    python audit.py relation    the relation frequency(B_2, B_3) fitted to the 69 and applied to the 120, for the strongest resonance and for the centre
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import store                                                                 # noqa: F401  before numpy
import numpy as np

from fluid import MATTER, Fluid, find, moments, outside, poles, tail
from laws import newton
from radii import layered                                                    # interior-response
from stars import load as earlier
from store import WORKERS, load, save


def one(r):
    b = r["body"]
    s = layered(b[1], b[2]) if b[0] == "layers" else find(MATTER[b[0]], b[1])
    out = dict(body=b, c=s.c, R=r["radii"], earlier=r["frequency"])
    for name, tau in (("slow", np.inf), ("rapid", 0)) if b[0] == "layers" else (("slow", np.inf),):
        p = Fluid(s, 2, 20 if s.matter.breaks else 28, tau=tau)
        w, g = poles(p, min(2.4*s.c, .3), .02*s.c**1.5)
        S, mean, spread = moments(w, g)
        k = np.argsort(-g/w**2)[:2]
        q = dict(w=w[k].tolist(), share=(g[k]/w[k]**2/S[0]).tolist(), centre=float(np.sqrt(mean)), spread=spread, S=S[:3], B=S[0])
        z = newton(p, w[k[0]] - 1j*g[k[0]]*w[k[0]]**4/90*tail(w[k[0]]))      # the outgoing resonance itself
        q.update(z=[z.real, -z.imag])
        if name == "slow":
            t, h = p.levels((3*z.real)**2)
            good = (t.real < 0) & (np.abs(t.imag) < 1e-6*np.abs(t.real))
            v, h = np.sqrt(-t.real[good]), h.real[good]
            q["unstable"] = int(np.sum(t.real > 0))
            q["below"] = [float(v[int(np.argmax(h/v**n))]) for n in (2, 4)]     # level with the largest static response, and with the largest slope at zero frequency
            q["next_level"] = float(np.min(v[v > z.real]))
        out[name] = q
    return out


def stars():
    d = earlier("radii")
    with ProcessPoolExecutor(WORKERS) as pool:
        rows = list(pool.map(one, d["stars"] + d["two_layers"], chunksize=3))
    single, two = rows[:len(d["stars"])], rows[len(d["stars"]):]
    print("largest difference to the earlier frequency:", max(abs(r["slow"]["z"][0]/r["earlier"] - 1) for r in rows), " unstable levels:", sum(r["slow"]["unstable"] for r in rows))
    for name, some in (("one phase", single), ("two layers", two)):
        second = np.array([r["slow"]["share"][1] if len(r["slow"]["share"]) > 1 else 0. for r in some])
        wrong = [n for n in (0, 1) for r in some if abs(r["slow"]["below"][n]/r["slow"]["next_level"] - 1) > 1e-9]
        print(f"{name}: {len(some)}; second share above 2 per cent {np.sum(second > .02)}, above 10 {np.sum(second > .1)}, largest {second.max():.3f}; "
              f"the level just above the strongest resonance is not the one picked by g/w^2: {wrong.count(0)}, by g/w^4: {wrong.count(1)}")
    print("slow against rapid, largest relative difference of S0, S1, S2:", [f"{max(abs(r['slow']['S'][k]/r['rapid']['S'][k] - 1) for r in two):.1e}" for k in range(3)], " centre:", f"{max(abs(r['slow']['centre']/r['rapid']['centre'] - 1) for r in two):.1e}")
    return rows


def relation():
    """w/w(uniform star with the same M and B_2) - 1 = a (c1 + c2 C + c3 a + c4 C^2), a = R_3/R_2 - 1, C = 1/R_2: the form of interior-response."""
    rows = load("audit_stars")
    single, two = [r for r in rows if "rapid" not in r], [r for r in rows if "rapid" in r]
    old = {str(r["body"]): r["frequency"]/r["over_uniform"] for r in earlier("radii")["stars"] + earlier("radii")["two_layers"]}          # frequency of the uniform star with the same B_2
    a = lambda some: np.array([r["R"][1]/r["R"][0] - 1 for r in some])       # noqa: E731
    form = lambda some: (lambda q, c: np.column_stack([q, q*c, q*q, q*c*c]))(a(some), np.array([1/r["R"][0] for r in some]))                            # noqa: E731
    x = np.cos(np.pi*(np.arange(16) + .5)/16)                                # centre of uniform stars: they have one resonance only
    nodes, value = .235 + .19*x, []
    for c in nodes:
        w, b = poles(Fluid(find(MATTER["uniform"], float(c)), 2, 18), min(2.4*c, .3), .02*c**1.5)
        value.append(np.sqrt(moments(w, b)[1])/c**1.5)
    fit_c = np.polynomial.chebyshev.chebfit(x, value, 13)
    middle = lambda r: float(np.polynomial.chebyshev.chebval((1/r["R"][0] - .235)/.19, fit_c))*r["R"][0]**-1.5         # noqa: E731
    out = {}
    for name, get in (("strongest resonance", lambda r, k: r[k]["z"][0]/old[str(r["body"])]), ("centre", lambda r, k: r[k]["centre"]/middle(r))):
        y = lambda some, k: np.array([get(r, k) - 1 for r in some])          # noqa: B023, E731
        fit = np.linalg.lstsq(form(single), y(single, "slow"), rcond=None)[0]
        rest = y(single, "slow") - form(single) @ fit
        out[name] = dict(fit=fit.tolist(), trained=float(np.abs(rest).max()))
        inside = a(two) <= a(single).max()
        for k in ("slow", "rapid"):
            e = np.abs((1 + form(two) @ fit)/(1 + y(two, k)) - 1)
            out[name][k] = dict(largest=float(e.max()), largest_inside=float(e[inside].max()), above={str(q): int(np.sum(e > q)) for q in (.0027, .01, .05)}, inside=int(inside.sum()), errors=e.tolist())
            print(f"{name}, {k}: error of the 69 at most {100*np.abs(rest).max():.3f} per cent; of the 120 at most {100*e.max():.2f}, {100*e[inside].max():.2f} for the {inside.sum()} within the range of R_3/R_2; above 0.27, 1, 5 per cent: {list(out[name][k]['above'].values())}")
    return out


if __name__ == "__main__":
    for what in sys.argv[1:]:
        t0 = time.time()
        save("audit_" + what, globals()[what]())
        print(f"{what}: {time.time() - t0:.0f} s", flush=True)
