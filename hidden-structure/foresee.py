"""A test by prediction.  Of a star that was not used before one resonance is seen, with frequency and damping; known are the mass, B_2 and B_3.  Is there a second resonance, where, and with which damping?

    python foresee.py predict    stars with a nuclear envelope not used elsewhere in this folder and a sharp transition, chosen by their static responses alone; writes the prediction once and never again
    python foresee.py check      the complete stars, for slow and for rapid conversion; and, after the fact, the same rule with the mean and the sum of the star itself in the place of those of smooth stars

The rule (DERIVATION.md): smooth stars of nuclear matter give, as functions of B_2 and B_3, the mean E of w^2 and the sum s of the parts 90 gamma/(w^6 T(w) B_2) of all lines.  The line that is seen carries the part p = 90 gamma_1/(w_1^6 T(w_1) B_2)/s.
What is left, 1 - p, belongs to one other line at w_2^2 = (E - p w_1^2)/(1 - p) with gamma_2 = (1 - p) s B_2 w_2^6 T(w_2)/90.  If matter converts at once, the star has one strong line at sqrt(E) instead."""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import store                                                                 # noqa: F401  before numpy
import numpy as np

from bodies import KM, SATURATION, SECOND, of_mass
from bounds import uniform_frequency
from fluid import MATTER, Fluid, Hybrid, find, modes
from interior.waves import tail                                              # interior-response
from multipoles import responses
from store import HERE, WORKERS, load, save

TRAINING = [(name, c) for name in ("SLy", "APR4", "ENG", "MPA1", "MS1", "H4", "ALF2") for c in (.10, .13, .16, .19, .22)]
NEW = ("GNH3", "ALF4", "H7", "BGN1H1", "WFF1", "AP1")                       # envelopes of the test: in no other study of this folder with a transition
COUNT, STEEP = 10, .032                                                      # number of stars, least R_3/R_2 - 1: smaller values belong to stars without a strong second line (crossing.py hybrids)
# errors allowed beforehand
ALLOWED = {"frequency of the hidden line": .01, "damping of the hidden line": .10, "frequency of the single line at rapid conversion": .01}


def smooth(args):
    name, c = args
    s = find(MATTER[name], c)
    B, R = responses(s, (2, 3))
    z, share, _ = modes(Fluid(s, 2, 18), min(1.9*c, .3))
    k = int(np.argmax(share))
    return dict(matter=name, c=c, R=R.tolist(), w=float(z[k].real), s=float(share.sum()), one=float(share[k]))


def form(R):
    """Both functions vary as a (q1 + q2 C + q3 a) around the uniform star and as a polynomial in C, C = 1/R_2, a = R_3/R_2 - 1."""
    C, a = 1/R[:, 0], R[:, 1]/R[:, 0] - 1
    return np.column_stack([a, a*C, a*a]), np.column_stack([C**0, C, C*C, a, a*C])


def train(pool):
    rows = list(pool.map(smooth, TRAINING))
    R, w, s = np.array([r["R"] for r in rows]), np.array([r["w"] for r in rows]), np.array([r["s"] for r in rows])
    u = np.array(list(pool.map(uniform_frequency, 1/R[:, 0])))
    A, D = form(R)
    f, g = np.linalg.lstsq(A, w/u - 1, rcond=None)[0], np.linalg.lstsq(D, s, rcond=None)[0]
    return f, g, float(np.abs((1 + A @ f)*u/w - 1).max()), float(np.abs(D @ g/s - 1).max())


def candidate(seed):
    """A hybrid star, or None if it does not exist or its static responses are those of an ordinary star.  No oscillation is computed here."""
    rng = np.random.default_rng(9000 + seed)
    low, density, jump, v2, mass = str(rng.choice(NEW)), float(rng.uniform(1.2, 2.6)), float(rng.uniform(1., 3.)), float(rng.uniform(.5, 1.)), float(rng.uniform(1.2, 1.7))
    try:
        s = of_mass(Hybrid.at(MATTER[low], density*SATURATION, jump, v2), mass, top=.8)
        B, R = responses(s, (2, 3))
    except (ValueError, RuntimeError):
        return None
    return dict(envelope=low, density=density, jump=jump, v2=v2, mass=mass, c=s.c, km=s.radius*KM, core=s.marks[0]/s.radius, B=B.tolist(), R=R.tolist()) if R[1]/R[0] - 1 > STEEP else None


def lines(r, tau):
    s = of_mass(Hybrid.at(MATTER[r["envelope"]], r["density"]*SATURATION, r["jump"], r["v2"]), r["mass"], top=.8)
    z, share, _ = modes(Fluid(s, 2, 18, tau=tau), min(2.2*s.c, .3))
    k = np.argsort(-share)
    return z[k], share[k]


def seen(r):
    """The strongest line for slow conversion.  Nothing else of the star is kept."""
    z = lines(r, np.inf)[0][0]
    return dict(r, seen=[float(z.real), float(-z.imag)])


def other(r, f, g, u):
    A, D = form(np.array([r["R"]]))
    E, s, (w, gamma) = float(((1 + A @ f)[0]*u)**2), float((D @ g)[0]), r["seen"]
    p = 90*gamma/(w**6*tail(w)*r["B"][0])/s
    out = dict(single_if_rapid=E**.5, part_seen=p)
    if p < .995 and E > p*w*w:
        w2 = float(np.sqrt((E - p*w*w)/(1 - p)))
        out.update(hidden=[w2, float((1 - p)*s*r["B"][0]*w2**6*tail(w2)/90)])
    return out


def predict():
    if (HERE/"results/foresee_prediction.json").exists():
        sys.exit("results/foresee_prediction.json is a record and is not written again")
    with ProcessPoolExecutor(WORKERS) as pool:
        f, g, ef, eg = train(pool)
        print(f"smooth stars: frequency within {ef:.1e}, sum of the parts within {eg:.1e}")
        stars, start = [], 0
        while len(stars) < COUNT:
            stars += [r for r in pool.map(candidate, range(start, start + 60)) if r]
            start += 60
        stars = list(pool.map(seen, stars[:COUNT]))
        u = list(pool.map(uniform_frequency, [1/r["R"][0] for r in stars]))
    for r, x in zip(stars, u):
        r.update(other(r, f, g, x))
        k = SECOND/r["mass"]/2/np.pi
        print(f"{r['envelope']:7s} M {r['mass']:.3f} R {r['km']:.2f} km core {r['core']:.3f} jump {r['jump']:.2f} R_3/R_2 - 1 {r['R'][1]/r['R'][0] - 1:.4f}: seen {r['seen'][0]*k:.0f} Hz, part {r['part_seen']:.3f};",
              f"foreseen {r['hidden'][0]*k:.0f} Hz, damping {r['hidden'][1]:.2e}" if "hidden" in r else "no second line", f"; single line at rapid conversion {r['single_if_rapid']*k:.0f} Hz")
    save("foresee_prediction", dict(allowed=ALLOWED, frequency_fit=f.tolist(), sum_fit=g.tolist(), errors_of_fits=[ef, eg], stars=stars))


def complete(r):
    (z, part), (y, only) = lines(r, np.inf), lines(r, 0)
    s = part.sum()
    E, p = float(np.sum(only*y.real**2)/only.sum()), float(part[0]/only.sum())                                          # the star at rapid conversion has the same equilibrium
    again = [1 - p, float(np.sqrt((E - p*z[0].real**2)/(1 - p)))] if E > p*z[0].real**2 and p < 1 else [1 - p, None]
    return dict(envelope=r["envelope"], mass=r["mass"], slow=[[x.real, -x.imag, q/s] for x, q in zip(z[:3], part)], rapid=[[x.real, -x.imag, q/only.sum()] for x, q in zip(y[:2], only)],
                centre=[float(np.sqrt(np.sum(part*z.real**2)/s)), float(np.sqrt(E))], sums=[float(s), float(only.sum())], with_the_mean_of_the_star=again)


def check():
    d = load("foresee_prediction")
    with ProcessPoolExecutor(WORKERS) as pool:
        rows = list(pool.map(complete, d["stars"]))
    for r, p in zip(rows, d["stars"]):
        k = SECOND/r["mass"]/2/np.pi
        w, gamma, part = r["slow"][1]
        r["off"] = {"frequency of the single line at rapid conversion": p["single_if_rapid"]/r["rapid"][0][0] - 1}
        if "hidden" in p:
            r["off"].update({"frequency of the hidden line": p["hidden"][0]/w - 1, "damping of the hidden line": p["hidden"][1]/gamma - 1})
        r["within"] = {a: bool(abs(b) <= d["allowed"][a]) for a, b in r["off"].items()}
        print(f"{r['envelope']:7s} M {r['mass']:.3f}: hidden line {w*k:.0f} Hz with the part {part:.3f} (foreseen {1 - p['part_seen']:.3f});", "; ".join(f"{a} {100*b:+.2f} per cent {'within' if r['within'][a] else 'OUTSIDE'}" for a, b in r["off"].items()),
              f"; centre slow/rapid - 1 {r['centre'][0]/r['centre'][1] - 1:+.1e}")
        p2, w2 = r["with_the_mean_of_the_star"]
        print(f"        after the fact, with the mean and the sum of the same equilibrium: part {p2:.4f} (true {part:.4f})" + (f", frequency {100*(w2/w - 1):+.2f} per cent off" if w2 else ""))
    save("foresee_check", rows)


if __name__ == "__main__":
    t0 = time.time()
    {"predict": predict, "check": check}[sys.argv[1]]()
    print(f"{time.time() - t0:.0f} s")
