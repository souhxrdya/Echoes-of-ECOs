"""Attempts to break the low-frequency statements, with the high-precision solver.  python checks.py   (results/checks.json)"""
import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from mpmath import hyp2f1, log, mp, mpf, pi

from radiation import cases, exact, measure
from radiation.moments import Universal, origin

HERE = Path(__file__).parent
WALL, WALL_2, GS, WH = ("WALL", 4., 2.), ("WALL", 4., .5), ("GS", .4273), ("WH", 2.337)
NAMES = {WALL: "wall r=4 zeta=2", WALL_2: "wall r=4 zeta=0.5", GS: "GS 0.4273", WH: "WH 2.337"}


def pulse(name):
    data = cases.PULSES[name].sampled()
    return data, data.static_integrals()


def response(obj):
    b, a = exact.response(obj)
    return b, (64 - a)/5


def reduced(obj, data, integrals, s, inner=None):
    """P(s) = 15 H(s)/(J_Pi s^2)."""
    if inner is None:
        return 15*exact.radiated(obj, data, 2, s)/(integrals[0]*s**2)
    keep, exact.inner = exact.inner, lambda *_: inner(s)
    try:
        return 15*exact.radiated(obj, data, 2, s)/(integrals[0]*s**2)
    finally:
        exact.inner = keep


def cut():
    """The jump of H across the negative axis, which is the late tail, against both predicted orders; and what a displacement does."""
    mp.dps = 30
    un, out = Universal(2), {}
    data, j = pulse("in")
    for obj in (WALL, GS):
        (b, al), rows = response(obj), []
        q0, q1 = b*j[0], al*j[0] + b*j[1]
        jump = lambda k, angle: mp.im(exact.radiated(obj, data, 2, k*mp.exp(-1j*angle)))/pi/(-2*q0*k**3/15)
        for k in ("1e-6", "1e-5", "1e-4", "1e-3", "1e-2"):
            k = mpf(k)
            next_order = -k*(q1/q0 - 2*(log(4*k) - un.b - un.nu2))
            found = jump(k, pi - mpf(10)**-25) - 1                          # just below the cut, whatever the rounding of pi
            rows.append({"kappa": k, "relative to leading order, minus 1": found, "predicted": next_order,
                         "rest/(kappa ln kappa)^2": (found - next_order)/(k*log(k))**2})
        out[NAMES[obj]] = {"on the lips": rows, "displaced by an angle, kappa = 1e-3":
                           {a: jump(mpf("1e-3"), pi - mpf(a)) for a in ("0.1", "0.01", "0.001", "0.0001")}}
    return out


def logarithm():
    """P(s) and the constant left after the predicted logarithm; two pulses, objects with and without absorption."""
    mp.dps = 34
    un, out = Universal(2), {}
    for name in ("in", "kick"):
        data, j = pulse(name)
        for obj in (WALL, GS, WH):
            b, al = response(obj)
            c = al + b*(j[1]/j[0] + 2*(un.b - log(4)))
            rows = []
            for n in range(2, 17):
                s = mpf(10)**(-mpf(n)/2)
                p = reduced(obj, data, j, s)
                rows.append({"s": s, "P": p, "(P - B)/s": (p - b)/s, "without logarithm": (p - b)/s + 2*b*log(s)})
            out[f"{NAMES[obj]} | {name}"] = {"B": b, "alpha": al, "C": c, "rows": rows}
    return out


def null_tests():
    """Differences in which the leading term and the logarithm cancel."""
    mp.dps = 34
    data, j = pulse("in")
    out = {}
    for first, second in ((WALL, WALL_2), (GS, WALL), (WH, GS)):
        (b1, a1), (b2, a2) = response(first), response(second)
        rows = [{"s": s, "value": (reduced(first, data, j, s) - b1/b2*reduced(second, data, j, s))/s}
                for s in (mpf(10)**(-mpf(n)/2) for n in range(2, 17))]
        out[f"{NAMES[first]}, {NAMES[second]}"] = {"B1/B2": b1/b2, "predicted": a1 - b1/b2*a2, "rows": rows}
    return out


def slow_interiors():
    """Boundaries that violate the hypotheses or approach the limit slowly (r = 4, stiffness 10): memory s^(1/2), and relaxation in a time tau."""
    mp.dps = 30
    data, j = pulse("in")
    neumann, stiff = response(("WALL", 4., 1.))[0], response(("ROBIN", 4., 10., 1.))[0]
    tau = mpf(10)**4
    laws = {"memory": lambda s: mp.sqrt(s), "relaxation": lambda s: 10*s*tau/(1 + s*tau)}
    out = {"B if the boundary is free": neumann, "B if it is stiff": stiff, "tau": tau}
    for name, law in laws.items():
        out[name] = [{"s": s, "P": reduced(WALL, data, j, s, law)} for s in (mpf(10)**(-mpf(n)/2) for n in range(3, 21))]
    p = {r["s"]: (r["P"] - neumann)/r["s"] for r in out["memory"]}
    out["memory: exponent of (P - B)/s"] = log(p[mpf(10)**-10]/p[mpf(10)**-9])/log(mpf("0.1"))
    return out


def imitation():
    """B = 0 and A = 64 at r = 4: H/s^2 vanishes faster than s although the reflection at the boundary is almost total."""
    mp.dps = 34
    obj = cases.imitation(4.)
    data, j = pulse("in")
    rows = [{"s": s, "P/s": reduced(obj, data, j, s)/s, "P/(s^2 ln s)": reduced(obj, data, j, s)/s**2/log(s)}
            for s in (mpf(10)**-n for n in range(1, 8))]
    zeta = mpf(obj[3])
    return {"boundary": list(obj), "B, A": exact.response(obj), "reflection at high frequency": (zeta - 1)/(zeta + 1), "rows": rows}


def absorption():
    """Energy absorbed by a surface over that absorbed by the hole, for the same source outside r = 6, at real frequencies.  The limit is A/64.
    Near the horizon: (1 - R^2)/|1 + R exp(2 i omega L)|^2 with L = -13/6 - x_w, the distance to the zero of D.  A membrane with the viscosity eta
    has Psi_x = (eta_hole/eta) Psi_t - r^2 V Psi/(2(r - 3)) (arXiv:2006.14628, Eq. 11)."""
    mp.dps = 25
    r0 = mpf("2.002")
    surfaces = {"wall r=4 zeta=2": WALL, "wall r=4 zeta=0.5": WALL_2, **cases.MEMBRANES}
    for eta in (.5, .1):
        surfaces[f"viscosity {eta} of the hole, r=2.002"] = ("ROBIN", exact.x_of_r(r0), -(1 - 2/r0)*(3*r0 - 3)/(r0*(r0 - 3)), eta)
    out = {name: {"B, A": exact.response(obj), "rows": []} for name, obj in surfaces.items()}
    for omega in (1e-4, .0025, .01, .02, .045, .07, .1):
        s, r = mp.mpc(0, -mpf(omega)), mpf(6)
        v, dv = exact.outgoing(2, s).values([r])[0]
        b, db = exact.horizon(2, s).values([r])[0]
        for name, obj in surfaces.items():
            edge, zeta = exact.edge(obj), mpf(obj[-1])
            u, du = exact.Wave(2, -3, s, 1, edge, *exact._start(exact.inner(obj, 2, s), s, edge)).values([r])[0]
            row = {"omega": omega, "ratio": abs((db*v - b*dv)/(du*v - u*dv))**2/zeta}
            if edge < 2.1:
                reflected, length = (zeta - 1)/(zeta + 1), -mpf(13)/6 - exact.x_of_r(edge)
                row["estimate"] = (1 - reflected**2)/abs(1 + reflected*mp.exp(2j*omega*length))**2
            out[name]["rows"].append(row)
    return out


def finite_radius():
    """The second moment in t - x at a finite radius, from the Taylor coefficients of exp(s x) R^(s, x), over its value at null infinity."""
    mp.dps = 45
    data, j = pulse("in")
    out, h = {}, mpf("1e-7")
    for obj in (WALL, GS):
        b, al = response(obj)
        q0, q1 = b*j[0], al*j[0] + b*j[1]
        radii = [mpf(r) for r in (30, 100, 300, 1000, 3000, 10000, 100000)]
        f = []
        for k in range(1, 6):
            s = k*h
            v = {float(r): exact.outgoing(2, s).values([r])[0][0]*mp.exp(s*exact.x_of_r(r)) for r in radii}
            f.append({r: exact.radiated(obj, data, 2, s)*v[r] for r in v})
        rows = []
        for r in f[0]:
            y = [g[r] for g in f]                                           # values at h, 2h ... 5h: second derivative at 0
            second = (y[0]*mpf(-77)/6 + y[1]*mpf(107)/6 - 13*y[2] + y[3]*mpf(61)/12 - y[4]*mpf(5)/6)
            zero = 5*y[0] - 10*y[1] + 10*y[2] - 5*y[3] + y[4]
            second = (second + zero*mpf(15)/4)/h**2
            rows.append({"r": r, "ratio": second/(2*q0/15), "estimate": 1 + (6*log(mpf(r)/2) - 1 + 3*q1/q0)/r})
        out[NAMES[obj]] = rows
    return out


def from_past_infinity():
    """Scattering of a wave exp(s x) from past null infinity: difference of the outgoing amplitudes against (2/45) s^5 T^2 (B + alpha s)."""
    mp.dps = 34
    un, out = Universal(2), {}
    for obj in (WALL, GS):
        b, al = response(obj)
        rows = []
        for n in (2, 4, 6, 8):
            s = mpf(10)**-n
            amplitude = 2*s*exact.kernel(obj, 2, s)                         # u = exp(sx) + S exp(-sx): S_obj - S_hole = 2 s kappa
            t = 1 - 2*s*(log(4*s) - un.b)
            rows.append({"s": s, "over (2/45) s^5 B": amplitude/(2*s**5*b/45), "predicted": t**2*(1 + al*s/b)})
        out[NAMES[obj]] = rows
    return out


def second_reading():
    """Bias of the reading at small s itself: the same polynomial through exact transforms instead of evolved records, minus the static
    prediction, next to the uncertainty that was quoted for the evolved record."""
    mp.dps = 25
    walls = {k: cases.DEVELOPMENT[k] for k in ("wall r=4 zeta=2", "wall r=4 zeta=0.5")}
    parts = [("withheld_transform", "object minus hole, l=2", {k: v for k, v in cases.WITHHELD.items() if "7.3" not in k and "WH" not in k}, 2),
             ("withheld_second", "object minus hole, l=2, transform at small s", {k: v for k, v in cases.WITHHELD.items() if "7.3" in k or "WH" in k}, 2),
             ("withheld_second", "object minus hole, l=3, transform at small s", walls, 3),
             ("withheld_third", "object minus hole, l=2, resolved ringing, transform at small s", cases.MEMBRANES, 2),
             ("development", "transform at small s", cases.DEVELOPMENT, 2)]
    s, common, overlap, out = [mpf(float(k)) for k in measure.nodes()], {}, {}, {}
    for file, part, objects, l in parts:
        table = json.loads((HERE/"results"/f"{file}.json").read_text())[part]
        if l not in common:
            common[l] = [exact.passage(l, k) for k in s], [exact.outgoing(l, k).values([exact.r_of_x(mpf(x)) for x in cases.OBSERVERS[::-1]]) for k in s]
        c, at = common[l]
        kernels = {n: [exact.kernel(obj, l, k) for k in s] for n, obj in objects.items()}
        for label in dict.fromkeys(k.split(" | ")[1] for k in table):
            if (l, label) not in overlap:
                data = cases.PULSES[label].sampled()
                overlap[l, label] = [data.h*mp.fsum(a[0]*(p + k*g) for a, p, g in zip(exact.outgoing(l, k).values(data.r), data.pi, data.g)) for k in s]
            for n in objects:
                h = [a*b for a, b in zip(kernels[n], overlap[l, label])]
                q = origin(measure.nodes(), [float((2*l + 1)*a*b) for a, b in zip(c, h)])
                found = {"q0": q[0], "q1": q[1]}
                for i, x in enumerate(cases.OBSERVERS):
                    m = origin(measure.nodes(), [float(a*b[1 - i][0]) for a, b in zip(h, at)])
                    found |= {f"M0 at x={x:g}": m[0], f"M1 at x={x:g}": -m[1]}
                rows = table[f"{n} | {label}"]
                out[f"l={l} | {n} | {label}"] = {k: {"bias": found[k] - r["predicted"], "quoted uncertainty": r["uncertainty"]} for k, r in rows.items()}
    return out


def hole_alone():
    """5 c(s) H(s) = q0 + q1 s + q2 s^2 + ... for the complete field of the hole, data with int U Pi = 0: q0 = 0, q1 = -(64/5) J_Pi."""
    mp.dps = 36
    data, j = pulse("no_impulse")
    q1, rows = -64*j[0]/5, []
    for s in (mpf("1e-4"), mpf("1e-5"), mpf("1e-6")):
        v, dv = exact.outgoing(2, s).values([mpf(6)])[0]
        u, du = exact.horizon(2, s).values([mpf(6)])[0]
        inside = exact.horizon(2, s).values(data.r[::-1])[::-1]
        overlap = data.h*mp.fsum(a[0]*(p + s*g) for a, p, g in zip(inside, data.pi, data.g))
        g = 5*exact.passage(2, s)*overlap/(du*v - u*dv)
        rows.append({"s": s, "5 c H/s": g/s, "q2": (g - q1*s)/s**2})
    q2 = rows[-1]["q2"]
    return {"q1": q1, "rows": rows, "q2": q2, "int r^5 Pi/14": data.h*mp.fsum(r**5*p for r, p in zip(data.r, data.pi))/14,
            "absorption dominates the tail beyond u": 5*abs(q2/q1)}


def reference_errors():
    """Errors of the reference waveform that would change the second moment by as much as the object does (GS 0.4273), and the time shift
    between the two waveforms that would change the third moment by as much as the absence of a horizon does."""
    mp.dps = 30
    b = response(GS)[0]
    out = {}
    for name, p in cases.PULSES.items():
        data, j = pulse(name)
        if abs(j[0]) < 1e-12:
            continue
        mass = data.h*mp.fsum(2*r**2/(1 - 2/r)*q for r, q in zip(data.r, data.pi))     # d/dM of int r^3 Pi dx with Pi given as a function of r
        out[name] = {"object part B J_Pi": b*j[0], "hole alone int U Pi": j[2], "amplitude error": abs(b*j[0]/j[2]) if abs(j[2]) > 1e-9 else None,
                     "mass error": abs(b*j[0]/mass), "time shift": abs(64*j[0]/(5*j[2])) if abs(j[2]) > 1e-9 else None}
    return out


def source_distance():
    """Change of the second moment by the object, relative to the hole's own part, for a source at one radius: B D(r)/U(r)."""
    mp.dps = 30
    out = {}
    for obj in (GS, WH):
        b = response(obj)[0]
        out[NAMES[obj]] = [{"r": r, "share": b*d/u} for r in ("2.5", "3", "4", "6", "10", "15") for u, _, d, _ in [exact.static(2, mpf(r))]]
    return out


def love_numbers():
    """k = B/12 near the horizon, xi = r0/2 - 1: what the dynamical problem selects, and two other descriptions of a wormhole shell."""
    mp.dps = 40
    out = {"wormhole": [], "gravastar": []}
    for n in range(2, 13, 2):
        xi = mpf(10)**-n
        r = 2*(1 + xi)
        f = 1 - 2/r
        fields = []                                                         # (Psi, Psi_x, h, h') with h = f d(r Psi)/dr
        u, du, d, dd = exact.static(2, r)
        for p, dp in ((u, du), (d, dd)):
            fields.append((p, dp, f*p + r*dp, 2*p/r**2 + 2*dp + (6/r - 6/r**2)*p))
        (_, _, hu, gu), (_, _, hd, gd) = fields
        q = 4/(r*r*f)
        ways = {"zero-frequency limit": exact.response(("WH", r))[0], "h and h' continuous": -(hu/hd + gu/gd)/2,
                "matter at rest": -(gu + hu*gd/hd - q*hu)/(2*gd - q*hd)}
        k = {name: b/12 for name, b in ways.items()}
        out["wormhole"].append({"xi": xi, **k, "16/(5k) - 12 ln xi": 16/(5*k["zero-frequency limit"]) - 12*log(xi),
                                "same for h and h' continuous": 16/(5*k["h and h' continuous"]) - 12*log(xi),
                                "matter at rest, k/xi": k["matter at rest"]/xi})
        w = 1/(1 + xi)                                                      # interior z^3 F(3/2, 2; 7/2; z^2), z^2 = w at the shell
        a, b, c = mpf(3)/2, mpf(2), mpf(7)/2
        inner = (1 - w)*(3 + 2*w*a*b/c*hyp2f1(a + 1, b + 1, c + 1, w)/hyp2f1(a, b, c, w))/r
        kg = (du - inner*u)/(inner*d - dd)/12
        out["gravastar"].append({"xi": xi, "k": kg, "32/(5k) - 18 ln xi": 32/(5*kg) - 18*log(xi), "published": 43 - 12*log(2)})
    return out


CHECKS = (logarithm, null_tests, finite_radius, cut, slow_interiors, imitation, from_past_infinity, hole_alone, second_reading,
          reference_errors, source_distance, absorption, love_numbers)


def plain(x):
    if isinstance(x, dict):
        return {str(k): plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [plain(v) for v in x]
    return float(x) if isinstance(x, mpf) else x


def run(i):
    start = time.time()
    return CHECKS[i].__name__, plain(CHECKS[i]()), time.time() - start


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as pool:
        found = list(pool.map(run, range(len(CHECKS))))
    for name, _, seconds in found:
        print(f"{name:20s}{seconds:6.0f} s")
    (HERE/"results"/"checks.json").write_text(json.dumps({name: r for name, r, _ in found}, indent=1) + "\n", newline="\n")
