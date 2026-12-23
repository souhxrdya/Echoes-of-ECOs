"""Study B: delayed copies of a pulse that hide slow modes.  Commands: filters, evolve, jitter, withheld, dual, histories, whole.

Times are in units of the wormhole's mass.  A source made of copies with delays d_j and weights a_j >= 0, sum 1, multiplies
the amplitude of a mode exp(-i z t) by F(z) = sum a_j exp(i z d_j) once all copies have been launched.
"""
import sys

import numpy as np
from scipy.optimize import brentq

from . import evolve as E, fits as Q, frequency as F, moments as M, static as S
from .study_c import DATA, load, modes, poles, save

MU = 1.026646748855                                                         # clock ratio of the pilot (WH 2.005 to GS 0.47716923)
PILOT = (np.array([0., 13.28349383248, 26.48503367932])/MU, np.array([.30241223452, .39902638321, .29856138227]))


def three_copies(z0, z1):
    """Shortest three-copy filter that cancels two frequencies: first solution of the two complex equations."""
    def weights(u, t):
        a = np.array([[1, 1, 1], *(np.real(np.exp(1j*z*np.array([0, u, t]))) for z in (z0, z1))])
        return np.linalg.solve(a, [1, 0, 0])

    def rest(p):
        d = np.array([0, *p])
        return [np.imag(np.exp(1j*z*d)) @ weights(*p) for z in (z0, z1)]
    from scipy.optimize import fsolve
    best = None
    for t in np.arange(1.2, 2.6, .1)*np.pi/z1.real:
        for part in (.4, .5, .6):
            p, _, ok, _ = fsolve(rest, [part*t, t], full_output=True, xtol=1e-14)
            if ok == 1 and 0 < p[0] < p[1] and np.all(weights(*p) > 0) and (best is None or p[1] < best[0][-1] - 1e-6):
                best = (np.array([0, *p]), weights(*p))
    return best


def commensurate(delays, near=.04):
    """Step close to ``near`` on which all delays are multiples (error reported)."""
    n = np.arange(int(delays[-1]/near*.8), int(delays[-1]/near*1.25))
    h = delays[-1]/n
    off = np.max(np.abs(np.outer(1/h, delays) - np.rint(np.outer(1/h, delays))), axis=1)*h
    i = np.argmin(off + 1e-4*np.abs(h - near))
    return float(h[i]), float(off[i])


def record(obj, data, filt, t_end=520.):
    """Direct evolution with the copies launched one after the other; two grids, extrapolated."""
    h, off = commensurate(filt[0]) if len(filt[0]) > 1 else (.04, 0.)
    src, x_o = DATA[data]
    copies = tuple(zip(filt[0], filt[1]))
    t, y = E.evolve(obj, src, x_o, h, t_end, copies)
    _, y2 = E.evolve(obj, src, x_o, h/2, t_end, copies)
    n = min(len(y), (len(y2) + 1)//2)
    return t[:n], (4*y2[::2][:n] - y[:n])/3, off


def measured(t, y, z, a, b):
    """Complex amplitudes of the modes z from a least-squares fit in [a, b)."""
    sel = (t >= a) & (t < b)
    e = np.exp(-1j*np.outer(t[sel], z))
    m = np.concatenate((2*e.real, -2*e.imag), axis=1)
    c = np.linalg.lstsq(m, y[sel], rcond=None)[0]
    r = y[sel] - m @ c
    return c[:len(z)] + 1j*c[len(z):], float(r @ r)/float(y[sel] @ y[sel])


def single_mode_error(t, y, z, a, b):
    return measured(t, y, np.array([z]), a, b)[1]


def cmd_filters(_):
    """The pilot's filter from this study's poles, its zeros, and the shortest possible span for each throat."""
    out = {}
    for r0 in (2.005, 2.006, 2.01, 2.02, 2.05):
        z = poles(("WH", r0))
        d, a = three_copies(z[0], z[1])
        out[str(r0)] = {"slow_poles": [[q.real, q.imag] for q in z[:4]], "delays": d.tolist(), "weights": a.tolist(),
                        "factors": np.abs(M.factor(z[:4], d, a)).tolist(), "shortest_span_on_grid": M.minimum_span(z[:2], step=.05),
                        "half_period_of_slowest": np.pi/z[0].real}
        print(r0, d, a, out[str(r0)]["factors"], "linear programme", out[str(r0)]["shortest_span_on_grid"])
    print("pilot filter", PILOT, np.abs(M.factor(poles(("WH", 2.005))[:4], *PILOT)))
    save("b_filters", out)


def cmd_evolve(_):
    """Amplitudes predicted from residues times F against a direct evolution of the composite source (WH 2.005)."""
    out = {}
    for data in ("E0", "near"):
        z, amp = modes(("WH", 2.005), data)
        z, amp = z[:4], amp[:4]
        for label, filt in (("single", (np.zeros(1), np.ones(1))), ("designed", PILOT),
                            ("equal", (np.array([0., .5, 1.])*PILOT[0][-1], np.ones(3)/3))):
            t, y, off = record(("WH", 2.005), data, filt)
            got, rest = measured(t, y, z, 300., 519.)
            want = amp*M.factor(z, *filt)
            late, ring = (t >= 300) & (t < 480), (t >= 190) & (t < 300)
            out[f"{data} {label}"] = {
                "predicted": [[q.real, q.imag] for q in want], "measured": [[q.real, q.imag] for q in got], "unfiltered": np.abs(amp).tolist(),
                "difference_over_unfiltered": np.abs((got - want)/amp).tolist(), "fit_residual": rest, "delay_rounding": off,
                "late_norm2": float(np.sum(y[late]**2)), "ring_norm2": float(np.sum(y[ring]**2)), "total_norm2": float(np.sum(y**2)),
                "single_mode_error_late": single_mode_error(t, y, z[2], 300., 480.)}
            print(data, label, "|A| measured", np.abs(got), "predicted", np.abs(want), "diff/unfiltered", np.abs((got - want)/amp),
                  "one-mode error", f"{out[f'{data} {label}']['single_mode_error_late']:.2e}")
        # time after which the slow modes dominate the retained one
        for label, filt in (("single", (np.zeros(1), np.ones(1))), ("delays +1%", (PILOT[0]*1.01, PILOT[1])), ("delays -1%", (PILOT[0]*.99, PILOT[1]))):
            g = np.abs(amp*M.factor(z, *filt))
            f = lambda s: g[2]*np.exp(z[2].imag*s) - np.hypot(g[0]*np.exp(z[0].imag*s), g[1]*np.exp(z[1].imag*s))
            out[f"{data} crossover {label}"] = float(brentq(f, 0., 3000.)) if f(0.)*f(3000.) < 0 else None
            print("  crossover", label, out[f"{data} crossover {label}"])
    save("b_evolution", out)


def partner(filt, t_end=520.):
    """GS 0.47716923 with the E0 pulse of the pilot and the same copies on its own clock (delays x MU)."""
    obj = ("GS", .47716923)
    h = E.nested_step(obj, .05)
    r = [E.evolve(obj, DATA["E0"][0], 95., q, t_end) for q in (h, h/2)]
    n = min(len(r[0][1]), (len(r[1][1]) + 1)//2)
    f = Q.CubicSpline(r[0][0][:n], (4*r[1][1][::2][:n] - r[0][1][:n])/3)
    return lambda t: sum(a*np.where(t - d*MU >= 0, f(np.maximum(t - d*MU, 0)), 0.) for d, a in zip(*filt))


def cmd_jitter(_):
    """Late misfit between the composite WH and GS signals (statistic of the pilot) under errors of the filter."""
    t, y, _ = record(("WH", 2.005), "E0", (np.zeros(1), np.ones(1)))
    f = Q.CubicSpline(t, y)
    late, early = Q.window(300., 480.), Q.window(190., 300.)
    rng = np.random.default_rng(20261223)
    z = poles(("WH", 2.005))[:2]

    def case(filt):
        wh = lambda s: sum(a*np.where(s/MU - d >= 0, f(np.maximum(s/MU - d, 0)), 0.) for d, a in zip(*filt))
        gs = partner_cache(filt)
        m = Q.fit(wh, [gs], late)
        e = Q.fit(wh, [gs], early)
        return {"E_late": m[0]["E"], "k": m[0]["k"][0], "d": m[0]["d"], "minima": [[q["E"], q["d"], q["k"][0]] for q in m[:3]],
                "E_late_positive_gain": min((q["E"] for q in m if q["k"][0] > 0), default=None),
                "E_early_own_fit": e[0]["E"], "E_early_locked": Q.predict(wh, [gs], early, m[0]["d"], m[0]["k"]),
                "late_norm2": float(np.sum(wh(late)**2)), "factor": np.abs(M.factor(z, *filt)).tolist()}
    base = partner((np.zeros(1), np.ones(1)))
    partner_cache = lambda filt: (lambda s: sum(a*np.where(s - d*MU >= 0, base(np.maximum(s - d*MU, 0)), 0.) for d, a in zip(*filt)))
    single = case((np.zeros(1), np.ones(1)))
    out = {"single": single, "designed": case(PILOT), "equal": case((np.array([0., .5, 1.])*PILOT[0][-1], np.ones(3)/3)),
           "delays x0.99": case((PILOT[0]*.99, PILOT[1])), "delays x1.01": case((PILOT[0]*1.01, PILOT[1]))}
    # equal output norm: two copies half a period of the second mode apart, span and norm close to the designed filter
    for label, size in (("jitter 0.1%", .001), ("jitter 0.3%", .003), ("jitter 1%", .01)):
        e = []
        for _ in range(40):
            d = PILOT[0]*(1 + size*rng.standard_normal(3))
            a = PILOT[1]*(1 + size*rng.standard_normal(3))
            e.append(case((d - d[0], a/a.sum()))["E_late"])
        out[label] = {"median": float(np.median(e)), "90%": float(np.quantile(e, .9)), "largest": float(max(e))}
    for k, v in out.items():
        print(k, {q: (round(w, 6) if isinstance(w, float) else w) for q, w in v.items() if q != "minima"})
    save("b_jitter", out)


def cmd_withheld(_):
    """Throat 2.006 and the compact bump: the unchanged 2.005 filter against one redesigned from the new poles."""
    obj = ("WH", 2.006)
    z = poles(obj)[:4]
    new = three_copies(z[0], z[1])
    out = {}
    for data in ("E0", "near"):
        amp = F.amplitudes(obj, *DATA[data], poles(obj))[:4]
        for label, filt in (("single", (np.zeros(1), np.ones(1))), ("transferred", PILOT), ("redesigned", new)):
            want = amp*M.factor(z, *filt)
            sel = Q.window(300., 480., .1)
            model = 2*np.real(np.exp(-1j*np.outer(sel, z)) @ want)
            one = 2*np.real(np.exp(-1j*sel*z[2]))
            two = 2*np.imag(np.exp(-1j*sel*z[2]))
            c = np.linalg.lstsq(np.stack((one, two), 1), model, rcond=None)[0]
            predicted = float(np.sum((model - np.stack((one, two), 1) @ c)**2)/np.sum(model**2))
            t, y, off = record(obj, data, filt)
            got, _ = measured(t, y, z, 300., 519.)
            out[f"{data} {label}"] = {"slow_amplitudes_predicted": np.abs(want[:2]).tolist(), "slow_amplitudes_measured": np.abs(got[:2]).tolist(),
                                      "one_mode_error_predicted": predicted, "one_mode_error_measured": single_mode_error(t, y, z[2], 300., 480.),
                                      "delay_rounding": off}
            print(data, label, out[f"{data} {label}"])
    save("b_withheld", out)


def cmd_dual(_):
    """The same mixture on the source side: with a composite pulse a single taper returns B at WH 2.0005.

    The taper starts 175 M after the launch of the last copy and ends at 504 M; the time origin of the first moment
    moves by the mean delay.
    """
    obj = ("WH", 2.0005)
    z = poles(obj)[0]
    b, _ = S.response(obj)
    n, c = M.data_integrals(*DATA["E0"])
    half = np.pi/z.real
    p = np.exp(-z.imag*half)
    out = {}
    for label, d, a in (("single pulse", [0.], [1.]), ("two pulses", [0., half], [p, 1.]), ("three pulses", [0., half, 2*half], [p*p, 2*p, 1.])):
        a = np.array(a)/sum(a)
        values = []
        for k in (512, 1024):                                                 # half a period is a multiple of the step
            h = half/k
            t, y, _ = E.evolve_residual(obj, DATA["E0"][0], 95., h, 520.)
            full = sum(q*np.concatenate((np.zeros(int(round(s/h))), y))[:len(y)] for q, s in zip(a, d))
            e = np.rint(504/h)*h
            dl, w = M.kaiser_weights(h, e - np.rint((329 - d[-1])/h)*h, e, 28.)
            m0, m1 = M.averaged_integrals(t, full, e, dl, w, c - float(a @ np.array(d)))
            values.append([m0/n, -m1/n])
        v = (4*np.array(values[1]) - np.array(values[0]))/3
        out[label] = {"M0": v[0], "M1": v[1], "B": b, "delays": list(map(float, d)), "weights": a.tolist()}
        print(label, v, "B", b)
    save("b_dual", out)


def cmd_histories(_):
    """Which source histories hide the two slow modes?  Factors and predicted late signal (residues) at WH 2.005, E0 pulse."""
    z, amp = modes(("WH", 2.005), "E0")
    z, amp = z[:4], amp[:4]
    t = Q.window(300., 480., .1)
    wave = np.exp(-1j*np.outer(t, z))

    mix = {"single pulse": (np.zeros(1), np.ones(1)), "three copies (designed)": PILOT}
    for span in (26., 30., 40., 60.):
        mix[f"smooth nonnegative, {span:g} M"] = M.smooth_mixture(z[:2], span, step=.25)
    d = np.arange(0., 200.01, .05)
    for sigma in (2., 5., 10.):
        mix[f"Gaussian envelope, sigma {sigma:g} M"] = (d[d <= 12*sigma], np.exp(-.5*(d[d <= 12*sigma]/sigma - 6)**2))
    for tau in (5., 20.):
        mix[f"exponential decay, tau {tau:g} M"] = (d, np.exp(-d/tau))
    for k in (0, 1):
        length = 2*np.pi/z[k].real
        q = np.arange(400)/400*length
        mix[f"constant for one period of slow mode {k + 1} ({length:.1f} M)"] = (q, np.ones(400))
    out = {}
    base = float(np.sum((2*np.real(wave @ amp))**2))
    for label, (d, a) in mix.items():
        a = np.asarray(a)/np.sum(a)
        f = M.factor(z, d, a)
        y = 2*np.real(wave @ (amp*f))
        c = np.stack((wave[:, 2].real, wave[:, 2].imag), 1)
        r = y - c @ np.linalg.lstsq(c, y, rcond=None)[0]
        out[label] = {"factors": np.abs(f).tolist(), "span": float(d[-1]), "one_mode_error": float(r @ r)/float(y @ y),
                      "late_norm2_over_single": float(y @ y)/base, "slow_over_retained": float(max(abs(f[0]), abs(f[1]))/abs(f[2]))}
        print(f"{label:48s} |F| " + " ".join(f"{abs(v):.1e}" for v in f) + f"  one-mode error {out[label]['one_mode_error']:.1e}  late norm2 {out[label]['late_norm2_over_single']:.1e}")
    # how well must the duration of a steady source be tuned?
    length = np.arange(10., 45.01, .05)
    error = []
    for v in length:
        y = 2*np.real(wave @ (amp*(np.exp(1j*z*v) - 1)/(1j*z*v)))
        c = np.stack((wave[:, 2].real, wave[:, 2].imag), 1)
        r = y - c @ np.linalg.lstsq(c, y, rcond=None)[0]
        error.append(float(r @ r)/float(y @ y))
    error = np.array(error)
    out["steady source"] = {"duration": length.tolist(), "one_mode_error": error.tolist()}
    i = error.argmin()
    below = length[error < .05]
    print("steady source: best duration", length[i], "error", error[i], "error below 5 % between", below.min(), below.max())
    save("b_histories", out)


def cmd_whole(_):
    """The composite WH and GS signals over the whole record, not only its late part; norms of signal and difference apart."""
    t, y, _ = record(("WH", 2.005), "E0", (np.zeros(1), np.ones(1)))
    f, base = Q.CubicSpline(t, y), partner((np.zeros(1), np.ones(1)))
    out = {}
    for label, filt in (("single", (np.zeros(1), np.ones(1))), ("designed", PILOT)):
        wh = lambda s: sum(a*np.where(s/MU - d >= 0, f(np.maximum(s/MU - d, 0)), 0.) for d, a in zip(*filt))
        gs = lambda s: sum(a*np.where(s - d*MU >= 0, base(np.maximum(s - d*MU, 0)), 0.) for d, a in zip(*filt))
        row = {}
        for part, (a, b) in dict(whole=(110., 480.), early=(110., 300.), late=(300., 480.)).items():
            w = Q.window(a, b)
            r = Q.fit(wh, [gs], w)[0]
            row[part] = {"E": r["E"], "k": r["k"][0], "d": r["d"], "signal_norm2": float(np.sum(wh(w)**2)*Q.STEP), "difference_norm2": float(r["E"]*np.sum(wh(w)**2)*Q.STEP)}
        out[label] = row
        print(label, row)
    save("b_whole", out)


if __name__ == "__main__":
    globals()["cmd_" + sys.argv[1]](sys.argv[2] if len(sys.argv) > 2 else None)
