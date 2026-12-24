"""What a resonance does to the phase of an inspiral, and how far estimates of the coupling by overlap integrals are off.

    python inspiral.py

A binary that spirals in through the resonance of a quadrupole mode loses energy to it.  Newtonian orbit, quadrupole radiation, narrow line, companion of the mass q M:

    |change of the orbital phase| = (5 pi^2/1024) (R/M)^5 Q^2/(w^2 q(1 + q)) = (75 pi/4096) Lambda_2 phi/(q(1 + q)).

Q: overlap of the mode with r^2 Y, w: frequency in units of (M/R^3)^(1/2), displacement normalised to M R^2 (Lai 1994).  phi: part of the static response, k_2 phi = (2 pi/5) Q^2/w^2.
Estimates for interface modes take w and Q from a star whose gravitational field does not answer (Counsell et al. 2025), or the displacement of the complete star and an integral over it with the tidal field r^2 Y
(Miao et al., arXiv:2305.08401; Pereira et al., arXiv:2504.16911).  Here phi comes from the complete response, and once more from the damping of the mode: 90 gamma/(w^6 T B).
Zhong et al. (arXiv:2611.22417) take Q from the scattering of waves by the complete star; without the tail factor T in the relation between a wave far away and the field near the star, their Q^2 is T(w) times that of phi."""
import time
from concurrent.futures import ProcessPoolExecutor

import store                                                                 # noqa: F401  before numpy
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from bodies import KM, PAIRS, SATURATION, SECOND, matched, of_mass
from fluid import MATTER, Fluid, Hybrid, Star, find, modes, poles, static_response, tail
from newton import two_layers, weak
from store import WORKERS, save


def shift(Lambda, part, q=1.):
    """Change of the orbital phase by the resonance of one star, in radians."""
    return 75*np.pi/4096*Lambda*np.asarray(part)/(q*(1 + q))


def disturbance(star, x, l, tol, full=False):
    """The solution regular at the centre for w^2 = x M/R^3 without change of the metric: change of the pressure at the surface (scaled), and with full the overlap with r^l Y and the norm.

    X = e^Lambda r^2 xi^r and H = delta p/(rho + p) obey X' = -e^Lambda r^2 (H - Phi' xi^r)/c^2 + l(l+1) e^Lambda V, H' = w^2 e^(Lambda - 2 Phi) X/r^2 with V = e^(2 Phi) H/w^2; at a jump X and the change of the pressure of the displaced matter are continuous (slow conversion)."""
    M, R = star.mass, star.radius
    w2, at_surface = x*M/R**3, .5*np.log(1 - 2*M/R)
    p0, rho0, _ = (float(v) for v in star.matter(np.array(star.centre)))

    def rate(r, y, law):
        h, m, X, H = y[:4]
        p, rho, c2 = (float(v) for v in law(np.array(max(h, 0.))))
        e2 = 1/(1 - 2*m/r)
        e, g, phi = np.sqrt(e2), e2*(m + 4*np.pi*r**3*p)/r**2, at_surface - h
        V = np.exp(2*phi)*H/w2
        return [-g, 4*np.pi*r*r*rho, (g*X - e*r*r*H)/c2 + l*(l + 1)*e*V, w2*np.exp(-2*phi)*e*X/r**2,
                np.exp(phi)*(rho + p)*l*r**l*(X/r + (l + 1)*e*V), e*np.exp(-phi)*(rho + p)*(X**2/r**2 + l*(l + 1)*V**2)]
    a = 1e-3*R
    y = [star.centre - 2*np.pi/3*(rho0 + 3*p0)*a*a, 4*np.pi/3*rho0*a**3, l*np.exp(2*(at_surface - star.centre))/w2*(a/R)**(l + 1)*R, (a/R)**l, 0., 0.]
    ends = [a] + [m for m in star.marks if m > a] + [R]
    for i, (u, v) in enumerate(zip(ends[:-1], ends[1:])):
        law = star.law((u + v)/2)
        if i:
            old = star.law((ends[i-1] + u)/2)
            (p, r1, _), (_, r2, _) = ([float(q) for q in k(np.array(max(y[0], 0.)))] for k in (old, law))
            fall = np.sqrt(1/(1 - 2*y[1]/u))*(y[1] + 4*np.pi*u**3*p)/u**4*y[2]                                        # Phi' xi^r
            y[3] = (r1 + p)/(r2 + p)*(y[3] - fall) + fall
        end = v*(1 - 1e-7) if v == R and star.matter.soft else v
        s = solve_ivp(rate, (u, end), y, method="DOP853", rtol=tol, atol=1e-13, args=(law,))
        if not s.success:
            raise RuntimeError(s.message)
        y = list(s.y[:, -1])
    fall = M/R**4*y[2]/np.sqrt(1 - 2*M/R)
    f = (y[3] - fall)/(abs(y[3]) + abs(fall))
    return (f, y[4], y[5]) if full else f


def fixed(star, low, high, n=26, l=2):
    """Modes with the field held fixed and w^2 between low and high (units M/R^3): pairs w^2, Q^2."""
    x = np.geomspace(low, high, n)
    f = [disturbance(star, q, l, 1e-6) for q in x]
    out = []
    for i in range(n - 1):
        if f[i]*f[i+1] < 0:
            z = brentq(lambda q: disturbance(star, q, l, 1e-9), x[i], x[i+1], xtol=1e-9)
            _, Q, norm = disturbance(star, z, l, 1e-9, True)
            out.append((z, Q**2/(star.mass*star.radius**(2*l - 2)*norm)))
    return np.array(out)


def one(args):
    low, density, jump, v2 = args
    try:
        s = of_mass(Hybrid.at(MATTER[low], density*SATURATION, jump, v2), 1.4)
    except ValueError:
        return None                                                          # no star of this mass has a core
    p, unit, hertz = Fluid(s, 2, 16), s.c**1.5, SECOND/1.4/2/np.pi
    Lambda = float(static_response(p.static(), 2, p.R))/18
    w, b = poles(p, 2.4*s.c, .02*unit)
    f = int(np.argmax(b/w**2))                                               # the main mode
    k = max((i for i in range(len(w)) if i != f and w[i] < 2.2*w[f]), key=lambda i: b[i]/w[i]**2)                                                  # the interface mode; pressure modes lie above 2.5 w[f]
    w, share = w[[k, f]], (b/w**2)[[k, f]]/18/Lambda                         # part of the static response
    x = (w/unit)**2
    got = fixed(s, .6*x.min(), 2.3*x.max())
    size = 5*np.pi**2/1024/s.c**5*got[:, 1]/got[:, 0]/2
    main = int(np.argmax(size))
    a, b = min((i for i in range(len(size)) if i != main), key=lambda i: abs(np.log(got[i, 0]/x[0]))), main
    z, part, _ = modes(Fluid(s, 2), 1.6*w.max(), .6*w.min())
    j = [int(np.argmin(np.abs(z.real - v))) for v in w]
    return dict(envelope=low, density=density, jump=jump, v2=v2, c=s.c, km=1.4*KM/s.c, core=s.marks[0]/s.radius, Lambda=Lambda, hertz=(w*hertz).tolist(), part=share.tolist(),
                part_from_damping=part[j].tolist(), shift=shift(Lambda, share).tolist(), fixed_hertz=(np.sqrt(got[[a, b], 0])*unit*hertz).tolist(), fixed_shift=size[[a, b]].tolist())


class Stiffer:
    """Matter `low` up to the enthalpy h0, above it a polytrope in the baryon density with the exponent g."""

    def __init__(self, low, h0, g):
        self.low, self.h0, self.g, self.soft = low, h0, g, low.soft
        self.p0, rho, _ = (float(v) for v in low(np.array(h0)))
        self.w0, self.breaks = rho + self.p0, tuple(b for b in low.breaks if b < h0) + (h0,)

    def core(self, h):
        up = np.asarray(h, float) - self.h0
        x = (1 + np.expm1(up)*(self.g - 1)*self.w0/(self.g*self.p0))**(1/(self.g - 1))                       # baryon density over the one at h0
        p, w = self.p0*x**self.g, self.w0*x*np.exp(up)
        return p, w - p, self.g*p/w

    def near(self, h):
        return self.core if h > self.h0 else self.low.near(h)

    def __call__(self, h):
        h = np.asarray(h, float)
        return tuple(np.where(h > self.h0, x, y) for x, y in zip(self.core(np.maximum(h, self.h0)), self.low(np.minimum(h, self.h0))))


# arXiv:2504.16911: hybrid stars with n_q/n_h - 1 = 0.1, 0.2, ..., 0.9, read from its figures 2 to 5 (two digits, overlaps to about 0.002; None: hidden behind another point).  Interface mode: phase shift of the waves in
# radians, frequency, damping time in seconds, overlap; f mode: phase shift, overlap.  Companion of 1.4 solar masses.
PUBLISHED = {1.4: dict(phase=[13.5, 2.1e-4, .19, 1.6e-3, .010, .11, .31, .48, .61], hertz=[None, None, None, None, None, 1417, 1526, 1630, 1722], time=[7.3e7, 1.2e6, 6.1e4, 5.4e3, 750, 170, 56, 27, 17],
                       main=[88, 95, 86, 81, 77, 64, 57, 48, 40], overlap=[.081, .003, .015, .000, .004, .017, .033, .047, .058], overlap_main=[.616, .616, .614, .610, .605, .600, .593, .587, .583]),
             1.8: dict(phase=[3.7e-3, .21, .10, .16, .11, .11, .15, .11, .14], hertz=[590, 818, 991, 1135, 1261, 1366, 1459, 1547, 1625], time=[1.06e7, 2.6e5, 2.7e4, 6.1e3, 2.4e3, 1.3e3, 880, 720, 730],
                       main=[34, 32, 27, 24, 21, 17, 14.5, 12.6, 11.3], overlap=[.002, .037, .020, .030, .032, .034, .045, .041, .053], overlap_main=[.723, .719, .714, .711, .708, .707, .707, .707, .711]),
             2.0: dict(phase=[.041, .086, .20, .16, .21, .16, .20, .15, .22], hertz=[576, 797, 964, 1101, 1214, 1316, 1402, 1482, 1552], time=[2.5e7, 1.5e6, 9.9e4, 2.6e4, 1.2e4, 9.2e3, 9.4e3, 1.45e4, 1.8e5],
                       main=[23, 21.5, 18, 15, 12.5, 11.2, 9.7, 8.0, 6.8], overlap=[.011, .022, .041, .043, .056, .055, .068, .065, .085], overlap_main=[.778, .772, .769, .767, .767, .769, .772, .776, .783])}


class Energy:
    """p = K rho^g with the energy density rho; scale = K^(-1/(g - 1)).  The polytropes of the other folders have the rest-mass density in its place."""
    breaks, soft = (), True

    def __init__(self, g, scale):
        self.g, self.scale = g, scale

    def __call__(self, h):
        q = np.expm1(np.maximum(h, 0.)*(self.g - 1)/self.g)                  # p/rho
        rho = self.scale*q**(1/(self.g - 1))
        return q*rho, rho, self.g*q


# Read from figure 5 of arXiv:2611.22417 (to about 0.5 Hz and 2 per cent): frequency of the interface mode and phase of the waves, for a relative jump of the energy density of 0.2, 0.25 ... 0.6 at 400 MeV/fm^3,
# c_s^2 = 0.6 in the core and 1.4 solar masses.  K is not given there: found here from the nine frequencies.
SCATTERED = {1.9: dict(hertz=[834, 934, 1027, 1114, 1195, 1270, 1341, 1407, 1469], phase=[0.00832, 0.0245, 0.0653, 0.146, 0.263, 0.394, 0.507, 0.582, 0.624], scale=.01469),
             2.: dict(hertz=[828, 925, 1016, 1103, 1186, 1264, 1337, 1404, 1468], phase=[0.00279, 0.00841, 0.026, 0.0733, 0.168, 0.299, 0.437, 0.556, 0.624], scale=.01091)}


def lagrange(x, f, q):
    return sum(f[i]*np.prod([(q - x[j])/(x[i] - x[j]) for j in range(len(x)) if j != i]) for i in range(len(x)))


def scattered(g, scale, jump):
    low = Energy(g, scale)
    ht = brentq(lambda h: float(low(np.array(h))[1])*1.98841e33/(6.6743e-8*1.98841e33/2.99792458e10**2)**3 - 400*1.602176634e33/2.99792458e10**2, 1e-4, 1., xtol=1e-14)
    return of_mass(Hybrid(low, ht, jump, .6), 1.4)


def interface_hertz(args):
    s = scattered(*args)
    p = Fluid(s, 2, 14)
    w, b = poles(p, 2.4*s.c, .02*s.c**1.5)
    f = w[int(np.argmax(b/w**2))]
    k = max((j for j in range(len(w)) if w[j] < .98*f), key=lambda j: b[j]/w[j]**2)
    return float(w[k]*SECOND/1.4/2/np.pi)


def one_scattered(args):
    g, scale, i = args
    s, second, seen = scattered(g, scale, .2 + .05*i), 1.4/SECOND, SCATTERED[g]
    f = Fluid(s, 2, 24)
    z, part, B = modes(f, 2.2*s.c**1.5)
    main = int(np.argmax(part))
    k = max((j for j in range(len(z)) if z[j].real < .98*z[main].real), key=lambda j: part[j])
    phase = float(2*shift(B/18, part[k]))
    return dict(g=g, jump=.2 + .05*i, km=s.radius*KM, core=s.marks[0]/s.radius, Lambda=B/18, hertz=[z[k].real/second/2/np.pi, seen["hertz"][i]], width_hertz=-z[k].imag/second/2/np.pi, part=float(part[k]), phase=[phase, seen["phase"][i]],
                tail=float(tail(z[k].real)), over_tail=seen["phase"][i]/phase/float(tail(z[k].real)), overlap=abs(overlap(f, z[k].real, 1, -1)), needed=float(np.sqrt(phase/(5*np.pi**2/1024*s.c**-2/z[k].real**2))))


def overlap(p, w, k, j, l=2):
    """1/(M R^l) int (rho + p) e^(Lambda + k Phi) xi . grad(r^l Y) of the displacement at the real frequency w, with int (rho + p) e^(Lambda + j Phi) xi^2 = M R^2.  Power of the lapse: in the kinetic energy j = -1, in the
    coupling k = 1 (sqrt(-g) alone); arXiv:2305.08401 has k = j = -1, arXiv:2504.16911 k = j = 0."""
    M, n = p.A - w*w*p.B, len(p.psi)
    M[p.free], M[p.free, -n:] = 0., p.psi
    one = np.zeros(len(M))
    one[p.free] = 1.
    size = np.max(np.abs(M), 0)
    y = np.linalg.solve(M/size, one)/size
    W, V, r = y[2::4], y[3::4], p.r
    line = np.concatenate([np.concatenate([[0.], np.linalg.solve(D[1:, 1:].T, np.eye(p.n)[-1])])*dr for D, dr in p.pieces])                    # weights of int dr
    e2, phi = 1/(1 - 2*np.divide(p.m, r, out=np.zeros_like(r), where=r > 0)), .5*np.log(1 - 2/p.R) - p.h
    d = line*(p.rho + p.p)*np.sqrt(e2)*r**(2*l)
    norm = np.sum(d*np.exp(j*phi)*(W**2 + l*(l + 1)*V**2))/p.R**2
    return float(np.sum(d*np.exp(k*phi)*(l*W/np.sqrt(e2) - l*(l + 1)*V))/p.R**l/np.sqrt(norm))


def one_published(args):
    """The same star: SLy up to 0.21 baryons per fm^3, exponent 4.5 up to the pressure 6.71e34 dyn/cm^2, then the jump and c_s = 1."""
    mass, i = args
    unit = 1.98841e33/(6.6743e-8*1.98841e33/2.99792458e10**2)**3             # g/cm^3
    sly, pressure = MATTER["SLy"], lambda m, p: brentq(lambda h: float(m(np.array(h))[0]) - p/2.99792458e10**2/unit, 1e-3, 1., xtol=1e-14)
    low = Stiffer(sly, pressure(sly, 10**34.384*(.21*1.67493e15/10**14.7)**3.005), 4.5)
    ht, jump = pressure(low, 6.71e34), (i + 1)/10
    p, rho, _ = (float(v) for v in low(np.array(ht)))
    s = of_mass(Hybrid(low, ht, (1 + p/rho)*jump, 1.), mass)                  # jump of the energy density from that of the baryon density at equal chemical potential
    f, second, q = Fluid(s, 2, 24), mass/SECOND, 1.4/mass
    z, part, B = modes(f, 2.2*s.c**1.5)
    main = int(np.argmax(part))
    k = max((j for j in range(len(z)) if z[j].real < .98*z[main].real), key=lambda j: part[j])                                                    # the interface mode lies below the f mode in all these stars
    w, b = poles(f, 2.4*s.c, .02*s.c**1.5)
    residue = (b/w**2/static_response(f.static(), 2, f.R))[[int(np.argmin(np.abs(w - z[j].real))) for j in (k, main)]]
    lapse = {name: [abs(overlap(f, z[m].real, *kj)) for m in (k, main)] for name, kj in (("current", (1, -1)), ("theirs", (0, 0)), ("both kinetic", (-1, -1)))}
    size = 5*np.pi**2/512/s.c**5/(z[[k, main]].real**2/s.c**3)/(q*(1 + q))    # phase of the waves = this times the overlap squared
    seen = {x: v[i] for x, v in PUBLISHED[mass].items()}
    w = 2*np.pi*(seen["hertz"] or z[k].real/second/2/np.pi)*second           # published frequency
    return dict(mass=mass, jump=jump, km=s.radius*KM, core=s.marks[0]/s.radius, transition=rho*unit/SATURATION, Lambda=B/18, hertz=(z[[k, main]].real/second/2/np.pi).tolist(), time=(-second/z[[k, main]].imag).tolist(),
                part=part[[k, main]].tolist(), part_from_residue=residue.tolist(), phase=(2*shift(B/18, part[[k, main]], q)).tolist(), overlap=dict(lapse, needed=np.sqrt(2*shift(B/18, part[[k, main]], q)/size).tolist()), phase_with_their_weight=(size*np.square(lapse["theirs"])).tolist(),
                published=seen, phase_from_published_time=float(2*shift(5*second/seen["time"]/(w**6*tail(w)), 1., q)))


def answer(x, w, b, B):
    """B(x)/B(0) at the frequency x and its first two derivatives.  B(x) = B + sum of b_j x^2/(w_j^2 (w_j^2 - x^2)): in compact stars the terms b_j/w_j^2 alone add up to a few per cent more than B."""
    d = w**2 - np.square(x)[..., None]
    return 1 + np.sum(b*np.square(x)[..., None]/w**2/d, -1)/B, np.sum(2*b*x[..., None]/d**2, -1)/B, np.sum(b*(2/d**2 + 8*np.square(x)[..., None]/d**3), -1)/B


def advance(end, w, b, B, q=1.):
    """Phase of the waves, in radians, that the tide in one star (mass 1, companion q) takes from an inspiral up to the orbital frequency end, below the resonances: Newtonian orbit, quadrupole radiation of orbit and star, first order
    in the response.  Lagrangian of a circular orbit: mu a^2 W^2/2 + q/a + (B/12) (q^2/a^6) (1/4 + 3/4 B(2W)/B(0)).  For a constant response this is the known 39/2 term."""
    y, v = np.polynomial.legendre.leggauss(80)
    y, v = end**(1/3)*(1 + y)/2, end**(1/3)*v/2                              # orbital frequency W = y^3
    W, m, mu, k = y**3, 1 + q, q/(1 + q), B/12
    f, f1, f2 = answer(2*W, w, b, B)
    g, g1, g2 = 1/4 + 3/4*f, 3/2*f1, 3*f2                                    # derivatives by W
    energy = k*q*q/m**2*W*(12*W**2*g + 8*W**3*g1 + W**4*g2)/(-mu*m**(2/3)*W**(-1/3)/3)                                                      # change of dE/dW over dE/dW
    flux = 4*k*q*(W**2/m)**(5/3)*(2*g + f/mu)
    return float(np.sum(v*3*y**2*2*W*5/96*W**(-11/3)/(mu*m**(2/3))*(energy - flux)))


def pairs():
    """The matched pairs as partners in a binary of equal masses, tides raised with twice the orbital frequency: resonances over the frequency at contact, (M/R^3)^(1/2) with the radius of each star, the response of the
    star with a jump over that of its smooth partner at some distances (in radii of the smooth star), below the resonances, and the phase that the tides in both stars of the binary take from the waves up to there: for two smooth
    stars, and how much it is off for two stars with a jump, slow and rapid conversion."""
    rows, distance = [], [6., 4., 3., 2.5, 2.]
    for name in PAIRS:
        smooth, jump = matched(name)
        out = []
        for s, tau in ((smooth, np.inf), (jump, np.inf), (jump, 0)):
            p = Fluid(s, 2, 16, tau=tau)
            out.append((*poles(p, 2.4*s.c, .02*s.c**1.5), static_response(p.static(), 2, p.R)))
        x, (w, b, _), (v, a, _) = smooth.c**1.5*(np.array(distance)/2)**-1.5, *out[:2]
        phase = [[2*advance(q/2, *o) for q in x[2:4]] for o in out]
        rows.append(dict(pair=name, over_contact=[np.sort(w[np.argsort(-b/w**2)[:1]]/smooth.c**1.5).tolist(), np.sort(v[np.argsort(-a/v**2)[:2]]/jump.c**1.5).tolist()], distance=distance,
                         response=(answer(x, *out[1])[0]/answer(x, *out[0])[0]*out[1][2]/out[0][2] - 1).tolist(), phase_up_to=distance[2:4], phase=phase[0], phase_off_slow=[p - q for p, q in zip(phase[1], phase[0])], phase_off_rapid=[p - q for p, q in zip(phase[2], phase[0])]))
        r = rows[-1]
        print(f"{name}: resonances over the frequency at contact: smooth {np.round(r['over_contact'][0], 3)}, with a jump {np.round(r['over_contact'][1], 3)}; response with a jump over smooth - 1 at the distances {distance} R:", " ".join(f"{q:+.1e}" for q in r["response"]),
              f"; phase by the tides up to {distance[2:4]} R:", " ".join(f"{q:.4f}" for q in r["phase"]), "with a jump", " ".join(f"{q:+.1e}" for q in r["phase_off_slow"]), ", rapid", " ".join(f"{q:+.1e}" for q in r["phase_off_rapid"]))
    return rows


def checks():
    out = {}
    s = find(MATTER["n=1"], .1461)                                           # the star BU0: rest-mass polytrope, 1.4 solar masses, 14.15 km
    hertz = SECOND/1.4/2/np.pi
    got = fixed(s, .5, 12.)
    z, part, _ = modes(Fluid(s, 2, 24))
    out["polytrope"] = dict(c=s.c, fixed_hertz=(np.sqrt(got[:, 0])*s.c**1.5*hertz).tolist(), hertz=(z.real*hertz)[:2].tolist(), part=part[:2].tolist(), fixed_ratio=float(got[1, 1]/got[1, 0]/(got[0, 1]/got[0, 0])))
    print("polytrope of 1.4 solar masses and 14.15 km, f and p mode: field fixed", np.round(out["polytrope"]["fixed_hertz"], 1), "Hz (published 1884 +- 40 and 1890), complete", np.round(out["polytrope"]["hertz"], 1), "Hz (published 1601 +- 30 and 1586)")
    out["two layers"] = []
    for a, jump in ((.6, .5), (.8, 1.)):                                     # weak gravity against the closed problem of two layers
        body = lambda q, h=1e-3, jump=jump: Star(Hybrid(MATTER["uniform"], q*h, jump, np.inf), h, 1e-12)                                              # noqa: E731
        s = body(brentq(lambda q: body(q).marks[0]/body(q).radius - a, .05, .98))                                                                     # noqa: B023
        got = fixed(s, .05, 5.)
        w2, part = two_layers(a, jump, 2, 0)
        strength, w2 = part*w2, w2*3/(1 + jump*a**3)
        out["two layers"].append(dict(c=s.c, core=a, jump=jump, w2=got[:, 0].tolist(), w2_layers=w2.tolist(), ratio=float(got[0, 1]/got[1, 1]), ratio_layers=float(strength[0]/strength[1])))
        print(f"two uniform layers, core {a} R, jump {jump}, M/R {s.c:.4f}: w^2 over that of the closed problem", (got[:, 0]/w2).round(5), f", ratio of Q^2 {out['two layers'][-1]['ratio']:.5f} against {out['two layers'][-1]['ratio_layers']:.5f}")
    return out


if __name__ == "__main__":
    t0 = time.time()
    out = dict(checks=checks(), pairs=pairs(), overstated_for_two_layers=float((weak(.7265, 2, 0)/weak(.7265, 2))**2))
    with ProcessPoolExecutor(WORKERS) as pool:
        out["stars"] = [r for r in pool.map(one, [(low, density, jump, 1.) for low in ("SLy", "MPA1", "ALF2", "H4", "MS1") for density in (1.5, 2., 2.5) for jump in (.2, .5, 1.)]) if r]
    for r in out["stars"]:
        r["overstated"] = [a/b for a, b in zip(r["fixed_shift"], r["shift"])]
        print(f"{r['envelope']:5s} {r['density']} jump {r['jump']}: M/R {r['c']:.4f}, core {r['core']:.3f} R, Lambda {r['Lambda']:.1f}; interface mode {r['hertz'][0]:.0f} Hz, part {r['part'][0]:.5f} (from its damping {r['part_from_damping'][0]:.5f}), phase {r['shift'][0]:.5f};",
              f"field fixed {r['fixed_hertz'][0]:.0f} Hz, {r['fixed_shift'][0]:.5f}: {r['overstated'][0]:.2f} times as much; f mode {r['overstated'][1]:.2f} times")
    with ProcessPoolExecutor(WORKERS) as pool:
        out["published"] = list(pool.map(one_published, [(mass, i) for mass in PUBLISHED for i in range(9)]))
        out["scattered"] = []
        for g, seen in SCATTERED.items():
            x = np.linspace(.99, 1.01, 5)                                     # K from the nine frequencies: least squares, each frequency interpolated between five values of K
            f = np.array(list(pool.map(interface_hertz, [(g, seen["scale"]*q, .2 + .05*i) for q in x for i in range(9)]))).reshape(5, 9)
            fine = np.linspace(x[0], x[-1], 3001)
            miss = np.array([np.sum((np.array([lagrange(x, f[:, i], q) for i in range(9)]) - seen["hertz"])**2) for q in fine])
            out["scattered"] += list(pool.map(one_scattered, [(g, float(seen["scale"]*fine[np.argmin(miss)]), i) for i in range(9)]))
    for g in SCATTERED:
        r = [q for q in out["scattered"] if q["g"] == g]
        h, d = np.array([q["hertz"] for q in r]), np.array([q["over_tail"] for q in r])
        print(f"arXiv:2611.22417, exponent {g}, nine stars, {r[0]['km']:.2f} to {r[-1]['km']:.2f} km: frequencies {h[0, 0]:.1f} to {h[-1, 0]:.1f} Hz, published ones differ by at most {np.max(np.abs(h[:, 0] - h[:, 1])):.1f} Hz;"
              f" phase of the waves {r[0]['phase'][0]:.3g} to {r[-1]['phase'][0]:.3g}, published over calculated {r[0]['phase'][1]/r[0]['phase'][0]:.3f} to {r[-1]['phase'][1]/r[-1]['phase'][0]:.3f}, over the tail factor {d.min():.3f} to {d.max():.3f}")
    for r in out["published"]:
        print(f"arXiv:2504.16911, {r['mass']} solar masses, n_q/n_h - 1 = {r['jump']:.1f} (transition {r['transition']:.3f}, core {r['core']:.3f} R, Lambda {r['Lambda']:.1f}): interface mode {r['hertz'][0]:.0f} Hz, {r['time'][0]:.3g} s"
              f" (published {r['published']['hertz']}, {r['published']['time']:.3g}); part {r['part'][0]:.3g} (from the residue {r['part_from_residue'][0]:.3g}); phase of the waves {r['phase'][0]:.3g}, from the published damping time"
              f" {r['phase_from_published_time']:.3g}, published {r['published']['phase']:.3g}; f mode {r['phase'][1]:.3g}, published {r['published']['main']:.3g};"
              f" overlap needed {r['overlap']['needed'][0]:.2g}, with the weight of the current {r['overlap']['current'][0]:.2g}, of 2504.16911 {r['overlap']['theirs'][0]:.2g}, of 2305.08401 {r['overlap']['both kinetic'][0]:.2g}")
    q = np.array([r["overlap"]["theirs"][1]/r["published"]["overlap_main"]*(r["mass"]/1.4)**.5 for r in out["published"]])
    print(f"arXiv:2504.16911, overlap of the f mode with the weight of its equation (2), here times (M/1.4)^(1/2) over published: {q.min():.4f} to {q.max():.4f} for {len(q)} stars")
    q = np.array([r["overlap"]["theirs"][0]/r["published"]["overlap"]*(r["mass"]/1.4)**.5 if r["published"]["overlap"] else np.inf for r in out["published"]])
    print(f"    the same for the interface mode: within 25 per cent for {np.sum(np.abs(q - 1) < .25)} of {len(q)}; the others:", ", ".join(f"{r['mass']} jump {r['jump']:.1f}: {v:.2g}" for r, v in zip(out["published"], q) if abs(v - 1) >= .25))
    q = np.array([r["overstated"] for r in out["stars"]])
    print(f"{len(q)} stars: with the field fixed the phase shift of the interface mode is {q[:, 0].min():.2f} to {q[:, 0].max():.2f} times that of the complete star, that of the f mode {q[:, 1].min():.2f} to {q[:, 1].max():.2f};  {time.time() - t0:.0f} s")
    save("inspiral", out)
