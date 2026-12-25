"""What limits the conversion of matter at a density jump, and how long it takes.  DERIVATION.md, section 2.  Units of this file: cm, g, s, MeV, K as stated.

One baryon that crosses the boundary gains the free energy A = dp [1/n]; the boundary lets J = A/R baryons through per area and time.  The converted column relieves the pressure, and that gives

    c(s) = 1/(1 + s tau),     tau = R/(g mu^2 [1/w]),     R = R_interface + R_strangeness + R_heat                         (resistances add up)

    R_strangeness = 1/(chi sqrt(D (s + G)))           strangeness diffuses away and is made by weak reactions at the rate G
    R_interface   = 4 pi^2 hbar^3/(p_F^2 T)           quasi-particles arrive at the boundary, the part T of them gets through: at best T = 1
    R_heat        = T dS^2/sqrt(kappa C s)            latent heat is conducted away

    python kinetics.py boundaries      the density jumps of the stars studied here in physical units
    python kinetics.py rates           times and converted parts against temperature, with the range of the uncertain inputs
    python kinetics.py strong          the boundary where one neutron becomes three quarks, cold, under oscillations of any strength
"""
import sys

import store                                                                 # noqa: F401  before numpy
import numpy as np

from bodies import KM, SATURATION, SECOND, matched, of_mass
from fluid import MATTER, Fluid, Hybrid
from store import load, save

LIGHT, HBARC, HBAR, MEV, KELVIN = 2.99792458e10, 197.3269804, 6.582119569e-22, 1.602176634e-6, 8.617333262e-11        # cm/s; MeV fm; MeV s; erg; MeV
DENSITY = 6.1765e17                                                          # c^6/(G^3 M^2) in g/cm^3 for the mass of the sun


# the boundary

def boundary(star, mass, name=""):
    """Local quantities at the density jump of a star of `mass` solar masses."""
    p = Fluid(star, 2)
    w = p.rho + p.p
    j = next(i*(p.n + 1) for i in range(1, len(p.pieces)) if abs(w[i*(p.n + 1)]/w[i*(p.n + 1) - 1] - 1) > 1e-6)
    low, high = sorted((w[j-1], w[j]))
    g = (p.m[j] + 4*np.pi*p.r[j]**3*p.p[j])/(p.r[j]**2*np.sqrt(1 - 2*p.m[j]/p.r[j]))
    mu = 930*np.exp(p.h[j])
    unit = DENSITY/mass**2
    return dict(name=name, mass=mass, R_km=p.R*mass*KM, c=star.c, r=p.r[j]/p.R, rho=[min(p.rho[j-1:j+1])*unit, max(p.rho[j-1:j+1])*unit], ratio=low/high, g=g*LIGHT*SECOND/mass, mu=mu,
                n=low*unit*LIGHT**2/MEV/mu*1e-39, lapse=float(np.sqrt((1 - 2/p.R)*np.exp(-2*p.h[j]))))


def candidates(only=None):
    """(name, star, mass)"""
    for name in ("polytrope", "crust", "heavy"):
        if only in (None, name):
            yield name, matched(name)[1], 1.4
    for low, mass in (("SLy", 1.4), ("SLy", 2.), ("H4", 1.4), ("H4", 2.), ("MS1", 2.)):
        name = f"2 n0, 0.8, {low}, {mass:g}"
        if only in (None, name):
            yield name, of_mass(Hybrid.at(MATTER[low], 2*SATURATION, .8, 1.), mass), mass


def boundaries():
    rows = []
    for name, star, mass in candidates():
        rows.append(boundary(star, mass, name))
        r = rows[-1]
        r["natural"] = natural(r)
        print(f"{name:18s} jump at {r['r']:.3f} R, {r['rho'][0]:.3g} -> {r['rho'][1]:.3g} g/cm3, w1/w2 {r['ratio']:.3f}, g {r['g']:.3g} cm/s2, c/g {1e6*LIGHT/r['g']:.0f} us, mu {r['mu']:.0f} MeV, n1 {r['n']:.3f}/fm3, lapse {r['lapse']:.3f}; every quasi-particle converts: tau = {1e6*r['natural']:.0f} us")
    return rows


# resistances in MeV s cm^2 per baryon^2, times in s

def time_of(R, b):
    """tau for the resistance R at the boundary b."""
    jump = (1 - b["ratio"])/(b["n"]*1e39*b["mu"])                            # [1/w] in cm^3/MeV
    return R/(b["g"]/LIGHT**2*b["mu"]**2*jump)


def fermi_momentum(b):
    """MeV; one kind of baryon with the density n1."""
    return HBARC*(3*np.pi**2*b["n"])**(1/3)


def interface(b, through=1.):
    """Every quasi-particle that hits the boundary passes with the probability `through`."""
    pf = fermi_momentum(b)/HBARC*1e13                                        # 1/cm
    return 4*np.pi**2*HBAR/pf**2/through


def natural(b):
    return time_of(interface(b), b)


def blocked(T, A=0., E0=100.):
    """Part of the neutrons that turn into three quarks at the boundary: the final states lie in the shell of the width of the temperature T (MeV) or of the affinity A (MeV); E0: scale of the matrix element."""
    return np.minimum(1., (A**2 + 4*np.pi**2*T**2)/(3*E0**2))


def strange(T, mu=400., alpha=.5):
    """Three-flavour quark matter without pairing at the temperature T (MeV), quark chemical potential mu (MeV): diffusion constant (cm^2/s; Heiselberg and Pethick 1993), rate at which strangeness is made (1/s; Madsen 1993),
    time scale tau_Q of the reaction (1/s) and susceptibility n_Q/chi (MeV)."""
    h, q2 = 1.81, 6*alpha*mu**2/np.pi                                        # number and Debye wave number squared of that calculation
    D = np.pi*q2**(1/3)/(24*alpha**2*h*T**(5/3))*HBARC*1e-13*LIGHT          # 1/MeV to cm^2/s
    tQ = 1.3e-9*(300/mu)**5
    return D, 9*np.pi**2*T**2/mu**2/tQ, tQ, 2*mu/3


def strangeness(s, T, b, mu=400., alpha=.5):
    D, G, _, x = strange(T, mu, alpha)
    n = b["n"]/b["ratio"]*1e39                                               # baryons in the dense phase per cm^3
    return x/n/np.sqrt(D*(s + G))


def heat(s, T, b, conductivity=1.):
    """Latent heat; conductivity in units of 1e23 (1e8 K/T) erg/(cm s K), neutrons and electrons on the side of lower density."""
    pf, m = fermi_momentum(b), 700.
    dS = abs(3*np.pi**2/400 - np.pi**2*m/pf**2)*T                            # entropy per baryon, quark matter against neutrons
    kappa = conductivity*1e23/(T/KELVIN/1e8)/MEV/KELVIN                      # 1/(cm s), temperatures in MeV
    C = b["n"]*1e39*np.pi**2*m/pf**2*T                                       # 1/cm^3
    return T*dS**2/np.sqrt(kappa*C*s)


def rates():
    b = {r["name"]: r for r in load("kinetics_boundaries")}
    out = []
    for name in ("polytrope", "crust", "heavy", "2 n0, 0.8, SLy, 1.4", "2 n0, 0.8, H4, 1.4"):
        x = b[name]
        w = 1e4/x["lapse"]                                                   # local angular frequency of a line at 1.6 kHz
        s = -1j*w
        for T8 in np.geomspace(.01, 1000, 11):
            T = T8*1e8*KELVIN
            row = dict(name=name, T=T8*1e8, wt_natural=w*x["natural"])
            v = [abs(s*time_of(strangeness(s, T, x, mu, a), x)) for mu in (350., 500.) for a in (.2, 1.)]
            row["wt_strangeness"] = [min(v), max(v)]
            v = [w*x["natural"]/blocked(T, 0., E) for E in (30., 300.)]
            row["wt_blocked"] = [min(v), max(v)]
            v = [abs(s*time_of(heat(s, T, x, k), x)) for k in (.1, 10.)]
            row["wt_heat"] = [min(v), max(v)]
            out.append(row)
            print(f"{name:20s} T {T8*1e8:.1e} K  w tau: natural {row['wt_natural']:.2f}  strangeness {min(row['wt_strangeness']):.2g}-{max(row['wt_strangeness']):.2g}  blocked 1->3 {min(row['wt_blocked']):.2g}-{max(row['wt_blocked']):.2g}  heat {min(row['wt_heat']):.2g}-{max(row['wt_heat']):.2g}")
    return out


def blocked_swing(A, E0, wt, T=0.):
    """First harmonic c of the converted part if the affinity without conversion is A sin(wt) (MeV): the boundary opens as the square of the affinity.  wt: w times the shortest time."""
    f = lambda phi, y: (np.sin(phi) - y)*blocked(T, A*(np.sin(phi) - y), E0)/wt                                       # noqa: E731
    cycles = 2 if A < E0 else 12
    n = 2000                                                                 # steps per cycle, classical Runge-Kutta
    h, y, late = 2*np.pi/n, 0., []
    y = -min(1., A**2/(4*E0**2*wt))                                          # its mean is zero from the start if conversion is weak
    for i in range(cycles*n):
        phi = i*h
        if i >= (cycles - 1)*n:
            late.append(y)
        a = f(phi, y)
        b = f(phi + h/2, y + h/2*a)
        c = f(phi + h/2, y + h/2*b)
        y += h/6*(a + 2*b + 2*c + f(phi + h, y + h*c))
    phi, late = np.arange(n)*h, np.array(late)
    return complex(2*np.mean(late*np.sin(phi)), -2*np.mean(late*np.cos(phi)))                                         # for exp(-iwt)


def strong():
    b = {r["name"]: r for r in load("kinetics_boundaries")}
    out = []
    for name in ("crust", "2 n0, 0.8, SLy, 1.4", "2 n0, 0.8, H4, 1.4"):
        wt = 1e4/b[name]["lapse"]*b[name]["natural"]
        for E0 in (30., 100., 300.):
            for A in (1., 3., 10., 30., 100.):
                c = blocked_swing(A, E0, wt)
                out.append(dict(name=name, E0=E0, A=A, wt=wt, c=c, weak=A**2/(4*E0**2*wt)))
            print(f"{name:20s} E0 {E0:.0f} MeV, shortest w tau {wt:.2f}: |c| at 1, 3, 10, 30, 100 MeV per baryon:", " ".join(f"{abs(r['c']):.2g}" for r in out[-5:]), "  A^2/(4 E0^2 w tau):", " ".join(f"{r['weak']:.2g}" for r in out[-5:]))
    return out


if __name__ == "__main__":
    for what in sys.argv[1:]:
        save("kinetics_" + what, {"boundaries": boundaries, "rates": rates, "strong": strong}[what]())
