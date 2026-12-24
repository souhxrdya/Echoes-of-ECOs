"""The stars of this study, and the search for stars that share their static responses."""

import store                                                                 # noqa: F401  before numpy
import numpy as np
from scipy.optimize import brentq

from fluid import MATTER, Hybrid, Linear, Pieces, Polar, Star, find, static_response

SECOND = 1/4.92549095e-6                                                     # one second in units of the mass of the sun
KM = 1.47662504                                                              # one unit of length in km
SATURATION = 2.7e14                                                          # g/cm^3


def statics(star, ells=(2, 3, 4), n=18):
    """ln B_l (mass 1)."""
    return np.array([np.log(static_response(float(Polar(star, l, n)(0.).real), l, 1/star.c)) for l in ells])


def crust(x):
    """A smooth neutron star: the crust of Read et al. (2009) below three polytropes with free pressure and slopes; x = (central enthalpy, log10 p1 - 34, three slopes)."""
    name = "free " + " ".join(map(repr, map(float, x[1:])))
    Pieces.TABLE.setdefault(name, (34 + x[1], *x[2:]))
    try:
        return Star(Pieces(name), float(x[0]), 1e-12)
    finally:
        Pieces.TABLE.pop(name)


def layered(x, soft, v2):
    """A smooth neutron star: crust and one polytrope with free pressure and slope, then a layer in which the density rises steeply (squared sound speed `soft`), and a core with the squared sound speed v2;
    x = (central enthalpy, enthalpy where the layer begins, its thickness in enthalpy, log10 p1 - 34, slope of the polytrope)."""
    name = "free " + " ".join(map(repr, map(float, x[3:])))
    Pieces.TABLE.setdefault(name, (34 + x[3], x[4], 3.033, 1.325))
    try:
        return Star(Hybrid(Hybrid(Pieces(name), float(x[1]), 0., soft), float(x[1] + x[2]), 0., v2), float(x[0]), 1e-12)
    finally:
        Pieces.TABLE.pop(name)


def of_mass(matter, mass, last=True, top=1.):
    """The star of this mass (solar units) with a core beyond the transition: the densest one, or the least dense one."""
    h = matter.ht*np.geomspace(1.002, max(1.1, top/matter.ht), 48)
    m = np.array([Star(matter, x, 1e-7).mass for x in h])
    k = [i for i in range(len(h) - 1) if m[i] < mass <= m[i+1]]
    if not k:
        raise ValueError("no star with this mass")
    k = k[-1 if last else 0]
    return Star(matter, brentq(lambda x: Star(matter, x, 1e-12).mass - mass, h[k], h[k+1], xtol=1e-14))


def match(make, x, target, of=statics, tolerance=1e-10, most=30, relative=True):
    """Newton steps in the parameters x until of(make(x)) = target; None if they do not get there.  With more parameters than conditions: the shortest step."""
    x = np.array(x, float)
    size = np.abs(x) if relative else np.ones(len(x))
    try:
        f = of(make(x)) - target
        for _ in range(most):
            if np.max(np.abs(f)) < tolerance:
                return x
            slope = np.column_stack([(of(make(x + 1e-6*size*e)) - target - f)/1e-6 for e in np.eye(len(x))])
            step = np.linalg.pinv(slope, rcond=1e-10) @ f
            k = min(1., .3/np.max(np.abs(step)))
            while True:
                try:
                    g = of(make(x - k*step*size)) - target
                    if np.max(np.abs(g)) < np.max(np.abs(f)):
                        break
                except Exception:
                    pass
                k /= 2
                if k < 1e-4:
                    return None
            x, f = x - k*step*size, g
    except (ValueError, np.linalg.LinAlgError):
        return None
    return None


# Pairs of stars with equal M, B_2, B_3 and B_4.  The first star of a pair is smooth, the second has a sharp transition.
# "polytrope": parameters found in the review of interior-response.  "crust" and "heavy": found with match(); the matter of both stars of "heavy" carries more than two solar masses.
PAIRS = {"polytrope": dict(centre=0.11570914526553042, share=0.4300510379002712, jump=2.6009963596728816),
         "crust": dict(low="MS1", density=2., jump=2., v2=1., mass=1.4, smooth=(0.40946706590912413, 0.7995027646930339, 2.998767948076308, 0.07368328814517633, 3.007865679299598)),
         "heavy": dict(low="MS1", density=1.8, jump=1.2, v2=.95, mass=1.4, soft=.07, smooth=(0.2703658360367764, 0.155667608170169, 0.06362493635191713, 0.8325650109738402, 3.1388073982044093))}


def matched(name):
    q = PAIRS[name]
    if name == "polytrope":
        return find(MATTER["n=1"], .1), Star(Hybrid(MATTER["causal"], q["centre"]*q["share"], q["jump"], 1.), q["centre"])
    return crust(q["smooth"]) if name == "crust" else layered(q["smooth"], q["soft"], q["v2"]), of_mass(Hybrid.at(MATTER[q["low"]], q["density"]*SATURATION, q["jump"], q["v2"]), q["mass"])
