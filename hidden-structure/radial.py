"""Radial oscillations with slow and rapid conversion at density jumps: is a star with a phase transition stable?

Variables of Chandrasekhar in the form of Gondek, Haensel and Zdunik (1997): x = (radial displacement)/r and P = Lagrangian change of the pressure.
At a jump P is continuous in both cases; slow: x continuous; rapid: x - P/(r p') continuous (the boundary stays at the pressure of the transition; Pereira, Flores and Lugones 2018)."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from fluid import Hybrid, Star


def surface(star, w2, rapid=False, frozen=None, tol=1e-9):
    """Change of the pressure at the surface over its size inside, for the solution regular at the centre, at the squared frequency w2 (mass of the star 1); and the number of nodes of x."""
    M, R = star.mass, star.radius
    nuR, w2 = np.log(1 - 2*M/R), w2/M**2
    p0, rho0, c0 = (float(v) for v in star.matter(np.array(star.centre)))

    def rate(r, y, law):
        h, m, x, P = y
        p, rho, c2 = (float(v) for v in law(np.array(max(h, 0.))))
        c2 = c2 if frozen is None else frozen(c2, r/R)
        el, w = 1/(1 - 2*m/r), rho + p
        g = el*(m + 4*np.pi*r**3*p)/r**2                                    # nu'/2
        enu = np.exp(nuR - 2*h)
        return [-g, 4*np.pi*r*r*rho, -(3*x + P/(w*c2))/r + g*x, x*(w2*el/enu*w*r + 4*w*g + w*g*g*r - 8*np.pi*el*w*p*r) - P*(g + 4*np.pi*w*r*el)]
    a = 1e-3*R
    y = [star.centre - 2*np.pi/3*(rho0 + 3*p0)*a*a, 4*np.pi/3*rho0*a**3, 1., -3*(rho0 + p0)*(c0 if frozen is None else frozen(c0, 0.))]
    ends, size, nodes = [a] + [m for m in star.marks if m > a] + [R], abs(y[3]), 0
    for i, (u, v) in enumerate(zip(ends[:-1], ends[1:])):
        law = star.law((u + v)/2)
        if i and rapid:
            old = star.law((ends[i-1] + u)/2)
            (p, r1, _), (_, r2, _) = ([float(q) for q in k(np.array(max(y[0], 0.)))] for k in (old, law))
            g = (y[1] + 4*np.pi*u**3*p)/(u*(u - 2*y[1]))
            y[2] += y[3]/(u*g)*(1/(r1 + p) - 1/(r2 + p))                    # x + P/(r w nu'/2) continuous
        end = v*(1 - 1e-7) if v == R and star.matter.soft else v
        s = solve_ivp(rate, (u, end), y, method="LSODA", rtol=tol, atol=np.array([1e-12, 1e-12*M, 1e-12, 1e-12*size]), args=(law,), dense_output=False)
        if not s.success:
            raise RuntimeError(s.message)
        nodes += int(np.sum(s.y[2, :-1]*s.y[2, 1:] < 0))
        y = list(s.y[:, -1])
    return y[3]/size, nodes


def lowest(star, rapid=False, frozen=None, most=400.):
    """The lowest squared frequency in units of (M/R)^3 (mass 1).  Negative: unstable; inf: above most."""
    f = lambda x: surface(star, x*star.c**3, rapid, frozen)[0]               # noqa: E731
    a = -.02                                                                 # far below the lowest mode the change of the pressure keeps the sign it has in the centre
    while f(a) > 0 and a > -1e6:
        a *= 3
    b, fa, step = a, f(a), .02
    while b < most:
        b += step
        if fa*f(b) < 0:
            return float(brentq(f, b - step, b, xtol=1e-10))
        step *= 1.3
    return np.inf


if __name__ == "__main__":
    import time
    from bodies import matched
    from fluid import MATTER
    from store import save
    t0 = time.time()
    # the frequency vanishes at the maximum mass of a polytrope
    h = np.linspace(.18, .6, 60)
    top = int(np.argmax([Star(MATTER["n=1"], x, 1e-10).mass for x in h]))
    near = [(float(x), lowest(Star(MATTER["n=1"], float(x), 1e-10))) for x in h[top-1:top+2]]
    print("polytrope n = 1, central enthalpy and w^2/C^3 around the largest mass:", near)
    pairs = []
    for name in ("polytrope", "crust"):
        a, b = matched(name)
        pairs.append(dict(pair=name, smooth=lowest(a), slow=lowest(b), rapid=lowest(b, True)))
        print(pairs[-1], f"{time.time() - t0:.0f} s", flush=True)
    b = matched("polytrope")[1]
    rows = []
    for x in (1.02, 1.05, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.8, 2., b.centre/b.matter.ht, 2.6, 3., 4., 6.):
        s, d = Star(b.matter, float(b.matter.ht*x), 1e-11), 1e-4
        up, down = (Star(b.matter, float(b.matter.ht*x*(1 + e)), 1e-12).mass for e in (d, -d))
        rows.append(dict(centre=x, mass=s.mass, c=s.c, core=s.marks[-1]/s.radius, slope=(up - down)/(2*d*x), slow=lowest(s), rapid=lowest(s, True)))
        print({k: round(v, 5) for k, v in rows[-1].items()}, f"{time.time() - t0:.0f} s", flush=True)
    save("radial", dict(maximum_mass=near, pairs=pairs, sequence=rows))
