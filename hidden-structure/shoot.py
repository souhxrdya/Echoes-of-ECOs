"""A second solver, independent of fluid.py: H1, K, W, X of Lindblom and Detweiler (1983, 1985) integrated outwards with an adaptive Runge-Kutta method; own integration of the equilibrium.
Any sound speed at fixed composition; slow or rapid conversion at density jumps.

    python shoot.py    Psi_x/Psi at the surface against fluid.py
"""

import store                                                                 # noqa: F401  before numpy
import numpy as np
from scipy.integrate import solve_ivp


def lam(star, t, l=2, rapid=False, stiff=None, tol=1e-11):
    """Psi_x/Psi at the surface at t = -w^2 (mass of the star 1).  star gives the law of the matter, the radius and the radii of the jumps only.
    stiff(r/R): squared sound speed at fixed composition over that of equilibrium; None: 1."""
    M, R = star.mass, star.radius
    w2 = -t/M**2                                                            # omega^2 in the units of the matter
    n = (l - 1)*(l + 2)/2
    p0, rho0, _ = (float(v) for v in star.matter(np.array(star.centre)))
    nuR = np.log(1 - 2*M/R)

    def geometry(r, h, m, law):
        p, rho, c2 = (float(v) for v in law(np.array(max(h, 0.))))
        el = 1/(1 - 2*m/r)
        nu = nuR - 2*h
        nu1 = 2*el*(m + 4*np.pi*r**3*p)/r**2
        return p, rho, c2, el, nu, nu1

    def h0(r, y, m, p, el, nu, X):
        H1, K = y[0], y[1]
        a = 3*m + n*r + 4*np.pi*r**3*p
        return (8*np.pi*r**3*np.exp(-nu/2)*X - (l*(l+1)/2*(m + 4*np.pi*r**3*p) - w2*r**3*np.exp(-nu)/el)*H1
                + (n*r - w2*r**3*np.exp(-nu) - el/r*(m + 4*np.pi*r**3*p)*(3*m - r + 4*np.pi*r**3*p))*K)/a

    def rhs(r, y, law):
        h, m = y[0], y[1]
        p, rho, c2, el, nu, nu1 = geometry(r, h, m, law)
        w, e = rho + p, np.sqrt(el)
        d = np.empty_like(y)
        d[0], d[1] = -nu1/2, 4*np.pi*r*r*rho
        c1 = c2*(1. if stiff is None else stiff(r/R))
        dm = 4*np.pi*r*r*rho
        g = m + 4*np.pi*r**3*p
        dg = dm + 12*np.pi*r*r*p - 4*np.pi*r**3*w*nu1/2
        q = 2*e*g/r**4                                                      # e^{-lambda/2} nu'/r^2
        dq = q*(dg/g - 4/r + el*(dm/r - m/r**2))
        for k in (2, 6):
            H1, K, W, X = y[k:k+4]
            H = h0(r, y[k:k+4], m, p, el, nu, X)
            V = (X/(w*np.exp(nu/2)) - H/2 - nu1/2*W/(r*e))*np.exp(nu)/w2     # X = w2 w e^{-nu/2} V - p' e^{(nu-lam)/2} W/r + w e^{nu/2} H/2, p' = -w nu'/2
            d[k] = -(l + 1 + 2*m*el/r + 4*np.pi*r*r*el*(p - rho))*H1/r + el/r*(H + K - 16*np.pi*w*V)
            d[k+1] = H/r + l*(l+1)/2/r*H1 - ((l + 1)/r - nu1/2)*K - 8*np.pi*w*e/r*W
            d[k+2] = -(l + 1)/r*W + r*e*(X*np.exp(-nu/2)/(w*c1) - l*(l+1)/r**2*V + H/2 + K)
            d[k+3] = -l/r*X + w*np.exp(nu/2)*((1/r - nu1/2)*H/2 + (r*w2*np.exp(-nu) + l*(l+1)/2/r)*H1/2 + (1.5*nu1 - 1/r)*K/2 - l*(l+1)/2*nu1/r**2*V
                                              - (4*np.pi*w*e + w2*e*np.exp(-nu) - r*r/2*dq)*W/r)
        return d
    # start: the two regular solutions, leading order at a small radius
    r0 = 1e-3*R
    h_c, nu0 = star.centre - 2*np.pi/3*(rho0 + 3*p0)*r0**2, nuR - 2*star.centre
    m0 = 4*np.pi/3*rho0*r0**3
    start = [h_c, m0]
    for K0, W0 in ((1., 0.), (0., 1.)):
        H1 = (2*l*K0 + 16*np.pi*(rho0 + p0)*W0)/(l*(l + 1))
        X0 = (rho0 + p0)*np.exp(nu0/2)*((4*np.pi/3*(rho0 + 3*p0) - w2*np.exp(-nu0)/l)*W0 + K0/2)
        start += [H1, K0, W0, X0]
    ends = [r0] + list(star.marks) + [R]
    y = np.array(start)
    for i, (a, b) in enumerate(zip(ends[:-1], ends[1:])):
        law = star.law((a + b)/2)
        if i:                                                               # at a jump: slow: W, X continuous.  rapid: X and V continuous, W jumps
            old = star.law((ends[i-1] + a)/2)
            if rapid:
                pm, rm, _, el, nu, nu1 = geometry(a, y[0], y[1], old)
                pp, rp, _, _, _, _ = geometry(a, y[0], y[1], law)
                for k in (2, 6):
                    X = y[k+3]
                    # X/(w e^{nu/2}) - nu'/2 W/(r e) continuous
                    y[k+2] += (X*np.exp(-nu/2)*(1/(rp + pp) - 1/(rm + pm)))*a*np.sqrt(el)/(nu1/2)
        soft_end = b == R and star.matter.soft
        last = R*(1 - 1e-7) if soft_end else b*(1 - 1e-15)
        size = np.concatenate([[1e-3, 1e-3*M], np.tile([1., 1., R*R, rho0], 2)])
        s = solve_ivp(rhs, (a, last), y, method="DOP853", rtol=tol, atol=1e-3*tol*size, args=(law,))
        if not s.success:
            raise RuntimeError(s.message)
        y = s.y[:, -1]
    # surface: X = 0
    k1, k2 = y[2:6], y[6:10]
    f = -k1[3]/k2[3]
    H1, K = k1[0] + f*k2[0], k1[1] + f*k2[1]
    # Psi (Zerilli and Moncrief) and Psi_x in units of the mass
    a = R/M
    F = 1 - 2/a
    # derivatives outside
    H = (-(l*(l+1)/2/a + t*a*a/F*F)*H1 + (n + t*a*a/F - (3/a - 1)/a/F)*K)/(3/a + n)
    dH1 = (-(l + 1 + 2/(a*F))*H1 + (H + K)/F)/a
    dK = (H + l*(l+1)/2*H1 - (l + 1 - 1/(a*F))*K)/a
    size = a**(l + 2)/(n*a + 3)
    grow = size*((l + 2)/a - n/(n*a + 3))
    dpsi = F*(grow*(K - F*H1) + size*(dK - F*dH1 - 2/a**2*H1))
    return dpsi/(size*(K - F*H1))


if __name__ == "__main__":
    import time
    from bodies import matched
    from fluid import MATTER, Fluid, find
    from store import save
    t0, rows = time.time(), []
    toy, crust = matched("polytrope")[1], matched("crust")[1]
    cases = [("uniform, M/R 0.2", find(MATTER["uniform"], .2), None, False), ("quark matter, M/R 0.15", find(MATTER["quark"], .15), None, False), ("polytrope n = 1, M/R 0.1", find(MATTER["n=1"], .1), None, False),
             ("quark matter, buoyancy 1.5", find(MATTER["quark"], .15), lambda x: 1.5, False), ("two phases, slow", toy, None, False), ("two phases, rapid", toy, None, True),
             ("hybrid with crust, slow", crust, None, False), ("hybrid with crust, rapid", crust, None, True)]
    for name, star, stiff, rapid in cases:
        for l in (2, 3):
            p = Fluid(star, l, 24, frozen=(lambda c2, x: 1.5*c2) if stiff else None, tau=0 if rapid else np.inf)
            t = np.array([-.3, -1.1, -2.2, .7])*l*star.c**3                  # between and beyond the first resonances, and one growing disturbance
            a = [float(p(x).real) for x in t]
            b = [lam(star, x, l, rapid, stiff, 1e-10) for x in t]
            rows.append(dict(star=name, l=l, t_over_c3=(t/star.c**3).tolist(), spectral=a, shooting=b, difference=float(np.max(np.abs(np.array(a)/np.array(b) - 1)))))
            print(f"{name:28s} l {l} largest relative difference {rows[-1]['difference']:.1e}   {time.time() - t0:.0f} s", flush=True)
    save("shoot", rows)
