"""Static responses of many multipoles of one star at once, from the string equation of interior-response/DERIVATION.md, section 11.  Mass 1.

    u' = L - u^2 - (ln W)' u,   L = (l - 1)(l + 2),   u = f'/f continuous everywhere;  B_l follows from u at the surface."""

import store                                                                 # noqa: F401  before numpy
import numpy as np
from scipy.integrate import solve_ivp

import fluid                                                                 # noqa: F401  (puts interior-response on the path)
from order import radius, response


def slopes(star, ells, tol=1e-11):
    """u_l at the surface and the depth s (proper radial distance over r) of every place where the matter changes its law."""
    l = np.asarray(ells, float)
    p, rho, c2 = (float(v) for v in star.matter(np.array(star.centre)))
    a = min([1e-3*star.radius] + [.03*m for m in star.marks])               # inside the innermost layer; an error at the start dies out like (a/r)^(2l+1)
    bend = 4*np.pi*((2*rho + 3*p) + .4*(rho + p)/c2)*a*a                    # (ln W)' = 3 - bend at the start
    y = np.concatenate([[star.centre - 2*np.pi/3*(rho + 3*p)*a*a, 4*np.pi/3*rho*a**3, 0.], l - 1 + bend*(l - 1)/(2*l + 3)])
    strength = (l - 1)*(l + 2)

    def rate(t, y, law):
        r = np.exp(t)
        p, rho = (float(v) for v in law(np.array(max(y[0], 0.)))[:2])
        mu, P, d = y[1]/r, 4*np.pi*r*r*p, 4*np.pi*r*r*rho
        z = np.sqrt(1 - 2*mu)
        X, u = (mu + P)/z, y[3:]
        return np.concatenate([[-X/z, r*d, 1/z], (strength - u*u - (3*(z - X) - 2*(3*mu - d)/X)*u)/z])
    ends, depth = [a] + [m for m in star.marks if m > a] + [star.radius], []
    for low, high in zip(ends[:-1], ends[1:]):
        v = solve_ivp(rate, (np.log(low), np.log(high)), y, method="LSODA", rtol=tol, atol=1e-2*tol, args=(star.law((low + high)/2),))
        if not v.success or not np.all(np.isfinite(v.y[:, -1])):
            raise RuntimeError("the integration of the string stopped")
        y = v.y[:, -1]
        depth.append(y[2])
    return y[3:], y[2] - np.array(depth[:-1])


def responses(star, ells, tol=1e-11):
    """B_l and the effective radii R_l in units of the mass."""
    r = 1/star.c
    B = np.array([response(int(l), v, r) for l, v in zip(ells, slopes(star, ells, tol)[0])])
    return B, np.array([radius(int(l), b, r) for l, b in zip(ells, B)])
