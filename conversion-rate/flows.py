"""The flows of a slow tide in general relativity: how much inertia circulating matter has, with the frames that it drags along.  DERIVATION.md, section 1.5.

    python flows.py            kappa, and w_g of a density jump, from the flows alone against the values of the relativistic solver; a change of the time coordinate has no kinetic energy;
                               the loss by bulk viscosity from equation (6) against the solver

Nothing of that solver is used for the flows.  Two steps:
  Layers   the star and its static tide as functions of the enthalpy, by integration
  Flows    trivial flows, sqrt(g_rr) r^2 w N tau^r = psi(r) Y (w = rho + p, N the lapse), and their kinetic form (9a) with finite elements for psi"""
import time
from concurrent.futures import ProcessPoolExecutor

import store                                                                 # noqa: F401  before numpy
import numpy as np
from numpy.polynomial.legendre import leggauss, legder, legval, legvander
from scipy.integrate import solve_ivp

from bodies import SATURATION, matched, of_mass
from fluid import MATTER, Hybrid, Star, find
from store import WORKERS, load, save

LL, N = 6., 4.8*np.pi                                                        # l(l + 1); B(s) = B - N s^2 K for l = 2


class Layers:
    """r, m, H and dH/dr against the enthalpy h in every layer, from the centre outwards; H Y is the static change of -g_tt/N^2 - 1.  Units of the matter."""

    def __init__(self, star):
        self.star, hc = star, star.centre
        p, rho, _ = (float(v) for v in star.laws[0](np.array(hc)))
        h = hc*(1 - 1e-6)
        r = np.sqrt(3*(hc - h)/(2*np.pi*(rho + 3*p)))
        y, ends = np.array([r, 4*np.pi/3*rho*r**3, r*r, 2*r]), [b for b in sorted(star.matter.breaks, reverse=True) if b < hc] + [0.]
        self.parts, self.jumps = [], []
        for i, (law, b) in enumerate(zip(star.laws, ends)):
            end = b if b else 1e-12*hc
            s = solve_ivp(self.slope, (h, end), y, args=(law,), method="DOP853", rtol=1e-12, atol=1e-14*np.abs(y), dense_output=True)
            self.parts.append((h, end, law, s.sol))
            y, h = s.y[:, -1].copy(), b
            r, m, H, _ = y
            p, inner = (float(v) for v in law(np.array(end))[:2])
            outer = float(star.laws[i + 1](np.array(b))[1]) if b else 0.
            if abs(inner - outer) > 1e-6*(inner + p):                        # K is continuous, so dH/dr is not
                y[3] += 4*np.pi*r*(outer - inner)*H/(m/r + 4*np.pi*r*r*p)
                if b:
                    self.jumps.append((i, r, m, p, inner + p, outer + p))
        r, m, H, G = y
        x = r/m - 1                                                          # outside: growing part g r^2 (1 - 2m/r) + decaying part
        lg = np.log((x + 1)/(x - 1))
        Q, dQ = 1.5*(x*x - 1)*lg + (5*x - 3*x**3)/(x*x - 1), 3*x*lg - 3 + (5 - 9*x*x)/(x*x - 1) - 2*x*(5*x - 3*x**3)/(x*x - 1)**2
        g = np.linalg.solve([[3*(x*x - 1), Q], [6*x, dQ]], [H, G*m])[0]*3/m**2
        self.R, self.M, self.scale = r, m, -2/g                              # a tide of unit size has H = -2 r^2 far away

    @staticmethod
    def slope(h, y, law):
        r, m, H, G = y
        p, rho, c2 = (float(v) for v in law(np.array(h)))
        w, el = rho + p, 1/(1 - 2*m/r)
        nu = 2*el*(m/r**2 + 4*np.pi*r*p)
        dG = -G*(2/r + el*(2*m/r**2 + 4*np.pi*r*(p - rho))) - H*(-LL*el/r**2 + 4*np.pi*el*(5*rho + 9*p + w/c2) - nu**2)
        return np.array([1., 4*np.pi*r*r*rho, G, dG])*-2/nu


class Flows:
    """M: kinetic form of trivial flows, F: product with the flow that compresses nothing and converts nothing.  drag = False leaves out the frames that the flow drags along."""

    def __init__(self, q, per=6, order=6, drag=True):
        self.q, star = q, q.star
        z, g = leggauss(order + 5)
        V = legvander(-np.cos(np.pi*np.arange(order + 1)/order), order).T
        P, dP = np.linalg.solve(V, legvander(z, order).T), np.linalg.solve(V, np.array([legval(z, legder(e)) for e in np.eye(order + 1)]))
        parts, self.at, count, self.most, self.cells, self.P = [], [], 0, 0., [], P
        for a, b, law, sol in q.parts:
            t = np.linspace(0, 1, per + 1)
            mesh = star.centre - (np.sqrt(star.centre - a) + (np.sqrt(star.centre - b) - np.sqrt(star.centre - a))*t)**2
            if b < 1e-11*star.centre:                                        # finer towards the surface
                mesh = np.concatenate([mesh[:-1], mesh[-2]*10**(-np.arange(1, 13)/2), [b]])
            for u, v in zip(mesh[:-1], mesh[1:]):
                self.cells.append((law, sol, (u + v)/2 + (v - u)/2*z, g*abs(v - u)/2))
                parts.append(self.element(*self.cells[-1], (v - u)/2, P, dP, drag))
            count += len(mesh) - 1
            self.at.append(count*order)
        M, F = np.zeros((count*order + 1,)*2), np.zeros(count*order + 1)
        for i, (m, f) in enumerate(parts):
            k = slice(i*order, (i + 1)*order + 1)
            M[k, k] += m
            F[k] += f
        self.M, self.F = M[1:-1, 1:-1], F[1:-1]*q.scale                      # no flow through the centre and the surface
        self.size = 1/np.sqrt(np.diag(self.M))
        self.unit = q.M**-7*(q.M/q.R)**3                                     # to mass 1, times w0^2

    def element(self, law, sol, h, g, step, P, dP, drag):
        r, m, H, G = sol(h)
        p, rho, _ = law(h)
        w, el = rho + p, 1/(1 - 2*m/r)
        a = m/r + 4*np.pi*r*r*p
        nu, lam = 2*el*a/r, el*(8*np.pi*r*rho - 2*m/r**2)
        nu1 = lam*nu + 2*el*(4*np.pi*rho - 2*m/r**3 + 4*np.pi*p - 2*np.pi*r*w*nu)
        K = ((2 + 2*m/r - 4*np.pi*w*r*r + 2*el*a**2)*H + a*r*G)/2
        xi = -H/nu                                                           # matter moves with its equipotential surface ...
        V = r*r/LL*(H/2 + K + G/nu - H*nu1/nu**2 - (2/r + lam/2)*xi)         # ... and is not compressed; tangential part -V dY
        shift = 2*r/LL*(8*np.pi*w*el*r*xi - H + (1 - r*nu/2)*K + r*(G + nu*H))                                       # momentum constraint
        lapse, dr, s = np.sqrt(1 - 2*self.q.M/self.q.R)*np.exp(-h), -2/nu, np.sqrt(el)
        self.most = max(self.most, float(np.max(16*np.pi*w*r*r/LL)))
        less = 1 - 16*np.pi*w*r*r/LL if drag else 1.
        g = g*np.abs(dr)
        dP = dP/(dr*step)
        return ((P*(g*s*less/(r*r*w*lapse**3))) @ P.T + (dP*(g/(LL*s*w*lapse**3))) @ dP.T, P @ (g*(el*xi - shift*drag)/lapse**2) - dP @ (g*V/lapse**2))

    def viscosity(self, x):
        """A_s/s for the bulk viscosity zeta = x(r/R) (rho + p) c_e^2: a trivial flow changes the baryon density of an element by tau^r rho'/w of it."""
        order = len(self.P) - 1
        A = np.zeros((len(self.F) + 2,)*2)
        for i, (law, sol, h, g) in enumerate(self.cells):
            r, m, _, _ = sol(h)
            p, rho, c2 = law(h)
            el, lapse = 1/(1 - 2*m/r), np.sqrt(1 - 2*self.q.M/self.q.R)*np.exp(-h)
            nu = 2*el*(m/r**2 + 4*np.pi*r*p)
            k = slice(i*order, (i + 1)*order + 1)
            A[k, k] += (self.P*(g*2/nu*x(r/self.q.R)*nu**2/(4*c2*r*r*np.sqrt(el)*(rho + p)*lapse**2))) @ self.P.T
        return A[1:-1, 1:-1]

    def loss(self, x, w):
        """z of equation (6) for that viscosity at the frequency w (units of the matter)."""
        s, d = -1j*w, self.size
        y = np.linalg.solve((s*s*self.M + s*self.viscosity(x))*d[:, None]*d, -s*s*self.F*d)*d
        return complex(1 + self.F @ y/(self.F @ self.solve(self.F)))

    def solve(self, f):
        return np.linalg.solve(self.M*self.size[:, None]*self.size, f*self.size)*self.size

    def kappa(self):
        """N kappa w0^2, mass 1."""
        return float(N*self.unit*(self.F @ self.solve(self.F)))

    def least(self):
        """The smallest eigenvalue of the kinetic form, scaled to 1 on the diagonal: positive."""
        return float(np.linalg.eigvalsh(self.M*self.size[:, None]*self.size)[0])

    def jump(self):
        """N kappa_J w0^2 of the first density jump and the rate w_g/w0 at which the flow through it starts, equation (8)."""
        i, r, m, p, inner, outer = self.q.jumps[0]
        j, e = self.at[i] - 1, np.zeros(len(self.F))
        e[j] = 1.
        flow, x = self.solve(self.F), self.solve(e)[j]                       # 1/x: least inertia of a flow with one unit of conversion
        s = 1/np.sqrt(1 - 2*m/r)
        g, lapse = s*(m/r**2 + 4*np.pi*r*p), np.sqrt(1 - 2*self.q.M/self.q.R)*np.exp(-sorted(self.q.star.matter.breaks, reverse=True)[i])
        return float(N*self.unit*flow[j]**2/x), float(np.sqrt(g*(1/outer - 1/inner)/(r*r*lapse)*x*self.q.R**3/self.q.M))


def change_of_time(q, power):
    """Kinetic energy of matter and of gravity for the mere change t -> t + f(r) Y of the time coordinate, f = r^power exp(-2 r^2/R^2): they must add up to zero."""
    z, g = leggauss(40)
    u, v = np.array([[1., power, power*(power - 1)], [0., -4., -4.*(2*power + 1)], [0., 0., 16.]]), q.R**-2.
    total = np.zeros(2)

    def add(r, m, p, rho, lapse, wt):
        w, el = rho + p, 1/(1 - 2*m/r)
        nu, lam, y = 2*el*(m/r**2 + 4*np.pi*r*p), el*(8*np.pi*r*rho - 2*m/r**2), r*r*v
        f, f1, f2 = (r**(power - k)*np.exp(-2*y)*(u[0, k] + u[1, k]*y + u[2, k]*y*y) for k in range(3))
        rr, ra = lapse**2*(f2 - lam*f1/2 + nu*f1), lapse**2*(f1 - f/r + nu*f/2)             # S_ij: r r, and r A = ra dY
        a, b = lapse**2*r/el*f1, lapse**2*f                                  # S_AB = a g_AB Y + b D_A D_B Y on the unit sphere
        square = (rr/el)**2 + 2*ra**2*LL/(el*r*r) + (2*a*a - 2*LL*a*b + LL*(LL - 1)*b*b)/r**4
        total[:] += np.sum(r*r*np.sqrt(el)*wt*np.array([w*lapse**3*(f1**2/el + LL*f*f/r**2)/2, (square - (rr/el + (2*a - LL*b)/r**2)**2)/(16*np.pi*lapse)]), 1)
    for a, b, law, sol in q.parts:
        mesh = np.linspace(a, b, 7)
        if b < 1e-11*q.star.centre:
            mesh = np.concatenate([mesh[:-1], mesh[-2]*10.**-np.arange(1, 12), [b]])
        for x0, x1 in zip(mesh[:-1], mesh[1:]):
            h = (x0 + x1)/2 + (x1 - x0)/2*z
            r, m, _, _ = sol(h)
            p, rho, _ = law(h)
            add(r, m, p, rho, np.sqrt(1 - 2*q.M/q.R)*np.exp(-h), g*(x0 - x1)/2*(1 - 2*m/r)/(m/r**2 + 4*np.pi*r*p))
    mesh = q.R*np.linspace(1, 6, 21)
    for x0, x1 in zip(mesh[:-1], mesh[1:]):
        r = (x0 + x1)/2 + (x1 - x0)/2*z
        add(r, q.M, 0., 0., np.sqrt(1 - 2*q.M/r), g*(x1 - x0)/2)
    return total


def one(args):
    kind, name, value, B, known = args
    if kind == "pair":
        star = matched(name)[1]
    elif kind == "smooth":
        star = Star(MATTER[name], value, 1e-12)
    elif name.startswith("2 n0"):
        star = of_mass(Hybrid.at(MATTER[name.split()[-1]], 2*SATURATION, .8, 1.), value)
    else:
        star = find(MATTER[name], value)
    q = Layers(star)
    f, finer = Flows(q), Flows(q, 9)
    row = dict(kind=kind, name=name, c=star.c, kappa=finer.kappa()/B, solver=known[0], grid=abs(finer.kappa()/f.kappa() - 1), least=f.least(), drag=f.most, without_drag=Flows(q, drag=False).kappa()/B)
    if kind == "pair":
        row["kappa_jump"], row["wg"] = finer.jump()
        row["kappa_jump"] /= B
        row["solver_jump"], row["solver_wg"] = known[1:]
    return row


HEIGHT = {"n=1": (.05, .2, .5), "n=0.5": (.2,), "n=1.5": (.1,)}              # central enthalpies of tide.py modes, in this order


def one_loss(args):
    """z = [B(w) - B_e(w)]/(w^2 N kappa) for bulk viscosities of different strength and profile: from the flows, and from the full equations of tide.py."""
    from reacting import Reacting, answer
    from tide import kappa
    name, h, x = args
    star = Star(MATTER[name], h, 1e-12)
    q, (_, k, w0, _) = Layers(star), kappa(star)
    f, w, rows = Flows(q), x*w0, []
    e = answer(Reacting(star, 2, 32, law=lambda s: 1.), w)
    for label, shape in (("even", lambda y: 1. + 0*y), ("inside", lambda y: np.exp(-(y/.4)**2)), ("outside", lambda y: np.exp(-((y - 1)/.3)**2))):
        for size in np.array([.03, .3, 3., 30., 300.])*w:                    # zeta/((rho + p) c_e^2) for mass 1
            full = answer(Reacting(star, 2, 32, extra=lambda s, p: s/p.lapse*size*shape(p.r/p.R)*np.where(np.isfinite(p.cs2), p.cs2, 0.)), w)                                             # noqa: B023
            rows.append(dict(shape=label, size=float(size), full=(full - e)/w**2/k, flows=f.loss(lambda y: size*q.M*shape(y), w/q.M)))                                                    # noqa: B023
    return dict(name=name, c=star.c, w=x, rows=rows)


def main(pool):
    smooth, seen = [], {}
    for r in load("tide_modes"):
        k = seen[r["matter"]] = seen.get(r["matter"], -1) + 1
        smooth.append(("smooth", r["matter"], HEIGHT[r["matter"]][k], r["B"], (r["kappa"],)))
    pairs = [("pair", r["star"], None, r["B"], (r["kappa_all"], r["kappa_jump"], r["wg"])) for r in load("tide_jump")]
    real = [("real", r["matter"], r["mass"] if r["matter"].startswith("2 n0") else r["c"], 18*r["Lambda"], (r["kappa"],)) for r in load("tide_stars")]
    out = list(pool.map(one, smooth + pairs + real, chunksize=2))
    for kind in ("smooth", "pair", "real"):
        rows = [r for r in out if r["kind"] == kind]
        off = [r["kappa"]/r["solver"] - 1 for r in rows]
        print(f"{kind}: {len(rows)} stars, kappa from the flows against the solver {min(off):.2g} to {max(off):.2g}; finer elements {max(r['grid'] for r in rows):.1g}; least eigenvalue {min(r['least'] for r in rows):.2g}; "
              f"frames dragged: up to {max(r['drag'] for r in rows):.3f} of the radial inertia; kappa without them wrong by {min(r['without_drag']/r['kappa'] - 1 for r in rows):.3f} to {max(r['without_drag']/r['kappa'] - 1 for r in rows):.3f}")
    for r in out[len(smooth):len(smooth) + len(pairs)]:
        print("  ", r["name"], f"jump alone: kappa {r['kappa_jump']:.6f}, solver {r['solver_jump']:.6f};  w_g {r['wg']:.5f} w0, solver {r['solver_wg']:.5f}")
    time_ = []
    for name, h in (("n=1", .5), ("SLy", .25), ("uniform", .4), ("quark", .3)):
        q = Layers(Star(MATTER[name], h, 1e-12))
        for power in (3, 5):
            matter, gravity = change_of_time(q, power)
            time_.append(dict(name=name, c=q.M/q.R, power=power, matter=matter, gravity=gravity, sum=(matter + gravity)/matter))
    print("change of the time coordinate, energy of matter and gravity together over that of matter alone: at most", f"{max(abs(r['sum']) for r in time_):.1g}")
    loss = list(pool.map(one_loss, [(name, h, x) for name in HEIGHT for h in HEIGHT[name] for x in (.005, .01, .02)]))
    for r in loss:
        print(f"loss by bulk viscosity, {r['name']} M/R {r['c']:.3f}, w = {r['w']} w0: {len(r['rows'])} laws, Im z from {min(v['full'].imag for v in r['rows']):.3g} to {max(v['full'].imag for v in r['rows']):.3g}; flows against the full equations: at most {max(abs(v['full'] - v['flows']) for v in r['rows']):.2g} apart")
    return dict(stars=out, change_of_time=time_, loss=loss)


if __name__ == "__main__":
    t0 = time.time()
    with ProcessPoolExecutor(WORKERS) as workers:
        save("flows", main(workers))
    print(f"{time.time() - t0:.0f} s")
