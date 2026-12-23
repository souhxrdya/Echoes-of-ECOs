"""What an object without a horizon changes in the radiation of a close encounter, computed for real frequencies.

    python encounters.py table        eight encounters, six objects, l = 2: size of the change, its parts, what an orbit change can imitate
    python encounters.py octupole     two of them for l = 3
    python encounters.py refit        full fit of the waves of a hole to those of an object, as a test of the linear estimate
    python encounters.py waveforms    the waves of one encounter in time, for the figures

Psi is the wave of the hole at null infinity, R that of the object minus that of the hole for the same orbit.  Norms:
energy, int w^2 |.|^2 dw summed over m; strain, int |.|^2 dw for w > 0.01.
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from study import WORKERS, load, save                                       # first: another stage on the path has a study.py too
from encounter.objects import inner, response, static, transfer
from encounter.orbit import Orbit, amplitudes, flux
from encounter.radial import Waves, tortoise
from encounter.sphere import same_response

ENCOUNTERS = [(4.02, 0.), (4.2, 0.), (5., 0.), (6., 0.), (8., 0.), (12., 0.), (5., .3), (3.6, .6)]
OBJECTS = {"gravastar 0.30": ("GS", .30, .9), "gravastar 0.40": ("GS", .40, .9), "gravastar 0.4273": ("GS", .4273, .9),
           "sphere r=2.5": ("WALL", float(tortoise(2.5)), None),
           "surface +1/2": ("WALL", -20., 3.), "surface -1/2": ("WALL", -20., 1/3)}
P = 12
X, G = np.polynomial.legendre.leggauss(P)
LEG = np.polynomial.legendre.legvander(X, P - 1)
INV = np.linalg.inv(LEG)
DIFF = np.array([np.polynomial.legendre.legval(X, np.polynomial.legendre.legder(np.eye(P)[k])) if k else 0*X for k in range(P)]).T @ INV
TOP, LOW, CUT = .78, 2e-3, .01


def base_panels(l=2, n=13):
    e = LOW + (TOP*(l/2)**.8 - LOW)*np.linspace(0, 1, n + 1)**1.35
    return list(zip(e[:-1], e[1:]))


def nodes(panel):
    a, b = panel
    return (a + b)/2 + (b - a)/2*X


def _passed(args):
    """b(w) for every object, its low-frequency form, the one with a frozen interior and that of the reflecting sphere with the same static response,
    at the nodes of one panel."""
    panel, l = args
    out = {}
    for w in nodes(panel):
        wave = Waves(l, w)
        for parity in ("axial", "polar"):
            u, du, _, _ = static(l, 3., parity)
            v, dv = wave.out(np.array([3.]), parity)
            c = ((du*v - u*dv)/(2*l + 1))[0]
            g = wave.wronskian()/((2*l + 1)*c*c)
            for name, obj in OBJECTS.items():
                b, a = response(obj, l, parity)
                hole = response(("BH",), l)[1]
                sphere = same_response(obj, l, parity)
                out.setdefault((name, parity), []).append((transfer(obj, wave, parity), g*b, -1j*w*g*(hole - a)/(2*l + 1), _frozen(obj, wave, parity),
                                                           transfer(sphere, wave, parity) if sphere else np.nan))
    return {k: np.array(v) for k, v in out.items()}


def _frozen(obj, wave, parity):
    """The object with the logarithmic derivative that its edge has at zero frequency."""
    if obj[0] != "GS":
        return transfer(obj, wave, parity)
    k = float(np.real(inner(obj, wave.l, 0., parity)))
    x = float(tortoise(1/obj[1]))
    return transfer(("ROBIN", x, k, np.inf), wave, parity)


def panels_for_objects(pool, l=2, tolerance=1e-5, work=_passed, base=None):
    """Halve panels until b(w) of every object is resolved.  Returns panels, the panel of the coarse grid each belongs to, and b."""
    todo, done = [(p, i) for i, p in enumerate(base or base_panels(l))], []
    while todo:
        again = []
        for (panel, i), values in zip(todo, pool.map(work, [(p, l) for p, _ in todo])):
            tail = max(np.max(np.abs((INV @ v[:, 0])[-2:]))/max(np.max(np.abs(v[:, 0])), 1e-3) for v in values.values())
            if tail > tolerance and panel[1] - panel[0] > 1e-5:
                middle = sum(panel)/2
                again += [((panel[0], middle), i), ((middle, panel[1]), i)]
            else:
                done.append((panel, i, values))
        todo = again
    done.sort(key=lambda q: q[0])
    return done


def _waves(args):
    """Psi at infinity and at the horizon for all m at one frequency and several orbits: (orbit, m, 2)."""
    l, w, orbits = args
    out = []
    for p, e in orbits:
        o = Orbit(p, e)
        wave = o.waves(l, w)
        out.append([amplitudes(wave, o, m)[::-1]/wave.wronskian() for m in range(-l, l + 1)])
    return np.array(out)


def _shape(rp, v):
    o = Orbit.unbound(rp, v)
    return o.p, o.e


def radiation(pool, orbits, l=2, base=None):
    """(w, orbit, m, 2) at the nodes of the coarse panels."""
    w = np.concatenate([nodes(p) for p in base or base_panels(l)])
    return np.array(list(pool.map(_waves, [(l, x, orbits) for x in w], chunksize=6)))


class Grid:
    """Coarse nodes, where the waves are computed, and fine nodes, where b(w) is resolved."""

    def __init__(self, fine, l=2, base=None):
        self.base, self.fine, self.m = base or base_panels(l), fine, np.arange(-l, l + 1)
        self.w = np.concatenate([nodes(p) for p, _, _ in fine])
        self.weight = np.concatenate([(p[1] - p[0])/2*G for p, _, _ in fine])

    def finer(self, f):
        """Coarse nodal values to fine nodes."""
        out = []
        for panel, i, _ in self.fine:
            a, b = self.base[i]
            t = (2*nodes(panel) - a - b)/(b - a)
            out.append(np.polynomial.legendre.legvander(t, P - 1) @ (INV @ f[i*P:(i+1)*P]))
        return np.concatenate(out)

    def slope(self, f):
        """d/dw of coarse nodal values."""
        return np.concatenate([DIFF @ f[i*P:(i+1)*P]*2/(b - a) for i, (a, b) in enumerate(self.base)])

    def transfer(self, name, kind):
        """b on the fine nodes for every m: exact, static, absorption, frozen interior, reflecting sphere (nan if there is none)."""
        k = ("exact", "static", "absorption", "frozen", "sphere").index(kind)
        l = self.m[-1]
        pick = {p: np.concatenate([v[name, p][:, k] for _, _, v in self.fine]) for p in ("axial", "polar")}
        return np.column_stack([pick["axial" if (l + m) % 2 else "polar"] for m in self.m])


def critical(v):
    """Periastron at which a body with velocity v at infinity is captured."""
    e2 = 1/(1 - v*v)
    return 4. if v == 0 else (3*e2 - 4 + np.sqrt((3*e2 - 4)**2 + 16*(e2 - 1)))/(2*(e2 - 1))


def neighbours(rp, v):
    """The orbit, those needed for the derivatives with respect to periastron and v^2, and the two steps, small against the distance to capture."""
    room = rp - critical(v)
    h, dv2 = min(1e-3*rp, .05*room), min(1e-3, .0125*room)
    beside = (dv2, 2*dv2) if v == 0 else (v*v + dv2, v*v - dv2)
    return [(rp, v), (rp + h, v), (rp - h, v)] + [(rp, np.sqrt(q)) for q in beside], h, dv2


def changes(grid, z, v, h, dv2):
    """How the wave of the hole changes with amplitude, mass, clock, azimuth, periastron and energy (fine nodes)."""
    psi = z[:, 0, :, 0]
    w = np.concatenate([nodes(p) for p in grid.base])
    d_v = (-3*psi + 4*z[:, 3, :, 0] - z[:, 4, :, 0]) if v == 0 else z[:, 3, :, 0] - z[:, 4, :, 0]
    coarse = {"amplitude": psi, "mass": psi + w[:, None]*grid.slope(psi), "clock": 1j*w[:, None]*psi, "azimuth": -1j*grid.m*psi,
              "periastron": (z[:, 1, :, 0] - z[:, 2, :, 0])/(2*h), "energy": d_v/(2*dv2)}
    return {k: grid.finer(f) for k, f in coarse.items()}


def analyse(grid, z, v, h, dv2, l=2):
    psi, horizon = grid.finer(z[:, 0, :, 0]), grid.finer(z[:, 0, :, 1])
    w, g = grid.w, grid.weight
    energy = flux(l)/np.pi*g*w*w
    e_inf, e_hor = [np.sum(energy[:, None]*np.abs(f)**2) for f in (psi, horizon)]
    axial = (l + grid.m) % 2 == 1
    row = {"energy at infinity": e_inf, "energy at the horizon": e_hor, "axial share": np.sum(energy[:, None]*np.abs(psi[:, axial])**2)/e_inf,
           "mean frequency": np.sum((energy*w)[:, None]*np.abs(psi)**2)/e_inf,
           "mean frequency at the horizon": np.sum((energy*w)[:, None]*np.abs(horizon)**2)/e_hor, "objects": {}}
    shifts = changes(grid, z, v, h, dv2)
    for name in OBJECTS:
        parts = {k: grid.transfer(name, k)*horizon for k in ("exact", "static", "absorption", "frozen", "sphere")}
        r = parts["exact"]
        size = lambda f, q: np.sqrt(np.sum(q[:, None]*np.abs(f)**2))        # noqa: E731
        sphere = lambda pick, q: None if np.isnan(parts["sphere"][:, pick]).any() else size((r - parts["sphere"])[:, pick], q)/size(r[:, pick], q)  # noqa: E731
        cell = {"energy change": np.sum(energy[:, None]*(2*(np.conj(psi)*r).real + np.abs(r)**2))/e_inf,
                "energy of R over energy at the horizon": np.sum(energy[:, None]*np.abs(r)**2)/e_hor}
        for norm, q in (("energy", g*w*w), ("strain", g*(w > CUT))):
            basis, _ = np.linalg.qr(np.column_stack([_real(f, q)/np.linalg.norm(_real(f, q)) for f in shifts.values()]))
            left = lambda f: 0. if not np.any(f) else float(np.linalg.norm(_real(f, q) - basis @ (basis.T @ _real(f, q)))/np.linalg.norm(_real(f, q)))  # noqa: E731
            cell[norm] = {"R/Psi": size(r, q)/size(psi, q), "error of static + absorption": size(r - parts["static"] - parts["absorption"], q)/size(r, q),
                          "static/R": size(parts["static"], q)/size(r, q), "absorption/R": size(parts["absorption"], q)/size(r, q),
                          "error of the frozen interior": size(r - parts["frozen"], q)/size(r, q), "error of the sphere with the same static response": sphere(slice(None), q),
                          "R left": left(r), "static left": left(parts["static"]), "absorption left": left(parts["absorption"])}
        for parity, pick in (("axial", axial), ("polar", ~axial)):
            cell[parity] = {"R/Psi": size(r[:, pick], energy)/size(psi[:, pick], energy),
                            "error of the frozen interior": size((r - parts["frozen"])[:, pick], energy)/size(r[:, pick], energy),
                            "error of the sphere with the same static response": sphere(pick, energy)}
        row["objects"][name] = cell
    return row


def echoes(grid, z, passing):
    """R/Psi in the energy norm for a surface far down at the horizon with reflectivity |R|, when its echoes do not overlap: the energy
    R^2 T^2/(1 - R^2 (1 - T^2)) of the wave at the horizon comes back (Mark et al. 2017, equation (5.11)); T^2: transmission of the barrier."""
    q = (grid.weight*grid.w**2)[:, None]
    far, near = (q*np.abs(grid.finer(z[:, 0, :, k]))**2 for k in (0, 1))
    size = lambda share: float(np.sqrt(np.sum(share*near)/np.sum(far)))      # noqa: E731
    return {"|R|=1, first echo": size(passing), "|R|=1, all echoes": size(1.), "|R|=1/2, all echoes": size(passing/4/(1 - (1 - passing)/4))}


def _real(f, q):
    f = np.sqrt(q)[:, None]*f
    return np.concatenate([f.real.ravel(), f.imag.ravel()])


def table(l=2, encounters=ENCOUNTERS, label="encounters.json"):
    start, out = time.time(), {}
    with ProcessPoolExecutor(WORKERS) as pool:
        grid = Grid(panels_for_objects(pool, l), l)
        print(f"{len(grid.base)} panels for the waves, {len(grid.fine)} for the objects, {time.time() - start:.0f} s", flush=True)
        passing = grid.finer(np.array([1/abs(Waves(l, w).a_in)**2 for p in grid.base for w in nodes(p)])[:, None])
        for rp, v in encounters:
            orbits, h, dv2 = neighbours(rp, v)
            z = radiation(pool, [_shape(*q) for q in orbits], l)
            row = {**analyse(grid, z, v, h, dv2, l), "surface at the horizon": echoes(grid, z, passing)}
            for name, cell in row["objects"].items():                       # for a source at rest there: what it adds to the static field outside
                for parity in ("axial", "polar"):
                    u, _, d, _ = static(l, rp, parity)
                    cell[parity]["|B| D/U at periastron"] = abs(response(OBJECTS[name], l, parity)[0])*d/u
            out[f"{rp:g}|{v:g}"] = row
            print(f"r_p={rp:g} v={v:g}: E={row['energy at infinity']:.4e}, horizon/infinity {row['energy at the horizon']/row['energy at infinity']:.2e}, "
                  f"axial share {row['axial share']:.3f}, mean frequency {row['mean frequency']:.3f}  ({time.time() - start:.0f} s)\n   surface at the horizon: "
                  + ", ".join(f"{k} {q:.2e}" for k, q in row["surface at the horizon"].items()))
            for name, c in row["objects"].items():
                e, s = c["energy"], c["strain"]
                print(f"   {name:17s} R/Psi {e['R/Psi']:.2e} (axial {c['axial']['R/Psi']:.1e}, polar {c['polar']['R/Psi']:.1e}; strain {s['R/Psi']:.1e})  energy {c['energy change']:+.1e}"
                      f"  static {e['static/R']:.2f} absorption {e['absorption/R']:.2f} error {e['error of static + absorption']:.2f} frozen {e['error of the frozen interior']:.2f}"
                      f" (axial {c['axial']['error of the frozen interior']:.2f})  left {e['R left']:.2f}, strain {s['R left']:.2f}", flush=True)
    save(label, {"objects": {n: {p: response(o, l, p) for p in ("axial", "polar")} for n, o in OBJECTS.items()}, "encounters": out})


def octupole():
    table(3, [(4.2, 0.), (6., 0.)], "encounters_l3.json")


def refit():
    """Least squares, in the energy norm, of  Psi_object(w) - (1 + a) exp(i w t0 - i m phi0) Psi_hole(w (1 + mu); r_p, v^2)  over all six parameters.
    Damped Gauss-Newton steps; waves and derivatives are computed anew at every trial."""
    out = {}
    with ProcessPoolExecutor(WORKERS) as pool:
        grid = Grid(panels_for_objects(pool))
        coarse, q = np.concatenate([nodes(p) for p in grid.base]), grid.weight*grid.w**2

        def trial(x):
            """The wave of the hole for these parameters and its derivatives."""
            amplitude, mass, clock, azimuth, rp, v2 = x
            orbits, h, dv2 = neighbours(rp, np.sqrt(v2) if v2 > 2e-3 else 0.)
            z = np.array(list(pool.map(_waves, [(2, y, [_shape(*o) for o in orbits]) for y in coarse*(1 + mass)], chunksize=6)))
            turn = (1 + amplitude)*np.exp(1j*(coarse[:, None]*clock - grid.m*azimuth))
            f = [turn*z[:, k, :, 0] for k in range(5)]
            d = (f[3] - f[4])/(2*dv2)
            if v2 <= 2e-3:                                                  # quadratic in v^2 through 0, dv2, 2 dv2, also a little below the parabola
                d, bend = (-3*f[0] + 4*f[3] - f[4])/(2*dv2), (f[0] - 2*f[3] + f[4])/dv2**2
                f[0], d = f[0] + v2*d + v2*v2/2*bend, d + v2*bend
            parts = [f[0]/(1 + amplitude), coarse[:, None]/(1 + mass)*grid.slope(z[:, 0, :, 0])*turn, 1j*coarse[:, None]*f[0], -1j*grid.m*f[0], (f[1] - f[2])/(2*h), d]
            return _real(grid.finer(f[0]), q), np.column_stack([_real(grid.finer(g), q) for g in parts])
        for rp, v, name in ((4.02, 0., "gravastar 0.30"), (4.2, 0., "gravastar 0.40"), (4.2, 0., "surface +1/2"), (5., .3, "gravastar 0.40")):
            x = np.array([0., 0., 0., 0., rp, v*v])
            z = radiation(pool, [_shape(rp, v)])
            extra = _real(grid.transfer(name, "exact")*grid.finer(z[:, 0, :, 1]), q)
            now, slopes = trial(x)
            goal, total, damping, history = now + extra, np.linalg.norm(extra), 1e-3, []
            linear = np.linalg.norm(extra - slopes @ np.linalg.lstsq(slopes, extra, rcond=None)[0])/total
            for _ in range(9):
                rest, size = goal - now, np.linalg.norm(slopes, axis=0)
                m = slopes/size
                while True:
                    step = np.linalg.solve(m.T @ m + damping*np.eye(6), m.T @ rest)/size
                    new = x + step
                    if new[4] - critical(np.sqrt(max(new[5], 0.))) > .3*(x[4] - critical(np.sqrt(max(x[5], 0.)))) and new[5] > -.01:
                        break
                    damping = max(4*damping, 1e-3)                          # the step would lead to capture
                there, there_slopes = trial(new)
                before, after = np.linalg.norm(rest), np.linalg.norm(goal - there)
                history.append(float(after/total))
                if after < before:
                    x, now, slopes, damping = new, there, there_slopes, damping/10
                    if before - after < 1e-4*before:
                        break
                else:
                    damping = max(10*damping, 1e-2)
            out[f"{rp:g}|{v:g}|{name}"] = {"linear": float(linear), "full fit": float(np.linalg.norm(goal - now)/total), "trials": history,
                                           "parameters": dict(zip(("amplitude", "mass", "clock", "azimuth", "periastron", "v^2"), x.tolist()))}
            print(rp, v, name, "left: linear %.4f, full fit %.4f" % (linear, np.linalg.norm(goal - now)/total), " trials", " ".join("%.4f" % h for h in history), np.round(x, 5), flush=True)
    save("refit.json", out)


def waveforms(rp=4.2, v=0.):
    """Psi and R for m = 2 as functions of retarded time."""
    out, u = {}, np.arange(-120., 260.01, .5)
    with ProcessPoolExecutor(WORKERS) as pool:
        grid = Grid(panels_for_objects(pool))
        z = radiation(pool, [_shape(rp, v)])
        psi, horizon = grid.finer(z[:, 0, :, 0]), grid.finer(z[:, 0, :, 1])
        plus, minus = list(grid.m).index(2), list(grid.m).index(-2)

        def back(f):
            e = np.exp(-1j*np.outer(u, grid.w))*grid.weight
            return ((e @ f[:, plus]) + np.conj(e @ f[:, minus]))/(2*np.pi)   # Psi_{l,-m}(w) = conj Psi_{lm}(-w) for even m
        digits = lambda q: [float(f"{x:.6g}") for x in q]                    # noqa: E731
        out = {"u": u.tolist(), "hole": digits(back(psi).real), "objects": {n: digits(back(grid.transfer(n, "exact")*horizon).real) for n in OBJECTS}}
    save("waveforms.json", {"periastron": rp, "velocity": v, **out})


if __name__ == "__main__":
    globals()[sys.argv[1]](*map(float, sys.argv[2:]))
