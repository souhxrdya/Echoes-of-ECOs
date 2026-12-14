"""The unknown-mass fit (METHOD.md, sec. 5).

The second member b is read on the reference a's clock with a mass ratio mu = M_b / M_a and a source-clock delay tau
applied to the whole record before any cut,

    B(t; mu, tau) = g(t) b(p + (t - p - tau) / mu)          (p: the pivot, 0 = the common source time),

and both members are cut on the same fixed samples of the window on a's clock (gate g).  b between its samples is a
not-a-knot spline through its whole computed record; no trial ever needs a sample outside the record's usable support
(checked once for the whole parameter domain).  Positive tau delays b.

The phase is the analytic phase of the gated segment in the zero-extension limit: R_phi = cos(phi) + sin(phi) H, with
H the ideal discrete Hilbert transformer (response -i sgn(w) on (-pi/dt, pi/dt)) of the segment extended by the
gate's own zeros.  There is no frame and no zero-frequency bin: a finite segment's spectrum is continuous, its value at
w = 0 has no weight, and R_phi is orthogonal on the zero-extended sequence space.  For a trial (mu, tau)

    max_phi <A, R_phi B> / (|A| |B|) = sqrt(P^2 + Q^2) / (|A| |B|),   P = <A, B>,  Q = <H A, B>,  phi* = atan2(-Q, P),

where phi* is the rotation applied to b's segment (R_phi cos(wt) = cos(wt - phi)), the reference quadrature H A is
computed once by exact linear convolution, and |B| is recomputed for every trial.  The mismatch is scored in the form

    M = (|b^ - p a^ - q h^|^2 + q^2 l) / (1 + sqrt(p^2 + q^2)),   p = <a^, b^>,  q = <h^, b^>,

(a^ = A / |A|, h^ = H A / |A| on the window, l = 1 - |h^|^2 the share of H A outside the window), which equals
1 - sqrt(p^2 + q^2) and keeps its relative accuracy as the overlap approaches one.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import Dict, List, Optional

import numpy as np
from scipy.optimize import minimize, minimize_scalar

from . import conventions as C
from . import core

MF = C.MASS_FIT
# the scales of the scaled search coordinates x = ln(mu) / HX, y = tau / HY: one production grid step each
HX = math.log(MF["mu_hi"] / MF["mu_lo"]) / (MF["n_mu"] - 1)
HY = C.DT


class UndefinedError(ValueError):
    """A normalized statistic with a vanishing or non-finite norm (METHOD.md sec. 10, UNDEFINED)."""


# ------------------------------------------------------------------------------------------------ the quadrature
def hilbert_kernel(n: int) -> np.ndarray:
    """h_k = 2 / (pi k) for odd k, 0 for even k, k = -(n-1) ... n-1: the ideal discrete Hilbert transformer."""
    k = np.arange(-(n - 1), n)
    h = np.zeros(k.size)
    odd = (k % 2) != 0
    h[odd] = 2.0 / (math.pi * k[odd])
    return h


def quadrature(x: np.ndarray) -> np.ndarray:
    """(H x) on the support of the finite sequence x extended by zeros: exact linear convolution (direct sums)."""
    x = np.asarray(x, dtype=float)
    n = x.size
    return np.convolve(x, hilbert_kernel(n))[n - 1:2 * n - 1]


def rotate(x: np.ndarray, phi: float, reach: int) -> np.ndarray:
    """R_phi x on the support of x widened by ``reach`` samples on each side (direct sums; for checks)."""
    x = np.asarray(x, dtype=float)
    z = np.concatenate([np.zeros(reach), x, np.zeros(reach)])
    return math.cos(phi) * z + math.sin(phi) * quadrature(z)


# ------------------------------------------------------------------------------------------------ settings
@dataclass(frozen=True)
class MassSettings:
    """One definition of the fit; each variant changes one choice (METHOD.md sec. 8)."""
    name: str = "production"
    kind: str = "production"            # production, numerical (same question) or question (a changed question)
    window: tuple = MF["window"]        # on the reference's clock
    mu_lo: float = MF["mu_lo"]
    mu_hi: float = MF["mu_hi"]
    tau_max: float = MF["tau_max"]
    pivot: float = MF["pivot"]
    n_mu: int = MF["n_mu"]              # log grid in mu (odd, mu_lo mu_hi = 1: mu = 1 is its middle node)
    tau_sub: int = MF["tau_sub"]        # tau grid nodes per sample interval
    stagger: bool = False               # nodes half a step from the production ones (both coordinates)
    order: int = MF["interp_order"]
    stride: int = 1                     # the spline runs through every stride-th sample of b
    ramp: float = C.WHITE_GATE
    optimizer: str = "lbfgsb"           # or "nelder-mead"
    start_offset: float = 0.0           # every refinement starts this many search-grid steps from its candidate in
                                        # ln mu and in tau (the optimizer-floor checks; 0 in production)
    swap: bool = False                  # the second member is the reference
    purpose: str = "the production fit"

    def describe(self) -> dict:
        out = {"name": self.name, "kind": self.kind, "purpose": self.purpose, "window": list(self.window),
               "mu_range": [self.mu_lo, self.mu_hi], "tau_max": self.tau_max, "pivot": self.pivot,
               "n_mu": self.n_mu, "tau_sub": self.tau_sub, "stagger": self.stagger, "spline_order": self.order,
               "stride": self.stride, "ramp": self.ramp, "optimizer": self.optimizer,
               "reference": "b" if self.swap else "a"}
        if self.start_offset:
            out["start_offset_steps"] = self.start_offset
        return out


MASS_PRODUCTION = MassSettings()


def window_cap(t: np.ndarray, mu_lo: float, tau_max: float, pivot: float = 0.0,
               edge: float = MF["record_edge"]) -> float:
    """The latest window end (on the reference's clock) whose every trial of the domain reads b inside
    [t_0, t_last - edge]: the corner mu = mu_lo, tau = -tau_max decides, t2 = p + mu_lo (t_last - edge - p) - tau_max."""
    t_last = float(np.asarray(t, dtype=float)[-1])
    return pivot + mu_lo * (t_last - edge - pivot) - tau_max


def mass_variants() -> Dict[str, MassSettings]:
    """The declared variants (METHOD.md sec. 8).  numerical: the same question computed differently; question: a
    changed assumption; control: the production assumptions on a variant's shorter window."""
    p = MASS_PRODUCTION
    lo, hi, closed = p.window
    w20, w50 = (C.MASS_SHIFT_WINDOWS[20.0], C.MASS_SHIFT_WINDOWS[50.0])
    num = dict(kind="numerical")
    q = dict(kind="question")
    return {
        "quintic": replace(p, name="quintic", order=5, purpose="interpolation: quintic spline", **num),
        "stride2": replace(p, name="stride2", stride=2, purpose="sampling: cubic spline through every second sample",
                           **num),
        "nelder_mead": replace(p, name="nelder_mead", optimizer="nelder-mead",
                               purpose="optimizer: Nelder-Mead refinement from the same candidates", **num),
        "start_plus": replace(p, name="start_plus", start_offset=MF["start_offset"],
                              purpose="optimizer floor: every refinement started a quarter search-grid step above its "
                                      "candidate in ln mu and in tau", **num),
        "start_minus": replace(p, name="start_minus", start_offset=-MF["start_offset"],
                               purpose="optimizer floor: every refinement started a quarter search-grid step below "
                                       "its candidate in ln mu and in tau", **num),
        "grid_dense": replace(p, name="grid_dense", n_mu=2 * p.n_mu - 1, tau_sub=2 * p.tau_sub,
                              purpose="search: grid twice as dense in mu and tau", **num),
        "grid_staggered": replace(p, name="grid_staggered", stagger=True,
                                  purpose="search: grid nodes half a step from the production ones", **num),
        "start180": replace(p, name="start180", window=(180.0, hi, closed), purpose="window starting at 180 M", **q),
        "start200": replace(p, name="start200", window=(200.0, hi, closed), purpose="window starting at 200 M", **q),
        "end360": replace(p, name="end360", window=(lo, 360.0, closed), purpose="window ending at 360 M", **q),
        "tukey5": replace(p, name="tukey5", ramp=C.WHITE_GATE_VARIANT, purpose="5 M Tukey gate", **q),
        "tau20": replace(p, name="tau20", tau_max=20.0, window=w20,
                         purpose="|tau| <= 20 M (needs the shorter window of ctl_tau20)", **q),
        "ctl_tau20": replace(p, name="ctl_tau20", kind="control", window=w20,
                             purpose="production |tau| <= 5 M on tau20's window"),
        "tau50": replace(p, name="tau50", tau_max=50.0, window=w50,
                         purpose="|tau| <= 50 M (needs the shorter window of ctl_tau50)", **q),
        "ctl_tau50": replace(p, name="ctl_tau50", kind="control", window=w50,
                             purpose="production |tau| <= 5 M on tau50's window"),
        "prompt_clock": replace(p, name="prompt_clock", pivot=C.MASS_PROMPT_PIVOT,
                                purpose="the delay bound |tau| <= 5 M holds at the BH prompt peak, not at the source "
                                        "time", **q),
        "swap": replace(p, name="swap", swap=True, purpose="the second member is the reference (mu = M_a / M_b)", **q),
    }


# ------------------------------------------------------------------------------------------------ the objective
@dataclass
class Nodes:
    tau: np.ndarray                     # every node, sorted
    lattice: list                       # (frac, q indices, columns): tau = (q + frac) dt
    direct: list                        # (column, tau) evaluated point by point


class Objective:
    """M(mu, tau) of the reference a against b (METHOD.md sec. 5) on fixed comparison nodes: the window's samples of
    the common grid (production), or level r of the window's cell grid with both members read from their native
    records (``Objective.on_cells``, the comparison-grid study)."""

    def __init__(self, a: np.ndarray, b: np.ndarray, t: np.ndarray, ms: MassSettings = MASS_PRODUCTION):
        if ms.swap:
            a, b = b, a
        self._domain(ms)
        t = np.asarray(t, dtype=float)
        self.ms, self.t = ms, t
        self.dt = float(t[1] - t[0])
        self.search_dt, self.ratio, self.level = self.dt, 1, None
        self.idx = core.window_indices(t, ms.window)
        self.k0, self.k1, self.off = int(self.idx[0]), int(self.idx[-1]), 0.0
        self.tw = t[self.idx]
        self.spl = core.Rescaled(b, t, ms.order, ms.stride)
        f = self.spl.f
        self._setup(np.asarray(a, dtype=float)[self.idx], f, f.derivative(), self.spl.lo, self.spl.hi)

    @classmethod
    def on_cells(cls, a_src, b_src, t: np.ndarray, r: int, ms: MassSettings = MASS_PRODUCTION) -> "Objective":
        """Level r of the comparison grid (METHOD.md sec. 5, 'Comparison grid').  The window's n production samples
        t_k = k h are the midpoints of n cells of width h; level r divides each cell into r and compares at the n r
        sub-cell midpoints t_j = t_first - h/2 + (j + 1/2) h/r, on the same fixed cell edges.  a and b are read from
        their native records (core.NativeSum, the same interpolants at every level) and the quadrature is recomputed on
        the level's own nodes.  The search grid keeps the production resolution (mu nodes, tau step h); the delay
        domain, the gate and the score are the production ones.  Level 1 has the production nodes exactly."""
        r = int(r)
        if r < 1:
            raise ValueError("the refinement level must be a positive integer")
        if ms.swap:
            a_src, b_src = b_src, a_src
        self = cls.__new__(cls)
        self._domain(ms)
        t = np.asarray(t, dtype=float)
        h = float(t[1] - t[0])
        self.ms, self.t = ms, t
        self.dt, self.search_dt, self.ratio, self.level = h / r, h, r, r
        self.idx = core.window_indices(t, ms.window)
        n = self.idx.size * r
        two_c = 2 * int(self.idx[0]) * r - (r - 1)            # 2 x (the first node's lattice coordinate)
        self.k0, self.off = two_c // 2, (two_c % 2) / 2.0
        self.k1 = self.k0 + n - 1
        self.tw = (np.arange(self.k0, self.k1 + 1) + self.off) * self.dt
        self.spl = b_src
        self._setup(a_src.f(self.tw), b_src.f, b_src.df, b_src.lo, b_src.hi)
        return self

    def _domain(self, ms: MassSettings) -> None:
        if not (0.0 < ms.mu_lo <= 1.0 <= ms.mu_hi) or ms.n_mu % 2 != 1 or ms.tau_max < 0:
            raise ValueError("the mu range must contain 1 with an odd grid, and tau_max >= 0")

    def _setup(self, a_nodes: np.ndarray, f, df, lo: float, hi: float) -> None:
        ms = self.ms
        self.g = core.gate(self.tw.size, ms.ramp, self.dt)
        A = self.g * np.asarray(a_nodes, dtype=float)
        if not np.all(np.isfinite(A)):
            raise core.SupportError("the reference has uncomputed samples in the window")
        nA = float(math.sqrt(A @ A))
        if not (nA > 0.0 and math.isfinite(nA)):
            raise UndefinedError("the reference vanishes on the window")
        self.A, self.nA = A, nA
        self.Ah = quadrature(A)                         # the quadrature of this level's own nodes
        self.a_hat, self.h_hat = A / nA, self.Ah / nA
        self.ell = max(0.0, 1.0 - float(self.h_hat @ self.h_hat))
        self.Ag, self.Ahg, self.g2 = A * self.g, self.Ah * self.g, self.g * self.g
        self.f, self.df, self.lo, self.hi = f, df, lo, hi
        self.require()
        self.n_eval = 0
        self.bounds = [(math.log(ms.mu_lo) / HX, math.log(ms.mu_hi) / HX), (-ms.tau_max / HY, ms.tau_max / HY)]

    # -------------------------------------------------------------------------------------------- support
    def times(self, mu: float, tau: float, tw=None) -> np.ndarray:
        p = self.ms.pivot
        return p + ((self.tw if tw is None else tw) - p - tau) / mu

    def require(self) -> None:
        """Refuse the whole domain unless every trial reads b inside its usable support.  s is affine in t and tau
        and monotonic in mu, so the window ends at the domain's corners decide."""
        ms = self.ms
        s = [self.times(mu, tau, self.tw[[0, -1]]) for mu in (ms.mu_lo, ms.mu_hi) for tau in (-ms.tau_max, ms.tau_max)]
        lo, hi = min(x.min() for x in s), max(x.max() for x in s)
        if lo < self.lo or hi > self.hi:
            raise core.SupportError(
                f"the domain mu in [{ms.mu_lo:g}, {ms.mu_hi:g}], |tau| <= {ms.tau_max:g} M about t = {ms.pivot:g} M "
                f"reads b on [{lo:.4f}, {hi:.4f}] M; its usable support is [{self.lo:.4f}, {self.hi:.4f}] M")

    def segment(self, mu: float, tau: float) -> np.ndarray:
        s = self.times(mu, tau)
        if s[0] < self.lo or s[-1] > self.hi:
            raise core.SupportError(f"(mu, tau) = ({mu:g}, {tau:g}) leaves b's usable support")
        return self.g * self.f(s)

    # -------------------------------------------------------------------------------------------- point values
    def _score(self, B: np.ndarray) -> tuple:
        nB = float(math.sqrt(B @ B))
        if not (nB > 0.0 and math.isfinite(nB)):
            raise UndefinedError("the trial segment vanishes or is not finite")
        bh = B / nB
        p, q = float(self.a_hat @ bh), float(self.h_hat @ bh)
        r = bh - p * self.a_hat - q * self.h_hat
        rho = math.sqrt(p * p + q * q)
        M = (float(r @ r) + q * q * self.ell) / (1.0 + rho)
        return M, p, q, nB, rho

    def point(self, mu: float, tau: float) -> dict:
        self.n_eval += 1
        B = self.segment(mu, tau)
        M, p, q, nB, rho = self._score(B)
        return {"mu": float(mu), "tau": float(tau), "M": M, "phi": math.atan2(-q, p),
                "A": rho * self.nA / nB}                          # a ~ A R_phi B

    def fun_grad(self, z) -> tuple:
        """M and its gradient in the scaled coordinates (x = ln mu / HX, y = tau / HY)."""
        self.n_eval += 1
        mu, tau = math.exp(z[0] * HX), z[1] * HY
        s = self.times(mu, tau)
        if s[0] < self.lo or s[-1] > self.hi:
            raise core.SupportError(f"(mu, tau) = ({mu:g}, {tau:g}) leaves b's usable support")
        B = self.g * self.f(s)
        dfs = self.g * self.df(s)
        M, p, q, nB, rho = self._score(B)
        if rho == 0.0:
            return M, np.zeros(2)
        P, Q, N = p * self.nA * nB, q * self.nA * nB, nB * nB
        grads = []
        for dB in (dfs * (-(s - self.ms.pivot)), dfs * (-1.0 / mu)):      # d/d ln mu, d/d tau
            dP, dQ, dN = float(self.A @ dB), float(self.Ah @ dB), 2.0 * float(B @ dB)
            r = math.sqrt(P * P + Q * Q)
            dm = ((P * dP + Q * dQ) / r - r * dN / (2.0 * N)) / (self.nA * nB)
            grads.append(-dm)
        return M, np.array([grads[0] * HX, grads[1] * HY])

    def fun(self, z) -> float:
        return self.point(math.exp(z[0] * HX), z[1] * HY)["M"]

    # -------------------------------------------------------------------------------------------- grids
    def mu_nodes(self) -> np.ndarray:
        ms = self.ms
        x = np.linspace(math.log(ms.mu_lo), math.log(ms.mu_hi), ms.n_mu)
        if ms.stagger:
            x = np.concatenate([[x[0]], 0.5 * (x[1:] + x[:-1]), [x[-1]]])
            return np.exp(x)
        mu = np.exp(x)
        if abs(math.log(ms.mu_lo) + math.log(ms.mu_hi)) < 1e-12:
            mu[ms.n_mu // 2] = 1.0                       # the log-midpoint is mu = 1 exactly
        return mu

    def tau_nodes(self) -> Nodes:
        """The search's tau nodes (step h / tau_sub, h the production spacing, at every comparison level) and their
        decomposition tau = (q + frac) dt on the comparison lattice of spacing dt, for the correlation rows."""
        ms, dt = self.ms, self.dt
        step = self.search_dt / ms.tau_sub
        off = 0.5 if ms.stagger else 0.0
        kmax = int(math.floor(ms.tau_max / step - off + 1e-9))
        kmin = -int(math.floor(ms.tau_max / step + off + 1e-9))
        ks = np.arange(kmin, kmax + 1)
        taus = (ks + off) * step
        edges = [x for x in (-ms.tau_max, ms.tau_max) if np.min(np.abs(taus - x)) > 1e-9 * max(1.0, ms.tau_max)]
        allt = np.sort(np.concatenate([taus, edges]))
        col = {round(x, 9): i for i, x in enumerate(allt)}
        lattice = []
        if self.ratio == 1:
            for r in range(ms.tau_sub):
                sel = (np.mod(ks, ms.tau_sub) == r)
                if not np.any(sel):
                    continue
                frac = (r + off) / ms.tau_sub
                q = (ks[sel] - r) // ms.tau_sub
                cols = np.array([col[round(x, 9)] for x in taus[sel]])
                lattice.append((frac, q, cols))
        else:
            # (k + off) step / dt = (2k + 2 off) ratio / (2 tau_sub) comparison steps, in exact integer arithmetic
            num = (2 * ks + int(round(2 * off))) * self.ratio
            den = 2 * ms.tau_sub
            q_all, rem = num // den, num % den
            for rr in sorted(set(rem.tolist())):
                sel = rem == rr
                cols = np.array([col[round(x, 9)] for x in taus[sel]])
                lattice.append((rr / den, q_all[sel], cols))
        direct = [(col[round(x, 9)], float(x)) for x in edges]
        return Nodes(allt, lattice, direct)

    def row(self, mu: float, nodes: Nodes) -> np.ndarray:
        """M at every tau node for one mu (the lattice nodes by correlation, the range ends point by point)."""
        out = np.empty(nodes.tau.size)
        i0, i1 = self.k0, self.k1
        p = self.ms.pivot
        for frac, q, cols in nodes.lattice:
            qmin, qmax = int(q.min()), int(q.max())
            k = np.arange(i0 - qmax, i1 - qmin + 1)
            if self.off == 0.0:
                s = p + ((k - frac) * self.dt - p) / mu
            else:                                        # a node lattice offset by half a step (refined cells)
                s = p + ((k + (self.off - frac)) * self.dt - p) / mu
            if s[0] < self.lo or s[-1] > self.hi:
                raise core.SupportError(f"mu = {mu:g} leaves b's usable support on the grid")
            c = self.f(s)
            d = int(np.gcd.reduce(q - qmin)) if q.size > 1 else 1
            if d <= 1:
                P = np.correlate(c, self.Ag, "valid")
                Q = np.correlate(c, self.Ahg, "valid")
                N = np.correlate(c * c, self.g2, "valid")
            else:
                # only every d-th lag is a node (a refined comparison level): d interleaved correlations,
                # P[m] = sum_rho sum_i c[d (m + i) + rho] Ag[d i + rho]
                L = (qmax - qmin) // d
                P, Q, N = np.zeros(L + 1), np.zeros(L + 1), np.zeros(L + 1)
                c2 = c * c
                for rho in range(d):
                    a_r, h_r, g_r = self.Ag[rho::d], self.Ahg[rho::d], self.g2[rho::d]
                    m = a_r.size + L
                    P += np.correlate(c[rho::d][:m], a_r, "valid")
                    Q += np.correlate(c[rho::d][:m], h_r, "valid")
                    N += np.correlate(c2[rho::d][:m], g_r, "valid")
            if np.any(~(N > 0.0)) or not np.all(np.isfinite(N)):
                raise UndefinedError(f"a trial segment vanishes or is not finite at mu = {mu:g}")
            vals = 1.0 - np.sqrt(P * P + Q * Q) / (self.nA * np.sqrt(N))
            out[cols] = vals[(qmax - q) // d]
            self.n_eval += q.size
        for c_, tau in nodes.direct:
            out[c_] = self.point(mu, tau)["M"]
        return out

    def grid(self) -> tuple:
        mus, nodes = self.mu_nodes(), self.tau_nodes()
        return mus, nodes.tau, np.array([self.row(mu, nodes) for mu in mus])

    # -------------------------------------------------------------------------------------------- refinement
    def _step(self, opt: str, z0: np.ndarray) -> np.ndarray:
        lo = np.array([b[0] for b in self.bounds])
        hi = np.array([b[1] for b in self.bounds])
        if opt == "lbfgsb":
            res = minimize(self.fun_grad, z0, jac=True, method="L-BFGS-B", bounds=self.bounds,
                           options={"ftol": 0.0, "gtol": 1e-13, "maxiter": 2000, "maxls": 60})
        elif opt == "nelder-mead":
            simplex = np.array([z0, z0 + [0.5, 0.0], z0 + [0.0, 0.5]])
            simplex = np.where(simplex > hi, 2 * z0 - simplex, simplex)
            simplex = np.clip(simplex, lo, hi)
            res = minimize(self.fun, z0, method="Nelder-Mead", bounds=self.bounds,
                           options={"xatol": 1e-10, "fatol": 0.0, "maxiter": 20000, "maxfev": 20000,
                                    "initial_simplex": simplex})
        else:
            raise ValueError(f"optimizer {opt}")
        return np.clip(res.x, lo, hi)

    def refine(self, mu0: float, tau0: float, optimizer: Optional[str] = None) -> dict:
        """The local minimum reached from (mu0, tau0) inside the domain: the optimizer is restarted from where it
        stopped (fresh memory or simplex) until the point passes the stationarity test, at most MF["restarts"] times,
        and the converged point is polished (``polish``); a point that never passes is returned with converged = False
        and is not a minimum.  A check with a start offset starts every refinement that many grid steps away."""
        opt = optimizer or self.ms.optimizer
        s = self.ms.start_offset
        if s:                                             # an optimizer-floor check: a displaced start
            mu0, tau0 = mu0 * math.exp(s * HX), tau0 + s * HY
        z = np.array([math.log(mu0) / HX, tau0 / HY])
        z = np.clip(z, [b[0] for b in self.bounds], [b[1] for b in self.bounds])
        start = self._flags(self.point(math.exp(z[0] * HX), z[1] * HY))
        best = start
        for _ in range(MF["restarts"] + 1):
            z = self._step(opt, z)
            pt = self._flags(self.point(math.exp(z[0] * HX), z[1] * HY))
            if pt["M"] <= best["M"]:                      # never return a point above the start
                best = pt
            if best["converged"]:
                break
            z = np.array([math.log(best["mu"]) / HX, best["tau"] / HY])
        best = self.polish(best)
        best["restarts"] = _
        return best

    def polish(self, pt: dict, free=(True, True), bounds=None) -> dict:
        """Newton's method on the analytic gradient from a converged refinement (METHOD.md sec. 5, 'Refinement').

        Along a flat valley M changes by less than its roundoff over a stretch of the valley, and a line search that
        compares values of M stops anywhere on it; the analytic gradient still resolves the stationary point.  Each
        step solves H s = -g on the coordinates that are free and not held at a bound (the gradient pointing out of
        the domain), H from differences of the analytic gradient.  It is taken only when H is positive definite
        there, the step is at most MF["merge"] grid steps (the same minimum) and stays inside the bounds, the largest
        free gradient component decreases, and M stays within MF["polish_rise"] of the converged point's value; at most
        MF["polish_steps"] steps.  A point that has not converged is returned unchanged, and so is one whose polished
        point would fail the stationarity test."""
        if not pt.get("converged"):
            return pt
        bounds = bounds or self.bounds
        lo = np.array([b[0] for b in bounds])
        hi = np.array([b[1] for b in bounds])
        z = np.array([math.log(pt["mu"]) / HX, pt["tau"] / HY])
        M0, g = self.fun_grad(z)
        best, steps = pt, 0
        for _ in range(MF["polish_steps"]):
            act = [i for i in range(2) if free[i] and not (z[i] <= lo[i] + 1e-9 and g[i] > 0
                                                            or z[i] >= hi[i] - 1e-9 and g[i] < 0)]
            if not act:
                break
            gmax = max(abs(float(g[i])) for i in act)
            if gmax == 0.0:
                break
            H = self.hessian(math.exp(z[0] * HX), z[1] * HY)[np.ix_(act, act)]
            if not np.all(np.isfinite(H)) or float(np.linalg.eigvalsh(H).min()) <= 0.0:
                break
            step = -np.linalg.solve(H, g[act])
            if not np.all(np.isfinite(step)) or float(np.max(np.abs(step))) > MF["merge"]:
                break
            zn = z.copy()
            zn[act] += step
            if np.any(zn < lo) or np.any(zn > hi):
                break
            Mn, gn = self.fun_grad(zn)
            if not (max(abs(float(gn[i])) for i in act) < gmax and Mn <= M0 + MF["polish_rise"]):
                break
            z, g, steps = zn, gn, steps + 1
        if steps:
            new = self._flags(self.point(math.exp(z[0] * HX), z[1] * HY), free)
            if new["converged"]:                          # (a held coordinate's gradient could turn inward)
                best = new
                best["polished"] = steps
        return best

    def projected_gradient(self, pt: dict, free=(True, True)) -> float:
        """max |component| of the gradient projected on the domain at pt (scaled coordinates): zero for a component
        held at a bound by a gradient pointing out of the domain."""
        z = np.array([math.log(pt["mu"]) / HX, pt["tau"] / HY])
        g = self.fun_grad(z)[1]
        out = 0.0
        for i in range(2):
            if not free[i]:
                continue
            lo, hi = self.bounds[i]
            if z[i] <= lo + 1e-9 and g[i] > 0 or z[i] >= hi - 1e-9 and g[i] < 0:
                continue
            out = max(out, abs(float(g[i])))
        return out

    def refine_tau(self, mu: float, tau0: float, lo: float, hi: float) -> dict:
        """The minimum over tau in [lo, hi] at fixed mu (bounded, the analytic tau-derivative, restarted as refine and
        polished inside [lo, hi])."""
        x = math.log(mu) / HX

        def fg(y):
            M, g = self.fun_grad(np.array([x, y[0]]))
            return M, np.array([g[1]])

        s = self.ms.start_offset
        if s:                                             # an optimizer-floor check: a displaced start
            tau0 = min(max(tau0 + s * HY, lo), hi)
        best = self._flags(self.point(mu, tau0), (False, True))
        y = tau0 / HY
        for _ in range(MF["restarts"] + 1):
            res = minimize(fg, np.array([y]), jac=True, method="L-BFGS-B", bounds=[(lo / HY, hi / HY)],
                           options={"ftol": 0.0, "gtol": 1e-13, "maxiter": 500, "maxls": 60})
            pt = self._flags(self.point(mu, float(np.clip(res.x[0], lo / HY, hi / HY)) * HY), (False, True))
            if pt["M"] <= best["M"]:
                best = pt
            if best["converged"]:
                break
            y = best["tau"] / HY
        return self.polish(best, (False, True), [self.bounds[0], (lo / HY, hi / HY)])

    def _flags(self, pt: dict, free=(True, True)) -> dict:
        ms = self.ms
        x = math.log(pt["mu"]) / HX
        pt["boundary_mu"] = float(min(abs(x - self.bounds[0][0]), abs(x - self.bounds[0][1])) <= 1e-6)
        pt["boundary_tau"] = float(ms.tau_max - abs(pt["tau"]) <= 1e-6 * HY)
        pt["pgrad"] = self.projected_gradient(pt, free)
        pt["converged"] = pt["pgrad"] <= MF["g_accept"]
        return pt

    def hessian(self, mu: float, tau: float, h: float = 1e-3) -> np.ndarray:
        """Hessian of M in the scaled coordinates by differences of the analytic gradient (one-sided at a bound)."""
        z = np.array([math.log(mu) / HX, tau / HY])
        H = np.zeros((2, 2))
        for i in range(2):
            e = np.zeros(2)
            e[i] = h
            up = z + e if z[i] + h <= self.bounds[i][1] else z
            dn = z - e if z[i] - h >= self.bounds[i][0] else z
            H[:, i] = (self.fun_grad(up)[1] - self.fun_grad(dn)[1]) / (up[i] - dn[i])
        return 0.5 * (H + H.T)


# ------------------------------------------------------------------------------------------------ minima
def grid_minima(G: np.ndarray) -> np.ndarray:
    """Nodes not above any of their (up to 8) neighbours; of equal neighbours only the first in raster order."""
    n1, n2 = G.shape
    pad = np.full((n1 + 2, n2 + 2), np.inf)
    pad[1:-1, 1:-1] = G
    c = pad[1:-1, 1:-1]
    ok = np.isfinite(G)
    for di in (-1, 0, 1):
        for dj in (-1, 0, 1):
            if di == 0 and dj == 0:
                continue
            nb = pad[1 + di:n1 + 1 + di, 1 + dj:n2 + 1 + dj]
            earlier = di < 0 or (di == 0 and dj < 0)
            ok &= (c < nb) if earlier else (c <= nb)
    return np.argwhere(ok)


def scaled_distance(p: dict, q: dict) -> float:
    """Max-norm distance in production grid steps (ln mu / HX, tau / HY)."""
    return max(abs(math.log(p["mu"] / q["mu"])) / HX, abs(p["tau"] - q["tau"]) / HY)


def merge(points: List[dict], tol: float = MF["merge"]) -> List[dict]:
    """Distinct minima, lowest first: only refined points that pass the stationarity test (projected gradient at most
    MF["g_accept"] per grid step), and a point within ``tol`` steps of a lower one is the same minimum."""
    out = []
    for p in sorted((q for q in points if q.get("converged", True)), key=lambda r: r["M"]):
        if all(scaled_distance(p, q) > tol for q in out):
            out.append(p)
    return out


def row_minima(obj: Objective, mu: float) -> List[dict]:
    """Every local minimum over tau at fixed mu (distinct tau branches), refined, lowest first."""
    nodes = obj.tau_nodes()
    vals = obj.row(mu, nodes)
    tau = nodes.tau
    n = tau.size
    out = []
    for j in range(n):
        left = vals[j - 1] if j > 0 else math.inf
        right = vals[j + 1] if j < n - 1 else math.inf
        if vals[j] < left and vals[j] <= right:
            lo, hi = tau[max(j - 1, 0)], tau[min(j + 1, n - 1)]
            out.append(obj.refine_tau(mu, float(tau[j]), float(lo), float(hi)))
    return merge(out)


def barrier(obj: Objective, p: dict, q: dict, n: int = 41) -> float:
    """max of M on the straight segment between two minima (scaled coordinates) minus the higher of the two."""
    z0 = np.array([math.log(p["mu"]) / HX, p["tau"] / HY])
    z1 = np.array([math.log(q["mu"]) / HX, q["tau"] / HY])
    top = max(obj.fun(z0 + s * (z1 - z0)) for s in np.linspace(0.0, 1.0, n))
    return top - max(p["M"], q["M"])


# ------------------------------------------------------------------------------------------------ the fit
def fit(a: np.ndarray, b: np.ndarray, t: np.ndarray, ms: MassSettings = MASS_PRODUCTION, keep_grid: bool = False,
        starts=(), obj: Optional[Objective] = None) -> dict:
    """The constrained minimum of M over the domain with every distinct local minimum (METHOD.md sec. 5).

    Candidates: every local minimum of the (mu, tau) grid (edges and corners included), the mu = 1 optimum and the
    given starts, each refined inside the domain; refined points within MF["merge"] grid steps are one minimum."""
    obj = obj or Objective(a, b, t, ms)
    mus, taus, G = obj.grid()
    one = row_minima(obj, 1.0)
    cand = [(float(mus[i]), float(taus[j])) for i, j in grid_minima(G)]
    cand += [(r["mu"], r["tau"]) for r in one] + [tuple(s) for s in starts]
    pts = [obj.refine(m, x) for m, x in cand]
    basins = merge(pts)
    if not basins:
        raise UndefinedError("no refinement passed the stationarity test")
    out = {"basins": basins, "mu1": one, "n_candidates": len(cand), "grid_shape": list(G.shape), "obj": obj,
           "n_unconverged": sum(1 for p in pts if not p["converged"])}
    if keep_grid:
        out["grid"] = {"mu": mus, "tau": taus, "M": G}
    return out


def identify(H, g, mu: float, tau: float, at: tuple, delta: Optional[float], ms: MassSettings = MASS_PRODUCTION) -> dict:
    """Half-widths in mu (relative) and tau (M) of the region M <= M* + delta about a minimum at (mu, tau), from the
    local model in the scaled coordinates (Hessian H, gradient g): quadratic in a free coordinate, linear (delta / |g|,
    into the domain) in a coordinate held at a bound, and whether the location is identified.  It is identified only
    when both coordinates are free, the curvature is positive and the region closes inside the domain: a coordinate
    held at its bound is a constraint of the question, not a determined value (METHOD.md sec. 5, report 3)."""
    H = np.asarray(H, dtype=float)
    g = np.asarray(g, dtype=float)
    out = {"half_width_mu_rel": None, "half_width_tau": None, "identified": None, "why": None}
    if delta is None or not (delta > 0) or not np.all(np.isfinite(H)) or not np.all(np.isfinite(g)):
        out["why"] = "no allowance (the uncertainty of M_fit is missing) or a non-finite local model"
        return out
    free = [i for i in range(2) if not at[i]]
    half = [None, None]
    ok, why = True, []
    for i in range(2):
        if at[i]:
            half[i] = delta / abs(g[i]) if g[i] != 0 else math.inf          # into the domain, linear
    if len(free) == 2:
        if np.linalg.eigvalsh(H)[0] <= 0.0:
            ok = False
            why.append("the curvature is not positive")
        else:
            Hi = np.linalg.inv(H)
            half = [math.sqrt(2.0 * delta * Hi[0, 0]), math.sqrt(2.0 * delta * Hi[1, 1])]
    elif len(free) == 1:
        i = free[0]
        if H[i, i] <= 0.0:
            ok = False
            why.append("the curvature of the free coordinate is not positive")
        else:
            half[i] = math.sqrt(2.0 * delta / H[i, i])
    if ok and half[0] is not None and not at[0] and not (
            math.log(mu) - half[0] * HX >= math.log(ms.mu_lo) and math.log(mu) + half[0] * HX <= math.log(ms.mu_hi)):
        ok = False
        why.append("the region reaches the mu edge")
    if ok and half[1] is not None and not at[1] and not abs(tau) + half[1] * HY <= ms.tau_max:
        ok = False
        why.append("the region reaches the tau bound")
    if at[0] or at[1]:
        ok = False
        why.append("held at " + " and ".join(q for q, a in zip(("the mu edge", "the tau bound"), at) if a))
    out["half_width_mu_rel"] = None if half[0] is None else math.expm1(half[0] * HX)
    out["half_width_tau"] = None if half[1] is None else half[1] * HY
    out["identified"] = bool(ok)
    out["why"] = "; ".join(why) if why else "the region closes inside the domain"
    return out


def identifiability(obj: Objective, best: dict, delta: Optional[float]) -> dict:
    """The local model of M about the minimum in the scaled coordinates (stored, so that ``identify`` can be redone
    from the record) and ``identify``'s half-widths for the allowance delta in M."""
    z = [math.log(best["mu"]) / HX, best["tau"] / HY]
    at = (bool(best["boundary_mu"]), bool(best["boundary_tau"]))
    H = obj.hessian(best["mu"], best["tau"])
    g = obj.fun_grad(np.array(z))[1]
    w = np.linalg.eigvalsh(H)
    out = {"mu": best["mu"], "tau": best["tau"], "hessian_scaled": H.tolist(), "gradient_scaled": g.tolist(),
           "eigenvalues_scaled": w.tolist(), "at_bound": {"mu": at[0], "tau": at[1]}, "delta": delta}
    out.update(identify(H, g, best["mu"], best["tau"], at, delta, obj.ms))
    return out


# ------------------------------------------------------------------------------------------------ records
def _wrap(x: float) -> float:
    return (x + math.pi) % (2.0 * math.pi) - math.pi


def nominal_labels(f: dict) -> List[dict]:
    """The labelled minima of the nominal fit (label 0 = the lowest)."""
    return [{"label": k, "mu": m["mu"], "tau": m["tau"], "M": m["M"], "phi": m["phi"],
             "boundary_mu": m["boundary_mu"], "boundary_tau": m["boundary_tau"]} for k, m in enumerate(f["basins"])]


def _failed(labels: List[dict], marks: Optional[dict], why: str) -> dict:
    """A realization whose own search found no stationary minimum: every value missing (never zero), every label
    SEARCH_FAILED (a failure of the search, kept apart from a minimum that moved)."""
    nan = float("nan")
    rec = {f"w:Lu:{k}": nan for k in ("M_fit", "M_1", "dM_1", "tau_1", "phi_1", "boundary_tau_1", "n_minima", "mu",
                                      "tau", "phi", "A", "M_win", "margin", "boundary_mu", "boundary_tau")}
    for k in range(1, len(labels)):
        rec[f"w:Lu:gap_{k}"] = nan
    for name in (marks or {}):
        for q in ("M", "tau", "phi", "dM", "d1M", "boundary_tau"):
            rec[f"w:Lu:{q}_{name}"] = nan
        rec[f"branches_{name}"] = []
    rec["tracking"] = {"states": ["SEARCH_FAILED"] * len(labels), "n_appearing": 0, "n_unconverged": None,
                       "deeper": [], "not_matched": [{"label": k, "state": "SEARCH_FAILED", "mu": None, "tau": None,
                                                      "M": None} for k in range(len(labels))], "search_failed": why}
    rec["branches_1"] = []
    rec["_fit"] = None
    return rec


def track(a: np.ndarray, b: np.ndarray, t: np.ndarray, labels: List[dict], ms: MassSettings = MASS_PRODUCTION,
          marks: Optional[dict] = None, obj: Optional[Objective] = None) -> dict:
    """One realization (METHOD.md sec. 5, 'Labels and tracking'): its own global search, every nominal minimum refined
    from its nominal location and matched by its fixed label, and the values at fixed mass ratios (``marks``).  ``obj``
    replaces the objective of the records (a comparison-grid level, ``Objective.on_cells``).

    Keys w:Lu:<stat> (NaN where a label is not matched: never zero), ``tracking`` and the tau branches at fixed mu."""
    try:
        f = fit(a, b, t, ms, obj=obj)
    except UndefinedError as exc:
        return _failed(labels, marks, str(exc))
    obj = f["obj"]
    tracked = [obj.refine(l["mu"], l["tau"]) for l in labels]
    R, tol = MF["match"], MF["merge"]
    state = [("MATCHED" if scaled_distance(l, p) <= R else "MOVED") if p["converged"] else "UNCONVERGED"
             for l, p in zip(labels, tracked)]
    matched = [st == "MATCHED" for st in state]                     # merging reads the states before any merge
    for i in range(len(tracked)):
        for j in range(max(i + 1, 1), len(tracked)):
            if matched[i] and matched[j] and scaled_distance(tracked[i], tracked[j]) <= tol:
                # a competitor that falls into label 0 has vanished; label 0 itself stays where it is
                state[j] = "MERGED"
                if i > 0:
                    state[i] = "MERGED"
    appearing = [m for m in f["basins"] if all(scaled_distance(m, p) > R for p in tracked)]
    eps = MF["eps_M"]
    ok0 = bool(labels) and state[0] == "MATCHED"
    win = tracked[0] if ok0 else None
    deeper = [m for m in appearing if win is not None and m["M"] < win["M"] - eps]
    best = min(list(f["basins"]) + [p for p in tracked if p["converged"]], key=lambda m: m["M"])
    nan = float("nan")
    # the lowest tau branch at mu = 1 (missing, never zero, if no branch passed the stationarity test)
    one = f["mu1"][0] if f["mu1"] else {"M": nan, "tau": nan, "phi": nan, "boundary_tau": nan}
    rec = {"w:Lu:M_fit": best["M"], "w:Lu:M_1": one["M"], "w:Lu:dM_1": one["M"] - best["M"],
           "w:Lu:tau_1": one["tau"], "w:Lu:phi_1": one["phi"], "w:Lu:boundary_tau_1": one["boundary_tau"],
           "w:Lu:n_minima": float(len(f["basins"]))}
    if labels:
        others = [m for m in list(f["basins"]) + [p for p in tracked[1:] if p["converged"]]
                  if win is not None and scaled_distance(m, win) > tol]
        rec.update({"w:Lu:mu": win["mu"] if ok0 else nan, "w:Lu:tau": win["tau"] if ok0 else nan,
                    "w:Lu:phi": labels[0]["phi"] + _wrap(win["phi"] - labels[0]["phi"]) if ok0 else nan,
                    "w:Lu:A": win["A"] if ok0 else nan, "w:Lu:M_win": win["M"] if ok0 else nan,
                    "w:Lu:margin": (min(m["M"] for m in others) - win["M"]) if (ok0 and others) else nan,
                    "w:Lu:boundary_mu": win["boundary_mu"] if ok0 else nan,
                    "w:Lu:boundary_tau": win["boundary_tau"] if ok0 else nan})
        for k in range(1, len(labels)):
            okk = ok0 and state[k] == "MATCHED"
            rec[f"w:Lu:gap_{k}"] = tracked[k]["M"] - win["M"] if okk else nan
    for name, mu in (marks or {}).items():
        rm = row_minima(obj, mu)
        if not rm:                                 # no stationary tau branch at this mu: missing, never zero
            for q in ("M", "tau", "phi", "dM", "d1M", "boundary_tau"):
                rec[f"w:Lu:{q}_{name}"] = nan
            rec[f"branches_{name}"] = []
            continue
        m0 = rm[0]
        rec[f"w:Lu:M_{name}"] = m0["M"]
        rec[f"w:Lu:tau_{name}"] = m0["tau"]
        rec[f"w:Lu:phi_{name}"] = m0["phi"]
        rec[f"w:Lu:dM_{name}"] = m0["M"] - best["M"]
        rec[f"w:Lu:d1M_{name}"] = one["M"] - m0["M"]
        rec[f"w:Lu:boundary_tau_{name}"] = m0["boundary_tau"]
        rec[f"branches_{name}"] = [{q: r[q] for q in ("tau", "M", "phi", "boundary_tau")} for r in rm]
    rec["tracking"] = {"states": state, "n_appearing": len(appearing), "n_unconverged": f["n_unconverged"],
                       "deeper": [{q: m[q] for q in ("mu", "tau", "M")} for m in deeper],
                       "not_matched": [{"label": k, "state": s_, "mu": p["mu"], "tau": p["tau"], "M": p["M"]}
                                       for k, (s_, p) in enumerate(zip(state, tracked)) if s_ != "MATCHED"]}
    rec["branches_1"] = [{q: r[q] for q in ("tau", "M", "phi", "boundary_tau")} for r in f["mu1"]]
    rec["_fit"] = f
    return rec


# ------------------------------------------------------------------------------------------------ uncertainty records
CHECKS = ("quintic", "stride2", "nelder_mead", "start_plus", "start_minus", "grid_dense", "grid_staggered")
OPTIMIZER_CHECKS = ("nelder_mead", "start_plus", "start_minus")
UNC_KEYS = ("M_fit", "M_1", "dM_1", "margin", "mu", "tau", "phi", "A", "tau_1", "phi_1")
DECIDED = ("M_fit", "M_1", "dM_1", "margin")
NOMINAL_KEYS = ("n_minima", "boundary_mu", "boundary_tau", "boundary_tau_1")
MARK_UNC = ("M", "tau", "phi", "dM", "d1M")
MARK_DECIDED = ("M", "dM", "d1M")
ANGLES = ("phi",)


def _is_angle(key: str) -> bool:
    return key.split(":")[-1].split("_")[0] in ANGLES


def _finite(x) -> bool:
    return isinstance(x, (int, float)) and math.isfinite(x)


def numerical_term(key: str, nominal: dict, checks: dict) -> Optional[float]:
    """u_num = max(|S_quintic - S|, |S_stride2 - S| / 15) + the optimizer's floor (``optimizer_floor``) +
    max(|S_dense - S|, |S_staggered - S|); None when a check has no value (a label it could not track)."""
    S = nominal.get(key)
    vals = {n: checks[n].get(key) for n in CHECKS}
    if not _finite(S) or not all(_finite(v) for v in vals.values()):
        return None
    d = {n: abs(_wrap(v - S) if _is_angle(key) else v - S) for n, v in vals.items()}
    return max(d["quintic"], d["stride2"] / 15.0) + optimizer_floor(d) + max(d["grid_dense"], d["grid_staggered"])


def optimizer_floor(d: dict) -> float:
    """The optimizer's floor for one statistic: its largest change |S_check - S| under the optimizer checks
    (Nelder-Mead, and the refinements started a quarter step either side of their candidates)."""
    return max(d[n] for n in OPTIMIZER_CHECKS)


# ------------------------------------------------------------------------------------------------ comparison grid
GRID_LEVELS = (1, 2, 4)     # cells of width h, h/2, h/4 on the window's fixed cell edges (METHOD.md sec. 5)
GRID_ORDER = 2              # the midpoint rule's order on a fixed interval


def interp_part(key: str, nominal: dict, checks: dict) -> Optional[float]:
    """The interpolation part of u_num, max(|S_quintic - S|, |S_stride2 - S| / 15): the error of b's spline through
    the common record (None when a check has no value)."""
    S = nominal.get(key)
    vals = [checks[n].get(key) for n in ("quintic", "stride2")]
    if not _finite(S) or not all(_finite(v) for v in vals):
        return None
    d = [abs(_wrap(v - S) if _is_angle(key) else v - S) for v in vals]
    return max(d[0], d[1] / 15.0)


DESCRIPTIVE_GRID = ("NON_ASYMPTOTIC", "FLOOR")      # a level spread, never called a bound


def grade_grid(levels: list, d: list, floor: Optional[float] = None) -> dict:
    """Grade the comparison-grid ladder of one statistic from its levels S(h), S(h/2), S(h/4) (their scale sets the
    roundoff) and its differences d = (S(h) - S(h/2), S(h/2) - S(h/4)) (angles: wrapped), and give the error
    estimate of the production level h (METHOD.md sec. 5, 'Comparison grid').  floor: the optimizer's own floor for
    the statistic (``optimizer_floor``: its largest change under the optimizer checks).  In order:
    * ROUNDOFF: |d1|, |d2| <= tiny = ROUNDOFF_REL max |S|: the statistic does not change with the grid (term 0);
    * FLOOR: |d2| <= floor: the finest change is within the optimizer's floor, so the levels cannot show an order;
      descriptive spread SAFETY_3LEVEL max(|d1|, |d1 + d2|, floor);
    * CONVERGED: d1 d2 > 0, |d1| - |d2| > tiny and p = log2(d1 / d2) within ORDER_BAND of 2: the h-level error
      e_h = |d1 + d2| / (1 - 4^-min(p, 2)) (16/15 |S(h) - S(h/4)| at p = 2); the term is SAFETY_3LEVEL e_h;
    * UNQUANTIFIED: a decrease whose order p is below LOW_ORDER_MIN (the levels bound nothing; never zero);
    * NON_ASYMPTOTIC: anything else (the order outside the band, a change of sign, no decrease): the descriptive
      spread SAFETY_3LEVEL max(|d1|, |d1 + d2| / (1 - 4^-p)) (p where it exists, else |d1 + d2|); a decision with a
      descriptive term must also hold on each grid level."""
    from eco_signatures import rules
    out = {"state": "UNQUANTIFIED", "p_obs": None, "e_h": None, "u": None, "reason": ""}
    if levels is None or d is None or len(levels) != 3 or len(d) != 2 or \
            not all(_finite(v) for v in list(levels) + list(d)):
        out["reason"] = "missing or non-finite on a grid level"
        return out
    d1, d2 = d
    d14 = d1 + d2
    tiny = rules.ROUNDOFF_REL * max(max(abs(v) for v in levels), 1e-300)
    safety = rules.SAFETY_3LEVEL
    if abs(d1) <= tiny and abs(d2) <= tiny:
        out.update(state="ROUNDOFF", e_h=0.0, u=0.0, reason="the levels agree to roundoff")
        return out
    if floor is not None and _finite(floor) and abs(d2) <= floor:
        spread = max(abs(d1), abs(d14), floor)
        out.update(state="FLOOR", e_h=spread, u=safety * spread,
                   reason=f"the finest change {abs(d2):.3g} is within the optimizer's floor {floor:.3g}: descriptive "
                          "level spread")
        return out
    p = None
    if d1 * d2 > 0 and abs(d1) - abs(d2) > tiny:
        p = math.log(abs(d1) / abs(d2)) / math.log(2.0)
        out["p_obs"] = p
        if abs(p - GRID_ORDER) <= rules.ORDER_BAND:
            e = abs(d14) / (1.0 - 4.0 ** (-min(p, float(GRID_ORDER))))
            out.update(state="CONVERGED", e_h=e, u=safety * e,
                       reason=f"observed order {p:.3f} within {GRID_ORDER} +- {rules.ORDER_BAND}")
            return out
        if p < rules.LOW_ORDER_MIN:
            out["reason"] = f"observed order {p:.3f} below {rules.LOW_ORDER_MIN}: the levels bound nothing"
            return out
    spread = max(abs(d1), abs(d14) / (1.0 - 4.0 ** (-p)) if p is not None else abs(d14))
    why = (f"observed order {p:.3f} outside {GRID_ORDER} +- {rules.ORDER_BAND}" if p is not None else
           "the differences change sign or do not decrease")
    out.update(state="NON_ASYMPTOTIC", e_h=spread, u=safety * spread, reason=why + ": descriptive level spread")
    return out


def _bound_key(key: str) -> Optional[str]:
    """The boundary flag of a location statistic (mu*, tau*, tau at mu = 1, tau at a mark), else None."""
    stat = key.split(":")[-1]
    if stat == "mu" or stat == "tau" or stat.startswith("tau_"):
        return key.rsplit(":", 1)[0] + ":boundary_" + stat
    return None


def grid_term(key: str, nominal: dict, checks: dict, grid: Optional[dict]) -> dict:
    """The comparison-grid term of a statistic: ``grade_grid`` over the levels of ``grid``, plus the part of the
    bridge S_production(h) - S_native(h) that the interpolation part of u_num does not already hold, so that the
    interpolation error is counted once (METHOD.md sec. 5, 'Comparison grid').  A location coordinate held at its
    bound on any level (or nominally) is AT_BOUND: a constraint of the question, with no grid term (never zero)."""
    if grid is None:
        return {"state": "UNQUANTIFIED", "u": None, "reason": "no comparison-grid study", "levels": None, "d": None}
    angle = _is_angle(key)
    vals = [grid[r].get(key) for r in GRID_LEVELS]
    S = nominal.get(key)
    opt = [checks[n].get(key) for n in OPTIMIZER_CHECKS] if checks else []
    floor = optimizer_floor({n: abs(_wrap(x - S) if angle else x - S) for n, x in zip(OPTIMIZER_CHECKS, opt)}) \
        if opt and _finite(S) and all(_finite(x) for x in opt) else None
    d = None
    if all(_finite(v) for v in vals):
        diff = (lambda x, y: _wrap(x - y)) if angle else (lambda x, y: x - y)
        d = [diff(vals[0], vals[1]), diff(vals[1], vals[2])]
    bk = _bound_key(key)
    held = [] if bk is None else [str(r) for r in GRID_LEVELS if _finite(grid[r].get(bk)) and grid[r].get(bk) > 0] + \
        (["nominal"] if _finite(nominal.get(bk)) and nominal.get(bk) > 0 else [])
    out = {"levels": vals, "d": d, "floor": floor, "held": held}
    if held:
        out.update(state="AT_BOUND", p_obs=None, e_h=None, u=None,
                   reason="held at its bound on " + ", ".join(f"level {x}" if x != "nominal" else x for x in held) +
                          ": a constraint of the question, not a determined value")
    else:
        out.update(grade_grid(vals, d, floor))
    ip = interp_part(key, nominal, checks)
    bridge = (_wrap(S - vals[0]) if angle else S - vals[0]) if _finite(S) and _finite(vals[0]) else None
    excess = None if bridge is None else max(0.0, abs(bridge) - (ip or 0.0))
    out.update(bridge=bridge, interp_part=ip, bridge_excess=excess, u_ladder=out["u"])
    if out["u"] is not None:
        if excess is None:
            out.update(state="UNQUANTIFIED", u=None, u_ladder=None, reason=out["reason"] + "; the bridge is missing")
        else:
            out["u"] = out["u"] + excess
    return out


def _decide(rec: dict, gt: dict) -> Optional[str]:
    """The decision against zero (uncertainty.decide_positive) with the grid term in the uncertainty: RESOLVED also
    needs the value above eps on every level used, and with a descriptive grid term on every grid level too."""
    from . import uncertainty as unc
    u = unc._decision_u(rec)
    if u is None:
        return None
    qs = unc._qs(rec) + (list(gt["levels"]) if gt.get("state") in DESCRIPTIVE_GRID else [])
    if not all(_finite(q) for q in qs):
        return None
    hit = [q > C.K_SIG * u for q in qs]
    st = "RESOLVED" if all(hit) else ("UNRESOLVED" if not any(hit) else "LEVEL_DEPENDENT")
    if st == "RESOLVED" and rec["basis"] != unc.COMPLETE:
        return "NOT_DECISIVE"
    if st == "RESOLVED" and not all(q > MF["eps_M"] for q in qs):
        return "UNRESOLVED"
    return st


def record(key: str, real: dict, checks: dict, decided: bool, grid: Optional[dict] = None) -> tuple:
    """(stored form, detail) of one statistic: section 7's record plus the numerical term u_num and the
    comparison-grid term u_grid (each stored apart; u is their sum with section 7's terms), and for a decided
    statistic the decision against zero.  A missing u_num or u_grid makes a COMPLETE record REFINEMENT_ONLY; a
    location coordinate held at its bound (grid state AT_BOUND) is stored as its value alone, UNQUANTIFIED."""
    from . import uncertainty as unc
    rec = unc.summarize(key, real)
    u_num = numerical_term(key, real["nominal"], checks)
    gt = grid_term(key, real["nominal"], checks, grid)
    if gt["state"] == "AT_BOUND":
        # a coordinate held at its bound is a constraint of the question: its value is the bound, with no
        # uncertainty (the realizations agreeing on the bound would otherwise read as u = 0, "known exactly")
        detail = {q: rec.get(q) for q in ("ref_state", "sigma_ref", "u_interp", "u_controls", "levels")}
        detail.update(u_num=u_num, grid=gt)
        return {"v": rec["v"], "b": unc.UNQUANTIFIED, "gs": "AT_BOUND", "gl": gt["levels"]}, detail
    rec["u_num"], rec["u_grid"] = u_num, gt["u"]
    if rec.get("u") is not None:
        for name, term in (("numerical", u_num), ("grid", gt["u"])):
            if term is None:
                if rec["basis"] == unc.COMPLETE:
                    rec["basis"] = unc.REFINEMENT_ONLY
                rec[f"{name}_state"] = "NOT_ASSESSED"
            else:
                rec["u"] += term
                rec["u_other"] = (rec.get("u_other") or 0.0) + term
                rec[f"{name}_state"] = "ASSESSED"
    out = {"v": rec["v"], "b": rec["basis"]}
    if rec.get("mode") is not None and rec.get("u") is not None:
        out["u"] = rec["u"]
        out["u_num"] = u_num
        out["u_grid"] = gt["u"]
        out["gs"] = gt["state"]
        out["gl"] = gt["levels"]
        if rec["mode"] != unc.ev3.ESTIMATE:
            out["lv"] = rec.get("levels")
            out["rt"] = rec.get("ref_state")
        miss = [k for k, s_ in (("interp", rec.get("interp_state")), ("controls", rec.get("controls_state")),
                                ("numerical", rec.get("numerical_state")), ("grid", rec.get("grid_state")))
                if s_ != "ASSESSED"]
        if miss:
            out["missing"] = miss
        if decided:
            out["dec"] = _decide(rec, gt)
    detail = {q: rec.get(q) for q in ("ref_state", "refinement_term", "sigma_ref", "sigma_paired", "paired_state",
                                      "member_sum", "members", "u_interp", "interp_state", "u_controls",
                                      "controls_state", "u_other", "u_num", "numerical_state", "u_grid", "grid_state",
                                      "levels")}
    detail["grid"] = gt
    return out, detail


def each_realization(real: dict):
    """(name, record) of every realization that was evaluated."""
    yield "nominal", real["nominal"]
    for lv in (0, 1):
        yield f"paired:{lv}", real["paired"][lv]
    for rid, lvs in real["member"].items():
        for lv in (0, 1):
            yield f"member:{rid}:{lv}", lvs[lv]
    for rid, r in real["interp"].items():
        if r:
            yield f"interp:{rid}", r
    for (rid, name), r in real["controls"].items():
        if r:
            yield f"control:{rid}:{name}", r


def _strip(rec: dict) -> dict:
    return {k: v for k, v in rec.items() if k != "_fit"}


def _checks(A: np.ndarray, B: np.ndarray, t: np.ndarray, labels: List[dict], ms: MassSettings,
            marks: Optional[dict]) -> dict:
    var = mass_variants()
    return {n: _strip(track(A, B, t, labels, replace(var[n], window=ms.window, tau_max=ms.tau_max, pivot=ms.pivot,
                                                     swap=ms.swap), marks)) for n in CHECKS}


def _unwrap(rows: list, nom: dict) -> None:
    """Every phase on the nominal one's branch (phi* itself is already on label 0's nominal phase)."""
    for r in rows:
        for k in list(r):
            if k.startswith("w:Lu:phi_") and _finite(r[k]) and _finite(nom.get(k)):
                r[k] = nom[k] + _wrap(r[k] - nom[k])


def stat_keys(marks: Optional[dict]) -> List[tuple]:
    """(statistic, decided) of the stored records."""
    keys = [(k, k in DECIDED) for k in UNC_KEYS]
    for name in (marks or {}):
        keys += [(f"{q}_{name}", q in MARK_DECIDED) for q in MARK_UNC]
    return keys


def check_rows(checks: dict, n_labels: int) -> dict:
    return {n: {**{k.split(":")[-1]: checks[n].get(k) for k in
                   ("w:Lu:M_fit", "w:Lu:mu", "w:Lu:tau", "w:Lu:phi", "w:Lu:M_1", "w:Lu:margin")},
                "label0": checks[n]["tracking"]["states"][0] if n_labels else None,
                "n_deeper": len(checks[n]["tracking"]["deeper"]),
                "not_matched": [x["label"] for x in checks[n]["tracking"]["not_matched"]]}
            for n in CHECKS}


def label_rows(labels: List[dict]) -> List[dict]:
    return [{q: l[q] for q in ("label", "mu", "tau", "phi", "M", "boundary_mu", "boundary_tau")} for l in labels]


def grid_study(a_src, b_src, t: np.ndarray, labels: List[dict], ms: MassSettings = MASS_PRODUCTION,
               marks: Optional[dict] = None) -> dict:
    """The fit and its tracking (``track``) on every comparison-grid level of the window (``Objective.on_cells``),
    both members read from their native records: each level runs its own search, refines every label from its
    nominal location and evaluates mu = 1 and the marks (METHOD.md sec. 5, 'Comparison grid')."""
    return {r: _strip(track(None, None, t, labels, ms, marks, obj=Objective.on_cells(a_src, b_src, t, r, ms)))
            for r in GRID_LEVELS}


def grid_rows(grid: dict, n_labels: int) -> dict:
    """Per comparison level: its own lowest minimum and M_1, label 0's location and margin, every label's state, and
    the minima that appear (DEEPER: below label 0) or fail."""
    out = {}
    for r in GRID_LEVELS:
        g = grid[r]
        tr = g["tracking"]
        keys = ["w:Lu:M_fit", "w:Lu:M_1", "w:Lu:mu", "w:Lu:tau", "w:Lu:phi", "w:Lu:margin", "w:Lu:n_minima",
                "w:Lu:boundary_mu", "w:Lu:boundary_tau", "w:Lu:boundary_tau_1"]
        out[str(r)] = {**{k.split(":")[-1]: g.get(k) for k in keys},
                       "states": list(tr["states"]), "n_appearing": tr["n_appearing"], "n_deeper": len(tr["deeper"]),
                       "n_unconverged": tr["n_unconverged"], "search_failed": tr.get("search_failed")}
    return out


def nominal_part(A: np.ndarray, B: np.ndarray, t: np.ndarray, marks: Optional[dict] = None,
                 ms: MassSettings = MASS_PRODUCTION, sources: Optional[tuple] = None) -> dict:
    """What the fine records alone determine (the check's recomputation): the labels, the nominal values of every
    statistic, the checks, the numerical terms and the tau branches; with ``sources`` (the native records of a and b)
    also every comparison-grid level and the grid terms."""
    nominal = fit(A, B, t, ms)
    labels = nominal_labels(nominal)
    nom = _strip(track(A, B, t, labels, ms, marks))
    checks = _checks(A, B, t, labels, ms, marks)
    grid = None if sources is None else grid_study(sources[0], sources[1], t, labels, ms, marks)
    _unwrap(list(checks.values()) + (list(grid.values()) if grid else []), nom)
    keys = [f"w:Lu:{k}" for k, _ in stat_keys(marks)] + [f"w:Lu:gap_{k}" for k in range(1, len(labels))]
    out = {"labels": label_rows(labels), "values": {k: nom.get(k) for k in keys},
           "nominal_keys": {f"w:Lu:{k}": nom.get(f"w:Lu:{k}") for k in
                            NOMINAL_KEYS + tuple(f"boundary_tau_{n}" for n in (marks or {}))},
           "u_num": {k: numerical_term(k, nom, checks) for k in keys},
           "checks": check_rows(checks, len(labels)), "branches_1": nom["branches_1"]}
    if grid is not None:
        out["u_grid"] = {k: grid_term(k, nom, checks, grid)["u"] for k in keys}
        out["grid"] = grid_rows(grid, len(labels))
    for name in (marks or {}):
        out[f"branches_{name}"] = nom[f"branches_{name}"]
    return out


def analyse_pair(a, b, t: np.ndarray, marks: Optional[dict] = None, ms: MassSettings = MASS_PRODUCTION) -> dict:
    """The whole unknown-mass record of one pair (METHOD.md sec. 5): the nominal search and its labels, every
    realization of section 7, every numerical check and every comparison-grid level with the labels tracked, the
    records with u + u_num + u_grid, the winner's stability, the MARK check, the location's class and its
    identifiability, and the boundary flags.  a, b: inputs.Signal."""
    from . import uncertainty as unc
    A, B = a.value(), b.value()
    nominal = fit(A, B, t, ms)
    labels = nominal_labels(nominal)
    obj = nominal["obj"]
    real = unc.realizations(a, b, lambda x, y, d: _strip(track(x, y, t, labels, ms, marks)))
    checks = _checks(A, B, t, labels, ms, marks)
    grid = grid_study(a.native(), b.native(), t, labels, ms, marks)
    nom = real["nominal"]
    _unwrap([r for _, r in list(each_realization(real))[1:]] + list(checks.values()) + list(grid.values()), nom)
    stats, detail = {}, {}
    for k, decided in stat_keys(marks):
        key = f"w:Lu:{k}"
        stats[key], detail[key] = record(key, real, checks, decided, grid)
    for k in NOMINAL_KEYS + tuple(f"boundary_tau_{n}" for n in (marks or {})):
        stats[f"w:Lu:{k}"] = nom.get(f"w:Lu:{k}")
    # every realization of section 7, every numerical check and every comparison-grid level
    rows = list(each_realization(real)) + [(f"check:{n}", checks[n]) for n in CHECKS] + \
        [(f"grid:{r}", grid[r]) for r in GRID_LEVELS]
    lab_out = label_rows(labels)
    for k, row in enumerate(lab_out):
        if k > 0:
            row["gap"], detail[f"w:Lu:gap_{k}"] = record(f"w:Lu:gap_{k}", real, checks, True, grid)
            row["not_matched"] = sum(1 for _, r in rows if r["tracking"]["states"][k] != "MATCHED")
    s0 = {}
    for _, r in rows:
        st = r["tracking"]["states"][0] if labels else "NONE"
        s0[st] = s0.get(st, 0) + 1
    margins = [(name, r.get("w:Lu:margin")) for name, r in rows]
    fin = [(n_, m) for n_, m in margins if _finite(m)]
    low = min(fin, key=lambda x: x[1]) if fin else (None, None)
    n_deeper = sum(len(r["tracking"]["deeper"]) for _, r in rows)
    eps = MF["eps_M"]
    state, why = stability_state(len(labels), s0, low[1], low[0], stats["w:Lu:margin"], n_deeper)
    mark = {}
    for name in ("1",) + tuple(marks or {}):
        vals = [r.get(f"w:Lu:dM_{name}") for _, r in rows]
        fin_ = [v for v in vals if _finite(v)]
        mark[name] = {"min_dM": min(fin_) if fin_ else None, "n_missing": len(vals) - len(fin_)}
    nearest = min(lab_out[1:], key=lambda r: r["M"]) if len(lab_out) > 1 else None
    bar = barrier(obj, labels[0], labels[nearest["label"]]) if nearest else None
    flat = bar is not None and bar <= eps
    u_fit = stats["w:Lu:M_fit"].get("u") if isinstance(stats["w:Lu:M_fit"], dict) else None
    ident = identifiability(obj, nominal["basins"][0], None if u_fit is None else C.K_SIG * u_fit)
    boundary_any = {q: any(_finite(r.get(f"w:Lu:boundary_{q}")) and r.get(f"w:Lu:boundary_{q}") > 0 for _, r in rows)
                    for q in ("mu", "tau")}
    boundary = {q: bool(stats[f"w:Lu:boundary_{q}"]) for q in ("mu", "tau")}
    loc, loc_why = location_state(boundary, boundary_any, state, flat, ident.get("identified"),
                                  location_missing(stats))
    out = {"stats": stats, "detail": detail, "labels": lab_out,
           "stability": {"state": state, "why": why, "label0_states": s0, "lowest_margin": low[1],
                         "lowest_margin_where": low[0], "n_deeper": n_deeper, "nearest_label": None if nearest is None
                         else nearest["label"], "barrier_to_nearest": bar, "flat": flat},
           "identifiability": ident, "boundary_any": boundary_any,
           "location": {"state": loc, "why": loc_why},
           "mark_check": {"state": mark_state(mark), "by_mark": mark, "rule": MARK_RULE},
           "branches_1": nom["branches_1"], "checks": check_rows(checks, len(labels)),
           "grid": grid_rows(grid, len(labels)),
           "runs": sorted(real["runs"]), "n_fits": len(rows), "ell": obj.ell}
    for name in (marks or {}):
        out[f"branches_{name}"] = nom[f"branches_{name}"]
    return out


MARK_RULE = ("PASS: in every realization, numerical check and comparison-grid level the free fit lies below M_1 and "
             "below every mark's M_f by at least -eps; FAIL: it lies above one of them by more than eps somewhere; "
             "INCOMPLETE: a comparison is missing somewhere (a failed search or a missing branch), never PASS")


def mark_state(mark: dict) -> str:
    """MARK (METHOD.md sec. 5): FAIL when the free fit lies above M_1 or a mark's M_f by more than eps in some
    realization, check or grid level; otherwise INCOMPLETE when any of those comparisons is missing; else PASS."""
    eps = MF["eps_M"]
    if any(m.get("min_dM") is not None and m["min_dM"] < -eps for m in mark.values()):
        return "FAIL"
    if not mark or any(m.get("min_dM") is None or m.get("n_missing") for m in mark.values()):
        return "INCOMPLETE"
    return "PASS"


def stability_state(n_labels: int, label0_states: dict, lowest_margin: Optional[float], where: Optional[str],
                    margin_record, n_deeper: int = 0) -> tuple:
    """Winning-basin stability (METHOD.md sec. 5, report 2) from the tracking over every realization, numerical check
    and comparison-grid level.  Precedence: a confirmed switch (another minimum below label 0 by more than eps where
    label 0 is tracked) gives SWITCHES whatever is missing elsewhere; otherwise a label 0 that is not MATCHED somewhere
    (a search failure, UNCONVERGED or SEARCH_FAILED, is named apart from a minimum that MOVED or MERGED), or a margin
    that is missing or not RESOLVED, gives UNDECIDED; SINGLE needs label 0 MATCHED everywhere and no other minimum
    found anywhere; STABLE needs label 0 MATCHED everywhere and its margin RESOLVED."""
    eps = MF["eps_M"]
    if (lowest_margin is not None and lowest_margin < -eps) or n_deeper:
        return "SWITCHES", (f"another minimum lies below label 0 in {where}" if where else
                            "a deeper minimum appears in some realization, check or grid level")
    lost = {st: n for st, n in label0_states.items() if st != "MATCHED"}
    if n_labels < 1 or lost:
        fail = {st: n for st, n in lost.items() if st in ("UNCONVERGED", "SEARCH_FAILED")}
        moved = {st: n for st, n in lost.items() if st not in fail}
        parts = ([f"search failures {fail}"] if fail else []) + ([f"label 0 not found where it was {moved}"]
                                                                if moved else [])
        return "UNDECIDED", "label 0 is not tracked everywhere: " + "; ".join(parts or ["no labels"])
    if lowest_margin is None:
        if n_labels == 1:
            return "SINGLE", "one minimum, MATCHED everywhere, and no other minimum found in any realization, check " \
                             "or grid level"
        return "UNDECIDED", "no margin is defined anywhere (the other minima merged or were not found)"
    if isinstance(margin_record, dict) and margin_record.get("dec") == "RESOLVED":
        return "STABLE", "label 0 tracked everywhere and its margin resolved"
    return "UNDECIDED", "the margin is not resolved"


LOCATION_KEYS = ("mu", "tau")


def location_missing(stats: dict) -> List[str]:
    """The location records (mu*, tau*) without a value, without an uncertainty or not COMPLETE."""
    out = []
    for q in LOCATION_KEYS:
        c = stats.get(f"w:Lu:{q}")
        if not isinstance(c, dict) or not _finite(c.get("v")) or c.get("u") is None or c.get("b") != "COMPLETE":
            out.append(q)
    return out


def location_state(boundary: dict, boundary_any: dict, stability: str, flat: bool, identified,
                   missing: List[str]) -> tuple:
    """Report 3's class, disjoint (METHOD.md sec. 5): BOUNDARY when mu* or tau* is held at its bound nominally or in
    any realization, check or grid level (an active bound is a constraint of the question, not a determined mass or
    delay); INTERIOR_IDENTIFIED when label 0 is STABLE or SINGLE, no competitor is FLAT, mu* and tau* have complete
    records and the region within 3u of M_fit closes inside the domain with positive curvature; INTERIOR_UNRESOLVED
    otherwise (a lost or switching winner, a flat direction, missing evidence, or a region that reaches the edge)."""
    at = [q for q in ("mu", "tau") if boundary.get(q) or boundary_any.get(q)]
    if at:
        return "BOUNDARY", "held at its bound: " + " and ".join(at)
    why = []
    if stability not in ("STABLE", "SINGLE"):
        why.append(f"the winning basin is {stability}")
    if flat:
        why.append("the nearest competitor is FLAT")
    if missing:
        why.append("incomplete location records: " + ", ".join(missing))
    if identified is not True:
        why.append("the region within 3u of M_fit does not close inside the domain (or has no positive curvature)")
    return ("INTERIOR_UNRESOLVED", "; ".join(why)) if why else \
        ("INTERIOR_IDENTIFIED", "interior, tracked everywhere, and the region within 3u of M_fit closes")


def variant_row(a: np.ndarray, b: np.ndarray, t: np.ndarray, ms: MassSettings, prod: Optional[dict] = None) -> dict:
    """A question or control variant on the fine records: its own search, reported as it is, with its winner mapped to
    the production coordinates where the variant changes them (swap: mu = 1/mu', tau = -tau'/mu'; prompt clock:
    tau_source = tau_p + p (1 - mu)) and compared with the production winner ``prod``: ``within_one_step`` says
    whether the optimum is displaced by at most one grid step (a displacement, not a test of a basin)."""
    try:
        f = fit(a, b, t, ms)
    except core.SupportError as exc:                       # never clipped, never extrapolated
        return {"state": "UNSUPPORTED", "reason": str(exc)}
    w = f["basins"][0]
    one = f["mu1"][0]
    sec = f["basins"][1] if len(f["basins"]) > 1 else None
    row = {"M_fit": w["M"], "mu": w["mu"], "tau": w["tau"], "phi": w["phi"], "boundary_mu": w["boundary_mu"],
           "boundary_tau": w["boundary_tau"], "M_1": one["M"], "tau_1": one["tau"], "dM_1": one["M"] - w["M"],
           "n_minima": len(f["basins"]), "second": None if sec is None else
           {"mu": sec["mu"], "tau": sec["tau"], "M": sec["M"]}}
    mu, tau = w["mu"], w["tau"]
    if ms.swap:
        mu, tau = 1.0 / w["mu"], -w["tau"] / w["mu"]
        row["orientation"] = "swapped: mu = M_a / M_b; mapped to M_b / M_a below"
    if ms.pivot != 0.0:
        tau = w["tau"] + ms.pivot * (1.0 - w["mu"])
        row["orientation"] = f"delay bound at t = {ms.pivot:g} M; the source-clock delay below"
    row["mu_production_coordinates"] = mu
    row["tau_production_coordinates"] = tau
    if prod is not None:
        row["within_one_step"] = scaled_distance({"mu": mu, "tau": tau}, prod) <= MF["match"]
    return row


def late_content(x: np.ndarray, t: np.ndarray, window: tuple = MF["window"], start: float = 190.0,
                 edge: float = MF["record_edge"]) -> dict:
    """How much of x's energy between ``start`` and the end of the usable record (t_last - edge) lies inside the
    window, and the time of the largest |x| after 300 M (descriptive)."""
    x = np.asarray(x, dtype=float)
    t = np.asarray(t, dtype=float)
    usable = t <= t[-1] - edge
    late = (t >= start) & usable
    inside = np.zeros(t.size, dtype=bool)
    inside[core.window_indices(t, window)] = True
    e = float(np.sum(x[late] ** 2))
    tail = (t >= 300.0) & usable
    k = int(np.argmax(np.abs(np.where(tail, x, 0.0))))
    return {"fraction_inside": None if e == 0 else float(np.sum(x[inside & late] ** 2)) / e,
            "peak_after_300": float(t[k]), "usable_end": float(t[usable][-1])}


def support_table(t: np.ndarray, last_finite: float, variants: Dict[str, MassSettings]) -> dict:
    """The support derivation of METHOD.md sec. 5 for production and every variant: the latest supported window end,
    the times of b the domain reads, and whether the variant is supported (an unsupported variant is not run)."""
    edge = MF["record_edge"]
    usable = last_finite - edge
    out = {"last_finite_sample": last_finite, "record_edge": edge, "usable_end": usable, "settings": {}}
    for name, ms in {"production": MASS_PRODUCTION, **variants}.items():
        idx = core.window_indices(t, ms.window)
        tw = t[idx[[0, -1]]]
        reads = [ms.pivot + (x - ms.pivot - tau) / mu for mu in (ms.mu_lo, ms.mu_hi) for tau in (-ms.tau_max, ms.tau_max)
                 for x in tw]
        cap = ms.pivot + ms.mu_lo * (usable - ms.pivot) - ms.tau_max
        out["settings"][name] = {"window": list(ms.window), "n_samples": int(idx.size),
                                 "first_last_sample": [float(tw[0]), float(tw[1])], "window_end_cap": cap,
                                 "reads": [min(reads), max(reads)],
                                 "supported": bool(min(reads) >= float(t[0]) and max(reads) <= usable)}
    return out
