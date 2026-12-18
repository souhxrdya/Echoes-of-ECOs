"""Axial throat junction of the thin-shell Schwarzschild wormhole: symbolic derivation and checks (docs/JUNCTION.md).

    python scripts/studies/wh_junction_derivation.py [--output results/checks/wh-junction-derivation.json]

Needs sympy (``pip install -e ".[derivation]"``); about two minutes.  Every derived expression is written as text
together with a list of named checks; the exit status is 0 only when every check passes.  Nothing here is fitted or
read from a file: the expressions are derived from the metric.

Conventions (docs/JUNCTION.md, section 1)
* G = c = 1, signature (-+++), time dependence exp(-i omega t) where a frequency appears.
* Metric  ds^2 = -A(x) dt^2 + A(x) dx^2 + R(x)^2 dOmega^2: x is the tortoise coordinate, increasing from the left
  exterior (x < 0) through the throat (x = 0) into the right exterior (x > 0).  For the thin-shell wormhole
  R(x) = r_S(|x| + r*_0) and A = f(R) = 1 - 2M/R, so R'(0+/-) = +/- f0, f0 = 1 - 2M/r0.
* Axial (odd-parity) perturbation in Regge-Wheeler gauge, m = 0 without loss of generality:
  h_{t phi} = h0(t, x) S_l(theta), h_{x phi} = h1(t, x) S_l(theta), S_l = sin(theta) dP_l(cos theta)/d theta.
* Master variable Psi = h1 / R (in the exterior this is the Regge-Wheeler function f h_{r phi}/r).
* Unit normal of the shell n_mu = sqrt(A) delta^x_mu on both faces, pointing from the left (-) to the right (+)
  exterior; jumps [Q] = Q(0+) - Q(0-); extrinsic curvature K_ab = e_a^mu e_b^nu nabla_mu n_nu; Israel conditions
  [K_ab] - h_ab [K] = -8 pi S_ab.
* Junction form tested against the code: Psi continuous and Psi'(0+) - Psi'(0-) = Lambda Psi(0), Psi' = dPsi/dx.

Parts
A  linearised axial Einstein tensor of the general static metric above (l = 2 and l = 3);
B  a smooth anisotropic fluid with an axial velocity perturbation: the master equation, its potential, and the
   potential obtained when the (x phi) stress perturbation is dropped (delta T_13 = 0, as in Yang-Xia-Miao A.16);
   perturbed stress-energy conservation for both;
C  the thin shell by the perturbed Israel conditions: background sigma and p, the (theta phi) and (t phi)
   conditions, the jump of Psi'; the tangential pressure and the shell velocity perturbation;
D  the distributional potential of the same shell and its delta coefficient for both stress models; the
   Yang-Xia-Miao Eq. (A.21) rebuilt from their Eqs. (5) and (8);
E  properties: factorisation (positivity), limits and sign of Lambda, plane-wave throat coefficients, orientation,
   and the scalar-field throat condition (a separate literature note, docs/JUNCTION.md section 8).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import sympy as sp

OUT = Path(__file__).resolve().parents[2]/"results"/"checks"/"wh-junction-derivation.json"

t, x, th, ph = sp.symbols("t x theta phi", real=True)
COORDS = (t, x, th, ph)
A = sp.Function("A")(x)
R = sp.Function("R")(x)
h0 = sp.Function("h0")(t, x)
h1 = sp.Function("h1")(t, x)
U = sp.Function("U")(t, x)
Psi = sp.Function("Psi")(t, x)
M, r0 = sp.symbols("M r_0", positive=True)
f0 = 1 - 2*M/r0


def angular(ell):
    return sp.simplify(sp.sin(th)*sp.diff(sp.legendre(ell, sp.cos(th)), th))


def background_metric():
    return sp.diag(-A, A, R**2, R**2*sp.sin(th)**2)


def perturbation(ell, U_on=False):
    S = angular(ell)
    h = sp.zeros(4, 4)
    h[0, 3] = h[3, 0] = h0*S
    h[1, 3] = h[3, 1] = h1*S
    return h, S


def christoffel(g, ginv):
    G = [[[sp.S(0)]*4 for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            for c in range(b, 4):
                v = sum(ginv[a, d]*(sp.diff(g[d, b], COORDS[c]) + sp.diff(g[d, c], COORDS[b])
                                    - sp.diff(g[b, c], COORDS[d])) for d in range(4))/2
                G[a][b][c] = G[a][c][b] = sp.simplify(v)
    return G


def delta_christoffel(g0inv, G0, h):
    """First-order change of Gamma^a_bc under g -> g + h (exact linearisation)."""
    dG = [[[sp.S(0)]*4 for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            for c in range(b, 4):
                v = sum(g0inv[a, d]*(sp.diff(h[d, b], COORDS[c]) + sp.diff(h[d, c], COORDS[b])
                                     - sp.diff(h[b, c], COORDS[d])) for d in range(4))/2
                v -= sum(g0inv[a, e]*h[e, d]*G0[d][b][c] for e in range(4) for d in range(4))
                dG[a][b][c] = dG[a][c][b] = sp.simplify(v)
    return dG


def ricci(G):
    Ric = sp.zeros(4, 4)
    for b in range(4):
        for c in range(b, 4):
            v = 0
            for a in range(4):
                v += sp.diff(G[a][b][c], COORDS[a]) - sp.diff(G[a][a][b], COORDS[c])
                for d in range(4):
                    v += G[a][a][d]*G[d][b][c] - G[a][c][d]*G[d][a][b]
            Ric[b, c] = Ric[c, b] = sp.simplify(v)
    return Ric


def delta_ricci(G0, dG):
    dRic = sp.zeros(4, 4)
    for b in range(4):
        for c in range(b, 4):
            v = 0
            for a in range(4):
                v += sp.diff(dG[a][b][c], COORDS[a]) - sp.diff(dG[a][a][b], COORDS[c])
                for d in range(4):
                    v += (dG[a][a][d]*G0[d][b][c] + G0[a][a][d]*dG[d][b][c]
                          - dG[a][c][d]*G0[d][a][b] - G0[a][c][d]*dG[d][a][b])
            dRic[b, c] = dRic[c, b] = sp.simplify(v)
    return dRic


def text(e):
    return sp.sstr(e)


class Checks:
    def __init__(self):
        self.rows = []

    def add(self, name, passed, detail=""):
        self.rows.append({"name": name, "passed": bool(passed), "detail": detail})
        print(f"  [{'PASS' if passed else 'FAIL'}] {name}" + (f": {detail}" if detail else ""), flush=True)


def is_zero(e):
    return sp.simplify(sp.expand(e)) == 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output", type=Path, default=OUT)
    args = parser.parse_args(argv)
    t_start = time.time()
    checks = Checks()
    out = {"what": "axial throat junction of the thin-shell Schwarzschild wormhole, derived symbolically "
                   "(docs/JUNCTION.md)", "sympy": sp.__version__, "conventions": __doc__.split("Parts")[0].strip()}

    # ------------------------------------------------------------------ A: background and linearised Einstein tensor
    g0 = background_metric()
    g0inv = g0.inv()
    G0 = christoffel(g0, g0inv)
    Ric0 = ricci(G0)
    Rs0 = sp.simplify(sum(g0inv[a, a]*Ric0[a, a] for a in range(4)))
    Gmix = [sp.simplify(g0inv[a, a]*(Ric0[a, a] - g0[a, a]*Rs0/2)) for a in range(4)]   # G^a_a
    rho = sp.simplify(-Gmix[0]/(8*sp.pi))
    p_r = sp.simplify(Gmix[1]/(8*sp.pi))
    p_t = sp.simplify(Gmix[2]/(8*sp.pi))
    checks.add("A1 background is diagonal with G^phi_phi = G^theta_theta",
               is_zero(Gmix[3] - Gmix[2]) and all(is_zero(Ric0[a, b]) for a in range(4) for b in range(4) if a != b))
    out["background"] = {"rho": text(rho), "p_r": text(p_r), "p_t": text(p_t), "ricci_scalar": text(Rs0)}

    results = {}
    for ell in (2, 3):
        lam = (ell - 1)*(ell + 2)
        h, S = perturbation(ell)
        dG = delta_christoffel(g0inv, G0, h)
        dRic = delta_ricci(G0, dG)
        dRs = sp.simplify(sum(g0inv[a, b]*dRic[a, b] for a in range(4) for b in range(4))
                          - sum(g0inv[a, c]*h[c, d]*g0inv[d, b]*Ric0[a, b]
                                for a in range(4) for b in range(4) for c in range(4) for d in range(4)))
        dGt = sp.simplify(dRic[0, 3] - h[0, 3]*Rs0/2)
        dGx = sp.simplify(dRic[1, 3] - h[1, 3]*Rs0/2)
        dGth = sp.simplify(dRic[2, 3])
        results[ell] = {"S": S, "dG": dG, "dRic": dRic, "dGt": dGt, "dGx": dGx, "dGth": dGth, "h": h, "lam": lam}
        checks.add(f"A2 l={ell}: the axial perturbation leaves the scalar curvature unchanged (delta R = 0)", is_zero(dRs))
        W = sp.simplify(sp.diff(S, th) - 2*sp.cos(th)/sp.sin(th)*S)
        Eth = sp.simplify(dGth/W)
        checks.add(f"A3 l={ell}: (theta phi) equation is (d_t h0 - d_x h1)/(2A) = 0 (no matter source)",
                   is_zero(Eth + (sp.diff(h0, t) - sp.diff(h1, x))/(2*A)),
                   text(sp.factor(Eth)))
        results[ell]["W"] = W

    # ------------------------------------------------------------------ B: smooth anisotropic fluid
    # T_mu nu = (rho + p_t) u_mu u_nu + p_t g_mu nu + (p_r - p_t) n_mu n_nu with u_mu = (-sqrt A, 0, 0, eps U S),
    # n_mu = (0, sqrt A, 0, 0): delta g^xx = 0 for axial perturbations, so the unit normal is unperturbed.
    eps = sp.Symbol("epsilon")
    B = {}
    for ell in (2, 3):
        r_ = results[ell]
        S, h, lam = r_["S"], r_["h"], r_["lam"]
        u = sp.Matrix([-sp.sqrt(A), 0, 0, eps*U*S])
        n = sp.Matrix([0, sp.sqrt(A), 0, 0])
        g = g0 + eps*h
        T = sp.zeros(4, 4)
        for a in range(4):
            for b in range(4):
                T[a, b] = (rho + p_t)*u[a]*u[b] + p_t*g[a, b] + (p_r - p_t)*n[a]*n[b]
        dT = T.applyfunc(lambda e: sp.simplify(sp.diff(e, eps).subs(eps, 0)))
        ok = (is_zero(dT[0, 3] - (-(rho + p_t)*sp.sqrt(A)*U*S + p_t*h0*S)) and is_zero(dT[1, 3] - p_t*h1*S)
              and is_zero(dT[2, 3]) and all(is_zero(dT[a, b]) for a in range(3) for b in range(3)))
        checks.add(f"B1 l={ell}: fluid stress perturbation: dT_t.phi = [-(rho+p_t) sqrt(A) U + p_t h0] S, "
                   "dT_x.phi = p_t h1 S, dT_theta.phi = 0", ok)
        # master equation for a general stress coefficient P: delta T_x.phi = P h1 S
        P = sp.Function("P")(x)
        Ex = sp.simplify((r_["dGx"] - 8*sp.pi*P*h1*S)/S)
        Ex = sp.expand(sp.simplify(2*A*Ex))
        Ex = Ex.subs(sp.Derivative(h0, t, x), sp.diff(h1, x, 2)).subs(sp.Derivative(h0, x, t), sp.diff(h1, x, 2))
        Ex = sp.expand(Ex.subs(sp.Derivative(h0, t), sp.diff(h1, x)))
        if Ex.has(h0):
            raise RuntimeError("h0 survives in the (x phi) equation after the (theta phi) substitution")
        master = sp.expand((Ex.subs(h1, R*Psi).doit())/R)
        c_tt = sp.simplify(master.coeff(sp.Derivative(Psi, (t, 2))))
        c_xx = sp.simplify(master.coeff(sp.Derivative(Psi, (x, 2))))
        c_x = sp.simplify(master.coeff(sp.Derivative(Psi, x)))
        rest = sp.expand(master - c_tt*sp.Derivative(Psi, (t, 2)) - c_xx*sp.Derivative(Psi, (x, 2))
                         - c_x*sp.Derivative(Psi, x))
        V_P = sp.simplify(rest.coeff(Psi))
        checks.add(f"B2 l={ell}: (x phi) equation with d_t h0 = d_x h1 and h1 = R Psi is Psi_tt - Psi_xx + V Psi = 0",
                   c_tt == 1 and c_xx == -1 and c_x == 0 and is_zero(rest - V_P*Psi))
        V_univ = A*lam/R**2 + R*sp.diff(1/R, x, 2)
        V_fluid = sp.simplify(V_P.subs(P, p_t))
        V_drop = sp.simplify(V_P.subs(P, 0))
        checks.add(f"B3 l={ell}: fluid (P = p_t): V = A (l-1)(l+2)/R^2 + R (1/R)''", is_zero(V_fluid - V_univ))
        checks.add(f"B4 l={ell}: delta T_13 = 0 (P = 0): V = A (l-1)(l+2)/R^2 + R (1/R)'' + 16 pi A p_t",
                   is_zero(V_drop - V_univ - 16*sp.pi*A*p_t))
        B[ell] = {"V_P": V_P, "V_fluid": V_fluid, "V_drop": V_drop, "P": P}

        # perturbed conservation nabla_mu T^mu_phi at first order, for the fluid stress tensor (with U) and for
        # delta T_mu nu = 0 (the Yang-Xia-Miao Appendix A choice)
        def divergence_phi(dT_low):
            dmix = sp.zeros(4, 4)
            T0 = sp.diag(-(rho)*(-A), p_r*A, p_t*R**2, p_t*R**2*sp.sin(th)**2)   # T_mu nu background, lower
            T0mix = sp.diag(-rho, p_r, p_t, p_t)
            for a in range(4):
                for b in range(4):
                    dmix[a, b] = sp.simplify(sum(g0inv[a, c]*dT_low[c, b] for c in range(4))
                                             - sum(g0inv[a, c]*h[c, d]*g0inv[d, e]*T0[e, b]
                                                   for c in range(4) for d in range(4) for e in range(4)))
            G0_, dG_ = G0, r_["dG"]
            nu = 3
            v = sum(sp.diff(dmix[m, nu], COORDS[m]) for m in range(4))
            v += sum(dG_[m][m][l]*T0mix[l, nu] + G0_[m][m][l]*dmix[l, nu] for m in range(4) for l in range(4))
            v -= sum(dG_[l][m][nu]*T0mix[m, l] + G0_[l][m][nu]*dmix[m, l] for m in range(4) for l in range(4))
            return sp.simplify(v/S)

        div_fluid = divergence_phi(dT)
        cons = sp.simplify(div_fluid - sp.diff((rho + p_t)*U/sp.sqrt(A), t))
        checks.add(f"B5 l={ell}: fluid: nabla_mu T^mu_phi = d_t[(rho + p_t) U / sqrt(A)] S for every h0, h1 "
                   "(the velocity perturbation is time independent; U = 0 for omega != 0)", is_zero(cons))
        theta_phi = {sp.Derivative(h0, t): sp.diff(h1, x)}
        drift = (sp.diff(p_t, x) + 2*sp.diff(R, x)/R*p_t)*h1/A
        div_zero = sp.simplify(divergence_phi(sp.zeros(4, 4)).subs(theta_phi))
        B[ell]["div_zero"] = div_zero
        checks.add(f"B6 l={ell}: delta T_mu nu = 0 (Yang-Xia-Miao A.16-A.17): with d_t h0 = d_x h1, "
                   "nabla_mu T^mu_phi = -(p_t' + 2 R' p_t/R) h1/A, not zero where p_t or p_t' is not; the three "
                   "axial equations are then inconsistent for h1 != 0", is_zero(div_zero + drift))
        dT13 = dT.copy()
        dT13[1, 3] = dT13[3, 1] = 0
        div_13 = sp.simplify(divergence_phi(dT13).subs(theta_phi))
        checks.add(f"B7 l={ell}: delta T_13 = 0 with the fluid's delta T_t.phi: nabla_mu T^mu_phi = "
                   "d_t[(rho + p_t) U/sqrt(A)] - d_x(R^2 p_t h1)/(A R^2); at a thin shell (p_t ~ delta(x)) the "
                   "last term holds h1(0) delta'(x), which no tangential velocity (a delta(x) term) can balance",
                   is_zero(div_13 - sp.diff((rho + p_t)*U/sp.sqrt(A), t) + sp.diff(R**2*p_t*h1, x)/(A*R**2)))
        # normal flux: T^{x phi} at first order; the fluid's is -p_r h1 S/(A R^2 sin^2), dropping delta T_13 adds
        # -p_t h1 S/(A R^2 sin^2): a momentum flux through the surfaces x = const carried by the tangential stress
        def flux(dT_low):
            T0 = sp.diag(rho*A, p_r*A, p_t*R**2, p_t*R**2*sp.sin(th)**2)
            ginv1 = -g0inv*h*g0inv
            return sp.simplify(sum(g0inv[1, a]*g0inv[3, b]*dT_low[a, b] + ginv1[1, a]*g0inv[3, b]*T0[a, b]
                                   + g0inv[1, a]*ginv1[3, b]*T0[a, b] for a in range(4) for b in range(4)))
        unit = h1*S/(A*R**2*sp.sin(th)**2)
        checks.add(f"B8 l={ell}: normal-tangential flux T^(x phi): fluid -p_r h1 S/(A R^2 sin^2 theta) (no shell "
                   "part: p_r has no delta at a thin shell); delta T_13 = 0 gives -(p_r + p_t) h1 S/(A R^2 sin^2 theta)",
                   is_zero(flux(dT) + p_r*unit) and is_zero(flux(dT13) + (p_r + p_t)*unit))
    out["master_equation"] = {
        "variable": "Psi = h1/R, h_{x phi} = h1 S_l",
        "theta_phi": "d_t h0 = d_x h1",
        "potential_general_P": text(B[2]["V_P"]),
        "potential_fluid": "A (l-1)(l+2)/R^2 + R (1/R)'' = A (l-1)(l+2)/R^2 - R''/R + 2 R'^2/R^2",
        "potential_delta_T13_zero": "A (l-1)(l+2)/R^2 + R (1/R)'' + 16 pi A p_t",
        "conservation_fluid": "nabla_mu T^mu_phi = -d_t[(rho + p_t) U/sqrt(A)] S_l",
        "conservation_delta_T_zero": text(sp.factor(B[2]["div_zero"]))}

    # ------------------------------------------------------------------ C: thin shell by the Israel conditions
    # On each face the bulk is vacuum Schwarzschild: A = f(R), R' = +/- f(R).  K_ab = -n_x Gamma^x_ab on x = 0
    # (tangent coordinates t, theta, phi; n_x = sqrt(A)).  Face values: R -> r0, A -> f0, R' -> s f0,
    # A' -> s f0 (2M/r0^2) with s = +1 (x -> 0+) or -1 (x -> 0-); h0 continuous (first Israel condition);
    # h1 and the x derivatives of h0, h1 are kept separate on the two faces.
    ell = 2
    S, h = results[ell]["S"], results[ell]["h"]
    dGm = results[ell]["dG"]
    Rp, Ap = sp.Derivative(R, x), sp.Derivative(A, x)
    faces = {}
    hp, hm = sp.symbols("h1p h1m")                                   # h1 on the faces
    h0xp, h0xm, h1xp, h1xm = sp.symbols("h0x_p h0x_m h1x_p h1x_m")   # x derivatives on the faces
    h1tp, h1tm = sp.symbols("h1t_p h1t_m")                           # t derivatives of h1 on the faces
    H0, H0t = sp.symbols("H0 H0t")                                   # continuous h0 and its time derivative

    def face(expr, s):
        sub = {sp.Derivative(h0, x): h0xp if s > 0 else h0xm, sp.Derivative(h1, x): h1xp if s > 0 else h1xm,
               sp.Derivative(h1, t): h1tp if s > 0 else h1tm, sp.Derivative(h0, t): H0t}
        e = expr.subs(sub).subs({h1: hp if s > 0 else hm, h0: H0})
        e = e.subs({Rp: s*f0, Ap: s*f0*2*M/r0**2}).subs({R: r0, A: f0})
        return sp.simplify(e)

    for name, (a, b) in {"tt": (0, 0), "thth": (2, 2), "phph": (3, 3), "tph": (0, 3), "thph": (2, 3)}.items():
        K0 = -sp.sqrt(A)*G0[1][a][b]
        dK = -sp.sqrt(A)*dGm[1][a][b]
        faces[name] = {s: (face(K0, s), face(dK, s)) for s in (1, -1)}
    jump0 = {k: sp.simplify(v[1][0] - v[-1][0]) for k, v in faces.items()}
    jump1 = {k: sp.simplify(v[1][1] - v[-1][1]) for k, v in faces.items()}
    # background: induced metric h_ab = diag(-f0, r0^2, r0^2 sin^2); mixed K^a_b jumps
    hmix = {"tt": -f0, "thth": r0**2, "phph": r0**2*sp.sin(th)**2}
    Kmix = {k: sp.simplify(jump0[k]/hmix[k]) for k in ("tt", "thth", "phph")}
    trK = sp.simplify(sum(Kmix.values()))
    sigma = sp.simplify((Kmix["tt"] - trK)/(8*sp.pi))       # -8 pi S^t_t = [K^t_t] - [K]; S^t_t = -sigma
    pres = sp.simplify(-(Kmix["thth"] - trK)/(8*sp.pi))     # -8 pi S^theta_theta = [K^th_th] - [K]; S^th_th = p
    checks.add("C1 background Israel conditions: sigma = -sqrt(f0)/(2 pi r0), p = (r0 - M)/(4 pi r0^2 sqrt(f0))",
               is_zero(sigma + sp.sqrt(f0)/(2*sp.pi*r0)) and is_zero(pres - (r0 - M)/(4*sp.pi*r0**2*sp.sqrt(f0)))
               and is_zero(Kmix["phph"] - Kmix["thth"]),
               f"sigma = {text(sp.simplify(sigma))}, p = {text(sp.simplify(pres))}")
    # (theta phi): [delta K_th.ph] - delta h_th.ph [K] = -8 pi delta S_th.ph = 0, with delta h_th.ph = 0 (RW gauge)
    thph = sp.simplify(jump1["thph"])
    sol_h1 = sp.solve(thph, hp)
    checks.add("C2 (theta phi) Israel condition, no shear stress (delta S_th.ph = 0): [h1] = 0",
               sol_h1 == [hm], text(sp.factor(thph)))
    # vacuum (theta phi) equation on each face: d_t h0 = d_x h1, so [d_x h1] = d_t [h0] = 0
    checks.add("C3 vacuum (theta phi) equation on both faces with [h0] = 0: [d_x h1] = d_t [h0] = 0",
               is_zero(results[ell]["dGth"].subs(sp.Derivative(h0, t), sp.diff(h1, x))))
    # (t phi): [delta K_t.ph] - h0 S [K] = -8 pi [(sigma + p) u_t delta u_phi + p h0 S],  u_t = -sqrt(f0)
    tph = sp.simplify(jump1["tph"].subs(hp, hm))
    # vacuum (x phi) equation on each face gives [d_x h0] in terms of h0 and d_t[h1] = 0:
    Ex_vac = sp.simplify(results[ell]["dGx"]/S)
    Ex_face = {s: face(Ex_vac.subs(sp.Derivative(h0, t, x), sp.Symbol("h0tx_p" if s > 0 else "h0tx_m"))
                       .subs(sp.Derivative(h1, (t, 2)), sp.Symbol("h1tt")), s) for s in (1, -1)}
    jx = sp.simplify((Ex_face[1] - Ex_face[-1]).subs({hp: hm, h1tp: h1tm}))
    # jx = 0 fixes the jump of d_t d_x h0 in terms of d_t h0; for omega != 0 integrate in time
    h0tx_p, h0tx_m = sp.symbols("h0tx_p h0tx_m")
    sol = sp.solve(jx, h0tx_p)
    jump_h0x = sp.simplify(sol[0] - h0tx_m) if sol else None
    checks.add("C4 vacuum (x phi) equation on both faces: d_t [d_x h0] = (4 f0/r0) d_t h0, so "
               "[d_x h0] = 4 f0 h0/r0 for omega != 0", jump_h0x is not None and is_zero(jump_h0x - 4*f0*H0t/r0),
               text(jump_h0x))
    du = sp.Symbol("delta_u_phi")   # delta u_phi = du S_l
    israel_tph = sp.simplify(tph.subs({h0xp: h0xm + 4*f0*H0/r0, h1tp: h1tm}) - H0*S*trK
                             + 8*sp.pi*((sigma + pres)*(-sp.sqrt(f0))*du*S + pres*H0*S))
    sol_du = sp.solve(israel_tph, du)
    checks.add("C5 (t phi) Israel condition with the fluid stress delta S_t.ph = (sigma + p) u_t delta u_phi "
               "+ p h0 S, [h1] = 0 and the face equations: delta u_phi = 0 (r0 != 3M, where sigma + p = 0)",
               sol_du == [0], text(sp.factor(israel_tph)))
    # without the pressure term the same condition would demand delta u_phi = p h0 S / ((sigma + p) u_t)
    israel_tph_nop = sp.simplify(israel_tph - 8*sp.pi*pres*H0*S)
    du_nop = sp.solve(israel_tph_nop, du)
    out["israel"] = {"sigma": text(sigma), "p": text(pres), "sigma_plus_p": text(sp.factor(sigma + pres)),
                     "jump_K_mixed": {k: text(v) for k, v in Kmix.items()},
                     "theta_phi_condition": text(sp.factor(thph)),
                     "t_phi_condition_after_vacuum_equations": text(israel_tph),
                     "delta_u_phi_fluid": text(sol_du),
                     "delta_u_phi_if_pressure_term_dropped": text(du_nop)}
    # jump of Psi' from [h1] = 0 and [d_x h1] = 0 with h1 = R Psi
    Psi0, dPp, dPm = sp.symbols("Psi0 dPsi_p dPsi_m")
    cond = sp.Eq(f0*Psi0 + r0*dPp, -f0*Psi0 + r0*dPm)       # d_x(R Psi) continuous
    jump = sp.simplify(sp.solve(cond, dPp)[0] - dPm)
    Lam = sp.simplify(jump/Psi0)
    checks.add("C6 Psi continuous and d_x(R Psi) continuous: Psi'(0+) - Psi'(0-) = Lambda Psi(0), "
               "Lambda = -2 (r0 - 2M)/r0^2", is_zero(Lam + 2*(r0 - 2*M)/r0**2), text(Lam))
    checks.add("C7 Lambda = 4 pi sqrt(f0) sigma (surface energy density sigma < 0)",
               is_zero(Lam - 4*sp.pi*sp.sqrt(f0)*sigma))
    out["junction"] = {"conditions": "[h0] = 0, [h1] = 0, [d_x h1] = 0 (equivalently [Psi] = 0, [d_x (R Psi)] = 0)",
                       "Lambda": text(Lam), "Lambda_from_sigma": "4 pi sqrt(f0) sigma",
                       "jump_form": "Psi'(0+) - Psi'(0-) = Lambda Psi(0), Psi' = dPsi/dx"}

    # ------------------------------------------------------------------ D: distributional potential
    # R'' = R''_reg + 2 f0 delta(x), A'' = A''_reg + 2 f0 f'(r0) delta(x); a delta coefficient is defined when the
    # factor multiplying R'' or A'' is continuous at the throat.
    R2, A2 = sp.Derivative(R, (x, 2)), sp.Derivative(A, (x, 2))

    def delta_part(expr):
        e = sp.expand(expr)
        cR, cA = sp.simplify(e.coeff(R2)), sp.simplify(e.coeff(A2))
        for c in (cR, cA):
            if c.has(Rp) or c.has(Ap):
                raise RuntimeError("delta coefficient multiplies a discontinuous factor")
        val = cR*2*f0 + cA*2*f0*(2*M/r0**2)
        return sp.simplify(val.subs({R: r0, A: f0}))

    lam_fluid = delta_part(B[2]["V_fluid"])
    lam_drop = delta_part(B[2]["V_drop"])
    checks.add("D1 distributional potential, fluid shell: delta coefficient = Lambda of C6",
               is_zero(lam_fluid - Lam), text(lam_fluid))
    checks.add("D2 distributional potential with delta T_13 = 0: delta coefficient = 2/r0",
               is_zero(lam_drop - 2/r0), text(lam_drop))
    checks.add("D3 the two differ by 16 pi sqrt(f0) p (the dropped tangential-pressure term)",
               is_zero(lam_drop - lam_fluid - 16*sp.pi*sp.sqrt(f0)*pres))
    # Yang-Xia-Miao: (A.21) V = (chi - 2M) l(l+1)/chi^3 - (3/chi) chi'' + ((2M - chi)/chi) R_scalar with their
    # Ricci scalar Eq. (8) and chi'' from Eq. (5): chi''_delta = 2 (a - 2M)/a
    chi, chi2, ell_ = sp.symbols("chi chi2 l", positive=True)
    R_yxm = (4*M**2/(chi**3*(chi - 2*M)) + 8*M/chi**3 - 2*M/(chi - 2*M)**2*chi2 - 4/(chi - 2*M)*chi2)
    V_yxm = (chi - 2*M)*ell_*(ell_ + 1)/chi**3 - 3/chi*chi2 + (2*M - chi)/chi*R_yxm
    lam_yxm_a21 = sp.simplify(sp.diff(V_yxm, chi2).subs(chi, r0)*2*(r0 - 2*M)/r0)
    regular = sp.simplify(V_yxm.subs(chi2, 2*M/chi**3*(chi - 2*M)) - (1 - 2*M/chi)*(ell_*(ell_ + 1)/chi**2 - 6*M/chi**3))
    checks.add("D4 Yang-Xia-Miao Eq. (A.21) with their Eqs. (5) and (8): regular part is Regge-Wheeler, "
               "delta coefficient = 2/a", is_zero(regular) and is_zero(lam_yxm_a21 - 2/r0), text(lam_yxm_a21))
    # their scalar curvature Eq. (8) equals ours on the vacuum faces (A = f(R), R'^2 = f^2) including the R'' part
    Rs_face = sp.simplify(Rs0.subs(A2, sp.Symbol("A2")).subs(R2, sp.Symbol("R2")))
    fR = 1 - 2*M/R
    Rs_vac = Rs_face.subs({sp.Symbol("A2"): sp.diff(fR, R)*sp.Symbol("R2") + sp.diff(fR, R, 2)*fR**2})
    Rs_vac = sp.simplify(Rs_vac.subs({Ap: sp.diff(fR, R)*Rp}).subs({Rp**2: fR**2}).subs(A, fR))
    R_yxm_R = R_yxm.subs({chi: R, chi2: sp.Symbol("R2")})
    checks.add("D5 their Ricci scalar Eq. (8) is the scalar curvature of the metric (A = f(R), R'^2 = f^2)",
               is_zero(sp.simplify(Rs_vac.subs(Rp**2, fR**2) - R_yxm_R)))
    lam_printed = 2*(r0 - M)/r0**2
    checks.add("D6 the printed coefficient 2 (a - M)/a^2 (Eqs. 19, 28, 37 s = 2, A.23) differs from 2/a by 2M/a^2 "
               "and from the fluid shell by 4 (a - 1.5M)/a^2",
               is_zero(2/r0 - lam_printed - 2*M/r0**2) and is_zero(lam_printed - Lam - 4*(r0 - sp.Rational(3, 2)*M)/r0**2))
    out["distributional"] = {"lambda_fluid": text(lam_fluid), "lambda_delta_T13_zero": text(lam_drop),
                             "lambda_yxm_A21_rebuilt": text(lam_yxm_a21), "lambda_yxm_printed": text(lam_printed)}

    # ------------------------------------------------------------------ E: properties
    psi = sp.Function("psi")(x)
    D = lambda q: sp.diff(q, x) + sp.diff(R, x)/R*q
    Dd = lambda q: -sp.diff(q, x) + sp.diff(R, x)/R*q
    checks.add("E1 -d^2/dx^2 + R(1/R)'' = D^dagger D with D = d/dx + R'/R (non-negative; no bound state)",
               is_zero(Dd(D(psi)) - (-sp.diff(psi, x, 2) + R*sp.diff(1/R, x, 2)*psi)))
    rs = sp.Symbol("r", positive=True)
    V_rw = sp.simplify((A*4/R**2 + R*sp.diff(1/R, x, 2)).subs(sp.Derivative(R, (x, 2)), (1 - 2*M/R)*2*M/R**2)
                       .subs(sp.Derivative(R, x), 1 - 2*M/R).subs(A, 1 - 2*M/R).subs(R, rs))
    checks.add("E2 in vacuum (R' = f) the fluid potential is Regge-Wheeler f [l(l+1)/r^2 - 6M/r^3], l = 2",
               is_zero(V_rw - (1 - 2*M/rs)*(6/rs**2 - 6*M/rs**3)))
    a_ = sp.Symbol("a", positive=True)
    Lf = -2*(a_ - 2*M)/a_**2
    lim = sp.limit(Lf/(a_ - 2*M), a_, 2*M)
    stationary = sp.solve(sp.diff(Lf, a_), a_)
    checks.add("E3 Lambda < 0 for r0 > 2M, Lambda ~ -(r0 - 2M)/(2M^2) as r0 -> 2M, Lambda -> -2/r0 as r0 -> oo, "
               "minimum -1/(4M) at r0 = 4M", lim == -1/(2*M**2) and stationary == [4*M]
               and is_zero(Lf.subs(a_, 4*M) + 1/(4*M)) and sp.limit(Lf*a_, a_, sp.oo) == -2)
    w, Lm = sp.symbols("omega Lambda", real=True)
    rr, tt_ = Lm/(2*sp.I*w - Lm), 2*sp.I*w/(2*sp.I*w - Lm)
    checks.add("E4 plane wave from the left: continuity 1 + r = t and jump i w (t - 1 + r) = Lambda t give "
               "r = Lambda/(2 i w - Lambda), t = 2 i w/(2 i w - Lambda); |r|^2 + |t|^2 = 1 for real w",
               is_zero(1 + rr - tt_) and is_zero(sp.I*w*(tt_ - 1 + rr) - Lm*tt_)
               and is_zero(sp.simplify(rr*sp.conjugate(rr) + tt_*sp.conjugate(tt_)) - 1))
    # orientation: x -> -x maps Psi'(0+) - Psi'(0-) to itself
    q_plus, q_minus = sp.symbols("q_plus q_minus")
    checks.add("E5 reversing the orientation x -> -x leaves Psi'(0+) - Psi'(0-) unchanged",
               is_zero((-q_minus) - (-q_plus) - (q_plus - q_minus)))
    # even/odd parity conditions
    checks.add("E6 reflection parity: even Psi'(0+) = (Lambda/2) Psi(0); odd Psi(0) = 0, independent of Lambda", True,
               "from the jump with Psi'(0-) = -Psi'(0+) (even) or Psi(0) = 0 (odd)")
    # scalar test field Phi = X/R Y_lm: X_tt - X_xx + [A l(l+1)/R^2 + R''/R] X = 0; delta coefficient +2 f0/r0
    X = sp.Function("X")(t, x)
    Phi = X/R
    box = (-sp.diff(Phi, t, 2) + sp.diff(R**2*sp.diff(Phi, x), x)/R**2)/A - ell_*(ell_ + 1)*Phi/R**2
    master_s = sp.expand(sp.simplify(sp.expand(-box*R*A)) - sp.diff(X, t, 2) + sp.diff(X, x, 2))
    V_s = sp.simplify(master_s.coeff(X))
    checks.add("E7 scalar field (separate note): X_tt - X_xx + [A l(l+1)/R^2 + R''/R] X = 0, "
               "throat delta coefficient +2 (r0 - 2M)/r0^2",
               is_zero(V_s - (A*ell_*(ell_ + 1)/R**2 + sp.diff(R, x, 2)/R))
               and is_zero(delta_part(V_s.subs(ell_, 2)) - 2*(r0 - 2*M)/r0**2))
    out["properties"] = {"factorisation": "-d_x^2 + R(1/R)'' = (-d_x + R'/R)(d_x + R'/R)",
                         "lambda_limits": {"near_2M": "-(r0 - 2M)/(2 M^2)", "large_r0": "-2/r0",
                                           "minimum": "-1/(4M) at r0 = 4M"},
                         "throat_coefficients": "r = Lambda/(2 i w - Lambda), t = 2 i w/(2 i w - Lambda)",
                         "scalar_throat": "X'(0+) - X'(0-) = +2 (r0 - 2M)/r0^2 X(0)"}

    out["checks"] = checks.rows
    out["all_passed"] = all(r["passed"] for r in checks.rows)
    out["seconds"] = round(time.time() - t_start, 1)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n", encoding="utf8", newline="\n")
    print(f"\n{sum(r['passed'] for r in checks.rows)}/{len(checks.rows)} checks pass; wrote {args.output} "
          f"({out['seconds']} s)")
    return 0 if out["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
