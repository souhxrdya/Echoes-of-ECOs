"""The axial throat junction compared with earlier junction conditions (docs/JUNCTION.md, "Relation to earlier work").

    python scripts/studies/wh_junction_literature.py [--output results/checks/wh-junction-literature.json]

Needs sympy (``pip install -e ".[derivation]"``); a few seconds.  Like wh_junction_derivation.py, every expression
is derived from the metric and nothing is fitted or read from a file; the exit status is 0 only when every check
passes.  The papers compared are read by the author of this script, not by the code: their equations are typed in
below with their equation numbers.

Static, axial (odd-parity) perturbations on each face of the shell, in that face's Schwarzschild-like coordinates
(t, r, theta, phi), metric  ds^2 = -f dt^2 + g dr^2 + r^2 dOmega^2 + 2 h0(r) S(theta) dt dphi  (h1 = 0, as for static
axial perturbations; g = g_rr as in Chen, Tian and Zhang, arXiv:2611.07341, Eq. (1)).  The shell is at r = r0 on
both faces.  Its unit normal points from the face called "in" to the face called "out":
* wormhole: both faces are Schwarzschild exteriors, r grows away from the throat on each, so n_r = +sqrt(g) on the
  out face and n_r = -sqrt(g) on the in face (the orientation of docs/JUNCTION.md, section 1);
* a shell with r monotonic across it (the gravastar of Pani et al., arXiv:0909.0287): n_r = +sqrt(g) on both.
K_ab = e_a^mu e_b^nu nabla_mu n_nu; Israel conditions [K_ab] - gamma_ab [K] = -8 pi S_ab, [Q] = Q_out - Q_in;
perfect-fluid shell S_ab = (sigma + p) u_a u_b + p gamma_ab.

Checks
L1  background sigma and p of the wormhole shell: equal to docs/JUNCTION.md [C1], Chen-Tian-Zhang Eq. (23) and
    Cardoso-Franzin-Pani (arXiv:1602.07309) Eq. (1);
L2  delta S_t phi for the two velocity choices: u^a proportional to delta^a_t (the fluid at rest in the static
    coordinates, Chen-Tian-Zhang Eq. (7)) gives -sigma h0 S; delta u_phi = 0 (what the dynamical conditions force,
    docs/JUNCTION.md [C5]) gives +p h0 S;
L3  Chen-Tian-Zhang Eq. (B7), with their footnote 2 ([[X]] read as X_out + X_in for the wormhole), is identically
    the (t phi) Israel condition derived here with the fluid at rest;
L4  the same condition with delta u_phi = 0 gives h0'_out + h0'_in = 4 h0/r0, i.e. [d_x h0] = 4 f0 h0/r0, which is
    docs/JUNCTION.md [C4] (the limit omega -> 0 of the dynamical condition);
L5  with the fluid at rest it gives h0'_out + h0'_in = 4 M h0/(r0 (r0 - 2M)); the two differ by
    4 (r0 - 3M) h0/(r0 (r0 - 2M)), zero only at r0 = 3M, where sigma + p = 0;
L6  Pani et al. Eq. (3.29), [[h0]] = 0 and [[sqrt(h) h1]] = 0 with h = 1/g_rr, read along the common normal, is
    [h0] = 0 and [h1] = 0 in the throat-crossing tortoise coordinate x; with the (theta phi) field equation
    d_t h0 = d_x h1 (docs/JUNCTION.md [A3]) it gives Psi continuous and [Psi'] = -(R'(0+) - R'(0-)) Psi(0)/r0:
    -(2 f0/r0) Psi(0) for the wormhole, 0 for a shell across which R' is continuous (their gravastar);
L7  Lambda = -2(r0 - 2M)/r0^2 tends to 0 as r0 -> 2M (the continuity that Cardoso-Franzin-Pani assume after their
    Eq. (3)); its value at their r0 = 2.001 M;
L8  Pitre, Schneider and Poisson (arXiv:2604.05980v1) derive the odd-parity conditions of a perfect-fluid shell
    between a Minkowski interior and a Schwarzschild exterior from the Israel conditions and the conservation of
    the shell's stress-energy (their Eqs. 5.13, 5.14, 5.19).  In (t, r) components their Eqs. (5.13) and (5.19) are
    [[h0]] = 0 and [[sqrt(h) h1]] = 0, the conditions of Pani et al. used in L6; their master-variable form,
    Eq. (5.21), follows from their Eqs. (5.4) and (5.8); and the rule of docs/JUNCTION.md written for a shell with a
    redshift jump, [[Psi/sqrt(h)]] = 0 and [[d(r Psi)/dr]] = 0 (g_tt continuous), is satisfied identically by it;
L9  the two velocity choices of L2 are the two fluid states of the static axial problem: with the axial velocity of
    Pani, Gualtieri, Abdelsalhin and Jimenez Forteza (arXiv:1810.01094v2, Eq. 3), their static state U = 0 is
    delta u^phi = 0 and their Eq. (12), which holds for every nonzero frequency and gives the irrotational state as
    omega -> 0, is delta u_phi = 0.  The two values of delta S_tphi in L2 are Eq. (5.5) of Landry and Poisson
    (arXiv:1504.06606v1), [(lambda - 1) mu + lambda p] h_t, at lambda = 0 (static) and lambda = 1 (irrotational).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

OUT = Path(__file__).resolve().parents[2]/"results"/"checks"/"wh-junction-literature.json"

t, r, th, ph, eps = sp.symbols("t r theta phi epsilon", real=True)
M, ell = sp.symbols("M ell", positive=True)     # ell = r0 - 2M > 0, so that every square root simplifies
R0 = sp.Symbol("r_0", positive=True)            # r0 in the printed expressions
r0 = 2*M + ell
S = sp.Function("S")(th)                       # angular factor of the axial perturbation, S_l(theta)
f0 = 1 - 2*M/r0
SCHW = 1 - 2*M/r


def text(e):
    return str(sp.factor(sp.simplify(sp.simplify(e).subs(ell, R0 - 2*M))))


def is_zero(e):
    return sp.simplify(sp.expand(e)) == 0


def face(f, g, h0, sign):
    """[K_ab - gamma_ab K] on one face to first order in eps, for (a, b) in (t, theta, phi), evaluated as functions of
    r; sign = +1 or -1 is the sign of n_r / sqrt(g)."""
    X = (t, r, th, ph)
    gm = sp.zeros(4, 4)
    gm[0, 0], gm[1, 1], gm[2, 2], gm[3, 3] = -f, g, r**2, r**2*sp.sin(th)**2
    gm[0, 3] = gm[3, 0] = eps*h0*S
    ginv = gm.inv()
    n = [0, sign*sp.sqrt(g), 0, 0]                 # unit normal (one-form); g^rr = 1/g holds to every order here
    assert is_zero(sp.series(ginv[1, 1]*n[1]**2 - 1, eps, 0, 2).removeO())

    def christoffel(l, a, b):
        return sum(ginv[l, d]*(sp.diff(gm[d, a], X[b]) + sp.diff(gm[d, b], X[a]) - sp.diff(gm[a, b], X[d]))
                   for d in range(4))/2

    tang = (0, 2, 3)                               # t, theta, phi: tangent coordinate vectors of r = const
    K = sp.zeros(3, 3)
    for i, a in enumerate(tang):
        for j, b in enumerate(tang):
            K[i, j] = -sum(christoffel(l, a, b)*n[l] for l in range(4))     # d_a n_b = 0 for tangent a, b
    gam = sp.Matrix(3, 3, lambda i, j: gm[tang[i], tang[j]])
    trK = sum(gam.inv()[i, j]*K[i, j] for i in range(3) for j in range(3))
    Xab = K - gam*trK
    return Xab.applyfunc(lambda e: sp.expand(sp.series(sp.simplify(e), eps, 0, 2).removeO()))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--output", type=Path, default=OUT)
    args = ap.parse_args(argv)
    checks = []

    def check(name, ok, detail=""):
        checks.append({"name": name, "passed": bool(ok), "detail": detail})
        print(("PASS " if ok else "FAIL ") + name + (f"  ({detail})" if detail else ""), flush=True)

    h0o, h0i = sp.Function("h0_out")(r), sp.Function("h0_in")(r)
    H, Do, Di = sp.symbols("H D_out D_in")      # h0(r0) on both faces ([[h0]] = 0) and h0'(r0) on each face
    sig, p = sp.symbols("sigma p")

    def at_shell(e):
        e = e.subs({sp.Derivative(h0o, r): Do, sp.Derivative(h0i, r): Di}).subs({h0o: H, h0i: H})
        return sp.simplify(e.subs(r, r0))

    # wormhole: two Schwarzschild exteriors, f = 1/g = 1 - 2M/r on each face
    Xo = face(SCHW, 1/SCHW, h0o, +1)
    Xi = face(SCHW, 1/SCHW, h0i, -1)
    jump = (Xo - Xi).applyfunc(at_shell)        # [K_ab - gamma_ab K], (a, b) in (t, theta, phi)

    # L1: background sigma and p.  Israel: [X_ab] = -8 pi S_ab with S_tt = sigma f (u_t u_t = f), S_thth = p r0^2
    sig_w = sp.simplify(-jump[0, 0].coeff(eps, 0)/(8*sp.pi*f0))
    p_w = sp.simplify(-jump[1, 1].coeff(eps, 0)/(8*sp.pi*r0**2))
    sig_ref = -sp.sqrt(f0)/(2*sp.pi*r0)                            # [C1]; CTZ Eq. (23); CFP Eq. (1)
    p_ref = (1 - M/r0)/(4*sp.pi*r0*sp.sqrt(f0))                     # CTZ Eq. (23), CFP Eq. (1); [C1] in other form
    check("L1 wormhole shell: sigma = -sqrt(f0)/(2 pi r0), p = (1 - M/r0)/(4 pi r0 sqrt(f0)) "
          "(JUNCTION.md C1; Chen-Tian-Zhang Eq. 23; Cardoso-Franzin-Pani Eq. 1)",
          is_zero(sig_w - sig_ref) and is_zero(p_w - p_ref)
          and is_zero(p_ref - (r0 - M)/(4*sp.pi*r0**2*sp.sqrt(f0))),
          f"sigma = {text(sig_w)}, p = {text(p_w)}")

    # L2: delta S_t phi of the perfect fluid for the two velocity choices (shell metric gamma_tphi = eps h0 S)
    ft = sp.Symbol("f", positive=True)
    gam = sp.Matrix([[-ft, 0, eps*H*S], [0, r0**2, 0], [eps*H*S, 0, r0**2*sp.sin(th)**2]])
    u_rest = sp.Matrix([1/sp.sqrt(ft), 0, 0])                         # u^a, CTZ Eq. (7)
    u_low_rest = gam*u_rest
    u_low_zamo = sp.Matrix([-sp.sqrt(ft), 0, 0])                      # u_a with delta u_phi = 0
    norm_zamo = sp.series((u_low_zamo.T*gam.inv()*u_low_zamo)[0, 0] + 1, eps, 0, 2).removeO()
    Stp = {}
    for name, ul in (("rest", u_low_rest), ("zamo", u_low_zamo)):
        Sab = (sig + p)*ul*ul.T + p*gam
        Stp[name] = sp.simplify(sp.series(Sab[0, 2], eps, 0, 2).removeO().coeff(eps, 1))
    lam_lp = sp.Symbol("lambda")
    lp55 = ((lam_lp - 1)*sig + lam_lp*p)*H*S                          # Landry-Poisson Eq. (5.5), mu -> sigma
    check("L2 delta S_tphi: -sigma h0 S for the fluid at rest (u^a ~ delta^a_t), +p h0 S for delta u_phi = 0",
          is_zero(Stp["rest"] + sig*H*S) and is_zero(Stp["zamo"] - p*H*S) and is_zero(norm_zamo)
          and is_zero(Stp["rest"] - lp55.subs(lam_lp, 0)) and is_zero(Stp["zamo"] - lp55.subs(lam_lp, 1)),
          f"rest: {Stp['rest']}; delta u_phi = 0: {Stp['zamo']}")

    # the (t phi) Israel condition at first order: [delta X_tphi] = -8 pi delta S_tphi
    lhs = sp.simplify(jump[0, 2].coeff(eps, 1)/S)
    cond = {name: sp.simplify(lhs + 8*sp.pi*Stp[name].subs({sig: sig_ref, p: p_ref})/S) for name in Stp}

    # L3: CTZ Eq. (B7) with footnote 2: (1/2)[[h0'/sqrt g]] - (2/r0)[[1/sqrt g]] h0 - (1/2)[[f'/(f sqrt g)]] h0
    #      = 8 pi sigma h0, [[X]] = X_out + X_in, f = 1/g = F on both faces
    F = f0
    dF = 2*M/r0**2
    isg = sp.sqrt(F)                                                 # 1/sqrt(g) with g = 1/F
    b7 = (sp.Rational(1, 2)*(Do*isg + Di*isg) - 2/r0*(2*isg)*H - sp.Rational(1, 2)*(2*dF/(F/isg))*H
          - 8*sp.pi*sig_ref*H)
    ratio = sp.simplify(cond["rest"]/b7)
    check("L3 Chen-Tian-Zhang Eq. (B7) with footnote 2 is the (t phi) Israel condition with the fluid at rest",
          is_zero(cond["rest"] - ratio*b7) and ratio.free_symbols <= {M, ell} and not is_zero(ratio),
          f"derived condition / B7 = {text(ratio)}")

    # L4, L5: solve for D_out + D_in
    Dsum = sp.Symbol("Dsum")
    sol = {name: sp.simplify(sp.solve(cond[name].subs(Do, Dsum - Di), Dsum)[0]) for name in cond}
    check("L4 delta u_phi = 0: h0'_out + h0'_in = 4 h0/r0, i.e. [d_x h0] = 4 f0 h0/r0 (JUNCTION.md C4, omega -> 0)",
          is_zero(sol["zamo"] - 4*H/r0) and is_zero(f0*sol["zamo"] - 4*f0*H/r0),
          f"h0'_out + h0'_in = {text(sol['zamo'])}")
    diff = sp.factor(sp.simplify(sol["zamo"] - sol["rest"]))
    check("L5 fluid at rest: h0'_out + h0'_in = 4 M h0/(r0 (r0 - 2M)); the difference is 4 (r0 - 3M) h0/(r0 (r0 - 2M))"
          ", zero only at r0 = 3M where sigma + p = 0",
          is_zero(sol["rest"] - 4*M*H/(r0*(r0 - 2*M))) and is_zero(diff - 4*(r0 - 3*M)*H/(r0*(r0 - 2*M)))
          and is_zero((sig_ref + p_ref).subs(r0, 3*M)) and sp.solve(diff, ell) == [M],
          f"rest: {text(sol['rest'])}; difference: {text(diff)}")

    # L6: Pani et al. (3.29) along the common normal.  h_{n phi} = h1_x dx/dn with dn = sqrt(A) dx on both sides of
    # the throat-crossing coordinate x, A continuous: [h_{n phi}] = 0  <=>  [h1_x] = 0.  With Psi = h1_x/R,
    # [h0] = 0 and d_t h0 = d_x h1 on each face: [d_x h1] = 0, so r0 [Psi'] + [R'] Psi(0) = 0.
    Psi0, Rp_p, Rp_m = sp.symbols("Psi_0 Rp_plus Rp_minus")
    jump_psi_prime = sp.solve(r0*sp.Symbol("J") + (Rp_p - Rp_m)*Psi0, sp.Symbol("J"))[0]
    wh = sp.simplify(jump_psi_prime.subs({Rp_p: f0, Rp_m: -f0}))
    gs = sp.simplify(jump_psi_prime.subs({Rp_p: f0, Rp_m: f0}))
    check("L6 Pani et al. Eq. (3.29) along the common normal: [Psi'] = -(2 f0/r0) Psi(0) for the wormhole "
          "(JUNCTION.md C6), 0 when R' is continuous (their gravastar: Psi and Psi' continuous)",
          is_zero(wh + 2*f0*Psi0/r0) and is_zero(wh + 2*(r0 - 2*M)/r0**2*Psi0) and gs == 0,
          f"wormhole: {text(wh)}; continuous R': {gs}")

    # L7: Lambda -> 0 as r0 -> 2M
    Lam = -2*(r0 - 2*M)/r0**2
    lim = sp.limit(Lam, ell, 0)
    val = sp.nsimplify(Lam.subs({M: 1, ell: sp.Rational(1, 1000)}))
    check("L7 Lambda = -2(r0 - 2M)/r0^2 -> 0 as r0 -> 2M; Lambda M at r0 = 2.001 M",
          lim == 0, f"Lambda M(2.001) = {val} = {float(val):.6e}")

    # L8: Pitre-Schneider-Poisson.  Exterior (u = t - r*): g_uA = r p_u X_A, g_rA = r p_r X_A (their 5.1), so in
    # (t, r) components h0 = R p_u, h1 = R (p_r - p_u/F), with h = F = 1 - 2M/R.  Interior: metric -F du^2 -
    # 2 sqrt(F) du dr, g_uA = sqrt(F) r p_u X_A, g_rA = r p_r X_A (their 5.5); with t = u + r/sqrt(F) the metric is
    # -F dt^2 + dr^2 (h = 1) and h0 = sqrt(F) R p_u, h1 = R (p_r - p_u).
    Rs, om = sp.symbols("R omega", positive=True)
    Fs = sp.Symbol("F", positive=True)
    pu_o, pr_o = sp.symbols("p_u_out p_r_out")
    pu_i, pr_i = pu_o/sp.sqrt(Fs), sp.sqrt(Fs)*pr_o                   # their (5.13) and (5.19)
    h0_o, h1_o = Rs*pu_o, Rs*(pr_o - pu_o/Fs)
    h0_i, h1_i = sp.sqrt(Fs)*Rs*pu_i, Rs*(pr_i - pu_i)
    wi = om/sp.sqrt(Fs)                                               # their w
    psi_o, rdpsi_o = pu_o - Fs*pr_o, -pu_o + (sp.I*om*Rs + Fs)*pr_o   # their (5.4)
    psi_i, rdpsi_i = pu_i - pr_i, -pu_i + (sp.I*wi*Rs + 1)*pr_i       # their (5.8)
    # Psi of the common time t: psi e^{i omega r*} outside and psi e^{i w r} inside (u = t - r* and u = t - r/sqrt F)
    drPsi_o = psi_o + rdpsi_o + sp.I*om*Rs*psi_o/Fs                   # d(r Psi)/dr at R, phase factor removed
    drPsi_i = psi_i + rdpsi_i + sp.I*wi*Rs*psi_i
    check("L8 Pitre-Schneider-Poisson Eqs. (5.13), (5.19) are [[h0]] = 0, [[sqrt(h) h1]] = 0; their Eq. (5.21) "
          "follows; [[Psi/sqrt(h)]] = 0 and [[d(r Psi)/dr]] = 0 hold on it",
          is_zero(h0_o - h0_i) and is_zero(sp.sqrt(Fs)*h1_o - h1_i)
          and is_zero(psi_o - psi_i - (1 - 1/sp.sqrt(Fs))*psi_o)
          and is_zero(rdpsi_o - rdpsi_i + (1 - 1/sp.sqrt(Fs))*psi_o)
          and is_zero(psi_o/sp.sqrt(Fs) - psi_i) and is_zero(drPsi_o - drPsi_i),
          "[psi] = (1 - F^(-1/2)) psi_out, [r psi'] = -(1 - F^(-1/2)) psi_out")

    # L9: Pani et al. (2018) Eq. (3): delta u^phi = U S_phi/(4 pi e^(-nu/2) r^2 (rho + p) sin^2 theta), u^t = e^(-nu/2),
    # h_tphi = h0 S_phi, g_phiphi = r^2 sin^2 theta.  delta u_phi = g_phiphi delta u^phi + h_tphi u^t.
    nu, rho, pp, U, h0s, Sphi = sp.symbols("nu rho p U h_0 S_phi")
    du_up = U*Sphi/(4*sp.pi*sp.exp(-nu/2)*r**2*(rho + pp)*sp.sin(th)**2)
    du_low = r**2*sp.sin(th)**2*du_up + h0s*Sphi*sp.exp(-nu/2)
    U12 = -4*sp.pi*(rho + pp)*sp.exp(-nu)*h0s                          # their Eq. (12)
    check("L9 Pani et al. (2018): Eq. (12) is delta u_phi = 0 (the choice 'zamo' of L2, irrotational as omega -> 0); "
          "the static state U = 0 is delta u^phi = 0 (the choice 'rest' of L2)",
          is_zero(du_low.subs(U, U12)) and is_zero(du_up.subs(U, 0))
          and not is_zero(du_low.subs(U, 0)) and not is_zero(du_up.subs(U, U12)),
          f"delta u_phi at U = 0: {sp.simplify(du_low.subs(U, 0))}")

    out = {"what": __doc__.split("\n")[0],
           "sympy": sp.__version__,
           "background": {"sigma": text(sig_w), "p": text(p_w)},
           "delta_S_tphi": {"fluid_at_rest": str(Stp["rest"]), "delta_u_phi_zero": str(Stp["zamo"])},
           "tphi_condition": {name: text(cond[name]) for name in cond},
           "h0_prime_sum": {"fluid_at_rest": text(sol["rest"]), "delta_u_phi_zero": text(sol["zamo"]),
                            "difference": text(diff)},
           "lambda_M_at_r0_2.001M": float(val),
           "papers": {"Pani2009": "arXiv:0909.0287v2, Eqs. (2.1), (3.9), (3.29)",
                      "CardosoFranzinPani2016": "arXiv:1602.07309v4, Eq. (1) and the text after Eq. (3)",
                      "ChenTianZhang2026": "arXiv:2611.07341v1, Eqs. (1), (7), (23), (28)-(29), (B3), (B6), (B7), "
                                           "footnote 2",
                      "CardosoDuque2020": "arXiv:1912.07616v2, Eqs. (62), (66), (68), (69)",
                      "PitreSchneiderPoisson2026": "arXiv:2604.05980v1, Eqs. (5.1), (5.4), (5.5), (5.8), (5.13), "
                                                   "(5.14), (5.19), (5.21)",
                      "PaniGualtieriAbdelsalhinJimenezForteza2018": "arXiv:1810.01094v2, Eqs. (3), (9), (12), (13)",
                      "LandryPoisson2015": "arXiv:1504.06606v1, Eqs. (5.3), (5.5)"},
           "checks": checks,
           "all_passed": all(c["passed"] for c in checks)}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n", encoding="utf8", newline="\n")
    print(f"{sum(c['passed'] for c in checks)}/{len(checks)} checks passed; wrote {args.output}")
    return 0 if out["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
