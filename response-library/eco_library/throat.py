"""Axial throat junction of the thin-shell Schwarzschild wormhole (docs/JUNCTION.md).

The model and its stated assumptions (docs/JUNCTION.md section 1):

* two Schwarzschild exteriors r >= r0 > 2M joined at the throat r = r0; the tortoise coordinate x increases from
  the left exterior (x < 0) through the throat (x = 0) into the right exterior (x > 0);
* the throat is a thin shell of perfect fluid.  The background Israel conditions give its surface energy density
  sigma = -sqrt(f0)/(2 pi r0) and tangential pressure p = (r0 - M)/(4 pi r0^2 sqrt(f0)), f0 = 1 - 2M/r0.  The
  shell has no shear stress (zero shear modulus); its equation of state p(sigma) does not enter the axial sector,
  where delta sigma = delta p = 0;
* axial (odd-parity) gravitational perturbations, l >= 2, Regge-Wheeler gauge; master function Psi = h_{x phi}/R
  with R the areal radius (the Regge-Wheeler function f h_{r phi}/r in each exterior);
* the perturbed Israel conditions give Psi continuous and d(R Psi)/dx continuous, i.e.

      Psi'(0+) - Psi'(0-) = Lambda Psi(0),   Lambda = -2 (r0 - 2M)/r0^2 = 4 pi sqrt(f0) sigma   (d/dx),

  with the unit normal pointing from the left to the right exterior and [Q] = Q(0+) - Q(0-).  The condition is
  unchanged by the reversal x -> -x.  It holds for this shell model only: an elastic shell (non-zero shear
  modulus) or other throat matter gives a different condition, and it is not claimed for all thin-shell wormholes.

The coefficient printed by Yang, Xia and Miao (EPJC 85, 742 (2025), Eqs. 19, 37, A.23), +2 (r0 - M)/r0^2, is kept
as the named historical prescription ``yxm-printed``: the library used it until the correction, and the results
computed with it are preserved under results/historical/ (docs/JUNCTION.md section 7).  It follows from dropping the
(x phi) stress of the shell (delta T_13 = 0, their Appendix A), which is inconsistent for a thin shell, together
with an algebra step that turns the resulting 2/r0 into 2 (r0 - M)/r0^2.

Plane-wave conventions: time dependence exp(-i omega t); a wave e^{i w x} incident from the left on the isolated
throat has r = Lambda/(2 i w - Lambda), t = 2 i w/(2 i w - Lambda) (|r|^2 + |t|^2 = 1 for real w).  For Lambda < 0
these have a simple pole at w = -i Lambda/2 in the upper half plane; it cancels in every physical combination (the
throat with the opposite exterior, the parity channels), which this module evaluates in forms free of that factor.
"""
from __future__ import annotations

import math

import numpy as np

PRODUCTION = "perfect-fluid-shell"
PRESCRIPTIONS = {
    "perfect-fluid-shell": {
        "formula": "Lambda = -2 (r0 - 2M)/r0^2 = 4 pi sqrt(1 - 2M/r0) sigma",
        "junction": "Psi continuous, Psi'(0+) - Psi'(0-) = Lambda Psi(0) (d/dx, x the tortoise coordinate)",
        "model": "perfect-fluid thin shell (surface energy density sigma = -sqrt(f0)/(2 pi r0), tangential pressure "
                 "p = (r0 - M)/(4 pi r0^2 sqrt(f0)), no shear stress); axial perturbations, l >= 2",
        "derivation": "perturbed Israel junction conditions (docs/JUNCTION.md; "
                      "results/checks/wh-junction-derivation.json)",
        "status": "PRODUCTION"},
    "yxm-printed": {
        "formula": "Lambda = 2 (r0 - M)/r0^2",
        "junction": "Psi continuous, Psi'(0+) - Psi'(0-) = Lambda Psi(0) (d/dx)",
        "model": "coefficient printed in Yang, Xia & Miao, Eur. Phys. J. C 85, 742 (2025), Eqs. 19, 37, A.23",
        "derivation": "their Appendix A drops the (x phi) stress perturbation of the shell (delta T_13 = 0), which a "
                      "thin shell cannot satisfy; their Eq. (A.21) then gives 2/r0, printed as 2 (r0 - M)/r0^2",
        "status": "HISTORICAL: superseded; kept to reproduce results/historical/ (docs/JUNCTION.md section 7)"},
}


def _r0(r0_over_M):
    r0 = float(r0_over_M)
    if not (math.isfinite(r0) and r0 > 2.):
        raise ValueError("WH throat radius r0/M must be finite and exceed 2")
    return r0


def throat_lambda(r0_over_M, prescription=PRODUCTION, M=1.):
    """The delta coefficient Lambda (units 1/M) of the named prescription."""
    r0 = _r0(r0_over_M)*M
    if prescription == "perfect-fluid-shell":
        return -2*(r0-2*M)/r0**2
    if prescription == "yxm-printed":
        return 2*(r0-M)/r0**2          # the operation order of the frozen notebook (wormhole_grid, wh_pole_residual)
    raise ValueError(f"unknown throat prescription {prescription!r}; known: {sorted(PRESCRIPTIONS)}")


def describe(prescription=PRODUCTION):
    if prescription not in PRESCRIPTIONS:
        raise ValueError(f"unknown throat prescription {prescription!r}")
    return {"prescription": prescription, **PRESCRIPTIONS[prescription]}


def shell(r0_over_M, M=1.):
    """Surface energy density and tangential pressure of the perfect-fluid shell (background Israel conditions)."""
    r0 = _r0(r0_over_M)*M
    f0 = 1-2*M/r0
    return {"sigma": -math.sqrt(f0)/(2*math.pi*r0), "p": (r0-M)/(4*math.pi*r0**2*math.sqrt(f0)), "f0": f0}


def throat_coefficients(z, lam):
    """Isolated-throat r and t for a wave incident from one side (z real, or complex away from 2 i z = Lambda)."""
    z = np.asarray(z, complex)
    den = 2j*z-lam
    return lam/den, 2j*z/den


def even_eigenvalue(z, lam):
    """Reflection-parity eigenvalue s+ = r + t of the even channel; the odd one is r - t = -1."""
    z = np.asarray(z, complex)
    return (2j*z+lam)/(2j*z-lam)


def interface_reflection(z, lam, R_far):
    """Throat plus the opposite exterior seen from one face: r + t^2 R_far/(1 - r R_far), in the form
    (Lambda + (2 i z + Lambda) R_far)/(2 i z - Lambda - Lambda R_far), finite where 2 i z = Lambda."""
    z = np.asarray(z, complex)
    R_far = np.asarray(R_far, complex)
    return (lam+(2j*z+lam)*R_far)/(2j*z-lam-lam*R_far)


def even_residual(u, p, lam):
    """Even reflection parity: Psi'(0+) = (Lambda/2) Psi(0), from (Psi, Psi') at the right face."""
    return p-.5*lam*u


def seam_transfer(sc, lam, scattering_return):
    """The delta throat with the opposite (identical) exterior, then the near-side returns; all ports at X = 0.

    Same outputs as the frozen notebook's ``wh_seam_transfer(sc, sc, Lambda)`` (cell 26), which refuses Lambda < 0;
    the throat-plus-far-exterior coefficient and the even channel are evaluated without the factor 1/(2 i z -
    Lambda), so the contour z = omega + i eps of the damped Laplace inversion may pass near 2 i z = Lambda.
    ``scattering_return`` is the frozen ``_scattering_return``.
    """
    z = np.asarray(sc.omega, complex)
    if not np.isfinite(lam):
        raise ValueError("invalid throat jump")
    far = sc.Rbar
    eff = interface_reflection(z, lam, far)
    chain = scattering_return(sc, eff)
    with np.errstate(divide="ignore", invalid="ignore"):
        rd, td = throat_coefficients(z, lam)
    chain.update(r_delta=rd, t_delta=td, far_loop=rd*far, opposite_first=td**2*far,
                 opposite_second=td**2*far*(rd*far))
    num, den = 2j*z+lam, 2j*z-lam
    even = sc.Tdet*(num*sc.incoming_BH-den*sc.outgoing_BH)/(den-sc.Rbar*num)
    odd = scattering_return(sc, -np.ones_like(z))
    with np.errstate(divide="ignore", invalid="ignore"):      # diagnostics only: they keep the factor 1/(2iz - Lambda)
        loop_even = sc.Rbar*num/den
        even_denominator = (den-sc.Rbar*num)/den
    chain.update(K_even=even, K_odd=odd["K"], loop_even=loop_even, loop_odd=odd["loop"],
                 even_pole_denominator=even_denominator, odd_pole_denominator=1-odd["loop"])
    return chain
