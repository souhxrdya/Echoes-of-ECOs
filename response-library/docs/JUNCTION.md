# The throat junction of the thin-shell wormhole (axial perturbations)

This document derives the condition that axial perturbations obey at the throat of the library's thin-shell
Schwarzschild wormhole, states its assumptions and conventions, and lists the checks that tie it to the code. It
replaces the coefficient Λ = +2(r0 − M)/r0² printed by Yang, Xia and Miao (EPJC 85, 742; "YXM" below) and used up to
the tag `wh-junction-yxm-historical`. The correct coefficient for this shell is

  **Λ = −2(r0 − 2M)/r0² = 4π √(1 − 2M/r0) σ**,  in  **Ψ′(0+) − Ψ′(0−) = Λ Ψ(0),  [Ψ] = 0**.

Every algebraic step below is carried out symbolically by `scripts/studies/wh_junction_derivation.py`. Its 41
named checks are stored in `results/checks/wh-junction-derivation.json`, and the check names (A1 … E7) are cited in
brackets. Section 5 gives the numerical validation and section 7 the old results, which are kept.

## 1. Model, assumptions and conventions

**Geometry.** Two copies of the Schwarzschild exterior r > r0 > 2M, of the same mass M, are joined at r = r0.
The metric is

  ds² = −A(x) dt² + A(x) dx² + R(x)² dΩ²,  R(x) = r_S(|x| + r*₀),  A = f(R) = 1 − 2M/R,

where x is the tortoise coordinate on each side (r* measured so that x = 0 at the throat), r_S is the inverse of
r*(r), and r*₀ = r*(r0). The areal radius has a kink at the throat: R′(0±) = ±f0, with f0 = 1 − 2M/r0. The
construction is symmetric under x → −x. Units G = c = 1; signature (− + + +). Where a frequency appears, the time
dependence is e^{−iωt}.

**Shell matter.** The throat is a thin shell of perfect fluid with surface energy density σ and isotropic
tangential pressure p. Its surface stress tensor is S_ab = (σ + p) u_a u_b + p h_ab, where h_ab is the induced
metric on the shell and u_a its 3-velocity. The shell has no shear stress (zero shear modulus), no heat flux, no
surface viscosity, no charge and no rotation. The static Israel conditions fix σ and p (section 2.1).

**Equation of state.** The axial result does not depend on the shell's equation of state. Axial (odd-parity)
perturbations do not change scalar quantities at linear order, so δσ = δp = 0 and the throat radius is not
displaced (δr0 is a polar quantity). The relation p(σ) and the speed of sound on the shell enter only the polar
sector and the stability of the throat position. This library models neither.

**How the pressure enters.** Even though δp = 0, the background pressure enters the perturbed surface stress
through the perturbed induced metric:

  δS_ab = p δh_ab + (σ + p)(u_a δu_b + δu_a u_b),  δh_tφ = h0 S_l(θ).

This p δh_tφ term is required (section 2.2, step 4). The bulk version of the same term, δT_xφ = p_t h1 S_l (B1), is
the term that δT₁₃ = 0 removes (section 4).

**Perturbation sector.** The sector is axial gravitational perturbations, l ≥ 2, in Regge–Wheeler gauge with
m = 0 (no loss of generality):

  h_tφ = h0(t, x) S_l(θ),  h_xφ = h1(t, x) S_l(θ),  S_l = sin θ dP_l(cos θ)/dθ.

**Master variable.** Ψ = h1/R. In each exterior this is the Regge–Wheeler function, and it obeys
Ψ_tt − Ψ_xx + V_RW Ψ = 0 there [E2].

**Normal and jumps.** Both faces of the shell use the same unit normal, n_μ = √A δ^x_μ, which points from the left
exterior (x < 0) to the right exterior (x > 0). Jumps are [Q] = Q(0+) − Q(0−). The extrinsic curvature is
K_ab = e^μ_a e^ν_b ∇_μ n_ν, and the Israel conditions read [K_ab] − h_ab [K] = −8π S_ab. Reversing the orientation
(x → −x) maps Ψ′(0+) − Ψ′(0−) to itself [E5], so the condition does not depend on which side is called "+".

## 2. Derivation from the perturbed Israel conditions

### 2.1 The static shell

The jumps of the mixed extrinsic curvature give [C1]

  σ = −√f0/(2π r0) < 0,  p = (r0 − M)/(4π r0² √f0) > 0,  σ + p = (3M − r0)/(4π r0² √f0).

The surface energy density is negative, which is the exotic matter a static thin-shell wormhole requires.

### 2.2 The perturbed conditions

The derivation uses the first-order Einstein tensor of the metric above [A1–A3] on each face, where the bulk is
vacuum, together with the perturbed Israel conditions.

1. **Continuity of the induced metric**: [h0] = 0, since h_tφ is tangential. The component h_xφ = h1 S_l is not
   part of the induced metric. Its continuity follows in step 2.
2. **(θφ) Israel condition.** The fluid has no shear stress (δS_θφ = 0) and Regge–Wheeler gauge gives δh_θφ = 0,
   so [δK_θφ] = 0. This gives **[h1] = 0** [C2].
3. **(θφ) field equation on each face**: ∂_t h0 = ∂_x h1 [A3]. With [h0] = 0 this gives **[∂_x h1] = 0** [C3].
4. **(tφ) Israel condition**, [δK_tφ] − δh_tφ [K] = −8π δS_tφ with δS_tφ = (σ + p) u_t δu_φ + p h0 S_l and
   u_t = −√f0. The (xφ) field equation on the two faces fixes [∂_x h0] = 4 f0 h0/r0 for ω ≠ 0 [C4]. Substituting it,
   together with [h1] = 0, the condition reduces to 6 δu_φ (3M − r0) sin²θ cos θ/r0² = 0. Hence **δu_φ = 0** for
   r0 ≠ 3M [C5], the only radius where σ + p = 0. The shell is not set into motion, and the condition holds with the
   p h0 term present. Without that term, the same condition would demand a tangential velocity
   δu_φ = p h0 S_l/((σ + p) u_t) (recorded in the JSON as `delta_u_phi_if_pressure_term_dropped`). The flow it
   describes is not the shell's.
5. **The jump of Ψ′.** From [h1] = 0 and [∂_x h1] = 0 with h1 = RΨ: Ψ is continuous and ∂_x(RΨ) is continuous,
   i.e. r0 [Ψ′] + [R′] Ψ(0) = 0. With [R′] = 2 f0:

     **Ψ′(0+) − Ψ′(0−) = −(2 f0/r0) Ψ(0) = −2(r0 − 2M)/r0² Ψ(0)** [C6],

   and −2f0/r0 = 4π √f0 σ [C7]. Λ is fixed by the surface energy density alone.

## 3. Regularisation and the thin limit

**Smooth field equations.** For a smooth static metric of the form above, the matter that supports it is an
anisotropic fluid with energy density ρ, radial pressure p_r and tangential pressure p_t (A1). For axial
perturbations its stress perturbation is δT_tφ = [−(ρ + p_t)√A U + p_t h0] S_l, δT_xφ = p_t h1 S_l, δT_θφ = 0
[B1], where U is the axial velocity perturbation. The (xφ) equation then becomes Ψ_tt − Ψ_xx + VΨ = 0 [B2], with

  **V_fluid = A (l − 1)(l + 2)/R² + R (1/R)″ = A (l − 1)(l + 2)/R² − R″/R + 2 R′²/R²** [B3],

and perturbed stress-energy conservation holds identically, with U independent of time [B5]. In vacuum, V_fluid
is the Regge–Wheeler potential [E2].

**Distributional limit.** At the thin shell R″ = 2 f0 δ(x) + (regular), so the delta coefficient of V_fluid is
−2 f0/r0 = Λ. The distributional potential reproduces the Israel result [D1].

**Regularised throat** (`scripts/studies/wh_smooth_throat.py`, `results/checks/wh-smooth-throat-limit.json`).
The kink is replaced by a C³ profile of half-width w,

  ℓ_w(x) = w [P(x/w) − 5/16] for |x| < w, ℓ_w = |x| − 5w/16 outside,  P(s) = (5 + 15s² − 5s⁴ + s⁶)/16,

with R = r_S(ℓ_w + r*₀) and A = f(R). The profile is even and convex, and ℓ_w(0) = 0, so the throat radius is r0
for every w. Outside the layer the exterior is exactly Schwarzschild, shifted in x by 5w/16. Inside it the metric
is smooth, and the supporting matter is the anisotropic fluid that A1 gives, without shear stress. As w → 0 it
tends to the perfect-fluid shell of section 2.

**Limiting procedure.** For each w, the l = 2 equation with V_fluid is integrated across the layer 0 ≤ x ≤ w
(DOP853, rtol 1e-12, atol 1e-14), as an even (Ψ′(0) = 0) or odd (Ψ(0) = 0) solution. At x = w it is matched to the
outgoing Schwarzschild solution (the frozen `wh_outgoing_cauchy` at the areal radius R(w), with the census's
contour rule). The Wronskian is analytic in ω and vanishes at a pole. For each throat radius, parity and the two
lowest overtones, the pole is found at the smallest width (w = 0.4 M/2⁹) by Newton iteration from the junction pole.
It is then followed to w = 0.4 M by doubling, each width seeded by a linear extrapolation of the last two converged
poles. A width counts as converged only if the normalised Wronskian residual is at most 1e-9. The distance d(w) to
the junction pole is recorded, with the observed order log₂(d(w)/d(w/2)) between converged widths.

**Which coefficient the limit selects.** For each even pole, the pole at the smallest converged width (the smallest
width unless its residual misses the rule; the width used is recorded) is compared with the junction poles of three
coefficients: Λ, 2/r0 (section 4) and the printed 2(r0 − M)/r0². Each coefficient's candidates are its known poles
(the census's for Λ and the printed coefficient, poles continued from the printed ones for 2/r0) and a Newton
solution of its junction condition started from the smooth pole, which counts only if it meets the same residual
rule. The coefficient with the nearest candidate is recorded. The same procedure is applied to the potential with
δT₁₃ = 0 (section 4) as a contrast. Section 5 gives the results.

## 4. Why δT₁₃ = 0 is inconsistent for this shell

YXM (Appendix A, A.16–A.17) take the matter perturbation to vanish, in particular δT₁₃ = δT_xφ = 0. For the fluid
that supports the throat, δT_xφ = p_t h1 S_l is not a property of the matter's own perturbation. It is the
background tangential stress carried by the perturbed metric, as in δT_μν ⊃ p_t δg_μν. Removing it is
inconsistent in three ways:

* **With δT_μν = 0 altogether** the conservation law fails: ∇_μ T^μ_φ = −(p_t′ + 2R′p_t/R) h1/A ≠ 0 wherever p_t or
  p_t′ is nonzero [B6]. The Bianchi identity ∇_μ G^μ_φ ≡ 0 then makes the three axial field equations inconsistent
  for h1 ≠ 0.
* **With only δT_xφ = 0** (keeping the fluid's δT_tφ): ∇_μ T^μ_φ = ∂_t[(ρ + p_t)U/√A] − ∂_x(R² p_t h1)/(A R²)
  [B7]. At a thin shell p_t ∝ δ(x), so the last term contains h1(0) δ′(x). No tangential velocity can cancel it,
  because a velocity contributes only δ(x) terms.
* **Physically**, δT₁₃ = 0 adds a momentum flux T^{xφ} = −p_t h1 S_l/(A R² sin²θ) through the surfaces x = const,
  on top of the fluid's −p_r h1 S_l/(A R² sin²θ) [B8]. It is not the stress tensor of any fluid configuration.

The potential with δT₁₃ = 0 is V_fluid + 16π A p_t [B4]. Its delta coefficient is 2/r0 [D2], larger than Λ by
16π √f0 p [D3]. Rebuilding YXM's Eq. (A.21) with their Eqs. (5) and (8) gives the same 2/a [D4, D5]. The
coefficient they print and use (Eqs. 19, 28, 37 for s = 2, and A.23 of arXiv:2406.00377v2), 2(a − M)/a², is a
third value: it differs from 2/a by 2M/a² [D6] and equals 8π √f0 p, half of the dropped pressure term. The printed
coefficient is therefore neither the perfect-fluid result nor the δT₁₃ = 0 result.

## 5. Numerical validation

The derivation is checked against four computations that share only the Regge–Wheeler potential and the frozen
exterior solution. All numbers are numerical estimates, not bounds.

**Pole census** (`scripts/studies/wh_pole_census.py`, `results/checks/wh-pole-census.json`). For each throat radius,
each coefficient (the corrected one and the historical one) and each parity, every pole in the library's search region
0.05 ≤ Re Mω ≤ 1, −0.6 ≤ Im Mω < 0 is counted with the argument principle on a 4 × 3 partition of the region and then
located by Newton iteration. The exterior is the frozen outgoing solution on a complex contour (angle rule in the
file), and the count of every box equals the number of poles located in it. Every pole is VERIFIED_BY_VARIATION under
four changed numerical settings (largest spread 5.7e-12, largest residual 4.7e-12), and the count does not depend on
the contour angle (relative change at the region's corners at most 1.6e-5). With the corrected coefficient the region
holds 6, 5, 4 and 3 even poles and 5, 4, 4 and 3 odd poles at r0/M = 2.0005, 2.005, 2.02 and 2.05, the same numbers as
with the historical one. The odd poles are identical under both coefficients, as section 6 requires. The even poles
move to lower frequency and live much longer:

| r0/M | even n = 0, corrected | even n = 1, corrected | even n = 0, historical | odd n = 0 (both) |
|---|---|---|---|---|
| 2.0005 | 0.121868 − 2.46e-7 i | 0.316686 − 1.32e-3 i | 0.186918 − 6.62e-6 i | 0.228126 − 4.76e-5 i |
| 2.005 | 0.178070 − 7.52e-6 i | 0.398902 − 1.67e-2 i | 0.250230 − 1.38e-4 i | 0.309047 − 1.35e-3 i |
| 2.02 | 0.233264 − 1.13e-4 i | 0.452244 − 5.61e-2 i | 0.306042 − 1.33e-3 i | 0.370614 − 1.00e-2 i |
| 2.05 | 0.279585 − 8.05e-4 i | 0.481549 − 1.10e-1 i | 0.349460 − 5.89e-3 i | 0.411297 − 2.96e-2 i |

The decay time 1/|Im ω| of the slowest even pole grows from 1.5 × 10^5 M to 4.1 × 10^6 M at r0/M = 2.0005, and from
170 M to 1240 M at 2.05.

**Smooth throat** (`scripts/studies/wh_smooth_throat.py`, `results/checks/wh-smooth-throat-limit.json`). The
regularised throat of section 3 was followed from w = 0.4 M down to w = 0.4 M/2⁹ ≈ 7.8 × 10⁻⁴ M at the four throat
radii, for the two lowest even and the two lowest odd poles. Every track tends to the junction pole of Λ linearly in
the width: between the smallest converged widths the observed order is 0.999 to 1.000, and it drifts only at the
largest widths (0.75 to 1.07 at w = 0.2–0.4 M), where the layer is no longer thin. At the smallest converged width the
smooth poles lie 2.1 × 10⁻⁶ to 1.7 × 10⁻⁵ from the junction poles of Λ. For every even pole the nearest junction pole
at that width is one of Λ (all eight); the nearest poles of 2/r0 and of the printed coefficient lie 0.028 to 0.097
away, more than 1900 times farther. The contrast potential with δT₁₃ = 0 tends in the same way to the poles of 2/r0
(8.6 × 10⁻⁸ to 4.8 × 10⁻⁶ for the even poles at the smallest converged width), as section 4 says it must. At r0/M =
2.0005 six of the smallest widths (in four tracks) miss the 1e-9 residual rule by a factor of at most 2.4: the
precision floor of the integration across a layer that thin. They are recorded, enter no order, and the selection
there uses the smallest converged width (0.4 M/2⁷ for the fluid's second even pole, otherwise 0.4 M/2⁹).

**Time domain.** The time-domain records impose the junction through the frozen solver's interface jump with the
corrected Λ (section 6 checks the solver's sign convention on a flat line). For all four entries the frequency-domain
reconstruction, built from the BH source run, the barrier reflection and the throat algebra of `eco_library.throat`,
agrees with the direct evolution in the late and full windows: across both windows of the four entries the difference
is 0.13 to 0.56 of the combined numerical budget (state VALIDATED_AGAINST_TD; `results/catalogue.json`,
`results/checks/transfer-gate-review.json`). The two constructions share the potential, the source and the
coefficient, and differ in the method of solution.

**Poles of the time-domain records** (`scripts/studies/wh_td_poles.py`, `results/checks/wh-td-poles.json`). The
records and the pole census share only the potential and the coefficient. Damped sinusoids were extracted from the
fine-level residual WH − BH on [250, 505] M by the matrix-pencil method (every 16th output sample, 0.56 M; the method
was fixed before the production records were analysed) without using any pole value, and every census pole with |Im
Mω| ≤ 0.06 was compared with the nearest extracted frequency. In the four production records each of the 8 even and 5
odd poles of Λ lies within 3.1 × 10⁻⁷ of an extracted frequency, while the even poles of the historical coefficient
lie 0.023 to 0.066 from every extracted frequency. The historical records give the mirror image: the printed
coefficient's 7 even poles are found within 1.3 × 10⁻⁶, and those of Λ lie 0.023 to 0.073 away. The odd poles, the
same for both coefficients, are found in both sets within 1.1 × 10⁻⁸. Two variants of the extraction (window start 300
M; every 8th sample) move the found frequencies by at most 2.1 × 10⁻⁶ (5.3 × 10⁻⁵ in the historical records); this
spread describes the extraction and is not a bound. The jump that the time-domain solver applies at the throat
therefore implements the same coefficient as the pole condition, and the regenerated records carry the poles of Λ, not
those of the printed coefficient.

## 6. Properties, signs, stability and the check against the code

* **Sign and size.** Λ < 0 for every r0 > 2M: an attractive δ-function. Λ ≈ −(r0 − 2M)/(2M²) near 2M, has its
  minimum −1/(4M) at r0 = 4M, and tends to −2/r0 for large r0 [E3]. At the library's points:

  | r0/M | 2.0005 | 2.005 | 2.02 | 2.05 |
  |---|---|---|---|---|
  | Λ M (corrected) | −2.49875e-4 | −2.48755e-3 | −9.80296e-3 | −2.37954e-2 |
  | historical +2(r0 − M)/r0² | +0.499999 | +0.499997 | +0.499951 | +0.499703 |

* **Stability.** −∂_x² + R(1/R)″ = D†D with D = ∂_x + R′/R [E1]. The l ≥ 2 operator is the sum of this
  non-negative operator and A(l − 1)(l + 2)/R² > 0, distributional part included, so the wormhole has no bound
  state and no growing mode. An isolated attractive δ-function alone would have one, e^{|Λ|t/2}, which appears as
  a pole of its reflection coefficient at ω = i|Λ|/2. In the wormhole this pole cancels. `eco_library/throat.py`
  writes the interface reflection and the even transfer in forms without the factor 1/(2iω − Λ), and
  `tests/test_throat.py` checks the cancellation at ω = −iΛ/2.
* **Plane-wave coefficients** of the throat alone: r = Λ/(2iω − Λ), t = 2iω/(2iω − Λ), |r|² + |t|² = 1 on the real
  axis [E4]. **Reflection parity** about x = 0: even solutions obey Ψ′(0+) = (Λ/2) Ψ(0), odd ones Ψ(0) = 0, which
  does not involve Λ [E6]. The odd poles are therefore the same under either coefficient.
* **The code applies the condition with this sign.** The frozen stage-1 solver (`evolve_wave` with
  `interface_jump`) imposes Ψ_x(0+) − Ψ_x(0−) = Λ Ψ(0) through the one-sided fourth-order stencil residual
  dp − dm − Λ a[i], where dp is the derivative on the + side. `tests/test_throat.py` (TimeDomainConventionTests)
  runs it on a flat line with Λ = ±0.3 and compares it with the analytic solution of g′ = −(Λ/2)(f + g) for an
  incoming pulse f. The two agree to better than 2e-5, the isolated attractive junction grows at |Λ|/2 = 0.15
  (the fitted rate agrees to three decimals), and the opposite sign convention is excluded. The frequency-domain
  throat algebra (`eco_library.throat`) uses the same r, t and even condition. For the historical coefficient it
  reproduces the frozen notebook's `wh_pole_residual` bit for bit, and its `wh_seam_transfer` to 8e-15 of each
  quantity at the four radii (the rounding of a different order of operations; tests/test_throat.py).

## 7. The historical coefficient and the preserved results

Up to the annotated tag `wh-junction-yxm-historical` (commit 6bc7590) the library used Λ_old = +2(r0 − M)/r0², the
coefficient printed by YXM. At the library's points it is about +0.5/M: of the opposite sign to Λ, and 21 to 2000
times larger in magnitude (section 6). Every number after stage 1 that involves a wormhole depends on the
coefficient and was recomputed, in stage 5 including the gravastar–wormhole comparisons and the matched point C*;
no other number depends on it. The earlier results are kept as a labelled comparison, not overwritten:

* `results/historical/wh-yxm-printed/`: the earlier catalogue, the four WH entry files and the six study files that
  contain WH numbers, each with its SHA-256 (`results/historical/README.md`);
* the tag `wh-junction-yxm-historical`: the complete earlier repository, including stages 3 to 5 as published with the
  earlier coefficient;
* the earlier stage-3 raw runs, moved unchanged to `signatures/runs/historical-yxm-printed/` (untracked, like every
  raw run);
* the historical prescription in the code (`"yxm-printed"`, section 6), so that the earlier numbers can be recomputed
  with the current code. `tests/test_throat.py` checks that it reproduces the frozen notebook's coefficient and mode
  condition bit for bit, and its seam transfer to rounding (section 6).

What changed in the library (`results/checks/wh-junction-impact.json`, written by
`scripts/studies/wh_junction_impact.py`; the four catalogue poles of each entry, which are not exhaustive):

| r0/M | even poles, earlier | even poles, now | odd poles (unchanged) | slowest decay time, earlier → now | late residual change | smallest \|R_interface\|, earlier → now | transfer check, earlier → now |
|---|---|---|---|---|---|---|---|
| 2.0005 | 0.186918 − 6.62e-6 i, 0.347123 − 3.25e-3 i | 0.121868 − 2.46e-7 i (UNQUANTIFIED), 0.316686 − 1.32e-3 i | 0.228126 − 4.76e-5 i, 0.388968 − 1.05e-2 i | 1.5e5 → 4.1e6 M (slowest verified 2.1e4 M) | 1.00 | 0.16 → 6.5e-5 | 0.40 → 0.33 |
| 2.005 | 0.250230 − 1.38e-4 i, 0.425369 − 2.69e-2 i | 0.178070 − 7.52e-6 i, 0.398902 − 1.67e-2 i | 0.309047 − 1.35e-3 i, 0.473652 − 6.04e-2 i | 7.2e3 → 1.3e5 M | 1.32 | 0.16 → 8.9e-4 | 0.56 → 0.30 |
| 2.02 | 0.306042 − 1.33e-3 i, 0.479064 − 7.60e-2 i | 0.233264 − 1.13e-4 i, 0.452244 − 5.61e-2 i | 0.370614 − 1.00e-2 i, 0.531922 − 1.41e-1 i | 754 → 8.9e3 M | 0.51 | 0.16 → 3.5e-3 | 0.54 → 0.26 |
| 2.05 | 0.349460 − 5.89e-3 i, 0.511723 − 1.37e-1 i | 0.279585 − 8.05e-4 i, 0.481549 − 1.10e-1 i | 0.411297 − 2.96e-2 i, 0.560957 − 2.30e-1 i | 170 → 1.2e3 M | 1.09 | 0.13 → 8.5e-3 | 0.69 → 0.56 |

The decay time is 1/|Im Mω| of the slowest pole listed. The late residual change is ‖r_now − r_earlier‖ / ‖r_earlier‖
for the fine-level residual r = WH − BH on 190–500 M: values near 1 mean a different signal, not a perturbed one. The
smallest |R_interface| is taken over the reflection grid (`docs/RESULTS.md`, section 3). The transfer check is the
larger of the late- and full-window disagreements between the frequency- and the time-domain constructions, as a share
of their combined numerical budget (`docs/VALIDATION.md`, section 3). The odd poles do not involve the coefficient
(section 6) and agree to 4e-15 in absolute value; every even pole moved to a lower frequency and a slower decay. All
four entries remain ACCEPTED_V1 with no reason added, and each transfer check remains VALIDATED_AGAINST_TD. Nothing
that does not involve the throat changed beyond the floating-point floor: the barrier reflection R_barrier agrees with
the earlier one to 1.8e-14 and the BH reference records to 1.0e-14 (absolute differences), and the GS, BS and QH
entries keep every state and reason, their numbers differing only as a regeneration on another computer does
(`docs/VALIDATION.md`, section 8).

## 8. Scope: not a universal coefficient

The condition holds only with all of these qualifications:

* a thin shell of perfect fluid: isotropic surface pressure, zero shear modulus, no heat flux, viscosity or charge;
* two Schwarzschild exteriors of the same mass, joined symmetrically at r0 > 2M (Z2-symmetric thin-shell wormhole);
* axial gravitational perturbations, l ≥ 2, with Ψ = h1/R as the master variable;
* the jump [Q] = Q(0+) − Q(0−), with the normal from x < 0 to x > 0.

Other shells give other conditions: an elastic shell (non-zero shear modulus), anisotropic or viscous surface
stresses, rotating or charged shells, unequal masses, and thick shells with a different interior profile (section 3
shows only the thin limit of the fluid that A1 implies). The polar sector involves δσ, δp, the equation of state
and the throat displacement, and is not covered here. Test fields obey different conditions too. For a scalar
field the delta coefficient has the opposite sign, +2(r0 − 2M)/r0² [E7]. `docs/SCALAR_THROAT_NOTE.md` treats that
case as a separate literature note.

## 9. Reproduction

```
pip install -e ".[derivation]"                                   # sympy 1.13.3
python scripts/studies/wh_junction_derivation.py                 # sections 2-4 and 6: 41 checks, exit status 0
python scripts/studies/wh_pole_census.py --workers 8             # pole census, both coefficients (about 25 min)
python scripts/studies/wh_smooth_throat.py --workers 4           # regularised throat (section 3; about 40 min)
python scripts/studies/wh_td_poles.py                            # poles of the time-domain records (needs runs/)
python scripts/studies/wh_junction_impact.py --old-entries-from-git 6bc7590
                                                                 # section 7; 6bc7590 is the last historical commit
python -m pytest tests/test_throat.py -q                         # coefficient, algebra, conventions, seeds
```
