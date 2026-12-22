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

**The published frequencies** (`scripts/studies/wh_published_table.py`, `results/checks/wh-published-table.json`).
YXM's Table 6 lists one axial l = 2 frequency for each of 19 throat radii from a/2M = 1.06 to 10 (r0/M = 2.12 to 20),
obtained with the Prony method from time-domain evolutions (their section 3.2) with their printed coefficient. Newton
iteration from each published value on the even mode condition of the printed coefficient converges for all 19 rows.
For the 17 rows with a/2M ≤ 8 the root lies within 2.7 × 10⁻⁵ to 2.9 × 10⁻³ of the published value, relative to its
modulus (15 of them within 5 × 10⁻⁴). The black-hole row of the same table lies 2.7 × 10⁻⁴ from the known
Schwarzschild frequency, which measures the accuracy of their method where the answer is known. At a/2M = 9 and 10 the
root lies 7.5 % and 22 % from the published value; the cause was not examined. No published value is an odd root: the
odd iteration ends 18 % to 112 % away (6 rows) or does not converge (13 rows). The published frequencies are
therefore even-parity poles of the printed coefficient, found here by another method, which also checks the frozen
exterior solution at these radii. Continued in the coefficient from the printed value to Λ in 40 equal steps (largest
step 0.004), every one of these poles moves by 17 % to 41 % of its modulus: the real part falls by 15 % to 25 %, and
the damping rate by a factor of 2.9 to 4.4.

| a/2M | r0/M | published 2Mω | even pole of the printed coefficient, 2Mω | relative distance | the same pole with Λ, 2Mω | shift | Q, printed → Λ |
|---|---|---|---|---|---|---|---|
| 1.06 | 2.12 | 0.782781 − 0.039926 i | 0.782814 − 0.040002 i | 1.1e-04 | 0.650817 − 0.009024 i | 17.3 % | 9.78 → 36.06 |
| 1.1 | 2.2 | 0.825691 − 0.072068 i | 0.825641 − 0.072057 i | 6.2e-05 | 0.696246 − 0.020300 i | 16.8 % | 5.73 → 17.15 |
| 1.2 | 2.4 | 0.862155 − 0.137343 i | 0.862024 − 0.137338 i | 1.5e-04 | 0.732445 − 0.045884 i | 18.2 % | 3.14 → 7.98 |
| 1.3 | 2.6 | 0.862515 − 0.183560 i | 0.862206 − 0.183626 i | 3.6e-04 | 0.730983 − 0.063580 i | 20.2 % | 2.35 → 5.75 |
| 1.4 | 2.8 | 0.849047 − 0.216146 i | 0.848708 − 0.216136 i | 3.9e-04 | 0.716087 − 0.075054 i | 22.1 % | 1.96 → 4.77 |
| 1.5 | 3 | 0.831069 − 0.238674 i | 0.829097 − 0.238775 i | 2.3e-03 | 0.695584 − 0.082293 i | 23.8 % | 1.74 → 4.23 |
| 1.6 | 3.2 | 0.807071 − 0.254348 i | 0.806731 − 0.254273 i | 4.1e-04 | 0.672853 − 0.086686 i | 25.4 % | 1.59 → 3.88 |
| 1.7 | 3.4 | 0.783574 − 0.264669 i | 0.783301 − 0.264561 i | 3.6e-04 | 0.649546 − 0.089154 i | 26.7 % | 1.48 → 3.64 |
| 1.8 | 3.6 | 0.759802 − 0.271159 i | 0.759721 − 0.271015 i | 2.1e-04 | 0.626513 − 0.090304 i | 27.8 % | 1.40 → 3.47 |
| 1.9 | 3.8 | 0.736425 − 0.274804 i | 0.736502 − 0.274633 i | 2.4e-04 | 0.604197 − 0.090547 i | 28.8 % | 1.34 → 3.34 |
| 2 | 4 | 0.713806 − 0.276322 i | 0.713931 − 0.276144 i | 2.8e-04 | 0.582819 − 0.090161 i | 29.7 % | 1.29 → 3.23 |
| 3 | 6 | 0.535648 − 0.247569 i | 0.535357 − 0.247558 i | 4.9e-04 | 0.422492 − 0.075929 i | 34.8 % | 1.08 → 2.78 |
| 4 | 8 | 0.423559 − 0.208944 i | 0.423513 − 0.208974 i | 1.2e-04 | 0.328312 − 0.062198 i | 37.0 % | 1.01 → 2.64 |
| 5 | 10 | 0.349308 − 0.178177 i | 0.349304 − 0.178241 i | 1.6e-04 | 0.267879 − 0.052134 i | 38.3 % | 0.98 → 2.57 |
| 6 | 12 | 0.296877 − 0.154676 i | 0.296895 − 0.154639 i | 1.2e-04 | 0.226056 − 0.044719 i | 39.1 % | 0.96 → 2.53 |
| 7 | 14 | 0.257297 − 0.136713 i | 0.258028 − 0.136269 i | 2.9e-03 | 0.195459 − 0.039093 i | 39.6 % | 0.95 → 2.50 |
| 8 | 16 | 0.228097 − 0.121663 i | 0.228098 − 0.121670 i | 2.8e-05 | 0.172125 − 0.034698 i | 40.0 % | 0.94 → 2.48 |
| 9 | 18 | 0.200610 − 0.093740 i | 0.204358 − 0.109830 i | 7.5e-02 | 0.153752 − 0.031179 i | 40.3 % | 0.93 → 2.47 |
| 10 | 20 | 0.171488 − 0.062760 i | 0.185076 − 0.100054 i | 2.2e-01 | 0.138915 − 0.028300 i | 40.6 % | 0.92 → 2.45 |

Q = Re ω/(2|Im ω|). The largest numerical spread of a root in this table is 8 × 10⁻¹² (an estimate, not a bound).
The continuation identifies a pole of the corrected model with a published one by continuity. Whether that pole is
the one a time-domain record rings at was tested at the three smallest radii (a/2M = 1.06, 1.1 and 1.2), with the
published method and another estimator: the frozen solver evolved experiment E0 with each coefficient at dx = 0.1 and
0.05 M, and the record in [250, 505] M was decomposed by the matrix-pencil method with the settings of
`wh_td_poles.py`, without using any pole value. With the printed coefficient the least-damped extracted frequency
lies within 5.2 × 10⁻⁸ of the printed even pole (in Mω) and 2.6 × 10⁻⁵ to 6.6 × 10⁻⁵ from the published value in all
six records. With Λ it lies within 6.7 × 10⁻⁸ of the continued pole of the table and 0.068 to 0.079 from the
published value. At these three radii the corrected model therefore rings, at late times, at the frequencies of the
sixth column and not at the published ones. At the other 16 radii no time-domain run and no complete pole search
were made, so the dominant pole of the corrected model there is not established.

**Stage 1's r0 scan** (`scripts/studies/wh_stage1_scan.py`, `results/checks/wh-stage1-scan.json`). Stage 1 scans the
wormhole at r0/M = 2.0005, 2.005, 2.02 and 2.1 (cell 33 of the notebook): time-domain records at up to three grids
and two observers, a loop delay and pole spacings from the frequency domain, and a classification. The scan was run
again with Λ before the notebook was corrected. The script executes the historical notebook's own declarations and
its own scan loop, taken by name from that notebook (read from Git at the tag `wh-junction-yxm-historical` and
checked by its SHA-256), and replaces four source lines for Λ: the coefficient in three functions, and the two even
starting points of the pole continuation, which are roots of the printed coefficient, by the library's. As a control
it first runs with no line replaced: the wormhole rows of the historical stage 1's three scan tables and four pole
tables are reproduced, every number to a relative 1.1 × 10⁻¹³ and every flag and label exactly. The corrected
notebook (2026-12-22) makes the same four changes, drops one clause of the scan's cavity criterion (below), makes
others that the scan does not use (the notice of `baseline/README.md`), and runs the scan itself. Its tables in
`baseline/eco_outputs_final/` agree with this script's corrected run to a relative 7.3 × 10⁻¹⁴ in every number, and
exactly in the four pole tables and in every flag and label of the classification without that clause
(`classification_with_two_barrier_cavity` in the record).

| r0/M | Λ M | late residual peak / BH prompt peak, printed → Λ | loop group delay (M), printed → Λ | recurrence time (M), printed → Λ | pulses separated | spacing stable |
|---|---|---|---|---|---|---|
| 2.0005 | −2.5 × 10⁻⁴ | 0.0965 → 0.0750 | 56.6 → 83.0 | not resolved → 83.2 | no → yes | yes → yes |
| 2.005 | −2.5 × 10⁻³ | 0.0894 → 0.0754 | 37.9 → 64.3 | not resolved → 66.9 | no → yes | no → no |
| 2.02 | −9.8 × 10⁻³ | 0.0799 → 0.0719 | 36.1 → 54.6 | not resolved → not resolved | no → no | no → yes |
| 2.1 | −4.5 × 10⁻² | 0.0515 → 0.0861 | 22.5 → 32.9 | not resolved → not resolved | no → no | no → no |

All records are stable; records at adjacent grids differ by at most 7 × 10⁻⁵ in shape and the two observers by 2 %,
as in stage 1. The point r0/M = 2.005 has one grid and one observer in stage 1's design. The poles of the corrected
run agree with the two lowest poles per parity of the census to 1.6 × 10⁻¹³ at the three radii the census covers.

* **At r0/M = 2.0005 the corrected wormhole has a resolved recurrence, which the historical one did not.** It is
  83.2 M at all three grids and both observers, with separated pulses (trough ratio 0.12; the notebook requires less
  than 0.45; historical 0.62) and a stable spacing (coefficient of variation 0.073; required less than 0.15), and it
  agrees with the loop group delay, 83.03 M, to 0.2 %. The cause is the throat's reflectivity
  |Λ|/|2iω − Λ|: 3 × 10⁻⁴ at Mω = 0.39 with Λ, against 0.54 with the printed coefficient. With Λ the throat is
  nearly transparent near the horizon, the cavity is the region between the two barriers, and a pulse crosses it
  once per recurrence; with the printed coefficient the throat reflected half of the amplitude and the returns
  overlapped. This is close to the configuration of Cardoso, Franzin and Pani, who take Ψ and Ψ′ continuous at
  r0 = 2.001M ("Relation to earlier work").
* **Classification: TRAPPED_RESONANCE at all four radii**, as in the historical scan and as stage 3 finds for the four
  library entries by its own criteria. The cavity criterion is `r0 < 3M and x_peak > 0`: the cavity is the region
  between the two barriers, which exists for either sign of the throat coefficient. The historical notebook also
  required `Lambda > 0`, which is false for Λ at every radius, whatever the response; with that clause all four radii
  are INCONCLUSIVE. This was known before the corrected scan was run, and declared then: the record gives the
  classification by the historical rule and, as a variant, without the clause. The corrected notebook at first kept
  the clause; it was dropped on 2026-12-22, after both results had been seen (the main README, "Rules and methods
  changed after a result was seen"). No other criterion or threshold was changed.
* **The one criterion that fails at r0/M = 2.0005 is the notebook's theory consistency.** Its second clause
  compares the recurrence with the spacing time 2π/Δ(Re ω) of poles of the same parity: 39.1 M for the odd family;
  the even spacing lies outside the packet band and is not used. Poles adjacent in Re ω, of alternating parity, are
  spaced by 59, 71 and 87 M. The recurrence is about twice the same-parity time, as in a cavity that is open at
  its centre, where even and odd poles interlace. The criterion was not changed; whether this point would be a
  clean echo under a criterion built on adjacent poles is not decided here.
* At r0/M = 2.02 and 2.1 neither model has a resolved recurrence.

Stage 1's other wormhole outputs (its waveform bank, transfer and reconstruction checks, and the figures) were
regenerated with the corrected notebook on 2026-12-22, and all 80 of its required checks pass; the notice of
`baseline/README.md` lists what changed. Its fiducial experiment at r0/M = 2.0005 is classified separately, by a rule
whose cavity criterion never had a clause on the sign of the coefficient, and remains TRAPPED_RESONANCE.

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
* **The code applies the condition with this sign.** The stage-1 solver (`evolve_wave` with
  `interface_jump`) imposes Ψ_x(0+) − Ψ_x(0−) = Λ Ψ(0) through the one-sided fourth-order stencil residual
  dp − dm − Λ a[i], where dp is the derivative on the + side. `tests/test_throat.py` (TimeDomainConventionTests)
  runs it on a flat line with Λ = ±0.3 and compares it with the analytic solution of g′ = −(Λ/2)(f + g) for an
  incoming pulse f. The two agree to better than 2e-5, the isolated attractive junction grows at |Λ|/2 = 0.15
  (the fitted rate agrees to three decimals), and the opposite sign convention is excluded. The frequency-domain
  throat algebra (`eco_library.throat`) uses the same r, t and even condition. With either coefficient it
  reproduces the notebook's `wh_pole_residual` bit for bit, and its `wh_seam_transfer`, which keeps the factor
  1/(2iz − Λ), to rounding: the largest relative difference of any of its quantities at the four radii is 2.1e-15
  with Λ and 3.7e-15 with the printed coefficient, for 0.02 ≤ Re z M ≤ 1.5 and Im z M = 0.006 (the rounding of a
  different order of operations; tests/test_throat.py). Before the correction of 2026-12-22 the notebook's
  `wh_seam_transfer` refused Λ < 0; it now takes either sign, as the pole of r and t at z = −iΛ/2 cancels in the
  effective reflection and in both parity channels.

## 7. The historical coefficient and the preserved results

Up to the annotated tag `wh-junction-yxm-historical` (commit 6bc7590) the library and the stage-1 notebook used
Λ_old = +2(r0 − M)/r0², the coefficient printed by YXM. At the library's points it is about +0.5/M: of the opposite
sign to Λ, and 21 to 2000 times larger in magnitude (section 6). Every number that involves a wormhole depends on the
coefficient and was recomputed: after stage 1 with the library (in stage 5 including the gravastar–wormhole
comparisons and the matched point C*), and in stage 1 by running the corrected notebook (2026-12-22; the notice of
`baseline/README.md`). No other number depends on it. The earlier results are kept as a labelled comparison, not
overwritten:

* `results/historical/wh-yxm-printed/`: the earlier catalogue, the four WH entry files and the six study files that
  contain WH numbers, each with its SHA-256 (`results/historical/README.md`);
* the tag `wh-junction-yxm-historical`: the complete earlier repository, including the stage-1 notebook and its
  outputs and stages 3 to 5 as published with the earlier coefficient;
* the earlier stage-3 raw runs, moved unchanged to `signatures/runs/historical-yxm-printed/` (untracked, like every
  raw run);
* the historical prescription in the code (`"yxm-printed"`, section 6), so that the earlier numbers can be recomputed
  with the current code. `tests/test_throat.py` checks that it reproduces the historical notebook's coefficient and
  the notebook's mode condition bit for bit, and its seam transfer to rounding (section 6).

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

## Relation to earlier work

Each paper below was read for this comparison, in the version named. The reductions stated here are checked
symbolically by `scripts/studies/wh_junction_literature.py` (nine named checks, L1 … L9, cited in brackets; stored
in `results/checks/wh-junction-literature.json`). Yang, Xia and Miao are discussed in section 4.

**Pani, Berti, Cardoso, Chen and Norte, arXiv:0909.0287v2 (PRD 80, 124047, 2009).** For the thin-shell gravastar,
with the metric −f dt² + dr²/h + r² dΩ² (their Eq. 2.1), they give the axial junction conditions [[h0]] = 0 and
[[√h h1]] = 0 (Eq. 3.29), state that axial perturbations do not couple to the motion of the shell matter, and relate
h0 and h1 to the Regge–Wheeler function Ψ by Eq. (3.9) (h1 = rΨ/f). √h h1 is the component of the perturbation along
the unit normal of the shell. Read along the normal common to both faces, the two conditions are [h0] = 0 and
[h1] = 0 in the throat-crossing coordinate x of section 1, i.e. steps 1 and 2 of section 2.2. With the (θφ) field
equation (step 3, ω ≠ 0) they give r0 [Ψ′] + [R′] Ψ(0) = 0 [L6]. For their gravastar R′ is continuous, so Ψ and Ψ′
are continuous, as they state below Eq. (3.29). At the wormhole throat R′ changes sign, [R′] = 2 f0, and the same
conditions give Ψ′(0+) − Ψ′(0−) = −(2 f0/r0) Ψ(0), the condition of this document. The junction itself therefore
follows from their conditions applied to this geometry. The library's gravastar uses their Eq. (3.29) with f and h
continuous (`docs/METHOD.md`, GS row).

**Pitre, Schneider and Poisson, arXiv:2604.05980v1 (2026).** They derive the perturbed junction conditions of a thin
shell of perfect fluid, with a Minkowski interior and a Schwarzschild exterior, from the Israel conditions in both
parities. In the odd-parity sector the fluid has no variable of its own: the conservation of the shell's
stress-energy fixes the displacement of the fluid elements in terms of the metric (their Eq. 5.14), which is the
content of δu_φ = 0 in section 2.2 [C5]. Their matching conditions, Eqs. (5.13) and (5.19), written in (t, r)
components, are [[h0]] = 0 and [[√h h1]] = 0, the conditions of Pani et al. Their master-variable form, Eq. (5.21),
[rψ′] = −(1 − F^(−1/2)) ψ_out and [ψ] = (1 − F^(−1/2)) ψ_out with F = 1 − 2M/R, is what steps 1 to 3 of section 2.2
give for that geometry: Ψ/√h and d(rΨ)/dr continuous [L8]. This is an independent derivation of the two conditions
for a perfect-fluid shell. It does not treat a wormhole, where the same two conditions give the jump of this document
because R′ changes sign.

**Cardoso, Franzin and Pani, arXiv:1602.07309v4 (PRL 116, 171101, 2016).** Their wormhole is the same construction:
two Schwarzschild exteriors of mass M joined at r0 > 2M, with the shell density and pressure of their Eq. (1), which
equal those of section 2.1 [L1]. After their Eq. (3) they note that the junction conditions depend on the matter on
the shell (citing Pani et al.) and assume, for simplicity, that the master function and its tortoise derivative are
continuous at the throat, adding that the assumption does not change their qualitative results. Their quasinormal
modes (their section IV) then obey ψ′(0) = 0 or ψ(0) = 0. Their master equation carries the Zerilli potential: polar
perturbations, sourced by a radially infalling particle, a sector this document does not treat (section 8). For
axial perturbations of a perfect-fluid shell the continuity they assume is the limit r0 → 2M of this condition:
Λ M = −2(r0/M − 2)/(r0/M)² tends to 0 linearly in r0 − 2M, and is −4.995 × 10⁻⁴ at their r0 = 2.001 M [L7]. At the
library's points Λ M runs from −2.5 × 10⁻⁴ to −2.4 × 10⁻² (section 6); how far the poles of Λ lie from those of
Λ = 0 at these points was not computed.

**Chen, Tian and Zhang, arXiv:2611.07341v1 (2026; listed as to appear in PRD).** They compute static tidal Love
numbers of thin-shell wormholes and gravastars with perturbed junction conditions that they take from Cardoso and
Duque (their Ref. [49]; arXiv:1912.07616v2, whose Eqs. 62, 68 and 69 are their B3, the first of B6, and B7). The
shell is a perfect fluid whose four-velocity has only a time component (their Eq. 7), with the wormhole's σ and p of
their Eq. (23), equal to those of section 2.1 [L1].
Their axial conditions are [[h0]] = 0 (Eqs. 28 and B3), [[h1/√g]] = 0 (Eq. B6; h1 = 0 for static perturbations) and
Eq. (29), which is Eq. (B7) with their footnote 2 (the jump of a wormhole read as a sum of the two faces). **In the
static limit their axial condition does not agree with this one** (checked, [L2–L5]):
* Their Eq. (B7) is identically the (tφ) Israel condition with the shell fluid at rest in the static coordinates,
  δu^φ = 0, for which δS_tφ = −σ h0 S_l [L2, L3]. It gives h0′_out + h0′_in = 4M h0/(r0 (r0 − 2M)), with r-derivatives
  taken on each face.
* The limit ω → 0 of this document's condition (section 2.2, step 4, [C4]) is the same Israel condition with
  δu_φ = 0, which the dynamical conditions force for r0 ≠ 3M [C5], so that δS_tφ = p h0 S_l. It gives
  h0′_out + h0′_in = 4 h0/r0, i.e. [∂_x h0] = 4 f0 h0/r0 [L4].
* The two differ by 4(r0 − 3M) h0/(r0 (r0 − 2M)) and agree only at r0 = 3M, where σ + p = 0 [L5]. The difference is
  the shell's velocity perturbation, not the Israel conditions: at ω = 0 the (xφ) field equation no longer forces
  δu_φ = 0, and a static calculation has to choose it.
At ω = 0 the master variable Ψ = h1/R vanishes, so the comparison is made on h0.

Cardoso and Duque perturb the velocity of the shell fluid in its time component only, fixed by the normalisation and
stationarity (their Eq. 66), so their Eq. (69) describes a strictly static fluid. The two choices are the two fluid
states known from the magnetic tidal Love numbers of stars. Pani, Gualtieri, Abdelsalhin and Jiménez Forteza
(arXiv:1810.01094v2) show that the zero-frequency limit of the Regge–Wheeler equation forces the irrotational state,
in which the axial velocity obeys their Eq. (12), i.e. δu_φ = 0, and that the strictly static state, U = 0, i.e.
δu^φ = 0, is an isolated point of the solution space [L9]. The distinction is due to Landry and Poisson
(arXiv:1504.06606v1), whose Eq. (5.5), δT_tA = [(λ − 1)μ + λp] h_t X_A with λ = 0 for strict hydrostatic equilibrium
and λ = 1 for the irrotational state, contains the two stress perturbations of [L2], −σ h0 and +p h0. The difference
found above is therefore the known difference between the static and the irrotational tidal response, not a
disagreement about the junction: for ω ≠ 0 the conservation law leaves no choice [C5], and the condition of this
document follows. This library computes no static response.

Chen, Tian and Zhang also report that the simplified conditions [[h0]] = 0, [[dh0/dr*]] = 0 (their Eq. 24, used in
their Ref. [48]) are incorrect for wormholes; this library does not use them.

**Literature search (2026-12-19).** We searched for published poles of axial perturbations of this wormhole with the
perfect-fluid junction, and for earlier statements of the condition Ψ′(0+) − Ψ′(0−) = −2(r0 − 2M)/r0² Ψ(0): general
web searches for the thin-shell Schwarzschild wormhole with axial gravitational quasinormal modes, the perturbed
Israel junction, a perfect-fluid shell, a delta-function potential at the throat and the coefficient of Yang, Xia and
Miao, followed by the three papers above and the reference list of Chen, Tian and Zhang. A second search the same
day, for junction conditions of axial perturbations at perfect-fluid shells, found Pitre, Schneider and Poisson
(above) and Laeuger, Weller, Li and Chen (arXiv:2506.00367v3), who apply Eq. (3.29) of Pani et al. to a shell around a
black hole (their Eq. 20). Their Eq. (21a) follows from it as in [L8]; the last term of their Eq. (21b) was not
obtained here, and the difference was not resolved. We found no published poles for this junction and no paper that
states this jump of Ψ′ for the wormhole; the papers above are the closest. A
search is not proof of absence: the queries were few, used one general search engine, and did not cover journal
full texts, INSPIRE or ADS systematically. Nothing in this library is claimed as new beyond that.

## 9. Reproduction

```
pip install -e ".[derivation]"                                   # sympy 1.13.3
python scripts/studies/wh_junction_derivation.py                 # sections 2-4 and 6: 41 checks, exit status 0
python scripts/studies/wh_pole_census.py --workers 8             # pole census, both coefficients (about 25 min)
python scripts/studies/wh_smooth_throat.py --workers 4           # regularised throat (section 3; about 40 min)
python scripts/studies/wh_td_poles.py                            # poles of the time-domain records (needs runs/)
python scripts/studies/wh_junction_literature.py                 # relation to earlier work: 9 checks, seconds
python scripts/studies/wh_published_table.py --workers 7         # the published table (section 5; about 4 min)
python scripts/studies/wh_stage1_scan.py                         # stage 1's r0 scan, both coefficients (about 8 min;
                                                                 # needs pandas, as the notebook does, and Git: it
                                                                 # reads the historical notebook from commit 6bc7590)
python scripts/studies/wh_junction_impact.py --old-entries-from-git 6bc7590
                                                                 # section 7; 6bc7590 is the last historical commit
python -m pytest tests/test_throat.py -q                         # coefficient, algebra, conventions, seeds
```
