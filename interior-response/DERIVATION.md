# Theory

Units G = c = M = 1, time dependence exp(-i w u), t = d²/du² = -w². Psi is the Regge-Wheeler (axial) or Zerilli-Moncrief (polar) function, x the tortoise coordinate, R the radius of the object,
C = 1/R its compactness, n = (l-1)(l+2)/2. U ~ r^(l+1) and D ~ r^-l are the static solutions outside, normalized by U'D - UD' = 2l+1. The static field of an object is Y = U + B D; for l = 2 and polar
waves B = 12 k₂ R⁵ with the usual Love number (18 times the dimensionless tidal deformability). A dash means d/dx unless stated otherwise. Statements are marked **[proved]**, **[first order]** (exact in a stated limit), or **[numerical]**.

## 1. The interior is one function

For each multipole and parity the outside sees the interior only through

    λ(t) = Psi'/Psi at the surface.

A body of small mass that stays outside excites the waves Psi_∞ at infinity and Psi_H at the horizon of a hole. The object changes the wave at infinity by

    R(w) = b(w) Psi_H(w),     b = -(inn' - λ inn)/(out' - λ out),                                               (1)

with the solutions of the hole at the surface (close-encounter/DERIVATION.md). Two objects with one λ on the band of an encounter are indistinguishable in it, whatever they are made of. Equation (1) can be
used at any radius between the surface and the body, because Psi'' = (V + t) Psi carries λ outwards; the radius is not a separate datum. For two responses the algebra of (1) gives without approximation

    b₂ - b₁ = - W (λ₂ - λ₁) / [(out' - λ₁ out)(out' - λ₂ out)],     W = inn' out - inn out'.                     (2)

## 2. The response of a star is a sum over oscillators with positive strengths  [proved, using two published theorems]

**Statement.** Let the star be a static perfect-fluid solution of Einstein's equations with ρ ≥ 0, p ≥ 0. For polar and for axial waves

    Im λ / Im t ≥ 0   for all complex t.                                                                       (3)

If λ is meromorphic (barotropic matter), all its poles t_n = -w_n² are real and simple, the strengths g_n in λ ≈ -g_n/(t - t_n) are positive, and

    λ(t) = λ(0) + Σ g_n t/(w_n² (w_n² + t)),     Σ g_n/w_n⁴ = dλ/dt(0) = N/Y(R)² < ∞,                          (4)

without a linear term. N is the norm of the static field inside, the second static number of close-encounter/. w_n are the frequencies at which the star oscillates with Psi = 0 at its surface.

*Axial waves.* Psi'' = (V + t) Psi holds in the star as well (matter does not move), so Im(conj(Psi) Psi') = Im t ∫|Psi|² dx.

*Polar waves.* The matter moves and there is no single wave equation.

1. The symplectic product W(X₁, X₂) of two linear perturbations is conserved. In vacuum the perturbations of one multipole reduce to the canonical pair Psi, dPsi/du [Moncrief 1974]: between two radii W
   equals c_l ∫(Psi₁ Psi₂,u - Psi₂ Psi₁,u) dx plus boundary terms, c_l > 0. Counting the boundary term at the surface with the interior defines a product Ŵ of the interior whose flux through the surface is
   exactly c_l (Psi₁ Psi₂' - Psi₂ Psi₁').
2. Take data X odd under time reversal. Their kinetic energy K = W(X, dX/du) splits in the same way, K = K̂ + c_l ∫_R^∞ (dPsi/du)² dx, and K̂ depends only on the data inside and at the surface.
3. K ≥ 0 for arbitrary odd perturbations of a static star [Prabhu, Schiffrin and Wald 2016, theorem 1; it needs ρ ≥ 0, p ≥ 0]. Odd vacuum data modulo gauge are one free function dPsi/du(r). Continue the data
   of the interior by a function that falls smoothly to zero within a thin layer: the second term becomes as small as one likes. Hence K̂ ≥ 0.
4. For a solution exp(-i w u) that is regular at the centre, apply the conservation of Ŵ to the solution and its complex conjugate. With the even part expressed by the odd one, X_even = (i/w) dX_odd/du, this gives

       c_l Im(conj(Psi) Psi') = K̂ Im t/|w|²,

   which is (3). A function that is meromorphic and maps the upper half plane into itself has real simple poles, positive strengths and the expansion (4) up to a term m t, m ≥ 0. For t → +∞ the
   field decays inwards from the surface within a distance t^(-1/2), λ ~ √t, so m = 0. ∎

Remarks. (a) Theorem 1 of the 2016 paper needs no assumption on stability; stability enters through the position of the levels. The object is stable if and only if all w_n² > 0 and λ(0) > D'/D at the surface,
which means that the static field Y does not change sign outside. (b) Stratified matter has g modes, whose levels accumulate at t = 0; (3) still holds, (4) with this accumulation point. (c) For a density jump inside or at
the surface we have not repeated the regularity discussion of the 2016 paper; numerically these stars have positive strengths as well. (d) The levels are not the quasinormal modes. The modes follow from
λ(-w²) = out'/out.

A gravastar with a thin shell, a reflecting sphere and every other body made of positive masses and springs satisfy (3) too. An absorbing body satisfies only Im λ ≤ 0 for real w > 0.

## 3. Space-time levels and matter levels

λ has two kinds of levels. Those of the *matter* (f, p₁, ...) have w² ~ M/R³. Those of *space-time* are the levels of a cavity, w R ≈ 4 to 5 for small C; they exist without any motion of matter and are the only ones
in axial waves. Let λ_rest be the polar response with the terms of the matter levels removed. If nothing gravitates, matter does not react and both parities have the same flat interior. So

    λ_polar(t) = λ_axial(t) - Σ_matter g_n/(w_n² + t) + O(C/R).                                                  (5)

**The correction in first order  [first order].** Consider M/R³ ≪ |t| ≪ 1/R². The matter is free: pressure and self-gravity are negligible against inertia; and waves are long. λ_rest is the part of λ that does not depend on t
in this range; the matter levels appear as -Σg_n/t. Below, a dash is d/dr, m(r) the mass inside r, m' = 4πr²ρ, and

    s = <x^(2l-2)>,     q = <x^(2l)>,     x = r/R, means weighted with the mass.

*Equations.* In the variables H1, K, W, V of Detweiler and Lindblom (1985), to first order in ρ and with their X (change of the pressure) dropped,

    r K'  = H0 + l(l+1)/2 H1 - (l+1 - m/r) K - 8πρ W,
    r H1' = (1 + 2m/r)(H0 + K) - (l+1 + 2m/r - 4πr²ρ) H1 - 16πρ V,
    (n + 3m/r) H0 = (n + t r² + m/r) K - (l(l+1)m/(2r) + t r²) H1,
    t V = H0/2,     W = - r V' - l V + r² H1.

*Order ρ⁰.* K = 1 + κ t r², H1 = 2/(l+1) + β t r², H0 = 1 + (κ+υ) t r² with υ = 2/((l+1)(l+2)), κ = υ(l²+3l+6)/(4(2l+3)), β = (2κ+υ)/(l+3), κ+υ = (l+9)/(2(l+1)(2l+3)).

*Order ρ¹/t.* V = 1/(2t), W = -l/(2t) are sources of fields K₋/t, H₋/t. With J(r) = ∫₀^r m' r^(2l-2) dr the regular solution is K₋ = l r^(-2l-1) J, H₋ = -2 r^(-2l-1) J.

*Order ρ¹t⁰.* Let K₁, H₁ be the fields of this order and y = (l+1)/2 H₁ - K₁. The terms of V and W of order t⁰ and the product of t r² with K₋/t, H₋/t enter as sources. K₁ drops out of the equation for y,

    (r^(2l+1) y)' = 2(l-1) m r^(2l-1) + m' r^(2l)/2 + r J,     hence     y(R) = C [(l-1)(1-q)/l + s/2].

*Surface.* The Zerilli relations are r^l K = a Psi + Psi_x and r^l f H1 = h Psi + Psi_x with f = 1-2C, aR = n+1 - 3C/n, hR = 1 - 3C - 3C/n in this order. So λR = (n+3C) K/(K - f H1) - aR. K₁ alone changes only the normalization of
the solution and drops out again. The product of the orders 1/t and t adds J R^(1-2l) (2l-1)/((l-1)(2l+3)) = C s (2l-1)/((l-1)(2l+3)) to the relative change of K/(K - f H1). Collecting everything, the limit of (λ_rest R - l - 1)/C for C → 0 is

    polar:   3(l+1)/(l-1) + 6/((l-1)(l+2)) - 2(l+1)(l+2)/(l-1) + (l+1)(l+2)(1-q)/l + (l+1)(l+2)(2l+1)/((l-1)(2l+3)) s,
    axial:   - (l+1) - (l+4)(1-q)/l + q,

the second from Psi'' = (V + t) Psi with V = e^ν[l(l+1)/r² - 6m/r³ + 4π(ρ-p)]. The difference is

    Δ_l = - 12/((l-1) l (l+2)) + (l+1)(l+2)(2l+1)/((l-1)(2l+3)) s - (l+2)(l+3)/l q,                             (6)
    Δ_2 = - 3/2 + (60/7) s - 10 q.

The term of order 1/t gives the sum of the strengths, Σ g_n R³/C → (l+1)(l+2)(2l+1)/(l-1) s; for l = 2 the moment of inertia measures the total strength.

Equation (6) agrees with the star code for six density profiles with l = 2 and for l = 3 and 4 (`results/weak.json`). The first term is the difference between the two parities in vacuum. For matter whose density does not
increase outwards the star is a mixture of uniform balls of radius aR, s = 3<a²>/5, q = 3<a⁴>/7, and <a²>² ≤ <a⁴> ≤ <a²> gives

    - 3/2 < Δ_2 ≤ 3/70.                                                                                         (7)

The upper end is a maximum, reached for <a²> = 3/5 without spread. Δ_2 = -9/14 for uniform density, -0.32 and -0.19 for polytropes n = 1/2 and 1: the correction is small, and insensitive to the profile near the maximum.
At the compactness of neutron stars the terms of second order have the other sign and reduce it further [numerical].

In compact stars a level of matter can fall next to one of space-time and take over part of its strength (H4 0.25: levels at 0.6786 and 0.6787 next to the axial level 0.6739; SLy 0.30: 0.6306 and 0.6324 next to 0.6265). Such a
pair stays in λ_rest as a whole (`space` in `stars.py`).

## 4. The mode follows from M/R, B and the frequency

Keep one matter level, λ = ρ(t) - g/(w₁² + t), ρ being the rest. A mode z = w - iγ obeys λ(-z²) = L(z), L = out'/out at R. With d₀ = ρ(0) - λ(0) and d = ρ(-z²) - L(z)

    z²/w₁² = 1 - d₀/d.                                                                                          (8)

*Damping from the static response and the frequency.* w₁ is real. So the phase of the right side must be that of z²: for given B (that is d₀) and given Re z this fixes γ, w₁ and g. The outside supplies L, equation (5) supplies ρ. For small γ

    1/γ = 2 |out|² [ d (d - d₀)/(d₀ w²) + ∂_t(ρ - Re L) ]  at real w,     Im L = w/|out|².

*Newtonian limit.* d₀R = 5b/(1+b), dR = 5, out = 3/(wR)², b = B/R⁵ give γ = B w⁶/90 = λ_T w⁶/5 (l = 2, λ_T = 2k₂R⁵/3), the quadrupole formula for a mode that carries the whole static response.

*Closed formula.* Far from the object, r ≫ 1, waves of low frequency obey the Coulomb equation with parameter η = -2w: outgoing waves are G_l + iF_l, with F_l → C_l (wr)^(l+1) and G_l → (wr)^(-l)/[(2l+1) C_l]
in the region 1 ≪ r ≪ 1/w, where they join the static solutions U and D. Outgoing waves therefore belong to the response -i/[(2l+1) C_l² w^(2l+1)], and a star whose static response comes from one level has
B w₁²/(w₁² + t). Together, with C_l² = 4^l e^(2πw) |Γ(l+1-2iw)|²/(2l+1)!²,

    γ = B w^(2l+2)/[2 (2l-1)!! (2l+1)!!] · e^(2πw) |Γ(l+1-2iw)|²/l!²,                                            (8a)

for l = 2: γ = (B w⁶/90) (1 + 4w²)(1 + w²) 4πw/(1 - e^(-4πw)), with w = M Re ω. The last factor is the power that the field of the mass adds to a wave on its way out, the tail factor known from waveforms of
binaries (Damour, Iyer and Nagar, arXiv 0811.2069). (8a) has no free number. It leaves out terms of relative order M/R and w² ln w; (8) contains both.

*What radiates.* The terms of order M/R can be kept. For w → 0 the outgoing wave at the surface is D + iεU with ε = (2l+1) C_l² w^(2l+1) and the exact static solutions. Let B_still be the static response that belongs to
ρ(0), that is of a star whose matter does not move: ρ(0) = (U' + B_still D')/(U + B_still D). Then Im L = (2l+1) ε/D², d₀/d = (B - B_still) D/(U + BD), d - d₀ = (2l+1)/(D (U + BD)), and (8) becomes

    γ = (ε w/2) (B - B_still):                                                                                   (8b)

in (8a) B is replaced by B - B_still. B_still is negative, for realistic matter -0.03 B at M/R = 0.12 and -0.2 B at 0.30. So the f mode carries a little more than the whole static response and radiates in proportion to the part that is
due to moving matter. (8b) removes most of the dependence on the matter: the ratio to the true rate varies among seven models of nuclear matter by 1.3 instead of 3.6 per cent at M/R = 0.25. Its mean (1.02 at 0.15, 0.99 at 0.20, 0.92 at
0.25) still falls with compactness because of the terms of order w² ln w and w².

(8b) is exact for w → 0 at fixed M/R. The first correction is a logarithm, γ/(8b) - 1 → 2β_l w² ln(1/w) + O(w²) with

    β_l = 2 [15 l²(l+1)² + 13 l(l+1) + 24]/[(2l+1) l(l+1) (4l(l+1) - 3)],     β₂ = 214/105,   β₃ = 26/21.

The reason lies outside the star. In the field of a mass a slow wave passes the barrier with the power ν = l - β_l w² + ... instead of l, ν being the renormalized angular momentum of Mano, Suzuki and Takasugi, so that the damping goes
like w^(2ν+2). This is the running of the multipoles found for binaries by Goldberger and Ross (arXiv 0912.4254, l = 2) and for all l and every object by Ivanov, Li, Parra-Martinez and Zhou (arXiv 2504.07862). For one level at R = 4
equation (8) gives 4.10 instead of 4.08 between w = 0.01 and 0.005 (l = 2), and 2.57 instead of 2.48 between 0.04 and 0.02 (l = 3) **[numerical]**.

*Relation to a fit at the resonance.* Saketh, Ghosh and Andersson (arXiv 2606.14405, their equation 72) obtain γ = (2/15) A w (wR)⁵ (1 + 2πw) with the strength A of k₂(w) fitted next to the resonance. That is (8a) with the first
order of the tail factor and A in the place of k₂. For their three stars A is 10 to 35 per cent larger than the static k₂, since it takes up whatever the formula leaves out. (8) works with the static response; that is what
turns the relation into a prediction.

*Which ρ.* If only M/R and B of a star are known, ρ is taken from the polytrope that has the same M/R and the same B. B fixes its index, so this adds no number.

*Error.* If ρ is wrong by a constant δ, then in first order

    δγ/γ = δ (1/d₀ - 1/d) ≈ δ R/(5b).                                                                           (9)

*Frequency from static numbers.* The static value and the slope of λ determine the level as well,

    w₁² = [ρ(0) - λ(0)]/[λ'(0) - ρ'(0)]     (here a dash is d/dt).                                                (10)

With several matter levels the right side is the mean of w_n² with weights g_n/w_n⁴, so it is an upper bound for the lowest one; by positivity it lies below Σg_n/Σ(g_n/w_n²). Static perturbations alone, k₂ and the
norm of the static field, then give the frequency and the damping of the f mode. In Newtonian gravity the second bound becomes w² ≤ 12 M<r²>/B = I/λ_T for the mode, with equality for incompressible matter.

## 5. The energy in a line

A body without absorption has |b + a_out| = |a_in|. Across a narrow resonance b + a_out runs once round this circle, b ≈ 2 a_in γ/(w - w_r + iγ) up to a phase, and the energy in the line is

    ∫ w² |R|² dw = 4π γ |a_in(w_r)|² w_r² Σ_m |Psi_H,m(w_r)|².                                                  (11)

The orbit enters through the wave of the hole at one frequency, the object through w_r and γ alone. This is the encounter form of the rule that a mode absorbs as strongly as it radiates. With section 4: the static
response decides how much energy the mode takes up. Two narrow lines of one frequency that differ in width differ by |δγ|/(√2 γ) in the energy norm. If a model leaves out other lines, the squares add:

    error² ≈ (δγ/γ)²/2 + Σ_(lines left out) E_k/E.                                                               (12)

In a star the lines left out are those of the p modes. In a fluid that is hardly compressed in the mode the f mode takes up nearly the whole static response; the first p mode carries a share between 1e-3 for soft matter
and 1e-6 for very compact stars and lies at 2.5 to 3.6 times the frequency **[numerical]**. Its line is only 6 to 720 times narrower than that of the f mode, since a coupling of given size radiates in proportion to the sixth power of the frequency. Slow encounters do not reach it, since |Psi_H|² falls exponentially with w; fast ones do. On a
frequency grid the line has to be looked for: if no node hits it, its energy is missing without any sign of an error (`Body.lines` in `ladder.py`).

## 6. How many numbers

Let K levels lie in the band and the next one at Ω. What remains, r(t) = λ - (K levels), has by (4) the form r(0) + n t ∫ dμ(x) x/(x + t) with a probability measure μ on x ≥ Ω². Therefore, for real w < Ω, **[proved]**

    n w² ≤ r(0) - r(-w²) ≤ n w² Ω²/(Ω² - w²),                                                                   (13)

and both ends are reached. For complex t the quotient (r(t) - r(0))/(n t) lies in the convex hull of the arc x/(x+t), Ω² ≤ x ≤ ∞. So a response is known on the band up to the relative error w²/(Ω² - w²)
of a small term once its levels in the band (two numbers each) and two static numbers are known. Each further static number gains a factor of about (w/Ω)². The equivalent sphere of close-encounter/ is the case
K = 0 with n taken from the sphere: it works if there is no level in the band *and* the norm of the object is close to that of the sphere.

**No finite set of numbers is enough without the gap [proved].** Add a level -g_a/(w_a² + t) and change the constants of the others by O(g_a) so that B, N and finitely many complex mode frequencies stay as they were (implicit
function theorem). The new response is again of the form (4), hence conservative and stable, and near w = w_a it takes any real value however small g_a is. The change of the wave is one more line; its width is
γ_a = g_a Im L/(2 w_a |λ - L|²) and its energy is (11), both proportional to g_a. Up to a time T after the encounter it has radiated the fraction 1 - exp(-2γ_a T). Weakly coupled oscillations of the interior can thus never be
excluded by finitely many numbers, but they only show up as faint lines that last long. The interface mode of a star with a phase transition is of this kind (`transition.py`).

## 7. Models that know one level: why they work and where they fail

The gravastar with a thin shell has λ = 1/[1/(λ_dS + A_in) + 1/(μ(t + Ω_s²))] - A_out: one oscillator between the axial response λ_dS of its interior and the outside. If λ_dS were linear in t, a model with one level that matches B, N and
the complex mode would be exact. The success of such models for gravastars therefore only says that λ_dS is nearly linear on the band, i.e. that its cavity levels are far away. The error can be foreseen: a model with B and
the mode but without the slope of the rest misses n t with n R ≈ 0.2 R², known from the axial response. The difference (2) between the models with and without this slope is the error (`limits.py forecast`).

## 8. The loaded wall has a growing mode; stable replacements

In close-encounter/ the second static number was put into a wall at the radius r_B where Y = 0: Psi = k w² Psi' there, that is λ = -1/(k t). For k > 0 this is a level at zero frequency. In the exterior it becomes a
growing mode, 1 + k s² L(s) = 0 with L ≈ -s, s ≈ k^(-1/3). The reason is section 2(a): Y must not vanish at or outside the surface of a stable body, so a body cannot *end* at r_B. The formula was an expansion in w; its growing
mode lies at |s| ≈ 1 to 2, outside the range of the expansion, just as for the Abraham-Lorentz equation.

A stable body with the same two static numbers ends at any r_s between r_B and the edge R,

    λ(t) = κ + m t,     κ = Y'/Y(r_s),     m = [N - ∫_(r_s)^R Y² dx]/Y(r_s)² ≥ 0.                                 (14)

κ > D'/D holds for every r_s > r_B, and a function κ + m t with m ≥ 0 satisfies (3): no growing mode, no energy from nowhere, exact for time-dependent waves. In terms of the wall it replaces k t by k t/(1 + k t/d), d = x_s - x_B,
to the order at which both are defined.

*The place.* r_s is fixed by a third static number, the second derivative λ₂ = (1/2) d²λ/dt²(0), which is negative for every body without absorption: λ₂ = -Σ g_n/w_n⁶. Carry (14) outwards to the edge R. For r_s = R its λ₂ is
zero. For r_s → r_B it goes to -∞: there the wall's 1/(d - k t) has the second-order term k²/d³, which (14) lacks. In between λ₂ is continuous, so some r_s gives the value of the body. Hence for every body without absorption whose
outer static field, continued inwards, vanishes at some r_B < R, and whose norm exceeds that of the sphere (k > 0), there is a stable surface with the same three static numbers. Its error is of the order t³. It has no
memory of the levels themselves. Gravastar (0.30, 1.5), for instance, keeps a narrow mode of its shell at 0.8706 - 0.0156i, next to its first level at 0.866; the surface does not have it, which does not matter as long as the source
contains no such frequencies (`in_time.py surface`) **[numerical]**.

## 9. Encounters close to capture

If the periastron approaches the unstable circular orbit r_c(v), the body circles there ever longer, at the frequencies mΩ_c, Ω_c = r_c^(-3/2). Let P be the energy that the hole's wave gains per unit time of circling and
T = E/P the effective duration. For a long time the ratio of the norms tends to its value for the circular orbit,

    ratio_c² = Σ_m (mΩ_c)² |b(mΩ_c) Z_H,m|² / Σ_m (mΩ_c)² |Z_∞,m|²                                              (15)

(Z: amplitudes of the hole's waves on the circular orbit). For a parabolic encounter 2Ω_c = 0.25; between v = 0 and 1 it runs from 0.25 to 0.385. A resonance w_r - iγ of the object, driven at 2Ω_c for the time T, answers with

    ratio² = ratio_c² [1 - Re((1 - exp(-κT))/κ²) |κ|²/(γT)],     κ = γ - i(2Ω_c - w_r).                            (16)

(The spectrum of a wave train of length T is the transform of the triangle T - |u|, that of the resonance the transform of exp(-γ|u| - i w_r u)/2γ.) Two consequences. Off resonance the ratio oscillates with the period
2π/|2Ω_c - w_r| in T: the forced wave beats with the free ringing that the start of the circling left behind. It falls to the small value ratio_c in the end, because the wave of the hole keeps growing and the object does not
answer. On resonance the ratio grows as √(γT/2) at first and saturates for γT ≫ 1; the number of turns needed is Ω_c/(2πγ), so the distance from capture has to be exponentially small. This is possible only for objects inside
r_c, 3 < r_c ≤ 4. Fluid stars up to M/R = 0.25 are larger, and the f mode of more compact ones (w ≤ 0.172 up to M/R = 0.35 **[numerical]**) lies below the lowest driving frequency 0.25.

## 10. Absorption of a partly reflecting surface

A surface at depth x_s behind the barrier that reflects the fraction ϱ of the amplitude absorbs, compared with a horizon under the same incoming wave,

    (1 - ϱ²)/|1 - ϱ e^(iφ)|²,     φ = 2w|x_s| + phase of the reflection from inside the barrier.                    (17)

Three limits are in use. For w|x_s| → 0 the barrier reflects with -1 and the factor is (1-ϱ)/(1+ϱ). For a pulse shorter than the time 2|x_s| the first pass alone counts, 1 - ϱ². Averaged over one spacing of the resonances the factor
is 1 (Poisson kernel) as long as little leaves through the barrier in one round trip: a weakly absorbing surface then takes up as much as a horizon, in narrow lines. Which of the three applies depends on the order in which low frequency, long
time and large depth are taken.

## 11. One string for the static fields of all multipoles  [proved]

Let -g_tt = e^(2Φ), z = (1-2m/r)^(1/2) and X = (m/r + 4πr²p)/z, which is r times the gravitational acceleration that a body at rest feels. The variable is s with ds = dr/(rz), proper length over r; in sections 11 to 13 a dash means d/ds.

For l = 1 the static field equation of a fluid star has an exact solution, H_1 = (X/r) e^(-Φ): the star displaced as a whole, by ξ^r = z e^(-Φ). With H = f H_1 the equation for every l becomes

    (W f')' = (l-1)(l+2) W f,     W = X² e^(-Φ)/r.                                                              (18)

This is the equation of a string with the tension W and the mass W per unit of s. All multipoles have the same string; l only sets the negative square of the frequency. f is the displacement of the surfaces of constant pressure, in units of that of H_1. In weak gravity W = m²/r³,
and (18) is Clairaut's equation for the flattening f/r of these surfaces.

The density gradient has dropped out. So u_l = f'/f is continuous even where the density jumps; it starts with l-1 in the centre, stays positive and fixes B_l: outside, in units of the mass, r H_r/H = u/z - 2(r-1)/(r-2). The decaying field alone has u < 0, so for u_l > 0 the relation is monotonic: the larger B_l, the smaller u_l.

With δ = 4πr²(ρ̄-ρ), where ρ̄ = 3m/(4πr³) is the mean density inside r, the equations of the star are

    z' = -(1-z²) + δ,   X' = 2zX - X² - δ,   (ln r)' = z,   Φ' = X,   (ln W)' = 3(z-X) - 2δ/X,                  (19)

and N = z-X, Y = z+X obey N' = N² - 1 + 2δ, Y' = Y² - 1 - 2X². The density at the centre is finite; there z = N = Y = 1.

*The uniform star.* δ = 0 gives N = -tanh(s-s_1), W = cosh(s-s_1)^(-3), and u depends on N alone:

    u_l = l + ½ - (3/2) N - [15(1-N²)/(8l+12)] F(-½, 7/2; l+5/2; (1-N)/2) / F(-3/2, 5/2; l+3/2; (1-N)/2)

with the hypergeometric function F, which is elementary here. At the surface N = (1-3c)/(1-2c)^(1/2), c = M/R. So the static responses of uniform stars are known in closed form at every compactness.

N = -1 solves N' = N² - 1. So N > -1 in every star with δ ≥ 0, and at the surface this says c < 4/9: Buchdahl's theorem.

(18), (19) and H_1 follow by computer algebra from the static field equation for H (Hinderer 2008, for any l) and the equations of the star (`order.py algebra`).

## 12. The order of the effective radii  [proved]

*Statement.* Let R_l be the radius of the uniform star that has the mass of the body and its static response B_l; in weak gravity k_l R^(2l+1) = 3 R_l^(2l+1)/(4(l-1)). For every star of perfect fluid with p ≥ 0 whose density is nowhere negative and nowhere above the mean density inside

    9M/4 < R_2 ≤ R_3 ≤ R_4 ≤ ... ≤ R,                                                                           (20)

with equality only for the uniform star. The condition holds if the density does not rise outwards, and a fluid in which it rises overturns.

*Two identities.* Let W, f, u belong to the star and W₀, h, v to a uniform star of the same mass. s = 0 is a sphere outside both, and W = W₀ there. With σ = (ln W/W₀)' (18) gives, for the same l,

    [(u-v) f h W₀]' = -σ f' h W₀,     [(Wu - W₀v) f h]' = (W-W₀) [f'h' + (l-1)(l+2) f h].                       (21)

*The weights.* At every s both u_l and t_l = (l-1)(l+2)/u_l rise with l, because u' = (l-1)(l+2) - u² - (ln W)'u, t' = (l-1)(l+2) - t² + (ln W)'t, and they start with l-1 and l+2. So for k > l the weight f'hW₀ of k divided by that of l rises outwards.

*The star next to a uniform star of radius R₀ ≤ R,* both at the same s.
(a) Outside R₀ the uniform star is vacuum. There (19) with p, ρ ≥ 0 gives, going inwards, z ≥ z₀ and X ≤ X₀, hence N ≥ N₀, and Y ≤ Y₀ from the equation of Y.
(b) Inside R₀, (N-N₀)' ≥ (N+N₀)(N-N₀). So N - N₀ changes its sign at most once, from minus to plus outwards.
(c) Going inwards, let s_X be the point where X first exceeds X₀; by (a) it lies inside R₀. If there is none, what follows for the outside holds down to the centre. Outside it X ≤ X₀, so Y ≤ Y₀ and ln(W/W₀) = 2 ln(X/X₀) + ∫(Y-Y₀)ds, taken from s to 0, is not positive. At s_X itself N - N₀ = Y - Y₀ ≤ 0. By (b) N ≤ N₀ everywhere further in, and there σ = 3(N-N₀) - 2δ/X ≤ 0.

*Proof of the order.* Take R₀ = R_l, that is u_l = v_l at s = 0. Then u_l ≥ v_l everywhere: inside s_X by the first identity, outside it because the second gives Wu ≥ W₀v and W ≤ W₀. So J(s), the integral of σ f_l' h_l W₀ from the centre to s, is never positive, and J(0) = 0. For k > l let q be the ratio
of the weights. The first identity for k gives at s = 0

    -(u_k - v_k) f_k h_k W₀ = ∫ q dJ = -∫ q' J ds ≥ 0.

So u_k ≤ v_k: B_k of the star is at least that of the uniform star with the radius R_l, and R_k ≥ R_l. As q' > 0, equality needs J = 0 at every s, hence σ = 0 and W = W₀: the star is the uniform one.

*The two ends.* For R₀ = R, N = N₀ at the surface, so N ≤ N₀ and σ ≤ 0 everywhere inside; hence u_l ≥ v_l and R_l ≤ R. Against a smaller uniform star a larger one has σ ≥ 0 everywhere: outside R₀ because (ln W)' = -3Y + 8πr²(3p+ρ)/X, inside because N - N₀ keeps its sign there. So B_l of uniform stars rises with the radius. For R₀ → 9M/4,
s_1 → -∞ in N₀ = -tanh(s-s_1). Near the centre 1-N₀ = 2e^(2(s-s_1)) then exceeds 1-N of the star, so N > N₀ there and by (b) everywhere inside R₀. So there is no point s_X, and Y ≤ Y₀ gives X < X₀ and W < W₀ inside R₀. By the second identity B_l of the star is the larger one.
So R_l exists, is unique and exceeds 9M/4. ∎

*A lower limit.* u = l+2 at r = 9M/4 gives, in units of the mass, B_2 > 1296/(5(308 - 81 ln 3)) = 1.183, B_3 > 0.537, B_4 > 0.325 for every such star. (The limiting uniform star was solved by Damour and Nagar.) For a black hole B_l = 0. So the static response of fluid stars keeps a distance from that of black holes, before any condition on the speed of sound.

*What breaks the order.* Somewhere the density has to exceed the mean density inside. With a uniform inside of 0.001 of the density of the layer around it, R_3/R_2 = 0.985, 0.976 and 0.976 for a layer that begins at 0.5, 0.9 and 0.99 R (weak gravity, `radii.py newton`). Such a fluid would overturn. A shell that keeps its
shape by its own stiffness need not, and can go much further: for the gravastars that share B_2 and the mode frequency with a star R_3/R_2 lies between 0.898 and 0.911.

*Checks* (`order.py`). For 289 stars of `radii.json` and 60 stars of layers whose density rises outwards somewhere, but nowhere above the mean density inside, B_2, B_3 and B_4 from (18) agree with the spectral code within 5.5e-8; the closed form of the uniform star does so within 6e-13.
For the 342 of them that are not uniform, (a) to (c) and u_l ≥ v_l were followed through the star for l = 2 to 10: nothing is violated by more
than 5e-9, which is the tolerance in the search for s_X. `radii.json` tests (20) without the proof: stars of many kinds, stars of layers, and, next to the uniform star, where equality is reached, weak density steps at seven depths from 0.18 to 0.999 R for M/R from 0.147 to 0.423. All differences are positive.

## 13. The static responses of all multipoles determine the star  [proved, with a theorem of Krein]

*Statement.* Two stars of perfect fluid with p ≥ 0 and ρ ≥ 0 that have the same mass and the same B_l for all l ≥ 2, or for any set of l with divergent Σ 1/l such as the even ones, have the same density and pressure at every radius. The density may have jumps, and it need not fall outwards.

*Proof.* (i) Put any complex Λ off the negative axis in place of (l-1)(l+2) in (18). Multiplied by the conjugate of f and integrated, (18) gives W u |f|² = ∫ W (|f'|² + Λ|f|²) ds at s = 0. So the phase of u(Λ) lies between 0 and that of Λ.
(ii) Let Λ = ζ² - 9/4; the multipoles are ζ = l + ½. For Re ζ > 3/2 the root of u is analytic and has a positive real part. So u is a quotient of bounded analytic functions, and so is the difference of two such u. Unless it vanishes identically, its zeros ζ_n satisfy Blaschke's condition, which for ζ = l + ½ means
convergent Σ 1/l. So the two stars have the same u(Λ) for all Λ.
(iii) In the length τ measured inwards from the sphere, dτ = -ds/W, (18) is a string of constant tension with the mass W ds. Near the centre W ~ r³, so its length is infinite and its mass finite, and for Λ > 0 the solution regular in the centre is the only one that stays bounded.
So 1/(W(0) u(Λ)) is the characteristic function of the string, and this function belongs to one string only (Krein; Kac and Krein 1974; Dym and McKean 1976). So W(s) is the same.
(iv) The last equation of (19) gives δ = X [3(z-X) - (ln W)']/2. With it the others are a system of first order for z, X and r, known at the sphere outside, and have one solution going inwards. ∎

*Consequences.* (a) Cold matter with one equation of state that it follows at every moment: the profile gives p(ρ) up to the central pressure, hence the speed of sound, all modes and every wave. The statics of all multipoles contain the dynamics of such a star. This is why a few static numbers come so close: over 69 stars of 23 kinds of matter
B_2 alone gives the frequency of the f mode within 2.8 per cent, B_2 and B_3 within 0.27 per cent (`radii.json`; a fit with four coefficients, taken each time from the other 22 kinds). None of these stars has a density jump. How fast matter changes its phase or its composition is not in the profile, and no static number
shows it (`hidden-structure/`).

(b) No finite number of data suffices, also if mode frequencies are among them: they are continuous functions of the profile, and a continuous map from more than n parameters to n numbers is never one-to-one.

(c) The axial response has the same property in the frequency: for one multipole and all frequencies it determines the potential inside (Borg and Marchenko), and with it, inwards from the surface, the star. An encounter shows only a band of frequencies.

All this holds within the class of fluid stars. An object of another kind can share any finite number of these data (section 6).
