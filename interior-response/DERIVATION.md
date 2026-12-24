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

## 11. Static responses of one fluid body  [proved in Newtonian gravity; numerical in general relativity]

*Statement.* Let R_l be the radius of the uniform star that has the mass of the body and its static response B_l; in Newtonian gravity k_l R^(2l+1) = 3 R_l^(2l+1)/(4(l-1)). If the density does not rise outwards,

    R_2 ≤ R_3 ≤ R_4 ≤ ... ≤ R,                                                                                  (18)

with equality only for the uniform star. A fluid in stable equilibrium meets the condition: heavier fluid above lighter fluid overturns.

*Proof.* Let R_l(r) belong to the matter inside r. Radau's equation r η' = l(l+1) - η(η-1) - 6D(η+1) with D = density/mean density inside r and k_l = (l+1-η)/(2(l+η)) becomes, with x = R_l(r)/r and t = 2l+1,

    d ln R_l/d ln r = D G_t(x),     G_t(x) = x^(-t) - (9/t²)(x^(-t/2) - x^(t/2))².                                (19)

η is continuous where the density jumps, so (19) holds for layered bodies too.
(a) G_t(1) = 1 and D ≤ 1. Hence d ln x/d ln r = D - 1 ≤ 0 at x = 1, and x, which starts at 1 in the centre, never exceeds 1: R_l ≤ R.
(b) At equal x < 1, G_t grows with t: put x^(-t) = e^(2u) and a = -ln x; then G = e^(2u) - 9a² sinh²u/u² and, at fixed a, dG/du = 2e^(2u) - (72/t²) sinh u (cosh u - sinh u/u) > (2 - 18/t²) e^(2u) > 0 for t > 3.
(c) So R_(l+1)(r) grows at least as fast as the equation for R_l demands at its place. Both start as r in the centre (replace the density inside a small radius by its mean, which keeps it from rising outwards, and let the radius go
to zero). By the comparison theorem for first-order equations R_(l+1)(r) ≥ R_l(r) for all r. ∎

The bound (a) for each l alone is classical (l-2 ≤ η ≤ l+1). Near the uniform star (19) gives R_l/R = 1 - ∫(1-D)(r/R)^(2l+1) dr/r: every multipole sees the lack of matter with a weight that lies closer to the surface the larger l is.
For a light envelope of mass μ ≪ M around a small core R_l^t = (t² - 9)/(3t) (μ/M) <r^t>, the mean taken over the mass of the envelope; there (18) is Lyapunov's inequality between moments, helped by the small factor μ/M.

If the density rises outwards somewhere, (18) can fail: with a uniform inside of 0.001 of the density of the layer around it, R_3/R_2 = 0.985, 0.976 and 0.976 for a layer that begins at 0.5, 0.9 and 0.99 R (`radii.py newton`). Such a fluid would overturn. A shell
that keeps its shape by its own stiffness need not, and can go much further: for the gravastars that share B_2 and the mode frequency with a star R_3/R_2 lies between 0.90 and 0.91.

In general relativity the quantities inside r do not define a body in vacuum, since the pressure at r is not zero, and this proof does not carry over. The numerical evidence is in `radii.json`. Next to the
uniform star, where equality is reached, it covers weak density steps at seven depths from 0.18 to 0.999 R for M/R from 0.147 to 0.423: all differences are positive and change smoothly from depth to depth, and a weak density gradient
of any shape is a sum of such steps.
