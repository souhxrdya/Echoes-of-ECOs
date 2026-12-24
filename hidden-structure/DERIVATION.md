# Theory

Units and conventions are those of `interior-response/DERIVATION.md`: G = c = M = 1, t = -ω² (or s = -iω, t = s²), static response B_l with B_2 = 12 k_2 R⁵ = 18 Λ_2, B_3 = 50 Λ_3, B_4 = 262.5 Λ_4, Λ_l = λ_l/M^(2l+1);
R_l is the radius of the uniform star that has the same mass and the same B_l. T_l(ω) is the tail factor, for l = 2 T = (1 + 4ω²)(1 + ω²) 4πω/(1 - e^(-4πω)). Numbers in brackets such as (8a) and (20) with the addition IR refer
to that file. Statements are marked **[proved]**, **[proved, Newtonian]**, **[first order]** (exact in a stated limit), **[numerical]** or **[conjecture]**.

Two things are kept apart throughout:

* the *equilibrium*: mass and density as functions of the radius, given by ρ(p) in equilibrium, with jumps where a phase changes;
* the *reaction law*: how a displaced piece of matter answers. Its density changes by Δρ = Δp/c_f² with a frozen sound speed c_f² ≥ c_e² = dp/dρ if composition or phase cannot follow, and a density jump may stay with the matter
  (slow conversion) or with the pressure of the transition (rapid conversion), or anything in between (conversion time τ).

## 1. Static fields do not see the reaction law  [proved]

**Statement.** Let a static perfect-fluid star have ν' > 0 (gravity) everywhere outside its centre. For every l its static response B_l is the same for all reaction laws, also with density jumps, and it is the limit t → 0+ of the
response to slowly growing fields for each of them.

*Proof.* In a static perturbed configuration the fluid is at rest and p varies with the potential: ∂_i p = -(ρ + p) ∂_i ln(-g_tt)^(1/2). With δg_tt = -e^ν H Y the angular and the radial part give

    δp = -½(ρ + p) H,     δρ = (ρ'/p') δp,                                                                       (1)

ρ' and p' being those of the equilibrium; a density jump contributes a surface layer in the same way, since (1) says that surfaces of equal pressure are moved by ξ_p = -H/ν' and carry their density with them. So the field
equations for H close without any knowledge of c_f. It remains to see that every reaction law allows this state. With the displacement ξ of the matter, Δp = δp + ξp' and Δρ = δρ + ξρ'; (1) gives Δρ = Δp/c_e², the law says
Δρ = Δp/c_f². Where c_f ≠ c_e, therefore Δp = Δρ = 0 and ξ = -H/ν': the matter follows its surface of equal pressure, no element is compressed, and nothing has to react. At a jump the conditions of slow conversion ([ξ] = 0,
[Δp] = 0) and those of rapid conversion ([Δp] = 0, [ξ - Δp/p'] = 0) both hold for it, and a finite conversion time asks for a tangential slip proportional to Δp, which is zero. The tangential displacement follows from Δρ = 0.
This displacement has a finite norm, so the static state is reached with a finite derivative as t → 0+. ∎

*Remarks.* (a) "Static" means slower than every oscillation that the reaction law allows. Stratified matter has g modes with frequencies down to zero; for real ω → 0 one crosses infinitely many of them, with strengths that go to
zero. (b) So a pair of stars with identical backgrounds, identical B_l for *all* l and different spectra exists: take one equilibrium with a density jump and let it react slowly or rapidly. The theorem of
section 13 IR, by which the B_l of all l fix a fluid star, fixes the equilibrium and nothing else. (c) That stratification leaves the Love number unchanged is known for smooth stars (Penner et al. 2011, in full
relativity); new here are the density jumps, all reaction laws at once and the use as exact pairs. (d) Matter that is not a perfect fluid at rest is different: elastic or anisotropic matter needs its law already for the static response.
(e) *Check* (`laws.py moments`): the static problem solved with five laws c_f² > c_e² in six stars (limit t → 0+) gives the response of equilibrium within 8e-7, and slow and rapid conversion agree within 1e-12 for l = 2, 3, 4.

## 2. The first four moments do not see it either  [proved, Newtonian]

The displacement obeys (C + t) ξ = P for a tidal field r^l Y of unit strength, P = ∇(r^l Y), with an operator C that is symmetric in <a, b> = ∫ρ a·b dV (Lynden-Bell and Ostriker 1967). Hence

    B(t) = Σ_j β_j/(ω_j² + t),   β_j ≥ 0,     S_k = Σ_j β_j ω_j^(2k-2) = N <P, C^(k-1) P>,     N = 4π(l+1)(l+2)/[(l-1) l (2l+1)].                 (2)

S_0 = B. The flow P has no divergence and is continuous. So Δp = Δρ = 0 for it, the conditions of slow and of rapid conversion hold, P lies in the domain of C for every reaction law, and CP is the same for all of them:

    C P = ∇χ,     χ = g ξ_r + δΦ,     ξ_r = l r^(l-1),                                                            (3)

δΦ being the potential of the density change -ξ_r ρ'. Therefore S_1 = N<P, P>, S_2 = N<P, CP> and S_3 = N<CP, CP> depend on the density profile alone:

    S_1 = [(l+1)(l+2)/(l-1)] ∫ r^(2l-2) dm          (l = 2: 12 ∫ r² dm),
    S_2 = N l² Σ_ij Δ_i Δ_j · 2π [ a_<³ a_>^(2l-2)/3 + a_<^(2l+1)/3 - 2 a_<^(2l+1)/(2l+1) ],                        (4)
    S_3 = N ∫ ρ |∇χ|² dV,

with density steps Δ_i at the radii a_i (a smooth profile is a sum of small steps), a_< and a_> the smaller and the larger of a_i, a_j. The first moment in which the law enters is S_4 = N<CP, C CP>: ∇χ has a divergence, and matter is
compressed. In time: after a sudden pull the quadrupole moment follows S_1 u - S_2 u³/6 + S_3 u⁵/120 - ...; up to the fifth power of the time no property of the matter but its density shows.

S_1 is known as the sum rule for damping rates of Reisenegger (1994, his equation 17). *Checks* (`newton.py moments`): the relativistic solver, extrapolated to M/R = 0, agrees with S_0 to S_3 within 5e-4 for polytropes without
and with buoyancy and for a density jump with slow and with rapid conversion, l = 2 and 3. For incompressible layers S_0, S_1, S_2 agree in the same way and S_3 does not: there a part of it sits in sound waves of infinite frequency.

*In full relativity* the four moments are not exactly equal **[numerical]**: for c_f² = 4 c_e² throughout a polytrope of M/R = 0.1 the relative differences are 3e-7 (S_0), 3e-5, 2e-3 and 0.14; slow against rapid conversion in the
star of two phases -5e-7, -3e-5, -2e-3, -0.06 (`laws.py moments`). B itself is exact by section 1; the difference in S_0 is that of a sum over modes below a cut.

## 3. A window for every resonance  [proved, Newtonian]

Let φ_j = β_j/(ω_j² B) be the part of the static response that resonance j carries, Σφ_j = 1. With

    Ē = S_1/S_0 (mean of ω²),     δ = S_0 S_2/S_1² - 1 (relative variance),                                        (5)

both fixed by the equilibrium, every resonance of every reaction law obeys

    (ω_j²/Ē - 1)² ≤ δ (1 - φ_j)/φ_j.                                                                             (6)

*Proof.* Σφ_i(ω_i² - Ē) = 0 and Σφ_i(ω_i² - Ē)² = Ē²δ. By Cauchy and Schwarz the resonances other than j contribute at least φ_j²(ω_j² - Ē)²/(1 - φ_j) to the second sum. ∎ Equality holds if the others share one frequency.

*Consequences.* (a) A resonance that carries more than half of B lies within √δ of the mean. (b) Two resonances that carry everything, with the parts φ and 1 - φ, are apart by

    |ω_2² - ω_1²| = Ē √(δ/[φ(1-φ)]) ≥ 2 Ē √δ.                                                                    (7)

If a parameter of the star moves the two through each other, they stay apart; the least distance occurs where both carry one half, and the equilibrium alone sets it. (c) For every t ≥ 0 the frozen star answers less than the one in
equilibrium, B_frozen(t) ≤ B_equilibrium(t), because c_f ≥ c_e and a fixed phase both raise the energy of a displacement; the two agree at t = 0 and in the first four orders at t → ∞.

`laws.py window` compares 24 reaction laws for each of three smooth stars and both conversion laws for the pairs in full relativity: 403 resonances of the smooth stars reach up to 0.976, 0.995 and 1.002 of the bound.

## 4. Two resonances of a star with a density jump

**What the two modes are.** A star with one strong jump has two surfaces, the outer one and the interface, each with a mode. If the core is small, the mode of the outer surface carries B and the interface is a weak line below or above;
if it is large, the interface lies close below the surface. In between the two frequencies approach each other, and the modes exchange their character: neither continues "the" f mode. With (7) the point of closest approach is where both
carry one half of B. For rapid conversion there is no restoring force at the interface; then one mode carries all of B but the small part of the sound waves, at the root of the same mean Ē.

**When they can meet.** Take two incompressible layers in Newtonian gravity with the densities xρ (core) and ρ, without conversion. The interface of a small core oscillates in an envelope without end and in its own field, the surface like that of a uniform star:

    ω_i² = 4πρ l(l+1)(x-1)/[(l+1)x + l] · [x/3 - (x-1)/(2l+1)],          ω_f² = (8π/3)ρ l(l-1)/(2l+1).

When the core grows up to the surface, the envelope becomes a thin layer; the interface mode falls to zero and loses its part of B. If ω_i > ω_f for the small core, the lower mode therefore starts with all of B and ends with nothing, and in between there is a core with equal parts. The condition is

    (l+1)(x-1)[(2l-2)x + 3] > 2(l-1)[(l+1)x + l]:       x > x_l,    x_2 = (3 + √321)/12 = 1.743,   x_3 = 2,   x_4 = 2.115,   x_∞ = 1 + √2      **[proved, Newtonian]**.

Below x_l the second mode stays weak for every size of the core; for l = 2 it has at most 0.4 per cent of B at x = 1.5, 2.9 at 1.7, 8.5 at 1.74 **[numerical]** (`newton.py split`). On the other hand a small core makes a star unstable against rapid conversion if x > 3/2 (more exactly 3/2 + 3p/2ρ, Seidov 1971;
Alford et al. 2013, equation 2), and the sequence of masses is interrupted. Since x_2 is larger, two modes of equal strength occur only in matter with an interrupted sequence, in stars of its second branch. For nuclear envelopes in general relativity the jump that is needed is 1.15 to 1.95 times the critical one (`crossing.py needed`).

**A weak transition.** Take a small relative jump ε at the radius aR of a uniform star and expand the 2 × 2 problem for the displacements of the interface and of the surface (potential flow in both layers, `two_layers` in `newton.py`) in ε. With n = 2l+1

    ω_i² = ε (GM/R³) l(l+1)(1 - aⁿ)/n,
    part of the interface mode in B = ε³ · n/(2l-2) · aⁿ [1 - a³ - 3(1 - aⁿ)/n]²   ≤  0.0110 ε³ for l = 2      **[proved, Newtonian; numerically within 1.2e-4 at ε = 1e-4]**.

The first line is the result of Counsell et al. (2025). To first order in ε the coupling to a tide vanishes: while the interface moves by 1 the surface moves by -ε a^(l+2), just so much that the field outside is cancelled. The second order decides, and there the answer of the gravitational field counts. If it is held fixed, as in that paper, the bracket is 1 - a³ alone and the coupling is
larger by [1 - 3/n]/[1 - 3(1 - aⁿ)/(n(1 - a³))], that is 1.79 at a = 0.726 where it is largest in their approximation, and without limit when the interface comes close to the surface. For 37 relativistic hybrid stars of 1.4 solar masses the phase shift of section 7, which goes with the square of the coupling, comes out 1.06 to 26 times too large with the field held fixed (`inspiral.py`).

**A jump as the limit of a thin layer** **[numerical]**. Spread the jump of the matched star over a layer with the small squared sound speed c_e². If the matter there has one equation of state, there is one line for every thickness, and it goes over into that of *rapid* conversion:
c_e² = 0.01, 0.001, 0 give ω = 0.03932, 0.03939, 0.03941, always with more than 99.8 per cent of B. If the composition is frozen in the layer (c_f² = 1), there are two lines, and they go over into those of *slow* conversion: 0.0343 and 0.0407 (21 and 79 per cent), 0.0352 and
0.0410 (28 and 72), 0.0353 and 0.0411 (28 and 72). B and Ē are the same for both, at every thickness (`laws.py layer`, without radiation). So neither conversion law is an artefact of a sharp surface, and a crossover can hide a second mode as well as a jump can.

**The hidden line.** If one line is seen, with ω_1 and γ_1, it carries p = 90 γ_1/(ω_1⁶ T(ω_1) B s) of the static response (l = 2; s is close to 1 and is the sum of the same expression over all lines, section 5). If the
rest sits in one other line,

    ω_2² = (Ē - p ω_1²)/(1 - p),     γ_2 = (1 - p) s B ω_2⁶ T(ω_2)/90.                                            (8)

An error dĒ of the mean moves ω_2² by dĒ/(1 - p): the weaker the hidden line, the less (8) says about its place. That there is one, p < 1, does not suffer from this.

## 5. Damping of all resonances together

**In full relativity.** Write the response at the surface as λ(t) = L(t) - S(t), S = Σ_k g_k/(w_k² + t) with the levels of the fluid (Ψ = 0 at the surface), L the rest: the same space-time with matter at rest. Let λ_out(ω) be Ψ'/Ψ of the
outgoing solution, G = 1/(L - λ_out), Γ(ω) = Im G(ω) and F = 1/(1/S - G). The resonances are the poles of F.

For Im ω² > 0 one has Im S > 0; Im λ_out > 0, from the equation of the outgoing solution; and Im L ≤ 0, because -λ = a + Σ g/(w² - ω²) with positive strengths (section 2 IR) and L only lacks some of the terms. So
Im G > 0, then Im F > 0. F is analytic for Im ω > 0 if the star is stable and falls off as ω^-2. The dispersion relation at ω = 0 reads

    (2/π) ∫_0^∞ Im F dω/ω = F(0) = S(0)/[1 - G(0) S(0)].                                                         (9)

On the real axis Im F = Γ |F|² ≥ 0. A narrow resonance at ω_j - iγ_j contributes 2γ_j/(ω_j Γ(ω_j)), so

    Σ_lines 2γ_j/(ω_j Γ(ω_j)) + (what is radiated outside the lines, ≥ 0) = F(0).                                 (10)

The right side holds static numbers only, B and the axial response of the same geometry. Every term is positive **[proved for narrow lines]**: the damping of all lines together has an upper bound that a transfer of strength between modes cannot
change. `damping.py` finds the sum satisfied within 2.4e-5, with 0.989 to 0.998 of it in the lines.

**Slow resonances.** For ω → 0 at fixed M/R each term of (10) over F(0) tends to 90 γ_j/[ω_j⁶ T(ω_j) (B - B_still)], B_still being the static response with matter at rest as in (8b) IR. So (10) becomes

    Σ_j 90 γ_j/(ω_j⁶ T(ω_j)) = B - B_still          (general l: 90 → 2 (2l-1)!! (2l+1)!!, ω⁶ → ω^(2l+2))  [first order],   (11)

which for one mode is (8b) IR. In Newtonian gravity the other moments give two more sums, over γ/(ω⁴T) and γ/(ω²T), equal to S_1/90 (Reisenegger) and S_2/90. Of the three, (11) has an exact form in relativity, (10), because a static
problem stands on its right.

*Why the damping of a star with one strong mode is so tight:* the f mode uses up more than 98 per cent of a sum in which all terms are positive. *What happens when a second mode takes over a part:* its line brings the same amount to (10) that the first
one loses, and the law for the single damping rate fails by the share that has moved. Internal friction adds to the widths but not to (10), which counts gravitational waves only.

## 6. Which mode is the main one

Three rules have been used, g/w⁴ and g/w² of the levels, and the part φ of the static response that an outgoing mode carries,

    φ_j = 90 γ_j/(ω_j⁶ T(ω_j) B)     (l = 2).                                                                    (12)

g/w⁴ is the slope dλ/dt that a level contributes, g/w² its static value. Both belong to a surface that is held fixed (Ψ = 0), and where two modes are close, holding the surface mixes them anew: in the matched star of two phases the two
levels carry 1 and 99 per cent of Σg/w², the two modes 32 and 68 per cent of B. The physical question, which oscillation answers a slow tide, has the answer (12). For "which one has the pattern of the f mode" the right number is the squared
overlap with the flow ∇(r^l Y), normalized: this is β_j/S_1 = φ_j ω_j²/Ē. The two differ by the factor ω_j²/Ē only. For "which one does this encounter excite" one needs the wave of the encounter as well, section 7.

One outgoing mode lies below the first level and one between every two neighbouring levels, because λ rises from -∞ to ∞ between levels while Re λ_out varies slowly.

## 7. Energy that an encounter leaves in the modes

By (11) IR the energy in line j is 4πγ_j |a_in|² ω_j² Σ_m|Ψ_H,m(ω_j)|². With (12) this is φ_j 𝓔(ω_j²), 𝓔 being a smooth function of the frequency fixed by the orbit and by B. Then

    Σ_j φ_j 𝓔(ω_j²) = 𝓔(Ē) + ½ 𝓔''(Ē) Ē² δ + ...                                                                  (13)

and both terms are fixed by the equilibrium: up to the third power of the spread √δ the total energy that the star takes from the encounter does not tell how it is divided **[first order in δ]**. What tells is time: lines at ω_1 and ω_2 get out of step after π/|ω_2 - ω_1|.

**In an inspiral** the frequency of the tide, twice that of the orbit, sweeps slowly through the lines. For a Newtonian orbit with quadrupole radiation, a companion of mass qM and a narrow line, the energy that mode j takes shifts the orbital phase by (Lai 1994)
|ΔΦ_j| = (5π²/1024)(R/M)⁵ Q_j²/[ω̃_j² q(1+q)], with ω̃² = ω²R³/M and Q the overlap of the mode with r²Y, displacement normalised to MR². The static response is the sum over the same overlaps, k_2 φ_j = (2π/5) Q_j²/ω̃_j². Hence

    |ΔΦ_j| = (75π/4096) Λ_2 φ_j/[q(1+q)],          Σ_j |ΔΦ_j| = (75π/4096) Λ_2/[q(1+q)]      **[first order]**.                 (25)

The first formula is known (Gao and Steinhoff 2026, equation 134; relativistic corrections of the orbit raise it by 7 to 17 per cent). So the inspiral, like the slow tide, sees of each mode its part φ_j only, and static data fix the total for all resonances together. With (10), the damping of the main mode tells how much is left for all others. For two equal stars contact is at ω̃ = 1; a mode with ω̃_j > 1 is not reached.
Below the resonances the tide in a star enters the orbit through B(2Ω)/B(0) alone (Lagrangian ½μa²Ω² + qM²/a + (B/12)(q²M⁷/a⁶)[¼ + ¾B(2Ω)/B(0)]), and `inspiral.py` integrates the phase of the waves from it; for a constant response this is the known term with the factor 39/2.
With (12) the static response drops out, and frequency and damping of the mode are all that is needed (M = 1):

    |ΔΦ_j| = (375π/4096) γ_j/[ω_j⁶ T(ω_j) q(1+q)].                                                                (26)

Zhong et al. (2026) get this from the scattering of waves by the star, their equations (33) and (43) with the residue 2γ_j, but without T: they relate the wave far away to the tide near the star as in flat space. T is needed. With it the parts of all modes add up to the static response, without it the f mode alone would
carry 1.3 to 1.8 times as much in the pairs of this study.

**Overlap integrals** **[proved]**. In a relativistic star φ_j belongs to the answer of the star together with its field. If the field is held fixed instead, a slowly changing tide h_tt = e^(2Φ) ψ does the work ½∫√-g ψ δρ d³x on a displacement ξ. With δρ = -ξ·∇ρ - (ρ+p) div ξ (matter keeps its composition and its phase; div in the metric γ of
space, √-g = e^Φ √γ) and ∇p = -(ρ+p)∇Φ one integration by parts gives, for every ξ and ψ and with jumps of the density,

    ½ ∫√-g ψ δρ d³x = ½ ∫√-g (ρ+p) ξ·∇ψ d³x.                                                                      (27)

So the lapse e^Φ enters the coupling through √-g only, while the kinetic energy has √-g e^(-2Φ). In a slow oscillation of matter without stratification the density at a fixed place does not change, up to the order ω², except where a jump passes by. Hence the coupling to a weak transition is at most of the order of the jump. (The other
components of the tide couple to δp, which is of the order ω², the same order.) With one more factor e^(-kΦ) under the right integral one gets instead (27) for the tide e^(-kΦ) ψ plus

    (k/2) ∫√-g e^(-kΦ) (ρ+p) ψ ξ·∇Φ d³x,                                                                          (28)

which does not become small with the jump. Then Q²/ω² grows like 1/jump when the transition gets weaker, whereas the true value falls like its third power (section 4). Miao et al. (2023) have k = 2: in their equation (24) the force of the tide is e^(-2Φ)∇U with U = -h_tt/2, where ∇(e^(-2Φ)U) is needed. Pereira et al. (2025),
equation (2), have k = 1. Kuan et al. (2021), Counsell et al. (2025) and Zhong et al. (2026) have k = 0; Hegade K.R. et al. (2026) show that this form follows from the complete theory if the field of the disturbance is left out and the tide is taken as r²Y throughout the star. How far each estimate is off is calculated in `inspiral.py`.

## 8. Mean frequency and static response  [proved, Newtonian]

Let q be the mean of ω² over that of the uniform star with the same M and B_l, both for the part of the star inside r. With s = ln(r/R_l) and G_l of section 9

    dq/d ln m = [(2l+1)/3] e^((2l-2)s) - q [1 + (2l-2) G_l(s)],     q = 1 at the centre,                          (14)

because Ē = S_1/S_0 and S_1 ~ ∫r^(2l-2)dm, S_0 ~ R_l^(2l+1). q cannot pass the largest value of the ratio of the two terms: q ≤ 1.00056 for l = 2, q ≤ 1 for l ≥ 3, if s ≥ 0, which holds if the density nowhere exceeds the mean density inside (section 9). (For l = 2 the constant is known from Ragazzo 2020, see (18e); a density ~ r^(-2/3) attains it.)
The lowest mode lies below the mean, so ω_1² ≤ 1.00056 · (4/5) M/R_2³ for the lowest quadrupole mode of any such star. There is no lower bound from B_l alone. (14) also explains why the relation between frequency and deformability is
tight: value and slope of its right side vanish together at the uniform star. (That the relation is stationary near incompressible matter is known: Chan et al. 2014.)

With more static responses the range of the mean shrinks, but the spread δ is not bounded from above by any number of them that was tried (`newton.py centre`, results in RESULTS.md).

## 9. Order of the effective radii: a short proof in Newtonian gravity  [proved, Newtonian]

The string equation (18) IR becomes, for u = d ln f/d ln r and D = d ln m/d ln r = 3ρ/ρ̄ (ρ̄: mean density inside r),

    u' = (l + 2 - u)(l - 1 + u) - 2Du.                                                                           (15)

Let R_l(r) be the radius of the uniform ball that has the mass m(r) and the response of the part inside r. Matching u to the field outside gives (l+2-u)/(l-1+u) = [3/(2l-2)] (R_l/r)^(2l+1), and (15) turns into one closed equation per multipole:

    d ln R_l/d ln m = G_l(s),     s = ln(r/R_l),     G_l(s) = e^((2l+1)s)/3 - 12 sinh²[(2l+1)s/2]/(2l+1)².         (16)

(i) G_l rises with s: with k = 2l+1 its derivative is k e^(ks)/3 - 6 sinh(ks)/k > 0. Further G_l(0) = 1/3, and ds/d ln m = 1/D - G_l(s) with 1/D ≥ 1/3 if ρ ≤ ρ̄. Were s < 0 at some place, then G_l(s) < 1/3 and s would be still lower further in, down to the centre; but there s → 0.
So s ≥ 0: R_l ≤ r. (ii) For s > 0, G_l(s) rises with l: with y = (2l+1)s, ∂G/∂ ln y at fixed s is y e^y/3 - 6s²[y sinh y - 2(cosh y - 1)]/y², and
6s² = 6y²/(2l+1)² ≤ 6y²/25, so the second term is at most (6/25) y sinh y < y e^y/3. (iii) All R_l start equal at the centre. Were R_l' < R_l for some l' > l at some place, then ln(r/R_l') > ln(r/R_l) ≥ 0, and by (i) and (ii) R_l' grows there at least as fast as R_l; so ln(R_l'/R_l) would be at least as negative all the way in, and could not start from 0. ∎

Hence R_2 ≤ R_3 ≤ ... ≤ R. Only one thing about the matter is used: nowhere is the density larger than the mean density inside. Since G_l rises with s, each R_l is a rising functional of r(m): move every shell of a body outwards, and all R_l grow.
The proof of (20) IR for full relativity was read again step by step for this study; no gap was found beyond those closed in the commit d41bc94. For the R_l of general relativity, which compare with a relativistic uniform star, no shorter one was found. But if the radii are read off from the outer
field alone, the proof above goes through in general relativity as well: (18i) in section 10.

**Near uniform density** (16) can be solved: with y = r/R

    ln(R/R_l) = ∫_0^1 y^(2l) [1 - ρ(y)/ρ̄(y)] dy   [first order],                                                 (17)

the moments of one positive function (Hausdorff). So the sequence ln(R/R_l) is not only falling but completely monotone in l, and for a density that falls once, at x, ln(R_4/R_3)/ln(R_3/R_2) = (1 + 2x²)/3.

## 10. The excess mass that a multipole sees, and bounds from two multipoles  [proved, Newtonian; general relativity: (18f) to (18j)]

**The equation.** Let e(r) = m - (4π/3)ρr³ be the *excess mass*: a uniform ball with the density ρ(r) and the point mass e in its centre has the mass m(r) of the part inside r. μ = e/m = 1 - ρ/ρ̄. Since de = -(4π/3) r³ dρ, e grows outwards if and only if the density does
not rise outwards. For a uniform ball with a point mass, a fraction μ of the total, in its centre

    ln(R/R_l) = S_l(μ) = [ln(1 + 3μ/(2l-2)) - ln(1 - μ)]/(2l+1),     S_l' = 1/[(2l-2+3μ)(1-μ)] > 0.              (18)

Now assign to the part of any body inside r, for each l, the point mass e_l = μ_l m that would give its R_l: ln(r/R_l(r)) = S_l(μ_l). In terms of the field, u = l - 1 + 3μ_l. With G_l(S_l(z)) = 1/(3(1-z)) + z S_l'(z), equation (16) becomes

    r de_l/dr = (2l - 2 + 3e_l/m) (e - e_l).                                                                     (18a)

(Mathematically this is Radau's classical equation: his variable is η_l = u - 1 = l - 2 + 3μ_l. New is the choice of the unknown, which turns the density into a source.)

Each multipole follows the excess mass with a delay, in ln r, of about 1/(2l-2), and B_l is the value it has reached at the surface. The excess mass counts by how much, and over which volume, the density rises towards the centre. If the density does not rise outwards, (18a) and (18d), (18e) below give

    0 ≤ e(R) - e_l(R) ≤ ∫ (r/R)^(2l-2) de(r),

on the right with equality in first order, where μ is small at every radius. So every multipole sees the *whole* rise of the density, however deep it lies. At which *depth* it takes place enters only through e - e_l, and hardly at all if it lies deep: a rise at r = R/2 changes e - e_l by at most 1/4, 1/16 and 1/64 of its size for l = 2, 3, 4. This is why a density jump can be exchanged for a
smooth rise further out without a trace in the first few static responses.

**Order.** Let the density not rise outwards, and be bounded at the centre. Then e - e_l and, for k > l, w = e_k - e_l obey

    r d(e - e_l)/dr = r de/dr - (2l-2+3μ_l)(e - e_l),     r dw/dr = 2(k-l)(e - e_k) + [3(μ-μ_k) - (2l-2+3μ_l)] w,

two linear equations with sources that are not negative, whose solutions without a source grow like r^(-(2l-2)) towards the centre. There e and all e_l vanish, so neither difference can be negative: e_2 ≤ e_3 ≤ ... ≤ e, everywhere in the body.

**A least radius from two multipoles.** Take l_1 < l_2 and let μ̂, R̂ belong to the point mass in a uniform ball that has the same R_l1 and R_l2. μ̂ is unique, since X(μ) = S_l1 - S_l2 rises from 0 to ∞. From ln(R_l2/R_l1) = S_l1(μ_l1) - S_l2(μ_l2) ≤ X(μ_l1) follows μ̂ ≤ μ_l1, and with it

    R ≥ R̂(R_l1, R_l2) = R_l1 e^(S_l1(μ̂)).                                                                        (18b)

This is better than R ≥ R_l2.

**A least R_l3 from two multipoles.** For l_1 < l_2 < l_3

    R_l3 ≥ R̂ e^(-S_l3(μ̂)):                                                                                       (18c)

no body with the same R_l1, R_l2 and a density that does not rise outwards has a smaller R_l3 than the point mass in a uniform ball. *Proof.* Let C(x) be the value of ln(R_l3/R_l2) for that body at x = ln(R_l2/R_l1), and Φ = ln(R_l3/R_l2) - C(x) in the part inside r. With k = 2l + 1,

    c = C'(x) = (k_3 - k_2)(k_1 - ν)/[(k_2 - k_1)(k_3 - ν)],     ν = 3(1 - μ̂),   0 < ν ≤ 3.

Let δ = ln(r/R̂); by (18b) δ ≥ 0. Then ln(r/R_l) = S_l(μ̂) + δ for l_1 and l_2, and where Φ ≤ 0, ln(r/R_l3) ≥ S_l3(μ̂) + δ. Since G_l rises with its argument, (16) gives there

    dΦ/d ln m ≥ Δ(δ) = G_l3(S_l3+δ) - (1+c) G_l2(S_l2+δ) + c G_l1(S_l1+δ),     all S at μ̂.

Δ(0) = 0, because Φ = 0 for a point mass in a uniform ball of any size. Inserting c shows that Δ is, up to a positive factor, the second divided difference in k = k_1, k_2, k_3 of (k - ν) G_l(S_l(μ̂)+δ). The derivative of this function with respect to δ is

    H(k) = (k-ν)² (1+3/k) e^(kδ)/ν + ν (1-3/k) e^(-kδ).

It is convex for k ≥ 5: with φ = (k-ν)²(1+3/k), φ'' = 2 + 6ν²/k³ and φ' = 2k - 2ν + 3 - 3ν²/k²,

    H'' ≥ (e^(kδ)/ν) [φ'' + 2δφ' - ν²(6/k³ + 6δ/k²)] = (e^(kδ)/ν) [2 + 2δ(2k - 2ν + 3 - 6ν²/k²)] ≥ 2 e^(kδ)/ν > 0.

So Δ(δ) ≥ 0 for δ ≥ 0. Φ tends to 0 at the centre and does not fall while it is negative: it is never negative. ∎ (If the density is infinite at the centre, cut it off at K and let K → ∞: B_l depends continuously on m(r).)

*Consequences.* (a) (18c) is stronger than R_l3 ≥ R_l2: ln(R_4/R_3)/ln(R_3/R_2) is at least 1/3, 0.340 at ln(R_3/R_2) = 0.01, 0.399 at 0.1 and 0.499 at 0.4. (b) (18c) says that the μ̂ of the pair (l_2, l_3) is at least that of (l_1, l_2). So the radii R̂ of neighbouring pairs rise, R̂(R_2,R_3) ≤ R̂(R_3,R_4) ≤ ... ≤ R.
They approach R faster than R_l does: if the density at the surface and its slope are finite, (2l+1)² ln(R/R̂) → -d ln ρ/d ln r there, against (2l+1) ln(R/R_l) → ln(ρ̄/ρ) (section 11). (c) The bounds are sharp: a small dense core in a uniform ball comes as close as one likes.

*The condition is needed.* ρ ≤ ρ̄ is enough for the order of the radii (section 9), but not for (18b) and (18c): a dense core, empty space up to 0.518 R and above it a shell with the mean density inside gives ln(R_3/R_2) = 0.01 and only 0.418 of the least ln(R_4/R_3) and 0.579 of the least ln(R/R_2); for ln(R_3/R_2) = 0.1 it is 0.858 and 0.722 **[numerical]**.
*There is no bound from above:* for a core of radius a in an envelope whose density goes to zero, ln(R_4/R_3)/ln(R_3/R_2) tends to 0.907 (R/a)² if a is small.

**Moment of inertia and mean frequency.** The moments of mass ∫r^(2l-2)dm fit into the same picture. A uniform ball with a point mass has 3(1-μ) m r^(2l-2)/(2l+1); the point mass ē_l that gives the moment of any body obeys

    r dē_l/dr = (2l - 2) (e - ē_l),                                                                              (18d)

which is (18a) without its nonlinear part. For l = 2 this is the moment of inertia; for every l it is the total strength S_1 of the resonances (section 2). So S_1 and S_0 = B_l see the excess mass with the same delay, up to second order in the contrast of density. This is why the relations between moment of inertia, deformability and
frequency are stationary at uniform density, and so tight (known: Chan et al. 2014 for all l, Sham et al. 2015, by expansion), and it says what they are worth as a source of information: beside B_2, neither the moment of inertia nor the mean frequency adds anything in first order. B_3, with a shorter delay, does.
If the density does not rise outwards, e - e_l ≥ 0 and therefore ē_l ≤ e_l. With q of section 8, for which 1 - ē_l/m = q e^(-(2l-2)S_l(μ_l)),

    (1 - μ_l) e^((2l-2)S_l(μ_l))  ≤  q  ≤  1.00056 (l = 2),  1 (l ≥ 3):                                          (18e)

if besides M and B_l also R is known, the mean of ω² is at least that of a point mass in a uniform ball. For R_2/R = 0.8, 0.85, 0.9, 0.95 the lower limit is 0.858, 0.922, 0.966, 0.992. (It needs the condition on the density: a point mass, empty space up to 0.856 R and a shell with the mean density inside reach 0.828 of it.) For l = 2 both limits are those that Ragazzo (2020) proved between the moment of inertia and the rigidity against rotation, 1/k_2; his upper constant
(35/39)^(1/2)·8575/8112 is 1.00056^(5/2).

*Checks* (`newton.py radii`). The five identities by computer algebra; (18a) for 300 random bodies and l = 2 to 12 within 1.6e-5 by finite differences; the order of the e_l, ē_l ≤ e_l and the bounds (18b), (18c) for any three of l = 2 to 12 in 18 377 random bodies of two to six layers, and (18c) for l = 2, 3, 4 in 54 951: least ratio 1.000000000.

**General relativity.** With m² = W e^(3s) the string equation (18) IR gives (18a) word for word for u_l = l - 1 + 3μ_l, with the independent variable s and the excess

    μ = (1 - N)/2 + δ/(3X),     (mμ)'/m = (20π/3) r²(ρ + 3p/2) + (4π/3) r²(ρ+p)/c_e² - (5/4) X²                  (18f)

(δ, N, X of (19) IR). So as far as mμ grows from the centre on, the slopes keep the order μ_2 ≤ μ_3 ≤ ..., and as long as also μ ≤ 1, which is needed for m to grow, they obey (18c) with -S_l(μ_l) in place of ln(R_l/r) **[proved]**. Both hold throughout stars of quark matter, the uniform star and the second star of the first pair. In
polytropes μ exceeds 1 by less than 0.02 in the last per cent of the radius. In the crust of a star of nuclear matter, where the density is small and the matter too stiff for it, the last term of (18f) wins: mμ falls from 0.96 or 0.97 R on, and there the slopes break (18c), down to 0.37 of the bound for l up to 12
(`bounds.py slopes`, 16 stars; there (18a) with (18f), integrated through the six stars of the pairs, gives the μ_l that follow from B_2, B_3, B_4 within 1e-9). For the *radii* R_l, which compare with a relativistic uniform star, no violation was found: 1266 random stars lie above (18c) for l = 2, 3, 4 by 0.1 per cent (M/R below 0.05) to 5.5 per cent (above 0.3), and (18b) holds too; in fifteen of the 16 stars above (not the uniform one, where both are equalities) all pairs and triples of l = 2 to 12
keep (18b) and (18c), also in those with a crust **[numerical]**. A proof for the R_l has to use the relativistic map from u_l to R_l; it is missing. But the outer fields can be compared without them, and then both bounds can be proved.

**A least radius in general relativity.** Let p ≥ 0, let the density be finite at the centre and not rise outwards, l_1 < l_2, and *let μ_l1 ≤ (1+z)/2 + X/(4+6p/ρ) wherever mμ falls outwards*. (In weak gravity mμ = e never falls. The proof uses no more than ρ ≤ ρ̄ and μ_l1 ≤ μ at all places where mμ falls; for a density that does not rise (i) turns this into the condition above.)

(i) *Where mμ falls, μ > (1+z)/2 + X/(4+6p/ρ).* With a = 4πr²ρ and b = 4πr²p the excess is μ = (1+z+X)/2 - (b + a/3)/X. If (18f) is negative, a + 3b/2 < (3/4)X², since the matter term with c_e² is not negative. So b + a/3 < (X²/2)[1 - 1/(2+3p/ρ)].

(ii) *The lower multipole never overtakes the excess, μ_l1 ≤ μ in the whole star.* By (18a) [m(μ-μ_l1)]' = (mμ)' - m(l_1-1+u_l1)(μ-μ_l1), and u_l > 0. Near the centre mμ grows, so there μ_l1 ≤ μ (as in weak gravity, the solutions without a source are excluded). For μ - μ_l1 to become negative further out, mμ would have to fall at some place where μ_l1 > μ; by (i) this is against
the assumption. A drop of the density raises μ and does no harm.

(iii) *So the order holds, μ_l1 ≤ μ_l2.* For w = μ_l2 - μ_l1

    (mw)' = m {2(l_2-l_1)(μ-μ_l1) + [3(μ-μ_l1) - (2l_2-2+3μ_l2)] w},

a linear equation with a source that is not negative by (ii), and w vanishes at the centre.

(iv) *Outside.* (18a) goes on with

    μ_v = (1+z+X)/2 = [1 + (1+X²)^(1/2)]/2 > 1,     (mμ_v)'/m = -(5/4)X²,

and the outer fields, hence μ_l1(r) and μ_l2(r), are known functions of r > 2M and of B_l1, B_l2 (which are positive, so that the fields have no zero there). Follow them from the surface inwards, as if there were no matter. D = μ_v - μ_l1 falls with r wherever it is zero, because there (mD)' = (mμ_v)'. So it changes its sign once at most, from plus to minus; D(R) ≥ 0 by (ii), a last drop of the density at the surface only adding to it, and D > 0 for all r < R.
w rises with r wherever it is zero and D > 0, because there w' = 2(l_2-l_1)D. So for r < R it changes its sign once at most, from minus to plus. It is negative at r = 2M, where all u_l vanish, and w(R) ≥ 0 by (iii). Therefore

    R ≥ r*(B_l1, B_l2),     r*: the least radius at which the slopes u_l = d ln f_l/ds of the two outer fields differ by l_2 - l_1  **[proved]**.   (18g)

In weak gravity this is (18b); the difference is of the order M/R. In the same way D(R) ≥ 0 gives a *greatest* radius from the single multipole l_1: the place where μ_l1 reaches μ_v. In weak gravity it is at infinity, and also in relativity it is far out: for l = 2 at 1.3 R (uniform star with M/R = 0.4) to 6.7 R (polytrope n = 1.5 with 0.05).

*When does the condition hold?* Always if mμ grows up to the surface, so in quark matter, in the polytropes n = 1 and in the second star of the first pair. In a crust of nuclear matter mμ falls. For fifteen kinds with 1.0 to 2.0 solar masses, as far as they carry them (78 stars, `bounds.py masses`), it does so from 0.954 to 0.986 R on and does not turn again. There μ exceeds the limit by at least 0.027,
and the limit exceeds μ_l by at least 0.265, 0.146 and 0.089 for l = 2, 3 and 4. So (18g) covers all of them with l_1 ≤ 7 and any l_2, and the crust and heavy pairs as well. For larger l_1 there is a second form of the condition (*from outside*, below): the least radii from two multipoles up to 12 are at most 0.961 R, the greatest ones at least 1.061 R **[numerical check of the conditions]**.

*It is needed.* In 277 of 582 random stars of layers (M/R from 0.01 to 0.41) mμ falls somewhere. The condition holds in 4106 of the 5238 combinations of a star and l_1 = 2 ... 10, and in all of these R ≥ r* and the order hold for every l_2 up to 12. Where it fails, 19 stars are smaller than some r*, three of them for l_1 = 2; in these stars mμ falls over a wide range, not only in a crust.
Causality does not replace the condition. Two stars with p = ρ - const in the core and a dilute envelope (`bounds.py slopes`; densities in any unit): with ρ = 0.5 + p inside, ρ = 0.0001 + 15p outside and M/R = 0.0983 the star is smaller than r*(B_2,B_3) = 1.1008 R; with ρ = 0.1 + p, ρ = 0.0003 + p and M/R = 0.1015 the fields of l = 2 and 3 meet at 0.9997 R with μ̂ = 0.92479, but there μ_4 = 0.92506, against (18h).

**One more layer of matter.** The next two proofs build the star up from the inside. For every r in the star the part inside r is given an outer field of its own, *that of the vacuum with the same X at r* (X/r is the acceleration of gravity). (At the surface, where p = 0, this is the outer field of the star. Inside, the mass of this vacuum is somewhat larger than m(r), because the pressure attracts as well.) With sinh σ = 1/X all these vacua are pieces of one and the same,

    σ' = 1,     W ~ 1/sinh³σ,     μ_v = (1 + coth σ)/2,     f'' - 3 coth σ f' = (l-1)(l+2) f,     horizon at σ = 0.

In the star, with z_v = tanh(σ/2), y = m/r and y_v = (1-z_v²)/2, b = (z-z_v)(1+z z_v)/(2z_v), so p ≥ 0 means z ≥ z_v, and

    μ_v - μ = (z-z_v) [(1+z z_v)/(1-z_v²) - 1/2] + a/(3X) ≥ 0,     σ' = 1 - κ,     κ = (a + 2b + y_v - y)/[X(1+X²)^(1/2)] ≥ 0.

The layer from r to r + dr therefore changes the outer fields in two ways. The slopes u_l at r fall behind by 6(μ_v-μ)u_l ds. And at equal s the new vacuum has a σ that is smaller by κ ds, so an excess that is larger by κ ds/(2 sinh²σ). From u_l' = (l-1)(l+2) - u_l² + 3 coth σ u_l, with the integrating factor W f_l², μ_l changes at a given place ŝ further in by ε_l,

    -ε_l = [2ds/W(ŝ)] {(μ_v-μ)(W f_l f_l')(r) + κ ∫ W f_l f_l'/(2 sinh²σ) dσ},     from ŝ to r,   f_l(ŝ) = 1,   ds: the layer.

*If the slopes at ŝ are u_l = l - 1 + 3μ̂ with one and the same μ̂ ≥ 0, then -ε_l rises with l and is convex in l.* For f_l = 1 + u_l(ŝ) W(ŝ) ∫ds/W + (l-1)(l+2) ∫(1/W) ∫W f_l; solved by iteration, f_l and f_l' are sums of products of l - 1 + 3μ̂ and (l-1)(l+2) with positive coefficients. For l ≥ 1 both factors are not negative, rise with l and are convex; so are their products, hence f_l f_l' and -ε_l.

The outer fields of all parts have no zero outside the horizon: the field that is regular at σ = 0 has a slope that falls with σ, to l + 2 for large σ. At the centre u_l = l - 1 lies below it, and stays below because of the two signs.

**A least third multipole in general relativity.** Let l_1 < l_2 < l_3 and let the conditions of (18g) hold for l_1. Then

    at the radius r*(B_l1, B_l2), where μ_l1 = μ_l2 = μ̂, the outer field of l_3 has μ_l3 ≤ μ̂  **[proved]**.          (18h)

So M, B_l1 and B_l2 set a least value of B_l3, that of the field with the slope u_l3 = l_3 - 1 + 3μ̂ at r*. (It is one inequality between three responses. Read in another way it sets a greatest B_l2 for given B_l1 and B_l3, and a least B_l1 for given B_l2 and B_l3.)

*Proof.* At every r in the star μ_l1 ≤ μ ≤ μ_v and μ_l1 ≤ μ_l2 by (ii) and (iii). So by (iv) the outer fields of l_1 and l_2 that belong to the part inside r meet once, at a place r̂(r) ≤ r with a value μ̂(r); by (18i) below, for the same part, μ̂ ≥ 0. Let Ψ(r) = μ̂ - μ_l3(r̂). At the surface r̂ = r*, and Ψ ≥ 0 is (18h).

One more layer changes the μ_l at r̂ by ε_l. Where all μ_l are equal, (18a) gives dμ_l/ds = 2(l-1)(μ_v-μ̂) + a term without l. So l_1 and l_2 now meet further out by dŝ = (ε_l1-ε_l2)/[2(l_2-l_1)(μ_v-μ̂)] ≥ 0, and there

    μ_l3 - μ̂ = ε_l3 - ε_l1 - (ε_l2-ε_l1)(l_3-l_1)/(l_2-l_1) ≤ 0,

because ε_l is concave. This was for Ψ = 0. If Ψ < 0, the field of l_3 is steeper at r̂, which makes -ε_l3 still larger, and the move by dŝ adds KΨ dŝ with K = 6μ_v - 2l_3 - 1 - 3(μ_l3+μ̂). So dΨ ≥ KΨ dŝ wherever Ψ < 0. Near the centre K → 5 - 2l_3 < 0 and Ψ → 0; further out K and dŝ/dr are bounded, because μ_v > μ̂. So Ψ never becomes negative. ∎

In weak gravity coth σ = 1, the second term of ε_l vanishes and r̂ = R̂. This is then a second and shorter proof of (18c).

**Radii that the outer field defines, and a short proof of their order in general relativity.** Let A_l be the radius at which the outer field of l has the slope u_l = l - 1, that is μ_l = 0. This is the slope at the centre of every star. In weak gravity it is also the slope at the surface of a uniform ball, so there A_l = R_l; in relativity the uniform
star has μ_l > 0 at its surface, and A_l < R_l. If p ≥ 0, 0 ≤ ρ ≤ ρ̄ (the density may rise outwards) and the density at the centre is finite,

    A_2 ≤ A_3 ≤ ... ≤ R  **[proved]**.                                                                             (18i)

*Proof.* N = z - X ≤ 1 and δ ≥ 0 give μ ≥ 0 in (18f), so by (18a) no μ_l becomes negative inside the star. In the outer field of the part inside r μ_l = -(l-1)/3 at the horizon, and wherever μ_l = 0 it rises, μ_l' = 2(l-1)μ_v. So μ_l = 0 at exactly one place, A_l(r) ≤ r. A further layer moves this place, in s, by

    dŝ_l = -ε_l/[2(l-1)μ_v(A_l)],     with u_l(ŝ) = l - 1 in ε_l.

This depends on l and A_l alone, one closed equation for each multipole as in (16). For given A_l it rises with l, because f_l and f_l'/(l-1) are sums of products of l - 1 and l + 2 with positive coefficients. At the centre all A_l/r tend to 1, and differences die out there, d(dŝ_l/ds)/dŝ_l → -(2l+1): so two solutions cannot start in the wrong order.
Nor can they cross into it, because where two of them are equal the higher multipole has the larger rate. ∎

(For l = 1 a constant solves (18) IR, so u_1 = 0 and μ_1 = 0 everywhere. A_l is the place where the fields of l = 1 and l meet, and (18i) is (18h) with l_1 = 1. The order of the A_l also follows from (20) IR and from their order in the uniform star.)

**The chain.** Where μ_l2 = 0, at A_l2, μ_l1 ≥ 0 by (18i). So the outer fields of l_1 and l_2 meet further out than A_l2, with μ̂ ≥ 0. Where they meet the next multipole has μ_l3 ≤ μ̂, so l_2 and l_3 meet still further out. Hence

    A_2 ≤ A_3 ≤ r*(B_2, B_3) ≤ r*(B_3, B_4) ≤ ... ≤ R,                                                             (18j)

the r* as far as the condition holds for the lower multipole of the pair. The outer field of l is known from M and A_l. So with the A_l in place of the R_l all three statements of weak gravity hold in general relativity: the order, the least radius from two of them, and the least value of a third.

*The same condition from outside.* Let mμ have a single maximum and the density vanish at the surface. Then the condition on μ_l1 can be replaced by one on B_l1 and B_l2 alone: r* must be smaller than the greatest radius of l_1. For beyond the maximum μ - μ_l1 can change its sign only from plus to minus. Either it does not, and (18g) and (18h) hold; or it does, at r_c, D(R) < 0, and R lies beyond that greatest radius,
so R ≥ r* too. (18h) holds also then: for r > r_c w can only change from plus to minus in the star. Add the layers one by one. A place r̂(r) < r with μ_v > μ̂ cannot appear on the way: inside, a pair of such places would begin as a double zero of w, which is a maximum of w, and a further layer lowers w; and at r̂ = r it cannot enter, because w falls there. So if r* exists with μ_v > μ̂,
r̂(r) exists for every smaller r, and the proof of (18h) applies **[proved]**.

*Checks* (`bounds.py slopes`, `masses`, `rising`). In the 4106 combinations B_l3 is at least 1.00003 times its least value, for all l_2 < l_3 up to 12; where the condition fails, 0.84 of it occurs. The A_l rise with l in all 582 random stars, also where the condition fails (least step of ln A_l 3.7e-5), and in the 60 stars of `interior-response` whose density rises outwards somewhere (4.7e-4, M/R up to 0.40).
Wherever two fields meet, μ̂ is at least 0.0018. The formula for ε_l agrees with the direct difference of two vacua within 1e-6, the identities of the vacuum with the same X hold within 1e-10 (tests). Programs written separately, with integrations of their own and not stored here, found no violation of (18g), (18h) or (18i) in several hundred thousand random stars and in their inner parts either.
For the nuclear stars of 1.4 solar masses B_4 is 1.063 to 1.099 times the least value from B_2 and B_3 (1.054 to 1.132 for 1.0 to 2.0 solar masses), for the pairs 1.087 to 1.127. For them (18c) with the relativistic R_l, which is only numerical, is sharper (1.043 to 1.083); for gravastars (18h) is (RESULTS, section 10).

## 11. High multipoles  [proved]

**Statement.** Let a static perfect-fluid star with ρ, p ≥ 0 and bounded density reach up to R, that is, every shell R - ε < r < R contains matter. Then R_l → R for l → ∞. With z_s = (1 - 2M/R)^(1/2)

    ρ(R) = ρ_s > 0:                         (2l+1) ln(R/R_l)/z_s → ln(ρ̄/ρ_s),                                     (19)
    ρ = ρ̄ κ s̃ⁿ, s̃ = proper depth/R:         (2l+1) ln(R/R_l)/z_s = n ln(2l+1) - ln[κ Γ(n+1)] + o(1).               (20)

*Proof.* Compare W, f, u of the star (section 11 IR) with W₀, h, v of the vacuum of the same mass, continued inwards with h ~ U, the field without a body. Then

    [h W f' - f W₀ h']' = (W - W₀)(f'h' + Λ f h),     Λ = (l-1)(l+2).                                             (21)

Near the surface W < W₀: from (19) IR (ln W₀/W)' = -8πr²ρ/X up to terms with the integral of ρ over the depth, which are smaller by a factor of the order of the depth. Within a fixed depth s₁ (ln W)' is bounded, so by (18) IR both u and v lie
between √Λ - K and √Λ + K, and f, h (1 at the surface) behave like e^(-(√Λ ± K)|s|). Integrate (21) from the depth s₁ to the surface, where W = W₀. All contributions have one sign, those from depths between ε and 2ε < s₁ amount to at least
c(ε) e^(-4ε(√Λ+K)) with c(ε) > 0, because there is matter above them, and the term at s₁ is at most C √Λ e^(-2s₁(√Λ-K)). For large l the first wins: v - u ≥ c' e^(-4ε√Λ(1+o(1))). For the uniform star with the radius R_l, whose surface lies at the
depth s_l = ln(R/R_l)/z_s in the vacuum field, the same identity gives v - u ≤ C Λ e^(-2 s_l √Λ (1-o(1))). Hence s_l ≤ 2ε + o(1) for every ε. In the other direction (21) gives B_l ≤ C Λ R^(2l+1), so limsup R_l ≤ R. For the rates insert
ln(W₀/W) = 6 z_s ∫(ρ/ρ̄) d|s| and f, h ~ e^(-√Λ|s|) into (21). ∎

*Consequences.* (a) The static responses of high multipoles measure the radius of the star (the A_l of (18i) tend to R too: between A_l and R_l μ_l rises from 0 to less than μ_v at a rate of at least (2l-2)z(R_l) per unit of s), and then the density at its surface or, if that vanishes, the exponent n of the envelope, without an equation of state. (b) High multipoles know nothing of the core, see (21c). (c) So information about the
interior sits in the low multipoles, and the pairs of this study are possible because there are few of them.

**How deep a multipole reaches.** Let two stars of the same mass be equal outside r_c, that is down to the depth s_c = ∫dr/(rz) from r_c to R. There W is the same, so W (f_1' f_2 - f_1 f_2') does not change from r_c to R, and

    [u_l - u_l'](R) = [u_l - u_l'](r_c) · W(r_c) f_1(r_c) f_2(r_c) / [W(R) f_1(R) f_2(R)].                       (21a)

If the density does not exceed the mean density inside, u_l ≥ l-1 (section 10), so both f fall inwards at least like e^(-(l-1)s). Hence, whatever is done with the matter inside r_c, as long as its mass and the pressure on it stay,

    |u_l - u_l'|(R) ≤ |u_l - u_l'|(r_c) · [W(r_c)/W(R)] e^(-2(l-1)s_c);     weak gravity: |μ_l - μ_l'| ≤ (m_c/M)² (r_c/R)^(2l-5).     (21b)

Two solutions of (18a) keep their order from r_c to R. So the extreme cores give the exact range of B_l: a uniform one, with μ_l = 0 at r_c in weak gravity and slightly more in relativity, and a point mass, with μ_l = 1; the densest core possible in general relativity, surrounded by vacuum, has slightly more. `bounds.py reach` integrates both.

In the other direction: *the depth at which two stars begin to differ can be read from the high multipoles.* Let s_c be this depth, and let the difference of the two W keep one sign in a layer below it, however thin, as it does for matter whose law is piecewise analytic. The estimate used in the proof above, now below r_c, gives
|u_l - u_l'|(r_c) ≥ c(ε) e^(-ε(2l+1)) for every ε > 0. With (21a)

    ln|B_l/B_l' - 1|/(2l+1) → -s_c     (l → ∞)  **[proved]**.                                                      (21c)

Two Newtonian bodies of layers, equal outside 0.7 R, give for l = 2, 8, 32, 128 the values -0.475, -0.407, -0.373, -0.361 and between l = 64 and 128 the rate -0.35684, against ln 0.7 = -0.35667 **[numerical]**. (Without the assumption on the sign this is the local form of the theorem of Borg and Marchenko, Simon 1999; for coefficients with jumps Eckhardt et al. 2013.)

## 12. Any static perfect fluid  [proved]

For a sphere r outside the matter let u_l be the logarithmic derivative that belongs to B_l there. As a function of Λ, u is the Weyl function of a string with W > 0:

    u(Λ) = ∫ Λ/(Λ + σ) dμ(σ) + bΛ,   dμ, b ≥ 0;     [u_i - u_j]/(Λ_i - Λ_j) = ∫W f_i f_j ds / [W₀ f_i(0) f_j(0)].     (22)

(u(0) = 0, because Λ = 0 is solved by a constant.) So the matrix of divided differences of the u_l is positive semidefinite for every static perfect fluid, whatever its density does, and measured B_2 ... B_L are possible with a radius r only if a
measure μ exists: a linear programme. Its result is twofold (`bounds.py radius`): a least radius, and, if the radius is known, a range for the next multipole. These bounds hold without any assumption on the density, and they are weak: at known radius B_2 allows
a B_3 of 2 to 4 times the true value and in most cases does not fix its sign. The strong statement, the order of the radii, comes from ρ ≤ ρ̄.

**As a test in measurable numbers.** The least Λ_3 for given Λ_2 is that of the uniform star. In Newtonian gravity

    Λ_3 ≥ 0.05 · 2^(7/5) Λ_2^(7/5) = 0.1320 Λ_2^(7/5),

and in relativity, within 1.2e-5 for M/R between 0.02 and 0.42,

    ln Λ_3 ≥ F(ln Λ_2) = (7/5) ln Λ_2 + ln(0.05·2^(7/5)) + Σ_k q_k Λ_2^(-k/5),     q = 0.193051, 0.223860, -0.026420, 0.184023, -0.099614, 0.012613.      (23)

D = ln Λ_3 - F(ln Λ_2) ≥ 0 is the null hypothesis "a fluid at rest". Its variance is σ_3² + F'²σ_2² - 2F'ϱσ_2σ_3 with the correlation ϱ; F' = 1.36 to 1.39 for nuclear stars, and since the bound is reached at the edge of the null hypothesis, the usual
one-sided mixture ½δ_0 + ½χ²_1 applies to the likelihood ratio. With the measured λ_l = Λ_l M^(2l+1) the mass enters through dD/d ln M = -(7 - 5F') only, -0.05 to -0.2: the test hardly needs it. D < 0 excludes a static fluid; D ≥ 0 proves nothing.

## 13. Rigidity  [proved, Newtonian, uniform density]

An incompressible solid of uniform density and shear modulus μ: with s' = stress - (ρgU - ρφ) 1 the equation of equilibrium is div s' = 0, gravity enters at the surfaces only, and the displacement is a sum of four powers of r. For a sphere
that is solid throughout (Kelvin)

    k_l = k_l(fluid) / {1 + [(2l² + 4l + 3)/l] μ/(ρgR)}:                                                         (24)

the low multipoles are suppressed most, all R_l fall and R_3/R_2 rises. For a fluid sphere with a solid shell the 5 × 5 system of `newton.py` gives both signs. Rigidity therefore can break the order of the radii, but only by little: the smallest values of ln(R_(l+1)/R_l) for
all thicknesses and all μ are -0.0038, -0.0091, -0.0097, -0.0088 for l = 2, 3, 4, 5 **[numerical]**. A violation of more than one per cent needs something else than a solid shell of this kind. A solid core of the same density as the fluid around it changes nothing at all.

## 14. A finite conversion time  [numerical]

Between slow (τ = ∞) and rapid conversion (τ = 0) the interface obeys e^(-ν) t [V] = Δp [1/(ρ+p)] sτ/(1 + sτ), linear relaxation with s = -iω. Static fields do not depend on τ (section 1). At ωτ ~ 1 the resonances are damped by the conversion, with widths up to
the order of the frequency for the mode of the interface. Two ways lead from the two modes at τ = ∞ to the two at τ = 0: for small cores the lower mode becomes the strong one, for large cores the upper one. The sequences are separated by a star and a time τ at which both modes
coincide in one point of the complex plane; there the response has a double pole. For c_s = 1 in both phases, jump 2.6 and h_c = 0.1157: core radius 0.653 R, ωτ = 1.38.
