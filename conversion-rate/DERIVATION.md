# Theory

Units and conventions are those of `hidden-structure/DERIVATION.md`: G = c = M = 1, fields vary as e^(st) with s = -iω, so Im B(ω) ≥ 0 means loss. B(s) is the response of the star to a tide of multipole l = 2, B₀ = 18 Λ₂ its static value,
w₀ = R^(-3/2), and [q] is the jump of q at the boundary of two phases, light minus dense, for q = 1/n and similar quantities that fall with density. Numbers in brackets are equations of this file.

Statements are marked **[proved]**, **[proved, Newtonian]**, **[proposed]** (argument given, a step not proved, tested numerically), **[numerical]** or **[estimate]** (physics input known to a factor or worse).
Assumed throughout: a stable star without rotation, shear stress and magnetic field, one velocity for all matter (no superfluid), l ≥ 2, and small displacements unless stated otherwise.

*What can take time.* Matter in equilibrium follows p(ρ), with the sound speed c_e, and at the pressure p_t one phase replaces the other. If reactions need time, a displaced element is stiffer than that and the boundary lags behind:

    -Δp = ρ [c_e² + a(s)] ∇·ξ,        converted mass per area = c(s) × (what equilibrium asks for).                                                      (1)

Reactions, diffusion and heat conduction only destroy free energy. So a(s)/s and [1/c(s) - 1]/s are positive-real functions (real part ≥ 0 for Re s > 0), and a(0) = 0, c(0) = 1. Bulk viscosity ζ is a = sζ/ρ, a reaction with
the relaxation time T is a = a_f sT/(1 + sT), a boundary with the conversion time τ has c = 1/(1 + sτ). *Slow* conversion is c = 0, *rapid* c = 1.

## 1. Slow tides: how much any reaction can take away

### 1.1 The response as a sum over losses  [proved, Newtonian]

Let ⟨η, ξ⟩ = ∫ρ η·ξ, let C(η, ξ) be the energy of a displacement of matter in equilibrium (it depends on δρ = -∇·(ρξ) only) and p = ∇(r^l Y) a tide of unit size. With (1) the equation of motion is, for every test displacement η,

    s²⟨η, ξ⟩ + C(η, ξ) + A_s(η, ξ) = ⟨η, p⟩,     A_s(η, ξ) = ∫ρ a(s) (∇·η)(∇·ξ) + ∮ s𝓡(s) j_η j_ξ,     B(s) = N⟨p, ξ⟩,                              (2)

N = 4π(l+1)(l+2)/[(l-1)l(2l+1)]; j is the mass that converts per area and 𝓡 the resistance of the boundary, force over rate. Take η = ξ*: B*/(Ns) = s⟨ξ*, ξ⟩ + C/s + A_s/s has a positive real part for a stable star (C ≥ 0). Hence s B(s) is
positive-real, and

    B(s) = (2/π) ∫₀^∞ ω Im B(ω) dω/(ω² + s²).                                                                                                             (3)

Three moments of Im B do not depend on the reactions, apart from the second statement on S₋₁:

    S₁  = (2/π)∫ω Im B dω    = N⟨p, p⟩,          because ∇·p = 0 and p has no jump: at large s the reactions do not notice the flow p/s²;
    S₀  = (2/π)∫Im B dω/ω    = B₀;
    S₋₁ = (2/π)∫Im B dω/ω³   = N K(0),            K(s) = [B₀ - B(s)]/(N s²) = ⟨ξ_s, ξ(s)⟩.                                                                  (4)

Here ξ_s is the flow that brings the static state about without compressing any element and without conversion: ∇·ξ_s = 0, j = 0, matter moves with its equipotential surface. It exists for every star without shear stress (hidden-structure, section 1).
(Where the density is constant, every flow without divergence would do; there the one with the least kinetic energy is meant.)
*Proof of (4).* A_s(ξ_s, ·) = 0. So C(ξ_s, η) = ⟨p, η⟩ and, with η = ξ_s in (2), s²⟨ξ_s, ξ⟩ + C(ξ_s, ξ) = C(ξ_s, ξ_s). Then B₀ - B(s) = N C(ξ_s, ξ_s - ξ) = N s²⟨ξ_s, ξ⟩. ∎

*K(s) ≤ K_s ≡ ⟨ξ_s, ξ_s⟩ for every real s > 0.* Put η = ξ_s - ξ in (2) and use C(ξ_s, η) = ⟨p, η⟩: s²⟨ξ_s - ξ, ξ⟩ = C(ξ_s - ξ, ξ_s - ξ) + A_s(ξ, ξ) ≥ 0. So ⟨ξ, ξ⟩ ≤ ⟨ξ_s, ξ⟩ = K, and with Cauchy and Schwarz K² ≤ K_s⟨ξ, ξ⟩ ≤ K_s K. ∎

### 1.2 Two flows, and what the ω² term of a tide tells  [proved, Newtonian]

The static state can be reached by many flows; they differ by *trivial* flows τ, which move matter without changing the density: ∇·(ρτ) = 0, C(τ, ·) = 0, ⟨p, τ⟩ = 0. Two of them matter:

* ξ_b, irrotational, orthogonal to all trivial flows, with the least kinetic energy. Matter in equilibrium at every moment takes it: K = K_b ≡ ⟨ξ_b, ξ_b⟩.
* ξ_s = ξ_b + τ_s, volume-preserving. If all matter reacts at *some* finite rate, however slow or fast, then K(s) → K_s for s → 0, because in a slow enough tide friction, not inertia, decides which flow matter takes.

So the conservative ω² term of a tide, -dB/ds² at s = 0, is N K_s for every law with finite rates and says nothing about the rates. (If only a part of the star reacts, K(0) lies between K_b and K_s.) The first term that knows a rate is Im B, ∝ ω³ if all resistances and relaxation times are finite, ∝ ω^(7/2) if diffusion limits the conversion
at a boundary. Both K_b and K_s follow from the density profile alone; the difference κ = K_s - K_b = ⟨τ_s, τ_s⟩ is what reactions have to work with.

### 1.3 Limit for all friction up to a frequency  [proved, Newtonian]

**Theorem 1.** For every star without shear stress, whatever reactions take place in it at whatever rates, and for every ω₁ with 2ω₁² < Ē ≡ S₁/B₀,

    ∫₀^ω₁ Im B dω/ω³  ≤  (π/2) cap/(1 - 2ω₁²/Ē),        cap = N K_s - B₀²/S₁.                                                                               (5)

*Proof.* Let dm = (2/π) Im B dω/ω ≥ 0, L the integral of dm/ω² below ω₁ and m₀ that of dm; m₀ ≤ ω₁² L. Above ω₁, by Cauchy and Schwarz, ∫dm/ω² ≥ (∫dm)²/∫ω²dm ≥ (B₀ - m₀)²/S₁ ≥ B₀²/S₁ - 2ω₁² L/Ē. The two parts add up to S₋₁ = N K(0) ≤ N K_s,
hence L ≤ cap + 2ω₁² L/Ē. ∎

cap is a small number: N K_s and B₀²/S₁ are both close to B₀/ω_f². For the n = 1 polytrope they differ by 2.7 per cent. Buoyancy modes are included: a star whose composition is frozen has no friction, but its g modes take energy out of a tide one
after the other, and (5) limits what those below ω₁ can take together.

### 1.4 Limit at one frequency  [proved, Newtonian, leading order in ω; for boundaries at every frequency]

For ω ≪ w₀ write ξ = ξ_b + τ. Equation (2) with a trivial test flow τ' and A_s(·, ξ_s) = 0 gives

    ⟨τ', τ⟩ + A_s(τ', τ - τ_s)/s² = 0     for every trivial τ',        z ≡ (K - K_b)/κ = ⟨τ_s, τ⟩/⟨τ_s, τ_s⟩.                                                     (6)

**Theorem 2.** Let Y be the largest value of Re a/|Im a| in the star, and of Re s𝓡/|Im s𝓡| at its boundaries, at the frequency ω. (If reactions act from place to place, as diffusion does: the largest value of Re A_s(δ*, δ)/|Im A_s(δ*, δ)|.) Then

    |z|² ≤ Re z + Y Im z,        0 ≤ Im z ≤ [Y + (1 + Y²)^(1/2)]/2.                                                                                          (7)

*Proof.* Put τ' = (τ - τ_s)* in (6) and δ = τ - τ_s; with s² = -ω² this is ⟨τ*, τ⟩ - κz = A_s(δ*, δ)/ω². The imaginary part is κ Im z = |Im A_s(δ*, δ)|/ω² ≥ 0, the real part ⟨τ*, τ⟩ = κ Re z + Re A_s(δ*, δ)/ω² ≤ κ(Re z + Y Im z).
Cauchy and Schwarz give κ²|z|² = |⟨τ_s, τ⟩|² ≤ κ⟨τ*, τ⟩. ∎

| friction by | Y | Im z at most |
|---|---|---|
| bulk viscosity; a boundary with a constant resistance | 0 | 1/2: z lies in a half disc |
| anything limited by diffusion, a ∝ s^(1/2) | 1 | 1.207 |
| relaxing reactions | largest ωT | larger than 1 only if ωT > 0.75: matter then stores energy like a spring, and buoyancy modes begin to form |

The value 1/2 is reached: by the viscosity ζ ∝ ρ³ [U - (rV)']/(ρ'² U), with U, V the radial and tangential parts of τ_s, which makes τ a multiple of τ_s. (It is positive if the density is nowhere above the mean density inside the same radius.)
In words: the friction is largest if the *flow* relaxes in about one period. With ω_g² for the stiffness of the matter over its inertia this means ωT ≈ (ω/ω_g)², so the reactions are then much faster than the tide. Even in this case the loss is that of a flow of the "mass" κ/2, not of the tidal bulge as a whole.

*All frequencies together.* By (6) the function (1 - z)/s is positive-real, and for real s > 0 one has 0 ≤ z ≤ 1. Hence

    (2/π) ∫₀^∞ Im z dω/ω = z(0) - z(∞) ≤ 1.                                                                                                                (7a)

To leading order in ω₁ all friction below ω₁ therefore obeys ∫₀^ω₁ Im B dω/ω³ ≤ (π/2) N κ. Theorem 1 is the version without the words "to leading order"; its cap exceeds N κ by N K_b - B₀²/S₁.

*How far (7) carries.* What (6) leaves out is of relative order (ω/w₀)². In Newtonian polytropes bulk viscosity reaches Im z = 0.52 at 0.1 w₀, 0.58 at 0.2 w₀, 0.70 at 0.3 w₀ and 2.1 at 0.5 w₀ (`tide.py finite`, largest of five profiles). So (7) is a statement on tides up to about 0.1 w₀, and Theorem 1 is the one to use above.

*A density jump alone*, all other matter being in equilibrium, has a one-dimensional set of flows that count. With κ replaced by the part κ_J that conversion at the jump can supply, (6) gives

    z = 1/[1 + s/(τω_g²)],                                                                                                                                 (8)

ω_g² being the stiffness of the boundary over the mass that has to flow when it converts. In a slow tide all of Im B(ω) of a jump thus follows from κ_J, ω_g and the time τ.

**Boundaries at any frequency.** Let conversion at boundaries be the only friction and let B_slow(ω), B_rapid(ω) be the responses *at the same frequency* with c = 0 and c = 1 at all of them. Then z = (B - B_rapid)/(B_slow - B_rapid) obeys (7) exactly, at every ω below the lowest line of the star with slow conversion.
*Proof.* Let L = C - ω²⟨·,·⟩, and V₀ the flows without conversion that are irrotational in every layer (circulation within a layer is not excited). On V₀ L is positive below the lowest slow line. By (2), u = ξ - ξ_rapid and δ = ξ_slow - ξ_rapid are L-orthogonal to V₀. Every such w is v₀ + τ with v₀ in V₀ and τ trivial, and
L(w, w) = -L(v₀, v₀) - ω²⟨τ, τ⟩ < 0. So (w', w) = -L(w', w)/ω² is an inner product on these flows, B - B_rapid = N ω²(δ, u), and (2) becomes (w', u) + A_s(w', u - δ)/s² = 0: this is (6) with δ for τ_s and u for τ, and the proof of (7) applies. ∎
For a single jump it says z = 1/[1 - c/((1 - c)F)] with the function F of section 4 taken for static fields outside. There F is real at real frequencies, in general relativity as well, so a constant resistance puts z on the circle |z - 1/2| = 1/2 at *every* frequency; (8) is the limit ω → 0. (Tests: `layers.py`, 7200 cases of bodies with two boundaries of different resistance, obeyed to 1e-10; `tide.py jump` for one boundary in relativity.)

### 1.5 General relativity  [proved to leading order in ω; the limit (9) at finite ω₁: proposed]

*What stays the same.* Two flows that bring about the same static state differ by a trivial flow τ, which changes neither density nor pressure nor the geometry of space: D·(w𝒩τ) = 0 with w = ρ + p, the lapse 𝒩 and the covariant derivative D in the space of the star.
Baryons are conserved, so friction still depends on A_s(τ - τ_s, τ - τ_s) alone, with rates measured locally, s/𝒩. Hence (6), and with it (7) and (7a), hold with a form T(τ', τ) in the place of ⟨τ', τ⟩, *provided that T is positive*. This is where gravity could interfere.

*What changes.* The part of the action with two time derivatives, counting the shift β as one, is

    ½∫√γ (w/𝒩)|ξ̇ + β|² + (1/16π)∫√γ 𝒩 (K_ij K^ij - K²),        K_ij = (ḣ_ij - D_iβ_j - D_jβ_i)/(2𝒩),

and the gravitational term has no definite sign. For the difference of two flows ḣ = 0, and the momentum constraint gives the shift that belongs to τ: circulating matter drags the frames along, but only where it moves, β = -(16πwr²/[l(l+1)]) τ̇_r dr for even parity. What remains is

    T(τ, τ) = ∫√γ (w/𝒩) [ |τ|² - (16πwr²/[l(l+1)]) τ_n² ],        τ_n: radial part of τ.                                                                     (9a)

**Statement.** T(τ, τ) > 0 for every trivial flow τ ≠ 0 with l ≥ 2 in every static star.

That the kinetic energy is positive for all perturbations of a static star is known: Prabhu, Schiffrin and Wald (2016), Theorem 1, who also move the slices of constant time. What is needed here is the explicit form (9a) for trivial flows and its meaning for friction. For this case a direct proof is short.

*Proof.* Another time coordinate, t → t + λ(x), adds 𝒩²∇λ to the shift and leaves τ and ḣ = 0 as they are; the change of the lapse multiplies the energy constraint, which the difference of two flows fulfils trivially. The kinetic form does not notice: what is linear in λ vanishes by the momentum constraint,
and the quadratic part, ½∫√γ w𝒩³|∇λ|² + (1/16π)∫√γ (S_ij S^ij - S²)/𝒩 with S_ij = 𝒩²D_iD_jλ + 𝒩(D_i𝒩 D_jλ + D_j𝒩 D_iλ), adds up to zero after two integrations by parts with 𝒩R_ij = D_iD_j𝒩 + 4π𝒩(ρ - p)γ_ij and D²𝒩 = 4π𝒩(ρ + 3p).
Now choose λ so that the new shift has no divergence: D_i(𝒩²D^iλ) = -D·β. This is a linear elliptic equation with a source inside the star and with 𝒩² between two positive numbers. It has exactly one solution that vanishes far away; it falls as r^-(l+1), so that no surface terms appear. With K = 0 the form is a sum of squares,
T = ∫√γ (w/𝒩)|τ + β|² + (1/8π)∫√γ 𝒩 K_ij K^ij per s². If it vanishes, then D_iβ_j + D_jβ_i = 0; such a field that vanishes far away is zero everywhere, and then τ = 0. ∎

So a slow tide does not know in general relativity either how fast reactions are, and what they can take is limited by κ = T(τ_s, τ_s), a number that follows from the density profile.

*In numbers.* A trivial flow is given by a function ψ(r) that vanishes at the centre and the surface, e^(λ/2) r² w𝒩 τ^r = ψY. Then T is one integral over ψ² and ψ'², and friction by a(s) is A_s(ψ, ψ) = ∫ a ρ'² ψ²/(r² e^(λ/2) w³ 𝒩) dr. `flows.py` solves this by finite elements, without the solver that is used elsewhere.
κ agrees with that solver in 55 stars to 0.2 per cent or better, in the smooth ones to 2e-5. For 75 given bulk viscosities the complex z of (6) agrees with the full equations to 0.0011 at 0.02 w₀ and to 7e-5 at 0.005 w₀: the difference falls as ω², as it should. The dragging takes away up to about half of the radial inertia;
without it κ would be wrong by -31 to +173 per cent. The two integrations by parts are tested there as well.

*What is not proved* is a limit at finite ω₁ like Theorem 1. The gravitational field outside contributes real terms of relative order (ωR)² to B, so B₀²/S₁ has to be taken from the
f and p modes of the star, S₀ = Σb/ω², S₁ = Σb instead of B₀ and N⟨p, p⟩:

    cap = N κ + Σ b/ω⁴ - S₀²/S₁,        N κ = lim [B_e(s) - B_i(s)]/s²,                                                                                     (9)

B_e for matter in equilibrium and B_i for matter that is not compressed and keeps its phase. For M/R → 0 this is (5). Tests: section "disc" and "whole" of `tide.py`.

### 1.6 In an inspiral

For a circular orbit the energy lost in body A changes the phase of the gravitational waves by

    dφ/dlnω = -(75/(1024·18)) m_A²/(m_B M_t) Im B(ω),        ω in units of 1/m_A inside B.                                                                    (10)

(Loss of energy per time: ω Im λ [3m_B/(2r³)]² with λ = B m_A⁵/18; balance with the luminosity (32/5)η²(M_tΩ)^(10/3).) The other body adds its own term. The phase ψ of the Fourier transform follows from d²ψ/dω² = ω⁻² dφ/dlnω. A constant tidal delay, Im B ∝ ω, is what the published *dissipative tidal deformability* Ξ describes, Im B = 18 ω m Ξ;
for equal masses (10) then gives the published phase -(225/4096)(1/η)Ξ u³ ln u, u³ = M_tω/2. So friction by bulk viscosity obeys, at every frequency at which the tide is slow,

    Ξ ≤ N κ ω/36.                                                                                                                                          (11)

## 2. How fast a boundary can convert

### 2.1 The law of the boundary

Let the pressure at the boundary rise by Δp. In equilibrium the column of N = Δp/(gμ) baryons per area would convert (g: local acceleration of gravity, μ: energy per baryon, the same on both sides). After N baryons the pressure at the boundary exceeds p_t by Δp - gμN, and
one more baryon that crosses gains the free energy A = (Δp - gμN)[1/n]. If the boundary passes A/ℛ baryons per area and time,

    c(s) = 1/(1 + sτ),        τ = ℛ/(gμ[1/n]) = ℛ/(gμ²[1/w]),        s and τ in the time of an observer at the boundary.                                       (12)

ℛ may depend on s. What the baryon has to do one after the other adds up: ℛ = ℛ_interface + ℛ_flavour + ℛ_heat + … The composition part of this law (diffusion of lepton number or strangeness) is in Zhang 2026.

### 2.2 Resistances  [estimate]

*Arrival.* Quasi-particles hit an area at the rate p_F²/(4π²ħ³) per unit of time and of free energy, spin included. If the part 𝒯 of them passes,

    ℛ_interface = 4π²ħ³/(p_F² 𝒯),        τ = τ_S/𝒯,        τ_S = (4/3)(p_F c/μ)(c/g)/(1 - n₁/n₂).                                                          (13)

This is the resistance of a point contact (Sharvin). It counts the drop of the chemical potential from far to far. If matter near the boundary is in local equilibrium, a boundary where every particle passes that the narrower Fermi sphere admits has less, ½[1 - (n₁/n₂)^(2/3)] of it by a formula for metals,
0.15 to 0.28 for the stars here. So τ_S is a scale, good to a factor of about seven, not a limit. A mass current carried by a condensate on both sides would not be bound by it.

*Pauli blocking.* If one neutron becomes three quarks, all three need an empty state within the temperature T or the affinity A of the Fermi surface. The forward minus the backward rate of a process with four fermions is ∝ A(A² + 4π²T²), so 𝒯 ≈ (A² + 4π²T²)/(3E₀²); the energy E₀ stands for
the unknown matrix element and is varied from 30 to 300 MeV.

*Flavour.* A neutron that enters three-flavour quark matter brings one unit of K = (n_d - n_s)/2, which diffuses away (constant D) and is removed by weak reactions (rate Γ): μ_K = J/[χ(D(s + Γ))^(1/2)], χ = dn_K/dμ_K, so

    ℛ_flavour = 1/{χ [D(s + Γ)]^(1/2)}.                                                                                                                    (14)

If both phases can hold K, k₁ and k₂ units per baryon in equilibrium, it diffuses away on both sides of the boundary at once, and one law holds for both directions of the conversion:

    ℛ_flavour = (k₁ - k₂)² / Σᵢ χᵢ [Dᵢ(s + Γᵢ)]^(1/2).                                                                                                     (14a)

The better conductor decides. For two-flavour quark matter it is the electron fraction that differs between the phases, and the same form holds (Zhang 2026).

*Heat.* The latent heat T ΔS per baryon has to be conducted away: ℛ_heat = T ΔS²/(κ_T C s)^(1/2), counted here for the lighter side alone.

### 2.3 Strong oscillations of a blocked boundary

At T = 0, 𝒯 grows as A²: the friction is nonlinear. With A(t) = A₀[sin ωt - y(t)] and y the converted part, dy/dt ∝ A³. For weak conversion the first harmonic of sin³ is ¾, so

    c ≈ i A₀²/(4E₀² ωτ_S).                                                                                                                                 (15)

## 3. The free energy of a moving boundary  [proved for steady fronts]

Alford, Han and Schwenzer (2015) derived the speed of the boundary between nuclear and strange quark matter from the diffusion of strangeness behind it, and from it the damping of r modes. First let the boundary move into neutron matter. Let a = n_K/n_Q be the K charge per baryon behind it, a* its value at the boundary, χμ_K = n_K, and

    ε = χ Δμ/n_Q,        Δμ = μ_n - μ_Q:  what a baryon gains if it becomes quark matter in equilibrium, at the pressure of the boundary.

They ask that quark matter as it is at the boundary, with a = a*, be favoured over nuclear matter: a*²/2 ≤ ε, their (35) to (39); then they let the boundary move at the speed that belongs to the equality. The condition is necessary, but the equality cannot be reached.

**Statement.** Let every converted baryon bring k units of K beyond what the new phase holds in equilibrium (k = 1 for a neutron and quark matter with as many s as d quarks). In every steady front with a flux law -D a' (D > 0) and reactions that lower the free energy, the heat produced per converted baryon by diffusion and reactions is exactly

    k a* - a*²/2        in units of n_Q/χ.                                                                                                                 (16)

*Proof.* Behind a front of speed v, D a'' - v a' - r(a) = 0 with a(∞) = 0 and -D a'(0) = v(k - a*): of the k units, a* stay with the baryon and the rest diffuses away. Per volume, diffusion produces the heat D a'² and the reactions a r(a), both ≥ 0, in units of n_Q²/χ. Multiply by a and integrate over the matter behind the front:
∫[D a'² + a r(a)] = -D a*a'(0) + v a*²/2 = v[a*(k - a*) + a*²/2]. ∎ (χ and n_Q are taken as constant. Without this the heat is μ_B* + kμ_K* - μ_Q, by the balance of free energy between the boundary and the matter far behind it.)

So the second law asks for **k a* - a*²/2 ≤ ε**, the condition that a neutron as such, with its K charge, can enter the matter at the boundary: μ_n ≥ μ_B* + μ_K*. With a*²/2 = ε the front produces (2 - a*)/a* times as much heat as the free energy that drives it; near coexistence, where a* → 0, this has no limit.
The true boundary value is a* ≈ ε, not (2ε)^(1/2), and less if the interface itself resists.

*The way back.* When the pressure falls, quark matter turns into nuclear matter, which holds hyperons and lacks K at the boundary. In the published calculation this half of the cycle supplies most of the friction (their (A15)), from the same kind of condition, a*²/2 ≤ ε (their (55), (56)).
Statement and proof hold as they stand, with D, r, χ of nuclear matter and k for the missing charge: a* ≈ ε/k instead of (2ε)^(1/2). (They use k = 1/3. That mixes two ways of counting: their K of nuclear matter (45) differs from that of quark matter (25) by ⅔ of the baryon number.
Counted alike, matter with the part x of neutrons, the rest protons and Σ⁻, has k = (1 + x)/2, close to 1 if hyperons are few. Their flux condition (28) has n_N/n_Q in the place of k; for small a* this is the same statement for the speed relative to the neutron matter.) In weak oscillations K diffuses on both sides at once, and
(14a) covers both halves; with the published ratios of D and Γ the nuclear side adds 1 to 10 per cent to the friction.

*Consequences.* (a) The speed of the boundary is analytic at ε = 0. For slow changes, ω ≪ Γ, and without resistance of the interface it is v = ε(DΓ)^(1/2); this is (14). The published law, v ∝ ε^(1/2) at small ε, makes the boundary infinitely responsive to infinitesimal oscillations: *rapid* conversion for weak vibrations. With the correct one conversion is
*slow*, not because the law is analytic but because its coefficient is small (section 2). (b) The friction by which r modes were predicted to stop growing at amplitudes of the order of 1e-10 comes from that square root.

## 4. Lines at every rate

Here the star has one density jump and all other matter is in equilibrium; there is no crust and no buoyancy next to the jump.

### 4.1 One function of the star  [proved]

At the frequency z the equations of a star with a density jump contain c(s) in one row only, the condition at the jump, and linearly: row = (1 - c)·row(slow) + c·row(rapid). With the outgoing wave outside, the determinant is D = (1 - c) D_slow(z) + c D_rapid(z). So the lines for *every* kinetics solve

    c/(1 - c) = 1/(sτ(s)) = F(z) ≡ -D_slow(z)/D_rapid(z),        s = -iz.                                                                                     (17)

F belongs to the star: its zeros are the slow lines, its poles the rapid ones. What is known about the kinetics enters on the left, what is known about the star on the right. Two lines coincide where d[1/(sF)]/dz = 0 for a constant τ. (Reactions elsewhere in the star would change F, and several jumps need a determinant instead of one function.)

### 4.2 Between two slow lines there is one rapid line  [proved, Newtonian]

Let e_n be the modes of the slowly converting star, normalized with ⟨e_n, e_n⟩ = 1, and τ_J the trivial flow with one unit of conversion and the least kinetic energy m_J. Write ξ = jτ_J + Σx_n e_n. τ_J costs no energy and C(e_n, τ_J) = 0. With k_J the stiffness of the boundary (𝓡 = k_J τ) and ν_n = ⟨e_n, τ_J⟩, the equations
s²(x_n + ν_n j) + ω_n² x_n = 0 and s²(m_J j + Σν_n x_n) + s k_J τ j = 0 give

    1/F = sτ = -(s²/k_J) [ m_J - Σν_n² + Σ ν_n² ω_n²/(s² + ω_n²) ].                                                                                            (18)

The bracket times s is a positive-real function without losses. Its zeros and poles alternate on the imaginary axis (Foster's theorem for circuits without resistors): 0, ω₁, ω'₁, ω₂, ω'₂, … Hence **exactly one line of the star with rapid conversion lies between two neighbouring lines of the star with slow conversion**, and the lowest line belongs to
the slow star. Near a slow line (18) gives the shift by weak conversion

    δz = c W_n,        W_n = -ν_n² ω_n³/(2k_J) < 0.                                                                                                        (19)

All W_n are real and negative. So the *phase* of the complex shift is that of c: a boundary limited by an interface, c ≈ i/(ωτ), damps a line and moves it only in second order; one limited by diffusion, c ≈ (1 + i)/(2ωτ)^(1/2), lowers its frequency by exactly as much as it damps it.

### 4.3 Two lines tell each other's sensitivity  [proved, Newtonian, for two lines]

The tide p is itself a flow without a jump, so it is a sum of the e_n, and ⟨p, τ_J⟩ = 0 means Σ⟨p, e_n⟩ν_n = 0. The share of the line n in the static response is σ_n = N⟨p, e_n⟩²/(ω_n² B₀). If the products ⟨p, e_n⟩ν_n of all other lines can be neglected, then

    (W₁/ω₁) : (W₂/ω₂) = σ₂ : σ₁.                                                                                                                           (20)

The weak line reacts to conversion, the strong one hardly. For two homogeneous layers (20) is exact; in compressible stars the p modes take part in the sum, although their shares are small, and change the ratio.

### 4.4 Three numbers  [proposed]

If the lines above the second are far away, their terms in (18) are constant, and 1/F depends on W₁, W₂ and ω_g² = k_J/m_J only, the rate at which the flow through the boundary starts in a slow tide (8):

    1/F = z² [ 2W₁/(ω₁(z² - ω₁²)) + 2W₂/(ω₂(z² - ω₂²)) + Q ],        Q = 1/ω_g² + 2W₁/ω₁³ + 2W₂/ω₂³.                                                             (21)

So the slowly converting star tells what it would do at every other rate and for every kinetics. For two homogeneous layers (21) is exact. `foresee.py` tested it on six stars whose finite and rapid conversion had not been calculated before.

### 4.5 One line or two  [(22) and (23): leading order in the distance of the lines; tested in 22 cases]

As conversion gets faster, one of the two lines ends in the rapid line between them.

*Which one.* Two lines meet where F' = 0. If (21) is reduced to its two poles, 1/F = W₁/(z - ω₁) + W₂/(z - ω₂), this happens at (z - ω₁)/(z - ω₂) = ±i(W₁/W₂)^(1/2), where the phase of F is ±2 arctan (W₁/W₂)^(1/2). Now let θ be the phase of c for slow conversion: 90° for a constant τ, 45° for diffusion.
On the way from slow to rapid conversion 1/(sτ) keeps this phase as long as the lines are narrow. So the survivor changes where θ equals that angle, and

    the lower line becomes the rapid line if   (|W₁|/ω₁)/(|W₂|/ω₂) < tan²(θ/2),   otherwise the upper one;     tan²(θ/2) = 1 for a constant τ, 0.172 for diffusion.              (22)

(The ω in the denominators come from writing (21) in z².) For a constant τ the less sensitive line survives, which by (20) is usually the stronger one. For diffusion the lower line has to be much less sensitive than the upper one to survive, because both sink at first.

*How broad it gets.* Near a line that has little to do with the other one, 1/F ≈ W/(z - ω) - W/(ω' - ω), ω' being its place for rapid conversion. With 1/F = |sτ|e^(-iθ) the line runs on an arc of a circle from ω to ω'. Its largest damping by friction is

    γ = ½|ω' - ω| cot(θ/2) if the line rises,   ½|ω' - ω| tan(θ/2) if it sinks,        where |sτ(s)| = |W|/|ω' - ω|:                                                (23)

half the way for a constant τ; 1.21 or 0.21 times the way for diffusion. In eleven stars the largest damping, that by waves included, is 1.00 to 1.61 times this value, and 1.00 to 1.02 times if one line carries more than 97 per cent of the static response.

*Where the other line goes.* With a constant τ it ends in the next rapid line above the second slow one, or it becomes so broad that it is no oscillation any more. If diffusion limits the conversion it sinks to zero frequency; there 1/F = -s²/ω_g² and sτ(s) ∝ s^(1/2) give s ∝ e^(±2πi/3), a damping of tan 30° = 0.577 times the frequency.

### 4.6 How much of its energy a line radiates

The power that leaves as waves is (3/8π) times the mean of |∂Ψ/∂t|² far away (Ψ: function of Zerilli and Moncrief, l = 2, one m). The boundary loses the free energy that a baryon gains there, times the baryons that cross; both are taken from the solution at the resonance and carry one factor of the lapse each. The radiated part is

    P_waves/(P_waves + P_boundary),        P_boundary ∝ 𝒩² Re[ A* J ],    J = A/ℛ.                                                                          (24)

For narrow lines this is the ratio of the damping by waves alone to the whole damping, which was used as a test. At first the condition outside was reversed instead, waves coming in for waves going out, and half of the difference of the two dampings was counted as radiation. This is right to first order in the damping only;
for broad lines it can be wrong by any factor and even negative.
