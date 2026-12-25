# Derivations

G = c = 1 and M = 1 for the object. Waves e^{-iωt}, x = r + 2 ln(r/2 - 1), so the horizon would be at x = -∞. A body of mass q moves outside; everything is linear in the waves and of leading order in q. Without rotation the outside is that of a Schwarzschild hole, with the Regge-Wheeler (axial) and
Zerilli-Moncrief (polar) equations. Fluxes contain both signs of m and are given for q = 1.

## 1. The surface and the loss of a circular orbit

Near the horizon the potential vanishes and a wave is

    ψ = e^{-iωx} + K(ω) e^{iωx} .                                                                                                                      (1)

K is all that the outside can learn about an object whose surface lies in this region. K = 0 is the hole, |K| = 1 a surface that keeps nothing. For a surface farther out K is defined by continuing the field outside it to the horizon as if the hole were there; then (2) to (5) stay exact, and only the statements about the delay in front become approximate. Causality makes K analytic in the upper half plane, with a delay in front: K = e^{2iωd} K₀, |K₀| ≤ 1, if the surface is d in x inside the point x = 0 where phases are counted.

Let out → e^{iωx} at infinity and inn → e^{-iωx} at the horizon, inn = a_in out* + a_out out. Near the horizon out = a_in e^{iωx} - a_out* e^{-iωx}. Then ρ = -a_out*/a_in is what the potential barrier returns of a wave that comes from the object, and T² = 1/|a_in|² = 1 - |ρ|² is the share of its energy that gets through.
A source S makes a wave C e^{-iωx} that falls into the hole, C = z/(2iω a_in), z = ∫ S out dx. With an object an outgoing wave b·out is added. The wave that falls on the surface is C + ρ a_in b, and K times it is a_in b:

    b = (K/a_in) C / (1 - ρK) .                                                                                                                        (2)

On a circular orbit the source of one harmonic is real up to a constant phase, and the work of the added wave on the body is

    P_object - P_hole = 2 F_H Re[ ζK/(1 - ρK) ] ,      ζ = (z/|z|)² (|a_in|/a_in)² ,                                                                    (3)

with F_H the energy that the hole swallows per unit of time. *(Proved. The energy that arrives at infinity and in the object, computed from the field, agrees in 480 random cases to 7e-9 of the change.)*

The two phases ζ and ρ are tied to one another. From y = ∫ S inn dx = a_in z* + a_out z for the wave at infinity follows

    F_inf/F_H = |1 - ρ*ζ|²/T² ,      so for small T:   ζ = ρ e^{iδ} ,   sin(δ/2) ≈ (T/2) √(F_inf/F_H) .                                                  (4)

δ is 0.02 at r = 10 and 0.09 at r = 6.1 for l = m = 2: the body couples to the trapped waves with the phase of the barrier itself.

## 2. One round trip, and what is left on average

With g = ρK, one round trip between surface and barrier, and W = (1 + g)/(1 - g) equation (3) reads

    P_object = F_inf + F_H Re W + F_H Re[(e^{iδ} - 1)(W - 1)] .                                                                                         (5)

The second term is *heating*: it replaces F_H. The third is the conservative tide; it is δ times smaller. Exactly, F_H Re W is what stays in the object plus what comes back through the barrier as echoes: with the falling wave C/(1 - ρK) the two shares are (1 - |K|²)|C|²/|1 - ρK|² and T²|K|²|C|²/|1 - ρK|², and their sum is |C|² Re W.
This holds for every source, not only for circular orbits.

**Average.** g is analytic in the upper half plane and |g(ω + iΔ)| ≤ e^{-2Δd}. (For ρ this needs a barrier that ends somewhere on the left; the tail that is cut off there changes ρ by about e^{x/2}.) So W is analytic with Re W ≥ 0 and W → 1 far up, and its average with a Lorentzian of half-width Δ is its value at ω + iΔ:

    | ⟨Re W⟩ - 1 | ≤ 2 e^{-2Δd}/(1 - e^{-2Δd}) ,     the same for ⟨Im W⟩.                                                                                (6)

On average the object takes what the hole takes, whatever its reflectivity, a perfect mirror included, and the average tide vanishes like that of the hole. *(Proved.)* The flat average over one line with a constant modulus, ⟨Re W⟩ = 1, is in Sago and Tanaka (2021).

**Any motion.** Let J(t) be the amplitude that would fall into the hole for a prescribed motion of the body, power J², and R(τ) = ∫ J(t) J(t + τ) dt. W = 1 + 2 Σ gⁿ has the kernel δ(t) + G(t) with G = 0 before the time 2d, so

    E_object - E_hole = ∫_{2d}^{∞} G(τ) R(τ) dτ .                                                                                                       (7)

The object differs from the hole only as far as the wave the hole would swallow is correlated with itself after the delay of an echo. *(Proved.)* A single passage or a burst shorter than 2d shows no difference in the energy; a steady orbit is correlated for ever and shows all of it.

## 3. Lines

For |g| near 1, W is a sum over the frequencies ω_n at which arg g = 2πn:

    W = Σ (iD_n/π)/(ω - ω_n + iy_n) + smooth rest ,     D_n = 2π/(d arg g/dω) ,     y_n = -ln|g| D_n/2π .                                                (8)

D is about π/(depth in x). A mirror has y = T²D/4π, some 1e-10 to 1e-7 for l = m = 2 between r = 10 and 6. Every line is an oscillator with the amplitude b_n,

    db_n/dt = [i(ω - ω_n) - y_n] b_n + √(F_H D_n/2π) ,       power taken = 2 √(F_H D_n/2π) Re b_n .                                                     (9)

If ω grows at the rate ω', integration over the time gives for one line, whatever its width,

    energy taken = F_H D_n/ω' ,       within a time of about 1/√ω' (or y/ω' if this is longer).                                                          (10)

F_H D/ω' is what the hole swallows while the frequency grows by D. So the object takes nothing between the lines and everything at the lines. For the orbit this is a sudden step of the frequency,

    δω = (F_H/F_inf) D ,                                                                                                                              (11)

F_H of this harmonic, F_inf of all of them. Three regimes: ω'(2d)² ≫ 1, the echo returns after the orbit has moved on, and the object behaves like the hole at every moment; y² ≪ ω' ≪ D², stairs; ω' ≪ y², the steady flux with resonances that is used in published work.

## 4. An orbit that feels the line

The loss at the line changes the rate itself. In units of √ω' (rate without the line), with y → Γ for the half-width,

    dB/dt = (iy - Γ)B + 1 ,      dy/dt = 1 + (μ/π) Re B ,      μ = (F_H/F_inf) D/√ω' .                                                                (12)

The energy that the line delivers is S(μ, Γ) F_H D/ω'. S → 1 for small μ. If every state were steady, the average over a cell would give exactly

    S = (1 + h)/√(1 + 2hw + h²) ,     h = F_H/F_inf ,  w = (1 + |g|²)/(1 - |g|²) ;       S → 1/√(1 + μ/πΓ) for narrow lines.                             (13)

(13) tends to zero for narrow lines: an orbit that is always in the steady state jumps over them. This is why steady fluxes find narrow resonances negligible. But the steady state needs the time 1/y, 1e7 to 1e10 M, and the passage takes 1/√ω'. The true S for Γ → 0 depends on μ alone: 0.96 at μ = 0.1, 0.74 at 1, 0.32 at 10.

(12) is the problem of a floating resonance of a boson cloud (Tomaselli, Spieksma and Bertone 2024) in the limit of small occupation, with |μ| = 2π ZB in their notation.

## 5. Rotating objects

Below ω = mΩ_H the hole gives energy away, F_H < 0 and |ρ| > 1. In (12) μ is negative, the step (11) goes backwards, and the orbit can be stopped. For Γ = 0 it is caught for

    |μ| > 1.059 ,      for broad lines  |μ| > πΓ .                                                                                                   (14)

The published threshold for boson clouds, ZB = 0.1686, is the same number: 2π · 0.1686 = 1.059. With y = (1 - |g|)D/2π the second condition contains neither the depth nor the mass ratio:

    1 - |g| < 2 |F_H|/F_inf .                                                                                                                       (15)

The orbit then stays where the object replaces what goes to infinity: y² + Γ² = |μ|Γ/π in (12). A surface that returns too much makes the object unstable without any body: 1 - |K| must exceed half of the largest gain of energy by the barrier, max(|ρ|² - 1)/2, over all frequencies. Between this and (15) lies a window.
Leading order in T: the sign and the size of the coupling follow from the energy balance, not from a separate calculation of the field between barrier and surface as in section 1.

*A delay in the reaction frees the orbit.* Caught, the phase of B swings about its rest position with the frequency Ω_t² = |μ||B|/π (units of (12)). If the frequency follows the power with a delay t₀, the restoring force pumps this swing at the rate Ω_t² t₀/2. For real mass ratios this is far below y.

## 6. Slow tides

For Mω ≪ 1 the hole absorbs dE/dt = (16/45) (dE_ij/dt)² from a tidal field E_ij, in the convention of the Love number k(ω) = (16/15) iω. By (5) the object has

    k(ω) = (16/15) iω W(ω) .                                                                                                                         (16)

With W = 1 + 2 Σ gⁿ and gⁿ a delay by n round trips τ, for a surface that rejects static fields (K(0) = -1, g(0) = 1),

    Q_ij(t) ∝ dE_ij/dt (t) + 2 Σ_{n≥1} dE_ij/dt (t - nτ) ,                                                                                          (17)

the dissipative response of the hole, replayed after every round trip. If a field has been switched on once, every replay gives one pulse; their average is the static Love number

    k₀ = -(32/15)/τ = -(16/15)/L ,       τ = 2L ,         and        k(ω) = -(16/15) ω cot ωL     for a mirror.                                        (18)

The static tide of such an object is the heating of the hole, replayed and added up. It is constant only for ωL ≪ 1; it changes sign at ωL = π/2 and has its first pole at ωL = π. *(Proved to leading order in Mω and T².)*

**With loss.** The static tide is the line at ω = 0 of the sum (8), and like every line it gets a width when something is lost at each reflection. If the surface returns slow waves with K = -(1 - R)/(1 + R), then for ωL ≪ 1

    k(ω) = (16/15) iω/(R - iωL)          (R up to order 1) ,                                                                                         (19)

the current through a resistance R and an inductance L in series. The hole has R = 1 and L = 0. For ω ≫ R/L this is the static tide (18), for ω ≪ R/L it is heat, 1/R times that of the hole. A tide that is static for ever needs R = 0 exactly; a tide that is switched on fades after the time L/R, with the echoes of which it consists.
R belongs to the surface: a shell with the viscosity η has R = 16πη (section 7). *(Proved to leading order; against the whole potential, for a gravastar and a wormhole with ε = 1e-8, (19) is right to 0.11 per cent for ωL < 0.03 and R ≤ 0.1 and to 1.1 per cent for ωL < 0.15.)*
Both ends of (19) are known: the static Love number vanishes when a part is absorbed (Chakraborty, Maggio, Silvestrini and Pani 2023), and it follows the logarithm if the viscosity of the membrane that represents the object vanishes like ω (Silvestrini et al. 2025).

## 7. Depth

The static solution that is irregular at the horizon is D ∝ x*_l - x there, with

    x* = -13/6 (l = 2) ,   -137/30 (l = 3) ,   -59/10 (l = 4)          axial .                                                                        (20)

Near the horizon the static polar solution is (1 + c d/dx) times the axial one, c = 12/((l - 1)l(l + 1)(l + 2)) (transformation of Chandrasekhar at ω = 0). So x*_l of polar waves is smaller by c, 1/2, 1/10 and 1/30 for l = 2, 3, 4; integrating the static Zerilli equation gives the same to 1e-10.

A surface with K = -e^{2iωℓ} for slow waves therefore has L = ℓ + x*, and the static response B (U + BD) is B = -U_h²/((2l + 1)(ℓ + x*)), U_h the regular solution at the horizon. The three families, with x(ε) = 2 + 2 ln ε for the surface at 2(1 + ε):

| object | ℓ_l | l = 2 |
|---|---|---|
| wall | -x(ε) | k₀ = 32/(5(25 + 12 ln ε)) |
| gravastar (de Sitter inside) | -x_c - 2(1 + 1/2 + … + 1/l), x_c the centre | k₀ = 32/(5(43 - 12 ln 2 + 18 ln ε)) |
| wormhole | -2x(ε) + x*_l | k₀ = 16/(5(25 + 12 ln ε)) |

The phase of a gravastar is -2 Σ_{j≤l} arctan(ωa/j), a the radius of de Sitter space; its slope at ω = 0 is the harmonic number. Polar waves come back in the same way: with this K and the polar ρ the lines agree with the published modes (RESULTS.md, section 7). A wormhole is seen by the outside as the average of a wall and a soft surface at its throat, and only the wall answers a static field.
The first two agree with the published values (Cardoso et al. 2017).

*Polar tides.* The same ℓ with the polar x* gives k₀ = 8/(5(7 + 3 ln ε)) for the wall and 16/(5(23 - 6 ln 2 + 9 ln ε)) for the gravastar. For l = 3, where the factor in (18) is 16/105 instead of 16/15, it gives 8/(35(10 + 3 ln ε)) and 16/(35(31 - 6 ln 2 + 9 ln ε)). These are the published polar values, constant by constant: one depth stands behind both kinds of tide.
For the wormhole the published polar constant is 8 (l = 2); half the tide of a wall would have 7. This is again a matter of the assumption about the shell, which was not examined here for polar tides.

*For the wormhole the shell decides.* Its throat r needs a shell of matter with surface density σ = -√f/2πr and pressure p = (1 - 1/r)/(4πr√f). With h₀ = f d(rψ)/dr, the metric function h_tφ, opposite tides on the two sides have h₀ = 0 at the throat, which is a soft surface. For equal tides the junction conditions of a perfect fluid give

    dh₀/dr = (2/r) h₀     if its elements keep their angular momentum (δu_φ = 0) ,          dh₀/dr = (f'/f) h₀     if they are at rest (δu^φ = 0) .              (21)

The first case is ψ = 0, a wall. It is what a tide that grows slowly does to a fluid without friction, it is the slow limit of the junction used in this repository, and it gives the wormhole half the tide of a wall, the last row of the table. The second is soft again: *no static tide*, only a remainder of order ε. The same holds for the shell of a gravastar; the third column of the table belongs to a shell that keeps its angular momentum. The remainders, k = (16/15) ε for the wormhole and (64/45) ε for the gravastar, are those of Chen, Tian and Zhang (2026), who used the complete junction conditions with a fluid at rest;
the terms of order ε² ln ε agree as well.
The published constant for the wormhole is 31 instead of 25 (l = 3: 209 instead of 197). It follows from dh₀/dr = 0, with the argument that an axial tide does not act on the shell. For the shell of a gravastar with σ = 0 this agrees with the first case of (21); for the throat, where σ ≠ 0, it agrees with neither. *(Proved; the ratios to the wall are in `results/tides_depth.json`.)*

*Friction* leads from the first case to the second. With the viscosity η of the shell, H = rψ_x + fψ (that is h₀) is continuous and

    r [ψ] = H C/(1 - iωC/16πη) ,          C = 3/2f for the shell of a gravastar,  (3 - r)/f for a throat          (l = 2) .                       (22)

For ω ≪ 16πηf the shell is at rest, (21). But this takes a time that grows like 1/ε. At all higher frequencies (22) is [ψ] = 16πη (i/ω) ψ_x, a resistance R = 16πη in the line. A shell with η = 1/16π and nothing behind it swallows every wave: this is the viscosity of the membrane that stands for a horizon (Damour; Thorne, Price and Macdonald),
and |K| = (1 - 16πη)/(1 + 16πη) is the reflection of the viscous membrane of Abedi et al. (2020) and Maggio et al. (2020). *(Proved for axial waves. For polar waves R = 16πη is expected from the same membrane but not derived here; a strictly static polar tide, in which nothing moves, does not know friction.)*

## 8. What a static tide says about echoes

Let K(0) = -1. A bounded analytic function is a delay times factors with zeros z_i (in s = -iω, right half plane) times a factor given by its modulus. The slope of the phase at ω = 0 is the sum of the three:

    ℓ = d + Σ Re(1/z_i) + (1/π) ∫₀^∞ ln(1/|K|) dω/ω² .                                                                                             (23)

*Depth = delay + storage + loss.* (Proved, with a further non-negative term if |K| vanishes in an exceptional way; 300 random chains of masses, springs and dampers agree to 3e-5.) Two consequences. The first echo of a compact pulse comes after 2d ≤ 2ℓ, never later than the static tide says.
And an object that returns at most the amplitude ϱ between ω₁ and ω₂ has

    ℓ ≥ (1/π) ln(1/ϱ) (1/ω₁ - 1/ω₂) :                                                                                                              (24)

a horizonless object can imitate the absorption of a hole in a band only at the price of depth, that is of a small static tide; or, read the other way, a measured k₀ sets a smallest echo, ϱ ≥ exp[-πℓ/(1/ω₁ - 1/ω₂)] with ℓ = (16/15)/|k₀| + 13/6. This is the limit for absorbing layers on a metal plate (Rozanov 2000) and for matching circuits
(Bode, Fano), applied to K. For K(0) = +1 or |K(0)| < 1 the static tide is zero although there is no horizon, and nothing follows.

## 9. A thermal horizon

|K| = e^{-4πω} at all frequencies is impossible: ∫ ln(1/|K|)/(1 + ω²) dω diverges, and no causal function has this modulus (Paley and Wiener). The law has to end at some ω_c. The smallest phase for the modulus up to ω_c is

    φ(ω) = 8ω ln[√(ω_c² - ω²)/ω] ,                                                                                                                 (25)

and everything that K may contain besides adds a positive phase and a positive delay. The law of Oshita, Wang and Afshordi (2020), built on another argument, has the same factor 8 and the same logarithm. Its phase is (25) with ω_c = e^{-1/2} E for ω ≪ 1/4 (E its energy scale times M), and exceeds this by at most 8ω ln 3.8 up to ω = 3:
its phase delay φ/ω is within 11 M of the smallest that causality allows. So the long delay of a thermal surface is not a second assumption but follows from thermal reflection up to a high energy.

## 10. The check in time

`field.py` solves ψ_tt - ψ_xx + Vψ = S with dt = dx = h for the hole and the object at the same time. The source is spread over a kernel of width 0.75 without second moment; two fields, driven by cos and sin of the phase, give work without the ripple at 2ω. No frequency-domain formula enters.
The frequency grows at a constant rate plus a gain times the power that the object takes.

*A loop that is not physical.* If the frequency reacts to the power of every single step, jitter δω moves the source by (dX/dω) δω, this radiates short waves, a perfect reflector returns them, and they change the power. With gain γ, coupling β to ∂_x ψ and a source of width σ one round trip multiplies jitter of the frequency ν by about

    γ β² |dX/dω| ν² e^{-ν²σ²} × (order one) :                                                                                                     (26)

it grows with 1/σ² and vanishes for objects that let short waves pass, as wormholes do. (26) gives the trend, not the threshold. In runs with a mirror at x = -150 the loop sets in between γ = 0.04 and 0.08, disappears with a wide source, and does not occur for the wormhole (`results/foresee_loop.json`). Two remedies are used: the radius (not the phase) follows
the frequency with a delay of 2 × 20 M, or the power is averaged over 2 × 5 M. Longer averages, 2 × 50 M and more, free caught orbits early (section 5).

## 11. What is left out

The size of the body, eccentric and inclined orbits, terms of higher order in the mass ratio, the spin-down of an object that supplies energy, and the reaction of the surface to the energy it holds. The last one matters: section 2 of RESULTS.md.
