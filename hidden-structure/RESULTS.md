# Results

Two stars can have the same mass and the same response to static tides in several multipoles and still ring differently. This folder asks why, how far this goes, and which measurement separates them.

M = 1 unless physical units are given; G = c = 1. B_l is the static response to a tide of multipole l (B_2 = 18 Λ_2, B_3 = 50 Λ_3, B_4 = 262.5 Λ_4); R_l is the radius of the uniform star with the same mass and the same B_l. A resonance
is an outgoing mode ω - iγ. The *part* of B that it carries is φ = 90 γ/(ω⁶ T B) for l = 2, T being the tail factor (12). *Slow* conversion: matter keeps its phase when it is displaced; *rapid*: it changes its phase at once.
Numbers in brackets are equations of [DERIVATION.md](DERIVATION.md). Every statement carries its kind of evidence: *proved*, *proved in Newtonian gravity*, *numerical* or *conjecture*.

## In short

1. **The pair found in the review is right.** A polytrope and a star of two phases with equal M, B_2, B_3, B_4 (to 4e-13) have one strong resonance and two. The scaling to equal physical mass is checked with a second equation and a second
   integration in physical units: the B_l agree to 1e-10. Two more pairs were built, both with a nuclear crust and envelope; the matter of one of them carries more than two solar masses.
2. **The two resonances are the f mode and the mode of the density jump in an avoided crossing.** Neither of them "is" the f mode. While the core grows, the static response passes from the lower to the upper one; their sum stays. The two can meet
   only if the density jump is larger than the one that already interrupts the sequence of stable masses, so strongly split stars lie beyond an interruption, in a second family.
3. **What separates the stars of a pair is not where the matter is, but how it reacts.** If matter converts at once, the star of two phases has a single strong resonance, 0.02 to 0.16 per cent from that of its partner. If the matter in the steep layer
   of the smooth nuclear stars keeps its composition, they split as well.
4. **Static tides are blind to the reaction of matter, for every multipole** *(proved in general relativity)*. So there are pairs with the same density everywhere and the same response in all l which ring differently. All static data together fix
   the equilibrium and nothing else. And with finite accuracy they do not reach the centre: whatever is done to the matter inside 0.3 R of a neutron star of 1.4 solar masses, its mass kept, changes Λ_2 by 1.1 per cent at most and Λ_3 by 0.07 *(from an exact formula, section 9)*.
5. **The equilibrium still sets the frame** *(proved in Newtonian gravity; numerical in relativity)*. It fixes the mean and the spread of ω², weighted with the parts of B. Every resonance of every reaction law lies in the window (6). Two
   equal resonances cannot come closer than (7).
6. **The damping of all resonances together is fixed by static data** (10). This is an exact relation in general relativity with positive terms only. In all 28 cases calculated the lines supply 98.9 to 99.9 per cent of it, whether there is one or two.
   The damping of the single mode is tight because it uses up nearly the whole sum. A mode that is damped too slowly reveals a hidden partner.
7. **Predictions made before the calculation failed in part.** For ten new stars the presence and strength of the hidden mode came out right in nine; its frequency was off by 4 to 29 per cent, more than the 1 per cent allowed, in all nine. Its position
   follows only if the mean of ω² is known far better than B_2 and B_3 fix it.
8. **The order of the effective radii has a short proof**, also in general relativity if the radii are read off from the outer field alone, and R_l tends to R for large l *(both proved)*, at a rate that shows the density at the surface. One picture stands
   behind both: each multipole sees by how much the density rises towards the centre, but with a delay of about 1/(2l-2) in ln r, so *where* deep inside it rises is lost. Hence two multipoles set a least value for every further one and for the radius of the star *(proved for a density that does not rise outwards,
   in general relativity with a condition on the most dilute layers that all neutron stars examined meet for low multipoles)*. The moment of inertia has the same delay as B_2 and adds nothing in first order: the stars of a pair agree in it to 5.3e-4 or better.
9. **A test for "not a fluid at rest" needs two numbers**, Λ_2 and Λ_3, and a formula (23) without any equation of state. Of 403 gravastars 201 pass it. Λ_4 and the inequality (18h) leave 50, and 43 of these share seven static multipoles with some fluid; one frequency excludes all 201.
   Solid shells can violate the order by less than one per cent.
10. **In an inspiral, too, a resonance shows only its part of the static response**, and its frequency and damping time alone give the phase shift (26). Up to a distance of 2.5 radii the tides in two stars with nuclear envelopes shift the phase of the waves by 1.6 and 4.6 radians, and the partners of a pair differ in this by 0.02. Two sets of published phase shifts for the mode of a density jump were repeated.
    One agrees up to the tail factor T. The other gives, for stars of 1.8 and 2.0 solar masses, 12 to 12 000 times what follows from its own damping times; the integral used there for the coupling contains a power of the lapse too much, which spoils a cancellation (28).

## 1. The pairs

| | review pair | crust pair | heavy pair |
|---|---|---|---|
| smooth star | polytrope n = 1, M/R = 0.1 | crust of Read et al., three free polytropes | the same crust, one free polytrope, a layer with c_s² = 0.07, core with c_s² = 0.95 |
| star with a jump | two phases with c_s = 1, density jump 2.60 at 0.686 R | MS1 envelope up to 2 ρ_sat, jump 2, c_s = 1 | MS1 envelope up to 1.8 ρ_sat, jump 1.2, c_s² = 0.95 |
| mass | 1.4 by scaling | 1.4 | 1.4 |
| Λ_2, Λ_3, Λ_4 | 7806.7, 51020, 329476 | 119.31, 196.37, 303.88 | 491.98, 1164.05, 2588.15 |
| B_l second/first - 1 | 1e-10 | 2e-8 | 1e-10 |
| radii in km | 20.67, 19.13 | 11.31, 11.28 | 13.32, 13.31 |
| moment of inertia over M³ | 29.210, 29.195 | 8.9853, 8.9840 | 12.9538, 12.9536 |
| resonance of the smooth star | 898.6 Hz, 1.00 s (0.995) | 2285.6 Hz, 0.156 s (1.070) | 1729.5 Hz, 0.243 s (1.025) |
| resonances with the jump, slow | 811.8 Hz, 5.87 s (0.319); 938.0 Hz, 1.13 s (0.676) | 2129.8 Hz, 0.493 s (0.539); 2452.1 Hz, 0.196 s (0.534) | 1644.6 Hz, 0.805 s (0.428); 1790.5 Hz, 0.334 s (0.597) |
| heaviest stars of the two kinds of matter | 2.16, 4.97 | 1.60, 1.75 | 2.03, 2.11 |

In brackets: part of B_2, which adds up to slightly more than 1 in compact stars, because (11) is the weak-field form of (10). *Checks of the scaling:* `scale.py` integrates the usual equation for y in r with the density in units of the solar mass, the jump terms put in by hand;
its B_l agree with those of the string equation, scaled with M^(2l+1), to 4e-9. The frequencies scale with 1/M, the densities with 1/M² at fixed M/R. The spectra were confirmed by a second method (`shoot.py`: integration of the equations of motion
instead of collocation; 8 stars, l = 2 and 3, differences below 4e-11, 4e-6 where the density falls to zero slowly).

![Densities and effective radii of the pairs](figures/pairs.png)

The higher multipoles are not matched: B_5 differs by 1.5, 0.2 and 0.09 per cent in the three pairs, B_12 by 40, 4 and 1.6 per cent; the effective radii tend to the different true radii (right column of the figure).

**Which level of counterexample each pair is**

| Level | review pair | crust pair | heavy pair |
|---|---|---|---|
| solution of the field equations, positive density and pressure, p < ρ | yes | yes | yes |
| causal, dp/dρ ≤ 1 | yes, at the limit | yes | yes, 0.95 |
| stable against radial oscillations, slow and rapid conversion (`radial.json`) | yes | yes | yes |
| on the branch that starts at small masses, without an unstable range in between | only the polytrope | no | no |
| no growing mode for l = 2, 3, slow and rapid conversion (`radial.json`) | yes | yes | yes |
| nuclear crust and envelope | no | yes | yes |
| matter carries 2 solar masses | yes, but with the density of no known matter | **no** | yes |
| Λ(1.4) and R(1.4) within measured ranges | no | yes | yes |
| radius of a star of 2 solar masses | - | - | 10.2 and 10.9 km, **below** the 12.4 (+1.3, -1.0) km measured for PSR J0740+6620 |

So the statement "equal B_2, B_3, B_4 and different spectra" holds for causal, dynamically stable stars with nuclear envelopes, and also with the largest masses observed. No pair satisfies every known constraint on neutron stars. The smooth stars of the
last two pairs have a layer in which the density rises steeply (0.007 R thick in the crust pair, 0.18 R with c_s² = 0.07 in the heavy pair): they replace a sharp transition by a rapid crossover.

*A second branch.* All stars with a jump in these pairs, and the smooth ones of the last two, lie on a second stable branch, beyond an interruption of the sequence of masses. In the crust and heavy pairs they are twins of ordinary stars of the same mass. In the heavy pair the mass rises to 1.51 (smooth: 1.44) solar masses, falls to 1.386 (1.397) and rises again to 2.11 (2.03); the stars of
1.4 lie just above the lower end. This is no accident, see section 4.

## 2. The two resonances

`crossing.py core` follows stars with M/R = 0.108 and a jump of 2.6 while the core grows. The lower mode carries all of B_2 for a small core and nothing for a large one. At a core radius of 0.64 R both carry one half; there the
frequencies are closest, 7.5 per cent below and 7.1 per cent above the centre. The centre itself, the root of the mean of ω², passes through smoothly, and it is the same for slow and rapid conversion within 3.1e-5.

![Two resonances and their parts of the static response](figures/crossing.png)

- *Which one continues the f mode?* None. The number that decides which mode answers a slow tide is φ; which has the pattern of the f mode is the overlap with the flow ∇(r²Y), which is φ_j ω_j²/mean(ω²). Both numbers pass from one mode to the other.
- *Which reaction law belongs to a sharp jump?* Both occur as limits (`laws.py layer`). A steep layer with one equation of state tends to rapid conversion as it gets thinner; the same layer with frozen composition tends to slow conversion. The split does not need a
  sharp jump: a layer of 0.21 R still leaves 11 per cent of B_2 in a second mode. The smooth stars of the crust and heavy pairs split too if their layers keep their composition, 16 to 84 and 13 to 87 per cent.
- *Published sequences.* For the hybrid stars of Zhao and Lattimer (2022) the same calculation shows an avoided crossing at 0.61 solar masses for the SLy envelope (1573 and 1631 Hz, 52 and 48 per cent) and weaker ones for H4 and MPA1 (up to 6 and 11 per cent). This is where they
  find a separate branch of the f mode and a peak of its damping time.

## 3. Why static responses do not show it

*Proved in general relativity (section 1 of the derivation).* A static field moves every surface of equal pressure to its new place, and no element of matter is compressed. Nothing has to react, so neither buoyancy nor phase conversion enters,
at smooth places and at jumps, for any l. "Static" means slower than all g modes. *Check:* the static problem solved with five laws with buoyancy in six stars gives the response of equilibrium within 8e-7, slow and rapid conversion agree within 1e-12 for l = 2, 3, 4 (`laws.py moments`).

![Response of the heavy pair to a tide of any frequency](figures/response.png)

*Proved in Newtonian gravity (section 2).* The moments S_0 = B, S_1, S_2 and S_3 of the strength distribution over ω² depend on the density profile alone. So also the first answer to a sudden pull, up to the fifth power of the time, shows
only the density. The reaction law enters with the next moment. `newton.py moments` confirms the closed forms with the relativistic solver, extrapolated to M/R = 0, within 1e-3; only S_3 of
incompressible layers is not reached, because a part of it sits in sound waves of infinite frequency.

*In general relativity (numerical, `laws.py moments`):* the moments, summed over the modes below a cut, differ for two reaction laws of the same star by

| star, laws | S_0 | S_1 | S_2 | S_3 |
|---|---|---|---|---|
| polytrope n = 1, M/R = 0.01, c_f² = 4 c_e² against c_e² | below 1e-8 | 1.5e-8 | 1.3e-5 | 8e-3 |
| the same, M/R = 0.1 | 3e-7 | 3e-5 | 2.4e-3 | 0.14 |
| SLy, M/R = 0.1766 | 3e-6 | 8e-5 | 1.9e-3 | 3e-2 |
| review pair, slow against rapid | 5e-7 | 3e-5 | 1.7e-3 | 6e-2 |
| crust pair, slow against rapid | 6e-6 | 2e-4 | 4e-3 | 6e-2 |

**The window.** With the mean and the relative variance δ of ω², every resonance obeys (ω²/mean - 1)² ≤ δ(1-φ)/φ, whatever the reaction law (6). 24 laws were tried for each of three smooth stars: 403 resonances, the largest reaches 1.0022 of the bound (relativity violates it by that
much), and the mean moves by at most 1.3e-4. Two modes that carry everything are apart by at least 2√δ of the mean: the avoided crossing of section 2 has √δ = 0.146.

![Window of the equilibrium, and the way from slow to rapid conversion](figures/window.png)

**What remains free if several B_l are given** (Newtonian, 40 layers, polytrope n = 1 as target, `newton.py centre`; found by optimization, so the ranges are at least this wide):

| given | mean of ω² over that of the polytrope | relative variance (polytrope 0.0145) |
|---|---|---|
| B_2 | 0.311 to 1.002 | no limit found |
| B_2, B_3 | 0.989 to 1.0009 | up to 0.30 |
| B_2, B_3, B_4 | 0.9904 to 1.0004 | up to 0.23 |
| B_2 ... B_5 | 0.99974 to 1.00005 | up to 0.0156 |

The mean is soon fixed by static responses; the spread, which allows a split, is not before the fifth multipole. For one multipole the upper end is a theorem: the mean of ω² is at most 1.00056 times (l ≥ 3: 1 times) that of the uniform star with the same M and B_l (14). If also the radius is known and the density does not rise outwards, there is a lower limit, for l = 2 for example 0.922 at R_2/R = 0.85 (18e). For l = 2 both limits are
known in another form (Ragazzo 2020, moment of inertia against k_2).

**What recovers the missing part.** The centre of all lines gives ∫r² dm. Their spread is a second property of the density; it says how far two strong lines would be apart (7), and static responses fix it only from the fifth multipole on. Whether there *are* two strong lines, or one with faint ones far above it that make up the same spread,
is the one thing the density does not say. Two strong lines mean that matter keeps its phase or its composition over a period, about 0.5 ms. No static measurement contains this.

**What does not recover it: the moment of inertia.** In weak gravity it is, up to a factor, the total strength S_1 for l = 2, and to first order in the contrast of density it repeats what B_2 says (18d); this is the reason behind the tight relation between the two. In full relativity the stars of the three pairs agree in it within 5.3e-4, 1.4e-4 and 2.1e-5
(`scale.py`), those of the first pair although their radii differ by 8 per cent. The next independent static number after B_2 is B_3, not the moment of inertia.

## 4. How special are such stars?

- *What a strong split needs.* In two uniform layers (Newtonian gravity) the interface of a small core oscillates faster than the surface only if the core is more than (3 + √321)/12 = 1.743 times as dense as the envelope *(proved)*. Only then does it meet the f mode on its way down while the core grows, and one size of the core gives two equal
  modes. Below this ratio the second mode stays weak for every core: at most 0.4 per cent of B_2 at 1.5, 3 per cent at 1.7. For the octupole the ratio is exactly 2. Small cores make a star unstable, if matter converts at once, already above 1.5 (in general at the density jump 1/2 + 3p/2ρ, relative to the density in front of it). **So two modes of comparable strength
  occur only in matter whose sequence of masses is interrupted, in stars of a second family** (twins of ordinary stars where the masses overlap). In general relativity 40 kinds of matter were tried (five nuclear envelopes, transition at 1.5 to 4 times the saturation density, c_s² = 1/3 or 1 above it; `crossing.py needed`): the crossing needs 1.15 to 1.95 times
  the critical jump. Among stars that are stable for slow and for rapid conversion the second mode has at most 0.4 per cent of B_2 at half the critical jump, 3.0 at the critical jump, and 17 to 50 at 1.25 times the jump that a crossing needs. If stars are added that are stable only because matter converts slowly, the first two numbers become 0.6 and 9.2. Of the 751 random hybrid stars below none of the 315 with
  a jump below the critical one has more than 1.54 per cent in a second mode *(numerical)*.

![Second mode against the density jump](figures/needed.png)

- *A weak transition hides its mode.* For a small relative jump ε in a uniform star the interface mode carries at most 0.011 ε³ of B_2, in a closed formula *(proved, Newtonian; section 4 of the derivation)*. Its frequency goes as √ε, so the mode is there, but the tide hardly moves it. A published estimate for the same model holds the gravitational
  field fixed (arXiv:2504.06181). Repeated with that approximation the calculation here gives their frequency and their coupling; with the answer of the field the coupling is 0.56 times as large where theirs is largest (`newton.py split`). Relativistic stars: end of section 6.
- *A continuous family.* Stars of two phases with B_2, B_3, B_4 of the polytrope (to 6e-11) exist for c_s² of both layers from 1 down to 0.28, of the core alone down to 0.2, of the envelope alone down to 0.1; the jump falls from 2.6 to 1.6. All split, with 12 to 28 per cent in the lower mode
  (`families.py toy`). A sound speed equal to that of light is not essential; the jump is: at a core of 0.64 R the second mode carries 0.4 per cent of B_2 for a jump of 0.6, 3 per cent for 1.0, 15 for 1.5, 50 for 2.6.
- *Random hybrid stars of 1.4 solar masses* (seven nuclear envelopes, 751 stars, flat priors without physical meaning): 93 have more than 1 per cent of B_2 in a second mode, 20 more than 5, 7 more than 10, 2 more than 20 per cent. All of them have R_3/R_2 - 1 above
  0.022; fifteen kinds of nuclear matter without a jump lie between 0.012 and 0.024.
- *Matter that carries two solar masses* (`crossing.py limit`: c_s = 1 above the transition, largest jump allowed): the largest second part found is

| envelope | 1.0 | 1.2 | 1.4 | 1.6 | 1.8 solar masses |
|---|---|---|---|---|---|
| MS1 | 0.38 | 0.41 | 0.29 | 0.17 | 0.07 |
| H4 | 0.45 | 0.31 | 0.06 | 0.015 | 0.004 |
| ALF2 | 0.23 | 0.07 | 0.02 | 0.007 | 0.002 |
| MPA1 | 0.10 | 0.035 | 0.015 | 0.007 | 0.003 |
| SLy | 0.025 | 0.009 | 0.004 | 0.001 | 0.0003 |

  These parts, and those of the families above, come from a faster calculation that leaves out the radiation (`fluid.poles`). Close to an avoided crossing the outgoing modes share B differently: 0.32 instead of 0.28 for the lower mode of the review pair, 0.42 instead of 0.35 for the heavy pair.
  With 900 random kinds of matter, 441 of which carry two solar masses, 28 have a star of 1 to 2 solar masses with more than 1 per cent in the second mode, 3 with more than 10 per cent (`crossing.py heavy`). A strong split needs a stiff envelope and an early, strong transition;
  for soft envelopes and heavy stars it is a faint line.

## 5. Which mode is "the" mode: corrections to `interior-response`

The code there picked the level with the largest g/ω⁴, its text said g/ω². Neither is right: both weigh the levels of a surface that is held fixed, and in a star of two phases the clamped levels are other mixtures than the outgoing modes. Now all outgoing modes are searched and the
one with the largest φ (12) is taken. What this changes (`audit.py`, commit f3a128c):

- For all 189 stars stored there the earlier frequency was that of the strongest resonance; nothing changes. The level picked was wrong in 5 of 120 two-layer stars, but the search still ended at the right mode. On the star of the review pair the old code returned the weaker resonance (32 per cent).
- 15 of the 120 two-layer stars have a second resonance above 2 per cent, 7 above 10 per cent; "the" frequency of such a star is not a property of the star alone.
- The relation between frequency and B_2, B_3 (0.25 per cent on the 69 stars it was made from) fails for stars with a jump by up to 10.9 per cent, and by 4.6 within its range of R_3/R_2; 28 of 120 are off by more than 0.27 per cent. This confirms the finding of the review. Two different causes were separated: the split (reaction
  law) and the shift of the mean (structure). For the mean itself or for rapid conversion the largest error is still 5.6 per cent. The statement in that folder now says that it holds without strong jumps.
- The records of predictions there are unchanged.

## 6. Do encounters show the difference?

A small body passes both stars on the same orbit, outside of both (`passage.py`). The change that the star makes to the wave of a black hole of the same mass is compared.

| pair, closest approach (slow at infinity) | change over wave of the hole | difference of the two stars over the whole wave until 0, 100, 300, 1000, 3000 M | energy of the change in the two lines |
|---|---|---|---|
| review, 12 M | 3.28 | 0.0005, 0.006, 0.034, 0.35, 0.84 | 25 + 74 per cent |
| review, 16 M | 2.79 | 0.0003, 0.004, 0.026, 0.28, 0.70 | 30 + 69 |
| crust, 6.5 M | 1.24 | 0.0003, 0.021, 0.17, 0.43, 0.68 | 41 + 59 |
| crust, 7.5 M | 1.17 | 0.0002, 0.017, 0.15, 0.39, 0.62 | 45 + 54 |
| crust, 9 M | 0.89 | 0.0002, 0.012, 0.11, 0.30, 0.49 | 51 + 47 |
| crust, 12 M | 0.37 | 0.0001, 0.004, 0.046, 0.12, 0.21 | 65 + 37 |
| heavy, 8 M | 1.75 | 0.0002, 0.005, 0.048, 0.48, 0.73 | 37 + 63 |
| heavy, 10 M | 1.49 | 0.0001, 0.004, 0.038, 0.40, 0.62 | 41 + 59 |
| heavy, 12 M | 1.05 | 0.0001, 0.002, 0.026, 0.28, 0.46 | 44 + 55 |

- *During the passage the stars cannot be told apart* (below 1e-3). The difference grows as the two lines get out of step. In the heavy pair they are 146 Hz apart: the signal of the star with a jump falls to 0.35 of that of its partner after 3.4 ms (500 M) and is back after 6.8 ms; in the crust pair (322 Hz)
  to 0.28 after 1.5 ms, and back after 3.1.
- *With rapid conversion the difference stays small*: after 1000 M 1.6 per cent for the review pair (12 M), 2.0 for the crust pair (7.5 M), 0.5 for the heavy pair (8 M).
- *The total energy is the same* within 1.7 per cent for all three stars on every orbit, although it is divided 25 to 74 or 65 to 37. This follows from (13).
- *Adjusting everything else does not remove the difference* (`passage.py fit`): amplitude, clock, azimuth, mass, closest approach, speed, and frequency, strength and offset of a single line are free. The remaining difference to the star with two lines is, for the review pair (12 M), 0.012, 0.074, 0.13
  of the whole wave after 300, 1000, 3000 M, for the crust pair (7.5 M) 0.062, 0.13, 0.21 and for the heavy pair (8 M) 0.024, 0.13, 0.22.

![Waves of the heavy pair](figures/waves.png)

These are statements about computed waves of a test body in linear order. Whether a detector could see them was not asked.

**In an inspiral** the tide sweeps slowly through the resonances. The energy that a mode takes shifts the orbital phase by (75π/4096) Λ_2 φ/[q(1+q)] for a companion of q times the mass, that of the waves by twice as much *(known, first order; (25))*. So here too a star shows of each mode only its part φ of the static response, and Λ_2 fixes the total. Frequency and damping time of the mode
give the same number without any integral over the star (26). Orbit and radiation are Newtonian here; `inspiral.py`.

- *The pairs.* For two equal stars the tide reaches the frequency (M/R³)^(1/2) when they touch. In these units the resonances lie at 1.24 against 0.99 and 1.16 (review pair), 1.28 against 1.18 and 1.36 (crust), 1.24 against 1.17 and 1.28 (heavy). Below them the two stars of a pair answer alike: at a distance of 3 R within 4e-3, at 2.5 R within 1.1e-2, at contact within 4 to 13 per cent. Up to
  2.5 R the tides in both stars of such a binary shift the phase of the waves by 23.9, 1.64 and 4.58 radians; two stars with a jump instead of two smooth ones change this by 0.22, 0.016 and 0.021 radians (first order in the response, contact at 2 R). For the crust and heavy pairs with rapid conversion it is below 5e-4.
- *Random hybrid stars* (those of section 4; equal masses, one of the two is the hybrid star): the weaker resonance shifts the orbital phase by 0.003 radians in the median of 751 stars, by more than 0.01 in 200, by more than 0.1 in 34 and by 0.83 at most. In 742 stars it is reached before contact; there the largest value is 0.34, and 27 stars
  exceed 0.1. Among the stars with a jump below the critical one the largest is 0.25: a large Λ_2 can make up for a part φ of one per cent.
- *If the gravitational field is held fixed*, the phase shift of the interface mode comes out 1.06 to 26 times too large (median 3.3) for 37 hybrid stars of 1.4 solar masses, more so the closer the interface is to the surface; that of the f mode 0.93 to 1.46 times.
- *Published phase shifts of complete stars.* **(a)** Zhong, Miao, Pan and Yang (arXiv:2611.22417, figure 5; 18 stars). One constant of their matter is not given and was fitted here to the nine frequencies of each of the two families. All frequencies then agree within 0.7 Hz (828 to 1469 Hz). Their phase shifts, which span a factor of 220, are larger than those found here by 1.20 to 1.49; divided by the tail factor T(ω) the ratio is 0.957 to 1.013,
  and the figure can be read to about 2 per cent. Their formula is (26) without T. **(b)** Pereira et al. (arXiv:2504.16911; 27 stars of 1.4, 1.8 and 2.0 solar masses). The frequencies agree within 2.6 per cent, but the phase shifts of the interface mode are 12 to 170 times (1.8 solar masses) and 120 to 2000 times (2.0) those found here; for 1.4 solar masses they agree within a factor of 1.6 for strong transitions and scatter between 0.08 and 1.6e5 times for weak ones. From their own damping times (26) gives the values
  found here, within 22 per cent for 25 of the 27 stars. The difference comes from the integral used for the coupling. It contains a power of the lapse too much, and this spoils the cancellation that makes the coupling of a weak transition small ((27), (28); *proved* for a field held fixed). That this is the
  integral behind their numbers was checked: with their weight the overlap of the f mode comes out as in their figure 2 for all 27 stars within 0.3 per cent, up to a common factor (M/1.4 solar masses)^(1/2), and that of the interface mode within 25 per cent for 18 stars. For the nine others, all but one with density jumps of 0.4 or less, it differs by factors of up to 30; no reason was found for that.

![Phase shifts by the interface mode](figures/inspiral.png)

## 7. The damping of all resonances together

Known before: the damping of the f mode follows from B and ω within 1 per cent. For a star with two strong modes this fails for each of them. What stays is the sum (10). It is exact at the surface of the star, contains the axial response of the same geometry in place of the unknown rest, and all its terms are
positive, so it bounds the damping of all lines together from above. `damping.py` integrates it for 17 stars, 11 of them with a jump and both conversion laws: 1 with deviations of at most 2.4e-5.

| star | lines | outside the lines |
|---|---|---|
| polytrope n = 1, M/R = 0.1 | 0.9984 | 0.0016 |
| SLy, M/R = 0.1766 | 0.9958 | 0.0042 |
| SLy, M/R = 0.25 | 0.9932 | 0.0068 |
| causal matter, M/R = 0.3 | 0.9895 | 0.0105 |
| review pair with jump, slow | 0.3186 + 0.6795 | 0.0019 |
| the same, rapid | 0.9964 + 0.0017 | 0.0019 |
| crust pair with jump, slow | 0.4986 + 0.4972 + 0.0003 | 0.0039 |
| the same, rapid | 0.9911 + 0.0050 | 0.0039 |

*Why the damping of a single strong mode is so tight:* it uses up nearly all of a sum of positive terms that static numbers fix. In the simple form (11) the sum Σ 90γ/(ω⁶T) is 0.995 B at M/R = 0.1, 1.04 to 1.07 B near 0.18 and 1.30 B at 0.3. It goes over into (8b) of `interior-response` when the axial response
is taken off. *Internal friction* widens the lines, but only what is radiated counts in the sum.

## 8. The hidden mode: predictions and their outcome

If one line is seen, (10) says how much of B it leaves for others, and the mean of ω² says where they are (8). For the matched pairs, where the smooth partner gives the mean, the second line then follows within 0.05 to 0.2 per cent in frequency and 0.3 to 1.4 per cent in damping, for each of the six choices of the visible line (this is a check, not a prediction).

For ten new hybrid stars with envelopes that had not been used, the presence, strength, frequency and damping of the hidden line and the frequency of the single line at rapid conversion were predicted from M, B_2, B_3 and the visible line, and committed (8ac93ff) before the complete calculation. Allowed errors: 1 per cent in
frequency, 10 in damping. **Outcome:**

| | |
|---|---|
| frequency of the single line at rapid conversion | within in 10 of 10 (0.46 to 0.91 per cent, all too high) |
| part of the hidden line | nine within 0.0054 (true parts 0.016 to 0.118 of B_2), one star "no hidden line" although it has one of 0.020; no limit had been set for this |
| frequency of the hidden line | **outside in 9 of 9** (+4 to +29 per cent) |
| damping of the hidden line | **outside in 9 of 9** (+33 to +374 per cent) |

*Why it failed.* An error of the mean moves the hidden line by 1/(1-p) times as much, and the hidden parts were small. The mean of ω² had been taken from smooth stars with the same B_2 and B_3; it came out 0.4 to 0.9 per cent too high, since B_2 and B_3 do not fix it better for stars with jumps (section 3). With the mean of the star itself, which only a calculation
knows, the errors would have been 1 to 5 per cent (after the fact): further weak modes enter as well. So damping can show *that* a mode is hidden and how strong it is. It shows *where* only if the hidden part is large.

![Hidden modes foreseen and found](figures/foresee.png)

## 9. Effective radii

**The order** 9M/4 < R_2 ≤ R_3 ≤ ... ≤ R was read again step by step; the proof in general relativity stands. New is a proof in Newtonian gravity that takes three lines: each radius obeys one closed equation, d ln R_l/d ln m = G_l(ln(r/R_l)), and G_l rises with l (16). It
shows that nothing but "density ≤ mean density inside" is used. *Proved.*

In general relativity the same idea works for radii that need no reference star. Let A_l be the radius at which the outer field of l, followed inwards as if there were no matter, has the slope d ln f_l/ds = l - 1, which every static field has in the centre of a star. In weak gravity A_l = R_l. Each layer of matter moves A_l by an amount that depends on A_l alone and rises with l;
so A_2 ≤ A_3 ≤ ... ≤ R (18i). *Proved* for density ≤ mean density inside. For fifteen kinds of nuclear matter at 1.4 solar masses A_2 is 0.797 to 0.840 of the radius and A_3 0.822 to 0.857. All 582 random stars of the next paragraphs obey (18i), and so do 60 stars whose density rises outwards somewhere (`bounds.py rising`).

**Near uniform density** ln(R/R_l) are the moments of one positive function (17), so all their differences alternate in sign. *First order.*

**What a multipole sees.** Write R_l as the point mass e_l that a uniform ball needs in its centre to have the same response. It follows the excess mass e = m - (4π/3)ρr³, which says by how much the density inside exceeds that at r, with a delay: r de_l/dr = (2l-2+3e_l/m)(e - e_l) (18a). So every static response contains the whole rise of the density towards the
centre. The depth at which it takes place enters only through (r/R)^(2l-2): a rise at half the radius lowers e_l below e by at most 1/4, 1/16, 1/64 of its size for l = 2, 3, 4. This is the reason why a jump deep inside can replace a smooth rise further out in the pairs. *Proved in Newtonian gravity.* The figure shows it for the first pair with the relativistic form of the equation, (18a) with (18f), which holds for the field outside as well; integrated through all six stars it gives what follows from
their B_2, B_3, B_4 within 1e-9.

![Excess mass and what three multipoles see of it](figures/sees.png)

**How deep a static tide can see.** Keep everything outside a radius r and the mass inside it, and arrange the matter inside in any other way. An exact formula limits the change (21a), (21b); in weak gravity it is at most (m/M)²(r/R)^(2l-5) for μ_l. *Proved in general relativity* for matter whose density does not exceed the mean density inside.
The greatest change of the responses in per cent (`bounds.py reach`; four kinds of nuclear matter at 1.4 solar masses and the polytrope n = 1 with M/R = 0.1):

| inside | part of the mass | Λ_2 | Λ_3 | Λ_4 |
|---|---|---|---|---|
| 0.2 R | 1.7 to 2.8 per cent | 0.11 to 0.20 | 0.0028 to 0.0054 | 0.00008 to 0.0002 |
| 0.3 R | 5.7 to 8.7 | 0.8 to 1.4 | 0.04 to 0.09 | 0.003 to 0.007 |
| 0.4 R | 13 to 20 | 3.2 to 5.0 | 0.36 to 0.61 | 0.04 to 0.09 |
| 0.5 R | 24 to 34 | 9 to 13 | 1.7 to 2.7 | 0.37 to 0.60 |
| 0.6 R | 39 to 51 | 20 to 26 | 6.1 to 8.5 | 2.0 to 2.9 |

A measurement of Λ_2 to 1 per cent says nothing about the arrangement of the matter inside 0.2 R, and next to nothing up to 0.3 R; one to 10 per cent says next to nothing about the inner half of the radius, which holds a quarter to a third of the mass. Further multipoles do not help, they reach less deep.

![How deep a static tide can see](figures/reach.png)

A resonance of the core is hidden in the same way: its part of B_l falls like (r/R)^(2l+1) for small cores *(two uniform layers; proved for weak transitions, numerical for strong ones, `newton.py split`)*. The exception is a core whose frequency happens to meet that of the f mode. Among the 751 random hybrid stars of section 4 no core smaller than 0.40 R has more than one per cent of B_2 in a second mode.
In the other direction, the depth at which two stars begin to differ is the rate at which their B_l become equal for large l (21c) *(proved)*.

**Two multipoles bound the others and the radius.** If the density does not rise outwards, no body with given R_2 and R_3 has a smaller R_4, or any smaller higher R_l, than a point mass in a uniform ball (18c), and its radius is at least that of this ball (18b). *Proved in Newtonian gravity*, for any two multipoles.
The condition is needed: a body whose density rises outwards, but stays at the mean density inside, reaches 0.42 of the least ln(R_4/R_3) and 0.58 of the least ln(R/R_2).

*Proved in general relativity* are the same two bounds for the outer fields themselves. Follow the fields of two multipoles from the star inwards, as if there were no matter, to the radius r* at which their slopes differ by l_2 - l_1. The star is at least as large as r* (18g), and at r* the field of every higher multipole has at most the slope that continues this series, which sets a least value for its response (18h).
The reason is one property of the equations: a layer of matter changes the outer fields of the multipoles by amounts that are convex in l. Since M and A_l fix the outer field, everything proved in weak gravity for the R_l holds in general relativity for the A_l, and the least radii form a chain, A_2 ≤ A_3 ≤ r*(Λ_2, Λ_3) ≤ r*(Λ_3, Λ_4) ≤ ... ≤ R (18j). So M, Λ_2 and Λ_3 alone, without any equation of state, give a least radius and a least Λ_4. For fifteen kinds of nuclear matter at 1.4 solar masses the least radius is 0.850 to 0.880 of the true one from Λ_2 and Λ_3, and 0.872 to 0.902 from Λ_3 and Λ_4; the true Λ_4 is 1.063 to 1.099 times its least value.

![Outer fields followed inwards](figures/inwards.png)

One condition belongs to the proof. In the most dilute layers the relativistic excess mass can fall, and there the lower multipole must not have caught up with it: μ_l1 ≤ (1+z)/2 + X/(4+6p/ρ), which is 0.93 to 0.98 in neutron stars (X is r times the acceleration of gravity). Fifteen kinds of nuclear matter meet it at all masses from 1.0 to 2.0 solar masses for l_1 up to 7, and so do the pairs; for larger l_1 they meet a second form of it that uses the outer field alone *(numerical check of the condition, `bounds.py masses`)*. The least radius from Λ_2 and Λ_3 is 0.818 to 0.849 R at 1.0 and 0.884 to 0.907 R at 2.0 solar masses.
The condition is needed: 19 of 582 random stars, all of which break it, are smaller than some r*. Causality does not help: for a dense core in a very dilute envelope of causal matter (M/R = 0.098) r*(Λ_2, Λ_3) is 1.10 R.
Under the same condition there is a greatest radius from one multipole, which weak gravity does not know. It is far out, 1.3 (M/R = 0.4) to 6.7 R (0.05) for l = 2 and 1.05 to 1.29 R for l = 12 (`bounds.py slopes`).

*With the radii R_l* in place of the fields the bounds (18b), (18c) are numerical in general relativity: 1266 random stars stay above the least R_4, by 0.1 per cent (weak gravity) to 5.5 per cent (M/R above 0.3), and fifteen other stars above all bounds from l = 2 to 12. For the fifteen kinds of nuclear matter and 1.4 solar masses
R_2 is 0.821 to 0.871 of the radius, R_3 0.841 to 0.881, and the least radius that follows from both 0.860 to 0.896.

**High multipoles.** R_l → R whenever matter reaches the surface *(proved in general relativity)*. With a finite density there, (2l+1) ln(R/R_l) tends to a constant that gives the density at the surface over the mean density (19); with a density that vanishes like depthⁿ it grows as n ln(2l+1) (20). At l = 96 computed and expected values agree
within 1 per cent. A jump at the depth s changes B_l only by e^(-(2l+1)s): high multipoles know the envelope, not the core. For a measurement this is of little use, since only the lowest multipoles have a chance to be seen.

![Approach to the true radius](figures/surface.png)

**Any static fluid**, also with density inversions: the responses of all l are values of one function with a positive representation (22). A linear programme then gives the smallest radius that fits measured B_l: from B_2, B_3, B_4 between 0.807 and 0.907 of the true radius for five stars. If the density nowhere exceeds the mean density inside, R_4 itself is such a bound, and a better one, 0.84 to 0.99; if it does not rise outwards, (18b) with R_3 and R_4 gives 0.89 to 0.99. Without
these conditions the bounds between multipoles are weak: at known radius, B_2 allows a B_3 of up to 2 to 4 times the true value and, except for quark matter, does not fix its sign.

## 10. A test for matter that is not a fluid at rest

A star of perfect fluid whose density nowhere exceeds the mean density inside obeys ln Λ_3 ≥ F(ln Λ_2), formula (23), accurate to 1.2e-5 for M/R from 0.02 to 0.42. In weak gravity Λ_3 ≥ 0.1320 Λ_2^(7/5). Fifteen kinds of nuclear matter lie 12 to 25 per cent above it, the three pairs 32, 65 and 39 per cent above, the eight gravastars that share
B_2 and the frequency of a star 60 to 67 per cent below. The mass hardly enters, dD/d ln M = -0.05 to -0.2. Error propagation for correlated Λ_2, Λ_3 is in section 12 of the derivation.

![What a static fluid can have](figures/region.png)

*Gravastars.* Of 403 on the grid of `interior-response`, 297 have a B_2 that a fluid can have, 201 also R_3 ≥ R_2, and all of these also R_4 ≥ R_3 (found, not explained). The inequality (18h) between Λ_2, Λ_3 and Λ_4, proved for fluids under the condition of section 9, removes 151 more (for 65 of them the slopes of l = 2 and l = 3 meet at no radius, so no such fluid exists whatever Λ_4 is): 50 remain, and
the multipoles up to l = 8 remove no further one. (The numerical bound on R_4 from R_2 and R_3 leaves 95, among them these 50. The order of the A_l, (18i), is a weaker test than that of the R_l: 268 of the 403 pass it.) For 43 of the 50 there is a static fluid of the same radius with the same B_2 ... B_8, if its density may also rise outwards. So static data alone cannot exclude them. **One frequency does:** ω² of all 201 lies between 1.76 and 5.62 times that of the uniform star with the same M and B_2, fluid stars lie between 0.68 and 1.10.

A body that passes the test is not thereby a fluid star, and nothing here says that Λ_3 can be measured well enough.

## 11. Solid bodies

*Newtonian gravity, uniform density, incompressible (section 13).* A sphere that is solid throughout keeps the order of the radii: low multipoles are suppressed most. Solid shells between 0.28 and 0.62 R thick can reverse R_2 and R_3, but only by 0.4 per cent. Higher multipoles are reversed by thinner shells (R_5 and R_6 from 0.06 R on) and by up to 1.0 per cent. So a violation of a few per cent or more is no
crust. Whether density gradients or relativity change this was not calculated. In an elastic star the static response itself depends on the reaction law; sections 1 and 3 do not apply to it.

## 12. A finite conversion time

With linear relaxation of the phase boundary static responses do not change, and the two modes at τ = ∞ go over into the two at τ = 0 (figure in section 3, right). For small cores it is the lower mode that becomes the strong one of the rapid star, for large cores the upper one. Its width γ/ω reaches 0.005 to 0.03
near ωτ = 1, that of the other mode 0.5 to 1.6. Conversion damps the strong mode more than gravitational waves do for all times between ωτ = 0.006 to 0.03 and 60 to 440; at 900 Hz that is from about 1 to 5 microseconds up to 10 to 80 milliseconds. So whether a star of this kind rings with one line or with two, or whether conversion damps it before,
depends on a rate that no static measurement shows. For one star and one τ both modes coincide: core 0.6531 R, ωτ = 1.3765, ω - iγ = 0.0376113 - 0.0027091 i (numerical, found by Newton steps to |z_1 - z_2| = 1e-6).

## 13. Published numbers

Phase shifts in an inspiral: section 6. Interface mode of uniform layers with the field held fixed: section 4.

Two weak modes in the table of Gao and Steinhoff (2611.14243) next to the f mode had been left unexplained in `interior-response`: the damping formula was off by -13 and +35 per cent. If the outgoing f mode lies 0.34 and 0.32 per cent below the frequency listed for it, the mean deviation of the eleven weak modes falls from 6 to 0.7 per cent in one star and from 12 to 2.5 in the other, and these two agree within 0.8 (`neighbours.py`).

## 14. What is established, and how

| Statement | Evidence |
|---|---|
| static responses of all l do not depend on the reaction law, with density jumps | proved in general relativity |
| S_0 ... S_3 depend on the density alone; window (6), least distance (7); upper bound of the mean | proved in Newtonian gravity; in relativity numerical, up to the differences in section 3 |
| sum of the damping rates (10) | proved for narrow lines in general relativity; numerically 1 within 2.4e-5 |
| three pairs with equal B_2, B_3, B_4 and one or two strong resonances; stable; two of them with nuclear envelopes, one with matter that carries two solar masses | numerical, two independent methods |
| two strong modes need a density jump larger than the one that interrupts the sequence of masses | proved for two uniform layers in Newtonian gravity (small core); numerical for nuclear envelopes and random hybrid stars |
| order of the radii; R_l → R with its rates | proved in general relativity |
| short proof of the order | for the R_l in Newtonian gravity; in general relativity for the radii A_l that the outer field defines (18i) |
| what a multipole sees (18a); least radius and least further R_l from any two R_l (18b), (18c) | proved in Newtonian gravity for a density that does not rise outwards; for the R_l numerical in general relativity |
| least radius (18g) and least further response (18h) from two outer fields | proved in general relativity for a density that does not rise outwards, if μ_l1 ≤ (1+z)/2 + X/(4+6p/ρ) where the relativistic excess mass falls; that the stars of nuclear matter examined meet this is a numerical check |
| what a rearrangement inside a radius can change (21a), (21b); depth at which two stars begin to differ (21c) | proved in general relativity for a density that does not exceed the mean density inside; the table is a calculation with the two extreme cores |
| moment of inertia and mean frequency agree with B_l in first order (18d), limits of the mean (18e) | proved in Newtonian gravity; in relativity seen in the three pairs |
| ranges in the tables of sections 3 and 4 | numerical optimization and random samples: at least this wide |
| exceptional point at a finite conversion time | numerical |
| phase shift of an inspiral from frequency and damping alone (26) | first order in the width of the line, Newtonian orbit; agrees with the residues of the static response within 14 per cent, for modes with less than 1e-4 of it within 2.5 |
| weight of an overlap integral (27); one more power of the lapse spoils it (28) | proved in general relativity for a field held fixed |

**Open.** A proof in general relativity of (18b), (18c) for the radii R_l, which compare with a uniform star (for the A_l these bounds are (18g) and (18h)). Whether (18h) can be made as sharp as (18c) with the R_l. The window in general relativity with an error bound. Rotation, which couples multipoles and splits the lines. Elastic matter with density gradients. A realistic conversion rate. Whether the split can be seen in the merger of two stars or in its remnant, where
the frequencies are high, was not studied.
