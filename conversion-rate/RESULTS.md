# Results

A star with a density jump rings with two strong lines if displaced matter keeps its phase, and with one if it changes its phase at once (`hidden-structure/`). No static measurement contains the speed of this conversion. This folder asks three questions.
What can gravity tell about the speed? How fast can matter convert at all? What does a star ring like if the speed is neither zero nor infinite?

M = 1 and G = c = 1 unless physical units are given; w₀ = R^(-3/2). τ is the conversion time of the boundary and c = 1/(1 + sτ) the part of the ideal conversion that takes place at the rate s = -iω: c = 0 is *slow*, c = 1 *rapid* conversion. Numbers in brackets are equations of [DERIVATION.md](DERIVATION.md).
Every statement carries its kind of evidence: *proved*, *proved in Newtonian gravity*, *proposed* (with an argument and tests), *numerical* or *estimate*.

## In short

1. **A slow tide hardly knows any rate.** The static tide knows none, and neither does the ω² term: it is the same for every finite rate *(proved)*. The first term that knows one is the loss, and the density profile alone sets its ceiling, for every reaction in every part of the star (5), (7)
   *(proved; in general relativity to leading order in the frequency, and met by 385 random reaction laws)*. In neutron stars of 1.4 solar masses, made of eight kinds of matter, bulk viscosity cannot raise the dissipative tidal deformability Ξ above 4 at 100 Hz.
   The published limit from GW170817, Ξ below about 1200, therefore excludes no bulk viscosity at all.
2. **How fast a boundary converts depends on what has to cross it** *(estimates)*. Where strangeness or lepton number has to move, or where one neutron has to become three quarks, ωτ lies between 70 and 2e12 at every temperature from 1e6 to 1e10 K: slow. Only a transition that changes neither flavour nor the
   number of quasi-particles keeps pace with an oscillation, with ωτ of about 0.3 to 2.4, and only below some 2e8 to 7e8 K; in hotter matter the latent heat holds it back.
3. **A published law for the moving boundary produces more heat than there is free energy** *(proved)*. The heat per converted baryon is exactly a* - a*²/2 (16). Near equilibrium a front that moves as fast as the published condition allows makes more heat than it has free energy, by any factor.
   With the correct condition weak vibrations see slow, not rapid conversion, and the friction that was predicted to stop the growth of r modes at tiny amplitudes is at most 3e-4 of what gravitational waves supply in the example star, at every amplitude up to 1.
4. **One function F of the star contains its lines for every kinetics** (17) *(proved)*. Slow and rapid lines alternate; the phase of the shift of a line is the phase of c, so it shows what limits the conversion; and of two lines each tells how sensitive the other one is (20) *(proved in Newtonian gravity)*.
   Three numbers of the slowly converting star suffice for all rates (21) *(proposed)*. A prediction for six new stars, committed before their finite or rapid conversion was calculated, came out right in all six: rapid line to 0.005 per cent, largest damping to 0.6 per cent.
5. **One line or two?** With the boundaries of point 2: two, as for slow conversion, whenever flavour, lepton number or the number of quasi-particles changes. In the remaining case a cold star of the three matched pairs has one *broad* line, 7 to 114 times broader than gravitational waves alone would make it, which gives 0.8 to 15
   per cent of its energy to waves. The single *narrow* line of ideal rapid conversion would need a conversion at least 5 times faster than a boundary without any obstacle allows *(numerical, with estimated rates)*.
6. **What gravity can tell about the speed** is the friction of the line that belongs to the boundary: by how much it is damped faster than its own radiation explains. The phase of an inspiral only tells slow from rapid.

## 1. Slow tides

*Why they are blind.* In a slow enough tide the matter follows the one flow that compresses nothing and converts nothing, however fast its reactions are, because friction and not inertia selects the flow. This flow and its kinetic energy N K_s follow from the density profile. Matter that is in equilibrium at every moment would
flow without rotation, with less kinetic energy N K_b. All that reactions can do to a slow tide lies between the two: B(ω) = B₀ + ω² [N K_b + z N κ], κ = K_s - K_b. For bulk viscosity and for a boundary with a constant resistance z lies in the half disc of the figure, and Im z ≤ 1/2 (7).

![Limit of the friction, and one star with rising viscosity](figures/disc.png)

*Left: random viscosity profiles. Right: a polytrope whose viscosity is raised by nine orders of magnitude; beyond the maximum the matter resists compression so much that it hardly takes place, and the loss falls again.*

| star of 1.4 solar masses | R in km | Λ | Nκ w₀²/B₀ | Ξ by bulk viscosity at 100 Hz, at most | phase of two such stars up to 500 Hz, any reactions, at most | the same over the phase of the static tide |
|---|---|---|---|---|---|---|
| WFF1 | 10.41 | 151.8 | 0.0016 | 0.069 | 0.0020 | 0.7 % |
| APR4 | 11.32 | 247.6 | 0.0027 | 0.24 | 0.0071 | 1.4 % |
| SLy | 11.71 | 295.6 | 0.0038 | 0.44 | 0.014 | 2.2 % |
| MPA1 | 12.43 | 479.1 | 0.0023 | 0.51 | 0.016 | 1.6 % |
| H4 | 13.95 | 855.2 | 0.0045 | 2.6 | 0.085 | 4.9 % |
| MS1 | 14.93 | 1379.3 | 0.0031 | 3.6 | 0.13 | 4.4 % |
| jump at 2 n₀, SLy outside | 10.26 | 117.4 | 0.0029 | 0.090 | 0.0037 | 1.5 % |
| jump at 2 n₀, H4 outside | 12.19 | 273.4 | 0.0146 | 1.8 | 0.072 | 12.8 % |

47 stars of 1 to 2 solar masses are in `results/tide_stars.json`; the largest Ξ at 100 Hz is 40 (MS1, 1 solar mass). The limits on Ξ are leading order in ω: 100 Hz is 0.04 to 0.1 w₀ in these stars, and there Newtonian polytropes exceed (7) by up to 4 per cent.
At 0.5 w₀ they can exceed it four times, so the phases up to 500 Hz are taken from (5), which holds at finite frequencies. *What this means for GW170817.* From Ξ ≲ 1200 an upper limit of 4.57e31 g/(cm s) for the mean bulk viscosity has been derived with a law linear in ζ.
This law ends between about 1e29 and 1e31 g/(cm s), depending on the frequency and on where in the star the viscosity sits. At the quoted limit it gives Ξ = 130 to 570 for a polytrope; the true value is 0.1 to 1.8. So the measured Ξ carries no information on bulk viscosity.
The same follows without the expansion in ω: up to 500 Hz a constant Ξ = 1200 would shift the phase of two stars of 1.4 solar masses by 1.9 rad (10), while any reactions shift it by at most 0.13 rad in the eight kinds of matter.
*The limit on shear viscosity is not touched:* shear stress does not vanish for the flow without compression.

![Largest friction of neutron stars](figures/reach.png)

*In general relativity* the argument stands or falls with one sign: circulating matter drags the frames along, and the gravitational part of its kinetic energy has no definite sign. The total is positive in every star; this is a known theorem (Prabhu, Schiffrin and Wald 2016), and for the flows that count here it takes the explicit
form (9a) *(proved)*. The dragging takes away up to half of the radial inertia; without it κ would be wrong by -31 to +173 per cent. With it, κ calculated from the flows alone agrees with the solver of `hidden-structure/` in 55 stars to 0.2 per cent or better, and the rate ω_g of three density jumps to 5e-4.
For 75 given viscosities in five stars the same flows give the complex loss itself, with a difference from the full equations that falls as ω² (7e-5 at 0.005 w₀).

*Tests.* Newtonian stars, by an independent variational method: K_s in two ways to 2e-8, the moment S₋₁ against N K_s to 2e-8, 1200 random laws in the half disc or its extension with an excess of at most 0.0014 that falls as ω², all friction and all buoyancy modes below 0.2 to 0.7 w₀ at most 0.94 of the limit (5).
Relativistic stars: 385 of 405 random laws are resolved by the grid, and all of these obey (7) to 0.0023; the friction of 45 laws up to 0.3, 0.5 and 0.7 w₀ is at most 0.79 of the limit. The buoyancy modes of a star with weak stratification supply N κ to 0.3 to 0.7 per cent.

*A sharp statement is possible for the jump alone:* its loss has one pole, z = 1/[1 + s/(τω_g²)] (8), with ω_g between 1.4 and 1.7 w₀ in the three pairs. Accuracy 0.003 at 0.03 w₀ and 0.04 at 0.1 w₀; what is missing grows as ω².
If the two limits, slow and rapid, are taken at the same frequency instead of ω → 0, (7) is exact for boundaries at every frequency below the lowest line *(proved in Newtonian gravity, for a single jump also in general relativity)*: in the stored numbers for one jump z lies on its circle to 7e-8 up to 0.3 w₀, and 7200 cases with two boundaries of different resistance obey the exact form up to the lowest line.

## 2. How fast can a boundary convert?

A baryon that crosses the boundary gains the free energy A = Δp [1/n], and everything it has to do on the way costs a part of it. The resistances add up, and the converted column relieves the pressure (12).

![Conversion time against temperature](figures/rates.png)

| ωτ for a line at 1.6 kHz, five stars | 1e6 K | 1e8 K | 1e9 K | 1e10 K |
|---|---|---|---|---|
| arrival of the particles, each of them converts | 0.8 to 2.0 | same | same | same |
| one neutron becomes three quarks (E₀ = 30 to 300 MeV) | 7e9 to 2e12 | 7e5 to 2e8 | 7e3 to 2e6 | 70 to 2e4 |
| strangeness diffuses away, weak reactions included | 2e3 to 4e4 | 9e4 to 2e6 | 5e5 to 9e6 | 4e5 to 9e6 |
| latent heat | below 3e-7 | 0.002 to 0.3 | 2 to 250 | 2e3 to 3e5 |

All of this is *estimated*. The first line is the resistance of a point contact and good to a factor of about seven: a boundary that lets every particle through and has matter in local equilibrium on both sides may have 0.15 to 0.28 of it (from a formula for metals). The second line contains an unknown matrix element, hidden in E₀.
Diffusion constant and weak rate are taken from the literature. Where the electron fraction differs between the phases, lepton number has to diffuse, with the same result (Zhang, arXiv:2612.25286). Not covered: paired matter, whose condensate might carry baryons across without quasi-particles; mixed phases; neutrinos above some 1e10 K;
fronts that become unstable or turbulent.

*Strong oscillations* open the blocked channel, because the free states grow with the affinity: |c| ≈ A²/(4E₀² ωτ_S) (15). With E₀ = 100 MeV |c| stays below 0.03 for affinities up to 30 MeV per baryon and is 0.12 to 0.27 at 100 MeV. A change of the pressure by as much as the pressure at the boundary itself amounts to 23 to 93 MeV in these stars.

## 3. The free energy of a moving boundary

Behind a boundary between nuclear and strange quark matter strangeness has to be made. The published condition for its motion asks that the new matter, as it is at the boundary, be favourable: a*²/2 ≤ ε, with the K charge a* per baryon left at the boundary and the free energy ε per baryon. It is necessary, but not sufficient. What diffuses away from the
boundary costs free energy too. The heat of every steady front is a* - a*²/2, exactly and for any reaction law (16). So this quantity, not a*²/2, has to be paid by ε. It is the condition that a neutron, with its flavour, can enter the matter that it meets.
The same holds on the way back, when quark matter turns into nuclear matter: k a* - a*²/2 with the missing charge k. This half of the cycle supplies most of the friction in the published calculation.

![Heat and free energy of a front](figures/front.png)

*Left: heat over free energy if the front moves at the largest speed that each condition allows. Right: the same front under an oscillating pressure, solved in time.*

| | published condition | a neutron can enter |
|---|---|---|
| heat over free energy, a* = 1e-4, 0.01, 0.6 | 2.0e4, 199, 2.33 | 1, 1, 1 (to 4e-7 or better) |
| oscillating front, weakest amplitude | c → 1, heat 8.6e3 times the free energy | c = 0.0162 + 0.0355i, linear theory 0.0162 + 0.0355i |
| r mode of a hybrid star at 600 Hz, 1e7 to 1e10 K | friction exceeds the gravitational waves above an amplitude of 3e-14 to 3e-13 | friction 1.4e-5 to 2.1e-4 of the waves at every amplitude up to 1; up to 1.1 times that if strangeness diffuses on both sides |

*Consequences.* The boundary answers in proportion to the pressure, not to its square root. Weak vibrations see slow conversion; and this friction does not stop r modes. The authors had called their speed an upper limit and then assumed that the boundary moves at it.
The corrected mechanism could still matter if some process other than diffusion carried the strangeness away.

## 4. One function for all rates

The equations of the star contain the kinetics in one row and linearly. Hence c/(1 - c) = 1/(sτ) = F(z) for every line z (17): what is known about the star stands on one side, what is known about the kinetics on the other. The direct search for lines agrees with this to 2e-9 or better, and the double line of `hidden-structure/` is found again to nine digits.

| | polytrope pair | crust pair | heavy pair | jump at 2 n₀, SLy | jump at 2 n₀, H4 |
|---|---|---|---|---|---|
| slow lines in Hz (share of B₀) | 812 (.282), 938 (.718) | 2130 (.460), 2452 (.540) | 1645 (.348), 1790 (.652) | 1293 (.0009), 2328 (.9991) | 1470 (.018), 1971 (.982) |
| W/ω, shift per unit of c | -.139, -.066 | -.111, -.120 | -.163, -.120 | -.398, -.0004 | -.337, -.008 |
| rapid line, calculated and from three numbers | 897.2, 897.2 | 2283.5, 2283.8 | 1729.2, 1729.2 | 2326.6, 2326.6 | 1961.1, 1961.1 |
| largest damping/ω of the surviving line, at ωτ | .029 at 1.6 | .059 at 1.7 | .026 at 3.7 | .0007 at 1.1 | .0031 at 1.5 |
| by waves alone, slow and rapid | 1.5e-4, 1.8e-4 | 1.5e-4, 4.4e-4 | 2.7e-4, 3.8e-4 | 4.9e-4, 4.9e-4 | 4.3e-4, 4.3e-4 |

*Rules.* (a) Between two neighbouring slow lines lies exactly one rapid line. (b) A line moves by δz = cW with a real W < 0. A boundary limited by its interface only damps it; one limited by diffusion lowers the frequency by as much as it damps. (c) (W₁/ω₁) : (W₂/ω₂) = σ₂ : σ₁, so the weak line is the sensitive one.
This is exact for two homogeneous layers; in the six new compressible stars the ratio is 0.63 to 0.89 of that, because p modes take part. (d) The lower line survives if its |W|/ω is less than that of the upper one, or less than 0.17 times that if diffusion limits the conversion; otherwise the upper one does (22).
(e) The survivor runs on an arc from its slow to its rapid place, so its largest damping is a fixed part of this distance (23): half of it for a constant τ; 1.2 times it for diffusion if the line rises and 0.2 times if it sinks. The survivor was right in 22 of 22 cases (`ringing.py fates`, eleven stars;
a check after the fact, not a prediction), the damping 1.0 to 1.6 times this value, and within 2 per cent of it if one line carries more than 97 per cent of the static response.

*The prediction.* `foresee.py predict` took from six new stars three numbers of the slowly converting star each (two W, and ω_g from a slow tide) and wrote down the rapid line, which line survives, how broad it gets and at which conversion time, for a constant conversion time and for diffusion.
This was committed (`9087b72`) with the allowed errors of 1, 10 and 15 per cent before any of the six was calculated with finite or rapid conversion. Outcome: 6 of 6. Rapid line to 0.005 per cent, largest damping to 0.51 per cent, its place to 0.54 per cent (the step of the table), and the right survivor in every star.
An earlier, uncommitted run had failed to give numbers for two stars because of a division by zero; it was repeated before any comparison.

![Predicted and calculated damping](figures/foresee.png)

## 5. One line or two?

![From slow to rapid conversion](figures/lines.png)

*Left: the two lines of one star while the conversion time falls; dotted: from three numbers of the slowly converting star, without waves. Right: part of its energy that the surviving line radiates.*

| boundary | lines of the three pairs | lines of the two hybrid stars |
|---|---|---|
| strangeness has to move, 1e6 to 1e10 K | two, damped as by waves alone (up to 1.23 times as fast at 1e6 K) | two; that of the boundary is damped 6 to 1200 times (SLy) and 1.03 to 8.6 times (H4) as fast as by waves |
| one neutron becomes three quarks, E₀ = 100 MeV | two, the same up to 1e9 K; at 1e10 K up to 6 times as fast | two; the boundary line 160 and 2 times as fast at 1e9 K |
| number and flavour of quasi-particles unchanged, up to 1e8 K | one; damping/ω 0.020, 0.030, 0.013; 0.8, 1.2, 2.8 per cent radiated | the strong line, 1.3 and 6.5 times as fast as by waves; the boundary line is gone |
| the same at 1e9 K | two, damped 6 to 73 times as fast as by waves | the strong line, 1.02 and 1.5 times |
| the same at 1e10 K | two, nearly undisturbed: the latent heat blocks conversion | two; that of the boundary 900 and 7.6 times |

With the least resistance that a boundary without obstacles can have, ωτ at the rapid line is 0.26, 0.29 and 0.36 in the three pairs, and the line is still 32, 15 and 6.8 times broader than by waves alone; 3.1, 6.6 and 15 per cent of the energy are radiated.
Friction becomes weaker than the waves only below 0.008, 0.021 and 0.062. So the ideal of rapid conversion, one line as narrow as waves make it, is not reached in them. In the hybrid stars this question hardly arises: one line carries 98 to 99.9 per cent of the static response,
and conversion takes away its weak partner.

## 6. What gravity can tell about the speed

![Inspiral and ringing](figures/sweep.png)

*Left: phase that two equal hybrid stars of 1.4 solar masses lose to their matter up to a given frequency; the curves are formal at the upper end, where such stars touch. Right: damping of the boundary line, relative to waves alone, for the rates of section 2.*

| measurement | what it says about conversion | what it cannot say |
|---|---|---|
| static tides, all multipoles | nothing *(proved)* | |
| ω² term of a slow tide | nothing in the limit ω → 0 *(proved)*; at a finite ω, on which side of (ω/ω_g)² the number ωτ lies | the rate |
| loss in a slow tide | something only if ωτ is of order (ω/ω_g)², and at most the amounts of section 1 | what reacts, and where |
| phase of an inspiral through the line of the boundary | slow or rapid: 0.63 against 0.02 rad or less for H4, 0.013 against 0.0006 for SLy | how slow: at ωτ = 100 the phase is only 2.5 to 3 per cent smaller, and the difference falls as 1/(ωτ) |
| number and place of the lines | slow or not | how slow, because δω is second order in 1/(ωτ) unless diffusion limits the conversion |
| **damping of the boundary line, compared with what it radiates** | **Im c = excess damping/abs(W)**, down to Im c = 5e-8 (SLy) and 5e-6 (H4), where friction equals radiation | the cause, unless a second line or another temperature is measured |
| the same for two lines | the exponent of c(ω): 1/ω for an interface, 1/√ω for diffusion. In the three pairs this is a difference of 4 to 7 per cent, so W₁/W₂ has to be known better than that, from a model of the star; (20) is not enough | |

*Why the area does not change.* The moments of Im B weighted with 1/ω and ω are fixed by the equilibrium (4). Kinetics only moves absorption from one frequency to another. A resonance that is passed takes the same phase whether it is narrow or broad, as long as it stays below its neighbours.
That is why the inspiral sees *that* there is a slow boundary, but not its rate.

*What would recover the rate.* The energy that a passing companion leaves in the boundary line is known from its strength in the static response. The energy that comes out as waves is measured. The rest is friction. In formulas, the radiated part is 1/(1 + |W| Im c/γ_waves) for a slow boundary.
A detection at the frequencies and strengths concerned is another question that is not treated here.

## 7. How this was checked, and what went wrong

* The function F against direct searches (1e-9 or better), against a star of two homogeneous layers solved in closed form ((20), alternation and the rapid line exact, (21) to 4e-5), and the relativistic solver extrapolated to M/R → 0 against the same closed form (4e-5 in the frequencies, 4e-4 in ω_g, 3e-3 in W).
* The loss of a slow tide by a Newtonian code that shares nothing with the relativistic one. The front law by two independent calculations, steady and in time.
* *Corrected on the way:* the two-line rule without the slow-tide number put the vanishing line in the wrong place, hence three numbers. A guess for W in terms of the shares alone was wrong by a factor of 2 to 4; only the ratio (20) holds. A second-order term in (8) had no basis and was dropped.
  The conversion time below which one narrow line appears was first estimated too low by about a factor of ten and is now calculated.
* *Corrected after an independent check of the derivations:* (i) |W|/ω alone was said to decide which line survives. With diffusion this is wrong; (22) replaces it. The committed prediction had compared the two W for both kinetics; in its six stars the two rules agree.
  (ii) A slow tide loses most if the *flow* relaxes in about one period, not the reactions, which are then much faster. (iii) (7) and (11) are leading order in ω; their range is now stated and calculated. (iv) The largest damping of the survivor was tied to the share of the other line;
  what counts is the distance between its slow and its rapid place. (v) The radiated part came from a formula that is right for narrow lines only and even gave negative values for broad ones; it is now a balance of energies (24). (vi) The arrival time τ_S was called a lower bound; it is a scale.
  (vii) Section 3 had left out the way back from quark to nuclear matter.
* *Limits of the calculation:* no rotation, no shear stress, no superfluid, linear tides except in section 3 and in (15), l = 2; sections 4 and 5 for one sharp density jump with matter in equilibrium on both sides.
  In general relativity (7) is proved to leading order in ω, but the limit (9) for all friction below a finite frequency is only proposed. The p modes that enter (9) are those below the first standing gravitational wave of the exterior; in the heaviest stars none is left, which makes the limit for *any* reactions too small by
  an estimated few per cent there.

## 8. Open

1. Paired matter. A condensate on both sides could carry baryons without quasi-particles; then neither Pauli blocking nor the arrival of particles limits the conversion. This is the one way left to a single narrow line.
2. A limit like (5) for all friction below a finite frequency in general relativity, where waves outside the star belong to the response.
3. A mixed phase instead of a sharp boundary: many small boundaries in parallel, with short diffusion lengths.
4. Rotation: the r-mode friction of section 3 with the corrected law at other boundaries, and Coriolis splitting of the boundary line.
5. A measurement of the rate at a real phase boundary with Pauli blocking: ³He is the nearest laboratory system.
