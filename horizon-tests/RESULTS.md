# Results

The earlier folders asked what gravity can learn about the inside of stars. This one takes their tools back to the objects this repository is about: gravastars, wormholes and other bodies without a horizon whose surface lies just outside the place where the horizon would be. The question: **what does a small orbiting body notice when the horizon is missing?**

The usual answer is that a horizon swallows energy (*tidal heating*) and a reflecting surface does not, and that such a surface has a small static tide (*Love number*) where a hole has none. Both statements turn out to be two views of one process, and both are misleading for a real inspiral.

M = 1 and G = c = 1 for the object, q is the mass ratio, 2(1 + ε) the radius of the surface. A *line* is a frequency at which waves trapped between the surface and the potential barrier fit in resonance. K is the amplitude that the surface returns, D the spacing of the lines. Numbers in brackets are equations of [DERIVATION.md](DERIVATION.md).
Every statement carries its kind of evidence: *proved*, *numerical*, *estimate*, or *from linear theory* where an argument and a calculation agree but the model itself is the weak point.

## In short

1. **Such an object is a black hole that replays, after a fixed delay, what it has swallowed.** One function K(ω) contains everything, and the loss of a circular orbit follows from it exactly (3), (5) *(proved)*.
2. **On average it takes as much energy from the orbit as a hole, even if it reflects perfectly** (6) *(proved)*. What is missing is not the heat but its even flow: nothing between the lines, and at each line at once what the hole would swallow over the whole spacing (10). The orbit jumps ahead by δω = (F_H/F_inf) D (11).
3. **A real inspiral passes few lines.** If a surface has to stay outside its own horizon while it holds the trapped energy, only 0 to 2 lines can be passed *(estimate)*. One to three jumps cannot be described by a strength of the heating: a fit finds anything between -22 and +17 times the heat of a hole, in none of 94 cases a value within 0.27 of 1, and leaves up to 27 rad *(numerical)*.
   The usual formula, heating times 1 - |K|², fails in both directions: about 130 and 330 times too small in two examples with |K| = 0.001, more than 100 rad off for |K| near 1.
4. **A rotating object can stop an orbit.** There the lines push the body back. If the surface absorbs little, but enough to be stable by itself, and the mass ratio is small enough, the orbit is caught at a line and stays *(from linear theory)*. For spin 0.7 the window is an amplitude loss of 0.14 to 1.5 per cent per reflection; at ε = 1e-10 the mass ratio has to be below some 1e-5.
5. **The static tide is this same heating, replayed and added up:** k₀ = -(32/15) M/(delay of the echo) (18) *(proved to leading order)*. It is a constant only for tides much slower than an echo. Within the band of an inspiral it changes sign, and averaged over lines it is zero.
   And it needs a surface without friction: slow tides follow k = (16/15) iω/(R - iωL), L half the delay of an echo, R = 16πη with the viscosity η of the surface, R = 1 and L = 0 for a hole (19). Below ω = R/L there is no static tide but *more* heat than in a hole, 1/R times *(proved to leading order, checked against exact solutions)*.
6. **A static tide sets a smallest echo** (24), and an upper limit for the delay of the first one (23) *(proved, for surfaces that reject static fields, that is without friction)*.
7. **The delay of a "quantum horizon" is not a free assumption.** Thermal reflection up to a high energy forces it by causality, and the published law is within 11 M of the smallest possible delay (25) *(proved; compared numerically)*.
8. **Among the objects of this repository** seven of eight gravastars and wormholes show an inspiral the usual picture, no heating and a static tide; the wormhole with r₀ = 2.0005 M gives one jump. A quantum horizon of natural size is the best disguise: many broad lines, whose average is the heat of the hole *(numerical; section 7)*.

A prediction for three new objects, made from nothing but their static tide and committed before the check, came out right in what mattered, but not in every number; section 4.

## 1. Heat in packets

![Heating in steps, and its average](figures/heat.png)

*Left: a body that spirals inwards, solved in time. The hole takes energy steadily, the reflecting surfaces take it at their lines, around the same curve. Right: average over a band of frequencies for walls, soft surfaces, partly absorbing surfaces and a gravastar; the dashed limit is (6).*

*Why a perfect mirror takes energy.* Between surface and barrier a wave is trapped for some 1e7 to 5e9 M, much longer than the orbit needs to pass the line. What goes in at a line does not come back during the inspiral. The energy depends only on how fast the frequency changes, not on how narrow the line is (10).
Steady fluxes, the usual tool, say the opposite: in a steady state a narrow line is negligible (13). Both are right, but the steady state would need far more time than there is. For a line of vanishing width the steady state gives nothing, while the true share of (10) is 0.74 for μ = 1 and 0.32 for μ = 10 (figure in section 3); in the examples at the end of section 2 μ lies between 0.15 and 0.92.

| solved in time against the sum over lines, energy taken over that of the hole | lines passed | in time | from the lines | largest difference on the way, energy of the hole = 1 |
|---|---|---|---|---|
| wall at x = -150, l = m = 2 | 4 | 1.371 | 1.383 | 1.5 % |
| soft surface, the same place | 3 | 0.662 | 0.662 | 0.9 % |
| half of the amplitude returned | 3 | 0.806 | 0.806 | 0.04 % |
| wall, l = 2, m = 1 | 2 | 2.367 | 2.389 | 2.7 % |
| gravastar, ε = 1e-22, l = 2, m = 1 | 2 | 2.031 | 2.032 | 3.0 % |
| wormhole, ε = 1e-17, l = 2, m = 1 | 2 | 1.810 | 1.807 | 2.5 % |

These values are not 1 because so few lines are passed: the average comes out only over many.

*The same in general:* for any motion of the body the object differs from the hole only as far as the falling wave is correlated with itself after the delay of an echo (7) *(proved)*. A short burst shows nothing of the surface in its energy; a long steady signal shows everything.

## 2. What an inspiral shows

![Fitted heating and reflectivity](figures/inspiral.png)

*Left: 144 perfectly reflecting surfaces at random depths; each point is the strength of the heating that a fit with templates of a hole finds. Right: phase after 6e6 M against the reflected amplitude; dashed: the usual formula.*

| lines passed | surfaces | left after a fit without heating parameter | fitted heating (hole: 1, none: 0) |
|---|---|---|---|
| 0 | 5 | 2.2 to 3.1 rad | -0.2 to 0.3 |
| 1 | 47 | 4.3 to 27 rad | -22 to 17 |
| 2 | 26 | 2.7 to 16 rad | -13 to 13 |
| 3 | 21 | 1.7 to 6.0 rad | -5.1 to 5.6 |
| 4 to 6 | 34 | 0.5 to 2.9 rad | -1.8 to 2.4 |
| 7 to 10 | 11 | 0.25 to 0.85 rad | 0.67 to 1.3 |

The fit may choose start time, start phase, a shift of the frequency and one of its rate. No heating at all would leave 1.8 to 3.1 rad. So objects without a horizon are *easier* to tell from a hole than the usual formula says if they have one to three lines in the band, and *harder* if they have many. The figures come from a simple fit in a simplified model; they are not a forecast for a detector.

*Weak reflection* shows in first order. A surface that returns 0.1 per cent of the amplitude shifts the phase by 0.049 and 0.019 rad in the two examples of the figure, the formula 1 - |K|² says 0.00015 rad. (That the effect is of first order is known: Sago and Tanaka 2021.)

*How many lines can count?* Published arguments (Carballo-Rubio, Kumar and Lu 2018; Addazi, Marcianò and Yunes 2019; Chen et al. 2019) say that a surface at 2(1 + ε) that receives the energy E ends inside its own horizon unless ε > E/M. The trapped energy is about what the hole would have swallowed. That gives a smallest ε for each mass ratio:

| q | swallowed by a hole in 6e6 M | lines of l = m = 2: wall, gravastar, wormhole | first step of the wall | when M is 1e6 suns |
|---|---|---|---|---|
| 1e-4 (inspiral of 2.5e6 M) | 1.1e-9 M | 1, 2, 2 | δω/ω = 4.9e-4 | the orbit is 50 minutes ahead, after 5 hours |
| 3e-5 | 3.2e-10 M | 1, 1, 2 | 4.0e-4 | 2.9 hours, after 11 hours |
| 1e-5 | 9.6e-11 M | 1, 1, 2 | 3.2e-4 | 8.9 hours, after 22 hours |
| 3e-6 | 2.2e-11 M | 0, 1, 1 | none | - |
| 1e-6 | 4.7e-12 M | 1, 1, 1 | 1.2e-3 | 7.4 hours, after 8 hours |

So the case in which nothing is left of the difference, many lines, belongs to surfaces that would not survive the inspiral in linear theory. What remains is a clean signature: an inspiral without heating, interrupted by one or two sudden jumps whose size (F_H/F_inf) D is fixed by the hole's heating and by the depth.
*(Estimate. How a real surface reacts to the energy is unknown; the argument is about surfaces that stay where they are.)*

## 3. Rotating objects: orbits that stop

![The strength of a line, and the threshold for capture](figures/passage.png)

*Left: how much of its heat a line delivers if the orbit reacts. Right: a line that gives energy to the orbit holds it above the blue curve.*

A rotating hole gives energy to slow waves. With a reflecting surface the gift comes in packets, too, and at a line the body is pushed back. Beyond a threshold it does not get across (14). The mathematics is that of the "floating" resonances of a boson cloud around a hole; the published threshold there and the one found here are the same number, 1.059.

![Caught orbits, and the window of absorption](figures/rotating.png)

Three conditions have to hold together *(from linear theory)*:

* the object is stable by itself: the surface absorbs more than the barrier can add at any frequency. The least loss of amplitude is 6e-5 (spin 0.5), 1.4e-3 (0.7), 0.033 (0.9), in agreement with the published 0.3 and 6 per cent of the energy for spins 0.7 and 0.9;
* it absorbs less than twice F_H/F_inf (15). At the innermost stable orbit this is 0.0038, 0.015 and 0.055. For spin 0.9 the window is open only inside r = 3.8;
* the inspiral is slow enough. For ε = 1e-10 the largest mass ratio at r = 6 is 3.1e-6 (spin 0.5) and 1.9e-5 (0.7), for ε = 1e-44 about twenty times less.

| spin | ε | q | lost amplitude | outcome | trapped energy |
|---|---|---|---|---|---|
| 0.7 | 1e-10 | 1e-6 | 0.3 % | caught at r = 6.0 | 1.2e-11 M |
| 0.7 | 1e-10 | 1e-5 | 0.3 % | caught at r = 6.0 | 1.2e-9 M, more than ε |
| 0.7 | 1e-10 | 1e-4 | 0.3 % | passes | |
| 0.7 | 1e-10 | 1e-6 | 2 % | passes: absorbs too much | |
| 0.9 | 1e-10 | 1e-6 | 3.5 % | caught at r = 3.6 | 1.3e-11 M |
| 0.9 | 1e-10 | 1e-6 | 6 % | passes: absorbs too much | |
| 0.7 | 1e-44 | 1e-7 | 0.3 % | caught at r = 7.5 | 1.7e-13 M, more than ε |
| 0.7 | 1e-44 | 1e-6 | 0.3 % | passes: too fast | |

A caught body keeps radiating at one frequency, paid for by the rotation of the object. If such objects existed in this window, small bodies would pile up at fixed orbits instead of falling in; an inspiral that is seen to pass a line excludes the window for its object. How long the state lasts when the object slows down has not been calculated.

*It has to react at once.* If the orbit answers to the power with a delay, it swings around the line with growing amplitude and gets free, the earlier the longer the delay (`results/foresee_trial.json`). This was found by accident; see section 4. For real mass ratios the delay is far too short to matter (section 5 of the derivation).

## 4. A prediction, and a check that first went wrong

*The task.* Three objects that had not been used: a gravastar (ε = 1.3e-27), a wormhole (1.0e-26) and a wall (5.0e-42), drawn at random. Everything concerns one wave, the axial one with l = 2, m = 1. The prediction was given one number of each object, its static tide, and not its kind. From it follow the depth, the lines, the energy, and what happens to an orbit that reacts: μ = 2.5 (at rest), -0.85 and -1.6 (as if rotating).
Predicted: it passes in the first two cases and is caught in the third. Committed as `e0a358f` before any of these objects, and any orbit with reaction, had been solved in time.

*The first check failed.* The three runs without reaction and all four of the wormhole agreed. The other six broke down within 3500 M, long before the first line (`results/foresee_outcome_first.json`). The reason lies in the check: jitter of the orbit makes short waves, a perfect reflector returns them, and an instantaneous reaction amplifies them (26). The strength of this loop
depends on the width of the numerical source, so it is no property of the objects; the wormhole lets short waves pass and was not affected. Two independent remedies were worked out on another object (`foresee.py trial`), and everything was calculated again with both. Prediction and tolerances were not touched.

*The second check:* 21 runs, 3 without reaction and 18 with.

| | predicted | found |
|---|---|---|
| caught or passed | 6 runs caught, 12 pass | the same in all 18 |
| time at the end, orbits that pass | tolerance 500 M of 2e5 M | off by 5 to 305 M |
| energy taken without reaction, over that of the hole | 0.408, 0.461, 0.349 | 0.401, 0.460, 0.345 (tolerance 0.05) |
| frequency at the very end, caught orbits | tolerance 2.1e-4 | 4 of 6 inside; two are off by 2.4e-4 and 3.9e-4 |

The two misses are runs with the second remedy, whose short delay makes the caught orbit swing; averaged over the time in which it is held, the frequency agrees with the other remedy to 6e-6. The criterion had asked for the last value, so they count as misses. In all, 19 of 21 runs are inside every tolerance.

One static number was enough to foresee, for this wave, how an orbit passes three different objects. That works because near the horizon the static tide knows the depth, and the hole itself supplies the rest.

## 5. The static tide is a train of echoes

![A tide switched on, and the Love number against frequency](figures/tide.png)

*Left: a distant body is put in place around a wall; the answer comes in pulses, one per echo, and their average is the static Love number. Right: three kinds of objects against (18).*

In the time-domain solution the pulses follow at 794 to 796 M (2L = 795.7, output every 2 M), each has the area -2.139 (expected -32/15 = -2.133), and their average is -0.002688 (static: -0.002681).

*What follows for forecasts.* Studies of how well the tidal response of near-horizon objects can be measured use a constant Love number. For the surfaces from which these numbers are calculated this holds only while ωL ≪ 1. With a surface one Planck length outside, L = 179 M for 30 suns and 200 M for 1e6 suns: the response vanishes at 9.5 Hz and at 0.25 mHz and has its first pole at twice that,
below or inside the band where it is supposed to act. For ε = 1e-10 the first zero is at ω = 0.037, a circular orbit at r = 14. *(Proved to leading order for reflecting surfaces; it does not concern neutron stars or the boson stars of this repository, which trap no waves at such low frequencies.)*

*Which family?* Near the horizon the static tide of l = 2 knows only the depth, so a wall, a gravastar and a wormhole can have the same one, with different ε. The depth that other multipoles find differs by small constants: nothing for the wall, 2/l for the gravastar from l - 1 to l, 2.4 M from l = 2 to 3 for the wormhole (20). At ε = 1e-10 this is 1.0 and 2.8 per cent.
Two static tides with better accuracy would tell the family; one tide, or the inspiral, would not.

*Polar tides*, the larger ones in a real inspiral, come from the same depth. Only the point from which it is counted shifts, by M/2 for l = 2 and M/10 for l = 3. With this shift the published polar values of the wall and the gravastar follow constant by constant from the axial calculation *(proved for the outside; the comparison is in `results/tides_depth.json`)*.

| published formula against the exact static tide, l = 2 | ε = 1e-3 | 1e-6 | 1e-20 |
|---|---|---|---|
| wall, 32/(5(25 + 12 ln ε)) | 0.10 % | 4.3e-7 | exact |
| gravastar, 32/(5(43 - 12 ln 2 + 18 ln ε)) | 0.61 % | 1.2e-5 | exact |
| wormhole, constant 31 (tide does not act on the shell) | 14 % | 4.5 % | 1.2 % |
| wormhole, constant 25 (fluid shell without friction) | 2.1 % | 4.7e-5 | exact |

*The static tide depends on what the matter at the surface does* (21) *(proved, axial tides)*. If the fluid at the throat of a wormhole keeps its angular momentum, as in this repository, the static tide is half that of a wall in the same place. If it is at rest, only a remainder of order ε is left, and the same is true of the gravastar; these values were published by Chen, Tian and Zhang (2026) and come out here to second order in ε. So the logarithm and its absence are both right, for different states of the same shell.
The published constant 31 belongs to neither: it comes from the assumption that axial tides do not act on the shell, which holds for a shell without surface density, as in the gravastar, but not at a throat.

*Friction erases the static tide.* A shell comes to rest by friction, and long before that friction takes something from every echo of which the tide consists (22). (That the static Love number vanishes for a surface that absorbs, and follows the logarithm for one that does not, was known: Chakraborty et al. 2023, Silvestrini et al. 2025. Formula (19) joins the two and gives the frequency between them.)

![The slow tide of a gravastar and a wormhole with friction](figures/friction.png)

| friction R = 16πη | amplitude returned | tide static above | for a surface at ε = 1e-10 (wall, L = 41.9) | heat below that, over the heat of a hole |
|---|---|---|---|---|
| 0 | 1 | always | - | 0 |
| 0.001 | 0.998 | ω = 0.001/L | 2.4e-5 | 1000 |
| 0.01 | 0.980 | 0.01/L | 2.4e-4 | 100 |
| 0.1 | 0.818 | 0.1/L | 2.4e-3 | 10 |
| 1 (hole) | 0 | never | - | 1 |

So "a hole has no static tide, everything else has one" is not a safe test: it separates holes from surfaces without friction. Both parts of the slow tide together are safe, because R - iωL = (16/15) iω/k gives friction and depth separately from one frequency.
*(R = 16πη is derived for axial tides; (19) itself holds for the polar tides, which dominate an inspiral, too, but there the value of R for a given viscosity is only expected to be the same.)*

*What a static tide says about echoes.* Depth = delay + storage + loss (23). A measured k₀ gives a latest time for the first echo and a smallest amplitude somewhere in a band (24): for k₀ = -0.03 at least 6 per cent of the amplitude comes back somewhere between ω = 0.02 and 0.14, for -0.05 at least 17 per cent, for -0.01 only 0.03 per cent. The deeper the surface, the better it can pretend to be a hole.

## 6. What a measurement can tell

| measured | tells | does not tell | what would add it |
|---|---|---|---|
| static tide of l = 2 | the depth, one number | how much of it is delay, storage or loss; the family; the reflectivity | echoes, or l = 3 to better than 1 per cent |
| static tide = 0 | nothing certain: a hole, a soft surface, or any surface with friction | whether there is a horizon | the heat of the same slow tide |
| slow tide, elastic part and heat at one frequency | friction and depth of the surface (19); a hole has R = 1, L = 0 | the family | l = 3 |
| strength of the heating from a fit | that something differs from a hole | the reflectivity: the value can be anything | search for jumps, with size and spacing tied by (11) |
| one jump of the orbit | reflection at this frequency; its size gives D and the depth | |K|, if the line is narrower than √ω': 1 and 0.999 look alike | a second jump at the distance D as a test; echoes at late times |
| many lines passed | that the average is the hole's | nearly everything: heat and tide agree with a hole | a measurement within one spacing D |
| a short passage (scattering, plunge) | the outside | the surface, before the time of the first echo (7) | waiting for the echo |

## 7. The objects of this repository

The entries of `response-library/` are less extreme than most surfaces above. K can be defined for them exactly, by continuing the field outside them to the horizon as if the hole were there *(numerical, `results/inspiral_library.json`)*.

| object | static tide k₀, axial, l = 2 | first line, ωM | what a circular inspiral (l = m = 2: ωM < 0.136) shows |
|---|---|---|---|
| gravastar, M/R = 0.40 | -0.96 | none below 0.6 | no heating, a static tide |
| 0.44 | -0.51 | 0.52 | the same |
| 0.47 | -0.29 | 0.42 | the same |
| 0.49 | -0.16 | 0.34 | the same |
| wormhole, r₀ = 2.0005 M | -0.043 | 0.122 | one jump, δω/ω = 0.2 per cent, when the orbit is at r = 6.3 to 6.5 M |
| 2.005 M | -0.065 | 0.18 | no heating, a static tide |
| 2.02 M | -0.091 | 0.23 | the same |
| 2.05 M | -0.118 | 0.28 | the same |
| quantum horizon, E M = 1e6 to 1e12 (E its energy scale) | 0 | 1 to 3 broad lines in the band | fitted heating between -2.9 and 4.5; 0.4 to 5.1 rad left |
| the same, E M = 1e44 | 0 | 6 to 10 broad lines in the band | fitted heating 1.01 to 1.08; 0.07 to 0.35 rad left |

*Gravastars and wormholes.* For seven of eight the usual picture is right, because no trapped wave fits into the band. The first line of l = m = 2 enters it when ε falls below 1.2e-6 for a wall, 6.8e-5 for a gravastar and 4.0e-4 for a wormhole, if the surface returns polar waves like axial ones. At the one line of the wormhole with r₀ = 2.0005 M a body with q = 1e-5 gets 1800 to 2600 M ahead, 2.5 to 3.6 hours for 1e6 suns.
One exception: the shell of a gravastar can vibrate by itself (polar waves; Pani et al. 2010). This line lies in the band only if v² = dp/dσ of the shell exceeds the edge of stability by less than 12 to 19 per cent.

*A check against published modes.* Pani et al. (2010) computed the polar modes of gravastars next to the horizon, M/R = 0.49997 to 0.499999, and the orbits that excite them. All eight frequencies of their table follow here from the depth alone to within 6e-5; they are printed to 1e-4. So a gravastar close to the horizon returns polar waves like axial ones, and the sound speed of its shell does not matter, as they found. Their table begins at the compactness at which the line enters the band here.
They extrapolate to smaller distances with a power law, and estimate that the resonances leave the band of a detector in space when 1/2 - M/R is between 2e-38 and 1e-47. The law is logarithmic, ω₁ ≈ π/(3 |ln ε|): at 1e-48 the first line is still at 0.31 mHz for 1e6 suns, thousands of times above the power law, and further lines move into the band from above. The resonances do not leave the band; they become more *(proved to leading order; numbers in `results/inspiral_library.json`)*.

*Quantum horizons.* They return 19 to 51 per cent of the amplitude in the band and still look like a hole, by (6): many broad lines are passed, and their average is the heat of the hole. The natural energy scale for 1e6 suns is E M = 1e44, and there 0.07 to 0.35 rad are left after the fit, where missing heat would leave 2.4 to 3.1 rad. The much smaller scales of the library pass one to three lines and are easy to tell from a hole; they are no guide to the natural case.
The argument of section 2 against many lines is about reflecting surfaces that stay where they are. A quantum horizon takes most of the energy in; that it then grows like a hole and keeps its K is an assumption here.
What remains visible are the echoes after a short signal, as in the library's own runs: they come apart from the signal in time, and nothing averages them away.

*Boson stars* are not covered: they have no region near the horizon in which waves are trapped, and their tides behave like those of the stars in `interior-response/`.

## 8. Limits

* Linear waves, a body without size, circular equatorial orbits, leading order in q. With rotation, the coupling follows from the energy balance (leading order in the transmission T²); without rotation it is exact.
* The inside of a gravastar and the far side of a wormhole are calculated for axial waves, except for the vibration of the shell in section 7. Close to the horizon a gravastar returns polar waves in the same way (section 7); for the wormhole this is an assumption. For the polar waves with l = m = 2, which carry most of the heat, the surfaces are walls, soft and partly absorbing ones. The statements (3) to (15) need nothing but K, and the numbers of lines of gravastars and wormholes in section 2 only the depth.
* The surface keeps its place and its K whatever energy it holds. For ε far below the trapped energy this contradicts published arguments; all statements about many lines are then statements about the model.
* The fits of section 2 have five parameters and no noise. They show what a parameter means, not what a detector can measure.
* Not calculated: eccentric orbits, the spin-down that ends a capture, several lines of different harmonics at the same time beyond the four harmonics included.

*Next step.* The signature that survives all of this, one or two jumps with a size fixed by the depth, can be written as a template with two parameters. Before any search it needs the spinning case with an exact coupling, and an answer to the question what a surface does when it receives energy.
