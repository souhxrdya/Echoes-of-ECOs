# Results

A small body passes an object without a horizon and, on the same orbit, a black hole. R is the difference of the two waves, Psi the wave of the hole. M = 1, u is retarded time. B is the static
response of the object (Love number k = B/(12 r_o^5) for radius r_o), A its absorption (64 for the hole), alpha = (64 - A)/5. Equations in brackets are those of [DERIVATION.md](DERIVATION.md).

## In short

1. **For stiff objects that do not absorb, one static number decides the wave of a close encounter.** An object with static response B < 0 acts like a reflecting sphere, Psi = 0, at the radius r_B
   where the static field outside the object would have its zero: U(r_B) + B D(r_B) = 0. Nothing is fitted. On parabolic orbits down to 4.2M (capture begins at 4M) object and sphere differ by about 1
   per cent of R, by at most 3.3 per cent for the gravastars and 4.3 per cent for the uniform stars to which the law applies. Whether it applies is decided beforehand: an estimate from static
   integrals must give at most 5 per cent. The reason can be proved in the simplest case: the second-order terms in frequency of object and sphere nearly cancel (section 4). With a second static
   number, the norm N of the static field inside the object, the difference falls to at most 0.8 per cent.
2. **The law was tested with predictions committed before the waves were computed.** How far object and sphere may differ follows from static integrals. Of 67 such predictions, for 13 new objects, 65
   hold. The 2 that fail belong to the fastest orbit (v = 0.5): there object and sphere differ by 3.0 and 3.7 per cent instead of at most 2.3 and 3.4. So the sphere still describes these waves, but
   the frozen rule for its error is too optimistic for fast orbits when the sphere lies near the horizon.
3. **The change of the wave reaches per cents and more.** On parabolic orbits R/Psi (root of the ratio of the energies) passes 1 per cent at periastron 4.9M to 5.4M for half-reflecting surfaces at the
   horizon and a gravastar of compactness 0.30, at 6.1M for a reflecting sphere at 2.5M, and at 7.5M and 9.7M for two gravastars whose shell is set vibrating. For distant orbits R/Psi = 7.52 |k|
   (r_o/r_p)^5, k being the Love number.
4. **Where static numbers are not enough:** objects with B > 0, which yield: their own vibration decides, and the second number does not help; some objects whose sphere lies within 0.05M of the
   horizon; and surfaces that absorb. Ordinary fluid stars have B > 0 for polar waves.
5. **The exact statements at null infinity hold for this source and for polar waves**, there with one changed constant (5/12 instead of 1/6). Of 360 numbers predicted before the evolutions 312 agree,
   46 are inconclusive and 2 disagree; the two are traced to the rule that reads a finite record, not to the theory. In the third moment absorption and static response separate by phase.
6. **A body on a parabolic orbit gives no net tidal kick with |m| = l**, for every l in Newtonian order and to 1.4 per cent (l = 2) in the exact field. The static imprint in the second moment is
   therefore almost purely m = 0, although the wave is mostly m = 2.
7. **Another mass, clock or orbit does not hide R.** Where R/Psi exceeds 1 per cent, 30 to 100 per cent of R remain after the best change of amplitude, mass, clock, azimuth, periastron and energy.
8. **By-product: the polar waves of a thin-shell gravastar obey a simple exact law.** The shell is one oscillator between two strings. This gives its stability range in closed form, and shows that a
   line published as the onset of an instability is one where the shell vibrates without radiating.

These are statements about computed waves of a test body in linear order. They say nothing about detection.

## 1. What was computed

    R(omega) = b(omega) Psi_H(omega)                                                                    (2)

Psi_H is the wave that would have entered the horizon; it contains the orbit. b contains the object. Both are computed at real frequencies with a new code for axial and polar waves, and independently
in the time domain up to future null infinity with the moving body as source. l = 2, for two orbits also l = 3.

| Object | edge | B axial | B polar | r_B axial | r_B polar | A | |
|---|---|---|---|---|---|---|---|
| gravastar 0.30 | 3.33M | -51.9 | -13.7 | 2.70M | 2.22M | 0 | shell with v^2 = d(pressure)/d(density) = 0.9, vibration at M omega = 0.460, damping rate 0.069 |
| gravastar 0.40 | 2.50M | -11.5 | +5.2 | 2.24M | 2.19M (soft) | 0 | same v^2, 0.312, damping rate 0.0034 |
| gravastar 0.4273 | 2.34M | -7.6 | +12.1 | 2.15M | 2.32M (soft) | 0 | same v^2, 0.216, damping rate 1.8e-4 |
| reflecting sphere | 2.50M | -29.6 | -40.3 | 2.50M | 2.50M | 0 | Psi = 0 |
| surface +1/2, surface -1/2 | x = -20 | 0.0003 | 0.0004 | | | 21, 192 | reflectivity +1/2 and -1/2, r - 2M = 3e-5 M |

r_B is the radius of the equivalent sphere of section 4; "soft" means that the derivative of the field vanishes there instead of the field. These six are the examples of section 3; the law of section
4 was examined with 42 objects.

The gravastars are model objects: their polar waves are stable only because the shell has exactly no surface density (section 6).

## 2. Evidence

| Claim | Assumptions | Analytic | Independent numerical evidence | Leading uncertainty | Status | What would refute it |
|---|---|---|---|---|---|---|
| R = b Psi_H for a body on a geodesic | linear object, Schwarzschild exterior | proof; structure published | complete transforms of 27 withheld waves, time against frequency domain, 8 frequencies each: 1e-12 to 5e-8 of the largest | none seen | established | a difference that survives refinement |
| At a fixed place int R dt = D q0/5, int t R dt = -D q1/5 with q0 = B J, q1 = alpha J - B J1 | as in `radiative-response` | proof | withheld: 135 of 180 agree, 45 inconclusive | rounding in records of 3000M, worst at x = 34 | established | as above |
| At null infinity: zeroth and first moment zero, second (2/15) q0 | same | proof | withheld: 135 of 135; q0 within 2e-7 to 5e-3, median 1.3e-5 | ringing at the end of the record | established for l = 2 | as above |
| Third moment -(2/5) q1 after the logarithm; for polar waves q1 - q0/2 (4) | same, mass and clock known | proof; constants agree with published tail constants for every l | withheld: 42 of 45, 1 inconclusive, 2 disagree; q1 within 2e-5 to 1.3e-2, median 8e-4 | third order of the tail, not in the rule: explains all 90 readings of q0 and q1 (`late`) | established for l = 2 | a disagreement that remains with the exact late field |
| No net kick with abs(m) = l on a parabola (5) | Newtonian order | proof | exact field, nine orbits from 4.1M to 100M: 0.03 to 1.4 per cent (l = 2), 0.03 to 0.7 per cent (l = 3) | none | established | a larger ratio at large distance |
| An object without absorption and with B < 0 changes the wave like a sphere with Psi = 0 at r_B (18) | no vibration in the band, r_B >= 2.05M | (16) exact, (18) its low-frequency limit; near cancellation proved in the simplest case (19) | 67 predictions committed beforehand, 65 hold (4 of them for B > 0 on distant orbits); four objects and their spheres evolved in time differ by the same amounts | next orders in frequency; waves caught between sphere and barrier | supported; the frozen rule for the size of its error is refuted for fast orbits with a sphere near the horizon (2 of 28 close cases, 1.1 and 1.4 times the allowed difference) | an object of this kind that differs from its sphere by much more than estimated |
| With B and N the sphere errs only at relative order omega^4 (20) | no absorption | follows from (17) | measured powers 1.98 to 2.02 with B alone, 3.98 to 4.02 with both, for both signs of B; sizes in section 4 | next order; no use beyond the first vibration | established as an expansion; its sizes were computed afterwards, not predicted | a power below 4 |
| How b changes when the edge moves at fixed static field, d b/d x_e = -omega^2 W Y^2/(out' Y - out Y')^2 | fixed logarithmic derivative, no absorption | proof | difference quotients at 9 points: 2e-9 | none | established | another value |
| Distant orbits (7), (8) and the energy absorbed | r_p >> M | derived from the quadrupole formula | four orbits from 30M to 240M, extrapolated: within 1.2e-3 for energy, absorption, axial and polar waves, two objects | extrapolation | established | another limit |
| Energy added by tides, energy absorbed, for any velocity | leading order in G | published (2204.06556, 2411.03382) | v = 0.3, 0.6, 0.9, b = 100M to 800M, extrapolated: within 2.4e-3, 4.3e-4, 1.0e-3; the axial part changes sign as published | extrapolation; one sign of the published table corrected (section 7) | confirmed | as above |
| Surfaces at the horizon return at most the energy that the hole absorbs (9) | constant reflectivity, echoes do not overlap | published | exact surfaces +1/2 and -1/2 at x = -20: their mean square equals the formula at all eight orbits within 2 per cent | overlap of echoes | established | a passive surface whose separate echoes carry more |
| A narrow vibration returns (4 pi gamma/T^2) dE_H/d omega (14) | object without losses | derived | gravastar 0.4273: 6.21, 8.20, 7.37, 6.11, 2.01 times the absorbed energy, whole R: 6.32, 8.24, 7.39, 6.11, 2.01 | other parts of R | established | a narrow vibration that returns another energy |
| Oscillator form of the gravastar shell and its stability range (10)-(13) | Sigma = 0, one v^2 | proof, with P > q > 0 checked numerically | published matching conditions solved directly, 96 cases: 9e-11; growing modes counted in 216 cases; growth in the time domain at the predicted rate, three cases | none known | established for this model | a growing mode inside the range |

**Independent of this code.** Fluxes of a bound orbit agree with published 12-digit values within 1.3e-11 at infinity and, at the horizon, 3.1e-12 (l = 2) and 1.1e-8 (l = 3). The waves agree with a
30-digit solver within 7.6e-16, energy is conserved to 1.2e-14. The static response of a gravastar with a stiff shell approaches the published formula near the horizon for both kinds of waves
(`love`).

**Seen and withheld.** Development: one orbit, two objects per kind of wave, 80 numbers: 72 agree, 7 inconclusive, 1 disagrees by 1.3e-11 (rounding). Withheld: three orbits, six objects, 360 numbers,
committed before the evolutions. Numbers that vanish by symmetry are not counted. Nothing was fitted. Every deviation, including a wrong sentence in the frozen protocol, is in
[PROTOCOL.md](PROTOCOL.md), section 6. The table of section 3 is not a prediction test; it was computed with the code that passed these tests. The law of section 4 was found afterwards and tested with
a second set of committed predictions.

![All predicted numbers and the complete transforms](figures/evidence.png)

*Left: difference between measured and predicted number against its uncertainty, both in units of the precision target. Points below the dashed diagonal agree within three uncertainties; right of the
vertical line the uncertainty is too large for a verdict. Right: the complete transform of R from the evolution minus b Psi_H from the frequency domain, relative to its largest value.*

## 3. How large the change is

R/Psi in per cent, energy norm, l = 2. The last two lines hold for surfaces arbitrarily close to the horizon (9).

| Periastron, velocity at infinity | 4.02, 0 | 4.2, 0 | 5, 0 | 6, 0 | 8, 0 | 12, 0 | 5, 0.3 | 3.6, 0.6 |
|---|---|---|---|---|---|---|---|---|
| energy radiated around the hole / (m^2/M) | 0.786 | 0.350 | 0.104 | 0.0427 | 0.0128 | 0.00274 | 0.100 | 0.828 |
| energy absorbed by the hole, share of it | 6.0 % | 4.5 % | 1.7 % | 0.57 % | 0.098 % | 0.010 % | 2.6 % | 18 % |
| gravastar 0.30 | 2.2 | 2.1 | 1.4 | 0.61 | 0.11 | 0.0092 | 3.1 | 14 |
| gravastar 0.40 | 8.3 | 22 | 13 | 5.0 | 0.56 | 0.0049 | 23 | 69 |
| gravastar 0.4273 | 61 | 61 | 35 | 19 | 4.4 | 0.12 | 34 | 35 |
| reflecting sphere 2.5M | 4.8 | 4.3 | 2.5 | 1.1 | 0.22 | 0.018 | 4.6 | 18 |
| surface +1/2 | 1.7 | 1.4 | 0.97 | 0.40 | 0.053 | 0.0013 | 2.4 | 11 |
| surface -1/2 | 1.1 | 1.7 | 1.1 | 0.44 | 0.053 | 0.0015 | 2.4 | 10 |
| perfect mirror at the horizon, first echo | 2.5 | 2.7 | 1.8 | 0.75 | 0.093 | 0.0024 | 4.4 | 20 |
| perfect mirror at the horizon, all echoes | 24 | 21 | 13 | 7.5 | 3.1 | 1.0 | 16 | 42 |

- Without the weight omega^2 (strain instead of energy) the values are 1 to 6 times smaller and pass 1 per cent between 4.1M and 8.4M.
- For l = 3 (periastron 4.2M and 6M) all six are smaller relative to Psi than for l = 2, by factors 2 to 14.
- Axial waves have at most 1.1 per cent of the energy, but a relative change of their own that differs from the polar one: for the gravastar 0.30 at 5M 6.1 against 1.3 per cent.
- The energy radiated changes by up to +29 per cent (gravastar 0.4273 at 4.2M). For distant orbits the sign of this change is that of B.
- The perfect mirror returns exactly the energy that the hole would have absorbed. That is the largest value for any passive surface at the horizon, but the echo train that carries it is longer the
  closer the surface is.

![Waves of the hole and of six objects](figures/waveforms.png)

*Parabolic orbit with periastron 4.2M, l = m = 2. Top: the wave of the hole. Below: R in per cent of its peak.*

![Size of the change for six objects and for spheres](figures/size.png)

*R/Psi on parabolic orbits. Left: the six objects of section 1. Right: spheres with Psi = 0 at r_B, polar waves; by section 4 these curves hold for every object with this r_B that neither absorbs nor
yields.*

## 4. One number decides: the equivalent sphere

**The law.** Outside an object without absorption the static field is Y = U + B D. For B < 0 it has exactly one zero, at a radius r_B inside the object. A reflecting sphere there, with Psi = 0 at r_B,
has the same static response and changes the wave of an encounter in nearly the same way:

    R_object = R_sphere (1 + delta omega^2 + ...) ,     delta = (N - I)/(5 B) .                          (18)

N is the norm of the static field inside the object (for a shell with its inertia), I that of the continued field between sphere and edge. Both follow from static solutions. Relative difference of
object and sphere in per cent, parabolic orbits, energy norm:

| Object | waves | B | r_B | edge | N/I | delta | 4.2 | 5 | 8 | 12 | 24 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| gravastar 0.30, v^2 = 1.5 | polar | -55.4 | 2.60M | 3.33M | 1.04 | -0.12 | 0.62 | 0.66 | 0.46 | 0.20 | 0.029 |
| gravastar 0.40, v^2 = 2 | polar | -10.7 | 2.17M | 2.50M | 1.05 | -0.13 | 0.95 | 1.3 | 0.81 | 0.25 | 0.032 |
| gravastar 0.4273, v^2 = 3 | polar | -7.8 | 2.12M | 2.34M | 1.03 | -0.05 | 0.44 | 0.64 | 0.39 | 0.11 | 0.014 |
| gravastar 0.30 | axial | -51.9 | 2.70M | 3.33M | 1.14 | -0.23 | 0.67 | 0.88 | 0.71 | 0.32 | 0.049 |
| uniform star 0.30 | axial | -26.0 | 2.46M | 3.33M | 1.13 | -0.89 | 2.7 | 3.7 | 3.0 | 1.3 | 0.19 |
| gravastar 0.30, v^2 = 0.9 | polar | -13.7 | 2.22M | 3.33M | 1.06 | -1.88 | 16 | 22 | 13 | 3.8 | 0.47 |
| gravastar 0.30, v^2 = 0.75 | polar, B > 0 | +10.8 | 2.30M | 3.33M | 0.96 | -2.71 | 13 | 14 | 13 | 5.2 | 0.68 |
| gravastar 0.30, v^2 = 0.5 | polar, B > 0 | +104.6 | 2.89M | 3.33M | 2.79 | +13.44 | 100 | 100 | 96 | 44 | 3.4 |
| gravastar 0.49, v^2 = 20 | polar | -2.1 | 2.01M | 2.04M | 1.05 | -0.07 | 19 | 21 | 20 | 5.4 | 0.019 |

**What this means.** Three gravastars with edges at 3.70M, 3.45M and 3.23M, whose shells are chosen such that B = -60 for all of them, give the same R as their common sphere within 3.3, 0.9 and 0.9
per cent (figure, left). Apart from r_B the wave of such an encounter says nothing about the object, up to a few per cent of R, which itself is a few per cent of the wave. The static response is thus
not only a limit for slow orbits. It decides the wave of a body that passes at two thirds of the speed of light, but as the position of a mirror and not as an amplitude. A larger object can have the
same B only if it is softer, and then the agreement gets worse: for B = -30 and edges at 2.86M, 3.33M and 4.0M delta is -0.10, -0.73 and -2.9, and the difference from the common sphere 0.5, 5 and 25
per cent.

**Size.** On parabolic orbits R/Psi of the polar waves passes 1 per cent at periastron 5.1M, 5.5M, 6.1M, 7.3M and 8.4M for r_B = 2.1M, 2.25M, 2.5M, 3M and 3.5M (figure of section 3, right).

**An amplitude it is not.** The low-frequency form of R, with static response and absorption as coefficients, fails at these frequencies, and its error depends on the radius at which it is joined to
the outgoing wave: 0.30 to 1.4 of R for the sphere r = 2.5M at periastron 5M. Even at 12M it is 4 to 41 per cent.

**Why it works.** For object and sphere alone the second-order terms are large, 6 to 84 per cent at 5M to 6M for the objects to which the law applies. But N and I belong to fields that both start from
zero and arrive at the edge with the same value and slope. For axial waves and a potential that does not increase outwards each of them lies between 1/3 and 1/2 of the same quantity (19), and in all
36 cases with B < 0 N exceeds I by only 3 to 23 per cent. This is the argument of effective-range theory for the scattering of slow particles; the static response takes the place of the scattering
length.

**Test with committed predictions.** The estimate |delta| Omega_2, with Omega_2 the root mean square of omega^2 in R_sphere, was turned into intervals for the difference between object and sphere and
committed before the waves of the objects were computed:

| | cases | hold | difference over estimate |
|---|---|---|---|
| periastron below 10M: at most twice the estimate | 28 | 26 | 0.59 to 2.7 |
| from 10M on: 0.75 to 1.25 times the estimate | 39 | 39 | 0.76 to 1.05 |
| declared outside the range of the law beforehand | 17 | | |

These are 13 new objects, three of them also for l = 3, on six orbits, among them hyperbolic ones up to v = 0.5. The two failures are the gravastars 0.45 (polar) and 0.44 (axial) on the fastest orbit,
with 3.0 and 3.7 per cent instead of at most 2.3 and 3.4. As a general rule the first line of the table is thereby refuted. The spheres of both objects lie near the horizon (2.08M, 2.11M), and waves
caught between sphere and barrier are stronger than the estimate assumes ([PROTOCOL.md](PROTOCOL.md), section 7). Among all 150 cases with B < 0 of the kind for which a prediction is made, scan and
test together, the largest difference is 4.3 per cent. At the frequency where a circular inspiral ends (M omega = 0.136, l = m = 2) b of object and sphere differ by 0.3 per cent or less for the three
gravastars with stiff shells at the top of the table.

**Seen in time.** The evolutions of section 2 know nothing of b. They were repeated with two objects of the table (gravastar 0.30 with v^2 = 1.5, polar, and 0.30, axial), with the two objects that
failed, and with the spheres of all four, on the orbits (4.2, 0) and (5, 0.5). Object and sphere differ at null infinity by the same amount as in the frequency domain, at every frequency from M omega
= 0.3 to 0.7 within 0.1 per cent of the difference; the complete transforms agree within 6e-7. The two failures are therefore properties of the waves and not of the code. The difference between object
and sphere grows with the frequency: at most 3 per cent of R up to M omega = 0.4, 8 to 15 per cent at 0.6.

![Three objects with one static response, and the test of the law](figures/sphere.png)

*Left: R for l = m = 2. Right: difference between object and sphere against the estimate from static norms. Dashed: equality, and the largest estimate for which a prediction was made.*

**Where it fails.**

- **B > 0.** The object yields to the tide more than the field of the hole does. The equivalent wall is a soft one (dPsi/dx = 0), its field does not start from zero, and N/I reaches 17. The internal
  vibration then decides close encounters, and the difference can be as large as R itself. For distant orbits, from about 20M on, (18) holds here too. Ordinary fluid stars belong to this class for
  polar waves, because their Love numbers are positive.
- **A vibration in the band**, also with B < 0: gravastar 0.30 with v^2 = 0.9, 12 to 22 per cent for periastra up to 8M.
- **A sphere within about 0.05M of the horizon.** The waves are caught between sphere and barrier, and small differences are amplified: 18 to 38 per cent for compactness 0.49 and periastra up to 8M.
- **High frequencies.** From M omega = 0.4 to 0.6 on, where the reduced wavelength falls below the size of the object. For the four objects that were also evolved at most 1.5 per cent of the energy of
  R lies above M omega = 0.4 on the parabolic orbit with periastron 4.2M, but 11 to 60 per cent on the orbit (5, 0.5).
- **Absorption.** The surfaces at the horizon have B = 0.0004; what one sees there are echoes.

**A second static number.** If the wall at r_B carries a load, so that the sphere has the norm N of the object as well (20), the error grows as omega^4 instead of omega^2. This was computed afterwards
for all cases of scan and test, without a prediction ("difference with two numbers" in the stored files):

| Difference from the object in per cent of R | cases | with B | with B and N |
|---|---|---|---|
| B < 0, of the kind for which a prediction is made: median, largest | 150 | 0.65, 4.3 | 0.016, 0.55 |
| of these the two failed predictions | 2 | 3.0, 3.7 | 0.19, 0.16 |
| gravastar 0.30, v^2 = 0.9 (vibration in the band), up to 8M | 4 | 12 to 22 | 4.0 to 8.4 |
| compactness 0.49 (sphere within 0.01M of the horizon), up to 8M | 8 | 18 to 38 | 0.62 to 0.85 |
| B > 0, periastron below 10M | 24 | 12 to 118 | 16 to 143 |
| B > 0, periastron from 20M on | 9 | 0.6 to 6.8 | at most 0.17 |

So two static numbers give the wave of a stiff object within 0.8 per cent of R, in all cases computed; the largest value, 0.75, belongs to the gravastar with its edge at 3.70M in the figure, which is
not part of scan or test. For a soft one on a close orbit they do not, because an expansion about zero frequency does not reach beyond the first vibration.

**For distant orbits** (18) reduces to R/Psi = 7.52 |k| (r_o/r_p)^5 with k = B/(12 r_o^5). For the sphere r = 2.5M the exact value exceeds this by factors of 1.8, 2.8, 3.4, 3.1 and 2.2 at 12M, 8M, 6M,
5M, 4.2M.

## 5. What the rest consists of

- **Vibration of the shell** (gravastars 0.40, 0.4273). A resonance takes the band 4 pi gamma/T^2 from the passing wave (14). For the gravastar 0.4273 R carries up to 8.3 times the energy that the
  hole would absorb.
- **Missing absorption** (surfaces at the horizon). What remains is a train of echoes. No form with a constant alpha describes it, because the time between echoes is longer than the encounter.
- **The edge is not where the mirror is.** If the interior is replaced by its static logarithmic derivative at the true edge, the error of R is 1.3 to 6.9 per cent for axial waves on parabolic orbits
  and 47 per cent or more for polar ones. The equivalent sphere, which has the inertia of the field built in, is better by a factor of 6 to 9 for the axial waves.

**Can the orbit hide it?** Fraction of R that remains after the best small change of amplitude, mass, clock, azimuth, periastron and energy: gravastar 0.30 0.43 to 0.87, gravastar 0.40 0.65 to 1.00,
gravastar 0.4273 0.90 to 1.00, sphere 0.30 to 0.72, surfaces 0.57 to 1.00. Full fits with the exact waves in four cases give the same within 0.04: 0.46, 0.95, 0.94, 0.93 against 0.44, 0.95, 0.93,
0.97. Without the weight omega^2 at least 0.53 of R remain wherever R/Psi exceeds 1 per cent.

## 6. The polar waves of a gravastar

The published matching conditions of the shell are those of a single oscillator (10). For l = 2 it has no growing mode exactly in these ranges of v^2 (l = 3 is less restrictive):

| compactness | 0.10 | 0.20 | 0.30 | 0.40 | 0.4273 | 0.455 | 0.48 | 0.499 |
|---|---|---|---|---|---|---|---|---|
| v^2 from | 0.036 | 0.092 | 0.192 | 0.460 | 0.647 | 1.05 | 2.30 | 42.3 |
| v^2 to | 1.31 | 1.83 | 2.88 | 6.00 | 8.35 | 13.6 | 31.0 | 625 |

- A gravastar with v^2 <= 1 is stable for l = 2 only below compactness 0.4528. The one of compactness 0.455 used in earlier stages has a growing polar mode for v^2 < 1.049; its axial waves are not
  affected.
- The "vanishing point" of weakly damped modes published in 2009 is the lower edge, within 0.0002 to 0.005 in compactness. Above it the mode has not disappeared: it grows without oscillating.
- The line published as the extrapolated onset of an instability at low compactness is not one. The damping rate touches zero there and is positive on both sides (rates 0.0034, 0.00019, 0, 0.00018,
  0.0027 at distances -0.02, -0.005, 0, 0.005, 0.02 in compactness, v^2 = 1.3149). On this line, which agrees with nine points of the published one within 0.0033, the shell vibrates without radiating.
  The real instability at low compactness begins at larger v^2.
- A stiff shell, d(density) = 0, always has a growing mode (rate 1.16/M at compactness 0.40). This is the assumption behind the published polar Love numbers of gravastars.
- The polar static response is positive near the lower edge and negative in the larger part of the stable range. The reflecting sphere and all axial responses of gravastars are negative too. A
  negative static response is thus no sign of instability here.

![Stability of the thin-shell gravastar](figures/shell.png)

*Compactness against v^2. White: no growing mode with l = 2. Symbols: the two lines of Pani et al. (2009), read from the curves of their Fig. 7.*

**Limit.** For a shell with surface density Sigma > 0 short bending waves grow at a rate proportional to (P/Sigma)^(1/2) (Yang et al. 2023), and a shell of perfect fluid around flat space has one
growing mode for every l (Pitre et al. 2026). The model with Sigma = 0 is the singular limit without these waves. The polar gravastars of section 3 are therefore examples of an inner boundary with its
own vibration, not candidates for real objects. The results for the sphere and for surfaces at the horizon do not depend on this.

## 7. Differences from published numbers

| Quantity | Published | Difference | Status |
|---|---|---|---|
| energy of parabolic orbits, p = 10 to 50 | Martel 2004, Table III | at infinity 2.9 to 5.9 per cent above this work, at the horizon -8.1 to +5.8 per cent | the table states 1 to 2 (horizon 5) per cent; the values here approach the post-Newtonian expansion |
| the same | Warburton 2025, Table I | within 0.2 per cent for p = 10 to 30; 0.43 and 0.28 per cent below at p = 40 and 50 | not explained at p = 40 and 50 |
| hyperbolic orbits, E = 1.005 | the same table | 0.02 per cent for L = 6.0397 | the p and e printed beside this entry belong to L = 4.7397 |
| the same | Faggioli et al. 2024, Table I | 0.6, 5.6 and 10.9 per cent below this work at periastron 14.7M, 8.1M and 5.6M | not explained; no cut in l gives these numbers |
| axial waves of a body scattered by a uniform star | Tominaga et al. 1999 | ratios star/hole within 0.06 per cent, the energy itself larger by 1.5696 | the factor looks like pi/2 in the normalisation |
| tidal energy loss, magnetic part | arXiv:2204.06556, Table I | the sign of 28288 gamma^4 has to be plus | follows from the expansion in the same paper, and from the comparison here |

## 8. Known, repeated, new

Details: [LITERATURE.md](LITERATURE.md).

- **Known:** the form R = b Psi_H; the energy of echoes (9); tidal corrections to the radiation of distant encounters and the absorption of the hole, for any velocity; axial waves of bodies scattered
  by stars; limits of the response of passive objects, among them that of a perfectly reflecting sphere; echoes after a close passage; strong excitation of the oscillations of neutron stars in close
  encounters, up to tens of per cent of the energy lost.
- **Repeated here with independent codes:** the published fluxes and limits of section 2.
- **Not found in the literature searched:** the equivalent sphere of section 4 with the estimate of its error, and any statement that the static response alone fixes the wave of a close encounter; the
  size of R for close encounters of a test body with these objects; how much of R survives a change of orbit; time moments at null infinity for a moving source, with polar waves and the separation of
  absorption and static response by phase; the vanishing net kick for |m| = l; the coefficient 7.52; the oscillator form of the gravastar shell with its exact stability range, and the vibration
  without radiation. This is not a claim of priority.

## 9. Not answered

- Non-rotating objects, a test body, linear order, l = 2 (partly 3). The law of section 4 was examined for gravastars, uniform stars and walls only. The body's orbit does not react to the changed
  radiation.
- Plunges. What a body does at or below the surface depends on the object, not on the wave equation. Orbits below capture were left out for this reason.
- Fluid stars and wormholes in polar waves, because their matter takes part.
- The boundary condition of the reflecting surfaces is imposed on the Zerilli-Moncrief function. Another choice of variable changes their polar waves.
- Detection. R/Psi is a property of the waves, not of a detector.

**Next step.** Objects with B > 0, to which real stars belong, are not described by static numbers in a close encounter. What decides there is a vibration. The shell of the gravastar is a single
oscillator (10), and near a narrow resonance its frequency and damping rate fix what it takes from the wave (14). So the next question is whether the static response and one vibration, frequency and
damping rate, together describe the wave of a close encounter. It can be tested on the gravastars at hand and then on the polar waves of a fluid star with k near 0.1 at 2 to 2.5 stellar radii. The
source, the hole and the comparison are ready; only the interior of the star is missing.
