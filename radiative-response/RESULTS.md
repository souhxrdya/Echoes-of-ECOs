# Results

Notation as in [DERIVATION.md](DERIVATION.md): R is the field of an object minus the field of a black hole of the same mass for the same initial data, u is retarded time, M = 1 in numbers.
B is the static response of the object (Love number k = B/12), A its absorption (64 for the hole, 0 for lossless objects), alpha = (64 - A)/5. J_Pi and J_g are integrals of the
initial data with the decaying static solution D, q0 = B J_Pi, q1 = alpha J_Pi + B J_g.

## In short

1. **The static response does reach null infinity, but not as an area.** The extra radiation has zero area and zero first moment. Its second moment is (2/15) B J_Pi. At finite radius the area itself gives B; that
   statement does not carry over to infinity, and at a finite extraction radius of 100M the second moment is still 14 to 41 per cent too large.
2. **Absorption is in the third moment, behind a logarithm that is the same for all objects.** The logarithm is known in advance, including its constant, so it can be removed without knowing the object. The missing horizon is
   then read as alpha = 12.8.
3. **The late tail -6M m_2 u^-4 contains nothing new.** Its ratio to the second moment is fixed by the mass alone.
4. **B and A can be recovered from waveforms if the source is known, and only ratios can be if it is not.** Agreement of both moments with the hole does not prove a horizon: a
   reflecting boundary with both numbers of the hole exists.
5. **The imprint is very small.** The frequencies that carry it (M omega < 0.05) hold between 1e-14 and 1.2e-6 of the power of R. These are statements about computed waveforms, not about detection.

## 1. The law for l = 2

    int R du = int u R du = 0 ,        int u^2 R du = (2/15) q0 ,        R -> -(4/5) M q0 u^-4 ,
    int^U u^3 R du = -(2/5) {q1 + 2M q0 [ln(U/4M) - 1/6]} + O(ln U/U) .

It holds for every object that is linear, causal and without growing or static free modes, whose response is once differentiable at zero frequency. General l and the assumptions: DERIVATION.md, sections 1 and 5.

## 2. Evidence

"Withheld" means: predicted from static solutions, committed, then evolved. Counts are predictions confirmed within the precision target, by any of the runs, over all predictions; the others stayed inconclusive.
No prediction disagrees in the reading fixed in advance.

| Claim | Assumptions | Analytic | Independent numerical evidence | Leading uncertainty | Status | What would refute it |
|---|---|---|---|---|---|---|
| Finite radius: int R dt = (D/5) q0, -int t R dt = (D/5) q1 | H1-H4 | proof | l = 2: 122 of 128 withheld numbers, best cases to 1e-10; l = 3: 28 of 40 | the time integral of a linear scheme is its own static solution, so the evolution has to be tested separately (it is) | established | a converged difference for an object that satisfies H1-H4 |
| alpha = (64 - A)/5, A = 0 for the wormhole | H2 | proof (conserved u^2 d lambda/ds) | agrees with the older solver for 15 objects; energy balance; dissipation number of the literature | none known | established | a lossless object with A not 0 |
| Zeroth and first moment at null infinity vanish | H1-H4 | proof | all 136 withheld values within 3 of their uncertainties | rounding, for long ringing | established | a converged value |
| Second moment = (2/15) q0 | H1-H4 | proof; low-frequency factor also published | l = 2: 38 of 39 (15 of them only in the second reading), gravastar within 5e-5, wormhole within 2e-4; l = 3: 4 of 10 | ringing at the end of the record | established for l = 2; l = 3 tested for walls only | as above |
| Third moment = -(2/5) q1 after the logarithm | as above, M and clock known | derived to the order needed; constants checked with 40 digits | l = 2: 34 of 39 (16 only in the second reading), gravastar within 1e-3, wormhole within 7e-3; l = 3: 4 of 10 | as above, weighted by u^3 | established for l = 2 | a different constant or a non-universal logarithm |
| Tail: two orders | same | derived | field over prediction for u > 300, as far as the uncertainty stays below 2 per cent: 0.995 to 1.000 up to u = 2000 (wall - hole), 0.991 to 1.008 up to 1350 (two walls), 0.93 to 0.98 up to 1100 for data at rest, where the deviation falls like ln u/u, the order neglected | rounding at late times | confirmed; leading order known for scalar waves | another power or sign |
| Two walls with equal B: only absorption remains | same static solution | proof | 24 of 24, q1 within 6e-4 | none seen | established | a logarithm or a second moment |
| One waveform, g = 0: q1 = -(A/5) J_Pi | known data | proof | hole: -0.548764 +- 1.7e-4, predicted -0.548772; lossless star: 0.00002 +- 0.00018 | only the second reading is precise enough | confirmed in the reading added later | a third moment without absorption |
| Surface near the horizon: B -> 0, alpha -> (64/5) 2R/(1+R) | R independent of frequency, not -1 | derived | 16 of 16 at finite radius; q1 for R = 1/2 within 7e-3, for R = -1/2 within 3e-2 (one of two inconclusive) | slow response of the cavity | confirmed for x = -20 | alpha that vanishes with the distance to the horizon |
| As omega -> 0 an object absorbs A/64 of the energy that the hole absorbs from the same source; near the horizon this is (1 - R)/(1 + R), not 1 - R^2 | H2; slow source outside | proof | separate solution at real frequency for six surfaces: equal to A/64 within 1e-4 at M omega = 1e-4 (0.3337 and 3.003 for R = 1/2 and -1/2) | none known | established for axial waves | a surface with another ratio |
| Unknown data: B_1/B_2 and alpha_1/B_1 - alpha_2/B_2 | same pulse for two objects and a hole | proof | 36 of 36 inside their uncertainties; ratio of the spectra equals kappa_1/kappa_2 to 5.1e-6 at 40 frequencies, three pulses | accuracy of q1 | established | a ratio that depends on the pulse |

The uncertainty of a measured number is the sum of its changes under finer elements, shorter time steps, other slices and shorter records. It never uses the prediction (PROTOCOL.md, section 4).

**Seen and withheld.** Development: four objects, four pulses, 95 of 96 numbers agree and one is inconclusive. Withheld: 266 numbers; 166 agree by the procedure fixed in advance, 33 more after the time steps were
shortened, 31 only by a second reading that was added after the first results, 36 never reach the target. One number of the second reading disagrees, and five do in development; the cause is a polynomial that is too crude
at x = 34, shown with exact transforms. The full record, with every change of method, is in PROTOCOL.md, section 6. [evidence.png](figures/evidence.png) shows all 684 comparisons: every prediction was read in two ways and four objects were evolved twice.

**The earlier finite-radius results** (`audit.json`). Three cases of `boundary-tests` were evolved again with this code and with uncertainties that do not use the static solution:

| Object | B | static | alpha | static |
|---|---|---|---|---|
| gravastar 0.455 | -4.7389 +- 0.0041 | -4.7390 | 12.79 +- 0.17 | 12.80 |
| wall x = -13, zeta = 0.6 | 0.0107 +- 0.0031 | 0.0107 | -8.99 +- 0.08 | -9.00 |
| wormhole 2.013 (second reading, 3500M) | -0.9783 +- 0.0015 | -0.9793 | 12.76 +- 0.14 | 12.80 |

They agree. This confirms the earlier numbers independently to 0.1 to 0.2 per cent in B for the gravastar and the wormhole, to 0.003 for the small B of the wall, and to about 1 per cent in alpha. It does not confirm the much smaller errors quoted
there (1e-7 to 6e-4), because the numerical floor in them was set by comparison with the static solution of the same grid.

![Second and third moment of a withheld gravastar while the record grows](figures/moments.png)

*Withheld gravastar 0.4273, ingoing pulse, record up to retarded time U in units of M. Left and centre: the raw second moment is 1.5 per cent too large at U = 376M and 0.6 per cent at 1000M, as 6M/U. With the missing tail, which
does not depend on the object, the error stays below 1.8e-5 from 376M to 782M. Right: the raw third moment grows with ln U; logarithm and tail accounted for, it is within 8e-4 of the static prediction in the same range.*

![Two walls with the same static response and different absorption](figures/equal_response.png)

*Two walls at r = 4M with B = 641 and absorption 140 and 558 times that of the hole. Left: their radiation minus that of the hole. Right: both third moments grow with the same logarithm; their difference has none and gives
q1 = 16.680 at U = 1000M, predicted 16.684. Its second moment is 1e-4 of that of either wall at 1000M and falls to zero.*

More figures:

- [P(s) and its logarithm](figures/logarithm.png): transform of the gravastar's field for 1e-8 <= s <= 0.1. It tends to B = -7.586; (P - B)/s grows with ln s, and with 2B ln s added it tends to the static prediction C = -37.64.
- [Late tails](figures/tails.png): measured fields and the two predicted orders, nothing fitted; for the hole alone the term with the absorption lies 28 to 190 times below the measured field for 300M < u < 2000M.
- [Ratio of two spectra for three pulses](figures/transfer.png): equal to kappa_1/kappa_2 within 5.1e-6 at 40 frequencies 0.02 <= M omega <= 0.8.

## 3. When can the imprint be recovered?

| Known | Recoverable | Lost |
|---|---|---|
| object and hole with the same known data; mass, clock | B from the second moment, alpha from the third; with the whole record the response at every frequency | |
| one waveform, known data | B: the hole's own part int U Pi dx is a number, no simulation needed. A: from the third moment, directly if g = 0 | |
| two surfaces at the same place with equal B, known data | difference of their absorption, without hole, logarithm or clock | B |
| two objects and a hole, same unknown data | B_1/B_2, alpha_1/B_1 - alpha_2/B_2, and kappa_1/kappa_2 at every frequency | B, alpha separately |
| one object and a hole, same unknown data | q0 and q1; whether q0 vanishes | B and alpha cannot be separated from the source |
| one waveform, unknown data | the mass, from tail over second moment | everything about the object |

**Clean absorption, without logarithm**, needs q0 = 0. That happens for the difference of two surfaces with equal B, for one waveform with g = 0 and int (U + BD) Pi = 0, and nearly for a partly reflecting surface close to the horizon. In all other
cases the logarithm has to be removed, which the known constant allows. The first of the three compares two simulations with the same source; one observation of one object does not provide it.

Conditions, with the sizes found here:

- **Length.** The raw second moment is wrong by 6M/U: 1 per cent needs 600M. With the missing tail added from the same record (no object enters) the error is below 2e-5 for records of 400M to 800M. Longer records get worse in this code,
  because rounding errors of 1e-15 in the field are weighted with u^2.
- **Distance.** At extraction radius r_o the second moment is too large by the fraction [6M ln(r_o/2M) - M + 3 q1/q0]/r_o: 14 to 41 per cent at 100M, 3 to 5 per cent at 1000M. Records evolved at 30M, 100M and 300M confirm it
  (`extraction.json`). Null infinity, or this formula, is needed.
- **Trapped waves.** They need not decay. The transform at small s needs a record longer than several echo times: for the wormhole at 2.013, whose slowest mode lives 2e4 M, a record of 3500M gives B within 1.1e-3 and alpha within 3e-3, while the moments themselves are useless.
- **Slow interiors.** A record of length U sees the response at omega ~ 1/U. A wall that relaxes in 1e4 M shows B = -540 on short records and +641 on long ones.
- **Source.** The time integral of the tidal field must not vanish. An encounter has one; a bound orbit has none beyond its secular part, and there B shows in the orbital phase instead.
- **Reference.** For the pulses used here an error of 4e-6 to 1.3e-4 in the amplitude, or of 5e-5 to 3e-3 in the mass, of the hole's waveform imitates the whole effect of the gravastar.

## 4. How small it is

For a source concentrated at radius r_s the object changes the second moment by the fraction B D(r_s)/r_s^3, which falls as r_s^-5, the usual suppression of a static tide:

| r_s | 2.5 | 3 | 4 | 6 | 10 | 15 |
|---|---|---|---|---|---|---|
| gravastar 0.4273 (B = -7.59) | 26 % | 7.3 % | 1.3 % | 0.14 % | 0.0091 % | 0.0011 % |
| wormhole 2.337 (B = -1.07) | 3.6 % | 1.0 % | 0.18 % | 0.019 % | 0.0013 % | 0.0002 % |

(`source_distance` in `checks.json`; all shares are negative.) In R itself the early signal and the ringdown cancel in the moments: |int u^2 R du| is 1.3e-8 to 1.4e-3 of int u^2 |R| du. The share of int R^2 du at M omega < 0.05 is
1.3e-14 to 1.2e-6, at M omega < 0.1 it is 2.4e-12 to 7.4e-5 (`budget.json`, four objects, three pulses). In white noise the band below 0.05 therefore reaches a signal-to-noise ratio of 1 only if all of R has one of about 1e3 to 1e7.
For 30 solar masses this band ends at 54 Hz: the frequency is not the problem, the amplitude is.

One thing helps. A linear calibration error, however it depends on frequency, changes the second moment of R only by its own relative size at zero frequency, because the lower moments vanish. For a complete waveform this is the reference error of
section 3. Noise and errors that are not linear in the signal are not suppressed.

## 5. What changed in the interpretation

- The time integral at finite radius is a statement about the near field. At infinity the same information sits two powers of u higher, because the far zone passes a quadrupole only as its second time derivative.
- B is a gain and alpha a delay: the object answers a tidal field E with B E + alpha dE/dt. Both numbers belong to the actual interior at omega -> 0, not to a chosen static matter model. For the thin-shell wormhole this gives
  k = 16/[5(25 + 12 ln xi)], with 25 where the published static calculation has 31. The published gravastar constant is reproduced, and there the two problems coincide.
- The logarithm is not an obstacle and not information. It is the same factor for all objects.
- The late tail of a complete waveform is not a test of absorption: for the pulse used here the term with the horizon would dominate only beyond 7e4 M.
- A surface very close to the horizon has nearly no static response, but its missing absorption does not become small. That is known for inspirals. The factor used there, 1 - |R|^2 times the absorption of the hole, does not hold at
  frequencies below the inverse travel time between surface and potential barrier: it is (1 - R)/(1 + R), and more than one for R < 0. For axial waves a membrane with half the viscosity of the hole's absorbs twice as much as the hole.
- The jump of the transform across its branch cut must be taken on the cut. At kappa = 1e-3 a contour displaced by an angle of 0.01 gives the wrong sign.

## 6. Known, repeated, new

Details and equation numbers: [LITERATURE.md](LITERATURE.md).

- **Known:** the low-frequency factor T and its constants; tails with their exponents; for scalar waves on black holes also the statement that an integral of the radiation fixes the tail; the static response as time integral of a retarded response;
  differences of two objects as reflectivity times a horizon waveform; the absorption of the hole; small Love number but missing absorption for surfaces near the horizon, and the oscillation of their absorption with frequency, from inspirals.
- **Repeated here with independent codes:** the low-frequency factor for l up to 4 and three spins; for axial waves with l = 2 (partly l = 3) the tails, the time integral at finite radius, the rank-one difference, the absorption of
  the hole and its oscillation for surfaces near the horizon.
- **Not found in the literature searched:** the signed relation of the second and third moment at null infinity to B and A of an arbitrary compact object; the correction for a finite record; the comparison of two surfaces with equal B; absorption from one waveform;
  the imprint of that absorption in the radiation of a single event, and its limit (1 - R)/(1 + R) at low frequency; the boundary with both numbers of a hole; the constant 25. This is not a claim of priority.

## 7. Not answered

- Axial waves on a non-rotating background only. The polar sector, spin and second-order effects are untouched.
- The data are pulses, not astrophysical sources. How large B D/U becomes for a body that really comes close is unknown.
- l = 3 at null infinity is confirmed for two walls at r = 4, not for objects behind the barrier.
- H2 is an assumption about the interior. Diffusive memory, lambda ~ s^(1/2), breaks the third moment but not the second (`slow_interiors`); reflectivities that depend on |omega| are outside.
- The shell of the wormhole is assumed to keep its angular momentum. Other matter gives other constants.

**Next step.** A detector study would come too early. The more decisive calculation is a small body on a close encounter or plunge, with and without horizon, in the same code with a source term: it replaces J_Pi by int int D S dt dx, decides whether the
fraction in section 4 can reach per cent level in a real event, and needs no new theory.
