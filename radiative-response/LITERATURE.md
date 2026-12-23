# Relation to published work

Equation numbers are those of the arXiv versions. The papers in the table were read at the places cited; section "Not read" lists what is known only through others. "Not found" refers to the papers
listed here and to the searches made for this comparison. It is not a claim of priority.

## Claim by claim

| Statement here | Closest published result | Identical | Different |
|---|---|---|---|
| The difference of two objects is kappa(s) v(x) v(y): rank one | Mark, Zimmerman, Du, Chen, arXiv:1706.06155, Eqs. (2.17), (2.25): waveform = hole + K(omega) x horizon waveform | the structure, for a reflecting surface near the horizon | here for any two interiors with a logarithmic derivative lambda(s); they do not discuss omega -> 0, static response or tails |
| Finite radius: int R dt = (D/5) B J_Pi | linear response, chi(0) = int G_R dtau; for tides Kehagias and Riotto, arXiv:2607.26686, Eqs. (6), (15) | the principle: a static susceptibility is the time integral of the retarded response | here for the field itself in the full Schwarzschild exterior, with the functional J_Pi of the data and the profile D; no induced multipole has to be defined |
| Slope: alpha = (A_hole - A)/5, A_hole = 64 M^6 | dissipation number of the hole, eta = (32/45) M^6 (Poisson 2004, quoted in 2607.26686); axial response at order omega: Combaluzier-Szteinsznaider et al., arXiv:2511.02372, Eq. (3.85) | the value: 64/5 = 18 x 32/45, where 3 converts Q/E to the ratio in h_tt and 6 = (l+1)(l+2)/(l(l-1)) converts h_tt to the master function | the conserved quantity u^2 dlambda/ds gives A for any inner boundary without matching, and zero for the wormhole |
| H = s^2 T(s)(q0 + q1 s)/15 with a universal T | Poisson and Sasaki, gr-qc/9412027, Eqs. (3.24)-(3.30); Blanchet, gr-qc/9501030, Eqs. (4.32)-(4.35); factorisation of near and far zone: Ivanov and Zhou, arXiv:2209.14324, Eq. (12); Saketh, Zhou, Ivanov, arXiv:2307.10391, Eq. (4.19); arXiv:2504.07862, Eq. (29) | T, its constant b_l and nu_2; the far zone carries no information on the object | there for scattering or binaries at a given frequency, here for a time record of the difference of two objects |
| Leading tail = -2(l+1) M m_l u^(-l-2) | Angelopoulos, Aretakis, Gajic, arXiv:1809.10037, Eq. (9) and Table I (l = 0); arXiv:2102.11888, Remark 11.3 (every l): the constant of the tail is c(l, M) times an integral of the field over null infinity | the statement, for scalar waves on Reissner-Nordstrom holes; at l = 0 also the coefficient, -2M m_0 u^-2 | here for the axial gravitational field, any central object, and with explicit coefficients |
| Logarithm in the next order, (3) | the same authors, arXiv:1712.09977, Theorem 1.1, Eq. (1.10), l = 0: -2I u^-2 + 8 M I u^-3 ln u | the coefficient: 8 at l = 0 | l >= 1, and the constant beside the logarithm |
| u^-5 instead of u^-4 for data with J_Pi = 0 | Price and Burko, gr-qc/0408077, Sec. II: data at rest decay as t^(-2l-4), because their transform carries a factor s | the exponent, by the same argument | the amplitude, B J_g; the case of two objects with the same B |
| Tails outside stars and other objects | Ching, Leung, Suen, Young, gr-qc/9507035, Eqs. (4.12)-(4.18); Pavlidou, Tassis, Baumgarte, Shapiro, gr-qc/0007019; precise asymptotics for holes: Hintz, arXiv:2004.01664, Theorem 1.1; Ma and Zhang, arXiv:2104.13809, Theorem 1.1 | exponents do not depend on the object | that the object enters the amplitude through B and alpha |
| Moments at null infinity | moments of the news and their charges: Grant and Nichols, arXiv:2109.03832; Siddhant, Grant, Nichols, arXiv:2403.13907, Eqs. (3.1), (3.22) | the observable | no response of an object; decay is assumed fast enough |
| m_2 = (2/15) B J_Pi and third moment -> alpha | not found. Tails are named as an obstacle to reading Love numbers from time-dependent fields in arXiv:2407.07156, Sec. V | | |
| Object-independent correction for a finite record | not found; it uses only the known T | | |
| Two walls with equal B; absorption from one waveform; a boundary with B = 0 and A = 64 | not found | | |
| Surface near the horizon: B -> 0, alpha -> (64/5) 2R/(1+R) | Chakraborty et al., arXiv:2310.06023, Secs. II-III: zero-frequency Love numbers vanish unless the reflectivity tends to 1 in their convention; Maselli et al., arXiv:1703.10612, text after Eq. (4): the phase of an inspiral shows a small Love number but no absorption | B -> 0, and that the absorption is what remains | the size of alpha, and that it is the leading imprint in the radiation of a single event |
| Such a surface absorbs (1-R)/(1+R) of what the hole absorbs as omega -> 0 | Datta et al., arXiv:1910.07841, Eq. (12), and the review arXiv:2604.08679, Eq. (7.48): 1 - \|R\|^2. Sago and Tanaka, arXiv:2106.07123, Eqs. (29)-(32): the corrections oscillate with the phase of the reflection and average to zero over a frequency range | the oscillation and its mean | the limit at low frequency. It disagrees with 1 - \|R\|^2, which in the review rests on \|R\|^2 + \|T\|^2 = 1 for amplitudes normalised to the hole's; for the Regge-Wheeler function continuity with the static solution requires R + T = 1 instead |
| Fluid membrane, axial waves: eta_hole/eta times the absorption of the hole | Maggio et al., arXiv:2006.14628, Eq. (11): the boundary condition; Eq. (16): \|R\|^2 at high frequency | the boundary condition | the limit at low frequency; polar waves were not calculated |

## Which static problem: the thin-shell wormhole

Cardoso et al., arXiv:1701.01116, Table I and Appendix D: k = 16/[5(31 + 12 ln xi)], from continuity of h_t and of dh_t/dr (their Eq. (D13)). The same appendix gives the conditions of the time-dependent problem, h_t and h_r continuous. The limit of
these at zero frequency is not (D13) but leads to 25 in place of 31 (DERIVATION.md, Eq. (8)). Chen, Tian and Zhang, arXiv:2611.07341, Eqs. (17)-(41), note that (D13) violates the second junction condition for the shell and
obtain 16 xi/15 for matter at rest; reproduced here. That the limit of the dynamical equation differs from the static problem is known for fluid stars: Pani et al., arXiv:1810.01094, show that it selects the irrotational
fluid. The normalisation k = B/12 was checked on the gravastar entry of Table I, 32/[5(43 - 12 ln 2 + 18 ln xi)], which has no such ambiguity because the shell drops out.

## Other papers consulted

- Creci, Hinderer, Steinhoff, arXiv:2108.03385: tidal response from the in- and outgoing waves at null infinity, scalar waves on a hole. This is the case of a prescribed incoming wave (DERIVATION.md, end of section 7), not of data on a slice.
- Rosato and De Amicis, arXiv:2612.15685: Green function of a Schwarzschild hole at small frequency, from a source at finite radius to null infinity, with powers of logarithms in the retarded time. The hole only; no difference of objects.
- Casals and Ottewill, arXiv:1205.6592: the branch cut of the Schwarzschild Green function for all frequencies.
- Chakraborty, De Luca, Gualtieri, Pani, arXiv:2507.22994: response of the hole to second order in the frequency. The ambiguity in splitting tidal field and response, discussed there, does not arise for the difference of two objects.
- Chakraborty and Pani, arXiv:2604.08679: review; conventions for conservative and dissipative numbers.
- Miao, Su, Khera, Yang, arXiv:2610.18475: retarded response of a fluid star to a polar tide, split into a direct part, modes and a tail, with waveforms at null infinity. The parts read contain no time moments and no relation of the tail to the static response.
- Maggio, van de Meent, Pani, arXiv:2106.07195: inspirals around a spinning reflecting object; resonances in the flux, Eq. (53).
- Da Re et al., arXiv:2610.30263: waveforms at null infinity from a second, characteristic evolution need consistent initial data, otherwise long transients remain. Here there is one evolution, on slices that contain the initial data and reach null infinity.
- Biswas, arXiv:2605.03025: strictly static axial Love numbers of two other wormhole models, not of the thin shell.

## Checked against published constants

| Quantity | Published | Here |
|---|---|---|
| l = 0 scalar: tail and logarithm over the zeroth moment | -2M, 8M^2 (theorem, 1712.09977) | the same from the general formulas |
| b_2 = 5/3 - gamma, nu_2 = -107/210 | 9412027, 9501030 | confirmed with 45 digits, also for other l and spin |
| dissipation number of the hole | 32/45 M^6 | 64/5 = 18 x 32/45 |
| gravastar, matter at rest on the wormhole | 43 - 12 ln 2, 16/15 | 34.68223, 1.066667 |

## Not read

Price (1972), Poisson (2004), Damour and Nagar (2009), Landry and Poisson (2015), Martel and Poisson (2005): used only as quoted by the papers above. Pani et al., arXiv:0909.0287: the gravastar model is taken from `response-library/`.
Of the papers in "Other papers consulted" the abstracts and the parts on the points named were read. For 1706.06155, 2109.03832, 2403.13907, 2511.02372 and 1712.09977 the parts cited were read in full, the
rest only in extracts. 1703.10612, 1910.07841, 2006.14628, 2106.07123, 2106.07195 and 2610.18475 were read in web versions (the last to Eq. (82), 1910.07841 to the middle of Sec. IV), so their equation numbers should be compared
with the journals. The definition of Phi_(l) in Remark 11.3 of 2102.11888 was read in a text version without Greek letters; the comparison with it is therefore about the structure, and exact only for l = 0. Journal versions were not compared.
