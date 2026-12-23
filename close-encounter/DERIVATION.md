# Derivation

G = c = 1, mass 1 for the central object, mass 1 for the small body (every field is linear in it), s = -i omega, x = r + 2 ln(r/2 - 1), f = 1 - 2/r. "[RR]" is `../radiative-response/DERIVATION.md`;
its notation is kept: static solutions U ~ r^(l+1), regular at the horizon, and D ~ r^-l with U'D - UD' = 2l + 1; the object selects U + B D and absorbs A (hole: A = 64 for l = 2); alpha = (64 - A)/5;
R = wave of the object minus wave of the hole. Equations are for l = 2 unless l is written.

## 1. The body as a source

All objects have the Schwarzschild exterior, so the body follows the same geodesic around object and hole. With periastron r_p at t = phi = 0 and velocity v at infinity, E^2 = 1/(1 - v^2) and L^2 =
r_p^2 [E^2/(1 - 2/r_p) - 1]. For every harmonic

    (d_t^2 - d_x^2 + V) Psi = S ,   S = [a delta(x - x_p) - b delta'(x - x_p)] e^(-i m phi) - d/dt [c delta(x - x_p) e^(-i m phi)] .          (1)

- Axial waves, l + m odd, function of Cunningham, Price and Moncrief: a = k f, b = k r, c = k r (dr/dt)/f with k = 32 pi L d_theta Y(pi/2)/[(l-1) l (l+1) (l+2) r^2].
- Polar waves, l + m even, function of Zerilli and Moncrief: c = 0; a and b follow from equations (5.8), (B1) and (B2) of Hopper and Evans (2010).

The energy radiated is (l+2)!/((l-2)! 64 pi) sum_m int |d_t Psi|^2 dt, at infinity and at the horizon.

## 2. What the object changes

out -> e^(i omega x) at infinity, inn -> e^(-i omega x) at the horizon, inn = a_in conj(out) + a_out out, W = inn' out - inn out' = -2 i omega a_in, and Z[X] = int dt e^(i omega t) int dx S X. For the
hole the wave at null infinity is Z[inn]/W, and the wave that enters the horizon is Psi_H = Z[out]/W. If the object has d ln Psi/dx = lambda(omega) at its edge,

    R(omega) = b(omega) Psi_H(omega) ,      b = -(inn' - lambda inn)/(out' - lambda out)  at the edge.                                    (2)

The orbit enters only through Psi_H, the object only through b. An object that emits no more than it receives has |b + a_out| <= |a_in|, with equality if it has no losses. b/W is the function kappa of
[RR], section 2. With c(s) = lim out/D for s -> 0,

    b = W [B + alpha s + O(s^2 ln s)]/(5 c^2) ,     Z[out]/c = J - s J1 + ... ,
    J = int (a D + b D') e^(-i m phi) dt ,          J1 = int [t (a D + b D') + c D] e^(-i m phi) dt ,                                       (3)

where a, b, c in J and J1 are those of (1). So R = (1/5c) [q0 + q1 s + ...] with q0 = B J and q1 = alpha J - B J1, and every statement of [RR] about R holds with J in place of J_Pi and -J1 in place of
J_g. Initial data are the special case S = Pi delta(t) + g delta'(t).

**Absorption and static response separate by phase.** The orbit is symmetric in time, so J is real and J1 imaginary, for both kinds of waves. Hence Re q1 = alpha J contains only the absorption and Im
q1 only the static response. For m = 0, J1 = 0.

## 3. Polar waves

Chandrasekhar's map turns axial solutions u into polar ones, with W0 = g + 6 (r - 2)/[r^2 ((l-1)(l+2) r + 6)] and g = (l-1) l (l+1) (l+2)/12 (g = 2 for l = 2):

    out_polar = (out' + W0 out)/(g - s) ,   inn_polar = (inn' + W0 inn)/(g + s) ,   U_polar = (U' + W0 U)/g ,   D_polar = (D' + W0 D)/g .

The amplitudes at infinity and at the horizon stay normalised. Therefore c_polar = c_axial g/(g - s), and the universal factor T ~ 1/c between near zone and null infinity changes to

    T_polar(s) = T_axial(s) (1 - s/g) .                                                                                                     (4)

**All formulas of [RR] for null infinity hold for polar waves with q1 - q0/g in place of q1**; for l = 2 the constant 1/6 in the third moment becomes 5/12. The integrals at a fixed place do not
contain T and stay as they are. The same fact is in Blanchet's constants for the tails of mass and current moments (1995, equations (C6), (C7)): they differ by 6/[(l-1) l (l+1) (l+2)] = 1/(2g) for
every l.

What is needed about the object is again lambda(s), now for polar waves. For a wall it is a choice, for the gravastar see section 8. Wormhole and star are not treated for polar waves, because there
the matter takes part.

## 4. Which moments exist, and the net tidal kick

Far away a D + b D' falls as r^-(l+1) for polar and r^-(l+2) for axial waves. For l = 2 this is t^-3 and t^-4 on a hyperbola, t^-2 and t^(-8/3) on a parabola. J always converges. J1 converges except
for polar waves on a parabola, where Z[out]/c = J - const |omega| + ... and R has no third moment. In the evolutions the body is switched off between r = 28 and 45; J and J1 are those of this source,
which is as good as any other for a linear equation.

The wave of the hole itself tends to constants before and after a hyperbolic encounter, fixed by the velocities alone, and falls only as t^(-2/3) on a parabola. It has no moments, so the fraction by
which the object changes the second moment, used for pulses in [RR], is not defined here. The size of R is given as R/Psi = [int omega^2 |R|^2 d omega / int omega^2 |Psi|^2 d omega]^(1/2), summed over
m: the root of the ratio of the energies (RESULTS.md, section 3; also without omega^2, for omega > 0.01).

**Net tidal kick.** In Newtonian order J is proportional to int r^-(l+1) e^(-i m phi) dt = (1/L) int r^(1-l) e^(-i m phi) d phi. On a parabola r = 2 r_p/(1 + cos phi), and

    int_-pi^pi (1 + cos phi)^(l-1) e^(-i m phi) d phi = 0   for |m| >= l .                                                                    (5)

A body on a parabolic orbit gives no net kick with |m| = l, for every l. For l = 2 only m = 0 is left: summed over the whole encounter, the tide pushes equally in all directions of the orbital plane,
although the wave is mostly m = 2. On a hyperbola with eccentricity e the two integrals of r^-3 are (2/3) e (1 - 1/e^2)^(3/2) for m = 2 and 2 phi_inf + 2 e sin phi_inf for m = 0. In the exact field
|J(m=2)/J(m=0)| stays below 1.4 per cent on parabolic orbits with 4.1 <= r_p <= 100 (largest at r_p = 11), and |J(m=3)/J(m=1)| for l = 3 below 0.7 per cent (`checks.py low`). The second moment of R
after such an encounter is therefore almost purely m = 0.

## 5. What another orbit can imitate

For six changes of the hole's wave - amplitude, mass, clock, azimuth, periastron, energy - the derivative of Psi is computed, and the part of R orthogonal to all six (real combinations, in the norm of
R/Psi) is quoted as "left". This is the result of a least-squares fit in linear order. For four cases the fit is repeated with the complete waves (`encounters.py refit`).

## 6. Distant orbits

For M -> 0 the definitions of the master functions turn U + B D into metric perturbations proportional to r^l + B [l (l-1)/((l+1)(l+2))] r^(-l-1) in h_tt and r^(l+1) - B [(l-1)/(l+2)] r^-l in
h_t(phi). For l = 2 the factors are 1/6 and -1/4. A body at r n with angular momentum L has the quadrupole r^2 n_<i n_j> and the current quadrupole r n_<i L_j>. The object answers with

    (B_polar/6) n_<i n_j>/r^3   and   -(B_axial/4) n_<i L_j>/r^4 .                                                                            (6)

With the quadrupole formula, on a parabola parametrised by r = 1 + T^2, e^(i phi) = (1 + iT)/(1 - iT), dt = 2^(1/2) (1 + T^2) dT in units of r_p, all integrals are rational multiples of 2^(1/2) pi,
and

    R/Psi -> 0.626627 |B_polar|/r_p^5   (polar) ,       6 R/Psi r_p^5/|B| = (59289975/4194304)^(1/2) ,
    R/Psi -> 3.256861 |B_axial|/r_p^5   (axial) ,       4 R/Psi r_p^5/|B| = (4982833505/29360128)^(1/2) .                                        (7)

Axial waves carry below one per cent of the energy at these distances. With the Love number k = B/(12 r_o^5) of an object of radius r_o the first line is

    R/Psi = 7.52 |k| (r_o/r_p)^5 .                                                                                                              (8)

In the same way the energy absorbed by the hole follows from (16/45) int (dE_ij/dt)^2 dt with E_ij = -3 n_<i n_j>/r^3.

**Closer in** the first term of (3) no longer has a definite size, because c depends on the radius where it is read. Section 11 describes what the static response decides there.

**Fast encounters.** In the effective description of an object as a point particle with couplings c_E^2 E_ab E^ab + c_B^2 B_ab B^ab the static responses are c_E^2 = B_polar/72 = k r_o^5/6 and c_B^2 =
B_axial/72 (size from (6), sign from the comparison). The energy that the object adds is then known in closed form for every velocity, to leading order in G: (15 pi/64) (c_E^2 E^E + c_B^2 E^B)/b^7, b
the impact parameter, with the two functions of the Lorentz factor in arXiv:2204.06556. So is the energy absorbed by a hole, (5 pi/16) (g^2 - 1)^(1/2) (21 g^4 - 14 g^2 + 1)/b^7 (arXiv:2411.03382,
equation (75)). `checks.py distant` and `scattering` compare the code with all of these.

In a time-symmetric encounter the absorptive part of R is 90 degrees out of phase with the wave of the hole. At first order the missing absorption therefore does not change the energy emitted.

## 7. A surface near the horizon

A surface at x_w -> -infinity with reflectivity r_s returns Psi_H as a series of echoes. T^2 = 1/|a_in|^2 is the transmission of the barrier and 1 - T^2 its reflection from inside. If the echoes do
not overlap, their energies add up to (Mark et al. 2017, equation (5.11))

    energy of R = int r_s^2 T^2/[1 - r_s^2 (1 - T^2)] dE_H ,                                                                                    (9)

dE_H being the energy that enters the hole in d omega. A perfect mirror returns exactly the energy that the hole would have absorbed; any other surface less. So R/Psi <= (E_H/E_inf)^(1/2) for all
passive surfaces whose echoes do not overlap.

## 8. The shell of a gravastar

The model of Pani et al. (2009): de Sitter space inside, Schwarzschild outside, a shell at r = a without surface density but with surface pressure, whose perturbations obey d(pressure) = v^2
d(density). Axial waves pass the shell without exciting it. Polar waves do excite it. With n = (l-1)(l+2)/2 their matching conditions (3.30)-(3.32) take the form

    K = Psi_x + A Psi  is the same on both sides ,      mu (d_t^2 + Omega^2) [Psi] = K ,      [Psi] = Psi_out - Psi_in ,                         (10)

    A_in = (n+1)/a ,   A_out = [n(n+1) a^2 + 3 n a + 6]/[a^2 (n a + 3)] ,   mu = a^2 (n a + 3)/[3 (a - 2)] ,
    Omega^2 = 2 (n+1) [(a - 2)(n a + 2) v^2 - 1]/(a^3 N) ,                  N = n a + 1 - 2 (a - 2) v^2 .                                        (11)

K is the perturbation of the area radius in Regge-Wheeler gauge. The shell is **one oscillator between two strings**; from outside it is

    lambda + A_out = 1/{1/(lambda_in + A_in) + 1/[mu (s^2 + Omega^2)]} .                                                                          (12)

This form was found by eliminating the metric functions and is confirmed by solving the published conditions directly for 96 combinations of a, v^2 and complex s (largest relative difference 9e-11).

**Stability, exactly.** From (10) the energy

    (1/2) int (Psi_t^2 + Psi_x^2 + V Psi^2) dx + (mu/2)([Psi]_t^2 + Omega^2 [Psi]^2) + (A_in/2) Psi_in^2 - (A_out/2) Psi_out^2

changes only by radiation. For a > 2 the terms with time derivatives are positive. So growing modes have real s, and there are as many as the static part has negative directions. For given Psi_in,
Psi_out the static part has the minimum (1/2)[P Psi_in^2 - q Psi_out^2 + mu Omega^2 (Psi_out - Psi_in)^2] with P = lambda_in(0) + A_in and q = D'/D + A_out. Since P > q > 0 (checked for l = 2, 3, 4, 6
at 50 values of the compactness), this is positive if and only if

    N > 0   and   mu Omega^2 > 1/(1/q - 1/P) ;     otherwise there is exactly one growing mode.                                                    (13)

For l = 2 this is an interval of v^2 for every compactness C = 1/a. At its upper edge, C = 2 (v^2 - 1)/(1 + 4 v^2), the spring changes sign through infinity. At its lower edge the static fields on
both sides just overcome the spring; D itself then fits the object and B diverges. Counting zeros in the right half-plane confirms (13) for l = 2 and 3 at 9 values of C and 12 of v^2 (216 cases). With
d(density) = 0 (v^2 -> infinity, Omega^2 = -(n+1)(n a + 2)/a^3), the choice made for the published Love numbers, the condition always fails.

**Vibration without radiation.** If Psi = 0 outside, then K = 0, omega = Omega and Psi_x + A_in Psi = 0 inside. This fixes one compactness for every v^2. It begins at compactness zero for v^2 = z^2/(6
+ z^2) = 0.7855, where tan z = z (z^2 + 3)/3. Next to this line the damping rate grows as the square of the distance, on both sides: a mode without damping, but no instability.

**Sign of B.** B -> +infinity at the lower edge, passes zero inside the stable interval (at v^2 = 0.808, 1.034, 1.198 for C = 0.30, 0.40, 0.4273) and is negative from there to the upper edge.

**Limit of the model.** A shell with surface density Sigma > 0 has bending waves that grow at a rate proportional to (P/Sigma)^(1/2) (Yang et al. 2023, equation (19)). For Sigma -> 0 this rate
diverges, and the model with Sigma = 0 does not contain these waves any more. (13) is a property of that model, not of shells of matter. The gravastar serves here as an example of an inner boundary
with a degree of freedom of its own.

## 9. What a vibration takes from the passing wave

For an object without losses |b + a_out| = |a_in|. Near a narrow resonance omega_s - i gamma this gives |b|^2 = |a_in|^2 4 gamma^2/[(omega - omega_s)^2 + gamma^2], so

    energy of R = (4 pi gamma/T^2) dE_H/d omega  at omega_s .                                                                                      (14)

The resonance may be arbitrarily narrow, but T^2 is then small too: for the gravastar 0.4273 gamma = 1.8e-4 and T^2 = 1.8e-3, and the band 4 pi gamma/T^2 = 1.2 is wider than the whole spectrum. That
is why a weakly damped shell can give back more energy than the hole absorbs.

## 10. The late field without evolution

After the ringdown R(u) is the integral along the branch cut, for the real and the imaginary part separately

    R(u) = -(1/pi) int_0^inf Im R(s = -kappa + i0) e^(-kappa u) d kappa ,                                                                           (15)

with both solutions computed on the lips of the cut. `checks.py late` applies the rule that reads q0 and q1 from a finite record (two orders of the tail, [RR] section 5) to this exact field. The
result minus the prediction is the error of the rule alone.

## 11. One number in a close encounter: the equivalent sphere

**What does not work.** (3) contains c = out/D, taken where both are static fields. At the frequencies of an encounter c depends on the radius r where it is read, at relative order (omega r)^2. "The
static part of R" is then not a definite quantity. For the sphere r = 2.5M and periastron 5M the error of (3) without its unwritten terms is 0.30 if c is read at 2.6M, 1.4 if it is read at 2.3M and
0.94 at 7M (`checks.py rigid`). The following does not need c.

**Exact difference of two objects.** Let two objects have logarithmic derivatives lambda_1 and lambda_2 at the same radius. From (2), at every frequency,

    b_1 - b_2 = -W (lambda_1 - lambda_2)/[(out' - lambda_1 out)(out' - lambda_2 out)] .                                                       (16)

Without absorption lambda depends on s^2 only, and multiplying the wave equation by the static field gives d lambda/d(s^2) = N/Y^2 at s = 0. Y = U + B D is the static field at that radius and N the
norm of the static field inside the object that joins it: int Psi^2 dx, for the shell of section 8 also mu [Psi]^2, for a wall further in int Y^2 dx from the wall. If both objects have the same B,
lambda_1 - lambda_2 begins with s^2 (N_1 - N_2)/Y^2, so

    b_1/b_2 = 1 + omega^2 (N_1 - N_2)/((2l+1) B) + ... .                                                                                      (17)

The same argument for one object whose edge is moved while its static field is kept gives d b/d x_e = -omega^2 W Y^2/(out' Y - out Y')^2, exact at every frequency for a fixed logarithmic derivative
(checked to 2e-9).

**The sphere.** (U/D)' = (2l+1)/D^2 and (-U'/D')' = (2l+1) V/D'^2 are positive. Both ratios grow from 0 at the horizon to infinity, so there is exactly one radius r_B with Y = 0 if B < 0, or with Y' =
0 if B > 0. A wall at r_B, with Psi = 0 in the first case and Psi_x = 0 in the second, has the static response B and no absorption. It differs from the object by (17):

    R_object = R_wall (1 + delta omega^2 + ...) ,     delta = (N - I)/((2l+1) B) ,     I = int Y^2 dx from r_B to the edge .                  (18)

This is the argument of effective-range theory for scattering at low energy: the static response takes the place of the scattering length, the wall that of the hard sphere. Far from the hole |B| =
r_B^5 for B < 0 and (3/2) r_B^5 for B > 0 (l = 2). For an object without a growing mode the zero of Y lies inside its edge; this is the lower limit of the static response proved in arXiv:2611.33285,
Appendix A.

**Why delta is small for B < 0.** Let Psi'' = V Psi with V >= 0 between a point with Psi = 0 and the edge, and k = Psi'/Psi at the edge. Then

    1/3 <= k int Psi^2 dx/Psi_e^2 ,     and     k int Psi^2 dx/Psi_e^2 <= 1/2   if V does not increase towards the edge .                     (19)

*Proof.* Psi is convex and lies above its tangent at the edge, which reaches zero at the distance 1/k; the integral over the squared tangent is Psi_e^2/(3k). For the second part let q = Psi'/Psi. Then
d/dx [Psi^2/(2q)] = Psi^2 [3/2 - V/(2 q^2)], so Psi_e^2/(2k) - int Psi^2 dx = (1/2) int Psi^2 (1 - V/q^2) dx. From q' = V - q^2 and q = infinity at the start, q^2 >= V stays true as long as V does not
increase.

The static field inside the object starts from zero at the centre, the continued field Y starts from zero at r_B, and for axial waves both arrive at the edge with the same value and slope. So N and I
lie in the same narrow range, |N - I| <= Y_e^2/(6k), and the terms of second order in the frequency, each of which is large, nearly cancel in (18). The condition on V fails between sphere and edge if
r_B lies inside the maximum of the potential, 3.28M for l = 2; there, and for polar waves with a shell, the cancellation is a numerical result: N/I = 1.03 to 1.23 for all 36 cases with B < 0
(`sphere.py`).

**For B > 0** there is no such reason. The field of the wall does not start from zero, and N contains the inertia of whatever makes the object yield. N/I = 0.95 to 18 and delta = -2.8 to 27 in the
seven cases computed. If a single vibration omega_0 supplied the whole response, N/((2l+1) B) would be 1/omega_0^2. The wall then describes only distant orbits, and the load (20) does not change this:
an expansion about omega = 0 does not reach beyond the first vibration.

**Where it fails for B < 0.** (18) is the beginning of an expansion. It fails when a vibration of the object lies in the band, when r_B is so close to the horizon that waves are trapped between wall
and barrier, and it does not apply to objects that absorb. It also needs an interior that the wave crosses. An edge with a fixed logarithmic derivative has N = 0: with the B of the sphere r = 2.5M
such an object differs from the sphere by 1.3 per cent if its edge is at 2.75M, by 23 per cent if it is at 3.33M (periastron 5M). The choice of the master function for the wall hardly matters: with
the Regge-Wheeler function in place of the Zerilli-Moncrief function r_B grows by 0.03M to 0.12M and the error changes by at most 0.002.

**The next static number.** By (17) two objects with the same B and the same N differ only at relative order omega^4. The sphere takes over the norm N of the object if its wall carries a load. At r_B,
with Y the static field there,

    B < 0:   Psi = k omega^2 Psi_x ,   k = (N - I)/Y'^2 ;          B > 0:   Psi_x = -k omega^2 Psi ,   k = (N - I)/Y^2 .                       (20)

In the first case the mirror moves inwards by k omega^2, in the second the soft wall has the mass k. The error of the sphere grows with the frequency as omega^2 without and as omega^4 with the load
(powers 1.98 to 2.02 and 3.98 to 4.02 between M omega = 0.02 and 0.04, for both signs of B; `tests/test_sphere.py`).
