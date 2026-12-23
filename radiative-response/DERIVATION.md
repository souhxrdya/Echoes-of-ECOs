# Derivation

G = c = 1, axial waves, s = -i omega, x = r + 2M ln(r/2M - 1), M = 1 in numbers. "Residual" R = field of the object minus field of the hole
for the same initial data. L = l(l+1), S = (spin)^2 = 4. Equations are for l = 2 unless l is written.

## 1. Setting and hypotheses

Psi_tt - Psi_xx + V Psi = 0 with V = (1 - 2M/r)(L/r^2 + 2M(1 - S)/r^3) outside r_e, for object and hole. Data g = Psi, Pi = Psi_t at t = 0. Needed:

- **H1.** The data have compact support in the common exterior. (Enough for (2) and (4) below: Pi = O(r^-p) with p > 2 - l and g = O(r^-p) with p > 1 - l; slower decay adds its own tail.)
- **H2.** Seen from outside, the object is a logarithmic derivative lambda(s) = u'/u at a point x_m left of the data, real for real s, analytic for
  Re s > 0, and **once differentiable at s = 0** from that side.
- **H3.** No growing mode, no mode on the axis, and no static solution that satisfies the inner condition and decays outward (zero mode).
- **H4.** l >= 1 (l >= 2 for gravitational waves). For l = 0 the outgoing solution contributes to the slope in section 2 at the same order as the object.

H3 is proved for every object used here. The energy (1/2) int (Psi_t^2 + Psi_x^2 + V Psi^2) is positive and the boundary Psi_x = mu Psi + Psi_t/zeta with
mu >= 0, zeta > 0 removes Psi_t^2/zeta. The wormhole has the extra term Lambda Psi(x_0)^2/2 with Lambda = -2(r_0 - 2M)/r_0^2 < 0. The least energy of a profile with
given Psi(x_0) is (-2D'/D + Lambda) Psi(x_0)^2/2. Because D = r^-l times a series in M/r with positive coefficients, -D'/D >= l(1 - 2M/r_0)/r_0, so the sum
is positive for l >= 2.

Exact statements are those of section 2, the values of the moments in section 3 and in (2), and (7). (3)-(6) and (8) are asymptotic, with the first neglected term given. Nothing in this file is fitted.

Static solutions: U ~ r^(l+1) regular at the horizon, D ~ r^-l, U'D - UD' = 2l + 1. For l = 2, U = r^3. The object selects U + B D.

## 2. The difference of two objects has rank one

Both retarded Green functions solve the same exterior equation and are outgoing, so their difference is kappa(s) v(s,x) v(s,y), v -> e^(-s x):

    R^(s,x) = kappa(s) v(s,x) int v(s,y)(Pi + s g) dy ,      kappa v(x_m)^2 = 1/(lambda_obj - lambda_v) - 1/(lambda_hole - lambda_v).

The left side does not depend on x_m. Write v = c(s) h(s,x) with h -> D as s -> 0, and K = kappa c^2.

**Value.** With lambda_hole - lambda_v = 5/(U D) and lambda_obj - lambda_v = 5/(D(U + BD)) at s = 0: K(0) = B/5.

**Slope.** From u'' = (V + s^2)u, d/dx(u^2 d lambda/ds) = 2 s u^2. At s = 0 the quantity A = u^2 d lambda/ds with u = U + BD is therefore the same at every
matching point. Horizon: lambda = s there, A = U(2M)^2 = 64 M^6. Boundary Psi_x = mu Psi + Psi_t/zeta: A = u_wall^2/zeta. Regular centre, Dirichlet or Neumann
wall: lambda is even in s, A = 0. Wormhole: lambda = Lambda - lambda_v (mirror side); lambda_v has no term linear in s (section 4), so **A = 0 follows**; its loss
begins at relative order omega^4 (s^(2l+1) in lambda). A measures energy: a slow source S outside produces the field (U + BD) E near the object with E = (1/5) int D S for every
object, because W[U + BD, D] = W[U, D]. The absorbed flux Psi_t Psi_x is A |dE/dt|^2, so **an object absorbs A/64M^6 times what the hole absorbs from the same source as omega -> 0** (`absorption` in
`checks.json`). This ratio is the same for the function in section 8 that carries the energy of the waves. For the outgoing solution the same identity gives u^2 d lambda_v/ds = -2 s int_x^inf h^2 -> 0 for l >= 1. Hence

    K(s) = (1/5)[B + alpha s + O(s^2)],      alpha = (A_hole - A)/5      (general l: 5 -> 2l + 1).

Sources are weighted with h = D + O(s^2 ln s): int h (Pi + s g) = J_Pi + s J_g + O(s^2 ln s), J_f = int D f dx.

## 3. Finite radius

For every x_o >= x_m, also inside the source region:

    int R dt = (D(x_o)/5) B J_Pi ,        - int t R dt = (D(x_o)/5) [alpha J_Pi + B J_g].

Nothing is divided by J_Pi. The integrals converge absolutely (tail t^(-2l-3)), so they equal the Taylor coefficients of the transform (Abel). Special cases:

- J_Pi = 0 (for example Pi = 0): the zeroth moment vanishes and the first one is -B J_g D/5, the static response again. Absorption moves to the second.
- J_g = 0: the first moment is pure absorption difference, alpha J_Pi.
- B = 0 is possible for a stable absorbing boundary: mu = U'/U > 0. Then only alpha is left (section 7).
- Zero mode: K has a pole at s = 0, B = infinity, no moments. Growing mode: no transform on Re s > 0.
- If H2 fails, for example lambda(s) = lambda(0) + k s^p with 0 < p < 1 (memory of diffusive type), the first formula holds and the second diverges.
- A reflectivity that depends on |omega| (quantum horizon) is not analytic at s = 0 and not causal; it is outside the theorem.

## 4. The outgoing solution at low frequency

Exact identity: d/dx(U'v - Uv') = -s^2 U v, so (U'v - Uv')(x_m) = s^2 int_{x_m}^inf U v dx. This number divided by 2l + 1 is c(s) up to O(s^2).

To first order in M put v = (1 - 2M/r)^(-1/2) w:

    w'' = [s^2 (1 + 4M/r) + L/r^2 + 2M(L - S)/r^3 + O(M^2)] w .

- The Coulomb part with the right normalisation is w = (4Ms)^(2Ms) W_{-2Ms, l+1/2}(2 s r). Its r^-l coefficient, relative to M = 0, is
  (4Ms)^(2Ms) l!/Gamma(l + 1 + 2Ms).
- The 1/r^3 term changes that coefficient by 2Ms(L - S) FP int_0^inf I_nu K_nu z^-2 dz with nu = l + 1/2. The finite part is -1/(2L). (There is no logarithm at this order.)

Together, with v -> c(s) D at fixed x:

    c(s) = ((2l-1)!!/s^l) [1 + 2Ms (ln 4Ms - b_l) + O(s^2 ln^2 s)],      b_l = psi(l+1) + 1/2 - S/(2L),      b_2 = 5/3 - gamma_E .

The expansion is known: it is the low-frequency amplitude of Poisson and Sasaki (1995), and b_l is the constant of Blanchet's tail integrals in Schwarzschild
coordinates. The next order contains -4 nu_2 M^2 s^2 ln s (relative, in 1/c) with nu = l + nu_2 (2M omega)^2 the renormalised angular momentum, nu_2 = -107/210 for l = 2. Both orders
are confirmed with 40-digit solutions for all spins 0, 1, 2 and spin <= l <= 4, l > 0 (`tests/`).

## 5. Radiation field

R_inf(u) = lim R(u + x, x). It vanishes for u < a - 2 x_e, where a is the inner end of the data and x_e the edge of the common exterior: a signal has to reach the object and come back. This can be negative, and all integrals
over u start there. For Re s > 0 the limit x -> infinity can be taken inside the transform, because v e^(s x) -> 1; so H(s) = R^(s,x)/v(s,x) for every x outside the data, and H(s) = kappa(s) int v (Pi + s g) dx.
The order is: first x -> infinity, then s -> 0. The other order gives section 3; (6) connects the two.
With T(s) = (2l-1)!!/(s^l c(s)) = 1 - 2Ms(ln 4Ms - b_l) + ...,

    H(s) = s^l T(s) [q0 + q1 s + O(s^2 ln s)]/(2l+1)!! ,        q0 = B J_Pi ,      q1 = alpha J_Pi + B J_g .              (1)

The object enters through q0, q1. T is the same for every object: it is the propagation from the near zone to infinity.

**P(s)** = 15 H/(J_Pi s^2) = B + s[-2B ln s + C] + O(s^2 ln^2 s) with C = alpha + B (J_g/J_Pi + c_ext),

    c_ext = 2(b_2 - ln 4) = 10/3 - 2 gamma_E - 4 ln 2 = -0.5936867...

c_ext belongs to t - x with this x and M = 1. A new origin u -> u + d changes C by -B d; a different unit of time shifts it through the logarithm.

**Moments.** Singular terms s^n ln s and s^n ln^2 s give (-1)^(n+1) n! u^(-n-1) and 2(-1)^n n! u^(-n-1)[ln u - psi(n+1)]. Hence for l = 2

    int R_inf du = int u R_inf du = 0 ,      m_2 = int u^2 R_inf du = (2/15) B J_Pi ,                                     (2)

    R_inf -> -6M m_2 u^-4 + (16/5) u^-5 {q1 + 2M q0 [ln(u/4M) - 5/12 - 107/210]} ,                                         (3)

    int^U u^3 R_inf du = -(2/5) q1 - 6M m_2 [ln(U/4M) - 1/6] + O(ln U/U).                                                   (4)

All moments below order l vanish. For general l: m_l = (-1)^l l!/(2l+1)!! q0; the tail is -2(l+1) M m_l u^(-l-2); and

    int^U u^(l+1) R_inf = (-1)^(l+1) (l+1)!/(2l+1)!! {q1 + 2M q0 [ln(U/4M) - 1/(l+1) + 1/2 - S/(2L)]}.                       (5)

The next order of the tail has the coefficient 4(l+1)(l+2) M^2 m_l of u^(-l-3) ln u. For scalar waves with l = 0 the two coefficients are -2M m_0 and 8M^2 m_0, the theorem of Angelopoulos, Aretakis and Gajic (2017).

Two consequences:

- **The leading tail carries no information beyond m_2.** The ratio tail/m_2 = -6M is the same for all objects: a mass measurement, not an object measurement.
- **The logarithm is no obstacle.** (4) with its known coefficient, or (3) summed over the missing part of the record, turns the truncated second and third moments into q0 and q1.
  The errors are O(ln^2 U/U^3) and O(ln^2 U/U^2). This uses M and the clock, not a prediction for the object.

**Meaning.** In the near zone the object adds Q(t) D(r), Q^ = [B + alpha s] times the tidal amplitude, E^ = (J_Pi + s J_g)/5. Outside, R_inf = (1/3) d^2Q/du^2 plus tail. So m_2 = (2/3) int Q dt = (2/3) B int E dt:
the Love number is the zero-frequency gain of the tidal response, and the third moment is its delay. Before the first echo has returned R_inf is zero; B is the sum over all echoes. The integral of the tidal field over
all times is needed: an encounter has one, a bound orbit has none beyond its secular part, and there the static response shows up in the orbital phase instead.

**Finite extraction radius.** With h = D + s^2 D_2 and D_2 = -1/6 - 7M/(6r) + ... (from D_2'' = V D_2 + D) the second moment in t - x_o is

    int (t - x_o)^2 R dt = m_2 {1 + [6M ln(r_o/2M) - M + 3 q1/q0]/r_o + O(ln^2 r_o/r_o^2)} ,                              (6)

14 to 41 per cent above m_2 at r_o = 100M and still 3 to 5 per cent at 1000M for the objects and pulses used here; the zeroth moment is not zero there but B J_Pi D(x_o)/5.

## 6. When the leading term is absent

If q0 = 0, (3) and (4) lose the logarithm. The third moment converges to -(2/5) q1 and the tail is (16/5) q1 u^-5.

1. **Reflecting surfaces near the horizon.** For Psi_x = Psi_t/zeta at x_w -> -infinity with amplitude reflectivity R = (zeta - 1)/(zeta + 1), R not -1,

       B -> (96/5) e^((x_w - 2)/2) ,        alpha -> (64/5) 2R/(1 + R)        (M = 1).

   The static response is exponentially small while alpha stays finite however close the surface is to the horizon. The imprint that remains is the missing absorption (R > 0) or an excess over the hole (R < 0).
   Only a surface with Psi = 0 (R = -1) differs: B -> -12.8/|x_w|, alpha = 64/5.

   In energy the surface absorbs A/64 = (1 - R)/(1 + R) of what the hole absorbs, not 1 - R^2, the value for one pass. The waves moving in and out between the surface and the static region add up to U(2M) E, so the one that
   reaches the surface has 1/(1 + R) of the amplitude it has at a horizon. For |R|^2 = 1/4 the factor is 1/3 or 3, never 3/4. At omega L of order one, with L = -13M/6 - x_w the distance to the zero of the linear part of D, it is
   (1 - R^2)/|1 + R exp(2 i omega L)|^2; its mean over a period pi/L of omega is 1. The membrane of a fluid with shear viscosity eta has zeta = eta/eta_hole for axial waves (Maggio et al., arXiv:2006.14628, Eq. (11)): below omega ~ zeta/L it absorbs
   eta_hole/eta times as much as the hole. The extrinsic curvature prescribes the shear stress of the membrane, so the heating is stress^2/(2 eta). Polar waves were not calculated.
2. **Two absorbing walls at the same radius.** Same static solution, so the same B; their direct difference has q0 = 0, q1 = (alpha_1 - alpha_2) J_Pi = (u_wall^2/5)(1/zeta_2 - 1/zeta_1) J_Pi. No hole, no logarithm, no clock.
3. **Data with J_Pi = 0:** q1 = B J_g.
4. **One waveform, known data.** For the complete field of one object (1) holds with

       q0 = int (U + BD) Pi dx ,        q1 = int (U + BD) g dx - (A/5) J_Pi .                                              (7)

   The hole's own part, int U Pi dx, is a number that needs no simulation: with known data the raw second moment of one waveform gives B. For **time-antisymmetric data (g = 0)** the whole of q1 is absorption, for any object. If in addition int U Pi = 0, the waveform of the hole itself has q0 = 0 and
   int u^3 Psi_inf du = (2/25) 64 M^6 J_Pi: horizon absorption alone, without a reference object, logarithm or clock error. For lossless objects q1 = 0. The reason is
   time reversal: without absorption the near-zone response is even in s.

   The late field is of no use here. The next coefficient of a complete waveform contains the source with weight r^5: q2 ~ (1/14) int r^5 Pi, against q1 ~ int r^-2 Pi. The term
   -16 q2 u^-6 hides (16/5) q1 u^-5 until u ~ 5 |q2/q1|, which is 7e4 M for the pulse used here (q2 = -7267.5, q1 = -0.549), and the raw third moment has the error -8 q2/U^2.

## 7. What the radiation determines, and what the moments cannot do

- **The whole record determines the whole response.** For two objects and the same reference and data R_1^/R_2^ = kappa_1/kappa_2 at every s, x_o and for all data, because the differences have rank one. For known data H(s)
  gives kappa(s) wherever int v (Pi + s g) is not zero, and with it lambda_obj(s), by section 2. Two exteriors that agree for one generic pulse agree for all. The two moments keep the first two Taylor
  coefficients of this function.

- **They do not identify a hole.** The boundary mu = U'/U, zeta = (r_w/2M)^6 at any r_w > 2M is stable, has B = 0 and A = 64 M^6, so q0 = q1 = 0 for all data. At r_w = 4M it reflects 97 per cent of the amplitude of
  a high-frequency wave, and the waveform differs grossly from that of the hole. Equal low-order moments are necessary, not sufficient.
- **Unknown data.** One pulse gives two numbers (q0, q1) for four unknowns (B, alpha, J_Pi, J_g), and each further pulse adds two numbers and two unknowns. B and alpha cannot be separated from the source.
- **What survives without knowing the data:** two objects and a hole with the same, unknown, pulse. Then m_2(1)/m_2(2) = B_1/B_2, and q1/q0 differs by alpha_1/B_1 - alpha_2/B_2. Source, clock and logarithm cancel.
- **The limit is s -> 0 of the actual interior.** Slow internal processes (viscous diffusion, heat, trapped modes) must have finished or be resolved: a record of length U tests the response near omega ~ 1/U. For a
  slightly viscous star the static and the irrotational Love number are two such plateaus. A wall whose stiffness relaxes in 10^4 M shows B = -540 at s = 3e-4 and its static value +641 only below s = 1e-7.
- **Trapped waves need not have decayed.** On the real axis exp(-s u) suppresses what still rings at the end of a record. The transform at s << omega_1 needs a record longer than some echo times, not longer than
  the life of the modes, which can be larger by many orders of magnitude.
- **The reference must be exact.** For one waveform the object is the small part B J_Pi of int (U + BD) Pi, smaller by about B r_s^-5 for a source at r_s. For the pulses used here an amplitude error of
  1e-4 to 4e-6, or a mass error of 3e-3 to 5e-5, in the hole's waveform imitates the object.
- **Sources instead of initial data.** For a source S(t, x) in the wave equation J_Pi = int int D S dt dx and J_g = - int int t D S dt dx. A body that passes by is such a source.
- **Waves from past null infinity** are different data. With an incoming profile I(v) the residual is H = (2 s/c^2) K I^ = (2/45) s^5 T^2 (B + alpha s + ...) I^(s): the first non-zero moment is the fifth, it needs a
  non-zero time integral of I, and the logarithm doubles.

## 8. Which physical field

With the odd-parity metric functions h_t, h_r, Psi = (1 - 2M/r) h_r/r is the Regge-Wheeler function and Psi_C = (2r/((l-1)(l+2)))(h_t' - h_r,t - 2h_t/r) the Cunningham-Price-Moncrief function.
The vacuum equations give d Psi_C/dt = 2 Psi. Both obey the same wave equation, so everything above holds for Psi_C with its own data. The strain is proportional to Psi_C/r: (2) is a
statement about the **second moment of the strain** in terms of Psi_C data, which is the third moment of Psi. If the metric perturbation has compact support, J_Pi of the Regge-Wheeler function
vanishes (Pi = (1/2)(d^2/dx^2 - V) Psi_C and D is static) and J_g = J_Pi(Psi_C)/2. Regge-Wheeler data with J_Pi != 0 contain a static multipole field that extends to infinity.

The moments are not the radiated energy, whose flux is proportional to (d Psi_C/dt)^2. The ratio A/64 of absorbed energies (section 2) is the same for Psi and Psi_C, because the two differ by a factor that depends on omega only.

## 9. Which static problem

B is the limit s -> 0 of the moving object, not the solution of a strictly static matter problem; for axial perturbations of a fluid the two differ (irrotational and static Love number). In the normalisation of Cardoso et al.
(2017) h_t = c_1 r^3 + c_2 r^-2 and k = -c_2/(3 c_1 M^5); h_t = (1 - 2M/r) d(r Psi)/dr turns U + BD into 4r^3 - B r^-2 + ..., so **k = B/(12 M^5)**. The thin-shell gravastar gives a check: k -> 32/[5(43 - 12 ln 2 + 18 ln xi)] with
xi = r_0/2M - 1, their published result.

For the thin-shell wormhole D(r) = (5/4)(r/2)^3 [-ln(1 - 2/r) - 2/r - 2/r^2 - 8/(3r^3) - 4/r^4] gives D -> -(5/48)(25 + 12 ln xi) and D' -> -5/8, while U' and the shell term Lambda are O(xi). Hence

    B -> -4/D ,        k = 16/[5(25 + 12 ln xi)] [1 + O(xi ln xi)] .                                                       (8)

The published number is 31 instead of 25. It follows from continuous h_t and d h_t/dx. In the time-dependent problem Psi and h_t are continuous and the shell matter keeps its (zero) covariant angular momentum, which makes
d h_t/dx jump. Matter held at rest, as in Chen, Tian and Zhang (2026), gives k -> 16 xi/15. All three limits are reproduced in `checks.py`; the time integrals and the radiation select (8).
