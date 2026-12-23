# Derivation

G = c = 1, axial waves, s = -i omega, x = r + 2M ln(r/2M - 1), M = 1 in numbers. "Residual" R = field of the object minus field of the hole
for the same initial data. L = l(l+1), S = (spin)^2 = 4. Equations are for l = 2 unless l is written.

## 1. Setting and hypotheses

Psi_tt - Psi_xx + V Psi = 0 with V = (1 - 2M/r)(L/r^2 + 2M(1 - S)/r^3) outside r_e, for object and hole. Data g = Psi, Pi = Psi_t at t = 0. Needed:

- **H1.** The data have compact support in the common exterior.
- **H2.** Seen from outside, the object is a logarithmic derivative lambda(s) = u'/u at a point x_m left of the data, real for real s, analytic for
  Re s > 0, and **once differentiable at s = 0** from that side.
- **H3.** No growing mode, no mode on the axis, and no static solution that satisfies the inner condition and decays outward (zero mode).
- **H4.** l >= 1.

H3 is proved for every object used here. The energy (1/2) int (Psi_t^2 + Psi_x^2 + V Psi^2) is positive and the boundary Psi_x = mu Psi + Psi_t/zeta with
mu >= 0, zeta > 0 removes Psi_t^2/zeta. The wormhole has the extra term Lambda Psi(x_0)^2/2 with Lambda = -2(r_0 - 2M)/r_0^2 < 0. The least energy of a profile with
given Psi(x_0) is (-2D'/D + Lambda) Psi(x_0)^2/2. Because D = r^-l times a series in M/r with positive coefficients, -D'/D >= l(1 - 2M/r_0)/r_0, so the sum
is positive for l >= 2.

Static solutions: U ~ r^(l+1) regular at the horizon, D ~ r^-l, U'D - UD' = 2l + 1. For l = 2, U = r^3. The object selects U + B D.

## 2. The difference of two objects has rank one

Both retarded Green functions solve the same exterior equation and are outgoing, so their difference is kappa(s) v(s,x) v(s,y), v -> e^(-s x):

    R^(s,x) = kappa(s) v(s,x) int v(s,y)(Pi + s g) dy ,      kappa v(x_m)^2 = 1/(lambda_obj - lambda_v) - 1/(lambda_hole - lambda_v).

The left side does not depend on x_m. Write v = c(s) h(s,x) with h -> D as s -> 0, and K = kappa c^2.

**Value.** With lambda_hole - lambda_v = 5/(U D) and lambda_obj - lambda_v = 5/(D(U + BD)) at s = 0: K(0) = B/5.

**Slope.** From u'' = (V + s^2)u, d/dx(u^2 d lambda/ds) = 2 s u^2. At s = 0 the quantity A = u^2 d lambda/ds with u = U + BD is therefore the same at every
matching point. Horizon: lambda = s there, A = U(2M)^2 = 64 M^6. Boundary Psi_x = mu Psi + Psi_t/zeta: A = u_wall^2/zeta. Regular centre, Dirichlet or Neumann
wall: lambda is even in s, A = 0. Wormhole: lambda = Lambda - lambda_v (mirror side); lambda_v has no term linear in s (section 4), so **A = 0 follows**; its loss
begins at relative order omega^4 (s^(2l+1) in lambda). For the outgoing solution the same identity gives u^2 d lambda_v/ds = -2 s int_x^inf h^2 -> 0 for l >= 1. Hence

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
are confirmed with 45-digit solutions for l = 1...4 and spin 0, 1, 2 (`tests/`).

## 5. Radiation field

R_inf(u) = lim R(u + x, x). Its transform is H(s) = kappa(s) int v (Pi + s g) dx. With T(s) = (2l-1)!!/(s^l c(s)) = 1 - 2Ms(ln 4Ms - b_l) + ...,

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

Two consequences:

- **The leading tail carries no information beyond m_2.** The ratio tail/m_2 = -6M is the same for all objects: a mass measurement, not an object measurement.
- **The logarithm is no obstacle.** (4) with its known coefficient, or (3) summed over the missing part of the record, turns the truncated second and third moments into q0 and q1.
  The errors are O(ln^2 U/U^3) and O(ln^2 U/U^2). This uses M and the clock, not a prediction for the object.

**Meaning.** In the near zone the object adds Q(t) D(r), Q^ = [B + alpha s] times the tidal amplitude, E^ = (J_Pi + s J_g)/5. Outside, R_inf = (1/3) d^2Q/du^2 plus tail. So m_2 = (2/3) int Q dt = (2/3) B int E dt:
the Love number is the zero-frequency gain of the tidal response, and the third moment is its delay. Before the first echo has returned R_inf is zero; B is the sum over all echoes.

At finite x_o the second moment in t - x_o equals (2) exactly for M = 0 and differs by O(M ln r_o/r_o) otherwise, while the zeroth is not zero but B J_Pi D(x_o)/5.

## 6. When the leading term is absent

If q0 = 0, (3) and (4) lose the logarithm. The third moment converges to -(2/5) q1 and the tail is (16/5) q1 u^-5.

1. **Two absorbing walls at the same radius.** Same static solution, so the same B; their direct difference has q0 = 0, q1 = (alpha_1 - alpha_2) J_Pi = (u_wall^2/5)(1/zeta_2 - 1/zeta_1) J_Pi. No hole, no logarithm, no clock.
2. **Data with J_Pi = 0:** q1 = B J_g.
3. **One waveform, known data.** For the complete field of one object (1) holds with

       q0 = int (U + BD) Pi dx ,        q1 = int (U + BD) g dx - (A/5) J_Pi .                                              (6)

   For **time-antisymmetric data (g = 0)** the whole of q1 is absorption, for any object. If in addition int U Pi = 0, the waveform of the hole itself has q0 = 0 and
   int u^3 Psi_inf du = (2/25) 64 M^6 J_Pi: horizon absorption alone, without a reference object, logarithm or clock error. For lossless objects q1 = 0. The reason is
   time reversal: without absorption the near-zone response is even in s.

## 7. What the moments cannot do

- **They do not identify a hole.** The boundary mu = U'/U, zeta = (r_w/2M)^6 at any r_w > 2M is stable, has B = 0 and A = 64 M^6, so q0 = q1 = 0 for all data. At r_w = 4M it reflects 97 per cent of the amplitude of
  a high-frequency wave, and the waveform differs grossly from that of the hole. Equal low-order moments are necessary, not sufficient.
- **Unknown data.** One pulse gives two numbers (q0, q1) for four unknowns (B, alpha, J_Pi, J_g), and each further pulse adds two numbers and two unknowns. B and alpha cannot be separated from the source.
- **What survives without knowing the data:** two objects and a hole with the same, unknown, pulse. Then m_2(1)/m_2(2) = B_1/B_2, and q1/q0 differs by alpha_1/B_1 - alpha_2/B_2. Source, clock and logarithm cancel.
- **The limit is s -> 0 of the actual interior.** Slow internal processes (viscous diffusion, heat, trapped modes) must have finished or be resolved: a record of length U tests the response near omega ~ 1/U. For a
  slightly viscous star the static and the irrotational Love number are two such plateaus.
- **Waves from past null infinity** are different data. With an incoming profile I(v) the residual is H = (2 s/c^2) K I^ = (2/45) s^5 T^2 (B + alpha s + ...) I^(s): the first non-zero moment is the fifth, it needs a
  non-zero time integral of I, and the logarithm doubles.

## 8. Which physical field

With the odd-parity metric functions h_t, h_r, Psi = (1 - 2M/r) h_r/r is the Regge-Wheeler function and Psi_C = (2r/((l-1)(l+2)))(h_t' - h_r,t - 2h_t/r) the Cunningham-Price-Moncrief function.
The vacuum equations give d Psi_C/dt = 2 Psi. Both obey the same wave equation, so everything above holds for Psi_C with its own data. The strain is proportional to Psi_C/r: (2) is a
statement about the **second moment of the strain** in terms of Psi_C data, which is the third moment of Psi. If the metric perturbation has compact support, J_Pi of the Regge-Wheeler function
vanishes (Pi = (1/2)(d^2/dx^2 - V) Psi_C and D is static) and J_g = J_Pi(Psi_C)/2. Regge-Wheeler data with J_Pi != 0 contain a static multipole field that extends to infinity.

None of this is the energy: the flux is proportional to (d Psi_C/dt)^2, and A is defined by an amplitude ratio, absorbed flux = A |dE/dt|^2 for a slowly varying tidal amplitude E.
