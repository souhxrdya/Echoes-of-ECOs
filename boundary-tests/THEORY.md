# Theory

G = c = M = 1, axial quadrupole (l = 2), time dependence exp(-i omega t), s = -i omega. "Hole" is Schwarzschild.
"Residual" R means the field of the object minus the field of the hole for the same initial data and observer.

## 1. Setting and conditions

The master field obeys Psi_tt + H Psi = 0 with H = -d^2/dx^2 + V, x the tortoise coordinate. For r > r_e the potential is
the Regge-Wheeler potential, V = (1 - 2/r)(6/r^2 - 6/r^3), for the object and for the hole. Inside r_e the object may be anything
linear. The data g = Psi and Pi = Psi_t at t = 0 lie in the common exterior, and the observer x_o lies outside them.

The statements below need:

1. the data have compact support, or fall off fast enough, inside the common exterior;
2. no growing mode, no undamped mode and no static bound solution (H >= 0 without a zero mode);
3. l >= 1, so that the decaying static solution is square integrable at infinity.

Static solutions in the exterior:

    U = r^3,     D = 5 r^3 int_r^inf du / (u^5 (u - 2))  ->  r^-2,     U' D - U D' = 5.

The object selects U + B D. The hole selects U, so B is the static response of the object relative to the hole.

*When B is a Love number.* In vacuum the metric function is h0 = (1 - 2/r) d(r Psi)/dr up to a constant. It turns U into 4 r^2 (r - 2), the static tidal
field, and D into the induced part. With the normalisation of arXiv:1701.01116 this gives the axial quadrupole Love number k = B/12 (in units of M^5) for any
object with a vacuum exterior. The interior physics is all in B, and there the junction conditions and the state of the matter matter (section 10).

## 2. Everything the exterior learns about the interior is one function

Transform in time with exp(-s t). Let h be the solution that decays outward, and let lambda = u'/u at a point x_m between object and
data, for the inner solution of the object, the inner solution of the hole, and h. Subtracting the two Green functions gives

    R^(s) = kappa(s) h(x_o) int h (Pi + s g) dx,

    kappa(s) h(x_m)^2 = (lambda_hole - lambda_obj) / ((lambda_obj - lambda_out)(lambda_hole - lambda_out)).

kappa does not depend on x_m, on the source or on the observer. The three questions of this folder concern one function:

- its poles are the quasinormal modes (study A asks what sharing one of them means);
- the source factor can have zeros where kappa has poles (study B);
- its value and slope at s = 0 are the static response and the absorption (study C).

## 3. Zeroth moment: the static response

At s = 0, with W = U'D - UD' = 5: lambda_hole - lambda_obj = 5B/(U(U + BD)), lambda_hole - lambda_out = 5/(UD) and
lambda_obj - lambda_out = 5/(D(U + BD)). Hence kappa(0) = B/5 and

    int_0^inf R dt = B N,     N = D(x_o) J_Pi / 5,     J_f = int D f dx.

*Why the limit is allowed.* Under the conditions of section 1 the modes decay exponentially and the branch cut gives a tail t^-7 or faster.
The time integral therefore converges absolutely, and by Abel's theorem it equals the limit s -> 0+ of the transform.
The same holds for moments up to order five.

*Dimensions.* Psi is dimensionless here, so int R dt has dimension M. D ~ r^-2, Pi ~ 1/M, B ~ M^5.

## 4. First moment: the missing absorption

Differentiating (H + s^2) u = 0 gives d/dx (u^2 d lambda/ds) = 2 s u^2. At s -> 0:

- **Object that absorbs nothing** (regular centre, reflecting wall, or a decaying second end): d lambda_obj/ds = 0. A wormhole does radiate into
  its second exterior, but at low frequency this loss vanishes faster than omega. Here it therefore counts as absorbing nothing.
- **Horizon:** u ~ exp(s x), so u^2 d lambda_hole/ds = U(2)^2 = 64.
- **Partly absorbing object:** u^2 d lambda_obj/ds = A, where A is the absorbed flux divided by omega for the solution U + BD, in the limit
  omega -> 0. For a wall with Psi_x = Psi_t/zeta, A = u_wall^2/zeta.
- **Infinity:** u^2 d lambda_out/ds = -2 s int_x^inf h^2 dx. For l >= 1 the integral stays below int D^2 dx, which is finite, so this goes to
  zero in proportion to s. For the same reason h(x)/h(x_m) has no term linear in s. (For l = 0 the expression tends to -1 instead of 0.)

Inserting these in section 2 gives d(kappa h(x_m)^2)/ds = D(x_m)^2 (64 - A)/25, and therefore

    - int_0^inf (t + J_g/J_Pi) R dt = N (64 - A)/5.

For every object that absorbs nothing the right side is **64/5 = 12.8 times N, whatever the object is made of**. The shift J_g/J_Pi depends on
the data only (24.487 for the pulse E0). For general l, 64/5 becomes U(2)^2/(2l + 1).

The constant is not new. It is the low-frequency absorption of a Schwarzschild black hole: B/12 in units of M^5 is B/384 in units of
(2M)^5, so the slope 64/5 is k = i omega/30, or F = 2k = i omega/15, the dissipation number of arXiv:2507.22994, Eq. (27).
What the first moment shows is that the residual of any non-absorbing object carries exactly this amount with the opposite sign.

*Deep surface.* If the surface lies close to the would-be horizon and reflects only partly, B goes to zero while the first moment stays at
(64/5)(1 - 1/zeta). The absorption then remains visible although the static response has vanished.

## 5. Size, and why this is not a detector signal

N is proportional to D(x_o), so it falls as 1/r_o^2, while the wave itself does not fall (master-field normalisation). Moving the
observer from x = 95 to 190 M divides N by 4.3. The two moments are near-zone quantities. They can be read off a simulation at finite radius. They
do not reach a distant detector as a zero-frequency strain.

## 6. Finite records

Let I(T) be the integral up to T. A mode A exp(-i z t) + c.c. that is still present at T changes it by -A exp(-i z T)/(i z) + c.c. Averaging
over end points T - d_j with weights a_j >= 0, sum 1, multiplies this error by

    F(z) = sum_j a_j exp(i z d_j).

The truncated tail is computed in the same way from the jump of kappa across the branch cut. The first moment's error also contains dF/dz.
For a Kaiser window of parameter beta the slowest mode is suppressed only if the averaging interval is at least 2 beta/Re z long.
This rule uses frequencies only, not the integral being estimated.

## 7. The same factor in studies B and C

A source made of copies with delays d_j and weights a_j multiplies each mode by the same F(z). Because F(0) = 1, it leaves the static response
unchanged. Hiding a slow mode with the source and cleaning a truncated time integral are therefore one operation, applied at the two
ends of the same linear system. F is a finite sum of exponentials. It can vanish at isolated frequencies, and an ordinary smooth pulse
only makes it small at high frequencies first.

## 8. Exact imitation

Let T_i(omega) be the outgoing wave at the observer divided by the wave sent in, for object i. Object 2 returns exactly what object 1 returns
for the incident wave S if it is sent

    S'(omega) = S(omega) T_1(omega)/T_2(omega).

So outgoing waves alone, in one multipole, cannot identify the object if nothing is known about the incident wave. The price of the imitation is
what carries information:

- **Object 2 absorbs nothing.** Then |T_2| is pure propagation, and S' needs only the energy that object 1 returns. But T_2 vanishes at the
  complex conjugates of the frequencies of object 2, so S' contains a part that *grows* as exp(+|Im z| t) before the main pulse. The
  imitator has to start early.
- **Object 2 is the hole.** The hole's reflection falls roughly as exp(-4 pi M omega) above the top of the barrier. S' must
  supply what the horizon swallows. The imitator needs more energy, not more time.

## 9. Example that can be done by hand

Take flat space, V = 6/x^2 for x > a, no hole, and the regular solution x^3 as reference (it absorbs nothing). Then U = x^3 and D = x^-2.

| Inner condition at x = a | B | first moment / N |
|---|---|---|
| Psi = 0 | -a^5 | 0 |
| Psi_x = Psi_t/zeta | (3/2) a^5 | -(5/4) a^6/zeta |

Both follow from the exact outgoing solution exp(i omega x)(1 + 3i/(omega x) - 3/(omega x)^2) and agree with sections 3 and 4.

For l = 0 the decaying solution is a constant and is not square integrable. The zeroth moment is still -a, but the first moment is
a(x_o + x_1 - a), which depends on the observer. Condition 3 is therefore necessary for section 4. `tests/test_theory.py` checks all of this symbolically.

## 10. Which fluid state the time integral selects

For the thin-shell wormhole the static limit of the dynamical junction condition is the one of an irrotational shell fluid, not of a fluid at
rest. With xi = r_0/2 - 1 going to zero:

| Shell condition | k = B/12 |
|---|---|
| perfect-fluid shell, limit of the dynamical problem (used here) | 16/(5(25 + 12 ln xi)) |
| metric function h0 and its slope continuous, no shell term (published value) | 16/(5(31 + 12 ln xi)) |
| fluid strictly at rest | (16/15) xi |

The time integral of an evolved residual gives the first line. The published formulas for a reflecting surface, 32/(5(25 + 12 ln xi)), and for a
gravastar, 32/(5(43 - 12 ln 2 + 18 ln xi)), follow from B/12 without any change, which confirms the factor 12.
