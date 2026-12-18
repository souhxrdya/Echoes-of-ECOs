# Note: the scalar-field throat condition in the literature

This note is a literature-level technical observation. It is separate from the axial throat correction of
`docs/JUNCTION.md`, which concerns a different perturbation variable and a different junction condition, and it
does not affect any code or result in this repository (last section).

## The condition

Take a massless test scalar field Φ, minimally coupled and not coupled to the shell's matter, on the thin-shell
Schwarzschild wormhole of `docs/JUNCTION.md` section 1:

  ds² = −A dt² + A dx² + R² dΩ²,  R(x) = r_S(|x| + r*₀),  A = f(R) = 1 − 2M/R,

where x is the throat-centred tortoise coordinate. With Φ = X(t, x) Y_lm/R, the equation □Φ = 0 becomes

  X_tt − X_xx + V_s X = 0,  V_s = A l(l + 1)/R² + R″/R

(`scripts/studies/wh_junction_derivation.py`, check E7). The areal radius has a kink at the throat:
R′ = sgn(x) f(R), so

  R″ = f f′(R) (away from x = 0) + [R′] δ(x),  [R′] = R′(0+) − R′(0−) = 2 f0,  f0 = 1 − 2M/r0.

The potential therefore contains (2 f0/r0) δ(x). The field equation holds in the distributional sense across the
throat, because the test field is not coupled to the shell. X is continuous, and integrating across x = 0 gives

  **X′(0+) − X′(0−) = +2(r0 − 2M)/r0² X(0)**  (′ = d/dx, normal from x < 0 to x > 0).

The coefficient is positive (a repulsive δ-function). For the axial gravitational perturbation of the
perfect-fluid shell it is −2(r0 − 2M)/r0² (`docs/JUNCTION.md`). That coefficient follows from the Israel conditions
and depends on the shell's matter, while the scalar one depends on the geometry alone. The two problems should
not be confused.

## In the literature

* **Cardoso, Hopper, Macedo, Palenzuela and Pani**, Phys. Rev. D 94, 084031 (2016), arXiv:1608.08637v2, Appendix
  A.4. They write the Klein–Gordon equation as d²X/dr*² + (ω² − V_l(r)) X = 0 with V_l a function of r, their
  Eqs. (A6)–(A7). For the wormhole, F = B = 1 − 2M/r on both sides, so V_l(r) is continuous at the throat. They
  conclude [[dX/dr*]] = 0 (their Eq. (A8)) and impose it in the main text, where the wormhole has r0 − 2M = 10⁻⁶ M.
  They note that the derivative with respect to r changes sign at the throat, but the δ-function that the same kink
  puts into d²r/dr*² is not included. The condition omits the term derived above. For gravitational perturbations
  they report using "a condition akin to (A8)" for the Zerilli–Moncrief function (their Appendix A.4), which this
  note does not assess.
* **Yang, Xia and Miao**, Eur. Phys. J. C 85, 742 (2025), arXiv:2406.00377v2. Their scalar throat potential, Eqs.
  (18) and (27) and the s = 0 row of Eq. (37), has the δ-coefficient 2(a − 2M)/a², the value derived above. They
  report no significant difference in their waveforms between this coefficient and zero (their section 4.1).

## Size of the omitted term

This is a numerical estimate, not a bound. For r0 − 2M = 10⁻⁶ M, the coefficient is
Λ_s = 2(r0 − 2M)/r0² ≈ 5.0 × 10⁻⁷/M. Alone, the throat reflects a fraction
|r| = |Λ_s|/|2iω − Λ_s| ≈ Λ_s/(2|ω|) of an incident wave, about 2.5 × 10⁻⁶ at ωM = 0.1 and 10⁻⁵ at ωM = 0.025.
That is small compared with the transmission through the throat, which is what the echoes in that paper require,
so the omission is immaterial at the parameter used there. The term grows like (r0 − 2M)/M and matters only for
throats away from 2M.

## No code path in this repository

The repository evolves only the axial gravitational perturbation of the wormhole: the frozen stage-1 notebook,
`eco_library.solvers`, `eco_library.transfer`, `eco_library.modes` and `eco_library.reflection`. It contains no
scalar-wave wormhole, and nothing in it uses the condition of either paper above. A search of the code for "scalar"
finds only the boson star's background scalar field, scalar optimisers and scalar metadata. The frozen notebook
states that it represents no result from a Damour–Solodukhin scalar wormhole. Nothing in the repository depends
on this note.
