# Signature atlas (stage 4) — first version, experiment E0

Which late-time features of the axial l = 2 response separate each ECO family from the Schwarzschild black
hole and from each other, measured on the 14 accepted entries of the version-1 response library. Built by
[`../signatures`](../signatures) (`python -m eco_signatures all`); every number traces to a library file and
checksum in [`atlas.json`](atlas.json). The scientific discussion is in [NARRATIVE.md](NARRATIVE.md), the claim
table in [CLAIMS.md](CLAIMS.md), the review handoff in [HANDOFF.md](HANDOFF.md).

## Model by model

| Family (accepted points) | Class of the late response | What carries it | Distinguishing feature vs BH |
|---|---|---|---|
| GS, M/a = 0.40, 0.44, 0.47, 0.49 | trapped resonance (short-lived at 0.40, 0.44; long-lived at 0.47, 0.49) | one dominant gravastar cavity pole, Mω = 0.450−0.111i → 0.337−0.0035i | late ringing at the gravastar pole, not at the BH mode; frequency falls and lifetime grows (9 → 285 M) toward M/a = 1/2 |
| WH, r0/M = 2.0005, 2.005, 2.02, 2.05 | trapped resonance (long-lived) | several long-lived even/odd throat-cavity poles (beating) | slowest decay times 1.5e5, 7.2e3, 754, 170 M: lines narrower than any 520 M record can resolve |
| BS, σ_c = 0.18, 0.22, 0.25 | stellar response | prompt distortion (0.38–0.47 A_ref), nothing of its own later | the BH ringing is missing after the prompt response (late residual = −1.00 × BH, f_0 = 0.992) |
| QH, E_Pl M = 10^8, 10^10, 10^12 | weak delayed correction | one delayed packet of 1.1e-3 A_ref (two at 10^8) | delay 8 ln(E_Pl M) M after the BH signal; shape and amplitude independent of E_Pl M |

No accepted entry shows a clean echo train in E0 (claim NEG-1). Inconclusive library entries
(BS σ_c = 0.270963, QH E_Pl M = 10^6) are drawn for display only and support no claim.

## Status of the claims

| Status | Claims |
|---|---|
| established (accepted entries, quantified numerical evidence) | GS-2, WH-2, BHQ-1, BS-1, QH-2 |
| internal consistency (two computations of the same frozen equations agree) | GS-1, WH-1, CAV-1, QH-1 |
| not established | CAV-2 (resonance phase: 9 of 10 poles with Q ≥ 10 pass; WH 2.0005 at Mω = 0.389 has 0.17 rad) |
| negative | NEG-1 (no clean echo train) |
| untested | UNT-1 (source width and observer dependence of these observables), UNT-2 (modal shifts vs BH overtones: undefined) |

## Files

| File | Content |
|---|---|
| `atlas.json` | per-entry summary, claims with inputs (file + SHA-256), calculation, numbers, evidence, scope |
| `atlas_entries.csv` | the per-entry summary as a table |
| `CLAIMS.md` | the claim table (generated) |
| `figures/fig1_residuals.png` | residual observables of all 16 entries, numerical indicator, causal onset |
| `figures/fig2_modes_complex_plane.png` | verified poles vs late time-domain components |
| `figures/fig3_cavity.png` | loop modulus and first-order cavity damping |
| `figures/fig4_late_spectra.png` | late-window spectra with verified pole positions |
| `figures/fig5_qh.png` | QH packets, hierarchy shift, loop recurrence |
| `figures/fig6_bs.png` | BS: missing BH ringing, prompt modification |
| `figures/fig7_trends.png` | parameter trends at the sampled points |
| [NARRATIVE.md](NARRATIVE.md) | mechanisms, negative and inconclusive findings, literature |
| [HANDOFF.md](HANDOFF.md) | what was done, tests, limitations, files to audit |

Per-entry measurements with every level value and uncertainty: `../signatures/results/signatures.json`.

## Scope

E0 only (unit left-going Gaussian, σ = 4 M, r*_s = 55 M, r*_o = 95 M, record 520 M); axial l = 2; four
discrete points per family (nothing is claimed between them); each model's own scope (GS axial thin-shell
subclass; WH thin-shell Schwarzschild wormhole, not Damour–Solodukhin; BS fixed-background axial test
field; QH reflection prescription, not a spacetime). Amplitudes depend on the source (library: 28–48% per M
of source width); frequencies, damping and delays are expected not to, but this was not tested (UNT-1).
