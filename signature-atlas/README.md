# Signature atlas (stage 4), experiment E0

Which late-time features of the axial l = 2 response separate each ECO family from the Schwarzschild black hole and
from each other, measured on the 14 accepted entries of the version-1 response library, after the closure pass for
the external review (rules `signature-rules/5`). Built by [`../signatures`](../signatures)
(`python -m eco_signatures all`; `python -m eco_signatures verify` regenerates everything, figures included, from the
raw inputs and compares). Every claim lists its inputs (file + SHA-256: raw bytes for data files; for source code the
SHA-256 of the LF-normalized source, labelled as such, so that a CRLF checkout has the same identity), calculation,
numbers, clause-by-clause evidence and scope in [`atlas.json`](atlas.json). The discussion is in [NARRATIVE.md](NARRATIVE.md), the claim table in
[CLAIMS.md](CLAIMS.md), the review handoff in [HANDOFF.md](HANDOFF.md).

## Model by model

| Family (accepted points) | Computed class of the late response | What carries it | Feature that differs from the BH |
|---|---|---|---|
| GS, M/a = 0.40, 0.44, 0.47, 0.49 | TRAPPED_RESONANCE | one dominant gravastar cavity pole, Mω = 0.450−0.111i → 0.337−0.0035i | late ringing at the gravastar pole, not at the BH mode; frequency falls and decay time grows (9.0 → 285 M) toward M/a = 1/2 |
| WH, r0/M = 2.0005, 2.005, 2.02, 2.05 | TRAPPED_RESONANCE | several long-lived even/odd throat-cavity poles (beating) | slowest decay times 1.5e5, 7.2e3, 754, 170 M: lines narrower than a 520 M record resolves |
| BS, σ_c = 0.18, 0.22, 0.25 | INCONCLUSIVE (STELLAR_RESPONSE undetermined: an unmodelled resolved late remainder) | prompt distortion (0.38–0.47 A_ref); afterwards the residual is the removed BH ringdown (f_0 = 0.992) | no damped component recovered above A_thr ≤ 3.2e-8 A_ref at three test poles (not "absent") |
| QH, E_Pl M = 10^8, 10^10, 10^12 | INCONCLUSIVE (loop Q < 10 on the packet band: the trapped-resonance test cannot be evaluated) | one delayed packet of 1.1e-3 A_ref (two at 10^8); recorded to 1000 M (10^8, targeted) five supported packets; the loop predicts packets 3–5 from the earlier record (packet 2's prediction not decided) | delay 8 ln(E_Pl M/γ) M (γ = 1 fixed) after the BH signal; shape and amplitude independent of E_Pl M within the prescription |

No accepted entry shows a clean echo train in E0 (NEG-1, a completed packet search on all three levels against
quantified floors); the QH prescription produces further packets only after the E0 record ends (QH-3). Inconclusive library
entries (BS σ_c = 0.270963, QH E_Pl M = 10^6) are drawn for display only and support no claim (LIM-1).

## Status of the claims

| Status | Claims |
|---|---|
| established (accepted entries, complete numerical evidence) | GS-2, WH-2 |
| internal consistency (two computations of the same frozen equations or prescription agree) | GS-1, WH-1, CAV-1, QH-1; targeted addition UNL-1 (the six unlisted GS/WH components are roots of the library's pole conditions) |
| not established (a clause fails on a complete basis) | CAV-2 (resonance phase: 9 of 10 poles with Q ≥ 10 pass; WH 2.0005 at Mω = 0.389 has −0.159 rad) |
| undetermined (a required clause could not be decided) | CAV-3, BHQ-1, BS-1, QH-2; targeted additions CTL-1, QH-3 (five long-record packets supported by the complete assessed uncertainty; packet 2's forward prediction not decided) |
| negative | NEG-1 (no clean echo train in the E0 records) |
| untested | UNT-2 (modal shifts vs BH overtones: undefined, not zero) |
| limitation | LIM-1 (inconclusive library entries, display only) |

What blocks each undetermined claim, and what was tried, is in [HANDOFF.md](HANDOFF.md) §6. Targeted additions are
recomputed with the library's own production code into `../signatures/runs` (not tracked) and are kept apart from
the frozen version-1 library: they never change a version-1 entry.

## Files

| File | Content |
|---|---|
| `atlas.json` | per-entry summary, claims with inputs (file + SHA-256), calculation, numbers, clauses with evidence basis, scope, staleness report |
| `atlas_entries.csv` | the per-entry summary as a table |
| `CLAIMS.md` | the claim table (generated) |
| `figures/fig1_residuals.png` | residual observables of all 16 entries (fine level), the indicator \|r_m − r_f\| (not an uncertainty), causal onset |
| `figures/fig2_modes_complex_plane.png` | verified poles vs late time-domain components (with their evidence) |
| `figures/fig3_cavity.png` | loop modulus and first-order cavity damping |
| `figures/fig4_late_spectra.png` | late-window spectra with verified pole positions |
| `figures/fig5_qh.png` | QH packets, hierarchy shift, loop recurrence |
| `figures/fig6_bs.png` | BS: removed BH ringing, prompt modification |
| `figures/fig7_trends.png` | parameter trends at the sampled points |
| `figures/fig8_controls.png` | targeted: poles and amplitudes for σ = 3, 5 M and observer r* = 120 M vs E0 |
| `figures/fig9_qh_long.png` | targeted: QH E_Pl M = 10^8 to 1000 M, packets, per-packet support and the loop prediction |
| `figures/figures_status.json` | the outcome of each figure (drawn, drawn from stale input, or replaced by the reasons it is not drawn) and the SHA-256 of its inputs |
| [NARRATIVE.md](NARRATIVE.md) | mechanisms, undetermined and negative findings, literature |
| [HANDOFF.md](HANDOFF.md) | the closure pass: corrections, what survived, blockers, reproduction, files to review |

Per-entry measurements with every level value and uncertainty term: `../signatures/results/signatures.json`;
targeted additions: `../signatures/results/controls.json`, `unlisted_poles.json`, `qh_long_packets.json`.

## Scope

E0 only (unit left-going Gaussian, σ = 4 M, r*_s = 55 M, r*_o = 95 M, record 520 M); axial l = 2; three or four
discrete points per family (nothing is claimed between them); each model's own scope (GS axial thin-shell subclass; WH
thin-shell Schwarzschild wormhole, not Damour–Solodukhin; BS fixed-background axial test field; QH reflection
prescription with γ = 1, not a spacetime, with no complex-frequency mode spectrum computed or defined). Object poles
are intrinsic, but observed components and classifications can depend on excitation, observer and record length, and
amplitudes depend on both the object and the experiment: at the four B0 points the late residual amplitude scales by
×0.52–1.63 for σ = 3–5 M while the GS and WH object poles agree with E0 within their uncertainty (CTL-1, those points
and experiments only). This sparse, noise-free atlas does not support claims of unique family identification or of
detector observability.
