# References

The papers behind the models and the numerical checks, with what each is used for. The PDFs are not distributed with
the repository.

| Paper | What it contributes | Relationship to this project |
|---|---|---|
| [Leaver 1985](https://doi.org/10.1098/rspa.1985.0119) | black-hole quasinormal modes by continued fractions | the reference values for the black-hole frequencies in stage 1 |
| [Pani et al. 2009](https://arxiv.org/abs/0909.0287) | axial and polar perturbations of thin-shell gravastars | the axial case is implemented and checked; the polar one is not |
| [Macedo et al. 2013](https://arxiv.org/abs/1307.4812) | perturbations of boson stars | the mini boson star and the published values it is checked against |
| [Yang, Xia and Miao 2025](https://doi.org/10.1140/epjc/s10052-025-14446-w) | thin-shell Schwarzschild wormhole and its quasinormal frequencies | the geometry; the printed throat coefficient is not used (below) |
| [Oshita, Wang and Afshordi 2019](https://arxiv.org/abs/1905.00464) | near-horizon reflectivity of a quantum black hole | the quantum-horizon reflection prescription |
| [Mark et al. 2017](https://arxiv.org/abs/1706.06155) | the response of an ECO from the black hole's and a reflection coefficient | the transfer formalism behind the second reconstruction of each signal |
| [Martel and Poisson 2005](https://doi.org/10.1103/PhysRevD.71.104003) | gauge-invariant perturbations of Schwarzschild | the energy flux at null infinity |
| [Damour and Solodukhin 2007](https://doi.org/10.1103/PhysRevD.76.024016) | the Damour–Solodukhin wormhole | motivation; **not** the thin-shell wormhole used here |
| [Qian et al. 2024](https://doi.org/10.1016/j.physletb.2024.138874) | late tail and echoes of Damour–Solodukhin wormholes | context; **not** a numerical benchmark for the wormhole used here |
| [Zimmerman et al. 2023](https://arxiv.org/abs/2306.11166) | very long internal travel times ("rogue echoes") | motivation and interpretation; not reproduced |

These papers treat different models, so they are not interchangeable implementations of one.

**The wormhole's throat coefficient** is that of the perfect-fluid shell. It is derived in
[`../response-library/docs/JUNCTION.md`](../response-library/docs/JUNCTION.md), which also discusses the earlier
literature on it. The coefficient printed by Yang, Xia and Miao, which the project used before its correction of
December 2026, is kept only as the historical prescription and for the comparison with their published frequencies.

The exact equations taken from each paper are cited where they are used in
[`../baseline/eco-waveform-final.ipynb`](../baseline/eco-waveform-final.ipynb). The literature the results are compared
with is cited in [`../signature-atlas/NARRATIVE.md`](../signature-atlas/NARRATIVE.md).
