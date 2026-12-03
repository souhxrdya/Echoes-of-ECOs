# What the version-1 responses show, and why

All statements are about experiment E0 (unit left-going Gaussian, σ = 4 M, from r* = 55 M, observed at
r* = 95 M, 520 M), axial l = 2, G = c = M = 1, at the library's four points per family. Amplitudes are
over A_ref = 0.6220, the BH prompt peak. "Floor" is the residual's numerical estimate (three levels,
matched BH reference, no error cancellation credited, library controls added); it is a Richardson-type
estimate, not a bound. Claim ids refer to [CLAIMS.md](CLAIMS.md).

## 1. One common fact: after the prompt response, no ECO rings like the black hole

In every accepted GS, WH and BS entry the late residual (ECO − BH) contains the Schwarzschild fundamental
mode 0.37367 − 0.08896i with exactly the amplitude of the BH reference's own ringing (3.043e-2 A_ref at
190 M, equal to 1e-3), and the total ECO signal has no stable component at that frequency (BHQ-1). The BH
quasinormal mode is a pole of the BH Green's function, not of the ECO's: the prompt ECO response looks
BH-like only until reflections from inside the photon-sphere barrier return, and after that the ECO's own
poles (or, for BS, nothing) carry the signal. In the residual the BH mode therefore appears with the BH's
amplitude and the opposite sign. Two consequences for the atlas: (i) a BH-like component in a late residual is
not an ECO feature, and is removed from every "ECO pole" list here (rule `BH_QNM_LIKE_REL`); (ii) for low-Q
gravastars the late spectral peak is a blend of the gravastar pole and this subtracted BH ringing (GS 0.40:
peak at 0.385 between 0.450 and 0.374), which only the time-domain decomposition separates.

QH is different by construction: its record is the BH signal plus a stored correction, so it keeps the BH
ringing and adds delayed packets.

## 2. Gravastar: one trapped cavity pole whose lifetime grows toward M/a = 1/2

The gravastar shell sits at a = M/C = 2.5 M down to 2.04 M, inside the photon-sphere barrier; the regular
de Sitter centre reflects totally (|R_interface| = 1 to 1e-15 on the exported grid). The cavity between
centre and barrier leaks only through the barrier, so the loop modulus is |L| = |R_barrier|. The late
residual of every accepted point is, to a relative fit residual of 1e-9, the sum of one gravastar pole and
the subtracted BH mode; the time-domain pole equals the library's complex-plane root within its combined
uncertainty (difference ≤ 2.2e-6, GS-1). With increasing compactness the shell sinks deeper (round trip
τ_loop at the pole 9.0 → 28.3 M) and the pole moves to lower frequency (0.450 → 0.337), further below the
barrier top where the barrier reflects more (|L| = 0.41 → 0.90). Less leakage per round trip and a longer
round trip both lengthen the lifetime: decay time 9.0, 15.7, 40.0 and 285 M at M/a = 0.40, 0.44, 0.47, 0.49
(GS-2). For the Q = 48 pole at 0.49 the first-order cavity estimate ln|L|/τ_loop gives the damping to 0.7%
and the resonance phase to 0.001 rad (CAV-1, CAV-2). At 0.40 and 0.44 the pole decays as fast as the BH
ringing (short-lived "trapped" class); at 0.47 and 0.49 it lives 3.6 and 25 times longer. The residual
appears after the causal onset t_c(8) of the shell (first 1e-3 A_ref crossing 141–156 M vs t_c(8) 119–129 M);
the pre-onset residual is below its floor at every point.

This is the axial behaviour Pani et al. (2009) describe for thin-shell gravastars, whose axial modes become
long-lived as the shell approaches the would-be horizon; no tabulated value of that paper was compared (as
in the library). At M/a = 0.49 the late window also holds a stable component 0.500 − 0.087i that is not in
the (non-exhaustive) verified list; it is not verified as a pole (low Q, outside the first-order cavity test).

## 3. Thin-shell wormhole: long-lived even/odd doublets, not echoes

The throat (r0 = 2.0005–2.05 M) lies deep inside the photon-sphere barrier of each side, so waves are trapped
between the two barriers and partly reflected by the δ-throat (Λ = 2(r0 − M)/r0²). The late residual is a
superposition of several stable poles; every verified pole still excited after 190 M is recovered in the
time domain within 6e-8 of its complex-plane root, including the Q = 14,000 pole 0.18692 − 6.6e-6i at
r0/M = 2.0005 (WH-1). Poles with |Im ω| ≥ 0.13 have decayed before 190 M and are not seen. The beating
of the even/odd pairs makes the late envelope rise and fall (maxima 63–235 M apart), but these maxima are not
pulse-like (envelope widths 40–110 M) and their spacing is not stable, so they are beats, not echoes. For
every WH pole with Q ≥ 10 the damping equals the leakage per round trip to 5% (CAV-1); the resonance phase
holds for all but one (WH 2.0005, Q = 18.5, 0.17 rad, where τ_loop changes rapidly between doublets; CAV-2 is
reported as not established rather than re-tuned). As the throat approaches 2M the cavity lengthens and the
lowest resonances sit further below the barrier top (|L| → 0.9995), so the slowest decay time grows from 170 M
(2.05) to 754, 7.2e3 and 1.5e5 M (2.02, 2.005, 2.0005) (WH-2): the record shows frequencies and damping
rates, not the decay itself, and the lines of the slowest poles are window-limited in any 310 M spectrum.
The only benchmark used for this geometry is the library's (Yang–Xia–Miao 2025); Damour–Solodukhin and
Qian et al. describe a different wormhole and are not used.

## 4. Mini boson star: a stellar response, and then the BH ringing is missing

The mini boson stars have no photon sphere and no sharp interface. Their axial response differs from the BH's
already in the prompt window (residual peak 0.47, 0.41, 0.38 A_ref for σ_c = 0.18, 0.22, 0.25; onset of the
1e-3 residual at 115–121 M, before any reflection from an interior could matter, because the background
departs from Schwarzschild over the whole star). After 190 M the residual is −1.00 × the BH signal to 99.2% of
its energy (zero-lag fraction f_0 = 0.992), its only stable component is the Schwarzschild mode, and the star
keeps 9% of the BH's late norm (the common tail): no long-lived stellar mode, no cavity, no echo (BS-1).
This matches the library's withdrawal of the baseline BS poles (matching artefacts). The BS waveform has no
independent-method check (library gap), and the perturbation is a fixed-background axial test field, not the
coupled polar system.

## 5. Quantum-horizon prescription: a delayed copy, set by the reflectivity's phase

The OWA reflectivity has |R_QH| = e^{−4π|Mω|} (independent of E_Pl M) and phase 8ω ln(E_Pl M) plus
E_Pl M-independent terms. With the Schwarzschild barrier this gives a loop of modulus |R_b R_QH| = 0.28 at
Mω = 0.1 and 6.5e-3 at Mω = 0.375, and a round trip τ_loop ≈ 168 M at Mω = 0.375 for E_Pl M = 10^8. The
correction is one packet of 1.1145e-3 A_ref at 324.7, 361.5 and 398.4 M for E_Pl M = 10^8, 10^10, 10^12;
shifted by 8 ln(E2/E1) = 36.8414 M the packets coincide to a relative mismatch of 6e-7 (measured delay
36.84135 M), so the hierarchy is a pure delay (QH-1). At 10^8 a second packet (ratio 0.0099) arrives before
the record ends; removing L∗c from the record leaves 2% of it, and its predicted peak time and ratio match
(QH-2): it is the next round trip, reddened (packet-weighted Mω = 0.31) because the Boltzmann factor removes
~99% of each packet. Two packets are one spacing (160 ± 13 M vs 164.5 M predicted) and no regularity test, so
the class is a weak delayed correction. The early correction (~1e-10 A_ref before 200 M) is resolution
independent but changes by 10–100% under the library's Fourier-setting controls: it is construction content,
below the floor, and no claim is made about it. All QH agreements are with the prescription the library
implements (internal consistency), not with an independent physical model.

## 6. What separates the families (within E0)

| Feature | GS | WH | BS | QH |
|---|---|---|---|---|
| late signal after 190 M | one cavity pole | several long-lived poles, beats | none of its own | delayed packet(s) |
| BH ringing in the late ECO signal | absent | absent | absent | present (construction) |
| late residual / A_ref | 0.05–0.18 | 0.06–0.10 | 0.03 (removed BH ringing) | 1.1e-3 |
| first resolved residual (1e-3 A_ref) | 141–156 M | 151–170 M | 115–121 M | 321–395 M |
| parameter enters as | pole frequency and lifetime | lifetime of the doublets | prompt amplitude | delay only |

A BH-like late ringing would point to QH or to no ECO; its absence with a single slowly decaying line points
to GS, with several very narrow lines to WH, and with nothing but the tail to BS. These are statements about
noise-free responses; whether they survive detector noise is stage 5 onward.

## 7. What these records cannot establish

* No clean echo train in any accepted entry (NEG-1): in GS and WH the round trip (9–90 M) is comparable to the
  packet duration, so reflections overlap into trapped ringing; in QH at most two packets fit in 520 M. A QH
  train test needs a record to ≈ 850 M at E_Pl M = 10^8 (third packet near 640 M, ~1e-4 of the first).
* Modal shifts relative to BH overtones are undefined (no branch proof), not zero (UNT-2).
* Source-width and observer dependence of frequencies, damping and delays was not tested (UNT-1).
* The unlisted stable components (GS 0.49: 0.500 − 0.087i; WH 2.0005: 0.475 − 0.044i, 0.523 − 0.072i) are not
  verified as poles.
* Nothing is claimed between the four sampled points of a family, beyond 520 M, or for other sources.
