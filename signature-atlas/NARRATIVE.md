# What the version-1 responses show, and why

All statements are about experiment E0 (unit left-going Gaussian, σ = 4 M, from r* = 55 M, observed at
r* = 95 M, record 520 M), axial l = 2, G = c = M = 1, at the library's sampled points of each family (nothing is
claimed between them). Amplitudes are over A_ref = 0.6220, the BH prompt peak. A *floor* is the pointwise numerical
uncertainty of a residual: refinement over three levels (matched BH reference, no ECO/BH error cancellation
credited), the library's 26 systematic controls re-run and applied as actual waveforms, and interpolation. It is a
Richardson-type estimate, not a bound; a floor with a term not assessed is labelled REFINEMENT_ONLY or UNQUANTIFIED
and supports no positive finding. Where a refinement ladder is NON_ASYMPTOTIC its level spread is a descriptive
finite-resolution comparison, never an uncertainty, and the quantity is decided on each refinement level. No rigorous
error bound is claimed. "Not recovered above A_thr" means the extraction did not find the component and
an injected one of amplitude A_thr would have been recovered in the same window; it never means "absent". Claim ids
refer to [CLAIMS.md](CLAIMS.md) (rules `signature-rules/6`); their statuses are in [README.md](README.md).
The wormhole entries use the corrected throat junction of 2026-12-18 (§3); the atlas made with the earlier one is
kept at the tag `wh-junction-yxm-historical`.

## 1. After the prompt response, the BH ringing enters the GS, WH and BS residuals as subtracted reference signal

In every accepted GS, WH and BS entry the late residual (ECO − BH) contains the Schwarzschild l = 2, n = 0 mode
0.37367 − 0.08896i. Compared as a complex amplitude at 190 M (sign and phase), it is minus the BH reference's own
ringing (|a| = 3.04e-2 A_ref) to 2.2e-6 relative or better at GS 0.40, 0.44, 0.47 and the three BS points, with
3x its uncertainty below the 1e-3 tolerance (at GS 0.40–0.47 on each refinement level against the method and control
terms: the residual's a(190) ladders there are NON_ASYMPTOTIC, so their level spread is descriptive, not an
uncertainty). At GS 0.49 and the four WH points the measured ratio is also −1 within 3.1e-5, but three times the
uncertainty of the comparison (its method term, 3.7e-4 to 2.9e-3 of |a|; refinement 3.2e-9 A_ref at the WH points,
while GS 0.49 is decided on each refinement level; the controls add ≤ 3.9e-10 A_ref) exceeds the tolerance (at WH 2.05
by 10%), so the comparison is uninformative there (BHQ-1 UNDETERMINED). In the total ECO signal of every
one of these entries no stable component at the BH frequency is recovered above the injection threshold A_thr
(1e-6 to 1e-2 of the BH's own |a(190)|, bracketed, in each entry's own realized window).

This is consistent with the picture of Mark et al. (2017, arXiv:1706.06155) for a reflecting boundary in a
Schwarzschild exterior. There the early waveform is the BH waveform, ringing at the BH frequencies, until the
reflections return (their §III D). The BH quasinormal frequencies are poles of the BH Green's function but not of the
full one, because the poles of its two terms cancel (§IV A). That paper treats a test scalar field with a fixed
reflection coefficient, so it is used here for interpretation, not as a derivation for these models; the statement
above rests on the measurements. In GS and WH the response looks BH-like until reflections from inside the
photon-sphere barrier return, and after that the object's own poles carry the signal; in the residual the BH mode then
appears with the opposite sign. BS has neither a photon sphere nor a reflecting interface: its response departs from
the BH's already in the prompt window (§4), and after 190 M no damped component of its own is recovered above A_thr.
Two consequences for the atlas: (i) a BH-like component in a late residual is not an ECO
feature: it is kept as its own category (`subtracted_bh_mode`) and never listed as an ECO pole; (ii) for low-Q
gravastars the late spectral peak blends the gravastar pole and this subtracted ringing (GS 0.40: peak at 0.385,
between 0.450 and 0.374), which only the time-domain decomposition separates.

QH is not part of this comparison, and the way its record is stored (the BH signal plus a correction) is no
evidence about its total signal. What is measured concerns a finite window. Over 100–198 M, the correction's RMS is
below its assessed RMS numerical floor (pre-onset test NOT_RAISED at every accepted QH point; 198 M is the correction's
causal onset t_c(8)). That is a statement about the RMS over the window, not about each sample. The correction first
reaches 1e-6 A_ref at 282.5, 319.3 and 356.1 M for E_Pl M = 10^8, 10^10 and 10^12, a crossing
measured on every refinement level with its threshold above the floor. Until then the QH total equals the BH waveform
to better than 1e-6 A_ref, so its late signal from 190 M to that time is the BH ringdown to that accuracy. The BH's
n = 0 ringing is 3.0e-2 A_ref at 190 M; at its damping rate it is about 8e-6 A_ref at 282.5 M and reaches 1e-6 A_ref
near 306 M, so at 10^10 and 10^12 this window holds the BH ringing down to that level. No mode is extracted from
the QH total, so nothing is said about whether a component at the BH frequency persists or cancels after the
correction arrives. The cancellation argument of Mark et al. would need this reflectivity continued to complex
frequency; this implementation gives it on the real axis through |ω| and has no validated continuation, so that
argument is not carried over (BHQ-1 caveats).

## 2. Gravastar: one trapped cavity pole whose lifetime grows toward M/a = 1/2

The gravastar shell sits at a = M/C = 2.5 M down to 2.04 M, inside the photon-sphere barrier; the regular de Sitter
centre reflects totally on the exported grid. The cavity between centre and barrier leaks only through the barrier,
so the loop modulus is |L| = |R_barrier|. The dominant stable damped exponential of every accepted late residual
(matrix pencil over start, window-end, decimation and rank variants and all levels) is matched one-to-one to the
library's verified gravastar pole and agrees with it within 3x the combined uncertainty, separately in Re and Im
(largest difference 2.2e-6, at most 0.80 of the combined sigma; GS-1). With increasing compactness the pole moves to
lower frequency (0.450 → 0.337), further below the barrier top where the barrier reflects more (|L| = 0.41 → 0.90),
and the round trip lengthens (τ_loop = 9.0 → 28.3 M). Less leakage per round trip and a longer round trip both
lengthen the lifetime: decay time 9.0, 15.7, 40.0 and 285 M at M/a = 0.40, 0.44, 0.47, 0.49, each step beyond 3x the
combined uncertainty (GS-2). Against the BH n = 0 decay time (11.2 M) the pole lives 0.8, 1.4, 3.6 and 25 times as
long. The first 1e-3 A_ref crossing of the residual is at 141.5–155.5 M, after the shell's causal onset t_c(8)
(118.5–129.5 M).

The cavity picture is tested in two ways. For the Q = 48 pole at 0.49 the first-order estimate ln|L|/τ_loop gives the
damping to 0.65% and the resonance phase to 7e-4 rad, evaluated directly at the pole's Re(ω) (CAV-1, CAV-2). The exact
loop condition L(ω_n) = 1, with L continued analytically to complex frequency, holds at 0.47 and 0.49 (Newton root
within 3x the pole's sigma plus the continuation spread; CAV-3, with the wormhole poles of §3). At 0.40 and 0.44
(Q = 2.0 and 3.5) it is untested. Of the three continuations of L, the one that starts 1.5 times further out (at 81
and 142 M) lets start errors grow by up to e^18, and its Newton steps settle at a noise level around the 1e-8 below
which an iteration counts as converged: the largest of its last six steps is 4.0e-8 at 0.40 and 2.6e-8 at 0.44, while
the other two continuations stall below 1.1e-10. At 0.47 the same continuation converges, with its largest step at
9.2e-9. Until this pass the test accepted the first step below 1e-8 that no longer halved, so at 0.40 one step
decided: the run before the wormhole correction found that continuation NOT_CONVERGED, and the first run after it,
with GS 0.40's inputs equal to roundoff, accepted a step of 9.8e-9. The amended test (signature-rules/6) requires each
of the last 6 of 16 steps to lie below the criterion, whose value is unchanged.

This is the axial behaviour Pani et al. (2009) describe for thin-shell gravastars, whose axial modes become long-lived
as the shell approaches the would-be horizon; no tabulated value of that paper was compared (as in the library). The
late windows at 0.47 and 0.49 also hold stable components that are not in the (non-exhaustive) verified list. Seeded
into the library's own pole condition and root solver (targeted addition, UNL-1), they converge to
0.5631574 − 0.2091502i and 0.5004355 − 0.0868511i (VERIFIED_BY_VARIATION), within 3x the combined uncertainty of the
time-domain values (for Re at 0.47 on each refinement level against the other terms: that ladder is NON_ASYMPTOTIC):
second, strongly damped gravastar poles (Q ≈ 1.35 and 2.9).

## 3. Thin-shell wormhole: a nearly transparent throat, one cavity across the throat, no clean echo train

The throat (r0 = 2.0005–2.05 M) lies deep inside the photon-sphere barrier of each side. The library's throat junction
is that of a perfect-fluid shell, Λ = −2(r0 − 2M)/r0² (`../response-library/docs/JUNCTION.md`, which states its
assumptions and conventions; the earlier records used +2(r0 − M)/r0² and are kept at the tag
`wh-junction-yxm-historical`). This throat reflects little (|r| = 0.001–0.04 at the lowest pole), so waves cross it
and are trapped between the barriers on its two sides: one cavity, whose poles alternate in parity (even, odd, even,
…) instead of forming the even/odd doublets of a strongly reflecting throat. Odd perturbations vanish at the throat
and do not involve Λ, so the odd poles are those of the earlier records (to 4e-15); every even pole moved, the lowest
to lower frequency and a longer life.

The late residual is a superposition of several stable poles. Every verified pole matched one-to-one to a stable late
component whose comparison decides (13 matches) agrees with its complex-plane root within 3x the combined uncertainty
in Re and in Im (largest difference 2.3e-6, in Re, for the odd 0.5319 − 0.1411i at r0/M = 2.02; for Im of the even
0.1781 − 7.5e-6i at 2.005 and Re of the even 0.4815 − 0.1097i at 2.05 on each refinement level against the other
terms, those ladders being NON_ASYMPTOTIC). Two more matches decide nothing, so WH-1 is UNDETERMINED. At r0/M = 2.0005
the lowest even pole, 0.1218677 − 2.46e-7i (Q = 2.5e5), is matched by a component 3.7e-9 away, but the pole's
numerical spread is unknown (UNQUANTIFIED in the library: its variants agree with it to roundoff), and an unknown term
is never zero. At 2.02 the match of the lowest even pole (Q = 1034) changes with resolution (Re difference −8.3e-9,
−3.3e-10 and −2.2e-11 on the three levels, against a combined sigma of 2.3e-9). One verified pole is not recovered,
the odd 0.561 − 0.230i (Q = 1.2) at r0/M = 2.05: an injected pole there is recovered at 0.0032 A_ref and not at
0.001 A_ref, so it is not recovered above 0.0032 A_ref. It is an unobserved component, and nothing is said about why
it is unseen.

No clean echo train forms. At r0/M = 2.0005, where several poles of comparable amplitude coexist (0.454, 0.389 and
0.523, at 0.09, 0.08 and 0.05 A_ref), the late envelope rises and falls: the pulse search finds three separated maxima
(242, 327 and 419 M, FWHM 59–76 M), which are not pulse-like. At 2.005, 2.02 and 2.05 it finds one separated maximum
(200–224 M, FWHM 51–85 M). Under our criteria there is no clean separated echo train in these sampled E0 records
(NEG-1). The first resolved residual (1e-3 A_ref) comes at 158–205 M, after the throat's causal onset t_c(8)
(128.7–147.2 M) and later than with the earlier, strongly reflecting throat (151–170 M), as expected when the strong
reflection comes from the barrier on the far side instead of from the throat.

For every verified WH pole with Q ≥ 10 (nine; the lowest even pole of 2.0005, UNQUANTIFIED, is not among them) the
damping equals the leakage per round trip, ln|L|/τ_loop with τ_loop = 30–86 M, to 3.3% (CAV-1), and the resonance
phase is a multiple of 2π, with a largest residual of −0.021 rad (CAV-2). The earlier CAV-2 failure, at WH 2.0005, Mω = 0.389, Q = 18.5 (phase
residual −0.159 rad against the 0.1 rad tolerance), was at an odd pole that the correction leaves unchanged. That pole
now passes (−0.0044 rad) because the loop function it is tested with changed: with the throat nearly transparent, the
estimate of the neglected higher-order terms there fell from 0.14 rad to 3.3e-5 rad. The exact loop condition holds at
11 of the 15 verified WH poles. At the four others, all of low Q (WH 2.005 at Mω = 0.474, Q = 3.9; WH 2.05 at 0.411,
0.482 and 0.561, Q = 7.0, 2.2 and 1.2), the continuation that starts 1.5 times further out reaches only a noise level
near the convergence criterion, so the condition is untested there (CAV-3, §2).

As the throat approaches 2M the cavity lengthens and the lowest even pole sits further below the barrier top (|L| =
0.976, 0.996 and 0.9997 at r0/M = 2.05, 2.02 and 2.005), so it lives longer: in the library its decay time is 1242,
8866 and 1.33e5 M at 2.05, 2.02 and 2.005, and 4.1e6 M at 2.0005, where its numerical spread is unknown
(UNQUANTIFIED). In the E0 residuals this pole is a stable component at all four points, but the trend claim (WH-2) is
UNDETERMINED: the slowest stable cavity pole is not determined at 2.0005 and 2.02 (the two undecided matches above),
so none of the three steps can be tested. Where it is determined (2.005 and 2.05) it is that even pole, and inside the
310 M fit window it decays by 0.0023 and 0.25 e-folds: the record shows its frequency and damping, not the decay
itself.

Stable components missing from the verified list (UNL-1): at r0/M = 2.0005, 0.4540561 − 0.0351114i and
0.5982056 − 0.1120113i satisfy the even-parity condition and 0.5232682 − 0.0715154i the odd one; at 2.005,
0.5542567 − 0.1240111i the even one. Each is a root of one parity only and agrees with its time-domain component
within 3x the complete uncertainty (largest difference 2.1e-5, in Im of 0.5982). Seeded at 0.4541 (2.0005) and at
0.5543 (2.005), the odd-parity solver converges to other odd roots, 0.5232682 − 0.0715154i (0.078 away, the unlisted
odd component) and the listed 0.4736516 − 0.0603588i (0.10 away): other poles of that parity, not roots at the
components (recorded, not used). They continue the alternating sequence above the listed poles: at 2.0005 the poles
run even 0.122, odd 0.228, even 0.317, odd 0.389, even 0.454, odd 0.523, even 0.598. All six unlisted GS and WH
components are therefore roots of the library's pole conditions (UNL-1, internal consistency). We found no published
poles for this throat (search of 2026-12-19, response-library/docs/JUNCTION.md, "Relation to earlier work"; a search
is not proof of absence): the library's comparison with Yang–Xia–Miao (2025) checks its exterior solver with their
coefficient only, and Damour–Solodukhin and Qian et al. describe a different wormhole and are not used.

## 4. Mini boson star: a stellar prompt response, after which the residual is the removed BH ringdown

The mini boson stars have no photon sphere and no sharp interface. Their axial response differs from the BH's already
in the prompt window (residual peak 0.469, 0.412, 0.378 A_ref for σ_c = 0.18, 0.22, 0.25; first 1e-3 crossing at
115.4–120.8 M, before any reflection from an interior could matter, because the background departs from
Schwarzschild over the whole star). After 190 M the residual is minus the BH signal to 99.2% of its energy (zero-lag
BH fraction f_0 = 0.992, BH_DEFICIT confirmed), its n = 0 component is minus the BH's to 1.5e-7 relative, and the star
keeps 8.8–9.2% of the BH's late norm. No damped component is recovered above A_thr = 1e-8 to 3.2e-8 A_ref at three test
poles (0.25 − 0.01i, 0.35 − 0.03i, 0.5 − 0.08i).

What is not settled: after the stable poles are removed, the late residual keeps a resolved oscillatory remainder
(0.13–0.24% rms of the late residual, largest just after 190 M) that no stable pole models. "The only oscillatory late
component is the Schwarzschild mode" is therefore neither shown nor refuted, the STELLAR_RESPONSE class stays
UNDETERMINED, each BS entry's computed class is INCONCLUSIVE and BS-1 is UNDETERMINED. This matches the library's
withdrawal of the baseline BS poles (matching artefacts) but does not by itself show that the star has no late
structure of its own. The BS waveform has no independent-method check (library gap), and the perturbation is a
fixed-background axial test field, not the coupled polar system.

## 5. Quantum-horizon prescription: a delayed copy, set by the reflectivity's phase

The OWA reflectivity has |R_QH| = e^{−4π|Mω|}, independent of E_Pl M, and phase 8ω ln(E_Pl M/γ) plus E_Pl M-independent
terms, with γ = 1 fixed in this implementation. With the Schwarzschild barrier the loop keeps |R_b R_QH| = 0.0105,
0.0065 and 0.0037 of the amplitude per round trip at Mω = 0.35, 0.375 and 0.40, with τ_loop ≈ 168, 205 and 242 M at
Mω = 0.375 for E_Pl M = 10^8, 10^10, 10^12. The correction is one packet of 1.0986e-3 A_ref (crest; analytic envelope
1.1145e-3) at 324.7, 361.5 and 398.4 M. Shifted by 8 ln(E2/E1) = 36.8414 M the packets of consecutive accepted values
coincide to a relative mismatch of 6.1e-7 (10^8 → 10^10) and 9.0e-8 (10^10 → 10^12) on every level; the measured delay
is 36.84135 M, 1.4–1.5e-5 M from the prediction. Its uncertainty has a refinement term (3e-12 M), a systematic-controls
term (each record's control waveforms applied to that record alone, 5e-7 M), a method term (1.9e-4 M: the window
enlarged from ±60 to ±100 M in 0.25 M steps, a log-parabolic peak, a normalized cross-correlation, a phase-factor
fit, and the estimator's error on an exact copy) and an interpolation term (zero on the native grid); three times its
total stays below the 1e-3 M tolerance, and the mismatch plus its own terms stays below 1e-6 against 1e-5 (QH-1). The statement
is about the first packet in its ±60 M window: cutting the window to ±40 M biases the delay by 6.5e-3 M, and over
±100 M the mismatch grows to 1.2e-5 as later content enters. Within the prescription E_Pl M therefore acts as a pure time delay; this is a property
of the implemented reflectivity, not an independent physical result.

At 10^8 a second packet (485.2 M, amplitude ratio 0.0099) arrives before the record ends. The loop L = R_b R_QH,
applied to the record before the valley alone, reproduces it to a largest mismatch of 0.029 of max|c| on every level.
Its peak-time shift is 0.14 M on each refinement level, ± 0.17 M from the other terms, its ladder being
NON_ASYMPTOTIC. That mismatch is almost entirely the first packet's own tail inside the comparison window, which the
loop prediction does not contain. Starting the window 2.5 M earlier raises it to 0.052, so against the 0.05 tolerance
the forward prediction is not decided (QH-2). The construction identity c − L∗c leaves 1.9% of the second packet, a
check of the construction rather than a prediction. Each round trip reddens a packet, because |R_QH| falls with frequency. The E0
classes are INCONCLUSIVE: whether the loop admits a long-lived pole on the packet band cannot be decided (the
first-order Q there is 5.9–9.3, outside the expansion's validity domain, and this implementation has no validated
complex-frequency continuation of the prescription, which it gives on the real axis through |ω|), so neither
TRAPPED_RESONANCE nor WEAK_DELAYED_CORRECTION is decided (QH-2 UNDETERMINED). Two packets
give one spacing and no regularity test. All QH agreements are with the prescription the library implements (internal
consistency), not with an independent physical model.

Recorded to 1000 M (targeted addition, E_Pl M = 10^8 only, QH-3), the correction is searched for packets from its
causal onset (198 M) to 985 M; the last 15 M of the record are its edge zone, excluded once ([VALIDATION.md](VALIDATION.md) §4). It has five
envelope packets, all supported: over one carrier period around each packet's peak the crest exceeds K_FLOOR times the complete assessed
local uncertainty there (refinement; nine construction controls; start condition; the library's independent causal
solver at its finest step; interpolation; the pre-onset non-causal floor of the frequency-domain construction, the
largest local term of packets 4 and 5). The amplitudes, times, spacings and ratios carry the same terms except that
floor, plus a method term (envelope and window variants):

| packet | peak time (M) | amplitude (A_ref, analytic envelope) | ratio to previous | peak / local uncertainty |
|---|---|---|---|---|
| 1 | 324.70 | 1.1145e-3 ± 3.0e-8 | – | 1.3e4 |
| 2 | 484.92 | 1.107e-5 ± 3.2e-8 | 0.00994 | 1.6e4 |
| 3 | 635.24 | 3.20e-7 ± 3.4e-9 | 0.0289 | 8.5e3 |
| 4 | 783.42 | 2.38e-8 ± 6.7e-11 | 0.0742 | 1.8e3 |
| 5 | 932.12 | 3.40e-9 ± 3.1e-11 | 0.143 | 276 |

The spacings are 160.2 ± 0.15, 150.3 ± 0.34, 148.2 ± 0.47 and 148.7 ± 0.88 M (their ladders, like packet 1's
amplitude and packet 2's ratio, are NON_ASYMPTOTIC: each value is the same on the three refinement levels to the digits
shown and ± holds the other terms only); the ratio per round trip grows because
the Boltzmann factor removes high frequencies first and each packet is redder than the last. Packets 3–5 are
predicted from the earlier record alone by the loop: forward prediction within 0.05 of max|c| on every level,
including the construction-control sensitivity and the comparison-window edge term. Packet 2's prediction is not
decided, for the reason given above for E0: the first packet's tail lies in its window (0.0289 + 0.0228 > 0.05). That
is QH-3's one open criterion, so QH-3 is UNDETERMINED; it is not a failed prediction. The E0 waveform classes are not
applied to this targeted record. A single record could satisfy a waveform classification, but this one leaves that
criterion open, and one record at one parameter point says nothing about other E_Pl M, γ or sources. The identity
c = c_1 + L∗c is reported separately.

The construction matters here. The outgoing solution is started as a plane wave at x_R, and that plane reflects
weakly, so every packet acquires copies about 2(x_R − 95) M and 2x_R + τ_b later. The production long record uses
x_R = 600 with the Jost data computed at the reconstruction's own FFT nodes (π/dω = 2294 M, alias guard
2x_R + 200 < π/dω), so those copies fall beyond the record. The artefact controls show what this avoids: with x_R = 200 (the library's
production value) the difference from the x_R = 600 record has maxima at 531.7 and 732.3 M (predicted 534.7 M and
724.7 M + τ_b, τ_b ≈ 7.6 M), the second 44 times the production envelope at that time, and it reaches 0.03, 0.66, 10.5
and 1.5 of the crests of packets 2–5; with x_R = 300 the maxima move to 731.6 and 932.3 M and reach 0.34, 6.4 and 33 of
the crests of packets 3–5. Packet 1 is untouched (≤ 2e-9). These controls are descriptive and enter no budget. On
the library's default frequency grid
(π/dω = 883 M) the x_R = 600 copies fold back into the record (up to 5% of packet 5's crest); that record is kept only
as a descriptive aliasing demonstration. Inside E0 the same start-plane effect is the library's own `QH_RADIUS300`
control, already in the QH floors.

## 6. What differs between the families (within E0)

| Feature | GS | WH | BS | QH |
|---|---|---|---|---|
| computed class (accepted points) | TRAPPED_RESONANCE ×4 | TRAPPED_RESONANCE ×4 | INCONCLUSIVE ×3 | INCONCLUSIVE ×3 |
| late residual (ECO − BH) after 190 M | one dominant cavity pole | several long-lived poles (beats at r0/M = 2.0005) | the removed BH ringdown and an unmodelled remainder | delayed packet(s) |
| modal content of the late residual | the gravastar pole (and a second, strongly damped one at 0.47 and 0.49) | cavity poles of alternating parity, barrier to barrier through the throat | no damped component above A_thr at three test poles | none computed (no validated complex-frequency continuation) |
| total signal: BH n = 0 component after 190 M | not recovered above A_thr | not recovered above A_thr | not recovered above A_thr | not extracted; the total equals the BH waveform to < 1e-6 A_ref until 282–356 M |
| late residual peak / A_ref | 0.052–0.18 | 0.071–0.075 | 0.030 (removed BH ringing) | 1.1e-3 |
| first resolved residual (1e-3 A_ref) | 141.5–155.5 M | 158.0–205.0 M | 115.4–120.8 M | 321.1–394.8 M |
| parameter enters as | pole frequency and lifetime | frequencies and lifetimes of the even poles (slowest-pole trend undetermined, WH-2) | prompt amplitude | delay only |

These are differences between the noise-free responses of four specific models at three or four sampled points each,
for one source and one observer. They do not establish that a family can be identified uniquely from a signal, nor
that any of these differences is observable in a detector: nothing is claimed between the sampled points, for other
sources or observers beyond the three controls of §8, with noise, or about parameter estimation. Those questions
belong to the later stages ([`../distinguishability`](../distinguishability) for stage 5).

## 7. What these records cannot establish

* No clean separated echo train, under the criteria of NEG-1, in any accepted E0 record at the sampled points (a
  completed packet search on all three levels against quantified floors). In GS and WH the round trip (9–28 M and
  30–86 M) is comparable with the packet duration, so reflections overlap into trapped ringing; in QH at most two
  packets fit in 520 M. Further QH packets appear only after the E0 record ends (QH-3), so an E0-length record cannot
  distinguish "QH" from "a single delayed correction" by repetition.
* Modal shifts relative to BH overtones are undefined (no branch proof), not zero (UNT-2).
* Object poles are intrinsic, but observed components and classifications can depend on excitation, observer and
  record length; amplitudes depend on both the object and the experiment. The controls cover the four B0 points and
  three experiments only (CTL-1); the edge points (GS 0.49, WH 2.0005), the QH hierarchy identity under other sources
  and the long records of other QH points were not re-run.
* The pole lists (library plus UNL-1) are not exhaustive. Several statements are undetermined rather than negative:
  WH-1 (the matches of the lowest even poles at r0/M = 2.0005 and 2.02) and WH-2 (the slowest cavity pole at those two
  points); CAV-3 at six low-Q poles (GS 0.40 and 0.44, one WH 2.005 and three WH 2.05 poles), where one continuation
  of the loop function does not converge below the criterion (§2); BHQ-1 at GS 0.49 and the WH points; BS-1; QH-2;
  QH-3 (packet 2's forward prediction); and, in CTL-1, the BS/QH class comparisons, the WH class at σ = 3 M and the
  new WH component. [VALIDATION.md](VALIDATION.md) §5 gives the calculations attempted.

## 8. Targeted additions (not version 1)

All three were recomputed with the library's own production code and are kept apart from the version-1 library
(`../signatures/runs`, untracked; results in `../signatures/results`).

* **Source width and observer (CTL-1).** At GS 0.44, WH 2.005, BS 0.22 and QH 10^10 the experiments σ = 3 M, σ = 5 M
  and observer r* = 120 M (compared at retarded time t − 25 M) were re-run, each with the library's 26 systematic
  control jobs, so every control record has complete late-window floors. The GS pole is unchanged in all three
  (relative change ≤ 3.8e-9); the five WH object poles of r0/M = 2.005 (its four listed poles and the unlisted
  0.5543 − 0.1240i) are unchanged within 3x the combined uncertainty in Re and Im (relative change ≤ 1.9e-7; 4.9e-5
  for the strongly damped 0.5543 − 0.1240i at σ = 5; for Im of the slowest, 0.1781 − 7.5e-6i, on each refinement level
  against the other terms, its ladders being NON_ASYMPTOTIC). At σ = 3 one new WH object component appears,
  0.6439 − 0.1948i. Whether E0 would have recovered it is not decided: its expected E0 amplitude needs the excitation
  ratio at a frequency above every matched object pole (Re(ω²) = 0.377 against 0.032–0.292), where no measurement
  brackets it. The GS class is unchanged in all three controls and the WH class at σ = 5 and at the observer. At σ = 3
  the WH control is INCONCLUSIVE: its pulse search found a maximum (496.3 M) where the floor is unknown
  (492.2–504.8 M, the BH reference's refinement term being UNQUANTIFIED there), so the echo-train and onset criteria
  were not run and TRAPPED_RESONANCE is undetermined. That control and the BS and QH classes, which are INCONCLUSIVE
  in E0 and in every control, compare nothing, and CTL-1 is UNDETERMINED. The BS late residual remains the removed BH
  ringdown (BH_DEFICIT confirmed, f_0 = 0.976–0.997), and the only oscillatory late component recovered in its
  controls is the subtracted Schwarzschild mode, a property of the reference and not a BS pole. Descriptively, the
  late residual amplitude scales by ×1.25–1.63 (σ = 3), ×0.52–0.67 (σ = 5) and ×0.98–0.99 (observer).
* **QH timing under the controls, and what the hierarchy delay does not show.** The analytic-envelope peak of the
  first QH packet moves by −0.73 M (σ = 3), +0.31 M (σ = 5) and +0.06 M (observer), and its carrier moves from Mω = 0.376
  to 0.388 and 0.363: a narrower pulse has a bluer packet, and the reflection delay depends on frequency. (The time of
  the largest |c| sample moves by up to 0.80 M differently, because it depends on the carrier phase under the
  envelope.) In this implementation γ = 1 is fixed and the phase depends only on E_Pl M/γ, so a delay could at most
  inform E_Pl M/γ; absolute timing depends on the source and on the propagation and observer conventions. The 0.73 M
  shift corresponds to 0.09 in ln(E_Pl M), a 9.6% change of E_Pl M at fixed physics. None of this is a
  parameter-estimation accuracy demonstration or a statement about observability.
* **Unlisted poles (UNL-1)**, see §2 and §3.
* **QH packets to 1000 M (QH-3)**, see §5.
