# Spectra lane, experiment T1: NIR laser-line search in public NIRPS spectra (pre-registration)

Written 2026-12-11 (UTC) before any spectrum's flux was downloaded or looked at. Before writing this, only these were read:
- ESO TAP `ivoa.ObsCore` metadata (counts, dp_ids, dates, header S/N);
- the FITS headers and column layout of two ADP files (one Proxima, one HR1903).

Committed to git and sealed with OpenTimestamps as `spectra-techno-2026-12-11-a` before analysis.
Any change after the first look at flux goes in "Deviations", with date and reason; the original text stays.

Scope and novelty: `~/data/spectra/lit/technosignature-scope-2026-12-11.md`. No CW laser search in high-resolution NIR echelle spectra was found in the literature.
Honesty rule: a narrow emission line is not evidence of technology unless every natural and instrumental explanation fails. Results are labelled by verification stage.

## 1. Data

- **Instrument and products:** NIRPS (ESO 3.6 m) Phase 3 1-D products (ADP, `SPECSYS = BARYCENT`; WAVE in vacuum Å, a fixed grid of 221,629 pixels, 9660–19231 Å, R ≈ 70,000).
- **Download:** HTTP byte ranges from `dataportal.eso.org`, only these columns: WAVE (once per target), FLUX_EL, FLUX_EL_SKYSUB, ERR_EL_SKYSUB, QUAL_EL_SKYSUB, ATM_TRANSM.
  - The derived float32 products are kept; the raw columns are not kept.
  - Limits: at most 4 parallel connections, nice 15.
  - Byte-range method adapted from Skydex `lane9_fetch.py` (Rhys Sullivan).
- **Epoch selection, fixed:** `ESO INS MODE = HE`, `ESO PRO REC1 RAW1 CATG = OBJ_SKY` (fibre B on sky), header `SNR ≥ 50`.
  - Proxima: OBJECT in {Proxima, NAME Proxima Centauri, Proxima-HE}.
  - Same rule for every other target.
- **Pilot target:** Proxima Centauri (GJ 551, d = 1.302 pc).
- **Extension targets** (only if the pilot passes gate G1, §5): Barnard's Star (GJ 699), TRAPPIST-1, L 98-59, GJ 581, GJ 317.
- **Reference stars for the persistent channel (S2):**
  - Proxima ↔ Barnard (each is the other's reference);
  - TRAPPIST-1 → Proxima;
  - L 98-59, GJ 581, GJ 317 → Barnard.
  - The reference stack uses that star's 150 highest-S/N selected epochs.
- **Instrumental-feature control:** telluric standard HR1903 (B0 Ia), its 300 highest-S/N selected epochs, run through the identical pipeline.

## 2. Preprocessing (per epoch i, pixel k)

1. **Flux and error:** f = FLUX_EL_SKYSUB / ATM_TRANSM and e = ERR_EL_SKYSUB / ATM_TRANSM.
   - The sky estimate is s = FLUX_EL − FLUX_EL_SKYSUB (what the DRS subtracted, derived from fibre B).
   - Masked: QUAL_EL_SKYSUB ≠ 0, ATM_TRANSM < 0.5, non-finite values, e ≤ 0.
   - Masked for all epochs: any pixel masked in > 50% of epochs.
2. **Normalisation and template:**
   - g_i = f_i / median(f_i);
   - T0 = per-pixel nanmedian over epochs of g;
   - continuum c_i = running median of g_i / T0, computed as medians in 250-pixel blocks and joined by cubic interpolation;
   - h_i = g_i / c_i;
   - template T = per-pixel nanmedian over epochs of h;
   - residual d_i = h_i / T − 1, with relative error σ_i = e_i / f_i;
   - weight w = 1/σ² (0 where masked).
3. No PCA, so that injected or real lines are not absorbed.
4. **Frames:**
   - The S1D grid is barycentric. The star's RV varies by m/s only, so the barycentric grid is the **stellar frame** (offset by the systemic RV).
   - **Earth (topocentric/instrument) frame:** λ_topo = λ_bary / (1 + BERV_i/c), with BERV from `ESO QC BERV`.
   - Shifts are applied by nearest whole pixel (one pixel ≈ 0.93 km/s; error ≤ 0.47 km/s, much less than the LSF).
   - **Planet frame (Proxima b):** v_p(t) = K_p sin(2π[(t − T_c)/P + Δφ]), P = 11.18427 d.
     - T_c is computed from the Suárez Mascareño et al. 2020 (A&A 639, A77) Table 3 solution (T_P = 2458530.1, e = 0.124, ω = −1.32 rad, star's ω).
     - Because the phase is uncertain (T_P ± 1.1 d, plus the ω convention), the search grids the full phase: Δφ ∈ {0, 0.02, …, 0.98}.
     - K_p ∈ {5, 6, …, 50} km/s; the true orbital speed is 47 km/s.
     - Epochs are pre-stacked in 200 orbital-phase bins.

## 3. Line-finding statistic (all channels)

**Statistic.**
- Matched filter with a Gaussian of FWHM 4.3 km/s (NIRPS HE LSF, c/R), peak 1, truncated at ±3 FWHM:
  S(k) = Σ_j g_j D_{k+j} W_{k+j} / sqrt(Σ_j g_j² W_{k+j}).
  - Single epoch: D = d_i, W = w_i.
  - Stack: D = Σ_i w_i d_i / Σ_i w_i and W = Σ_i w_i, after the frame shift.
- S is then divided by its local robust scale (1.4826 × MAD in 4001-pixel windows, masked pixels excluded); this gives S′.
- Peaks are local maxima of S′, merged within ±2 FWHM.
- The same code run on −D is the **sign-flipped null** (LSF-width dips, which a laser cannot make).

**Channels and thresholds.**

| Channel | What | Threshold on S′ | Approx. independent trials | Gaussian expected false alarms |
|---|---|---|---|---|
| S1a | stellar-frame residual stack (lines that vary or are intermittent, duty cycle ≲ 50%) | 5.5 | 4.8×10⁴ | 9×10⁻⁴ |
| S1b | Proxima b planet frame, (K_p, Δφ) grid | 6.0 | ≈ 10⁷ | 1×10⁻² |
| S1c | single epoch (transients) | 7.0 | ≈ 3×10⁷ | 4×10⁻⁵ |
| S2 | persistent stellar-frame lines: the target's weighted-mean normalised stack H minus a local linear fit a + b·H_ref to the reference star's stack, shifted to the target's systemic RV (1001-pixel windows, 3 iterations of 3σ clipping) | 6.0 | 4.8×10⁴ | 5×10⁻⁵ |
| E | Earth-frame residual stack | veto only | — | — |
| K | sky stack (s in units of the star continuum, Earth frame) | veto only | — | — |

The median template absorbs a constant line, which is why persistent lines get their own channel (S2).

**False-alarm budget.**
- The Gaussian expectation is ≤ 0.02 false detections per target over all channels.
- Real noise is not Gaussian, so the empirical budget is the sign-flipped null count N_neg per channel.
- A channel shows an excess only if N_pos > the 99.9% Poisson upper quantile of N_neg.
- Every positive detection is still vetted individually.

## 4. Candidate rules (applied in this order; failing any stops the candidate and records why)

1. **Found:** S′ ≥ the channel threshold.
2. **Earth-frame veto:**
   - Take the topocentric interval [λ(1 − BERV_max/c) − FWHM, λ(1 − BERV_min/c) + FWHM] spanned by the candidate's epochs.
   - Veto if the E stack has S′ ≥ 4 there and S′_E ≥ 0.5 S′_own.
   - Per target, report whether the BERV span is ≥ 3 LSF FWHM. If it is not, stellar and Earth frames are not separable.
3. **Sky veto:** veto if the K stack has S′ ≥ 4 in the same topocentric interval. For S1c: veto if that epoch's own sky has S′ ≥ 3 at that λ.
4. **Instrument veto:** veto if within ±1 FWHM of an HR1903 feature in either frame. HR1903 features are:
   - S′ ≥ 5 in its stellar-frame stack or its E stack, or
   - single-epoch S′ ≥ 7 detections recurring in ≥ 3 epochs at the same topocentric λ.
5. **Width:** fit a Gaussian to the line in the relevant stack. A laser-like line needs FWHM in [0.7, 1.6] × 4.3 km/s.
   - Broader lines are labelled "broad/natural".
   - Narrower lines are labelled "sub-LSF artefact" (hot pixel or cosmic ray).
6. **Natural lines:** a line within ±30 km/s of H I Paschen or Brackett lines, He I 10833, or a line listed in NIST for Fe I, Mg I, K I, Na I, Ca I, Si I or Al I with log gf > −1 is labelled "natural", not a candidate.
   - This veto is reported, not hidden: a laser on a natural line would be missed.
7. **Persistence (needed for `vetted`):**
   - Stack channels: split the epochs by date into two halves; each half needs S′ ≥ 2.5 with the same sign.
   - S2 also needs each BERV tercile at S′ ≥ 2.0.
   - S1c (single epoch): needs re-detection at S′ ≥ 3 at the same stellar-frame or planet-frame λ on another night. Otherwise it stays a single-epoch transient with stage ≤ `vetting`.
8. **Second reduction (needed for `vetted`):** recompute the candidate's channel along an alternative path. It must reach S′ ≥ threshold − 1. The alternative path:
   - flux = FLUX_TELL_EL_SKYSUB (DRS telluric correction) instead of /ATM_TRANSM;
   - template = 5σ-clipped mean instead of median;
   - continuum = cubic spline with knots every 501 pixels.

**Stages** (ledger, `spectra:techno-...`):
- `found`: passes rule 1.
- `vetting`: also passes rules 2–6.
- `vetted`: also passes rules 7–8.
- Anything beyond `vetted` (raw 2-D frames, a second instrument, new observations) is for the coordinator and Sam.
- Never `submitted`.

## 5. Gates

**G1, injection-recovery (before any candidate is examined).**
- Synthetic Gaussian lines (FWHM 4.3 km/s) are multiplied into f_i before step 2: f → f · (1 + A·G).
- At least 500 lines per channel:
  - in passes of at most 150 lines;
  - at least 60 Å apart;
  - at random unmasked wavelengths, random seed fixed per pass.
- Injection types:
  - S1a: the line is present in a random 30% of epochs at a fixed stellar-frame λ.
  - S1b: the line follows v_p(t) at K_p drawn from {15, 25, 35, 45} km/s and Δφ drawn uniformly.
  - S1c: the line is in one random epoch.
  - S2: the line is in all epochs at a fixed stellar-frame λ.
- Amplitudes are set so the analytic expected S′ is in {T−2, T−1, T, T+1, T+2, T+4} for S1, using the local noise of that statistic. For S2, A ∈ {0.5, 1, 2, 4, 8, 16}% of continuum.
- **Recovered** means a peak ≥ T within ±1 FWHM of the injected position; for S1b, also within ±3 km/s in K_p and ±0.04 in Δφ.
- **Requirement:** recovery ≥ 90% at expected S′ = T + 2 in channels S1a, S1b and S1c.
  - If a channel fails, its candidates are not examined. The cause goes in Deviations.
  - S2 has no analytic noise, so it reports its completeness curve; no gate.

**G2, known answers.**
1. **Airglow:** the brightest 100 OH lines in range must be detected at S′ ≥ 5 in the K (sky) stack in the Earth frame, for ≥ 90% of those lines. OH lines are from the Oliva et al. 2015 or Rousselot et al. 2000 lists via VizieR.
2. **Flare lines:** He I 10833 and Paβ 12822 must be detected in at least one Proxima epoch, labelled "natural" by rule 6 and placed in the stellar frame. If no epoch shows them, this test is reported as not testable.
3. **HR1903 artefact catalogue:** built, and its size reported.

## 6. Sensitivity reporting (conventions fixed)

- **Line amplitude limit:** A₅₀ and A₉₀, the amplitude (fraction of the local stellar pseudo-continuum, at the line peak) at 50% and 90% recovery. Reported per channel, as the median over λ and per band (Y < 11,500 Å, J < 14,000 Å, H).
- **Line flux:** F = 1.064 · A · FWHM_λ · F_λ,★(λ).
  - F_λ,★ is from 2MASS J (λ < 14,000 Å) and H (λ ≥ 14,000 Å) magnitudes.
  - Zero points: J 3.129×10⁻⁹ and H 1.133×10⁻⁹ W m⁻² µm⁻¹.
- **Power,** given in both conventions:
  - **(a) Tellis & Marcy 2017 / Marcy 2021 "touchstone" convention:** P = F · π(1.22 λ d / D)², with D = 10 m and the diffraction-limited beam aimed at Earth.
  - **(b) Isotropic equivalent:** EIRP = 4π d² F.
  - Comparisons with Marcy 2021 must state that its threshold is a line 5× the stellar continuum per pixel. This explains the scope report's mismatch: our threshold is about 1% of continuum.

## 7. What is not claimed

- Lines at natural-line wavelengths, in masked telluric bands (ATM_TRANSM < 0.5) or in masked pixels are not searched. The masked fraction is reported.
- Pulses shorter than an exposure are only constrained through the single-epoch channel.
- No limit is given for Earth-frame-coincident lines in an epoch where the BERV makes them coincide.

## Deviations

All four were written on 2026-12-11. Before writing them, only the following had been run:
- a pipeline test on the 30 highest-S/N Proxima epochs, then downloaded;
- injection tests on that subset.

The main search had not been run, and no candidate had been examined.

**D1. Extra masks.**
- ATM_TRANSM takes non-physical values (> 1, ±inf, negative) on pixels that QUAL does not flag. Those pixels are masked: valid requires 0.5 ≤ ATM_TRANSM ≤ 1.05 and a finite value.
- The DRS has no telluric model over 17,950–19,350 Å (ATM_TRANSM is fixed at 1 in the 1.9 µm water band). That band is masked.
- Template pixels with T < 0.1 (cores of saturated lines) are masked.

Without these masks, S1a had percentile tails of 10¹⁰.

**D2. Sky.**
- The ADP "sky" (FLUX_EL − FLUX_EL_SKYSUB) is the DRS OH-line model (`sky_corr_method = oh-corr`) and is exactly 0 away from OH lines. The ADP does not contain the raw fibre-B spectrum.
- A MAD-based S′ therefore does not exist for K. The sky veto (rule 3) becomes: veto if the Earth-frame matched-filter amplitude of the sky stack anywhere in the candidate's topocentric interval is ≥ max(0.25 × the candidate's amplitude, 0.002 of continuum).
- G2.1 (airglow known answer) cannot use Oliva/Rousselot, because CDS/VizieR timed out from this host today. It becomes: run the pipeline on the flux before OH subtraction (FLUX_EL/ATM_TRANSM, `--raw`). Then ≥ 90% of the 100 strongest DRS-modelled OH lines must be detected at S′ ≥ 5 in the Earth-frame stack E. They must also be classed as Earth-frame (S′_E > S′_S1a at the line).
- This is weaker than an external catalogue because the positions come from the DRS. It still tests detection and frame classification on real narrow emission lines in the science fibre.

**D3. S1a fails G1 by construction.**
- A weak line (A below the per-epoch noise of ~0.5%) in 30% of epochs moves the per-pixel median template almost as much as the mean.
- The median-referenced stellar-frame stack therefore keeps only mean − median, about 0 to 40% of the signal. Test: expected S′ = 6.5 gave −0.6 to 1.6; expected S′ = 13 gave 4.5 to 7.
- Per §5, S1a candidates are not examined. S1a is still run and reported as a diagnostic.
- Consequence for coverage: intermittent lines are constrained only when bright enough for single epochs (S1c), or when on in more than about 50% of epochs so that they enter the template (S2).
- Weak lines with 5–50% duty cycle are **not** constrained. This is stated as a gap; no replacement statistic was invented after the fact.

**D4. Injection-pass size.**
- The ≥ 60 Å spacing over unmasked pixels allows about 100 lines per pass, not 150.
- Six passes per channel are run to reach ≥ 500 lines.

**D5. Proxima G1 outcome (2026-12-11, after the injections, before any candidate was examined).**
- **S1c passes:** 94.0% recovery at expected S′ = T + 2 = 9 (n = 84).
- **S1b fails:** 78.6% at S′ = 8 (n = 84) and 95% at S′ = 10.
  - Recovered/expected S′ is about 0.86 at every K_p (15–45 km/s).
  - At most 0.89 is recovered even with the injected phase exactly on the Δφ grid, and 0.83 at the worst grid offset.
  - Cause: the median template partly absorbs the line where the orbit dwells (the RV extremes), plus the 0.02 phase-grid step.
  - Per §5, S1b candidates are **not examined**. S1b limits are quoted from its injection curve (the 50% and 90% levels), which is independent of the gate.
  - A redesigned planet-frame channel needs its own pre-registration (follow-up).
- **S1a:** fails, as expected (D3). Recovered/expected is about 0.3.
- **G2.1 (airglow) fails for Proxima:** 64% of the 100 strongest DRS-modelled OH lines are detected in the raw Earth-frame stack, and 41% of those are classed Earth-frame.
  - Cause: the BERV distribution is bimodal, and 36% of epochs lie within one LSF of BERV ≈ −21 km/s. The median template therefore absorbs Earth-frame features (the same mechanism as D3).
  - So the rule-2 Earth-frame veto has reduced power for Proxima. Rules 3 and 4, the sign-flipped null and the BERV-tercile test do not depend on this.
  - Nothing is retuned.

**D6. S2 amplitude range extended (2026-12-11, before any S2 candidate was examined).**
- Proxima S2 recovers 25% of lines at the largest pre-registered amplitude (16% of local flux). The local Proxima–Barnard mismatch residual has a robust RMS of 2.3% of continuum.
- Two more passes (seeds 6 and 7) inject 32%, 64%, 128% and 256% of local flux, so that A₅₀ and A₉₀ can be measured. Nothing else changes.

**D7. Rule 7 for single-epoch candidates does not discriminate; diagnostics added (2026-12-11, after rules 1–6 had run on Proxima).**
- Rule 7 for S1c asks for S′ ≥ 3 at the same λ in **any** other-night epoch. With about 586 such epochs, pure noise passes about 90% of the time.
- So for every S1c survivor of rules 1–6 we also report:
  - n_pos3 against n_neg3, the sign-flipped re-detections. A re-detection counts as significant only if n_pos3 exceeds the 99.9% Poisson quantile of n_neg3.
  - n_topo: recurrence at the same **topocentric** λ in other epochs with a different BERV.
  - ATM_TRANSM at the pixel.
- From these, each survivor gets a class: topocentric-recurrent (n_topo ≥ 2), telluric-prone (ATM < 0.9), or isolated.
- These diagnostics only label candidates and can only lower a stage.
- Rule 8 (byte-range fetch of FLUX_TELL_EL_SKYSUB) is run only where rule 7 passes. For S1c it also needs a significant re-detection and the isolated class.
- An S1c candidate without a significant re-detection stays at `vetting` at most.

**D8. S2 stack-shape diagnostic and extension settings (2026-12-11, after Proxima S2 candidates were examined).**
- S2 compares two stars' stacks, so a line present in the reference and weaker or absent in the target also gives a positive S2 residual. Rules 2–8 do not test for this, so such a feature can reach `vetted` without being emission.
- `techno/s2diag.py` records, for each S2 survivor, the target stack at the peak relative to its own local upper envelope (t_rel) and the reference line depth (r_depth). The classes are: supra-continuum (t_rel > 1 + 3·noise), ref-absorption-mismatch (otherwise, with r_depth ≥ 0.10), or other.
- Only a supra-continuum S2 survivor is treated as a candidate emission line. A ref-absorption-mismatch survivor that passes rules 7–8 is reported as "vetted by the pre-registered rules, classified natural (reference absorption)" and goes in the ledger as `rejected`.
- This was added after looking at the data, and it can only lower a stage. All 26 Proxima S2 survivors fall in the ref-absorption-mismatch class: t_rel 0.53–0.97, none above 1.
- Extension targets (GJ 581, GJ 317, L 98-59, Barnard): S1b is not run, because it was pre-registered only for Proxima b. S2 injections use the full D6 amplitude list (0.5–256%) in all 6 passes. Rule 8 for S1c covers the D7 isolated class only. TRAPPIST-1 has no epoch with SNR ≥ 50 (maximum about 13) and is excluded by the §1 selection.

**D9. Profile test for single-epoch candidates; wavelength-label fix (2026-12-11, after the Proxima rules 7–8 results).**
- Three Proxima S1c candidates passed every pre-registered rule (2–8): 9973.06 Å in epoch 75, 12938.55 Å in epoch 5, and 16505.01 Å in epoch 409.
- Rule 8 re-extracts from the same detector frames, so it cannot reject a detector event. Rule 5 (matched-filter width) is coarse.
- `techno/profile_fit.py` therefore fits an LSF-width Gaussian to each S1c candidate's residual in its own epoch. As the known answer, it fits the same thing to an LSF Gaussian of equal amplitude injected 40 px either side, in that same epoch.
  - The candidate is labelled "not light (detector event)" if its χ²/dof is more than 3× the larger injected value, or if its free FWHM is below 0.5 LSF.
  - It is labelled "broader than LSF" if its free FWHM is above 1.6 LSF.
- `techno/vetted_look.py` adds the template depth and slope at the peak, and the correlations with the He I 10833 residual and with the CCF RV.
- Results for Proxima:
  - 12938.55 Å (χ²/dof 24 against 0.7–1.0 injected) and 16505.01 Å (23 against 1.5–2.2) are pairs of 1–2 px spikes: not light.
  - 9973.06 Å has a free FWHM of 4.6 LSF. It sits in the wing of a 46%-deep stellar line (slope 7.7% per px), and its S′ correlates with the CCF RV across epochs (ρ = 0.24, p = 6e-9). It is a line-wing mismatch.
  - All three go to `rejected` in the ledger. Their pre-registered stage (`vetted`) is still reported.
- These labels were added after looking at the data and can only lower a stage. They will be applied unchanged to the extension targets.
- Reporting bug fixed: `vet.py` computed `lam_bary` from the core DLN constant (0.93191 km/s) instead of the WAVE column (0.93127 km/s per px), so values were off by up to about 140 km/s at the red end. `lam_frame` (= WAVE[k]) was always right and is the value quoted everywhere. The 0.07% DLN error in Doppler pixel shifts is under 0.02 px at 25 km/s, which is negligible.

**D10. Telluric-overlap label; extension outcome notes (2026-12-11, after the extension results).**
- Barnard 15110.35 Å (epoch 457, S′ 7.2) passed rules 2–8 and the D9 profile test.
  - Its 48 re-detections come only from epochs with BERV 8–13 km/s (early June in 2024 and 2025). In those epochs a telluric absorption line with ATM_TRANSM 0.77 lies on the pixel; in all others ATM is 0.99. The feature appears in 1 of 609 epochs outside that window.
  - Rule 2 (Earth-frame stack) dilutes a feature like this, and the D7 ATM check looks only at the candidate's own epoch.
- New label: a candidate whose re-detecting epochs have median ATM < 0.9 at the pixel, while the other epochs have ≥ 0.9, is "telluric: ATM-correction residual" and is `rejected`. It is computed by `vetted_look.py` and applied by `finalize.py` to every target. Only this Barnard candidate is affected.
- GJ 581 S1c recovers 89.4% at T+2, just short of G1's 90% threshold (n = 85). Under §5 its S1c limits are completeness only, as with Proxima's S1b. Its S1c candidates are listed in `final.json` for completeness and not claimed either way.
- L 98-59 has 20 epochs from a single night (BERV span 0.07 km/s), so stellar and Earth frames are not separable (§4 rule 2 note). It has 30 S1c peaks against 5 sign-flipped. All 30 fail rules 2–5 (Earth, sky, instrument, width), and none survive.
