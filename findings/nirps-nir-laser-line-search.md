---
id: nirps-nir-laser-line-search
name: "NIRPS near-infrared laser-line search: Proxima Cen, Barnard's Star, GJ 581, GJ 317, L 98-59"
batch_count: 5
short_description: "NIR laser-line limits for 5 nearby M dwarfs; candidates explained only post hoc; 13 single-exposure peaks open"
claim: A pre-registered search of 1,529 public NIRPS spectra (R ≈ 70,000; searched pixels at 0.975–1.795 µm) of five nearby M dwarfs sets detection limits on Earth-pointed lasers. A continuous near-infrared laser aimed at Earth from Proxima Centauri would have been detected with 50% probability at 1.3–3.2 kW in a typical single 200-s exposure, and at 7–14 kW if steady (90% at about 30–60 kW), in the Tellis–Marcy 10 m-launcher convention; Barnard's Star 3.4–6.8 kW and 9–17 kW. The pre-registered rules do not settle the candidates. 38 persistent features passed all eight rules and 7 more stopped at rules 7–8; a post-hoc stack-shape test (D8) classes all 45 as lines in the reference star, a test that would also hide a real steady line on 9–17% of searched pixels at the 50% amplitude. Among the single-exposure peaks, post-hoc diagnostics class all but 13 as telluric, instrumental or natural. The strongest unresolved peak, Proxima 10596.6 Å (S′ 33), passes pre-registered rules 1–7 and is most likely a detector event.
claim_type: "limits, with unresolved single-exposure peaks"
kind: laser-technosignature-null-result
moving: false
discoverer: "Sam Shapley (@samshapley)"
discovered_date: "2026-12-11"
viewer: data-plot
images:
  cutout: null
  fov_arcsec: 60
  survey: auto
  blink_surveys: []
  figure: null
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers:
  - Proxima Centauri (GJ 551)
  - Barnard's Star (GJ 699)
  - GJ 581
  - GJ 317
  - L 98-59
summary_rows:
  - label: Proxima, single exposure (S1c), 50% detection
    value: "1.3–3.2 kW"
    dim: "A50 4.3–5.1% of local flux (Y/J/H), typical pixel; 90% at 1.7–4.1 kW; EIRP 3–4 × 10¹⁷ W"
  - label: Proxima, persistent (S2), 50% detection
    value: "7–14 kW"
    dim: "A50 22% of local flux; 90% needs 94%, 29–59 kW"
  - label: Barnard, single exposure (S1c), 50% detection
    value: "3.4–6.8 kW"
    dim: "A50 4.8–5.6%; 90% at 4.4–8.8 kW; EIRP 7–9 × 10¹⁷ W"
  - label: Barnard, persistent (S2), 50% detection
    value: "9–17 kW"
    dim: "A50 13%; 90% needs 39%, 26–48 kW"
  - label: GJ 317 / L 98-59 / GJ 581 (S1c), 50% detection
    value: "31–55 / 16–23 / 10–24 kW"
    dim: "GJ 581 sensitivity only (injection gate 89.4% < 90%); L 98-59 one night"
  - label: Proxima b orbital frame (S1b)
    value: "0.08–0.31 kW sensitivity only"
    dim: "injection gate failed (79%)"
  - label: candidates
    value: "45 persistent features classed natural post hoc (D8); 13 single-exposure peaks unresolved"
    dim: "strongest Proxima 10596.6 Å, S′ 33: passes pre-registered rules 1–7, rule 8 not run, likely a detector event"
  - label: coverage
    value: "0.975–1.795 µm"
    dim: "75–80% of the 0.966–1.923 µm grid searched (Proxima 78.8%); single-exposure lines on pixels with ATM < 0.9 (11–18% for Proxima) set aside"
  - label: data
    value: "1,529 NIRPS HE spectra, SNR ≥ 50, 2023–2026"
    dim: "Proxima 587, Barnard 698, GJ 581 171, GJ 317 53, L 98-59 20"
viewer_data:
  plot:
    mode: scatter
    x_label: "distance (pc)"
    x_log: true
    y_label: "log10 of laser power for 50% detection (W), Tellis–Marcy 10 m launcher, J band"
    series: [{"label": "single exposure, S1c", "points": [[1.302, 3.373], [1.828, 3.737], [15.18, 4.625], [10.608, 4.312]]}, {"label": "S1c, sensitivity only (GJ 581, gate 89.4%)", "points": [[6.3, 4.244]]}, {"label": "persistent, S2", "points": [[1.302, 4.07], [1.828, 4.181], [6.3, 4.562], [15.18, 4.919], [10.608, 4.501]]}, {"label": "Proxima b frame, S1b (sensitivity only)", "points": [[1.302, 2.498]]}]
reproduce:
  command: sh findings/code/nirps-nir-laser-line-search/run.sh
  files:
    - path: findings/code/nirps-nir-laser-line-search/run.sh
      label: Every step, from public ESO NIRPS spectra to every number here (about 14–15 GB of byte-range downloads, about 8 MB per spectrum; about 6 CPU-hours; about 3 GB of RAM)
    - path: findings/code/nirps-nir-laser-line-search/PREREG-techno.md
      label: Pre-registered plan, thresholds and vetting rules, written and sealed before any spectrum was opened, with dated deviations D1–D10
    - path: findings/code/nirps-nir-laser-line-search/pins/proxima.txt
      label: Pinned list of the ESO archive products used (one file per target, plus the reference stars)
    - path: findings/code/nirps-nir-laser-line-search/techno/search.py
      label: Template, residuals and matched-filter search in the stellar, planet and Earth frames
    - path: findings/code/nirps-nir-laser-line-search/techno/inject.py
      label: Injection-recovery of LSF-shaped lines into the real spectra (sets every limit)
    - path: findings/code/nirps-nir-laser-line-search/techno/vet.py
      label: Vetting rules 1–6 (Earth frame, sky, instrument catalogue, width, natural lines) and the sign-flipped null
    - path: findings/code/nirps-nir-laser-line-search/techno/vet2.py
      label: Rules 7–8 (persistence; second reduction from a different DRS product)
    - path: findings/code/nirps-nir-laser-line-search/techno/profile_fit.py
      label: Profile test against a line injected into the same exposure (D9)
    - path: findings/code/nirps-nir-laser-line-search/techno/finalize.py
      label: Final stage of every candidate (pre-registered stage plus the D8–D10 labels)
    - path: findings/code/nirps-nir-laser-line-search/results/RESULTS_tables.md
      label: Gates, limits and candidate tallies for all five targets
    - path: findings/code/nirps-nir-laser-line-search/techno/d8loss.py
      label: Searched coverage, and the pixels where the post-hoc D8 test would hide a real persistent line (results/d8loss.json)
    - path: findings/code/nirps-nir-laser-line-search/techno/counts.py
      label: Candidate accounting and dates quoted in Measured (results/counts.json)
    - path: findings/code/nirps-nir-laser-line-search/techno/atmfrac.py
      label: Fraction of searched pixels with ATM < 0.9, where D7 sets single-exposure peaks aside
    - path: findings/code/nirps-nir-laser-line-search/results/final.json
      label: "Result: every candidate that reached rules 7–8, with its stage and reason (one entry per target)"
    - path: findings/code/nirps-nir-laser-line-search/results/summary.json
      label: "Result: gates, nulls, controls and limits (one entry per target)"
  data_inputs: "ESO Science Archive, NIRPS 1-D Phase 3 spectra (ADP), programmes 111.251P.001, 112.25NZ.001–.004, 112.25P3.001, 116.297V.001, 60.A-9109(A), 60.A-9709(I); 2MASS J/H; Gaia DR3 parallaxes; NIST ASD line list (cached copy included)"
credit:
  observed_by: "The NIRPS consortium (NIRPS GTO, PIs F. Bouchy and R. Doyon) and ESO La Silla (ESO 3.6 m telescope)"
  measured_by: "ESO NIRPS data-reduction pipeline (Phase 3 ADP spectra)"
  found_by: "Sam Shapley (@samshapley), with Claude agents"
data:
  survey: "VLT/ESO 3.6 m NIRPS"
  release: "ESO Phase 3 NIRPS 1-D spectra, as served on 2026-12-11"
  usage_rules: "ESO Science Archive data, publicly released; acknowledge ESO programme IDs"
known_check:
  date: "2026-12-11"
  sources:
    - "Tellis & Marcy 2015 (arXiv:1504.03369), 2017 (AJ 153, 251; arXiv:1704.02535)"
    - "Marcy 2021 Proxima (MNRAS 505, 3537; arXiv:2102.01910); Marcy 2022 α Cen AB (arXiv:2211.11756); Marcy, Tellis & Wishnow 2022 (arXiv:2208.13561)"
    - "Zuckerman et al. 2023, Breakthrough Listen APF laser pipeline (AJ; arXiv:2301.06971); Lipman et al. 2019 (arXiv:1812.10161)"
    - "Fields & Goodman 2025, 2,821-star HARPS optical SETI (arXiv:2508.08628)"
    - "Fan, Kanodia, Gabriel & Wright, HPF infrared laser search (Zenodo 8039454, 14 June 2023) and Kanodia 2021 (Zenodo 5160125)"
    - "NIROSETI (Wright et al. 2014, arXiv:1407.2617; Maire et al. 2014, arXiv:1407.2618)"
    - "Skydex findings index (no laser search; espresso-hz-planets-hrccs lists NIRPS Proxima as not reduced)"
  result: "No published continuous-wave laser limits from high-resolution near-infrared spectra were found. Every published spectroscopic laser search (Keck, APF, HARPS) is optical, below 0.79 µm. An HPF search at 0.81–1.28 µm of more than 50 M dwarfs has a 2023 Zenodo record and no published limits that we found. No SPIRou or CARMENES-NIR laser search was found."
reported_to: "not yet"
---

## Limits

These are detection-completeness powers, not upper limits. An Earth-pointed continuous laser at the 50% power
(A50) would have been detected in half of the injected cases, and at the 90% power (A90) in 90% of them.
Amplitudes are given as a fraction of the star's own flux at that wavelength. Powers use the Tellis & Marcy (2017)
touchstone: a diffraction-limited 10 m launcher, with the line flux F = 1.064 · A · FWHM_λ · F_λ★ from 2MASS J/H and
P = F · π(1.22 λ d / D)². EIRP = 4π d² F.

| Target | d (pc) | Single 200-s exposure (S1c): A50 Y / J / H | S1c power, 50% / 90% | S1c EIRP, 50% | Persistent line (S2): A50 / A90 | S2 power, 50% / 90% | Status |
|---|---|---|---|---|---|---|---|
| Proxima Cen | 1.30 | 4.3 / 4.6 / 5.1% | 1.3–3.2 / 1.7–4.1 kW | 3–4 × 10¹⁷ W | 22% / 94% | 7–14 / 29–59 kW | gates passed |
| Barnard's Star | 1.83 | 5.0 / 4.8 / 5.6% | 3.4–6.8 / 4.4–8.8 kW | 7–9 × 10¹⁷ W | 13% / 39% | 9–17 / 26–48 kW | gates passed |
| L 98-59 | 10.6 | 8.0 / 6.5 / 5.7% | 16–23 / 20–31 kW | 2–4 × 10¹⁸ W | 10% / 36% | 19–40 / 68–140 kW | one night only: star and Earth frames not separable |
| GJ 317 | 15.2 | 8.0 / 6.5 / 6.4% | 31–55 / 38–66 kW | 6–8 × 10¹⁸ W | 13% / 32% | 51–111 / 120–270 kW | gates passed |
| GJ 581 | 6.30 | 4.6 / 5.0 / 5.2% | 10–24 / 13–32 kW | 2–3 × 10¹⁸ W | 11% / 28% | 22–48 / 59–130 kW | **S1c sensitivity only** (injection gate 89.4%, below the pre-registered 90%); S2 gate passed |
| Proxima b orbital frame (S1b) | 1.30 | 0.25 / 0.61 / 0.47% | 0.08–0.31 / 0.11–0.43 kW | — | — | — | **sensitivity only**: gate failed (79%) and its 1,706 peaks were not examined |

How to read the table:
- **Coverage.** Searched pixels lie at 0.975–1.795 µm: 75–80% of the 0.966–1.923 µm grid (Proxima 78.8%), counted
  from our own mask as the pixels with non-zero weight in each target's stack (`d8loss.py`). The reviewer's mask
  also gives about 79% for Proxima. The rest is masked: pixels below 0.975 µm (zero stack weight), the
  1.795–1.935 µm band (no telluric model; D1), and pixels with telluric transmission (ATM) below 0.5.
- **S1c values are for a typical pixel.** For each band they are the median, over injected lines, of the amplitude
  whose expected S′ gives 50% or 90% recovery. Pooled over every pixel and exposure, the independent reviewer's own
  injection run on Proxima needs 7.0–8.7% of local flux for 90% recovery, 1.6–1.9 times the A50.
- **Detection only, before vetting.** The powers do not include candidates lost in vetting. A real single-exposure
  line on a pixel with ATM < 0.9 would have been labelled telluric-prone by the post-hoc D7 and taken no further.
  These are 11 / 15 / 18% of searched pixels in Y / J / H for Proxima, measured on 24 randomly chosen epochs
  (`atmfrac.py`; the reviewer's own mask gave 9–15%). `run.sh` computes it over every epoch of every target.
- **S2 is one stack over all epochs.** A steady line at the S2 50% power would be found half the time; 90% needs
  about 4 times that power for Proxima and 3 times for Barnard.
- **S2 powers exclude the D8 loss.** We count the searched pixels where D8 would class a real steady line as a
  reference-star line: the reference has a line at least 10% deep, and the target with the laser added stays below
  its own continuum envelope plus 3σ. We used each target's and reference's stacks, mirroring `s2diag.py` with the
  envelope sampled every 25 pixels.
  - At the S2 A50 amplitude: Proxima 12%, Barnard 17%, GJ 581 14%, GJ 317 9%, L 98-59 15%.
  - At the A90 amplitude: 0.6–2.7%.

**Comparison with earlier searches.**
- **Marcy (2021), Proxima, 107 HARPS spectra:** 20–120 kW in the optical. That figure rests on a detection threshold of
  5× the stellar continuum per pixel, about 100× ours. Scaling our persistent A50 (22.5%) to that threshold gives
  5 / 0.225 × (7–14 kW) ≈ 150–320 kW. This only shows the two power conventions are of the same order. It is not a
  check of Marcy's result.
- **Tellis & Marcy (2017), Keck HIRES, 5,600 stars:** 3 kW–13 MW, optical, mostly one spectrum per star.
- **Zuckerman et al. (2023), APF:** 84 kW at a median 24 pc.
- **Fields & Goodman (2025), HARPS:** one spectrum per star, 0.38–0.69 µm. Their open GJ 317 candidate at 4662.77 Å lies
  outside the NIRPS band, so this search does not test it.

As far as we can tell, these are the first published continuous-wave laser limits from high-resolution
near-infrared spectra, and the first that stack many epochs in each star's frame (S2). A Penn State search with HPF
(0.81–1.28 µm) has a 2023 Zenodo record and no published limits that we found.

## Evidence
- **Pre-registered.** We wrote and sealed the plan before opening any spectrum. It fixes the selection, statistic,
  thresholds, vetting rules, gates and power conventions (`PREREG-techno.md`, sealed 2026-12-11, OpenTimestamps
  proof `spectra-techno-2026-12-11-a`). Every later change is a dated deviation (D1–D10), marked as made before or
  after the relevant data were looked at.
- **Injection-recovery into the real spectra.** We injected LSF-shaped lines of known amplitude at random
  wavelengths, epochs and frames, and recovered them with the same code. These runs set every limit above. The
  pre-registered gate is ≥ 90% recovery at expected S′ = threshold + 2.
  - Single-exposure channel: Proxima 94.0%, Barnard 91.2%, GJ 317 97.5%, L 98-59 93.8%, GJ 581 89.4% (fails).
  - Proxima b frame: 79%. Residual stack S1a: fails by design (D3); used for diagnostics only.
  - An independent reviewer reproduced the Proxima selection and the S1c A50 with their own code and 104 epochs:
    4.3 / 4.0 / 4.9% (Y/J/H) against our 4.3 / 4.6 / 5.1%. Their search of those epochs found no narrow emission
    missing from our peak list as far as they checked: each of the 8 unexplained peaks they found is in our list (7)
    or below our threshold (1). They did not compare the full lists.
- **Sign-flipped null.** The same search run on the negated residuals gives the false-alarm count. No channel on any
  target has more positive than negative peaks beyond the pre-registered Poisson 99.9% bound, with two exceptions:
  - Proxima's S2 (64 positive against 26 negative). All 26 survivors are lines in the reference star (D8).
  - L 98-59's single-exposure channel, all from one night (30 against 5). All 30 fail the Earth, sky, instrument or
    width rules.
- **Known-answer controls.**
  - He I 10833 Å flare emission on Proxima is detected in 19 exposures (S′ up to 17), and Paschen β in 1. Both are
    flagged by the vetoes, so detection works. The "natural line" label never fires for them because rule 4 comes
    first in the order.
  - DRS sky-model OH positions are detected in the unsubtracted spectra.
- **Second reduction (rule 8).** Every rule-7 survivor that D7 let through was re-measured from a different DRS
  product (FLUX_TELL_EL_SKYSUB), with a different template estimator and continuum. D7 let through all persistent
  survivors, and single-exposure ones only if they were isolated with a significant re-detection. The 32
  single-exposure peaks that passed rule 7 without a significant re-detection did not get rule 8 (see Measured).

## Measured
- 1,529 NIRPS high-efficiency-mode spectra with SNR ≥ 50 and the sky fibre on sky, April 2023 to September 2026:
  Proxima 587 (208 nights, to 2026-05-03), Barnard 698 (136, to 2026-09-24), GJ 581 171 (85), GJ 317 53 (26) and
  L 98-59 20 (1 night).
- Reference stars: Barnard (141 epochs) as the S2 reference for every target, with Proxima as Barnard's reference.
  HR 1903 (B0 Ia, 270 epochs) maps instrument features.
- Candidates passing rules 1–6:
  - single exposure: Proxima 950, Barnard 908, GJ 581 165, GJ 317 24, L 98-59 0;
  - persistent: 26, 1, 14, 2 and 2.
- **1,990 single-exposure survivors of rules 1–6 were set aside by the post-hoc D7 and never sent to rules 7–8.**
  They stay at the pre-registered `vetting` stage.
  - Proxima 932 (542 telluric-prone, 390 topocentric-recurrent), Barnard 878 (178 and 700), GJ 581 158 (115 and 43),
    GJ 317 22 (22 and 0).
  - Telluric-prone means ATM < 0.9 at the pixel in that exposure. Topocentric-recurrent means the peak recurs at the
    same Earth-frame wavelength in at least two other exposures with a different BERV. All but 2 of the 1,133
    topocentric-recurrent peaks (both GJ 581) also sit on pixels with ATM < 0.9.
  - They include strong peaks: 120 of Proxima's at S′ ≥ 10 (maximum 40.7), 246 of Barnard's (maximum 26.0), 35 of
    GJ 581's (35.2) and 7 of GJ 317's (15.3).
  - We read them as telluric-correction and airglow residuals, but the labels are post hoc. The limits above do not
    include this loss.
- Rules 7–8 (persistence, second reduction) were applied to 102 candidates: all 45 persistent survivors, and the 57
  single-exposure survivors that D7 classes as isolated. These are Proxima 18, Barnard 30, GJ 581 7, GJ 317 2 and
  L 98-59 0. All 102 are listed with their stage and reason in `results/final.json`.
- **46 of them passed all eight pre-registered rules and so reached the pre-registered `vetted` stage. All 46 were
  then labelled natural, instrumental or telluric by the post-hoc diagnostics D8–D10, which can only lower a stage:**
  - **38 persistent (S2):** Proxima 26, Barnard 1, GJ 581 7, GJ 317 2 and L 98-59 2. Each is a line in the reference
    star that is absent from the target or weaker in it, and none rises above the target's own continuum (D8). The
    other 7 GJ 581 persistent survivors stopped at `vetting` under rules 7–8. They carry the same D8 label and are
    rejected.
  - D8 is post hoc, and it can hide a real laser. A steady laser that sits inside a stellar absorption line and does
    not lift the target above its own continuum, at a pixel where the reference has a line at least 10% deep, gets
    the same label. See Limits for how many pixels this affects.
  - **8 single exposure (S1c):** Proxima 3, Barnard 4 and GJ 581 1. They are listed individually below.
- The 8 single-exposure candidates that reached `vetted`:
  - **Proxima 12938.55 and 16505.01 Å, GJ 581 9951.67 Å, Barnard 12359.12, 12520.85 and 12521.08 Å:** pairs of 1–2 px
    spikes, narrower than the instrument profile. An LSF-shaped line fits 7–25 times worse than a line injected into
    the same exposure (D9). These are detector events.
  - **Proxima 9973.06 Å:** 4.6 times broader than the LSF. It sits on the wing of a 46%-deep stellar line and tracks the
    star's RV (ρ = 0.24, p = 6 × 10⁻⁹).
  - **Barnard 15110.35 Å:** recurs on 48 exposures, all at BERV 8–13 km/s (early June 2024 and 2025). There a
    telluric line with transmission 0.77 lies on the pixel; at every other BERV the transmission is 0.99 and the
    feature is absent (1 of 609). It is a telluric-correction residual (D10).
- The other 49 single-exposure candidates stopped at `vetting`:
  - **6 failed the pre-registered rule 7** (no re-detection at S′ ≥ 3 on another night).
  - **11 failed rule 8** (second reduction).
  - **32 passed the pre-registered rule 7 but were held by the post-hoc D7,** because their re-detections are not
    significant against the sign-flipped count. Rule 8 was not run for them. Rule 7 as written passes pure noise
    about 90% of the time, because about 586 other epochs are searched (D7). Holding them is still a post-hoc decision.
  - Of the 49, **36 were rejected by the profile test (D9):** 27 narrower than the LSF and 9 broader (Proxima 10,
    Barnard 23, GJ 581 2, GJ 317 1).
- **13 single-exposure peaks remain unresolved at `vetting`** (S′ 7.0–33.4): Proxima 5, GJ 581 4, Barnard 3, GJ 317 1.
  - 11 of them passed pre-registered rules 1–7, and rule 8 was not run. 10 of the 11 pass the D9 profile test. For
    the eleventh the D9 comparison could not be made (below).
  - Under the pre-registered plan alone they are therefore open single-exposure candidates, not rejections.
  - The other 2 (GJ 581 16597.3 Å, GJ 317 15627.4 Å) failed rule 7.
- **The strongest is Proxima 10596.6 Å,** in ADP.2025-09-03T12:22:28.220: S′ 33, 14% of the local flux.
  - It passes pre-registered rules 1–7.
  - The independent reviewer measured it at S′ 32.6 in the second DRS product (FLUX_TELL_EL_SKYSUB), so it would
    very likely pass rule 8 as well.
  - Its LSF fit is 2.8 times worse than lines injected into the same exposure, inside the D9 cut of 3.
  - Only the post-hoc D7 requirement of a significant re-detection keeps it from `vetted`.
  - We think it is instrumental: it has a flat top over 4 pixels and a sharp red edge where an LSF-shaped line would
    fall off gradually (`techno/deeplook.py <data>/proxima <out>/proxima 479:29773`, confirmed pixel by pixel by the reviewer). The
    reviewer also found ATM 1.00 there, a DRS sky model of 0 and clean quality flags.
  - It is the last of four exposures taken 4 minutes apart, and it is absent from the other three (reviewer: noise 0.5%). A
    laser that turned on within those 4 minutes would give the same pattern, so this is a judgement, not a test.
- **The other strong unresolved peak is GJ 581 14025.9 Å** (S′ 22, 4% of local flux).
  - An LSF-shaped line fits it well (χ²/dof 0.73).
  - No comparison line could be injected into the same exposure, so the D9 ratio is undefined.
  - It passed rule 7 with 25 positive against 20 negative re-detections, which is not significant.

## Inferred
- With the touchstone convention, a laser at the S1c 50% power, aimed at Earth from one of these stars and shining
  during a NIRPS exposure, would have been detected half the time on a typical pixel. It would also have to survive
  the vetting rules and the post-hoc D7 labels (see Limits).
- **Persistent lasers:** a steady line at the S2 50% power would be found with 50% probability in the stack of all
  epochs, and with 90% probability at about 3–4 times that power. All 45 persistent features that passed the pre-registered
  rules or stopped at rules 7–8 (38 `vetted`, 7 at `vetting`) are classed by the post-hoc D8 as lines in the
  reference star that are absent from the target or weaker in it. None rises above the target's own continuum.
  We read them as natural. D8 would also hide a real steady line on 9–17% of searched pixels at the S2 50%
  amplitude, so a persistent laser in those pixels is not excluded.
- **Single exposures:** no single-exposure peak has been confirmed, and 13 are unresolved. The strongest (Proxima
  10596.6 Å) passes the pre-registered rules up to rule 7. We judge it a detector event, but nothing in hand rules out
  a transient source.
- **Laser width:** a line narrower than the instrument profile behaves the same. A line wider than about 1.6 LSF
  (7 km/s) would fail the width rule.

## Confidence
- **Limits (computed):** they come from injection-recovery in the actual spectra. The quoted A50 has a statistical
  uncertainty of about 10% from the injection counts (75–300 lines per band).
- **Limits leave out vetting losses:** see Limits. The S1c A90 depends on the definition: 5.5–6.5% at a typical
  pixel for Proxima, or 7.0–8.7% pooled over all pixels (independent reviewer).
- **Natural, telluric or instrumental origin of the candidates (judgement):** the pre-registered rules alone do not
  settle them. 46 candidates passed all eight rules, and about 2,000 single-exposure peaks stay at `vetting`. Their
  classification rests on diagnostics we added after looking (D7–D10). Those diagnostics could only lower a
  candidate's stage, and each one is tested against a known answer. 13 single-exposure peaks are left unresolved, and
  the strongest, Proxima 10596.6 Å, is a judgement call.

## Left out
- **TRAPPIST-1:** no public NIRPS exposure reaches SNR 50 (the maximum is about 13).
- **Other exposures:** high-accuracy (HA) mode exposures and exposures with a Fabry–Pérot lamp in the sky fibre.
  The archive holds 97 HA-mode Proxima products (95 with SNR ≥ 50); every Fabry–Pérot exposure is HA mode.
- **Pixels:** 20–25% of the 0.966–1.923 µm grid (our mask). This covers the pixels below 0.975 µm, the 1.795–1.935 µm band (no telluric model there; D1),
  pixels with telluric transmission below 0.5, and non-physical ATM values.
- **Persistent lines that D8 would class as reference-star lines:** 9–17% of searched pixels at the S2 A50
  amplitude, 0.6–2.7% at A90 (see Limits).
- **Single-exposure peaks on pixels with ATM < 0.9:** 11–18% of the searched pixels for Proxima (sample of 24 epochs). A peak there is labelled
  telluric-prone by the post-hoc D7 and not followed up, so a real line there would have been missed.
- **Airglow control G2.1 fails on every target:** 64–87% of DRS-model OH lines are detected, and only 30–41% are
  classed as Earth by rule 2. The DRS OH subtraction leaves residuals. The per-exposure Earth-frame veto and the
  instrument catalogue carry that load, and some airglow may remain among the 13 unresolved peaks.
- **Proxima b frame (S1b):** it failed its gate, so its 1,706 peaks were not examined and it gives sensitivity only.
- **Weak intermittent lines:** lines on a 5–50% duty cycle below the single-exposure threshold are invisible to
  every channel (D3).

## Open questions
- Do the raw detector ramps of ADP.2025-09-03T12:22:28.220 (Proxima, 10596.6 Å) and the 13344.4 Å exposure show a
  charge event? This is the test that would settle 10596.6 Å.
- Rule 8 (second reduction) for the 11 unresolved peaks that passed rule 7. It needs the FLUX_TELL_EL_SKYSUB column
  of every epoch of that star, and was not run because the post-hoc D7 held them.
- Would a pre-registered second planet-frame search reach an upper limit for Proxima b (finer phase grid, template
  without the RV-dwell pixels)? It would be about 100× deeper than S1c.
- An independent OH line list (Rousselot or Oliva) would turn the airglow control into a pass or a fixed rule.
- A simultaneous HARPS or ESPRESSO spectrum of any future NIR candidate would test whether it is broadband.
- HPF at 0.81–1.28 µm covers the same stars from the north (Barnard) and could confirm these limits independently.

## Reproduce
`sh run.sh` in the code folder. It downloads the pinned NIRPS products by HTTP byte range: four float64 columns
and one int32 column of 221,629 pixels, about 8.0 MB per spectrum. That is about 14–15 GB for the 1,799 spectra
(targets plus HR 1903), about 4 hours at the default 1 MB/s, before the rule 8 fetches. It then runs every channel,
gate, vetting rule and label, and writes the tables and three summaries:
- `RESULTS_tables.md` (`table.py`): gates, limits and tallies.
- `d8loss.json` (`d8loss.py`): searched coverage per target, and the pixels where the post-hoc D8 test would hide a
  real persistent line.
- `counts.json` (`counts.py`): the candidate accounting in Measured (D7 classes, the rule 7 / rule 8 / D7 / D9
  split, the 13 unresolved peaks) and the observation dates.
- `out/<target>/atmfrac.json` (`atmfrac.py`, run on each target's cube before CLEAN removes it): the fraction of
  searched pixels with 0.5 ≤ ATM < 0.9, by band. The figure quoted here comes from 24 random Proxima epochs
  (`pins/proxima_atm_sample24.txt` → `results/proxima/atmfrac_sample24.json`): download them with
  `download.py OUTDIR --ids pins/proxima_atm_sample24.txt`, then run `atmfrac.py OUTDIR OUT_JSON`.

The committed copies are in `results/` (`d8loss.json`, `counts.json`, `RESULTS_tables.md`, and each stage's JSON,
such as `summary.json` and `final.json`, with one entry per target; the injection runs stay in `results/<target>/`). `python3 techno/compare.py results <data>/out <targets>` checks a re-run
against them.
Requirements: Python 3.12 with numpy, scipy, astropy, requests, pyvo and matplotlib (`requirements.txt`).

Memory: the cube, search and injection steps hold all of a target's epochs in RAM, about 3 GB for Proxima's 587.
Allow 4 GB free.

Reproduction (partial, 12 Dec 2026). `run.sh` was run from a clean `git archive` copy of this folder, with its own
data directory, on freshly downloaded pinned spectra. It was stopped during Proxima's rule 7–8 step (`vet2.py`) to
free memory on a shared machine, so GJ 581, GJ 317, L 98-59 and Barnard were not re-run.
- **Reference stage:** HR 1903 (270 epochs) and Barnard reference (141): bit-identical. Every array in the stacked
  cubes and search maps has a maximum absolute difference of 0, and every peak list matches.
- **Proxima, everything up to `vet2`:** byte-identical to the committed files. This covers the injection-recovery
  runs that set the limits (S1a, S1b, S1c, S2), `controls.json`, `s2diag.json` and both peak lists.
- **Rule 1–6 vetting:** every flag, failure reason and width class is the same. The barycentric wavelengths now
  match `final.json` exactly. The run's working copy of this file predated a later fix to that field (the wavelength
  grid is not exactly log-uniform), but the committed final results already used the fixed values.
- **Not reproduced:** Proxima's rule 7–8, profile and final-label steps, and the other four targets.
- The re-run's data and outputs were deleted afterwards to free disk space, so this comparison cannot be
  re-checked from what is on disk.
- **Independent review (12 Dec 2026):** a separate reviewer's own code, on 104 Proxima epochs, reproduced the
  selection, the S1c A50 (4.3 / 4.0 / 4.9% against our 4.3 / 4.6 / 5.1%), and every power conversion. Each of the 8 unexplained peaks in their own search is in our peak list (7) or below
  our threshold (1). They did not compare the full peak lists.
  They did not download Barnard, GJ 581, GJ 317 or L 98-59, and did not rebuild S2, S1b or S1a.

## Corrections
None yet.

## Data and credit
- **Spectra:** NIRPS (Bouchy, Doyon et al., NIRPS consortium) on the ESO 3.6 m telescope at La Silla, from the ESO
  Science Archive (Phase 3 ADP). Programmes:
  - 111.251P.001 and 112.25NZ.001–.004 (NIRPS GTO WP1, blind RV search of low-mass stars);
  - 112.25P3.001 (NIRPS GTO WP3, L 98-59);
  - 116.297V.001;
  - 60.A-9109(A) (NIRPS team engineering account);
  - 60.A-9709(I) (technical time).
  - The list is complete. It was checked against `ESO OBS PROG ID` in the primary header of all 1,799 files used:
    the 1,529 target spectra plus the 270 HR 1903 spectra, with the 141-epoch Barnard reference set a subset of
    Barnard's 698. Header and archive (`proposal_id`) agree for every file.
  - Spectra per programme: 111.251P.001 404; 112.25NZ.001 133, .002 452, .003 78, .004 387; 112.25P3.001 20;
    116.297V.001 13; 60.A-9109(A) 299; 60.A-9709(I) 13.
- **Other data:** 2MASS photometry (IPAC/IRSA). Gaia DR3 parallaxes (ESA). NIST Atomic Spectra Database.
- **Proxima b ephemeris:** Suárez Mascareño et al. 2020.
- **Code:** the HTTP byte-range reader is adapted from Rhys Sullivan's Skydex finding `espresso-hz-planets-hrccs`.
