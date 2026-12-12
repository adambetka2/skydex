---
id: agu-maxi-daily-timing
name: The AGU daily X-ray monitor
short_description: "Missing observations reveal date offsets in paired X-ray light curves"
claim: "In the downloaded AGU daily BAT/GSC text files, GSC measurements appear under dates 1 to 5 days late for 20 selected fields."
claim_type: data-quality audit
kind: candidate time-label mismatch in a public derived product
moving: false
discoverer: "@Legionof7"
discovered_date: "2026-12-12"
viewer: data-plot
identifiers: ["AGU Swift/BAT and MAXI/GSC Broadband Transient Monitor", "Cen X-3", "SMC X-1", "OAO 1657-415", "Cyg X-3"]
viewer_data:
  plot:
    mode: scatter
    x_label: "AGU GSC label minus HEASARC day"
    y_label: "Cen X-3 rank correlation, new dates"
    series:
      - label: "Cen X-3, 4–10 keV"
        points: [[-12,0.1310887911],[-11,0.01971853744],[-10,0.09020206035],[-9,0.2893315065],[-8,0.2107010151],[-7,0.1831661741],[-6,0.2215559199],[-5,0.244858272],[-4,0.4183885219],[-3,0.3005122396],[-2,0.2499149131],[-1,0.4463085355],[0,0.263720213],[1,0.6469574875],[2,0.3672722274],[3,0.6885200577],[4,0.485014106],[5,0.9514934545],[6,0.6572556573],[7,0.7766934279],[8,0.4092152075],[9,0.4266264819],[10,0.1170064505],[11,0.3345480841],[12,0.04062781953]]
summary_rows:
  - {label: Repeated nonzero offsets, value: "20 of 107 fields"}
  - {label: Additional fields matching gap prediction, value: "17 of 17"}
  - {label: Archive gap rows aligned, value: "96 → 272 of 272"}
reproduce:
  command: "OPENBLAS_NUM_THREADS=1 python3 findings/code/agu-maxi-daily-timing/sweep.py"
  files:
    - findings/code/agu-maxi-daily-timing/sweep.py
    - findings/code/agu-maxi-daily-timing/gaps.py
    - findings/code/agu-maxi-daily-timing/inputs.csv
    - findings/code/agu-maxi-daily-timing/lags.csv
    - findings/code/agu-maxi-daily-timing/aperture_lag.csv
    - findings/code/agu-maxi-daily-timing/events.csv
    - findings/code/agu-maxi-daily-timing/directories.csv
    - findings/code/agu-maxi-daily-timing/gaps.csv
    - findings/code/agu-maxi-daily-timing/rotations.csv
    - findings/code/agu-maxi-daily-timing/peaks.csv
    - findings/code/agu-maxi-daily-timing/controls.csv
    - findings/code/agu-maxi-daily-timing/cygx3.csv
    - findings/code/agu-maxi-daily-timing/swift.csv
  data_inputs: "AGU daily text files, NASA BAT daily monitor, HEASARC MAXI low-rate GSC event tiles and date directories."
credit:
  observed_by: "MAXI team (RIKEN, JAXA and collaborators) and Neil Gehrels Swift Observatory"
  measured_by: "AGU monitor team, MAXI and Swift/BAT teams; independent aperture and timing checks here"
  found_by: "@Legionof7 (AI-assisted audit of public archives)"
data:
  survey: "AGU Swift/BAT and MAXI/GSC Broadband Transient Monitor"
  release: "Daily text files through August 2024, retrieved 2026-12-12"
  usage_rules: "Public files. Derived tables only. This research has made use of MAXI data provided by RIKEN, JAXA and the MAXI team, and of HEASARC and the Swift/BAT transient monitor."
known_check:
  date: "2026-12-12"
  sources: ["Skydex 31b5ec7", "AGU monitor and documentation", "Sakamoto et al. 2016", "HEASARC MAXI", "JAXA DARTS MAXI archive", "NASA Swift monitor", "OpenAlex and targeted web searches"]
  result: "No published explanation located in the sources checked. The original RIKEN daily server timed out. Cause and priority unknown."
reported_to: "not yet"
---

## Evidence

Some X-ray binaries appeared out of phase between two instruments in the [AGU monitor](https://sakamotoagu.mydns.jp/bat_gsc_trans_mon/). The same day offsets also align **missing** observations. A physical delay between hard and soft photons would not move observing gaps. This finding concerns one downloaded data product, not the spacecraft clock.

For example, HEASARC lists no GSC event directories on [MJD 57037](https://heasarc.gsfc.nasa.gov/FTP/maxi/data/obs/MJD57000/MJD57037/events/) through 57040. Both adjacent dates have event data. The [Cen X-3 file](https://sakamotoagu.mydns.jp/bat_gsc_trans_mon/Cen_X-3/bat_gsc_Cen_X-3_1day.txt) gives nonzero 4–10 keV values on all four days, beginning with 0.253 ± 0.024 on 57037.5. The four all-zero GSC rows instead occur on 57042.5–57045.5. BAT has valid values there.

## Measured

I used 107 fields from 112 distinct AGU names, excluding one duplicate GSC series and four with insufficient overlap. I compared 10–20 keV GSC with 14–24 keV BAT across integer shifts −12 to +12 in two halves of MJD 55058–60546, split at 57802. Positive shift k compares **GSC label D+k to day D**, treating half-integer dates as bin centers. I excluded 15 edge rows per half and required positive errors below three times the median positive error and ≥50 pairs. Of 29 fields with peak Pearson correlation above 0.25 in both halves, 21 repeated the exact shift, 20 nonzero and one zero. The search followed inspection of eclipse phases.

For four bright fields, the AGU BAT column aligns at zero with [NASA BAT](https://swift.gsfc.nasa.gov/results/transients/) in both halves. AGU GSC aligns with NASA BAT at +5, +4, +4 and 0 days in table order. I then checked 160 dates per field against individual [MAXI events](https://heasarc.gsfc.nasa.gov/FTP/maxi/data/obs/). Of 640 requests, 605 returned data, totaling 3,269,191 events. I skipped 35 HTTP 404s. The code checks tile, TT day and individual event times.

I used 4–10 keV events with both quality flags zero, dividing counts within 1.05° by those in a 1.6–2.2° annulus and subtracting the planar area ratio. This estimates contrast, not calibrated flux. I required >15 annulus counts and usable AGU data at both labels. The table shows Spearman correlations on a second set of 64 dates per field disjoint from the initial 96. They are separate raw checks, not independent of the original light curves. Uncertainties on differences omit one year at a time.

| Field | Shift | Pairs | Same day | Shifted | Difference ± jackknife error |
|---|---:|---:|---:|---:|---:|
| Cen X-3 | +5 | 57 | 0.258 | 0.951 | 0.694 ± 0.123 |
| SMC X-1 | +4 | 61 | 0.683 | 0.913 | 0.230 ± 0.046 |
| OAO 1657−415 | +4 | 50 | −0.001 | 0.801 | 0.802 ± 0.240 |
| Cyg X-3 | 0 | 45 | 0.704 | 0.704 | control |

The three nonzero offsets maximize the correlation in each sample separately. Cyg X-3 peaks at +2 in the second sample alone and at zero overall. The graph uses each shift's valid pairs, so its zero-shift point has 59 dates rather than the table's 57.

### Missing days predict the same shifts in 17 other fields

After examining the ensemble gaps, I built a reference solely from the four event-tested sources. Applying their flux offsets gives 20 dates on which all four have zeros in all six GSC flux and error columns. I read the 20 daily HEASARC directory listings and the 18 adjacent dates outside those intervals, verifying the headings and complete HTML. Sixteen of the 20 have neither GSC event directory. All 18 adjacent dates have low-rate data. I kept the four discrepant dates in the broad test.

The [JAXA DARTS archive](https://data.darts.isas.jaxa.jp/pub/maxi/mxdata/obs/) agrees on the presence or absence of both GSC directories across all 38 dates. To repeat, replace the HEASARC URL prefix through `obs/` in `directories.csv` with that DARTS prefix and check for `gsc_low/` and `gsc_med/`. These are two copies of the same survey.

For each of the other 17 repeatable fields, the unique best shift from these 20 dates matched the flux-derived prediction. That accounts for 339 of 340 blank rows versus 119 at zero shift. On the 16 archive gaps alone, **272 of 272** line up versus **96** with the printed dates. Rotating the 16 dates together through all 5,481 other offsets in the common span gave at most 213. The shifted BAT column has missing or invalid errors only 21 times out of 272. Gaps cluster by date and region, so these rows are not independent trials.

## Inferred

The evidence points to target-dependent day labels in this snapshot of the combined daily product. The mismatch could distort apparent delays or hardness ratios. It does not establish where the mismatch entered the processing chain or justify changing other MAXI products.

## Confidence

Strong for the relative offsets in these selected files. The gap check is exploratory and uses the original data. The archive event check uses different processing of the same telescope data. No global significance, universal correction, new binary period or priority claimed.

## Left out

The roster is incomplete for the wider MAXI sky. I do not assign corrections to the 86 other fields. Event tiles may truncate the annulus, and the contrast estimator ignores exposure variation, detector response, dead time and crowding. Absence of an archive file does not prove an instrument outage.

## Open questions

Compare the individual [RIKEN](https://maxi.riken.jp/) daily products and the [published monitor method](https://doi.org/10.1093/pasj/psv130) with the exact AGU rows. The RIKEN service timed out in this run. Check for changes at file boundaries before applying any offsets.

## Reproduce

In a clean folder use Python 3.13 with NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, Astropy 8.0.3 and requests 2.34.2. Set `OPENBLAS_NUM_THREADS=1`. Execute `sweep.py`, then `sweep.py --events`, then `gaps.py` by path. Check the hashes and exclusions in inputs, events and directories against the frozen CSVs. Live services can change. The period-search outputs are provided for context; the timing audit begins in `lags.csv`.

## Corrections

None.
