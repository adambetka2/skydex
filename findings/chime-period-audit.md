---
id: chime-period-audit
name: Three candidate CHIME activity periods revisited
short_description: "Three radio burst cycles look less convincing when each burst counts once"
claim: "The evidence for three proposed activity periods in Pearlman et al. v1 weakens when each CHIME/FRB Catalog 2 event counts once."
claim_type: null-result
kind: fast radio burst timing reanalysis
moving: false
discoverer: "@Legionof7"
discovered_date: "2026-12-12"
viewer: figure
images:
  figure: findings/assets/chime-period-audit/grouping.png
  figure_caption: "How often a random scan matches the reconstructed component peak anywhere on the same grid. The observed score is fixed; only the independence assumption changes."
identifiers: ["FRB 20190208A", "FRB 20200926A", "FRB 20220529A", "arXiv:2611.25797v1"]
summary_rows:
  - {label: Candidate sample, value: "83 rows", dim: "40 burst events"}
  - {label: Full catalog subset, value: "1,012 rows", dim: "760 burst events"}
  - {label: Known cycle recovered, value: "16.335 d", dim: "FRB 20180916B"}
reproduce:
  command: "OPENBLAS_NUM_THREADS=1 python3 findings/code/chime-period-audit/audit.py"
  files:
    - {path: findings/code/chime-period-audit/audit.py, label: "Recount, periodograms and simulations"}
    - {path: findings/code/chime-period-audit/requirements.txt, label: Python dependencies}
    - {path: findings/code/chime-period-audit/counts.csv, label: All 83 repeaters}
    - {path: findings/code/chime-period-audit/arrivals.csv, label: "Arrival times, errors, flags and component IDs"}
    - {path: findings/code/chime-period-audit/peaks.csv, label: Full frequency sweeps for the 19 catalog sources}
    - {path: findings/code/chime-period-audit/traces.csv, label: Comparison with Figures 7–9}
    - {path: findings/code/chime-period-audit/controls.csv, label: "All statistics, simulations and seeds"}
  data_inputs: "Catalog 2 CSV and FITS, DOI 10.11570/25.0066; arXiv:2611.25797v1 PDF. SHA-256 values in audit.py."
credit:
  observed_by: CHIME/FRB Collaboration
  measured_by: "CHIME/FRB Collaboration (times); Pearlman et al. (candidate periods)"
  found_by: "@Legionof7 (AI-assisted reanalysis of public data)"
data:
  survey: CHIME/FRB Catalog 2
  release: "20251231"
  usage_rules: "Public catalog. Credit CHIME/FRB Collaboration, arXiv:2601.09399. Derived tables and plots only."
known_check:
  date: "2026-12-12"
  sources: ["CHIME/FRB Catalog 2 and glossary", "arXiv:2611.25797v1", "Skydex 31b5ec7", "arXiv, OpenAlex and web searches by source, period, sub-burst and paper title"]
  result: "All three sources and periods are known candidates. The paper warns about clustering. No prior component-by-event reconstruction of these three results was found in the sources checked. No priority claim."
reported_to: "not yet"
---

## Evidence

[Pearlman et al. v1](https://arxiv.org/abs/2611.25797v1) report three candidate activity periods among 19 repeaters from [CHIME/FRB Catalog 2](https://chime-frb.ca/catalogs/catalog2). Their §3.1 simulates independent arrival times. The catalog can list several components of a single burst, separated by milliseconds. These components cannot supply independent evidence that the source was active on a particular day. The authors already caution that clustering can affect significance. Here one source of clustering can be measured directly.

Two checks tie this issue to the actual search. First, all 19 counts in Table 2 match the component-row counts. Seventeen exceed the corresponding number of distinct events. Second, computing the Rayleigh and H statistics using those rows reproduces all 2,214 retained vertices of the six curves in Figures 7–9 to within 0.00015 power units. Using events instead produces very different curves. Lomb–Scargle (LS) is only approximate, with maximum discrepancy 0.0193 across the three plotted curves. I did not have the authors' implementation.

## Measured

The [catalog paper](https://arxiv.org/abs/2601.09399) and glossary define `event_id` and `sub_num`. The CSV and FITS agree on the IDs, components and times. The 5,045 rows represent 4,539 bursts. The 1,282 repeating-source rows represent 981 bursts from 83 sources. The 19 sources in the catalog portion of Table 2 have 1,012 rows but 760 events. Only 13 still meet the 12-arrival minimum using distinct events.

The three new candidates contribute 83 rows from 40 events. Within an event the measured component span never exceeds 56 ms here. The largest quoted arrival error is under 40 ms. Times are topocentric UTC MJD at 400.1953125 MHz. The ledger preserves the published timing precision, IDs and flags. For one arrival per event, I retained component zero. Counting distinct TNS names gives the same totals.

## Inferred

For each source, I used the statistic selected in Table 2 at the grid bin closest to its published period. The numbers below compare the event score there with the **maximum anywhere on the grid** in each of 50,000 nonperiodic simulations. Each draw assigns one arrival per event to randomly selected daily sidereal transits, with replacement. The trials include the frequency search, without the paper's further factor of 57 for sources and statistics. Intervals describe Monte Carlo sampling error only.

| FRB | Published period | Statistic | Rows → events | Score change | Scans at least as strong | 95% interval |
|---|---|---|---|---|---|---|
| 20190208A | 28.46 ± 0.08 d | Rayleigh | 39 → 18 | 31.98 → 8.60 | 49,504 / 50,000 | 98.92–99.09% |
| 20200926A | 86.7 ± 0.5 d | H, up to 10 harmonics | 13 → 7 | 87.63 → 21.84 | 7,562 / 50,000 | 14.81–15.44% |
| 20220529A | 36.4 ± 0.5 d | LS | 31 → 15 | 0.832 → 0.701 | 14,261 / 50,000 | 28.13–28.92% |

The figure shows a separate test. Keep the reconstructed row score unchanged. Moving each component independently produced 0, 0 and 1 exceedances out of 20,000 scans respectively. Moving each burst as a unit with its observed component count produced 12,057, 3,244 and 1,941. Component offsets are neglected only in these bundled simulations. Thus the sensitivity to grouping persists without changing the observed periodogram.

For a window check, I extracted daily exposure weights from the vector points in Figure 2a–c. Five distinct events have the catalog's non-nominal-operation flag (1, 3, 1 respectively). These were exactly the events on zero-weight days. Dropping them and simulating with those weights gave 19,987, 19,993 and 10,087 exceedances in 20,000 scans. I also tried holding the time span fixed and limiting the observations to one burst per UTC day. These are exploratory sensitivity checks, not the observatory's original exposure model.

## Confidence

High confidence in the count discrepancy and the Rayleigh/H reconstruction. The exact significances depend on the null and the exposure. A blind frequency sweep recovered the known 16.335-day cycle of FRB 20180916B using 113 events. No random Rayleigh peak in 10,000 control scans matched it. This proves sensitivity to that strong signal, not completeness for seven-event samples. For 20200926A, the alternative event-level LS scan gives about 2.4% before other trials, rising to about 14% with one observation per UTC day. The data do not exclude a real cycle.

## Left out

This analysis does **not** test the separate 170.4-day claim for FRB 20240209A, which uses a different data set. FRB 20210601A spans only minutes and cannot support this grid. No events were removed from the main three-source comparison beyond choosing one component per event. I did not use raw voltages, true transit intervals or the authors' simulations. The two higher-frequency detections of 20190208A in [Hewitt et al.](https://arxiv.org/abs/2410.17044) do not suffice for an independent period test. Pearlman et al. §4.4 describe the separate FAST check for 20220529A as inconclusive.

## Open questions

Can the original pipeline recover the periods using one timestamp per event and the true exposure intervals? Before adding later bursts, freeze the phase, period and activity window for each source. Then test those predictions on independent observing seasons with non-detections and exposure included.

## Reproduce

Use Python 3.13 with the adjacent requirements file and run the command above from the Skydex root. The script verifies the inputs, reconstructs the published grid (10 days to approximately one third of the observed time span, oversampling by five), checks Fourier peaks by pair differences and LS against SciPy, and writes tables and a figure to the working directory. `controls.csv` gives the counts, seeds, binomial intervals, add-one tail estimates and an alternative comparison to the strongest observed peak anywhere. No point coordinates are supplied because the finding is a catalog-level test.

## Corrections

None.
