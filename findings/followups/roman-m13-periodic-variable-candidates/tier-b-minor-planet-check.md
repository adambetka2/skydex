---
parent: roman-m13-periodic-variable-candidates
id: tier-b-minor-planet-check
title: "No catalogued minor planet near the six tier B stars, or anywhere in the Roman M13 field, on either date"
kind: follow-up
author: "@pmcao, Anna Cao, Alex Cao"
date: 2026-12-12
summary: "JPL small-body identification from Roman's own position: 0 catalogued objects in 1.2 deg boxes over the field at the start, middle and end of both dates. Ceres control passed (0.05 arcsec). The tier B signals are not passing minor planets."
evidence:
- label: Targets
  value: "the six tier B stars of the entry (signal on one date only): M13-R279888, M13-R206548, M13-R299428, M13-R370521, M13-R200756, M13-R344388"
- label: Service and observer
  value: "JPL small-body identification, asked from Roman's own position: the heliocentric state is taken from the ephemeris in the header of the exposure nearest in time, minus the Sun"
- label: Queries
  value: "6 boxes of 1.2 x 1.2 deg covering all 18 detectors, at the start, middle and end of each date (2026-10-02 and 2026-11-04/05); all 12 of 12 queries of the run answered"
- label: Catalogued small bodies in the field
  value: "0 at every epoch"
- label: Control
  value: "Ceres on 2026-10-02 is returned when the observer is given by observatory code and when it is given as an explicit state vector, the path used for Roman (0.05 arcsec from the Horizons position); a field one degree away does not return it"
- label: Limit of the check
  value: "catalogued objects only; an unknown body is not excluded by this, but four tier B signals repeat over two or more cycles at a fixed position and the other two are dimmings, neither of which a passing body gives"
reproduce:
  command: null
  files:
  - path: findings/followups/roman-m13-periodic-variable-candidates/code/tier-b-minor-planet-check/minor_planets.txt
    label: Queries, objects returned and the verdict for each target
  - path: findings/followups/roman-m13-periodic-variable-candidates/code/tier-b-minor-planet-check/minor_planets_control.txt
    label: Ceres control, run before the targets
  - path: findings/followups/roman-m13-periodic-variable-candidates/code/tier-b-minor-planet-check/minor_planets_queries.csv
    label: 'The 12 queries: centre, box, epoch, exposure whose header gave the spacecraft position, status'
  - path: findings/followups/roman-m13-periodic-variable-candidates/code/tier-b-minor-planet-check/minor_planets_targets.csv
    label: 'Per target: queries that cover it and the nearest object'
  - path: findings/followups/roman-m13-periodic-variable-candidates/code/tier-b-minor-planet-check/leftover_rules.json
    label: Rules written before the checks ran, with dated amendments
  - path: findings/followups/roman-m13-periodic-variable-candidates/code/tier-b-minor-planet-check/22_minor_planets.py
    label: 'The check: spacecraft state from the image headers, one request at a time'
  data_inputs: "JPL SSD small-body identification service (sb_ident), queried 2026-12-12; spacecraft ephemeris from the headers of Roman program 1055 level-2 images in the public bucket; Sun position from the ephemeris built into astropy"
---

## Findings
- **No catalogued minor planet was in the Roman field on either date.** The small-body identification service returned 0 objects for each of the 6 field-wide boxes (half-width 0.6 deg, centred on the two pointings) at the start, middle and end of the 17.5 h and 16.7 h time series. M13 lies 58 degrees from the ecliptic, where few catalogued bodies pass.
- **So none was within 30 arcsec of a tier B star at any time of the date on which it varied.** This closes the item "No query for minor planets was made" of the entry for tier B. Tiers A and C were already covered, because their signals repeat at one position on two dates five weeks apart.
- **The check was made from the spacecraft, not from the geocentre.** Roman was 1.42 million km from Earth on the first date, which displaces a body 2 au away by about 16 arcminutes; the observer's heliocentric position and velocity came from the image headers. The same request path returns Ceres at the right place (0.05 arcsec from the Horizons position) when given the geocentre's state for a control epoch inside the first date.

## Limits
- Only catalogued bodies are covered. Four of the six tier B stars have periods of 1.1 to 8.2 h seen over two or more cycles at the star's position, which a body crossing a 0.2 arcsec aperture in minutes would not give; the other two (M13-R279888, M13-R206548) are deep eclipses, and a passing body adds light, it does not remove it.
- The same run also asked for 0.05 degree boxes at the six near-miss positions of the short-brightening search at their event times (no object); that part is reported under the null-result entry.
- One request at a time, generic client name, nothing identifying sent. Run on 2026-12-12 between 03:54 and 04:12 UTC.
