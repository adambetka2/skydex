# muse_clusters — frozen rules (written BEFORE any survivor/density look)

Date frozen: 2026-12-12 ~06:20 UTC. Any later change = dated amendment stating what had been seen.

## Novelty / overlap (checked 2026-12-12 before unblinding)
- Skydex index read (not rebuilt; concurrent agents): `work/skydex_index/VERSION.txt`
  = commit 3303c10c760bbf3bb2863820960fda25aba3e29a, 2026-12-12T06:00:57Z, 528 findings.
  grep for "cluster"/"red-sequence"/"Abell" in findings.csv: no Roman red-sequence
  cluster entry. Hits are unrelated (Hyades star cluster, a lens arc in a known
  cluster WH24, a ZTF dimming in Alessi 12, Abell 3128 dropouts in program 1061 by
  another author — photometric dropouts, not a cluster search).
- `work/lens/` has no HANDOFF.md (only RULES); it is individual strong-lens
  candidates. `work/dwarfgal/HANDOFF.md`: low-surface-brightness dwarf galaxies
  (individual diffuse objects). `work/highz/HANDOFF.md`: z>=6.5 dropouts.
  None does red-sequence overdensity cluster finding. Overlap risk: LOW for the
  claim "cluster candidate from red-sequence overdensity"; a candidate may
  contain a lens/dwarf/dropout member — that does not duplicate those claims.
  Known clusters in the fields (e.g. in COSMOS) must be reported as repeats of
  published clusters if matched, not as new.

## Resource amendment (coordinator, 2026-12-12, noted at start)
Cap tightened to **2 computing workers** for this agent; start a worker only
while 1-min load < 26 (re-checked before each launch); nothing at >=26.
All jobs `nice -n 19 ionice -c3`, OMP/OPENBLAS/MKL/NUMEXPR_NUM_THREADS=1 set in
os.environ before numpy/scipy import, no process >~20 GB. Own folders only:
`code/muse_clusters/`, `work/muse_clusters/`, `skydex/muse_clusters/`.

## Fields (primary, frozen)
Programs with L3 sky-cell L4 catalogues already cached read-only in
`work/highz/cat/<prog>/` (built by `code/highz/01_fetch_l3cat.py` from the public
bucket; our scripts read them read-only and can refetch via a copy of that logic
in `code/muse_clusters/` if absent):
- 1049 COSMOS: filters F062, F158 (60 s exposures).
- 1062 PFAC/HLTDS demo (EDFS): F062, F087, F106, F129, F158, F184 (306.8 s).
- 1084 PFAC deep field: F087, F106, F129, F158, F184 (+F062 via 1088 merge if present).
Primary short colour partner: F062 where present, else F106.
Primary (reference) filter for magnitudes: F158 (present in all three).
Extension fields (same frozen rules, only after primary complete):
1020, 1089, and 1061 (Abell 3128 field, z=0.060 known cluster = positive control;
requires fetching its L3 cats with our copy of the fetch script).

## Catalogue construction (frozen)
Per program, pool all rows of all sky-cell parquets. Build sources by
position-clustering detections within 0.6 arcsec (greedy, per filter median
flux). Per source per filter: median `kron_flux` (extended-source flux;
fallback `aper08_flux` if kron missing/nonpositive), median error, n_detections.
Position = median ra/dec of F158 detections (else any filter).
Magnitudes AB = 31.4 - 2.5*log10(flux_nJy). Colours are differences of these.

Quality cuts (frozen):
- F158 (primary) median kron_flux > 0, S/N = flux/median_err >= 5.
- Colour partner flux > 0, S/N >= 3.
- Primary magnitude 17.0 <= m158 <= 26.5.
- Median `psf_flags` of F158 detections == 0. (image_flags, incl.
  OTHER_BAD_PIXEL, NOT used as a rejection — project lesson.)
- Extended sources KEPT (galaxies are extended): no cut on `is_extended`,
  sharpness, semimajor/minor, ellipticity. Blends are handled at pixel-verdict
  stage, not catalog stage. (This may admit artefacts; controls bound them.)

## Colours and red-sequence trials (frozen)
Primary colour C1 = F_short - F158 (F_short = F062 if available in that field,
else F106). Secondary colour C2 = F158 - F184 where available (diagnostic only).
Trial slices: centres C1c = 0.50, 0.75, ..., 3.00 (step 0.25), half-width 0.20 mag
(i.e. slice = [C1c-0.20, C1c+0.20]). No colour-magnitude slope fit (slice is the
test). A colour centre implies a rough 4000-Angstrom-break redshift (inferred,
stated as such): F062-F158 slices are sensitive mainly at z~0.2-1.5; the slice
colour is reported, not a precise z.

## Spatial search and candidate threshold (frozen)
- Aperture radius R = 90 arcsec. Grid centres every 30 arcsec over the field
  footprint (sources' bounding grid, only centres with >=50% of aperture inside
  the convex-ish footprint proxy: at least 20 catalogue sources within R*1.5).
- For each (centre, slice): N = sources in F158+C1 sample within R with C1 in slice.
  Background mu = (total slice sources / total sample area) * aperture area,
  area = pi*(R)^2 per centre (edge centres excluded by the >=20-neighbour rule;
  residual edge bias noted). Significance S = (N-mu)/sqrt(mu) (mu>0).
- CANDIDATE (frozen): S >= 7.0 AND excess N-mu >= 10 AND N >= 15.
- De-duplication: candidates within 120 arcsec AND overlapping slices merge;
  keep max S. Merged groups reported once.
- BCG check (frozen, diagnostic not hard cut): brightest slice member within
  60 arcsec of centre; reported. Pixel stage judges plausibility.
- Cluster vs projection: a candidate is claimed only as "cluster candidate".
  If pixel + known-catalogue checks show the members are at mixed distances /
  no concentration, it is downgraded to "projection / not claimed".

## Controls (frozen, same threshold)
(a) Colour-shuffled: permute C1 values among sample sources (seed 20261212, 3x).
(b) Position-scrambled: permute (ra,dec) among sources (seed 20261212, 3x).
(c) Displaced slices: centres shifted by +1.25 mag (same widths/counts), 1x.
Report candidate counts real vs each control at the frozen threshold, per field.

## Injections (frozen design, catalogue-level only)
Inject into position-scrambled catalogues: excess counts {10,20,40,80},
colour centres {1.0,1.5,2.0} (primary colour, sigma 0.12), magnitudes uniform
in [BCG, 25.5] with BCG in {20.5, 21.5}, positions Gaussian sigma {30,60} arcsec,
20 random locations per config (seed 20261212). Recovery = candidate (frozen
cuts, dedup) within 120 arcsec of injected centre. This tests the finder on
catalogue-level synthetics, NOT pixel-level completeness; stated plainly.

## Verification of survivors (frozen plan)
1. L3 cutouts (download only needed sky cells via code/s3util.py / direct
   bucket GET, delete after rendering; retained footprint <30 GB): visible
   overdensity of red members + plausible BCG.
2. SIMBAD TAP (Harvard mirror) cone 120 arcsec for ClG/galaxy-cluster objects,
   plus Skydex `code/skydex/match.py` by position. Every query path needs a
   control query that must return something (e.g. Abell 3128 / a known COSMOS
   cluster position); failures recorded as "not checked".
3. Cluster candidates rest on many visits/filters, not one date; if any claimed
   source rests on one visit, apply the latent-image test
   (reference code/transients2/21_latent_check.py) and state outcome.

## Amendments
### A1 — 2026-12-12 ~06:52 UTC (AFTER seeing v1 1049/1062 results; v1 outputs kept as `*_v1`)
Seen: at the frozen v1 threshold, 1049 real=118 candidates vs colour-shuffle
199-212 and position-permuted 199-207; 1062 real produced hundreds. Top v1
candidates had N=402 slice sources in R=90" against global mu=67, exceeding the
expected ALL-colour count in the aperture — impossible for distinct sources.
Diagnosis: (i) 0.5-arcsec grid rounding in catalog build split duplicate
detections of the same source (overlapping sky cells/visits) into multiple
sample sources, concentrated in overlap zones; (ii) global-density mu is invalid
under the strongly non-uniform pooled footprint/depth; (iii) permuting the
position array leaves the position SET unchanged, so "position-scramble" was
statistically a second colour-shuffle.
Fixes (v2, thresholds S>=7/excess>=10/N>=15/R=90 unchanged in form):
1. De-duplicate sample sources within 1.5 arcsec (greedy, brightest m158 first;
   keep brightest member's fluxes/colours, record multiplicity).
2. Background mu from a LOCAL annulus 180-360 arcsec in the same slice, scaled
   by aperture/annulus area (1/12); S=(N-mu)/sqrt(mu*(1+1/12)). Global S retained
   as a diagnostic column only.
3. Position-scramble control now draws random positions uniformly within the
   kept grid-centre footprint cells (not a permutation).
v1 files (`candidates_<prog>.csv` overwritten later are v2; v1 summary kept in
chain.log and results/summary_1049.json at amendment time — copied to *_v1.csv/json
by script 02 v2 preamble if present). No 1062/1084 survivor was examined beyond
counts/top-N diagnostic above; no candidate from v1 is carried into v2.

### A2 — 2026-12-12 ~06:56 UTC (AFTER seeing v2 1049: real=69, colour-shuffle=126-127, posscramble0=17)
Seen: v2 (dedup + local annulus absolute-density background) still fails its
controls on 1049: shuffled colours produce MORE candidates than real. Diagnosis:
mosaic depth/pointing steps change absolute surface density of ALL colours
together; a slice-density test fires at depth boundaries, and shuffling colours
spreads slice members across those steps. (Uniform-position scramble, which
removes the steps, gave only 17.)
Fix (v3): test the slice FRACTION, not absolute slice density.
mu = Nt_aperture * (Na_slice_annulus / Nt_annulus), S from binomial+fraction
variance. Thresholds unchanged numerically (S>=7, excess>=10, N>=15, R=90").
A total-density step diagnostic S_tot is recorded; candidates with S_tot>=8 are
classified "depth-step suspect" and not claimed (a real cluster at these depths
adds tens of sources, not a many-sigma total step). Controls unchanged.
Sensitivity at S>=7 with the fraction statistic will be measured by injections;
if recovery is poor for low-richness systems that is reported as the limit,
not tuned away. v2 outputs kept (`*_v2` copies made by v3 preamble).

### A3 — 2026-12-12 ~07:50 UTC (extensions 1020/1089: built, not searched)
Catalogues were built for 1020 (sample2 1,691,487) and 1089 (sample2 495,464),
but their coordinates span many disjoint pointings (1020: RA 140-337 deg;
1089: RA 13-56 deg). The frozen whole-field 30-arcsec bbox grid is inapplicable
(and would exceed memory); a per-pointing tiling would be a new method, not
attempted here. Reported as NOT SEARCHED. 1061 (single field) WAS searched
under v3 with 1 control of each pre-registered type (nctrl=1, not 3) as the
Abell 3128 positive control, stated here after the fact.
