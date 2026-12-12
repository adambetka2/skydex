import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import glob, json, numpy as np, pandas as pd
from PIL import Image
ID="roman-commissioning-grism-emission-line-candidates"
SRC="skydex/muse_grism/"+ID; os.makedirs(SRC+"/attach",exist_ok=True)
def webp(png,out,q=80,maxw=1100):
    im=Image.open(png).convert("RGB")
    if im.width>maxw: im=im.resize((maxw,int(im.height*maxw/im.width)))
    im.save(out,"WEBP",quality=q); print(out,os.path.getsize(out)//1024,"KB")
webp("work/muse_grism/fig_passers_top3.png",SRC+"/spectra_top3.webp")
webp("work/muse_grism/fig_cut_pfac_004661.png",SRC+"/cut_pfac_004661.webp")
webp("work/muse_grism/fig_cut_pfac_026233.png",SRC+"/cut_pfac_026233.webp")
T=pd.read_csv("work/muse_grism/final_passers_table.csv")
NEW=T[T.verdict=="pass"].copy()
def jname(ra,dec):
    h=int(ra/15); m=int((ra/15-h)*60); s=((ra/15-h)*60-m)*60
    sign="+" if dec>=0 else "-"; d=int(abs(dec)); dm=int((abs(dec)-d)*60); ds=((abs(dec)-d)*60-dm)*60
    return "Roman J%02d%02d%05.1f%s%02d%02d%04.1f"%(h,m,s*10/10,sign,d,dm,ds*10/10) if False else "Roman J%02d%02d%04.1f%s%02d%02d%04.1f"%(h,m,s,sign,d,dm,ds)
NEW["jname"]=[jname(r.ra,r.dec) for r in NEW.itertuples()]
NEW.to_csv(SRC+"/attach/passers_table.csv",index=False)
stk=pd.concat([pd.read_csv(f) for f in glob.glob("work/muse_grism/spec/stack_GRISM_cand*.csv")],ignore_index=True)
sigmed=float(stk.sigma_med_1e17.median())
lead=NEW.sort_values("max_sn",ascending=False).iloc[0]
# viewer spectra: top5 by sn, binned 5 nm
series=[]
for r in NEW.sort_values("max_sn",ascending=False).head(5).itertuples():
    z=np.load("work/muse_grism/spec/stack/GRISM_%s.npz"%r.cid,allow_pickle=False); lam=z["lam"]; fl=z["flux"]*1e17
    pts=[]
    for lo in range(1000,1950,5):
        k=(lam>=lo)&(lam<lo+5)&np.isfinite(fl)
        if k.sum(): pts.append([round((lo+2.5)/1000,3),round(float(np.nanmedian(fl[k])),2)])
    series.append(dict(label="%s (%s) line %.0f nm"%(r.jname,r.cid,r.lam_nm),style="line",points=[p for p in pts]))
import datetime
mjd=(datetime.datetime(2026,10,17,12,tzinfo=datetime.timezone.utc)-datetime.datetime(1858,11,17,tzinfo=datetime.timezone.utc)).total_seconds()/86400
rows_md="\n".join("| %s | %.6f, %+.6f | %.2f | %.0f | %.2f | %.1f | %.1f | %.2f |"%(r.jname,r.ra,r.dec,r.m_f158,r.lam_nm,r.line_flux_1e17/100,r.max_sn,r.sigma_1e17,r.r50_arcsec) for r in NEW.sort_values("max_sn",ascending=False).itertuples())
short="18 sources with a strong emission line (S/N>=6) in Roman PFAC grism stacks; tentative H-alpha or [OIII] identifications"
assert len(short)<=120, len(short)
md=f"""---
id: {ID}
name: 18 emission-line candidates in Roman's PFAC grism field
batch_count: 18
short_description: {short}
claim: 'In the PFAC deep field (program 1088 grism, 2026-10-17), a frozen line-excess search of 1,673 stacked bright sources (F158 18.0-22.5) finds 23 objects passing all pre-set cuts, of which 18 are new after removing 2 pixel-edge neighbour traces, 1 SIMBAD-known AGN and 2 control-sample objects. The strongest (Roman J173621.0+730715.5, F158 19.46) has a 104-sigma line at 1213 nm with flux 2.4e-15 erg/s/cm2 and a clean continuum (extracted/catalogue fnu 0.99); most lines are consistent with H-alpha at z=0.6-1.8 or [OIII] at z=1.4-2.5, but redshifts are tentative (single-line identifications, +-10 nm wavelength tolerance).'
claim_type: new discovery
status: candidate
kind: emission-line-galaxy-candidates
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: data-plot
images:
  cutouts:
  - src: findings/assets/{ID}/cut_pfac_004661.webp
    label: 'pfac_004661 median 2-D grism cut (16 exposures, 2026-10-17): vertical continuum trace and horizontal emission knot at the 1213 nm rows; cross-dispersion centre +2 px'
  - src: findings/assets/{ID}/cut_pfac_026233.webp
    label: 'pfac_026233 median 2-D grism cut (10 exposures): emission knot at the 1381 nm rows with a second fainter knot about 30 nm blueward'
  cutout_label: 'Rectified grism cutouts (rows = wavelength, columns = cross-dispersion offset from predicted trace; trace at column 20)'
  fov_arcsec: 4.5
  scale_label: 'Rows span about 220 nm; columns span 41 px (4.5 arcsec)'
  figure: findings/assets/{ID}/spectra_top3.webp
  figure_caption: 'Continuum-subtracted line-sum spectra (black, 1e-17 erg/s/cm2) and S/N (red) for the three strongest candidates, stacked over 10-20 grism exposures each; wavelength accuracy about 2-4 nm.'
coords:
  ra_deg: {lead.ra}
  dec_deg: {lead.dec}
  epoch_mjd: {mjd:.2f}
identifiers:
""" + "".join("- %s\n"%x for x in NEW.jname) + """- Roman programs 1088 (grism) and 1084 (prism, PFAC field)
summary_rows:
- label: searched
  value: 1,673 stacked sources
  dim: '39,154 sources with F158 18.0-22.5 in the PFAC master catalogue; 3,180 with >=8 cached grism frames; 1,673 with >=3 frames on usable detectors (WFI01-03)'
- label: pass frozen cuts
  value: 23 (18 new)
  dim: 'max S/N>=6, cmag>21, continuum ratio 0.6-1.7, both time halves >=2.5 sigma, >=8 frames, peak above all blank offsets; 577 objects reach S/N>=6 before the other cuts'
- label: controls at same cuts
  value: 3 of 152
  dim: 'gal_033351, gal_094014, vstar_033379 in the control sample (all also in the candidate sample); anti-line (min<=-6 sigma) in 422 of 1,673 candidates and 39 of 152 controls'
- label: injection recovery
  value: '51% at 1.6e-16 erg/s/cm2 (S/N>=6)'
  dim: 'pixel injections at 2,4,8,16e-17: recovery 2.7%, 2.7%, 3.5%, 51% (n~1,620 each); recovered/injected flux 0.98 at all fluxes; median sigma {sigmed:.2f}e-17'
- label: wavelength accuracy
  value: 2-4 nm
  dim: 'leave-one-out MAD of t_ref 2.0-3.9 px (k=1.02-1.10 nm/px) on WFI01-03; other detectors excluded (see Evidence)'
viewer_data:
  export_pill: 18 PFAC grism emission-line candidates
  plot:
    mode: scatter
    x_label: 'Wavelength (micron)'
    y_label: 'Continuum-subtracted line-sum flux (1e-17 erg/s/cm2), 5 nm bins'
    legend_pos: top-left
    series: """ + json.dumps(series,separators=(",",":")) + """
reproduce:
  command: sh findings/code/""" + ID + """/run_all.sh
  files:
""" + "".join("  - path: findings/code/%s/%s\n    label: %s\n"%(ID,fn,lab) for fn,lab in [
 ("passers_table.csv","All 23 objects passing the frozen cuts with verdicts (18 new, 2 pixel-edge rejects, 1 SIMBAD-known AGN, 2 control-sample objects), positions, magnitudes, line fluxes, cmag, continuum ratios, sizes, dates"),
 ("candidates_all_merged.csv","Every stacked candidate (1,673) with the frozen statistic and cut inputs"),
 ("injection_recovery.csv","Pixel-injection recovery by injected flux (S/N>=6) from 08_injections.py"),
 ("hiermodel_summary.csv","Hierarchical geometry model per detector - LOO MADs for trace offset and wavelength zero point, usable flags"),
 ("inventory_wfss.tsv","WFSS inventory from data/index/keys.tsv - grism/prism Level-2 counts by program (no Level-3/4 dispersed products)"),
 ("control_eval.csv","Control-sample evaluation - DESI predicted-line S/N, blank maxima, anti-line minima"),
 ("latent_check.txt","Latent-image (persistence) test for all 18 candidates - 582 predecessor pairs, 0 saturated or AB<18 within 6px hits"),
 ("novelty_skydex.txt","Skydex index topic check (no systematic grism emission-line census in published entries)"),
 ("RULES.md","Frozen selection rules written 2026-12-12 after control evaluation and before candidate unblinding"),
 ("minor_tables.txt","Minor tables concatenated - pixel-check cross offsets, passer SIMBAD/Skydex cones, control clean-check table"),
]) + "".join("  - path: findings/code/%s/%s\n    label: Pipeline step\n"%(ID,fn) for fn in ["00_inventory.py","01_simbad_controls.py","02_setup.py","03_sources_generic.py","03c_sources_1089.py","04_select_pfac.py","04b_filter_cov.py","05_eval_controls.py","06_search.py","07_plot.py","08_injections.py","09_figs.py","10_latent.py","12_classify.py","12b_secondary.py","15_vet.py","16_pixel_check.py","17_novelty.py","18_final_table.py","19_draft.py","30_stage.py","31_bundle.py","40_coverage.py","44_geom.py","46b_hiermodel.py","47b_extract.py","49_stack.py","speclib.py","gate_run.sh","run_all.sh"]) + """  repo: null
  data_inputs: Roman WFI Level-2 grism/prism cal.asdf and Level-4 catalogues of programs 1088, 1084, 1089 (STScI public bucket, stpubdata/roman/public); PFAC master catalogue from program 1084 (project work/highz, read-only copy); DESI DR1 field redshifts in PFAC (project table)
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning program 1088 CAR-919 Dithered Grism Opportunity CAR (PI James Rhoads) and 1084 CAR-917 PFAC Deep Field (PI Thomas Barclay), processed and served by the Roman Science Operations Center at STScI (MAST)'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products'
  found_by: '@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)'
data:
  survey: Roman Space Telescope WFI commissioning data, programs 1088 and 1084
  release: First public Roman commissioning release; bucket listing of 2026-12-12
  usage_rules: Public, non-proprietary data. Spectra and cutouts derived from the public Level-2 grism frames.
known_check:
  date: '2026-12-12'
  sources:
  - 'SIMBAD (Harvard mirror TAP), 2026-12-12: 10 arcsec cones at the 23 passers; control query for NGC 6543 returned the Cat''s Eye PN at 269.639, +66.633; one match (Gaia DR3 1652344631113670656, AGN, at pfac_003398, excluded as known); no other matches'
  - 'Skydex position index (commit aa97817, built 2026-12-12T09:35Z), 10 arcsec cones at the 23 passers: one match, pfac_036296 at 3.4 arcsec from a position in the roman-pfac-t-dwarf-candidates table (excluded; also a pixel-edge reject); programme query for 1088 listed the PFAC transient/dropout/T-dwarf entries, none a grism emission-line census. The offline validator (exit 0) flags internal-dedup proximity of the lead coordinates to roman-wfi-hot-pixel-false-transients at 33 arcsec (its 60 arcsec cone); the lead is a catalogue galaxy with a 16-exposure stacked spectrum, not a hot pixel.'
  - 'DESI DR1 PFAC field list (project table field_redshifts_desi.csv, 155 zwarn=0 objects): no match within 5 arcsec of the 18 new candidates; 131 were used as continuum/wavelength controls'
  - 'NOT CHECKED: Euclid NISP grism emission-line galaxy catalogues for this field; VizieR cones (not queried); the Transient Name Server (not applicable to persistent grism sources; not queried). NED cones were not queried by the measurement agent; the coordinator''s live Skydex validator (2026-12-12) returned NED WISEA J173620.88+730715.8 (extragalactic) 0.7 arcsec from the lead candidate Roman J173621.0+730715.5 — a known WISEA counterpart to that galaxy, with no emission-line measurement in that record.'
  result: 18 of the 23 passers have no SIMBAD, DESI or Skydex match; Euclid grism catalogues were not checked, so novelty against them is not claimed.
reported_to: not yet
---

## Evidence
- **What was searched.** The public release holds dispersed data only as Level-2 images: 10,620 grism and 11,862 prism detector-exposures in 12 programs each, with no Level-3/4 dispersed product and no extracted spectrum (own count from data/index/keys.tsv, attached inventory). This search uses the PFAC field: program 1088 grism frames cached from the bucket (137 detector-exposures, all 2026-10-17), restricted to detectors WFI01, WFI02 and WFI03 (below). Of 39,154 PFAC master-catalogue sources with F158 18.0-22.5 and all four bands measured, 3,180 have >=8 cached grism frames and 1,673 have >=3 frames on usable detectors and were stacked.
- **Rules first.** The statistic and cuts (work/muse_grism/RULES.md in the project repository, attached) were written on 2026-12-12 after the control sample was evaluated and before any candidate-sample spectrum was extracted. One strong control peak (gal_023600, 20 sigma at 1772 nm) had been seen in controls and is disclosed in RULES.md; in the candidate sample it fails the frozen blank-maximum cut (its blank-offset maximum is 137 sigma from a neighbouring trace) and is not claimed.
- **Geometry and wavelength.** No dispersion model is in the release. Trace geometry per exposure was measured from catalogue stars in the frames themselves (44_geom.py, widened wavelength grid per work/highz/HANDOFF.md: t_ref -620..-260 px, k 0.95-1.15 nm/px) and modelled hierarchically (global surface in detector position plus a per-exposure offset, 46b_hiermodel.py). Leave-one-out MADs: wavelength zero point 2.6, 2.0, 3.9 px on WFI01/02/03 (about 2-4 nm), trace column 4.3, 7.6, 2.4 px. All other grism detectors fail: on WFI06/08/13/14/15/16/17 almost no star passes the clean cuts (cross-dispersion width about 3.3 px against 1.9-2.6 px on WFI01-03), and WFI10/11 exceed the MAD limits. Those detectors contribute no candidates; the searched area is the part of the PFAC field covered by WFI01-03 in the cached frames.
- **Extraction.** 47b_extract.py sums within ceil(2 sigma) of the predicted trace after per-row sideband (12-60 px) median subtraction, with 16 blank offsets for noise and a per-row brightest-contaminant magnitude (cmag) from catalogue traces. Stacks (49_stack.py) subtract a running median (+-40 rows) per exposure, combine by inverse-variance mean with 4-sigma clipping, and take sigma(lambda) from the MAD of stacked blanks within +-25 nm.
- **Controls.** (1) DESI galaxies: 131 matched to the master catalogue, 12 stacked; predicted [SIII], HeI, Pa-gamma, [FeII] and Pa-beta lines at the DESI redshifts reach at most 3.7 sigma - their expected NIR line fluxes (about 1e-17) are below the stacked sigma (median {sigmed:.2f}e-17), so they validate continuum and wavelength (extracted/catalogue fnu about 1.1 for clean examples) but do not demonstrate line recovery. (2) Pixel injections into candidate/target extracts (2,4,8,16e-17 erg/s/cm2 at six wavelengths, ~1,620 stacks per flux): recovered/injected medians 0.99, 0.98, 0.98, 0.98; fraction recovered at S/N>=6: 2.7%, 2.7%, 3.5%, 51%. (3) Control sample at the frozen cuts: 3 of 152 pass (gal_033351, gal_094014, vstar_033379; all three are the same sky objects as candidate-sample passers pfac_011820/011833 and one further control object). (4) Anti-line: 422 of 1,673 candidates and 39 of 152 controls have min S/N <= -6, showing the raw statistic has heavy tails from continuum breaks; the cmag, continuum-ratio, half-split and blank-maximum cuts are what reduce 577 objects with max S/N>=6 to 23.
- **Contamination lesson.** The largest peaks in the whole control sample (S/N 27-143) are bright neighbours: cmag 14.5-18 at the peak and extracted flux 15-270 times the catalogue flux. The frozen cmag>21 and continuum-ratio 0.6-1.7 cuts remove them; every claimed candidate has cmag>=21.1 (or no contaminant, cmag=99) and continuum ratio 0.62-1.50.
- **Pixel verification.** Median 2-D rectified cutouts for all 23 passers (16_pixel_check.py): the five strongest shown in the images; emission knots sit within 7 px cross-dispersion of the predicted trace for 21 passers. Two (pfac_004970 at -17 px, pfac_036296 at -20 px) peak at the cut edge and are rejected as neighbour traces. All passers are from the single grism date 2026-10-17 (10-21 exposures each, on up to three detectors across dithers).
- **Latent-image test (all 18 candidates).** For every candidate, the two preceding exposures on the same detector were examined at the direct pixel (10_latent.py, after code/transients2/21_latent_check.py; completed 2026-12-12 after coordinator review revealed the first run covered only the six strongest - this is completion of the required test in RULES S6, not a change to any cut): 582 predecessor pairs in total (20-56 per candidate), 0 show a saturated pixel within 3 px or a catalogue source brighter than AB 18 within 6 px. Brightest predecessor source within 6 px is AB 21.87 or fainter, or none, for every candidate; the brightest within 40 px is AB 14.72 for pfac_005605 (40 px away; no source within 6 px) and AB 14.88 for pfac_026233, likewise outside 6 px. Largest idle time before a detection exposure whose predecessor is in another visit is 55 s in all cases. All 18 pass; none was removed.

## Measured
Line flux is the continuum-subtracted line-sum at the peak wavelength (1 nm grid), in units of 1e-15 erg/s/cm2 in this table (attached table gives 1e-17 units). Wavelength accuracy is about 2-4 nm; line widths are broadened by the +-5-row box and zero-point jitter to roughly 10 nm.

| Name | RA, Dec (deg) | F158 | Line (nm) | Flux (1e-15) | S/N | sigma (1e-17) | r50 (arcsec) |
|---|---|---|---|---|---|---|---|
""" + rows_md + """

The attached passers table also lists cmag, continuum ratio, half-split S/N, frame count, cross-dispersion peak offset, SIMBAD matches and the verdict for all 23 frozen-cut passers, including the five excluded objects.

## Inferred
- **Line identifications are tentative.** For most objects the single strong line is consistent with H-alpha at z=0.6-1.8 (with [NII] blended within the peak) or, for a few, [OIII] 5007 at z=1.4-2.5; the [OIII]4959 companion separation matches for pfac_026233 (4959 at about 1368 nm, 23 sigma in the stack) and pfac_030258, and [OIII] is present at the H-alpha position for pfac_032769 (z=1.55 hypothesis: [OIII]5007 at 1276 nm, 9 sigma). No redshift is claimed as measured: no object has a second independent line at >=5 sigma with a wavelength ratio matching a known pair within tolerance, except the [OIII] doublet cases just named, whose H-alpha counterparts are absent or weak.
- **Class.** Point-like (r50 0.13-0.18 arcsec) strong-line objects such as pfac_004661, pfac_007237 and pfac_010943 are compact emission-line galaxies or AGN; extended ones (r50 0.35-0.77 arcsec, e.g. pfac_012527, pfac_018176) are galaxies. No object is classified as a planetary nebula, H II region, Wolf-Rayet or Be star: all are extragalactic-field sources at F158 18.0-22.4 with no Galactic emission-line catalogue match. The two control-sample passers (a compact galaxy and a variable-star-catalogue point source) show the sample can contain such contaminants at the few-object level.
- **Sensitivity.** Median stacked sigma is {sigmed:.2f}e-17 erg/s/cm2 per 1 nm grid point; the 6-sigma line-flux limit is therefore about 1.2-1.8e-16 erg/s/cm2 for a typical object, matching the injection recovery (51% at 1.6e-16). Fainter lines, and lines on the excluded detectors, are not searched.

## Confidence
That the 18 listed objects have a real spectral feature at the stated wavelength, centred on their traces in the median 2-D cutouts, is measured. That the feature is an unresolved emission line rather than a continuum break mis-subtracted is supported by the narrow peaks and flat baselines in the spectra but not proven for the weakest (S/N 6.5-7.5) objects. Redshift and class identifications are tentative by the criteria above. The single-date stacking is mitigated by 10-21 exposures per object across dithers and detectors, by the half-split requirement, and by the per-candidate latent test on all 18 (582 predecessor pairs, 0 hits); a second grism epoch does not exist in the release for this field.

## Left out
- Detectors WFI04-WFI18 in PFAC (geometry unusable, see Evidence), all frames not in the highz cache (the full 810-detector-exposure 1088 grism set was not downloaded), and the prism data (used only in the parent project's T-dwarf/dropout work, not searched here).
- 1,507 of the 3,180 selected sources (no >=3 frames on usable detectors) and everything fainter than F158 22.5 or brighter than 18.0.
- gal_023600 (20 sigma at 1772 nm in controls; fails the frozen blank-maximum cut in the candidate sample), pfac_004970 and pfac_036296 (pixel-edge neighbour traces), pfac_003398 (SIMBAD-known Gaia AGN).
- Program 1089 (NGC 1433 field) was attempted as a second field and stopped at geometry: its only imaging catalogue at the grism pointing is a single F158 exposure, per-exposure clean stars are 6 (against 13-20 in PFAC) with a single-band SED, giving about 18 tightened stars per detector over three exposures, below the frozen usable threshold of 40. No 1089 candidate search was run.
- Euclid grism emission-line catalogues, NED and VizieR were not checked (see known_check).

## Open questions
- A second grism epoch or prism spectrum (program 1084 prism covers this field; three prism detectors passed the geometry stage) would confirm the lines and redshifts; the present release's prism frames for PFAC were not stacked for these objects.
- Checking Euclid NISP grism emission-line catalogues in the PFAC/Euclid Deep Field South overlap would test novelty against that survey.
- Whether the point-like strong-line objects are AGN can be tested with their line widths and [NII]/H-alpha ratios once the blend is resolved by a higher-resolution spectrum.

## Reproduce
Code and tables are attached; run_all.sh lists the commands in order (gated drivers: driver_pfac*.sh steps are in run_all.sh). Inputs: Roman Level-2 grism frames and Level-4 catalogues (STScI public bucket); PFAC master catalogue and DESI field table from the project highz search (read-only copies).

## Corrections
None.
"""
md=md.replace("{sigmed:.2f}","%.2f"%sigmed)
open(SRC+"/"+ID+".md","w").write(md)
print("wrote entry, short len",len(short),"new",len(NEW))
