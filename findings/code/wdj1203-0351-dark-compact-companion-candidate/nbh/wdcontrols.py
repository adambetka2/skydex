"""Control (cuts loosened: the strict cuts leave only the target itself in all of DR4) white dwarfs for the false-alarm test: Gaia DR4 sources like WD 3600784101453881088 (G 18.9-19.9,
bp_rp 0.3-1.2, RUWE 2-3, parallax_over_error > 10, clean ipd, |b| > 20, WD locus). Queried in HEALPix level-2
source_id slices so each anonymous TAP job stays under 60 s."""
import sys, time, numpy as np, pandas as pd
from nbh.gaia import q
out = './data/wd_controls.parquet'
step = 2**35 * 4**10
rng = np.random.default_rng(3); pix = rng.permutation(192)
need = int(sys.argv[1]) if len(sys.argv) > 1 else 80
generic = len(sys.argv) > 2 and sys.argv[2] == 'generic'
if generic: out = out.replace('.parquet', '_generic.parquet')
got = []
for p in pix:
    t0 = time.time()
    try:
      if generic:
        c = q(f'''select source_id, ra, dec, b, parallax, parallax_error, phot_g_mean_mag, bp_rp, ruwe, astrometric_excess_noise,
 ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, visibility_periods_used from gaiadr4.gaia_source
 where source_id between {p*step} and {(p+1)*step-1} and phot_g_mean_mag between 19.1 and 19.7 and ruwe between 2.2 and 2.7
 and astrometric_params = 95 and ipd_frac_multi_peak <= 2''', tries=2)
      else:
        c = q(f'''select source_id, ra, dec, b, parallax, parallax_error, phot_g_mean_mag, bp_rp, ruwe, astrometric_excess_noise,
 ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, visibility_periods_used from gaiadr4.gaia_source
 where source_id between {p*step} and {(p+1)*step-1} and parallax > 3 and phot_g_mean_mag between 18.7 and 20.2
 and ruwe between 1.8 and 3.5 and bp_rp between 0.2 and 1.3 and parallax_over_error > 5 and ipd_frac_multi_peak <= 5''', tries=2)
    except Exception as e:
        print(p, 'fail', str(e)[:80], flush=True); continue
    if generic:
        c = c[(c.b.abs() > 20) & (c.ipd_gof_harmonic_amplitude < 0.15)].head(8)
    else:
      c = c[(c.b.abs() > 15) & (c.ipd_gof_harmonic_amplitude < 0.2) & (c.phot_g_mean_mag + 5 * np.log10(c.parallax / 100) > 10 + 3 * c.bp_rp) & (c.source_id != 3600784101453881088)]
    got.append(c); n = sum(len(x) for x in got)
    print(p, len(c), 'total', n, f'{time.time()-t0:.0f}s', flush=True)
    if n >= need: break
pd.concat(got).to_parquet(out)
