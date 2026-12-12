"""Set-up of the shift-and-stack search of one DECam sequence for SH-R1020-007 (rules: RULES_C, 'DECISIONS' / C6).
For each CCD of the middle exposure: the samples of T whose N-body position at mid-sequence, seen from Cerro Tololo (MPC code
807), falls on it; their weighted mean track; the lattice of rate offsets (0.2 arcsec/h) that covers every covered sample.
usage: python -I code/satellite/C6a_setup.py <label>
-> work/satellite/B4/config_<label>.json (read by B4_stack.py), B4/ccd_list_<label>.txt, C/C6_<label>_samples.npz, C/C6_<label>_setup.txt"""
import os; os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
import sys, json, warnings, numpy as np, pandas as pd
warnings.simplefilter("ignore")
sys.path.insert(0, "code/satellite"); sys.path.insert(0, "code/movers")
import clib, orbfit
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
label = sys.argv[1]; W = "work/satellite"; D = "%s/decam/%s" % (W, label); OBJ = "SH-R1020-007"; out = open("%s/C/C6_%s_setup.txt" % (W, label), "w")
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
M = pd.read_csv(D + "/manifest.csv"); have = M[[os.path.exists("%s/%s" % (D, f)) for f in M.fn]].reset_index(drop=True); mid = have.iloc[len(have) // 2]
tm = M.mjd.values + M.exposure.values / 2 / 86400.0; t_mid = float(np.median(tm)); grid_t = np.arange(tm.min() - 15 / 1440.0, tm.max() + 15.1 / 1440.0, 10 / 1440.0)
say("%s: %d exposures listed, %d on disk; mid-exposure times MJD %.5f to %.5f (%.2f h); reference exposure %s" % (label, len(M), len(have), tm.min(), tm.max(), (tm.max() - tm.min()) * 24, mid.fn))
c = dict(np.load("%s/C/%s_cloud_T.npz" % (W, OBJ))); w = c["w"] / c["w"].sum(); t0 = float(c["t0"]); ps, vs = clib.sun_bary(np.array([t0])); rh, vh = clib.kepler(c["r"], c["v"], t0 - c["temit"])
eph = orbfit.Ephem(min(grid_t.min(), t0) - 5, max(grid_t.max(), t0) + 5); tt = Time(grid_t, format="mjd", scale="utc"); Rs, Vs = orbfit.site_bary("807", tt)
ra, dec, rho = orbfit.observe(eph, rh + ps, vh + vs, Time(t0, format="mjd", scale="utc").tdb.mjd, tt.tdb.mjd, Rs); ra = np.degrees(ra); dec = np.degrees(dec)          # (nt, N)
im = int(np.argmin(np.abs(grid_t - t_mid))); ram, decm = ra[im], dec[im]; cd = np.cos(np.radians(np.median(decm)))
# linear rate of every sample over the sequence (arcsec/h east, north)
th = (grid_t - grid_t[im]) * 24.0; A_ = np.c_[np.ones(len(th)), th]; E_ = (ra - ram[None, :]) * cd * 3600.0; N_ = (dec - decm[None, :]) * 3600.0
cE = np.linalg.lstsq(A_, E_, rcond=None)[0]; cN = np.linalg.lstsq(A_, N_, rcond=None)[0]; rE, rN = cE[1], cN[1]
Mfl = c["e"] <= 0.6; cb = dict(np.load("%s/C/%s_cloud_B.npz" % (W, OBJ)))
near = clib.sep_deg(ram, decm, float(mid.ra_center), float(mid.dec_center)) < 1.3
say("T at mid-sequence: %.3f of its weight within 1.3 deg of the field centre (%.3f %+.3f); rate of those samples: east %.2f to %.2f, north %.2f to %.2f arcsec/h; distance %.1f to %.1f au" % (
    w[near].sum(), mid.ra_center, mid.dec_center, rE[near].min(), rE[near].max(), rN[near].min(), rN[near].max(), rho[im][near].min(), rho[im][near].max()))
per = {}; rows = []; ccd_of = np.full(len(w), "", dtype=object); xs = np.full(len(w), np.nan); ys = np.full(len(w), np.nan)
with fits.open("%s/%s" % (D, mid.fn), memmap=True) as hd:
    for h in hd[1:]:
        nm = h.header.get("EXTNAME"); wc = WCS(h.header); nx, ny = h.header["NAXIS1"], h.header["NAXIS2"]; idx = np.where(near)[0]
        xy = wc.all_world2pix(np.c_[ram[idx], decm[idx]], 0, quiet=True); on = (xy[:, 0] >= 0) & (xy[:, 0] < nx) & (xy[:, 1] >= 0) & (xy[:, 1] < ny); k = idx[on]
        if not len(k): continue
        ccd_of[k] = nm; xs[k] = xy[on, 0]; ys[k] = xy[on, 1]; ww = w[k] / w[k].sum(); mra = (ra[:, k] * ww[None, :]).sum(1); mdec = (dec[:, k] * ww[None, :]).sum(1); mE = float((rE[k] * ww).sum()); mN = float((rN[k] * ww).sum())
        dE = rE[k] - mE; dN = rN[k] - mN; ge = np.arange(np.floor((dE.min() - 0.1) / 0.2), np.ceil((dE.max() + 0.1) / 0.2) + 1) * 0.2; gn = np.arange(np.floor((dN.min() - 0.1) / 0.2), np.ceil((dN.max() + 0.1) / 0.2) + 1) * 0.2
        grid = [(round(float(a), 2), round(float(b), 2)) for a in ge for b in gn if (np.hypot(dE - a, dN - b) < 0.25).any()]
        if (0.0, 0.0) not in grid: grid.append((0.0, 0.0))
        inner = (xy[on, 0] >= 40) & (xy[on, 0] < nx - 40) & (xy[on, 1] >= 40) & (xy[on, 1] < ny - 40)
        per[nm] = dict(eph=[[float(t), float(a), float(b)] for t, a, b in zip(grid_t, mra, mdec)], grid=grid, inj_radius=float(max(0.16, np.hypot(dE, dN).max())), mean_rate=[mE, mN])
        rows.append(dict(ccd=nm, n=len(k), w_T=w[k].sum(), w_T_inner=w[k][inner].sum(), w_M=w[k][Mfl[k]].sum() / w[Mfl].sum(), w_M_inner=w[k][inner & Mfl[k]].sum() / w[Mfl].sum(), mean_E=mE, mean_N=mN, dE_min=dE.min(), dE_max=dE.max(), dN_min=dN.min(), dN_max=dN.max(), n_rates=len(grid),
                         e_med=np.median(c["e"][k]), rho_med=np.median(rho[im][k])))
R = pd.DataFrame(rows).sort_values("w_T", ascending=False); R.round(4).to_csv("%s/C/C6_%s_ccds.csv" % (W, label), index=False); say(R.round(4).to_string(index=False))
say("CCDs holding samples: %d; T on them %.4f (20 binned px from the edges: %.4f); M %.4f (%.4f); rate vectors per CCD %d to %d" % (len(R), R.w_T.sum(), R.w_T_inner.sum(), R.w_M.sum(), R.w_M_inner.sum(), R.n_rates.min(), R.n_rates.max()))
k = np.where(ccd_of != "")[0]; ww = w[k] / w[k].sum()
json.dump(dict(rate=[float((rE[k] * ww).sum()), float((rN[k] * ww).sum())], eph=[[float(t), float(a), float(b)] for t, a, b in zip(grid_t, (ra[:, k] * ww[None, :]).sum(1), (dec[:, k] * ww[None, :]).sum(1))], per_ccd=per), open("%s/B4/config_%s.json" % (W, label), "w"))
open("%s/B4/ccd_list_%s.txt" % (W, label), "w").write("\n".join(R.ccd) + "\n")
np.savez_compressed("%s/C/C6_%s_samples.npz" % (W, label), k=k, ccd=ccd_of[k].astype(str), x=xs[k], y=ys[k], ra=ram[k], dec=decm[k], rE=rE[k], rN=rN[k], w=w[k], e=c["e"][k], a=c["a"][k], q=c["q"][k], inc=c["inc"][k], rho=rho[im][k], t_mid=grid_t[im], grid_t=grid_t,
                    ra_t=ra[:, k].astype(np.float64), dec_t=dec[:, k].astype(np.float64))
out.close()
