import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1"); os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
# Step 3+4: null calibration, matching, frozen candidate cuts, controls. See RULES.md.
import glob, json
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

SLIM = sorted(glob.glob("work/muse_binaries/cat_slim/*/*.parquet"))
print("slim files:", len(SLIM), flush=True)
df = pd.concat([pd.read_parquet(f) for f in SLIM], ignore_index=True)
print("rows (mag 17.0-21.5 window):", len(df), flush=True)
df["ra_use"] = np.where(np.isfinite(df["ra_psf"]), df["ra_psf"], df["ra"])
df["dec_use"] = np.where(np.isfinite(df["dec_psf"]), df["dec_psf"], df["dec"])
df["snr"] = df["psf_flux"] / df["psf_flux_err"]
df["magbin"] = np.floor((df["mag"] - 17.5) / 0.5).astype(int)

primary = ((df["mag"] >= 17.5) & (df["mag"] <= 21.0) & (df["snr"] > 50) &
           (df["nn_distance"] > 1.0) & (~df["is_extended"].fillna(False)) &
           (df["x_psf"] >= 20) & (df["x_psf"] <= 4060) & (df["y_psf"] >= 20) & (df["y_psf"] <= 4060))
df["primary"] = primary
print("primary rows:", int(primary.sum()), flush=True)

# ---- flag-bit costs (measure, do not blindly reject) ----
lines = []
for col in ["image_flags", "warning_flags", "psf_flags"]:
    v = df.loc[primary, col].fillna(0).astype(np.int64).values
    costs = []
    for b in range(32):
        frac = float(np.mean((v >> b) & 1)) if len(v) else 0.0
        if frac > 0.005:
            costs.append(f"bit{b}(2^{b})={frac:.3f}")
    lines.append(f"{col}: bits in >0.5% of primary rows: " + (", ".join(costs) if costs else "none"))
lines.append("OTHER_BAD_PIXEL (image_flags bit30) fraction of primary: "
             f"{float(np.mean(((df.loc[primary,'image_flags'].fillna(0).astype(np.int64).values>>30)&1))):.4f}")
lines.append("primary rows with image_flags==0: "
             f"{float(np.mean(df.loc[primary,'image_flags'].fillna(0).values==0)):.4f}")

def add_excess(d, pa_col="orientation_sky"):
    """Per (exp,det,magbin) locus on e = ellipticity*exp(2i*PA); adds de,z_e,semi_z,sharp_z,e_med_abs,pa_med_sky."""
    pa = np.deg2rad(d[pa_col].values.astype(float))
    e = d["ellipticity"].values.astype(float) * np.exp(2j * pa)
    d = d.copy(); d["de"] = np.nan; d["z_e"] = np.nan; d["semi_z"] = np.nan; d["sharp_z"] = np.nan
    d["e_med_abs"] = np.nan; d["e_med_pa"] = np.nan
    keys = [d["prog"].values, d["exp"].values, d["det"].values, d["magbin"].values]
    if "qx" in d.columns:  # v2 amendment: quadrant-binned locus
        keys += [d["qx"].values, d["qy"].values]
    frame = pd.DataFrame({f"k{i}": k for i, k in enumerate(keys)})
    # pooled fallback locus per (exp,det)
    def locus(idx):
        ee = e[idx]
        med = np.median(ee.real) + 1j * np.median(ee.imag)
        dev = np.concatenate([ee.real - med.real, ee.imag - med.imag])
        sig = 1.4826 * np.median(np.abs(dev - np.median(dev)))
        sm = d["semimajor"].values[idx]; smed = np.median(sm)
        ssig = 1.4826 * np.median(np.abs(sm - smed))
        sh = d["sharpness"].values[idx]; shmed = np.median(sh)
        ssig2 = 1.4826 * np.median(np.abs(sh - shmed))
        return med, max(sig, 1e-4), smed, max(ssig, 1e-4), shmed, max(ssig2, 1e-4)
    pooled = {}
    for (e1, e2), idx in d.groupby([d["exp"], d["det"]]).groups.items():
        pooled[(e1, e2)] = locus(np.asarray(idx))
    for _, idx in frame.groupby(list(frame.columns)).groups.items():
        idx = np.asarray(idx)
        if len(idx) >= 30:
            med, sig, smed, ssig, shmed, ssig2 = locus(idx)
        else:
            med, sig, smed, ssig, shmed, ssig2 = pooled[(d["exp"].values[idx[0]], d["det"].values[idx[0]])]
        dev = np.abs(e[idx] - med)
        d.loc[idx, "de"] = dev; d.loc[idx, "z_e"] = dev / sig
        d.loc[idx, "semi_z"] = (d["semimajor"].values[idx] - smed) / ssig
        d.loc[idx, "sharp_z"] = (d["sharpness"].values[idx] - shmed) / ssig2
        d.loc[idx, "e_med_abs"] = abs(med)
        d.loc[idx, "e_med_pa"] = (0.5 * np.angle(med, deg=True)) % 180.0
    return d

prim = df[df["primary"]].copy().reset_index(drop=True)
prim["qx"] = (prim["x_psf"] >= 2044).astype(int); prim["qy"] = (prim["y_psf"] >= 2044).astype(int)
prim = add_excess(prim, "orientation_sky")
# Amendment 2026-12-12: 1049 F062+F158 form one matched group (mosaic); others per filter.
prim["grp"] = np.where(prim["prog"] == "1049", "1049both",
                       prim["prog"].astype(str) + "_" + prim["filt"].astype(str))
prim.to_parquet("work/muse_binaries/primary_with_excess.parquet")

# locus / anisotropy summary per detector
loc = (prim.groupby(["prog", "filt", "det"]).agg(
    n=("z_e", "size"), e_med_abs_med=("e_med_abs", "median"),
    z_e_p99=("z_e", lambda s: float(np.nanpercentile(s, 99))),
    frac_z6=("z_e", lambda s: float(np.mean(np.asarray(s) > 6))),
    semi_med=("semimajor", "median"), sharp_med=("sharpness", "median")).reset_index())
loc.to_csv("work/muse_binaries/locus_by_detector.csv", index=False)
lines.append("\nPer-detector locus (pooled exposures):")
lines.append(loc.to_string(index=False))

def axial_stats(pa_deg):
    z = np.exp(2j * np.deg2rad(np.asarray(pa_deg, float)))
    R = abs(np.mean(z)) if len(z) else 0.0
    mean_pa = (0.5 * np.angle(np.mean(z), deg=True)) % 180.0 if len(z) else np.nan
    disp = np.degrees(np.sqrt(max(-2 * np.log(max(R, 1e-9)), 0.0))) / 2.0 if len(z) > 1 else 0.0
    return mean_pa, R, disp

def build_masters(dgroup):
    """Cluster rows of one (prog,filt) across exposures by sky position (0.3 arcsec)."""
    exps = sorted(dgroup["exp"].unique())
    ra0 = float(np.median(dgroup["ra_use"])); dec0 = float(np.median(dgroup["dec_use"]))
    def xy(ra, dec):
        return np.column_stack([(np.asarray(ra) - ra0) * np.cos(np.deg2rad(dec0)) * 3600.0,
                                (np.asarray(dec) - dec0) * 3600.0])
    masters_ra, masters_dec, obs = [], [], []   # obs: list of lists of row indices into dgroup (positional)
    pos_of = dgroup.reset_index(drop=True)
    for e in exps:
        sub = pos_of[pos_of["exp"] == e]
        idxs = np.asarray(sub.index)
        pts = xy(sub["ra_use"].values, sub["dec_use"].values)
        if masters_ra:
            tree = cKDTree(xy(np.array(masters_ra), np.array(masters_dec)))
            dist, nn = tree.query(pts, distance_upper_bound=0.3)
            used = set()
            for j, (dd, m) in enumerate(zip(dist, nn)):
                if np.isfinite(dd) and m not in used:
                    obs[m].append(int(idxs[j])); used.add(m)
                else:
                    masters_ra.append(sub["ra_use"].values[j]); masters_dec.append(sub["dec_use"].values[j])
                    obs.append([int(idxs[j])])
            # rebuild masters arrays after additions (tree stale next exposure handled by loop)
            masters_ra = list(masters_ra); masters_dec = list(masters_dec)
        else:
            for j in range(len(idxs)):
                masters_ra.append(sub["ra_use"].values[j]); masters_dec.append(sub["dec_use"].values[j])
                obs.append([int(idxs[j])])
    return pos_of, masters_ra, masters_dec, obs

def evaluate(dgroup, pa_col="orientation_sky"):
    pos_of, mra, mdec, obs = build_masters(dgroup)
    rows = []
    cut = {}
    n_matched3 = 0; n_z = 0; n_semi = 0; n_pa = 0
    cand_obs = []
    for mi, o in enumerate(obs):
        if len(o) < 3: continue
        n_matched3 += 1
        sub = pos_of.iloc[o]
        z_ok = (sub["z_e"].values > 6) & (sub["de"].values > 0.12)
        if z_ok.sum() < 3: continue
        n_z += 1
        if (sub["semi_z"].values > 3).sum() < 2: continue
        n_semi += 1
        pas = sub[pa_col].values[z_ok]
        mean_pa, R, disp = axial_stats(pas)
        if not (R >= 0.80 and disp <= 25.0): continue
        n_pa += 1
        rolls = sub["roll_ref"].values
        rec = dict(master=mi, ra=float(mra[mi]), dec=float(mdec[mi]), prog=sub["prog"].iloc[0],
                   filt=";".join(sorted({str(x) for x in sub["filt"].values})), n_obs=len(o), n_z=int(z_ok.sum()),
                   mag_med=float(np.median(sub["mag"].values)), pa_sky_mean=float(mean_pa),
                   pa_R=float(R), pa_disp_deg=float(disp), roll_range=float(rolls.max() - rolls.min()),
                   dets=";".join(sorted({str(int(x)) for x in sub["det"].values})),
                   exps=";".join(sorted({str(x) for x in sub["exp"].values})),
                   de_med=float(np.median(sub["de"].values[z_ok])),
                   z_med=float(np.median(sub["z_e"].values[z_ok])))
        rows.append(rec)
        for r_i in o:
            rr = pos_of.iloc[int(r_i)]
            cand_obs.append(dict(master=mi, prog=rr["prog"], exp=rr["exp"], filt=rr["filt"], det=int(rr["det"]),
                                 start=rr["start"], ra=float(rr["ra_use"]), dec=float(rr["dec_use"]),
                                 x_psf=float(rr["x_psf"]), y_psf=float(rr["y_psf"]), roll_ref=float(rr["roll_ref"]),
                                 mag=float(rr["mag"]), ellipticity=float(rr["ellipticity"]),
                                 orientation_sky=float(rr["orientation_sky"]), orientation_pix=float(rr["orientation_pix"]),
                                 semimajor=float(rr["semimajor"]), sharpness=float(rr["sharpness"]),
                                 de=float(rr["de"]), z_e=float(rr["z_e"]), semi_z=float(rr["semi_z"]),
                                 sharp_z=float(rr["sharp_z"]), nn_distance=float(rr["nn_distance"]),
                                 image_flags=int(rr["image_flags"]) if np.isfinite(rr["image_flags"]) else -1,
                                 psf_flux=float(rr["psf_flux"])))
    cut = dict(matched_ge3=n_matched3, z_de_ge3=n_z, semi_ge2=n_semi, final=n_pa)
    return rows, cand_obs, cut, len(obs)

cutflow = []
all_cand, all_obs = [], []
for grp, idx in prim.groupby("grp").groups.items():
    g = prim.loc[idx]
    rows, cobs, cut, nmast = evaluate(g)
    cutflow.append(dict(prog=grp, filt=grp, masters=nmast, **cut))
    all_cand += rows; all_obs += cobs
    print(grp, cut, "masters:", nmast, flush=True)
pd.DataFrame(cutflow).to_csv("work/muse_binaries/cutflow_real.csv", index=False)
pd.DataFrame(all_cand).to_csv("work/muse_binaries/candidates.csv", index=False)
pd.DataFrame(all_obs).to_csv("work/muse_binaries/candidate_obs.csv", index=False)

# ---- controls ----
# (b) PA-scrambled x20: permute orientation_sky within (exp,det,magbin); keep locus fixed.
rng_master = np.random.default_rng(20261212)
scr_counts = []
for it in range(10):
    d2 = prim.copy()
    d2["orientation_sky"] = d2["orientation_sky"].values
    for _, idx in d2.groupby(["exp", "det", "magbin", "qx", "qy"]).groups.items():
        idx = np.asarray(idx)
        d2.loc[idx, "orientation_sky"] = rng_master.permutation(d2["orientation_sky"].values[idx])
    d2 = add_excess(d2, "orientation_sky")
    tot = 0
    for grp, idx in d2.groupby("grp").groups.items():
        rows, _, cut, _ = evaluate(d2.loc[idx])
        tot += cut["final"]
    scr_counts.append(tot); print("PA scramble", it, tot, flush=True)
lines.append(f"\nPA-scrambled control (10, v2): counts={scr_counts} mean={np.mean(scr_counts):.2f}")

# (c) identity scramble x5: permute (z_e,de,semi_z,orientation_sky) within (exp,det,magbin), then match+evaluate.
id_counts = []
for it in range(3):
    d2 = prim.copy()
    cols = ["z_e", "de", "semi_z", "orientation_sky"]
    for _, idx in d2.groupby(["exp", "det", "magbin", "qx", "qy"]).groups.items():
        idx = np.asarray(idx)
        perm = rng_master.permutation(len(idx))
        for c in cols:
            d2.loc[idx, c] = d2[c].values[idx][perm]
    tot = 0
    for grp, idx in d2.groupby("grp").groups.items():
        rows, _, cut, _ = evaluate(d2.loc[idx])
        tot += cut["final"]
    id_counts.append(tot); print("identity scramble", it, tot, flush=True)
lines.append(f"identity-scrambled control (3, v2): counts={id_counts} mean={np.mean(id_counts):.2f}")

# (d) detector-frame PA consistency on real data
d3 = add_excess(prim, "orientation_pix")
tot_det = 0; det_rows = []
for grp, idx in d3.groupby("grp").groups.items():
    rows, _, cut, _ = evaluate(d3.loc[idx], pa_col="orientation_pix")
    tot_det += cut["final"]; det_rows += rows
lines.append(f"detector-frame (orientation_pix) candidate count: {tot_det}")
pd.DataFrame(det_rows).to_csv("work/muse_binaries/candidates_detframe.csv", index=False)

lines.append(f"\nREAL final candidates: {len(all_cand)}")
open("work/muse_binaries/null_report.txt", "w").write("\n".join(lines) + "\n")
print("\n".join(lines[-6:]))
