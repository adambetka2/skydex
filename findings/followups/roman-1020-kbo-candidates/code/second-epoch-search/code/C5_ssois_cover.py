"""C3 of RULES_C (note C-5): covered fractions from the Solar System Object Image Search used as the footprint test.
Input: frames_ssois_mc.csv (for each of 60 random samples of B and 120 of T, every archive image whose footprint holds that
orbit's position at the image's time). Per image: share of the samples of each family that fall on it; expected magnitude and
depth by the C3 rule for DECam, MegaCam, HSC and Suprime-Cam; groups by the rule (3 or more deep frames of one telescope, one
target field, start times within 1.5 d) and stack groups (10 or more frames, one telescope, band, target field and night, stack
limit >= expected + 0.8), with the share of each family inside at least one frame of the group.
usage: C5_ssois_cover.py -> work/satellite/C/ssois_frames_cover.csv, ssois_groups.csv, ssois_cover.txt"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import sys, numpy as np, pandas as pd
W = "work/satellite/C"; out = open(W + "/ssois_cover.txt", "w"); pd.set_option("display.width", 260); pd.set_option("display.max_colwidth", 40)
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
R_ = 24.33; EXPM = dict(g=R_ + 0.7, r=R_, i=R_ - 0.3, z=R_ - 0.4, y=R_ - 0.4, VR=R_ + 0.2, gri=R_ + 0.2, B=R_ + 1.0, V=R_ + 0.4)
M0 = {"CTIO-4m/DECam": dict(g=21.6, r=21.4, i=20.9, z=20.2, VR=21.8), "CFHT/MegaCam": dict(g=21.8, r=21.5, i=21.0, z=20.0, gri=21.9), "Subaru/HSC": dict(g=22.6, r=22.3, i=21.9, z=21.2, y=20.4), "Subaru/SuprimeCam": dict(B=22.6, V=22.6, g=22.6, r=22.3, i=21.9, z=21.2)}
def band(tel, f):
    f = str(f)
    if tel == "CTIO-4m/DECam": return f if f in ("g", "r", "i", "z", "VR") else ("y" if f == "Y" else None)
    if tel == "CFHT/MegaCam": return {"g": "g", "r": "r", "i": "i", "z": "z", "gri": "gri"}.get(f.split(".")[0].lower())
    if tel == "Subaru/HSC": return {"G": "g", "R": "r", "R2": "r", "I": "i", "I2": "i", "Z": "z", "Y": "y"}.get(f.upper().replace("HSC-", ""))
    if tel == "Subaru/SuprimeCam": return {"W-J-B": "B", "W-J-V": "V", "W-C-RC": "r", "W-S-R+": "r", "W-C-IC": "i", "W-S-I+": "i", "W-S-Z+": "z", "W-S-G+": "g"}.get(f.upper())
    return None
D = pd.read_csv(W + "/frames_ssois_mc.csv"); O = pd.read_csv(W + "/ssois_mc_orbits.csv"); nB = (O.set == "B").sum(); nT = (O.set == "T").sum(); D["tel"] = D["Telescope/Instrument"]
got = D.groupby("set").k.nunique().to_dict(); say("SSOIS as footprint test: %d samples of B and %d of T asked; with at least one image: %s; %d rows, %d images, 2012-01-01 to 2026-12-08" % (nB, nT, got, len(D), D.Image.nunique()))
# DECam: one row per exposure (raw and three pipeline products share a start time)
D["key"] = np.where(D.tel == "CTIO-4m/DECam", "c4d_" + D.MJD.round(4).astype(str), D.Image.astype(str))
F = D.groupby(["tel", "key"]).agg(image=("Image", "first"), mjd=("MJD", "first"), filt=("Filter", "first"), exptime=("Exptime", "first"), target=("Image_target", "first"), ra=("Object_RA", "mean"), dec=("Object_Dec", "mean"),
                                  nB=("k", lambda x: 0), nT=("k", lambda x: 0)).reset_index()
hb = D[D.set == "B"].drop_duplicates(["tel", "key", "k"]).groupby(["tel", "key"]).size(); ht = D[D.set == "T"].drop_duplicates(["tel", "key", "k"]).groupby(["tel", "key"]).size()
F = F.set_index(["tel", "key"]); F["nB"] = hb.reindex(F.index).fillna(0).astype(int); F["nT"] = ht.reindex(F.index).fillna(0).astype(int); F = F.reset_index(); F["w_B"] = F.nB / nB; F["w_T"] = F.nT / nT
F["band"] = [band(t, f) for t, f in zip(F.tel, F.filt)]; F["expected"] = [EXPM.get(b, np.nan) if b else np.nan for b in F.band]
F["limit"] = [M0[t].get(b, np.nan) + 1.25 * np.log10(max(x, 1)) if (b and t in M0) else np.nan for t, b, x in zip(F.tel, F.band, F.exptime)]; F["deep"] = F.limit >= F.expected + 0.3; F["night"] = np.floor(F.mjd - 0.5 + 10 / 24.0)
F["date"] = [str(pd.Timestamp("1858-11-17") + pd.Timedelta(days=float(x)))[:16] for x in F.mjd]; F.round(5).to_csv(W + "/ssois_frames_cover.csv", index=False)
t = F.groupby("tel").agg(images=("key", "size"), exp_median=("exptime", "median"), exp_max=("exptime", "max"), deep=("deep", "sum"), max_w_T=("w_T", "max"), max_w_B=("w_B", "max"), first=("date", "min"), last=("date", "max")).sort_values("images", ascending=False)
say("\nimages holding at least one sample, by instrument (deep = by the C3 rule, assessed for DECam, MegaCam, HSC, Suprime-Cam only):"); say(t.round(3).to_string())
S = {(r.set, r.k) for r in O.itertuples()}
def share(keys, tel, tag):
    m = D[(D.tel == tel) & D.key.isin(keys) & (D.set == tag)]; return m.k.nunique() / (nB if tag == "B" else nT)
G = []
for tel in M0:
    f = F[(F.tel == tel)].sort_values("mjd")
    # groups by the rule
    d = f[f.deep].copy(); d["grp"] = -1; g = 0
    for i in d.index:
        if d.at[i, "grp"] >= 0: continue
        m = (d.grp < 0) & (np.abs(d.mjd - d.at[i, "mjd"]) < 1.5) & (d.target == d.at[i, "target"]); d.loc[m, "grp"] = g; g += 1
    for _, q in d.groupby("grp"):
        G.append(dict(kind="rule", tel=tel, date=q.date.min(), target=q.target.iloc[0], bands="".join(sorted(set(q.band))), n=len(q), exptime_med=q.exptime.median(), limit=q.limit.median(), expected=q.expected.median(), stack_limit=np.nan, counts=len(q) >= 3,
                      w_T=share(set(q.key), tel, "T"), w_B=share(set(q.key), tel, "B"), ra=q.ra.mean(), dec=q.dec.mean(), images=" ".join(q.image.astype(str).str.split().str[0].head(300))))
    for (b, nt, tg), q in f[f.band.notna()].groupby(["band", "night", "target"]):
        if len(q) < 10: continue
        lim = q.limit.median() + 1.25 * np.log10(len(q))
        G.append(dict(kind="stack", tel=tel, date=q.date.min(), target=tg, bands=b, n=len(q), exptime_med=q.exptime.median(), limit=q.limit.median(), expected=q.expected.median(), stack_limit=lim, counts=bool(lim >= q.expected.median() + 0.8),
                      w_T=share(set(q.key), tel, "T"), w_B=share(set(q.key), tel, "B"), ra=q.ra.mean(), dec=q.dec.mean(), images=" ".join(q.image.astype(str).str.split().str[0].head(300))))
G = pd.DataFrame(G); G["score"] = G.w_T * G.n * G.counts; G = G.sort_values(["counts", "score"], ascending=False); G.round(4).to_csv(W + "/ssois_groups.csv", index=False)
for kind in ("rule", "stack"):
    q = G[(G.kind == kind) & G.counts]; say("\n%s groups that count: %d" % (kind, len(q)))
    if len(q): say(q.drop(columns=["images", "kind", "counts", "score"]).round(3).to_string(index=False))
    q = G[(G.kind == kind) & ~G.counts]; say("%s groups that do not count (fewer than 3 deep frames, or stack too shallow): %d; largest share of T among them %.3f, of B %.3f" % (kind, len(q), q.w_T.max() if len(q) else 0, q.w_B.max() if len(q) else 0))
say("\nshare of each family inside at least one counting group (rule or stack), by instrument, and inside any image at all:")
for tel in M0:
    keys = set(); gg = G[(G.tel == tel) & G.counts]
    for im in gg.images: keys |= set(im.split())
    f = F[F.tel == tel]; kk = set(f.key[f.image.astype(str).str.split().str[0].isin(keys)]); dk = set(f.key[f.deep])
    say("  %-18s counting groups: T %.3f, B %.3f | any deep single frame: T %.3f, B %.3f | any image: T %.3f, B %.3f" % (tel, share(kk, tel, "T"), share(kk, tel, "B"), share(dk, tel, "T"), share(dk, tel, "B"), share(set(f.key), tel, "T"), share(set(f.key), tel, "B")))
out.close()
