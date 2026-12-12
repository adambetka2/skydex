"""Pixel-level vetting of catalogue survivors (RULES.md P1–P5).
Downloads only needed L2 cutouts via HTTP range requests (code/muse_occulters/
calcut_copy.py, copied from code/lmcshort/calcut.py); nothing is retained on
disk except the small numeric summary. Cap: 60 survivors by S_box (frozen).
Usage: 05_pixelvet.py [--cap 60]
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse
import numpy as np
import pandas as pd

here = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(here, "..", ".."))
sys.path.insert(0, here)
import calcut_copy as CC  # noqa: E402  (uses common.http_range)

SRC_CFG = {
    "lmc": ("work/lmc/lc", "1018", "f146"),
    "m13": ("work/m13/lc", "1055", "f146"),
    "p1092": ("work/exoplanet/lc1092", "1092", "f184"),
}
_cache_exposures = {}


def exposures_for(src, det, date):
    key = (src, det, date)
    if key in _cache_exposures:
        return _cache_exposures[key]
    if src == "bulge1054":
        d = np.load(os.path.join(ROOT, "work", "bulge", "lc", det + ".npz"))
        out = dict(exp=[str(e) for e in d["exp"]], mjd=np.asarray(d["mjd"], "f8"),
                   dx=np.asarray(d["dx"]), dy=np.asarray(d["dy"]),
                   x=np.asarray(d["x"]), y=np.asarray(d["y"]), affine=np.asarray(d["affine"]))
    else:
        lcdir, prog, filt = SRC_CFG[src]
        inf = pd.read_csv(os.path.join(ROOT, lcdir, f"{det}_d{date}_exposures.csv"))
        ref = pd.read_parquet(os.path.join(ROOT, lcdir, f"{det}_d{date}_ref.parquet"))
        out = dict(exp=[str(e) for e in inf.exp.values], mjd=inf.mjd_mid.values,
                   affine_inf=inf, ref=ref)
    _cache_exposures[key] = out
    return out


def predict_xy(src, det, date, sid_row, i_exp):
    E = exposures_for(src, det, date)
    if src == "bulge1054":
        dxv = float(E["dx"][sid_row, i_exp]); dyv = float(E["dy"][sid_row, i_exp])
        if not (np.isfinite(dxv) and np.isfinite(dyv)):
            return float(E["x"][sid_row]), float(E["y"][sid_row])
        return float(E["x"][sid_row] + dxv), float(E["y"][sid_row] + dyv)
    ref, inf = E["ref"], E["affine_inf"]
    xr = float(ref.x_psf.values[sid_row]); yr = float(ref.y_psf.values[sid_row])
    X = (inf.sx.values[i_exp] + 2044) + inf.axx.values[i_exp] * (xr - 2044) + inf.axy.values[i_exp] * (yr - 2044)
    Y = (inf.sy.values[i_exp] + 2044) + inf.ayx.values[i_exp] * (yr - 2044) + inf.ayy.values[i_exp] * (yr - 2044)
    return float(X), float(Y)


def ap_sum(data, px, py, rad):
    half = data.shape[0] // 2
    yy, xx = np.mgrid[0:data.shape[0], 0:data.shape[1]]
    m = (xx - px) ** 2 + (yy - py) ** 2 <= rad ** 2
    v = data[m]
    v = v[np.isfinite(v)]
    return float(v.sum()) if v.size else np.nan


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--cap", type=int, default=400)  # A1-raised cap
    args = ap.parse_args()
    vet = pd.read_csv(os.path.join(ROOT, "work", "muse_occulters", "results", "vet_list.csv"))
    if len(vet) == 0:
        print("no survivors to vet"); return
    vet = vet.sort_values("S_box", ascending=False)
    todo, rest = vet.head(args.cap), vet.iloc[args.cap:]
    rows = []
    for _k, (_, r) in enumerate(todo.iterrows()):
        if _k % 25 == 0:
            print(f"vetting {_k}/{len(todo)}", flush=True)
        src, det, date = str(r["src"]), str(r["det"]), int(r["date"])
        sid_row = int(r["sid"]); i0 = int(r["istart"]); W = int(r["W"])
        prog = "1054" if src == "bulge1054" else SRC_CFG[src][1]
        filt = "f146" if src in ("lmc", "m13", "bulge1054") else SRC_CFG[src][2]
        detname = det.split("_")[-1] if src == "bulge1054" else det
        E = exposures_for(src, det, date)
        ne = len(E["exp"])
        in_idx = list(range(i0, i0 + W))
        base_idx = [i for i in (i0 - 2, i0 - 1, i0 + W, i0 + W + 1) if 0 <= i < ne]
        prev_idx = i0 - 1 if i0 - 1 >= 0 else None
        need = sorted(set(in_idx + base_idx + ([prev_idx] if prev_idx is not None and prev_idx not in base_idx else [])))
        meas = {}
        sat_prev = False
        try:
            for i in need:
                X, Y = predict_xy(src, det, date, sid_row, i)
                exp = E["exp"][i]
                key = f"roman/public/{prog}/L2/{exp}_{detname}_{filt}_cal.asdf"
                cut = CC.fetch_cutout(exp, detname, int(round(X)), int(round(Y)), half=12,
                                      want_dq=(i == prev_idx), key=key)
                if cut.get("dq") is None:
                    cut["dq"] = np.zeros_like(cut["data"], dtype="u4")
                data = cut["data"].astype("f8") * cut["njy_per_dn"]
                px = X - cut["x0"]; py = Y - cut["y0"]
                yy, xx = np.mgrid[0:data.shape[0], 0:data.shape[1]]
                satmask = (cut["dq"] & 2) != 0
                near = (xx - px) ** 2 + (yy - py) ** 2 <= 9
                if i == prev_idx and (satmask & near).any():
                    sat_prev = True
                meas[i] = dict(ap25=ap_sum(data, px, py, 2.5), ap6=ap_sum(data, px, py, 6.0),
                               dq_sat_frac=float((satmask & near).mean()) if near.any() else np.nan,
                               img=data, px=px, py=py)
        except Exception as e:
            rows.append(dict(**r.to_dict(), pix_status=f"fetch_failed: {e}"))
            continue
        def fracdepth(idx_in, idx_base, key):
            ain = np.nanmean([meas[i][key] for i in idx_in]); ab = np.nanmean([meas[i][key] for i in idx_base])
            return float(-(ain - ab) / ab) if ab else np.nan
        d25 = fracdepth(in_idx, base_idx, "ap25"); d6 = fracdepth(in_idx, base_idx, "ap6")
        # deficit image centroid + single-pixel share (baseline-subtracted, aligned by star px,py per exp approx: use star-centred crops)
        half = 12
        def centred(i):
            m = meas[i]; img = m["img"]
            cx, cy = int(round(m["px"])), int(round(m["py"]))
            out = np.full((2 * half + 1, 2 * half + 1), np.nan)
            y0 = max(0, half - cy); y1 = min(2 * half + 1, half - cy + img.shape[0])
            x0 = max(0, half - cx); x1 = min(2 * half + 1, half - cx + img.shape[1])
            out[y0:y1, x0:x1] = img[cy + y0 - half:cy + y1 - half, cx + x0 - half:cx + x1 - half]
            return out
        base_img = np.nanmean([centred(i) for i in base_idx], axis=0)
        in_img = np.nanmean([centred(i) for i in in_idx], axis=0)
        deficit = base_img - in_img
        tot = np.nansum(np.where(np.isfinite(deficit), deficit, 0))
        share1 = float(np.nanmax(deficit) / tot) if tot > 0 else np.nan
        yy, xx = np.mgrid[0:deficit.shape[0], 0:deficit.shape[1]]
        wts = np.where(np.isfinite(deficit) & (deficit > 0), deficit, 0)
        cen_x = float((wts * xx).sum() / wts.sum()) if wts.sum() > 0 else np.nan
        cen_off = float(np.hypot(cen_x - half, (wts * yy).sum() / wts.sum() - half)) if wts.sum() > 0 else np.nan
        cat_depth = float(r["depth_frac"])
        p1 = bool(np.isfinite(d6) and d6 >= 0.5 * cat_depth and np.isfinite(d25) and 0.4 <= (d25 / d6 if d6 else np.nan) <= 2.5)
        p2 = bool(np.isfinite(share1) and share1 < 0.6)
        p3 = bool(np.isfinite(cen_off) and cen_off <= 1.0)
        rows.append(dict(**r.to_dict(), pix_status="ok", pix_depth25=d25, pix_depth6=d6,
                         pix_ratio25_6=(d25 / d6 if d6 else np.nan), pix_share1=share1, pix_cen_off=cen_off,
                         pix_sat_prev=int(sat_prev), P1=int(p1), P2=int(p2), P3=int(p3),
                         P5_undetermined_latent=int(sat_prev),
                         pix_pass=int(p1 and p2 and p3 and not sat_prev)))
    for _, r in rest.iterrows():
        rows.append(dict(**r.to_dict(), pix_status="not_vetted_cap", pix_pass=0))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(ROOT, "work", "muse_occulters", "results", "pixel_vet.csv"), index=False)
    ok = out[out.get("pix_pass", 0) == 1] if "pix_pass" in out else out.iloc[0:0]
    print(f"vetted {len(todo)}; pixel-pass {len(ok)}; not vetted (cap) {len(rest)}")
    if len(ok):
        print(ok[["src", "det", "date", "ref_sid", "ra", "dec", "S_box", "W", "depth_frac", "pix_depth6", "pix_share1", "pix_cen_off"]].to_string())


if __name__ == "__main__":
    main()
