"""Re-vet the survivors whose first pixel-vet attempt failed (bulge NaN
dx/dy offsets; position fallback added in 05_pixelvet.predict_xy).
Replaces those rows in results/pixel_vet.csv.
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
import pandas as pd

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import importlib.util
spec = importlib.util.spec_from_file_location("pv", os.path.join(here, "05_pixelvet.py"))
PV = importlib.util.module_from_spec(spec); spec.loader.exec_module(PV)
import calcut_copy as CC

ROOT = PV.ROOT


def vet_one(r):
    src, det, date = str(r["src"]), str(r["det"]), int(r["date"])
    sid_row = int(r["sid"]); i0 = int(r["istart"]); W = int(r["W"])
    prog = "1054" if src == "bulge1054" else PV.SRC_CFG[src][1]
    filt = "f146" if src in ("lmc", "m13", "bulge1054") else PV.SRC_CFG[src][2]
    detname = det.split("_")[-1] if src == "bulge1054" else det
    E = PV.exposures_for(src, det, date)
    ne = len(E["exp"])
    in_idx = list(range(i0, i0 + W))
    base_idx = [i for i in (i0 - 2, i0 - 1, i0 + W, i0 + W + 1) if 0 <= i < ne]
    prev_idx = i0 - 1 if i0 - 1 >= 0 else None
    need = sorted(set(in_idx + base_idx))
    meas = {}; sat_prev = False
    for i in need:
        X, Y = PV.predict_xy(src, det, date, sid_row, i)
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
        meas[i] = dict(ap25=PV.ap_sum(data, px, py, 2.5), ap6=PV.ap_sum(data, px, py, 6.0), img=data, px=px, py=py)
    def fracdepth(idx_in, idx_base, key):
        ain = np.nanmean([meas[i][key] for i in idx_in]); ab = np.nanmean([meas[i][key] for i in idx_base])
        return float(-(ain - ab) / ab) if ab else np.nan
    d25 = fracdepth(in_idx, base_idx, "ap25"); d6 = fracdepth(in_idx, base_idx, "ap6")
    half = 12
    def centred(i):
        m = meas[i]; img = m["img"]
        cx, cy = int(round(m["px"])), int(round(m["py"]))
        out = np.full((2 * half + 1, 2 * half + 1), np.nan)
        y0 = max(0, half - cy); y1 = min(2 * half + 1, half - cy + img.shape[0])
        x0 = max(0, half - cx); x1 = min(2 * half + 1, half - cx + img.shape[1])
        out[y0:y1, x0:x1] = img[cy + y0 - half:cy + y1 - half, cx + x0 - half:cx + x1 - half]
        return out
    with np.errstate(all="ignore"):
        base_img = np.nanmean([centred(i) for i in base_idx], axis=0)
        in_img = np.nanmean([centred(i) for i in in_idx], axis=0)
    deficit = base_img - in_img
    tot = np.nansum(np.where(np.isfinite(deficit), deficit, 0))
    share1 = float(np.nanmax(deficit) / tot) if tot > 0 else np.nan
    yy, xx = np.mgrid[0:deficit.shape[0], 0:deficit.shape[1]]
    wts = np.where(np.isfinite(deficit) & (deficit > 0), deficit, 0)
    cen_off = float(np.hypot((wts * xx).sum() / wts.sum() - half, (wts * yy).sum() / wts.sum() - half)) if wts.sum() > 0 else np.nan
    cat_depth = float(r["depth_frac"])
    p1 = bool(np.isfinite(d6) and d6 >= 0.5 * cat_depth and np.isfinite(d25) and 0.4 <= (d25 / d6 if d6 else np.nan) <= 2.5)
    p2 = bool(np.isfinite(share1) and share1 < 0.6)
    p3 = bool(np.isfinite(cen_off) and cen_off <= 1.0)
    out = r.to_dict()
    out.update(pix_status="ok_refallback", pix_depth25=d25, pix_depth6=d6,
               pix_ratio25_6=(d25 / d6 if d6 else np.nan), pix_share1=share1, pix_cen_off=cen_off,
               pix_sat_prev=int(sat_prev), P1=int(p1), P2=int(p2), P3=int(p3),
               P5_undetermined_latent=int(sat_prev), pix_pass=int(p1 and p2 and p3 and not sat_prev))
    return out


def main():
    path = os.path.join(ROOT, "work", "muse_occulters", "results", "pixel_vet.csv")
    pv = pd.read_csv(path)
    failed = pv[pv["pix_status"].astype(str).str.startswith("fetch_failed")]
    print(f"re-vetting {len(failed)}", flush=True)
    newrows = []
    for _, r in failed.iterrows():
        try:
            newrows.append(vet_one(r))
            print("ok", r["src"], r["det"], int(r["ref_sid"]), flush=True)
        except Exception as e:
            row = r.to_dict(); row["pix_status"] = f"fetch_failed2: {e}"
            newrows.append(row)
            print("FAIL", e, flush=True)
    keep = pv[~pv["pix_status"].astype(str).str.startswith("fetch_failed")]
    out = pd.concat([keep, pd.DataFrame(newrows)], ignore_index=True)
    out.to_csv(path, index=False)
    print("pixel-pass now:", int((out["pix_pass"] == 1).sum()))


if __name__ == "__main__":
    main()
