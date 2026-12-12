"""Collect search outputs: cutflow at trigger and after frozen cuts (real vs
scrambled vs inverted), cluster veto, bycatch position matches, Skydex
position matches for survivors. Writes results/*.csv and summary.txt.
Cluster rule (frozen): >=4 passing stars in same set with same (istart, W)
are recorded as a detector-wide group and excluded from pixel vetting.
"""
import os, sys, json, glob
import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SEARCH = os.path.join(ROOT, "work", "muse_occulters", "search")
RES = os.path.join(ROOT, "work", "muse_occulters", "results")
os.makedirs(RES, exist_ok=True)


def angsep_arcsec(ra1, dec1, ra2, dec2):
    dra = (ra1 - ra2) * np.cos(np.deg2rad(dec1)) * 3600.0
    ddec = (dec1 - dec2) * 3600.0
    return np.hypot(dra, ddec)


def main():
    metas = []
    for jf in sorted(glob.glob(os.path.join(SEARCH, "*.json"))):
        with open(jf) as f:
            metas.append(json.load(f))
    frames = []
    for jf in sorted(glob.glob(os.path.join(SEARCH, "*.csv"))):
        df = pd.read_csv(jf)
        if len(df):
            frames.append(df)
    all_df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    all_df.to_csv(os.path.join(RES, "all_triggered.csv"), index=False)

    lines = []
    lines.append(f"sets searched: {len(metas)}")
    tot_stars = {}
    for m in metas:
        key = m["src"]
        tot_stars[key] = tot_stars.get(key, 0) + int(m["n_usable"])
    for k, v in sorted(tot_stars.items()):
        lines.append(f"usable stars {k}: {v}")
    lines.append(f"total usable star-sets: {sum(tot_stars.values())}")
    span = {}
    for m in metas:
        span[m["src"]] = span.get(m["src"], 0.0) + m["n_usable"] * m["span_h"]
    for k, v in sorted(span.items()):
        lines.append(f"raw star-hours {k}: {v:.3e}")
    lines.append(f"raw star-hours total: {sum(span.values()):.3e}")

    if len(all_df):
        for mode in ["real", "inverted", "scrambled"]:
            sub = all_df[all_df["mode"] == mode]
            succ = sub.groupby("src")["pass_all"].sum().to_dict() if len(sub) else {}
            lines.append(f"{mode}: triggered {len(sub)}  pass_all {int(sub['pass_all'].sum()) if len(sub) else 0}  by_src {succ}")
            cf = sub.groupby("fail_stage").size().to_dict() if len(sub) else {}
            lines.append(f"  fail stages {mode}: {cf}")

    surv = all_df[(all_df["mode"] == "real") & (all_df["pass_all"] == 1)].copy() if len(all_df) else pd.DataFrame()
    # cluster veto
    if len(surv):
        grp = surv.groupby(["src", "det", "date", "istart", "W"]).size().rename("cluster_n").reset_index()
        surv = surv.merge(grp, on=["src", "det", "date", "istart", "W"], how="left")
        surv["cluster_veto"] = surv["cluster_n"] >= 4
    else:
        surv["cluster_n"] = pd.Series(dtype=float); surv["cluster_veto"] = pd.Series(dtype=bool)
    surv.to_csv(os.path.join(RES, "survivors_precvet.csv"), index=False)
    lines.append(f"real pass_all survivors: {len(surv)}; cluster-vetoed: {int(surv['cluster_veto'].sum()) if len(surv) else 0}")

    # bycatch matches by position (radius 2 arcsec; catalogues are same-pixel rows so ~0 expected if same star)
    byc = []
    for name, path in [("lmc_eclipses", "work/lmc/results/bycatch_eclipses.csv"),
                       ("m13_dips", "work/m13/results/bycatch_dips_final.csv"),
                       ("bulge_A", "work/bulge/bycatch_A.csv"),
                       ("bulge_B", "work/bulge/bycatch_B.csv"),
                       ("bulge_C", "work/bulge/bycatch_C.csv")]:
        p = os.path.join(ROOT, path)
        if os.path.exists(p):
            d = pd.read_csv(p)
            if "ra" in d.columns and "dec" in d.columns:
                byc.append((name, d))
    match_rows = []
    if len(surv):
        for name, d in byc:
            dra = (surv["ra"].values[:, None] - d["ra"].values[None, :]) * np.cos(np.deg2rad(surv["dec"].values[:, None])) * 3600
            ddec = (surv["dec"].values[:, None] - d["dec"].values[None, :]) * 3600
            sep = np.hypot(dra, ddec)
            ii, jj = np.where(sep < 2.0)
            for a, b in zip(ii, jj):
                r = surv.iloc[a]
                match_rows.append(dict(src=r["src"], det=r["det"], date=r["date"], ref_sid=r["ref_sid"],
                                       bycatch=name, sep_arcsec=float(sep[a, b]),
                                       bycatch_row=int(b)))
    pd.DataFrame(match_rows).to_csv(os.path.join(RES, "bycatch_matches.csv"), index=False)
    lines.append(f"bycatch position matches (<2 arcsec): {len(match_rows)}")

    # Skydex match for survivors (existing index via match.py --csv handled by shell in run_all;
    # here write the candidate csv it consumes)
    if len(surv):
        surv[["ra", "dec", "ref_sid"]].to_csv(os.path.join(RES, "survivor_positions.csv"), index=False)

    vet_candidates = surv[~surv["cluster_veto"]].copy() if len(surv) else surv
    vet_candidates.to_csv(os.path.join(RES, "vet_list.csv"), index=False)
    lines.append(f"vet list (real, pass, not cluster-vetoed): {len(vet_candidates)}")
    with open(os.path.join(RES, "summary.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
