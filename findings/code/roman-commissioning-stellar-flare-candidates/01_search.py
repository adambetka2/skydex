#!/usr/bin/env python
"""Flare search of one (dataset, detector, date) set: detrend, trigger in five modes (real, inv, rev, invrev,
scr), fit every pre-trigger, and inject/recover template flares.  One process, one thread.

Usage: 01_search.py <lmc|m13|s1092> <det> <date> [--ninj N] [--force]
Outputs in work/flare/search/<ds>/: <det>_d<date>_{stars,real,inv,rev,invrev,scr,inj}.parquet, _lc.npz, _sys.npz, .done
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, time, json, argparse, zlib
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import flib as L
from flib import T

S_SAVE = 7.0


def eval_mode(mode, rows, S, K, tab, z, zap, Dz, Da, pos, dxa, dya, jump, perm, t_sec, duty, TM, star):
    out = []
    ne = z.shape[1]
    tsec_m = None if mode == "scr" else (t_sec[::-1] if L.MODE_REV[mode] else t_sec)
    for i, s, k in zip(rows, S, K):
        th, ph, ip = tab[k]
        y = L.to_mode(z[i], mode, perm)
        j = pos[int(i)]
        tr = lambda a: (a[::-1] if L.MODE_REV[mode] else (a[perm] if mode == "scr" else a))
        aux = dict(ya=L.to_mode(zap[j], mode, perm), sig=Dz["sigma"][i], sig_ap=Da["sigma"][j], med=Dz["med"][i], med_ap=Da["med"][j],
                   dx=tr(np.asarray(dxa[i], "f4")), dy=tr(np.asarray(dya[i], "f4")), jump=tr(jump[i]))
        o = L.evaluate(y, ip + ph, th, duty, TM, t_sec=tsec_m, aux=aux)
        o.update(row=int(i), S=float(s), k_th=float(th), k_ip=float(ip + ph), mode=mode)
        o.update({c: star[c][i] for c in star})
        out.append(o)
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ds"); ap.add_argument("det"); ap.add_argument("date", type=int)
    ap.add_argument("--ninj", type=int, default=3000)
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    OUT = os.path.join(L.SEARCH_DIR, a.ds); os.makedirs(OUT, exist_ok=True)
    tag = f"{a.det}_d{a.date}"
    donef = os.path.join(OUT, tag + ".done")
    if os.path.exists(donef) and not a.force: print(tag, "done"); return
    t0 = time.time()
    D = L.detrend_set(a.ds, a.det, a.date)
    S_, ref, inf = D["S"], D["ref"], D["inf"]
    n, ne = D["F_psf"].shape
    mjd = inf.mjd_mid.values.astype("f8"); t_sec = (mjd - mjd[0]) * 86400.0
    cad = float(np.median(np.diff(t_sec))); texp = float(np.nanmedian(inf.exptime.values)); duty = texp / cad
    Dz = L.detrend_rows(D, "psf", np.arange(n))
    z = Dz["z"]; del Dz["r"]
    med = Dz["med"]; mag = T.ab_mag(np.where(med > 0, med, np.nan)); sigma = Dz["sigma"]
    bad = D["bad_psf"]; nok = int((~bad).sum())
    nvalid = np.isfinite(z).sum(1)
    ifl = np.asarray(S_["iflag"])
    sat_frac = ((ifl >> 1) & 1).mean(1).astype("f4"); jump = ((ifl >> 2) & 1).astype("u1")
    x = ref.x_psf.values; y = ref.y_psf.values
    usable = (np.isfinite(D["F_psf"]).sum(1) >= 0.5 * ne) & np.isfinite(med) & (med > 0)
    qual = (usable & (nvalid >= L.QUAL_FRAC * nok) & np.isfinite(sigma) & (sigma > 0) & (mag >= L.MAG_MIN) & (sat_frac <= L.SAT_MAX)
            & (x >= L.EDGE) & (x <= 4087 - L.EDGE) & (y >= L.EDGE) & (y <= 4087 - L.EDGE))
    sig_ratio, (sgrid, smed) = L.sigma_ratio(np.nan_to_num(mag, nan=99.0), sigma, qual)
    iso = L.iso_frac(z)
    TM, tab = L.kernel_bank(ne, duty)
    perm = np.random.default_rng(zlib.crc32(f"{a.ds}{tag}".encode())).permutation(ne)
    qi = np.flatnonzero(qual)
    print(f"{a.ds} {tag}: {n} stars, quality {len(qi)}, bad exposures {int(bad.sum())}, cadence {cad:.1f}s, templates {len(TM)}, {time.time() - t0:.0f}s", flush=True)
    trig = {}
    for mode in L.MODES:
        Sm, Km = L.trigger(L.to_mode(z[qi], mode, perm), TM)
        trig[mode] = (Sm, Km)
    star = dict(sid=ref.sid.values, ra=ref.ra.values, dec=ref.dec.values, x=x, y=y, mag=mag, med=med, sigma=sigma,
                sig_ratio=sig_ratio, iso_frac=iso, sat_frac=sat_frac, nvalid=nvalid, qual=qual, nn=ref.nn_distance.values)
    st = pd.DataFrame(star)
    for mode in L.MODES:
        col = np.full(n, np.nan, "f4"); col[qi] = trig[mode][0]; st["S_" + mode] = col
    st["ds"] = a.ds; st["det"] = a.det; st["date"] = a.date
    st.to_parquet(os.path.join(OUT, tag + "_stars.parquet"))
    print(f"{a.ds} {tag}: triggers done, " + ", ".join(f"{m} {(trig[m][0] >= L.S_PRE).sum()}" for m in L.MODES) + f", {time.time() - t0:.0f}s", flush=True)
    # aperture light curves of every evaluated star
    anym = np.zeros(len(qi), bool)
    for mode in L.MODES: anym |= trig[mode][0] >= L.S_PRE
    ev_rows = qi[anym]
    Da = L.detrend_rows(D, "ap02", ev_rows)
    zap = Da["z"]; pos = {int(i): k for k, i in enumerate(ev_rows)}
    dxa = S_["dx"]; dya = S_["dy"]
    for mode in L.MODES:
        Sm, Km = trig[mode]
        m = Sm >= L.S_PRE
        ev = eval_mode(mode, qi[m], Sm[m], Km[m], tab, z, zap, Dz, Da, pos, dxa, dya, jump, perm, t_sec, duty, TM, star)
        ev["ds"] = a.ds; ev["det"] = a.det; ev["date"] = a.date
        if len(ev):
            if mode in ("real", "inv"): ev["tp_orig"] = ev.tp
            elif mode in ("rev", "invrev"): ev["tp_orig"] = ne - 1 - ev.tp
            else: ev["tp_orig"] = np.nan
        ev.to_parquet(os.path.join(OUT, f"{tag}_{mode}.parquet"))
        print(f"{a.ds} {tag}: mode {mode}: {int(m.sum())} evaluated, {time.time() - t0:.0f}s", flush=True)
    # products needed to rebuild any light curve, and light curves of the stronger triggers of every mode
    keep = np.zeros(len(qi), bool)
    for mode in L.MODES: keep |= trig[mode][0] >= S_SAVE
    kr = qi[keep]
    Dk = L.detrend_rows(D, "psf", kr); Dka = L.detrend_rows(D, "ap02", kr)
    np.savez_compressed(os.path.join(OUT, tag + "_lc.npz"), row=kr, sid=ref.sid.values[kr], r=Dk["r"], r_ap=Dka["r"], sigma=Dk["sigma"], sigma_ap=Dka["sigma"],
                        med=Dk["med"], med_ap=Dka["med"], dx=np.asarray(dxa)[kr] if len(kr) else np.zeros((0, ne)), dy=np.asarray(dya)[kr] if len(kr) else np.zeros((0, ne)),
                        iflag=ifl[kr], mjd=mjd, bad=bad, perm=perm)
    np.savez_compressed(os.path.join(OUT, tag + "_sys.npz"), sexp_psf=D["sexp_psf"], bad_psf=D["bad_psf"], sexp_ap02=D["sexp_ap02"], bad_ap02=D["bad_ap02"],
                        sgrid=sgrid, smed=smed, perm=perm, mjd=mjd, texp=texp, cad=cad)
    del Dk, Dka
    # ---------------- injection and recovery (real mode)
    ninj = min(a.ninj, 5 * len(qi))
    if ninj > 0 and len(qi) > 50:
        rng = np.random.default_rng(zlib.crc32(f"inj{a.ds}{tag}".encode()))
        rows = np.sort(rng.choice(qi, ninj, replace=True))
        A = np.exp(rng.uniform(np.log(0.005), np.log(5.0), ninj))
        th_s = np.exp(rng.uniform(np.log(60.0), np.log(240 * 60.0), ninj))
        tpk = rng.uniform(t_sec[0], t_sec[-1], ninj)
        g = L.tmpl(t_sec[None, :] - tpk[:, None], th_s[:, None], 0.5 * texp, "flare", nsub=7).astype("f4")
        Fp = D["F_psf"][rows]; Fa = D["F_ap02"][rows]
        med_p = np.nanmedian(Fp, axis=1); med_a = np.nanmedian(Fa, axis=1)
        Fpi = Fp + (med_p * A)[:, None] * g; Fai = Fa + (med_a * A)[:, None] * g
        Di = L.detrend_rows(D, "psf", rows, F=Fpi); Dia = L.detrend_rows(D, "ap02", rows, F=Fai)
        zi = Di["z"]
        magi = T.ab_mag(Di["med"])
        sri = Di["sigma"] / np.interp(magi, sgrid, smed)
        isoi = L.iso_frac(zi)
        Si, Ki = L.trigger(zi, TM)
        tpk_idx = np.interp(tpk, t_sec, np.arange(ne))
        recs = []
        posi = {k: k for k in range(ninj)}
        stari = dict(sid=ref.sid.values[rows], ra=ref.ra.values[rows], dec=ref.dec.values[rows], x=x[rows], y=y[rows], mag=magi, med=Di["med"],
                     sigma=Di["sigma"], sig_ratio=sri, iso_frac=isoi, sat_frac=sat_frac[rows], nvalid=np.isfinite(zi).sum(1), qual=np.ones(ninj, bool), nn=ref.nn_distance.values[rows])
        m = Si >= L.S_PRE
        idx = np.flatnonzero(m)
        ev = eval_mode("real", idx, Si[m], Ki[m], tab, zi, Dia["z"], Di, Dia, posi, np.asarray(dxa)[rows], np.asarray(dya)[rows], jump[rows], perm, t_sec, duty, TM, stari)
        inj = pd.DataFrame(dict(row=np.arange(ninj), star_row=rows, A_inj=A, th_s_inj=th_s, tpk_s_inj=tpk, tpk_idx_inj=tpk_idx, th_cad_inj=th_s / cad,
                                sigma0=sigma[rows], mag0=mag[rows], sig_ratio0=sig_ratio[rows], S_inj=Si, mag_i=magi, sigma_i=Di["sigma"], sig_ratio_i=sri))
        if len(ev):
            inj = inj.merge(ev.drop(columns=["sid", "ra", "dec", "x", "y", "mag", "med", "sigma", "nn", "nvalid", "sat_frac"]), on="row", how="left")
        inj["ds"] = a.ds; inj["det"] = a.det; inj["date"] = a.date
        inj.to_parquet(os.path.join(OUT, tag + "_inj.parquet"))
        print(f"{a.ds} {tag}: injections {ninj}, pre-triggered {int(m.sum())}, {time.time() - t0:.0f}s", flush=True)
    with open(donef, "w") as f:
        json.dump(dict(ds=a.ds, det=a.det, date=a.date, nstar=int(n), nqual=int(len(qi)), nexp=int(ne), nbad=int(bad.sum()), cad=cad, texp=texp,
                       span_h=float((t_sec[-1] - t_sec[0] + cad) / 3600), seconds=time.time() - t0), f)
    print(f"{a.ds} {tag}: ALL DONE {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
