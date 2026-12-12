"""Rules 7 (persistence) and 8 (second reduction) for candidates that passed rules 1-6 (PREREG-techno §4).

usage: vet2.py TARGETDIR OUTDIR [--planet P,TP,e,w] [--ref REF_OUT]
Reads OUTDIR/vet.json, writes OUTDIR/vet2.json with stage per surviving candidate.
Second reduction: FLUX_TELL_EL_SKYSUB (DRS telluric correction) fetched by byte range for a window around the
candidate, 5-sigma-clipped mean template, cubic-spline continuum with knots every 501 px.
"""
import sys, json, pathlib, argparse
import concurrent.futures as cf
import numpy as np
from scipy.interpolate import LSQUnivariateSpline
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from core import *  # noqa
import core
from search import KP, DPHI, THR, phase_bins, bin_rows
from rfetch import read_headers, col_layout, get_range, header_layout, PORTAL, SIZES, DT
from s2 import s2_stat, align_ref

FW = int(round(FWHM))


def spline_continuum(r, a, b, step=501):
    n, L = r.shape
    x = np.arange(L)
    out = np.full_like(r, np.nan)
    for i in range(n):
        ok = np.isfinite(r[i])
        if ok.sum() < 3 * L // step + 10:
            continue
        xs = x[ok]
        t = np.arange(xs[0] + step, xs[-1] - step, step)
        try:
            out[i] = LSQUnivariateSpline(xs, r[i, ok], t, k=3)(x)
        except Exception:
            out[i] = np.nanmedian(r[i])
    return out


def fetch_alt(T, i0, i1, cache_dir=None):
    """FLUX_TELL_EL_SKYSUB[i0:i1] for every epoch (byte ranges, one stream, paced by rfetch; cached per window)."""
    cf = pathlib.Path(cache_dir) / f"alt_{i0}_{i1}.npy" if cache_dir else None
    if cf is not None and cf.exists():
        return np.load(cf)
    rows = []
    for m in T.meta:
        url = PORTAL + m["dp_id"]
        d0, lay = header_layout(url)
        off, npx, code, _ = lay["FLUX_TELL_EL_SKYSUB"]
        sz = SIZES[code]
        raw = get_range(url, d0 + off + i0 * sz, d0 + off + i1 * sz - 1)
        rows.append(np.frombuffer(raw, DT[code]).astype("f4"))
    arr = np.array(rows)
    if cf is not None:
        cf.parent.mkdir(exist_ok=True); np.save(cf, arr)
    return arr


def stat_at(chname, P, a, lo, hi, k, rows=None, cell=None, ph=None, b=None, Hr=None):
    """Channel statistic S' at candidate k (max within +-FWHM) using prep output P on [a, a+L)."""
    num, den = P["w"] * P["d"], P["w"]
    if rows is not None:
        num, den = num[rows], den[rows]
    q = slice(k - lo - FW, k - lo + FW + 1)
    if chname == "S1c":
        i = cell
        S = mf(num[i], den[i])
        Sp = S[lo - a:hi - a] / robust_scale(S, a, lo, hi, den[i] > 0)
        return float(np.nanmax(Sp[q]))
    if chname == "S1b":
        kp, dphi = cell
        nB, dB, phB = bin_rows(num, den, b if rows is None else b[rows], ph if rows is None else ph[rows])
        s = vshift(kp * np.sin(2 * np.pi * (phB + dphi)))
        pn, pd = shift_stack(nB, dB, s)
        S = mf(pn, pd)
        Sp = S[lo - a:hi - a] / robust_scale(S, a, lo, hi, pd > 0)
        return float(np.nanmax(Sp[q]))
    if chname == "S2":
        d = den.sum(0)
        h = P["h"] if rows is None else P["h"][rows]
        with np.errstate(all="ignore"):
            H = np.where(d > 0, np.nansum(np.nan_to_num(h) * den, 0) / d, np.nan)
        Sp, _ = s2_stat(H, Hr, a, lo, hi)
        return float(np.nanmax(Sp[q]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tdir"); ap.add_argument("odir")
    ap.add_argument("--planet", default=None); ap.add_argument("--ref", default=None)
    ap.add_argument("--isolated_only", action="store_true", help="S1c: only D7 'isolated' class (vet_s1c.json)")
    A = ap.parse_args()
    T = Target(A.tdir)
    od = pathlib.Path(A.odir)
    V = json.load(open(od / "vet.json"))
    surv = [c for c in V["cands"] if c["fail"] == "pass16" and c["ch"] != "S1c"]
    if (od / "vet_s1c.json").exists():
        d7 = json.load(open(od / "vet_s1c.json"))
        surv += [c for c in d7 if (c["diag_class"] == "isolated" or not A.isolated_only)]
    ph = b = None
    if A.planet:
        P_, TP, e_, w_ = (float(x) for x in A.planet.split(","))
        ph, b = phase_bins(T.bjd, P_, tc_from_tp(P_, TP, e_, w_))
    Hr_full = None
    if A.ref:
        z = np.load(od / "main.npz"); zr = np.load(pathlib.Path(A.ref) / "main.npz")
        Hr_full, _ = align_ref(np.where(zr["W"] > 0, zr["H"], np.nan).astype(float), float(z["vsys"]), float(zr["vsys"]))
    half = T.bjd > np.median(T.bjd)
    terc = np.digitize(T.berv, np.percentile(T.berv, [100 / 3, 200 / 3]))
    out = []
    part = od / "vet2.partial.jsonl"
    done = {}
    if part.exists():
        for l in open(part):
            d = json.loads(l); done[(d["ch"], d["k"], d.get("i"))] = d
    for c in surv:
        if (c["ch"], c["k"], c.get("i")) in done:
            out.append(done[(c["ch"], c["k"], c.get("i"))]); continue
        k = c["k"]
        j0 = (k // RB) * RB
        lo, hi = j0, min(T.k, j0 + RB)
        ch = T.load(lo, hi)
        a = ch["a"]
        P = prep(ch)
        Hr = Hr_full[a:ch["b"]] if Hr_full is not None else None
        cell = c.get("i") if c["ch"] == "S1c" else ((c.get("Kp"), c.get("dphi")) if c["ch"] == "S1b" else None)
        r = dict(c)
        # rule 7
        if c["ch"] in ("S1b", "S2"):
            r["half1"] = stat_at(c["ch"], P, a, lo, hi, k, rows=np.flatnonzero(~half), cell=cell, ph=ph, b=b, Hr=Hr)
            r["half2"] = stat_at(c["ch"], P, a, lo, hi, k, rows=np.flatnonzero(half), cell=cell, ph=ph, b=b, Hr=Hr)
            ok7 = r["half1"] >= 2.5 and r["half2"] >= 2.5
            if c["ch"] == "S2":
                r["terciles"] = [stat_at("S2", P, a, lo, hi, k, rows=np.flatnonzero(terc == t), Hr=Hr) for t in range(3)]
                ok7 = ok7 and min(r["terciles"]) >= 2.0
        else:
            i = c["i"]
            other = [m for m in range(T.n) if abs(T.bjd[m] - T.bjd[i]) > 0.5]
            num, den = P["w"] * P["d"], P["w"]
            S = mf(num[other], den[other])
            Sp = S[:, lo - a:hi - a] / robust_scale(S, a, lo, hi, den[other] > 0)
            q = slice(k - lo - FW, k - lo + FW + 1)
            mx = np.nanmax(Sp[:, q], axis=1)
            r["redetect_n"] = int((mx >= 3).sum())
            r["redetect_epochs"] = [T.meta[other[m]]["dp_id"] for m in np.flatnonzero(mx >= 3)][:20]
            ok7 = r["redetect_n"] >= 1
        r["rule7"] = bool(ok7)
        if c["ch"] == "S1c":
            r["rule7_significant"] = bool(c.get("sig_redetect"))
        # rule 8: second reduction (D7: only fetched when rule 7 passes, and for S1c only if re-detection is significant)
        if not ok7 or (c["ch"] == "S1c" and not c.get("sig_redetect")):
            r["S_alt"], r["rule8"] = None, None
            r["stage"] = "vetting"
            out.append(r); open(part, "a").write(json.dumps(r, default=float) + "\n")
            print(c["ch"], round(c["lam_frame"], 3), "S", round(c["S"], 1), "rule7", r["rule7"], "rule8 not run", flush=True)
            continue
        try:
            alt = fetch_alt(T, a, ch["b"], od / "alt_cache")
            ch2 = dict(ch); ch2["f"] = alt.astype("f4")
            saved = core.block_continuum
            core.block_continuum = lambda rr, aa, bb, block=CB: spline_continuum(rr, aa, bb)
            try:
                P2 = core.prep(ch2, alt=True)
            finally:
                core.block_continuum = saved
            r["S_alt"] = stat_at(c["ch"], P2, a, lo, hi, k, cell=cell, ph=ph, b=b, Hr=Hr)
            r["rule8"] = bool(r["S_alt"] >= THR[c["ch"]] - 1)
        except Exception as ex:
            r["S_alt"], r["rule8"], r["rule8_err"] = None, False, repr(ex)[:200]
        r["stage"] = "vetted" if (r["rule7"] and r["rule8"]) else "vetting"
        out.append(r); open(part, "a").write(json.dumps(r, default=float) + "\n")
        print(c["ch"], round(c["lam_frame"], 3), "S", round(c["S"], 1), "rule7", r["rule7"], "rule8", r["rule8"], r.get("S_alt"), flush=True)
    json.dump(out, open(od / "vet2.json", "w"), indent=0, default=float)


if __name__ == "__main__":
    main()
