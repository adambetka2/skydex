"""C1 of RULES_C: orbit family ("admissible region") of an object of the Skydex entry roman-1020-kbo-candidates from its single
stare, and the sky region it predicts on other dates.
Attributable (position and rate at the mean time) from a straight-line fit to the entry's positions; topocentric distance and
line-of-sight velocity free: uniform in log(rho) over 1-300 au and in rho_dot, kept if bound with a < 1000 au (prior A); subset B:
e <= 0.3 and heliocentric distance >= 25 au. Heliocentric two-body propagation.
usage: C1_ranging.py [object id, default SH-R1020-007] [--no-tables]
 -> work/satellite/C/<id>_cloud_{A,T,B}.npz, <id>_attributable.txt, <id>_cloud_daily.csv (2026-08-01..2026-12-08, Roman stand-in observer),
    <id>_cloud_10d.csv (2015..2026-08, Earth's centre)"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import sys, glob, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, "code")
import clib
from astropy.time import Time
OBJ = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else "SH-R1020-007"; W = "work/satellite/C"; NS = 20000; rng = np.random.default_rng(20261212)
P = "skydex_repo/findings/code/roman-1020-kbo-candidates"; det = pd.read_csv(P + "/detections.csv"); det = det[det.id == OBJ].reset_index(drop=True); cat = pd.read_csv(P + "/catalog.csv"); crow = cat[cat.id == OBJ].iloc[0]
V = pd.read_csv("work/transients/followup/CT1_third_roman_visits.csv"); V = V[V.prog == 1020]
# the exposures of the stare: wcs files of the detector each detection is on (51 KB each, public bucket)
import s3util
t_det = Time(list(det.exposure_start_utc), scale="utc").mjd; vis = V[(V.mjd_mid > t_det.min() - 0.02) & (V.mjd_mid < t_det.max() + 0.02) & (clib.sep_deg(V.ra_ref, V.dec_ref, crow.ra_mid_deg, crow.dec_mid_deg) < 1.0)].visit.unique()
rows = []
for line in open("data/index/keys.tsv"):
    k = line.split("\t")[0]
    if k.endswith("_wcs.asdf") and "/1020/" in k and any(v in k for v in vis): rows.append(k)
keys = pd.DataFrame(dict(key=rows)); keys["base"] = keys.key.str.split("/").str[-1]; keys["exp"] = keys.base.str.split("_wfi").str[0]; keys["det"] = keys.base.str.extract(r"_wfi(\d\d)_")[0].astype(int)
M = {}
for d in sorted(det.detector.unique()):
    for r in keys[keys.det == d].itertuples():
        f = s3util.get(r.key, "%s/wcs/%s" % (W, r.base)); M[(r.exp, d)] = clib.wcs_meta(f)
obs = []
for i, r in det.iterrows():
    k = [k for k, m in M.items() if k[1] == r.detector and abs(m["start"] - t_det[i]) * 86400 < 3.0]
    if len(k) != 1: sys.exit("no unique exposure for detection %d" % i)
    m = M[k[0]]; R, Vv = clib.roman_helio(m, m["mid"]); obs.append(dict(exp=k[0][0], det=r.detector, filt=m["filt"], mjd=m["mid"], ra=r.ra_deg, dec=r.dec_deg, mag=r.kron_ab_mag, Rx=R[0], Ry=R[1], Rz=R[2], Vx=Vv[0], Vy=Vv[1], Vz=Vv[2]))
obs = pd.DataFrame(obs); obs.to_csv("%s/%s_obs.csv" % (W, OBJ), index=False)
# attributable: straight line in the tangent plane
t0 = obs.mjd.mean(); ra0 = float(obs.ra.mean()); dec0 = float(obs.dec.mean()); x, y = clib.tangent(obs.ra.values, obs.dec.values, ra0, dec0); x *= 3600; y *= 3600; dt = (obs.mjd.values - t0) * 24.0
A = np.c_[np.ones(len(dt)), dt]; cx, *_ = np.linalg.lstsq(A, x, rcond=None); cy, *_ = np.linalg.lstsq(A, y, rcond=None); rx = x - A @ cx; ry = y - A @ cy; n = len(dt)
sx = np.sqrt((rx ** 2).sum() / (n - 2)); sy = np.sqrt((ry ** 2).sum() / (n - 2)); Ci = np.linalg.inv(A.T @ A); e_rate = np.sqrt(Ci[1, 1]); e_pos = np.sqrt(Ci[0, 0])
raA = ra0 + cx[0] / 3600 / np.cos(np.radians(dec0)); decA = dec0 + cy[0] / 3600; rE, rN = cx[1], cy[1]
# quadratic term as a check that the arc holds no curvature
A2 = np.c_[A, dt ** 2]; qx, *_ = np.linalg.lstsq(A2, x, rcond=None); qy, *_ = np.linalg.lstsq(A2, y, rcond=None); C2 = np.linalg.inv(A2.T @ A2)
i0 = int(np.argmin(np.abs(obs.mjd.values - t0))); m0 = M[(obs.exp[i0], obs.det[i0])]; R0, V0 = clib.roman_helio(m0, t0); sunlon = np.degrees(np.arctan2(-R0[1], -R0[0]))
elong = float(clib.sep_deg(raA, decA, np.degrees(np.arctan2(-R0[1], -R0[0])) % 360, np.degrees(np.arcsin(-R0[2] / np.linalg.norm(R0)))))
with open("%s/%s_attributable.txt" % (W, OBJ), "w") as f:
    def say(*a):
        s = " ".join(str(v) for v in a); print(s, flush=True); f.write(s + "\n")
    say("%s: %d positions, %s to %s UTC (%.2f h), detector(s) %s" % (OBJ, n, Time(obs.mjd.min(), format="mjd").isot[:19], Time(obs.mjd.max(), format="mjd").isot[:19], (obs.mjd.max() - obs.mjd.min()) * 24, sorted(obs.det.unique())))
    say("attributable at MJD %.6f (UTC, mid-exposure times), seen from Roman: RA %.7f Dec %.7f; rate %+.4f +- %.4f E, %+.4f +- %.4f N arcsec/h" % (t0, raA, decA, rE, sx * e_rate, rN, sy * e_rate))
    say("residuals of the straight line: rms %.1f mas E, %.1f mas N; position error of the mean %.1f, %.1f mas" % (1000 * sx, 1000 * sy, 1000 * sx * e_pos, 1000 * sy * e_pos))
    say("parent entry: RA %.6f Dec %.6f at MJD %.5f, rate %+.3f E %+.3f N" % (crow.ra_mid_deg, crow.dec_mid_deg, crow.mjd_mid_utc, crow.rate_east_arcsec_h, crow.rate_north_arcsec_h))
    say("quadratic term (not used): %+.4f +- %.4f E, %+.4f +- %.4f N arcsec/h^2" % (qx[2], sx * np.sqrt(C2[2, 2]), qy[2], sy * np.sqrt(C2[2, 2])))
    say("Roman heliocentric at t0: R = (%.6f, %.6f, %.6f) au, |R| %.5f; distance from the Earth's centre %.0f km; solar elongation of the object %.1f deg" % (R0[0], R0[1], R0[2], np.linalg.norm(R0), np.linalg.norm(R0 - clib.earth_helio(t0)[0][0]) * clib.AU, elong))
    # sampling: uniform in (log rho, rho_dot); kept if bound with a < 1000 au; weights from the curvature of the arc (amendment C-1)
    Rk = obs[["Rx", "Ry", "Rz"]].values; Vk = obs[["Vx", "Vy", "Vz"]].values; tk = obs.mjd.values; sig = np.r_[np.full(n, sx), np.full(n, sy)]; dres = np.r_[rx, ry]
    def curv_chi2(r, v, temit):
        """chi2 of the data's straight-line residuals against the sample's own departure from a straight line"""
        X = np.empty((len(r), n)); Y = np.empty((len(r), n))
        for k in range(n):
            ra, dec, *_ = clib.predict(r, v, temit, tk[k], Rk[k], Vk[k]); xx, yy = clib.tangent(ra, dec, ra0, dec0); X[:, k] = xx * 3600; Y[:, k] = yy * 3600
        Pm = np.eye(n) - A @ Ci @ A.T; cx_ = X @ Pm; cy_ = Y @ Pm; return (((np.c_[cx_, cy_] - dres[None, :]) / sig[None, :]) ** 2).sum(1)
    nlos = clib.basis(raA, decA)[0]; rdc0 = -float(V0 @ nlos)          # a bound orbit needs |V_observer.n + rho_dot| below the escape speed, so rho_dot is drawn about -V.n
    vesc = lambda rmin: float(np.sqrt(2 * clib.MU / rmin))
    def draw(lo, hi, rdc, rdlim, cond, NS=NS):
        if ((rdc - rdlim) > rdc0 - vesc(max(lo - 1.01, 0.2))) or ((rdc + rdlim) < rdc0 + vesc(max(lo - 1.01, 0.2))): sys.exit("rho_dot range does not hold all bound orbits")
        keep = [[] for _ in range(6)]; ntry = 0; nk = 0
        while nk < NS:
            m = 400000; rho = np.exp(rng.uniform(np.log(lo), np.log(hi), m)); rd = rng.uniform(rdc - rdlim, rdc + rdlim, m); e1 = rng.normal(0, sx * e_rate, m); e2 = rng.normal(0, sy * e_rate, m)
            r, v = clib.state_from_obs(raA, decA, rE + e1, rN + e2, rho, rd, R0, V0); a, e, inc, q = clib.elements(r, v); ok = (a > 0) & (a < 1000) & (e < 1) & cond(rho, a, e, inc, np.linalg.norm(r, axis=1)); ntry += m; nk += int(ok.sum())
            for k, arr in zip(keep, (rho[ok], rd[ok], r[ok], v[ok], e1[ok], e2[ok])): k.append(arr)
        rho, rd, r, v, e1, e2 = [np.concatenate(k)[:NS] for k in keep]; a, e, inc, q = clib.elements(r, v); temit = t0 - rho / clib.CLIGHT; chi = curv_chi2(r, v, temit)
        return dict(r=r, v=v, temit=temit, rho=rho, rd=rd, a=a, e=e, inc=inc, q=q, rh=np.linalg.norm(r, axis=1), chi2=chi, w=np.exp(-0.5 * (chi - chi.min())), mass=nk / ntry * np.log(hi / lo) * 2 * rdlim, ntry=ntry)
    say("line-of-sight velocity of Roman along the direction to the object: %.5f au/d; rho_dot is drawn about %.5f au/d" % (float(V0 @ nlos), rdc0))
    CL = dict(A=draw(1.0, 300.0, rdc0, 0.075, lambda rho, a, e, inc, rh: np.ones(len(rho), bool)), T=draw(25.0, 60.0, rdc0, 0.0051, lambda rho, a, e, inc, rh: (inc < 90)), B=draw(25.0, 60.0, rdc0, 0.0051, lambda rho, a, e, inc, rh: (e <= 0.3) & (rh >= 25)))
    chi_line = float((dres ** 2 / sig ** 2).sum())
    for tag, c in CL.items(): np.savez_compressed("%s/%s_cloud_%s.npz" % (W, OBJ, tag), t0=t0, ra=raA, dec=decA, rE=rE, rN=rN, R0=R0, V0=V0, sig=np.array([sx, sy, sx * e_rate, sy * e_rate]), **c)
    cA = CL["A"]; wA = cA["w"] / cA["w"].sum(); inT = (cA["rho"] >= 25) & (cA["inc"] < 90); inB = (cA["e"] <= 0.3) & (cA["rh"] >= 25)
    def pc(z, w):
        o = np.argsort(z); cw = np.cumsum(w[o]) / w.sum(); return "%.1f / %.1f / %.1f / %.1f / %.1f" % tuple(z[o][np.searchsorted(cw, [0.025, 0.16, 0.5, 0.84, 0.975]).clip(0, len(z) - 1)])
    say("\nprior A: uniform in log(rho) over 1-300 au and in rho_dot, bound, a < 1000 au; %d samples. chi2 of a straight line %.1f for %d values; curvature chi2 of the samples: min %.1f, median %.1f, max %.1f; effective number of samples after weighting %.0f" % (
        NS, chi_line, 2 * n, cA["chi2"].min(), np.median(cA["chi2"]), cA["chi2"].max(), 1 / (wA ** 2).sum()))
    say("  largest rho with a bound orbit: %.1f au" % cA["rho"].max())
    for lab, w in (("unweighted", np.ones(NS) / NS), ("weighted by curvature", wA)):
        say("  %s: rho %s au (percentiles 2.5/16/50/84/97.5); a %s au; share with rho < 2 au %.3f, 2-6 %.3f, 6-25 %.3f, >= 25 %.3f; retrograde %.3f; in T %.4f; in B %.5f" % (
            lab, pc(cA["rho"], w), pc(cA["a"], w), w[cA["rho"] < 2].sum(), w[(cA["rho"] >= 2) & (cA["rho"] < 6)].sum(), w[(cA["rho"] >= 6) & (cA["rho"] < 25)].sum(), w[cA["rho"] >= 25].sum(), w[cA["inc"] > 90].sum(), w[inT].sum(), w[inB].sum()))
    say("  prior mass (area in log rho x rho_dot): A %.5f, T %.5f (%.4f of A), B %.6f (%.5f of A)" % (cA["mass"], CL["T"]["mass"], CL["T"]["mass"] / cA["mass"], CL["B"]["mass"], CL["B"]["mass"] / cA["mass"]))
    for tag in ("T", "B"):
        c = CL[tag]; w = c["w"] / c["w"].sum()
        say("set %s (%d samples of its own; curvature chi2 %.1f-%.1f, weights nearly equal: effective number %.0f): rho %s au; heliocentric distance %s au; a %s au; e %s (x100); q %s au; inclination %s deg" % (
            tag, NS, c["chi2"].min(), c["chi2"].max(), 1 / (w ** 2).sum(), pc(c["rho"], w), pc(c["rh"], w), pc(c["a"], w), pc(100 * c["e"], w), pc(c["q"], w), pc(c["inc"], w)))
    r = None
    if "--no-tables" in sys.argv: sys.exit(0)
    def table(mjds, observer, name):
        out = []; R, Vv = observer(mjds)
        for k, t in enumerate(mjds):
            row = dict(date=Time(t, format="mjd").isot[:10], mjd=t, days_from_discovery=t - t0)
            for tag, c in CL.items():
                ra, dec, pE, pN, dl, _ = clib.predict(c["r"], c["v"], c["temit"], t, R[k], Vv[k]); w = c["w"]; c0, d0, sa, sb, pa = clib.ellipse(ra, dec, w); o = np.argsort(np.hypot(pE, pN))
                row.update({"ra_" + tag: c0, "dec_" + tag: d0, "semi_major_deg_" + tag: sa, "semi_minor_deg_" + tag: sb, "angle_" + tag: pa, "area95_deg2_" + tag: clib.area95(ra, dec, w), "rate_med_" + tag: float(np.hypot(pE, pN)[o][np.searchsorted(np.cumsum(w[o]) / w.sum(), 0.5)])})
            out.append(row)
        d = pd.DataFrame(out)
        for tag in CL:          # amendment C-3 (f): a tangent-plane ellipse has no meaning for a family spread over tens of degrees
            bad = d["semi_major_deg_" + tag] > 30; d.loc[bad, ["ra_" + tag, "dec_" + tag, "semi_major_deg_" + tag, "semi_minor_deg_" + tag, "angle_" + tag, "area95_deg2_" + tag]] = np.nan
        d.round(5).to_csv("%s/%s_%s.csv" % (W, OBJ, name), index=False); return d
    d1 = table(np.arange(Time("2026-08-01").mjd, Time("2026-12-08").mjd + 0.5, 1.0) + 0.5, clib.l2_approx, "cloud_daily")
    d2 = table(np.arange(Time("2015-01-01").mjd, Time("2026-08-01").mjd, 10.0), clib.earth_helio, "cloud_10d")
    say("\ncloud size against time from the discovery epoch: centre, 1-sigma semi-major x semi-minor axis (deg), area holding 95% (deg2)")
    for d, sel in ((d1, [0, 30, 60, 75, 83, 84, 85, 86, 90, 100, 115, 129]), (d2, list(range(len(d2) - 1, -1, -37)))):
        for i in sel:
            if i < len(d):
                q_ = d.iloc[i]; say("  %s (%+7.0f d): " % (q_.date, q_.days_from_discovery) + " | ".join("%s %8.4f %+8.4f, %8.4f x %7.4f, %9.4f deg2" % (tag, q_["ra_" + tag], q_["dec_" + tag], q_["semi_major_deg_" + tag], q_["semi_minor_deg_" + tag], q_["area95_deg2_" + tag]) for tag in CL))
    dd = pd.concat([d1, d2]); ad = np.abs(dd.days_from_discovery)
    for tag in CL:
        g = lambda m: float(np.median(dd["semi_major_deg_" + tag][m] / ad[m])); say("  growth of the 1-sigma semi-major axis, %s: %.5f deg/day (3-45 days from discovery); %.4f deg/yr (1-3 yr back); %.4f deg/yr (8-11 yr back)" % (
            tag, g((ad > 3) & (ad < 45)), 365.25 * g((dd.days_from_discovery < -365) & (dd.days_from_discovery > -1100)), 365.25 * g(dd.days_from_discovery < -2900)))
