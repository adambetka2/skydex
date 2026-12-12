"""POST HOC (amendment E14): checks of the ZTF period of WDJ170125.28+343530.59.  -> work/wd/fu/period_checks_3230.json"""
import sys; sys.path.insert(0, "code/wd/fu")
from fulib import *
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
import astropy.units as u
I = 3230; R = FU + "/raw/%d" % I; zj = json.load(open(FU + "/ztf_%d.json" % I)); P0 = zj["peak"]["period_d"]; g = pd.read_csv(R + "/gaia_row.csv").iloc[0]; sc = SkyCoord(float(g.ra) * u.deg, float(g.dec) * u.deg)
z = pd.read_csv(R + "/ztf_target_bypos.csv"); z = z[(z.catflags == 0) & (z.magerr > 0)].copy(); z["t"] = z.hjd - 2400000.5; z["y"] = z.mag - z.groupby("oid").mag.transform("median")
def fit(d, P, bands=None):
    """per band: y = c - A cos(2 pi (t - T0)/P), common T0 is not imposed here: returns per-band (A, e_A, phase of maximum light in cycles at t = 0, chi2, n)"""
    out = {}
    for b, q in d.groupby("filtercode"):
        if len(q) < 12: continue
        w = 2 * np.pi * q.t.values / P; A = np.column_stack([np.ones(len(q)), np.cos(w), np.sin(w)]) / q.magerr.values[:, None]; cov = np.linalg.inv(A.T @ A); p = cov @ A.T @ (q.y.values / q.magerr.values); r = q.y.values / q.magerr.values - A @ p; c2 = float(r @ r); sc_ = max(1.0, c2 / (len(q) - 3))
        amp = float(np.hypot(p[1], p[2])); J = np.array([0, p[1] / amp, p[2] / amp]); ea = float(np.sqrt(J @ cov @ J * sc_)); ph = float((np.arctan2(-p[2], -p[1]) / (2 * np.pi)) % 1); eph = float(ea / amp / (2 * np.pi)); c0 = float(np.sum(((q.y.values - np.average(q.y.values, weights=1 / q.magerr.values ** 2)) / q.magerr.values) ** 2))
        out[b] = dict(n=len(q), amp=amp, e_amp=ea, phase_max_at_t0=ph, e_phase=eph, chi2=c2, chi2_const=c0, red_chi2=c2 / (len(q) - 3))
    return out
def chi_total(d, P): return sum(v["chi2"] for v in fit(d, P).values())
gr = z[z.filtercode.isin(["zg", "zr"])]; span = gr.t.max() - gr.t.min(); grid = P0 + np.linspace(-1, 1, 201) * 0.2 * P0 ** 2 / span; c = np.array([chi_total(gr, p) for p in grid]); k = int(np.argmin(c)); q2 = np.polyfit(grid[max(k - 8, 0):k + 9] - grid[k], c[max(k - 8, 0):k + 9], 2); Pb = float(grid[k] - q2[1] / (2 * q2[0])); red = c[k] / (len(gr) - 6); eP = float(np.sqrt(red / q2[0]))
F = fit(z, Pb); tref = float(np.average(gr.t)); ncyc = np.floor(tref / Pb); T0 = float((ncyc + 1 - F["zr"]["phase_max_at_t0"]) * Pb) if False else None
# epoch of maximum light near the middle of the data, from the r band: maximum when (t/P - phase) is an integer -> t = (n + phase) P
phr = F["zr"]["phase_max_at_t0"]; n0 = np.round(tref / Pb - phr); T0 = float((n0 + phr) * Pb); eT0 = float(F["zr"]["e_phase"] * Pb)
def phase(t): return float(((t - T0) / Pb) % 1)
def ephase(t): return float(np.hypot(F["zr"]["e_phase"], abs(t - T0) / Pb * eP / Pb))
res = dict(iwd=I, post_hoc=True, period_d=Pb, e_period_d=eP, period_h=Pb * 24, T0_hjd_minus_2400000p5=T0, e_T0_d=eT0, bands={b: v for b, v in F.items()}, phase_difference_g_minus_r=float(((F["zg"]["phase_max_at_t0"] - phr + 0.5) % 1) - 0.5), phase_difference_i_minus_r=float(((F["zi"]["phase_max_at_t0"] - phr + 0.5) % 1) - 0.5) if "zi" in F else None)
sub = {}
for name, d in (("field 680", z[z.field == 680]), ("field 681", z[z.field == 681]), ("first half", z[z.t < gr.t.median()]), ("second half", z[z.t >= gr.t.median()])):
    f_ = fit(d, Pb); sub[name] = {b: dict(n=v["n"], amp=v["amp"], e_amp=v["e_amp"], phase_minus_all=float(((v["phase_max_at_t0"] - F[b]["phase_max_at_t0"] + 0.5) % 1) - 0.5), e_phase=v["e_phase"]) for b, v in f_.items() if b in ("zg", "zr")}
res["subsets"] = sub
# (b) Pan-STARRS
D = pd.read_csv(R + "/ps1_detections.csv"); D = D[(D.psfFlux > 0) & (D.psfFluxErr > 0) & (D.psfQfPerfect > 0.95)].copy(); D["y"] = -2.5 * np.log10(D.psfFlux / 3631.0); D["magerr"] = np.hypot(1.0857 * D.psfFluxErr / D.psfFlux, 0.02); FN = {1: "g", 2: "r", 3: "i", 4: "z", 5: "y"}; D["filtercode"] = D.filterID.map(FN)
tt = Time(D.obsTime.values, format="mjd", scale="utc", location=EarthLocation.of_site("haleakala")); D["t"] = (tt.utc + tt.light_travel_time(sc, "heliocentric")).mjd; fp = fit(D, Pb)
from scipy.stats import chi2 as chi2d
res["panstarrs"] = {b: dict(n=v["n"], amp=v["amp"], e_amp=v["e_amp"], dchi2=v["chi2_const"] - v["chi2"], p_2dof=float(chi2d.sf(v["chi2_const"] - v["chi2"], 2)), red_chi2_const=v["chi2_const"] / (v["n"] - 1), red_chi2_sinusoid=v["red_chi2"], phase=phase(0) and float(((v["phase_max_at_t0"] - phr + 0.5) % 1) - 0.5), e_phase=v["e_phase"], phase_extrapolation_error=ephase(float(D.t.mean()))) for b, v in fp.items()}
tot = sum(v["dchi2"] for v in res["panstarrs"].values()); res["panstarrs_total"] = dict(dchi2=float(tot), dof=2 * len(res["panstarrs"]), p=float(chi2d.sf(tot, 2 * len(res["panstarrs"]))))
# (c) DESI exposure
ef = pd.read_csv(R + "/desi_exp_fibermap.csv").iloc[0]; td = Time(ef.MJD + 0.5 * ef.EXPTIME / 86400.0, format="mjd", scale="utc", location=EarthLocation.of_site("kitt peak")); hd = (td.utc + td.light_travel_time(sc, "heliocentric")).mjd; v = json.load(open(FU + "/vel_t3230.json")); dv = v["emission_wd_at_its_velocity"]["Halpha"]["v"] - v["white_dwarf"]["without_central_5A"]["v"]
res["desi"] = dict(hjd_mid_minus_2400000p5=float(hd), phase=phase(hd), e_phase=float(np.hypot(ephase(hd), 0.5 * ef.EXPTIME / 86400.0 / Pb)), exposure_in_cycles=float(ef.EXPTIME / 86400.0 / Pb), emission_minus_wd_kms=float(dv), predicted_sign_if_heated_face="blueshift" if phase(hd) < 0.5 else "redshift", observed_sign="blueshift" if dv < 0 else "redshift", sin_term=float(-np.sin(2 * np.pi * phase(hd))), note="MJD of the DESI exposure table taken as the start of the exposure")
# (d) Roman visits
rv = json.load(open(FU + "/roman_visits.json")); rows = []
for x in rv["per_filter"]:
    for ts, fl, er in zip(x["visit_start"], x["visit_flux_njy"], x["visit_err_njy"]):
        t_ = Time(ts.replace(" ", "T"), scale="utc", location=EarthLocation.from_geocentric(0, 0, 0, unit="m")); h_ = (t_.utc + t_.light_travel_time(sc, "heliocentric")).mjd; rows.append(dict(filt=x["filt"], start=ts, phase=phase(h_), cos_term=float(np.cos(2 * np.pi * phase(h_))), flux_njy=fl, err_njy=er))
RV = pd.DataFrame(rows); RV["rel"] = RV.flux_njy / RV.groupby("filt").flux_njy.transform("mean") - 1; RV["rel_err"] = RV.err_njy / RV.groupby("filt").flux_njy.transform("mean"); RV["cosc"] = RV.cos_term - RV.groupby("filt").cos_term.transform("mean")
ir = RV[RV.filt.isin(["f129", "f146", "f158", "f184", "f213"])]; a = float(np.sum(ir.rel * ir.cosc / ir.rel_err ** 2) / np.sum(ir.cosc ** 2 / ir.rel_err ** 2)); ea = float(1 / np.sqrt(np.sum(ir.cosc ** 2 / ir.rel_err ** 2)))
res["roman"] = dict(phase_extrapolation_error=ephase(float(Time("2026-10-29T05:00:00").mjd)), visits=RV.round(4).to_dict("records"), common_fractional_semi_amplitude_infrared=a, e=ea, sigma=a / ea, note="visit fluxes relative to the filter mean regressed on the cosine of the ZTF phase (mean removed per filter); a positive value means brighter at ZTF maximum; starts of visits, visits last several minutes; the 1.8 per cent repeatability is not in the visit errors")
# (e) terms at 2P and P/2 (amendment E15)
harm = {}
for b_, q in z.groupby("filtercode"):
    cols = [np.ones(len(q))]
    for PP in (Pb, 2 * Pb, Pb / 2): w = 2 * np.pi * q.t.values / PP; cols += [np.cos(w), np.sin(w)]
    A = np.column_stack(cols) / q.magerr.values[:, None]; cov = np.linalg.inv(A.T @ A); p = cov @ A.T @ (q.y.values / q.magerr.values); r = q.y.values / q.magerr.values - A @ p; sc_ = max(1.0, float(r @ r) / (len(q) - 7)); o = {}
    for nm, k in (("P", 1), ("2P", 3), ("P/2", 5)):
        amp = float(np.hypot(p[k], p[k + 1])); J = np.zeros(7); J[k] = p[k] / amp; J[k + 1] = p[k + 1] / amp; o[nm] = dict(amp=amp, e_amp=float(np.sqrt(J @ cov @ J * sc_)), chi2_2dof=float(p[k:k + 2] @ np.linalg.inv(cov[k:k + 2, k:k + 2] * sc_) @ p[k:k + 2]))
    harm[b_] = o
res["harmonics"] = harm; print("harmonics", json.dumps(harm, default=float))
# daily aliases of the peak in the saved g+r periodogram
zz = np.load(FU + "/ztf_%d.npz" % I); f0 = zj["peak"]["f"]; al = {}
for dk in (-2, -1, 1, 2):
    mk = np.abs(zz["f"] - (f0 + dk * 1.0027379)) < 0.02
    if mk.any(): al["%+d" % dk] = dict(f=float(zz["f"][mk][np.argmax(zz["p"][mk])]), power=float(zz["p"][mk].max()), ratio_to_peak=float(zz["p"][mk].max() / zj["peak"]["power"]))
res["aliases"] = al; print("aliases", json.dumps(al))
# (f) orbit geometry, (g) modulation against the red star's own flux (amendment E16)
import fumodel
G_, MS, RS, CL = 6.674e-11, 1.98847e30, 6.957e8, 2.99792458e5
ph = json.load(open(FU + "/phot_3230.json")); hl = json.load(open(FU + "/halpha_luminosity.json"))["t3230"]; L_ = open("work/wd/ext/mamajek_EEM_dwarf.txt").read().split("\n"); hd_ = [l for l in L_ if l.startswith("#SpT")][0].replace("#", "").split(); row = [l.split() for l in L_ if l.split() and l.split()[0] == hl["dwarf_type"] + "V"][0]
m1 = ph["mass"]; m2 = float(row[hd_.index("Msun")]); r2 = float(row[hd_.index("R_Rsun")]); rwd = ph["radius"]["R_from_published_logg_mass_Rsun"]; vgrav = G_ * m1 * MS / (rwd * RS) / (CL * 1e3) / 1e3; dvc = res["desi"]["emission_minus_wd_kms"] + vgrav; edv = float(np.hypot(v["emission_wd_at_its_velocity"]["Halpha"]["e_v"], v["white_dwarf"]["without_central_5A"]["e_v"])); geo = {}
for nm, PP in (("P", Pb), ("2P", 2 * Pb)):
    a_ = (G_ * (m1 + m2) * MS * (PP * 86400) ** 2 / (4 * np.pi ** 2)) ** (1 / 3); q = m2 / m1; rl = a_ * 0.49 * q ** (2 / 3) / (0.6 * q ** (2 / 3) + np.log(1 + q ** (1 / 3))); vrel = 2 * np.pi * a_ / (PP * 86400) / 1e3; phs = phase(hd) if nm == "P" else None
    geo[nm] = dict(period_h=PP * 24, separation_Rsun=a_ / RS, roche_lobe_dwarf_Rsun=rl / RS, dwarf_fills=r2 / (rl / RS), relative_speed_kms=vrel, K_dwarf_kms_edge_on=vrel * m1 / (m1 + m2), K_wd_kms_edge_on=vrel * m2 / (m1 + m2))
ksum = -dvc / np.sin(2 * np.pi * phase(hd)); geo["P"].update(K_sum_needed_kms=float(ksum), e_K_sum=float(edv / abs(np.sin(2 * np.pi * phase(hd)))), sin_i_needed=float(ksum / geo["P"]["relative_speed_kms"]), e_sin_i=float(edv / abs(np.sin(2 * np.pi * phase(hd))) / geo["P"]["relative_speed_kms"]))
res["geometry"] = dict(m_wd=m1, m_dwarf=m2, r_dwarf=r2, dwarf_type=hl["dwarf_type"], wd_gravitational_redshift_kms=float(vgrav), emission_minus_wd_redshift_removed_kms=float(dvc), e_kms=edv, orbits=geo, note="emission from a heated face moves less than the dwarf's centre of mass, so sin(i) from it is a lower bound; mean-sequence mass and radius")
pt = pd.read_csv(FU + "/phot_3230.csv").set_index("band"); mod = {}
for zb, pb in (("zg", "gP"), ("zr", "rP"), ("zi", "iP")):
    fr = float(pt.loc[pb, "dwarf_njy"] / pt.loc[pb, "predicted_njy"]); af = float(10 ** (0.4 * F[zb]["amp"]) - 1); brel = json.load(open(FU + "/spec_t3230.json"))["fit"]["beta_rel"]; fr2 = fr * brel / (1 - fr + fr * brel)
    mod[zb] = dict(semi_amplitude_fraction_of_total=af, e=float(0.921 * F[zb]["e_amp"]), dwarf_fraction_predicted=fr, relative_to_dwarf_flux=af / fr, dwarf_fraction_at_spectrum_ratio=float(fr2), relative_to_dwarf_flux_at_spectrum_ratio=float(af / fr2), relative_to_wd_flux=af / (1 - fr))
res["modulation_vs_dwarf"] = mod; print("geometry", json.dumps(res["geometry"], default=float)); print("modulation", json.dumps(mod, default=float))
json.dump(res, open(FU + "/period_checks_3230.json", "w"), indent=1, default=float); print(json.dumps({k: v for k, v in res.items() if k not in ("roman",)}, default=float)[:3800]); print({k: v for k, v in res["roman"].items() if k != "visits"}); print(RV[RV.filt.isin(["f184", "f213", "f158"])][["filt", "start", "phase", "rel", "rel_err"]].round(3).to_string())
