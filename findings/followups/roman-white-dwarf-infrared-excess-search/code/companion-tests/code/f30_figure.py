"""Figure of the follow-up: four panels for WDJ170125.28+343530.59.  -> skydex/wd/roman-wd-excess-followup/assets/j1701_tests.webp
Colours: the first three slots of the chart palette in fixed order (blue = white dwarf alone, orange = with the red star, aqua = red star at the Roman prediction); data in dark grey."""
import sys; sys.path.insert(0, "code/wd/fu")
from fumodel import *
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, matplotlib.ticker
from PIL import Image
OUT = "skydex/wd/roman-wd-excess-followup/assets"; os.makedirs(OUT, exist_ok=True); BLUE, ORANGE, AQUA, INK, SUB = "#257de0", "#f47230", "#00b894", "#191919", "#666666"
plt.rcParams.update({"font.size": 8.5, "axes.edgecolor": SUB, "axes.labelcolor": INK, "xtick.color": SUB, "ytick.color": SUB, "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
fig, ax = plt.subplots(2, 2, figsize=(10.4, 7.0), dpi=110)
# (a) photometry not used in the fit
P = pd.read_csv(FU + "/phot_3230.csv"); ph = json.load(open(FU + "/phot_3230.json")); WL = dict(FUV=0.154, NUV=0.231, uS=0.355, gS=0.469, rS=0.617, iS=0.748, zS=0.893, gP=0.481, rP=0.616, iP=0.750, zP=0.867, yP=0.961, BP=0.511, G=0.622, RP=0.777, W1=3.37, W2=4.62)
RW = dict(f062=0.62, f087=0.87, f106=1.06, f129=1.29, f146=1.46, f158=1.58, f184=1.84, f213=2.13); d, e, gaia, w = roman_data(3230); f = roman_only_fit(3230, 17748.0, 7.576); b = f["best"]; seq = sequence(); c = comp10(seq[seq.spt == b.spt].iloc[0]); a = ax[0, 0]
rb = [k for k in RW if k in d]; a.plot([RW[k] for k in rb], [b.S * wdflux(17748.0, 7.576, f["av"], k) / 1e3 for k in rb], "-", color=BLUE, lw=1.6); a.plot([RW[k] for k in rb], [(b.S * wdflux(17748.0, 7.576, f["av"], k) + b.D * c[k]) / 1e3 for k in rb], "-", color=ORANGE, lw=1.6)
P["wl"] = P.band.map(WL); q = P.sort_values("wl").groupby("wl").first().reset_index(); a.plot(q.wl, q.wd_njy / 1e3, "--", color=BLUE, lw=1.2, label="white dwarf alone (17,748 K)"); a.plot(q.wl, q.predicted_njy / 1e3, "--", color=ORANGE, lw=1.2, label="white dwarf + %s dwarf: Roman-only fit (solid) and its prediction (dashed)" % b.spt)
a.errorbar([RW[k] for k in rb], [d[k] / 1e3 for k in rb], [e[k] / 1e3 for k in rb], fmt="s", ms=4.5, color=INK, lw=0.8, label="Roman (fitted)"); a.errorbar(P.wl, P.observed_njy / 1e3, P.observed_err / 1e3, fmt="o", ms=4, mfc="white", mec=INK, ecolor=INK, lw=0.8, label="GALEX, SDSS, Pan-STARRS, Gaia, WISE (not fitted)")
a.set_xscale("log"); a.set_yscale("log"); a.set_xticks([0.2, 0.5, 1, 2, 4]); a.set_xticklabels(["0.2", "0.5", "1", "2", "4"]); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); a.set_xlabel("wavelength (micron)"); a.set_ylabel("flux (microjansky)"); a.set_title("a  Photometry outside the fit", loc="left", fontsize=9.5, color=INK); a.legend(fontsize=6.8, loc="lower left"); a.set_ylim(2, 300)
# (b) red spectrum
z = np.load(FU + "/spec_t3230.npz"); B = z["bins"]; p = z["p"]; p0 = z["p0"]; sp = json.load(open(FU + "/spec_t3230.json")); m = (B[:, 0] > 6000) & (B[:, 0] < 9700); a = ax[0, 1]; l = B[m, 0]
def rb50(l_, f_):
    k = (l_ // 60).astype(int); g = pd.DataFrame(dict(k=k, l=l_, f=f_)).groupby("k").mean(); return g.l.values, g.f.values
x_, y_ = rb50(l, B[m, 1]); a.plot(x_, y_, "-", color=INK, lw=0.9, label="DESI spectrum, %s, %d s (60 A bins)" % (sp["spectrum"]["date"][:10], round(sp["spectrum"]["exptime"])))
a.plot(l, p0[0] * B[m, 3] + p0[1] * B[m, 4], color=BLUE, lw=1.4, label="white dwarf alone"); a.plot(l, p[0] * B[m, 3] + p[1] * B[m, 4] + p[2] * B[m, 5], color=ORANGE, lw=1.4, label="with the red star at the fitted %.2f of the predicted ratio" % sp["fit"]["beta_rel"]); a.plot(l, p[0] * (B[m, 3] + B[m, 5]) + p[1] * B[m, 4], color=AQUA, lw=1.2, ls="--", label="with the red star at the predicted ratio")
for t0, t1 in [(6860, 6960), (7570, 7720), (8100, 8370), (8900, 9200), (9300, 9700)]: a.axvspan(t0, t1, color="#eeeeee", lw=0)
a.set_xlim(6000, 9700); a.set_ylim(0, 1.25 * np.nanpercentile(y_, 98)); a.set_xlabel("vacuum wavelength (Angstrom); grey bands are not fitted (telluric)"); a.set_ylabel("flux (1e-17 erg/s/cm2/A)"); a.set_title("b  Red end of the optical spectrum", loc="left", fontsize=9.5, color=INK); a.legend(fontsize=6.8, loc="upper right")
# (c) H-alpha
a = ax[1, 0]; CK = 299792.458
for lab, col, nm in (("t3230", ORANGE, "WDJ170125.28+343530.59"), ("null1157", BLUE, "comparison white dwarf (no excess)")):
    z = np.load(FU + "/spec_%s.npz" % lab); v = (z["ha_lam"] - 6564.61) / 6564.61 * CK; r = z["ha_flux"] / z["ha_model"]; k = np.abs(v) < 1500; a.step(v[k], r[k], where="mid", color=col, lw=1.2, label=nm)
a.axhline(1, color=SUB, lw=0.6); a.axvline(0, color=SUB, lw=0.6, ls=":"); a.set_xlabel("velocity from H-alpha rest (km/s)"); a.set_ylabel("flux / white dwarf model"); a.set_title("c  H-alpha core: emission of %.1f +- %.1f A" % (sp["halpha"]["excess_EW_A"], sp["halpha"]["e_EW_A"]), loc="left", fontsize=9.5, color=INK); a.legend(fontsize=6.8, loc="upper right")
# (d) ZTF: light curves folded on the period (if one was found), else the periodogram
a = ax[1, 1]
try:
    zj = json.load(open(FU + "/ztf_3230.json")); pcf = FU + "/period_checks_3230.json"
    if os.path.exists(pcf):
        pc_ = json.load(open(pcf)); Pb, T0 = pc_["period_d"], pc_["T0_hjd_minus_2400000p5"]; z = pd.read_csv(FU + "/raw/3230/ztf_target_bypos.csv"); z = z[(z.catflags == 0) & (z.magerr > 0)].copy(); z["y"] = z.mag - z.groupby("oid").mag.transform("median"); z["ph"] = ((z.hjd - 2400000.5 - T0) / Pb) % 1
        for b, mk, off, nm in (("zg", "o", 0.0, "g"), ("zr", "s", 0.16, "r"), ("zi", "^", 0.36, "i")):
            q = z[z.filtercode == b]; kb = np.floor(q.ph * 16).astype(int); gq = q.assign(k=kb).groupby("k").apply(lambda t_: pd.Series(dict(m=np.average(t_.y, weights=1 / t_.magerr ** 2), e=1 / np.sqrt((1 / t_.magerr ** 2).sum()))), include_groups=False)
            xx = (gq.index.values + 0.5) / 16; xx2 = np.concatenate([xx, xx + 1]); a.errorbar(xx2, np.tile(gq.m.values, 2) + off, np.tile(gq.e.values, 2), fmt=mk, ms=4.5, color=INK, mfc="white" if b != "zr" else INK, lw=0.8); a.text(2.03, off, "%s  %d pts" % (nm, len(q)), va="center", fontsize=7.5, color=INK)
            ph_ = np.linspace(0, 2, 200); a.plot(ph_, off - pc_["bands"][b]["amp"] * np.cos(2 * np.pi * (ph_ - (pc_["bands"][b]["phase_max_at_t0"] - pc_["bands"]["zr"]["phase_max_at_t0"]))), color=ORANGE, lw=1.2)
        a.invert_yaxis(); a.set_xlim(0, 2.35); a.set_xlabel("phase of the %.5f-day period (two cycles; 0 = maximum light in r)" % Pb); a.set_ylabel("magnitude minus median (offset by band)"); a.set_title("d  ZTF, folded: %s" % ("period claimed" if zj["period_claimed"] else "signal %.0f times the highest shuffle; %s" % (zj["peak"]["power"] / zj["shuffle_threshold_max_of_300"], "not claimed" )), loc="left", fontsize=9.5, color=INK)
    else:
        z = np.load(FU + "/ztf_3230.npz"); a.plot(1 / z["f"], z["p"], color=INK, lw=0.6, label="g + r, %d points" % len(z["t"])); a.axhline(zj["shuffle_threshold_max_of_300"], color=ORANGE, lw=1.2, label="highest of 300 shuffles")
        if len(z["cmp_pmax"]): a.axhline(z["cmp_pmax"].max(), color=BLUE, lw=1.2, ls="--", label="highest peak among %d comparison stars" % len(z["cmp_pmax"]))
        a.set_xscale("log"); a.set_xlabel("period (days)"); a.set_ylabel("Lomb-Scargle power"); a.legend(fontsize=6.8, loc="upper left"); a.set_title("d  ZTF period search: %s" % zj["verdict"].replace("PERIOD", "period"), loc="left", fontsize=9.5, color=INK)
except Exception as ex: a.text(0.5, 0.5, "ZTF analysis not available", ha="center", transform=a.transAxes); print("panel d:", ex)
for a in ax.ravel(): a.grid(True, color="#e6e6e6", lw=0.5); a.set_axisbelow(True)
fig.tight_layout(); fig.savefig(OUT + "/j1701_tests.png"); im = Image.open(OUT + "/j1701_tests.png").convert("RGB")
for qv in (85, 75, 65, 55, 45):
    im.save(OUT + "/j1701_tests.webp", "WEBP", quality=qv, method=6)
    if os.path.getsize(OUT + "/j1701_tests.webp") <= 145000: break
os.remove(OUT + "/j1701_tests.png"); print("figure", os.path.getsize(OUT + "/j1701_tests.webp"), "bytes, quality", qv, im.size)
