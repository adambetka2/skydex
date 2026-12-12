"""POST HOC (amendment E7c): H-alpha luminosity implied by the emission equivalent width, against the bolometric luminosity of the fitted dwarf type.  -> work/wd/fu/halpha_luminosity.json"""
import sys; sys.path.insert(0, "code/wd/fu")
from fumodel import *
out = {}
for lab, i, T, lg in (("t3230", 3230, 17748.0, 7.576), ("t1400_desi", 1400, 32281.0, 7.40)):
    sp = json.load(open(FU + "/spec_%s.json" % lab)); ph = json.load(open(FU + "/phot_%d.json" % i)); f = roman_only_fit(i, T, lg); b = f["best"]; av = f["av"]; seq = sequence(); s = seq[seq.spt == b.spt].iloc[0]
    wd = float(np.interp(6565.0, LG, redden(LG, koester(T, lg), av) * b.S)); lam, fd = dwarf_spectrum_at_earth(float(b.Teff), float(b.f158_dwarf), av); m = (lam > 6520) & (lam < 6610) & (np.abs(lam - 6564.6) > 8); dw = float(np.median(fd[m]))
    ew, eew = sp["halpha"]["excess_EW_A"], sp["halpha"]["e_EW_A"]; d = 1000.0 / ph["radius"]["parallax_mas"] * PC; fline = ew * (wd + dw); L = 4 * np.pi * d ** 2 * fline; Lbol = 4 * np.pi * (s.R * RSUN) ** 2 * SIGSB * s.Teff ** 4; brel = sp["fit"]["beta_rel"]
    out[lab] = dict(EW_A=ew, e_EW_A=eew, continuum_wd=wd, continuum_dwarf_beta1=dw, dwarf_fraction_of_continuum_beta1=dw / (wd + dw), dwarf_fraction_at_fitted_beta_rel=brel * dw / (wd + brel * dw), EW_relative_to_dwarf_continuum_beta1_A=ew * (wd + dw) / dw, EW_relative_to_dwarf_continuum_fitted_A=ew * (wd + brel * dw) / (brel * dw) if brel > 0 else None,
                    line_flux_cgs=fline, distance_pc=d / PC, L_halpha_erg_s=L, e_L_frac=float(np.hypot(eew / ew, 2 * ph["radius"]["frac_err_from_parallax"])), dwarf_type=b.spt, dwarf_Teff=float(s.Teff), dwarf_R_Rsun=float(s.R), L_bol_dwarf_erg_s=float(Lbol), log_LHa_over_Lbol=float(np.log10(L / Lbol)), post_hoc=True)
json.dump(out, open(FU + "/halpha_luminosity.json", "w"), indent=1); print(json.dumps(out, indent=None))
