"""Cross-match the vetting list of a field with the field's known-object list (a03_known.py) within max(10 arcsec, Re).
usage: a11_vet_xmatch.py <tag>     output: work/dwarfgal/<tag>/vet_xmatch.csv"""
import sys, warnings, numpy as np, pandas as pd, importlib
warnings.simplefilter("ignore"); sys.path.insert(0, "code/dwarfgal"); a01 = importlib.import_module("a01_hosts")
tag = sys.argv[1]; W = "work/dwarfgal/" + tag; V = pd.read_csv(W + "/vet_list.csv"); K = pd.read_csv("work/dwarfgal/known/%s_known.csv" % tag); P = pd.read_csv(W + "/pages.csv").set_index("id"); rows = []
for v in V.itertuples():
    s = a01.sep(v.ra, v.dec, K.ra.values, K.dec.values) * 3600; rad = max(10.0, v.re_as); m = s < rad; dw = m & ~K.source.isin(["NED", "SIMBAD"]).values
    rows.append(dict(id=v.id, page=int(P.page[v.id]), row=int(P.row[v.id]), ra=round(v.ra, 5), dec=round(v.dec, 5), snr=round(v.snr, 1), re=round(v.re_as, 1), mu=round(v.mu_e_mean, 2), m=round(v.mtot, 2), n_dwarf_cat=int(dw.sum()), n_ned=int((m & (K.source == "NED").values).sum()),
                     dwarf_cat=" | ".join(sorted(set(K.source[dw].str.split(" \\(").str[0] + ":" + K.name[dw].astype(str))))[:110], ned=" | ".join(K.name[m & (K.source == "NED").values].astype(str))[:60]))
R = pd.DataFrame(rows); R.to_csv(W + "/vet_xmatch.csv", index=False); print(len(R), "on the vetting list;", int((R.n_dwarf_cat > 0).sum()), "in a dwarf/LSB catalogue;", int(((R.n_dwarf_cat == 0) & (R.n_ned > 0)).sum()), "only in NED;", int(((R.n_dwarf_cat == 0) & (R.n_ned == 0)).sum()), "in neither")
pd.set_option("display.width", 250); print(R.drop(columns=["ra", "dec", "n_dwarf_cat", "n_ned"]).to_string(index=False))
