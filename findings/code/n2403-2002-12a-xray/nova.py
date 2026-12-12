"""Rebuild the NGC 2403 candidate link from the public data. Python 3.13."""

import gzip
import hashlib
import re
from io import BytesIO, StringIO
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pymupdf
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.wcs import WCS
from matplotlib.colors import PowerNorm
from PIL import Image
from scipy.spatial import cKDTree
from scipy.stats import chi2

CACHE = Path("xcache")
CACHE.mkdir(exist_ok=True)
CHECKS = {
    s.split()[1]: s.split()[0]
    for s in Path(__file__).with_name("inputs.txt").read_text().splitlines()
}
HEASARC = "https://heasarc.gsfc.nasa.gov"
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/150/94&-out.max=unlimited"


def fetch(key, url, params=None):
    path = CACHE / key
    if not path.is_file():
        res = requests.get(url, params=params, timeout=100)
        res.raise_for_status()
        path.write_bytes(res.content)
    b = path.read_bytes()
    if b[:2] == b"\x1f\x8b":
        b = gzip.decompress(b)
    if key in CHECKS:
        assert hashlib.sha256(b).hexdigest() == CHECKS[key], key
    return b


def tap(key, query):
    b = fetch(
        key, HEASARC + "/xamin/vo/tap/sync", {"QUERY": query, "LANG": "ADQL", "REQUEST": "doQuery"}
    )
    assert b"QUERY_STATUS" in b and b"OVERFLOW" not in b and b'value="ERROR"' not in b
    return Table.read(BytesIO(b), format="votable").to_pandas().drop(columns="__row", errors="ignore")


def screen():
    query = """select srcid,name,n_contrib,ra,dec,bii,error_radius,ep_cts,ep_flux,ep_hr1,ep_hr2,
    ep_hr2_error,ep_hr3,dist_nn,fratio,fratio_2,fluxvar,approx_source_var,classx_class,
    gaiadr3_parallax_overerr,redshift_zsp,wise_name from xmmstack where n_contrib>=3
    and abs(bii)>20 and extent=0 and sum_flag=0 and dist_nn>20 and ep_cts>=200
    and fluxvar>=5 and (fratio>=10 or fratio_2>=10 or approx_source_var>=10)"""
    primary = tap("parent.vot", query).sort_values("srcid")
    assert len(primary) == primary.srcid.nunique() == 199
    primary.to_csv("parent.csv", index=False)
    soft = primary[(primary.ep_hr2 <= -0.7) & (primary.gaiadr3_parallax_overerr.fillna(0) < 3)]
    print("5XMM:", len(primary), "parent,", len(soft), "soft")
    ids = ",".join(repr(s) for s in soft.srcid)
    cols = ",".join(
        f"{c}_1_rate,{c}_1_rate_error,{c}_1_exposure,{c}_maskfrac,{c}_cts" for c in ["pn", "m1", "m2"]
    )
    visits = tap(
        "visits.vot",
        f"""select srcid,obsid,time,ep_hr1,ep_hr2,ep_cts,ep_flux,ep_flux_error,
                sum_flag,{cols} from xmmstack where srcid in ({ids}) and n_contrib is null""",
    )
    assert not visits.duplicated(["srcid", "obsid"]).any()
    assert visits.groupby("srcid").size().to_dict() == soft.set_index("srcid").n_contrib.to_dict()
    visits = visits.sort_values(["srcid", "time"])
    for c in ["pn", "m1", "m2"]:
        visits[c + "_sn"] = visits[c + "_1_rate"] / visits[c + "_1_rate_error"]
    visits.to_csv("visits.csv", index=False)
    best = visits.loc[visits.groupby("srcid").ep_cts.idxmax()]
    print(best[["srcid", "obsid", "ep_cts", "pn_sn", "m1_sn", "m2_sn"]].to_string(index=False))
    ok = best[["pn_sn", "m1_sn", "m2_sn"]].min(axis=1, skipna=False) > 5
    assert ok.sum() == 1
    return soft[soft.srcid == best[ok].srcid.iloc[0]].iloc[0]


def catalogs(candidate):
    pdf = fetch("franck.pdf", "https://arxiv.org/pdf/1210.0604v2")
    doc = pymupdf.open(stream=pdf, filetype="pdf")
    text = " ".join(doc[14].get_text().split())
    nova = re.findall(
        r"N2403 (\d{4}-\d{2}a)[a-z]? ([\d.]+) (07 \d+ [\d.]+) (65 \d+ [\d.]+) [\d.]+ ([\d.]+)", text
    )
    assert len(nova) == 9
    names, jd, ra, dec, mag = zip(*nova)
    opt = SkyCoord(list(ra), list(dec), unit=(u.hourangle, u.deg))
    viz = fetch("binder.tsv", VIZ).decode()

    def section(name):
        lines = viz.split("#Name: J/AJ/150/94/" + name + "\n")[1].split("#Table")[0].splitlines()
        lines = [s for s in lines if s.startswith(("NGC\t", "2403\t"))]
        return pd.read_csv(StringIO("\n".join(lines)), sep="\t")

    cat = section("table5")
    classes = section("sources").set_index("Xray")
    assert len(cat) == cat.Xray.nunique() == 298 and len(classes) == 190
    assert len(cat[cat.f_Xray == "*"]) == 108
    cx = SkyCoord(cat.RAdeg, cat.DEdeg, unit="deg")
    index, sep, _ = opt.match_to_catalog_sky(cx)
    xm = SkyCoord(candidate.ra, candidate.dec, unit="deg")
    out = pd.DataFrame(
        {
            "nova": names,
            "jd2450000": jd,
            "Halpha": mag,
            "ra_deg": opt.ra.deg,
            "dec_deg": opt.dec.deg,
            "nearest": cat.Xray.to_numpy()[index],
            "offset_arcsec": sep.arcsec,
        }
    )
    out.to_csv("matches.csv", index=False)
    print(out.to_string(index=False))
    i = opt.separation(xm).argmin()
    pos = opt[i]
    hit = cat.iloc[index[i]]
    print(
        "Nearest to chosen XMM source:",
        names[i],
        pos.separation(xm).arcsec,
        "arcsec; Chandra",
        hit.Name,
        hit.ePos,
        "arcsec positional error, class",
        classes.at[hit.Xray, "Fcl"],
    )
    print("Other Chandra source distance:", np.sort(pos.separation(cx).arcsec)[1])
    # Post-selection diagnostic: translate all nine by a common bearing and distance.
    rng = np.random.default_rng(240312)
    angle = rng.uniform(0, 360, (10000, 1)) * u.deg
    dr = np.sqrt(rng.uniform(10**2, 40**2, (10000, 1))) * u.arcsec
    shifted = opt.directional_offset_by(angle, dr)
    ids, dist, _ = shifted.flatten().match_to_catalog_sky(cx)
    ids, dist = ids.reshape(shifted.shape), dist.reshape(shifted.shape)
    hr = classes.HRs.reindex(cat.Xray).to_numpy()
    lines = []
    for rad in [0.25, 0.5, 1, 2]:
        for cut in ["all", "HRs<=-0.9"]:
            real, ctrl = sep.arcsec <= rad, dist.arcsec <= rad
            if cut != "all":
                real &= hr[index] <= -0.9
                ctrl &= hr[ids] <= -0.9
            lines.append([rad, cut, real.sum(), ctrl.any(axis=1).sum(), ctrl.sum(), len(shifted)])
    controls = pd.DataFrame(
        lines,
        columns=["radius", "sample", "observed", "trials_with_match", "total_matches", "trials"],
    )
    print(controls.to_string(index=False))
    controls.to_csv("offsets.csv", index=False)
    # Independently look for the known SN only after the blind peak search.
    assert classes.at[135, "SType"].strip() == "SN2004dj"
    return pos, Time(float(jd[i]) + 2450000, format="jd"), cx[cat.Xray.to_numpy() == 135][0]


def chandra(pos, start, sn):
    rows, cloud = [], []
    for obs in [2014, 4627, 4628, 4629, 4630]:
        url = f"https://cxc.cfa.harvard.edu/cdaftp/byobsid/{obs % 10}/{obs}/primary/acisf{obs:05d}N004_evt2.fits.gz"
        with fits.open(BytesIO(fetch(f"{obs}.gz", url))) as hd:
            evt = hd[1]
            assert evt.verify_checksum() == 1
            h, d = evt.header, evt.data
            assert h["OBS_ID"] == str(obs) and evt.columns.names[10:12] == ["x", "y"]
            w = WCS(h, keysel=["pixel"], colsel=[11, 12])
            a, b = w.all_world2pix([[pos.ra.deg, pos.dec.deg]], 1)[0]
            scale = abs(w.wcs.cdelt[0]) * 3600
            assert np.isclose(scale, 0.492)
            x, y = (d["x"] - a) * scale, (d["y"] - b) * scale
            r = np.hypot(x, y)
            if r.min() > 30:
                print("No local coverage:", obs, "nearest event", r.min(), "arcsec")
                continue
            # Find broad-band peaks across the chip without supplying either position.
            broad = (d["energy"] >= 300) & (d["energy"] < 7000) & (d["ccd_id"] == 7)
            pts = np.c_[d["x"][broad], d["y"][broad]].astype(float)
            tree = cKDTree(pts)
            nn = tree.query_ball_point(pts, 2 / scale, return_length=True)
            peaks = []
            for k in np.argsort(-nn):
                if nn[k] < 12:
                    break
                if all(np.linalg.norm(pts[k] - v) > 5 / scale for v in peaks):
                    peaks.append(pts[tree.query_ball_point(pts[k], 2 / scale)].mean(axis=0))
            sky = SkyCoord(w.all_pix2world(peaks, 1), unit="deg")
            soft = (d["energy"] >= 300) & (d["energy"] < 1000)
            hard = (d["energy"] >= 1000) & (d["energy"] < 7000)
            src, ann = r < 2, (r >= 4) & (r < 10)
            first = d["time"] < (h["TSTART"] + h["TSTOP"]) / 2
            local = soft & (r < 24)
            cloud.append(np.c_[x[local], y[local]])
            ctr = []
            for theta in np.arange(12) * np.pi / 6:
                ctr.append(
                    sum(np.hypot(x[local] - 12 * np.cos(theta), y[local] - 12 * np.sin(theta)) < 2)
                )
            rows.append(
                {
                    "obs": obs,
                    "date": h["DATE-OBS"],
                    "days": Time(h["DATE-OBS"]).mjd - start.mjd,
                    "live_s": h["EXPOSUR7"],
                    "soft": sum(src & soft),
                    "background": sum(ann & soft),
                    "soft_net": sum(src & soft) - sum(ann & soft) / 21,
                    "hard": sum(src & hard),
                    "hard_background": sum(ann & hard),
                    "first": sum(src & soft & first),
                    "last": sum(src & soft & ~first),
                    "min_chipx": d["chipx"][src & soft].min(),
                    "max_chipx": d["chipx"][src & soft].max(),
                    "max_of_12_controls": max(ctr),
                    "blind_peaks": len(peaks),
                    "sn_arcsec": min(sn.separation(sky).arcsec),
                    "nova_arcsec": min(pos.separation(sky).arcsec),
                }
            )
    tab = pd.DataFrame(rows)
    tab.to_csv("chandra.csv", index=False)
    print(tab.to_string(index=False))
    print(tab[["soft", "background", "hard", "hard_background", "first", "last"]].sum())
    assert (tab.sn_arcsec < 2).all()
    return np.vstack(cloud)


def xmm(pos, start):
    def read(obs, cam, kind):
        file = f"P{obs}{cam}{kind}1000.FTZ"
        return fits.getdata(
            BytesIO(fetch(file, HEASARC + f"/FTP/xmm/data/rev0/{obs}/PPS/" + file)),
            header=True,
        )

    rows, stamps = [], []
    for obs in ["0164560901", "0870870801"]:
        for cam in ["PNS003", "M1S001", "M2S002"]:
            d, h = read(obs, cam, "IMAGE_")
            exp, he = read(obs, cam, "EXPMAP")
            assert "200:500" in h["SLCTEXPR"] and h["FILTER"] == "Medium"
            w = WCS(h)
            assert w.wcs.compare(WCS(he).wcs) or np.allclose(
                w.world_to_pixel(pos), WCS(he).world_to_pixel(pos)
            )
            a, b = w.world_to_pixel(pos)
            y, x = np.indices(d.shape)
            r = np.hypot(x - a, y - b) * abs(w.wcs.cdelt[0]) * 3600
            src, ann = r < 15, (r > 25) & (r < 40)
            on, off = d[src].sum(), d[ann].sum()
            alpha = exp[src].astype(float).sum() / exp[ann].astype(float).sum()
            rows.append(
                {
                    "obs": obs,
                    "date": h["DATE-OBS"],
                    "days": Time(h["DATE-OBS"]).mjd - start.mjd,
                    "cam": cam,
                    "on": on,
                    "off": off,
                    "inner_8arcsec": d[r < 8].sum(),
                    "inner_background": off * exp[r < 8].astype(float).sum() / exp[ann].astype(float).sum(),
                    "expected_background": off * alpha,
                    "net": on - off * alpha,
                    "count_error": np.sqrt(on + off * alpha**2),
                    "median_exposure_s": np.median(exp[src]),
                }
            )
            if cam.startswith("PN"):
                stamps.append((d, a, b))
    df = pd.DataFrame(rows)
    print(df.to_string(index=False))
    df.to_csv("xmm.csv", index=False)
    early, late = list(df[df.cam == "PNS003"].itertuples())
    print(
        "Early pn net counts/ks and counting error:",
        early.net * 1000 / early.median_exposure_s,
        early.count_error * 1000 / early.median_exposure_s,
    )
    # Count every photon as source, even the expected background. Exact one-sided Poisson bound.
    print(
        "Late pn gross counts/ks 95% upper limit:",
        0.5 * chi2.ppf(0.95, 2 * (late.on + 1)) * 1000 / late.median_exposure_s,
    )
    print(
        "Late pn source counts expected at unchanged aperture rate:",
        early.net * late.median_exposure_s / early.median_exposure_s,
    )
    return stamps, df


def plot(cloud, stamps, df):
    # Real counts in fixed pixels. East left. No registration by peak brightness.
    bins = np.linspace(-18, 18, 73)
    img = np.histogram2d(*cloud.T, bins=[bins, bins])[0].T
    colors = plt.get_cmap("magma")
    cutout = Image.fromarray(colors(PowerNorm(0.42)(img[::-1]), bytes=True)[:, :, :3])
    cutout.resize((512, 512), Image.Resampling.NEAREST).save("acis.webp", lossless=True)
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 5.1), dpi=150)
    fig.subplots_adjust(left=0.05, right=0.95, wspace=0.095, bottom=0.21, top=0.82)
    fig.text(0.067, 0.92, "Soft X-rays at the optical nova position", weight="bold", fontsize=17)
    fig.text(
        0.067,
        0.858,
        "XMM-Newton pn  /  0.2–0.5 keV  /  same filter, pixel size and count scale",
        color="#40546b",
        fontsize=11,
    )
    for ax, (d, x, y), row in zip(axes, stamps, df[df.cam == "PNS003"].itertuples()):
        ax.imshow(d, origin="lower", vmin=0, vmax=18, cmap="magma", interpolation="nearest")
        ax.set(xlim=(x - 13, x + 13), ylim=(y - 13, y + 13), xticks=[], yticks=[])
        ax.add_patch(plt.Circle((x, y), 15 / 4, fill=False, color="#8be2fa", lw=1.4))
        ax.text(
            0.04,
            0.91,
            row.date[:10],
            color="white",
            transform=ax.transAxes,
            weight="bold",
            fontsize=11,
        )
        ax.plot([x - 11, x - 6], [y - 11, y - 11], color="white", lw=2)
        ax.text(x - 8.5, y - 10, "20″", color="white", ha="center")
        ax.set_xlabel(
            f"{row.on} counts  /  {row.expected_background:.1f} background\n{row.median_exposure_s / 1000:.1f} ks effective exposure",
            fontsize=11,
            labelpad=9,
        )
    fig.text(
        0.067,
        0.033,
        "Circles: 15″ radius. Background estimated locally. The later exposure was shorter.",
        fontsize=10,
        color="#40546b",
    )
    fig.savefig("fade.png")


if __name__ == "__main__":
    pos, start, sn = catalogs(screen())
    plot(chandra(pos, start, sn), *xmm(pos, start))
