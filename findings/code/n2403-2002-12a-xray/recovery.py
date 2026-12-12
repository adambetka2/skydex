"""Check XMM observations bracketing 2004; derive the 2005 raw MOS positions independently."""

from io import StringIO
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree
from scipy.stats import binom

from archive import get, pps, base, save_manifest

nova = SkyCoord("07h37m38.36s +65d36m29.8s")
sn = SkyCoord("07h37m17.044s +65d35m57.84s")
origin = Time("2002-12-30T00:00:00").mjd + 0.124


def coords(header, columns, pos=nova):
    w = WCS(header, keysel=["pixel"], colsel=columns)
    x, y = w.all_world2pix([[pos.ra.deg, pos.dec.deg]], 1)[0]
    return x, y, abs(w.wcs.cdelt[0]) * 3600


def xmm_images():
    rows = []
    images = Path(__file__).with_name("images.txt").read_text().splitlines()
    assert len(set(images)) == 27
    for name in images:
        d, h = fits.getdata(pps(name), header=True)
        e, he = fits.getdata(pps(name.replace("IMAGE_", "EXPMAP")), header=True)
        assert "200:500" in h["SLCTEXPR"]
        w = WCS(h)
        a, b = w.world_to_pixel(nova)
        assert np.allclose([a, b], WCS(he).world_to_pixel(nova))
        y, x = np.indices(d.shape)
        r = np.hypot(x - a, y - b) * abs(w.wcs.cdelt[0]) * 3600
        off = (r > 25) & (r < 40)
        for radius in [8, 15]:
            on = r < radius
            alpha = e[on].astype(float).sum() / e[off].astype(float).sum()
            rows.append(
                dict(
                    obs=name[1:11],
                    date=h["DATE-OBS"],
                    days=Time(h["DATE-OBS"]).mjd - origin,
                    camera=name[11:13],
                    filter=h["FILTER"],
                    radius=radius,
                    on=int(d[on].sum()),
                    off=int(d[off].sum()),
                    alpha=alpha,
                    bg=alpha * d[off].sum(),
                    live_median_s=np.median(e[on]),
                    coverage=np.mean(e[on] > 0),
                )
            )
    table = pd.DataFrame(rows).sort_values(["days", "radius"])
    table.to_csv("all_xmm.csv", index=False, float_format="%.8g")
    print(table[table.radius == 15].groupby("obs")[["on", "bg"]].sum())


def early():
    rows = []
    for cam in ["M1S010", "M2S011", "PNS009"]:
        prefix = "P0150651201" + cam
        image = fits.open(pps(prefix + "IMAGE_1000.FTZ"))
        d, h = fits.getdata(pps(prefix + cam[0] + "IEVLI0000.FTZ"), 1, header=True)
        a, b, scale = coords(h, [6, 7])
        x, y = (d["X"] - a) * scale, (d["Y"] - b) * scale
        r = np.hypot(x, y)
        band = (d["PI"] > 200) & (d["PI"] <= 500)
        pn = cam.startswith("PN")
        if pn:
            assert "NEXT_TO_OFFSET_COLUMN" in h.comments["XMMEA_4"]
            mask = (
                (d["PATTERN"] == 0) & (d["RAWY"] > 12) & ((d["FLAG"] & 0x2FB002C) == 0)
            )
        else:
            mask = (d["PATTERN"] <= 12) & ((d["FLAG"] & 0x766BA000) == 0)
        # The exposure time split follows each CCD's good-time intervals, not wall time.
        fraction = np.full(len(r), np.nan)
        for ccd in np.unique(d["CCDNR"][r < 45]):
            key = (str(ccd) if ccd > 1 else "") + "DSVAL1"
            assert int(image[0].header[key]) == ccd
            gt = image[int(ccd)].data
            live = np.sum(gt["STOP"] - gt["START"])
            elapsed = 0
            local = np.flatnonzero((d["CCDNR"] == ccd) & (r < 45))
            t = d["TIME"][local]
            for start, stop in gt:
                k = (t >= start) & (t <= stop)
                fraction[local[k]] = (elapsed + t[k] - start) / live
                elapsed += stop - start
        clean = (d["FLAG"] == 0) & (d["PATTERN"] <= (4 if pn else 12))
        for label, keep in [
            ("image_gti", mask & np.isfinite(fraction)),
            ("unflagged_full", clean),
        ]:
            ok = keep & band
            first = (
                fraction < 0.5
                if label == "image_gti"
                else d["TIME"] < (h["TSTOP"] + h["TSTART"]) / 2
            )
            off = ok & (r > 25) & (r < 40)
            for radius in [8, 15]:
                on = ok & (r < radius)
                rows.append(
                    dict(
                        cam=cam[:2],
                        selection=label,
                        radius=radius,
                        on=on.sum(),
                        off=off.sum(),
                        flag16=(on & (d["FLAG"] == 16)).sum(),
                        first=(on & first).sum(),
                        last=(on & ~first).sum(),
                        unique_pixels=len(set(zip(d["RAWX"][on], d["RAWY"][on]))),
                        mean_west=x[on].mean(),
                        mean_north=y[on].mean(),
                    )
                )
        image.close()
    t = pd.DataFrame(rows)
    t.to_csv("early_events.csv", index=False, float_format="%.8g")
    for row in t[t.cam != "PN"].groupby(["selection", "radius"]):
        (label, radius), p = row
        on, off = p.on.sum(), p.off.sum()
        alpha = radius**2 / (40**2 - 25**2)
        print(
            "MOS",
            label,
            radius,
            on,
            off,
            alpha * off,
            binom.sf(on - 1, on + off, alpha / (1 + alpha)),
        )


def catalog():
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/150/94&-out.max=unlimited"

    def body(path):
        return "\n".join(
            s for s in path.read_text().splitlines() if not s.startswith("#")
        ).encode()

    v = get(url, "binder.tsv", canonical=body).read_text()
    section = v.split("#Name: J/AJ/150/94/table5\n")[1].split("#Table")[0]
    frame = pd.read_csv(
        StringIO(
            "\n".join(
                s for s in section.splitlines() if s.startswith(("NGC\t", "2403\t"))
            )
        ),
        sep="\t",
    ).set_index("Xray")
    assert len(frame) == 298 and frame.index.is_unique
    return frame


def register(d, cat):
    # Detect broad-band peaks before projecting the nova. Clip individual hot pixels.
    keep = (d["PATTERN"] <= 12) & (d["ENERGYE1"] >= 70) & (d["ENERGYE1"] < 1000)
    hist = np.histogram2d(d["RAWX"][keep], d["RAWY"][keep], bins=2 * [np.arange(611)])[
        0
    ]
    z = gaussian_filter(np.minimum(hist, 10), 3)
    peaks = np.column_stack(np.where(maximum_filter(z, size=21) == z))
    peaks = peaks[np.argsort(-z[tuple(peaks.T)])[:24]]
    coord = SkyCoord(cat.RAdeg, cat.DEdeg, unit="deg").transform_to(
        nova.skyoffset_frame()
    )
    sky = np.c_[coord.lon.arcsec, coord.lat.arcsec]
    # The two brightest broad peaks in each MOS chip match #42 and #92, in this order.
    start = sky[cat.index.get_indexer([42, 92])]
    delta = np.diff(start, axis=0)[0]
    shift = np.diff(peaks[:2], axis=0)[0]
    angle = np.arctan2(*shift[::-1]) - np.arctan2(*delta[::-1])
    rotation = np.array(
        [[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]]
    )
    guess = (sky - start[0]) @ rotation / 1.1 + peaks[0]
    distances, indices = cKDTree(peaks).query(guess)
    # Exclude both the nova and the radio supernova; retain SN 2004dj as a position check.
    ref = (cat.Ncts.to_numpy() > 100) & (distances < 5) & ~cat.index.isin([133, 135])
    assert ref.sum() >= 10 and len(set(indices[ref])) == ref.sum()
    X = np.c_[sky[ref], np.ones(ref.sum())]
    Y = peaks[indices[ref]]
    transform = np.linalg.lstsq(X, Y, rcond=None)[0]
    residual = np.linalg.norm(Y - X @ transform, axis=1) * 1.1
    loo = residual / (1 - np.diag(X @ np.linalg.pinv(X)))
    snpos = sn.transform_to(nova.skyoffset_frame())
    snxy = np.array([snpos.lon.arcsec, snpos.lat.arcsec, 1]) @ transform
    check = cKDTree(peaks).query(snxy)[0] * 1.1
    assert check < 4 and np.sqrt(np.mean(loo**2)) < 4
    return transform, cat.index[ref], loo, check


def raw_mos():
    cat = catalog()
    controls, rows, anchors, stamps = [], [], [], []
    for cam in ["M1S001", "M2S002"]:
        name = f"1069_0301860301_{cam}10IME.FIT.gz"
        d, h = fits.getdata(get(base + "rev0/0301860301/ODF/" + name), 1, header=True)
        assert h["CCDID"] == 1 and h["DATE-OBS"].startswith("2005-10-11")
        transform, ids, loo, check = register(d, cat)
        anchors.extend((cam, i, err) for i, err in zip(ids, loo))
        print(
            cam,
            "predicted XY",
            transform[-1],
            "anchors",
            len(ids),
            "LOO RMS",
            np.sqrt(np.mean(loo**2)),
            "SN residual",
            check,
            "days",
            Time(h["DATE-OBS"]).mjd - origin,
        )
        xy = np.column_stack([d["RAWX"], d["RAWY"]]) - transform[-1]
        r = np.linalg.norm(xy, axis=1)
        first = d["FRAME"] < (int(d["FRAME"].min()) + int(d["FRAME"].max())) / 2
        for low, high, pattern in [
            (40, 150, 0),
            (40, 150, 12),
            (70, 100, 0),
            (150, 1000, 12),
        ]:
            ok = (
                (d["PATTERN"] <= pattern)
                & (d["ENERGYE1"] >= low)
                & (d["ENERGYE1"] < high)
            )
            for radius in [8, 12, 16]:
                on = ok & (r < radius)
                off = ok & (r > 22) & (r <= 36)
                alpha = radius**2 / (36**2 - 22**2)
                rows.append(
                    dict(
                        camera=cam[:2],
                        low=low,
                        high=high,
                        max_pattern=pattern,
                        radius_pixels=radius,
                        rawx=transform[-1, 0],
                        rawy=transform[-1, 1],
                        refs=len(ids),
                        loo_rms_arcsec=np.sqrt(np.mean(loo**2)),
                        sn_arcsec=check,
                        on=on.sum(),
                        off=off.sum(),
                        bg=off.sum() * alpha,
                        first=(on & first).sum(),
                        last=(on & ~first).sum(),
                        bg_first=(off & first).sum() * alpha,
                        bg_last=(off & ~first).sum() * alpha,
                        max_pixel=np.unique(xy[on], axis=0, return_counts=True)[
                            1
                        ].max(),
                        n_frames=len(np.unique(d["FRAME"][on])),
                        centroid_offset_arcsec=np.linalg.norm(xy[on].mean(axis=0))
                        * 1.1,
                        local_tail=binom.sf(
                            on.sum() - 1, on.sum() + off.sum(), alpha / (1 + alpha)
                        ),
                    )
                )
            if (low, high, pattern) == (40, 150, 0):
                # Grid spacing > aperture diameter. Include real confusing sources in the controls.
                sky = xy[ok] @ np.linalg.inv(transform[:2])
                stamps.append(
                    np.histogram2d(
                        sky[:, 1], -sky[:, 0], bins=2 * [np.arange(-45, 46, 2)]
                    )[0]
                )
                for east in range(-150, 151, 30):
                    for north in range(-150, 151, 30):
                        offset = np.array([east, north]) @ transform[:2]
                        nr = np.linalg.norm(xy[ok] - offset, axis=1)
                        controls.append(
                            [
                                cam[:2],
                                east,
                                north,
                                (nr < 12).sum(),
                                ((nr > 22) & (nr <= 36)).sum(),
                            ]
                        )
    pd.DataFrame(anchors, columns=["camera", "source", "loo_arcsec"]).to_csv(
        "anchors.csv", index=False
    )
    tab = pd.DataFrame(rows)
    tab.to_csv("raw_mos.csv", index=False, float_format="%.8g")
    ctr = pd.DataFrame(controls, columns=["camera", "east", "north", "on", "off"])
    ctr.to_csv("raw_control.csv", index=False)
    print(ctr.groupby(["east", "north"]).on.sum().nlargest(5))
    print(tab[tab.radius_pixels == 12].round(3).to_string(index=False))
    for i, s in enumerate(stamps):
        np.savetxt(f"mos{i + 1}.csv", s, delimiter=",", fmt="%d")


if __name__ == "__main__":
    xmm_images()
    early()
    raw_mos()
    save_manifest("recovery")
