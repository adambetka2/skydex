"""Compare spectral shapes for XMM 0164560901 source 12, using each camera's response."""

from pathlib import Path
import tarfile

from astropy.io import fits
from astropy.table import Table
import numpy as np
import pandas as pd
from scipy.special import xlogy

from archive import base, get, pps, raw, save_manifest

edges = np.arange(200, 5001) / 2000
energy = (edges[:-1] + edges[1:]) / 2
hc = 12.39841984  # keV Angstrom
obs = "0164560901"


def response(cam, version):
    def product(kind):
        return pps(f"P{obs}{cam}{kind}000C.FTZ")

    s, h = fits.getdata(product("SRSPEC"), header=True)
    b, hb = fits.getdata(product("BGSPEC"), header=True)
    area = fits.getdata(product("SRCARF"))
    assert h["SRCNUM"] == 12 and abs(h["SRC_RA"] - 114.40983) < 0.001
    assert abs(h["SRC_DEC"] - 65.60828) < 0.001 and h["AREASCAL"] == hb["AREASCAL"] == 1
    alpha = h["BACKSCAL"] * h["EXPOSURE"] / (hb["BACKSCAL"] * hb["EXPOSURE"])
    rmf = h["RESPFILE"]
    folder = "MOS/5eV/"
    if cam.startswith("PN"):
        folder = "PN/"
        if version:
            rmf = rmf.replace(".rmf", f"_v{version}.0.rmf")
    path = get(base + "responses/" + folder + rmf)
    matrix = fits.getdata(path, "MATRIX")
    chans = fits.getdata(path, "EBOUNDS")["CHANNEL"]
    assert np.array_equal(chans, s["CHANNEL"]) and np.array_equal(chans, b["CHANNEL"])
    assert np.array_equal(matrix["ENERG_LO"], area["ENERG_LO"])
    assert np.array_equal(matrix["ENERG_HI"], area["ENERG_HI"])
    good = (s["QUALITY"] == 0) & (chans >= 60) & (chans < 200)
    bands = np.unique(chans[good] // 5)
    grouping = np.array([good & (chans // 5 == band) for band in bands])
    bins = pd.DataFrame(
        dict(
            camera=cam[:2],
            first_pi=[chans[g][0] for g in grouping],
            last_pi=[chans[g][-1] for g in grouping],
            on=grouping @ s["COUNTS"],
            off=grouping @ b["COUNTS"],
            alpha=alpha,
        )
    )
    # The RMF is sparse, with one or more channel runs in each incident-energy row.
    ix = np.searchsorted(matrix["ENERG_HI"], energy)
    kernel = np.zeros((ix.max() + 1, len(bands)))
    for i in np.unique(ix):
        row = matrix[i]
        channel = np.zeros(len(chans))
        offset = 0
        for k, n in zip(
            np.atleast_1d(row["F_CHAN"])[: row["N_GRP"]],
            np.atleast_1d(row["N_CHAN"])[: row["N_GRP"]],
        ):
            channel[k : k + n] = row["MATRIX"][offset : offset + n]
            offset += n
        if offset:
            assert abs(channel.sum() - 1) < 0.002
        kernel[i] = grouping[:, :200] @ channel[:200]
    return bins, kernel[ix] * area["SPECRESP"][ix, None] * h["EXPOSURE"]


def atmospheres():
    # Frozen index from theossa.data, log g=9, KP spectra covering 10-6500 Angstrom.
    directory = "https://dc.g-vo.org/getproduct/theossa/spec/spec_HHeCNONeMgSiS_gen/"
    names = Path(__file__).with_name("atmospheres.txt").read_text().splitlines()
    assert len(set(names)) == len(names) == 122

    def canonical(path):
        t = Table.read(path, format="votable")
        wave, flux = np.array([t["spectral"], t["flux"]], dtype="<f8")
        expected = np.r_[np.arange(5000, 30001) / 500, np.arange(121, 13001) / 2]
        assert np.allclose(wave, expected, rtol=0, atol=1e-6) and np.all(flux > 0), path
        return wave.tobytes() + flux.tobytes()

    for name in names:
        t = Table.read(get(directory + name, canonical=canonical), format="votable")
        wave = np.array(t["spectral"], float)
        flux = np.array(t["flux"], float)
        # Per-wavelength energy flux to photons, integrated by wavelength, not by energy.
        photons = flux * wave * np.gradient(wave) / hc
        counts = np.histogram(hc / wave, edges, weights=photons)[0]
        yield "TMAP-" + name.split("ABUND_")[1][:3], int(name[:7]) / 1000, counts


def plasma():
    folder = "atomdb_v3.1.3"
    pack = get("https://hea-www.cfa.harvard.edu/AtomDB/releases/" + folder + ".tar.bz2")
    files = [f"{folder}/apec_v3.1.3_{kind}.fits" for kind in ["line", "coco"]]
    if not all((raw / p).exists() for p in files):
        with tarfile.open(pack) as tar:
            for p in files:
                tar.extract(p, raw, filter="data")
    with fits.open(raw / files[0]) as lines, fits.open(raw / files[1]) as cont:
        assert np.array_equal(lines[1].data["kT"], cont[1].data["kT"])
        for i, kt in enumerate(lines[1].data["kT"], 2):
            if not 0.012 <= kt <= 1.05:
                continue
            spec = np.zeros((31, len(energy)))
            for row in cont[i].data:
                for k, col in [("Cont", "Continuum"), ("Pseudo", "Pseudo")]:
                    n = row["N_" + k]
                    if n > 1:
                        spec[row["Z"]] += np.interp(
                            energy, row["E_" + k][:n], row[col][:n], left=0, right=0
                        ) * np.diff(edges)
            line = lines[i].data
            e = hc / line["Lambda"].astype(float)
            valid = (e >= edges[0]) & (e < edges[-1])
            np.add.at(
                spec,
                (
                    line["Element"][valid],
                    np.searchsorted(edges, e[valid], side="right") - 1,
                ),
                line["Epsilon"][valid],
            )
            for z in [1.0, 0.3, 0.1, 0.01]:
                yield (
                    f"APEC-{z:g}",
                    float(kt) * 1000,
                    spec[:3].sum(0) + z * spec[3:].sum(0),
                )


def likelihood(shape, on, off, alpha):
    # Profile the Poisson background in every bin, then solve the common amplitude score.
    p = shape / shape.sum(-1, keepdims=True)
    q = 1 + 1 / alpha

    def profile(s):
        b = on + off - q * s
        return (b + np.sqrt(b * b + 4 * q * s * off)) / (2 * q)

    lo = np.zeros_like(p[..., :1])
    hi = np.full_like(lo, on.sum())
    for _ in range(21):
        amp = (lo + hi) / 2
        s = amp * p
        score = (p * on / np.maximum(s + profile(s), 1e-90)).sum(-1, keepdims=True)
        lo, hi = np.where(score > 1, amp, lo), np.where(score > 1, hi, amp)
    bg = profile(s)
    return deviance(on, s + bg) + deviance(off, bg / alpha), s, bg


def deviance(observed, mean):
    return 2 * (
        mean - observed + xlogy(observed, observed / np.maximum(mean, 1e-90))
    ).sum(axis=-1)


def fit(models, version, sigma, checks):
    tables, kernels = zip(
        *(response(cam, version) for cam in ["PNS003", "M1S001", "M2S002"])
    )
    data = pd.concat(tables, ignore_index=True)
    kernel = np.hstack(kernels)
    # One row per temperature, column, model family. Columns in units of 1e21 cm^-2.
    columns = np.r_[np.arange(0, 4, 0.05), np.arange(4, 10.01, 0.1)]
    spectra = np.array([s / s.sum() for _, _, s in models])
    assert np.isfinite(spectra).all() and spectra.min() >= -1e-9
    pred = np.vstack([(spectra * np.exp(-sigma * nh / 10)) @ kernel for nh in columns])
    meta = pd.DataFrame(
        [(m, t, c) for c in columns for m, t, _ in models],
        columns=["family", "T_kK_or_kT_eV", "NH_1e21"],
    )
    on, off, a = (data[k].to_numpy(float) for k in ["on", "off", "alpha"])
    out = []
    for scope, mask, low in checks:
        selected = (data.camera.str.match(mask) & (data.first_pi >= low)).to_numpy()
        w, s, bg = likelihood(
            pred[:, selected], on[selected], off[selected], a[selected]
        )
        meta["W"] = w
        # A diagnostic only. Undo the fitted absorption assuming 3.2 Mpc and isotropic emission.
        # Integrate over the modeled soft band, not the unobserved bolometric peak.
        distance_cm = 3.2e6 * 3.085678e18
        erg = spectra @ (energy * (energy < 1.0) * 1.602177e-9)
        norm = s.sum(axis=1) / pred[:, selected].sum(axis=1)
        meta["L"] = norm * np.tile(erg, len(columns)) * 4 * np.pi * distance_cm**2
        for i in meta.groupby("family").W.idxmin():
            out.append([version, scope, *meta.loc[i], selected.sum(), s[i].sum()])
            if scope == "joint" and version == 21:
                data[meta.at[i, "family"]] = s[i]
        if scope == "joint" and version == 21:
            # Keep a separate foreground sensitivity test, not a Galactic NH measurement.
            for label, keep in [
                ("joint_NH>=0.4", meta.NH_1e21 >= 0.4),
                ("joint_NH=1", meta.NH_1e21 == 1.0),
                ("joint_NH>=0.4_L<=1e39", (meta.NH_1e21 >= 0.4) & (meta.L <= 1e39)),
            ]:
                for i in meta[keep].groupby("family").W.idxmin():
                    out.append(
                        [version, label, *meta.loc[i], selected.sum(), s[i].sum()]
                    )
            data.to_csv("channels.csv", index=False, float_format="%.8g")
            # Self-check: can noiseless synthetic counts at matched normalization separate the families?
            for family in ["TMAP-003", "APEC-1"]:
                idx = meta[meta.family == family].W.idxmin()
                sim, _, _ = likelihood(pred, s[idx] + off * a, off, a)
                assert sim.argmin() == idx and sim[idx] < 1e-6
            print(
                "Good channels, on/off counts:",
                data.groupby("camera")[["on", "off"]].sum(),
            )
    return out


if __name__ == "__main__":
    url = "https://raw.githubusercontent.com/renecotyfanboy/jaxspec-database/bfb45091313f7589b12b211d231b35d4c91ccbc0/"
    cross = fits.getdata(get(url + "xsect_tbabs_wilm.fits"))
    sigma = np.interp(energy, cross["ENERGY"], cross["SIGMA"])
    blackbodies = [
        ("Planck", t, energy**2 / np.expm1(1000 * energy / t)) for t in range(20, 131)
    ]
    models = list(atmospheres()) + list(plasma()) + blackbodies
    basic = [("joint", ".", 60)]
    rows = fit(
        models,
        21,
        sigma,
        basic + [("pn", "PN", 60), ("MOS", "M", 60), ("PI>=80", ".", 80)],
    )
    for version in [0, 22]:
        rows.extend(fit(models, version, sigma, basic))
    out = pd.DataFrame(
        rows,
        columns=[
            "pn_version",
            "scope",
            "family",
            "T_kK_or_kT_eV",
            "NH_1e21",
            "W",
            "model_L_0.1_1_erg_s",
            "bins",
            "source_counts",
        ],
    )
    out.to_csv("models.csv", index=False, float_format="%.8g")
    print(out[out.pn_version == 21].head(14).round(3).to_string(index=False))
    save_manifest("spectra")
