"""Check if Chandra's dither ever moved the target clear of detector defects."""

from types import SimpleNamespace
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from independent import center, get

hashes = {
    27363: "0ae7b83a7c21294e46c028135ded06c50b8dfad874a589f0985db40b6aca4a19",
    27422: "dee74ea3867deadb24a860ad6ad510b97c77f247cfe6c72c3f0bc2ddb739ad70",
    27423: "98ce39f827a9f19cc018141953be812d24a9e792defa2063da91759a0a8c1d8e",
    27421: "479782dc281b716dd1b3f39c21ffccfb672601e3921528f5f37ea7cccc602a45",
}


def audit(v):
    with fits.open(get(v)) as f:
        h, d = f[1].header, f[1].data
        ref = WCS(h, keysel=["pixel"], colsel=[11, 12]).all_world2pix([center], 1)[0]
        pos = np.c_[d["x"], d["y"]] - ref - np.array([v.dx, v.dy]) / 0.492
        assert set(d["ccd_id"][np.linalg.norm(pos, axis=1) < 80]) == {1}
        mask = d["ccd_id"] == 1
        t = d["time"][mask]
        energy = d["energy"][mask]
        sky = pos[mask]
        r = np.linalg.norm(sky, axis=1) * 0.492
        inside = (r <= 3) & (energy >= 300) & (energy < 7000)
        # Fit a sky-to-chip rotation from pairs recorded in the same frame, so the
        # frame's pointing offset cancels. Use events away from the source only.
        chip = np.c_[d["chipx"], d["chipy"]][mask].astype(float)
        distant = r > 15
        pairs = np.diff(t[distant]) == 0
        mat = np.linalg.lstsq(
            np.diff(sky[distant], axis=0)[pairs],
            np.diff(chip[distant], axis=0)[pairs],
            rcond=None,
        )[0]
        track = chip[distant] - sky[distant] @ mat
        errors = np.linalg.norm(np.diff(track, axis=0)[pairs], axis=1)
        assert np.quantile(errors, 0.99) < 1.2
        # One estimate per sampled detector frame. Frames with no distant events
        # never count as clear. This is a coverage diagnostic, not an exposure map.
        times, first = np.unique(t[distant], return_index=True)
        track = track[first]
        name = h["BPIXFILE"] + ".gz"
        path = get(
            SimpleNamespace(
                file=name,
                url=v.url.rsplit("/", 1)[0] + "/" + name,
                camera=v.camera,
                sha256=hashes[v.obsid],
            )
        )
        with fits.open(path) as bp:
            ext = next(item for item in bp[1:] if item.header["CCD_ID"] == 1)
            assert ext.verify_checksum() == 1 and ext.verify_datasum() == 1
            bad = ext.data
            assert set(bad["SHAPE"]) == {"point", "rectangle"}
            bounds = np.stack([bad["CHIPX"], bad["CHIPY"]], axis=1)
            one = bad["SHAPE"] == "point"
            bounds[one, :, 1] = bounds[one, :, 0]
            # Count every defect for the entire observation, even intermittent ones.
            clear = np.min(np.minimum(track, 1025 - track), axis=1) > 9
            for box in bounds:
                clear &= ((track < box[:, 0] - 9) | (track > box[:, 1] + 9)).any(axis=1)
        in_clear = np.isin(t, times[clear])
        return dict(
            obsid=v.obsid,
            sampled_frames=len(times),
            clear_frames=clear.sum(),
            approx_clear_s=clear.sum() * h["EXPTIME"],
            pair_error_p99=np.quantile(errors, 0.99),
            on=inside.sum(),
            on_clear=(inside & in_clear).sum(),
            off_clear=(
                (r > 6) & (r <= 12) & (energy >= 300) & (energy < 7000) & in_clear
            ).sum(),
            below1=(energy[inside] < 1000).sum(),
            above2=(energy[inside] >= 2000).sum(),
            median_eV=np.median(energy[inside]) if inside.any() else None,
        )


if __name__ == "__main__":
    data = pd.read_csv("inputs.csv").query('camera=="ACIS-I"')
    rows = pd.DataFrame(audit(v) for v in data.itertuples())
    print(rows.round(3).to_string(index=False))
    rows.to_csv("detector.csv", index=False)
