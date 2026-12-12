"""Fraction of searched pixels with telluric transmission 0.5 <= ATM < 0.9, by band.

usage: atmfrac.py DATADIR/<target> OUT_JSON

A single-exposure peak on such a pixel is labelled telluric-prone by the post-hoc D7 and taken no further, so this
is the fraction of the search where a real single-exposure line would have been set aside. Reads the target's cube
(f, e, atm, qual .npy written by cube.py; run.sh calls this before CLEAN deletes it) one epoch at a time, or the
per-epoch files from download.py if no cube exists. Searched = not masked by the PREREG section 2 + D1 mask
(core.Target._mask). Fractions are over all searched pixel-epochs in each band.
"""
import sys, json, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from core import Target  # noqa

BANDS = dict(Y=(9600, 11500), J=(11500, 14000), H=(14000, 19400))


def epochs(d):
    if (d / "atm.npy").exists():
        c = {k: np.load(d / f"{k}.npy", mmap_mode="r") for k in ("f", "e", "atm", "qual")}
        for i in range(c["atm"].shape[0]):
            yield {k: np.asarray(v[i]) for k, v in c.items()}
    else:
        for line in open(d / "meta.jsonl"):
            p = d / (json.loads(line)["dp_id"] + ".npz")
            if p.exists():
                z = np.load(p)
                yield {k: z[k] for k in ("f", "e", "atm", "qual")}


def main():
    d = pathlib.Path(sys.argv[1])
    wave = np.load(d / "wave.npy")
    bm = {b: (wave >= l0) & (wave < l1) for b, (l0, l1) in BANDS.items()}
    n = dict.fromkeys(BANDS, 0); lo = dict.fromkeys(BANDS, 0); ne = 0
    for z in epochs(d):
        atm = z["atm"].astype(float)
        ok = ~Target._mask(z["f"].astype(float), z["e"].astype(float), z["qual"], atm, wave)
        low = ok & (atm < 0.9)
        for b, m in bm.items():
            n[b] += int((ok & m).sum()); lo[b] += int((low & m).sum())
        ne += 1
    res = dict(epochs=ne, **{f"atm_lt_0.9_frac_{b}": round(lo[b] / n[b], 3) if n[b] else None for b in BANDS})
    print(d.name, json.dumps(res))
    json.dump(res, open(sys.argv[2], "w"), indent=1)


if __name__ == "__main__":
    main()
