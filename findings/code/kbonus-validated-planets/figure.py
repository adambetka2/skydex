"""Skydex images for the ten KBonus planet candidates: a mosaic of the six hosts and the ten folded transits.

folds.webp: 1080 x 1080, one panel per candidate in catalog.csv order (six with individual mean FPP below 1.5%, then four in multi-candidate systems). Grey dots
are single cadences, white dots the 60 bins of folds.json with their errors. Each panel spans 1.45 depths below and
0.55 above the out-of-transit level. hosts.webp: 512 x 512, the six hosts in catalog.csv order, three per row, each a
Pan-STARRS1 gri cutout 60″ across, north up, east left, with ticks 12″ to 17″ from the host and its KIC number.

Usage: python3 figure.py CACHE_DIR OUT_DIR
Needs: numpy, scipy, astropy, pillow. Reads catalog.csv and folds.json; fetches the KBonus files and PS1 stacks.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fold
import sky

SIDE, MARGIN, GAP_X, GAP_Y, COLS = 1080, 44, 44, 18, 2


def raw_points(rows, data):
    out = {}
    for kic, planets in fold.by_host(rows).items():
        time, _, flux, err, _, _ = fold.host_series(kic, planets, data)
        for r in planets:
            p, t0, d = float(r["period_d"]), float(r["epoch_bkjd"]), float(r["duration_d"])
            ph = fold.phase(time, p, t0)
            use = fold.clear_of_others(time, planets, r)
            oot = use & (np.abs(ph) > d) & (np.abs(ph) < 3 * d)
            w = 1 / err[oot] ** 2
            f_out = np.sum(flux[oot] * w) / np.sum(w)
            sel = use & (np.abs(ph) < 3 * d)
            out[r["candidate"]] = (ph[sel] * 24, (flux[sel] / f_out - 1) * 1e6)
    return out


def panel(draw, box, r, f, raw):
    x0, y0, x1, y1 = box
    top = y0 + 34
    hx = np.array(f["fold_hours"])
    span = 0.5 * float(f["bin_hours"]) + np.abs(hx).max()
    depth = f["depth_ppm"]
    lo, hi = -1.45 * depth, 0.55 * depth
    X = lambda h: x0 + (h + span) / (2 * span) * (x1 - x0)
    Y = lambda v: top + (hi - v) / (hi - lo) * (y1 - top)
    rx, ry = raw
    keep = (ry > lo) & (ry < hi)
    for a, b in zip(X(rx[keep]), Y(ry[keep])):
        draw.point((a, b), fill=(62, 62, 62))
    for h, v, e in zip(hx, f["fold_ppm"], f["fold_err_ppm"]):
        a = X(h)
        draw.line([(a, Y(min(v + e, hi))), (a, Y(max(v - e, lo)))], fill=(120, 120, 120), width=1)
    for h, v in zip(hx, f["fold_ppm"]):
        a, b = X(h), Y(min(max(v, lo), hi))
        draw.ellipse([a - 3, b - 3, a + 3, b + 3], fill=(240, 240, 240))
    name, per = r["candidate"], f"{float(r['period_d']):.2f} d"
    f_name, f_dim = sky.font(19), sky.font(16)
    draw.text((x0, y0 + 4), name, font=f_name, fill=sky.INK)
    draw.text((x0 + draw.textlength(name, font=f_name) + 14, y0 + 7), per, font=f_dim, fill=sky.DIM)
    dep = f"{depth:.0f} ppm"
    draw.text((x1 - draw.textlength(dep, font=f_dim), y0 + 7), dep, font=f_dim, fill=sky.DIM)


def main():
    cache, out = Path(sys.argv[1]), Path(sys.argv[2])
    cache.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(HERE / "catalog.csv")))
    folds = {p["candidate"]: p for p in json.load(open(HERE / "folds.json"))["candidates"]}
    raw = raw_points(rows, cache)
    img = Image.new("RGB", (SIDE, SIDE), (0, 0, 0))
    draw = ImageDraw.Draw(img)
    nrow = -(-len(rows) // COLS)
    w = (SIDE - 2 * MARGIN - (COLS - 1) * GAP_X) / COLS
    h = (SIDE - 2 * MARGIN - (nrow - 1) * GAP_Y) / nrow
    for k, r in enumerate(rows):
        x0 = MARGIN + (k % COLS) * (w + GAP_X)
        y0 = MARGIN + (k // COLS) * (h + GAP_Y)
        panel(draw, (x0, y0, x0 + w, y0 + h), r, folds[r["candidate"]], raw[r["candidate"]])
    sky.save(img, out / "folds.webp")
    hosts = list({r["kic"]: r for r in rows}.values())
    n, gap = 512, 4
    t = (n - 2 * gap) // 3
    top = (n - 2 * t - gap) // 2
    mosaic = Image.new("RGB", (n, n), (0, 0, 0))
    d = ImageDraw.Draw(mosaic)
    f = sky.font(13)
    for k, r in enumerate(hosts):
        tile = sky.ps1_cutout(float(r["ra_deg"]), float(r["dec_deg"]), cache / f"kic{r['kic']}.webp", cache)
        tile = tile.convert("RGB").resize((t, t), Image.LANCZOS)
        sky.reticle(tile, (t - 1) / 2, (t - 1) / 2, 0.2 * t, 0.09 * t, width=2, fill=(200, 200, 200))
        x, y = (k % 3) * (t + gap), top + (k // 3) * (t + gap)
        mosaic.paste(tile, (x, y))
        d.rectangle([x, y, x + t - 1, y + t - 1], outline=(70, 70, 70), width=1)
        name = f"KIC {r['kic']}"
        d.text((x + (t - d.textlength(name, font=f)) / 2, y + t - 20), name, font=f, fill=sky.INK,
               stroke_width=2, stroke_fill=(0, 0, 0))
    sky.save(mosaic, out / "hosts.webp")


if __name__ == "__main__":
    main()
