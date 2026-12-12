"""Skydex images for the six KBonus habitable-zone signals.

figure.webp: 1080 x 1080, one panel per signal in catalog.csv order, labelled with its designation. Left: the folded
transit, every predicted epoch normalised by its own straight-line baseline (alias.py cadences); grey dots are single
cadences, white dots 20 bins spanning five durations with their errors. Right: the S/N of each single transit in time
order, white above zero and grey below, with the 0 and 3 sigma levels dotted. hosts.webp: 512 x 512, the six hosts in
catalog.csv order, three per row, Pan-STARRS1 gri cutouts 60 arcsec across, north up, east left.

Usage: python3 figure.py CACHE_DIR OUT_DIR
Needs: numpy, scipy, astropy, pillow. Reads catalog.csv and alias.json; fetches the KBonus files and PS1 stacks.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import alias
import sky

SIDE, MARGIN, GAP_X, GAP_Y, COLS = 1080, 40, 44, 30, 2
SPAN = 2.5
NBIN = 20


def stacked(r, cache):
    p, t0, dur = float(r["period_d"]), float(r["t0_bkjd"]), float(r["duration_d"])
    time, _, flux = alias.load(alias.fetch(r["gaia_dr3"], r["kic"], cache))
    xs, ys = [], []
    for _, tc in zip(*alias.epochs(time, p, t0)):
        if alias.epoch_depth(time, flux, tc, dur) is None:
            continue
        dt = time - tc
        win = np.abs(dt) < SPAN * dur
        oot = win & (np.abs(dt) > 0.75 * dur)
        a, b = np.polyfit(dt[oot], flux[oot], 1)
        xs.append(dt[win] * 24)
        ys.append((flux[win] / (a * dt[win] + b) - 1) * 1e6)
    x, y = np.concatenate(xs), np.concatenate(ys)
    edges = np.linspace(-SPAN * dur * 24, SPAN * dur * 24, NBIN + 1)
    idx = np.digitize(x, edges) - 1
    sd = 1.4826 * np.median(np.abs(y - np.median(y)))
    bx, by, be = [], [], []
    for k in range(NBIN):
        s = idx == k
        if s.sum() >= 5:
            bx.append(0.5 * (edges[k] + edges[k + 1]))
            by.append(np.mean(y[s]))
            be.append(sd / np.sqrt(s.sum()))
    return x, y, np.array(bx), np.array(by), np.array(be), SPAN * dur * 24


def dotted(draw, x0, x1, y, fill, step=6):
    for x in np.arange(x0, x1, step):
        draw.point((x, y), fill=fill)


def panel(draw, box, r, a, data):
    x0, y0, x1, y1 = box
    f_name, f_dim = sky.font(17), sky.font(15)
    name = r["designation"]
    draw.text((x0, y0), name, font=f_name, fill=sky.INK)
    sub = f'{float(r["period_d"]):.2f} d · {float(r["radius_earth"]):.2f} R⊕ · {float(r["insolation_earth"]):.2f} S⊕'
    draw.text((x0, y0 + 24), sub, font=f_dim, fill=sky.DIM)
    top = y0 + 74
    split = x0 + 0.68 * (x1 - x0)
    x, y, bx, by, be, half = data
    depth = a["at_p"]["depth_ppm"]
    noise = float(np.median(be))
    lo, hi = min(-2.0 * depth, -depth - 3 * noise), max(1.2 * depth, 3 * noise)
    X = lambda h: x0 + (h + half) / (2 * half) * (split - 14 - x0)
    Y = lambda v: top + (hi - v) / (hi - lo) * (y1 - top)
    keep = (y > lo) & (y < hi)
    for u, v in zip(X(x[keep]), Y(y[keep])):
        draw.point((u, v), fill=(70, 70, 70))
    dotted(draw, x0, split - 14, Y(0), (110, 110, 110))
    for h, v, e in zip(bx, by, be):
        u = X(h)
        a_, b_ = min(max(v + e, lo), hi), min(max(v - e, lo), hi)
        draw.line([(u, Y(a_)), (u, Y(b_))], fill=(140, 140, 140), width=1)
    for h, v in zip(bx, by):
        u, w = X(h), Y(min(max(v, lo), hi))
        draw.ellipse([u - 3, w - 3, u + 3, w + 3], fill=(240, 240, 240))
    dep = f"{depth:.0f} ± {a['at_p']['err_ppm']:.0f} ppm"
    draw.text((split - 14 - draw.textlength(dep, font=f_dim), y0 + 50), dep, font=f_dim, fill=sky.DIM)
    ev = a["events"]
    snr = np.array([e["depth_ppm"] / e["err_ppm"] for e in ev])
    s_lo, s_hi = -3.5, 7.0
    ex0, ex1 = split + 8, x1
    S = lambda v: top + (s_hi - v) / (s_hi - s_lo) * (y1 - top)
    for level in (0.0, 3.0):
        dotted(draw, ex0, ex1, S(level), (110, 110, 110) if level == 0 else (80, 80, 80))
    w = (ex1 - ex0) / len(snr)
    bar = max(1.0, min(8.0, 0.6 * w))
    for k, v in enumerate(snr):
        u = ex0 + (k + 0.5) * w
        v = min(max(v, s_lo), s_hi)
        draw.rectangle([u - bar / 2, min(S(0), S(v)), u + bar / 2, max(S(0), S(v))],
                       fill=(235, 235, 235) if v > 0 else (110, 110, 110))
    lab = f"{len(snr)} transits"
    draw.text((ex1 - draw.textlength(lab, font=f_dim), y0 + 50), lab, font=f_dim, fill=sky.DIM)


def main():
    cache, out = Path(sys.argv[1]), Path(sys.argv[2])
    cache.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(HERE / "catalog.csv")))
    al = {s["boi"]: s for s in json.load(open(HERE / "alias.json"))["signals"]}
    img = Image.new("RGB", (SIDE, SIDE), (0, 0, 0))
    draw = ImageDraw.Draw(img)
    nrow = -(-len(rows) // COLS)
    w = (SIDE - 2 * MARGIN - (COLS - 1) * GAP_X) / COLS
    h = (SIDE - 2 * MARGIN - (nrow - 1) * GAP_Y) / nrow
    for k, r in enumerate(rows):
        x0 = MARGIN + (k % COLS) * (w + GAP_X)
        y0 = MARGIN + (k // COLS) * (h + GAP_Y)
        panel(draw, (x0, y0, x0 + w, y0 + h), r, al[r["boi"]], stacked(r, cache))
    sky.save(img, out / "figure.webp")
    n, gap = 512, 4
    t = (n - 2 * gap) // 3
    top = (n - 2 * t - gap) // 2
    mosaic = Image.new("RGB", (n, n), (0, 0, 0))
    d = ImageDraw.Draw(mosaic)
    f = sky.font(12)
    for k, r in enumerate(rows):
        tile = sky.ps1_cutout(float(r["ra_deg"]), float(r["dec_deg"]), cache / f"gaia{r['gaia_dr3']}.webp", cache)
        tile = tile.convert("RGB").resize((t, t), Image.LANCZOS)
        sky.reticle(tile, (t - 1) / 2, (t - 1) / 2, 0.2 * t, 0.09 * t, width=2, fill=(200, 200, 200))
        x, y = (k % 3) * (t + gap), top + (k // 3) * (t + gap)
        mosaic.paste(tile, (x, y))
        d.rectangle([x, y, x + t - 1, y + t - 1], outline=(70, 70, 70), width=1)
        name = f"G {float(r['g_mag']):.1f} · {float(r['period_d']):.0f} d"
        d.text((x + (t - d.textlength(name, font=f)) / 2, y + t - 19), name, font=f, fill=sky.INK,
               stroke_width=2, stroke_fill=(0, 0, 0))
    sky.save(mosaic, out / "hosts.webp")


if __name__ == "__main__":
    main()
