"""Skydex images for the 2012 Kepler outburst: cutout.webp and figure.webp.

cutout.webp: Pan-STARRS1 gri, 60 arcsec, north up, east left, centred on the outburst, no marks.
figure.webp: top, the Kepler Quarter 12 pixels the day before the outburst and at peak, their difference and
Pan-STARRS1 gri resampled onto the same pixels (detector frame, ticks on the outburst); middle, the Q12 light curve
of the outburst position; bottom, the periodogram of days 1 to 12 after peak with three control windows, and those
days folded at the strongest period.

Usage: python3 figure.py Q12_DIR CACHE_DIR OUT_DIR    (Q12_DIR holds kepler_q12.py's q12_lightcurve.csv)
Needs: numpy, scipy, astropy, matplotlib, pillow. Downloads the Q12 target pixel file and Pan-STARRS1 cutouts.
"""
import hashlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.timeseries import LombScargle
from astropy.wcs import WCS
from PIL import Image, ImageDraw
from scipy.ndimage import map_coordinates, median_filter

import sky

TPF = "https://archive.stsci.edu/missions/kepler/target_pixel_files/0035/003529597/kplr003529597-2012088054726_lpd-targ.fits.gz"
SHA256 = "c76e5439ff71a6c73147658ed7d584b4bd194c9f0605cfdab94939debb6b7aab"
RA, DEC = 286.6322727523794, 38.675473574591045
PEAK = 1142.2875762376545
K = 29
INK, GRID, AXIS = "#e8e8e8", "#262626", "#5a5a5a"


def stamp(cache):
    p = sky.get(TPF, Path(cache) / TPF.rsplit("/", 1)[1])
    assert hashlib.sha256(p.read_bytes()).hexdigest() == SHA256
    with fits.open(p) as h:
        a = h[1].data
        t = np.asarray(a["TIME"], float)
        q = np.asarray(a["QUALITY"])
        cube = np.asarray(a["FLUX"], float)
        wcs = WCS(h[2].header)
    good = np.isfinite(t) & (q == 0)
    pre = good & (t > PEAK - 2.0) & (t < PEAK - 1.0)
    peak = good & (abs(t - PEAK) < 0.3)
    day = lambda m: Time(np.median(t[m]) + 2454833.0, format="jd").datetime.strftime("%-d %b %Y")
    return np.nanmedian(cube[pre], 0), np.nanmedian(cube[peak], 0), wcs, day(pre), day(peak)


def big(a):
    return np.kron(np.flipud(a), np.ones((K, K)))


def magma(y):
    return sky.to_image(matplotlib.colormaps["magma"](np.clip(y, 0, 1))[..., :3])


def ps1_frame(wcs, shape, cache):
    ny, nx = shape
    cra, cdec = (float(v) for v in wcs.all_pix2world((nx - 1) / 2, (ny - 1) / 2, 0))
    bands = sky.round_core(sky.ps1_bands(cra, cdec, 360, cache))
    jj, ii = np.meshgrid(np.arange(nx * K), np.arange(ny * K))
    ra, dec = wcs.all_pix2world((-0.5 + (jj + 0.5) / K).ravel(), (ny - 0.5 - (ii + 0.5) / K).ravel(), 0)
    planes = []
    for b in "irg":
        d, w, _ = bands[b]
        x, y = w.all_world2pix(ra, dec, 0)
        planes.append(map_coordinates(d, [y, x], order=1, mode="nearest").reshape(jj.shape))
    return sky.to_image(sky.colour(planes, 400 * bands["r"][2]))


def style():
    mono = next((f for f in ("Menlo", "DejaVu Sans Mono")
                 if any(f in x.name for x in matplotlib.font_manager.fontManager.ttflist)), "monospace")
    plt.rcParams.update({"font.family": mono, "font.size": 14, "axes.edgecolor": AXIS, "axes.labelcolor": INK,
                         "xtick.color": "#9c9c9c", "ytick.color": "#9c9c9c", "axes.linewidth": 1})


def render(fig):
    fig.canvas.draw()
    img = Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy())
    plt.close(fig)
    return img


def axes(fig, box):
    ax = fig.add_axes(box, facecolor="black")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    return ax


def residual(t, y, lo, hi):
    w = (t > lo) & (t < hi)
    return t[w], (y - median_filter(y, size=49, mode="nearest"))[w]


def light_curve(t, y, width, height):
    fig = plt.figure(figsize=(width / 100, height / 100), dpi=100, facecolor="black")
    ax = axes(fig, [0.085, 0.19, 0.89, 0.75])
    ax.axhline(0, color="#3a3a3a", lw=1, ls=(0, (1, 3)))
    ax.plot(t - PEAK, y / 1e3, ".", ms=2.6, color="#d8d8d8", mew=0)
    ax.set(xlim=(-43.5, 40.5), ylim=(-0.6, 9.2))
    ax.set_xlabel("days from peak (2012 Feb 17.79 UT)")
    ax.set_ylabel("excess (10³ e⁻ s⁻¹)")
    ax.grid(axis="y", color=GRID, lw=1)
    ax.text(1.2, 8.35, "Kp ≈ 15.6", color=INK, fontsize=14)
    return render(fig)


def periodogram(t, y, tyc, freq, width, height):
    windows = [("days 1 to 12", y, 1, 12, "#f0f0f0", "-", 2.0),
               ("days −13 to −2", y, -13, -2, "#9c9c9c", (0, (6, 3)), 1.5),
               ("days 30 to 40", y, 30, 39.9, "#9c9c9c", (0, (1.2, 2.4)), 1.7),
               ("TYC 3120-527-1, days 1 to 12", tyc, 1, 12, "#6c6c6c", (0, (7, 3, 1.5, 3)), 1.5)]
    fig = plt.figure(figsize=(width / 100, height / 100), dpi=100, facecolor="black")
    ax = axes(fig, [0.15, 0.17, 0.8, 0.75])
    for label, series, lo, hi, grey, ls, lw in windows:
        tt, r = residual(t, series, PEAK + lo, PEAK + hi)
        ax.plot(freq, LombScargle(tt, r).power(freq), color=grey, ls=ls, lw=lw, label=label)
    best = freq[np.argmax(LombScargle(*residual(t, y, PEAK + 1, PEAK + 12)).power(freq))]
    ax.set(xlim=(5, 24.4), ylim=(0, 0.26))
    ax.set_xlabel("frequency (d⁻¹)")
    ax.set_ylabel("Lomb–Scargle power")
    ax.grid(axis="y", color=GRID, lw=1)
    ax.text(best - 0.4, 0.158, f"{1440 / best:.1f} min", color=INK, fontsize=14, va="bottom", ha="right")
    leg = ax.legend(loc="upper left", frameon=False, fontsize=11.5, handlelength=2.6, borderaxespad=0.2)
    for text in leg.get_texts():
        text.set_color(INK)
    return render(fig), best


def fold(t, y, best, width, height):
    tt, r = residual(t, y, PEAK + 1, PEAK + 12)
    phase = ((tt - (PEAK + 1)) * best) % 1
    edges = np.linspace(0, 1, 21)
    idx = np.digitize(phase, edges) - 1
    centre = (edges[:-1] + edges[1:]) / 2
    mean = np.array([r[idx == k].mean() for k in range(20)])
    err = np.array([r[idx == k].std(ddof=1) / np.sqrt((idx == k).sum()) for k in range(20)])
    fig = plt.figure(figsize=(width / 100, height / 100), dpi=100, facecolor="black")
    ax = axes(fig, [0.17, 0.17, 0.78, 0.75])
    ax.axhline(0, color="#3a3a3a", lw=1, ls=(0, (1, 3)))
    for shift in (0, 1):
        ax.plot(phase + shift, r, ".", ms=3, color="#6c6c6c", mew=0)
        ax.errorbar(centre + shift, mean, yerr=err, fmt="o", ms=6, mfc="#f0f0f0", mec="#f0f0f0", ecolor="#f0f0f0",
                    elinewidth=1.3, capsize=0)
    lim = 1.15 * np.percentile(abs(r), 98)
    ax.set(xlim=(0, 2), ylim=(-lim, lim))
    ax.set_xlabel(f"phase at {1440 / best:.2f} min")
    ax.set_ylabel("residual (e⁻ s⁻¹)")
    ax.grid(axis="y", color=GRID, lw=1)
    return render(fig)


def main():
    q12, cache, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    cache.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    sky.ps1_cutout(RA, DEC, out / "cutout.webp", cache)
    t, y, _, tyc = np.loadtxt(q12 / "q12_lightcurve.csv", delimiter=",", skiprows=1, unpack=True)
    before, peak, wcs, d0, d1 = stamp(cache)
    ny, nx = before.shape
    ex, ey = (float(v) for v in wcs.all_world2pix(RA, DEC, 0))
    floor, top = np.nanmin(before), np.nanmax(peak)
    raw = lambda a: magma(sky.norm(big(np.nan_to_num(a, nan=floor) - floor), 0, top, 300))
    diff = peak - before
    panels = [raw(before), raw(peak), magma(sky.norm(big(np.nan_to_num(diff)), 0, np.nanmax(diff), 3)),
              ps1_frame(wcs, before.shape, cache)]
    for p in panels:
        sky.reticle(p, (ex + 0.5) * K, (ny - 0.5 - ey) * K, 0.5 * K, 0.5 * K, width=3)
    labels = [d0, f"{d1}, peak", "peak minus day before", "Pan-STARRS1 gri"]

    W, w, h, gap = 1080, nx * K, ny * K, 24
    left, y0 = (W - 4 * w - 3 * gap) // 2, 18
    canvas = Image.new("RGB", (W, W), (0, 0, 0))
    d = ImageDraw.Draw(canvas)
    f, g = sky.font(17), sky.font(16)
    for k, (p, s) in enumerate(zip(panels, labels)):
        x = left + k * (w + gap)
        canvas.paste(p, (x, y0))
        d.rectangle([x - 1, y0 - 1, x + w, y0 + h], outline=(70, 70, 70), width=1)
        d.text((x + (w - d.textlength(s, font=f)) / 2, y0 + h + 8), s, font=f, fill=sky.INK)
    note = f"Kepler Q12 pixels of KIC 3529597, detector frame, 3.98″ pixels, {nx * 3.98:.0f}″ × {ny * 3.98:.0f}″"
    d.text(((W - d.textlength(note, font=g)) / 2, y0 + h + 34), note, font=g, fill=sky.DIM)

    style()
    canvas.paste(light_curve(t, y, 1060, 330), (10, y0 + h + 66))
    freq = np.linspace(5, 24.4, 40000)
    pg, best = periodogram(t, y, tyc, freq, 530, 400)
    top = y0 + h + 66 + 330 + 8
    canvas.paste(pg, (10, top))
    canvas.paste(fold(t, y, best, 530, 400), (540, top))
    print("outburst pixel", round(ex, 2), round(ey, 2), "dates", d0, d1, "best period min", round(1440 / best, 3))
    sky.save(canvas, out / "figure.webp")


if __name__ == "__main__":
    main()
