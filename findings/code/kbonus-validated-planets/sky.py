"""Pan-STARRS1 gri cutouts and shared drawing for the Skydex images: black background, north up, east left.

ps1_cutout(ra, dec, path, cache) writes a 512 x 512 WebP centred on (ra, dec). Masked saturated cores are drawn round
and faded to white; other masked pixels are set to the sky level. The other helpers draw reticles, labels and square figures.
"""
import io
import urllib.request
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import binary_dilation, gaussian_filter, label, map_coordinates

PS1 = "https://ps1images.stsci.edu/cgi-bin/"
FONTS = ("/System/Library/Fonts/Menlo.ttc", "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf")
FONT = next((f for f in FONTS if Path(f).exists()), None)
INK = (232, 232, 232)
DIM = (150, 150, 150)


def get(url, path):
    path = Path(path)
    if not path.exists():
        req = urllib.request.Request(url, headers={"User-Agent": "skydex-figure/1.0"})
        path.write_bytes(urllib.request.urlopen(req, timeout=300).read())
    return path


def ps1_bands(ra, dec, size_px, cache):
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    tag = f"{ra:.5f}_{dec:+.5f}_{size_px}"
    names = get(f"{PS1}ps1filenames.py?ra={ra:.6f}&dec={dec:.6f}&filters=gri", cache / f"ps1-{tag}.txt")
    out = {}
    for r in [r.split() for r in names.read_text().splitlines()[1:]]:
        band, name = r[4], r[7]
        p = get(f"{PS1}fitscut.cgi?red={name}&format=fits&size={size_px}&ra={ra:.6f}&dec={dec:.6f}",
                cache / f"ps1-{tag}-{band}.fits")
        with fits.open(p) as h:
            d = h[0].data.astype(float)
            hd = h[0].header
            if "BSOFTEN" in hd and "BOFFSET" in hd:
                d = hd["BOFFSET"] + hd["BSOFTEN"] * 2 * np.sinh(d * np.log(10) / 2.5)
            out[band] = (d, WCS(hd))
    return out


def round_core(bands, core_sigma=30.0):
    sat = np.zeros(next(iter(bands.values()))[0].shape, bool)
    for d, _ in bands.values():
        sat |= ~np.isfinite(d)
    lab, n = label(binary_dilation(sat, iterations=2))
    yy, xx = np.indices(sat.shape)
    disk = np.zeros_like(sat)
    rd, _ = bands["r"]
    rmed = np.nanmedian(rd)
    rsig = 1.4826 * np.nanmedian(abs(rd - rmed))
    for k in range(1, n + 1):
        m = lab == k
        ring = binary_dilation(m, iterations=3) & ~m & np.isfinite(rd)
        if not ring.any() or np.median(rd[ring]) - rmed < core_sigma * rsig:
            continue
        cy, cx = yy[m].mean(), xx[m].mean()
        r = 1.15 * np.sqrt(m.sum() / np.pi)
        disk |= (yy - cy) ** 2 + (xx - cx) ** 2 <= r * r
    out = {}
    for b, (d, w) in bands.items():
        med = np.nanmedian(d)
        sig = 1.4826 * np.nanmedian(abs(d - med))
        f = np.where(np.isfinite(d), d, med)
        if disk.any():
            f = np.where(disk, np.nanmax(np.where(binary_dilation(disk, iterations=3), d, np.nan)), f)
            f = np.where(binary_dilation(disk, iterations=4), gaussian_filter(f, 1.5), f)
        out[b] = (f - med, w, sig)
    return out


def norm(x, lo, hi, soft):
    y = np.clip((x - lo) / (hi - lo), 0, 1)
    return np.arcsinh(soft * y) / np.arcsinh(soft)


def colour(planes, top, soft=60):
    col = np.stack([norm(c, 0, top, soft) for c in planes], -1)
    lum = col.max(-1, keepdims=True)
    fade = np.clip((lum - 0.55) / 0.35, 0, 1)
    return col * (1 - fade) + lum * fade


def north_up(bands, ra, dec, fov_arcsec, n):
    s = fov_arcsec / 3600 / n
    c = (n - 1) / 2
    jj, ii = np.meshgrid(np.arange(n), np.arange(n))
    d = dec + (c - ii) * s
    a = ra - (jj - c) * s / np.cos(np.radians(dec))
    planes = []
    for b in "irg":
        img, w, _ = bands[b]
        x, y = w.all_world2pix(a.ravel(), d.ravel(), 0)
        planes.append(map_coordinates(img, [y, x], order=3, mode="nearest").reshape(n, n))
    return planes


def reticle(im, cx, cy, gap, arm, width=3, fill=(235, 235, 235)):
    d = ImageDraw.Draw(im)
    for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        d.line([(cx + dx * gap, cy + dy * gap), (cx + dx * (gap + arm), cy + dy * (gap + arm))], fill=fill, width=width)
    return im


def to_image(a):
    return Image.fromarray((np.clip(a, 0, 1) * 255).round().astype(np.uint8))


def ps1_cutout(ra, dec, path, cache, fov=60.0, n=512, k=400):
    bands = round_core(ps1_bands(ra, dec, int(round(fov * 1.5 / 0.25)), cache))
    return save(to_image(colour(north_up(bands, ra, dec, fov, n), k * bands["r"][2])), path)


def font(size):
    return ImageFont.truetype(FONT, size) if FONT else ImageFont.load_default(size)


def save(img, path, limit=150 * 1024):
    for q in (90, 86, 82, 78, 74, 70, 65, 60, 55, 50):
        buf = io.BytesIO()
        img.save(buf, "WEBP", quality=q, method=6)
        if buf.tell() <= limit:
            Path(path).write_bytes(buf.getvalue())
            print(Path(path).name, img.size, q, buf.tell())
            return img
    raise SystemExit(f"{path}: over {limit} bytes")
