#!/usr/bin/env python3
"""Digitise the measured markers (open circles) of Ward & Pini (2022), Fig. 2, adsorption column.

Source: A. Ward, R. Pini, Adsorption 28 (2022) 161-183, doi:10.1007/s10450-022-00361-z (CC BY 4.0),
Fig. 2, p. 167: "The open circles correspond to experimental measurements [5] and the solid lines
correspond to predictions by the fitted 1D DCB model". The figure is one embedded raster
(1421 x 1222 px, 300 ppi, JPEG) on page 7 of the PDF; rendering the page at a higher resolution adds
no detail. The script extracts it with poppler's pdfimages (or reads an image you extracted
yourself), finds the open circles of each colour (black 50 ccm, blue 100 ccm, red 200 ccm) in the
three left-hand panels and writes one CSV per panel and flow, in the units of core/data/ward_2022:

    python core/data/ward_2022/digitise_fig2.py --pdf /path/to/ward_2022.pdf --out core/data/ward_2022
    python core/data/ward_2022/digitise_fig2.py --image f-000.png --out DIR --overlay overlay.png

Keep the PDF and the extracted image outside the repository. Needs numpy and Pillow.

Method (core/data/ward_2022/README.md):
1. Holes. Every open circle encloses a small hole of background colour. The script labels the
   connected background regions of each panel and keeps the small, compact ones. A line that
   crosses a circle splits its hole in two; holes closer than MERGE px are merged.
2. Ring check and colour. Around each hole centre it counts, for each marker colour, the fraction
   of 32 directions with a pixel of that colour 3.5-6 px from the centre. An open circle of one
   colour covers nearly all directions; a gap between lines does not. The colour with the highest
   coverage is the marker's colour. A marker whose second colour covers almost as much (overlapping
   circles of two flows) is reported as ambiguous and not written.
3. The centre is the centroid of the merged hole, refined to the centre of the ring pixels of the
   chosen colour. The axis calibration (tick positions, below) was read from the same image.
"""
import argparse
import subprocess
import sys
import tempfile
from collections import deque
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

# ---- axis calibration: (pixel, value) pairs of the ticks, least-squares line ----------------
def lin(pairs):
    p = np.array(pairs, float)
    k, c = np.polyfit(p[:, 0], p[:, 1], 1)
    return lambda px: k * np.asarray(px, float) + c

TIME = lin([(129.5, 0), (308.5, 1000), (485.5, 2000), (663.0, 3000)])   # the same in the three panels
PANELS = {
    # value-axis ticks; search box (x0, y0, x1, y1) = axes box grown by the marker radius
    "y": dict(axis=lin([(309.0, 0.0), (176.5, 0.5), (44.0, 1.0)]), box=(122, 36, 671, 317)),
    "T": dict(axis=lin([(716.0, 290), (626.0, 300), (536.5, 310), (448.5, 320)]), box=(122, 441, 671, 724)),
    "f": dict(axis=lin([(1121.5, 0), (988.0, 100), (854.5, 200)]), box=(122, 847, 671, 1130)),
}
LEGEND = (396, 455, 655, 630)   # legend of the T panel (frame 401-650 x 460-625): excluded
FLOWS = {"black": 50, "blue": 100, "red": 200}
COLOUR = {
    "red": lambda a: (a[..., 0] > 90) & (a[..., 0] - a[..., 1] > 50) & (a[..., 0] - a[..., 2] > 25),
    "blue": lambda a: (a[..., 2] > 110) & (a[..., 2] - a[..., 0] > 50) & (a[..., 2] >= a[..., 1]),
    "black": lambda a: (a.max(axis=2) < 95) & (a.max(axis=2) - a.min(axis=2) < 35),
}
BACKGROUND = lambda a: a.min(axis=2) > 165
HOLE_AREA = (1, 40)     # px, a hole (or a part of one)
HOLE_SIZE = 8           # px, largest bounding-box side of a hole
MERGE = 4.5             # px, parts of one split hole
RING = (3.5, 4.0, 4.5, 5.0, 5.5, 6.0)   # px, sampled distances of the ring from the centre
N_DIR = 32
MIN_COVER = 0.75        # coverage of the marker's own colour
AMBIGUOUS = 0.80        # second colour covering >= AMBIGUOUS x the first: ambiguous, not written
MIN_SEP = 7.0           # px, two accepted markers of one colour closer than this: keep the better
FILES = {
    "y": ("outlet_CO2_mole_fraction[-]_Qin={q}[ccm].csv", "Time [s],y_CO2 [-]", 1.0),
    "T": ("temperature[K]_z=0.0715[m]_Qin={q}[ccm].csv", "Time [s],Temperature [K]", 1.0),
    "f": ("outlet_volumetric_flowrate_Qin={q}[ccm].csv", "Time [s],Outlet volumetric flowrate [m3/s]",
          1e-6 / 60.0),   # the figure is in ccm, the file in m3/s
}


def components(mask):
    """4-connected components of a boolean mask: list of (ys, xs) arrays."""
    h, w = mask.shape
    seen = np.zeros_like(mask)
    out = []
    for y0, x0 in zip(*np.nonzero(mask)):
        if seen[y0, x0]:
            continue
        q = deque([(y0, x0)]); seen[y0, x0] = True; ys, xs = [], []
        while q:
            y, x = q.popleft(); ys.append(y); xs.append(x)
            if len(ys) > 400:          # large background region: drain it, then drop it
                pass
            for yy, xx in ((y - 1, x), (y + 1, x), (y, x - 1), (y, x + 1)):
                if 0 <= yy < h and 0 <= xx < w and mask[yy, xx] and not seen[yy, xx]:
                    seen[yy, xx] = True; q.append((yy, xx))
        out.append((np.array(ys), np.array(xs)))
    return out


def coverage(mask, cx, cy):
    h, w = mask.shape
    hit = 0
    for th in np.linspace(0, 2 * np.pi, N_DIR, endpoint=False):
        c, s = np.cos(th), np.sin(th)
        for r in RING:
            x, y = int(round(cx + r * c)), int(round(cy + r * s))
            if 0 <= x < w and 0 <= y < h and mask[y, x]:
                hit += 1
                break
    return hit / N_DIR


def ring_centre(mask, cx, cy):
    """Centre of the ring pixels of one colour within 7 px of (cx, cy), by a least-squares circle."""
    ys, xs = np.nonzero(mask[max(int(cy) - 7, 0):int(cy) + 8, max(int(cx) - 7, 0):int(cx) + 8])
    xs = xs + max(int(cx) - 7, 0); ys = ys + max(int(cy) - 7, 0)
    d = np.hypot(xs - cx, ys - cy)
    sel = (d >= 2.5) & (d <= 7.0)
    if sel.sum() < 12:
        return cx, cy
    x, y = xs[sel].astype(float), ys[sel].astype(float)
    A = np.c_[2 * x, 2 * y, np.ones_like(x)]
    sol, *_ = np.linalg.lstsq(A, x * x + y * y, rcond=None)
    nx, ny = sol[0], sol[1]
    if np.hypot(nx - cx, ny - cy) > 2.0:   # a crossing line pulled the fit away: keep the hole centre
        return cx, cy
    return float(nx), float(ny)


def digitise(img):
    a = np.asarray(img.convert("RGB")).astype(int)
    accepted, rejected = [], []    # (panel, colour, x, y, cover, second)
    for pname, P in PANELS.items():
        x0, y0, x1, y1 = P["box"]
        sub = a[y0:y1, x0:x1]
        masks = {c: fn(sub) for c, fn in COLOUR.items()}
        bg = BACKGROUND(sub)
        if pname == "T":
            lx0, ly0, lx1, ly1 = LEGEND
            for m in list(masks.values()) + [bg]:
                m[ly0 - y0:ly1 - y0, lx0 - x0:lx1 - x0] = False
        holes = []
        for ys, xs in components(bg):
            if not (HOLE_AREA[0] <= len(ys) <= HOLE_AREA[1]):
                continue
            if xs.max() - xs.min() + 1 > HOLE_SIZE or ys.max() - ys.min() + 1 > HOLE_SIZE:
                continue
            holes.append([xs.mean(), ys.mean(), len(ys)])
        # merge the parts of split holes (area-weighted)
        merged = []
        for hx, hy, n in sorted(holes, key=lambda h: -h[2]):
            for m in merged:
                if np.hypot(m[0] - hx, m[1] - hy) < MERGE:
                    tot = m[2] + n
                    m[0] = (m[0] * m[2] + hx * n) / tot; m[1] = (m[1] * m[2] + hy * n) / tot; m[2] = tot
                    break
            else:
                merged.append([hx, hy, n])
        cands = []
        for hx, hy, _ in merged:
            cov = sorted(((coverage(masks[c], hx, hy), c) for c in COLOUR), reverse=True)
            (c1, k1), (c2, k2) = cov[0], cov[1]
            if c1 < MIN_COVER:
                continue
            cx, cy = ring_centre(masks[k1], hx, hy)
            rec = (pname, k1, cx + x0, cy + y0, c1, (k2, c2))
            (rejected if c2 >= AMBIGUOUS * c1 else cands).append(rec)
        # one marker per position and colour
        for rec in sorted(cands, key=lambda r: -r[4]):
            if any(o[0] == rec[0] and o[1] == rec[1] and np.hypot(o[2] - rec[2], o[3] - rec[3]) < MIN_SEP
                   for o in accepted):
                continue
            accepted.append(rec)
    return accepted, rejected


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--pdf", help="local copy of the paper's PDF (Fig. 2 is the image on page 7)")
    src.add_argument("--image", help="the extracted Fig. 2 image (pdfimages -f 7 -l 7 -png)")
    ap.add_argument("--out", required=True, help="output folder (gets Qin=50, Qin=100, Qin=200)")
    ap.add_argument("--overlay", help="optional PNG with the detected markers drawn on the figure")
    args = ap.parse_args()

    if args.pdf:
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run(["pdfimages", "-f", "7", "-l", "7", "-png", args.pdf, f"{tmp}/p7"], check=True)
            imgs = sorted(Path(tmp).glob("p7-*.png"))
            if len(imgs) != 1:
                sys.exit(f"expected one image on page 7, found {len(imgs)}")
            img = Image.open(imgs[0]); img.load()
    else:
        img = Image.open(args.image); img.load()
    if img.size != (1421, 1222):
        sys.exit(f"unexpected image size {img.size}; the calibration is for 1421 x 1222 px")

    accepted, rejected = digitise(img)
    out = Path(args.out)
    for pname, (pattern, header, scale) in FILES.items():
        for cname, q in FLOWS.items():
            pts = sorted((x, y) for p, c, x, y, *_ in accepted if p == pname and c == cname)
            t = TIME([x for x, _ in pts])
            v = PANELS[pname]["axis"]([y for _, y in pts]) * scale
            d = out / f"Qin={q}"
            d.mkdir(parents=True, exist_ok=True)
            with open(d / pattern.format(q=q), "w") as fh:
                fh.write(header + "\n")
                for ti, vi in zip(t, v):
                    fh.write(f"{max(float(ti), 0.0):.1f},{float(vi):.6g}\n")
            print(f"{pname} {q:>3} ccm: {len(pts)} markers")
    for p, c, x, y, c1, (k2, c2) in rejected:
        print(f"ambiguous, not written: panel {p}, {c} {c1:.2f} vs {k2} {c2:.2f}, "
              f"t = {float(TIME(x)):.0f} s, value = {float(PANELS[p]['axis'](y)):.4g}")

    if args.overlay:
        ov = img.convert("RGB").copy()
        dr = ImageDraw.Draw(ov)
        col = {"black": (0, 210, 0), "blue": (255, 140, 0), "red": (190, 0, 255)}
        for p, c, x, y, *_ in accepted:
            dr.line((x - 3, y, x + 3, y), fill=col[c]); dr.line((x, y - 3, x, y + 3), fill=col[c])
        for p, c, x, y, *_ in rejected:
            dr.rectangle((x - 6, y - 6, x + 6, y + 6), outline=(0, 170, 170))
        ov.resize((ov.width * 3, ov.height * 3), Image.LANCZOS).save(args.overlay)


if __name__ == "__main__":
    main()
