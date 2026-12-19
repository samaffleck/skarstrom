#!/usr/bin/env python3
"""Digitise the measured column pressure of Nguyen et al. (2023), SI Figs. S1-S9, panel (c).

See core/data/nguyen_2023/README.md. The SI (Elsevier "mmc1.pdf" of doi:10.1016/j.cej.2022.139550)
holds each figure as one JPEG. Extract them first (pypdf), then run:

    python core/data/nguyen_2023/digitise_figures.py --si mmc1.pdf --out core/data/nguyen_2023

The pixel calibration (axis frame and tick positions) below was read from those JPEGs: the
panel (c) frame is found as the long dark rows and columns, and the ticks as the short dark
marks outside the frame. Needs numpy, scipy, Pillow and pypdf.
"""
import argparse
import io
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from scipy.signal import fftconvolve
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import cdist

# figure -> (top row = 1.0 bar, bottom row = 0.0 bar, left col = 0 s, right col = t_max, t_max [s])
# Rows/columns are the tick centres of panel (c). Figs. S4 and S5 run to 280 s, S7 to 350 s.
FRAME = {
    1: (532.0, 829.0, 139.0, 663.5, 300), 2: (497.0, 797.0, 140.5, 642.5, 300),
    3: (496.5, 810.5, 143.5, 664.5, 300), 4: (536.5, 803.0, 141.5, 621.0, 280),
    5: (520.5, 820.5, 146.5, 660.5, 280), 6: (509.5, 818.5, 144.0, 666.5, 300),
    7: (526.5, 823.5, 142.0, 644.5, 350), 8: (512.5, 822.5, 144.5, 668.5, 300),
    9: (513.5, 827.5, 148.0, 648.5, 300),
}
EXPERIMENT = {1: "I", 2: "II", 3: "III", 4: "IV", 5: "V", 6: "VI", 7: "VII", 8: "VIII", 9: "IX"}
THRESHOLD = 0.28  # normalised cross-correlation with the ring template


def ring(r, w=1.6, R=11):
    yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
    t = np.exp(-((np.hypot(xx, yy) - r) / w) ** 2)
    return t - t.mean()


def ncc(img, tpl):
    """Normalised cross-correlation (as OpenCV TM_CCOEFF_NORMED), 'valid' part."""
    h, w = tpl.shape
    num = fftconvolve(img, tpl[::-1, ::-1], mode="valid")
    k = np.ones(tpl.shape)
    s1 = fftconvolve(img, k, mode="valid")
    s2 = fftconvolve(img * img, k, mode="valid")
    var = np.maximum(s2 - s1 * s1 / (h * w), 1e-9)
    return num / np.sqrt(var * (tpl * tpl).sum())


def text_boxes(g, t, b, l, r):
    """Boxes around the rotated step labels: columns of thick strokes taller than 70 px."""
    d = g < 128
    th = ndi.binary_opening(d, structure=np.ones((4, 9))) | ndi.binary_opening(d, structure=np.ones((9, 4)))
    th[:int(t) + 4] = 0; th[int(b) - 3:] = 0; th[:, :int(l) + 4] = 0; th[:, int(r) - 3:] = 0
    th = ndi.binary_dilation(th, structure=np.ones((9, 9)))
    lab, _ = ndi.label(th)
    cs = sorted(((s[1].start + s[1].stop) / 2, s) for s in ndi.find_objects(lab))
    boxes, used = [], set()
    for i, (cx, _) in enumerate(cs):
        if i in used:
            continue
        grp = [j for j, (cx2, _) in enumerate(cs) if abs(cx2 - cx) < 14 and j not in used]
        ys = [cs[j][1][0].start for j in grp] + [cs[j][1][0].stop for j in grp]
        xs = [cs[j][1][1].start for j in grp] + [cs[j][1][1].stop for j in grp]
        if max(ys) - min(ys) > 70 and len(grp) >= 3:
            boxes.append((min(xs) - 6, min(ys) - 12, max(xs) + 6, max(ys) + 12))
            used.update(grp)
    return boxes


def markers(g, f):
    t, b, l, r, tmax = FRAME[f]
    boxes = text_boxes(g, t, b, l, r)
    inv = 255.0 - g
    res = np.max([ncc(inv, ring(rr)) for rr in (6.6, 7.2, 7.8)], axis=0)
    peak = (res == ndi.maximum_filter(res, size=9)) & (res > THRESHOLD)
    pts = []
    for y, x in zip(*np.where(peak)):
        X, Y = x + 11, y + 11
        if not (l + 5 <= X <= r - 5 and t - 8 <= Y <= b - 4):
            continue
        if any(x0 <= X <= x1 and y0 <= Y <= y1 for x0, y0, x1, y1 in boxes):
            continue
        # a circle has dark arcs left and right of its centre; dashes and ticks do not
        if not ((g[Y - 2:Y + 3, X - 9:X - 5] < 140).any() and (g[Y - 2:Y + 3, X + 6:X + 10] < 140).any()):
            continue
        pts.append((X, Y))
    P = np.array(sorted(pts), float)
    # keep chains of markers (a letter of a label is isolated)
    _, lab = connected_components(cdist(P, P) <= 24)
    P = np.array([p for p, c in zip(P, lab) if (lab == c).sum() >= 5])
    time = (P[:, 0] - l) / (r - l) * tmax
    pres = (b - P[:, 1]) / (b - t)
    o = np.argsort(time)
    return time[o], pres[o]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--si", required=True, help="the SI PDF (mmc1.pdf)")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent))
    a = ap.parse_args()
    import pypdf
    pages = pypdf.PdfReader(a.si).pages
    for f, exp in EXPERIMENT.items():
        img = pages[f].images[0]          # page f + 1 of the SI holds Fig. S<f>
        g = np.asarray(Image.open(io.BytesIO(img.data)).convert("L")).astype(float)
        time, pres = markers(g, f)
        out = Path(a.out) / f"Exp_{exp}"
        out.mkdir(parents=True, exist_ok=True)
        with open(out / f"pressure_FigS{f}c.csv", "w") as fh:
            fh.write("Time [s],Pressure [bar]\n")
            for x, y in zip(time, pres):
                fh.write(f"{x:.2f},{y:.4f}\n")
        print(f"Fig. S{f} (Exp. {exp}): {len(time)} points")


if __name__ == "__main__":
    main()
