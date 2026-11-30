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

Keep the PDF and the extracted image outside the repository. Needs numpy, Pillow and (for --pdf)
poppler's pdfimages.

Method (core/data/ward_2022/README.md):
1. Ring score. For a trial centre and a marker colour, the score is the fraction of 32 directions
   with a pixel of that colour 3.5-6 px from the centre (the drawn rings span about 3-6 px). An open
   circle scores about 1, also where a line crosses it; a line alone scores 0.5 or less.
2. Thermocouple and outlet-flow panels: the circles of all three flows sit on one regular time grid
   per panel (every 64.38 s for the thermocouple, every 75.09 s for the flow; fitted to the clearly
   isolated circles). For each grid time and colour the script searches the column x(t) +- 3 px over
   the full height of the panel and takes the best-scoring centre.
3. Outlet-mole-fraction panel: its circles are few and not on a grid. Their approximate pixel
   positions (Y_SEEDS, placed by eye on the image) are refined in the same way within +- 4 px.
4. The centre is set by a ring template (refine): +1 for pixels 3-6 px from the centre, -1 for
   pixels 6.5-7.5 px out, so that a line through the circle does not pull it.
5. Score >= ACCEPT: a fully visible circle, written. Below ACCEPT but a visible arc of >= MIN_ARC
   directions that, with the directions covered by other ink, closes to >= CLOSED: a circle partly
   hidden by circles of another flow, written (seeded circles on the y = 1 line and the frame may
   instead show two opposite caps). Anything else with a score >= FLAG is reported, not written.
The axis calibration (tick positions, below) was read from the same image.
"""
import argparse
import subprocess
import sys
import tempfile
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
    "y": dict(axis=lin([(309.0, 0.0), (176.5, 0.5), (44.0, 1.0)]), box=(122, 36, 671, 317), limits=(0, 1)),
    "T": dict(axis=lin([(716.0, 290), (626.0, 300), (536.5, 310), (448.5, 320)]), box=(122, 441, 671, 724),
              limits=(290, 320)),
    "f": dict(axis=lin([(1121.5, 0), (988.0, 100), (854.5, 200)]), box=(122, 847, 671, 1130), limits=(0, 200)),
}
LEGEND = (396, 455, 655, 630)   # legend of the T panel (frame 401-650 x 460-625): excluded
FLOWS = {"black": 50, "blue": 100, "red": 200}
COLOUR = {
    "red": lambda a: (a[..., 0] > 90) & (a[..., 0] - a[..., 1] > 50) & (a[..., 0] - a[..., 2] > 25),
    "blue": lambda a: (a[..., 2] > 110) & (a[..., 2] - a[..., 0] > 50) & (a[..., 2] >= a[..., 1]),
    "black": lambda a: (a.max(axis=2) < 95) & (a.max(axis=2) - a.min(axis=2) < 35),
}
ACCEPT = 0.80     # ring score of a fully visible circle
FLAG = 0.55       # lowest score that is reported at all
MIN_ARC = 16      # directions (of N_DIR): visible arc of a partly hidden circle (>= 180 degrees)
CLOSED = 0.90     # visible arc + directions covered by other ink
MIN_CAP = 6       # directions: each of the two caps of a seeded circle cut by a line (see find_circle)
RING = (3.5, 4.0, 4.5, 5.0, 5.5, 6.0)   # px, sampled distances of the ring from the centre
N_DIR = 32
GRID = {"T": 64.377, "f": 75.089}       # s, time step of the circles (t_k = k * step)
# Approximate pixel centres of the outlet-mole-fraction circles, placed by eye (refined below).
# At t = 0 the circles of the three flows coincide at y = 0; each colour is tried there.
Y_SEEDS = {
    "red": [(130, 306), (224, 306.5), (236.5, 46)],
    "blue": [(130, 306), (236.5, 306), (340, 306), (353.5, 52.5), (389, 45), (496.5, 45)],
    "black": [(130, 306), (450, 306.5), (548, 305), (566.5, 281.5), (577.5, 154),
              (590, 48.5), (636.5, 45)],
}
FILES = {
    "y": ("outlet_CO2_mole_fraction[-]_Qin={q}[ccm].csv", "Time [s],y_CO2 [-]", 1.0),
    "T": ("temperature[K]_z=0.0715[m]_Qin={q}[ccm].csv", "Time [s],Temperature [K]", 1.0),
    "f": ("outlet_volumetric_flowrate_Qin={q}[ccm].csv", "Time [s],Outlet volumetric flowrate [m3/s]",
          1e-6 / 60.0),   # the figure is in ccm, the file in m3/s
}


def hits(mask, cx, cy, radii=RING):
    """Per direction: does `mask` have a pixel at one of `radii` (default 3.5-6 px) from the
    trial centres (cx, cy)?
    Returns a boolean array of shape (N_DIR,) + shape(cx)."""
    h, w = mask.shape
    out = np.zeros((N_DIR,) + np.shape(cx), bool)
    for i, th in enumerate(np.linspace(0, 2 * np.pi, N_DIR, endpoint=False)):
        for r in radii:
            x = np.rint(cx + r * np.cos(th)).astype(int); y = np.rint(cy + r * np.sin(th)).astype(int)
            ok = (x >= 0) & (x < w) & (y >= 0) & (y < h)
            out[i][ok] |= mask[y[ok], x[ok]]
    return out


def runs(h):
    """Lengths of the runs of True in a circular boolean sequence."""
    if h.all():
        return [len(h)]
    k = int(np.argmin(h))
    out, run = [], 0
    for v in np.roll(h, -k):
        if v:
            run += 1
        elif run:
            out.append(run); run = 0
    if run:
        out.append(run)
    return out


def refine(mask, cx, cy):
    """Centre the ring template on the pixels of `mask`: +1 for pixels 3-6 px from the centre (the
    drawn ring), -1 for pixels 6.5-7.5 px out (just outside it), maximised over +-2 px in 0.25 px
    steps. A line through the circle adds about equally to every trial centre, so the caps of the
    ring set the centre; the plain coverage plateau is biased towards the line."""
    h, w = mask.shape
    x0, x1 = max(int(cx) - 10, 0), min(int(cx) + 11, w)
    y0, y1 = max(int(cy) - 10, 0), min(int(cy) + 11, h)
    py, px = np.nonzero(mask[y0:y1, x0:x1])
    px = px + x0; py = py + y0
    best, pts = -1e9, []
    for dx in np.arange(-2, 2.01, 0.25):
        for dy in np.arange(-2, 2.01, 0.25):
            d = np.hypot(px - (cx + dx), py - (cy + dy))
            sc = np.count_nonzero((d >= 3.0) & (d <= 6.0)) - np.count_nonzero((d > 6.5) & (d <= 7.5))
            if sc > best:
                best, pts = sc, [(dx, dy)]
            elif sc == best:
                pts.append((dx, dy))
    dx, dy = np.mean(pts, axis=0)
    return cx + float(dx), cy + float(dy)


def find_circle(mask, occluder, xs, ys, caps=False):
    """Best circle of `mask` on the trial grid xs x ys: (x, y, score, status).

    status "full": the ring score is >= ACCEPT. "hidden": a circle partly covered by circles of
    another flow (score < ACCEPT, but the visible arc spans >= MIN_ARC directions and, with the
    covered directions, closes to >= CLOSED). With caps=True (the seeded outlet-mole-fraction
    circles, which sit on the y = 0 and y = 1 lines and the frame) two opposite caps of >= MIN_CAP
    directions each, covering >= half the ring, also count as "hidden". "flag": the best candidate
    passes neither test.
    """
    gx, gy = np.meshgrid(xs, ys)
    sc = hits(mask, gx, gy).mean(axis=0)
    # rank: prefer an open centre, so that a gap between a line and a circle loses to the circle
    rank = sc - 0.1 * hits(mask, gx, gy, radii=(1.0, 2.0)).mean(axis=0)
    first = None
    alive = np.ones(sc.shape, bool)
    for _ in range(4):
        if np.where(alive, sc, -1).max() < FLAG:
            break
        iy, ix = np.unravel_index(np.argmax(np.where(alive & (sc >= FLAG), rank, -9)), sc.shape)
        top = sc[iy, ix]
        near = np.hypot(gx - gx[iy, ix], gy - gy[iy, ix])
        sel = (near <= 1.5) & (sc >= top - 0.03)
        cx, cy = float(gx[sel].mean()), float(gy[sel].mean())
        alive &= near > 6
        if first is None:
            first = (cx, cy, float(top), "flag")
        if top >= ACCEPT:
            return (*refine(mask, cx, cy), float(top), "full")
        own = hits(mask, np.array([cx]), np.array([cy]))[:, 0]
        cov = hits(occluder, np.array([cx]), np.array([cy]))[:, 0]
        closed = (own | cov).mean() >= CLOSED
        r = runs(own)
        if closed and max(r) >= MIN_ARC:
            return (*refine(mask, cx, cy), float(top), "hidden")
        if closed and caps and sum(1 for n in r if n >= MIN_CAP) >= 2 and own.mean() >= 0.5:
            return (*refine(mask, cx, cy), float(top), "hidden")
    return first


def digitise(img):
    a = np.asarray(img.convert("RGB")).astype(int)
    found = []   # (panel, colour, x, y, score, status)
    t_to_x = lambda t: 129.5 + (t - float(TIME(129.5))) / (float(TIME(130.5)) - float(TIME(129.5)))
    for pname, P in PANELS.items():
        x0, y0, x1, y1 = P["box"]
        sub = a[y0:y1, x0:x1]
        ink = sub.min(axis=2) <= 165          # anything that is not background
        for cname, fn in COLOUR.items():
            mask = fn(sub)
            if pname == "T":
                lx0, ly0, lx1, ly1 = LEGEND
                mask[ly0 - y0:ly1 - y0, lx0 - x0:lx1 - x0] = False
            occluder = ink & ~mask
            if pname == "y":
                trials = [(np.arange(sx - 4, sx + 4.01, 0.5) - x0, np.arange(sy - 4, sy + 4.01, 0.5) - y0)
                          for sx, sy in Y_SEEDS[cname]]
            else:
                trials = []
                k = 0
                while k * GRID[pname] <= 3000 + 10:
                    xc = t_to_x(k * GRID[pname])
                    trials.append((np.arange(xc - 3, xc + 3.01, 0.5) - x0, np.arange(3, y1 - y0 - 3, 0.5)))
                    k += 1
            for xs, ys in trials:
                res = find_circle(mask, occluder, xs, ys, caps=(pname == "y"))
                if res is not None:
                    x, y, s, status = res
                    lo, hi = P["limits"]
                    if status == "hidden" and pname != "y" and not lo <= float(P["axis"](y + y0)) <= hi:
                        status = "flag"   # a partial arc on the frame line, outside the axes
                    found.append((pname, cname, x + x0, y + y0, s, status))
    return found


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

    found = digitise(img)
    accepted = [f for f in found if f[5] != "flag"]
    rejected = [f for f in found if f[5] == "flag"]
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
            nh = sum(1 for p, c, *_, st in accepted if p == pname and c == cname and st == "hidden")
            print(f"{pname} {q:>3} ccm: {len(pts)} markers ({nh} partly hidden)")
    for p, c, x, y, s, _ in rejected:
        print(f"flagged, not written (score {s:.2f}): panel {p}, {c}, "
              f"t = {float(TIME(x)):.0f} s, value = {float(PANELS[p]['axis'](y)):.4g}")

    if args.overlay:
        ov = img.convert("RGB").copy()
        dr = ImageDraw.Draw(ov)
        col = {"black": (0, 210, 0), "blue": (255, 140, 0), "red": (190, 0, 255)}
        for p, c, x, y, s, st in accepted:
            dr.line((x - 3, y, x + 3, y), fill=col[c]); dr.line((x, y - 3, x, y + 3), fill=col[c])
            if st == "hidden":
                dr.ellipse((x - 1, y - 1, x + 1, y + 1), outline=col[c])
        for p, c, x, y, *_ in rejected:
            dr.rectangle((x - 6, y - 6, x + 6, y + 6), outline=(0, 170, 170))
        ov.resize((ov.width * 3, ov.height * 3), Image.LANCZOS).save(args.overlay)


if __name__ == "__main__":
    main()
