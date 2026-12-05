#!/usr/bin/env python3
"""Digitise the MEASURED symbols of Streb & Mazzotti (2021), part I.

Paper: A. Streb, M. Mazzotti, Adsorption 27:541-558 (2021),
doi:10.1007/s10450-021-00306-y (CC BY 4.0). The PDF is not part of the
repository; pass the path of a local copy:

    python3 -I core/data/streb_2021/digitise_figures.py /path/to/streb2021.pdf \
        [--out core/data/streb_2021] [--overlays /tmp/overlays]

Only the symbols are read. The model lines (solid RAST, dotted IAST, dashed
extended Sips) are drawn in a darker shade of each series' colour and are
excluded by colour.

* Fig. 6 (A3) is vector graphics. Each symbol is its own path object with
  the series' stroke colour, so its centre is read exactly from the PDF
  (squares, diamonds, circles: box centre; triangles: vertex centroid).
* Figs. 7 (A1, A2, A4-A7) and 11 (B1, B2) are 300 ppi lossless rasters with
  vector text on top. The symbols are found by template matching on a colour
  mask: a pixel belongs to a series when it is a blend of the symbol colour
  and the white background (not of the darker line colour). The template is
  the symbol's own outline taken from the figure legend. Outline pixels
  under a model line of the same series are unknown. A candidate centre
  needs MATCH_MIN of the remaining outline in the symbol colour, MIN_STRICT
  of the outline away from any line, QUADRANT_MIN in every visible quadrant,
  and at most MAX_OTHER covered by symbols of another series. The accepted
  region is thinned to its medial axis (the curve of centres in a run of
  overlapping symbols); centres closer than NMS_RADIUS px are merged (best
  score first). A candidate within AMBIGUOUS_RADIUS px of a candidate of
  another series of the same panel is dropped and counted.
* Axes: the frame and the gridlines of each panel (raster) or the gridline
  paths (vector); the tick values are those printed on the figure.

Output: one CSV per file name of the earlier data set, same header, time in
s, mole fraction in -, temperature in K (deg C + 273.15), sorted by time.
"""
import argparse
import csv
import os
import sys

import numpy as np
from PIL import Image, ImageDraw

MATCH_MIN = 0.70
NMS_RADIUS = 4.0
AMBIGUOUS_RADIUS = 3.0
MIN_HITS = 0.65     # share of the outline that must be seen in the symbol colour
MIN_STRICT = 0.35   # ... of which this share away from any model line of the series
MAX_OTHER = 0.25    # largest share of the outline that symbols of another series may cover
QUADRANT_MIN = 0.4  # least share of each visible outline quadrant found in the symbol colour

# ----------------------------------------------------------------- colours
# Symbol colours (RGB 0-255) as stroked in the vector Fig. 6; the rasters use
# the same palette. Line colours are the darker shades of the model curves.
SYMBOL = {
    "TI1": (0, 175, 80), "TI2": (0, 102, 102), "TI3": (102, 54, 148),
    "TI4": (0, 112, 191), "TI5": (151, 61, 88),
    "CH4": (204, 37, 41), "CO2": (60, 60, 60), "H2": (57, 106, 177),
}
LINE = {k: tuple(int(0.7 * c) for c in v) for k, v in SYMBOL.items()}
LINE["CH4"] = (122, 22, 25)
LINE["CO2"] = (12, 12, 12)
WHITE = np.array([248.0, 248.0, 248.0])

TC_Z = {"TI1": 10, "TI2": 35, "TI3": 60, "TI4": 85, "TI5": 110}


def header_for(run, key):
    """The header of the earlier files (kept unchanged, quirks included)."""
    if key in TC_Z:
        return "Time [s],T [K]"
    if (run, key) in (("A5", "CO2"), ("A7", "CO2"), ("A7", "CH4")):
        return "Time [s],Y_%s" % key
    return "Time [s],Y_%s [-]" % key


def file_for(run, key):
    if key in TC_Z:
        return os.path.join(run, "%s_temperature_z=%d[cm].csv" % (run, TC_Z[key]))
    return os.path.join(run, "%s_mole_fraction_%s.csv" % (run, key))


def linfit(pairs):
    """Least-squares value = a + b * pixel through (pixel, value) pairs."""
    p = np.array([q[0] for q in pairs], float)
    v = np.array([q[1] for q in pairs], float)
    b, a = np.polyfit(p, v, 1)
    return lambda x: a + b * x


# ------------------------------------------------------------ Fig. 6 vector
def fig6_points(pdf):
    from pdfminer.high_level import extract_pages
    from pdfminer.layout import LTCurve, LTFigure

    page = next(iter(extract_pages(pdf, page_numbers=[9])))  # p. 550
    # Axis calibration in PDF points (gridline paths of Fig. 6; the gridlines
    # are drawn as strips broken at the crossings, these are their centres).
    t_of = linfit([(83.849, 0), (117.878, 200), (151.908, 400), (185.936, 600),
                   (219.965, 800), (253.993, 1000)])
    y_of = linfit([(549.832, 0.0), (564.726, 0.2), (579.690, 0.4), (594.655, 0.6),
                   (609.620, 0.8), (624.514, 1.0)])
    T_of = linfit([(647.788, 20), (658.371, 40), (669.025, 60), (679.679, 80),
                   (690.332, 100), (700.987, 120), (711.641, 140), (722.223, 160)])
    # Fig. 6 uses diamonds for CH4 and squares for CO2 (Fig. 7 the reverse).
    series = {
        (0.8, 0.145, 0.161): ("CH4", "comp"), (0.235, 0.235, 0.235): ("CO2", "comp"),
        (0.0, 0.686, 0.314): ("TI1", "temp"), (0.0, 0.4, 0.4): ("TI2", "temp"),
        (0.4, 0.212, 0.58): ("TI3", "temp"), (0.0, 0.439, 0.749): ("TI4", "temp"),
        (0.592, 0.239, 0.345): ("TI5", "temp"),
    }
    out = {k: [] for k, _ in series.values()}

    def walk(objs):
        for e in objs:
            if isinstance(e, LTFigure):
                walk(e)
                continue
            if not isinstance(e, LTCurve) or e.fill:
                continue
            col = e.stroking_color
            if not isinstance(col, (tuple, list)) or len(col) != 3:
                continue
            key = tuple(round(float(c), 3) for c in col)
            if key not in series or not (e.x1 - e.x0 < 4 and e.y1 - e.y0 < 4):
                continue
            name, kind = series[key]
            pts = list(dict.fromkeys((round(x, 4), round(y, 4)) for x, y in e.pts))
            if len(pts) == 3:  # triangle: the symbol sits at its centroid
                cx = sum(p[0] for p in pts) / 3.0
                cy = sum(p[1] for p in pts) / 3.0
            else:
                cx, cy = 0.5 * (e.x0 + e.x1), 0.5 * (e.y0 + e.y1)
            v = y_of(cy) if kind == "comp" else T_of(cy) + 273.15
            out[name].append((t_of(cx), v))

    walk(page)
    return {k: sorted(v) for k, v in out.items()}


# ------------------------------------------------------------ raster panels
def page_raster(pdf, page_index):
    import pypdf
    imgs = pypdf.PdfReader(pdf).pages[page_index].images
    if len(imgs) != 1:
        raise RuntimeError("expected one raster on page %d" % (page_index + 1))
    return np.asarray(imgs[0].image.convert("RGB")).astype(float)


BORDER = 20  # white margin added around each raster so panels at its edge can be padded


def padded(img):
    return np.pad(img, ((BORDER, BORDER), (BORDER, BORDER), (0, 0)), constant_values=248.0)


def legend_templates(fig7):
    """Symbol outlines from the legend of Fig. 7a (raster px), with centres."""
    boxes = {"square": (708, 18, 730, 40), "diamond": (708, 62, 730, 86),
             "ltri": (705, 108, 728, 130), "rtri": (710, 154, 733, 176),
             "circle": (708, 200, 731, 221)}
    tpl = {}
    for name, (x0, y0, x1, y1) in boxes.items():
        crop = fig7[y0:y1, x0:x1]
        m = crop.min(axis=2) < 215
        ys, xs = np.nonzero(m)
        m = m[ys.min():ys.max() + 1, xs.min():xs.max() + 1]
        h, w = m.shape
        cy = (h - 1) / 2.0
        if name == "ltri":
            cx = (w - 1) * 2.0 / 3.0
        elif name == "rtri":
            cx = (w - 1) / 3.0
        else:
            cx = (w - 1) / 2.0
        tpl[name] = (m.astype(float), cx, cy)
    return tpl


def colour_mask(img, key, others=()):
    """Pixels that are a blend of the symbol colour and white.

    A pixel that a blend of the series' line colour, or of the symbol or line
    colour of another series of the panel, explains better is not counted."""
    def fit(c):
        c = np.array(c, float)
        d = c - WHITE
        alpha = ((img - WHITE) @ d) / (d @ d)
        resid = np.linalg.norm(img - (WHITE + alpha[..., None] * d), axis=2)
        return alpha, resid
    a_s, r_s = fit(SYMBOL[key])
    a_l, r_l = fit(LINE[key])
    m = (a_s > 0.45) & (a_s < 1.12) & (r_s < 32)
    if key == "CO2":   # grey: symbol and line lie on the same grey axis
        m &= a_s < 1.10
        line = (a_s >= 1.10) & (r_s < 32)
    else:
        line = (r_l < r_s) & (a_l > 0.6) & (r_l < 32)
        m &= ~line
    for o in others:
        for c in (SYMBOL[o], LINE[o]):
            a_o, r_o = fit(c)
            m &= ~((a_o > 0.45) & (r_o < r_s))
    return m, line


def correlate(a, t):
    """Valid-size cross-correlation via FFT; result[y, x] = sum a[y+i, x+j] t[i, j]."""
    H, W = a.shape
    h, w = t.shape
    F = np.fft.rfft2(a, s=(H + h, W + w))
    G = np.fft.rfft2(t[::-1, ::-1], s=(H + h, W + w))
    full = np.fft.irfft2(F * G, s=(H + h, W + w))
    return full[h - 1:H, w - 1:W]


def dilate(m):
    p = np.pad(m, 1)
    out = np.zeros_like(m)
    for dy in range(3):
        for dx in range(3):
            out |= p[dy:dy + m.shape[0], dx:dx + m.shape[1]]
    return out


def thin(region):
    """Zhang-Suen thinning of a boolean image to its 1-px medial axis."""
    img = region.astype(np.uint8).copy()
    changed = True
    while changed:
        changed = False
        for step in (0, 1):
            P = np.pad(img, 1)
            p2, p3, p4 = P[:-2, 1:-1], P[:-2, 2:], P[1:-1, 2:]
            p5, p6, p7 = P[2:, 2:], P[2:, 1:-1], P[2:, :-2]
            p8, p9 = P[1:-1, :-2], P[:-2, :-2]
            seq = [p2, p3, p4, p5, p6, p7, p8, p9, p2]
            B = sum(n.astype(int) for n in seq[:8])
            A = sum(((seq[i] == 0) & (seq[i + 1] == 1)).astype(int) for i in range(8))
            if step == 0:
                c = ((p2 & p4 & p6) == 0) & ((p4 & p6 & p8) == 0)
            else:
                c = ((p2 & p4 & p8) == 0) & ((p2 & p6 & p8) == 0)
            rm = (img == 1) & (B >= 2) & (B <= 6) & (A == 1) & c
            if rm.any():
                img[rm] = 0
                changed = True
    return img.astype(bool)


def panel_window(img, frame):
    x0, y0, x1, y1 = frame
    pad = 9
    X0, Y0, X1, Y1 = x0 - pad, y0 - pad, x1 + pad + 1, y1 + pad + 1
    return img[Y0 + BORDER:Y1 + BORDER, X0 + BORDER:X1 + BORDER], X0, Y0


def detect(img, frame, key, tpl, exclude, others):
    """Candidate symbol centres (raster px, score) of one series in one panel.

    `others` lists the other series of the panel; where their symbols are
    drawn on top of this one, the hidden outline counts as unknown."""
    x0, y0, x1, y1 = frame
    sub, X0, Y0 = panel_window(img, frame)
    valid = np.ones(sub.shape[:2], bool)
    # The frame lines themselves are not evidence either way.
    for yy in (y0, y1):
        valid[max(yy - Y0 - 1, 0):yy - Y0 + 2, :] = False
    for xx in (x0, x1):
        valid[:, max(xx - X0 - 1, 0):xx - X0 + 2] = False
    for (ex0, ey0, ex1, ey1) in exclude:   # legends
        valid[max(ey0 - Y0, 0):max(ey1 - Y0 + 1, 0), max(ex0 - X0, 0):max(ex1 - X0 + 1, 0)] = False
    sym, line = colour_mask(sub, key, others)
    # A model line of the same series drawn over a symbol hides part of its
    # outline: pixels on or next to the line count neither as hits nor as
    # misses. The anti-aliased fringe of a line looks like a light symbol
    # pixel, so part of the outline must also be found away from the lines.
    near_line = dilate(line)
    m = dilate(sym) & valid
    strict = dilate(sym & ~near_line) & valid
    covered = np.zeros_like(m)
    for o in others:
        covered |= colour_mask(sub, o, [key] + [q for q in others if q != o])[0]
    under_line = near_line & valid & ~m
    under_other = dilate(covered) & valid & ~m & ~under_line
    t, cx, cy = tpl
    hits = correlate(m.astype(float), t)
    hits_strict = correlate(strict.astype(float), t)
    seen = correlate(valid.astype(float), t)
    hidden_line = correlate(under_line.astype(float), t)
    hidden_other = correlate(under_other.astype(float), t)
    # The hits must surround the centre: in each quadrant of the outline, the
    # part not hidden by a line or another series must be at least
    # QUADRANT_MIN found. (Stops fits that lean on two neighbouring structures.)
    ok_quadrants = np.ones_like(hits, dtype=bool)
    h, w = t.shape
    yy, xx = np.mgrid[0:h, 0:w]
    for qy in (yy < cy, yy > cy):
        for qx in (xx < cx, xx > cx):
            tq = t * (qy & qx)
            if tq.sum() == 0:
                continue
            hq = correlate(m.astype(float), tq)
            vq = tq.sum() - correlate((under_line | under_other).astype(float), tq)
            ok_quadrants &= (hq >= QUADRANT_MIN * vq) | (vq < 0.3 * tq.sum())
    with np.errstate(invalid="ignore", divide="ignore"):
        # Template pixels on the frame or a legend count as misses, so a fit
        # that leans on the frame or a legend cannot pass.
        # Symbols of another series drawn on top are not excused here: most of
        # the outline not under a model line must be seen in this colour.
        # A symbol largely covered by symbols of another series is ambiguous
        # and dropped.
        score = np.where((seen >= 0.5 * t.sum()) & (hits >= MIN_HITS * (t.sum() - hidden_line))
                         & (hidden_other <= MAX_OTHER * t.sum()) & ok_quadrants
                         & (hits_strict >= MIN_STRICT * t.sum()),
                         hits / (t.sum() - hidden_line), 0.0)
    # The set of positions where the template fits is a blob around an
    # isolated symbol and a strip along a run of overlapping symbols; its
    # medial axis is the curve of symbol centres.
    ys, xs = np.nonzero(thin(score >= MATCH_MIN))
    order = np.argsort(-score[ys, xs], kind="stable")
    kept = []
    for i in order:
        px, py = X0 + xs[i] + cx, Y0 + ys[i] + cy
        if not (x0 - 2 <= px <= x1 + 2 and y0 - 2 <= py <= y1 + 2):
            continue
        if any((ex0 <= px <= ex1 and ey0 <= py <= ey1) for (ex0, ey0, ex1, ey1) in exclude):
            continue
        if all((px - qx) ** 2 + (py - qy) ** 2 > NMS_RADIUS ** 2 for qx, qy, _ in kept):
            kept.append((px, py, float(score[ys[i], xs[i]])))
    return kept


# Panel definitions: raster frame (x0, y0, x1, y1), the axis ticks as
# (pixel, value) pairs read from the frame and gridlines, and the legend
# boxes to exclude. Pixels are in the embedded raster of the page.
FIG7 = 11   # page index (p. 552)
FIG11 = 13  # page index (p. 554)
TEMP_RUNS = ["TI1", "TI2", "TI3", "TI4", "TI5"]

def temp_ticks(top, bottom, tmax):
    n = (tmax - 20) // 20
    return [(top + (bottom - top) * i / n, tmax - 20 * i) for i in range(n + 1)]

def comp_ticks(top, bottom):
    return [(top + (bottom - top) * i / 5.0, 1.0 - 0.2 * i) for i in range(6)]

LEFT, RIGHT = (8, 799), (1111, 1902)
ROWS7 = [((0, 322), (363, 684)), ((838, 1160), (1200, 1521)), ((1676, 1998), (2039, 2360))]
PANELS = [
    # run, page, columns, rows, time ticks (pixel, s), temperature max, legends
    ("A2", FIG7, LEFT, ROWS7[0], [(8, 0), (171, 300), (335, 600), (498.5, 900), (662.5, 1200)], 160,
     [(698, 6, 795, 239), (664, 366, 793, 483)]),
    ("A4", FIG7, RIGHT, ROWS7[0], [(1111, 0), (1283.5, 200), (1455.5, 400), (1627, 600), (1799.5, 800)], 160, []),
    ("A1", FIG7, LEFT, ROWS7[1], [(8, 0), (203.5, 1000), (399, 2000), (594, 3000), (789.5, 4000)], 160, []),
    ("A5", FIG7, RIGHT, ROWS7[1], [(1111, 0), (1339, 200), (1567, 400), (1794, 600)], 160, []),
    ("A6", FIG7, LEFT, ROWS7[2], [(8, 0), (165, 200), (322.5, 400), (480, 600), (637.5, 800), (794.5, 1000)], 160, []),
    ("A7", FIG7, RIGHT, ROWS7[2], [(1111, 0), (1260.5, 200), (1409.5, 400), (1559, 600), (1708.5, 800), (1858, 1000)], 160, []),
    ("B2", FIG11, (8, 798), ((1, 322), (363, 684)), [(8, 0), (246.5, 1000), (485.5, 2000), (724, 3000)], 140,
     [(699, 6, 795, 239), (60, 430, 188, 617)]),
    ("B1", FIG11, (8, 798), ((838, 1160), (1200, 1521)), [(8, 0), (160.5, 2000), (313.5, 4000), (465.5, 6000), (618.5, 8000), (771.5, 10000)], 160, []),
]
SHAPE7 = {"TI1": "square", "TI2": "diamond", "TI3": "ltri", "TI4": "rtri", "TI5": "circle",
          "CH4": "square", "CO2": "diamond", "H2": "circle"}


def raster_points(pdf, overlay_dir=None, log=print):
    raw = {FIG7: page_raster(pdf, FIG7), FIG11: page_raster(pdf, FIG11)}
    tpl = legend_templates(raw[FIG7])
    imgs = {k: padded(v) for k, v in raw.items()}
    results, dropped = {}, {}
    for run, pg, (xl, xr), ((tt, tb), (ct, cb)), tticks, tmax, legends in PANELS:
        img = imgs[pg]
        t_of = linfit(tticks)
        T_of = linfit(temp_ticks(tt, tb, tmax))
        y_of = linfit(comp_ticks(ct, cb))
        groups = [("temp", (xl, tt, xr, tb), TEMP_RUNS),
                  ("comp", (xl, ct, xr, cb), ["CH4", "CO2"] + (["H2"] if run.startswith("B") else []))]
        for kind, frame, keys in groups:
            cand = {k: detect(img, frame, k, tpl[SHAPE7[k]], legends, [o for o in keys if o != k])
                    for k in keys}
            for k in keys:
                keep, drop = [], 0
                for (px, py, s) in cand[k]:
                    clash = any((px - qx) ** 2 + (py - qy) ** 2 <= AMBIGUOUS_RADIUS ** 2
                                for o in keys if o != k for (qx, qy, _) in cand[o])
                    if clash:
                        drop += 1
                        continue
                    keep.append((px, py))
                pts = []
                for px, py in keep:
                    v = T_of(py) + 273.15 if kind == "temp" else y_of(py)
                    pts.append((t_of(px), v))
                results[(run, k)] = sorted(pts)
                dropped[(run, k)] = drop
                if overlay_dir:
                    results.setdefault("_px", {})[(run, k)] = keep
        if overlay_dir:
            save_overlay(raw[pg], run, (xl, tt, xr, cb), results["_px"], overlay_dir)
    results.pop("_px", None)
    return results, dropped


def save_overlay(img, run, box, pxmap, overlay_dir):
    x0, y0, x1, y1 = box
    im = Image.fromarray(img[max(y0 - 10, 0):y1 + 11, max(x0 - 10, 0):x1 + 11].astype(np.uint8))
    sc = 2
    im = im.resize((im.width * sc, im.height * sc), Image.NEAREST)
    d = ImageDraw.Draw(im)
    ox, oy = max(x0 - 10, 0), max(y0 - 10, 0)
    for (r, k), pts in pxmap.items():
        if r != run:
            continue
        for px, py in pts:
            X, Y = (px - ox) * sc, (py - oy) * sc
            d.ellipse([X - 3, Y - 3, X + 3, Y + 3], fill=(255, 230, 0), outline=(0, 0, 0))
    im.save(os.path.join(overlay_dir, "redigitised_%s.png" % run))


def write_csv(path, header, pts):
    with open(path, "w", newline="") as f:
        f.write(header + "\n")
        w = csv.writer(f, lineterminator="\n")
        for t, v in pts:
            w.writerow(["%.6g" % t, "%.6g" % v])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("pdf", help="local copy of Streb & Mazzotti (2021) part I")
    ap.add_argument("--out", default=os.path.dirname(os.path.abspath(__file__)))
    ap.add_argument("--overlays", default=None, help="directory for check images (never the repository)")
    args = ap.parse_args()

    data = {("A3", k): v for k, v in fig6_points(args.pdf).items()}
    drops = {key: 0 for key in data}
    r, d = raster_points(args.pdf, args.overlays)
    data.update(r)
    drops.update(d)
    print("run,series,points,dropped_ambiguous,t_min,t_max,v_min,v_max")
    for (run, k), pts in sorted(data.items()):
        if not pts:
            print("%s,%s,0" % (run, k), file=sys.stderr)
            continue
        path = os.path.join(args.out, file_for(run, k))
        os.makedirs(os.path.dirname(path), exist_ok=True)
        write_csv(path, header_for(run, k), pts)
        ts = [p[0] for p in pts]
        vs = [p[1] for p in pts]
        print("%s,%s,%d,%d,%.1f,%.1f,%.4g,%.4g" % (run, k, len(pts), drops.get((run, k), 0),
                                                   min(ts), max(ts), min(vs), max(vs)))


if __name__ == "__main__":
    main()
