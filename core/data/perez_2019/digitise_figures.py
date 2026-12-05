#!/usr/bin/env python3
"""Read the MEASURED symbols of Estupinan Perez et al. (2019), Figs. 6 and 7.

Paper: L. Estupinan Perez, P. Sarkar, A. Rajendran, "Experimental validation
of multi-objective optimization techniques for design of vacuum swing
adsorption processes", Sep. Purif. Technol. 224 (2019) 553-563,
doi:10.1016/j.seppur.2019.05.039. The paper is not open access and is not
part of the repository; pass the path of a local copy:

    python3 -I core/data/perez_2019/digitise_figures.py /path/to/perez_2019.pdf \
        [--out core/data/perez_2019] [--overlays /scratch/dir]

Fig. 6 (experiment C1, basic 4-step cycle, p. 561) and Fig. 7 (experiment D1,
LPP cycle, p. 562) are vector graphics. "In all the figures the symbols are
experimental measurements while the lines are numerical simulations"
(captions). Every symbol is its own small closed Bezier circle in the page
content stream:

* open symbol: one stroked circle path ("m c c c c h", not filled);
* filled symbol: a filled circle path ("m c c c c") followed by a stroked
  outline with the same centre.

The model lines are long polylines ("m l l l ...") and are never read. A
symbol centre is the mean of the four on-curve points of its circle. The
centres are mapped to data with a least-squares line through the tick marks
of the panel (tick positions in PDF points, from the tick paths; tick values
as printed). Nothing is dropped; every symbol in a panel is written.

Series are told apart by the panel, by fill (panels d-f: filled = outlet
flow, left axis; open = CO2 mole fraction, right axis, as the arrows show),
and by the stacked sub-axis (panel b: T1 bottom, T2 middle, T3 top).

With --overlays, each page is rendered with pdftoppm (poppler) and the points
are drawn on it; the images go to that directory, never the repository.
"""
import argparse
import os
import subprocess
import sys

import numpy as np

# Symbol circle diameters in PDF points (Fig. 6b and Fig. 7a use a larger one).
SYMBOL_SIZES = (1.81, 2.262)
SIZE_TOL = 0.05


def linfit(pairs):
    """value = a + b * coordinate, least squares through (coordinate, value) pairs."""
    p = np.array([q[0] for q in pairs], float)
    v = np.array([q[1] for q in pairs], float)
    b, a = np.polyfit(p, v, 1)
    return lambda x: a + b * x


def ticks(positions, first, step):
    return [(p, first + i * step) for i, p in enumerate(positions)]


# --------------------------------------------------------------------------
# Panel definitions. Frames are (x0, y0, x1, y1) in PDF points (origin at the
# bottom left of the page). Tick positions are the tick-mark paths of each
# axis; the values are those printed next to them.
#
# Each series: (file, header, kind, x-axis, y-axis, decimals x, decimals y)
#   kind "filled" / "open" / ("open", ymin, ymax) for a stacked sub-axis.
# --------------------------------------------------------------------------
FIG6 = {
    "page": 8,  # 0-based page index (journal p. 561)
    "folder": "C1",
    "panels": {
        "a": {
            "frame": (63.92, 264.00, 200.68, 332.38),
            "x": ticks([63.922, 98.112, 132.301, 166.49, 200.68], 0, 20),
            "series": [("fig6a_CO2_purity_vs_cycle.csv", "cycle [-],CO2 purity [%]", "filled",
                        "x", "y", 0, 2)],
            "y": ticks([263.999, 281.113, 298.189, 315.264, 332.378], 20, 20),
            "integer_x": True,
        },
        "b": {
            "frame": (254.84, 264.00, 391.60, 332.38),
            "x": ticks([254.845, 277.651, 300.418, 323.224, 346.029, 368.797, 391.603], 0, 3000),
            "series": [
                ("fig6b_temperature_T1.csv", "time from start of run [s],T1 [degC]",
                 ("open", 255.0, 286.0), "x", "T1", 1, 2),
                ("fig6b_temperature_T2.csv", "time from start of run [s],T2 [degC]",
                 ("open", 286.0, 311.0), "x", "T2", 1, 2),
                ("fig6b_temperature_T3.csv", "time from start of run [s],T3 [degC]",
                 ("open", 311.0, 340.0), "x", "T3", 1, 2),
            ],
            "T1": ticks([263.999, 273.235, 282.47], 20, 10),
            "T2": ticks([289.293, 298.528, 307.763], 20, 10),
            "T3": ticks([313.907, 323.143, 332.378], 20, 10),
        },
        "c": {
            "frame": (63.49, 168.41, 200.25, 236.79),
            "x": ticks([63.489, 75.928, 88.367, 100.769, 113.208, 125.648, 138.087, 150.527,
                        162.966, 175.367, 187.807, 200.246], 0, 20),
            "series": [("fig6c_pressure.csv", "time from start of pressurisation [s],pressure [kPa]",
                        "open", "x", "y", 2, 2)],
            "y": ticks([168.408, 181.94, 195.473, 209.043, 222.575, 236.108], 0, 20),
        },
        "d": {
            "frame": (254.28, 168.41, 391.04, 236.79),
            "x": ticks([254.283, 277.088, 299.856, 322.661, 345.467, 368.235, 391.04], 0, 20),
            "series": [
                ("fig6d_adsorption_outlet_flow.csv", "time from start of step [s],outlet flow [L/min]",
                 "filled", "x", "left", 2, 4),
                ("fig6d_adsorption_outlet_y_CO2.csv", "time from start of step [s],y_CO2 [-]",
                 "open", "x", "right", 2, 4),
            ],
            "left": ticks([168.408, 182.091, 195.774, 209.42, 223.103, 236.786], 1.0, 0.2),
            "right": ticks([168.408, 185.484, 202.597, 219.711, 236.786], 0.0, 0.05),
        },
        "e": {
            "frame": (53.88, 72.82, 190.63, 141.19),
            "x": ticks([53.877, 70.99, 88.066, 105.142, 122.255, 139.369, 156.445, 173.52,
                        190.634], 0, 2),
            "series": [
                ("fig6e_blowdown_outlet_flow.csv", "time from start of step [s],outlet flow [L/min]",
                 "filled", "x", "left", 2, 4),
                ("fig6e_blowdown_outlet_y_CO2.csv", "time from start of step [s],y_CO2 [-]",
                 "open", "x", "right", 2, 4),
            ],
            "left": ticks([72.816, 89.93, 107.006, 124.081, 141.195], 0, 2),
            "right": ticks([72.816, 84.2, 95.622, 107.006, 118.389, 129.811, 141.195], 0.0, 0.05),
        },
        "f": {
            "frame": (255.62, 72.82, 392.38, 141.19),
            "x": ticks([255.621, 278.427, 301.195, 324.0, 346.805, 369.574, 392.378], 0, 10),
            "series": [
                ("fig6f_evacuation_outlet_flow.csv", "time from start of step [s],outlet flow [L/min]",
                 "filled", "x", "left", 2, 4),
                ("fig6f_evacuation_outlet_y_CO2.csv", "time from start of step [s],y_CO2 [-]",
                 "open", "x", "right", 2, 4),
            ],
            "left": ticks([72.816, 89.93, 107.006, 124.081, 141.195], 0.0, 0.5),
            "right": ticks([72.816, 86.499, 100.183, 113.828, 127.511, 141.195], 0.5, 0.1),
        },
    },
}

FIG7 = {
    "page": 9,  # journal p. 562
    "folder": "D1",
    "panels": {
        "a": {
            "frame": (60.38, 664.70, 197.14, 733.08),
            "x": ticks([60.382, 83.188, 105.955, 128.761, 151.566, 174.334, 197.139], 0, 20),
            "series": [("fig7a_CO2_purity_vs_cycle.csv", "cycle [-],CO2 purity [%]", "filled",
                        "x", "y", 0, 2)],
            "y": ticks([664.697, 681.811, 698.887, 715.962, 733.076], 20, 20),
            "integer_x": True,
        },
        "b": {
            "frame": (243.27, 666.05, 380.03, 734.43),
            "x": ticks([243.274, 266.078, 288.847, 311.652, 334.457, 357.225, 380.031], 0, 5000),
            "series": [
                ("fig7b_temperature_T1.csv", "time from start of run [s],T1 [degC]",
                 ("open", 660.0, 688.0), "x", "T1", 1, 2),
                ("fig7b_temperature_T2.csv", "time from start of run [s],T2 [degC]",
                 ("open", 688.0, 713.0), "x", "T2", 1, 2),
                ("fig7b_temperature_T3.csv", "time from start of run [s],T3 [degC]",
                 ("open", 713.0, 740.0), "x", "T3", 1, 2),
            ],
            "T1": ticks([666.054, 672.199, 678.381, 684.525], 10, 20),
            "T2": ticks([691.348, 697.492, 703.674, 709.818], 10, 10),
            "T3": ticks([715.962, 722.107, 728.289, 734.433], 10, 10),
        },
        "c": {
            "frame": (59.52, 578.18, 196.27, 646.56),
            "x": ticks([59.515, 82.321, 105.088, 127.894, 150.7, 173.467, 196.273], 0, 60),
            "series": [("fig7c_pressure.csv", "time from start of LPP-donor step [s],pressure [kPa]",
                        "open", "x", "y", 2, 2)],
            "y": ticks([578.185, 591.717, 605.25, 618.819, 632.352, 645.885], 0, 20),
        },
        "d": {
            "frame": (248.66, 578.18, 385.42, 646.56),
            "x": ticks([248.663, 271.469, 294.237, 317.042, 339.848, 362.616, 385.421], 0, 20),
            "series": [
                ("fig7d_adsorption_outlet_flow.csv", "time from start of step [s],outlet flow [L/min]",
                 "filled", "x", "left", 2, 4),
                ("fig7d_adsorption_outlet_y_CO2.csv", "time from start of step [s],y_CO2 [-]",
                 "open", "x", "right", 2, 4),
            ],
            "left": ticks([578.185, 591.868, 605.551, 619.196, 632.88, 646.563], 1.0, 0.2),
            "right": ticks([578.185, 595.26, 612.374, 629.487, 646.563], 0.0, 0.05),
        },
        "e": {
            "frame": (53.68, 482.93, 188.83, 550.50),
            "x": ticks([53.684, 87.47, 121.255, 155.04, 188.826], 0, 5),
            "series": [
                ("fig7e_blowdown_outlet_flow.csv", "time from start of step [s],outlet flow [L/min]",
                 "filled", "x", "left", 2, 4),
                ("fig7e_blowdown_outlet_y_CO2.csv", "time from start of step [s],y_CO2 [-]",
                 "open", "x", "right", 2, 4),
            ],
            "left": ticks([482.927, 499.838, 516.712, 533.587, 550.498], 0, 2),
            "right": ticks([482.927, 494.176, 505.462, 516.712, 527.962, 539.248, 550.498], 0.0, 0.05),
        },
        "f": {
            "frame": (248.66, 482.59, 385.42, 550.97),
            "x": ticks([248.663, 265.778, 282.853, 299.929, 317.042, 334.156, 351.232, 368.308,
                        385.421], 0, 20),
            "series": [
                ("fig7f_evacuation_outlet_flow.csv", "time from start of step [s],outlet flow [L/min]",
                 "filled", "x", "left", 2, 4),
                ("fig7f_evacuation_outlet_y_CO2.csv", "time from start of step [s],y_CO2 [-]",
                 "open", "x", "right", 2, 4),
            ],
            "left": ticks([482.593, 499.706, 516.782, 533.858, 550.972], 0.0, 0.5),
            "right": ticks([482.593, 496.276, 509.96, 523.605, 537.288, 550.972], 0.5, 0.1),
        },
    },
}

MARGIN = 3.0  # a symbol centre may sit up to this far outside the frame (on the axis)


def page_symbols(pdf, page_index):
    """All circle symbols of a page: list of (cx, cy, filled)."""
    from pdfminer.high_level import extract_pages
    from pdfminer.layout import LTCurve, LTFigure

    page = next(iter(extract_pages(pdf, page_numbers=[page_index])))
    fills, strokes = [], []

    def walk(objs):
        for e in objs:
            if isinstance(e, LTFigure):
                walk(e)
                continue
            if not isinstance(e, LTCurve):
                continue
            path = getattr(e, "original_path", None) or []
            ops = "".join(seg[0] for seg in path)
            w, h = e.x1 - e.x0, e.y1 - e.y0
            if not any(abs(w - s) < SIZE_TOL and abs(h - s) < SIZE_TOL for s in SYMBOL_SIZES):
                continue
            on_curve = [seg[-1] for seg in path if seg[0] in "mc"][:4]
            if len(on_curve) != 4:
                continue
            cx = sum(p[0] for p in on_curve) / 4.0
            cy = sum(p[1] for p in on_curve) / 4.0
            if ops == "mcccc" and e.fill and not e.stroke:
                fills.append((cx, cy))
            elif ops == "mcccch" and e.stroke and not e.fill:
                strokes.append((cx, cy))

    walk(page)
    out = []
    used = [False] * len(fills)
    for cx, cy in strokes:
        filled = False
        for i, (fx, fy) in enumerate(fills):
            if not used[i] and abs(fx - cx) < 0.01 and abs(fy - cy) < 0.01:
                used[i] = filled = True
                break
        out.append((cx, cy, filled))
    for i, (fx, fy) in enumerate(fills):  # a fill without an outline is still a symbol
        if not used[i]:
            out.append((fx, fy, True))
    return out


def digitise(pdf, fig):
    syms = page_symbols(pdf, fig["page"])
    results = []   # (relative path, header, rows, pdf points, panel)
    claimed = set()
    for name, p in fig["panels"].items():
        x0, y0, x1, y1 = p["frame"]
        inside = [(i, s) for i, s in enumerate(syms)
                  if x0 - MARGIN <= s[0] <= x1 + MARGIN and y0 - MARGIN <= s[1] <= y1 + MARGIN]
        fx = linfit(p["x"])
        for fname, header, kind, xa, ya, dx, dy in p["series"]:
            fy = linfit(p[ya])
            rows, pts = [], []
            for i, (cx, cy, filled) in inside:
                if kind == "filled" and not filled:
                    continue
                if kind == "open" and filled:
                    continue
                if isinstance(kind, tuple):
                    if filled or not (kind[1] <= cy < kind[2]):
                        continue
                if i in claimed:
                    raise RuntimeError("symbol claimed twice: %s %s" % (fname, syms[i]))
                claimed.add(i)
                xv, yv = fx(cx), fy(cy)
                if p.get("integer_x"):
                    if abs(xv - round(xv)) > 0.05:
                        raise RuntimeError("%s: cycle %.3f is not an integer" % (fname, xv))
                    xv = int(round(xv))
                rows.append((xv, yv))
                pts.append((cx, cy))
            order = sorted(range(len(rows)), key=lambda k: rows[k][0])
            rows = [rows[k] for k in order]
            pts = [pts[k] for k in order]
            results.append((os.path.join(fig["folder"], fname), header, rows, pts, name, dx, dy))
    return results, syms, claimed


def write_csv(path, header, rows, dx, dy):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as f:
        f.write(header + "\n")
        for xv, yv in rows:
            xs = str(xv) if isinstance(xv, int) else "%.*f" % (dx, xv)
            f.write("%s,%.*f\n" % (xs, dy, yv))


def overlays(pdf, fig, results, out_dir, dpi=600):
    from PIL import Image, ImageDraw

    os.makedirs(out_dir, exist_ok=True)
    stem = os.path.join(out_dir, "page%d" % (fig["page"] + 1))
    png = stem + ".png"
    if not os.path.exists(png):
        subprocess.run(["pdftoppm", "-r", str(dpi), "-f", str(fig["page"] + 1), "-l",
                        str(fig["page"] + 1), "-png", "-singlefile", pdf, stem], check=True)
    im = Image.open(png).convert("RGB")
    s = dpi / 72.0
    H = im.height / s
    colours = [(255, 0, 0), (0, 160, 255), (0, 200, 0)]
    for name, p in fig["panels"].items():
        x0, y0, x1, y1 = p["frame"]
        box = (int((x0 - 30) * s), int((H - y1 - 8) * s), int((x1 + 30) * s), int((H - y0 + 8) * s))
        crop = im.crop(box)
        d = ImageDraw.Draw(crop)
        k = 0
        for rel, header, rows, pts, panel, dx, dy in results:
            if panel != name:
                continue
            c = colours[k % len(colours)]
            k += 1
            for cx, cy in pts:
                X, Y = cx * s - box[0], (H - cy) * s - box[1]
                d.line([X - 4, Y, X + 4, Y], fill=c, width=1)
                d.line([X, Y - 4, X, Y + 4], fill=c, width=1)
        crop.save(os.path.join(out_dir, "overlay_%s_%s.png" % (fig["folder"], name)))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("pdf", help="local copy of Estupinan Perez et al. (2019)")
    ap.add_argument("--out", default=os.path.dirname(os.path.abspath(__file__)))
    ap.add_argument("--overlays", default=None, help="directory for check images (never the repository)")
    args = ap.parse_args()

    print("file,points,x_min,x_max,y_min,y_max")
    for fig in (FIG6, FIG7):
        results, syms, claimed = digitise(args.pdf, fig)
        for rel, header, rows, pts, panel, dx, dy in results:
            if not rows:
                print("%s: no points" % rel, file=sys.stderr)
                sys.exit(1)
            write_csv(os.path.join(args.out, rel), header, rows, dx, dy)
            xs = [r[0] for r in rows]
            ys = [r[1] for r in rows]
            print("%s,%d,%.6g,%.6g,%.6g,%.6g" % (rel, len(rows), min(xs), max(xs), min(ys), max(ys)))
        unclaimed = [s for i, s in enumerate(syms) if i not in claimed]
        if unclaimed:
            print("page %d: %d symbol(s) outside every panel: %s"
                  % (fig["page"] + 1, len(unclaimed), unclaimed[:5]), file=sys.stderr)
        if args.overlays:
            overlays(args.pdf, fig, results, args.overlays)


if __name__ == "__main__":
    main()
