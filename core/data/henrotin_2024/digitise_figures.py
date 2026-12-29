"""Digitise Henrotin et al. (2024): Fig. 4 (13X CO2 isotherms), Fig. 5 (breakthroughs), SI Figs. S4 and S5 (cycles).

Usage: python digitise_figures.py PAPER.pdf SUPPORTING_INFORMATION.docx

The paper and its SI are not in the repository. The script reads the embedded rasters:
Fig. 4 is the second image of page 9 of the PDF (1800 x 925 px JPEG at 300 ppi);
Fig. 5 is page 10 of the PDF (a 1800 x 894 px JPEG at 300 ppi, extracted with
`pdfimages` of poppler-utils); Figs. S4 and S5 are word/media/image4.png and image5.png
of the SI (1387 x 1046 px PNG). It writes the CSV files of this folder. See README.md
for the method and its limits.
"""
import csv
import pathlib
import subprocess
import sys
import tempfile
import zipfile

import numpy as np
import scipy.ndimage as ndi
from PIL import Image

HERE = pathlib.Path(__file__).resolve().parent

# Panel geometry in image pixels, from the frame lines and the grid lines of the raster.
# x: grid lines at the major ticks; y: grid lines at the major ticks.
PANELS = {
    #       frame (x0, x1, y0, y1),   x calibration (px, value) x2,      y calibration (px, value) x2
    "a": dict(frame=(109, 898, 51, 385), x=((111.0, 0.0), (786.0, 6000.0)), y=((371.0, 0.0), (74.0, 15.0))),
    "b": dict(frame=(968, 1758, 51, 385), x=((970.0, 0.0), (1659.5, 3500.0)), y=((371.0, 0.0), (74.0, 15.0))),
    "c": dict(frame=(109, 898, 462, 796), x=((111.0, 0.0), (786.0, 6000.0)), y=((792.5, 20.0), (528.5, 80.0)),
              legend=(536, 886, 473, 582)),
    "d": dict(frame=(968, 1758, 462, 796), x=((970.0, 0.0), (1659.5, 3500.0)), y=((792.5, 20.0), (528.5, 80.0)),
              legend=(1395, 1745, 473, 582)),
}
SERIES = [
    # file, panel, colour, column header
    ("13X_y_CO2.csv", "a", "black", "y_CO2 [-]"),
    ("MIL160_y_CO2.csv", "b", "black", "y_CO2 [-]"),
    ("13X_T_bottom.csv", "c", "red", "T [K]"),
    ("13X_T_top.csv", "c", "green", "T [K]"),
    ("MIL160_T_bottom.csv", "d", "red", "T [K]"),
    ("MIL160_T_top.csv", "d", "green", "T [K]"),
]
# SI Figs. S4 (13X experiment 23) and S5 (MIL-160(Al) experiment 27): temperature (upper
# panel) and pressure (lower panel) over one cycle. x and y from the tick marks.
CYCLE_PANELS = {
    "S4T": dict(frame=(148, 1366, 20, 445), x=((305.5, 50.0), (1252.5, 350.0)), y=((413.0, 17.5), (43.0, 30.0)),
                legend=(150, 600, 22, 140)),
    "S4P": dict(frame=(148, 1366, 511, 935), x=((305.5, 50.0), (1252.5, 350.0)), y=((836.0, 0.5), (545.5, 2.0))),
    "S5T": dict(frame=(130, 1366, 20, 445), x=((287.5, 50.0), (1239.0, 350.0)), y=((383.5, 15.0), (101.5, 30.0)),
                legend=(132, 582, 22, 140)),
    "S5P": dict(frame=(130, 1366, 511, 935), x=((287.5, 50.0), (1239.0, 350.0)), y=((837.5, 0.5), (544.5, 2.0))),
}
CYCLE_SERIES = [
    # file, image, panel, colour, column header
    ("13X_Exp23_T_bottom.csv", "image4.png", "S4T", "blue", "T [K]"),
    ("13X_Exp23_T_top.csv", "image4.png", "S4T", "orange", "T [K]"),
    ("13X_Exp23_P.csv", "image4.png", "S4P", "blue", "P [Pa]"),
    ("MIL160_Exp27_T_bottom.csv", "image5.png", "S5T", "blue", "T [K]"),
    ("MIL160_Exp27_T_top.csv", "image5.png", "S5T", "orange", "T [K]"),
    ("MIL160_Exp27_P.csv", "image5.png", "S5P", "blue", "P [Pa]"),
]
# Fig. 4, left panel: the CO2 isotherms of zeolite 13X. Filled round markers, one colour per
# temperature, over the fit lines of the same colour. x: bar; y: mmol/g.
ISOTHERM_PANEL = dict(frame=(150, 884, 65, 801), x=((171.5, 0.0), (858.0, 1.0)), y=((71.0, 4.0), (735.0, 1.0)),
                      legend=(625, 868, 595, 785))
ISOTHERM_SERIES = [("13X_CO2_isotherm_20C.csv", 20), ("13X_CO2_isotherm_30C.csv", 30), ("13X_CO2_isotherm_40C.csv", 40)]
MARKER = 8      # px: radius of the disk that keeps a marker and removes a fit line
MARKER_AREA = 120  # px: a smaller patch is not a marker
MARGIN = 4      # px inside the frame (the frame line and the tick marks)
STEP = 6        # px between samples along x; and along y in a steep stretch
RUN = 6         # px: a longer run in one column is a steep stretch


def colour_mask(img, colour):
    r, g, b = (img[..., k].astype(int) for k in range(3))
    if colour == "black":
        return (r + g + b < 200) & (np.ptp(img.astype(int), axis=2) < 50)
    if colour == "red":
        return (r > 150) & (g < 110) & (b < 110)
    if colour == "blue":      # matplotlib tab:blue (31, 119, 180)
        return (b > 120) & (b - r > 70) & (g > 70) & (g < 170)
    if colour == "orange":    # matplotlib tab:orange (255, 127, 14)
        return (r > 200) & (g > 80) & (g < 180) & (b < 90)
    if colour == "green":
        return (g > 80) & (g - r > 50) & (g - b > 50)
    raise ValueError(colour)


def linear(cal):
    (p0, v0), (p1, v1) = cal
    return lambda p: v0 + (p - p0) * (v1 - v0) / (p1 - p0)


def digitise(img, panel, colour, panels=PANELS):
    p = panels[panel]
    x0, x1, y0, y1 = p["frame"]
    mask = colour_mask(img, colour)
    keep = np.zeros_like(mask)
    keep[y0 + MARGIN:y1 - MARGIN + 1, x0 + MARGIN:x1 - MARGIN + 1] = True
    if "legend" in p:
        lx0, lx1, ly0, ly1 = p["legend"]
        keep[ly0:ly1 + 1, lx0:lx1 + 1] = False
    mask &= keep
    fx, fy = linear(p["x"]), linear(p["y"])
    pts = []
    for x in range(x0 + MARGIN, x1 - MARGIN + 1):
        ys = np.where(mask[:, x])[0]
        if ys.size == 0:
            continue
        runs = np.split(ys, np.where(np.diff(ys) > 2)[0] + 1)
        for run in runs:
            if run.size <= RUN:
                if (x - x0) % STEP == 0:
                    pts.append((x, run.mean()))
            else:   # a steep stretch: sample it along y
                for yy in range(run.min() + 1, run.max(), STEP):
                    pts.append((x, float(yy)))
    pts = sorted({(round(fx(x), 1), round(fy(y), 4)) for x, y in pts})
    return pts


def isotherm_points(img, temperature):
    """The marker centres of one isotherm, as (P [Pa], q [mol/kg]). A marker is what is left of
    the colour after an opening with a disk: the line of the fit is thinner than the disk."""
    r, g, b = (img[..., k].astype(int) for k in range(3))
    mask = {20: (r > 90) & (r < 190) & (g > 170) & (b > 200),
            30: (r < 70) & (g < 70) & (b > 200),
            40: (r < 60) & (g < 60) & (b > 85) & (b < 170)}[temperature]
    keep = np.zeros_like(mask)
    x0, x1, y0, y1 = ISOTHERM_PANEL["frame"]
    keep[y0:y1, x0:x1] = True
    lx0, lx1, ly0, ly1 = ISOTHERM_PANEL["legend"]
    keep[ly0:ly1, lx0:lx1] = False
    yy, xx = np.mgrid[-MARKER:MARKER + 1, -MARKER:MARKER + 1]
    labels, n = ndi.label(ndi.binary_opening(mask & keep, structure=xx ** 2 + yy ** 2 <= MARKER ** 2))
    fx, fy = linear(ISOTHERM_PANEL["x"]), linear(ISOTHERM_PANEL["y"])
    pts = []
    for i in range(1, n + 1):
        ys, xs = np.where(labels == i)
        if ys.size >= MARKER_AREA:
            pts.append((1e5 * fx(xs.mean()), fy(ys.mean())))
    return sorted(pts)


def write_isotherm(name, pts):
    with open(HERE / name, "w", newline="") as f:
        f.write("P [Pa], q [mol/kg]\n")
        f.writelines(f"{p:.4g},{q:.4g}\n" for p, q in pts)
    print(f"{name}: {len(pts)} points")


def write(name, header, pts):
    with open(HERE / name, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        f.write(f"Time [s], {header}\n")
        for t, v in pts:
            if header.startswith("y_"):
                v = v / 100.0          # % -> mole fraction
            elif header.startswith("T"):
                v = v + 273.15         # C -> K
            else:
                v = v * 1e5            # bar -> Pa
            w.writerow([f"{t:g}", f"{v:.5g}"])
    print(f"{name}: {len(pts)} points")


def main(pdf, si):
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(["pdfimages", "-f", "10", "-l", "10", "-j", pdf, f"{tmp}/fig"], check=True)
        img = np.asarray(Image.open(f"{tmp}/fig-000.jpg").convert("RGB"))
        subprocess.run(["pdfimages", "-f", "9", "-l", "9", "-j", pdf, f"{tmp}/iso"], check=True)
        iso = np.asarray(Image.open(f"{tmp}/iso-001.jpg").convert("RGB"))
    assert iso.shape == (925, 1800, 3), iso.shape
    for name, temperature in ISOTHERM_SERIES:
        write_isotherm(name, isotherm_points(iso, temperature))
    assert img.shape == (894, 1800, 3), img.shape
    for name, panel, colour, header in SERIES:
        write(name, header, digitise(img, panel, colour))
    with zipfile.ZipFile(si) as z:
        images = {n: np.asarray(Image.open(z.open(f"word/media/{n}")).convert("RGB")) for n in ("image4.png", "image5.png")}
    for name, image, panel, colour, header in CYCLE_SERIES:
        assert images[image].shape == (1046, 1387, 3), images[image].shape
        write(name, header, digitise(images[image], panel, colour, CYCLE_PANELS))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
