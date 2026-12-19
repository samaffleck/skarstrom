#!/usr/bin/env python3
"""Digitise the measured column pressure of Nguyen et al. (2025), SI Figs. A.2 (b) and A.7 (b).

See core/data/nguyen_2024/README.md. The SI (Springer ESM "10450_2025_600_MOESM1_ESM.pdf" of
doi:10.1007/s10450-025-00600-z) holds each figure as one JPEG. Run:

    python core/data/nguyen_2024/digitise_figures.py --si 10450_2025_600_MOESM1_ESM.pdf \
        --out core/data/nguyen_2024

Panel (b) of each figure is a snapshot near the end of the run (cyclic steady state): two
line traces, P2 (grey, upper) and P1 (black, lower), in psi. The script traces the P1 line
column by column, writes the whole snapshot, and writes the last complete cycle (from the
start of one LPP donor dip to the start of the next) with the time from its start.

The pixel calibration (frame lines and tick centres) was read from the JPEGs: the frame is
the long dark rows and columns, the ticks the short dark marks outside the frame.
Needs numpy, Pillow and pypdf.
"""
import argparse
import io
from pathlib import Path

import numpy as np
from PIL import Image

PSI = 6894.757293168  # Pa

# figure -> calibration of the P1 axes of panel (b):
#   page (1-based) of the JPEG, row of 16 psi, row of 0 psi, column of t0, column of t1, t0, t1 [s]
FRAME = {
    "A2": dict(page=5, y16=1193.5, y0=1449.5, x0=126.5, x1=1346.5, t0=32000.0, t1=33200.0,
               case="A0", fig="Fig. A.2 (b)"),
    "A7": dict(page=10, y16=1111.5, y0=1303.5, x0=127.5, x1=1353.0, t0=40000.0, t1=42000.0,
               case="B0", fig="Fig. A.7 (b)"),
}
DARK = 110        # grey level below which a pixel belongs to the black P1 line
EDGE = 14         # columns skipped next to the left and right frame (tick marks)


def page_jpeg(si, page):
    from pypdf import PdfReader
    images = PdfReader(si).pages[page - 1].images
    return Image.open(io.BytesIO(images[0].data)).convert("L")


def trace(g, c):
    """One (t, p) sample per run of dark pixels in each pixel column; a vertical run (a fast
    pressure change) gives its two ends, ordered from the previous sample."""
    top = int(c["y16"]) - 4
    bot = int(c["y0"]) - 3          # above the bottom frame line
    s_px = (c["t1"] - c["t0"]) / (c["x1"] - c["x0"])
    psi_px = 16.0 / (c["y0"] - c["y16"])
    pts, prev = [], None
    for x in range(int(c["x0"]) + EDGE, int(c["x1"]) - EDGE):
        ys = np.nonzero(g[top:bot, x] < DARK)[0] + top
        if ys.size == 0:
            continue
        lo, hi = ys.min(), ys.max()
        t = c["t0"] + (x - c["x0"]) * s_px
        if hi - lo <= 4:
            yy = [0.5 * (lo + hi)]
        else:
            ends = [lo + 1, hi - 1]
            if prev is not None and abs(prev - ends[1]) < abs(prev - ends[0]):
                ends.reverse()
            yy = ends
        for k, y in enumerate(yy):
            pts.append((t + 0.25 * k * s_px, (c["y0"] - y) * psi_px))
            prev = y
    return np.array(pts)


def dip_starts(p):
    """Start of each LPP donor dip: the plateau near 15 psi falls below 13.0 psi after the
    column was at least at 14.3 psi for the previous 30 s. Returns the time where the fall
    starts (last sample at or above 14.3 psi)."""
    t, y = p[:, 0], p[:, 1]
    starts = []
    for i in range(1, len(t)):
        if y[i] < 13.0 <= y[i - 1] or (y[i] < 13.0 and y[i - 1] >= 13.0):
            w = (t > t[i] - 30) & (t < t[i])
            if w.any() and y[w].max() >= 14.3 and y[w].min() >= 13.0:
                j = np.nonzero(w & (y >= 14.3))[0][-1]
                if not starts or t[j] - starts[-1] > 100:
                    starts.append(t[j])
    return starts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--si", required=True)
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent))
    a = ap.parse_args()
    for key, c in FRAME.items():
        g = np.asarray(page_jpeg(a.si, c["page"]), float)
        p = trace(g, c)
        d = Path(a.out) / f"Case_{c['case']}"
        d.mkdir(parents=True, exist_ok=True)
        # the whole snapshot goes outside the case folder: the paper test loads every CSV of
        # Case_<case>/ into the deck
        snap = Path(a.out) / "snapshot"
        snap.mkdir(parents=True, exist_ok=True)
        with open(snap / f"Case_{c['case']}_Fig{key}b.csv", "w") as f:
            f.write("Time [s],Pressure [bar]\n")
            for t, y in p:
                f.write(f"{t:.1f},{y * PSI / 1e5:.4f}\n")
        s = dip_starts(p)
        c0, c1 = s[-2], s[-1]
        sel = p[(p[:, 0] >= c0) & (p[:, 0] < c1)]
        # thin to about one sample per 2 s on the plateaus; keep every fast-change sample
        keep, last = [], -1e9
        for i, (t, y) in enumerate(sel):
            fast = i > 0 and abs(y - sel[i - 1, 1]) > 0.15
            if fast or t - last >= 2.0:
                keep.append((t - c0, y))
                last = t
        with open(d / f"pressure_Fig{key}b.csv", "w") as f:
            f.write("Time [s],Pressure [bar]\n")
            prev_t = -1.0
            for t, y in keep:
                if t <= prev_t:
                    t = prev_t + 0.1
                f.write(f"{t:.1f},{y * PSI / 1e5:.4f}\n")
                prev_t = round(t, 1)
        print(f"{c['fig']} ({c['case']}): {len(p)} samples; dip starts {[round(x, 1) for x in s]}; "
              f"cycle {c0:.1f}-{c1:.1f} s = {c1 - c0:.1f} s, {len(keep)} points")


if __name__ == "__main__":
    main()
