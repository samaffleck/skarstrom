"""Small deterministic SVG line/scatter plotter for the generated validation figures.

Standard library only, so that the docs check (gen_validation_page.py --check)
needs no plotting package and its output is byte-for-byte reproducible on every
platform. One figure is a grid of panels; each panel has x/y axes, a legend and
series drawn by kind:

    simulation   Skarstrom             solid line
    experiment   measured / digitised  open circles
    paper_model  the authors' model    dashed line
    reference    another reference     dotted line
    point        a parity point        filled circle

Series with the same label in one panel share a colour. Every figure is drawn
twice, for the light and the dark theme of the docs site (Material's
#only-light / #only-dark image suffixes pick one).
"""

from __future__ import annotations

import math
from html import escape

# Categorical palette, light and dark steps of the same eight hues, in fixed order.
PALETTE = {
    "light": ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"],
    "dark": ["#338ced", "#e76624", "#00a888", "#d28e05", "#e24d8b", "#0aac23", "#9887ef", "#eb6263"],
}
INK = {
    "light": {"text": "#191919", "muted": "#666666", "grid": "#e4e4e4", "axis": "#9a9a9a", "diag": "#b0b0b0"},
    "dark": {"text": "#efefef", "muted": "#9c9c9c", "grid": "#33363d", "axis": "#6b6f78", "diag": "#5c6068"},
}
KIND_LABEL = {
    "simulation": "Skarstrom",
    "experiment": "Experiment",
    "paper_model": "Paper model",
    "reference": "Reference",
}
KIND_ORDER = ["simulation", "experiment", "paper_model", "reference"]

FONT = "-apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif"
PANEL_W = 360  # two panels fill the 720 px content column of the docs theme
PANEL_H = 300
MARGIN = {"left": 58, "right": 24, "bottom": 44}
CHAR_W = 6.4  # approximate advance of a 12 px sans-serif character


def _n(v: float) -> str:
    """Compact, deterministic coordinate text."""
    s = f"{v:.1f}"
    return s[:-2] if s.endswith(".0") else s


def nice_ticks(lo: float, hi: float, target: int = 5):
    if not (math.isfinite(lo) and math.isfinite(hi)):
        lo, hi = 0.0, 1.0
    if hi <= lo:
        pad = abs(lo) * 0.05 or 0.5
        lo, hi = lo - pad, hi + pad
    raw = (hi - lo) / target
    mag = 10 ** math.floor(math.log10(raw))
    step = next(m * mag for m in (1, 2, 2.5, 5, 10) if m * mag >= raw)
    # Data within 3 % of a step past a tick does not open a new tick interval
    # (e.g. a mole fraction that peaks at 1.002); the plot area clips it.
    t0 = math.floor(lo / step + 0.03) * step
    t1 = math.ceil(hi / step - 0.03) * step
    n = int(round((t1 - t0) / step))
    ticks = [t0 + i * step for i in range(n + 1)]
    return t0, t1, ticks, step


def tick_text(v: float, step: float) -> str:
    if abs(v) < step * 1e-6:
        v = 0.0
    decimals = max(0, -int(math.floor(math.log10(step) + 1e-9)))
    if step * 10 ** decimals % 1 > 1e-6:  # e.g. 0.25
        decimals += 1
    s = f"{v:,.{decimals}f}".replace(",", " ") if abs(v) >= 10000 else f"{v:.{decimals}f}"
    return s.replace("-", "−")


def _finite_points(xs, ys):
    return [(x, y) for x, y in zip(xs, ys) if x is not None and y is not None
            and math.isfinite(x) and math.isfinite(y)]


def _text_w(s: str, size: float = 12) -> float:
    return len(s) * CHAR_W * size / 12


class _Svg:
    def __init__(self):
        self.parts: list = []

    def add(self, s: str):
        self.parts.append(s)

    def text(self, x, y, s, fill, size=12, anchor="start", weight=None, rotate=None):
        attrs = f'x="{_n(x)}" y="{_n(y)}" fill="{fill}" font-size="{size}"'
        if anchor != "start":
            attrs += f' text-anchor="{anchor}"'
        if weight:
            attrs += f' font-weight="{weight}"'
        if rotate is not None:
            attrs += f' transform="rotate({rotate} {_n(x)} {_n(y)})"'
        self.add(f"<text {attrs}>{escape(s)}</text>")


def _legend_items(panel):
    labels = list(dict.fromkeys(s["label"] for s in panel["series"]))
    kinds = [k for k in KIND_ORDER if any(s["kind"] == k for s in panel["series"])]
    return labels, kinds


def _layout_legend(items, width):
    """Wrap (width, payload) items into rows; returns rows of (x, payload)."""
    rows, row, x = [], [], 0.0
    for w, payload in items:
        if row and x + w > width:
            rows.append(row)
            row, x = [], 0.0
        row.append((x, payload))
        x += w + 16
    if row:
        rows.append(row)
    return rows


def _draw_glyph(svg, kind, x, y, color, w=22):
    if kind == "experiment":
        svg.add(f'<circle cx="{_n(x + w / 2)}" cy="{_n(y)}" r="4" fill="none" stroke="{color}" stroke-width="1.5"/>')
    elif kind == "point":
        svg.add(f'<circle cx="{_n(x + w / 2)}" cy="{_n(y)}" r="4" fill="{color}"/>')
    else:
        dash = {"paper_model": ' stroke-dasharray="6 4"', "reference": ' stroke-dasharray="2 3"'}.get(kind, "")
        svg.add(f'<line x1="{_n(x)}" y1="{_n(y)}" x2="{_n(x + w)}" y2="{_n(y)}" stroke="{color}" '
                f'stroke-width="2"{dash}/>')


def _panel(svg, panel, ox, oy, theme, clip_id, parity=False):
    ink, pal = INK[theme], PALETTE[theme]
    labels, kinds = _legend_items(panel)
    colour = {lab: pal[i % len(pal)] for i, lab in enumerate(labels)}

    # Title and legend rows.
    y = oy + 18
    svg.text(ox + MARGIN["left"], y, panel["title"], ink["text"], size=13, weight="600")
    legend_w = PANEL_W - MARGIN["left"] - MARGIN["right"]
    colour_items = [(30 + _text_w(lab), ("label", lab)) for lab in labels] if (parity or len(labels) > 1) else []
    def kind_name(k):
        return (panel.get("reference_name") or KIND_LABEL[k]) if k == "reference" else KIND_LABEL[k]

    kind_items = [] if parity else [(30 + _text_w(kind_name(k)), ("kind", k)) for k in kinds]
    rows = _layout_legend(colour_items, legend_w) + _layout_legend(kind_items, legend_w)
    y += 6
    for row in rows:
        y += 17
        for x, (what, val) in row:
            lx = ox + MARGIN["left"] + x
            if what == "label":
                if parity:
                    _draw_glyph(svg, "point", lx, y - 4, colour[val])
                else:
                    svg.add(f'<rect x="{_n(lx + 4)}" y="{_n(y - 9)}" width="14" height="10" fill="{colour[val]}"/>')
            else:
                _draw_glyph(svg, val, lx, y - 4, ink["muted"])
            svg.text(lx + 28, y, val if what == "label" else kind_name(val), ink["muted"])
    top = y + 12

    # Plot area and scales.
    x0, x1 = ox + MARGIN["left"], ox + PANEL_W - MARGIN["right"]
    y0, y1 = oy + PANEL_H - MARGIN["bottom"], top
    if parity:  # square plot area: equal scales on both axes
        x1 = min(x1, x0 + (y0 - y1))
    pts = [p for s in panel["series"] for p in _finite_points(s["x"], s["y"])]
    xs = [p[0] for p in pts] or [0.0, 1.0]
    ys = [p[1] for p in pts] or [0.0, 1.0]
    if parity:
        lo, hi = min(xs + ys), max(xs + ys)
        pad = 0.05 * (hi - lo or abs(hi) or 1.0)
        top = hi + pad
        if panel["x_label"].endswith("[%]") and hi <= 100.0:
            top = min(top, 100.0)  # a percentage axis stops at 100 %
        xlo, xhi, xt, xstep = nice_ticks(lo - pad, top)
        ylo, yhi, yt, ystep = xlo, xhi, xt, xstep
    else:
        # The x range follows the reference data: a simulated tail past the
        # last measured point is not compared and would squash the fronts.
        ref = [x for s in panel["series"] if s["kind"] != "simulation"
               for x, _ in _finite_points(s["x"], s["y"])]
        hi = max(ref) + 0.04 * (max(ref) - min(xs)) if ref else max(xs)
        xlo, xhi, xt, xstep = nice_ticks(min(xs), min(max(xs), hi))
        ys = [y for x, y in pts if xlo <= x <= xhi] or ys
        lo, hi = min(ys), max(ys)
        # A simulated spike (e.g. one sample at a step switch) may widen the
        # y range by at most half the reference span; the plot area clips it.
        ref_y = [y for s in panel["series"] if s["kind"] != "simulation"
                 for x, y in _finite_points(s["x"], s["y"]) if xlo <= x <= xhi]
        if ref_y:
            rlo, rhi = min(ref_y), max(ref_y)
            span = (rhi - rlo) or abs(rhi) or 1.0
            lo, hi = max(lo, rlo - 0.5 * span), min(hi, rhi + 0.5 * span)
        ylo, yhi, yt, ystep = nice_ticks(lo, hi)

    def sx(v):
        return x0 + (v - xlo) / (xhi - xlo) * (x1 - x0)

    def sy(v):
        return y0 - (v - ylo) / (yhi - ylo) * (y0 - y1)

    for t in yt:
        svg.add(f'<line x1="{_n(x0)}" y1="{_n(sy(t))}" x2="{_n(x1)}" y2="{_n(sy(t))}" stroke="{ink["grid"]}" stroke-width="1"/>')
        svg.text(x0 - 6, sy(t) + 4, tick_text(t, ystep), ink["muted"], size=11, anchor="end")
    for t in xt:
        svg.add(f'<line x1="{_n(sx(t))}" y1="{_n(y0)}" x2="{_n(sx(t))}" y2="{_n(y0 + 4)}" stroke="{ink["axis"]}" stroke-width="1"/>')
        svg.text(sx(t), y0 + 17, tick_text(t, xstep), ink["muted"], size=11, anchor="middle")
    svg.add(f'<line x1="{_n(x0)}" y1="{_n(y0)}" x2="{_n(x1)}" y2="{_n(y0)}" stroke="{ink["axis"]}" stroke-width="1"/>')
    svg.text((x0 + x1) / 2, y0 + 36, panel["x_label"], ink["muted"], anchor="middle")
    svg.text(ox + 14, (y0 + y1) / 2, panel["y_label"], ink["muted"], anchor="middle", rotate=-90)

    svg.add(f'<clipPath id="{clip_id}"><rect x="{_n(x0)}" y="{_n(y1)}" width="{_n(x1 - x0)}" height="{_n(y0 - y1)}"/></clipPath>')
    svg.add(f'<g clip-path="url(#{clip_id})">')
    if parity:
        svg.add(f'<line x1="{_n(sx(xlo))}" y1="{_n(sy(xlo))}" x2="{_n(sx(xhi))}" y2="{_n(sy(xhi))}" '
                f'stroke="{ink["diag"]}" stroke-width="1" stroke-dasharray="4 3"/>')
    # Lines under markers; draw order: references, paper model, simulation, then markers.
    order = {"reference": 0, "paper_model": 1, "simulation": 2, "experiment": 3, "point": 4}
    for s in sorted(panel["series"], key=lambda s: order.get(s["kind"], 5)):
        c = colour[s["label"]]
        p = _finite_points(s["x"], s["y"])
        if not p:
            continue
        if s["kind"] in ("experiment", "point"):
            fill = c if s["kind"] == "point" else "none"
            for x, y in p:
                svg.add(f'<circle cx="{_n(sx(x))}" cy="{_n(sy(y))}" r="3.5" fill="{fill}" stroke="{c}" stroke-width="1.5"/>')
        else:
            dash = {"paper_model": ' stroke-dasharray="6 4"', "reference": ' stroke-dasharray="2 3"'}.get(s["kind"], "")
            d = " ".join(f"{_n(sx(x))},{_n(sy(y))}" for x, y in p)
            svg.add(f'<polyline points="{d}" fill="none" stroke="{c}" stroke-width="2" '
                    f'stroke-linejoin="round" stroke-linecap="round"{dash}/>')
    svg.add("</g>")


def render_figure(panels, theme: str, title: str, uid: str, parity: bool = False, columns: int = 2) -> str:
    """One SVG holding `panels` in a grid of at most `columns` columns."""
    cols = max(1, min(columns, len(panels)))
    rows = math.ceil(len(panels) / cols)
    w, h = cols * PANEL_W, rows * PANEL_H
    svg = _Svg()
    svg.add(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" '
            f'font-family="{FONT}" role="img">')
    svg.add(f"<title>{escape(title)}</title>")
    for i, p in enumerate(panels):
        _panel(svg, p, (i % cols) * PANEL_W, (i // cols) * PANEL_H, theme, f"{uid}-{theme}-{i}", parity)
    svg.add("</svg>")
    return "\n".join(svg.parts) + "\n"


# ---------------------------------------------------------------------------
# Series simplification (Ramer-Douglas-Peucker in panel-normalised coordinates)
# ---------------------------------------------------------------------------

def simplify(xs, ys, x_range, y_range, eps=0.0015):
    """Drop points that move a line by less than eps of the panel size."""
    pts = _finite_points(xs, ys)
    if len(pts) < 3:
        return [p[0] for p in pts], [p[1] for p in pts]
    xr = (x_range[1] - x_range[0]) or 1.0
    yr = (y_range[1] - y_range[0]) or 1.0
    q = [((x - x_range[0]) / xr, (y - y_range[0]) / yr) for x, y in pts]
    keep = [False] * len(q)
    keep[0] = keep[-1] = True
    stack = [(0, len(q) - 1)]
    while stack:
        a, b = stack.pop()
        if b <= a + 1:
            continue
        (ax, ay), (bx, by) = q[a], q[b]
        dx, dy = bx - ax, by - ay
        norm = math.hypot(dx, dy) or 1e-300
        best, idx = -1.0, -1
        for i in range(a + 1, b):
            px, py = q[i]
            d = abs(dy * (px - ax) - dx * (py - ay)) / norm
            if d > best:
                best, idx = d, i
        if best > eps:
            keep[idx] = True
            stack.append((a, idx))
            stack.append((idx, b))
    out = [p for p, k in zip(pts, keep) if k]
    return [p[0] for p in out], [p[1] for p in out]
