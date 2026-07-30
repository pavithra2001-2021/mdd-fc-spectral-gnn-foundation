#!/usr/bin/env python3
"""Generate IEEE-friendly Figure 1 as an original vector PDF.

The six numbered cards are the estimator. The lower ribbon identifies the
evaluation analyses and keeps them visually separate from the proposed core.
No third-party icons or raster artwork are used.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
from reportlab.lib.colors import Color, HexColor, white
from reportlab.lib.pagesizes import landscape
from reportlab.lib.units import inch
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas


NAVY = HexColor("#153B5B")
BLUE = HexColor("#2866A6")
BLUE_PALE = HexColor("#EFF6FC")
ORANGE = HexColor("#C66A08")
ORANGE_PALE = HexColor("#FFF6E9")
GREEN = HexColor("#187044")
GREEN_PALE = HexColor("#EEF8F2")
INK = HexColor("#1C2733")
MID = HexColor("#5D6975")
LIGHT_LINE = HexColor("#CBD4DD")
PALE = HexColor("#F3F7FA")
VERMILION = HexColor("#D64B2A")

PAGE_W = 7.20 * inch
PAGE_H = 2.88 * inch
XMAX = 11.85
YMAX = 4.78
SX = PAGE_W / XMAX
SY = PAGE_H / YMAX


def xp(x: float) -> float:
    return x * SX


def yp(y: float) -> float:
    return y * SY



def _find_fonts():
    """Locate a regular/bold sans pair across platforms; None falls back to Helvetica."""
    import os as _os
    candidates = [
        (r"C:\Windows\Fonts\arial.ttf", r"C:\Windows\Fonts\arialbd.ttf"),
        ("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
         "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"),
        ("/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
         "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf"),
        ("/System/Library/Fonts/Supplemental/Arial.ttf",
         "/System/Library/Fonts/Supplemental/Arial Bold.ttf"),
    ]
    env_r, env_b = _os.environ.get("MDD_FC_FONT_REGULAR"), _os.environ.get("MDD_FC_FONT_BOLD")
    if env_r and env_b:
        candidates.insert(0, (env_r, env_b))
    for r, b in candidates:
        if _os.path.exists(r) and _os.path.exists(b):
            return Path(r), Path(b)
    return None, None

def register_fonts():
    regular, bold = _find_fonts()
    if regular is None or bold is None:
        return "Helvetica", "Helvetica-Bold"
    if regular.exists() and bold.exists():
        pdfmetrics.registerFont(TTFont("FigureSans", str(regular)))
        pdfmetrics.registerFont(TTFont("FigureSans-Bold", str(bold)))
        return "FigureSans", "FigureSans-Bold"
    return "Helvetica", "Helvetica-Bold"


REGULAR, BOLD = register_fonts()


def set_stroke(c: canvas.Canvas, color, width=0.8, dash=None):
    c.setStrokeColor(color)
    c.setLineWidth(width)
    c.setDash(dash or [])


def round_box(c: canvas.Canvas, x, y, w, h, edge, face, radius=0.10, width=0.9):
    c.setStrokeColor(edge)
    c.setFillColor(face)
    c.setLineWidth(width)
    c.roundRect(xp(x), yp(y), xp(w), yp(h), min(xp(radius), yp(radius)), stroke=1, fill=1)


def text(c: canvas.Canvas, x, y, value, size=6, color=INK, font=REGULAR, align="left"):
    c.setFont(font, size)
    c.setFillColor(color)
    if align == "center":
        c.drawCentredString(xp(x), yp(y), value)
    elif align == "right":
        c.drawRightString(xp(x), yp(y), value)
    else:
        c.drawString(xp(x), yp(y), value)


def arrow(c: canvas.Canvas, x1, y1, x2, y2, color=INK, width=0.8, head=0.08):
    dx, dy = x2 - x1, y2 - y1
    length = math.hypot(dx, dy)
    ux, uy = dx / length, dy / length
    px0, py0 = -uy, ux
    set_stroke(c, color, width)
    c.line(xp(x1), yp(y1), xp(x2 - head * ux), yp(y2 - head * uy))
    c.setFillColor(color)
    c.setStrokeColor(color)
    p = c.beginPath()
    p.moveTo(xp(x2), yp(y2))
    p.lineTo(xp(x2 - head * ux + head * 0.55 * px0), yp(y2 - head * uy + head * 0.55 * py0))
    p.lineTo(xp(x2 - head * ux - head * 0.55 * px0), yp(y2 - head * uy - head * 0.55 * py0))
    p.close()
    c.drawPath(p, stroke=0, fill=1)


def card(c: canvas.Canvas, x, title, number, edge, face):
    y, w, h = 1.20, 1.76, 3.02
    round_box(c, x, y, w, h, edge, face, radius=0.12, width=0.9)
    round_box(c, x + 0.10, y + h - 0.36, 0.30, 0.24, edge, edge, radius=0.06, width=0.5)
    text(c, x + 0.25, y + h - 0.305, str(number), 6.0, white, BOLD, "center")
    # Title width in canvas points, so a long heading cannot overrun its card.
    avail = xp(w - 0.48 - 0.12)
    if "\n" in title:
        first, second = title.split("\n", 1)
        size = fit_size(max(first, second, key=len), 5.4, avail)
        text(c, x + 0.48, y + h - 0.245, first, size, INK, BOLD)
        text(c, x + 0.48, y + h - 0.445, second, size, INK, BOLD)
    else:
        text(c, x + 0.48, y + h - 0.305, title, fit_size(title, 6.3, avail), INK, BOLD)


def fit_size(value: str, size: float, avail: float, floor: float = 4.6) -> float:
    while size > floor and pdfmetrics.stringWidth(value, BOLD, size) > avail:
        size -= 0.1
    return size


def line_points(c, points, color, width=0.8, dash=None):
    set_stroke(c, color, width, dash)
    path = c.beginPath()
    path.moveTo(xp(points[0][0]), yp(points[0][1]))
    for x, y in points[1:]:
        path.lineTo(xp(x), yp(y))
    c.drawPath(path, stroke=1, fill=0)


def timeseries_icon(c: canvas.Canvas, x, y):
    set_stroke(c, MID, 0.45)
    c.line(xp(x), yp(y), xp(x), yp(y + 1.08))
    c.line(xp(x), yp(y), xp(x + 1.34), yp(y))
    ts = np.linspace(0, 1.30, 90)
    for baseline, color, amp, phase in [
        (0.78, BLUE, 0.07, 0.00),
        (0.51, ORANGE, 0.06, 0.55),
        (0.24, GREEN, 0.055, 1.20),
    ]:
        ys = baseline + amp * (
            np.sin(2 * np.pi * (1.8 * ts + phase))
            + 0.45 * np.sin(2 * np.pi * (4.1 * ts + 0.2 + phase))
        )
        line_points(c, [(x + 0.03 + a, y + b) for a, b in zip(ts, ys)], color, 0.75)
    text(c, x + 1.32, y - 0.14, "t", 5.0, MID, REGULAR, "right")


def blend(a: Color, b: Color, t: float):
    return Color(
        a.red * (1 - t) + b.red * t,
        a.green * (1 - t) + b.green * t,
        a.blue * (1 - t) + b.blue * t,
    )


def matrix_spectrum_icon(c: canvas.Canvas, x, y):
    vals = np.array(
        [
            [1.0, 0.7, -0.3, 0.1, -0.5, 0.4],
            [0.7, 1.0, 0.4, -0.2, -0.4, 0.2],
            [-0.3, 0.4, 1.0, 0.6, 0.1, -0.2],
            [0.1, -0.2, 0.6, 1.0, 0.5, -0.3],
            [-0.5, -0.4, 0.1, 0.5, 1.0, 0.6],
            [0.4, 0.2, -0.2, -0.3, 0.6, 1.0],
        ]
    )
    cell = 0.145
    for i in range(6):
        for j in range(6):
            v = vals[i, j]
            fill = blend(white, ORANGE if v >= 0 else BLUE, abs(v) * 0.85)
            c.setFillColor(fill)
            c.setStrokeColor(white)
            c.setLineWidth(0.2)
            c.rect(xp(x + j * cell), yp(y + (5 - i) * cell), xp(cell), yp(cell), stroke=1, fill=1)
    set_stroke(c, MID, 0.45)
    c.rect(xp(x), yp(y), xp(6 * cell), yp(6 * cell), stroke=1, fill=0)
    sx, sy = x + 0.98, y + 0.03
    c.line(xp(sx), yp(sy), xp(sx), yp(sy + 0.76))
    c.line(xp(sx), yp(sy), xp(sx + 0.34), yp(sy))
    eig = np.array([0.72, 0.42, 0.25, 0.14, 0.08, 0.04])
    xx = np.linspace(0.02, 0.31, len(eig))
    line_points(c, [(sx + a, sy + b) for a, b in zip(xx, eig)], NAVY, 0.75)
    c.setFillColor(NAVY)
    for a, b in zip(xx, eig):
        c.circle(xp(sx + a), yp(sy + b), 1.15, stroke=0, fill=1)


def surrogate_icon(c: canvas.Canvas, x, y):
    ts = np.linspace(0, 1.22, 100)
    original = 0.87 + 0.09 * np.sin(2 * np.pi * 2.0 * ts) + 0.04 * np.sin(2 * np.pi * 5.2 * ts)
    surrogate = 0.25 + 0.09 * np.sin(2 * np.pi * 2.0 * ts + 1.1) + 0.04 * np.sin(
        2 * np.pi * 5.2 * ts - 0.8
    )
    line_points(c, [(x + a, y + b) for a, b in zip(ts, original)], BLUE, 0.75)
    line_points(c, [(x + a, y + b) for a, b in zip(ts, surrogate)], ORANGE, 0.75)
    set_stroke(c, MID, 0.55)
    c.arc(xp(x + 0.39), yp(y + 0.34), xp(x + 0.83), yp(y + 0.78), startAng=28, extent=285)
    arrow(c, x + 0.77, y + 0.72, x + 0.84, y + 0.66, MID, 0.5, 0.055)
    text(c, x + 0.61, y + 0.54, "FFT", 5.0, INK, BOLD, "center")
    for k, color in enumerate([BLUE, ORANGE, GREEN, VERMILION]):
        angle = 2 * math.pi * k / 4 + 0.25
        c.setFillColor(color)
        c.circle(
            xp(x + 0.61 + 0.24 * math.cos(angle)),
            yp(y + 0.56 + 0.24 * math.sin(angle)),
            1.35,
            stroke=0,
            fill=1,
        )


def spectra_icon(c: canvas.Canvas, x, y):
    set_stroke(c, MID, 0.45)
    c.line(xp(x), yp(y), xp(x), yp(y + 1.02))
    c.line(xp(x), yp(y), xp(x + 1.28), yp(y))
    xx = np.linspace(0.04, 1.18, 75)
    for k in range(5):
        curve = 0.13 + 0.75 * np.exp(-2.0 * xx) + 0.055 * k + 0.012 * np.sin(7 * xx + k)
        line_points(
            c,
            [(x + a, y + b) for a, b in zip(xx, curve)],
            ORANGE if k == 4 else MID,
            0.70 if k == 4 else 0.55,
        )
    text(c, x + 1.25, y - 0.14, "i", 5.0, MID, REGULAR, "right")
    text(c, x + 1.13, y + 0.83, "x B", 5.0, ORANGE, BOLD, "right")


def threshold_icon(c: canvas.Canvas, x, y):
    set_stroke(c, MID, 0.45)
    c.line(xp(x), yp(y), xp(x), yp(y + 1.02))
    c.line(xp(x), yp(y), xp(x + 1.28), yp(y))
    xx = np.linspace(0.02, 1.18, 120)
    density = 0.86 * np.exp(-((xx - 0.42) / 0.22) ** 2)
    path = c.beginPath()
    path.moveTo(xp(x + xx[0]), yp(y))
    for a, b in zip(xx, density):
        path.lineTo(xp(x + a), yp(y + b))
    path.lineTo(xp(x + xx[-1]), yp(y))
    path.close()
    c.setFillColor(HexColor("#DDE3E8"))
    c.setStrokeColor(INK)
    c.setLineWidth(0.65)
    c.drawPath(path, stroke=1, fill=1)
    naive_x, corr_x = x + 0.78, x + 1.02
    set_stroke(c, MID, 0.65, [1.4, 1.4])
    c.line(xp(naive_x), yp(y), xp(naive_x), yp(y + 0.71))
    set_stroke(c, ORANGE, 0.85)
    c.line(xp(corr_x), yp(y), xp(corr_x), yp(y + 0.85))
    text(c, naive_x - 0.05, y - 0.14, "naive", 4.6, MID, REGULAR, "center")
    text(c, corr_x + 0.06, y - 0.14, "corr.", 4.6, ORANGE, REGULAR, "center")


def modes_icon(c: canvas.Canvas, x, y):
    set_stroke(c, MID, 0.45)
    c.line(xp(x), yp(y), xp(x), yp(y + 1.03))
    c.line(xp(x), yp(y), xp(x + 1.28), yp(y))
    vals = np.array([0.92, 0.79, 0.66, 0.54, 0.40, 0.29, 0.19])
    xx = np.linspace(0.14, 1.14, len(vals))
    threshold = 0.46
    set_stroke(c, GREEN, 0.7, [2.0, 1.6])
    c.line(xp(x + 0.02), yp(y + threshold), xp(x + 1.24), yp(y + threshold))
    for px0, val in zip(xx, vals):
        color = GREEN if val > threshold else INK
        set_stroke(c, color, 0.65)
        c.line(xp(x + px0), yp(y), xp(x + px0), yp(y + val))
        c.setFillColor(color)
        c.circle(xp(x + px0), yp(y + val), 1.8, stroke=0, fill=1)
    # Sits above the stems rather than on the threshold line, which would
    # collide with the markers; the short dash keeps it readable as a key.
    label = "corrected edge"
    label_w = pdfmetrics.stringWidth(label, REGULAR, 4.8) / SX
    text(c, x + 1.26, y + 1.08, label, 4.8, GREEN, REGULAR, "right")
    key_right = x + 1.26 - label_w - 0.06
    set_stroke(c, GREEN, 0.7, [2.0, 1.6])
    c.line(xp(key_right - 0.20), yp(y + 1.115), xp(key_right), yp(y + 1.115))
    set_stroke(c, INK, 0.8, None)


def evaluation_ribbon(c: canvas.Canvas):
    x, y, w, h = 0.15, 0.18, 11.55, 0.72
    round_box(c, x, y, w, h, NAVY, PALE, radius=0.10, width=0.75)
    text(c, x + 0.17, y + 0.47, "EVALUATION", 5.8, NAVY, BOLD)
    text(c, x + 0.17, y + 0.20, "separate from estimator", 4.8, MID)
    divider1, divider2 = x + 1.38, x + 7.91
    set_stroke(c, LIGHT_LINE, 0.55)
    c.line(xp(divider1), yp(y + 0.12), xp(divider1), yp(y + h - 0.12))
    c.line(xp(divider2), yp(y + 0.12), xp(divider2), yp(y + h - 0.12))
    text(
        c,
        divider1 + 0.14,
        y + 0.47,
        "NULL CONTROLS  |  PLANTED RANK  |  EFFECTIVE DOF  |  SCAN LENGTH",
        5.2,
        INK,
        BOLD,
    )
    text(c, divider1 + 0.14, y + 0.20, "site / diagnosis / motion", 5.0, MID)
    text(c, divider2 + 0.14, y + 0.47, "EXTERNAL  ABIDE-I directional comparison", 5.0, GREEN, BOLD)
    text(c, divider2 + 0.14, y + 0.20, "SECONDARY  untrained GNN probe (not a classifier)", 4.7, MID)


def build(output_pdf: Path):
    output_pdf.parent.mkdir(parents=True, exist_ok=True)
    c = canvas.Canvas(str(output_pdf), pagesize=(PAGE_W, PAGE_H), pageCompression=1)
    c.setTitle("Autocorrelation-aware resolvable graph-spectral dimensionality pipeline")
    c.setAuthor("Pavithra N. and Jaisankar N.")
    c.setSubject("Original vector overview diagram for IEEE Access manuscript")

    text(c, 0.15, 4.62, "EMPIRICAL INPUT", 5.2, BLUE, BOLD)
    set_stroke(c, BLUE, 0.75)
    c.line(xp(0.15), yp(4.52), xp(3.86), yp(4.52))
    text(c, 4.05, 4.62, "AUTOCORRELATION-AWARE SURROGATE CORE", 5.2, ORANGE, BOLD)
    set_stroke(c, ORANGE, 0.75)
    c.line(xp(4.05), yp(4.52), xp(9.69), yp(4.52))
    text(c, 9.90, 4.62, "OUTPUT", 5.2, GREEN, BOLD)
    set_stroke(c, GREEN, 0.75)
    c.line(xp(9.90), yp(4.52), xp(11.70), yp(4.52))

    xs = [0.15, 2.10, 4.05, 6.00, 7.95, 9.90]
    titles = [
        "ROI time series",
        "FC construction",
        "Phase-randomized\nsurrogate null",
        "Surrogate spectra",
        "Corrected edge",
        "Resolvable modes",
    ]
    edges = [BLUE, BLUE, ORANGE, ORANGE, ORANGE, GREEN]
    faces = [BLUE_PALE, BLUE_PALE, ORANGE_PALE, ORANGE_PALE, ORANGE_PALE, GREEN_PALE]
    for idx, (x, title_value, edge, face) in enumerate(zip(xs, titles, edges, faces), 1):
        card(c, x, title_value, idx, edge, face)
    for left, right in zip(xs[:-1], xs[1:]):
        arrow(c, left + 1.76, 2.70, right, 2.70)

    # The surrogate null is built from the ROI time series, not from the FC
    # matrix: route that branch explicitly beneath card 2.
    branch_y = 1.04
    src_x, dst_x = xs[0] + 0.88, xs[2] + 0.88
    set_stroke(c, BLUE, 0.7)
    c.line(xp(src_x), yp(1.20), xp(src_x), yp(branch_y))
    c.line(xp(src_x), yp(branch_y), xp(dst_x), yp(branch_y))
    arrow(c, dst_x, branch_y, dst_x, 1.20, BLUE, 0.7, 0.07)

    # Stage 6 compares the empirical spectrum against the corrected edge.
    top_y = 4.36
    emp_x, cmp_x = xs[1] + 0.88, xs[5] + 0.88
    set_stroke(c, NAVY, 0.7)
    c.line(xp(emp_x), yp(4.22), xp(emp_x), yp(top_y))
    c.line(xp(emp_x), yp(top_y), xp(cmp_x), yp(top_y))
    arrow(c, cmp_x, top_y, cmp_x, 4.22, NAVY, 0.7, 0.07)

    timeseries_icon(c, xs[0] + 0.20, 2.43)
    text(c, xs[0] + 0.88, 2.05, "X  (T x N)", 6.0, INK, BOLD, "center")
    text(c, xs[0] + 0.88, 1.73, "participant-level BOLD", 5.4, MID, REGULAR, "center")

    matrix_spectrum_icon(c, xs[1] + 0.20, 2.44)
    text(c, xs[1] + 0.88, 2.05, "z-score  |  Pearson FC", 5.35, INK, BOLD, "center")
    text(c, xs[1] + 0.88, 1.70, "empirical eigenspectrum", 5.3, MID, REGULAR, "center")

    surrogate_icon(c, xs[2] + 0.27, 2.39)
    text(c, xs[2] + 0.88, 2.05, "independent ROI phases", 5.25, INK, BOLD, "center")
    text(c, xs[2] + 0.88, 1.75, "preserve autocorrelation", 5.05, MID, REGULAR, "center")
    text(c, xs[2] + 0.88, 1.48, "break coupling  |  B = 100", 4.9, MID, REGULAR, "center")

    spectra_icon(c, xs[3] + 0.23, 2.41)
    text(c, xs[3] + 0.88, 2.05, "B surrogate FC spectra", 5.25, INK, BOLD, "center")
    text(c, xs[3] + 0.88, 1.70, "pool all eigenvalues", 5.2, MID, REGULAR, "center")

    threshold_icon(c, xs[4] + 0.23, 2.40)
    text(c, xs[4] + 0.88, 2.05, "pooled 99th percentile", 5.25, INK, BOLD, "center")
    text(c, xs[4] + 0.88, 1.74, "corrected λ+ = Q0.99", 5.5, ORANGE, BOLD, "center")
    text(c, xs[4] + 0.88, 1.46, "naive MP: reference", 5.0, MID, REGULAR, "center")

    modes_icon(c, xs[5] + 0.23, 2.40)
    text(c, xs[5] + 0.88, 2.05, "compare empirical spectrum", 5.0, INK, BOLD, "center")
    text(c, xs[5] + 0.88, 1.74, "Kcorr = modes above edge", 5.25, GREEN, BOLD, "center")
    text(c, xs[5] + 0.88, 1.46, "null-dependent count", 5.1, MID, REGULAR, "center")

    evaluation_ribbon(c)
    arrow(c, xs[5] + 0.88, 1.20, xs[5] + 0.88, 0.90, GREEN, 0.7, 0.07)

    c.showPage()
    c.save()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-pdf", required=True, type=Path)
    args = parser.parse_args()
    build(args.output_pdf.resolve())


if __name__ == "__main__":
    main()
