#!/usr/bin/env python3
"""Regenerate current Figures 4 and 6 from locked display values.

The script fixes label/legend collisions without rerunning any analysis.
Outputs are original vector PDFs drawn with ReportLab.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

from reportlab.lib.colors import HexColor, white
from reportlab.lib.units import inch
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas


INK = HexColor("#27313B")
GREY = HexColor("#697684")
GRID = HexColor("#D7DEE5")
ORANGE = HexColor("#E68626")
ORANGE_LIGHT = HexColor("#F2B66F")
TEAL = HexColor("#2B9A83")
TEAL_LIGHT = HexColor("#64B9A6")
NAVY = HexColor("#587693")
NAVY_LIGHT = HexColor("#829CB5")
PALE = HexColor("#F7F9FB")


def register_fonts():
    """Locate a regular/bold sans pair, falling back to PDF base fonts."""
    import os

    candidates = [
        (r"C:\Windows\Fonts\arial.ttf", r"C:\Windows\Fonts\arialbd.ttf"),
        (
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        ),
        (
            "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
            "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
        ),
        (
            "/System/Library/Fonts/Supplemental/Arial.ttf",
            "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
        ),
    ]
    env_regular = os.environ.get("MDD_FC_FONT_REGULAR")
    env_bold = os.environ.get("MDD_FC_FONT_BOLD")
    if env_regular and env_bold:
        candidates.insert(0, (env_regular, env_bold))
    for regular_value, bold_value in candidates:
        regular, bold = Path(regular_value), Path(bold_value)
        if regular.exists() and bold.exists():
            pdfmetrics.registerFont(TTFont("FigureSans", str(regular)))
            pdfmetrics.registerFont(TTFont("FigureSans-Bold", str(bold)))
            return "FigureSans", "FigureSans-Bold"
    return "Helvetica", "Helvetica-Bold"


REGULAR, BOLD = register_fonts()


def text(c, x, y, value, size=7, color=INK, font=REGULAR, align="left"):
    c.setFont(font, size)
    c.setFillColor(color)
    if align == "center":
        c.drawCentredString(x, y, value)
    elif align == "right":
        c.drawRightString(x, y, value)
    else:
        c.drawString(x, y, value)


def rotated_text(c, x, y, value, size=7, color=INK, font=REGULAR):
    c.saveState()
    c.translate(x, y)
    c.rotate(90)
    text(c, 0, 0, value, size, color, font, "center")
    c.restoreState()


def line(c, x1, y1, x2, y2, color=INK, width=0.8, dash=None):
    c.setStrokeColor(color)
    c.setLineWidth(width)
    c.setDash(dash or [])
    c.line(x1, y1, x2, y2)
    c.setDash([])


def marker(c, x, y, shape, color, radius=2.2, filled=True, outline=None):
    outline = outline or color
    c.setStrokeColor(outline)
    c.setFillColor(color if filled else white)
    c.setLineWidth(0.75)
    if shape == "square":
        c.rect(x - radius, y - radius, 2 * radius, 2 * radius, stroke=1, fill=1)
    else:
        c.circle(x, y, radius, stroke=1, fill=1)


def errorbar(c, x, y, low, high, color, cap=3.0):
    line(c, x, low, x, high, color, 0.9)
    line(c, x - cap, low, x + cap, low, color, 0.9)
    line(c, x - cap, high, x + cap, high, color, 0.9)


def draw_log_tick(c, x, y, exponent):
    # Right-align the whole "10^e" label so that neither the mantissa nor the
    # exponent can run into the tick mark or the axis spine.
    c.setFillColor(INK)
    label = str(exponent)
    exp_w = pdfmetrics.stringWidth(label, REGULAR, 4.6)
    right = x - 5.5
    c.setFont(REGULAR, 4.6)
    c.drawRightString(right, y + 1.4, label)
    c.setFont(REGULAR, 6.3)
    c.drawRightString(right - exp_w - 0.6, y - 2, "10")


def figure4(input_dir: Path, output_dir: Path):
    rows = []
    with (input_dir / "fig04_representative_spectrum.csv").open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            rows.append(row)
    ranks = [int(row["rank"]) for row in rows]
    eig = [float(row["eigenvalue"]) for row in rows]
    naive = float(rows[0]["naive_edge"])
    corrected = float(rows[0]["corrected_edge99"])
    above = [value > corrected for value in eig]

    width, height = 3.46 * inch, 3.04 * inch
    out = output_dir / "Fig04_representative_eigenspectrum.pdf"
    c = canvas.Canvas(str(out), pagesize=(width, height), pageCompression=1)
    c.setTitle("Representative FC eigenspectrum")
    c.setSubject("Locked representative participant; vector redraw without analysis rerun")

    left, right, bottom, top = 43, width - 8, 32, height - 48
    plot_w, plot_h = right - left, top - bottom
    log_min, log_max = -17.5, 2.0

    def xmap(value):
        return left + (value - 1) / (116 - 1) * plot_w

    def ymap(value):
        value = max(value, 10 ** log_min)
        return bottom + (math.log10(value) - log_min) / (log_max - log_min) * plot_h

    for exponent in [1, -2, -5, -8, -11, -14, -17]:
        yy = bottom + (exponent - log_min) / (log_max - log_min) * plot_h
        line(c, left, yy, right, yy, GRID, 0.35)
        line(c, left - 3, yy, left, yy, INK, 0.65)
        draw_log_tick(c, left, yy, exponent)
    for tick in [1, 20, 40, 60, 80, 100, 116]:
        xx = xmap(tick)
        line(c, xx, bottom, xx, bottom - 3, INK, 0.65)
        text(c, xx, bottom - 13, str(tick), 6.2, INK, REGULAR, "center")
    line(c, left, bottom, right, bottom, INK, 0.85)
    line(c, left, bottom, left, top, INK, 0.85)

    naive_y = ymap(naive)
    corrected_y = ymap(corrected)
    line(c, left, naive_y, right, naive_y, ORANGE, 1.15, [4, 2])
    line(c, left, corrected_y, right, corrected_y, TEAL, 1.15, [5, 2, 1, 2])

    for rank, value, is_above in zip(ranks, eig, above):
        marker(c, xmap(rank), ymap(value), "square" if is_above else "circle", TEAL if is_above else GREY,
               2.0 if is_above else 1.45, is_above, GREY if not is_above else TEAL)

    box_x, box_y, box_w, box_h = left, height - 41, right - left, 34
    c.setFillColor(PALE)
    c.setStrokeColor(GRID)
    c.setLineWidth(0.45)
    c.roundRect(box_x, box_y, box_w, box_h, 3, stroke=1, fill=1)
    line(c, box_x + 7, box_y + 24, box_x + 25, box_y + 24, TEAL, 1.1, [5, 2, 1, 2])
    text(c, box_x + 30, box_y + 21, f"Pooled Q0.99 threshold = {corrected:.2f}", 5.8, INK)
    line(c, box_x + 7, box_y + 14, box_x + 25, box_y + 14, ORANGE, 1.1, [4, 2])
    text(c, box_x + 30, box_y + 11, f"MP upper edge = {naive:.2f}", 5.8, INK)
    marker(c, box_x + 16, box_y + 5, "square", TEAL, 1.8, True)
    text(c, box_x + 30, box_y + 2, f"{sum(above)} modes above threshold", 5.8, INK)

    text(c, (left + right) / 2, 6, "Eigenvalue rank", 7.0, INK, REGULAR, "center")
    rotated_text(c, 12, (bottom + top) / 2, "Eigenvalue (log scale)", 7.0)
    c.showPage()
    c.save()


def draw_linear_axes(c, x, y, w, h, xmin, xmax, ymin, ymax, xticks, yticks, xlabels=None):
    def xmap(value):
        return x + (value - xmin) / (xmax - xmin) * w

    def ymap(value):
        return y + (value - ymin) / (ymax - ymin) * h

    for tick in yticks:
        yy = ymap(tick)
        line(c, x, yy, x + w, yy, GRID, 0.35)
        line(c, x - 3, yy, x, yy, INK, 0.65)
        text(c, x - 6, yy - 2, f"{tick:g}", 6.0, INK, REGULAR, "right")
    for idx, tick in enumerate(xticks):
        xx = xmap(tick)
        line(c, xx, y, xx, y - 3, INK, 0.65)
        label = xlabels[idx] if xlabels else f"{tick:g}"
        text(c, xx, y - 13, label, 6.0, INK, REGULAR, "center")
    line(c, x, y, x + w, y, INK, 0.85)
    line(c, x, y, x, y + h, INK, 0.85)
    return xmap, ymap


def legend_line(c, x, y, color, shape, label, dash=None):
    line(c, x, y, x + 16, y, color, 1.2, dash)
    marker(c, x + 8, y, shape, color, 2.0, True)
    text(c, x + 21, y - 2.2, label, 5.8, INK)


def figure6(input_dir: Path, output_dir: Path):
    values = json.loads((input_dir / "fig06_locked_plot_values.json").read_text(encoding="utf-8"))
    pa, pb, pc = values["panel_a"], values["panel_b"], values["panel_c"]

    width, height = 7.25 * inch, 2.55 * inch
    out = output_dir / "Fig06_simulation_calibration_rank_recovery.pdf"
    c = canvas.Canvas(str(out), pagesize=(width, height), pageCompression=1)
    c.setTitle("Simulation specificity, rank recovery, and surrogate-count stability")
    c.setSubject("Locked R=100 display values; vector redraw without analysis rerun")

    bottom, plot_h = 35, 101
    panel_x = [44, 214, 377]
    panel_w = [126, 109, 132]
    titles = [
        "Autocorrelation specificity",
        "Planted-rank recovery",
        "Stability in B (AR(1) null)",
    ]
    for idx, (x, title_value) in enumerate(zip(panel_x, titles)):
        text(c, x - 24, height - 18, "ABC"[idx], 10, INK, BOLD)
        text(c, x + panel_w[idx] / 2, height - 19, title_value, 7.2, INK, BOLD, "center")

    # Panel A
    x0, y0 = draw_linear_axes(
        c, panel_x[0], bottom, panel_w[0], plot_h,
        -0.05, 0.85, -0.5, 13.5, [0.0, 0.4, 0.6, 0.8], [0, 4, 8, 12]
    )
    for series, sd, color, shape, dash in [
        (pa["naive_mean"], pa["naive_sd"], ORANGE, "circle", None),
        (pa["corrected_mean"], pa["corrected_sd"], TEAL, "square", [4, 2]),
    ]:
        coords = [(x0(rho), y0(mean)) for rho, mean in zip(pa["rho"], series)]
        for (xa, ya), (xb, yb) in zip(coords[:-1], coords[1:]):
            line(c, xa, ya, xb, yb, color, 1.35, dash)
        for rho, mean, spread in zip(pa["rho"], series, sd):
            xx, yy = x0(rho), y0(mean)
            errorbar(c, xx, yy, y0(mean - spread), y0(mean + spread), color)
            marker(c, xx, yy, shape, color, 2.4, True)
    legend_line(c, panel_x[0] + 8, bottom + plot_h - 10, ORANGE, "circle", "Naive MP")
    legend_line(c, panel_x[0] + 8, bottom + plot_h - 22, TEAL, "square", "Pooled Q0.99", [4, 2])
    text(c, panel_x[0] + panel_w[0] / 2, 7, "AR(1) autocorrelation rho", 6.5, INK, REGULAR, "center")
    rotated_text(c, 11, bottom + plot_h / 2, "False-positive mode count", 6.6)

    # Panel B
    x1, y1 = draw_linear_axes(
        c, panel_x[1], bottom, panel_w[1], plot_h,
        -0.55, 1.55, 0, 10.5, [0, 1], [0, 2, 4, 6, 8, 10], ["k = 3", "k = 5"]
    )
    bar_width = 0.23
    for group, planted in enumerate(pb["planted_rank"]):
        for offset, value, spread, fill, edge in [
            (-bar_width, planted, 0, NAVY_LIGHT, NAVY),
            (0, pb["corrected_mean"][group], pb["corrected_sd"][group], TEAL_LIGHT, TEAL),
            (bar_width, pb["naive_mean"][group], pb["naive_sd"][group], ORANGE_LIGHT, ORANGE),
        ]:
            left = x1(group + offset - 0.10)
            right = x1(group + offset + 0.10)
            c.setFillColor(fill)
            c.setStrokeColor(edge)
            c.setLineWidth(0.55)
            c.rect(left, bottom, right - left, y1(value) - bottom, stroke=1, fill=1)
            if spread:
                errorbar(c, (left + right) / 2, y1(value), y1(value - spread), y1(value + spread), edge)
    legend_y = bottom + plot_h - 8
    for lx, fill, edge, label in [
        (panel_x[1] + 3, NAVY_LIGHT, NAVY, "True"),
        (panel_x[1] + 38, TEAL_LIGHT, TEAL, "Corrected"),
        (panel_x[1] + 85, ORANGE_LIGHT, ORANGE, "Naive"),
    ]:
        c.setFillColor(fill)
        c.setStrokeColor(edge)
        c.rect(lx, legend_y - 3, 7, 7, stroke=1, fill=1)
        text(c, lx + 10, legend_y - 2, label, 5.2, INK)
    rotated_text(c, 188, bottom + plot_h / 2, "Estimated modes", 6.6)

    # Panel C
    x2, y2 = draw_linear_axes(
        c, panel_x[2], bottom, panel_w[2], plot_h,
        10, 210, -0.5, 10.5, [20, 50, 100, 200], [0, 2, 4, 6, 8, 10]
    )
    for series, sd, color, shape, dash in [
        (pc["naive_mean"], pc["naive_sd"], ORANGE, "circle", None),
        (pc["corrected_mean"], pc["corrected_sd"], TEAL, "square", [4, 2]),
    ]:
        coords = [(x2(bval), y2(mean)) for bval, mean in zip(pc["B"], series)]
        for (xa, ya), (xb, yb) in zip(coords[:-1], coords[1:]):
            line(c, xa, ya, xb, yb, color, 1.35, dash)
        for bval, mean, spread in zip(pc["B"], series, sd):
            xx, yy = x2(bval), y2(mean)
            errorbar(c, xx, yy, y2(mean - spread), y2(mean + spread), color)
            marker(c, xx, yy, shape, color, 2.4, True)
    legend_line(c, panel_x[2] + 10, bottom + 58, ORANGE, "circle", "Naive")
    legend_line(c, panel_x[2] + 10, bottom + 45, TEAL, "square", "Corrected", [4, 2])
    text(c, panel_x[2] + panel_w[2] / 2, 7, "Number of surrogates B", 6.5, INK, REGULAR, "center")
    rotated_text(c, 351, bottom + plot_h / 2, "Estimated modes", 6.6)

    c.showPage()
    c.save()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    figure4(args.input_dir.resolve(), args.output_dir.resolve())
    figure6(args.input_dir.resolve(), args.output_dir.resolve())


if __name__ == "__main__":
    main()
