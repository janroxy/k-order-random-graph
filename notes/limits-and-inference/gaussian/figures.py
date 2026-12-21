"""Small-multiple QQ plots and log-log errors, drawn directly with Pillow."""
from functools import lru_cache
from math import ceil, floor, log2, log10

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.special import ndtr

from sampler import HERE
from simulate import Case

INK = "#13324B"
MUTED = "#496378"
LINE = "#CBD8E0"
BG = "#F4F8FA"
BLUE = "#1263B0"
ORANGE = "#CB4800"
TEAL = "#00796E"
VIOLET = "#7949AC"


@lru_cache(None)
def font(size, bold):
    return ImageFont.truetype("DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf", size)


def label(d, xy, s, size=22, color=INK, bold=False, anchor="lm"):
    d.text(xy, s, fill=color, font=font(size, bold), anchor=anchor)


def marker(d, x, y, color, radius=4):
    d.ellipse((x-radius, y-radius, x+radius, y+radius), fill=color)


def qq_panel(qq, family, rho):
    fixed = family == "fixed"
    values = [-2, -1, 0, 1, 2] if fixed else [4, 8, 16]
    width, height = 1660, 280+len(values)*295
    image = Image.new("RGB", (width, height), "white")
    d = ImageDraw.Draw(image)
    name = "Fixed wedge coefficients" if fixed else "Local alternatives   β = −c / √n"
    label(d, (48, 52), name+f"      ρ = {rho}", 37, bold=True)
    label(d, (48, 107), "Normal QQ plots", 23, MUTED, True)
    label(d, (322, 107), "●   √n (s² / (nq) − τ) / (√2 τ)", 23, BLUE, True)
    label(d, (790, 107), "●   Z_W − Δₙ", 23, ORANGE, True)
    label(d, (1070, 107), "━   Unit normal reference", 23, MUTED)
    for col, n in enumerate((100, 200, 400, 800)):
        cx = 321+col*370
        label(d, (cx, 168), f"n = {n}", 25, INK, True, "mm")
        for i, value in enumerate(values):
            cy = 331+295*i
            if col == 0:
                header = f"β = {value}" if fixed else f"c = {value}"
                label(d, (110, cy), header, 23, INK, True, "rm")
            d.rectangle((cx-155, cy-125, cx+155, cy+125), fill=BG)
            for tick in (-4, -2, 0, 2, 4):
                yy = cy-20*tick
                d.line((cx-155, yy, cx+155, yy), fill=LINE)
                if col == 0:
                    label(d, (cx-163, yy), str(tick), 16, MUTED, anchor="rm")
            for tick in (-2, 0, 2):
                xx = cx+60*tick
                d.line((xx, cy-125, xx, cy+125), fill=LINE)
                label(d, (xx, cy+142), str(tick), 17, MUTED, anchor="mm")
            d.line((cx-150, cy+50, cx+150, cy-50), fill=MUTED, width=3)
            case = Case(family, n, rho, "P3", value)
            if case not in qq:
                label(d, (cx, cy), "Discarded", 19, ORANGE, True, "mm")
                continue
            x = np.linspace(-2.5, 2.5, 41)
            for sample, color, radius in zip(qq[case], (BLUE, ORANGE), (4, 2)):
                for a, b in zip(x, np.quantile(sample, ndtr(x))):
                    marker(d, cx+60*a, cy-20*b, color, radius)
    label(d, (width//2, height-39),
          "Horizontal axis shows standard normal quantiles. Vertical axis shows empirical quantiles.",
          22, MUTED, anchor="mm")
    image.save(HERE / f"qq_{family}_{round(100*rho)}.png")


def log_plot(fits):
    metrics = [("ratio_error", "Absolute error of mean ratio", TEAL),
               ("y_ks", "CLT distance", BLUE), ("z_ks", "Z_W distance, SD 1", ORANGE),
               ("z_ks_alt", "Z_W distance, SD τ", VIOLET)]
    image = Image.new("RGB", (1680, 898), "white")
    d = ImageDraw.Draw(image)
    label(d, (48, 52), "Gaussian approximation errors", 39, bold=True)
    label(d, (48, 106), "Mean across retained settings at each n. Distributional errors use Kolmogorov–Smirnov distance.",
          24, MUTED)
    for left, (_, caption, color) in zip((48, 530, 870, 1255), metrics):
        marker(d, left+5, 162, color, 7)
        label(d, (left+23, 162), caption, 22, color, True)
    ns = (100, 200, 400, 800)
    data = {(r["family"], r["metric"]): [r[f"n{n}"] for n in ns] for r in fits
            if r["group"] == "all" and r["family"] != "cubic" and
            r["metric"] in {m[0] for m in metrics}}
    low = floor(log10(np.min(list(data.values()))))
    high = ceil(log10(np.max(list(data.values()))))
    for j, (family, title) in enumerate([("fixed", "Fixed β"), ("local", "Local alternatives")]):
        x0 = 130+810*j
        x1 = x0+660

        def xp(n):
            return x0+(x1-x0)*log2(n/100)/3

        def yp(y):
            return 756-475*(log10(y)-low)/(high-low)

        label(d, (x0, 230), title, 28, bold=True)
        d.rectangle((x0, 281, x1, 756), fill=BG)
        for k in range(low, high+1):
            for f in (1, 2, 5):
                if k == high and f > 1:
                    continue
                yy = yp(f*10**k)
                d.line((x0, yy, x1, yy), fill=LINE, width=2 if f == 1 else 1)
                label(d, (x0-18, yy), f"{f*10**k:g}", 19, MUTED, anchor="rm")
        for n in ns:
            d.line((xp(n), 281, xp(n), 756), fill=LINE)
            label(d, (xp(n), 790), str(n), 22, MUTED, anchor="mm")
        for metric, _, color in metrics:
            points = [(xp(n), yp(y)) for n, y in zip(ns, data[family, metric])]
            d.line(points, fill=color, width=5)
            for x, y in points:
                marker(d, x, y, color, 8)
    label(d, (840, 854), "Number of vertices n     •     Both axes use logarithmic scales",
          23, MUTED, anchor="mm")
    image.save(HERE / "errors.png")


def edge_plot(hist):
    image = Image.new("RGB", (1620, 1050), "white")
    d = ImageDraw.Draw(image)
    label(d, (50, 56), "Edge counts on the stationarity line", 39, bold=True)
    label(d, (50, 115), "Empirical probability per bin of width 0.25", 24, MUTED)
    for x, name, color in [(890, "A", BLUE), (1030, "B", ORANGE), (1170, "Shared mass", MUTED)]:
        d.rectangle((x, 103, x+25, 127), fill=color)
        label(d, (x+42, 115), name, 23, color, True)
    low = 2*floor(min(r["left"] for r in hist)/2)
    high = 2*ceil(max(r["right"] for r in hist)/2)
    top = .05*ceil(max(max(r["prob_A"], r["prob_B"]) for r in hist)/.05)
    for j, n in enumerate((60, 120, 240, 480)):
        rows = [r for r in hist if r["n"] == n]
        x0, y0 = 112+780*(j%2), 506+407*(j//2)

        def px(x):
            return x0+665*(x-low)/(high-low)

        def py(y):
            return y0-260*y/top

        if not rows:
            label(d, (x0, y0-140), f"n = {n} discarded")
            continue
        overlap = sum(min(r["prob_A"], r["prob_B"]) for r in rows)
        label(d, (x0, y0-308), f"n = {n}", 28, bold=True)
        label(d, (x0+665, y0-308), f"TV   {1-overlap:.3f}", 25, MUTED, True, "rm")
        d.rectangle((x0, py(top), x0+665, y0), fill=BG)
        for y in np.arange(0, top+.01, .05):
            d.line((x0, py(y), x0+665, py(y)), fill=LINE, width=2)
            label(d, (x0-12, py(y)), f"{y:.2f}", 18, MUTED, anchor="rm")
        for x in range(low, high+1, 2):
            label(d, (px(x), y0+26), str(x), 19, MUTED, anchor="mm")
        for r in rows:
            a, b = r["prob_A"], r["prob_B"]
            for mass, color in [(max(a, b), BLUE if a>b else ORANGE), (min(a, b), MUTED)]:
                if mass > 0:
                    d.rectangle((px(r["left"]), py(mass), px(r["right"])-1, y0), fill=color)
    label(d, (810, 1000), "Scaled edge density   n (ρ̂ − ρ*)", 25, INK, anchor="mm")
    image.save(HERE / "edge_count.png")


def draw(qq, fits, hist):
    for family in ("fixed", "local"):
        for rho in (.3, .5):
            qq_panel(qq, family, rho)
    log_plot(fits)
    edge_plot(hist)
