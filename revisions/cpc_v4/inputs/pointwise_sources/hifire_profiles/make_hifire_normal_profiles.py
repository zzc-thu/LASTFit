from __future__ import annotations

import re
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont


RESU_DIR = Path(r"I:\Un_Hifire_fine\RESU")
PVTS_FILE = RESU_DIR / "Result_00000179.pvts"
OUT_FILE = Path("Figure") / "hifire_normal_profiles.png"

STATIONS = [40, 81, 121]
LONG_K = 41
SHORT_K = 1
WALL_J_ZERO_BASED = 0


def parse_pvts(path: Path):
    text = path.read_text(encoding="utf-8", errors="ignore")
    whole = [int(v) for v in re.search(
        r'WholeExtent="\s*(-?\d+)\s+(-?\d+)\s+(-?\d+)\s+(-?\d+)\s+(-?\d+)\s+(-?\d+)',
        text,
    ).groups()]
    pieces = []
    for match in re.finditer(
        r'<Piece\s+Extent=\s*"\s*(-?\d+)\s+(-?\d+)\s+(-?\d+)\s+(-?\d+)\s+(-?\d+)\s+(-?\d+)\s+"\s+Source="([^"]+)"',
        text,
    ):
        values = match.groups()
        pieces.append({"extent": [int(v) for v in values[:6]], "source": values[6]})
    return whole, pieces


def read_vts_piece(path: Path, names: list[str]):
    raw = path.read_bytes()
    marker = b'<AppendedData encoding="raw">_'
    marker_index = raw.find(marker)
    if marker_index < 0:
        raise RuntimeError(f"No appended raw section in {path}")
    base = marker_index + len(marker)
    header = raw[:marker_index].decode("utf-8", errors="ignore")

    extent = [int(v) for v in re.search(
        r'Piece\s+Extent="\s*(-?\d+)\s+(-?\d+)\s+(-?\d+)\s+(-?\d+)\s+(-?\d+)\s+(-?\d+)',
        header,
    ).groups()]
    ni = extent[1] - extent[0] + 1
    nj = extent[3] - extent[2] + 1
    nk = extent[5] - extent[4] + 1
    npts = ni * nj * nk

    point_offset = int(re.search(r'<Points>\s*<DataArray[^>]*offset="\s*(\d+)', header).group(1))
    point_start = base + point_offset + 8
    pts = np.frombuffer(raw, dtype="<f4", count=3 * npts, offset=point_start).reshape((npts, 3))
    data = {
        "X": pts[:, 0].reshape((ni, nj, nk), order="F"),
        "Y": pts[:, 1].reshape((ni, nj, nk), order="F"),
        "Z": pts[:, 2].reshape((ni, nj, nk), order="F"),
    }

    for name in names:
        field_match = re.search(rf'<DataArray[^>]*Name="{name}"[^>]*offset="\s*(\d+)', header)
        if field_match is None:
            raise RuntimeError(f"Field {name} not found in {path}")
        start = base + int(field_match.group(1)) + 8
        vals = np.frombuffer(raw, dtype="<f4", count=npts, offset=start)
        data[name] = vals.reshape((ni, nj, nk), order="F")
    return extent, data


def find_piece(pieces, global_i: int, global_k: int):
    for piece in pieces:
        e = piece["extent"]
        if e[0] <= global_i <= e[1] and e[4] <= global_k <= e[5]:
            return piece
    raise RuntimeError(f"No piece contains i={global_i}, k={global_k}")


def read_profile(whole, pieces, matlab_i: int, matlab_k: int):
    global_i = whole[0] + matlab_i - 1
    global_k = whole[4] + matlab_k - 1
    piece = find_piece(pieces, global_i, global_k)
    extent, data = read_vts_piece(RESU_DIR / piece["source"], ["U", "V", "W", "T"])
    li = global_i - extent[0]
    lk = global_k - extent[4]

    x = data["X"][li, :, lk].astype(float)
    y = data["Y"][li, :, lk].astype(float)
    z = data["Z"][li, :, lk].astype(float)
    u = data["U"][li, :, lk].astype(float)
    v = data["V"][li, :, lk].astype(float)
    w = data["W"][li, :, lk].astype(float)
    t = data["T"][li, :, lk].astype(float)

    umag = np.sqrt(u * u + v * v + w * w)
    d = np.sqrt(
        (x - x[WALL_J_ZERO_BASED]) ** 2
        + (y - y[WALL_J_ZERO_BASED]) ** 2
        + (z - z[WALL_J_ZERO_BASED]) ** 2
    )
    order = np.argsort(d)
    d = d[order]
    umag = umag[order]
    t = t[order]

    ue = umag[-1]
    idxs = np.flatnonzero(umag >= 0.99 * ue)
    if len(idxs) == 0:
        delta99 = np.nan
    else:
        idx = int(idxs[0])
        if idx == 0:
            delta99 = d[0]
        else:
            delta99 = np.interp(0.99 * ue, umag[idx - 1: idx + 1], d[idx - 1: idx + 1])
    return {"d": d, "u": umag, "t": t, "delta99": float(delta99)}


def font(size: int, bold: bool = False, italic: bool = False):
    if italic:
        names = ["timesbi.ttf" if bold else "timesi.ttf", "Times New Roman Italic.ttf"]
    else:
        names = ["timesbd.ttf" if bold else "times.ttf", "Times New Roman.ttf"]
    for name in names:
        path = Path(r"C:\Windows\Fonts") / name
        if path.exists():
            return ImageFont.truetype(str(path), size)
    return ImageFont.load_default()


F_AXIS = font(50)
F_AXIS_VAR = font(50, italic=True)
F_TICK = font(38)
F_TITLE = font(54, bold=True, italic=True)
F_LEGEND = font(38)
F_NOTE = font(34)
F_SCALE = font(34)
F_YLABEL = font(54, italic=True)


def nice_ticks(vmin: float, vmax: float, count: int = 5):
    if vmax <= vmin:
        return [vmin, vmax]
    raw = (vmax - vmin) / max(1, count - 1)
    exp = np.floor(np.log10(raw))
    base = raw / 10 ** exp
    if base <= 1:
        step = 1
    elif base <= 2:
        step = 2
    elif base <= 5:
        step = 5
    else:
        step = 10
    step *= 10 ** exp
    start = np.ceil(vmin / step) * step
    ticks = []
    value = start
    while value <= vmax * (1 + 1e-12):
        ticks.append(float(value))
        value += step
    if not ticks or ticks[0] > vmin:
        ticks.insert(0, vmin)
    return ticks[:7]


def draw_rotated_text(base: Image.Image, xy, text: str, pil_font, fill=(0, 0, 0)):
    bbox = ImageDraw.Draw(Image.new("RGB", (1, 1))).textbbox((0, 0), text, font=pil_font)
    w, h = bbox[2] - bbox[0] + 8, bbox[3] - bbox[1] + 8
    txt = Image.new("RGBA", (w, h), (255, 255, 255, 0))
    d = ImageDraw.Draw(txt)
    d.text((4, 4), text, font=pil_font, fill=fill)
    rot = txt.rotate(90, expand=True)
    base.paste(rot, xy, rot)


def text_center(draw: ImageDraw.ImageDraw, xy, text: str, pil_font, fill=(0, 0, 0)):
    bbox = draw.textbbox((0, 0), text, font=pil_font)
    draw.text((xy[0] - (bbox[2] - bbox[0]) / 2, xy[1] - (bbox[3] - bbox[1]) / 2), text, font=pil_font, fill=fill)


def draw_dashed_line(draw: ImageDraw.ImageDraw, points, fill, width=5, dash=22, gap=14):
    for p0, p1 in zip(points[:-1], points[1:]):
        x0, y0 = p0
        x1, y1 = p1
        length = float(np.hypot(x1 - x0, y1 - y0))
        if length == 0:
            continue
        ux, uy = (x1 - x0) / length, (y1 - y0) / length
        dist = 0.0
        while dist < length:
            seg_end = min(dist + dash, length)
            draw.line(
                [(x0 + ux * dist, y0 + uy * dist), (x0 + ux * seg_end, y0 + uy * seg_end)],
                fill=fill,
                width=width,
            )
            dist += dash + gap


def draw_panel(
    draw: ImageDraw.ImageDraw,
    img: Image.Image,
    box,
    x_long,
    y_long,
    x_short,
    y_short,
    station: int,
    xlabel: str,
    show_ylabel: bool,
    show_legend: bool,
    ratio: float | None,
    y_exp: int,
    x_from_zero: bool = False,
):
    left, top, right, bottom = box
    plot_left = left + 108
    plot_top = top + 74
    plot_right = right - 30
    plot_bottom = bottom - 90
    pw = plot_right - plot_left
    ph = plot_bottom - plot_top

    all_x = np.concatenate([x_long, x_short])
    all_y = np.concatenate([y_long, y_short])
    xmin, xmax = float(np.nanmin(all_x)), float(np.nanmax(all_x))
    ymin, ymax = 0.0, float(np.nanmax(all_y)) * 1.05
    if xmax <= xmin:
        xmax = xmin + 1.0
    xpad = 0.06 * (xmax - xmin)
    xmin = 0.0 if x_from_zero else xmin - xpad
    xmax += xpad

    def map_x(x):
        return plot_left + (np.asarray(x) - xmin) / (xmax - xmin) * pw

    def map_y(y):
        return plot_bottom - (np.asarray(y) - ymin) / (ymax - ymin) * ph

    # Grid and axes.
    x_ticks = nice_ticks(xmin, xmax, 5)
    y_ticks = nice_ticks(ymin, ymax, 5)
    for xt in x_ticks:
        xx = int(map_x(xt))
        draw.line([(xx, plot_top), (xx, plot_bottom)], fill=(220, 220, 220), width=1)
    for yt in y_ticks:
        yy = int(map_y(yt))
        draw.line([(plot_left, yy), (plot_right, yy)], fill=(220, 220, 220), width=1)
    draw.rectangle([plot_left, plot_top, plot_right, plot_bottom], outline=(0, 0, 0), width=2)

    # Curves.
    pts_l = list(zip(map_x(x_long), map_y(y_long)))
    pts_s = list(zip(map_x(x_short), map_y(y_short)))
    draw.line(pts_l, fill=(0, 84, 255), width=5, joint="curve")
    draw_dashed_line(draw, pts_s, fill=(240, 74, 36), width=5)

    # Tick labels.
    for xt in x_ticks:
        xx = int(map_x(xt))
        draw.line([(xx, plot_bottom), (xx, plot_bottom + 8)], fill=(0, 0, 0), width=2)
        label = f"{xt:.2g}" if abs(xt) < 1 else f"{xt:.3g}"
        text_center(draw, (xx, plot_bottom + 30), label, F_TICK)
    scale = 10.0 ** y_exp
    for yt in y_ticks:
        yy = int(map_y(yt))
        draw.line([(plot_left - 8, yy), (plot_left, yy)], fill=(0, 0, 0), width=2)
        label = f"{yt / scale:.3g}"
        bbox = draw.textbbox((0, 0), label, font=F_TICK)
        draw.text((plot_left - 16 - (bbox[2] - bbox[0]), yy - 18), label, font=F_TICK, fill=(0, 0, 0))
    exp_text = "×10⁻⁴" if y_exp == -4 else "×10⁻³"
    draw.text((plot_left - 26, plot_top - 46), exp_text, font=F_SCALE, fill=(0, 0, 0))

    # Titles and labels.
    text_center(draw, ((left + right) / 2, top + 30), f"i = {station}", F_TITLE)
    text_center(draw, ((plot_left + plot_right) / 2, bottom - 26), xlabel, F_AXIS_VAR)
    if show_ylabel:
        bbox = draw.textbbox((0, 0), "h", font=F_YLABEL)
        draw.text((plot_left - 78, plot_top + ph / 2 - (bbox[3] - bbox[1]) / 2), "h", font=F_YLABEL, fill=(0, 0, 0))

    if show_legend:
        lx, ly = plot_left + 12, plot_top + 16
        draw.rectangle([lx - 8, ly - 8, lx + 250, ly + 98], fill=(255, 255, 255), outline=(100, 100, 100), width=1)
        draw.line([(lx, ly + 12), (lx + 48, ly + 12)], fill=(0, 84, 255), width=5)
        draw.text((lx + 62, ly - 8), "Long axis", font=F_LEGEND, fill=(0, 0, 0))
        draw_dashed_line(draw, [(lx, ly + 52), (lx + 48, ly + 52)], fill=(240, 74, 36), width=5, dash=16, gap=8)
        draw.text((lx + 62, ly + 42), "Short axis", font=F_LEGEND, fill=(0, 0, 0))


def main():
    whole, pieces = parse_pvts(PVTS_FILE)
    profiles = {}
    for station in STATIONS:
        profiles[(station, "long")] = read_profile(whole, pieces, station, LONG_K)
        profiles[(station, "short")] = read_profile(whole, pieces, station, SHORT_K)

    img = Image.new("RGB", (2050, 1280), "white")
    draw = ImageDraw.Draw(img)
    margin_x = 24
    margin_y = 18
    gap_x = 22
    gap_y = 18
    panel_w = (img.width - 2 * margin_x - 2 * gap_x) // 3
    panel_h = (img.height - 2 * margin_y - gap_y) // 2

    for col, station in enumerate(STATIONS):
        long = profiles[(station, "long")]
        short = profiles[(station, "short")]
        y_max = max(float(np.max(long["d"])), float(np.max(short["d"])))
        y_exp = -4 if y_max < 1e-3 else -3
        left = margin_x + col * (panel_w + gap_x)
        top = margin_y
        draw_panel(
            draw, img, (left, top, left + panel_w, top + panel_h),
            long["u"], long["d"], short["u"], short["d"],
            station, "|U|", col == 0, col == 0, None, y_exp, True,
        )
        top = margin_y + panel_h + gap_y
        draw_panel(
            draw, img, (left, top, left + panel_w, top + panel_h),
            long["t"], long["d"], short["t"], short["d"],
            station, "T", col == 0, False, None, y_exp,
        )

    OUT_FILE.parent.mkdir(exist_ok=True)
    img.save(OUT_FILE)

    for station in STATIONS:
        long = profiles[(station, "long")]
        short = profiles[(station, "short")]
        ratio = short["delta99"] / long["delta99"]
        print(
            f"i={station}: delta99_long={long['delta99']:.6g}, "
            f"delta99_short={short['delta99']:.6g}, ratio={ratio:.3f}"
        )
    print(f"Wrote {OUT_FILE}")


if __name__ == "__main__":
    main()
