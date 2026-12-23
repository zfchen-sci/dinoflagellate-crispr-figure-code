"""Validate both Dataset S7 layouts and render the six-lineage preprint figure."""

from __future__ import annotations

import argparse
import struct
import tempfile
from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
import numpy as np
import openpyxl
from fontTools.ttLib import TTLibError
from matplotlib import font_manager
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.text import Text

if __package__:
    from .source_files import S6_WORKBOOK as WORKBOOK, workbook_names, workbook_path
else:
    from source_files import S6_WORKBOOK as WORKBOOK, workbook_names, workbook_path

STEM = "Supplementary_Figure_S6"
LABELS = ("WT-1", "WT-2", "Cas-only 2", "Cas-only 4", "AC50C6", "AC54D5")
COLORS = ("#EC9E60", "#FDD4A6", "#80ACCA", "#BDD7E9", "#5A8B7A", "#A6CEAC")
GTX4, GTX1 = "#00BBE7", "#F0BE4D"
DAYS = (3, 9, 15)
DENSITY_DAYS = (0, 1, 3, 5, 7, 9, 11, 13, 15, 17, 19)
EDITED = (4, 5)
WIDTH, HEIGHT = 169.5, 157.5  # mm
STYLE = {
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 8, "axes.labelsize": 8.35, "axes.labelpad": 3.1,
    "axes.edgecolor": "black", "axes.linewidth": 0.8,
    "xtick.labelsize": 7.65, "ytick.labelsize": 7.65,
    "xtick.major.size": 2.6, "ytick.major.size": 2.6,
    "xtick.major.width": 0.74, "ytick.major.width": 0.74,
    "xtick.major.pad": 2.25, "ytick.major.pad": 2.15,
    "axes.spines.top": False, "axes.spines.right": False, "lines.solid_capstyle": "round",
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "S6A-D",
    "savefig.facecolor": "white", "axes.facecolor": "white", "figure.facecolor": "white",
    "savefig.bbox": None, "text.usetex": False,
}


def numbers(values, where: str) -> np.ndarray:
    if not all(isinstance(v, (int, float)) and np.isfinite(v) and v >= 0 for v in values):
        raise ValueError(f"{where}: expected nonnegative numbers. Use Dataset S7 with cached formula results.")
    return np.asarray(values, dtype=float)


def check(actual, recorded, where: str) -> None:
    if not np.allclose(actual, numbers(recorded, where), rtol=1e-9, atol=1e-9):
        raise ValueError(f"{where}: the workbook values disagree with the individual records.")


def rows(book, sheet: str, columns: int):
    """The four data tables begin at row 7 and end before a blank line and notes."""
    if sheet not in book:
        raise ValueError(f"Dataset S7 is missing the {sheet!r} worksheet.")
    for line, row in enumerate(book[sheet].iter_rows(min_row=7, max_col=columns, values_only=True), 7):
        if not any(v is not None for v in row):
            break
        yield f"{sheet} row {line}", row


def active_indices(book):
    names = {row[4] for _, row in rows(book, "Cellular PST", 14)}
    for indices in (tuple(range(len(LABELS))), (0, 1, *EDITED)):
        if names == {LABELS[j] for j in indices}:
            return indices
    raise ValueError("Expected the complete four- or six-lineage set in Cellular PST.")


def read_pst(book, active=None) -> dict:
    if active is None:
        active = active_indices(book)
    # Use source-row IDs for the QC join, and record order only for the point offsets.
    metadata = {}
    for where, row in rows(book, "PST measurements", 23):
        if row[1] is None or row[1] in metadata:
            raise ValueError(f"{where}: missing or duplicate source row.")
        metadata[row[1]] = (row[2:7], row[22])

    cultures = defaultdict(dict)
    excluded = []
    for where, row in rows(book, "Cellular PST", 14):
        fields, note = metadata.pop(row[1], (None, None))
        if fields != row[2:7] or row[6] not in ("Yes", "No"):
            raise ValueError(f"{where}: check source row, lineage, record order and inclusion flag.")
        if row[6] == "No":
            excluded.append((row[4], row[2]))
            continue
        key = LABELS.index(row[4]), row[2]
        order = row[5]
        if order not in (1, 2, 3) or order in cultures[key]:
            raise ValueError(f"{where}: missing or duplicate culture record order.")
        # K, N, H are GTX1, GTX4 and total PSTs in fmol/cell, respectively.
        values = numbers([row[10], row[13], row[7]], where)
        check([values[0] + values[1]], [values[2]], where)
        below_limit = key[0] in EDITED and key[1] == 3
        if (note == "Below quantification limit.") != below_limit or (values[2] == 0) != below_limit:
            raise ValueError(f"{where}: day-3 <LOQ annotation is inconsistent with Dataset S7.")
        cultures[key][order] = values
    if metadata or excluded != [("WT-1", 9)]:
        raise ValueError("Check the source rows and excluded WT-1 observation in Dataset S7.")

    pst = {key: np.stack([group[i] for i in sorted(group)]) for key, group in cultures.items()}
    expected = {(j, day) for j in active for day in DAYS}
    if set(pst) != expected:
        raise ValueError(f"Expected all {len(expected)} lineage/day groups in Cellular PST.")
    for where, row in rows(book, "Fig.S6A-C", 10):
        key = LABELS.index(row[1]), row[2]
        if key not in expected:
            raise ValueError(f"{where}: duplicate or unknown lineage/day.")
        expected.remove(key)
        values = pst[key]
        expected_n = 2 if key in {(0, 9), (4, 9)} else 3
        if len(values) != expected_n:
            raise ValueError(f"{where}: expected {expected_n} included observations.")
        gtx1, gtx4, total = values.mean(axis=0)
        check([len(values), total, values[:, 2].std(ddof=1), gtx4, gtx1], row[3:8], where)
        if total:
            check([gtx4 / total, gtx1 / total], row[8:10], where)
        elif row[8:10] != ("n.a.", "n.a."):
            raise ValueError(f"{where}: composition is undefined below the quantification limit.")
    if expected:
        raise ValueError("Incomplete Fig.S6A-C summary.")
    return pst


def read_density(book, active=None) -> dict:
    if active is None:
        active = active_indices(book)
    density = {}
    expected = {(j, day) for j in active for day in DENSITY_DAYS}
    for where, row in rows(book, "Fig.S6D", 10):
        key = LABELS.index(row[1]), row[3]
        if key not in expected:
            raise ValueError(f"{where}: duplicate or unknown lineage/day.")
        expected.remove(key)
        readings = numbers(row[4:7], where)
        check([readings.mean(), readings.std(ddof=1), len(readings)], row[7:10], where)
        density[key] = readings
    if expected:
        raise ValueError(f"Missing {len(expected)} lineage/day groups in Fig.S6D.")
    return density


def load_data(source: Path) -> tuple[dict, dict]:
    workbook = workbook_path(source, WORKBOOK) if source.is_dir() else source
    if not workbook.is_file():
        names = " or ".join(workbook_names(WORKBOOK))
        raise FileNotFoundError(f"Supply the Dataset S7 workbook ({names}) or its directory: {source}")
    book = openpyxl.load_workbook(workbook, read_only=True, data_only=True)
    try:
        active = active_indices(book)
        return read_pst(book, active), read_density(book, active)
    finally:
        book.close()


def draw_pst(ax, pst, indices, top, ticks, step, width) -> None:
    ax.set_xlim(-0.5, 2.5)
    ax.set_ylim(0, top)
    ax.set_xticks([0, 1, 2], DAYS)
    ax.set_yticks(ticks)
    ax.set_xlabel("Time (days)")
    ax.set_ylabel("Cellular PST content (fmol/cell)")
    for i, day in enumerate(DAYS):
        for offset, j in enumerate(indices):
            x = i + (offset - (len(indices) - 1) / 2) * step
            values = pst[j, day][:, 2]
            mean, sd = values.mean(), values.std(ddof=1)
            ax.bar(x, mean, width, facecolor=COLORS[j], edgecolor="black", lw=0.69, zorder=2)
            ax.errorbar(x, mean, yerr=sd, fmt="none", color="black", elinewidth=0.68,
                        capsize=1.9, capthick=0.68, zorder=3)
            ax.scatter(x + np.linspace(-0.29, 0.29, len(values)) * width, values, marker="o",
                       s=7.7, edgecolors="none", facecolor="black", zorder=4, clip_on=False)
            if len(values) == 2:
                shift = -0.065 if j == 0 else (0.048 if top > 1 else 0)
                ax.text(x + shift, max(mean + sd, values.max()) + 0.04 * top, "n = 2",
                        ha="center", va="bottom", fontsize=6.7)


def build_figure(pst: dict, density: dict) -> Figure:
    """Place panels, legends and labels in mm relative to the top left corner."""
    fig = Figure(figsize=(WIDTH / 25.4, HEIGHT / 25.4))
    FigureCanvasAgg(fig)

    def text(x, y, label, size=8, weight="normal", align="left"):
        fig.text(x / WIDTH, 1 - y / HEIGHT, label, ha=align, va="center",
                 fontsize=size, fontweight=weight)

    def rect(x, y, w, h, color, edge="none", lw=0):
        fig.add_artist(Rectangle((x / WIDTH, 1 - (y + h) / HEIGHT), w / WIDTH, h / HEIGHT,
                                 transform=fig.transFigure, fc=color, ec=edge, lw=lw))

    def legend(x, y, color, title):
        rect(x, y - 1.32, 4.85, 2.65, color, "black", 0.56)
        text(x + 6.4, y, title, 7.6)

    def axes(x, y, w, h):
        return fig.add_axes([x / WIDTH, 1 - (y + h) / HEIGHT, w / WIDTH, h / HEIGHT])

    text(0.45, 3, "A", 12.5, "bold")
    text(108.6, 3, "B", 12.5, "bold")
    for i, j in enumerate((0, 2, 4)):
        legend(20.2 + i * 28.1, 3, COLORS[j], LABELS[j])
        legend(20.2 + i * 28.1, 7.4, COLORS[j + 1], LABELS[j + 1])
    text(143, 2.9, "Edited lineages", 8.15, "bold", "center")
    legend(121, 7.4, COLORS[4], LABELS[4])
    legend(145, 7.4, COLORS[5], LABELS[5])
    draw_pst(axes(15, 12, 88.3, 37), pst, range(6), 52, [0, 10, 20, 30, 40, 50], 0.137, 0.119)
    zoom = axes(123, 12, 44.1, 37)
    draw_pst(zoom, pst, EDITED, 0.635, [0, 0.2, 0.4, 0.6], 0.295, 0.24)
    zoom.text(0, 0.027, "<LOQ", ha="center", va="bottom", fontsize=7.1, color="black")

    text(0.45, 62.7, "C", 12.5, "bold")
    text(8, 62.7, "PST composition (mol %)", 8.3, "bold")
    legend(125, 62.7, GTX4, "GTX4")
    legend(147.6, 62.7, GTX1, "GTX1")
    width = 36.8
    for i, day in enumerate(DAYS):
        x = 20.4 + i * 50.4
        text(x + width / 2, 68, f"Day {day}", 7.9, "bold", "center")
        for j, name in enumerate(LABELS):
            y = 72.7 + j * 4.8
            if i == 0:
                text(18.8, y, name, 7.6, "normal", "right")
            gtx1, _, total = pst[j, day].mean(axis=0)
            if not total:
                text(x + width / 2, y, "–", 9, "normal", "center")
                continue
            fraction = gtx1 / total
            rect(x, y - 1.55, width, 3.1, GTX4)
            if fraction > 0:
                rect(x + width * (1 - fraction), y - 1.55, width * fraction, 3.1, GTX1)
                text(x + width + 1.1, y, f"{fraction * 100:.1f}%", 7.15)
            rect(x, y - 1.55, width, 3.1, "none", "black", 0.415)

    text(0.45, 105.4, "D", 12.5, "bold")
    for i, pair in enumerate(((0, 1), (2, 3), EDITED)):
        x = 15.2 + i * 55.2
        ax = axes(x, 112.5, 41.7, 34)
        ax.set_ylim(0, 30)
        ax.set_xlim(-0.5, 19.6)
        ax.set_yticks([0, 10, 20, 30])
        ax.set_xticks([0, 5, 10, 15, 19])
        ax.set_xlabel("Time (days)")
        if not i:
            ax.set_ylabel("Cell density (10³ cells/mL)")
        for k, j in enumerate(pair):
            data = np.array([density[j, day] for day in DENSITY_DAYS]) / 1000
            marker, style = (("o", "-"), ("s", "--"))[k]
            ax.errorbar(DENSITY_DAYS, data.mean(axis=1), yerr=data.std(axis=1, ddof=1),
                        marker=marker, ms=3.5, lw=1.05, color=COLORS[j], mec="black", mew=0.4,
                        ls=style, elinewidth=0.69, ecolor="#353535", capsize=1.2, capthick=0.6)
            left = x - 0.35 + k * (21.1 if i != 1 else 22.9)
            fig.add_artist(Line2D(
                [left / WIDTH, (left + 2.7) / WIDTH, (left + 5.4) / WIDTH], [1 - 106.5 / HEIGHT] * 3,
                transform=fig.transFigure, ls=style, marker=marker, markevery=[1], ms=3.8,
                color=COLORS[j], mec="black", mew=0.45, lw=1.1,
            ))
            text(left + 6.35, 106.5, LABELS[j], 7.55)
    return fig


def pdf_with_padding(fig: Figure, path: Path) -> None:
    """Retry embedding Helvetica when its TrueType glyf table omits a final padding byte."""
    from fontTools.ttLib import TTFont

    # Use private copies only for this PDF. Never edit an installed font or its registry.
    copies = {}
    artists = []
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as temp:
        for obj in fig.findobj(Text):
            if not obj.get_visible() or not obj.get_text():
                continue
            props = obj.get_fontproperties()
            source = Path(font_manager.findfont(props))
            if source not in copies:
                copies[source] = None
                if source.suffix.lower() != ".ttf":
                    continue
                with TTFont(source, lazy=True) as font:
                    if "glyf" not in font:
                        continue
                    table = font.reader.tables["glyf"]
                    if font["loca"].locations[-1] != table.length + 1:
                        continue
                    end = table.offset + table.length
                data = bytearray(source.read_bytes())
                if data[end:end + 1] != b"\0":
                    continue
                for offset in range(12, 12 + 16 * struct.unpack_from(">H", data, 4)[0], 16):
                    if data[offset:offset + 4] == b"glyf":
                        struct.pack_into(">I", data, offset + 12, table.length + 1)
                        break
                dest = Path(temp) / f"font{len(copies)}.ttf"
                dest.write_bytes(data)
                copies[source] = dest
            if copies[source]:
                local = props.copy()
                local.set_file(str(copies[source]))
                artists.append((obj, props))
                obj.set_fontproperties(local)
        try:
            fig.savefig(path, dpi=600)
        finally:
            for obj, props in artists:
                obj.set_fontproperties(props)


def verify_source(source: Path) -> tuple[dict, dict]:
    pst, density = load_data(source)
    print(f"{STEM}: verified {len({j for j, _ in pst})} lineages, "
          f"{sum(len(v) for v in pst.values())} included observations, "
          f"{len(pst)} summaries and {len(density)} density groups.")
    return pst, density


def plot(source: Path, output: Path) -> None:
    pst, density = verify_source(source)
    if len(pst) != len(LABELS) * len(DAYS):
        print("Four-lineage data verified. No six-lineage figure written. "
              "Any pre-existing files in the output directory were not updated.")
        return
    output.mkdir(parents=True, exist_ok=True)
    with mpl.rc_context(STYLE), tempfile.TemporaryDirectory(dir=output) as folder:
        fig = build_figure(pst, density)
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        for obj in fig.findobj(Text):
            if obj.get_visible() and obj.get_text():
                box = obj.get_window_extent(renderer)
                if box.width and (box.x0 < -1 or box.y0 < -1 or
                                  box.x1 > fig.bbox.width + 1 or box.y1 > fig.bbox.height + 1):
                    raise ValueError(f"Text outside the S6 canvas: {obj.get_text()}")
        stem = Path(folder) / STEM
        fig.savefig(stem.with_suffix(".svg"), dpi=600)
        fig.savefig(stem.with_suffix(".png"), dpi=600)
        try:
            fig.savefig(stem.with_suffix(".pdf"), dpi=600)
        except TTLibError as exc:
            if "glyf" not in str(exc):
                raise
            pdf_with_padding(fig, stem.with_suffix(".pdf"))
        for ext in (".svg", ".pdf", ".png"):
            stem.with_suffix(ext).replace(output / f"{STEM}{ext}")
    print(f"{STEM}: saved SVG, PDF and PNG in {output}.")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="Dataset S7 XLSX or its directory.")
    parser.add_argument("--output", type=Path, default=Path("figures"), help="Destination directory.")
    parser.add_argument("--check-only", action="store_true",
                        help="Read and validate Dataset S7 without writing any figure.")
    args = parser.parse_args()
    if args.check_only:
        verify_source(args.source)
    else:
        plot(args.source, args.output)


if __name__ == "__main__":
    main()
