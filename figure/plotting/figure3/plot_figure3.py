#!/usr/bin/env python3
"""Compose one species per row using previously verified plotting arrays.

All input arrays are retained exactly. No smoothing, amplitude rescaling,
model inference, discovery, seqlet recounting or category inference occurs.
The 183 x 190 mm vector artwork is drawn at identical physical size on A4.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch, Rectangle
from matplotlib.offsetbox import AnchoredOffsetbox, HPacker, TextArea
from matplotlib.text import Text
from matplotlib.ticker import FuncFormatter, MaxNLocator
from PIL import Image
from pypdf import PdfReader, PdfWriter
from pypdf.generic import RectangleObject
import platform
import shutil


SPECIES = ("arabidopsis", "maize", "wheat")
SHORT = dict(arabidopsis="Arabidopsis thaliana", maize="Zea mays", wheat="Triticum aestivum")
ANCHORS = ("TSS", "TES")
BASES = "ACGT"
BASE_COLORS = dict(A="#009E73", C="#0072B2", G="#D81B60", T="#E69F00")
CLASS_COLORS = dict(C1="#0072B2", C2="#E69F00", C3="#CC3377", C4="#009E73", C5="#882255")
RAW_LINEWIDTH = .25
ART_WIDTH, ART_HEIGHT = 183., 190.
EXPECTED_TOTALS = dict(arabidopsis=159, maize=69, wheat=28)
PREFIX = "GROseq_species_rows_consensus_legend"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def array_sha(array):
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def read_rows(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def configure(font_dir=None):
    if font_dir:
        for name in ("arial.ttf", "ariali.ttf", "arialbd.ttf"):
            path = font_dir / name
            require(path.is_file(), "Missing licensed Arial font: " + name)
            font_manager.fontManager.addfont(str(path))
    regular = font_manager.findfont(font_manager.FontProperties(family="Arial"), fallback_to_default=False)
    italic = font_manager.findfont(font_manager.FontProperties(family="Arial", style="italic"), fallback_to_default=False)
    bold = font_manager.findfont(font_manager.FontProperties(family="Arial", weight="bold"), fallback_to_default=False)
    plt.rcParams.update({"font.family": "Arial", "font.size": 6.5, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "axes.unicode_minus": False, "axes.linewidth": .4, "path.simplify": False,
                         "savefig.facecolor": "white", "axes.facecolor": "white"})
    return {key: dict(filename=Path(path).name, sha256=sha(path)) for key, path in (("regular", regular), ("italic", italic), ("bold", bold))}


def caption_columns(fig, text, page_width=210., page_height=297.):
    title, body = text.strip().split("\n", 1)
    body = " ".join(body.split())
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    latin_names = ("Arabidopsis thaliana", "Zea mays", "Triticum aestivum")
    spans = []
    for name in latin_names:
        matches = list(re.finditer(re.escape(name), body))
        require(len(matches) == 1, "Caption must contain each supplied Latin species name once")
        spans.extend((match.start(), match.end(), "italic", "normal") for match in matches)
    panel_matches = list(re.finditer(r"(?<!\w)a-c,(?=\s)", body))
    require([match.group() for match in panel_matches] == ["a-c,"], "Caption panel leads differ")
    spans.extend((match.start(), match.end(), "normal", "bold") for match in panel_matches)
    def merge(runs):
        result = []
        for content, style, weight in runs:
            if result and result[-1][1:] == (style, weight):
                result[-1] = (result[-1][0] + content, style, weight)
            else:
                result.append((content, style, weight))
        return result
    def token_runs(match):
        result = []
        for position in range(match.start(), match.end()):
            style, weight = "normal", "normal"
            for start, end, marked_style, marked_weight in spans:
                if start <= position < end:
                    style, weight = marked_style, marked_weight
            result.append((body[position], style, weight))
        return merge(result)
    def run_width(run):
        content, style, weight = run
        prop = font_manager.FontProperties(family="Arial", size=9, style=style, weight=weight)
        return renderer.get_text_width_height_descent(content, prop, False)[0]
    def measure(runs):
        return sum(run_width(run) for run in runs)
    max_pixels = 88.5 / 25.4 * fig.dpi
    lines, line = [], []
    for match in re.finditer(r"\S+", body):
        runs = token_runs(match)
        candidate = merge(line + ([(" ", "normal", "normal")] if line else []) + runs)
        if line and measure(candidate) > max_pixels:
            lines.append(line)
            line = runs
        else:
            line = candidate
    if line:
        lines.append(line)
    require(" ".join("".join(run[0] for run in line) for line in lines).split() == body.split(), "Caption reflow changed words")
    split = math.ceil(len(lines) / 2)
    columns = (lines[:split], lines[split:])
    fig.text(13.5 / page_width, 1 - 208 / page_height, title, fontsize=9, weight="bold", ha="left", va="top")
    leading_mm = 9 * 1.18 / 72 * 25.4
    for column, values in enumerate(columns):
        for index, runs in enumerate(values):
            y = 215 + index * leading_mm
            require(y + 9 / 72 * 25.4 < 283, "Caption exceeds A4 bottom margin")
            x = 13.5 + column * 94.5
            packed = HPacker(children=[TextArea(content, textprops=dict(family="Arial", fontsize=9, fontstyle=style, fontweight=weight))
                                       for content, style, weight in runs], align="baseline", pad=0, sep=0)
            # Resolve run advances against each final renderer, so PDF font
            # metrics cannot leave gaps at regular/italic/bold boundaries.
            box = AnchoredOffsetbox(loc="upper left", child=packed, pad=0, borderpad=0, frameon=False,
                                    bbox_to_anchor=(x / page_width, 1 - y / page_height), bbox_transform=fig.transFigure)
            fig.add_artist(box)
    return dict(words_preserved=True, font="Arial", body_font_pt=9, title_font_pt=9,
                columns=2, column_width_mm=88.5, lines_per_column=[len(value) for value in columns],
                caption_top_mm=208, body_top_mm=215, italic_species_names=list(latin_names),
                bold_panel_leads=[match.group() for match in panel_matches], editable_style_runs=True)


def load_frozen(data_dir):
    config = read_json(data_dir / "plot_config.json")
    require(config["base_colors"] == BASE_COLORS and config["class_colors"] == CLASS_COLORS, "Frozen palette differs")
    for name, expected in config["input_sha256"].items():
        require(sha(data_dir / name) == expected, "Input bytes differ: " + name)
    with np.load(data_dir / "plotting_arrays.npz", allow_pickle=False) as archive:
        arrays = {key: archive[key].copy() for key in archive.files}
    require(len(arrays) == 70 and set(arrays) == set(config["array_catalogue"]), "Frozen array keys differ")
    for key, value in arrays.items():
        identity = config["array_catalogue"][key]
        require(list(value.shape) == identity["shape"] and str(value.dtype) == identity["dtype"] and array_sha(value) == identity["sha256"], "Frozen array differs: " + key)
    curves = {(species, anchor, base, sign): arrays[f"a__{species}__{anchor}__{base}__{sign}"]
              for species in SPECIES for anchor in ANCHORS for base in BASES for sign in ("positive", "negative")}
    bars = {(species, item["class_id"]): arrays[f"b__{species}__{item['class_id']}__counts"]
            for species in SPECIES for item in config["classes"] if f"b__{species}__{item['class_id']}__counts" in arrays}
    require(np.array_equal(arrays["a__position_bp"], np.arange(-1000, 1001)) and
            np.array_equal(arrays["b__composite_start_bp"], np.arange(-1000, 2000, 50)), "Frozen coordinates differ")
    rows = read_rows(data_dir / "plotting_bars.tsv")
    require(len(rows) == 420 and len(bars) == 7 and len(curves) == 48, "Series count differs")
    for row in rows:
        key = (row["species"], row["class_id"])
        index = (int(row["composite_start_inclusive"]) + 1000) // 50
        require(int(row["count"]) == bars[key][index] and row["contribution_sign"] == "positive", "Bar table differs from frozen arrays")
        require(row["plotted_color"] == CLASS_COLORS[row["class_id"]], "Displayed class color differs")
    return config, arrays, curves, bars


def load_consensus(classification_path, classes, independent_table=None):
    classification = read_json(classification_path)
    motif_map = {motif["catalogue_id"]: motif for motif in classification["motifs"]}
    require(len(motif_map) == 7, "Expected seven source motifs")
    supplied_classes = {record["class_id"]: record for record in classification["classes"]}
    rows, consensus = [], {}
    audit = {row["catalogue_id"]: row for row in read_rows(independent_table)} if independent_table else {}
    for record in classes:
        supplied = supplied_classes[record["class_id"]]
        require(record["members"] == supplied["members"] and record["label"] == supplied["label"], "Sequence legend must not alter class membership or labels")
        orientations = {item["catalogue_id"]: item["reverse_complement"] for item in supplied["members_orientations"]}
        for member in record["members"]:
            motif = motif_map[member]
            ppm = np.asarray(motif["ppm"], dtype=float)
            require(ppm.shape == (14, 4) and np.isfinite(ppm).all() and np.all(ppm >= 0), "Expected an original 14-by-4 PPM")
            require(np.allclose(ppm.sum(axis=1), 1, rtol=0, atol=1e-5), "Invalid PPM row sums")
            sequence = "".join(BASES[index] for index in ppm.argmax(axis=1))
            require(sequence == motif["consensus"], "Stored consensus differs from position-wise PPM argmax")
            reverse = orientations[member]
            require(isinstance(reverse, bool), "Missing class orientation")
            if audit:
                require(audit[member]["consensus_original_orientation"] == sequence and audit[member]["class_id"] == record["class_id"], "Independent sequence audit disagrees")
                require((audit[member]["classification_uses_reverse_complement"] == "True") == reverse, "Independent RC audit disagrees")
            row = dict(class_id=record["class_id"], class_label=record["label"], plotted_color=CLASS_COLORS[record["class_id"]],
                       catalogue_id=member, species=motif["species"], consensus_5prime_to_3prime_original=sequence,
                       width_bp=14, n_seqlets=int(motif["n_seqlets"]), reverse_complemented_for_grouping=reverse,
                       consensus_method="position-wise argmax of original PPM in A,C,G,T channel order",
                       interpretation="Consensus is not an exact sequence shared by every seqlet")
            rows.append(row)
            consensus[member] = row
    require(len(rows) == len(consensus) == 7, "Source motifs must remain separate and occur once in the legend")
    require(consensus["At-M1"]["consensus_5prime_to_3prime_original"] == "AACAAAACAAAAAA", "Unexpected At-M1 original consensus")
    require(consensus["Zm-M2"]["consensus_5prime_to_3prime_original"] == "TTTTTTTTTTTTTT", "Zm-M2 must be shown in its original poly-T orientation")
    require([row["catalogue_id"] for row in rows if row["reverse_complemented_for_grouping"]] == ["Zm-M2"], "Unexpected grouping RC member")
    return consensus, rows


def draw(curves, bindings, classes, bars, totals, mode, caption, consensus):
    page_width, page_height, offset_x, offset_y = (183., 190., 0., 0.) if mode == "artwork" else (210., 297., 13.5, 12.)
    fig = plt.figure(figsize=(page_width / 25.4, page_height / 25.4))
    def xy(x, y):
        return ((offset_x + x) / page_width, 1 - (offset_y + y) / page_height)
    def text(x, y, label, **kwargs):
        return fig.text(*xy(x, y), label, ha=kwargs.pop("ha", "left"), va=kwargs.pop("va", "center"), **kwargs)
    def axes(left, top, width, height):
        return fig.add_axes([(offset_x + left) / page_width, (page_height - offset_y - top - height) / page_height,
                             width / page_width, height / page_height])
    def style(ax):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=6, length=1.8, width=.4, pad=1.5)
        ax.grid(axis="y", color="#E8E8E8", linewidth=.25)
        ax.set_axisbelow(True)
    column_geometry = [(14., 44.), (65., 44.), (118., 63.)]
    for (left, width), label in zip(column_geometry, ("TSS-centred", "TES-centred", "Motif positions")):
        text(left + width / 2, 3.7, label, fontsize=7, ha="center")
    text(149.5, 8, "Number of seqlets", fontsize=6, ha="center")
    text(3.3, 78, "Mean attribution score (logit)", rotation=90, fontsize=6.6, ha="center")
    curve_checks, bar_checks = [], []
    x = np.arange(-1000, 1001)
    bin_x = np.arange(-1000, 2000, 50)
    for row, species in enumerate(SPECIES):
        row_top = 18 + 45 * row
        text(1.5, row_top - 8, chr(97 + row), fontsize=8, weight="bold")
        text(14, row_top - 8, SHORT[species], fontsize=7, fontstyle="italic")
        for col, anchor in enumerate(ANCHORS):
            left, width = column_geometry[col]
            sample = bindings[species]["selected"][anchor]
            text(left, row_top - 3, f"N={sample['n_selected_genes']:,}; n(x)={sample['raw_display_n_min']:,}-{sample['raw_display_n_max']:,}", fontsize=5.5)
            ax = axes(left, row_top, width, 30)
            style(ax)
            ax.set_xlim(-1000, 1000)
            low, high = bindings[species]["y_limits"]
            ax.set_ylim(low, high)
            ticks = MaxNLocator(nbins=4).tick_values(low, high)
            ax.set_yticks([tick for tick in ticks if low <= tick <= high])
            ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: format(value, ".3g")))
            ax.tick_params(labelleft=col == 0)
            ax.set_xticks([-1000, 0, 1000], ["-1000", anchor, "1000"])
            ax.get_xticklabels()[0].set_ha("left")
            ax.get_xticklabels()[-1].set_ha("right")
            ax.axvline(0, color="#999999", linestyle=(0, (3, 3)), linewidth=.35)
            ax.axhline(0, color="#999999", linestyle=(0, (3, 3)), linewidth=.35)
            for base in BASES:
                for sign in ("negative", "positive"):
                    color = np.asarray(to_rgb(BASE_COLORS[base])) * .58 + .42 if sign == "negative" else BASE_COLORS[base]
                    values = curves[(species, anchor, base, sign)]
                    line, = ax.plot(x, values, color=color, linewidth=RAW_LINEWIDTH, solid_capstyle="butt", zorder=3)
                    require(np.array_equal(line.get_xdata(), x) and np.array_equal(line.get_ydata(), values), "Rearranged raw curve changed values")
                    curve_checks.append(dict(page=mode, species=species, anchor=anchor, base=base, sign=sign,
                                             exact_array_match=True, points=2001, linewidth_pt=RAW_LINEWIDTH,
                                             y_sha256=array_sha(values), y_limits=list(ax.get_ylim())))
        left, width = column_geometry[2]
        text(left, row_top - 3, f"TSS: {totals[species]['TSS']} | TES: {totals[species]['TES']} instances", fontsize=5.5)
        ax = axes(left, row_top, width, 30)
        style(ax)
        ax.set_xlim(-1000, 2000)
        ax.set_ylim(0, 15)
        ax.set_yticks([0, 5, 10, 15])
        ax.set_xticks([-1000, -500, 0, 1000, 1500, 2000], ["-1000", "-500", "TSS", "TES", "500", "1000"])
        ax.get_xticklabels()[0].set_ha("left")
        ax.get_xticklabels()[-1].set_ha("right")
        ax.axvline(0, color="#999999", linestyle=(0, (3, 3)), linewidth=.35)
        ax.axvline(1000, color="#999999", linestyle=(0, (3, 3)), linewidth=.35)
        ax.axvline(500, color="#777777", linestyle=":", linewidth=.4)
        bottom = np.zeros(60, dtype=np.int64)
        for record in classes:
            key = (species, record["class_id"])
            if key not in bars:
                continue
            values = bars[key]
            patches = ax.bar(bin_x, values, width=50, bottom=bottom, align="edge", color=CLASS_COLORS[key[1]], linewidth=0, zorder=3)
            require(np.array_equal([patch.get_height() for patch in patches], values) and
                    np.array_equal([patch.get_y() for patch in patches], bottom), "Rearranged motif heights or stack changed")
            require(np.array_equal([patch.get_x() for patch in patches], bin_x) and all(patch.get_width() == 50 for patch in patches), "Rearranged motif coordinates changed")
            bar_checks.append(dict(page=mode, species=species, class_id=key[1], counts=values.tolist(), bottom=bottom.tolist(),
                                   exact_array_match=True, exact_coordinates=True, color=CLASS_COLORS[key[1]]))
            bottom += values
        require(int(bottom.sum()) == EXPECTED_TOTALS[species] and int(bottom.max()) <= 15, "Rearranged total stack differs")
    text(61.5, 146, "Nucleotide position (bp)", fontsize=6.3, ha="center")
    text(149.5, 146, "Concatenated position (bp)", fontsize=6.1, ha="center")
    fig.legend(handles=[Patch(facecolor=BASE_COLORS[base], label=base) for base in BASES], loc="center",
               bbox_to_anchor=xy(61.5, 153), ncol=4, fontsize=6.5, frameon=False, handlelength=1.1,
               columnspacing=1.5, handletextpad=.5)
    text(61.5, 158, "Dark: positive; pale: negative", fontsize=6, ha="center")
    text(97.5, 162.5, "Consensus 5′→3′ in original motif orientation; individual seqlets need not match exactly.", fontsize=6.2, ha="center")
    legend_bounds = []
    for index, record in enumerate(classes):
        column, row = index % 2, index // 2
        left, right = (14., 94.) if column == 0 else (101., 181.)
        top = 166.5 + row * 8
        px, py = xy(left, top)
        fig.add_artist(Rectangle((px, py - .55 / page_height), 2.8 / page_width, 1.1 / page_height,
                                 transform=fig.transFigure, facecolor=CLASS_COLORS[record["class_id"]], edgecolor="none"))
        header = text(left + 3.7, top, record["class_id"] + " " + record["label"], fontsize=6.3, weight="bold")
        parts = []
        for member in record["members"]:
            item = consensus[member]
            part = member + ": " + item["consensus_5prime_to_3prime_original"]
            if item["reverse_complemented_for_grouping"]:
                part += " (RC for grouping)"
            parts.append(part)
        body = text(left, top + 3.5, "; ".join(parts), fontsize=6)
        legend_bounds.extend(((header, right), (body, right)))
    caption_audit = caption_columns(fig, caption) if mode == "A4" else None
    fig.canvas.draw()
    renderer, box = fig.canvas.get_renderer(), fig.bbox
    for artist, right in legend_bounds:
        require(artist.get_window_extent(renderer).x1 <= (offset_x + right) / page_width * box.width,
                "Consensus legend exceeds its column")
    text_records = []
    for artist in fig.findobj(match=Text):
        if artist.get_visible() and artist.get_text().strip():
            bounds = artist.get_window_extent(renderer)
            require(bounds.x0 >= box.x0 - 1 and bounds.y0 >= box.y0 - 1 and bounds.x1 <= box.x1 + 1 and bounds.y1 <= box.y1 + 1,
                    "Text outside page: " + artist.get_text())
            text_records.append(dict(text=artist.get_text(), font_pt=artist.get_fontsize(), font_style=artist.get_fontstyle(), font_weight=artist.get_fontweight(),
                                     x0_mm=bounds.x0 / fig.dpi * 25.4, y0_mm=bounds.y0 / fig.dpi * 25.4,
                                     x1_mm=bounds.x1 / fig.dpi * 25.4, y1_mm=bounds.y1 / fig.dpi * 25.4))
    require(len(curve_checks) == 48 and len(bar_checks) == 7, "Unexpected rearranged series count")
    return fig, curve_checks, bar_checks, text_records, caption_audit


PANEL_CROPS = {
    "a": ("arabidopsis", 0., 53.),
    "b": ("maize", 53., 98.),
    "c": ("wheat", 98., 143.),
    "shared_legend": ("legend", 144., 190.),
}


def export_panels(pdf_path, png_path, output):
    panel_dir = output / "panels"
    panel_dir.mkdir(exist_ok=True)
    with Image.open(png_path) as image:
        for panel, (species, top, bottom) in PANEL_CROPS.items():
            page = PdfReader(pdf_path).pages[0]
            box = RectangleObject([0, (190 - bottom) * 72 / 25.4, 183 * 72 / 25.4, (190 - top) * 72 / 25.4])
            page.mediabox = box
            page.cropbox = box
            writer = PdfWriter()
            writer.add_page(page)
            stem = f"panel_{panel}_{species}"
            with (panel_dir / (stem + ".pdf")).open("wb") as handle:
                writer.write(handle)
            image.crop((0, round(top / 190 * image.height), image.width, round(bottom / 190 * image.height))).save(panel_dir / (stem + ".png"), dpi=(300, 300))


def main():
    repository = Path(__file__).resolve().parents[3]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=repository / "figure/data/figure3")
    parser.add_argument("--output", "--output-dir", dest="output", type=Path, default=repository / "figure/results/figure3")
    parser.add_argument("--font-dir", type=Path, help="Directory with licensed Arial regular/italic/bold TTFs")
    parser.add_argument("--include-a4", action="store_true", help="Also generate the optional captioned A4 review sheet")
    parser.add_argument("--skip-panels", action="store_true", help="Omit row crops and shared-legend exports")
    args = parser.parse_args()
    data_dir, output = args.data_dir.resolve(), args.output.resolve()
    for protected in (repository / "figure/data", repository / "figure/plotting", repository / "figure/preview"):
        require(output != protected and protected not in output.parents and output not in protected.parents, "Output must not overwrite packaged inputs or references")
    config, arrays, curves, bars = load_frozen(data_dir)
    classes = config["classes"]
    consensus, consensus_rows = load_consensus(data_dir / "motif_ppms.json", classes)
    fonts = configure(args.font_dir)
    caption = Path(__file__).with_name("figure_caption.txt").read_text(encoding="utf-8-sig")
    output.mkdir(parents=True, exist_ok=True)
    products, all_curve_checks, all_bar_checks = {}, [], []
    for mode in (["artwork", "A4"] if args.include_a4 else ["artwork"]):
        fig, cc, bc, layout, caption_audit = draw(curves, config["y_bindings"], classes, bars, config["totals"], mode, caption, consensus)
        pdf_name = PREFIX + ("_artwork_183x190mm.pdf" if mode == "artwork" else "_A4.pdf")
        png_name = PREFIX + ("_artwork_300dpi.png" if mode == "artwork" else "_A4.png")
        fig.savefig(output / pdf_name, metadata={"Title": "Model contributions and motif positions by species", "Subject": "Figure 3; frozen raw means and gene-anchor seqlet instance counts"})
        fig.savefig(output / png_name, dpi=300)
        plt.close(fig)
        all_curve_checks.extend(cc)
        all_bar_checks.extend(bc)
        for name in (pdf_name, png_name):
            products[name] = {"sha256": sha(output / name), "bytes": (output / name).stat().st_size}
    if not args.skip_panels:
        export_panels(output / (PREFIX + "_artwork_183x190mm.pdf"), output / (PREFIX + "_artwork_300dpi.png"), output)
        for path in sorted((output / "panels").glob("*")):
            products[path.relative_to(output).as_posix()] = {"sha256": sha(path), "bytes": path.stat().st_size}
    receipt = {"schema": "figure3_plot_verification_v1", "passed": True, "figure": "Figure 3",
               "paths_relative_to": "output directory", "products": products, "script_sha256": sha(__file__),
               "input_sha256": config["input_sha256"], "array_count": len(arrays), "bar_table_rows": 420,
               "all_plotted_arrays_exact": True, "consensus_legend": consensus_rows,
               "curve_checks": all_curve_checks, "bar_checks": all_bar_checks,
               "totals": config["totals"], "artwork_mm": [183, 190], "fonts": fonts,
               "font_bytes_match_reference": fonts == config["reference_fonts"],
               "environment": {"python": platform.python_version(), "numpy": np.__version__, "matplotlib": matplotlib.__version__},
               "scope": "Exact redraw of frozen summary arrays, not reanalysis of raw experimental/model inputs.",
               "visual_validation": "Run verify_figure3.py for actual PDF rendering and pixel comparison."}
    (output / "plot_verification.json").write_text(json.dumps(receipt, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"passed": True, "outputs": list(products), "font_bytes_match_reference": receipt["font_bytes_match_reference"]}))


if __name__ == "__main__":
    main()
