"""Exact full-reference logo and all-pair pagination functions."""
from pathlib import Path
from types import SimpleNamespace
import hashlib,json,math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Patch,PathPatch
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D
import textwrap
SPECIES={"arabidopsis":"Arabidopsis thaliana","maize":"Zea mays","wheat":"Triticum aestivum"}
BASE_COLORS=dict(A="#009E73",C="#0072B2",G="#D81B60",T="#E69F00")
PAGE_W,PAGE_H=210.,297.
LOGO_LEFT,LOGO_WIDTH=51.,104.
def require(condition, message):
    if not condition:
        raise ValueError(message)


def matrix(ppm):
    p = np.asarray(ppm, dtype=float)
    require(p.ndim == 2 and p.shape[1] == 4 and len(p) > 0, "Invalid PPM shape")
    require(np.isfinite(p).all() and (p >= 0).all(), "Invalid PPM values")
    require(np.allclose(p.sum(axis=1), 1, atol=1e-4, rtol=0), "PPM rows not normalized within decimal tolerance")
    return p / p.sum(axis=1, keepdims=True)


def text_mm(fig, x, top, value, **kwargs):
    return fig.text(x / PAGE_W, 1 - top / PAGE_H, value, **kwargs)


def logo(fig, top, ppm, start, xlim, query_width, paths, query=False, ruler=False):
    p = matrix(ppm)
    height = 6.0
    ax = fig.add_axes([LOGO_LEFT / PAGE_W, 1 - (top + height) / PAGE_H,
                       LOGO_WIDTH / PAGE_W, height / PAGE_H])
    ax.axvspan(0, query_width, color="#EEEEEE", zorder=0)
    info = np.maximum(0, 2 + np.sum(p * np.log2(np.maximum(p, 1e-300)), axis=1))
    require(np.all(info <= 2 + 1e-10), "Invalid information height")
    rendered = []
    for column, values in enumerate(p * info[:, None]):
        bottom = 0.0
        for base_index in np.argsort(values, kind="stable"):
            value = float(values[base_index])
            if value <= 1e-10:
                continue
            base = "ACGT"[base_index]
            path, box = paths[base], paths[base].get_extents()
            transform = Affine2D().translate(-box.x0, -box.y0).scale(.86 / box.width, value / box.height).translate(start + column + .07, bottom)
            ax.add_patch(PathPatch(path, transform=transform + ax.transData, color=BASE_COLORS[base], linewidth=0))
            bottom += value
        rendered.append(bottom)
    require(np.allclose(rendered, info, atol=1e-9, rtol=0), "Logo stacks do not equal information")
    ax.set_xlim(*xlim)
    ax.set_ylim(0, 2)
    ax.spines[["top", "left", "right"]].set_visible(False)
    ax.spines["bottom"].set_color("#275D8A" if query else "#AAAAAA")
    ax.spines["bottom"].set_linewidth(.4)
    ax.set_yticks([0, 2], ["0", "2"] if query else ["", ""])
    ax.tick_params(axis="y", length=0, pad=2, labelsize=7)
    if ruler:
        ticks = sorted(set((int(xlim[0] + 1), 0, query_width, int(xlim[1] - 1))))
        # Avoid adjacent tick labels for near-identical aligned endpoints.
        ticks = [tick for tick in ticks if tick in (0, query_width) or all(abs(tick - anchor) >= 3 for anchor in (0, query_width))]
        ax.set_xticks(ticks)
        ax.tick_params(axis="x", width=.35, length=1.5, pad=1.5, labelsize=7)
    else:
        ax.set_xticks([])
    return dict(full_width=len(p), start=start, end=start + len(p), information_height_verified=True,
                normalized_ppm_sha256=hashlib.sha256(p.tobytes()).hexdigest())


def finish_page(fig):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for artist in fig.texts:
        extent = artist.get_window_extent(renderer)
        require(extent.x0 >= -.5 and extent.y0 >= -.5 and extent.x1 <= fig.bbox.width + .5 and extent.y1 <= fig.bbox.height + .5,
                f"Label outside page: {artist.get_text()}")
        require(artist.get_fontsize() >= 7, "A label is below 7 pt")


def render_pages(records, kind, out, paths, pairs_per_page, fixture):
    chunks = [records[i:i + pairs_per_page] for i in range(0, len(records), pairs_per_page)] or [[]]
    file_stem = "GROseq_JASPAR_best_per_query" if kind == "best" else "GROseq_JASPAR_all_significant_pairs"
    audits, page_records = [], []
    preview_dir = out / ("best_previews" if kind == "best" else "all_pair_previews")
    preview_dir.mkdir(exist_ok=True)
    with PdfPages(out / f"{file_stem}.pdf") as pdf:
        for index, chunk in enumerate(chunks):
            fig = plt.figure(figsize=(PAGE_W / 25.4, PAGE_H / 25.4))
            title = "Best significant JASPAR match per query" if kind == "best" else "All significant JASPAR motif alignments"
            text_mm(fig, 8, 9, title, fontsize=10, weight="bold")
            text_mm(fig, 178, 9, f"{index + 1} / {len(chunks)}", fontsize=7.5, ha="right")
            text_mm(fig, 8, 15, "JASPAR 2026 CORE plants | q < 0.05 | overlap >= 6 bp | complete query and target matrices", fontsize=7.4)
            text_mm(fig, 8, 21, "SYNTHETIC FIXTURE - not research results" if fixture else
                    ("Main display selects the lowest-q reference for each query; all significant pairs are in the companion PDF."
                     if kind == "best" else "Every significant query-target pair is shown. Targets retain their complete length and Tomtom orientation."),
                    fontsize=7, color="#9B2226" if fixture else "#555555")
            if not chunk:
                text_mm(fig, 91.5, 75, "No significant query-reference pairs meet the predefined criteria.", ha="center", fontsize=9)
            page_pairs = []
            for j, (query, ref) in enumerate(chunk):
                top = 29 + j * 27.3
                name = SPECIES[query["species"]]
                text_mm(fig, 8, top, f"{query['query_id']}  |  {name}  |  n = {query['n_seqlets']:,}  |  {query['contribution_sign']} contribution",
                        fontsize=7.5, weight="bold")
                text_mm(fig, 8, top + 6, "GRO-seq motif (query)", fontsize=7.3, color="#275D8A")
                if ref is None:
                    xlim = (-1, query["query_width"] + 1)
                    audits.append(dict(query_id=query["query_id"], row="query", kind=kind,
                                       **logo(fig, top + 3, query["query_ppm"], 0, xlim, query["query_width"], paths, True, True)))
                    text_mm(fig, LOGO_LEFT, top + 18, "No significant reference match (q < 0.05 and overlap >= 6 bp).", fontsize=7.3)
                    page_pairs.append([query["query_id"], None])
                    continue
                xlim = (min(0, ref["target_start"]) - 1, max(query["query_width"], ref["target_end"]) + 1)
                text_mm(fig, 177, top + 6, "q = " + format(ref["q_value"], ".3g"), fontsize=7.2, ha="right")
                tf_lines = textwrap.wrap(ref["tf_name"], width=24)
                require(len(tf_lines) <= 2, "Reference name needs a larger label layout")
                for line_no, tf_line in enumerate(tf_lines):
                    text_mm(fig, 8, top + 13 + 3 * line_no, tf_line, fontsize=7.4)
                text_mm(fig, 8, top + 19, f"JASPAR {ref['target_id']} ({ref['orientation']})", fontsize=7.0)
                species_name = ref["target_species"]
                words = species_name.split()
                short_name = words[0][0] + ". " + " ".join(words[1:]) if len(words) >= 2 else species_name
                text_mm(fig, 8, top + 22, short_name, fontsize=7.0, style="italic")
                text_mm(fig, 177, top + 16, f"overlap {ref['overlap']} bp", fontsize=7.0, ha="right")
                text_mm(fig, 177, top + 20, f"query {100 * ref['query_coverage']:.0f}%", fontsize=7.0, ha="right")
                audits.append(dict(query_id=query["query_id"], row="query", kind=kind,
                                   **logo(fig, top + 3, query["query_ppm"], 0, xlim, query["query_width"], paths, True)))
                audits.append(dict(query_id=query["query_id"], target_id=ref["target_id"], row="reference", kind=kind,
                                   **logo(fig, top + 12, ref["target_ppm_aligned"], ref["target_start"], xlim,
                                          query["query_width"], paths, ruler=True)))
                page_pairs.append([query["query_id"], ref["target_id"]])
            for k, base in enumerate("ACGT"):
                text_mm(fig, 8 + 7 * k, 254, base, fontsize=8, color=BASE_COLORS[base], weight="bold")
            notes = [
                "Both rows: sequence-information logos (0-2 bits) from probability matrices. Gray span: query motif.",
                "Aligned positions (bp) start at query position 0. Each pair has its own horizontal extent; matrices are not trimmed.",
                "Reference (+/-) indicates Tomtom orientation, not contribution sign. Similarity does not establish TF binding or function.",
            ]
            for line, note in enumerate(notes):
                text_mm(fig, 8, 260 + 4 * line, note, fontsize=7)
            finish_page(fig)
            pdf.savefig(fig)
            png_path = preview_dir / f"page_{index + 1:03d}.png"
            fig.savefig(png_path, dpi=180 if kind == "best" else 120)
            if kind == "best":
                fig.savefig(preview_dir / f"page_{index + 1:03d}.svg")
            plt.close(fig)
            page_records.append(dict(page=index + 1, pairs=page_pairs, png=str(png_path.resolve())))
    return dict(pdf=str((out / f"{file_stem}.pdf").resolve()), pages=page_records), audits
