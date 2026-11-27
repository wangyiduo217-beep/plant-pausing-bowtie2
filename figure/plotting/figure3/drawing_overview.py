"""Exact representative-page drawing and selection functions."""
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
SPECIES={"arabidopsis":"Arabidopsis thaliana","maize":"Zea mays","wheat":"Triticum aestivum"}
COLORS=dict(A="#009E73",C="#0072B2",G="#D81B60",T="#E69F00")
W,H=210.,297.
SELECTION_RULE="One significant pair per species and model-contribution sign; ascending q value, p value, query ID, target ID."
STEM="representative_Arial_review"
def require(condition, message):
    if not condition:
        raise ValueError(message)


def select(data, completed):
    groups, selected = [], []
    for species in SPECIES:
        for sign in ("positive", "negative"):
            queries = [q for q in data["queries"] if q["species"] == species and q["contribution_sign"] == sign]
            pairs = [(q, r) for q in queries for r in q["references"]]
            pairs.sort(key=lambda qr: (qr[1]["q_value"], qr[1]["p_value"], qr[0]["query_id"], qr[1]["target_id"]))
            group = dict(species=species, contribution_sign=sign, complete=species in completed,
                         n_query_motifs=len(queries), n_matched_query_motifs=sum(bool(q["references"]) for q in queries),
                         n_significant_pairs=len(pairs), selection_status="selected" if pairs else
                         ("no_significant_match" if queries else ("no_retained_motif" if species in completed else "incomplete_species")))
            if pairs:
                query, ref = pairs[0]
                selected.append((query, ref))
                group.update(query_id=query["query_id"], target_id=ref["target_id"], q_value=ref["q_value"],
                             p_value=ref["p_value"], n_seqlets=query["n_seqlets"], tf_name=ref["tf_name"],
                             reference_species=ref["target_species"], orientation=ref["orientation"], overlap=ref["overlap"])
            groups.append(group)
    return groups, selected


def text(fig, x, y, value, **kwargs):
    return fig.text(x / W, 1 - y / H, value, **kwargs)


def matrix(ppm):
    p = np.asarray(ppm, dtype=float)
    require(p.ndim == 2 and p.shape[1] == 4 and np.all(np.isfinite(p)) and np.all(p >= 0), "Invalid PPM")
    require(np.allclose(p.sum(axis=1), 1, atol=1e-4, rtol=0), "Invalid PPM row sums")
    return p / p.sum(axis=1, keepdims=True)


def draw_logo(fig, left, top, ppm, start, extent, query_width, glyphs, query=False, ruler=False):
    height, width = 8.7, 83.5
    ax = fig.add_axes([left / W, 1 - (top + height) / H, width / W, height / H])
    p = matrix(ppm)
    ax.axvspan(0, query_width, color="#EEEEEE", zorder=0)
    information = np.maximum(0, 2 + np.sum(p * np.log2(np.maximum(p, 1e-300)), axis=1))
    stacks = []
    for column, heights in enumerate(p * information[:, None]):
        bottom = 0.0
        for base_index in np.argsort(heights, kind="stable"):
            h = float(heights[base_index])
            if h <= 1e-10:
                continue
            base = "ACGT"[base_index]
            path = glyphs[base]
            box = path.get_extents()
            transform = (Affine2D().translate(-box.x0, -box.y0)
                         .scale(.86 / box.width, h / box.height).translate(start + column + .07, bottom))
            ax.add_patch(PathPatch(path, transform=transform + ax.transData, color=COLORS[base], linewidth=0))
            bottom += h
        stacks.append(bottom)
    require(np.allclose(stacks, information, atol=1e-9, rtol=0), "Logo information-height check failed")
    ax.set_xlim(*extent)
    ax.set_ylim(0, 2)
    ax.spines[["top", "left", "right"]].set_visible(False)
    ax.spines["bottom"].set_color("#275D8A" if query else "#AAAAAA")
    ax.spines["bottom"].set_linewidth(.4)
    ax.set_yticks([0, 2], ["0", "2"])
    ax.tick_params(axis="y", length=0, pad=2, labelsize=7)
    if ruler:
        ticks = sorted({int(extent[0] + 1), 0, query_width, int(extent[1] - 1)})
        ticks = [v for v in ticks if v in (0, query_width) or all(abs(v - anchor) >= 4 for anchor in (0, query_width))]
        ax.set_xticks(ticks)
        ax.tick_params(axis="x", labelsize=7, width=.35, length=1.5, pad=1.5)
    else:
        ax.set_xticks([])
    return dict(full_width=len(p), start=start, end=start + len(p), information_height_verified=True,
                normalized_ppm_sha256=hashlib.sha256(p.tobytes()).hexdigest())


def short_species(value):
    parts = value.split()
    return parts[0][0] + ". " + " ".join(parts[1:]) if len(parts) >= 2 else value


def draw(args, data, groups, selected):
    plt.rcParams.update({"font.family": "Arial", "font.size": 7.5, "pdf.fonttype": 42,
                         "ps.fonttype": 42, "svg.fonttype": "none", "axes.unicode_minus": False})
    fig = plt.figure(figsize=(W / 25.4, H / 25.4))
    glyphs = {b: TextPath((0, 0), b, size=1, prop=FontProperties(family="Arial", weight="bold")) for b in "ACGT"}
    text(fig, 13.5, 13, "Representative JASPAR sequence-information logos", fontsize=10, weight="bold")
    text(fig, 13.5, 19, "Final motif support >=60 | JASPAR 2026 CORE plants | q < 0.05; overlap >=6 bp", fontsize=7.6)
    text(fig, 13.5, 25, f"{data['n_queries']:,} query motifs; {data['n_matched_queries']:,} matched; "
         f"{data['n_significant_pairs']:,} significant pairs; {len(selected)} representative pairs shown", fontsize=7.6)
    if args.fixture or args.allow_partial:
        text(fig, 196.5, 8, "SYNTHETIC FIXTURE - NOT RESEARCH RESULTS" if args.fixture else "INTERIM: INCOMPLETE SPECIES",
             fontsize=7, weight="bold", color="#9B2226", ha="right")
    text(fig, 56.5, 34, "Positive model contribution", fontsize=8.2, weight="bold", ha="center")
    text(fig, 153.5, 34, "Negative model contribution", fontsize=8.2, weight="bold", ha="center")
    chosen = {(q["species"], q["contribution_sign"]): (q, r) for q, r in selected}
    audited = []
    for row_index, species in enumerate(SPECIES):
        top = 43 + 63 * row_index
        text(fig, 13.5, top, "abc"[row_index], fontsize=10, weight="bold")
        text(fig, 19, top, SPECIES[species], fontsize=9, style="italic")
        for col_index, sign in enumerate(("positive", "negative")):
            left = 13.5 + 97 * col_index
            group = next(g for g in groups if g["species"] == species and g["contribution_sign"] == sign)
            text(fig, left, top + 6, f"{group['n_query_motifs']} motifs; {group['n_matched_query_motifs']} matched; "
                 f"{group['n_significant_pairs']} significant pairs", fontsize=7.3, color="#555555")
            if (species, sign) not in chosen:
                phrase = {"no_significant_match": "No significant database match",
                          "no_retained_motif": "No motif retained at support >=60",
                          "incomplete_species": "Species analysis incomplete"}[group["selection_status"]]
                text(fig, left + 43, top + 28, phrase, fontsize=8, ha="center", color="#666666")
                continue
            query, ref = chosen[(species, sign)]
            text(fig, left - 3, top + 32, "Information (bits)", fontsize=7.2,
                 rotation=90, ha="center", va="center")
            text(fig, left, top + 13, f"{query['query_id']} (GRO-seq query) | n = {query['n_seqlets']:,}", fontsize=8,
                 weight="bold", color="#275D8A")
            extent = (min(0, ref["target_start"]) - 1, max(query["query_width"], ref["target_end"]) + 1)
            audited.append(dict(query_id=query["query_id"], row="query", **draw_logo(
                fig, left + 3, top + 16, query["query_ppm"], 0, extent, query["query_width"], glyphs, query=True)))
            # The reference label and statistics are separate lines to retain their full names.
            text(fig, left, top + 31, f"JASPAR: {ref['tf_name']} | {ref['target_id']} ({ref['orientation']})", fontsize=7.7)
            text(fig, left, top + 36, short_species(ref["target_species"]), fontsize=7.2, style="italic")
            text(fig, left + 86, top + 36, f"q = {ref['q_value']:.3g}; overlap {ref['overlap']} bp", fontsize=7.2, ha="right")
            audited.append(dict(query_id=query["query_id"], target_id=ref["target_id"], row="reference", **draw_logo(
                fig, left + 3, top + 39, ref["target_ppm_aligned"], ref["target_start"], extent,
                query["query_width"], glyphs, ruler=True)))
            text(fig, left + 44, top + 56, "Aligned position (bp)", fontsize=7, ha="center")
    for i, base in enumerate("ACGT"):
        text(fig, 13.5 + 8 * i, 237, base, fontsize=8.5, weight="bold", color=COLORS[base])
    text(fig, 53, 237, "Both rows: information (0-2 bits). Gray span: full query motif.", fontsize=7.3)
    notes = [
        "Query and reference use probability matrices: letter height = probability x (2 - entropy), not base attribution.",
        "One pair is selected per species and contribution sign: smallest q, then p, query ID and target ID.",
        "Matched denotes a query with at least one significant target; all other queries and pairs are in the appendix.",
        "Full matrices are retained. Each pair has its own horizontal extent; positions start at query position 0.",
        "Reference (+/-) is alignment orientation, not contribution sign. q values are original Tomtom-reported values.",
        "Similarity does not establish TF binding or regulatory function. These examples are not all detected motifs.",
    ]
    for i, note in enumerate(notes):
        text(fig, 13.5, 244 + i * 4.5, note, fontsize=7)
    text(fig, 13.5, 275, "Complete catalogue and all significant alignments: companion full-results appendix.", fontsize=7.2)
    text(fig, 13.5, 280, "Data: motif_catalogue.json; all_significant_alignments.tsv. n: supporting seqlets.", fontsize=7, color="#555555")
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    text_checks = []
    for artist in fig.texts:
        extent = artist.get_window_extent(renderer)
        require(artist.get_fontsize() >= 7, "Font below 7 pt")
        require(extent.x0 >= -.5 and extent.y0 >= -.5 and extent.x1 <= fig.bbox.width + .5 and extent.y1 <= fig.bbox.height + .5,
                f"Label extends outside A4: {artist.get_text()}")
        text_checks.append(dict(text=artist.get_text(), fontsize=artist.get_fontsize(), within_page=True))
    for extension in ("pdf", "png", "svg"):
        fig.savefig(args.output / f"{STEM}.{extension}", dpi=300)
    plt.close(fig)
    return audited, text_checks
