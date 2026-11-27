"""Exact source drawing functions; scientific computations intentionally excluded."""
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
from scipy.cluster.hierarchy import dendrogram
SPECIES=(("arabidopsis","At","Arabidopsis thaliana"),("maize","Zm","Zea mays"),("wheat","Ta","Triticum aestivum"))
BASE=dict(A="#009E73",C="#0072B2",G="#D81B60",T="#E69F00")
SIGN=dict(positive="#D55E00",negative="#0072B2")
PAGE_W,PAGE_H=210.,297.
GLYPHS={}
position=SimpleNamespace(X=np.arange(-1000,2000,50,dtype=np.int64))
def require(ok, message):
    if not ok:
        raise ValueError(message)


def arrsha(array):
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


def label(fig, x, y, content, size=7, **kwargs):
    return fig.text(x/PAGE_W, 1-y/PAGE_H, content, fontsize=size,
                    ha=kwargs.pop("ha", "left"), va=kwargs.pop("va", "center"), **kwargs)


def axes(fig, x, y, width, height):
    return fig.add_axes([x/PAGE_W, (PAGE_H-y-height)/PAGE_H, width/PAGE_W, height/PAGE_H])


def new_page(title, subtitle, fixture=False):
    fig = plt.figure(figsize=(PAGE_W/25.4, PAGE_H/25.4))
    label(fig, 13.5, 12, title, 10, weight="bold")
    label(fig, 13.5, 19, subtitle, 7.2)
    if fixture:
        label(fig, 196.5, 6, "SOFTWARE FIXTURE - NOT NEW SCIENTIFIC RESULTS", 6, ha="right", color="#AA0000")
    return fig


def footer(fig, lines):
    for i, line in enumerate(lines):
        label(fig, 13.5, 266 + 4.2*i, line, 6.4, va="top")


def draw_logo(ax, ppm):
    ppm = np.asarray(ppm, float)
    require(np.isfinite(ppm).all() and (ppm >= 0).all() and np.allclose(ppm.sum(1), 1, atol=1e-5, rtol=0), "Invalid logo PPM")
    p = ppm/ppm.sum(1, keepdims=True)
    information = np.maximum(0, 2+np.sum(p*np.log2(np.maximum(p, 1e-300)), axis=1))
    heights = p*information[:, None]
    for j, values in enumerate(heights):
        bottom = 0.
        for channel in np.argsort(values, kind="stable"):
            height = float(values[channel])
            if height <= 1e-10: continue
            base = "ACGT"[channel]; glyph, box = GLYPHS[base]
            transform = Affine2D().translate(-box.x0, -box.y0).scale(.86/box.width, height/box.height).translate(j+.07, bottom)
            require(abs(glyph.transformed(transform).get_extents().height-height) < 1e-10, "Logo glyph height changed")
            ax.add_patch(PathPatch(glyph, transform=transform+ax.transData, facecolor=BASE[base], lw=0))
            bottom += height
        require(abs(bottom-information[j]) < 1e-9, "Logo total height differs")
    ax.set(xlim=(0, len(ppm)), ylim=(0, 2), yticks=[0, 2], xticks=[.5, len(ppm)-.5], xticklabels=["1", str(len(ppm))])
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=6, length=1.5, pad=1)
    return dict(ppm_sha256=arrsha(ppm), information_bits=information.tolist(), full_columns=len(ppm), complete_matrix_drawn=True)


def logo_pages(motifs, subtitle, fixture, per_page=16):
    if not motifs:
        return
    page_count = math.ceil(len(motifs)/per_page)
    chunk_size = math.ceil(len(motifs)/page_count)
    for start in range(0, len(motifs), chunk_size):
        selected = motifs[start:start+chunk_size]
        rows_on_page = math.ceil(len(selected)/2)
        fig = new_page("Accepted motif sequence profiles", subtitle, fixture)
        label(fig, 196.5, 26, f"Motifs {start+1}-{start+len(selected)} of {len(motifs)}", 6.8, ha="right")
        audit = []
        for index, motif in enumerate(selected):
            col, row = divmod(index, rows_on_page)
            x, y = 22+94*col, 39+27*row
            sign = motif["contribution_sign"]
            label(fig, x, y-4, f"{motif['catalogue_id']} | n={motif['n_seqlets']:,} | {'+' if sign == 'positive' else '-'}", 7.3,
                  weight="bold", color=SIGN[sign])
            ax = axes(fig, x, y, 77, 13)
            record = draw_logo(ax, motif["ppm"])
            label(fig, x+38.5, y+19, motif["consensus"], 6.2, ha="center")
            record["catalogue_id"] = motif["catalogue_id"]; audit.append(record)
        footer(fig, ["Complete motifs in their original orientation; n is the number of supporting seqlets.",
                     "Letter height = nucleotide probability x column information (bits); uniform background.",
                     "No small-sample correction or display pseudocount. Colors denote A (green), C (blue), G (pink), T (gold).",
                     "Label + / - denotes model contribution. Sequence similarity alone does not identify a TF or function.",
                     "Source clustering used support 30; support 60 is a post-clustering reporting filter."])
        yield fig, audit


def tree_pages(tree, motifs, subtitle, fixture, leaves_per_page=48):
    if tree["status"] != "tree_complete":
        return
    ids = tree["catalogue_ids"]
    lookup = {m["catalogue_id"]: m for m in motifs}
    for first in range(0, len(ids), leaves_per_page):
        last = min(len(ids), first+leaves_per_page)
        fig = new_page("Motif sequence-similarity tree", subtitle, fixture)
        label(fig, 196.5, 26, f"Leaves {first+1}-{last} of {len(ids)}", 6.8, ha="right")
        ax = axes(fig, 27, 34, 146, 220)
        result = dendrogram(np.asarray(tree["sw_linkage"]), orientation="left", labels=ids,
                            color_threshold=0, above_threshold_color="#777777", ax=ax, leaf_font_size=6.3)
        require(set(result["ivl"]) == set(ids), "Dendrogram leaf identities differ")
        ticks = np.arange(len(ids))*10+5
        ax.set_yticks(ticks[first:last], result["ivl"][first:last])
        ax.set_ylim(10*first, 10*last)
        for tick in ax.get_yticklabels(): tick.set_color(SIGN[lookup[tick.get_text()]["contribution_sign"]])
        ax.tick_params(axis="x", labelsize=6.5)
        ax.set_xlabel("Linkage height (distance-profile units)", fontsize=7)
        ax.spines[["top", "right", "left"]].set_visible(False)
        footer(fig, ["One complete average-linkage tree; pages show consecutive leaf slices with the same horizontal scale.",
                     "Distances use forward/RC Smith-Waterman/ALLR comparisons of accepted motif count matrices.",
                     "Orange labels: positive model contribution; blue labels: negative. Internal branches are unclassified.",
                     "This is sequence similarity, not evolutionary distance. No TF identity or shared function is inferred."])
        yield fig, dict(first_leaf=first, last_leaf_exclusive=last, all_leaf_order=result["ivl"],
                        displayed_leaves=result["ivl"][first:last], x_limits=ax.get_xlim())
