# Figure 3: contributions, motif similarity and JASPAR alignments

The current Figure 3 is the author-selected **two-page A4 PDF**. Page 1 has panels a-e; page 2 restarts at a-c. Its original review footer and panel letters are retained byte-for-byte. It replaces the earlier 183 x 190 mm Figure 3; that version remains in Git history and the original research archive.

[Complete two-page PDF](../../preview/figure3/GROseq_primary_integrated_two_pages_A4.pdf) · [Full previews](../../preview/figure3/README.md) · [Inputs](../../data/figure3/README.md) · [Panel map](panel_map.json)

## Reproduce from any working directory

```sh
python /path/to/repository/figure/plotting/figure3/plot_figure3.py --font-dir /path/to/Arial
python /path/to/repository/figure/plotting/figure3/verify_figure3.py --pdftoppm /path/to/pdftoppm
```

From the repository root, the batch entry is `python figure/plotting/reproduce_all.py --figures figure3 --font-dir /path/to/Arial`. Install `requirements.txt` in a separate plotting environment. Arial regular/bold/italic/bold-italic files are required and are not distributed. `--output` selects a separate generated-results directory; `--data` selects an equivalent input package. Default output is `figure/results/figure3/`, excluded from Git. `provenance/original_build_two_page_figures.py` is a source record, not another current entry point.

## Outputs and exact scope

The entry creates the two-page A4 PDF, both 183 x 170 mm artwork pages as PDF/SVG/300-dpi PNG, plain-text captions and numeric/layout validation. All 48 raw curves (2,001 positions each), 420 bin rows, seven original PPMs, the frozen tree and all 22 JASPAR pairs are retained. A4 places each vector artwork at scale 1:1. Ordinary artwork labels use Arial 5.5-7 pt; panel letters are bold 8 pt. Species names are italic and text labels black. The two complete-page artwork exports are the supported separate exports; row-only exports from the superseded version are retired.

The primary version uses same-sign candidate pools >100 and support >=30: At3/Zm3/Ta1 motifs and five C classes. All retained motifs are positive, which does not mean negative contributions are absent. Raw bars are gene-anchor seqlet instances, not normalized rates or the motif support count. TSS/TES totals are 63/96, 25/44 and 20/8. The 50-bp bins concatenate TSS [-1000,500) and TES [-500,1000).

The tree is the frozen **Smith-Waterman/ALLR distance-profile rows -> Euclidean distances -> average linkage** background tree. Its linkage heights, topology and leaf order are unchanged. Ring colors come from separate long-overlap PCC/complete-link classes; the five C colors are **not a cut of this tree**. Logos retain all 14 original-orientation PPM columns. Database matching is separate: all 7/4/11 At-M1/At-M3/Zm-M2 pairs are shown, with 14 unique references, full matrices, actual offsets/RCs, global x=[-6,24] and 0-2 bits. Sequence similarity does not establish TF identity, binding or function.

No attribution, model inference, discovery, clustering, Tomtom comparison, training or server activity is rerun. The input JSON views omit machine paths and obsolete historical status while retaining every plotted scientific value. [Source identities](source_manifest.json) document this curation; arrays, count tables, consensus tables and reference PDF remain byte-identical.

## Verification and documentation

`verify_figure3.py` compares all four PDF pages at the same renderer/DPI and both 300-dpi PNG arrays, checks vector structure/embedded Arial, and compares normalized numeric mappings with the selected package. [Publication review](reference_validation/publication_review.json) records the actual relocated checks. English captions are [page 1](page1_figure_caption.txt) and [page 2](page2_figure_caption.txt).

The accompanying [Methods/Results document package](../../docs/figure3/README.md) records complete contribution and motif methods. It is separate from the plotting entry and does not redefine the background tree or the five classes.
