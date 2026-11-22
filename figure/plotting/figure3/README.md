# Figure 3: base contributions and motif positions

This module redraws the selected **183 × 190 mm** Figure 3, with one species per row and three columns: TSS-centred base contributions, TES-centred base contributions, and motif positions. The selected [vector PDF](../../preview/figure3/GROseq_species_rows_consensus_legend_artwork_183x190mm.pdf) and [300 dpi preview](../../preview/figure3/GROseq_species_rows_consensus_legend_artwork_300dpi.png) preserve the original bytes. Figure 3 is intentionally not resized to fit a different journal-height convention.

## Run

From the repository root:

```sh
python -m pip install -r figure/plotting/figure3/requirements.txt
python figure/plotting/figure3/plot_figure3.py
```

The default destination is `figure/results/figure3/`. Paths are resolved from the script location, so an absolute script path also works from any other working directory. `--output` (alias `--output-dir`) selects a different output directory. The packaged data and reference directories are protected from output overwrites.

Arial regular, italic and bold must be installed. Licensed fonts are not redistributed. If needed, provide a directory containing `arial.ttf`, `ariali.ttf` and `arialbd.ttf`:

```sh
python figure/plotting/figure3/plot_figure3.py --font-dir /path/to/Arial --output /path/to/output
```

The drawing, row exports and Figure 3-only batch checks use Python, NumPy, Matplotlib, Pillow and pypdf. The checked environment was Python 3.12.14, NumPy 2.5.4, Matplotlib 3.11.2, Pillow 13.0.0 and pypdf 6.21.4. Arial file hashes are recorded in [plot_config.json](../../data/figure3/plot_config.json); identical font files and rendering versions matter for pixel equivalence. Poppler is only needed for the independent PDF render comparison below. Reproducing other figures through the shared batch command retains those figures' separate dependencies.

Default products are the original artwork PDF/PNG names, three vector row crops and their PNG counterparts under `panels/`, a separate shared-legend crop, and `plot_verification.json`. `--include-a4` additionally creates the captioned A4 review sheet; this optional sheet is not the selected Figure 3 artwork. `--skip-panels` explicitly omits cropped exports.

## Panels and coordinate meanings

| Panel | Species | Frozen array prefixes | Vector crop from full artwork |
| --- | --- | --- | --- |
| a | *Arabidopsis thaliana* | `a__arabidopsis`, `b__arabidopsis` | 183 × 53 mm; includes column headings |
| b | *Zea mays* | `a__maize`, `b__maize` | 183 × 45 mm |
| c | *Triticum aestivum* | `a__wheat`, `b__wheat` | 183 × 45 mm |

All panels use `draw()` in [plot_figure3.py](plot_figure3.py); [panel_map.json](panel_map.json) specifies inputs and crop boundaries. Row crops are contextual excerpts: column headings, axis titles and legends are shared in the complete artwork. The shared-legend crop is 183 × 46 mm. Cropping does not redraw or rescale the original vector chart objects.

Left/middle: 2,001 raw, unsmoothed positions from −1,000 to +1,000 bp inclusive around each anchor, in transcriptional orientation. The y-axis is mean DeepLIFT attribution to the pre-sigmoid logit. Positive and negative contributions for each A/C/G/T channel were averaged separately over the same valid-gene denominator. Dark/pale curves indicate attribution sign, not DNA strand. N is selected cohort size; n(x) is the position-specific valid-gene count. Original per-species y-limits are retained, with matching TSS/TES scales within each species.

Right: raw **gene-anchor seqlet instances** in 50-bp bins. TSS [−1,000, 500) and TES [−500, 1,000) are concatenated, with TES composite position = relative position + 1,000. The dotted join at composite 500 is not a continuous gene-body axis. Each species has the same y-range, 0–15. The support ≥30 selection was applied before display cropping; the displayed counts are 159/69/28 for Arabidopsis/maize/wheat. They are not discovery supports, normalized rates or genome-wide motif-scan hits. A physical seqlet can map to more than one eligible gene anchor.

The five frozen classes are exploratory sequence-similarity groupings, without TF identity, evolutionary homology or shared-function assignments. The source rule required ≥10 bp overlap, ≥0.75 self-information coverage for both motifs and flattened-PPM Pearson ≥0.8 in forward or reverse-complement orientation, with complete linkage. This package preserves those class assignments; it does not rerun alignment, clustering or a significance test. The historical SW tree was not the source of these five classes.

The legend shows seven separate 14-bp original-orientation PPM argmax consensuses. C1 and C5 each retain two source motifs; Zm-M2 remains poly-T in the figure and was reverse-complemented only for grouping. A consensus does not imply every contributing seqlet matches it exactly. See [consensus_legend.tsv](../../data/figure3/consensus_legend.tsv) and the [caption](figure_caption.txt).

## Reproduction checks and boundary

```sh
python figure/plotting/figure3/verify_figure3.py --pdftoppm /path/to/pdftoppm
```

The default validator requires the complete artwork and exactly three species rows plus the shared legend, in PDF and PNG. It renders the reference and regenerated PDF with identical Poppler settings, compares pixels, compares the direct 300 dpi PNG pixels, and checks one-page dimensions, embedded Arial TrueType fonts and vector content. Use `--results` for a custom output folder. `--skip-panels` explicitly limits validation to the complete figure.

[reference_validation/reproduction_validation.json](reference_validation/reproduction_validation.json) records the actual checks, including zero differing pixels at 180 dpi and unchanged 300 dpi PNG pixels. [reference_validation/visual_review.json](reference_validation/visual_review.json) records inspection of the actual final PDF renders and row crops. PDF hashes may differ after redrawing because of metadata, despite identical rendered pixels.

This package exactly redraws the **frozen summary arrays and counts**. It does not recompute model inference, DeepLIFT references, seqlet discovery/FDR, cohort selection, gene-anchor mappings or motif classification. Source files and selected-field conversions are identified in [source_manifest.json](source_manifest.json) and the [data manifest](../../data/figure3/data_manifest.json), without disclosing private machine paths.
