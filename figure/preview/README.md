# Current figure previews

Each selected figure is shown in full below. Open its PDF to inspect fine text;
follow **Drawing scripts** to find the complete-figure and individual-panel
commands. The [script index](../plotting/README.md#selected-final-figures-script-index)
also maps every figure to its inputs and entry files.

These are the unchanged author-selected references. Regenerated files go to
the local `figure/results/` directory.

## Figure 1 — Workflow, model and evaluation composite

[![Complete workflow, model and evaluation composite, all panels a–n and caption](figure1/GROseq_combined_A4_preview.png)](figure1/GROseq_combined_v2_A4.pdf)

[Original A4 PDF with caption](figure1/GROseq_combined_v2_A4.pdf) ·
[Drawing scripts and panel mapping](../plotting/figure1/README.md) ·
[Plot data](../data/figure1/)

The complete figure includes the GRO-seq workflow (a), model architecture (b),
three genomic track groups (c, g, k), six strand-specific scatter panels
(d/e, h/i, l/m), and pooled-strand ROC/PR curves (f, j, n).
The a/b schematic is preserved vector artwork under the drawing module's
`assets/` directory; numeric panels can be redrawn from their supplied data.
The module exports all 14 panels separately.

## Figure 2 — Cross-species radar and genomic tracks

[![Complete cross-species radar and track composite, panels a–f](figure2/GROseq_radar_tracks_with_legend_preview.png)](figure2/GROseq_radar_tracks_with_legend_A4.pdf)

[Original A4 PDF with caption](figure2/GROseq_radar_tracks_with_legend_A4.pdf) ·
[183 × 210 mm artwork PDF](figure2/GROseq_radar_tracks_artwork_183x210mm.pdf) ·
[Drawing scripts](../plotting/figure2/README.md) ·
[Plot data](../data/figure2/README.md)

Panels a–c combine pooled Pearson r, micro AUROC and P85 micro Jaccard without
normalization. Panels d–f show the three selected 100-kb genomic examples.

## Figure 3 — Nucleotide contributions and motif positions

[![Complete Figure 3: three species rows a–c with TSS and TES contributions, motif positions and the expanded consensus-sequence legend](figure3/GROseq_species_rows_consensus_legend_artwork_300dpi.png)](figure3/GROseq_species_rows_consensus_legend_artwork_183x190mm.pdf)

[Original 183 × 190 mm artwork PDF](figure3/GROseq_species_rows_consensus_legend_artwork_183x190mm.pdf) ·
[Complete 300-dpi PNG](figure3/GROseq_species_rows_consensus_legend_artwork_300dpi.png) ·
[Drawing scripts and panels a–c](../plotting/figure3/README.md) ·
[Full caption](../plotting/figure3/figure_caption.txt) ·
[Plot data](../data/figure3/) ·
[Statistical definitions](../docs/publication-figures.md#figure-3-nucleotide-contributions-and-motif-positions)

**Figure 3. Model contributions and motif positions across three plant species.**
Rows a–c show Arabidopsis, maize and wheat, respectively. Left and middle:
unsmoothed nucleotide contributions around the annotated TSS and gene end
(TES), averaged over 25 dinucleotide-shuffled references. Positive and negative
contributions share the denominator of all genes valid at each position;
dark and pale curves distinguish their signs. Both regions span ±1,000 bp
in transcriptional orientation.

Right: raw gene-anchor seqlet-instance counts in 50-bp bins, coloured by five
descriptive classes from seven motifs with minimum final support 30, before
display cropping. The TSS segment [−1,000, 500) and TES segment [−500, 1,000)
are concatenated at the dotted line; this is not a continuous gene-body axis.
The three rows contain 159, 69 and 28 displayed instances. A physical seqlet
may map to multiple eligible gene anchors. These counts are neither normalized
rates nor genome-wide motif-scan hits; all retained motifs have positive
contributions.

The expanded legend gives the most probable base at each of the 14 PPM positions
in the original motif orientation. Individual seqlets need not match that
consensus exactly. Zm-M2 remains poly-T in the legend and was reverse-complemented
when grouped with At-M1. C1 and C5 each retain two distinct source motifs.
The classes describe exploratory sequence similarity, without TF identity,
evolutionary homology or shared-function assignments.

## Figure S1 — Regional correlation and mean signal

[![Complete six-panel regional correlation and mean-signal figure](figureS1/preview.png)](figureS1/region_signal_six_panels_A4.pdf)

[Original A4 PDF](figureS1/region_signal_six_panels_A4.pdf) ·
[Drawing scripts and panels a–f](../plotting/figureS1/README.md) ·
[Summary data](../data/figureS1/) ·
[Full window data](../data/regional/README.md)

Bars show region-specific Pearson correlations; the independent right axis
shows mean experimental CPM. Each species has separate plus/minus panels.

## Figure S2 — CPM deciles with grouped strands

[![Complete selected CPM-decile figure](figureS2/GROseq_CPM_deciles_grouped_strands_A4.png)](figureS2/reference/GROseq_CPM_deciles_grouped_strands_A4.pdf)

[Original A4 PDF](figureS2/reference/GROseq_CPM_deciles_grouped_strands_A4.pdf) ·
[Drawing scripts and panels a–c](../plotting/figureS2/README.md) ·
[Plot data](../data/figureS2/README.md)

The plus/minus strands remain separately ranked and calculated. Points and
95% intervals use the frozen statistics; the layout does not pool strands.
