# Definitions for Figures 1, 2, 3, S1 and S2

All primary figures refer to repeat-retained `strand_seiplant_v1`, with 14 Arabidopsis, **5 wheat**, and 3 maize SRX libraries. The complete formal held-out evaluation windows contain 45,066 / 98,656 / 49,786 records. The two prediction columns always retain genomic plus/minus order. Figure 3 uses a separately constructed gene-anchor cohort on the held-out chromosomes; its gene and seqlet counts are not counts of these evaluation windows.

The experimental libraries also supplied training labels. Figures 1, S1 and S2 evaluate each species' own model on held-out genomic windows/chromosomes; this is not independent-library validation. Figure 2 additionally evaluates cross-species model transfer; see its [methods and input definitions](../plotting/figure2/README.md).

## Experimental signal versus training target

The regression target used for model training is the confidence-weighted experimental consensus overlap within each 1,024-bp window, divided by 1,024 and rounded to 0.1. Background examples have targets (0, 0). See the model guide for interval construction and support requirements.

The x values in the current correlation figures are a different diagnostic measurement: count eligible aligned SE/read-1 **5-prime endpoints** within the same 1,024-bp window, normalize each SRX by its own full-library eligible endpoint count (CPM), then average SRX CPMs equally. Plot `log2(1 + mean CPM)`. This is not RPKM, per-base coverage, a mean of 128-bp display bins, or the mean of separately logged SRX CPMs.

The correlation y values are `log2(1 + predicted score)`. Pearson r is computed on the displayed transformed pairs; Spearman rho uses their ranks. Figure 1 ordinary least squares is refitted on all displayed test windows. No prediction-score threshold is applied to the final evaluation figures.

## Regional signals and tracks

See [the numbered plotting entry points and settings](../plotting/README.md). The shared regional tables include exact coordinates, region assignments, raw mean CPM, raw prediction scores, and transformed values. They preserve source numeric precision and original row identity. Counts label windows, not biological replicates.

Track example coordinates are explicitly recorded with their inputs. Figure 1 uses 80-kb displays for wheat and maize and 40 kb for Arabidopsis. Figure 2 has three separate 100-kb examples. These loci were selected for experimental peaks and agreement. Whole-test correlations/ROC metrics, rather than selected loci, quantify general performance.

## ROC/PR: positive-label definition

For each held-out 1,024-bp window and each strand, a positive binary truth label means **at least one base** intersects an experimental consensus interval on that same strand. Thus `labels_full == (overlap_bp > 0)`. This is not a threshold on the rounded training score, predicted probability, or experimental CPM. The figure pools plus/minus records in row-major order without dropping observations.

The committed NPZ inputs contain `chrom`, `start0`, `end0`, `predicted` (n x 2), `labels_full` (n x 2), and `overlap_bp` (n x 2), plus matching flattened `truth`/`score` arrays. Loading uses `allow_pickle=False`. All windows remain 1,024 bp.

## HiLearn areas and curve display

`figure/plotting/figure1/roc_pr/plot_publication_roc_pr.py` calls `ROC_plot` and `PR_curve` from the unchanged, installed **HiLearn 0.2.2** module. The source SHA-256 is checked. The module is loaded directly to avoid importing unrelated optional HiLearn models, while remaining a normal external dependency rather than a vendored copy.

Each call resets the NumPy seed to **42**. When there are more than 2,000 unique prediction scores, HiLearn selects up to 2,000 score thresholds, evaluating every threshold on **all** records. This is threshold subsampling, not sample subsampling. The native PR display adds (recall, precision) endpoints (1, 0) and (0, 1); these are display conventions, not observed sample precision.

The legend reports native HiLearn **AUROC** and **PR AUC**. Native PR AUC is a trapezoidal integral including those display endpoints; it must not be relabeled AP. The script also computes exact all-threshold rank AUROC and step-integral average precision independently and stores them under separate names in `metrics.tsv`. The full-reference per-strand/micro/macro metrics are included with the inputs. Minor native-versus-full differences are expected and documented, not silently substituted.

The ROC chance reference is the grey diagonal. The native HiLearn PR diagonal option is disabled: the meaningful PR chance reference is positive prevalence, not a diagonal line.

## Runtime and fonts

Figure 2 requires standard R and Cairo; Figures 1, 3, S1 and S2 use their documented Python environments. Arial is required for the selected typography. The Python ROC/PR dependencies are in `figure/requirements.txt`; `--font-family` and `--font-file` allow an installed font choice for that module. Fonts are not redistributed. The actual family is written in the reproduction record. Typography follows each selected source figure; Figure 3 uses two A4 pages, each containing a 183 x 170 mm vector artwork at physical scale 1:1. PDF/SVG exports preserve editable vector elements; inspect the regenerated output at its final publication size.

## CPM deciles

`figure/plotting/figureS2/` redraws the supplied group statistics. For each
species and strand separately, CPM=0 forms a separate group and positive CPM
windows are sorted into ten equal-count groups (sizes differ by at most one).
Ties are resolved by chromosome, start0, end0 and original window index; tied
CPM values may span adjacent groups. Zero-group correlations are NA. Both
experiment and prediction are transformed by log2(1+value) before Pearson r.

Intervals are the 2.5/97.5 percentiles of 1,000 chromosome-stratified paired
100-kb block-bootstrap replicates, with seed 20261110. Occupied physical blocks
are sampled with replacement within chromosomes; one draw supplies weights
for both strands and all groups. Original rank groups remain fixed. The
replicate arrays and definitions are included. Redrawing does not resample.
The grouped layout keeps strands separate; Q1 in opposite strands need not
cover the same absolute CPM interval. Bootstrap intervals describe uncertainty
conditional on the fixed model/test population, not biological replicates or
training/library-selection uncertainty. Range restriction affects within-group r.

## Figure 3: nucleotide contributions and motif positions

[Figure 3](../plotting/figure3/README.md) now spans two A4 pages. Page 1 contains three species rows:
a, Arabidopsis; b, maize; c, wheat. The supplied summaries contain 48 raw
contribution curves, 70 stored arrays in total and 420 original motif-bin
records. Reproduction redraws these frozen inputs and their recorded classes;
it does not rerun model inference, attribution, motif discovery, class assignment
or gene-level statistics.

### Gene-anchor cohort and contribution means

The source analysis used protein-coding gene features on held-out chromosomes
3 (Arabidopsis), 6 (maize) and 3A/3B/3D (wheat). TSS and TES are the annotated
gene start and end in transcriptional orientation; TES is not an experimentally
measured termination site. Each anchor cohort required a same-strand final
experimental peak overlapping the anchor ±2-kb search region. TSS and TES
were selected separately, without filtering on prediction correctness.
Their cohort sizes are 4,134/4,140, 1,792/1,795 and 4,496/4,821, respectively.
These regions were held out during model training and selection, but their use
for motif discovery does not constitute independent validation of those motifs.

Frozen contributions came from Captum DeepLIFT Rescale to the matching-strand
pre-sigmoid logit, averaged over 25 dinucleotide-shuffled references under strict
FP32. Each intact model input was 1,024 bp, with its central 128 bp assigned to
the displayed profile. Gene-internal half-length and valid-DNA constraints were
retained; unavailable positions were not replaced with zeros. Negative-strand
genes were oriented by reverse complementation without reversing contribution
signs. For each base and position, the positive part and negative part were
summed separately and divided by the same count of all valid genes, n(x),
including genes with a zero contribution for that base/sign. The denominator
is not restricted to genes carrying that base or that sign. N denotes the
selected cohort. The curves span ±1,000 bp and are unsmoothed.

### Seqlets, motif support and plotted counts

Discovery used a 21-bp core plus 5-bp flanks, a target seqlet FDR of 0.01 and
modiscolite 2.5.2. The primary catalogue requires same-sign candidate pools >100 and minimum final support 30; support
counts the complete motif membership before display cropping, not genes,
biological replicates or a minimum count in each bin. Support 30 was selected
after exploratory 20/30/40 comparisons; the frozen support-60 baseline was
retained. The target seqlet FDR is not a final motif-significance p value.

The positions are the original 31-bp candidate centers, not the centers of the
subsequently aligned 14-bp motifs. Within a motif, mappings are deduplicated by
model, chromosome, strand head, physical center, gene and anchor. One physical
member can still map to several eligible gene anchors. Each mapped instance
contributes once to its 50-bp bin. The TSS segment [−1,000, 500) and TES segment
[−500, 1,000) are concatenated for display, not joined into a continuous gene
body. Cropping affects display only; it does not repeat discovery.

| Species | Source motifs | Physical motif members | Displayed TSS instances | Displayed TES instances | Total displayed instances |
|---|---:|---:|---:|---:|---:|
| Arabidopsis | 3 | 211 | 63 | 96 | 159 |
| Maize | 3 | 108 | 25 | 44 | 69 |
| Wheat | 1 | 30 | 20 | 8 | 28 |

The stacked bars show raw gene-anchor instances, not genomic motif-scan hits,
contribution amplitudes, independent genes or opportunity-normalized rates.
Different cohort sizes and observable sequence opportunities preclude treating
raw count differences as differences in species-wide motif density. All seven
retained motifs have positive contributions; this sign is not genomic strand.

### Descriptive classes and consensus sequences

The seven source motifs form five exploratory sequence-similarity classes.
Eligible ungapped forward/reverse-complement alignments have at least 10 bp
overlap and cover at least 75% of each motif's self-information. The best eligible
flattened-PPM Pearson correlation must reach 0.80, with complete-link grouping.
These are project-specific descriptive rules chosen after inspecting results,
not significance thresholds or a recovery of the original DeepCRE grouping
parameters. The five classes are not a cut of the separate Smith–Waterman
background tree.

| Class | Source motifs and original-orientation 5′→3′ consensus |
|---|---|
| C1, A/T-rich | At-M1: `AACAAAACAAAAAA`; Zm-M2: `TTTTTTTTTTTTTT` |
| C2, ACATCA / A-rich | At-M2: `ACATCAGAAACAAA` |
| C3, CT-rich | At-M3: `TCTCCTTCTTTTTC` |
| C4, CTGTA-core | Zm-M1: `CTTTTTACTGTAGC` |
| C5, G/C-rich | Zm-M3: `GGGGGGGGGGGGGG`; Ta-M1: `GGGGGAGAGGAGGG` |

Each 14-bp consensus takes the highest-probability base at each PPM position;
it is not an exact sequence shared by every member. Zm-M2 was reverse-complemented
for grouping with At-M1 but retains its original poly-T orientation in the
legend. C1 and C5 each contain two distinct motifs. The frozen class labels do
not establish TF identity, evolutionary homology or shared function; several
patterns are low complexity. The display is informed by
[DeepCRE Figure 3](https://www.nature.com/articles/s41467-024-47744-0/figures/3),
but its model, cohort, discovery and explicitly recorded 50-bp counting rules
are project-specific. The original paper's exact Figure 3b bin and coordinate
conventions have not been established, so raw heights are not directly matched.


### Frozen tree and JASPAR comparison in the current two-page Figure 3

Page 1 d shows the original background tree: Smith-Waterman/ALLR-derived pairwise distances form distance-profile rows; Euclidean distances between these rows were clustered by average linkage. The saved six linkage merges, heights and seven-leaf order are reused exactly. This is not a direct precomputed-distance linkage or an evolutionary tree. The five long-PCC C classes provide ring colors and are not a cut of this tree. Page 1 e contains every complete original-orientation 14-bp PPM and its argmax consensus.

Page 2 contains every existing significant JASPAR 2026 CORE plants match meeting q below 0.05 and overlap of at least 6 bp: At-M1 7, At-M3 4 and Zm-M2 11 pairs (22 pairs, 14 unique reference profiles). Full original/oriented target PPMs and actual Tomtom offsets are retained. The shared domain is [-6,24] bp; gray marks query [0,14). All logos use 0-2 bits, probability times column information under a uniform background, without display pseudocount or small-sample correction. The source retains exact q values; labels use three significant digits. These annotations do not uniquely identify a TF or demonstrate binding/function.

The [complete Methods/Results document package](figure3/README.md) covers both nucleotide attribution and motif analysis. Current reproduction remains display-only: it does not repeat attribution, seqlet discovery, class inference, database matching or gene-level mapping.
