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

Figure 2 requires standard R and Cairo; Figures 1, 3, S1 and S2 use their documented Python environments. Arial is required for the selected typography. The Python ROC/PR dependencies are in `figure/requirements.txt`; `--font-family` and `--font-file` allow an installed font choice for that module. Fonts are not redistributed. The actual family is written in the reproduction record. Typography follows each selected source figure; the current Figure 3 uses A4 PDFs with 2/16/124/1/6 pages and embedded Arial ordinary labels at least 8.5 pt. PDF/SVG exports preserve editable vector elements; inspect the regenerated output at its final publication size.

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

The current [Figure 3](../plotting/figure3/README.md) is the support-60 reporting
catalogue: **111 motifs (53 positive/58 negative), 73,869 supporting seqlets**.
Its two-page overview is accompanied by a complete 16-page similarity-tree/logo
book and a 124-page JASPAR alignment book. The [earlier seven-motif version](../preview/figure3/versions/v001/README.md)
is preserved separately. These versions must not be pooled.

### Nucleotide contribution means

The TSS/TES cohorts contain 4,134/4,140 Arabidopsis, 1,792/1,795 maize and
4,496/4,821 wheat genes. Each gene-anchor position uses its actual valid-gene
denominator n(x), shared across all A/C/G/T channels and contribution signs.
Positive and negative actual contributions are summed separately over valid
genes; contributions with the opposite sign contribute zero. Missing positions
are excluded rather than imputed with zeros. Curves are unsmoothed, in local
window-logit units, and are not averages conditional on carrying a nucleotide or
a motif. Frozen 1,024-bp window attributions supplied the central 128-bp owned
positions. Negative-strand coordinates/channels are oriented to transcription
after attribution without reversing contribution signs. See the complete
[editable Methods/Results](figure3/README.md) for DeepLIFT/reference details.

### Seqlet selection and reported motif support

The documented upstream calculation used signed 21-bp actual-contribution sums,
a legacy fitted null/isotonic initial FDR target of 0.01, and joint passing-fraction
bounds of 0.03/0.20. A percentile override can replace the initial thresholds;
it does **not** certify a final 1% FDR. Non-maximum suppression selected physical
centres and added 5-bp flanks on each side to form 31-bp initial seqlets.

Each species/sign pool entered clustering only if it contained **more than 100**
seqlets. The completed parent catalogue used support 30 and an internal subcluster
floor of 50. A subsequent unique-physical-support **>=60 reporting filter** retained
111 of 115 parent motifs: Arabidopsis 29 (15+/14-), maize 30 (15+/15-), wheat 52
(23+/29-). Their supporting-seqlet totals are 22,820/15,296/35,753. This was not
a new clustering run with `final_min_cluster_size=60`.

### Position counts and contribution signs

Counts use original initial-seqlet centres assigned to retained motif members,
mapped to eligible gene-anchor intervals and oriented by gene strand. They do not
count the genomic location of an abstract motif matrix or ordinary PWM-scan hits.
A physical seqlet can map to more than one eligible gene-anchor instance.

Raw 50-bp bins concatenate TSS [-1000,500) and TES [-500,1000); the joined axis is
not a scaled gene body. The displayed TSS/TES instance totals are 9,635/10,293
for Arabidopsis, 6,106/5,382 for maize and 12,607/16,305 for wheat. Orange bars
represent positive-contribution members; blue bars mirror negative-contribution
members below zero. Actual counts are nonnegative. Sign is neither genomic
strand nor an experimental correlation or demonstrated activating/repressive
function. Counts are descriptive, without position-enrichment tests or
normalization by the number of genes.

### Descriptive sequence classes and positional colours

The 111 motifs form 68 descriptive sequence-similarity classes using the documented complete-link long-overlap PPM Pearson rule. Positional bars use shared class colours across species and contribution signs. The main view shows the 12 classes with the most displayed gene-anchor instances (33,230/60,328; 55.1%); grey Other sums the remaining 56 separate classes. This display selection is not a significance or biological-importance ranking. A full-width positional sheet, a six-page atlas containing every class, and complete membership/count tables accompany the main view. These descriptive classes do not establish TF families or shared regulatory function.

The classification uses forward/reverse-complement ungapped maximal overlaps of at least 10 bp, at least 75% information coverage in both motifs, and raw flattened-PPM Pearson r >=0.80. Complete-link merging requires every pair in a class to pass. A class label is the canonical-orientation consensus of its medoid member, chosen by greatest mean within-class eligible PCC; the membership table records its identity and orientation. Representative labels do not require every individual seqlet to have that exact sequence. Class colours are independent of DNA strand and contribution amplitude, and the class grouping is not a cut of the saved tree.

### Sequence-information logos and saved tree

All 111 full 14-bp PPM profiles and tree leaves are preserved in the complete
appendix. The descriptive similarity tree reuses its frozen linkage; drawing
does not re-estimate the tree or transfer the earlier five C classes. Linkage
heights do not represent evolutionary distances or identify TF families.

Query and reference logos both show probability times column information
(2 minus Shannon entropy, in bits) with a uniform background and no small-sample
correction. They are sequence-information logos, not base-attribution tracks.
Contribution sign describes the source seqlet pool, not the sign of logo height.

### Database matches and the six overview examples

The frozen JASPAR 2026 CORE plant search used 927 reference profiles. All
102,897 original per-query comparison rows for the 111 surviving queries are
retained, without rerunning Tomtom or recalculating its p/q values. There are
**494 pairs** with original reported **q <0.05** and actual overlap **>=6 bp**,
from **25 query motifs** and **117 distinct reference profiles**. A query can
match several profiles; a reference can match several queries. These are
pair-level sequence similarities, not 494 independently identified TFs. The
reported q values are the original per-query database-search values; no additional
correction across query motifs is claimed. The remaining 86 queries have no
qualifying match, which does not establish an absence of regulatory function.

The main overview selects **one pair per species and contribution sign**, ranked
by q, then p, query identifier and target identifier. All six strata have a match.
The complete alignment appendix retains every qualifying pair and the full
reference matrices at their original offsets/orientations. A reference (+/-)
label is alignment orientation, independent of model-contribution sign.
Database similarity does not establish TF occupancy, a unique responsible TF,
RNA-polymerase pausing or a regulatory mechanism.

### Reproduction boundary

The portable drawing package starts from the frozen numerical outputs, PPMs,
saved linkage, original Tomtom rows and complete aligned reference matrices.
It regenerates displays and documents without weights, raw sequencing reads,
new attribution, candidate extraction, motif discovery or database searches.
The [calculation protocol](figure3/calculation_protocol.md) distinguishes the
upstream methods from these display-only commands. Original full Windows/server
paths and execution history remain in the author's frozen local result package;
the public entry uses repository-relative inputs and explicit output/font paths.
