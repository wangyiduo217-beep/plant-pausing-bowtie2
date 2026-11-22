# Figure 3 frozen inputs

Primary analysis: same-sign candidate pool >100, motif support >=30; seven motifs (At3/Zm3/Ta1), five C classes. The 17-motif/14-K-class sensitivity version is not used.

| File | Purpose |
|---|---|
| plotting_arrays.npz | 70 frozen arrays, including all 48 full unsmoothed mean curves and seven 60-bin class/species counts |
| plotting_bars.tsv | All 420 raw 50-bp count rows; gene-anchor seqlet-instance units |
| consensus_legend.tsv | Seven complete original-orientation argmax consensus strings and support |
| plot_config.json | Exact array hashes, N and positionwise n(x), per-species y limits, counts/classes |
| classification.json | Complete seven motif PPMs/support, five class assignments, full frozen linkage/distance profiles and scientific rules |
| aligned_motifs.json | All 22 significant JASPAR pairs, complete original/aligned targets, offsets/RCs, TF/species/version IDs and exact q |
| data_manifest.json | File identities; paths are relative to this directory |

The curve coordinates are -1000 through +1000 bp (inclusive) in transcriptional orientation. Each sign/base uses the same available-gene denominator n(x). Bars concatenate half-open TSS [-1000,500) and TES [-500,1000) intervals in 50-bp bins; TSS/TES totals are At 63/96, Zm 25/44, Ta 20/8. Displayed instances differ from physical seqlet support because a seqlet can map to multiple eligible anchors.

The background tree reads the frozen Smith-Waterman/ALLR distance-profile rows, whose Euclidean distances were clustered by average linkage. It is not evolutionary distance. The C1-C5 classes use the separate long-overlap PCC/complete-link rule and are not a cut of this tree. Original PPMs, linkage values, all alignment matrices, offsets and q values are unchanged. The canonical JSON views omit machine-specific paths and obsolete pre-database history; original source hashes are in the [source manifest](../../plotting/figure3/source_manifest.json). Arrays and TSVs preserve original bytes.

This package reproduces frozen summaries. It cannot independently recompute original H5 attribution, seqlet discovery, cohort mapping or database significance. All seven retained motifs are positive, but the curves include negative contributions. Sequence classes and JASPAR matches are not direct TF binding or function evidence. [Drawing entry](../../plotting/figure3/README.md).
