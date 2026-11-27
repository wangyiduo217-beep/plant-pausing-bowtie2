# Frozen Figure 3 inputs — support-60 catalogue

These are the real completed plotting inputs for the current Figure 3: 111 motifs, 73,869 supporting physical seqlets, 25 queries with qualifying database matches, and 494 query–reference pairs involving 117 distinct reference profiles. They were exported without new inference, attribution, candidate extraction, clustering, tree reconstruction, or Tomtom searches.

All `data_manifest.json` file paths are relative to the repository root. Original source paths are provenance records only; portable plotting never reads the author's Windows or server paths.

| Input | Contents and role |
|---|---|
| `plot_arrays.npz` | Twelve `(4,2001)` raw-mean arrays (species × TSS/TES × contribution sign, A/C/G/T channels), six `(60,)` nonnegative count vectors, and 60 concatenated-bin start coordinates |
| `plot_metadata.json` | Exact array hashes/dtypes/shapes, cohort/position denominators, original y limits, all 111 PPMs and supporting-seqlet counts, and species summaries |
| `means/<species>/profiles.npz`, `manifest.json` | Original mean/sum/base-count/valid-position arrays and metadata; verify each displayed raw mean and its all-gene denominator |
| `positions/<species>/` | Original physical seqlets, gene-anchor seqlets, full 50-bp source counts, motif metadata, thresholds, and count manifest |
| `motif_similarity_tree.json` | The saved descriptive distance-profile linkage and its original PPM identities; plotting does not recluster |
| `aligned_motifs.json` | All 111 queries and all 494 significant references, preserving complete query/reference matrices, raw q values, offsets and orientations |
| `all_significant_alignments.tsv` | The full selected pair table, including TF names, matrix IDs, species, q values and alignments |
| `database/` | The unchanged 111-query catalogue, queries in MEME format, all 102,897 original comparison rows (111 × 927), significant rows, the original 927-profile JASPAR CORE plant reference MEME and metadata, and source annotation manifest |
| `reporting_filter.json` | The exact post-clustering support-60 selection ledger |
| `expected_numeric_mapping.json` | The selected page's 48 curve hashes and six signed bar vectors |
| `reference_documents.json` | Selected PDF names, sizes, SHA-256 identities, page counts and A4 dimensions |
| `font_reference.json` | Exact licensed Arial source-file identities used in the selected figures; no font binaries |
| `sequence_classes/classification.json` | Frozen 111-motif assignment to 68 descriptive long-overlap PPM-correlation classes, eligible pairwise scores and medoid representatives |
| `sequence_classes/class_position_counts.npz` | Complete `(68,3,2,60)` class × species × contribution-sign × bin counts, plus the `(13,3,2,60)` top-12-plus-Other display stack |
| `sequence_classes/class_position_counts_50bp.tsv` | All 24,480 class/species/sign/bin cells, including zeros, exact half-open coordinates, counts and mirrored signed counts |
| `sequence_classes/class_summary.tsv`, `motif_class_membership.tsv` | All 68 class representatives and all 111 uniquely assigned motifs, original sequences, signs, supports, medoid label orientations and display groups |
| `sequence_classes/main_top12_and_Other.tsv`, `class_colours.json` | Stable displayed-instance ranking, 12 shared colours, gray residual of 56 classes, and the complete 68-class palette |
| `sequence_classes/class_position_counts_verification.json`, `independent_oracle_comparison.json` | Generation provenance, six aggregate-vector preservation and exact independent class-matrix comparison |

Nucleotide profiles cover −1000 to +1000 bp inclusive, with no new smoothing or normalization. Dark/pale curves separately summarize positive/negative actual contributions and share the position-specific valid-gene denominator `n(x)` for all four channels. Original stored smoothed arrays remain solely to reproduce the already-selected y limits; no smoothing is recalculated.

Positional bars count **initial 31-bp-seed-centre–gene-anchor instances**. Physical seqlet support and anchor-instance totals are distinct units. The displayed crop is TSS `[-1000,500)` followed by TES `[-500,1000)`; original source tables retain the full window and the +1000 endpoint. Counts are raw, not exposure-normalized. In the plot, the sign indicates model contribution; it does not indicate DNA strand.

Classes change only the display grouping. The top 12 are ranked by displayed instances summed across all three species and both contribution signs (class ID breaks ties), covering 33,230/60,328 instances (55.08%). Other is the sum of the remaining 56 actual classes, not one new biological class. Class colours remain the same across species and contribution signs. All 68 class profiles are included in six separately labelled atlas pages, with a common y scale across species within a row and independent scales between rows.

Each legend label is a real medoid member's 14-bp consensus, canonicalized for display by choosing the lexicographically smaller original or reverse-complement sequence. This label choice never flips seqlet coordinates, contribution signs or original-orientation motif logos. The eligible pair rule is minimum 10-bp overlap, both motifs' self-information coverage at least 0.75, and flattened PPM Pearson correlation at least 0.8, tested in both orientations; deterministic complete-linkage grouping requires each within-class pair to satisfy the rule. These sequence classes do not assign TF identity or function and do not replace the saved tree.

PPMs retain their full 14-bp width and original orientation. Logos show probability × column information (bits), using a uniform background and no display pseudocount or small-sample correction. For the six-pair overview, one pair is selected within each species and contribution sign by ascending q, p, query ID and target ID. The full appendix retains every qualifying pair. The q values are original Tomtom values; the report applies q < 0.05 and actual overlap ≥6 bp without recomputing significance.

The original scientific extraction/discovery and its independent source audits remain documented in the accompanying Methods/Results and provenance. This plotting dataset does not provide a standalone retraining/attribution/motif-discovery environment or all raw sequencing data, weights and HDF5/VDS shards. A database similarity is not binding or functional validation.
