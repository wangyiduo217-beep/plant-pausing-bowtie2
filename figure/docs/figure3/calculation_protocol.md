# Figure 3 — calculation and reproduction protocol

This is a publication-oriented summary of the completed TSS/TES support-60 analysis. It records the purposes, principles, inputs, parameters, formats and outputs. It is documentation of completed work, not an instruction to restart an existing server job. The editable [Methods and Results](Methods_Results.md) give the full scientific wording and citations.

## 1. Frozen attribution inputs

**Purpose:** interpret the trained, species-specific model around annotated transcription start sites (TSSs) and gene ends (TESs).

**Principle and parameters:** DeepLIFT Rescale through Captum 0.8.0 and PyTorch 2.6.0 explained the strand-specific pre-sigmoid local-window logit. Each reference-forward 1,024-bp DNA input used 25 dinucleotide-preserving shuffled references. FP32 was used with TF32 disabled. The scalar prediction belonged to a complete input window, not to a separate base-wise output. Retained central attribution positions were input indices `[448,576)`, tiled at 128-bp intervals. Negative-strand profiles were oriented to transcription without reversing contribution signs. Missing/invalid sequence positions were excluded.

**Inputs and outputs:** frozen HDF5/virtual-HDF5 one-hot sequence, actual and hypothetical contributions, validity/ownership metadata and source manifests. Exports use A/C/G/T channel order. Large original model files, attribution H5/VDS and their source shards remain upstream dependencies; they are not needed for drawing the frozen arrays in this repository.

## 2. Contribution curves

**Purpose:** summarize positional contribution patterns at each TSS/TES anchor.

**Calculation:** sum positive and negative actual contributions separately by base, species, anchor and position, then divide both signs and all bases by the same position-specific number of valid genes, `n(x)`. Opposite-sign and unobserved-base contributions supply zero; missing gene positions supply neither numerator nor denominator. Profiles cover −1,000 to +1,000 bp without smoothing. `N` denotes the selected cohort before position masking.

**Cohorts:** TSS/TES gene counts are 4,134/4,140 for Arabidopsis thaliana, 1,792/1,795 for Zea mays and 4,496/4,821 for Triticum aestivum. The drawing package freezes all 48 signed base-contribution curves. Units are logit contributions, not RNA abundance or motif counts.

## 3. Candidate extraction with legacy passing-fraction refinement

**Purpose:** assess whether the earlier sparse candidate pools were sensitive to the score-selection rule, using the existing attributions.

**Scoring:** at each eligible physical centre, sum the actual observed-nucleotide contributions over 21 bp in its original 1,024-bp input context. Resolve duplicate genomic representations by input ownership before extraction. Require the complete 31-bp seed to satisfy nucleotide validity and gene-half masks.

**Background and thresholds:** transfer the scoring definitions from pinned TF-MoDISco 0.5.16.0 source (commit `b136c20`). Fit a two-sided Laplacian null to the complete eligible-score array; generate 5,000 null samples with seed 1234. Use at most 1,000,000 observed fitting scores sampled without replacement, seed 1234. Fit positive and negative isotonic models separately, with the original null-fraction range 0.95–1. Set the initial target seqlet FDR to 0.01. Check the fraction of the same pooled fitting scores passing either initial threshold. If below 0.03, use ±the 97th percentile of absolute fitting scores; if above 0.20, use ±the 80th percentile; otherwise retain the initial signed thresholds. All three species triggered the 3% lower bound.

| Species | Final positive/negative threshold | Positive candidates after suppression | Negative candidates after suppression |
|---|---:|---:|---:|
| A. thaliana | ±0.19035540690252678 | 26,438 | 9,262 |
| Z. mays | ±0.19472881765163041 | 12,262 | 5,605 |
| T. aestivum | ±0.21280170878686483 | 32,686 | 15,309 |

**Suppression and seed length:** retain centres by descending absolute score and exclude centres within 15 bp of an already retained centre in the same model/chromosome/output-head group, pooling both contribution signs for suppression. Extend the 21-bp core by 5 bp on each side, giving a 31-bp initial seqlet. The weak-score filter retained every candidate in this completed run.

**Intermediate formats:** per-species `thresholds.json` records thresholds, score counts, passing fractions and before/after-suppression counts; candidate NPZ records identify the physical initial centres and context/strand mappings. A 3% score-passing rule is not a 3% final seqlet fraction. Because the percentile override can relax the initial fitted threshold, the resulting candidate catalogue is not claimed to retain a guaranteed 1% FDR.

## 4. Motif clustering and support-60 reporting

**Purpose:** group contribution-bearing sequence segments and retain the better-supported resulting profiles.

**Principle and parameters:** process positive and negative candidate pools separately using `modisco 2.5.2` through its `modiscolite` interface. A single-sign pool enters clustering only when it contains **more than 100** candidates. Supply all accepted candidates without entry downsampling. The completed mother catalogue used `final_min_cluster_size=30`, with its coupled internal subcluster floor `max(30,50)=50`. Clustering used gapped-k-mer coarse affinity, continuous-Jaccard fine affinity, sliding overlap 0.7, 500 neighbours, coarse/fine affinity correlation 0.15, perplexity 10 and 50 Leiden runs. Trimming used 10 bp plus 2-bp initial flanks and no final added flanks.

**Support filter:** after clustering, retain only patterns with at least **60 unique physical supporting seqlets**. This filters the completed mother catalogue; it is not equivalent to rerunning clustering with `final_min_cluster_size=60`. Original retained pattern IDs, probability matrices, aligned membership and initial-centre identity are preserved. The retained profiles are 14 bp long, whereas their original candidate seeds were 31 bp.

| Species | Positive motifs | Negative motifs | Supporting seqlets |
|---|---:|---:|---:|
| A. thaliana | 15 | 14 | 22,820 |
| Z. mays | 15 | 15 | 15,296 |
| T. aestivum | 23 | 29 | 35,753 |
| Total | 53 | 58 | 73,869 |

**Formats:** the HDF5 pattern groups store aligned members and sequence/contribution matrices. The frozen catalogue JSON identifies all 111 retained motifs, signs, supports, consensuses and full A/C/G/T PPMs. The original 115-pattern mother catalogue supplied four patterns removed by the reporting cutoff.

## 5. Position counts and descriptive sequence similarity

**Purpose:** show where supporting seqlets occurred and compare the retained sequence profiles.

**Positions:** map each retained member back to its initial 31-bp seed centre and eligible gene/anchor records. Deduplicate the same motif/physical-centre/gene/anchor assignment; a physical seed may legitimately contribute to more than one gene-anchor instance. Preserve strand orientation, validity and gene-half masks. Count raw instances in 50-bp bins. The main display joins TSS `[-1000,500)` to TES `[-500,1000)`; the join is not a gene body. Positive and negative counts are drawn above and below zero to encode model-contribution direction; negative heights are not negative counts or DNA strand.

**Formats:** `physical_seqlets.tsv` identifies physical members; `gene_anchor_seqlets.tsv` gives their anchor mappings; `position_counts_50bp.tsv` gives signed motif-specific bin counts; per-species manifests record totals. These are distinct from genome scanning hits and from the number of unique genes.

**Tree and logos:** the completed descriptive tree uses the frozen project Smith–Waterman/average-log-likelihood-ratio distance profiles with average linkage; the drawing entry reuses the saved tree rather than recalculating it. It is not evolutionary distance or a TF-family assignment. Logos use original-orientation PPMs and letter height `probability × (2 − Shannon entropy)` in bits, uniform background, without small-sample correction. Original motif-logo orientations are retained.

**New descriptive sequence-class derivation:** all 111 retained profiles were additionally assigned to 68 classes using the existing strict long-profile rule, computed jointly across species. For every pair, eligible maximal-overlap ungapped offsets were compared in both forward and reverse-complement orientations. Eligibility required overlap at least 10 bp and at least 75% of each motif's self-information. The information-coverage calculation used integer counts recovered with actual support, a uniform background and a total pseudocount of one per position. The Pearson score used the flattened raw normalized PPMs, without that smoothing. Complete linkage required every within-class pair to have best eligible PCC at least 0.8. Every motif has exactly one assignment, including 35 singleton classes; 21 classes span more than one species and eight include both contribution signs. The saved display tree was not recut or recalculated to obtain these classes. This new derived display analysis was computed in this revision; upstream attribution, candidate extraction, motif discovery and database statistics were not rerun.

**Representatives and labels:** a class representative is its member with the largest unweighted mean best eligible within-class PCC, with ties resolved by frozen catalogue order. Singletons represent themselves. The displayed 14-bp label is the lexicographically smaller of that member's original consensus and reverse complement. The class table records the actual member ID and whether its label was reverse-complemented. The label is a representative sequence, not an exact sequence required of every member or every 31-bp supporting seqlet. Label orientation changes neither positions nor contribution sign.

**Shared colours and main display:** the class-to-colour lookup is identical across species and signs. Rank classes by the total displayed gene-anchor instances across all three species and both signs, breaking ties by class ID. Display the top 12 classes individually: `SC24, SC13, SC27, SC01, SC02, SC03, SC48, SC36, SC05, SC54, SC07, SC25`. They contain 32 motifs and 33,230 of 60,328 displayed instances (55.08%). The grey **Other** segment aggregates the remaining 56 classes, 79 motifs and 27,098 instances (44.92%); it is a display aggregate, not an additional class. Rank is frequency of positional instances, not contribution amplitude, physical-seqlet support or TF importance. Every class/species/sign/bin count sums exactly to the original six signed total-count vectors.

**Complete class output:** a standalone one-page position figure uses the same top-12-plus-Other display. A separate six-page appendix shows all 68 classes, up to 12 class rows per page and three species columns. Within a row, y limits are shared across species; limits can vary between class rows. The full class assignment, representative, raw-bin-count and main-selection tables are in [sequence_classes](../../data/figure3/sequence_classes/).

## 6. Database comparison

**Purpose:** identify sequence-profile similarities to known plant binding preferences.

**Parameters:** Tomtom 5.5.7 compared the full mother-catalogue probability matrices against the frozen 927-profile JASPAR 2026 CORE plant database, Pearson correlation, both reference orientations, pseudocount 0.1, minimum overlap 6 bp and permissive reported q threshold 1. The support-60 subset retains every original 927-reference row for each surviving query: **102,897 rows**. Neither database statistics nor q values were recalculated during support filtering or drawing.

**Selection and outputs:** retain all rows with original reported `q < 0.05` and actual overlap `≥6 bp`. This gives **494 pairs from 25 queries**, involving **117 distinct reference profiles**; 86 queries have no qualifying match. Original offsets, orientations and full reference matrices are retained. Each query/database search uses Tomtom's reported q values, without a new across-query correction. The six overview examples select one pair per species and contribution sign by ascending `(q, p, query ID, target ID)`.

**Formats:** catalogue/PPM JSON, MEME query text, all-comparison TSV, significant-comparison TSV and source/reference manifests. Full logos and all 494 alignments are included in the companion PDFs and complete preview gallery. Query and reference logos both show sequence information, not contribution scores. A significant match does not demonstrate binding, unique TF identity, RNA-polymerase pausing or a stress-response mechanism.

## 7. Reproduce the public drawing and manuscript

The [plotting README](../../plotting/figure3/README.md) is the authoritative command/requirements entry. It reads repository-relative frozen numerical data and writes new files under an explicit output directory. It does not run the upstream model, attribution, extraction, clustering or Tomtom stages described above. The selected figure set contains 149 complete pages: two overview pages, 16 tree/logo pages, 124 JASPAR pages, one standalone class-coloured position page and six full-class pages. Only overview page 1 changes among the original 142 pages; the other 141 pages retain their original source bytes and earlier review evidence. The eight new or changed figure pages are reviewed separately before release.

The [manuscript rebuild entry](rebuild_manuscript.py) uses Python's standard library to reassemble the exact selected DOCX payloads and TXT paragraphs. Full original Windows/server execution histories remain in the author's frozen `R003_TSS_TES_motif/v002` result package, with source hashes, actual commands, environment paths and migration/compatibility mappings. Those historical absolute paths are provenance, not portable output locations or instructions to relaunch completed jobs. The source numerical values were independently checked. The class revision adds derived class assignments and class-bin aggregations with exact total-preservation checks. Its selected v004 manuscript has 53 paragraphs and eight pages; all eight actual rendered manuscript pages were inspected. Figure-page review evidence distinguishes the 141 unchanged pages from the eight new or changed pages. Author approval and journal production acceptance remain separate.
