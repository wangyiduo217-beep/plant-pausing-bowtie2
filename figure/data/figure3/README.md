# Figure 3 frozen inputs

These files directly reproduce the selected [Figure 3](../../preview/figure3/README.md). The [manifest](data_manifest.json) uses repository-relative paths and records byte sizes and SHA-256 identities. `plotting_arrays.npz`, `plotting_bars.tsv` and `consensus_legend.tsv` preserve the original export bytes. This package contains summary inputs, not raw reads, individual attribution samples or a complete seqlet catalogue.

| File | Contents and role |
| --- | --- |
| `plotting_arrays.npz` | 70 arrays; all direct numerical plotting inputs |
| `plotting_bars.tsv` | 420 rows = seven species/class series × 60 bins; audit view of the same plotted counts |
| `plot_config.json` | Lossless selected metadata: array identities, y-limits, cohort annotations, class membership, colors, totals and font identities |
| `motif_ppms.json` | Seven original 14 × 4 PPMs, discovery support counts, consensuses and frozen class orientation metadata |
| `consensus_legend.tsv` | Seven source motifs and original-orientation PPM argmax strings; validates displayed legend semantics |

## Array keys

- `a__position_bp`: 2,001 integer positions, −1,000 through +1,000 inclusive.
- `a__{species}__{anchor}__{base}__{sign}`: 48 float arrays, each length 2,001. Species are `arabidopsis`, `maize`, `wheat`; anchors are TSS/TES; bases A/C/G/T; signs positive/negative.
- `a__{species}__{anchor}__n_position`: six arrays of valid-gene counts. Sign-specific means use the same denominator at each position.
- `a__{species}__y_limits`: three pairs of unchanged display limits.
- `b__composite_start_bp`: 60 integer bin starts, −1,000 through 1,950 in steps of 50.
- `b__bin_width_bp`: the frozen 50-bp display width.
- `b__{species}__{class_id}__counts`: seven integer series, each length 60.
- `b__{species}__total_counts`: three per-bin species totals.

The `a__` and `b__` prefixes are historical data namespaces from an earlier two-part layout. They do **not** assign current Figure 3 panel letters: a/b/c now indicate species rows. Every array's shape, dtype and content hash is in `plot_config.json`.

Raw means are DeepLIFT Rescale contributions to the strand-specific pre-sigmoid logit, previously averaged over 25 dinucleotide-shuffled references and over valid genes. Positive/negative contribution signs are not genomic DNA strands. Values are not smoothed or rescaled during drawing.

| Species | TSS N; n(x) range | TES N; n(x) range | Plotted TSS/TES instances |
| --- | --- | --- | --- |
| Arabidopsis | 4,134; 2,415–4,134 | 4,140; 2,418–4,140 | 63 / 96 |
| Maize | 1,792; 1,394–1,792 | 1,795; 1,398–1,795 | 25 / 44 |
| Wheat | 4,496; 3,113–4,496 | 4,821; 3,483–4,821 | 20 / 8 |

## Count table and coordinates

`species`, `class_id`, `class_label`, `source_motifs` identify a series. `support=30` is the minimum final discovery support, not the height of each bar. `anchor_type` and `segment_bin_index` identify the anchor and its bin. `relative_start_inclusive`/`relative_end_exclusive` are original anchor-relative half-open coordinates; `composite_start_inclusive`/`composite_end_exclusive` place those bins on the concatenated display. `count` and `signed_count` are equal because all seven retained motifs have positive contributions.

The TSS segment is [−1,000, 500); the TES segment is [−500, 1,000). TES display coordinates add 1,000; all 60 bins have width 50 bp. No base is inserted between the two segments and the join does not represent an intervening gene body. `count` measures eligible **gene-anchor seqlet instances**. A physical seqlet may appear under multiple eligible anchors, so bar counts are not unique physical seqlet counts or discovery supports.

`class_color` is a historical classification palette retained for byte identity. The actual Figure 3 palette is `plotted_color`: C1 `#0072B2`, C2 `#E69F00`, C3 `#CC3377`, C4 `#009E73`, C5 `#882255`. The script explicitly checks and uses `plotted_color`/the matching plotting config.

## Motif metadata and conversion boundary

PPM channels are A,C,G,T, in each motif's original orientation. `n_seqlets` is discovery support, separate from the cropped gene-anchor counts. C1 contains At-M1/Zm-M2; C2 At-M2; C3 At-M3; C4 Zm-M1; C5 Zm-M3/Ta-M1. Only Zm-M2 has `reverse_complement=true` for class grouping. All seven motifs remain distinct; no averaged class PPM or new motif was fabricated.

`plot_config.json` selects plotting values from the already-verified export metadata. `motif_ppms.json` selects the seven PPMs and class mapping from `classification_v2.json`. Source basenames, byte sizes and hashes are recorded alongside the conversions. No numeric rounding, scientific transformation, alignment or classification was performed for packaging. The existing source rule and limitations are documented in the [plotting README](../../plotting/figure3/README.md).
