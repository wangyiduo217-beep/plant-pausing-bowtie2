# Figure 3 — current support-60 version

The current result contains **111 motifs (53 positive, 58 negative), 73,869 supporting physical seqlets, and 494 significant JASPAR query–reference pairs**. The 25 matched queries involve 117 distinct reference matrix profiles. The position displays use 68 descriptive sequence classes: the 12 classes with the most displayed instances share colours across species and contribution signs; gray Other sums the remaining 56 classes. The five A4 books contain **149 pages**; ordinary labels use embedded Arial at **8.5 pt or larger**.

This entry reconstructs the selected figures from frozen numerical inputs. It does not run model inference, nucleotide attribution, seqlet extraction, motif clustering, tree reconstruction, Tomtom, downloads, or server jobs.

## Commands

Run from the repository root, or use the absolute script path from any other working directory:

```bash
python -m pip install -r figure/plotting/figure3/requirements.txt
python figure/plotting/figure3/plot_figure3.py --output figure/results/figure3 --font-dir /path/to/licensed/Arial --pdftoppm /path/to/pdftoppm
python figure/plotting/figure3/verify_figure3.py --results figure/results/figure3 --pdftoppm /path/to/pdftoppm
```

On Windows, a typical font directory is `C:/Windows/Fonts`. Without `--font-dir`, the entry searches installed Arial faces through Matplotlib. Individual `--arial-regular`, `--arial-bold`, `--arial-italic`, and `--logo-font` files can be supplied instead. Licensed font files are **not distributed in this repository**. The reference font identities are recorded in the data; a different Arial version requires the explicit `--allow-different-arial-version` flag and cannot be assumed to produce identical pixels.

`pdftoppm` is supplied by Poppler. It can be found on `PATH`, passed with `--pdftoppm`, or selected through `PDFTOPPM`. Full canonical PNG previews are generated at 160 dpi by default. The batch entry adds `--skip-previews` to plotting and lets the verifier populate all canonical PNGs from the generated PDF rasters it actually compares. This avoids a third rasterization and does not omit any PDF or preview page. The verifier records their PDF/PNG identities in `verification/generated_preview_manifest.json`. Complete selected PNG previews are also published under `figure/preview/figure3/full_page_previews/`.

The output directory must be new and outside the published input/script/preview trees. The entry never overwrites selected references or previous outputs. `--data-dir` allows an explicit frozen-input directory; its default is resolved from this script, independent of the current working directory.

## Products

| Output PDF | Pages | Content |
|---|---:|---|
| `TSS_TES_Arial_readability_two_pages_A4.pdf` | 2 | Three-species nucleotide contributions, signed seqlet-anchor counts, six representative JASPAR pairs |
| `TSS_TES_full_tree_and_all_logos_Arial_A4.pdf` | 16 | Four views of the same saved tree and all 111 full motif logos |
| `GROseq_JASPAR_all_significant_pairs.pdf` | 124 | All 494 qualifying pairs, four pairs per page |
| `motif_sequence_class_positions_A4.pdf` | 1 | Full-width three-species positions; top 12 classes and gray Other |
| `all68_sequence_class_positions_A4.pdf` | 6 | All 68 classes, one class per row and three species per row |

The generated `verification/plotting_numeric_and_layout_verification.json` records curve/count identities, page/Arial checks, representative pairs, software versions, and whether the exact reference font versions were used. It does not by itself certify pixel equivalence. The verifier creates `reproduction_validation.json` after rendering and comparing every selected PDF page with the same Poppler executable and dpi.

`--books overview` is available for a clearly labelled two-page diagnostic export. Full publication verification uses the default **all five books**; a subset is never reported as all 149 pages passing. The stable role order is `overview`, `tree_and_logos`, `all_JASPAR_pairs`, `class_positions`, `all_sequence_classes` (2/16/124/1/6 pages).

## Data and verification

Inputs are in `figure/data/figure3/`; see its README and `data_manifest.json`. The portable entry uses original means and denominator metadata, unchanged count vectors, full PPMs, complete aligned matrices, and the saved tree linkage. Exact source drawing functions are preserved in `drawing_*.py`, with the three already-approved first-page layout repairs applied directly. `portable_source_mapping.json` records source identities and those changes.

`verify_figure3.py --data-only` checks repository-local identities, all 48 curves and denominators, physical membership/count exports, cropped 50-bp display vectors, and the complete frozen Tomtom table/matrix alignment. It independently recounts all 24,480 class/species/sign/bin cells from the existing gene-anchor rows and verifies the 111 unique motif memberships, representative labels, top-12 selection and Other sum. It reparses existing statistics; it does not estimate new q values or invoke Tomtom. `inspect_pdf(path, expected_mm, pages=1, expected_pages=None)` remains a public helper for the batch entry and checks every page for A4 dimensions, extractable text, vector artwork, embedded Arial, and the 8.5-pt ordinary-label floor. Full verification reports `total_pages=149` and `all_pages_pixel_identical=true` only after all 149 actual PDF pages pass.

## Shared sequence classes

`sequence_classes/classification.json` preserves the separately verified class assignment: best forward/reverse-complement PPM comparison, minimum 10-bp overlap, at least 75% self-information coverage for both motifs, flattened PPM Pearson correlation at least 0.8, and deterministic complete-linkage grouping. These are descriptive sequence-similarity classes; they do not change the saved similarity tree, motif PPMs, seqlet membership, signs, coordinates, or database statistics.

The representative is the member with the highest unweighted mean eligible within-class correlation, with frozen catalogue order breaking ties. Its original 14-bp consensus or reverse complement, whichever is lexicographically smaller, is used as the label only. Original-orientation logos and gene-oriented instance coordinates remain unchanged. `class_summary.tsv`, `motif_class_membership.tsv`, `main_top12_and_Other.tsv`, `class_position_counts_50bp.tsv`, and `class_colours.json` give the complete mapping, all sequences, counts and palette.

The top 12 classes account for 33,230/60,328 displayed gene-anchor instances (55.08%); Other accounts for 27,098. Selection sums all three species and both contribution signs, with class-ID tie breaking. The same class uses the same colour above and below zero and across species. The complete atlas uses one class per row, with a common y scale across its three species; scales differ between rows. Class IDs and separate rows provide identification, so the 68 colours are not claimed to be universally distinguishable by colour alone.

## Scientific scope

The completed discovery used sign-specific candidate pools **>100**, mother motif support 30 and internal subcluster floor 50. The current catalogue applies a **post-clustering physical-support ≥60 filter**; it is not a rerun with `final_min_cluster_size=60`. The extraction used the legacy initial FDR 0.01 and passing-fraction refinement 0.03–0.20. Percentile refinement can replace the fitted threshold, so the resulting candidate set is not claimed to have a guaranteed 1% FDR.

The histogram unit is initial-seqlet-centre–gene-anchor instances, in 50-bp bins. Its negative half mirrors counts assigned to negative model contribution, not DNA strand or negative counts. TSS `[-1000,500)` and TES `[-500,1000)` are concatenated; the joined axis is not a scaled gene body. Both query and reference logos show PPM-derived sequence information in bits, not nucleotide attribution. Sequence similarity does not establish TF binding, unique TF identity, pausing, or regulatory function.

The historical seven-motif/22-pair version is preserved in the explicitly versioned archive and Git history. See the repository version navigation for its fixed revision; this current entry does not silently reinterpret the old result as the new catalogue.
