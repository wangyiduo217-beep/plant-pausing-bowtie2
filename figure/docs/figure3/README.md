# Figure 3 — Methods, Results and reproducibility notes

This selected version contains **111 motifs** (53 positive and 58 negative), **73,869 supporting seqlets**, and **494 significant JASPAR pairs** from 25 queries. For positional display, its motifs form **68 descriptive sequence-similarity classes**. The main stacks show the 12 most frequent classes individually and combine the remaining 56 as **Other**, a display aggregate. Class colours are shared across species; positive and negative instances extend above and below zero.

[Current figures and all 149 complete figure pages](../../preview/figure3/README.md) · [Frozen data and derivation](../../data/figure3/README.md) · [Plotting entry](../../plotting/figure3/README.md)

| Material | File |
|---|---|
| Editable English Methods and Results | [Word DOCX](GROseq_DeepCRE_support60_TPJ_Methods_Results.docx) |
| Plain-text English manuscript | [TXT](GROseq_DeepCRE_support60_TPJ_Methods_Results.txt) |
| Browser-readable manuscript | [Methods and Results](Methods_Results.md) |
| Exact 53-paragraph text source | [JSON](manuscript_paragraphs.json) |
| All eight formatted manuscript pages | [Complete gallery](manuscript_layout.md) · [PDF](manuscript_layout.pdf) |
| Chinese explanation | [TXT](results_explanation_zh.txt) |
| Figure legends, including both positional appendices | [TXT](figure_legends.txt) |
| Purposes, principles, parameters, formats and scope | [Calculation protocol](calculation_protocol.md) |
| Exact DOCX XML/asset source and identities | [Source parts](source/docx_zip_manifest.json) |
| Limited changes from the preceding manuscript | [Revision record](source/manuscript_revision.json) |
| Publication identities and actual eight-page layout review | [Manifest](source_manifest.json) |

The Word/TXT are unchanged bytes from `editorial_class_v004`. Its 53 paragraphs comprise the prior 52-paragraph manuscript plus one independent class-method paragraph; only the positional Methods and Results paragraphs were updated, and the other 50 source paragraph XML nodes were retained. The selected DOCX was actually rendered as eight pages and every page was viewed. Original q values, references, attribution methods, retained motif identities and supporting seqlets remain unchanged. This revision did compute descriptive display classes and class-specific positional counts; it did not rerun the upstream model, attribution, candidate extraction, motif-discovery clustering or Tomtom search.

## Rebuild the editable document

From the repository root, or using an absolute script path from another working directory:

```sh
python figure/docs/figure3/rebuild_manuscript.py --output-dir figure/results/figure3/manuscript
```

This Python-standard-library entry reassembles the selected DOCX from its 17 exact SHA-bound ZIP payloads and regenerates TXT from its 53-paragraph source. It verifies every rebuilt payload against the selected reference. ZIP metadata/compression can vary between Python versions; unchanged XML/style/asset payloads and paragraph text are the document-reproduction criterion. It writes new outputs and never overwrites references.

The document rebuild itself performs no numerical analysis. The [plotting entry](../../plotting/figure3/README.md) independently reproduces the selected figures from the frozen arrays, PPMs, alignment rows, class assignment and colour tables.

## Review and publication state

English prose, figure legends and the AI-use disclosure remain editable author-review drafts. Author scientific approval, full-manuscript integration and final journal production-width acceptance are separate from numerical and all-page layout checks. Submission or acceptance by The Plant Journal is not asserted.

Historical Windows/server paths and actual execution logs remain in the author's frozen local result archive. Public inputs and commands use repository-relative locations or explicit output parameters; no credentials, SSH arguments, monitoring instructions or live-job controls are needed for drawing or document reproduction.
