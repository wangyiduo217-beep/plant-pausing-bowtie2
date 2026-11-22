# Figure 3 Methods and Results

[Editable DOCX](GROseq_attribution_and_motif_Methods_Results.docx) · [UTF-8 plain text](GROseq_attribution_and_motif_Methods_Results.txt) · [Complete source JSON](source/manuscript_content.json) · [Source identity mapping](source_manifest.json)

The complete manuscript methods cover gene/anchor selection, genomic orientation, 1024-bp model context and central-128-bp attribution, DeepLIFT Rescale with 25 dinucleotide references/strict FP32, reference-weighted hypothetical and actual contributions, the all-valid-gene n(x) denominator, seqlets, support filtering, long-PCC sequence classes, raw positional counts and JASPAR comparison. The Results text is preserved from the reviewed motif manuscript. No scientific computation is performed by document building.

The original reviewed DOCX/TXT and source JSON are preserved byte-for-byte. The five-page Letter layout uses 1-inch margins, black Times New Roman 11 pt body, 1.10 line spacing and italic Latin names; Results and References each begin on a new page. Both the scientific and full five-page visual review passed; [science summary](verification/scientific_review_summary.json) and [visual summary](verification/document_visual_review_summary.json) retain the original evidence hashes. Internal Word/QA PDF/PNG files are not duplicated here.

## Rebuild the document from any directory

Install `figure/plotting/figure3/requirements-documents.txt`, then run:

```sh
python /path/to/repository/figure/plotting/figure3/build_manuscript.py --input /path/to/repository/figure/docs/figure3/source/manuscript_content.json --output /path/to/results/manuscript --results-new-page --references-new-page --line-spacing 1.10
```

The builder emits editable DOCX/TXT and its content/format checks. It does not need Word or LibreOffice to create these files. The main figure batch entry redraws the figures only; document generation is an explicit separate entry. Regenerated ZIP metadata may change DOCX file bytes; compare its paragraph and XML content with the reviewed reference, then render again if scientific text or layout settings change.

The Figure 3 background tree is separately defined in the [plotting guide](../../plotting/figure3/README.md): frozen Smith-Waterman/ALLR distance-profile rows -> Euclidean distances -> average linkage. The five C colors are independently assigned long-PCC classes, not a cut of that tree. Document integration does not change either rule or the selected two-page Figure 3.
