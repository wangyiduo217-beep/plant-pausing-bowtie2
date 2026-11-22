#!/usr/bin/env python3
"""Render and compare the reproduced Figure 3 against its selected reference."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

import numpy as np
from PIL import Image
from pypdf import PdfReader

PREFIX = "GROseq_species_rows_consensus_legend"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def inspect_pdf(path, expected_mm):
    reader = PdfReader(path)
    assert len(reader.pages) == 1, "Expected one page"
    page = reader.pages[0]
    size = [float(page.mediabox.width) * 25.4 / 72, float(page.mediabox.height) * 25.4 / 72]
    assert np.allclose(size, expected_mm, rtol=0, atol=1e-6), (path.name, size)
    resources = page["/Resources"].get_object()
    fonts = []
    for value in resources["/Font"].get_object().values():
        font = value.get_object()
        assert font["/Subtype"] == "/Type0"
        descendant = font["/DescendantFonts"][0].get_object()
        descriptor = descendant["/FontDescriptor"].get_object()
        assert descendant["/Subtype"] == "/CIDFontType2" and "/FontFile2" in descriptor
        assert "Arial" in font["/BaseFont"]
        fonts.append(str(font["/BaseFont"]))
    xobjects = resources.get("/XObject")
    images = [obj for obj in xobjects.get_object().values() if obj.get_object().get("/Subtype") == "/Image"] if xobjects else []
    assert not images, "Expected vector graphics, not embedded raster images"
    return {"pages": 1, "dimensions_mm": size, "embedded_truetype_fonts": fonts, "raster_image_count": 0, "sha256": sha(path)}


def compare_images(first, second):
    with Image.open(first) as image:
        a = np.asarray(image.convert("RGB"))
    with Image.open(second) as image:
        b = np.asarray(image.convert("RGB"))
    assert a.shape == b.shape, "Rendered image sizes differ"
    difference = np.abs(a.astype(np.int16) - b.astype(np.int16))
    return {"shape": list(a.shape), "identical_pixels": bool(np.array_equal(a, b)),
            "different_pixels": int(np.count_nonzero(np.any(difference, axis=2))),
            "maximum_channel_difference": int(difference.max()),
            "first_sha256": sha(first), "second_sha256": sha(second)}


def main():
    repository = Path(__file__).resolve().parents[3]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=repository / "figure/results/figure3")
    parser.add_argument("--pdftoppm", default="pdftoppm", help="Poppler pdftoppm executable or full path")
    parser.add_argument("--dpi", type=int, default=180)
    parser.add_argument("--skip-panels", action="store_true", help="Validate only the complete artwork; explicitly omit row/legend checks")
    args = parser.parse_args()
    executable = shutil.which(args.pdftoppm) or args.pdftoppm
    results = args.results.resolve()
    reference = repository / "figure/preview/figure3"
    rendered = results / "rendered"
    rendered.mkdir(exist_ok=True)
    receipt = json.loads((results / "plot_verification.json").read_text(encoding="utf-8"))
    assert receipt["passed"] and receipt["all_plotted_arrays_exact"]
    assert receipt["font_bytes_match_reference"], "Font bytes differ from the selected figure environment"
    source_pdf = reference / (PREFIX + "_artwork_183x190mm.pdf")
    output_pdf = results / source_pdf.name
    documents = {}
    to_render = [(source_pdf, "reference", [183, 190]), (output_pdf, "reproduced", [183, 190])]
    expected_stems = {"panel_a_arabidopsis", "panel_b_maize", "panel_c_wheat", "panel_shared_legend_legend"}
    if not args.skip_panels:
        for extension in ("pdf", "png"):
            actual = {path.stem for path in (results / "panels").glob("*." + extension)}
            assert actual == expected_stems, "Expected exactly three species rows plus the shared legend: " + extension
        to_render += [(path, path.stem, [183, 46 if "shared_legend" in path.stem else 53 if "panel_a_" in path.stem else 45]) for path in sorted((results / "panels").glob("*.pdf"))]
    for pdf, stem, size in to_render:
        documents[stem] = inspect_pdf(pdf, size)
        subprocess.run([executable, "-r", str(args.dpi), "-singlefile", "-png", str(pdf), str(rendered / stem)], check=True, capture_output=True)
        documents[stem]["render"] = "rendered/" + stem + ".png"
        documents[stem]["render_sha256"] = sha(rendered / (stem + ".png"))
    pixel_check = compare_images(rendered / "reference.png", rendered / "reproduced.png")
    png_check = compare_images(reference / (PREFIX + "_artwork_300dpi.png"), results / (PREFIX + "_artwork_300dpi.png"))
    assert pixel_check["identical_pixels"] and png_check["identical_pixels"], "Reproduced figure is not pixel-identical"
    report = {"schema": "figure3_reproduction_validation_v1", "passed": True,
              "paths_relative_to": "reproduction output directory", "render_engine": "Poppler pdftoppm", "render_dpi": args.dpi,
              "input_identity_and_artist_arrays_passed": True, "array_count": 70, "bar_table_rows": 420,
              "font_bytes_match_reference": True, "actual_pdf_render_comparison": pixel_check,
              "direct_300dpi_png_comparison": png_check, "documents": documents,
              "drawing_entrypoint_sha256": sha(Path(__file__).with_name("plot_figure3.py")),
              "verification_entrypoint_sha256": sha(__file__),
              "panel_scope": "excluded by explicit --skip-panels" if args.skip_panels else "exactly three species rows and one shared legend, PDF and PNG",
              "visual_review": "Numeric/pixel/structure checks only. The release record separately documents manual inspection of actual rendered pages.",
              "scope": "Frozen data redraw; no scientific analysis or raw-data inference was rerun."}
    (results / "reproduction_validation.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"passed": True, "pdf_pixels_identical": True, "png_pixels_identical": True, "pdfs_checked": len(documents)}))


if __name__ == "__main__":
    main()
