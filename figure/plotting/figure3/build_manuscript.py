#!/usr/bin/env python3
"""Create editable manuscript DOCX and matching TXT from supplied content JSON."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import re
import zipfile

from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

LATIN_NAMES = ("Arabidopsis thaliana", "Zea mays", "Triticum aestivum", "Solanum lycopersicum",
               "A. thaliana", "Z. mays", "T. aestivum", "S. lycopersicum",
               "Saccharomyces cerevisiae", "Drosophila melanogaster", "Homo sapiens")
FONT = "Times New Roman"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def set_font(font, size, bold=False):
    font.name = FONT
    font.size = Pt(size)
    font.bold = bold
    font.color.rgb = RGBColor(0, 0, 0)


def set_rfonts(element):
    props = element.get_or_add_rPr()
    fonts = props.rFonts
    if fonts is None:
        fonts = OxmlElement("w:rFonts")
        props.insert(0, fonts)
    for key in ("ascii", "hAnsi", "eastAsia", "cs"):
        fonts.set(qn("w:" + key), FONT)
    for key in ("asciiTheme", "hAnsiTheme", "eastAsiaTheme", "cstheme"):
        fonts.attrib.pop(qn("w:" + key), None)


def add_text(paragraph, text, italic_pattern):
    cursor = 0
    for match in italic_pattern.finditer(text):
        if match.start() > cursor:
            run = paragraph.add_run(text[cursor:match.start()])
            set_rfonts(run._element)
        run = paragraph.add_run(match.group())
        run.italic = True
        set_rfonts(run._element)
        cursor = match.end()
    if cursor < len(text):
        run = paragraph.add_run(text[cursor:])
        set_rfonts(run._element)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--prefix", default="GROseq_attribution_and_motif_Methods_Results")
    parser.add_argument("--results-new-page", action="store_true")
    parser.add_argument("--references-new-page", action="store_true")
    parser.add_argument("--line-spacing", type=float, default=1.10)
    args = parser.parse_args()
    source_path, output = args.input.resolve(), args.output.resolve()
    source_bytes = source_path.read_bytes()
    source_sha256 = hashlib.sha256(source_bytes).hexdigest()
    source = json.loads(source_bytes.decode("utf-8-sig"))
    assert isinstance(source["title"], str) and source["title"].strip()
    for section in ("methods", "results"):
        assert isinstance(source[section], list) and source[section]
        for item in source[section]:
            assert isinstance(item["heading"], str) and isinstance(item["paragraphs"], list)
            assert all(isinstance(p, str) and p.strip() for p in item["paragraphs"])
    output.mkdir(parents=True, exist_ok=True)
    verification = output / "verification"
    verification.mkdir(exist_ok=True)
    docx_path, text_path = output / (args.prefix + ".docx"), output / (args.prefix + ".txt")
    document = Document()
    section = document.sections[0]
    section.page_width, section.page_height = Inches(8.5), Inches(11)
    section.top_margin = section.bottom_margin = section.left_margin = section.right_margin = Inches(1)
    section.header_distance = section.footer_distance = Inches(.5)
    normal = document.styles["Normal"]
    set_font(normal.font, 11)
    set_rfonts(normal._element)
    normal.paragraph_format.line_spacing = args.line_spacing
    normal.paragraph_format.space_after = Pt(6)
    normal.paragraph_format.widow_control = True
    normal.paragraph_format.keep_together = False
    for name, size in (("Title", 14), ("Heading 1", 12), ("Heading 2", 11)):
        style = document.styles[name]
        set_font(style.font, size, bold=True)
        set_rfonts(style._element)
        style.paragraph_format.keep_with_next = True
        style.paragraph_format.keep_together = True
        style.paragraph_format.space_before = Pt(10 if name != "Title" else 0)
        style.paragraph_format.space_after = Pt(6)
        style.paragraph_format.line_spacing = 1.0
        style.font.underline = False
        # Explicitly avoid title and heading decoration inherited from templates.
        ppr = style._element.pPr
        if ppr is not None:
            for child in list(ppr):
                if child.tag in (qn("w:pBdr"), qn("w:shd")):
                    ppr.remove(child)
    names = tuple(source.get("italic_phrases", ())) + LATIN_NAMES
    italic_pattern = re.compile("|".join(re.escape(n) for n in sorted(set(names), key=len, reverse=True)))
    expected = []

    def paragraph(text, style="Normal"):
        p = document.add_paragraph(style=style)
        add_text(p, text, italic_pattern)
        expected.append(text)
        return p

    paragraph(source["title"], "Title")
    for key, label in (("methods", "Methods"), ("results", "Results")):
        heading = paragraph(label, "Heading 1")
        if key == "results" and args.results_new_page:
            heading.paragraph_format.page_break_before = True
        for item in source[key]:
            if item["heading"]:
                paragraph(item["heading"], "Heading 2")
            for body in item["paragraphs"]:
                paragraph(body)
    references = source.get("references", [])
    if references:
        references_heading = paragraph("References", "Heading 1")
        if args.references_new_page:
            references_heading.paragraph_format.page_break_before = True
        for i, record in enumerate(references, start=1):
            text = record["text"] if re.match(r"^\s*\d+[.)]\s", record["text"]) else f"{i}. {record['text']}"
            if record.get("url") and record["url"] not in text:
                text += "\n" + record["url"]
            p = paragraph(text)
            p.paragraph_format.keep_together = True
    document.core_properties.title = source["title"]
    document.core_properties.subject = "Methods and Results for GRO-seq attribution and primary motif analysis"
    document.core_properties.author = ""
    document.core_properties.last_modified_by = ""
    document.core_properties.comments = ""
    document.save(docx_path)
    text_path.write_text("\n\n".join(expected) + "\n", encoding="utf-8")
    reopened = Document(docx_path)
    actual = [p.text for p in reopened.paragraphs]
    assert actual == expected, "DOCX text differs from supplied manuscript content"
    assert text_path.read_text(encoding="utf-8") == "\n\n".join(actual) + "\n"
    species_runs = [dict(text=r.text, italic=bool(r.italic)) for p in reopened.paragraphs for r in p.runs if r.text in names]
    assert all(record["italic"] for record in species_runs)
    with zipfile.ZipFile(docx_path) as archive:
        xml = archive.read("word/document.xml").decode("utf-8")
        assert "<w:tbl>" not in xml and "<w:txbxContent>" not in xml
        assert "<w:ins " not in xml and "<w:del " not in xml
    assert sha(source_path) == source_sha256, "Source JSON changed during document construction"
    report = dict(schema="groseq_motif_manuscript_document_build_v1", status="content_and_format_checks_passed",
                  input_path=str(source_path), input_sha256=source_sha256, script_sha256=sha(__file__),
                  docx=dict(path=str(docx_path), sha256=sha(docx_path)), txt=dict(path=str(text_path), sha256=sha(text_path)),
                  page_size="Letter", page_inches=[8.5, 11], margins_inches=1, font=FONT, body_font_size_pt=11,
                  title_font_size_pt=14, heading_font_size_pt=[12, 11], line_spacing=args.line_spacing,
                  results_start_new_page=args.results_new_page, references_start_new_page=args.references_new_page,
                  paragraph_count=len(expected), word_count=len(" ".join(expected).split()), references=len(references),
                  source_paragraphs_preserved_exactly=True, txt_docx_text_identical=True, latin_species_runs=species_runs,
                  visible_metadata_or_draft_notes_added=False, body_is_editable_text=True,
                  visual_review="pending actual rendering of every DOCX page")
    (verification / "document_build.json").write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: report[k] for k in ("docx", "txt", "paragraph_count", "word_count", "references")}))


if __name__ == "__main__":
    main()
