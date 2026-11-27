#!/usr/bin/env python3
"""Verify current Figure 3 frozen inputs, complete PDF structure and pixels."""
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import subprocess
import numpy as np
from PIL import Image
from pypdf import PdfReader
from pypdf.generic import ContentStream
from portable_inputs import load_inputs,read,sha

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
BOOKS=[('overview','TSS_TES_Arial_readability_two_pages_A4.pdf',2),
       ('tree_and_logos','TSS_TES_full_tree_and_all_logos_Arial_A4.pdf',16),
       ('all_JASPAR_pairs','GROseq_JASPAR_all_significant_pairs.pdf',124),
       ('class_positions','motif_sequence_class_positions_A4.pdf',1),
       ('all_sequence_classes','all68_sequence_class_positions_A4.pdf',6)]


def inspect_pdf(path,expected_mm,pages=1,expected_pages=None):
    """Stable batch API: inspect every page, ordinary label and embedded font."""
    if expected_pages is not None:pages=expected_pages
    doc=PdfReader(path)
    assert len(doc.pages)==pages,(str(path),len(doc.pages),pages)
    records=[]
    for number,page in enumerate(doc.pages,1):
        size=[float(page.mediabox.width)*25.4/72,float(page.mediabox.height)*25.4/72]
        assert np.allclose(size,expected_mm,atol=.02,rtol=0),(number,size,expected_mm)
        assert len(page.images)==0,'Expected vector artwork'
        fonts=[]
        for obj in (page['/Resources'].get_object().get('/Font') or {}).get_object().values():
            font=obj.get_object();name=str(font.get('/BaseFont'))
            assert name.split('+')[-1].lstrip('/').lower().startswith('arial'),name
            for child in font.get('/DescendantFonts') or [font]:
                desc=child.get_object()['/FontDescriptor'].get_object()
                assert any(k in desc for k in ['/FontFile','/FontFile2','/FontFile3']),name
            fonts.append(name)
        assert fonts and page.extract_text().strip(),(str(path),number)
        sizes=[float(v[1]) for v,op in ContentStream(page.get_contents(),doc).operations if op==b'Tf']
        assert sizes and min(sizes)>=8.5-1e-5,(str(path),number,min(sizes))
        records.append({'page':number,'dimensions_mm':size,'embedded_Arial_fonts':fonts,
                        'minimum_ordinary_label_pt':min(sizes),'raster_images':0})
    return {'pages':pages,'page_records':records,'sha256':sha(path)}


def compare_images(a,b):
    with Image.open(a) as image:x=np.asarray(image.convert('RGB'))
    with Image.open(b) as image:y=np.asarray(image.convert('RGB'))
    assert x.shape==y.shape,(str(a),str(b),x.shape,y.shape)
    diff=np.abs(x.astype(np.int16)-y.astype(np.int16))
    return {'identical_pixels':bool(np.array_equal(x,y)),
        'different_pixels':int(np.count_nonzero(np.any(diff,axis=2))),
        'maximum_channel_difference':int(diff.max()),'shape':list(x.shape)}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,default=ROOT/'figure/results/figure3')
    parser.add_argument('--data','--data-dir',dest='data_dir',type=Path,default=ROOT/'figure/data/figure3')
    parser.add_argument('--reference',type=Path,default=ROOT/'figure/preview/figure3')
    parser.add_argument('--pdftoppm',default='pdftoppm')
    parser.add_argument('--dpi',type=int,default=160)
    parser.add_argument('--data-only',action='store_true')
    parser.add_argument('--books',nargs='+',choices=[b[0] for b in BOOKS],default=[b[0] for b in BOOKS])
    args=parser.parse_args()
    data_dir=args.data_dir.resolve()
    _,_,_,_,_,inputs=load_inputs(data_dir,full_checks=True)
    if args.data_only:
        print(json.dumps({'passed':True,'mode':'frozen_data_only','verification':inputs}))
        return
    out=args.results.resolve();reference=args.reference.resolve()
    actual=read(out/'verification/plotting_numeric_and_layout_verification.json')
    assert actual['numeric_checks_passed'] and actual['motifs']==111 and actual['significant_pairs']==494
    if set(args.books)=={b[0] for b in BOOKS}:assert actual['partial_export'] is False
    expected=read(data_dir/'reference_documents.json')
    identities={Path(x['file']).name:x for x in expected['documents']}
    executable=shutil.which(args.pdftoppm) or (args.pdftoppm if Path(args.pdftoppm).is_file() else None)
    assert executable,'Poppler pdftoppm is required for an actual pixel comparison'
    renders=out/'verification/rendered_comparison';renders.mkdir(parents=True,exist_ok=True)
    checks=[];documents=[];canonical_previews=[]
    for role,name,pages in BOOKS:
        if role not in args.books:continue
        assert sha(reference/name)==identities[name]['sha256'],'Reference PDF differs from the selected original'
        documents.append({'role':role,'filename':name,'reference':inspect_pdf(reference/name,[210,297],pages),
                          'generated':inspect_pdf(out/name,[210,297],pages)})
        for number in range(1,pages+1):
            targets=[]
            for label,directory in [('reference',reference),('generated',out)]:
                prefix=renders/f'{role}_{label}_{number:03d}'
                command=[str(executable),'-f',str(number),'-l',str(number),'-r',str(args.dpi),'-png','-singlefile',str(directory/name),str(prefix)]
                subprocess.run(command,check=True,capture_output=True)
                targets.append(prefix.with_suffix('.png'))
            record=compare_images(*targets)
            checks.append({'document':name,'page':number,'dpi':args.dpi,**record})
            if not record['identical_pixels']:
                report={'passed':False,'failed_page':checks[-1],'scope':'Actual same-renderer PDF raster comparison; input numerical checks passed','input_verification':inputs}
                (out/'reproduction_validation.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
                raise AssertionError((name,number,record))
            # Reuse the generated PDF raster just verified above. Do not launch
            # a third rendering pass merely to populate the canonical preview tree.
            canonical=out/'full_page_previews'/role/f'page-{number}.png'
            canonical.parent.mkdir(parents=True,exist_ok=True)
            if canonical.exists():assert sha(canonical)==sha(targets[1]),'Existing generated preview differs'
            else:shutil.copyfile(targets[1],canonical)
            canonical_previews.append({'role':role,'page':number,'file':canonical.relative_to(out).as_posix(),
                'sha256':sha(canonical),'source_pdf':name,'source_pdf_sha256':sha(out/name),'dpi':args.dpi,
                'compared_reference_pdf_sha256':identities[name]['sha256'],'same_renderer_pixels_identical':True})
        print(f'PASS pixels: {name} ({pages} pages)',flush=True)
    report={'passed':True,'paths_relative_to':'repository root','numeric_mapping_exact':True,
        'partial_verification':set(args.books)!={b[0] for b in BOOKS},'input_verification':inputs,
        'ordinary_Arial_font_floor_pt':8.5,'documents':documents,'actual_pdf_render_comparisons':checks,
        'total_pages':sum(b[2] for b in BOOKS),'pages_compared':len(checks),
        'all_pages_pixel_identical':len(checks)==149 and all(c['identical_pixels'] for c in checks),
        'all_149_pages_pixel_identical':len(checks)==149 and all(c['identical_pixels'] for c in checks),
        'generated_full_page_previews':canonical_previews,
        'scope':'Exact frozen display reconstruction and saved table checks. No model, attribution, extraction, clustering, tree reconstruction or Tomtom rerun.'}
    (out/'reproduction_validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    (out/'verification/generated_preview_manifest.json').write_text(json.dumps({
        'schema':'figure3_verified_generated_previews_v1','paths_relative_to':'results directory',
        'renderer':'Poppler pdftoppm','renderer_executable':str(executable),
        'renderer_sha256':sha(executable) if Path(executable).is_file() else None,
        'dpi':args.dpi,'pages':canonical_previews,'source':'Reused generated PDF raster from the actual reference/generated pixel comparison; no additional raster pass',
        'total_pages':149,'all_pages_complete':len(canonical_previews)==149,
        'all_149_complete':len(canonical_previews)==149},ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'passed':True,'PDF_pages_compared':len(checks),'all_149_pages_pixel_identical':report['all_149_pages_pixel_identical']}))


if __name__=='__main__':
    main()
