#!/usr/bin/env python3
"""Verify the two-page Figure 3 redraw against the selected vector references."""
from pathlib import Path
import argparse,hashlib,json,subprocess
import numpy as np
from PIL import Image
from pypdf import PdfReader

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def read(path):return json.loads(Path(path).read_text(encoding='utf-8-sig'))

def inspect_pdf(path,expected_mm,pages=1):
    doc=PdfReader(path);assert len(doc.pages)==pages,(path,len(doc.pages),pages)
    records=[]
    for page in doc.pages:
        size=[float(page.mediabox.width)*25.4/72,float(page.mediabox.height)*25.4/72]
        assert np.allclose(size,expected_mm,atol=.001)
        assert len(page.images)==0,'Expected vector-only artwork'
        fonts=[]
        for obj in (page['/Resources'].get('/Font') or {}).values():
            font=obj.get_object();name=str(font.get('/BaseFont'));assert 'Arial' in name
            for child in font.get('/DescendantFonts') or [font]:
                desc=child.get_object()['/FontDescriptor'].get_object()
                assert any(k in desc for k in ['/FontFile','/FontFile2','/FontFile3'])
            fonts.append(name)
        assert page.extract_text().strip()
        records.append(dict(dimensions_mm=size,embedded_Arial_fonts=fonts,raster_images=0))
    return dict(pages=pages,page_records=records,sha256=sha(path))

def compare_images(a,b):
    with Image.open(a) as im:x=np.asarray(im.convert('RGB'))
    with Image.open(b) as im:y=np.asarray(im.convert('RGB'))
    assert x.shape==y.shape,(a,b,x.shape,y.shape)
    difference=np.abs(x.astype(np.int16)-y.astype(np.int16))
    return dict(identical_pixels=bool(np.array_equal(x,y)),different_pixels=int(np.count_nonzero(np.any(difference,axis=2))),
                maximum_channel_difference=int(difference.max()),shape=list(x.shape))

def main():
    root=Path(__file__).resolve().parents[3]
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,default=root/'figure/results/figure3')
    parser.add_argument('--pdftoppm',default='pdftoppm')
    parser.add_argument('--dpi',type=int,default=180)
    args=parser.parse_args();out=args.results.resolve();ref=root/'figure/preview/figure3'
    actual=read(out/'verification/plotting_numeric_and_layout_verification.json')
    expected=read(Path(__file__).resolve().parent/'reference_validation/expected_numeric_mapping.json')
    assert actual['numeric_checks_passed']
    assert actual['pages']==expected['pages'],'Changed numeric mapping, coordinates, layout or text'
    assert actual['captions']==expected['captions'],'Changed caption words, size or placement'
    documents=[('GROseq_primary_integrated_two_pages_A4.pdf',[210,297],2)]
    documents += [(f'GROseq_primary_integrated_page{i}_artwork_183x170mm.pdf',[183,170],1) for i in [1,2]]
    renders=out/'verification/rendered_comparison';renders.mkdir(parents=True,exist_ok=True)
    checks=[];pdfs=[]
    for name,size,n in documents:
        pdfs.append(dict(name=name,reference=inspect_pdf(ref/name,size,n),generated=inspect_pdf(out/name,size,n)))
        for label,directory in [('reference',ref),('generated',out)]:
            prefix=renders/(Path(name).stem+'_'+label)
            subprocess.run([args.pdftoppm,'-r',str(args.dpi),'-png',str(directory/name),str(prefix)],check=True,capture_output=True)
        for page in range(1,n+1):
            a=renders/(Path(name).stem+f'_reference-{page}.png');b=renders/(Path(name).stem+f'_generated-{page}.png')
            record=compare_images(a,b);assert record['identical_pixels'],(name,page,record)
            checks.append(dict(document=name,page=page,dpi=args.dpi,**record))
    pngs=[]
    for i in [1,2]:
        name=f'GROseq_primary_integrated_page{i}_artwork_183x170mm.png'
        record=compare_images(ref/name,out/name);assert record['identical_pixels']
        pngs.append(dict(document=name,dpi=300,**record))
    report=dict(passed=True,paths_relative_to='repository root',numeric_and_text_mappings_exact=True,
                original_raw_curves=48,curve_positions_each=2001,bar_rows=420,motifs=7,classes=5,alignment_pairs=22,
                documents=pdfs,actual_pdf_render_comparisons=checks,direct_300dpi_png_comparisons=pngs,
                selected_pdf_sha256=sha(ref/'GROseq_primary_integrated_two_pages_A4.pdf'),
                scope='Display reconstruction of frozen inputs only; no scientific inference, discovery or database matching.')
    (out/'reproduction_validation.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(dict(passed=True,numeric_mapping_exact=True,PDF_pages_compared=len(checks),PNG_compared=len(pngs))))

if __name__=='__main__':main()
