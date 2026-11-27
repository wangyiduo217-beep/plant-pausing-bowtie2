#!/usr/bin/env python3
"""Reproduce the current support-60 Figure 3 and complete appendices.

Reads frozen repository data only. No model, attribution, seqlet extraction,
clustering, similarity-tree reconstruction, Tomtom, download or server access.
"""
from pathlib import Path
from types import SimpleNamespace
import argparse
import hashlib
import importlib.metadata
import json
import os
import shutil
import subprocess
import sys

for _name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_name]='2'
os.environ.update(PYTHONDONTWRITEBYTECODE='1',CUDA_VISIBLE_DEVICES='',MPLBACKEND='Agg')

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties,findfont
from matplotlib.textpath import TextPath
import drawing_model as model
import drawing_overview as overview
import drawing_alignments as alignment
import drawing_renderer as renderer
import class_position_plotting as class_positions
from portable_inputs import load_inputs,read,sha

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
BOOKS=[('overview','TSS_TES_Arial_readability_two_pages_A4.pdf',2),
       ('tree_and_logos','TSS_TES_full_tree_and_all_logos_Arial_A4.pdf',16),
       ('all_JASPAR_pairs','GROseq_JASPAR_all_significant_pairs.pdf',124),
       ('class_positions','motif_sequence_class_positions_A4.pdf',1),
       ('all_sequence_classes','all68_sequence_class_positions_A4.pdf',6)]


def dump(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')


def locate_font(directory,filename,**style):
    if directory is not None:
        candidates={p.name.lower():p for p in directory.iterdir() if p.is_file()}
        if filename.lower() not in candidates:
            raise ValueError('Missing licensed Arial font: '+str(directory/filename))
        return candidates[filename.lower()]
    return Path(findfont(FontProperties(family='Arial',**style),fallback_to_default=False))


def font_arguments(args,data_dir):
    directory=args.font_dir.resolve() if args.font_dir is not None else None
    args.arial_regular=args.arial_regular or locate_font(directory,'arial.ttf')
    args.arial_bold=args.arial_bold or locate_font(directory,'arialbd.ttf',weight='bold')
    args.arial_italic=args.arial_italic or locate_font(directory,'ariali.ttf',style='italic')
    args.logo_font=args.logo_font or args.arial_bold
    args.pdf_core14_labels=False
    expected=read(data_dir/'font_reference.json')
    matches={kind:sha(getattr(args,'arial_'+kind))==expected[kind]['sha256'] for kind in ('regular','bold','italic')}
    matches['logo']=sha(args.logo_font)==expected['nucleotide_logo_outline_font']['sha256']
    if not all(matches.values()) and not args.allow_different_arial_version:
        raise ValueError('Arial file versions differ from the selected reference. Supply the source-matching licensed files, or explicitly use --allow-different-arial-version; pixel equivalence then requires separate verification.')
    return matches


def render_previews(output,books,pdftoppm,dpi):
    inventory=[]
    for role,name,n_pages in books:
        directory=output/'full_page_previews'/role
        directory.mkdir(parents=True,exist_ok=False)
        for number in range(1,n_pages+1):
            prefix=directory/f'page-{number}'
            command=[pdftoppm,'-f',str(number),'-l',str(number),'-r',str(dpi),'-png','-singlefile',str(output/name),str(prefix)]
            subprocess.run(command,check=True,capture_output=True)
            image=prefix.with_suffix('.png')
            inventory.append({'book':role,'page':number,'file':image.relative_to(output).as_posix(),'sha256':sha(image),'dpi':dpi})
    return inventory


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', '--data-dir',dest='data_dir',type=Path,default=ROOT/'figure/data/figure3')
    parser.add_argument('--output','--output-dir',dest='output',type=Path,default=ROOT/'figure/results/figure3')
    parser.add_argument('--font-dir',type=Path,default=Path(os.environ['GROSEQ_FONT_DIR']) if os.environ.get('GROSEQ_FONT_DIR') else None)
    for name in ('arial-regular','arial-bold','arial-italic','logo-font'):
        parser.add_argument('--'+name,type=Path)
    parser.add_argument('--allow-different-arial-version',action='store_true')
    parser.add_argument('--pdftoppm',default=os.environ.get('PDFTOPPM','pdftoppm'))
    parser.add_argument('--preview-dpi',type=int,default=160)
    parser.add_argument('--skip-previews',action='store_true',help='Write all vector PDFs and numeric QA, without canonical PNG rasterization')
    parser.add_argument('--books',nargs='+',choices=[b[0] for b in BOOKS],default=[b[0] for b in BOOKS],help='Default all 149 pages; subsets are explicitly labelled partial exports')
    args=parser.parse_args()
    args.output=args.output.resolve();data_dir=args.data_dir.resolve()
    if args.output.exists():parser.error('Use a new output directory; reference or previous output files are never overwritten')
    for protected in [data_dir,HERE,ROOT/'figure/preview']:
        if args.output.is_relative_to(protected.resolve()):parser.error('Output must be outside published inputs/scripts/previews')
    if not args.skip_previews:
        executable=shutil.which(args.pdftoppm) or (args.pdftoppm if Path(args.pdftoppm).is_file() else None)
        if executable is None:parser.error('Poppler pdftoppm is required for full canonical previews; pass --pdftoppm PATH, or explicitly --skip-previews')
        args.pdftoppm=str(executable)
    matches=font_arguments(args,data_dir)
    family,font_records,glyph_font=renderer.fonts(args)
    meta,prepared,totals,tree,aligned,numeric_inputs=load_inputs(data_dir)
    classes=class_positions.inputs(data_dir,totals)
    groups,selected=overview.select(aligned,['arabidopsis','maize','wheat'])
    model.position.X=np.load(data_dir/'plot_arrays.npz',allow_pickle=False)['position_bin_starts']
    model.GLYPHS={b:(lambda glyph:(glyph,glyph.get_extents()))(TextPath((0,0),b,size=1,prop=FontProperties(fname=glyph_font))) for b in 'ACGT'}
    args.output.mkdir(parents=True,exist_ok=False)
    audits=[];numeric=None;created=[]
    def save(fig,stem,book,content):
        typography=renderer.normalize_text(fig,family,False)
        book.savefig(fig);plt.close(fig)
        audits.append({'name':stem,'content':content,'typography':typography})
    if 'overview' in args.books:
        with PdfPages(args.output/BOOKS[0][1]) as book:
            fig,numeric=class_positions.main_page(meta,prepared,totals,classes)
            expected=read(data_dir/'expected_numeric_mapping.json')
            assert numeric['raw_curves']==expected['curves'] and numeric['original_aggregate_bars']==expected['bars']
            save(fig,'overview_01',book,numeric)
            original_close=overview.plt.close;original_save=Figure.savefig;original_textpath=overview.TextPath
            overview.plt.close=lambda *_:None
            Figure.savefig=lambda *_,**__:None
            def arial_glyph(*pos,**kw):
                kw['prop']=FontProperties(fname=glyph_font)
                return TextPath(*pos,**kw)
            overview.TextPath=arial_glyph
            try:
                overview.draw(SimpleNamespace(output=args.output,fixture=False,allow_partial=False),aligned,groups,selected)
                fig=plt.gcf()
            finally:
                overview.plt.close=original_close;Figure.savefig=original_save;overview.TextPath=original_textpath
            save(fig,'overview_02',book,{'groups':groups,'selection_rule':overview.SELECTION_RULE,'pairs':[[q['query_id'],r['target_id']] for q,r in selected]})
        created.append(BOOKS[0])
    if 'tree_and_logos' in args.books:
        with PdfPages(args.output/BOOKS[1][1]) as book:
            for index,(fig,content) in enumerate(model.tree_pages(tree,meta['motifs'],'Saved linkage; no reclustering',False,leaves_per_page=36),1):
                save(fig,f'tree_{index:03d}',book,content)
            for index,(fig,content) in enumerate(model.logo_pages(meta['motifs'],'All accepted motifs; original orientation',False,per_page=10),1):
                save(fig,f'logos_{index:03d}',book,content)
        leaves=[leaf for p in audits if p['name'].startswith('tree_') for leaf in p['content']['displayed_leaves']]
        logos=[q['catalogue_id'] for p in audits if p['name'].startswith('logos_') for q in p['content']]
        assert len(leaves)==len(set(leaves))==111 and set(leaves)==set(logos) and len(logos)==111
        created.append(BOOKS[1])
    full=[(q,r) for q in aligned['queries'] for r in q['references']]
    assert len(full)==494
    if 'all_JASPAR_pairs' in args.books:
        glyph={b:TextPath((0,0),b,size=1,prop=FontProperties(fname=glyph_font)) for b in 'ACGT'}
        original_finish=alignment.finish_page;original_save=Figure.savefig
        def finish(fig):
            record=renderer.normalize_text(fig,family,False)
            original_finish(fig)
            audits.append({'name':'JASPAR_page','typography':record})
        def save_only_vector(fig,target,*pos,**kw):
            ext=Path(target).suffix.lower() if isinstance(target,(str,Path)) else ''
            if ext in ('.png','.svg') or kw.get('format') in ('png','svg'):return
            return original_save(fig,target,*pos,**kw)
        alignment.finish_page=finish;Figure.savefig=save_only_vector
        try:
            appendix,logo_audits=alignment.render_pages(full,'full',args.output,glyph,4,False)
        finally:
            alignment.finish_page=original_finish;Figure.savefig=original_save
        pairs=[tuple(pair) for page in appendix['pages'] for pair in page['pairs']]
        assert len(pairs)==len(set(pairs))==494 and set(pairs)=={(q['query_id'],r['target_id']) for q,r in full}
        created.append(BOOKS[2])
    if 'class_positions' in args.books:
        with PdfPages(args.output/BOOKS[3][1]) as book:
            fig,content=class_positions.positions_page(meta,totals,classes)
            save(fig,'class_positions',book,content)
        created.append(BOOKS[3])
    if 'all_sequence_classes' in args.books:
        with PdfPages(args.output/BOOKS[4][1]) as book:
            for page_index in range(6):
                fig,content=class_positions.focal_class_page(classes,page_index)
                save(fig,f'class_profiles_{page_index+1:02d}',book,content)
        created.append(BOOKS[4])
    from verify_figure3 import inspect_pdf
    pdf_checks=[{'role':role,'filename':name,**inspect_pdf(args.output/name,[210,297],pages)} for role,name,pages in created]
    previews=[] if args.skip_previews else render_previews(args.output,created,args.pdftoppm,args.preview_dpi)
    report={'schema':'figure3_support60_reproduction_v1','numeric_checks_passed':True,'complete_catalogue':True,
        'partial_export':set(args.books)!={b[0] for b in BOOKS},'input_verification':numeric_inputs,'page_one_numeric':numeric,
        'motifs':111,'supporting_seqlets':73869,'significant_pairs':494,'representative_pairs':[[q['query_id'],r['target_id']] for q,r in selected],
        'fonts':font_records,'source_font_versions_match':matches,'all_fonts_reference_version':all(matches.values()),
        'pdf_checks':pdf_checks,'pages':audits,'full_page_previews':previews,
        'expected_total_pages':149,'sequence_classes':68,'main_display_classes':12,'other_classes':56,
        'class_counts_verified':classes['proof'],'preview_renderer':'Poppler pdftoppm' if previews else 'not run (--skip-previews)',
        'environment':{'python':sys.version,'packages':{p:importlib.metadata.version(p) for p in ['numpy','scipy','matplotlib','Pillow','pypdf']}},
        'scope':'Frozen plotting-input reconstruction. No inference, attribution, extraction, clustering, tree reconstruction or Tomtom.',
        'pixel_equivalence':'not claimed by plotting; run verify_figure3.py against published references'}
    dump(args.output/'verification/plotting_numeric_and_layout_verification.json',report)
    print(json.dumps({'passed':True,'output':str(args.output),'PDF_pages':sum(b[2] for b in created),'complete_export':not report['partial_export'],'previews':len(previews)}))


if __name__=='__main__':
    main()
