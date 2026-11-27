#!/usr/bin/env python3
"""Render only changed class-coloured pages; leave all other source pages intact."""
from pathlib import Path
from types import SimpleNamespace
import argparse,hashlib,json,os,shutil,subprocess
for _key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_key]='2'
os.environ.update(CUDA_VISIBLE_DEVICES='',PYTHONDONTWRITEBYTECODE='1',MPLBACKEND='Agg')
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import drawing_renderer as renderer
from portable_inputs import load_inputs,sha,read,array_sha
from plot_figure3 import font_arguments
from verify_figure3 import inspect_pdf
import class_position_plotting as classes

HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[2]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data','--data-dir',dest='data_dir',type=Path,default=ROOT/'figure/data/figure3')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--font-dir',type=Path)
    p.add_argument('--arial-regular',type=Path);p.add_argument('--arial-bold',type=Path);p.add_argument('--arial-italic',type=Path);p.add_argument('--logo-font',type=Path)
    p.add_argument('--pdftoppm',default='pdftoppm')
    p.add_argument('--allow-different-arial-version',action='store_true')
    p.add_argument('--full-class-atlas',action='store_true',help='After the first-page review, export all six atlas pages rather than a first-page draft')
    args=p.parse_args();args.data_dir=args.data_dir.resolve();args.output=args.output.resolve()
    assert not args.output.exists(),'Preserve every previous class-colour candidate'
    tool=shutil.which(args.pdftoppm) or (args.pdftoppm if Path(args.pdftoppm).is_file() else None)
    assert tool,'Supply Poppler pdftoppm for actual draft-page inspection'
    font_matches=font_arguments(args,args.data_dir);family,font_records,_=renderer.fonts(args)
    meta,prepared,totals,_,_,source_checks=load_inputs(args.data_dir)
    c=classes.inputs(args.data_dir,totals)
    before={str(path):sha(path) for path in [args.data_dir/'plot_arrays.npz',args.data_dir/'plot_metadata.json',args.data_dir/'motif_similarity_tree.json',args.data_dir/'aligned_motifs.json']}
    args.output.mkdir(parents=True,exist_ok=False)
    records=[]
    for kind,name,draw in [
        ('main_page1','Figure3_class_coloured_page1_A4.pdf',lambda:classes.main_page(meta,prepared,totals,c)),
        ('positions_component','motif_sequence_class_positions_A4.pdf',lambda:classes.positions_page(meta,totals,c))]:
        fig,numeric=draw()
        if kind=='main_page1':
            actual=[]
            for spi,sp in enumerate(classes.SPECIES):
                for coli,anchor in enumerate(['TSS','TES']):
                    curves=[line for line in fig.axes[3*spi+coli].lines if np.asarray(line.get_ydata()).shape==(2001,)]
                    assert len(curves)==8
                    for line,(base,sign,index) in zip(curves,[(b,s,i) for i,b in enumerate('ACGT') for s in ['negative','positive']]):
                        expected=prepared[sp][anchor]['raw_'+sign][index]
                        assert np.array_equal(line.get_ydata(),expected)
                        actual.append({'species':sp,'anchor':anchor,'base':base,'sign':sign,'array_sha256':array_sha(line.get_ydata())})
            assert len(actual)==48
            numeric['all48_actual_curve_artists_exact']=actual
        typography=renderer.normalize_text(fig,family,False)
        pdf=args.output/name;fig.savefig(pdf);plt.close(fig)
        records.append({'role':kind,'file':name,'PDF_sha256':sha(pdf),'numeric':numeric,'typography':typography,'pdf_audit':inspect_pdf(pdf,[210,297],1)})
    atlas_name='all68_sequence_class_positions_A4.pdf' if args.full_class_atlas else 'all68_sequence_class_positions_first_page_A4.pdf'
    atlas_records=[];count=6 if args.full_class_atlas else 1
    with PdfPages(args.output/atlas_name) as book:
        for page_index in range(count):
            fig,numeric=classes.focal_class_page(c,page_index=page_index)
            typography=renderer.normalize_text(fig,family,False);book.savefig(fig);plt.close(fig)
            atlas_records.append({'numeric':numeric,'typography':typography})
    records.append({'role':'all68_class_atlas' if args.full_class_atlas else 'atlas_first_page_draft','file':atlas_name,
        'PDF_sha256':sha(args.output/atlas_name),'pages':atlas_records,'pdf_audit':inspect_pdf(args.output/atlas_name,[210,297],count)})
    preview_records=[]
    for record in records:
        name=record['file'];n=record['pdf_audit']['pages']
        for page in range(1,n+1):
            prefix=args.output/(Path(name).stem+f'_page-{page}')
            subprocess.run([str(tool),'-f',str(page),'-l',str(page),'-r','160','-png','-singlefile',str(args.output/name),str(prefix)],capture_output=True,check=True)
            preview_records.append({'PDF':name,'page':page,'PNG':prefix.with_suffix('.png').name,'PNG_sha256':sha(prefix.with_suffix('.png')),'dpi':160})
    assert all(sha(path)==digest for path,digest in before.items())
    report={'schema':'class_coloured_positions_draft_QA_v1','status':'actual_pages_rendered_visual_review_pending',
        'new_scientific_inference_or_database_test':False,'old_v002_stage_changed':False,'all_source_scientific_plot_inputs_unchanged':True,
        'source_plot_input_identities':before,'source_checks':source_checks,'font_sources':font_records,'font_versions_reference_exact':font_matches,
        'classification_sha256':sha(args.data_dir/'sequence_classes/classification.json'),'class_matrix_sha256':sha(args.data_dir/'sequence_classes/class_position_counts.npz'),
        'class_LUT_sha256':sha(args.data_dir/'sequence_classes/class_colours.json'),'main_selection':c['proof']['main_selection'],
        'scope':'Main only top12+Other; complete68 class counts and medoid label table. Partial atlas is explicitly a first-page draft until full-class-atlas option is used.',
        'records':records,'actual_PDF_previews':preview_records,'all_six_aggregate_vectors_exact':True,
        'class_colour_same_across_species_and_contribution_signs':True,'original_141_other_pages_recomputed':False}
    (args.output/'class_coloured_draft_QA.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'output':str(args.output),'main_pages':1,'positions_component_pages':1,'class_atlas_pages':count,'visual_review':'pending','all_six_original_vectors_exact':True}))


if __name__=='__main__':main()
