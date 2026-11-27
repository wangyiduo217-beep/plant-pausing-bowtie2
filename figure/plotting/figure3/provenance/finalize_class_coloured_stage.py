"""Freeze reviewed class-coloured references, reusing unchanged original pages.

Author-side packaging only. The portable renderer remains a separate numeric
redraw and will be tested once from the final repository by the release owner.
"""
from pathlib import Path
from types import SimpleNamespace
from datetime import datetime,timezone
import csv,hashlib,importlib.util,io,json,os,shutil,subprocess,sys
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='2'
os.environ.update(CUDA_VISIBLE_DEVICES='',PYTHONDONTWRITEBYTECODE='1',MPLBACKEND='Agg')
ROOT=Path(__file__).resolve().parents[2];WORK=Path(__file__).resolve().parent
STAGE=WORK/'stage_class_coloured/v003';DATA=STAGE/'figure/data/figure3';CODE=STAGE/'figure/plotting/figure3'
SOURCE=ROOT/'outputs/GROseq_TSS_TES_Arial排版定稿_20261127';DRAFT=STAGE/'drafts_01'
POPPLER=Path('C:/Users/70896/.cache/codex-runtimes/codex-primary-runtime/dependencies/native/poppler/Library/bin/pdftoppm.exe')
sys.path.insert(0,str(CODE))
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from pypdf import PdfReader,PdfWriter
import pypdf.generic._base as pdf_numeric
from portable_inputs import load_inputs,read,sha
from plot_figure3 import font_arguments,BOOKS
from verify_figure3 import inspect_pdf
import drawing_renderer as renderer
import class_position_plotting as classes


def dump(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')


def table(path,records):
    stream=io.StringIO(newline='');writer=csv.DictWriter(stream,fieldnames=list(records[0]),delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(records)
    if path.exists():assert path.read_text(encoding='utf-8')==stream.getvalue()
    else:path.write_text(stream.getvalue(),encoding='utf-8',newline='')


def main():
    dest=STAGE/'figure/preview/figure3';resume='--resume-existing-reference' in sys.argv
    assert not dest.exists() or resume,'Never replace a reference attempt'
    args=SimpleNamespace(font_dir=Path('C:/Windows/Fonts'),arial_regular=None,arial_bold=None,arial_italic=None,logo_font=None,allow_different_arial_version=False)
    font_arguments(args,DATA);family,font_records,_=renderer.fonts(args)
    meta,prepared,totals,_,_,checks=load_inputs(DATA);c=classes.inputs(DATA,totals)
    folder=DATA/'sequence_classes';summary={r['class_id']:r for r in read(folder/'classification.json')['classes']}
    membership=[]
    for motif in meta['motifs']:
        cid=c['classes']['class_assignments'][motif['catalogue_id']];cl=summary[cid];rank=c['byid'][cid]['rank']
        membership.append({'catalogue_id':motif['catalogue_id'],'source_motif_id':motif['motif_id'],'class_id':cid,
            'species':motif['species'],'contribution_sign':motif['contribution_sign'],'supporting_seqlets':motif['n_seqlets'],
            'consensus_original':motif['consensus'],'representative_id':cl['representative_id'],
            'representative_consensus_original':cl['representative_consensus_original'],
            'representative_consensus_display':cl['representative_consensus_canonical'],
            'representative_RC_for_label_only':cl['representative_reverse_complemented'],
            'main_display_group':cid if cid in c['top12'] else 'Other','display_rank':rank,'class_hex':c['byid'][cid]['hex']})
    assert len(membership)==111 and len({r['catalogue_id'] for r in membership})==111
    table(folder/'motif_class_membership.tsv',membership)
    table(folder/'main_top12_and_Other.tsv',[{'display_order':i+1,'display_id':cid,'representative_id':c['byid'][cid]['representative_id'] if cid!='Other' else '',
        'canonical_representative_sequence':c['byid'][cid]['representative_sequence_display'] if cid!='Other' else '',
        'hex':c['byid'][cid]['hex'] if cid!='Other' else c['other_hex'],'n_sequence_classes':1 if cid!='Other' else 56,
        'displayed_instances':int(c['selected'][i].sum()),'fraction_of_displayed_instances':int(c['selected'][i].sum())/60328}
        for i,cid in enumerate(c['top12']+['Other'])])
    dest.mkdir(parents=True,exist_ok=resume)
    atlas=dest/BOOKS[4][1];atlas_records=[]
    if atlas.exists():
        assert resume
        for index in range(6):
            fig,numeric=classes.focal_class_page(c,index);typography=renderer.normalize_text(fig,family,False)
            plt.close(fig);atlas_records.append({'page':index+1,'numeric':numeric,'typography':typography})
    else:
        with PdfPages(atlas) as book:
            for index in range(6):
                fig,numeric=classes.focal_class_page(c,index);typography=renderer.normalize_text(fig,family,False)
                book.savefig(fig);plt.close(fig);atlas_records.append({'page':index+1,'numeric':numeric,'typography':typography})
    assert [x for p in atlas_records for x in p['numeric']['class_ids']]==c['class_ids']
    atlas_pdf_check=inspect_pdf(atlas,[210,297],6)
    # Preserve content streams, font resources and page geometry during joining.
    source_module=ROOT/'work/groseq_tss_completion_20261126/final_review_20261127/assemble_final_arial_figures.py'
    spec=importlib.util.spec_from_file_location('source_assembler',source_module);assembler=importlib.util.module_from_spec(spec);spec.loader.exec_module(assembler)
    pdf_numeric.FLOAT_WRITE_PRECISION=17
    new=PdfReader(DRAFT/'Figure3_class_coloured_page1_A4.pdf');old=PdfReader(SOURCE/BOOKS[0][1])
    fingerprints=[assembler.fingerprint(new.pages[0],new),assembler.fingerprint(old.pages[1],old)]
    if not (dest/BOOKS[0][1]).exists():
        writer=PdfWriter();writer.add_page(new.pages[0]);writer.add_page(old.pages[1])
        with (dest/BOOKS[0][1]).open('xb') as stream:writer.write(stream)
    assembled=PdfReader(dest/BOOKS[0][1]);assert [assembler.fingerprint(p,assembled) for p in assembled.pages]==fingerprints
    for role,name,n in BOOKS[1:3]:
        if not (dest/name).exists():shutil.copy2(SOURCE/name,dest/name)
        assert sha(SOURCE/name)==sha(dest/name)
    if not (dest/BOOKS[3][1]).exists():shutil.copy2(DRAFT/BOOKS[3][1],dest/BOOKS[3][1])
    assert sha(DRAFT/BOOKS[3][1])==sha(dest/BOOKS[3][1])
    previews=[];copied_old=0;pdf_records=[]
    for role,name,n in BOOKS:
        pdf_records.append({'role':role,'file':'figure/preview/figure3/'+name,'bytes':(dest/name).stat().st_size,'pages':n,'page_mm':[210,297],**inspect_pdf(dest/name,[210,297],n)})
        out=dest/'full_page_previews'/role;out.mkdir(parents=True,exist_ok=resume)
        for number in range(1,n+1):
            target=out/f'page-{number}.png';origin=None;mode='copied_existing_reviewed_source'
            if role=='overview' and number==1:origin=DRAFT/'Figure3_class_coloured_page1_A4_page-1.png'
            elif role=='overview':origin=next(p for p in (SOURCE/'full_page_previews'/role).glob('page-*.png') if int(p.stem.rsplit('-',1)[1])==number);copied_old+=1
            elif role in ('tree_and_logos','all_JASPAR_pairs'):origin=next(p for p in (SOURCE/'full_page_previews'/role).glob('page-*.png') if int(p.stem.rsplit('-',1)[1])==number);copied_old+=1
            elif role=='class_positions':origin=DRAFT/'motif_sequence_class_positions_A4_page-1.png'
            if origin is not None:
                if not target.exists():shutil.copy2(origin,target)
                assert sha(origin)==sha(target)
            else:
                mode='actually_rendered_new_class_atlas'
                assert not target.exists(),'New atlas raster cannot be silently overwritten'
                subprocess.run([str(POPPLER),'-f',str(number),'-l',str(number),'-r','160','-png','-singlefile',str(dest/name),str(target.with_suffix(''))],check=True,capture_output=True)
            previews.append({'role':role,'page':number,'file':target.relative_to(STAGE).as_posix(),'sha256':sha(target),'bytes':target.stat().st_size,
                'source_pdf':name,'source_pdf_sha256':sha(dest/name),'dpi':160,'reference_creation':mode,
                'copied_source':str(origin) if origin is not None else None})
    assert len(previews)==149 and copied_old==141
    # Only the approved colour display and six complete-class pages are new;
    # exact numerical redraw is left to the repository-owner formal batch.
    dump(DATA/'reference_documents.json',{'paths_relative_to':'repository root','documents':[{k:v for k,v in x.items() if k in ['role','file','bytes','pages','page_mm','sha256']} for x in pdf_records]})
    inventory={'schema':'figure3_class_coloured_reference_previews_v1','total_pages':149,'documents':pdf_records,'pages':previews,
        'source_reuse':{'unchanged_original_pages':141,'unchanged_original_PNGs_SHA_exact':True,'two_complete_original_appendix_PDFs_byte_identical':True,
            'main_page2_content_stream_geometry_text_font_fingerprint_unchanged':True,'main_page1_approved_draft_reused':True,'standalone_approved_draft_reused':True},
        'new_atlas_pages_rendered':6,'render_dpi':160,'ordinary_labels_minimum_pt':8.5,'font_audits_all_pages':True,
        'root_main_and_standalone_visual_review':'approved; root message 2026-11-27','new_six_page_visual_review':'pending',
        'formal_portable_numeric_redraw':'not run by author-side reference assembly; release owner will run from repository'}
    dump(dest/'reference_preview_manifest.json',inventory)
    dump(dest/'selected_reference_assembly_QA.json',{'schema':'class_coloured_selected_reference_assembly_v1','created_utc':datetime.now(timezone.utc).isoformat(),
        'upstream_scientific_recalculation':False,'old_v002_outputs_changed':False,'all_48_curves_and_six_totals_preserved':True,
        'main_page_assembly_fingerprints':fingerprints,'main_and_standalone_QA_source':str(DRAFT/'class_coloured_draft_QA.json'),
        'atlas_pages':atlas_records,'all_68_classes_once':True,'atlas_PDF_inspection':atlas_pdf_check,
        'unchanged_original_pages_reused':141,'total_reference_pages':149,'font_sources':font_records,
        'source_scope':'Copied existing 141 unchanged reference pages and approved main/standalone; rendered final6 atlas pages. Not a complete numerical redraw.',
        'original_two_appendix_PDFs_SHA':{name:sha(SOURCE/name) for _,name,_ in BOOKS[1:3]},'script_sha256':sha(__file__)})
    gallery=['# Figure 3 complete full-page previews','', '149 pages: two overview pages, 16 tree/logo pages, 124 database-pair pages, one full-width position page and six class-position pages.','']
    for role,name,n in BOOKS:
        gallery.extend([f'## {role}', '',f'[{name}]({name})',''])
        for number in range(1,n+1):gallery.extend([f'### Page {number}','',f'![{role}, page {number}](full_page_previews/{role}/page-{number}.png)',''])
    (dest/'complete_gallery.md').write_text('\n'.join(gallery),encoding='utf-8')
    shutil.copy2(__file__,CODE/'provenance/finalize_class_coloured_stage.py')
    # Data manifest stores exact raw data identities, including the selected reference hashes.
    manifest=read(DATA/'data_manifest.json');manifest['files']=[{'file':p.relative_to(STAGE).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(DATA.rglob('*')) if p.is_file() and p.name!='data_manifest.json']
    manifest['counts'].update(sequence_classes=68,main_top12_classes=12,other_classes=56,selected_reference_pages=149)
    dump(DATA/'data_manifest.json',manifest)
    from class_count_validation import validate
    validation=validate(DATA,meta['motifs'],totals);dump(STAGE/'class_count_portable_validation.json',validation)
    print(json.dumps({'stage':str(STAGE),'reference_PDF_pages':149,'new_atlas_pages_actually_rendered':6,'unchanged_pages_preserved':141,'membership_motifs':111,'source_assembly_checks_passed':True}))


if __name__=='__main__':main()
