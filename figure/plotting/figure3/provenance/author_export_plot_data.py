"""Prepare portable Figure 3 plotting inputs from completed, audited source files.

One-time local publication packaging. No inference, attribution, seqlet
extraction, clustering, tree reconstruction, Tomtom, network, or server action.
"""
from pathlib import Path
from types import SimpleNamespace
import ast
import hashlib
import importlib.util
import json
import os
import shutil
import sys

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
STAGE = HERE/'plot_data_stage'
DATA = STAGE/'figure/data/figure3'
PLOT = STAGE/'figure/plotting/figure3'
REVIEW = ROOT/'work/groseq_tss_completion_20261126/final_review_20261127'
SCIENCE = ROOT/'work/groseq_deepcre_support60_20261125'
AUTO = ROOT/'outputs/GROseq_DeepCRE支持60_三物种新版图文_20261125'
FINAL = ROOT/'outputs/GROseq_TSS_TES_Arial排版定稿_20261127'
RENDERER = REVIEW/'render_tpj_arial_embedded.py'
MODEL = SCIENCE/'integrated_plotting/build_support60_figures.py'
OVERVIEW = SCIENCE/'two_page/plot_jaspar_overview.py'
ALIGN = ROOT/'work/groseq_deepcre_seqlet_thresholds_20261124/plot_jaspar_dynamic.py'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def encode(value):
    import numpy as np
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, Path):
        return str(value)
    raise TypeError(type(value).__name__)


def dump(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('x', encoding='utf-8', newline='\n') as f:
        json.dump(value, f, ensure_ascii=False, indent=2, allow_nan=False, default=encode)
        f.write('\n')


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def functions(source, names):
    text = source.read_text(encoding='utf-8-sig')
    nodes = {n.name: n for n in ast.parse(text).body if isinstance(n, ast.FunctionDef)}
    return '\n\n\n'.join(ast.get_source_segment(text, nodes[n]) for n in names)+'\n'


def write_code(path, text):
    with path.open('x', encoding='utf-8', newline='\n') as f:
        f.write(text)


def main():
    import numpy as np
    assert not STAGE.exists(), 'Never overwrite a prepared publication stage'
    assert sha(RENDERER) == '7b43a714d42047676a2e74723216183d83e37da1255498221649422c2f33ff75'
    renderer = load(RENDERER, 'publication_original_readonly_renderer')
    means = ROOT/'outputs/GROseq_三物种新方法碱基贡献_20261120/source_data'
    closed = SCIENCE/'complete_support60'
    args = SimpleNamespace(input_root=closed, parent_root=SCIENCE/'parent_completed_products',
        catalogue=closed/'database/motif_catalogue.json', model_directory=AUTO/'model_figures',
        aligned=AUTO/'jaspar/aligned_motifs.json', alignment_qa=AUTO/'jaspar/alignment_QA.json',
        means=[means/sp/'means' for sp in ['arabidopsis','maize','wheat']])
    m,o,a,prepared,bindings,motifs,totals,summaries,tree,aligned,groups,selected,qa = renderer.prepare(args)
    assert len(motifs) == 111 and aligned['n_significant_pairs'] == 494
    DATA.mkdir(parents=True)
    PLOT.mkdir(parents=True)
    source_rows = []

    def copy(src, relative, role):
        dest = DATA/relative
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dest)
        assert sha(src) == sha(dest)
        source_rows.append({'file':dest.relative_to(STAGE).as_posix(), 'source_windows':str(Path(src).resolve()),
                            'source_sha256':sha(src), 'role':role, 'original_bytes_preserved':True})

    arrays = {'position_bin_starts':m.position.X}
    for sp,_,_ in m.SPECIES:
        for anchor in ['TSS','TES']:
            for sign in ['positive','negative']:
                arrays[f'{sp}__{anchor}__{sign}'] = prepared[sp][anchor]['raw_'+sign]
        for sign in ['positive','negative']:
            arrays[f'{sp}__counts__{sign}'] = totals[sp,sign]
        for name in ['profiles.npz','manifest.json']:
            copy(means/sp/'means'/name, f'means/{sp}/{name}', 'frozen_attribution_mean_and_denominator')
        for name in ['motifs.tsv','physical_seqlets.tsv','gene_anchor_seqlets.tsv','position_counts_50bp.tsv','manifest.json']:
            copy(closed/sp/'position_counts'/name, f'positions/{sp}/{name}', 'original_support60_position_records')
        copy(closed/sp/'thresholds.json', f'positions/{sp}/thresholds.json', 'original_extraction_threshold_record')
    np.savez_compressed(DATA/'plot_arrays.npz', **arrays)
    dump(DATA/'plot_metadata.json', {'schema':'figure3_support60_frozen_plot_inputs_v1',
         'species':[list(x) for x in m.SPECIES], 'bindings':bindings, 'motifs':motifs,
         'species_summaries':summaries, 'array_sha256':{k:renderer.arrsha(v) for k,v in arrays.items()},
         'array_shapes':{k:list(v.shape) for k,v in arrays.items()},
         'array_dtypes':{k:str(v.dtype) for k,v in arrays.items()},
         'counts':{'motifs':111,'physical_support':73869,'positive_motifs':53,'negative_motifs':58,
                   'matched_queries':25,'significant_pairs':494,'distinct_reference_profiles':117}})
    copy(AUTO/'model_figures/motif_similarity_tree.json','motif_similarity_tree.json','saved_tree_no_reclustering')
    copy(AUTO/'jaspar/aligned_motifs.json','aligned_motifs.json','complete_frozen_query_reference_matrices_and_statistics')
    copy(AUTO/'jaspar/all_significant_alignments.tsv','all_significant_alignments.tsv','all_494_aligned_pair_statistics')
    for name in ['motif_catalogue.json','tomtom_all_matches.tsv','significant_matches.tsv','queries.meme','annotation_manifest.json']:
        copy(closed/'database'/name, 'database/'+name, 'original_reported_database_comparison')
    for role in ['reference_meme','reference_metadata']:
        src = Path(aligned['sources'][role]['path'])
        copy(src, 'database/'+('JASPAR2026_CORE_plants.meme' if role == 'reference_meme' else 'JASPAR2026_CORE_plants_metadata.tsv'), role)
    copy(closed/'reporting_filter.json','reporting_filter.json','support60_postcluster_filter')
    dump(DATA/'font_reference.json', json.loads((FINAL/'source_readability_QA.json').read_text(encoding='utf-8'))['font_sources'])
    numeric = json.loads((REVIEW/'page1_layout_repair_candidate_02/page1_repair_QA.json').read_text(encoding='utf-8'))['numeric']
    dump(DATA/'expected_numeric_mapping.json', numeric)
    books = json.loads((FINAL/'full_page_render_inventory.json').read_text(encoding='utf-8'))['books']
    dump(DATA/'reference_documents.json', {'paths_relative_to':'repository root', 'documents':[
        {'file':'figure/preview/figure3/'+Path(b['path']).name, 'sha256':b['sha256'], 'bytes':b['bytes'],
         'pages':b['page_count'], 'page_mm':[210,297], 'role':b['role']} for b in books]})

    common = '''from pathlib import Path\nfrom types import SimpleNamespace\nimport hashlib,json,math\nimport numpy as np\nimport matplotlib\nmatplotlib.use("Agg")\nimport matplotlib.pyplot as plt\nfrom matplotlib.backends.backend_pdf import PdfPages\nfrom matplotlib.font_manager import FontProperties\nfrom matplotlib.patches import Patch,PathPatch\nfrom matplotlib.textpath import TextPath\nfrom matplotlib.transforms import Affine2D\n'''
    model_functions = ['require','arrsha','label','axes','new_page','footer','draw_logo','logo_pages','tree_pages']
    model_header = common+'''from scipy.cluster.hierarchy import dendrogram\nSPECIES=(("arabidopsis","At","Arabidopsis thaliana"),("maize","Zm","Zea mays"),("wheat","Ta","Triticum aestivum"))\nBASE=dict(A="#009E73",C="#0072B2",G="#D81B60",T="#E69F00")\nSIGN=dict(positive="#D55E00",negative="#0072B2")\nPAGE_W,PAGE_H=210.,297.\nGLYPHS={}\nposition=SimpleNamespace(X=np.arange(-1000,2000,50,dtype=np.int64))\n'''
    write_code(PLOT/'drawing_model.py', '"""Exact source drawing functions; scientific computations intentionally excluded."""\n'+model_header+functions(MODEL,model_functions))
    overview_functions = ['require','select','text','matrix','draw_logo','short_species','draw']
    overview_header = common+'''SPECIES={"arabidopsis":"Arabidopsis thaliana","maize":"Zea mays","wheat":"Triticum aestivum"}\nCOLORS=dict(A="#009E73",C="#0072B2",G="#D81B60",T="#E69F00")\nW,H=210.,297.\nSELECTION_RULE="One significant pair per species and model-contribution sign; ascending q value, p value, query ID, target ID."\nSTEM="representative_Arial_review"\n'''
    write_code(PLOT/'drawing_overview.py', '"""Exact representative-page drawing and selection functions."""\n'+overview_header+functions(OVERVIEW,overview_functions))
    alignment_functions = ['require','matrix','text_mm','logo','finish_page','render_pages']
    alignment_header = common+'''import textwrap\nSPECIES={"arabidopsis":"Arabidopsis thaliana","maize":"Zea mays","wheat":"Triticum aestivum"}\nBASE_COLORS=dict(A="#009E73",C="#0072B2",G="#D81B60",T="#E69F00")\nPAGE_W,PAGE_H=210.,297.\nLOGO_LEFT,LOGO_WIDTH=51.,104.\n'''
    write_code(PLOT/'drawing_alignments.py', '"""Exact full-reference logo and all-pair pagination functions."""\n'+alignment_header+functions(ALIGN,alignment_functions))
    renderer_functions = ['need','sha','read','dump','arrsha','txt','axis','fonts','core14_label','can_encode_cp1252','page_one','normalize_text','audit_pdf_fonts']
    code = functions(RENDERER, renderer_functions)
    replacements=[('top-18','top-13'),
        ("[-1000,-500,0,1000,1500,2000],['-1000','-500','TSS','TES','500','1000']","[-1000,0,1000,2000],['-1000','TSS','TES','1000']"),
        ("txt(fig,139,133,'Seqlet-anchor instances'","txt(fig,136.0,133,'Seqlet-anchor instances'")]
    for old,new in replacements:
        assert old in code
        code=code.replace(old,new)
    renderer_header = common+'''import logging\nfrom matplotlib.backends.backend_pdf import RendererPdf\nfrom matplotlib import font_manager\nfrom matplotlib.text import Text\nfrom matplotlib.colors import to_rgb\nfrom matplotlib.ticker import MaxNLocator,FuncFormatter\nfrom pypdf import PdfReader\nfrom pypdf.generic import ContentStream\nMIN_PT=8.5\nW,H=210.,297.\n'''
    write_code(PLOT/'drawing_renderer.py', '"""Final approved Arial layout; original 3 page-one repairs applied directly."""\n'+renderer_header+code)
    dump(PLOT/'portable_source_mapping.json', {'schema':'portable_drawing_source_mapping_v1',
        'source_functions':[
            {'source_windows':str(src),'source_sha256':sha(src),'portable_file':name,'exact_function_names':names}
            for src,name,names in [(MODEL,'drawing_model.py',model_functions),(OVERVIEW,'drawing_overview.py',overview_functions),(ALIGN,'drawing_alignments.py',alignment_functions),(RENDERER,'drawing_renderer.py',renderer_functions)]],
        'explicit_renderer_source_changes':[{'old':old,'new':new} for old,new in replacements],
        'upstream_functions_excluded':['model inference','attribution','seqlet extraction','TF-MoDISco','compute_tree','Tomtom'],
        'input_export':'Original read-only renderer.prepare audited source SHA/PPM/membership/counts/means/alignments before export; arrays stored without precision conversion',
        'source_rows':source_rows})
    dump(DATA/'data_manifest.json', {'schema':'figure3_support60_data_manifest_v1','paths_relative_to':'repository root',
        'source_export_script':{'source_windows':str(Path(__file__).resolve()),'sha256':sha(__file__)},
        'counts':{'motifs':111,'supporting_seqlets':73869,'queries_matched':25,'significant_pairs':494,'reference_profiles':117},
        'source_rows':source_rows, 'files':[
            {'file':p.relative_to(STAGE).as_posix(),'sha256':sha(p),'bytes':p.stat().st_size}
            for p in sorted(DATA.rglob('*')) if p.is_file()]})
    dump(HERE/'plot_data_stage_export.json', {'status':'plot_data_and_exact_drawing_functions_prepared','stage':str(STAGE),
         'script_sha256':sha(__file__),'source_model_QA_sha256':sha(AUTO/'model_figures/plot_verification.json'),
         'array_hashes_all_original':True,'main_entry_and_verifier':'subsequent portable entry creation and actual reproduction required',
         'no_science_recalculation':True,'server_or_exon_actions':False})
    print(json.dumps({'status':'prepared','stage':str(STAGE),'data_files':len(list(DATA.rglob('*'))),'motifs':111,'pairs':494}))


if __name__=='__main__':
    main()
