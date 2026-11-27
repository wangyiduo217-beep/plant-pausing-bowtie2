"""Validate repository-local frozen plotting inputs, without upstream science."""
from pathlib import Path, PurePosixPath
from collections import Counter
import csv
import hashlib
import json
import math
import numpy as np

SPECIES = ('arabidopsis','maize','wheat')
REGIONS = {'TSS':(-1000,500,0),'TES':(-500,1000,1000)}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def rows(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream,delimiter='\t'))


def array_sha(array):
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


def validate_file_identities(data_dir):
    data_dir = Path(data_dir).resolve()
    manifest = read(data_dir/'data_manifest.json')
    assert manifest['paths_relative_to'] == 'repository root'
    prefix = PurePosixPath('figure/data/figure3')
    seen = set()
    for record in manifest['files']:
        rel = PurePosixPath(record['file']).relative_to(prefix)
        path = data_dir/rel
        assert rel not in seen and path.resolve().is_relative_to(data_dir)
        assert path.is_file() and not path.is_symlink()
        assert path.stat().st_size == record['bytes'] and sha(path) == record['sha256'], record['file']
        seen.add(rel)
    return manifest


def load_inputs(data_dir, full_checks=False):
    data_dir = Path(data_dir).resolve()
    manifest = validate_file_identities(data_dir)
    meta = read(data_dir/'plot_metadata.json')
    assert meta['schema'] == 'figure3_support60_frozen_plot_inputs_v1'
    with np.load(data_dir/'plot_arrays.npz',allow_pickle=False) as handle:
        arrays = {key:handle[key].copy() for key in handle.files}
    assert set(arrays) == set(meta['array_sha256'])
    for key,value in arrays.items():
        assert array_sha(value) == meta['array_sha256'][key]
        assert list(value.shape) == meta['array_shapes'][key] and str(value.dtype) == meta['array_dtypes'][key]
    assert np.array_equal(arrays['position_bin_starts'],np.arange(-1000,2000,50,dtype=np.int64))
    prepared,totals = {},{}
    for sp in SPECIES:
        prepared[sp] = {}
        for anchor in REGIONS:
            prepared[sp][anchor] = {}
            for sign in ('positive','negative'):
                value = arrays[f'{sp}__{anchor}__{sign}']
                assert value.shape == (4,2001) and np.isfinite(value).all()
                prepared[sp][anchor]['raw_'+sign] = value
        for sign in ('positive','negative'):
            totals[sp,sign] = arrays[f'{sp}__counts__{sign}']
            assert totals[sp,sign].shape == (60,) and np.all(totals[sp,sign]>=0)
    motifs = meta['motifs']
    assert len(motifs) == len({q['catalogue_id'] for q in motifs}) == 111
    assert sum(q['n_seqlets'] for q in motifs) == 73869
    assert sum(q['contribution_sign']=='positive' for q in motifs) == 53
    for motif in motifs:
        p = np.asarray(motif['ppm'],dtype=float)
        assert p.shape == (14,4) and np.isfinite(p).all() and np.all(p>=0)
        assert np.allclose(p.sum(1),1,atol=1e-5,rtol=0) and motif['n_seqlets']>=60
    tree = read(data_dir/'motif_similarity_tree.json')
    assert tree['status']=='tree_complete' and tree['n_motifs']==111
    assert tree['source_ppm_sha256']=={q['catalogue_id']:q['ppm_sha256'] for q in motifs}
    assert set(tree['catalogue_ids'])=={q['catalogue_id'] for q in motifs}
    aligned = read(data_dir/'aligned_motifs.json')
    assert (aligned['n_queries'],aligned['n_matched_queries'],aligned['n_significant_pairs'])==(111,25,494)
    expected = read(data_dir/'expected_numeric_mapping.json')
    actual_curves = {(sp,an,b,sg):array_sha(prepared[sp][an]['raw_'+sg][i])
        for sp in SPECIES for an in REGIONS for i,b in enumerate('ACGT') for sg in ('positive','negative')}
    assert actual_curves == {(r['species'],r['anchor'],r['base'],r['sign']):r['sha256'] for r in expected['curves']}
    assert {(r['species'],r['sign']):r['values'] for r in expected['bars']} == {
        key:(value if key[1]=='positive' else -value).tolist() for key,value in totals.items()}
    report = {'input_files_verified':len(manifest['files']),'raw_curves':48,'signed_count_vectors':6,
        'motifs':111,'physical_support':73869,'significant_pairs':494,'tree_recomputed':False,
        'upstream_science_rerun':False}
    if full_checks:
        from class_count_validation import validate
        report['sequence_class_counts']=validate(data_dir,motifs,totals)
        report['frozen_means_and_denominators'] = validate_original_means(data_dir,prepared,meta['bindings'])
        report['source_positions'] = validate_position_exports(data_dir,motifs,totals,meta['species_summaries'])
        from parse_frozen_database import prepare
        from types import SimpleNamespace
        rerived,_,_ = prepare(SimpleNamespace(catalogue=data_dir/'database/motif_catalogue.json',
            tomtom_all=data_dir/'database/tomtom_all_matches.tsv',significant_matches=data_dir/'database/significant_matches.tsv',
            reference_meme=data_dir/'database/JASPAR2026_CORE_plants.meme',reference_metadata=data_dir/'database/JASPAR2026_CORE_plants_metadata.tsv'))
        assert rerived['queries']==aligned['queries']
        report['reference_alignment_reparse'] = {'queries':111,'original_comparison_rows':111*927,
            'matched_queries':25,'significant_pairs':494,'q_values_recomputed':False,
            'scope':'Reparse frozen q values/offsets/orientations and full PPMs, not Tomtom or new significance estimation'}
    return meta,prepared,totals,tree,aligned,report


def validate_original_means(data_dir,prepared,bindings):
    for sp in SPECIES:
        directory = data_dir/'means'/sp
        manifest = read(directory/'manifest.json')
        assert manifest['profiles_sha256']==sha(directory/'profiles.npz')
        assert manifest['n_references']==25 and manifest['precision_policy']=='strict_fp32_no_tf32_v1'
        extrema = [np.array([0.])]
        with np.load(directory/'profiles.npz',allow_pickle=False) as data:
            assert np.array_equal(data['display_positions'],np.arange(-1000,1001))
            for anchor in REGIONS:
                n = data[anchor+'__n_valid']
                assert np.all(n>0)
                assert np.array_equal(data[anchor+'__base_counts'].sum(0),n)
                for sign in ('positive','negative'):
                    value = data[anchor+'__raw_'+sign]
                    assert np.array_equal(value,data[anchor+'__'+sign+'_sum']/n[None,:])
                    cropped = value[:,50:-50]
                    assert np.array_equal(cropped,data[anchor+'__display_'+sign])
                    assert np.array_equal(cropped,prepared[sp][anchor]['raw_'+sign])
                    extrema.extend((cropped.ravel(),data[anchor+'__smooth101_'+sign].ravel()))
                record = manifest['denominator_checks'][anchor]
                assert bindings[sp]['selected'][anchor]==record
                assert (int(n[50:-50].min()),int(n[50:-50].max()))==(record['raw_display_n_min'],record['raw_display_n_max'])
        v = np.concatenate(extrema);low,high = float(v.min()),float(v.max());gap=high-low
        assert bindings[sp]['y_limits']==[low-.05*gap,high+.05*gap]
    return {'species':3,'raw_curves_exact':48,'denominators_and_y_limits_exact':True,'smoothing_recomputed':False}


def validate_position_exports(data_dir,motifs,totals,summaries):
    motif_lookup = {q['motif_id']:q for q in motifs}
    support_total = 0
    rows_verified = 0
    for sp in SPECIES:
        directory = data_dir/'positions'/sp
        physical = rows(directory/'physical_seqlets.tsv')
        instances = rows(directory/'gene_anchor_seqlets.tsv')
        bins = rows(directory/'position_counts_50bp.tsv')
        members,sites = {},set()
        by_motif = Counter()
        for r in physical:
            site=(r['source_model'],r['chrom'],r['target_head'],int(r['center0']))
            assert site not in sites and r['member_id'] not in members
            assert r['motif_id'] in motif_lookup and motif_lookup[r['motif_id']]['species']==sp
            assert motif_lookup[r['motif_id']]['contribution_sign']==r['contribution_sign']
            members[r['member_id']]=r;sites.add(site);by_motif[r['motif_id']]+=1
        for q in motifs:
            if q['species']==sp:assert by_motif[q['motif_id']]==q['n_seqlets']
        source_bins,anchors,display = Counter(),set(),{sg:np.zeros(60,dtype=np.int64) for sg in ('positive','negative')}
        displayed_anchors = Counter()
        for r in instances:
            original = members[r['member_id']]
            assert all(r[k]==v for k,v in original.items())
            anchor = r['anchor_type'];pos=int(r['relative_position_bp'])
            assert anchor in REGIONS and -1000<=pos<=1000
            index = min((pos+1000)//50,39)
            assert index==int(r['bin_index'])
            key=(r['motif_id'],r['chrom'],r['target_head'],int(r['center0']),r['gene_id'],anchor)
            assert key not in anchors;anchors.add(key)
            source_bins[r['motif_id'],anchor,index]+=1
            low,high,offset = REGIONS[anchor]
            if low<=pos<high:
                composite = pos+offset
                display[r['contribution_sign']][(composite+1000)//50]+=1
                displayed_anchors[anchor]+=1
        for r in bins:
            k=r['motif_id'],r['anchor_type'],int(r['bin_index'])
            assert source_bins[k]==int(r['count'])
            exposure=int(r['eligible_gene_anchor_center_bp'])
            if exposure:assert math.isclose(float(r['count_per_million_eligible_center_bp']),int(r['count'])/exposure*1e6,rel_tol=1e-12,abs_tol=1e-12)
        for sign in display:assert np.array_equal(display[sign],totals[sp,sign])
        assert displayed_anchors['TSS']==summaries[sp]['TSS_instances'] and displayed_anchors['TES']==summaries[sp]['TES_instances']
        support_total+=len(physical);rows_verified+=len(instances)
    assert support_total==73869
    return {'physical_support':support_total,'gene_anchor_source_rows':rows_verified,
        'all_6_displayed_vectors_rebuilt_exact':True,'full_source_50bp_rows_verified':True,
        'coordinate_unit':'initial31 seed centre, strand-oriented gene-anchor instances',
        'display_intervals':'TSS[-1000,500);TES[-500,1000);50bp bins; no scan or genomic remapping'}
