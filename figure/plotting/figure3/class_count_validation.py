"""Recount frozen anchor rows into supplied classes; no extraction or clustering."""
from collections import Counter
import csv
import numpy as np
from portable_inputs import read, rows, array_sha, SPECIES, REGIONS


def validate(data_dir, motifs, totals):
    folder=data_dir/'sequence_classes'
    classes=read(folder/'classification.json');proof=read(folder/'class_position_counts_verification.json')
    assignment=classes['class_assignments'];class_ids=proof['class_ids'];index={c:i for i,c in enumerate(class_ids)}
    catalogue={m['catalogue_id']:m for m in motifs};lookup={m['motif_id']:m for m in motifs}
    assert len(assignment)==111 and set(assignment)==set(catalogue) and len(class_ids)==68
    assert sum(len(c['members']) for c in classes['classes'])==111
    assert all(set(c['members'])=={m for m,cid in assignment.items() if cid==c['class_id']} for c in classes['classes'])
    with np.load(folder/'class_position_counts.npz',allow_pickle=False) as data:
        saved=data['counts'].copy();selected=data['main_top12_plus_other'].copy()
        assert data['class_ids'].tolist()==class_ids and data['species'].tolist()==list(SPECIES)
        assert data['contribution_signs'].tolist()==['positive','negative']
        assert np.array_equal(data['bin_starts'],np.arange(-1000,2000,50))
    actual=np.zeros((68,3,2,60),dtype=np.int64);anchor_rows=0;per_motif=Counter()
    for spi,sp in enumerate(SPECIES):
        for row in rows(data_dir/'positions'/sp/'gene_anchor_seqlets.tsv'):
            m=lookup[row['motif_id']];assert m['species']==sp and m['contribution_sign']==row['contribution_sign']
            anchor_rows+=1;pos=int(row['relative_position_bp']);low,high,offset=REGIONS[row['anchor_type']]
            if not low<=pos<high:continue
            cid=assignment[m['catalogue_id']];si=['positive','negative'].index(m['contribution_sign']);bi=(pos+offset+1000)//50
            actual[index[cid],spi,si,bi]+=1;per_motif[m['catalogue_id']]+=1
    assert np.array_equal(saved,actual) and array_sha(actual)==proof['matrix_array_sha256']
    assert actual.sum()==60328 and anchor_rows==80499
    for spi,sp in enumerate(SPECIES):
        for si,sign in enumerate(['positive','negative']):assert np.array_equal(actual[:,spi,si].sum(0),totals[sp,sign])
    ranked=sorted(class_ids,key=lambda c:(-int(actual[index[c]].sum()),c))
    assert ranked[:12]==proof['main_selection']['top12'] and ranked[12:]==proof['main_selection']['Other_members']
    wanted=np.stack([actual[index[c]] for c in ranked[:12]]+[actual[[index[c] for c in ranked[12:]]].sum(0)])
    assert np.array_equal(selected,wanted) and selected[:12].sum()==33230 and selected[12].sum()==27098
    exported=rows(folder/'class_position_counts_50bp.tsv')
    assert len(exported)==68*3*2*60
    seen=set()
    for row in exported:
        cid=row['class_id'];spi=list(SPECIES).index(row['species']);si=['positive','negative'].index(row['contribution_sign'])
        bi=(int(row['composite_start_inclusive'])+1000)//50;key=(cid,spi,si,bi)
        assert key not in seen;seen.add(key)
        assert int(row['count'])==actual[index[cid],spi,si,bi]
        assert int(row['signed_count'])==int(row['count'])*(1 if si==0 else -1)
    members=rows(folder/'motif_class_membership.tsv')
    assert len(members)==111 and {r['catalogue_id'] for r in members}==set(catalogue)
    assert all(assignment[r['catalogue_id']]==r['class_id'] for r in members)
    for c in classes['classes']:
        seq=catalogue[c['representative_id']]['consensus'];rc=seq.translate(str.maketrans('ACGT','TGCA'))[::-1]
        assert c['representative_consensus_canonical']==min(seq,rc)
        assert c['representative_reverse_complemented']==(seq!=min(seq,rc))
    return {'classes':68,'motifs_assigned_exactly_once':111,'matrix_shape':[68,3,2,60],
        'all_24480_counts_rebuilt_from_original_anchor_rows_exact':True,'matrix_array_sha256':array_sha(actual),
        'raw_anchor_rows':anchor_rows,'displayed_anchor_instances':int(actual.sum()),
        'top12_instances':33230,'Other_instances':27098,'all_six_totals_exact':True,
        'canonical_medoid_labels_exact':True,'classification_recomputed':False,'new_scientific_inference':False}
