"""Assign existing initial-centre anchor counts to supplied descriptive classes.

No motif/seqlet discovery, PPM change, sign change, gene-coordinate remapping,
tree computation, model/attribution or database comparison is performed.
"""
from pathlib import Path
from collections import Counter
import argparse,csv,hashlib,json,shutil
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
SPECIES=['arabidopsis','maize','wheat']
SIGNS=['positive','negative']
REGIONS={'TSS':(-1000,500,0),'TES':(-500,1000,1000)}


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def arrsha(value):return hashlib.sha256(np.ascontiguousarray(value).tobytes()).hexdigest()
def read(path):return json.loads(Path(path).read_text(encoding='utf-8-sig'))
def dump(path,value):
    with path.open('x',encoding='utf-8',newline='\n') as stream:json.dump(value,stream,ensure_ascii=False,indent=2,allow_nan=False);stream.write('\n')
def table(path,records,columns):
    with path.open('x',encoding='utf-8',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=columns,delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(records)


def build(data,classification):
    meta=read(data/'plot_metadata.json');classes=read(classification)
    assert classes['schema']=='descriptive_long_PCC_display_classes_v1'
    assert classes['source_metadata_sha256']==sha(data/'plot_metadata.json')
    assert classes['n_classes']==68 and classes['n_motifs']==111
    motifs=meta['motifs'];assignment=classes['class_assignments']
    ids=[q['class_id'] for q in classes['classes']]
    assert len(ids)==len(set(ids))==68
    assert set(assignment)=={q['catalogue_id'] for q in motifs} and set(assignment.values())==set(ids)
    assert sum(len(c['members']) for c in classes['classes'])==111
    assert all(set(c['members'])=={m for m,cid in assignment.items() if cid==c['class_id']} for c in classes['classes'])
    by_motif={q['motif_id']:q for q in motifs};index={cid:i for i,cid in enumerate(ids)}
    counts=np.zeros((68,3,2,60),dtype=np.int64)
    per_motif={q['catalogue_id']:np.zeros(60,dtype=np.int64) for q in motifs}
    anchored_rows=0;displayed_rows=0;excluded_upper=Counter();seen=set()
    sources={str(classification.resolve()):sha(classification),str((data/'plot_metadata.json').resolve()):sha(data/'plot_metadata.json')}
    for sp_i,sp in enumerate(SPECIES):
        source=data/'positions'/sp/'gene_anchor_seqlets.tsv';sources[str(source.resolve())]=sha(source)
        with source.open(encoding='utf-8-sig',newline='') as stream:
            for row in csv.DictReader(stream,delimiter='\t'):
                q=by_motif[row['motif_id']];assert q['species']==sp and row['species']==sp and q['contribution_sign']==row['contribution_sign']
                anchor=row['anchor_type'];position=int(row['relative_position_bp']);low,high,offset=REGIONS[anchor]
                key=(sp,row['motif_id'],row['chrom'],row['target_head'],int(row['center0']),row['gene_id'],anchor)
                assert key not in seen;seen.add(key);anchored_rows+=1
                if position==high:excluded_upper[(sp,anchor)]+=1
                if not low<=position<high:continue
                composite=position+offset;bin_i=(composite+1000)//50
                assert 0<=bin_i<60
                cid=assignment[q['catalogue_id']];sign_i=SIGNS.index(q['contribution_sign'])
                counts[index[cid],sp_i,sign_i,bin_i]+=1
                per_motif[q['catalogue_id']][bin_i]+=1;displayed_rows+=1
    with np.load(data/'plot_arrays.npz',allow_pickle=False) as original:
        curve_hashes={k:arrsha(original[k]) for k in original.files if '__counts__' not in k and k!='position_bin_starts'}
        total_checks=[]
        for sp_i,sp in enumerate(SPECIES):
            for sign_i,sign in enumerate(SIGNS):
                actual=counts[:,sp_i,sign_i,:].sum(0);expected=original[f'{sp}__counts__{sign}']
                assert np.array_equal(actual,expected)
                total_checks.append({'species':sp,'contribution_sign':sign,'array_sha256':arrsha(actual),'instances':int(actual.sum()),'all_60_bins_exact':True})
    assert displayed_rows==int(counts.sum())==60328
    ranked=sorted(ids,key=lambda cid:(-int(counts[index[cid]].sum()),cid))
    top=ranked[:12];other=ranked[12:]
    top_total=int(sum(counts[index[cid]].sum() for cid in top));other_total=int(sum(counts[index[cid]].sum() for cid in other))
    assert len(other)==56 and top_total+other_total==60328
    selected=np.stack([counts[index[cid]] for cid in top]+[sum((counts[index[cid]] for cid in other),np.zeros((3,2,60),dtype=np.int64))])
    assert np.array_equal(selected.sum(0),counts.sum(0))
    by_catalogue={q['catalogue_id']:q for q in motifs};summary=[]
    for c in classes['classes']:
        cid=c['class_id'];representative=by_catalogue[c['representative_id']]
        original=representative['consensus'];rc=original.translate(str.maketrans('ACGT','TGCA'))[::-1];canonical=min(original,rc)
        assert original==c['representative_consensus_original'] and canonical==c['representative_consensus_canonical']
        assert (canonical!=original)==c['representative_reverse_complemented']
        row={'class_id':cid,'display_rank':ranked.index(cid)+1,'in_main_top12':cid in top,'n_motifs':len(c['members']),
            'supporting_seqlets':sum(by_catalogue[m]['n_seqlets'] for m in c['members']),
            'displayed_instances':int(counts[index[cid]].sum()),'display_fraction':int(counts[index[cid]].sum())/60328,
            'members':';'.join(c['members']),'representative_id':c['representative_id'],
            'representative_sequence_original':original,'representative_sequence_display':canonical,
            'representative_RC_for_label_only':canonical!=original,'member_sequences_original':';'.join(by_catalogue[m]['consensus'] for m in c['members']),
            'species_count':len({by_catalogue[m]['species'] for m in c['members']}),'sign_count':len({by_catalogue[m]['contribution_sign'] for m in c['members']})}
        for sp_i,sp in enumerate(SPECIES):
            for si,sign in enumerate(SIGNS):row[f'{sp}_{sign}_instances']=int(counts[index[cid],sp_i,si].sum())
        summary.append(row)
    proof={'schema':'class_position_counts_68_complete_verification_v1','status':'all_class_bins_exact_aggregate_preserved',
        'matrix_axes':['class','species','contribution_sign','concatenated_50bp_bin'],'matrix_shape':list(counts.shape),
        'class_ids':ids,'species':SPECIES,'contribution_signs':SIGNS,'dtype':str(counts.dtype),'matrix_array_sha256':arrsha(counts),
        'source_gene_anchor_rows':anchored_rows,'displayed_gene_anchor_instances':displayed_rows,
        'motifs_assigned_once':111,'class_count':68,'singleton_classes':sum(r['n_motifs']==1 for r in summary),
        'cross_species_classes':sum(r['species_count']>1 for r in summary),'mixed_sign_classes':sum(r['sign_count']>1 for r in summary),
        'class_size_maximum':max(r['n_motifs'] for r in summary),'all_6_original_total_vectors_exact':True,
        'total_checks':total_checks,'original_curve_block_hashes_preserved':curve_hashes,
        'source_bindings':sources,'source_input_files_changed':False,'new_scientific_inference_or_database_statistics':False,
        'display_intervals':{'TSS':[-1000,500],'TES':[-500,1000]},'interval_convention':'half-open; source +1000 endpoint excluded from displayed TES',
        'label_RC_changes_positions_or_contribution_sign':False,
        'excluded_exact_upper_boundaries':[{'species':sp,'anchor':anchor,'count':n} for (sp,anchor),n in sorted(excluded_upper.items())],
        'main_selection':{'rule':'Descending total displayed gene-anchor instances across all three species and both contribution signs; stable class-ID tie break',
            'top12':top,'Other_members':other,'Other_scope':'Residual sum of 56 descriptive classes, not one biological or sequence class',
            'top12_instances':top_total,'top12_fraction':top_total/60328,'Other_instances':other_total,'Other_fraction':other_total/60328,
            'species_coverage':[{'species':sp,'all_instances':int(counts[:,si].sum()),'top12_instances':int(selected[:12,si].sum()),
                'top12_fraction':int(selected[:12,si].sum())/int(counts[:,si].sum())} for si,sp in enumerate(SPECIES)]}}
    return counts,selected,summary,per_motif,proof


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base-stage',type=Path,default=HERE/'plot_data_stage')
    p.add_argument('--classification',type=Path,default=HERE/'independent_sequence_classes_20261127/portable_candidate_classes.json')
    p.add_argument('--output-stage',type=Path,default=HERE/'stage_class_coloured/v003')
    args=p.parse_args();base=args.base_stage.resolve();output=args.output_stage.resolve()
    assert not output.exists(),'Keep the old v002 stage and every prior colour attempt intact'
    data=base/'figure/data/figure3';counts,selected,summary,per_motif,proof=build(data,args.classification.resolve())
    shutil.copytree(base,output)
    newdata=output/'figure/data/figure3';folder=newdata/'sequence_classes';folder.mkdir()
    shutil.copyfile(args.classification,folder/'classification.json')
    np.savez_compressed(folder/'class_position_counts.npz',counts=counts,main_top12_plus_other=selected,
        bin_starts=np.arange(-1000,2000,50,dtype=np.int64),class_ids=np.asarray(proof['class_ids']),species=np.asarray(SPECIES),contribution_signs=np.asarray(SIGNS))
    proof['matrix_file_sha256']=sha(folder/'class_position_counts.npz');proof['generation_program']={'path':str(Path(__file__).resolve()),'sha256':sha(__file__)}
    dump(folder/'class_position_counts_verification.json',proof)
    table(folder/'class_summary.tsv',summary,list(summary[0]))
    table(folder/'motif_display_counts.tsv',[{'catalogue_id':mid,'class_id':read(args.classification)['class_assignments'][mid],
        'TSS_instances':int(v[:30].sum()),'TES_instances':int(v[30:].sum()),'total_display_instances':int(v.sum())} for mid,v in per_motif.items()],
        ['catalogue_id','class_id','TSS_instances','TES_instances','total_display_instances'])
    rows=[]
    for ci,cid in enumerate(proof['class_ids']):
        for spi,sp in enumerate(SPECIES):
            for si,sign in enumerate(SIGNS):
                for bi in range(60):
                    anchor='TSS' if bi<30 else 'TES';j=bi if bi<30 else bi-30;lo,hi,offset=REGIONS[anchor];start=lo+50*j;value=int(counts[ci,spi,si,bi])
                    rows.append({'class_id':cid,'species':sp,'contribution_sign':sign,'anchor_type':anchor,'segment_bin_index':j,
                        'relative_start_inclusive':start,'relative_end_exclusive':start+50,'composite_start_inclusive':start+offset,
                        'composite_end_exclusive':start+offset+50,'count':value,'signed_count':value if sign=='positive' else -value})
    table(folder/'class_position_counts_50bp.tsv',rows,list(rows[0]))
    lut={'schema':'shared_sequence_class_colour_LUT_v1','status':'matrix_ready_palette_pending_root_choice','same_class_same_colour_across_species_and_signs':True,
        'classes':[{'class_id':r['class_id'],'main_top12':r['in_main_top12'],'rank':r['display_rank'],'representative_id':r['representative_id'],
            'representative_sequence_display':r['representative_sequence_display'],'hex':None} for r in summary],
        'Other':{'hex':'#B8B8B8','members':proof['main_selection']['Other_members'],'scope':'Display residual of56 classes; not a new class'}}
    dump(folder/'class_colours.json',lut)
    shutil.copyfile(__file__,output/'figure/plotting/figure3/provenance/build_class_position_inputs.py')
    dump(output/'class_inputs_ready.json',{'status':'full68_class_matrix_complete_main_selection_user_approved_palette_pending',
        'base_stage':str(base),'output_stage':str(output),'matrix_proof':str(folder/'class_position_counts_verification.json'),
        'class_matrix_hash':proof['matrix_array_sha256'],'main_selection':proof['main_selection'],
        'old_stage_unchanged':True,'drawing_not_yet_changed':True})
    print(json.dumps({'output_stage':str(output),'shape':list(counts.shape),'array_sha256':proof['matrix_array_sha256'],
        'top12_instances':proof['main_selection']['top12_instances'],'top12_fraction':proof['main_selection']['top12_fraction'],
        'all_six_original_vectors_exact':True}))


if __name__=='__main__':main()
