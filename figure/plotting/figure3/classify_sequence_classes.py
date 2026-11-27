"""Descriptive long-profile PCC classes from frozen motif probability matrices.

The six numerical functions below are copied without changes from the earlier
project implementation. This does not cut the saved SW tree, discover motifs,
assign TF identities, or change contribution signs, seqlets, or coordinates.
"""
from pathlib import Path
import argparse,csv,hashlib,itertools,json
import numpy as np

ORIGINAL_FUNCTION_SOURCE_SHA256={'classify_motifs.py': '19c2deed9188198c9bdb425613634ba65d44914aac611bdc5ce376592309214c', 'classify_long_profiles.py': '973d33c5a10f6bc107702efa3f5bf6eb46c2e3e81736dca890ddc5be6b7cdafb'}

def rc(p):
    return p[::-1, ::-1].copy()



def freq(counts, pseudo=1.):
    return (counts + .25*pseudo)/(counts.sum(axis=1, keepdims=True)+pseudo)



def self_information(a, pseudo=1.):
    f=freq(a,pseudo)
    return np.sum(f*np.log2(f/.25),axis=1)



def pearson(a,b):
    x,y=a.ravel(),b.ravel()
    x=x-x.mean();y=y-y.mean()
    den=float(np.sqrt(np.dot(x,x)*np.dot(y,y)))
    return float(np.dot(x,y)/den) if den>0 else 0.



def long_candidates(a,b,min_length=10,min_information=.75):
    sa=self_information(a);fulla=sa.sum();fa=a/a.sum(1,keepdims=True)
    candidates=[]
    for reverse in (False,True):
        ob=rc(b) if reverse else b;sb=self_information(ob);fullb=sb.sum();fb=ob/ob.sum(1,keepdims=True)
        for shift in range(-len(b)+min_length,len(a)-min_length+1):
            ai=max(0,shift);bi=max(0,-shift);n=min(len(a)-ai,len(b)-bi)
            ca=float(sa[ai:ai+n].sum()/fulla);cb=float(sb[bi:bi+n].sum()/fullb)
            if n<min_length or min(ca,cb)<min_information:continue
            ap,bp=fa[ai:ai+n],fb[bi:bi+n]
            candidates.append(dict(orientation='reverse_complement' if reverse else 'forward',
                offset=shift,a_start=ai,a_end=ai+n,b_start=bi,b_end=bi+n,length=n,
                aligned_information_fraction_a=ca,aligned_information_fraction_b=cb,
                aligned_ppm_pearson=pearson(ap,bp),
                composition_residual_pearson=pearson(ap-ap.mean(0),bp-bp.mean(0))))
    return candidates



def complete_link(ids,pairs,threshold=.8):
    lookup={frozenset((p['motif_a'],p['motif_b'])):p for p in pairs}
    clusters=[(x,) for x in ids]
    while True:
        choices=[]
        for i,j in itertools.combinations(range(len(clusters)),2):
            s=min(lookup[frozenset((a,b))]['aligned_ppm_pearson'] for a in clusters[i] for b in clusters[j])
            if s>=threshold:choices.append((s,i,j))
        if not choices:break
        _,i,j=max(choices,key=lambda x:(x[0],-x[1],-x[2]))
        merged=tuple(sorted(clusters[i]+clusters[j],key=ids.index))
        clusters=[v for k,v in enumerate(clusters) if k not in (i,j)]+[merged]
        clusters.sort(key=lambda v:min(ids.index(x) for x in v))
    return [list(v) for v in clusters]



def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--metadata',required=True,type=Path)
    parser.add_argument('--output',required=True,type=Path)
    args=parser.parse_args()
    assert not args.output.exists(),'Never overwrite a selected or previous result'
    raw=args.metadata.read_bytes();metadata=json.loads(raw.decode('utf-8-sig'))
    motifs=metadata['motifs'];ids=[m['catalogue_id'] for m in motifs]
    assert len(ids)==len(set(ids)) and len(ids)>=2
    counts={}
    for m in motifs:
        ppm=np.asarray(m['ppm'],dtype=float);n=int(m['n_seqlets'])
        tol=max(1e-10,2*np.finfo(np.dtype(m['source_ppm_dtype'])).eps*n)
        recovered=np.rint(ppm*n)
        assert ppm.ndim==2 and ppm.shape[1]==4 and n>0 and tol<.01
        assert np.isfinite(ppm).all() and np.all(ppm>=0)
        assert np.allclose(ppm*n,recovered,atol=tol,rtol=0) and np.all(recovered.sum(1)==n)
        counts[m['catalogue_id']]=recovered
    pairs=[]
    for a,b in itertools.combinations(motifs,2):
        candidates=long_candidates(counts[a['catalogue_id']],counts[b['catalogue_id']],10,.75)
        assert candidates,'No qualifying long alignment; cannot assign an invented correlation'
        best=max(candidates,key=lambda c:(c['aligned_ppm_pearson'],c['length'],min(c['aligned_information_fraction_a'],c['aligned_information_fraction_b']),c['orientation']=='forward',-abs(c['offset'])))
        pairs.append(dict(motif_a=a['catalogue_id'],motif_b=b['catalogue_id'],**best))
    groups=complete_link(ids,pairs,.8)
    table={m['catalogue_id']:m for m in motifs}
    scores={frozenset((p['motif_a'],p['motif_b'])):p['aligned_ppm_pearson'] for p in pairs}
    classes=[]
    for number,members in enumerate(groups,1):
        # Representative selection only; does not affect class membership.
        means={m:sum(scores[frozenset((m,n))] for n in members if m!=n)/(len(members)-1) if len(members)>1 else 1. for m in members}
        medoid=max(members,key=lambda m:(means[m],-ids.index(m)))
        original=table[medoid]['consensus']
        reverse=original.translate(str.maketrans('ACGT','TGCA'))[::-1]
        canonical=min(original,reverse)
        classes.append(dict(class_id=f'SC{number:02d}',members=members,representative_id=medoid,
            representative_consensus_original=original,representative_consensus_canonical=canonical,
            representative_reverse_complemented=canonical!=original,
            representative_policy='Largest unweighted mean within-class pairwise best eligible PPM PCC; ties use frozen catalogue order; optional lexicographic original/RC canonical consensus for labels only',
            support=sum(int(table[m]['n_seqlets']) for m in members),n_motifs=len(members)))
    result=dict(schema='descriptive_long_PCC_display_classes_v1',status='descriptive_candidate_for_display',
        n_motifs=len(ids),n_classes=len(classes),source_metadata_sha256=hashlib.sha256(raw).hexdigest(),
        grouping_rule=dict(minimum_overlap_bp=10,minimum_self_information_coverage_both=.75,minimum_pearson=.8,
            orientations=['forward','reverse_complement'],clustering='Complete linkage; all pairs within each class pass',
            matrix_information='Integer counts recovered using actual support and source dtype tolerance; background0.25 and total pseudocount1 per position',
            alignment='Highest flattened PPM Pearson across eligible maximal-overlap ungapped offsets',calibrated_significance_test=False),
        original_function_source_sha256=ORIGINAL_FUNCTION_SOURCE_SHA256,classes=classes,
        class_assignments={m:c['class_id'] for c in classes for m in c['members']},long_pairwise=pairs,
        label_scope='SC IDs and actual member consensus are descriptive; representative is not an exact sequence shared by all seqlets, TF identity, function or evolutionary homology',
        saved_tree_reestimated=False,seqlets_positions_and_contribution_signs_changed=False)
    with args.output.open('x',encoding='utf-8',newline='\n') as stream:
        json.dump(result,stream,ensure_ascii=False,indent=2,allow_nan=False);stream.write('\n')
    assert args.metadata.read_bytes()==raw
    print(json.dumps(dict(n_motifs=len(ids),n_classes=len(classes),output=str(args.output.resolve()),source_metadata_unchanged=True)))

if __name__=='__main__':main()
