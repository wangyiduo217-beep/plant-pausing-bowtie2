"""Shared-class position displays from existing strand-oriented seed counts."""
from pathlib import Path
import hashlib,json,math
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch,Rectangle
from matplotlib.ticker import MaxNLocator
import drawing_model as model
import drawing_renderer as renderer

W,H=210.,297.
SPECIES=['arabidopsis','maize','wheat']
NAMES=['Arabidopsis thaliana','Zea mays','Triticum aestivum']
SIGNS=['positive','negative']
MIN_PT=8.5
ARRSHA=lambda a:hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def read(path):return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def inputs(data_dir,totals):
    directory=Path(data_dir)/'sequence_classes'
    proof=read(directory/'class_position_counts_verification.json')
    classes=read(directory/'classification.json');lut=read(directory/'class_colours.json')
    assert classes['n_classes']==68 and proof['all_6_original_total_vectors_exact']
    with np.load(directory/'class_position_counts.npz',allow_pickle=False) as arrays:
        counts=arrays['counts'].copy();selected=arrays['main_top12_plus_other'].copy()
        class_ids=arrays['class_ids'].tolist();starts=arrays['bin_starts'].copy()
    assert counts.shape==(68,3,2,60) and selected.shape==(13,3,2,60) and np.all(counts>=0)
    assert ARRSHA(counts)==proof['matrix_array_sha256']
    assert class_ids==proof['class_ids']
    assert np.array_equal(selected.sum(0),counts.sum(0))
    for sp_i,sp in enumerate(SPECIES):
        for si,sign in enumerate(SIGNS):assert np.array_equal(counts[:,sp_i,si].sum(0),totals[sp,sign])
    byid={r['class_id']:r for r in lut['classes']}
    assert set(byid)==set(class_ids) and all(r['hex'] for r in byid.values())
    assert len({r['hex'] for r in byid.values()})==68
    top=proof['main_selection']['top12'];assert len(top)==12
    return {'counts':counts,'selected':selected,'starts':starts,'class_ids':class_ids,'top12':top,
        'byid':byid,'other_hex':lut['Other']['hex'],'proof':proof,'classes':classes,'LUT':lut}


def stack(ax,c,sp_i):
    ids=c['top12']+['Other'];audits=[]
    for si,sign in enumerate(SIGNS):
        baseline=np.zeros(60,dtype=np.int64)
        for ci,cid in enumerate(ids):
            values=c['selected'][ci,sp_i,si];factor=1 if sign=='positive' else -1
            color=c['other_hex'] if cid=='Other' else c['byid'][cid]['hex']
            include=values>0
            bars=ax.bar(c['starts'][include],factor*values[include],bottom=factor*baseline[include],width=50,
                align='edge',color=color,edgecolor='white',linewidth=.08)
            assert np.array_equal(np.asarray([b.get_height() for b in bars]),factor*values[include])
            assert np.array_equal(np.asarray([b.get_y() for b in bars]),factor*baseline[include])
            assert all(b.get_width()==50 for b in bars)
            audits.append({'species':SPECIES[sp_i],'contribution_sign':sign,'display_class':cid,'hex':color,
                'counts_all60':values.tolist(),'signed_counts_all60':(factor*values).tolist(),'width_bp':50})
            baseline+=values
        assert np.array_equal(baseline,c['counts'][:,sp_i,si,:].sum(0))
    return audits


def shared_legend(fig,c,top=237.):
    records=[]
    for i,cid in enumerate(c['top12']+['Other']):
        row,col=divmod(i,3);x,y=14+64*col,top+5.3*row
        colour=c['other_hex'] if cid=='Other' else c['byid'][cid]['hex']
        label='Other (56 classes)' if cid=='Other' else cid+' '+c['byid'][cid]['representative_sequence_display']
        fig.patches.append(Rectangle((x/W,1-(y+1)/H),3/W,2/H,transform=fig.transFigure,facecolor=colour,edgecolor='none'))
        renderer.txt(fig,x+4,y,label,MIN_PT)
        records.append({'class_id':cid,'label':label,'hex':colour,'x_mm':x,'y_mm':y})
    return records


def notes(fig,c,top=265.,raw_means=True):
    fraction=c['proof']['main_selection']['top12_fraction']
    text=[('N: selected genes; n(x): valid genes at each position; contribution curves are unsmoothed.' if raw_means else
           'Raw initial-seqlet-centre gene-anchor instances; 50-bp bins. Shared sequence-class colours.'),
        f'Top 12 classes: {100*fraction:.1f}% of displayed instances; gray Other sums the remaining 56 classes.',
        'Legend sequences are canonical medoid representatives; individual seqlets need not match exactly.',
        'TSS [-1000,500) and TES [-500,1000) are joined; the dotted join is not the gene body.',
        'Below-zero bars mirror negative-contribution counts; sign is not DNA strand or contribution amplitude.']
    for i,line in enumerate(text):renderer.txt(fig,14,top+4.5*i,line,MIN_PT)


def main_page(meta,prepared,totals,c):
    fig,base=renderer.page_one(model,prepared,meta['bindings'],meta['motifs'],totals,meta['species_summaries'])
    original_curves=list(base['curves']);original_bars=list(base['bars']);stacks=[]
    # Remove only the old aggregate histogram patches. Curves/axes/data do not move.
    for spi in range(3):
        ax=fig.axes[3*spi+2]
        for container in list(ax.containers):container.remove()
        stacks.extend(stack(ax,c,spi))
    for legend in list(fig.legends):legend.remove()
    remove=['Dark: positive contribution; pale: negative contribution',
        'N: selected genes; n(x): valid genes at each position; no smoothing.',
        'TSS [-1000,500) and TES [-500,1000) are joined at the dotted line.',
        'The join is not the gene body. Raw bars count initial-seqlet gene-anchor instances.',
        'Negative bars mirror negative model contribution; sign is not DNA strand.']
    for artist in list(fig.texts):
        if artist.get_text() in remove:artist.remove()
        elif artist.get_text()=='Candidate pool >100; post-clustering support >=60; raw 50-bp counts':
            artist.set_text('Pool >100; motif support >=60; 68 sequence classes; top 12 + Other; raw 50-bp counts')
    for i,base_letter in enumerate('ACGT'):
        x=14+16*i;y=224
        fig.patches.append(Rectangle((x/W,1-(y+1)/H),3/W,2/H,transform=fig.transFigure,facecolor=model.BASE[base_letter],edgecolor='none'))
        renderer.txt(fig,x+4,y,base_letter,MIN_PT)
    renderer.txt(fig,88,224,'Curves: dark positive; pale negative',MIN_PT)
    renderer.txt(fig,14,231,'Shared sequence classes and representative sequences',MIN_PT,weight='bold')
    legend=shared_legend(fig,c)
    notes(fig,c)
    assert base['curves']==original_curves and base['bars']==original_bars
    return fig,{'raw_curves':original_curves,'original_aggregate_bars':original_bars,'class_stacks':stacks,
        'all_six_aggregate_vectors_preserved':True,'class_legend':legend,
        'main_selection':c['proof']['main_selection'],'class_matrix_array_sha256':c['proof']['matrix_array_sha256']}


def style_positions(ax,limits):
    ax.set(xlim=(-1000,2000),ylim=limits)
    ax.set_xticks([-1000,0,1000,2000],['-1000','TSS','TES','1000'])
    ax.get_xticklabels()[0].set_ha('left');ax.get_xticklabels()[-1].set_ha('right')
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4,integer=True))
    ax.spines[['top','right']].set_visible(False)
    for x in (0,1000):ax.axvline(x,color='#999999',ls='--',lw=.5)
    ax.axvline(500,color='#999999',ls=':',lw=.5);ax.axhline(0,color='#555555',lw=.5)


def positions_page(meta,totals,c):
    fig=plt.figure(figsize=(W/25.4,H/25.4))
    renderer.txt(fig,14,12,'Positions of motif-associated seqlets',11,weight='bold')
    renderer.txt(fig,14,21,'Same sequence class, same colour across species and contribution signs; raw 50-bp counts',MIN_PT)
    pmax=max(v.max() for (sp,sign),v in totals.items() if sign=='positive')
    nmax=max(v.max() for (sp,sign),v in totals.items() if sign=='negative')
    limits=(-1.12*nmax,1.12*pmax);stacks=[]
    for spi,sp in enumerate(SPECIES):
        y=47+58*spi;summary=meta['species_summaries'][sp]
        renderer.txt(fig,14,y-8,chr(97+spi),10,weight='bold')
        renderer.txt(fig,27,y-8,NAMES[spi],9.5,style='italic')
        renderer.txt(fig,195,y-8,f"TSS {summary['TSS_instances']:,} / TES {summary['TES_instances']:,}",MIN_PT,ha='right')
        ax=renderer.axis(fig,27,y,168,37);style_positions(ax,limits)
        stacks.extend(stack(ax,c,spi))
    renderer.txt(fig,10,128,'Seqlet-anchor instances',MIN_PT,rotation=90,ha='center')
    renderer.txt(fig,111,216,'Concatenated position (bp)',MIN_PT,ha='center')
    renderer.txt(fig,14,229,'Shared sequence classes and representative sequences',MIN_PT,weight='bold')
    legend=shared_legend(fig,c,235.)
    notes(fig,c,263.,raw_means=False)
    return fig,{'class_stacks':stacks,'legend':legend,'all_six_aggregate_vectors_preserved':True,
        'main_selection':c['proof']['main_selection'],'class_matrix_array_sha256':c['proof']['matrix_array_sha256']}


def focal_class_page(c,page_index=0,per_page=12):
    classes=c['classes']['classes'];page_total=math.ceil(len(classes)/per_page)
    selected=classes[page_index*per_page:(page_index+1)*per_page]
    fig=plt.figure(figsize=(W/25.4,H/25.4))
    renderer.txt(fig,12,11,'Complete sequence-class positional profiles',11,weight='bold')
    renderer.txt(fig,198,11,f'{page_index+1} / {page_total}',MIN_PT,ha='right')
    renderer.txt(fig,12,19,'One descriptive class per row; same y scale across species within each row',MIN_PT)
    for spi,name in enumerate(NAMES):renderer.txt(fig,67+53*spi,28,name,MIN_PT,style='italic',ha='center')
    audit=[]
    for ri,cl in enumerate(selected):
        cid=cl['class_id'];ci=c['class_ids'].index(cid);colour=c['byid'][cid]['hex'];top=36+18*ri
        values=c['counts'][ci];maximum=max(1,int(values.max()));lim=1.15*maximum
        fig.patches.append(Rectangle((8/W,1-(top+3.7)/H),2.4/W,2.4/H,transform=fig.transFigure,facecolor=colour,edgecolor='none'))
        renderer.txt(fig,11.4,top+3,cid,MIN_PT,weight='bold',color='black')
        renderer.txt(fig,8,top+8,cl['representative_consensus_canonical'],MIN_PT)
        for spi,sp in enumerate(SPECIES):
            ax=renderer.axis(fig,45+53*spi,top,45,12.5)
            ax.set(xlim=(-1000,2000),ylim=(-lim,lim))
            ax.spines[['top','right']].set_visible(False)
            for x in (0,1000):ax.axvline(x,color='#AAAAAA',ls='--',lw=.35)
            ax.axvline(500,color='#AAAAAA',ls=':',lw=.35);ax.axhline(0,color='#555555',lw=.35)
            for si,sign in enumerate(SIGNS):
                count=values[spi,si];mask=count>0;factor=1 if si==0 else -1
                bars=ax.bar(c['starts'][mask],factor*count[mask],width=50,align='edge',color=colour,lw=0)
                assert np.array_equal(np.asarray([b.get_height() for b in bars]),factor*count[mask])
            ax.set_yticks([-maximum,0,maximum] if spi==0 else [])
            if ri==len(selected)-1:
                ax.set_xticks([-1000,0,1000,2000],['-1000','TSS','TES','1000'])
                ax.get_xticklabels()[0].set_ha('left');ax.get_xticklabels()[-1].set_ha('right')
            else:ax.set_xticks([])
            ax.tick_params(labelsize=MIN_PT,pad=.7,length=1.2,width=.35)
            audit.append({'class_id':cid,'species':sp,'positive_counts':values[spi,0].tolist(),
                'negative_counts':values[spi,1].tolist(),'hex':colour,'row_scale_absolute_maximum':maximum})
    renderer.txt(fig,12,266,'Raw gene-anchor instances per 50 bp; positive-contribution counts above zero, negative below.',MIN_PT)
    renderer.txt(fig,12,271,'Each row has its own scale; compare species within a row. The join is not the gene body.',MIN_PT)
    renderer.txt(fig,12,276,'Sequence labels are canonical medoid representatives; members may differ or be reverse-complemented.',MIN_PT)
    renderer.txt(fig,12,281,'Full class IDs and member sequences are tabulated separately; colour does not assign TF function.',MIN_PT)
    return fig,{'page':page_index+1,'pages':page_total,'class_ids':[q['class_id'] for q in selected],
        'all_focal_profiles':audit,'matrix_array_sha256':c['proof']['matrix_array_sha256']}
