#!/usr/bin/env python3
"""Redraw frozen support-30 results as two Nature-size vector figures.

This is a display-only entry point. It never runs attribution, motif discovery,
clustering, database comparison, inference, network access or server commands.
Scientific inputs are frozen; curated metadata and source identities are documented in data_manifest.json and source_manifest.json.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import to_rgb
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch, Rectangle, Wedge
from matplotlib.text import Text
from matplotlib.textpath import TextPath
from matplotlib.ticker import FuncFormatter, MaxNLocator
from matplotlib.transforms import Affine2D
from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_LEFT
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from reportlab.platypus import Paragraph

W, H = 183., 170.
BASE = dict(A='#009E73', C='#0072B2', G='#D81B60', T='#E69F00')
CLASS = dict(C1='#0072B2', C2='#E69F00', C3='#CC3377', C4='#009E73', C5='#882255')
SPECIES = ('arabidopsis', 'maize', 'wheat')
LATIN = dict(arabidopsis='Arabidopsis thaliana', maize='Zea mays', wheat='Triticum aestivum')
ABBR = {'Arabidopsis thaliana': 'At', 'Zea mays': 'Zm', 'Solanum lycopersicum': 'Sl'}
GLYPHS = {}

CAPTIONS = [
('Model contributions, motif positions and sequence similarity.',
 '<b>a-c</b>, Mean nucleotide contributions around transcription start sites (TSSs) and annotated gene ends (TESs) in '
 '<i>Arabidopsis thaliana</i>, <i>Zea mays</i> and <i>Triticum aestivum</i>. Curves are unsmoothed; '
 'dark and pale colors indicate positive and negative contributions, respectively. N denotes selected genes and n(x) '
 'the range of available genes across displayed positions. Motif panels show raw gene-anchor seqlet-instance counts '
 'in 50-bp bins, concatenating TSS [-1,000, 500) and TES [-500, 1,000); the dotted boundary separates these intervals. '
 'TSS/TES totals are 63/96, 25/44 and 20/8, respectively. <b>d</b>, Average-linkage tree of Smith-Waterman/ALLR-derived '
 'distance profiles. The scale represents linkage-height units, not evolutionary distance. '
 'Ring colors indicate five pre-existing long-PCC sequence classes, not a tree cut; orange tips denote positive motifs. <b>e</b>, Original-orientation, complete 14-bp '
 'information logos and consensus sequences for all seven motifs retained from same-sign candidate pools >100 with per-motif '
 'support >=30. n denotes supporting seqlets. Every retained motif is positive; this does not imply the absence of negative contributions. '
 'C1 groups At-M1 with reverse-complemented Zm-M2, while displayed sequences retain their original orientation. '
 'Letter heights equal probability multiplied by column information (uniform background; no small-sample correction). '
 'Tree classes describe sequence similarity; database comparison is shown separately. Similarity alone does not establish TF identity, binding or function.'),
('Complete alignments to significant JASPAR reference profiles.',
 '<b>a-c</b>, Significant matches for At-M1, At-M3 and Zm-M2 against JASPAR 2026 CORE plants: '
 '7, 4 and 11 query-reference pairs, respectively (22 pairs; 14 unique reference profiles). '
 'The retained query motifs belong to the primary same-sign candidate-pool >100, motif-support >=30 analysis. '
 'All matches with q below 0.05 and overlap of at least 6 bp are shown. '
 'Bold query labels identify GRO-seq motifs; n denotes supporting seqlets. Each reference is labeled with its TF name, '
 'species abbreviation, versioned JASPAR ID and alignment orientation (+, forward; -, reverse complement). '
 'Reference abbreviations are At, <i>Arabidopsis thaliana</i>; Zm, <i>Zea mays</i>; and Sl, <i>Solanum lycopersicum</i>. '
 'Complete target matrices are shown at their Tomtom offsets and orientations, including sequence outside the 14-bp query. '
 'All rows use the same aligned coordinate range [-6, 24] and information scale (0-2 bits); the gray background marks query positions [0, 14). '
 'Letter heights equal probability multiplied by column information using a uniform background, without small-sample correction or display pseudocount. '
 'Displayed q values have three significant digits; exact values and complete matrices are available in the source data. '
 'Sequence similarity supports candidate annotations but does not establish a unique TF identity, direct binding or regulatory function.')
]

def require(test, message):
    if not test:
        raise ValueError(message)

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def arrsha(array):
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()

def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))

def dump(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)+'\n', encoding='utf-8')

def configure(font_dir):
    fonts = {}
    for kind, name in [('regular','arial.ttf'),('bold','arialbd.ttf'),('italic','ariali.ttf'),('bolditalic','arialbi.ttf')]:
        path = font_dir / name
        require(path.is_file(), 'Supply licensed Arial fonts: '+str(path))
        font_manager.fontManager.addfont(str(path))
        fonts[kind] = dict(path=str(path), sha256=sha(path))
        pdfmetrics.registerFont(TTFont('Arial-'+kind, str(path)))
    pdfmetrics.registerFontFamily('Arial-regular', normal='Arial-regular', bold='Arial-bold', italic='Arial-italic', boldItalic='Arial-bolditalic')
    plt.rcParams.update({'font.family':'Arial', 'font.size':6., 'pdf.fonttype':42, 'ps.fonttype':42,
                         'svg.fonttype':'none', 'axes.unicode_minus':False, 'axes.linewidth':.4,
                         'path.simplify':False, 'savefig.facecolor':'white', 'axes.facecolor':'white',
                         'text.color':'black', 'axes.labelcolor':'black', 'xtick.color':'black', 'ytick.color':'black'})
    for base in 'ACGT':
        path = TextPath((0,0),base,size=1,prop=FontProperties(family='Arial',weight='bold'))
        GLYPHS[base] = path, path.get_extents()
    return fonts

def text(fig,x,y,s,size=6.,**kwargs):
    return fig.text(x/W,1-y/H,s,fontsize=size,ha=kwargs.pop('ha','left'),va=kwargs.pop('va','center'),color='black',**kwargs)

def axes(fig,x,y,w,h):
    return fig.add_axes([x/W,(H-y-h)/H,w/W,h/H])

def swatch(fig,x,y,color,w=2.,h=1.):
    fig.add_artist(Rectangle((x/W,1-(y+h/2)/H),w/W,h/H,transform=fig.transFigure,facecolor=color,edgecolor='none'))

def panel_label(fig,x,y,label):
    return text(fig,x,y,label,8.,weight='bold')

def style(ax):
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(labelsize=5.5,length=1.5,width=.35,pad=1.3)
    ax.grid(axis='y',color='#e6e6e6',lw=.25)
    ax.set_axisbelow(True)

def logo(ax,ppm,start=0,xlim=(0,14),shade=False):
    ppm = np.asarray(ppm,dtype=float)
    require(ppm.ndim==2 and ppm.shape[1]==4 and np.isfinite(ppm).all() and (ppm>=0).all(),'Invalid PPM')
    require(np.allclose(ppm.sum(axis=1),1,rtol=0,atol=2.1e-6),'Invalid PPM row sum')
    p = ppm/ppm.sum(axis=1,keepdims=True)
    info = np.maximum(0,2+np.sum(p*np.log2(np.maximum(p,1e-300)),axis=1))
    heights = p*info[:,None]
    if shade:
        ax.axvspan(0,14,color='#eeeeee',zorder=0)
    rendered = []
    for pos,values in enumerate(heights):
        bottom=0.
        for i in np.argsort(values,kind='stable'):
            h=float(values[i])
            if h<=1e-10: continue
            base='ACGT'[i]
            path,box=GLYPHS[base]
            tr=Affine2D().translate(-box.x0,-box.y0).scale(.86/box.width,h/box.height).translate(start+pos+.07,bottom)
            drawn=path.transformed(tr).get_extents()
            require(abs(drawn.height-h)<1e-10,'Logo height altered')
            ax.add_patch(PathPatch(path,transform=tr+ax.transData,facecolor=BASE[base],lw=0,zorder=2))
            bottom+=h
        rendered.append(bottom)
    require(np.allclose(rendered,info,rtol=0,atol=1e-9),'Logo stack differs')
    ax.set(xlim=xlim,ylim=(0,2),xticks=[],yticks=[])
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.axhline(0,color='#999999',lw=.3)
    ax.plot([xlim[0],xlim[0]],[0,2],color='#999999',lw=.3)
    return dict(source_ppm_sha256=arrsha(ppm),normalized_ppm_sha256=arrsha(p),start=int(start),end=int(start+len(p)),
                full_columns=len(p),information_bits=info.tolist(),heights=heights.tolist(),rendered_height_totals=rendered,
                complete_matrix_drawn=True,xlim=list(xlim),ylim=[0,2])

def base_legend(fig,x,y,step=8.):
    for i,b in enumerate('ACGT'):
        swatch(fig,x+i*step,y,BASE[b])
        text(fig,x+2.8+i*step,y,b,6.)

def page1(arrays,meta,classification):
    fig=plt.figure(figsize=(W/25.4,H/25.4))
    audit={'curves':[],'bars':[],'logos':[]}
    bindings=meta['contribution_panel']['y_bindings']; totals=meta['motif_panel']['totals']
    cols=[(14.,43.),(63.,43.),(119.,62.)]
    for (x,w),label in zip(cols,['TSS-centred','TES-centred','Motif positions (instances)']):
        text(fig,x+w/2,2.5,label,7.,ha='center')
    text(fig,2.2,53,'Mean attribution (logit)',6.,rotation=90,ha='center')
    xx=arrays['a__position_bp']; bins=arrays['b__composite_start_bp']
    require(np.array_equal(xx,np.arange(-1000,1001)) and np.array_equal(bins,np.arange(-1000,2000,50)),'Coordinates changed')
    for row,sp in enumerate(SPECIES):
        top=15.+32.*row
        panel_label(fig,.5,top-7,chr(97+row))
        text(fig,14,top-7,LATIN[sp],6.7,fontstyle='italic')
        for col,anchor in enumerate(['TSS','TES']):
            x,w=cols[col]
            sample=bindings[sp]['selected'][anchor]
            text(fig,x,top-3.2,f"N={sample['n_selected_genes']:,}; n(x)={sample['raw_display_n_min']:,}-{sample['raw_display_n_max']:,}",5.5)
            ax=axes(fig,x,top,w,20); style(ax)
            ax.set_xlim(-1000,1000); low,high=bindings[sp]['y_limits']; ax.set_ylim(low,high)
            ticks=MaxNLocator(nbins=3).tick_values(low,high); ax.set_yticks([v for v in ticks if low<=v<=high])
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:format(v,'.3g')))
            ax.tick_params(labelleft=col==0)
            ax.set_xticks([-1000,0,1000],['-1000',anchor,'1000'])
            ax.get_xticklabels()[0].set_ha('left');ax.get_xticklabels()[-1].set_ha('right')
            ax.axvline(0,color='#999999',ls=(0,(3,3)),lw=.3);ax.axhline(0,color='#999999',ls=(0,(3,3)),lw=.3)
            for base in 'ACGT':
                for sign in ['negative','positive']:
                    key=f'a__{sp}__{anchor}__{base}__{sign}'; values=arrays[key]
                    color=np.asarray(to_rgb(BASE[base]))*.58+.42 if sign=='negative' else BASE[base]
                    line,=ax.plot(xx,values,color=color,lw=.25,solid_capstyle='butt',zorder=3)
                    require(np.array_equal(line.get_ydata(),values) and np.array_equal(line.get_xdata(),xx),'Curve changed')
                    audit['curves'].append(dict(key=key,points=len(values),y_sha256=arrsha(values),x_sha256=arrsha(xx),
                                                exact_array_match=True,ylim=[low,high],line_width_pt=.25))
        x,w=cols[2];text(fig,x,top-3.2,f"TSS: {totals[sp]['TSS']} | TES: {totals[sp]['TES']} instances",5.5)
        ax=axes(fig,x,top,w,20);style(ax);ax.set(xlim=(-1000,2000),ylim=(0,15),yticks=[0,5,10,15])
        ax.set_xticks([-1000,-500,0,1000,1500,2000],['-1000','-500','TSS','TES','500','1000'])
        ax.get_xticklabels()[0].set_ha('left');ax.get_xticklabels()[-1].set_ha('right')
        for pos in [0,1000]:ax.axvline(pos,color='#999999',ls=(0,(3,3)),lw=.3)
        ax.axvline(500,color='#777777',ls=':',lw=.4)
        bottom=np.zeros(60,dtype=np.int64)
        for cl in meta['motif_panel']['classes']:
            key=f"b__{sp}__{cl['class_id']}__counts"
            if key not in arrays:continue
            values=arrays[key]; patches=ax.bar(bins,values,width=50,bottom=bottom,align='edge',color=CLASS[cl['class_id']],lw=0,zorder=3)
            require(np.array_equal([p.get_height() for p in patches],values) and np.array_equal([p.get_y() for p in patches],bottom),'Raw counts changed')
            audit['bars'].append(dict(key=key,counts=values.tolist(),bottom=bottom.tolist(),x=bins.tolist(),width=50,exact_array_match=True))
            bottom+=values
        require(int(bottom.sum())==totals[sp]['total'],'Total changed')
    text(fig,60.,105.8,'Nucleotide position (bp)',6.,ha='center')
    text(fig,150.,105.8,'Concatenated position (bp)',6.,ha='center')
    base_legend(fig,14,110.8,8.)
    text(fig,50,110.8,'Dark: positive; pale: negative',5.7)
    text(fig,119,110.8,'50-bp bins; raw counts',5.7)
    class_positions=[1.,32.,79.,110.,151.]
    for x,cl in zip(class_positions,classification['classes']):
        swatch(fig,x,115.8,CLASS[cl['class_id']],2.3,1.2)
        text(fig,x+3.2,115.8,cl['class_id']+' '+cl['label'],5.7)
    panel_label(fig,.5,121.3,'d');text(fig,5,121.3,'Motif similarity tree',6.5)
    panel_label(fig,77,121.3,'e');text(fig,82,121.3,'Motifs: original orientation (14 bp; 0-2 bits)',6.5)
    motifs=classification['motifs']; assignment={m:c['class_id'] for c in classification['classes'] for m in c['members']}
    link=np.asarray(classification['sw_linkage'],dtype=float)
    nodes={i:dict(leaves=[i],height=0.) for i in range(7)}
    for row,(l,r,h,n) in enumerate(link):
        l,r=int(l),int(r);nodes[7+row]=dict(children=[l,r],leaves=nodes[l]['leaves']+nodes[r]['leaves'],height=float(h))
        require(len(nodes[7+row]['leaves'])==int(n),'Tree membership differs')
    order=nodes[12]['leaves'];hmax=nodes[12]['height']
    for i,a in zip(order,np.linspace(90,-230,7)):nodes[i]['angle']=float(a)
    for i in range(7,13):nodes[i]['angle']=float(np.mean([nodes[c]['angle'] for c in nodes[i]['children']]))
    for n in nodes.values():n['radius']=1-n['height']/hmax
    def polar(r,a):return np.array([r*math.cos(math.radians(a)),r*math.sin(math.radians(a))])
    ax=axes(fig,0.,123.4,75.,46.2);ax.set_aspect('equal');ax.set(xlim=(-1.55,1.55),ylim=(-1.55,1.55));ax.axis('off')
    for i in range(7,13):
        n=nodes[i];children=[nodes[c] for c in n['children']]
        pts=np.array([polar(n['radius'],a) for a in np.linspace(children[0]['angle'],children[1]['angle'],120)])
        ax.plot(pts[:,0],pts[:,1],color='#666666',lw=.55)
        for ci in n['children']:
            child=nodes[ci];pts=np.array([polar(n['radius'],child['angle']),polar(child['radius'],child['angle'])])
            ax.plot(pts[:,0],pts[:,1],color='#666666',lw=.55)
            if ci<7:
                pts=np.array([polar(max(n['radius'],.9),child['angle']),polar(1,child['angle'])]);ax.plot(pts[:,0],pts[:,1],color='#D55E00',lw=1.05)
    for i in order:
        m=motifs[i];angle=nodes[i]['angle'];cl=assignment[m['catalogue_id']]
        ax.add_patch(Wedge((0,0),1.09,angle-19,angle+19,width=.055,facecolor=CLASS[cl],edgecolor='white',lw=.25))
        left=90<angle%360<270
        ax.text(*polar(1.16,angle),m['catalogue_id'],ha='right' if left else 'left',va='center',fontsize=5.5,
                rotation=angle+(180 if left else 0),rotation_mode='anchor',color='black')
    scale=5/hmax
    ax.plot([-.95,-.95+scale],[-1.32,-1.32],color='#666666',lw=.55)
    for v in [-.95,-.95+scale]:ax.plot([v,v],[-1.34,-1.30],color='#666666',lw=.55)
    ax.text(-.95+scale/2,-1.49,'5 height units',ha='center',fontsize=5.5,color='black')
    # Support and consensus text is aligned with each complete original PPM.
    for row,m in enumerate(motifs):
        top=125.8+6.4*row;mid=m['catalogue_id'];cl=assignment[mid]
        swatch(fig,78.,top+1.5,CLASS[cl],1.7,1.1)
        text(fig,80.5,top+1.5,f"{mid} | {cl} | n={m['n_seqlets']}",5.5)
        text(fig,80.5,top+4.1,m['consensus'],5.5)
        ax=axes(fig,129.,top,52.,4.7)
        heights=logo(ax,m['ppm'])
        if row==0:
            text(fig,127.7,top,'2',5.5,ha='right');text(fig,127.7,top+4.7,'0',5.5,ha='right')
        require(m['consensus']==''.join('ACGT'[i] for i in np.asarray(m['ppm']).argmax(axis=1)),'Consensus changed')
        audit['logos'].append(dict(motif_id=mid,support=int(m['n_seqlets']),class_id=cl,consensus=m['consensus'],**heights))
    audit['tree']=dict(linkage=link.tolist(),leaf_order=[motifs[i]['catalogue_id'] for i in order],nodes=nodes,
                       exact_frozen_topology_and_heights=True,classes_are_not_tree_cut=True)
    require(len(audit['curves'])==48 and len(audit['bars'])==7 and len(audit['logos'])==7,'Missing page-one results')
    return fig,audit

def page2(aligned,classification):
    fig=plt.figure(figsize=(W/25.4,H/25.4));audits=[];checks=[]
    motifs={m['catalogue_id']:m for m in classification['motifs']}
    panels={p['query_id']:p for p in aligned['panels']}
    layout=[('At-M1','a',0.,3.,9.4),('At-M3','b',0.,94.,9.4),('Zm-M2','c',94.,3.,11.6)]
    for mid,letter,left,top,pitch in layout:
        p=panels[mid];m=motifs[mid]
        require(int(m['n_seqlets'])==int(p['support']) and np.array_equal(m['ppm'],p['query_ppm']),'Primary support/PPM binding differs')
        panel_label(fig,left+.5,top,letter)
        text(fig,left+5,top,mid,7.,weight='bold')
        text(fig,left+24,top,p['species_name'],6.3,fontstyle='italic')
        lx=left+32.;lw=43.;qx=left+89.
        text(fig,qx,top+4.2,'q value',5.7,ha='right')
        y=top+8.
        text(fig,left+5,y+1.8,mid+' (query)',6.,weight='bold')
        text(fig,left+5,y+4.7,f"n={p['support']} seqlets",5.5)
        ax=axes(fig,lx,y,lw,7.1);rec=logo(ax,p['query_ppm'],0,(-6,24),True)
        text(fig,lx-1.2,y,'2',5.5,ha='right');text(fig,lx-1.2,y+7.1,'0',5.5,ha='right')
        audits.append(dict(query_id=mid,role='query',target_id=None,**rec))
        for r in p['references']:
            y+=pitch
            ori=r['orientation'];original=np.asarray(r['target_ppm_original'],float);target=np.asarray(r['target_ppm_aligned'],float)
            oriented=original if ori=='+' else original[::-1,::-1]
            # The frozen alignment exporter normalizes row sums after orientation.
            # Verify equivalence at that same normalization, retaining both raw matrices.
            require(ori in ['+','-'] and np.allclose(target/target.sum(axis=1,keepdims=True),
                    oriented/oriented.sum(axis=1,keepdims=True),rtol=0,atol=1e-12),'Complete oriented target changed')
            start,end=int(r['target_start']),int(r['target_end'])
            require(start==-int(r['optimal_offset']) and end==start+len(target),'Offset/end differs')
            overlap=max(0,min(end,14)-max(start,0))
            require(overlap==int(r['overlap']) and overlap>=6 and float(r['q_value'])<.05,'Selected pair differs')
            require(start>=-6 and end<=24,'Global plotting domain would truncate reference')
            text(fig,left+5,y+1.8,f"{r['tf_name']} ({ABBR[r['target_species']]})",6.)
            text(fig,left+5,y+4.7,r['target_id']+f' ({ori})',5.5)
            text(fig,qx,y+3.7,format(float(r['q_value']),'#.3g'),5.7,ha='right')
            ax=axes(fig,lx,y,lw,7.1);rec=logo(ax,target,start,(-6,24),True)
            audits.append(dict(query_id=mid,role='reference',target_id=r['target_id'],**rec))
            checks.append({k:r[k] for k in ['target_id','tf_name','target_species','q_value','orientation','optimal_offset','target_start','target_end','target_width','overlap']}|dict(query_id=mid,q_display=format(float(r['q_value']),'#.3g'),full_target_and_alignment_exact=True))
        yy=y+9.2
        fig.add_artist(Line2D([lx/W,(lx+lw)/W],[1-yy/H,1-yy/H],transform=fig.transFigure,color='#777777',lw=.3))
        for tick in [-6,0,14,24]:
            tx=lx+(tick+6)/30*lw
            text(fig,tx,yy+2.5,str(tick),5.5,ha='center')
        text(fig,lx+lw/2,yy+6.1,'Aligned position (bp)',5.7,ha='center')
    base_legend(fig,5,165.2,8.)
    swatch(fig,46,165.2,'#eeeeee',3.,2.)
    text(fig,50.5,165.2,'Query [0,14); all rows: 0-2 bits',5.7)
    text(fig,111,165.2,'22 pairs; 14 reference profiles',5.7)
    require(len(checks)==22 and len(audits)==25 and len({r['target_id'] for r in checks})==14,'Missing comparison pairs')
    return fig,dict(logos=audits,alignment_checks=checks,pair_counts={p['query_id']:len(p['references']) for p in aligned['panels']},
                    global_xlim=[-6,24],ylim_bits=[0,2],query_span=[0,14],full_reference_matrices_preserved=True,no_best_hit_selection=True)

def check_text(fig):
    fig.canvas.draw();renderer=fig.canvas.get_renderer();records=[]
    for t in fig.findobj(match=Text):
        if not t.get_visible() or not t.get_text().strip(): continue
        b=t.get_window_extent(renderer)
        require(b.x0>=-1 and b.y0>=-1 and b.x1<=fig.bbox.width+1 and b.y1<=fig.bbox.height+1,'Text outside artwork: '+t.get_text())
        require(t.get_fontsize()>=5.5 and t.get_fontsize()<=8.,'Unexpected label font size')
        if t.get_fontsize()>7: require(t.get_fontsize()==8 and t.get_text() in list('abcde') and t.get_fontweight()=='bold','Only panel letters may be 8pt')
        require(to_rgb(t.get_color())==(0,0,0),'Nonblack text label')
        records.append(dict(text=t.get_text(),font_pt=t.get_fontsize(),font_style=t.get_fontstyle(),font_weight=t.get_fontweight(),
                            bbox_mm=[float(v/fig.dpi*25.4) for v in [b.x0,b.y0,b.x1,b.y1]],black=True))
    return records

def make_a4(artworks,out):
    mm=72/25.4;writer=PdfWriter();caption_records=[]
    for index,(art,(title,body)) in enumerate(zip(artworks,CAPTIONS),1):
        plain=re.sub('<[^>]+>','',body);words=len((title+' '+plain).split());require(words<250,'Caption exceeds 250 words')
        stream=io.BytesIO();c=Canvas(stream,pagesize=(210*mm,297*mm),pageCompression=1,initialFontName='Arial-regular')
        c.setTitle('GRO-seq primary support-30 results - two-page A4 review')
        style=ParagraphStyle('caption',fontName='Arial-regular',fontSize=9.,leading=11.4,alignment=TA_LEFT,textColor='black')
        p=Paragraph('<b>'+title+'</b> '+body,style)
        pw,ph=p.wrap(183*mm,84*mm)
        require(ph<=84*mm,'Caption exceeds available A4 space')
        p.drawOn(c,13.5*mm,(297-194)*mm-ph)
        c.setFont('Arial-regular',7.);c.drawString(13.5*mm,12*mm,'Primary version: candidate pool >100; motif support >=30. Review layout; no formal figure number.')
        c.drawRightString(196.5*mm,12*mm,f'{index} / 2');c.showPage();c.save();stream.seek(0)
        page=PdfReader(stream).pages[0];artpage=PdfReader(art).pages[0]
        page.merge_transformed_page(artpage,Transformation().translate(13.5*mm,(297-12-170)*mm))
        writer.add_page(page)
        caption_records.append(dict(page=index,word_count=words,body_and_title_font_pt=9.,top_mm=194.,height_mm=ph/mm,
                                    bottom_mm=194+ph/mm,artwork_offset_top_left_mm=[13.5,12],artwork_scale=1.))
    path=out/'GROseq_primary_integrated_two_pages_A4.pdf';writer.write(path)
    return path,caption_records

def pdf_check(path,expected):
    r=PdfReader(path);require(len(r.pages)==len(expected),'Unexpected PDF pages')
    rec=[]
    for i,(p,size) in enumerate(zip(r.pages,expected),1):
        mm=[float(p.mediabox.width)*25.4/72,float(p.mediabox.height)*25.4/72]
        require(np.allclose(mm,size,atol=.001),'Wrong PDF dimensions')
        require(len(p.images)==0,'Raster image embedded in vector artwork')
        fonts=[];embedded=[]
        for obj in (p.get('/Resources').get('/Font') or {}).values():
            f=obj.get_object();name=str(f.get('/BaseFont'));fonts.append(name)
            require('Arial' in name,'Unexpected PDF font '+name)
            descendants=f.get('/DescendantFonts') or [f]
            for descendant in descendants:
                descriptor=descendant.get_object().get('/FontDescriptor')
                require(descriptor is not None,'Font descriptor missing')
                descriptor=descriptor.get_object()
                require(any(k in descriptor for k in ['/FontFile','/FontFile2','/FontFile3']),'Arial font is not embedded')
            embedded.append(dict(font=name,embedded=True))
        rec.append(dict(page=i,dimensions_mm=mm,embedded_raster_images=0,font_names=fonts,font_embedding=embedded,text_characters=len(p.extract_text())))
    return rec

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    repository=Path(__file__).resolve().parents[3]
    parser.add_argument('--data',type=Path,default=repository/'figure/data/figure3')
    parser.add_argument('--output',type=Path,default=repository/'figure/results/figure3')
    parser.add_argument('--font-dir',type=Path,default=Path(os.environ.get('GROSEQ_FONT_DIR','C:/Windows/Fonts')))
    args=parser.parse_args();out=args.output.resolve();source=args.data.resolve();verify=out/'verification';verify.mkdir(parents=True,exist_ok=True)
    require(source!=out and source not in out.parents and out not in source.parents,'Use independent input and output directories')
    manifest=read(source/'data_manifest.json')
    for r in manifest['files']:
        require(sha(source/r['file'])==r['sha256'],'Frozen input copy hash mismatch: '+r['file'])
    meta=read(source/'plot_config.json');classification=read(source/'classification.json');aligned=read(source/'aligned_motifs.json')
    require(meta['numeric_checks_passed'] and meta['all_plotted_arrays_exact'],'Prior figure verification not passed')
    with np.load(source/'plotting_arrays.npz',allow_pickle=False) as z: arrays={k:z[k].copy() for k in z.files}
    require(len(arrays)==70 and all(arrsha(v)==meta['array_catalogue'][k]['sha256'] for k,v in arrays.items()),'Frozen arrays changed')
    require(len(classification['motifs'])==7 and len(classification['classes'])==5,'Not primary support-30 catalogue')
    require(all(int(m['n_seqlets'])>=30 and m['contribution_sign']=='positive' for m in classification['motifs']),'Wrong motif support/sign')
    fonts=configure(args.font_dir)
    figures=[page1(arrays,meta,classification),page2(aligned,classification)]
    reports=[];artworks=[]
    for i,(fig,audit) in enumerate(figures,1):
        texts=check_text(fig);stem=out/f'GROseq_primary_integrated_page{i}_artwork_183x170mm'
        for ext in ['pdf','svg','png']:fig.savefig(stem.with_suffix('.'+ext),dpi=300)
        artworks.append(stem.with_suffix('.pdf'));plt.close(fig)
        reports.append(dict(page=i,numeric_mapping=audit,text_layout=texts,artwork_size_mm=[W,H]))
    review,caption_records=make_a4(artworks,out)
    for i,(title,body) in enumerate(CAPTIONS,1):
        (out/f'page{i}_figure_caption.txt').write_text(title+'\n'+re.sub('<[^>]+>','',body)+'\n',encoding='utf-8')
    pdfs={p.name:pdf_check(p,[[183,170]]) for p in artworks}
    pdfs[review.name]=pdf_check(review,[[210,297],[210,297]])
    four=PdfWriter()
    for p in [review,*artworks]:four.append(p)
    four_path=verify/'actual_four_pages_for_visual_review.pdf';four.write(four_path)
    pdfs[four_path.name]=[dict(rec,page=i) for i,rec in enumerate(pdfs[review.name]+pdfs[artworks[0].name]+pdfs[artworks[1].name],1)]
    report=dict(schema='groseq_primary_two_page_nature_display_v1',numeric_checks_passed=True,
                primary_version=dict(candidate_pool_threshold_strictly_greater_than=100,motif_support_at_least=30,motifs=7,classes=5),
                formal_figure_number_assigned=True,scientific_recomputation=False,source_manifest_sha256=sha(source/'data_manifest.json'),
                fonts=fonts,all_labels_black=True,ordinary_artwork_text_range_pt=[5.5,7],panel_letters_pt=8,panel_letters_bold=True,
                vector_text_policy='Arial TrueType embedded in PDF; SVG labels editable; logo glyphs are vectors',
                base_colors=BASE,class_colors=CLASS,negative_curve_formula='0.58*positive_RGB + 0.42*white',
                pages=reports,captions=caption_records,pdf_checks=pdfs,
                no_screenshot_composition=True,artwork_scale_on_A4=1.,
                visual_review='Pending actual-PDF rendering and visual inspection',script_sha256=sha(__file__))
    dump(verify/'plotting_numeric_and_layout_verification.json',report)
    print(json.dumps(dict(status='numeric_and_layout_checks_passed',output=str(out),artwork_mm=[W,H],captions=caption_records)))

if __name__=='__main__':main()
