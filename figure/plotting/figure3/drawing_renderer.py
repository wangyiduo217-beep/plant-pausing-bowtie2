"""Final approved Arial layout; original 3 page-one repairs applied directly."""
from pathlib import Path
from types import SimpleNamespace
import hashlib,json,math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Patch,PathPatch
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D
import logging
from matplotlib.backends.backend_pdf import RendererPdf
from matplotlib import font_manager
from matplotlib.text import Text
from matplotlib.colors import to_rgb
from matplotlib.ticker import MaxNLocator,FuncFormatter
from pypdf import PdfReader
from pypdf.generic import ContentStream
MIN_PT=8.5
W,H=210.,297.
def need(ok,msg):
    if not ok:raise ValueError(msg)


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))


def dump(p,o):Path(p).write_text(json.dumps(o,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')


def arrsha(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def txt(fig,x,y,value,size=MIN_PT,**kw):
    return fig.text(x/W,1-y/H,value,fontsize=max(size,MIN_PT),va=kw.pop('va','center'),**kw)


def axis(fig,x,y,w,h):return fig.add_axes([x/W,(H-y-h)/H,w/W,h/H])


def fonts(args):
    names={};provided=[args.arial_regular,args.arial_bold,args.arial_italic]
    if args.pdf_core14_labels:
        need(not any(provided),'Choose either genuine Arial files or explicit PDF Base14 labels, not both')
        need(args.logo_font is not None and args.logo_font.is_file(),'Base14 labels require explicit --logo-font for nucleotide vector outlines')
        family='Arial';glyph_font=args.logo_font
        names.update(mode='PDF_Core14_Arial_labels',pdf_use14corefonts=True,
            expected_label_faces=['Arial','Arial-Bold','Arial-Oblique','Arial-BoldOblique'],
            label_font_file=None,label_fonts_embedded=False,
            provenance='PDF Base14 Arial uses Matplotlib packaged AFM metrics and viewer standard-font realization. No Arial TTF/OTF is claimed.',
            embedding_and_TPJ_production_acceptance='pending; use genuine local Arial files if embedded production fonts are required')
    else:
        need(all(p is not None for p in provided),'Supply all three genuine Arial font files, or explicitly use --pdf-core14-labels --logo-font PATH')
        for key,p in zip(('regular','bold','italic'),provided):
            need(p.is_file(),'Supply locally licensed actual Arial font files; no Arial substitution: '+str(p))
            name=FontProperties(fname=p).get_name()
            need(name.casefold().startswith('arial'),'Font is not Arial: '+name)
            font_manager.fontManager.addfont(str(p));names[key]={'name':name,'path':str(p.resolve()),'sha256':sha(p)}
        family=names['regular']['name'];glyph_font=args.logo_font or args.arial_bold
        need(glyph_font.is_file(),'Explicit logo outline font missing')
        names.update(mode='genuine_Arial_files',pdf_use14corefonts=False,label_fonts_embedded=True)
    names['nucleotide_logo_outline_font']={'name':FontProperties(fname=glyph_font).get_name(),
        'face_style':font_manager.get_font(str(glyph_font)).style_name,
        'path':str(glyph_font.resolve()),'sha256':sha(glyph_font),
        'role':'Nucleotide information-height vector outlines, not ordinary labels; this face is not claimed to be Arial unless it actually is.'}
    plt.rcParams.update({'font.family':family,'font.size':MIN_PT,'axes.labelsize':MIN_PT,
        'xtick.labelsize':MIN_PT,'ytick.labelsize':MIN_PT,'legend.fontsize':MIN_PT,
        'pdf.fonttype':42,'pdf.use14corefonts':bool(args.pdf_core14_labels),
        'ps.fonttype':42,'svg.fonttype':'none','path.simplify':False,'savefig.facecolor':'white',
        'axes.unicode_minus':False,'axes.formatter.use_mathtext':False,'text.usetex':False})
    return family,names,glyph_font


def core14_label(value):
    # Typography-only aliases; preserve original IDs/statistics in data and QA.
    aliases={'\u2212':'-','\u2013':'-','\u2014':'-','\u2265':'>=',
        '\u2264':'<=','\u00d7':' x ','\u00b1':'+/-','\u2032':"'",'\u2033':"''",
        '\u2018':"'",'\u2019':"'",'\u201c':'"','\u201d':'"','\u00a0':' ','\t':' '}
    displayed=''.join(aliases.get(c,c) for c in value)
    try:displayed.encode('cp1252',errors='strict')
    except UnicodeEncodeError as error:
        bad=sorted({f'U+{ord(c):04X}' for c in displayed if not can_encode_cp1252(c)})
        raise ValueError('Unsupported WinANSI Core14 label characters '+', '.join(bad)+
            '; provide an explicitly verified display alias, never silently replace with ?: '+repr(value)) from error
    need(not any(ord(c)<32 and c!='\n' for c in displayed),'Unsupported control character in label')
    return displayed


def can_encode_cp1252(c):
    try:c.encode('cp1252',errors='strict');return True
    except UnicodeEncodeError:return False


def page_one(m,prepared,bindings,motifs,totals,summaries):
    fig=plt.figure(figsize=(W/25.4,H/25.4));txt(fig,14,12,'Model contributions and motif positions',11,weight='bold')
    txt(fig,14,21,'Candidate pool >100; post-clustering support >=60; raw 50-bp counts')
    columns=[(24,50),(84,50),(147,50)]
    for (x,w),title in zip(columns,['TSS-centred','TES-centred','Motif positions']):txt(fig,x+w/2,32,title,9,ha='center')
    pmax=max(int(totals[sp,'positive'].max()) for sp,_,_ in m.SPECIES)
    nmax=max(int(totals[sp,'negative'].max()) for sp,_,_ in m.SPECIES)
    scale=max(pmax,nmax,1);limits=(-1.12*nmax if nmax else -.05*scale,1.12*pmax if pmax else .05*scale)
    audit={'curves':[],'bars':[],'position_y_limits':list(limits)}
    for i,(sp,short,name) in enumerate(m.SPECIES):
        top=57+58*i;txt(fig,14,top-13,chr(97+i),10,weight='bold');txt(fig,24,top-13,name,9.5,style='italic')
        for col,anchor in enumerate(['TSS','TES']):
            x,w=columns[col];d=bindings[sp]['selected'][anchor]
            txt(fig,x,top-9,f"N={d['n_selected_genes']:,}")
            txt(fig,x,top-4,f"n(x)={d['raw_display_n_min']:,}-{d['raw_display_n_max']:,}")
            ax=axis(fig,x,top,w,35);ax.set(xlim=(-1000,1000),ylim=bindings[sp]['y_limits'])
            ax.set_xticks([-1000,0,1000],['-1000',anchor,'1000']);ax.tick_params(labelleft=col==0,pad=1.5)
            ax.get_xticklabels()[0].set_ha('left');ax.get_xticklabels()[-1].set_ha('right')
            ax.yaxis.set_major_locator(MaxNLocator(nbins=3));ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:format(v,'.3g')))
            ax.spines[['top','right']].set_visible(False);ax.axvline(0,color='#999999',ls='--',lw=.5);ax.axhline(0,color='#999999',ls='--',lw=.5)
            for k,b in enumerate('ACGT'):
                for sign in ['negative','positive']:
                    values=prepared[sp][anchor]['raw_'+sign][k]
                    color=np.array(to_rgb(m.BASE[b]))*.58+.42 if sign=='negative' else m.BASE[b]
                    line,=ax.plot(np.arange(-1000,1001),values,color=color,lw=.35)
                    need(np.array_equal(line.get_ydata(),values),'Curve modified')
                    audit['curves'].append(dict(species=sp,anchor=anchor,base=b,sign=sign,sha256=arrsha(values)))
        x,w=columns[2];d=summaries[sp]
        if d['n_motifs']:txt(fig,x,top-9,f"TSS {d['TSS_instances']:,} / TES {d['TES_instances']:,}")
        else:txt(fig,x,top-9,'No accepted motifs')
        txt(fig,x,top-4,f"{d['n_motifs']} retained motifs")
        ax=axis(fig,x,top,w,35);ax.set(xlim=(-1000,2000),ylim=limits)
        ax.set_xticks([-1000,0,1000,2000],['-1000','TSS','TES','1000'])
        ax.get_xticklabels()[0].set_ha('left');ax.get_xticklabels()[-1].set_ha('right')
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4,integer=True));ax.spines[['top','right']].set_visible(False)
        for at in (0,1000):ax.axvline(at,color='#999999',ls='--',lw=.5)
        ax.axvline(500,color='#999999',ls=':',lw=.5);ax.axhline(0,color='#555555',lw=.5)
        if d['n_motifs']:
            for sign,factor in [('positive',1),('negative',-1)]:
                v=totals[sp,sign]*factor;bars=ax.bar(m.position.X,v,width=50,align='edge',color=m.SIGN[sign],lw=0)
                need(np.array_equal([b.get_height() for b in bars],v),'Bar value modified')
                audit['bars'].append(dict(species=sp,sign=sign,values=v.tolist(),width_bp=50))
        else:
            ax.text(.5,.6,'No accepted motifs',ha='center',transform=ax.transAxes,fontsize=MIN_PT)
            ax.text(.5,.4,'No position distribution shown',ha='center',transform=ax.transAxes,fontsize=MIN_PT)
    txt(fig,9,133,'Mean contribution (logit)',rotation=90,ha='center')
    txt(fig,136.0,133,'Seqlet-anchor instances',rotation=90,ha='center')
    txt(fig,78,219,'Nucleotide position (bp)',ha='center');txt(fig,172,219,'Concatenated position (bp)',ha='center')
    fig.legend(handles=[Patch(color=m.BASE[b],label=b) for b in 'ACGT'],loc='center',bbox_to_anchor=(.38,1-233/H),ncol=4,frameon=False)
    txt(fig,24,243,'Dark: positive contribution; pale: negative contribution')
    fig.legend(handles=[Patch(color=m.SIGN[s],label=s.capitalize()+' contribution') for s in m.SIGN],loc='center',bbox_to_anchor=(.75,1-235/H),frameon=False)
    for j,line in enumerate(['N: selected genes; n(x): valid genes at each position; no smoothing.',
        'TSS [-1000,500) and TES [-500,1000) are joined at the dotted line.',
        'The join is not the gene body. Raw bars count initial-seqlet gene-anchor instances.',
        'Negative bars mirror negative model contribution; sign is not DNA strand.']):txt(fig,14,256+6*j,line)
    return fig,audit


def normalize_text(fig,family,core14=False):
    # Apply a font floor to source drawing helpers only in this independent process.
    # The representative-page helper changes rcParams while drawing. Restore the
    # independent output policy before future tick artists and PDF serialization.
    plt.rcParams.update({'font.family':family,'font.size':MIN_PT,
        'axes.unicode_minus':False,'axes.formatter.use_mathtext':False,
        'text.usetex':False,'pdf.use14corefonts':core14})
    substitutions=[]
    def normalize(artist):
        artist.set_fontfamily(family);artist.set_fontsize(max(MIN_PT,artist.get_fontsize()))
        if hasattr(artist,'set_parse_math'):artist.set_parse_math(False)
        if core14:
            original=artist.get_text();displayed=core14_label(original)
            if displayed!=original:
                substitutions.append({'original':original,'displayed':displayed,'scope':'typography only; original data unchanged'})
                artist.set_text(displayed)
    for ax in fig.axes:
        for value_axis in (ax.xaxis,ax.yaxis):
            for formatter in (value_axis.get_major_formatter(),value_axis.get_minor_formatter()):
                if hasattr(formatter,'set_useMathText'):formatter.set_useMathText(False)
    for artist in fig.findobj(Text):normalize(artist)
    # Agg has no Arial TTF in Core14 mode. Use PDF AFM metrics for text boxes,
    # never claim the Agg fallback glyphs are the canonical Arial proof.
    original_dpi=fig.dpi
    if core14:fig.set_dpi(72)
    log=logging.getLogger('matplotlib.font_manager');previous_level=log.level
    try:
        if core14:log.setLevel(logging.ERROR)
        fig.canvas.draw()
    finally:log.setLevel(previous_level)
    renderer=RendererPdf(None,72,fig.get_figheight(),fig.get_figwidth()) if core14 else fig.canvas.get_renderer()
    records=[];boxes=[]
    for artist in fig.findobj(Text):
        normalize(artist)
        if not artist.get_visible() or not artist.get_text().strip():continue
        b=artist.get_window_extent(renderer)
        if b.width<=0 or b.height<=0:continue
        need(b.x0>=-.5 and b.y0>=-.5 and b.x1<=fig.bbox.width+.5 and b.y1<=fig.bbox.height+.5,'Label outside review page: '+artist.get_text())
        records.append(dict(text=artist.get_text(),font_size_pt=artist.get_fontsize(),font_family=artist.get_fontfamily(),bbox_px=list(b.extents)))
        boxes.append((artist,b))
    overlaps=[]
    # Report possible text collisions for human review; never silently declare them readable.
    for i,(a,x) in enumerate(boxes):
        for b,y in boxes[i+1:]:
            if x.overlaps(y) and min(x.x1,y.x1)-max(x.x0,y.x0)>1 and min(x.y1,y.y1)-max(x.y0,y.y0)>1:
                overlaps.append([a.get_text(),b.get_text()])
    if core14:fig.set_dpi(original_dpi)
    return {'text':records,'possible_text_collisions':overlaps,'minimum_font_pt':min((r['font_size_pt'] for r in records),default=MIN_PT),
        'box_metrics':'PDF Core14 AFM at 72 dpi' if core14 else 'Agg with supplied genuine font files',
        'Core14_label_substitutions':substitutions,'mathtext_disabled':True,
        'canonical_preview':'Render saved PDF; no Agg/SVG preview claimed as Arial' if core14 else 'Saved PDF plus font-bound previews'}


def audit_pdf_fonts(path,core14):
    reader=PdfReader(path);pages=[]
    allowed={'Arial','Arial-Bold','Arial-Oblique','Arial-BoldOblique'}
    for number,page in enumerate(reader.pages,1):
        found=[]
        for ref in page['/Resources'].get_object().get('/Font',{}).get_object().values():
            font=ref.get_object();name=str(font.get('/BaseFont','')).lstrip('/')
            family=name.split('+',1)[-1];embedded=[]
            for child in font.get('/DescendantFonts',[]) or [font]:
                child=child.get_object();desc=child.get('/FontDescriptor')
                desc=desc.get_object() if desc else {}
                embedded.append(any(k in desc for k in ('/FontFile','/FontFile2','/FontFile3')))
            need(family in allowed if core14 else family.casefold().startswith('arial'),'Unexpected ordinary PDF label font: '+name)
            need(not any(embedded) if core14 else all(embedded),'Unexpected PDF font embedding mode: '+name)
            found.append(dict(base_font=name,subtype=str(font.get('/Subtype','')),embedded=all(embedded)))
        sizes=[float(v[1]) for v,op in ContentStream(page.get_contents(),reader).operations if op==b'Tf']
        need(sizes and min(sizes)>=MIN_PT-1e-5,'PDF contains ordinary text below the 8.5 pt review floor')
        pages.append(dict(page=number,fonts=found,minimum_Tf_pt=min(sizes),
            page_mm=[float(page.mediabox.width)/72*25.4,float(page.mediabox.height)/72*25.4]))
    return dict(path=str(path.resolve()),sha256=sha(path),mode='Base14 unembedded' if core14 else 'genuine embedded fonts',pages=pages,
        visual_review_required=True,production_width_and_embedding_acceptance_verified=False)
