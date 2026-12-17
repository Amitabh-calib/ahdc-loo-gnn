#!/usr/bin/env python3
"""Build the final presentation ONLY from fresh completed study outputs."""
from __future__ import annotations
import argparse,csv,json,math,textwrap
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from calibration import LAYERS,PARAMS,read_table,native_t2d,csv_rows
from compute import dataset,summarize,write_summary,number,finite,stats,momentum,track_key,pair_diagnostic

NAVY='#193348';BLUE='#247c96';ORANGE='#d57736';GRAY='#607486';LIGHT='#e8eef2';RED='#a84242'
LABEL={layer:f'SL{layer//10}/L{layer%10}' for layer in LAYERS}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                    'axes.spines.right':False,'axes.labelcolor':NAVY,'text.color':NAVY,
                    'axes.titleweight':'bold','figure.facecolor':'white','savefig.facecolor':'white'})

def fmt(x,places=3):
    if x is None:return 'unavailable'
    if isinstance(x,int):return f'{x:,}'
    return f'{x:,.{places}f}'
def label_axis(ax,x=None,y=None):
    if x:ax.set_xlabel(x)
    if y:ax.set_ylabel(y)
    ax.grid(alpha=.16)
def text(ax,value,y=.96,size=13,width=100,color=NAVY):
    wrapped='\n'.join(textwrap.fill(line,width=width) if line else '' for line in value.split('\n'))
    ax.text(.02,y,wrapped,va='top',ha='left',fontsize=size,color=color,transform=ax.transAxes,linespacing=1.4)
def chart_note(fig,note):fig.text(.055,.070,textwrap.fill(note,width=170),fontsize=9,color=GRAY,va='bottom')
class Book:
    def __init__(self,path,source):self.pdf=PdfPages(path);self.page=0;self.source=source
    def new(self,title,subtitle='',rows=1,cols=1):
        self.page+=1
        fig,axes=plt.subplots(rows,cols,figsize=(14,8),squeeze=False)
        fig.subplots_adjust(left=.065,right=.975,top=.80,bottom=.235,hspace=.55,wspace=.34)
        fig.text(.055,.925,title,fontsize=23,fontweight='bold')
        fig.text(.055,.875,subtitle,fontsize=11,color=GRAY)
        fig.text(.055,.035,'Run022522  |  Fresh LOO T2D follow-up  |  '+self.source,fontsize=8,color=GRAY)
        fig.text(.97,.035,str(self.page),fontsize=9,color=GRAY,ha='right')
        return fig,axes
    def save(self,fig):self.pdf.savefig(fig);plt.close(fig)
    def close(self):self.pdf.close()

def hist(ax,a,b,labels=('Old normal','New normal'),xlabel='Signed residual (mm)'):
    a=np.asarray(finite(a));b=np.asarray(finite(b));allv=np.concatenate((a,b))
    if len(allv)==0:ax.text(.5,.5,'No finite paired data',ha='center',transform=ax.transAxes);return
    edges=np.histogram_bin_edges(allv,bins=60)
    if len(a):ax.hist(a,bins=edges,histtype='step',density=True,color=BLUE,lw=1.8,label=f'{labels[0]} (n={len(a):,})')
    if len(b):ax.hist(b,bins=edges,histtype='step',density=True,color=ORANGE,lw=1.8,label=f'{labels[1]} (n={len(b):,})')
    ax.axvline(0,color=GRAY,lw=.8,ls='--');ax.legend(fontsize=8)
    label_axis(ax,xlabel,'Probability density')

def save_csv(path,rows):
    if not rows:return
    with Path(path).open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

def matrix_page(book,b,s,metrics=('mean','sd')):
    names={'mean':'Signed mean','median':'Signed median','sd':'Sample SD','rms':'RMS about zero'}
    title='Omitted and retained hits: mean and SD' if metrics==('mean','sd') else 'Omitted and retained hits: median and RMS'
    fig,axs=book.new(title,
       f"Common cohort: {len(b['common_parents']):,} one-hit-per-layer parents with all eight successful omissions",2,2)
    fig.subplots_adjust(right=.90,wspace=.45)
    for row,metric in enumerate(metrics):
        matrices=[]
        for which in ('normal','loo'):
            matrices.append(np.array([[s['common_parent_residual_matrix'][f'{o}:{h}'][which][metric]
                if s['common_parent_residual_matrix'][f'{o}:{h}'][which][metric] is not None else np.nan
                for h in LAYERS] for o in LAYERS]))
        allvalues=np.concatenate([a[np.isfinite(a)] for a in matrices])
        bound=max(np.max(np.abs(allvalues)) if len(allvalues) else 0,1e-12)
        signed=metric in ('mean','median')
        for col,(which,matrix) in enumerate(zip(('Normal','LOO'),matrices)):
            ax=axs[row,col]
            image=ax.imshow(matrix,cmap='coolwarm' if signed else 'viridis',aspect='auto',
                vmin=-bound if signed else 0,vmax=bound)
            for i in range(8):
                for j in range(8):
                    if math.isfinite(matrix[i,j]):ax.text(j,i,f'{matrix[i,j]:.2f}',ha='center',va='center',fontsize=7,
                        color='black',bbox=dict(facecolor='white',alpha=.5,edgecolor='none',pad=.5))
            ax.set_xticks(range(8),[LABEL[x] for x in LAYERS],rotation=35,ha='right',fontsize=8)
            ax.set_yticks(range(8),[LABEL[x] for x in LAYERS],fontsize=8)
            ax.set_title(which+' | '+names[metric],fontsize=12)
            ax.set_xlabel('Measured layer');ax.set_ylabel('Omitted layer')
            fig.colorbar(image,ax=ax,label='mm',fraction=.025,pad=.02)
    counts=list(s['common_parent_matrix_counts'].values())
    chart_note(fig,f'Diagonal: omitted hit; other cells: retained hits. Old/LOO panels share each metric\'s color scale. Finite pair counts per cell: {min(counts)}–{max(counts)}; complete counts are in Summary.json.')
    book.save(fig)

def momentum_pairs(b):
    pairs=[]
    for row in b['loo_fits']:
        if int(row['status'])!=1:continue
        if track_key(row,True) not in b['completed_normal_tracks']:continue
        normal=b['tracks_by_id'].get(track_key(row,True))
        if normal is None:continue
        p0=momentum(normal);p1=momentum(row)
        if math.isfinite(p0) and p0>0 and math.isfinite(p1):
            pairs.append((normal,row,100*(p1/p0-1)))
    return pairs

def momentum_detail_pages(book,b):
    pairs=momentum_pairs(b)
    changes=np.array([p[2] for p in pairs]);summary=stats(changes)
    fig,axs=book.new('Is the momentum drop typical or confined to a tail?',
        'One comparison is one successful omission; a parent may contribute up to eight correlated comparisons',1,2)
    if len(changes):
        axs[0,0].hist(changes,bins=60,histtype='step',lw=1.8,color=BLUE)
        axs[0,0].axvline(summary['mean'],color=ORANGE,label=f"Mean {summary['mean']:.1f}%")
        axs[0,0].axvline(summary['median'],color=RED,ls='--',label=f"Median {summary['median']:.1f}%")
        axs[0,0].legend(fontsize=9)
        sorted_delta=np.sort(changes)
        axs[0,1].step(sorted_delta,np.arange(1,len(changes)+1)/len(changes),where='post',color=BLUE)
        axs[0,1].set_ylim(0,1)
        frac=np.count_nonzero(changes<=-50)/len(changes)
        axs[0,1].axvline(-50,ls='--',color=GRAY,label=f'At least halved: {frac:.1%}')
        axs[0,1].legend(fontsize=9)
    label_axis(axs[0,0],'100 × (pLOO / pNormal − 1) (%)','Comparison count')
    label_axis(axs[0,1],'100 × (pLOO / pNormal − 1) (%)','Fraction at or below the threshold')
    chart_note(fig,'The cumulative fraction is a count fraction, not pNormal/pLOO. −50% means the LOO momentum is half the normal momentum; no expected true momentum is imposed.')
    book.save(fig)

    fig,axs=book.new('Which momentum component changes?',
        'Both native outputs are saved after the final beamline update; their fitted positions can differ',1,3)
    for ax,component,title in zip(axs.flat,('pt','pz','z'),('Transverse momentum pT','Longitudinal momentum pz','Stored output z position')):
        data=[]
        for normal,loo,_ in pairs:
            if component=='pt':x=math.hypot(number(normal,'px_mev'),number(normal,'py_mev'));y=math.hypot(number(loo,'px_mev'),number(loo,'py_mev'))
            elif component=='pz':x=number(normal,'pz_mev');y=number(loo,'pz_mev')
            else:x=number(normal,'z_mm');y=number(loo,'z_mm')
            if math.isfinite(x) and math.isfinite(y):data.append((x,y))
        if data:
            x,y=np.array(data).T;ax.scatter(x,y,s=4,alpha=.3,color=BLUE,rasterized=True)
            lo=min(x.min(),y.min());hi=max(x.max(),y.max());ax.plot([lo,hi],[lo,hi],'--',color=GRAY)
        unit='mm' if component=='z' else 'MeV/c'
        label_axis(ax,'Normal ('+unit+')','LOO ('+unit+')');ax.set_title(title,fontsize=12)
    chart_note(fig,'No additional transport to an imposed common point is performed. Full stored positions and momentum components accompany the CSVs; a discrepancy alone does not identify its cause.')
    book.save(fig)

    seeds={}
    for row in b['seeds']:
        if row['kind']=='LOO' and row['phase']=='HELIX_KF_INIT':
            key=(int(row['event_ordinal']),int(row['parent_track_id']),int(row['fit_id']))
            if key in seeds:raise ValueError('Duplicate LOO seed identity')
            seeds[key]=row
    fig,axs=book.new('Separate the LOO seed from its final momentum',
        'A seed is the starting track estimate; it is not another independently reconstructed measurement',1,2)
    sx=[];fy=[]
    for _,row,_ in pairs:
        seed=seeds.get((int(row['event_ordinal']),int(row['parent_track_id']),int(row['fit_id'])))
        if seed is not None:
            a=number(seed,'p_mev');v=momentum(row)
            if math.isfinite(a) and math.isfinite(v):sx.append(a);fy.append(v)
    if sx:
        axs[0,0].scatter(sx,fy,s=5,alpha=.3,color=BLUE,rasterized=True)
        lo=min(min(sx),min(fy));hi=max(max(sx),max(fy));axs[0,0].plot([lo,hi],[lo,hi],'--',color=GRAY)
    label_axis(axs[0,0],'LOO seed momentum (MeV/c)','LOO final momentum (MeV/c)')
    diagnostic=pair_diagnostic(b)
    xs=np.arange(8)
    for field,offset,color,label in (('full_parent_clusters',-.18,BLUE,'Full parent'),('omitted_parent_clusters',.18,ORANGE,'After omission')):
        vals=[diagnostic['by_layer'][str(l)][field]['mean'] for l in LAYERS]
        axs[0,1].bar(xs+offset,[v if v is not None else np.nan for v in vals],.36,color=color,label=label)
    axs[0,1].set_xticks(xs,[LABEL[l] for l in LAYERS],rotation=45);axs[0,1].legend(fontsize=8)
    label_axis(axs[0,1],'Omitted layer','Mean accepted conventional cluster count')
    axs[0,1].set_title('Same native pair finder | strict eight-hit parents',fontsize=10)
    unmatched=sum(r['such_clusters_missing_after_omission'] for r in diagnostic['by_layer'].values())
    total=sum(r['full_clusters_not_touching_omitted_layer'] for r in diagnostic['by_layer'].values())
    chart_note(fig,f'Right: extra native clustering probes on copied hits, not GNN-versus-LOO seed counts. Unaffected full-parent clusters missing after omission: {unmatched}/{total}; failed probe cases: {diagnostic["all_failed_probe_cases"]}.')
    book.save(fig)

    # Selection is algorithmic and recorded: smallest absolute change and most negative change.
    if pairs:
        examples=[('Smallest absolute change',min(pairs,key=lambda p:abs(p[2]))),('Most negative change',min(pairs,key=lambda p:p[2]))]
        for title,(normal,row,delta) in examples:
            key=(int(row['event_ordinal']),int(row['parent_track_id']),int(row['fit_id']))
            event=b['events_by_id'][key[0]]
            seed=seeds.get(key)
            cy=[r for r in b['cycles'] if r['kind']=='LOO' and
                (int(r['event_ordinal']),int(r['parent_track_id']),int(r['fit_id']))==key]
            points=[r for r in b['seed_points'] if r['kind']=='LOO' and r.get('point_role')=='SELECTED' and
                (int(r['event_ordinal']),int(r['parent_track_id']),int(r['fit_id']))==key]
            fig,axs=book.new(title+f': normal-to-LOO change {delta:+.1f}%',
                f"Current ordinal {key[0]}, run {event['run']}, event {event['event']}, parent {key[1]}, omit {LABEL[int(row['omitted_layer_code'])]}",1,2)
            stages=[('Normal final',normal)]
            if seed:stages.append(('LOO seed',seed))
            for r in sorted(cy,key=lambda r:int(r['cycle'])):stages.append(('LOO cycle '+r['cycle'],r))
            stages.append(('LOO final',row))
            for component,label,color in (('p','p',BLUE),('pt','pT',ORANGE),('pz','pz',RED)):
                values=[]
                for _,r in stages:
                    values.append(momentum(r) if component=='p' else math.hypot(number(r,'px_mev'),number(r,'py_mev')) if component=='pt' else number(r,'pz_mev'))
                axs[0,0].plot(range(len(stages)),values,'o-',ms=4,color=color,label=label)
            axs[0,0].set_xticks(range(len(stages)),[x[0] for x in stages],rotation=25,ha='right');axs[0,0].legend()
            label_axis(axs[0,0],'Stored stage (not a continuous trajectory)','Momentum component (MeV/c)')
            if points:
                x=[number(r,'x_mm') for r in points];y=[number(r,'y_mm') for r in points]
                axs[0,1].scatter(x,y,s=28,color=BLUE)
                for r,a,v in zip(points,x,y):axs[0,1].annotate('C'+r['cluster_index'],(a,v),xytext=(3,3),textcoords='offset points',fontsize=8)
                axs[0,1].set_aspect('equal',adjustable='datalim')
            else:axs[0,1].text(.5,.5,'No selected-point trace available',ha='center',transform=axs[0,1].transAxes)
            label_axis(axs[0,1],'Native selected seed point x (mm)','Native selected seed point y (mm)')
            chart_note(fig,'The native selector supplies these exact seed points. The lines at left connect saved stages, not transport steps. Full x/y/z, momentum, covariance and selected/candidate point tables are exported.')
            book.save(fig)

    cycle_groups={}
    for r in b['cycles']:
        key=(r['kind'],int(r['event_ordinal']),int(r['parent_track_id']),int(r['fit_id']))
        cycle_groups.setdefault(key,{})[int(r['cycle'])]=r
    fig,axs=book.new('Do the last two recorded cycles agree?',
        'Native cycles39and40 are observed without adding iterations or changing the convergence rule',1,2)
    for kind,color in (('NORMAL',BLUE),('LOO',ORANGE)):
        dp=[];dr=[]
        for key,rows in cycle_groups.items():
            if key[0]!=kind or 39 not in rows or 40 not in rows:continue
            a=rows[39];v=rows[40];p0=momentum(a);p1=momentum(v)
            if math.isfinite(p0) and p0>0 and math.isfinite(p1):dp.append(100*(p1/p0-1))
            d=[number(v,f)-number(a,f) for f in ('x_mm','y_mm','z_mm')]
            if all(map(math.isfinite,d)):dr.append(math.hypot(*d))
        for ax,data in ((axs[0,0],dp),(axs[0,1],dr)):
            if data:ax.hist(data,bins=50,histtype='step',lw=1.5,color=color,label=f'{kind}: n={len(data):,}')
    label_axis(axs[0,0],'100 × (p40 / p39 − 1) (%)','Recorded-fit count')
    label_axis(axs[0,1],'Distance between cycle39and40 states (mm)','Recorded-fit count')
    for ax in axs.flat:
        if ax.get_legend_handles_labels()[0]:ax.legend(fontsize=9)
    chart_note(fig,'Small final-cycle changes support numerical stability at these stored states; they do not prove a unique solution or physical correctness. Earlier failed fits may have no late-cycle trace.')
    book.save(fig)

def make(args):
    args.output.mkdir(parents=True,exist_ok=True)
    c=json.loads(args.configuration.read_text());b=dataset(args.baseline)
    n=dataset(args.candidate) if args.candidate else None
    s=summarize(b,n);write_summary(s,args.output/'Summary.json')
    save_csv(args.output/'Matched_Normal_Hits.csv',s.get('_paired_hits',[]))
    save_csv(args.output/'Matched_Normal_Tracks.csv',s.get('_paired_tracks',[]))
    fit=json.loads((args.fit/'Native_Fit_Status.json').read_text())
    validation=json.loads((args.fit/'Curve_Validation.json').read_text())
    median=csv_rows(args.fit/'Median_Points.csv')
    old={key[1]:values for key,values in read_table(Path(c['run_root'])/c['baseline_table']['path'])}
    fits={int(row['layer']):row for row in fit['layers']}
    output=args.output/'AHDC_LOO_T2D_Final_Presentation.pdf'
    book=Book(output,'Data: reopened native outputs; no historical result substitution')
    fig,axs=book.new('Did the new T2D improve normal reconstruction?',
        'Compare ordinary reconstruction with the baseline and candidate calibrations')
    ax=axs[0,0];ax.axis('off')
    headline='Fresh old/new reconstruction completed.' if n else 'The candidate did not pass its acceptance checks.'
    body=f'{headline}\n\n'
    body+=f"Input: {len(b['events']):,} records from the preserved skim selected from the original first200K.\n"
    body+='The baseline and candidate use the same events, native reconstruction, T0, raw-hit cuts and10ns t2-width.\n'
    body+='Only the fitted T2D coefficients change in the private candidate calibration.\n\n'
    body+='Fit a continuous relation to the LOO distances, apply it and compare ordinary fits.\n'
    body+='LOO remains a diagnostic of a normal-selected track. It is not independent ground truth.'
    if not n:body+='\n\nNo candidate reconstruction was performed. The following pages show why the proposed calibration was rejected.'
    text(ax,body,size=15,width=105)
    book.save(fig)

    fig,axs=book.new('The controls and the choices',
       'Calibration objectives and fit settings',1,2)
    for ax in axs.flat:ax.axis('off')
    text(axs[0,0],
      'Study objectives\n\nFit the fluctuating inferred-distance points.\nKeep the relation continuous and avoid unwanted reversals.\nApply it to normal tracking and compare against the old normal result.\nKeep momentum, residual spread and worsening layers visible.\nInvestigate the earliest-time behaviour without assuming its cause.',size=13,width=49)
    text(axs[0,1],
      'Implementation used here\n\nNative three-linears/two-logistics T2D form.\n10ns-bin median per physical layer; equal bin weights in native GROOT.\n16–84% bands describe hit spread; they are not fitting errors.\nFresh F1D for each layer; t2-width fixed at10ns.\nNative VALID plus finite/width/shape checks are required.\nNo forced zero endpoint; no trajectory bug correction.',size=13,width=49)
    chart_note(fig,'Live off/on LOO control and plain/observed control precede the study. Native outputs are reopened and compared. Detailed receipts are exported.')
    book.save(fig)

    fig,axs=book.new('Existing calibration, inferred points and fitted candidate',
       'Every layer: all finite successful omitted-hit predictions; orange bands are16–84% hit spread',2,4)
    for layer,ax in zip(LAYERS,axs.flat):
        rows=[r for r in median if int(r['layer'])==layer]
        t=np.array([float(r['time_ns']) for r in rows]);d=np.array([float(r['median_mm']) for r in rows])
        if len(t):
            ax.fill_between(t,[float(r['q16_mm']) for r in rows],[float(r['q84_mm']) for r in rows],color=ORANGE,alpha=.18)
            ax.scatter(t,d,s=11,color=ORANGE,label='LOO median')
        grid=np.linspace(0,340,1500);ax.plot(grid,[native_t2d(x,old[layer]) for x in grid],color=BLUE,lw=1.5,label='Existing T2D')
        r=fits.get(layer,{});params=r.get('parameters',{})
        if all(name in params and params[name].get('value') is not None for name in PARAMS):
            p=[params[name]['value'] for name in PARAMS]
            if p[7]!=0:
                y=[native_t2d(x,p) for x in grid]
                if all(map(math.isfinite,y)):ax.plot(grid,y,color=RED,lw=1.3,label='Fitted candidate')
        valid=validation.get('layers',{}).get(str(layer),{}).get('accepted',False)
        ax.set_title(f'{LABEL[layer]} | '+('accepted' if valid else 'not accepted'),fontsize=11)
        ax.set_xlim(0,340);label_axis(ax,'Drift time(ns)','Distance(mm)')
    axs[0,0].legend(fontsize=7)
    chart_note(fig,'A smooth drawn line is not evidence of a valid calibration. Native minimizer status and the derivative-validation receipt determine acceptance.')
    book.save(fig)

    fig,axs=book.new('Look closely at the first30ns',
       'The fit leaves the distance at zero drift time unconstrained',2,4)
    for layer,ax in zip(LAYERS,axs.flat):
        rows=[r for r in median if int(r['layer'])==layer and float(r['time_ns'])<30]
        if rows:
            ax.errorbar([float(r['time_ns']) for r in rows],[float(r['median_mm']) for r in rows],
                yerr=[[float(r['median_mm'])-float(r['q16_mm']) for r in rows],
                      [float(r['q84_mm'])-float(r['median_mm']) for r in rows]],fmt='o',ms=4,color=ORANGE,linewidth=1,label='Median & hit spread')
            for row in rows:ax.annotate('n='+row['count'],(float(row['time_ns']),float(row['median_mm'])),xytext=(3,5),textcoords='offset points',fontsize=7)
        grid=np.linspace(0,30,600);ax.plot(grid,[native_t2d(t,old[layer]) for t in grid],color=BLUE,label='Existing T2D')
        p=fits.get(layer,{}).get('parameters',{})
        if all(name in p and p[name].get('value') is not None for name in PARAMS):
            v=[p[name]['value'] for name in PARAMS]
            if v[7]!=0:ax.plot(grid,[native_t2d(t,v) for t in grid],color=RED,label='Fitted candidate')
        ax.axhline(0,color=GRAY,lw=.7);ax.set_xlim(0,30);ax.set_title(LABEL[layer]);label_axis(ax,'Drift time(ns)','Distance(mm)')
    chart_note(fig,'The first hypothesis is loss of a strong near-wire constraint. The second is limited sampling near zero distance. These plots do not prove either explanation.')
    book.save(fig)

    fig,axs=book.new('Was the proposed relation usable?',
        'Minimizer validity and usable shape are separate checks')
    ax=axs[0,0];ax.axis('off');rows=[]
    for layer in LAYERS:
        f=fits[layer];q=validation.get('layers',{}).get(str(layer),{})
        rows.append([LABEL[layer],str(f.get('point_count',0)),str(f.get('native_isFitValid',f.get('native_fit_valid',False))),
                     'PASS' if q.get('accepted') else 'FAIL',fmt(q.get('min_derivative_mm_per_ns'),6),fmt(q.get('d0_mm'))])
    table=ax.table(cellText=rows,colLabels=['Layer','Populated bins','Native VALID','Curve checks','Minimum sampled slope\n(mm/ns)','D(0) (mm)'],colWidths=[.10,.13,.13,.13,.31,.20],cellLoc='center',loc='upper center')
    table.auto_set_font_size(False);table.set_fontsize(10);table.scale(1,2.2)
    chart_note(fig,'Continuity follows from the native function with finite positive widths. Monotonicity is sampled on0.01ns and transition-scaled grids; this is not a formal continuum proof.')
    book.save(fig)

    fig,axs=book.new('LOO failures remain part of the result',
       'Unavailable attempts are reported explicitly; they are never replaced by zero residuals')
    ax=axs[0,0];bottom=np.zeros(8)
    colors={1:BLUE,-1:'#b7c6ce',-2:'#849eac',-3:ORANGE,-4:RED,-5:'#765a8a',0:'#d3d3d3'}
    names={1:'Success',-1:'No omitted hit',-2:'Too few hits',-3:'Seed failed',-4:'Fit failed',-5:'Prediction failed',0:'Not run'}
    for status in (1,-1,-2,-3,-4,-5,0):
        vals=[s['loo_status_by_layer'][str(layer)].get(str(status),0) for layer in LAYERS]
        if any(vals):ax.bar(range(8),vals,bottom=bottom,label=names[status],color=colors[status]);bottom+=vals
    ax.set_xticks(range(8),[LABEL[x] for x in LAYERS]);label_axis(ax,'Omitted physical layer','Attempt count');ax.legend(ncol=4,fontsize=9)
    chart_note(fig,f"All parents: {s['baseline']['ordinary_tracks']:,}; LOO attempts: {s['baseline']['loo_attempts']:,}. Exactly-one-hit-per-layer parents: {len(b['strict_parents']):,}. These populations are distinct.")
    book.save(fig)

    matrix_page(book,b,s,('mean','sd'))
    matrix_page(book,b,s,('median','rms'))

    example=sorted(b['common_parents'])[:1]
    fig,axs=book.new('One identified parent: all8omission comparisons',
        'The first eligible common-success parent in the current input is used; no historical event-position map is reused',2,4)
    if example:
        parent=example[0];normal={int(r['layer_code']):number(r,'residual_mm') for r in b['hits_by_track'][parent]}
        for omit,ax in zip(LAYERS,axs.flat):
            loo={}
            for r in b['observed_retained']:
                if track_key(r,True)==parent and int(r['omitted_layer_code'])==omit:loo[int(r['layer_code'])]=number(r,'loo_residual_mm')
            for r in b['loo_hits']:
                if track_key(r,True)==parent and int(r['layer_code'])==omit:loo[omit]=number(r,'residual_loo_mm')
            ax.plot(range(8),[normal.get(l,float('nan')) for l in LAYERS],'o-',ms=3,color=BLUE,label='Normal')
            ax.plot(range(8),[loo.get(l,float('nan')) for l in LAYERS],'s-',ms=3,color=ORANGE,label='LOO')
            ax.axvspan(LAYERS.index(omit)-.35,LAYERS.index(omit)+.35,color=GRAY,alpha=.13)
            ax.axhline(0,color=GRAY,ls='--',lw=.7);ax.set_xticks(range(8),[LABEL[x] for x in LAYERS],rotation=70,fontsize=7)
            ax.set_title('Omit '+LABEL[omit]);ax.set_ylabel('Signed residual(mm)')
        axs[0,0].legend(fontsize=8)
        event=b['events_by_id'][parent[0]]
        chart_note(fig,f"Current skim ordinal{parent[0]}, run{event['run']}, event{event['event']}, parent{parent[1]}; source hash{event['source_sha256'][:20]}… . Shading marks the omitted layer.")
    else:
        for ax in axs.flat:ax.axis('off')
        text(axs[0,0],'No parent has all8successful omissions in this sample. Failure counts remain available.',width=45)
    book.save(fig)

    fig,axs=book.new('Momentum is a sanity check',
        'Large changes may reflect weak constraints or different seeding; the plot does not assign a cause',1,2)
    x=[];y=[]
    for parent,row,_ in momentum_pairs(b):
        x.append(momentum(parent));y.append(momentum(row))
    if x:
        axs[0,0].scatter(x,y,s=5,alpha=.3,color=BLUE,rasterized=True)
        hi=max(max(x),max(y));axs[0,0].plot([0,hi],[0,hi],ls='--',color=GRAY,label='Equal momentum')
        axs[0,0].legend();label_axis(axs[0,0],'Normal momentum(MeV/c)','LOO momentum(MeV/c)')
    vals=[s['loo_momentum_change_percent_by_layer'][str(l)]['median'] for l in LAYERS]
    axs[0,1].bar(range(8),[v if v is not None else np.nan for v in vals],color=ORANGE)
    axs[0,1].axhline(0,color=GRAY,lw=.8);axs[0,1].set_xticks(range(8),[LABEL[l] for l in LAYERS],rotation=45)
    label_axis(axs[0,1],'Omitted layer','Median100×(pLOO/pNormal−1)(%)')
    chart_note(fig,'Each successful omission is one comparison, so the same parent may appear up to8times. Seed states, seed points and cycle traces are exported for the direction/convergence checks.')
    book.save(fig)

    momentum_detail_pages(book,b)

    fig,axs=book.new('The early-time hypotheses are still hypotheses',
        'All-parent, all-layer successful omitted-hit predictions; each upper limit is a cumulative time window',1,2)
    rows=[r for r in b['loo_hits'] if int(r['status'])==1 and 0<=number(r,'time_ns')<30 and track_key(r,True) in b['completed_normal_tracks']]
    a=[number(r,'doca_mm')-number(r,'normal_residual_mm') for r in rows];v=[number(r,'predicted_doca_mm') for r in rows]
    good=[(p,q) for p,q in zip(a,v) if math.isfinite(p) and math.isfinite(q)]
    if good:
        axs[0,0].scatter([x[0] for x in good],[x[1] for x in good],s=12,alpha=.55,color=BLUE)
        lo=min(min(x) for x in good);hi=max(max(x) for x in good);axs[0,0].plot([lo,hi],[lo,hi],'--',color=GRAY)
    label_axis(axs[0,0],'Normal predicted distance(mm)','Omitted-fit predicted distance(mm)')
    axs[0,1].axis('off')
    body='Near-wire constraint: does omitting a small-time hit let the refit move farther from that wire?\n\nZero-distance sampling: how much information is actually present near the endpoint?\n\n'
    for limit in ('10','20','30'):
        row=s['early_time_all_parent_all_layer'][limit]
        body+=f"t<{limit}ns: {row['predictions']:,} predictions; {row['negative_calibrated_distances']:,} negative calibrated distances.\n"
    text(axs[0,1],body,width=48,size=13)
    chart_note(fig,'Signed residual = calibrated DOCA − predicted geometric distance. The definition of a residual, a distance and a fitted calibration are kept separate.')
    book.save(fig)

    if n:
        pairs=s['_paired_hits'];trackpairs=s['_paired_tracks']
        fig,axs=book.new('Normal reconstruction: availability and matched residuals',
           'Native bank rows and observed final-pass AHDC completion are counted separately',1,2)
        labels=['Track rows','Completed fits','Hit associations','Eligible residuals']
        oldvals=[s['baseline']['ordinary_tracks'],s['baseline']['completed_normal_tracks'],s['baseline']['associated_hits'],s['baseline']['finite_residuals']['n']]
        newvals=[s['candidate']['ordinary_tracks'],s['candidate']['completed_normal_tracks'],s['candidate']['associated_hits'],s['candidate']['finite_residuals']['n']]
        x=np.arange(4);axs[0,0].bar(x-.18,oldvals,.36,color=BLUE,label='Old normal');axs[0,0].bar(x+.18,newvals,.36,color=ORANGE,label='New normal')
        axs[0,0].set_xticks(x,labels,rotation=30,ha='right');axs[0,0].legend();axs[0,0].set_ylabel('Count')
        for i,(a,v) in enumerate(zip(oldvals,newvals)):
            axs[0,0].text(i,max(a,v),f'{a:,}→{v:,}',fontsize=8,ha='center',va='bottom')
        hist(axs[0,1],[r['old_residual_mm'] for r in pairs],[r['new_residual_mm'] for r in pairs])
        chart_note(fig,f"Matched finite raw-hit pairs: {len(pairs):,}. Newly associated raw-hit identities: {s['paired']['newly_available_associated_raw_hits']:,}; lost: {s['paired']['lost_associated_raw_hits']:,}. Ambiguous associations are counted separately.")
        book.save(fig)

        fig,axs=book.new('Matched normal residuals by layer',
            'Mean measures the center; sample SD measures spread; RMS includes both',1,3)
        x=np.arange(8)
        for ax,metric,title in zip(axs.flat,('mean','sd','rms'),('Signed mean','Sample SD','RMS')):
            a=[s['paired']['old_by_layer'][str(l)][metric] for l in LAYERS]
            v=[s['paired']['new_by_layer'][str(l)][metric] for l in LAYERS]
            ax.plot(x,[n if n is not None else np.nan for n in a],'o-',color=BLUE,label='Old normal')
            ax.plot(x,[n if n is not None else np.nan for n in v],'s-',color=ORANGE,label='New normal')
            ax.axhline(0,color=GRAY,lw=.6);ax.set_xticks(x,[LABEL[l] for l in LAYERS],rotation=60,fontsize=8);ax.set_title(title)
            ax.set_ylabel('mm');ax.grid(alpha=.15)
        axs[0,0].legend(fontsize=9)
        chart_note(fig,'Both curves use exactly the same matched finite measurements in each layer. SD is not a standard error; no p-value or independent-sample significance is claimed.')
        book.save(fig)

        fig,axs=book.new('Normal residual distributions: every physical layer',
            'Both signs and all finite paired values are retained; each panel uses its full observed range',2,4)
        for layer,ax in zip(LAYERS,axs.flat):
            rows=[r for r in pairs if int(r['layer_code'])==layer]
            hist(ax,[r['old_residual_mm'] for r in rows],[r['new_residual_mm'] for r in rows]);ax.set_title(LABEL[layer])
        book.save(fig)

        fig,axs=book.new('Matched normal tracks and native fit quality',
            'Track matching requires the same event and exact retained-hit membership; matching does not assume stable track IDs',1,2)
        if trackpairs:
            oldp=[r['old_p_mev'] for r in trackpairs];newp=[r['new_p_mev'] for r in trackpairs]
            axs[0,0].scatter(oldp,newp,s=9,alpha=.4,color=BLUE,rasterized=True)
            hi=max(max(oldp),max(newp));axs[0,0].plot([0,hi],[0,hi],'--',color=GRAY)
        label_axis(axs[0,0],'Old normal momentum(MeV/c)','New normal momentum(MeV/c)')
        hist(axs[0,1],[number(r,'chi2') for r in b['analysis_tracks']],[number(r,'chi2') for r in n['analysis_tracks']],xlabel='Native stored reduced residual objective')
        chart_note(fig,f"Exact-membership momentum pairs: {len(trackpairs):,}. Quality histograms use observed completed AHDC fits. Native normalization is nAHDC−3; a smaller value alone does not establish a physically better track.")
        book.save(fig)

        fig,axs=book.new('Final comparison: report gains and losses together',
            'This is a same-sample calibration test; it is not independent validation on unseen events')
        ax=axs[0,0];ax.axis('off')
        oldr=s['paired']['old'];newr=s['paired']['new'];oldtracks=s['baseline']['ordinary_tracks'];newtracks=s['candidate']['ordinary_tracks']
        lines=[f'Ordinary track rows: {oldtracks:,} → {newtracks:,} (change{newtracks-oldtracks:+,}).',
               f"Matched residual mean: {fmt(oldr['mean'])} → {fmt(newr['mean'])}mm.",
               f"Matched residual SD: {fmt(oldr['sd'])} → {fmt(newr['sd'])}mm.",
               f"Matched residual RMS: {fmt(oldr['rms'])} → {fmt(newr['rms'])}mm."]
        if all(x is not None for x in (oldr['mean'],newr['mean'],oldr['sd'],newr['sd'])):
            lines+=['','Center moves '+('closer to' if abs(newr['mean'])<abs(oldr['mean']) else 'no closer to')+' zero.',
                    'Spread becomes '+('smaller.' if newr['sd']<oldr['sd'] else 'no smaller.'),
                    'Check the layer plots for exceptions before adopting the calibration.']
        lines+=['','The LOO fit and the ordinary fit use different preparation and constraints. Compare the two calibrations using ordinary reconstruction in both cases.',
                'A successful minimizer, more track rows, or a narrower distribution alone does not certify physical accuracy.']
        text(ax,'\n'.join(lines),size=15,width=103);book.save(fig)
    else:
        fig,axs=book.new('Candidate rejected: what the data establish',
            'The pack stops before installing an unacceptable relation')
        ax=axs[0,0];ax.axis('off')
        reasons=validation.get('reasons',[])
        text(ax,'The native fit or shape checks failed.\n\n'+'\n'.join(reasons)+'\n\nThe baseline and diagnostic exports remain usable. No new calibration performance claim can be made because no candidate ordinary reconstruction was run.',size=14,width=100)
        book.save(fig)

    fig,axs=book.new('Definitions and limits to keep with these results',
        'Based on fresh CSV exports and the pinned reconstruction source',1,2)
    for ax in axs.flat:ax.axis('off')
    text(axs[0,0],
        'Eight groups are physical SL/L layers, not eight superlayers.\n\nOrdinary rows are counted from AHDC::kftrack. Comparison eligibility also requires observed pass2 AHDC prediction completion, finite states and positive momentum magnitude. That observation is not a native VALID flag.\n\nA true zero residual is valid. NaN/unavailable output is never converted into zero.\n\nAll-parent calibration and the strict/common-success diagnostics have different populations.',size=12,width=49)
    text(axs[0,1],
        'Native source behavior is preserved. Existing LOO degree normalization and strict propagation remain part of the established branch; ordinary legacy behavior remains unchanged.\n\nThis study retains the original code and pedestal and T0 tables. It tests one update without a forced endpoint.\n\nCumulative fraction, if used later, means the fraction of comparisons below a horizontal-axis threshold—not a momentum ratio.',size=13,width=49)
    chart_note(fig,'Source identities, actual class origins, all native fit statuses, seeds and cycle traces, input records, effective calibration tables and comparison receipts accompany this presentation.')
    book.save(fig);book.close()
    (args.output/'Report_Receipt.json').write_text(json.dumps(dict(status='PRESENTATION_CREATED_FROM_FRESH_OUTPUTS',pages=book.page,
        baseline=str(args.baseline),candidate=str(args.candidate) if args.candidate else None,
        no_reference_numeric_results_substituted=True,output=str(output)),indent=2)+'\n')
    print(output)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--baseline',type=Path,required=True)
    parser.add_argument('--candidate',type=Path);parser.add_argument('--fit',type=Path,required=True)
    parser.add_argument('--work',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--configuration',type=Path,required=True)
    make(parser.parse_args())
