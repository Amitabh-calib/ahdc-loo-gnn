import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from study import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
root=Path(sys.argv[1]);idx=get(root/'Index.json');src=Path(idx['inputs']);cases=idx['cases']
navy='#16354b';teal='#008176';red='#b73d26';grey='#587083'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8babb9','text.color':navy,'axes.titlecolor':navy,'axes.labelcolor':navy,'pdf.fonttype':42})
def label(l):return f'{l//10}/{l%10}'
def page(title,sub):
    g=plt.figure(figsize=(15,8.5))
    g.text(.055,.934,'RUN 022522     /     AHDC     /     LEAVE-ONE-LAYER-OUT',color=teal,weight='bold')
    g.text(.055,.861,title,size=23,weight='bold')
    g.text(.055,.81,sub,size=12,color=grey)
    return g
def finish(note):
    fig.text(.055,.075,note,size=11)
    fig.text(.055,.032,'Corrected sample     •     4,830 records     •     corrected LOO predictions     •     t2 width held at 10 ns',color=grey)
    fig.text(.93,.032,str(pdf.get_pagecount()+1))
    pdf.savefig(fig);plt.close(fig)
def val(x):return '—' if x is None else f'{x:.4g}'
def line(y,items,pos,head=False):
    for at,t in zip(pos,items):
        fig.text(at,y,str(t),size=11,weight='bold' if head else 'normal',color=teal if head else navy)
def panels():
    return [fig.add_axes([.062+i%4*.236,.494-i//4*.318,.193,.232]) for i in range(8)]
base={k[1]:p[:10] for k,p in read_table(next(src.glob('08*/effective_tables/06*wire.tsv')))}
B={l:inspect(p) for l,p in base.items()}
put(root/'Baseline_Shape.json',B)
A={k:get(Path(v['folder'])/'Audit.json') for k,v in cases.items()}
with PdfPages(root/'FitStudy.pdf') as pdf:
    old=get(Path(__file__).with_name('original_fit_counts.json'))
    fig=page('Does the same fit still qualify for a recook?', 'Number of layers that pass all checks. A recook requires eight out of eight. The corrections affect reconstruction only.')
    ax=fig.add_axes([.09,.205,.835,.51])
    x=np.arange(len(cases))
    for y,offset,color,name in [([old[k] for k in cases],-.19,grey,'Original'),([sum(r['eligible'] for r in A[k].values()) for k in cases],.19,teal,'Corrected')]:
        ax.bar_label(ax.bar(x+offset,y,.38,color=color,label=name),padding=3)
    ax.set_xticks(x,list(cases));ax.set(ylim=(0,10),ylabel='Eligible layers');ax.legend(ncol=2)
    finish('The two bin widths describe the median time bins. All cases keep the second transition width at 10 ns.')
    fig=page('Which fits can be tested in ordinary tracking?', 'Each row uses one recipe for all eight layers. A layer must pass every check. Different failures can overlap.')
    pos=[.057,.225,.34,.46,.61,.765]
    line(.72,['Case','Points','Native valid','Bad errors','Decreasing','Eligible layers'],pos,True)
    for i,(k,v) in enumerate(cases.items()):
        r=list(A[k].values())
        line(.662-i*.053,[k,sum(x['points'] for x in r),sum(x['native'] is True for x in r),sum(bool(x['bad_errors']) for x in r),sum(bool(x['shape'].get('declines')) for x in r),str(sum(x['eligible'] for x in r))+' / 8'],pos)
    fig.text(.057,.205,'F9 repeats the free fit. F5 holds the first line and first transition at baseline. F4 also holds the second transition center.',size=12)
    fig.text(.057,.157,'F2 fits only the middle and final intercepts. The suffix gives the median bin width. Every populated bin has equal weight.',size=12)
    finish('These are diagnostic choices. The collaboration table and reconstruction formula do not specify a unique fitting prescription.')
    fig=page('How well do the data cover the first transition?', 'The baseline starts with a 0.5 ns first width. Each nonempty bin contributes one median at the bin center.')
    pos=[.06,.19,.34,.48,.64,.80]
    line(.71,['SL/L','Hits <5 ns','Hits <10 ns','Old D(0), mm','Old min slope¹','Old decrease?'],pos,True)
    points={b:csv_rows(src/f'Medians_{b}.csv') for b in (5,10)}
    for i,l in enumerate(LAYERS):
        counts=[sum(int(r['count']) for r in points[b] if int(r['layer'])==l and float(r['time_ns'])<b) for b in (5,10)]
        line(.65-i*.055,[label(l),*counts,val(B[l]['d0']),val(B[l]['min_slope']),'Yes' if B[l]['declines'] else 'No'],pos)
    fig.text(.06,.178,f"Corrected predictions used    {get(src/'Bins_10.json')['predictions']:,}    /    Original    13,613",size=13)
    finish('¹ Minimum derivative in mm/ns. The baseline is shown for context. Candidate slope checks use the full 0–340 ns range.')
    for k,v in cases.items():
        fig=page(k+'   /   Layer decisions','The native flag, numerical uncertainties and sampled slopes are evaluated separately. D is in mm and slope in mm/ns.')
        pos=[.055,.136,.23,.515,.62,.737,.873]
        line(.722,['SL/L','Native','Nonfinite or negative errors','D(0)','D(340)','Min slope','Eligible'],pos,True)
        for i,l in enumerate(LAYERS):
            r=A[k][str(l)];q=r['shape'];s=', '.join(r['bad_errors']) or '—'
            line(.66-i*.057,[label(l),{True:'Valid',False:'Invalid',None:'Missing'}[r['native']],s if len(s)<36 else str(len(r['bad_errors']))+' parameters',val(q.get('d0')),val(q.get('d340')),val(q.get('min_slope')),'Yes' if r['eligible'] else 'No'],pos)
        fig.text(.057,.16,'Eligible for a private test' if v['eligible'] else 'Rejected for reconstruction',color=teal if v['eligible'] else red,size=15,weight='bold')
        finish('Audit.json lists failing parameters, helper exceptions and decreasing intervals. Sampling cannot prove monotonicity between grid points.')
        fig=page(k+'    /    First transition', 'Each cell shows baseline → returned value. A fixed parameter keeps its baseline value. Missing values are marked with a dash.')
        pos=[.055,.16,.375,.595,.795]
        line(.722,['SL/L','First intercept (mm)','First slope (mm/ns)','Center (ns)','Width (ns)'],pos,True)
        for i,l in enumerate(LAYERS):
            p=A[k][str(l)]['parameters']
            line(.66-i*.057,[label(l)]+[val(base[l][j])+' → '+val(p[j]) for j in (0,1,6,7)],pos)
        finish('An unchanged value alone does not establish that a free parameter was constrained by data. See Native.json for uncertainties.')
        for hi in (20,340):
            fig=page(f'{k}    /    Drift time from 0 to {hi} ns','Gray dashed = baseline     •     Teal = returned fit     •     Red = negative slope     •     Black dots = omitted-hit medians')
            for ax,l in zip(panels(),LAYERS):
                t=np.linspace(0,hi,4001);ax.plot(t,curve(t,base[l])[0],'--',c=grey)
                p=A[k][str(l)]['parameters']
                if all(x is not None for x in p) and p[7] and p[9]:
                    y,d=curve(t,p);ax.plot(t,y,c=teal);ax.plot(t,np.where(d<0,y,np.nan),c=red,lw=2)
                    if np.any(np.abs(y)>10):ax.set_yscale('symlog',linthresh=4)
                pts=[(float(r['time_ns']),float(r['median_mm'])) for r in points[v['width']] if int(r['layer'])==l and float(r['time_ns'])<=hi]
                if pts:ax.scatter(*zip(*pts),s=8,c='black',zorder=4)
                ax.set(xlim=(0,hi),ylabel='D (mm)',title='SL/L '+label(l)+('   •   symlog' if ax.get_yscale()=='symlog' else ''));ax.grid(alpha=.17)
                if l>=32:ax.set_xlabel('Time (ns)')
            finish('All returned functions are shown where defined, including rejected fits. Curves beyond the outermost median points are extrapolations.')
        if 'comparison' in v:
            summary=get(Path(v['comparison'])/'Comparison.json');a=summary['baseline'];c=summary['candidate'];m=summary['paired']
            fig=page(k+'   /   Ordinary tracking before and after','Old ordinary rows from the saved baseline and a fresh LOO-off candidate. Residuals use matched hits on completed tracks.')
            fig.text(.06,.72,f"Track rows   {a['ordinary_tracks']:,} → {c['ordinary_tracks']:,}      |      Completed   {a['completed_normal_tracks']:,} → {c['completed_normal_tracks']:,}      |      Associated hits   {a['associated_hits']:,} → {c['associated_hits']:,}",size=15)
            fig.text(.06,.655,f"Matched hits   {m['finite_residual_pairs']:,}     |     Exact track matches   {m['exact_membership_track_pairs']:,}     |     Median momentum change   {val(m['momentum_change_percent']['median'])}%",size=13)
            for i,metric in enumerate(['mean','sd','rms']):
                ax=fig.add_axes([.075+i*.312,.235,.25,.335]);x=np.arange(8)
                for role,color,w in [('old',grey,-.18),('new',teal,.18)]:
                    ax.bar(x+w,[np.nan if m[role+'_by_layer'][str(l)][metric] is None else m[role+'_by_layer'][str(l)][metric] for l in LAYERS],.35,label=role,color=color)
                ax.set_xticks(x,[label(l) for l in LAYERS]);ax.set(xlabel='SL/L',ylabel=metric.upper()+' (mm)');ax.legend(fontsize=8)
            fig.text(.06,.132,'Matched residuals (mm)     '+ '      |      '.join(f"{j.upper()}   {val(m['old'][j])} → {val(m['new'][j])}" for j in ['mean','sd','rms']),size=12)
            finish('These events also supplied the calibration points. Independent validation and absolute momentum accuracy remain open.')
