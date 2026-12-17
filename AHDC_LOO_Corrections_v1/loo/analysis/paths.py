"""Read native RK4 segments in write order. No trajectory fitting or interpolation."""
import csv, sys, struct, json
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
sys.path.insert(0,str(Path(__file__).resolve().parent))
from calibration import LAYERS
def rows(p):
    with p.open() as f:yield from csv.DictReader(f)
def write(p,items):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(items[0]))
        w.writeheader();w.writerows(items)
def key(r):return int(r['event_ordinal']),int(r.get('parent_track_id',r.get('track_id')))
def state(r):return np.array([float(r[k]) for k in 'x_mm y_mm z_mm px_mev py_mev pz_mev'.split()])
def layer(l):return f'{l//10}/{l%10}'
def mom(s):return np.linalg.norm(s[3:]),np.hypot(*s[3:5]),s[5]
def load(p):
    groups=defaultdict(list)
    with (p/'steps.bin').open('rb') as f:
        for r in rows(p/'paths.csv'):
            n=struct.unpack('>i',f.read(4))[0]
            if not 1<=n<=10001:raise ValueError('Bad segment length')
            pos=f.tell();f.seek(48*n-48,1)
            last=np.array(struct.unpack('>6d',f.read(48)))
            if r['kind']=='normal' and r['pass']!='2':continue
            g=(int(r['event_ordinal']),int(r['parent']),int(r['fit']),r['kind'])
            r.update(pos=pos,n=n,end=last)
            groups[g].append(r)
        if f.read(1):raise ValueError('Orphan trajectory data')
    return groups
def segment(f,r):
    f.seek(r['pos'])
    return np.frombuffer(f.read(48*r['n']),dtype='>f8').reshape(-1,6)
def bend(t):
    xy=t[:,:2]
    arc=np.r_[0.,np.cumsum(np.linalg.norm(np.diff(xy,axis=0),axis=1))]
    phi=np.unwrap(np.arctan2(t[:,4],t[:,3]))
    return arc,np.degrees(phi-phi[0])
def chain(f,rs,s):
    if not rs:raise ValueError('missing propagation')
    prev=s
    for i,r in enumerate(rs):
        t=segment(f,r)
        if not np.isfinite(t).all() or r['reached']!='true':raise ValueError('nonfinite or unfinished propagation')
        if not np.allclose(prev,t[0],rtol=2e-6 if i==0 else 0,atol=2e-5 if i==0 else 1e-9):raise ValueError('start state or continuity mismatch')
        prev=t[-1]
        a,b=np.array([float(r[k]) for k in 'ax ay az bx by bz'.split()]).reshape(2,3)
        u=b-a
        if not np.isfinite(u).all() or u@u==0:raise ValueError('invalid wire')
        w=a+u*((prev[:3]-a)@u)/(u@u)
        if not np.isclose(np.linalg.norm(prev[:3]-w),float(r['pred']),rtol=1e-7,atol=1e-7):raise ValueError('wire distance mismatch')
        r['wirepoint']=w
def index(rs):
    d={int(r['layer']):r for r in rs}
    if len(d)!=len(rs):raise ValueError('repeated layer')
    return d
def collect(p):
    groups=load(p)
    normal={key(r):r for r in rows(p/'normal_tracks.csv')}
    complete={key(r) for r in rows(p/'observed_normal_status.csv') if r['pass']=='2' and r['phase']=='DRIFT_COMPLETE' and r['finite_state'].lower()=='true'}
    hits=defaultdict(list)
    for h in rows(p/'normal_hits.csv'):hits[key(h)].append(h)
    strict={k for k,v in hits.items() if len(v)==8 and {int(h['layer_code']) for h in v}==set(LAYERS)}
    residuals={}
    for name,field in [('observed_retained','loo_residual_mm'),('loo_hits','residual_loo_mm')]:
        for h in rows(p/(name+'.csv')):
            if h.get('status','1')!='1' or key(h) not in strict:continue
            hk=key(h)+(int(h['fit_id']),int(h['hit_id']))
            if hk in residuals:raise ValueError('Duplicate LOO measurement')
            residuals[hk]=float(h[field])
    cases=[];ex=Counter();checked=set();pairs=[];seen=set()
    with (p/'steps.bin').open('rb') as f:
        for row in rows(p/'loo_fits.csv'):
            k=key(row);fit=int(row['fit_id']);l=int(row['omitted_layer_code'])
            if k not in strict:continue
            if row['status']!='1':ex['native status '+row['status']]+=1;continue
            if k not in complete or k not in normal:ex['normal pass 2 incomplete']+=1;continue
            if (k,l) in seen:raise ValueError('Ambiguous parent and omission')
            seen.add((k,l))
            a=groups[k+(0,'normal')];b=groups[k+(fit,'retained')];q=groups[k+(fit,'probe')]
            s=state(normal[k]);t=state(row)
            try:
                if len(a)!=8 or len(b)!=7 or len(q)!=1 or int(q[0]['layer'])!=l:raise ValueError('incomplete path inventory')
                if k not in checked:chain(f,a,s);checked.add(k)
                chain(f,b,t);chain(f,q,t)
                x=index(a);y=index(b+q)
                if set(x)!=set(LAYERS) or set(y)!=set(LAYERS):raise ValueError('missing layer')
                for h in hits[k]:
                    j=int(h['layer_code'])
                    for r in (x[j],y[j]):
                        if (r['source_sha256'],r['hit'],r['wire'])!=(row['source_sha256'],h['hit_id'],h['wire']):raise ValueError('wire identity mismatch')
                        if not np.allclose([float(r[v]) for v in ('ax','ay','az','bx','by','bz','doca')],[float(x[j][v]) for v in ('ax','ay','az','bx','by','bz','doca')],rtol=0,atol=1e-9):raise ValueError('wire geometry or calibration changed')
                    if not np.isclose(float(y[j]['doca'])-float(y[j]['pred']),residuals.get(k+(fit,int(h['hit_id'])),np.nan),atol=1e-5):raise ValueError('LOO residual mismatch')
                    if not np.isclose(float(x[j]['doca'])-float(x[j]['pred']),float(h['residual_mm']),atol=1e-5):raise ValueError('ordinary residual mismatch')
                p0,u,z=mom(s);p1,v,w=mom(t)
                if min(p0,u,p1,v)<=0:raise ValueError('zero momentum')
            except ValueError as err:ex[str(err)]+=1;continue
            info=dict(ordinal=k[0],event=row['event'],parent=k[1],fit=fit,omit=l,p0=p0,p1=p1,pt0=u,pt1=v,pz0=z,pz1=w,change=100*(p1/p0-1),pt_change=100*(v/u-1),z_flip=int(z*w<0))
            # Compare accumulated turning at the last common transverse arc length.
            # Only scalar display quantities are interpolated, never the trajectory.
            sn,an=bend(np.vstack([segment(f,r) for r in a]))
            sl,al=bend(np.vstack([segment(f,r) for r in b]))
            stop=min(sn[-1],sl[-1])
            info.update(common_arc_mm=stop,normal_turn_deg=np.interp(stop,sn,an),loo_turn_deg=np.interp(stop,sl,al))
            for j in LAYERS:
                d=y[j]['end'][:3]-x[j]['end'][:3]
                pairs.append(dict(**info,layer=j,wire=x[j]['wire'],hit=x[j]['hit'],dx=d[0],dy=d[1],dz=d[2],normal_residual=float(x[j]['doca'])-float(x[j]['pred']),loo_residual=float(y[j]['doca'])-float(y[j]['pred'])))
            cases.append((info,a,b,q))
    if not cases:raise ValueError('No verified paths. Inspect '+str(ex))
    return cases,pairs,dict(strict_parents=len(strict),usable=len(cases),excluded=dict(ex))
blue='#165792';red='#c04a23';ink='#142e42'
def draw(p,out,matched=None):
    cases,pairs,receipt=collect(p)
    write(out/'momentum.csv',[a[0] for a in cases]);write(out/'wire_comparison.csv',pairs)
    wanted=set()
    if matched:
        for r in rows(matched):
            if r['old_event'] in ['236','45815','68814','108559','110807'] and r['old_parent']=='1' and r['new_parent'] and (r['old_event']=='236' or (r['old_event'],r['omit']) in [('45815','42'),('68814','51'),('108559','22'),('110807','22')]):
                wanted.add((int(r['ordinal']),int(r['new_parent']),int(r['new_fit'])))
    ref=[c for c in cases if (c[0]['ordinal'],c[0]['parent'],c[0]['fit']) in wanted]
    chosen=[('Matched parent',c) for c in ref]
    mid=np.median([c[0]['change'] for c in cases])
    for label,fn in [('Smallest absolute change',lambda a:abs(a['change'])),('Nearest median',lambda a:abs(a['change']-mid)),('Minimum change',lambda a:a['change']),('Maximum change',lambda a:-a['change']),('Largest longitudinal shift',lambda a:-abs(a['pz1']-a['pz0']))]:
        c=min(cases,key=lambda x:fn(x[0]))
        if all(c is not v for _,v in chosen):chosen.append((label,c))
    receipt.update(reference_omissions=[c[0]['omit'] for c in ref],pages=1+2*len(chosen),median_change_percent=mid)
    (out/'selection.json').write_text(json.dumps(receipt,indent=2))
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':ink,'axes.titleweight':'bold','axes.titlecolor':ink,'path.simplify':False})
    def page(title,sub):
        fig,axs=plt.subplots(2,2,figsize=(15,9))
        fig.subplots_adjust(top=.84,bottom=.14,left=.075,right=.96,wspace=.24,hspace=.44)
        fig.text(.055,.922,title,color=ink,size=22,weight='bold')
        fig.text(.055,.875,sub,color='#455e73',size=12)
        for ax in axs.flat:ax.grid(alpha=.18)
        return fig,axs.flat
    def finish(note):
        fig.text(.055,.062,note,size=10,color=ink)
        fig.text(.055,.026,'AHDC   /   Run 022522     •     KF pass 2 and leave-one-layer-out     •     01c99680f + 7 changes     •     Positions in mm, momentum in MeV/c',size=9,color='#48667c')
        fig.text(.94,.026,str(pdf.get_pagecount()+1))
        pdf.savefig(fig);plt.close(fig)
    with PdfPages(out/'KF_Paths.pdf') as pdf,(p/'steps.bin').open('rb') as f,(out/'display_steps.csv').open('w',newline='') as file:
        writer=csv.writer(file);writer.writerow('ordinal parent fit role hit step x y z px py pz'.split())
        fig,axes=page('How does the fitted momentum change when one layer is omitted?',f"{len(cases):,} verified comparisons from {receipt['strict_parents']:,} one-hit-per-layer parents   |   {sum(receipt['excluded'].values()):,} excluded attempts   |   {len(ref)} matched examples")
        for ax,(x,y,title) in zip(axes,[('p0','p1','Total momentum'),('pt0','pt1','Transverse momentum'),('pz0','pz1','Longitudinal momentum')]):
            a,b=np.array([(c[0][x],c[0][y]) for c in cases]).T
            ax.scatter(a,b,s=9,c=[red if c[0]['z_flip'] else blue for c in cases],alpha=.5,rasterized=True)
            lim=[min(0,a.min(),b.min()),max(0,a.max(),b.max())];ax.plot(lim,lim,'--',c=ink,lw=.9)
            ax.set(xlabel='Normal (MeV/c)',ylabel='LOO (MeV/c)',title=title)
        ax=axes[3];vals=[[c[0]['change'] for c in cases if c[0]['omit']==l] for l in LAYERS]
        ax.boxplot(vals,flierprops={'markersize':2});ax.set_yscale('symlog',linthresh=10);ax.axhline(0,c=blue,lw=.8)
        ax.set_xticks(range(1,9),[layer(l) for l in LAYERS]);ax.set(title='Total momentum change by omitted layer',xlabel='Omitted SL/L',ylabel='Change (%, symlog)')
        finish(f"Red marks a reversal of pz ({sum(c[0]['z_flip'] for c in cases):,} pairs). Dashed lines mark equality. The median total change is {mid:+.2f}%. Multiple omissions can share a parent.")
        for label,(m,a,b,q) in chosen:
            l=m['omit'];x=index(a);y=index(b+q)
            fig,axes=page(f"Record {m['ordinal']}   /   Event {m['event']}   /   Parent {m['parent']}   /   Omit SL{l//10}/L{l%10}",f"{label}     |     p   {m['p0']:.2f} → {m['p1']:.2f}  ({m['change']:+.1f}%)      |      pT   {m['pt0']:.2f} → {m['pt1']:.2f}      |      pz   {m['pz0']:+.2f} → {m['pz1']:+.2f}   MeV/c")
            ax,az,ad,ar=axes
            def zr(t):return t[:,2],np.hypot(t[:,0],t[:,1])
            for h in a:
                t=np.array([float(h[k]) for k in 'ax ay az bx by bz'.split()]).reshape(2,3)
                ax.plot(*t[:,:2].T,color='#a7b4bc' if int(h['layer'])!=l else '#8d3683',lw=1.3,zorder=1)
            for role,rs,col in [('Normal',a,blue),('LOO',b,red),('Probe',q,'#8d3683')]:
                ts=[]
                for r in rs:
                    t=segment(f,r);ts.append(t)
                    for i,v in enumerate(t):writer.writerow([m['ordinal'],m['parent'],m['fit'],role,r['hit'],i,*v])
                t=np.vstack(ts);dots=np.array([r['end'] for r in rs])
                for panel,proj in [(ax,lambda t:t[:,:2].T),(az,zr)]:
                    if role!='Probe':panel.plot(*proj(t),color=col,lw=2,label=role,ls='-' if role=='Normal' else '--')
                    panel.scatter(*proj(dots),s=62 if role=='Probe' else 20,marker='X' if role=='Probe' else 'o',color=col,zorder=5)
            ax.set_aspect('equal',adjustable='datalim');ax.set(xlabel='x (mm)',ylabel='y (mm)',title='Transverse view with projected hit wires')
            az.set(xlabel='z (mm)',ylabel='Radius (mm)',title='Longitudinal view');az.legend(loc='best')
            dif=np.array([y[j]['end'][:3]-x[j]['end'][:3] for j in LAYERS])
            ad.plot(np.hypot(*dif[:,:2].T),'o-',label='Transverse separation',color='#078377');ad.plot(dif[:,2],'s--',label='Signed z shift',color='#82558c')
            ad.set(title='Shift at each wire, LOO minus normal',ylabel='Displacement (mm)')
            for rs,col,name in [(x,blue,'Normal'),(y,red,'LOO')]:
                ar.plot([float(rs[j]['doca'])-float(rs[j]['pred']) for j in LAYERS],'o-',color=col,label=name)
            ar.set(title='Measured distance minus predicted distance',ylabel='Residual (mm)')
            for axis in (ad,ar):
                axis.axvspan(LAYERS.index(l)-.25,LAYERS.index(l)+.25,color='#8d3683',alpha=.12)
                axis.axhline(0,color=ink,lw=.6);axis.set_xticks(range(8),[layer(j) for j in LAYERS]);axis.set_xlabel('SL/L');axis.legend(fontsize=9)
            finish(f"Lines follow native post-fit steps. Dots mark closest approaches. Purple marks omitted wire {q[0]['wire']} and its independent prediction (×). The shaded layer was left out.")
            fig,axes=page(f"Where does the track change?     |     Record {m['ordinal']}    •    Parent {m['parent']}    •    Omit {layer(l)}",
                f"At {m['common_arc_mm']:.2f} mm of transverse travel, the momentum direction turns {m['normal_turn_deg']:+.3f}° normally and {m['loo_turn_deg']:+.3f}° with the layer omitted.")
            axes=list(axes)
            for rs,col,name,ls in [(a,blue,'Normal','-'),(b,red,'LOO','--')]:
                t=np.vstack([segment(f,r) for r in rs]);arc,ang=bend(t)
                for panel,v,title,unit in zip(list(axes),[ang,t[:,2],np.hypot(t[:,3],t[:,4]),t[:,5]],['Change in transverse momentum direction','Position along the beam','Transverse momentum','Longitudinal momentum'],['Turn (degrees)','z (mm)','pT (MeV/c)','pz (MeV/c)']):
                    panel.plot(arc,v,color=col,lw=2,label=name,ls=ls)
                    panel.axvline(m['common_arc_mm'],color=ink,lw=.6,alpha=.45)
                    panel.set(xlabel='Transverse path length (mm)',ylabel=unit,title=title)
                    if name=='LOO':panel.legend(fontsize=9)
            finish('The slope of the turn curve measures local bending. Each path starts at its own fitted state. The vertical line marks the shorter path length.')
def segment_start(r,p):
    with (p/'steps.bin').open('rb') as f:return segment(f,r)[0]
if __name__=='__main__':draw(*map(Path,sys.argv[1:]))
