from pathlib import Path
import io,sys,zipfile,csv,json
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
def trajectories(reader):
 groups=defaultdict(lambda:defaultdict(list))
 for r in csv.DictReader(reader):
  if r['role']=='Normal':groups[r['ordinal'],r['parent'],r['fit']]['normal_hit'].append(int(r['hit']))
  groups[r['ordinal'],r['parent'],r['fit']][r['role']].append([float(r[j]) for j in 'x y z px py pz'.split()])
 return {k:{j:np.array(t) for j,t in v.items()} for k,v in groups.items()}
def compare(control,match,out,obs):
 with (obs/'paths.csv').open() as raw:newprobes=[h for h in csv.DictReader(raw) if h['kind']=='probe']
 with zipfile.ZipFile(control) as z:old=trajectories(io.TextIOWrapper(z.open('display_steps.csv')))
 with zipfile.ZipFile(control) as z:oldprobes=[h for h in csv.DictReader(io.TextIOWrapper(z.open('paths.csv'))) if h['kind']=='probe']
 with (out/'display_steps.csv').open() as f:new=trajectories(f)
 with match.open() as f:rows=list(csv.DictReader(f))
 with (out/'wire_comparison.csv').open() as f:w={(r['ordinal'],r['parent'],r['fit']):r for r in csv.DictReader(f) if r['layer']==r['omit']}
 blue='#1268ac';red='#c44818';purple='#872476';navy='#16354b'
 with PdfPages(out/'Track_Views.pdf') as pdf:
  for k,updated in new.items():
   r,=[v for v in rows if (v['ordinal'],v.get('new_parent'),v.get('new_fit'))==k]
   prior=old.get((k[0],r.get('old_parent'),r.get('old_fit')))
   l=int(r['omit']);wire=w[k]['wire']
   fig,grid=plt.subplots(2,3,figsize=(16,9));fig.subplots_adjust(left=.08,right=.96,top=.79,bottom=.18,wspace=.26,hspace=.47)
   fig.text(.05,.926,f"Event {r['new_event']}    /    Omit SL{l//10}/L{l%10}    /    Wire {wire}",size=22,weight='bold',color=navy)
   fig.text(.05,.86,'Blue solid     Eight hits',color=blue,size=14);fig.text(.32,.86,'Orange dashed     Seven hits',color=red,size=14);fig.text(.64,.86,'Purple cross     Independent prediction',color=purple,size=14)
   allpts=np.vstack([t for g in (prior,updated) if g for t in g.values() if t.ndim==2])
   for row,(g,name) in enumerate([(prior,'Original'),(updated,'Corrected')]):
    if g is None:
     for a in grid[row]:a.axis('off')
     grid[row,1].text(.5,.5,'No matched original step sequence',ha='center',transform=grid[row,1].transAxes)
     continue
    for col,(i,j) in enumerate([(0,1),(2,0),(2,1)]):
     a=grid[row,col];a.set_aspect('equal',adjustable='box');a.grid(alpha=.22)
     for axis,idx in [(a.set_xlim,i),(a.set_ylim,j)]:
      x=allpts[:,idx];pad=max(.6,np.ptp(x)*.1);axis(x.min()-pad,x.max()+pad)
     for role,c,ls in [('Normal',blue,'-'),('LOO',red,'--')]:
      t=g[role];a.plot(t[:,i],t[:,j],ls,c=c,lw=2.6);a.scatter(*t[0,[i,j]],s=35,c=c)
     a.scatter(*g['Probe'][-1,[i,j]],marker='x',s=65,c=purple,lw=2,zorder=6)
     a.set(xlabel=['Front   •   x','Side   •   z','Side   •   z'][col]+' (mm)',ylabel='xyz'[j]+' (mm)')
    m0,m1=[g[j][0,3:] for j in ['Normal','LOO']]
    fig.text(.054,.807-.362*row,f'{name}     pT   {np.linalg.norm(m0[:2]):.2f} → {np.linalg.norm(m1[:2]):.2f}      pz   {m0[2]:+.2f} → {m1[2]:+.2f} MeV/c',size=11,color=navy)
   fig.text(.05,.065,'Identical limits within each column. Each point sequence stops at the last saved step. Filled dots mark starts. No helix extrapolation.',size=12)
   pdf.savefig(fig);plt.close(fig)
   fig,axes=plt.subplots(1,2,figsize=(14,7.8));fig.subplots_adjust(top=.77,bottom=.24,left=.09,right=.94)
   fig.text(.05,.91,f"Event {r['new_event']}    /    SL{l//10}/L{l%10}    /    Looking along wire {wire}",size=21,color=navy,weight='bold')
   fig.text(.05,.84,'Calibrated drift radius in green     •     Eight-hit approach in blue     •     Independent seven-hit prediction in purple',size=13)
   common=0.
   for ax,g,name in zip(axes,[prior,updated],['Original','Corrected']):
    if g is None:
     ax.axis('off');ax.text(.5,.5,'No matched original steps',ha='center',transform=ax.transAxes);continue
    idx=(r['ordinal'],r['old_parent' if g is prior else 'new_parent'],r['old_fit' if g is prior else 'new_fit'])
    z,=[h for h in (oldprobes if g is prior else newprobes) if (h['event_ordinal'],h['parent'],h['fit'])==idx]
    if z['source_sha256']!=r['sha'] or z['wire']!=wire or int(z['layer'])!=l:raise ValueError('Mismatched probe')
    aa,bb=np.array([float(z[j]) for j in 'ax ay az bx by bz'.split()]).reshape(2,3)
    n=bb-aa;n/=np.linalg.norm(n);u=(aa+bb)/2;u[2]=0;u-=n*(n@u);u/=np.linalg.norm(u)
    ends=np.array([g['Normal'][g['normal_hit']==int(z['hit'])][-1,:3],g['Probe'][-1,:3]])
    xy=(ends-aa)@np.array([u,np.cross(n,u)]).T
    dist=np.linalg.norm(xy,axis=1);rad=float(z['doca'])
    if not np.isclose(dist[1],float(z['pred']),atol=1e-6):raise ValueError('Probe distance mismatch')
    common=max(common,*dist,abs(rad),.01)
    if rad>=0:ax.add_patch(plt.Circle((0,0),rad,ec='#087668',fc='#e4f7ef',ls='--',lw=1.7))
    for j,c in enumerate([blue,purple]):
     ax.plot([0,xy[j,0]],[0,xy[j,1]],c=c);ax.scatter(*xy[j],s=78,c=c,marker='o' if j==0 else 'x')
    ax.scatter(0,0,c=navy,s=30);ax.grid(alpha=.18);ax.set(aspect='equal',xlabel='Local u (mm)',ylabel='Local v (mm)',title=name)
    ax.text(.5,-.23,f'Drift {rad:.3f}    /    Eight hits {dist[0]:.3f}    /    Prediction {dist[1]:.3f} mm',ha='center',transform=ax.transAxes)
   for ax in axes:ax.set(xlim=(-1.2*common,1.2*common),ylim=(-1.2*common,1.2*common))
   fig.text(.05,.045,'The wire projects to the central dot. Local u points radially outward projected perpendicular to the wire. Local v completes the frame.',size=11)
   pdf.savefig(fig);plt.close(fig)
if __name__=='__main__':compare(*map(Path,sys.argv[1:]))
