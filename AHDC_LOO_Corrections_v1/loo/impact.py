"""Compare the same original event and complete eight-hit membership across arms."""
import sys,zipfile,json,csv,io,math,statistics
from pathlib import Path
from collections import defaultdict,Counter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
layers=[11,21,22,31,32,41,42,51]
def read(root,name):
 with (io.TextIOWrapper(root.open(name+'.csv')) if isinstance(root,zipfile.ZipFile) else (root/(name+'.csv')).open()) as f:
  yield from csv.DictReader(f)
def key(r):
 return (r['source_sha256'],int(r['event_ordinal']),int(r.get('parent_track_id',r.get('track_id'))))
def sample(root):
 hits=defaultdict(list)
 for h in read(root,'normal_hits'):hits[key(h)].append((int(h['layer_code']),int(h['wire']),int(h['hit_id'])))
 strict={k:(k[0],k[1],tuple(sorted(v))) for k,v in hits.items() if sorted(t[0] for t in v)==layers}
 freq=Counter(strict.values())
 normal={key(r):r for r in read(root,'normal_tracks')}
 done={key(r) for r in read(root,'observed_normal_status') if r['pass']=='2' and r['phase']=='DRIFT_COMPLETE' and r['finite_state']=='true'}
 res={(key(r),r['fit_id']):float(r['residual_loo_mm']) for r in read(root,'loo_hits') if key(r) in strict and r['status']=='1'}
 count=Counter();results={};seen=set()
 for r in read(root,'loo_fits'):
  k=key(r)
  if k not in strict:continue
  layer=int(r['omitted_layer_code']);good=r['status']=='1'
  if (k,layer) in seen or layer not in layers:raise ValueError('Duplicate or invalid request')
  seen.add((k,layer));count[r['status']]+=1
  a=dict(parent=k[2],event=r['event'],fit=r['fit_id'],status=r['status'],residual=res[k,r['fit_id']] if good else None)
  if good and k in done:
   for label,row in [('normal',normal[k]),('loo',r)]:
    xyz=[float(row[j+'_mev']) for j in ['px','py','pz']]
    a[label+'_p']=math.hypot(*xyz);a[label+'_pt']=math.hypot(*xyz[:2]);a[label+'_pz']=xyz[2]
   if all(math.isfinite(a[x]) for x in ('normal_p','loo_p')) and a['normal_p']>0:
    a['change']=100*(a['loo_p']/a['normal_p']-1)
    a['flip']=int(a['loo_pz']*a['normal_pz']<0)
  if freq[strict[k]]==1:results[strict[k],layer]=a
 if len(seen)!=8*len(strict):raise ValueError('Incomplete omission inventory')
 return dict(parents=len(normal),strict=len(strict),complete=len(set(strict)&done),attempts=len(seen),successful=count['1'],statuses=dict(count),ambiguous_parents=sum(v for v in freq.values() if v>1)),results
def compare(before,after,out):
 a,u=sample(before);b,v=sample(after)
 if (a['strict'],a['attempts'],a['successful'])!=(735,5880,2237):raise ValueError('Control disagrees with reviewed PDF '+str(a))
 both=sorted(u.keys()&v.keys());rows=[];counts=Counter()
 for k in sorted(u.keys()|v.keys()):
  h,l=k;row=dict(sha=h[0],ordinal=h[1],hits=str(h[2]),omit=l)
  for side,arm in [('old',u),('new',v)]:
   row.update({side+'_'+i:j for i,j in arm.get(k,{}).items()})
  if k in u and k in v:
   counts[('both failed','gained','lost','both succeeded')[2*(u[k]['status']=='1')+(v[k]['status']=='1')]]+=1
  rows.append(row)
 with (out/'Paired.csv').open('w',newline='') as f:
  t=csv.DictWriter(f,fieldnames=list(dict.fromkeys(j for row in rows for j in row)));t.writeheader();t.writerows(rows)
 rr=[k for k in both if all(z[k]['status']=='1' for z in (u,v))]
 pp=[k for k in both if all('change' in z[k] for z in (u,v))]
 stats=dict(original=a,corrected=b,matched_attempts=len(both),outcomes=dict(counts),paired_momenta=len(pp),paired_residuals=len(rr),old_only=len(u)-len(both),new_only=len(v)-len(both))
 print(stats);(out/'Comparison.json').write_text(json.dumps(stats,indent=2))
 navy='#153346';blue='#186694';red='#c45125'
 with PdfPages(out/'LOO_Impact.pdf') as pdf:
  def page(title,note):
   f,axs=plt.subplots(1,2,figsize=(15,8));f.subplots_adjust(left=.08,right=.95,top=.75,bottom=.22,wspace=.25)
   f.text(.055,.92,'RUN 022522    /    4,830 RECORDS    /    JOINT EFFECT OF SEVEN CHANGES',color='#087c70',weight='bold',size=13)
   f.text(.055,.83,title,color=navy,weight='bold',size=22);f.text(.055,.07,note,color=navy,size=12)
   return f,axs
  f,(ax,ay)=page('Which omissions succeed after the corrections?',f"{len(both):,} attempts match on source record, eight hit identities and omitted layer. Unmatched attempts among unique parents    {len(u)-len(both)} original only, {len(v)-len(both)} corrected only.")
  ix=np.arange(4)
  for j,(q,c,name) in enumerate([(a,blue,'Original'),(b,red,'Corrected')]):
   bars=ax.bar(ix+(j-.5)*.38,[q[h] for h in ['strict','complete','attempts','successful']],width=.38,color=c,label=name)
   ax.bar_label(bars,padding=3)
  ax.set_xticks(ix,['8-hit parents','Normal complete','Attempts','Successes']);ax.legend();ax.set_ylabel('Count')
  tags=['both failed','both succeeded','gained','lost']
  ay.bar_label(ay.bar(tags,[counts[t] for t in tags],color=[navy,blue,'#00877c',red]),padding=3)
  ay.set_title('Same parents in both reconstructions');ay.set_ylabel('Matched omission attempts')
  pdf.savefig(f);plt.close(f)
  f,axs=page('How much do momentum and omitted-wire residuals change?',f'{len(pp):,} paired momentum comparisons and {len(rr):,} paired residuals. Multiple omissions share a parent. These shifts alone do not establish accuracy.')
  for ax,keys,col,title in zip(axs,[pp,rr],['change','residual'],['Median absolute LOO momentum change (%)','Median absolute omitted residual (mm)']):
   for z,c,name in [(u,blue,'Original'),(v,red,'Corrected')]:
    values=[[abs(z[k][col]) for k in keys if k[1]==l] for l in layers]
    ax.plot([str(l//10)+'/'+str(l%10) for l in layers],[np.median(x) if x else np.nan for x in values],'o-',color=c,label=name,lw=2)
   ax.set(title=title,xlabel='Omitted superlayer / layer');ax.legend();ax.grid(alpha=.22)
  pdf.savefig(f);plt.close(f)
  for root,side,target in [(before,'old',u),(after,'new',v)]:
   ix={(k[0][1],target[k]['parent'],target[k]['fit']):k for k in rr}
   for hit in read(root,'observed_retained'):
    key0=ix.get((int(hit['event_ordinal']),int(hit['parent_track_id']),hit['fit_id']))
    if key0 is None:continue
    if hit['source_sha256']!=key0[0][0] or (int(hit['layer_code']),int(hit['wire']),int(hit['hit_id'])) not in key0[0][2]:raise ValueError('Hit association mismatch')
    target[key0]['ret'+hit['layer_code']]=float(hit['loo_residual_mm'])
   for seed in read(root,'seeds'):
    if seed['phase']!='HELIX_KF_INIT':continue
    key0=ix.get((int(seed['event_ordinal']),int(seed['parent_track_id']),seed['fit_id']))
    if key0 is not None:target[key0]['seed']=float(seed['p_mev'])
  def rms(vals):return float(np.sqrt(np.mean(np.square(vals)))) if vals else np.nan
  table=[]
  for l in layers:
   for j in layers:
    field='residual' if j==l else 'ret'+str(j)
    keys=[k for k in rr if k[1]==l and all(math.isfinite(z[k].get(field,np.nan)) for z in (u,v))]
    table.append(dict(omit=l,measured=j,n=len(keys),original=rms([u[k][field] for k in keys]),corrected=rms([v[k][field] for k in keys])))
  with (out/'Layer_RMS.csv').open('w',newline='') as stream:
   t=csv.DictWriter(stream,fieldnames=list(table[0]));t.writeheader();t.writerows(table)
  f,axs=page('How do omitted and retained residuals change?', 'Each row omits one layer. The diagonal tests the omitted wire. Other cells use retained hits. Both panels use the same matched hits and color scale.')
  mx=max([0.001]+[h[j] for j in ['original','corrected'] for h in table if np.isfinite(h[j])])
  labels=[str(l//10)+'/'+str(l%10) for l in layers]
  for ax,name in zip(axs,['original','corrected']):
   x=np.array([h[name] for h in table]).reshape(8,8)
   ax.imshow(x,cmap='Blues',vmin=0,vmax=mx,aspect='auto')
   ax.set(xticks=range(8),yticks=range(8),xticklabels=labels,yticklabels=labels,title=name.title()+' residual RMS (mm)',xlabel='Layer checked',ylabel='Omitted layer')
   for (i,j),val in np.ndenumerate(x):
    if i==j:ax.add_patch(plt.Rectangle((j-.48,i-.48),.96,.96,fill=False,edgecolor=red,lw=2))
    ax.text(j,i,f'{val:.2f}' if np.isfinite(val) else '—',ha='center',va='center',color='white' if val>mx*.55 else navy)
  pdf.savefig(f);plt.close(f)
  f,axs=page('What changes between the seed and the final track?', 'Only matched attempts with both required values enter each plot. Momentum reversal compares the sign of the normal and LOO longitudinal momenta.')
  for z,c,label in [(u,blue,'Original'),(v,red,'Corrected')]:
   for ax,mode in zip(axs,['seed','flip']):
    vals=[]
    for l in layers:
     keys=[k for k in pp if k[1]==l and all(math.isfinite(y[k].get(mode,np.nan)) and (mode!='seed' or y[k][mode]>0) for y in (u,v))]
     vals.append(np.nan if not keys else (100*np.mean([z[k]['flip'] for k in keys]) if mode=='flip' else np.median([100*(z[k]['loo_p']/z[k]['seed']-1) for k in keys])))
    ax.plot(labels,vals,'o-',c=c,label=label)
  for ax,txt in zip(axs,['Median LOO momentum change from its own seed (%)','Longitudinal direction reversals (%)']):
   ax.set(xlabel='Omitted superlayer / layer',title=txt);ax.grid(alpha=.2);ax.legend()
  pdf.savefig(f);plt.close(f)
if __name__=='__main__':
 with zipfile.ZipFile(sys.argv[1]) as z:compare(z,Path(sys.argv[2]),Path(sys.argv[3]))
