"""Step C. Never pair across source records, never promote partial matches."""
from pathlib import Path
import csv,json,sys,math,struct,collections as co
import numpy as np
L=[11,21,22,31,32,41,42,51]
def check(b,msg):
 if not b:raise ValueError(str(msg))
def read(d,n):
 with (d/(n+'.csv')).open() as f:yield from csv.DictReader(f)
def write(p,rs):
 if not rs:p.write_text('');return
 with p.open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rs for k in r)));w.writeheader();w.writerows(rs)
def key(r):return int(r['event_ordinal']),int(r.get('parent_track_id',r.get('parent',r.get('track_id'))))
def hit(r):return tuple(r[k] for k in 'hit_id layer_code wire time_ns doca_mm adc time_over_threshold_ns'.split())
def state(r):return np.array([float(r[k]) for k in 'x_mm y_mm z_mm px_mev py_mev pz_mev'.split()])
def good(d):
 return {key(r) for r in read(d,'observed_normal_status') if r['pass']=='2' and r['phase']=='DRIFT_COMPLETE' and r['finite_state']=='true'}
def group(d):
 h=co.defaultdict(list)
 for r in read(d,'normal_hits'):h[key(r)].append(r)
 return h
def cohort(d):
 return {k:{int(x['layer_code']):x for x in h} for k,h in group(d).items() if sorted(int(r['layer_code']) for r in h)==L}
def plan(d,out):
 c=cohort(d);g=good(d);fits=list(read(d,'loo_fits'));ok=[r for r in fits if r['status']=='1' and key(r) in c]
 tracks=list(read(d,'normal_tracks'))
 counts=co.defaultdict(list)
 for r in fits:counts[key(r)].append(int(r['omitted_layer_code']))
 ids=set(map(key,tracks))
 n=sum(1 for _ in read(d,'events'))
 print(f'Records {n}, KF parents {len(ids)}, LOO rows {len(fits)}, strict parents {len(c)}, complete strict {len(g&c.keys())}',flush=True)
 check(len(ids)==len(tracks),'Duplicate KF parent IDs')
 for k in sorted(ids|set(counts)|set(c)):
  if k not in ids or sorted(counts[k])!=L:
   raise ValueError(f'KF/LOO mismatch at (record, parent) {k}, KF present {k in ids}, omitted layers {sorted(counts[k])}, expected {L}')
 private=co.defaultdict(list)
 for r in read(d,'seven'):private[key(r)].append(int(r['fit']))
 expected=sorted([-400]+[-arm-i-1 for arm in [100,300,400] for i in range(8)])
 for k in c:
  check(sorted(private[k])==expected,f'Incorrect fixed-hit controls for {k}, found {sorted(private[k])}')
 if not c and private:
  raise ValueError('No strict bank parents but observed strict controls exist. Check hit associations.')
 check(n in [24,128,512,4830],f'Invalid input length {n}')
 readiness='ready'
 if not c:readiness='no strict eight-hit parent'
 elif not (g&c.keys()):readiness='no complete eight-hit reference'
 elif not any(key(r) in g for r in ok):readiness='no paired original LOO success'
 elif any(not any(k in g and k in c and -arm-8<=int(r['fit'])<=-arm-1 and r['status']=='1' for r in read(d,'seven') for k in [key(r)]) for arm in [100,300,400]):
  readiness='no paired success in at least one fixed arm'
 print('Pilot eligibility',readiness,flush=True)
 with (out/'plan.csv').open('w') as f:
  for (o,t),h in sorted(c.items()):
   for l,r in h.items():print(o,r['source_sha256'],l,r['hit_id'],sep=',',file=f)
 u=dict(records=n,readiness=readiness,parents=len(set(map(key,fits))),all_attempts=len(fits),all_success=sum(r['status']=='1' for r in fits),strict=len(c),normal_complete=len(g&c.keys()),requests=len(c)*8,success=len(ok),paired=sum(key(r) in g for r in ok))
 (out/'Cohort.json').write_text(json.dumps(u,indent=2));print(u)
def binary(d,ords,only=False):
 groups=co.defaultdict(list)
 with (d/'steps.bin').open('rb') as f:
  for r in read(d,'paths'):
   n=struct.unpack('>i',f.read(4))[0];pos=f.tell();f.seek(n*48,1)
   if int(r['event_ordinal']) not in ords or r['kind']=='probe' or (r['kind']=='normal' and r['pass']!='2'):continue
   k=key(r);fid=int(r['fit'])
   if only and fid:continue
   if not only and k not in parents:continue
   groups[k,fid].append((pos,n,r))
  check(f.tell()==(d/'steps.bin').stat().st_size,'Trace size mismatch')
 return groups
def path(d,rs,x):
 parts=[];pred={};prev=x
 with (d/'steps.bin').open('rb') as f:
  for pos,n,r in rs:
   if r['reached']!='true' or n<1:return None
   f.seek(pos);a=np.frombuffer(f.read(n*48),dtype='>f8').reshape(n,6)
   if not np.isfinite(a).all() or not np.allclose(a[0],prev,atol=2e-5 if not parts else 1e-9,rtol=2e-6 if not parts else 0):return None
   prev=a[-1];parts.append(a)
   lab=(r['hit'],r['layer'],r['wire'])
   if lab in pred:return None
   pred[lab]=(prev[:3],float(r['doca'])-float(r['pred']))
 return (np.vstack(parts),pred) if parts else None
def match(goal,candidates):
 exact=[t for t,v in candidates.items() if sorted(v)==sorted(goal)]
 if len(exact)>1:return 'ambiguous',None
 if exact:return 'exact',exact[0]
 if not candidates:return 'no_track',None
 subset=[t for t,v in candidates.items() if v and set(v)<set(goal)]
 if len(subset)==1:return 'partial',subset[0]
 return ('multiple_partial' if subset else 'other'),None
def extract(d,mask):
 indexed=co.defaultdict(dict);tracks={}
 for r in read(d,'normal_tracks'):
  k=key(r);check(k not in tracks,'Duplicate track ID');tracks[k]=r;indexed[k[0]][k]=[]
 for k,h in group(d).items():indexed[k[0]][k]=[hit(v) for v in h]
 flags=good(d)
 ss={(key(r),int(r['fit_id'])):float(r['pz_mev']) for r in read(d,'seeds') if r['phase'] in ('KF_INIT_PASS1','HELIX_KF_INIT') and int(r['event_ordinal']) in ords}
 bm={(key(r),int(r['fit'])):(float(r['var_z']),float(r['z_target']),int(r['atof'])) for r in read(d,'beam') if r['step']=='before' and r['iteration']=='1' and r['pass']=='1' and int(r['event_ordinal']) in ords}
 if mask:
  check([(r['event_ordinal'],r['source_sha256']) for r in read(d,'events')]==events,'Source mismatch')
  probes={(key(r),r['hit']):r for r in read(d,'gnn_probes')}
  bp=binary(d,ords,True)
 else:
  fits={(key(r),int(r['omitted_layer_code'])):r for r in read(d,'loo_fits') if key(r) in parents}
  held={(key(r),int(r['layer_code'])):r for r in read(d,'loo_hits') if key(r) in parents}
  extra={(key(r),int(r['fit'])):r for r in read(d,'seven')}
  last={(key(r),int(r['fit_id'])):state(r) for r in read(d,'cycles') if r['cycle']=='40' and key(r) in parents}
  bp=basepaths
 for k,h in parents.items():
  o,t=k;z0=state(norm[k]);ok=k in valid and np.isfinite(z0).all();v=beam.get((k,0),(np.nan,np.nan,-1))
  if not mask:
   ctrl=extra[k,-400]
   q=last.get((k,-400));ref=last.get((k,0))
   controls.append(dict(ordinal=o,parent=t,status=ctrl['status'],normal_complete=int(ok),same_final=int(q is not None and ref is not None and np.array_equal(q,ref)),dz=q[2]-ref[2] if q is not None and ref is not None else ''))
  for j in ([mask] if mask else L):
   omit=h[j];goal=[hit(r) for l,r in h.items() if l!=j]
   for a in (['N'] if mask else ['B','C','F','G']):
    res=dict(ordinal=o,event=omit['event'],source=omit['source_sha256'],parent=t,omit=j,arm=a,normal_ok=int(ok),electrons=electrons.get(o,-1),var_z=v[0],target_z=v[1],atof=v[2],normal_pz=z0[5],normal_pt=math.hypot(*z0[3:5]),time=float(omit['time_ns']),doca=float(omit['doca_mm']),normal_res=float(omit['residual_mm']),status='',paired=0)
    attempts.append(res);u=k;prediction=None
    if mask:
     cs=indexed[o];check(all(all(int(x[1])!=j for x in vs) for vs in cs.values()),'Omitted layer leaked')
     status,u=match(goal,cs);res.update(status=status,returned=len(cs),sizes=' '.join(str(len(y)) for y in cs.values()))
     if u is None:continue
     f=0;x=state(tracks[u]);res.update(track=u[1],hits=len(cs[u]))
     if u not in flags:res['status']='incomplete_'+status;continue
     r=probes.get((u,omit['hit_id']))
     if status=='exact' and r and r['status']=='OK':
      check(r['wire']==omit['wire'] and int(r['layer'])==j and r['time']==omit['time_ns'] and r['doca']==omit['doca_mm'],'Wrong probe')
      prediction=float(r['pred']),float(r['residual'])
    else:
     b=a=='B';f=int(fits[k,j]['fit_id']) if b else -dict(C=100,F=300,G=400)[a]-1-L.index(j)
     r=fits[k,j] if b else extra[k,f]
     res.update(status='exact' if r['status']=='1' else 'failed_'+r['status'],native=r['status'],reason=r.get('reason',''),clusters=r['n_seed_clusters' if b else 'clusters'])
     if r['status']!='1':continue
     x=last[k,f];res['hits']=7
     if b:
      r=held[k,j];check(r['hit_id']==omit['hit_id'] and int(r['fit_id'])==f,'Pair mismatch')
      prediction=float(r['predicted_doca_mm']),float(r['residual_loo_mm'])
     else:
      check(r['hit']==omit['hit_id'] and r['hits']=='7','Private fit mismatch')
      prediction=float(r['pred']),float(r['residual'])
    if not np.isfinite(x).all():res['status']='nonfinite';continue
    nv=bm.get((u,f),(np.nan,np.nan,-1))
    res.update(normal_seed_pz=normal_seeds.get((k,0),np.nan),seed_pz=ss.get((u,f),np.nan),pz=x[5],z=x[2],pt=math.hypot(*x[3:5]),fit_var_z=nv[0],fit_target_z=nv[1],fit_atof=nv[2])
    if mask and status=='exact':res['probe_status']=r['status'] if r else 'missing'
    if prediction:
     pred,rv=prediction
     check(math.isclose(pred+rv,res['doca'],abs_tol=1e-7),'Residual sign mismatch')
     res.update(pred=pred,residual=rv)
    if not ok:continue
    res.update(dz=x[2]-z0[2],dpz=x[5]-z0[5],dpt=res['pt']-res['normal_pt'],flip=int(x[5]*z0[5]<0),normal_z=z0[2],paired=int(res['status']=='exact'),dp=float(np.linalg.norm(x[3:])-np.linalg.norm(z0[3:])))
    tr=path(d,bp.get((u,f),[]),x);orig=origins[k]
    if not tr or not orig:res['path']='unavailable';continue
    labels={y[:3] for y in (cs[u] if mask else goal)}
    check(set(tr[1])==labels and labels<=set(orig[1]),'Trace hit mismatch')
    sep=[];ra=[];rb=[];xy=[];zz=[]
    for lab,(vec,rv) in tr[1].items():
     y,rr=orig[1][lab];delta=vec-y;xy.append(math.hypot(*delta[:2]));zz.append(abs(delta[2]));sep.append(np.linalg.norm(delta));ra.append(rr);rb.append(rv)
     shared.append(dict(ordinal=o,parent=t,omit=j,arm=a,status=res['status'],layer=int(lab[1]),hit=lab[0],wire=lab[2],dx=delta[0],dy=delta[1],dz=delta[2],distance=sep[-1],r_normal=rr,r_fit=rv))
    res.update(path='verified',median_xy=np.median(xy),median_abs_z=np.median(zz),max_xy=max(xy),max_abs_z=max(zz),median_sep=np.median(sep),max_sep=max(sep),rms_before=np.sqrt(np.mean(np.square(ra))),rms_after=np.sqrt(np.mean(np.square(rb))))
    for typ in ['largest']+(['236'] if o==24 and t==1 else []):
     lab=(a,res['status'],typ,j if typ=='236' else 0)
     if lab not in examples or max(sep)>examples[lab][0]:examples[lab]=(max(sep),res,orig[0],tr[0])
def report(base,dirs,out):
 global normal_seeds,parents,valid,norm,basepaths,ords,events,origins,beam,electrons,attempts,controls,shared,examples
 attempts=[];controls=[];shared=[];examples={}
 normal_seeds={(key(r),0):float(r['pz_mev']) for r in read(base,'seeds') if r['phase']=='KF_INIT_PASS1'}
 parents=cohort(base);valid=good(base);norm={key(r):r for r in read(base,'normal_tracks')}
 ords={k[0] for k in parents};events=[(r['event_ordinal'],r['source_sha256']) for r in read(base,'events')]
 electrons={int(r['event_ordinal']):int(r['electrons']) for r in read(base,'particles') if r['stage']=='engine'}
 beam={(key(r),0):(float(r['var_z']),float(r['z_target']),int(r['atof'])) for r in read(base,'beam') if r['kind']=='NORMAL' and r['step']=='before' and r['iteration']=='1' and r['pass']=='1'}
 basepaths=binary(base,ords);origins={k:path(base,basepaths.get((k,0),[]),state(norm[k])) for k in parents}
 extract(base,0)
 for d in dirs:extract(d,int(json.loads((d/'request.json').read_text())['mask']))
 check(len(attempts)==len(parents)*(32+len(dirs)),'Attempt inventory')
 write(out/'Attempts.csv',attempts);write(out/'Shared.csv',shared);write(out/'Replay.csv',controls)
 verify(attempts)
 counts=dict(records=len(events),parents=len({key(r) for r in read(base,'loo_fits')}),attempts=sum(1 for r in read(base,'loo_fits')),strict=len(parents),normal=sum(c['normal_complete'] for c in controls),success=sum(r['status']=='exact' for r in attempts if r['arm']=='B'),paired=sum(r['paired'] for r in attempts if r['arm']=='B'))
 expected=dict(records=4830,parents=4155,attempts=33240,strict=735,normal=733,success=2237,paired=2235)
 (out/'Reference.json').write_text(json.dumps(dict(measured=counts,previous=expected,match=counts==expected),indent=2))
 np.savez_compressed(out/'Examples.npz',**{'%s_%s_%s_%s_%s'%(a,status,typ,l,side):val for (a,status,typ,l),(_,r,x,y) in examples.items() for side,val in [('reference',x),('rerun',y)]})
 write(out/'Examples.csv',[dict(**r,selection=typ) for (a,status,typ,l),(_,r,x,y) in examples.items()])
 from plots import draw
 draw(out,attempts,controls,shared,examples)
def verify(attempts):
 check(len(events) in (24,128,512,4830),'Unexpected study length')
 masks=([11,21,41] if len(events)<4830 else L)
 expected={(o,t,a,j) for o,t in parents for a in 'BCFGN' for j in (masks if a=='N' else L)}
 check(expected=={(r['ordinal'],r['parent'],r['arm'],r['omit']) for r in attempts},'Incomplete corrected grid')
 check(events[23][1]=='97af19c1504e221e0843693775212f32783ba418296d34dd3f340c086689029c','Event 236 changed')
 for a in 'BCFG':
  check(any(r['arm']==a and r['path']=='verified' for r in attempts if r.get('paired')),'No verified paths '+a)
 print('Corrected inventory and source checks passed',len(attempts))
if __name__=='__main__':
 sys.path.insert(0,str(Path(__file__).resolve().parent))
 m,base,*dds,out=sys.argv[1:]
 if m=='plan':plan(Path(base),Path(out))
 else:report(Path(base),list(map(Path,dds)),Path(out))
