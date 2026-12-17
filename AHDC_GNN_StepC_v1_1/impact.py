"""Unique membership comparison across unchanged and corrected tracking."""
import hashlib,csv,json,sys,math,statistics as st,collections
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from study import cohort,hit,read,write,check
def inputs(root):
 d=root/'Coatjava_Code_Change_Tests/AHDC_GNN_StepB_v1_1_work/stages'
 b=d/'Full_Fixed/attempt_001';r=d/'Full_Report/attempt_001'
 for p,sha in [(b/'normal_hits.csv','e0995f44dcdb1e252e782257e817fb9c45b70bcd11c6fa6a79cccea478a87bd6'),(b/'events.csv','07310d464aca1be7156c5bf4a05e494f6169806f07f72fb17ba9a7ef6e2b43a3'),(r/'Attempts.csv','ccdabcbc3ff89a12201344764ad68775e4f8cd56e0ebea156c3c0dba3e26f0e3')]:
  check(hashlib.sha256(p.read_bytes()).hexdigest()==sha,'Unchanged Step B input differs '+str(p))
 print('Verified three original Step B tables')
 return b,r
def index(base,report):
 parents=cohort(base)
 ids={k:(k[0],h[11]['source_sha256'],tuple(sorted(hit(v) for v in h.values()))) for k,h in parents.items()}
 counts=collections.Counter(ids.values());rows={};allrows={}
 for r in read(report,'Attempts'):
  k=int(r['ordinal']),int(r['parent']);uid=ids[k];j=int(r['omit']);a=r['arm']
  check(r['source']==uid[1] and j in parents[k] and a in 'BCFGN' and (k,j,a) not in allrows,'Invalid parent')
  allrows[k,j,a]=r
  if counts[uid]==1:rows[uid,j,a]=r
 check(len(allrows)==len(parents)*40,'Missing attempts')
 return rows,len(parents),sum(n for n in counts.values() if n>1)
def compare(b,r,c,t,out):
 def events(d):return [(x['event_ordinal'],x['source_sha256']) for x in read(d,'events')]
 check(events(b)==events(c),'Different input or order')
 x,n,amb=index(b,r);y,m,amb2=index(c,t)
 both=x.keys()&y.keys()
 lines=[f'Original parents {n}, corrected {m}. Ambiguous parents excluded {amb} and {amb2}.',f'Unique common parents {len(both)//40}. Original only {len(x.keys()-both)//40}. Corrected only {len(y.keys()-both)//40}.','Arrows run from unchanged to corrected. Counts are omission trials. Medians use jointly available pairs for each quantity.']
 pairs=[];outcomes=collections.Counter()
 for key in sorted(x.keys()|y.keys()):
  (o,src,signature),j,a=key
  one=x.get(key,{});two=y.get(key,{})
  status=lambda z:z.get('status','unmatched')
  outcomes[a,status(one),status(two)]+=1
  row=dict(ordinal=o,source=src,omit=j,arm=a,membership=json.dumps(signature))
  for side,z in [('old',one),('new',two)]:
   for f in ('event','parent','status','paired','normal_pz','normal_seed_pz','seed_pz','pz','flip','dz','dpz','dpt','max_sep','residual','var_z','fit_var_z'):
    row[side+'_'+f]=z.get(f,'')
  pairs.append(row)
 write(out/'Membership.csv',pairs)
 write(out/'Transitions.csv',[dict(arm=a,before=b1,after=b2,count=n1) for (a,b1,b2),n1 in sorted(outcomes.items())])
 for a in 'BCFGN':
  common=[(x[k],y[k]) for k in both if k[-1]==a]
  ok=lambda z:z['paired']=='1'
  q=[(i,j) for i,j in common if ok(i) and ok(j)]
  lines.append(f'{a} common attempts {len(common)}, paired {sum(ok(i) for i,j in common)} -> {sum(ok(j) for i,j in common)}, paired in both {len(q)}')
  if q:
   flips=[(int(i['flip']),int(j['flip'])) for i,j in q]
   lines.append(f'  pz flips {sum(i for i,j in flips)} -> {sum(j for i,j in flips)}. Resolved {flips.count((1,0))}, new {flips.count((0,1))}.')
   for f,u in [('max_sep','mm'),('residual','mm'),('dz','mm'),('dpz','MeV/c'),('dpt','MeV/c')]:
    z=[(abs(float(i[f])),abs(float(j[f]))) for i,j in q if all(w.get(f) and math.isfinite(float(w[f])) for w in (i,j))]
    if z:
     s,v=zip(*z);lines.append(f'  Median absolute {f} ({u}), n={len(z)}   {st.median(s):.5f} -> {st.median(v):.5f}')
     if f=='max_sep':lines.append(f'  Gap >=100 mm {sum(i>=100 for i in s)} -> {sum(j>=100 for j in v)}')
 (out/'Impact.txt').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':
 root,t,work,out=map(Path,sys.argv[1:]);b,r=inputs(root)
 c=Path(json.loads((work/'stages/Full_Fixed/COMPLETE.json').read_text())['attempt'])
 compare(b,r,c,t,out)
