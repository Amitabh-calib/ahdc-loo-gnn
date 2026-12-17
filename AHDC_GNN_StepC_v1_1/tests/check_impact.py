import sys,tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from impact import compare,write
from study import L
with tempfile.TemporaryDirectory() as d:
 p=Path(d);q=p/'new';q.mkdir()
 for u,t in [(p,1),(q,9)]:
  write(u/'events.csv',[dict(event_ordinal=1,source_sha256='x')])
  hits=[dict(event_ordinal=1,source_sha256='x',track_id=t,hit_id=j,layer_code=j,wire=2,time_ns=1,doca_mm=3,adc=4,time_over_threshold_ns=6) for j in L]
  write(u/'normal_hits.csv',hits)
  write(u/'Attempts.csv',[dict(ordinal=1,source='x',parent=t,omit=j,arm=a,status='exact',paired=1,flip=int(t==1),max_sep=120 if t==1 else 20) for j in L for a in 'BCFGN'])
 compare(p,p,q,q,p)
 assert 'Resolved 8, new 0' in (p/'Impact.txt').read_text()
 hits[0]['wire']=3;write(q/'normal_hits.csv',hits);compare(p,p,q,q,p)
 assert 'Unique common parents 0' in (p/'Impact.txt').read_text()
print('PASS changed ID matched, changed wire excluded')
