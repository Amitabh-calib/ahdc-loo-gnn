"""Run the real planner against deliberately sparse, valid and corrupt fixtures."""
from pathlib import Path
import sys,tempfile,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from study import plan,write,L
with tempfile.TemporaryDirectory() as t:
 d=Path(t)
 def table(name,rows):write(d/(name+'.csv'),rows)
 def run():
  plan(d,d)
  return json.loads((d/'Cohort.json').read_text())
 base=dict(event_ordinal=24,track_id=1)
 table('events',[dict(event_ordinal=i+1) for i in range(24)])
 table('normal_tracks',[base])
 hits=[dict(**base,source_sha256='x',hit_id=i,layer_code=i) for i in L]
 table('normal_hits',hits[:-1])
 table('observed_normal_status',[dict(base,finite_state='true',phase='DRIFT_COMPLETE',**{'pass':2})])
 fits=[dict(event_ordinal=24,parent_track_id=1,omitted_layer_code=i,status=1) for i in L]
 table('loo_fits',fits);table('seven',[])
 assert run()['readiness']=='no strict eight-hit parent'
 table('normal_hits',hits)
 table('seven',[dict(event_ordinal=24,parent=1,fit=f,status=1) for f in [-400]+[-a-i-1 for a in [100,300,400] for i in range(8)]])
 assert run()['readiness']=='ready'
 for bad in [fits[:-1],fits[:-1]+fits[:1],fits+fits[:1]]:
  table('loo_fits',bad)
  try:run()
  except ValueError as e:assert 'KF/LOO mismatch' in str(e)
  else:raise AssertionError('Invalid LOO rows accepted')
 print('PASS sparse and complete samples, missing, duplicate and extra omission detection')
