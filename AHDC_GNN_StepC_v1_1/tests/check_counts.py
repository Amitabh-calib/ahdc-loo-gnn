"""Exercise real driver stage dispatch and comparison with simulated Java receipts."""
import tempfile,sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import driver,impact
impact.inputs=lambda root:None
class Test(driver.Study):
 def validate_external_pins(self):return {}
 def stub(self,p,*args): (p/'dummy').write_text('test')
 preflight=baseline_readback=stub
 def compile(self,p):
  (p/'regression').mkdir();(p/'regression/native_validation_receipt.json').write_text('{}');(p/'Energy.log').write_text('fixture')
 def reconstruction(self,p,loo,obs,n,db,k,mask=0,plan=None):
  driver.save(p/'receipt.json',dict(status='COMPLETE_VERIFIED',events=n,raw_output_events_reopened_and_hash_compared=n))
 def native(self,mode,cfg,out):
  assert mode=='compare'
  label=out.parent.name
  assert cfg['events']==(24 if label.startswith('Pilot_') else 128 if label.startswith('Pilot128_') else 512 if label.startswith('Pilot512_') else 4830)
  assert cfg['ignore_loo']==label.endswith('NormalEquality')
  self.calls.append(cfg['events'])
  driver.save(out/'comparison.json',dict(status='PASS',events_compared=cfg['events']-self.short,ignore_loo=cfg['ignore_loo']))
 def run_process(self,cmd,log):
  if 'plan' in cmd:
   n={'Pilot':24,'Pilot128':128,'Pilot512':512,'Full':4830}[log.parent.parent.name.split('_')[0]]
   driver.save(log.parent/'Cohort.json',dict(records=n,readiness='ready' if n>=512 else 'no strict eight-hit parent'))
  else:
   for name in (['Impact.txt'] if log.name=='Impact.log' else ['StepC.pdf','Summary.txt']):(log.parent/name).write_text('stub')
with tempfile.TemporaryDirectory() as s:
 path=driver.PACK/'configuration.json'
 c=json.loads(path.read_text());c['run_root']=s
 f=Test(c,path);f.calls=[];f.short=0
 assert f.execute()==0 and f.calls==[24]*2+[128]*2+[512]*5+[4830]*10
 f.calls=[];assert f.execute()==0 and not f.calls
 base=f.work/'stages'
 x=base/'Pilot_Normal/attempt_001'
 y=base/'Pilot_LOO/attempt_001'
 z=base/'Pilot_NormalEquality/attempt_002'
 z.mkdir()
 f.short=1
 for n in (4830,24):
  try:f.compare(z,x,y,True,n)
  except RuntimeError as e:assert ('Expected 4830' if n==4830 else 'Wrong comparison scope') in str(e)
  else:raise AssertionError('Incorrect scope accepted')
 print('PASS 24 to 128 to 512 pilot escalation, 5 final pilot and 10 full comparisons, repeat dispatch, mismatched inputs and short result rejected')
