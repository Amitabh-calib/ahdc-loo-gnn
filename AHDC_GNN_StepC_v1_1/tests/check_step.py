"""Synthetic matching and trajectory checks only."""
import sys,tempfile,struct
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from study import match,path,verify
import numpy as np
goal=[(str(i),'21','1','5','6','7','8') for i in range(7)]
assert match(goal,{99:goal[::-1]})==('exact',99)
assert match(goal,{1:goal,2:goal})==('ambiguous',None)
assert match(goal,{1:goal[:-1]})==('partial',1)
assert match(goal,{1:goal[:-1],2:goal[1:]})==('multiple_partial',None)
for j in range(7):
 changed=list(goal);v=list(changed[0]);v[j]='other';changed[0]=tuple(v)
 assert match(goal,{1:changed})==('other',None)
assert match(goal,{})==('no_track',None)
with tempfile.TemporaryDirectory() as s:
 d=Path(s);a=np.arange(48,dtype='>f8').reshape(8,6);rs=[]
 with (d/'steps.bin').open('wb') as f:
  for i in range(7):
   rs.append((f.tell(),2,dict(hit=i,layer=i,wire=i,reached='true',doca='2',pred='1.5')))
   f.write(a[i:i+2].tobytes())
 assert len(path(d,rs,a[0])[1])==7
 assert path(d,rs[1:],a[0]) is None
 assert path(d,rs,a[0]+1) is None
 rs[2][2]['reached']='false'
 assert path(d,rs,a[0]) is None
print('PASS membership, seven-state continuity, mismatch and missing minimum')
