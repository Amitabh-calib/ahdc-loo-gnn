import sys,csv
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'analysis'))
from compute import dataset,summarize,write_summary
old,new,out=map(Path,sys.argv[1:])
a=dataset(old);b=dataset(new)
if len(a['events'])!=4830 or len(b['events'])!=4830:raise ValueError('Incomplete records')
s=summarize(a,b)
write_summary(s,out/'Comparison.json')
for name,key in [('Hits','_paired_hits'),('Tracks','_paired_tracks')]:
    rows=s[key]
    if rows:
        with (out/('Matched_'+name+'.csv')).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
print(s['comparison_status'])
