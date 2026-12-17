"""Numerical audit and case management. Fits run only in native Java."""
import json,csv,math,zipfile,hashlib,os
from pathlib import Path
import numpy as np
from analysis.calibration import PARAMS,LAYERS,read_table,write_table,digest,csv_rows,prepare_medians,native_t2d
CASES=[(f'F{n}_{b}ns',n,b) for b in (10,5) for n in (9,5,4,2)]
def get(p):return json.loads(p.read_text())
def put(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def ensure(ok,msg):
    if not ok:raise ValueError(msg)
def restore(zpath,out,c):
    ensure(digest(zpath)==c['archive_sha256'],'Unexpected V2.1 results archive')
    out.mkdir(exist_ok=True,parents=True)
    with zipfile.ZipFile(zpath) as z:
        inventory=json.loads(z.read('RESULTS_MANIFEST.json'))
        for name in z.namelist():
            if not name.startswith(('08_Fresh_Baseline_LOO/','09_Native_T2D_Fit/','05_LOO_Invariance/','07_Observer_Invariance/')) or name.endswith('CHECKPOINT.json'):continue
            if name.endswith(('cycles.csv','seed_points.csv','all_ahdc_hits.csv')):continue
            data=z.read(name)
            ensure(hashlib.sha256(data).hexdigest()==inventory[name]['sha256'],name)
            dest=out/name;dest.parent.mkdir(exist_ok=True,parents=True);dest.write_bytes(data)
    base=out/'08_Fresh_Baseline_LOO'
    receipt=get(base/'receipt.json')
    ensure(receipt['events']==4830 and receipt['source_file_sha256']==c['input']['sha256'] and receipt['db_sha256']==c['database']['sha256'],'Source identity mismatch')
    for d in out.glob('0[57]_*'):
        v=get(d/'comparison.json');ensure(v['status']=='PASS' and v['events_compared']==100,'Control failure')
    for b in (10,5):
        f=out/f'Medians_{b}.csv'
        r=prepare_medians(base/'loo_hits.csv',f,dict(c['fit'],bin_width_ns=b))
        ensure(r['points']=={10:271,5:533}[b] and r['predictions']==13613,'Prediction count mismatch')
        r['statistic']=f'{b} ns medians. Last bin includes 340 ns. Quantiles measure spread.'
        put(out/f'Bins_{b}.json',r)
        if b==10:
            old=csv_rows(out/'09_Native_T2D_Fit'/'Median_Points.csv');new=csv_rows(f)
            ensure(len(old)==len(new)==271 and all(all(math.isclose(float(a[k]),float(d[k]),abs_tol=1e-12,rel_tol=1e-12) for k in a) for a,d in zip(old,new)),'Median replay mismatch')
    return base
def curve(t,p):
    a,b,c,d,e,f,x,w,y,z=p
    with np.errstate(over='ignore',invalid='ignore',divide='ignore'):
        def sig(t):
            v=np.exp(-np.abs(t));return np.where(t>=0,1/(1+v),v/(1+v))
        u=sig((t-x)/w);v=sig((t-y)/z)
        A=a+b*t;B=c+d*t;C=e+f*t
        return A*(1-u)+u*B*(1-v)+v*C,b*(1-u)+u*d*(1-v)+v*f+u*(1-u)/w*(B*(1-v)-A)+v*(1-v)/z*(C-u*B)
def inspect(p):
    q={'accepted':False,'reasons':[]}
    if len(p)!=10 or any(x is None or not math.isfinite(x) for x in p) or p[7]==0 or p[9]==0:
        q['reasons'].append('undefined function');return q
    if p[7]<=0 or p[9]!=10:q['reasons'].append('width')
    t=np.linspace(0,340,340001)
    for x,w in ((p[6],p[7]),(p[8],p[9])):
        if x+w==x:q['reasons'].append('unresolved transition')
        more=x+w*np.linspace(-40,40,8001);t=np.union1d(t,more[(more>=0)&(more<=340)])
    y,d=curve(t,p)
    if not (np.isfinite(y).all() and np.isfinite(d).all()):q['reasons'].append('nonfinite curve');return q
    neg=np.where(d<0)[0];spans=[]
    if len(neg):
        q['reasons'].append('decreasing')
        spans=[[float(t[g[0]]),float(t[g[-1]])] for g in np.split(neg,np.where(np.diff(neg)>1)[0]+1)]
    q.update(accepted=not q['reasons'],d0=float(y[0]),d340=float(y[-1]),minimum=float(y.min()),maximum=float(y.max()),min_slope=float(d.min()),declines=spans)
    return q
def audit(result,points,n,table):
    info={};values={};base={k[1]:v[:10] for k,v in table}
    ensure(not result['input_errors'] and [x['layer'] for x in result['layers']]==list(LAYERS),'Native input or layer error')
    for r in result['layers']:
        l=r['layer'];params=r['parameters'];p=[params.get(k,{}).get('value') for k in PARAMS]
        qc=inspect(p);errors=[k for k,v in params.items() if v['free'] and (v['error'] is None or v['error']<0)]
        rows=[d for d in points if int(d['layer'])==l]
        ok=r['native_isFitValid'] is True and r['status']=='NATIVE_VALID_REQUIRES_CURVE_QC' and not errors and qc['accepted']
        if len(params)==10 and all(x is not None for x in p) and p[7] and p[9]:
            ensure(sum(v['free'] for v in params.values())==n,'Free parameter count')
            ensure(all(params[k]['free'] or p[i]==base[l][i] for i,k in enumerate(PARAMS)),'Fixed parameter drift')
            obj=sum((native_t2d(float(v['time_ns']),p)-float(v['median_mm']))**2 for v in rows)
            returned=r.get('objective_at_returned_parameters_mm2')
            if returned is None or not math.isclose(obj,returned,rel_tol=1e-7,abs_tol=1e-9):
                ok=False;qc['reasons'].append('objective mismatch')
        else:ok=False
        if ok:values[l]=(p,r)
        info[str(l)]=dict(native=r['native_isFitValid'],helper=r['status'],helper_reasons=r['reasons'],bad_errors=errors,shape=qc,parameters=p,eligible=ok,points=len(rows))
    return info,values
def runfit(s,out,n,b,inputs):
    cp=os.pathsep.join([str(s.build/'plain'),*s.jars()])
    points=inputs/f'Medians_{b}.csv';table=s.root/s.c['baseline_table']['path']
    s.run_process(['java','-cp',cp,'NativeT2DFit',points,table,out/'Native.json',b,n],out/'Fit.log',accepted=(0,2))
    raw=get(out/'Native.json')
    ensure(raw['points_sha256']==digest(points) and raw['baseline_sha256']==digest(table),'Fit input hash mismatch')
    rows=read_table(table)
    info,values=audit(raw,csv_rows(points),n,rows)
    ensure(all(v['helper'] not in ('INPUT_REJECTED','FIT_EXCEPTION') for v in info.values()),'See Native.json for fit execution errors')
    if n==9 and b==10:
        ref=get(inputs/'09_Native_T2D_Fit'/'Native_Fit_Status.json')
        replay={}
        for new,old in zip(raw['layers'],ref['layers']):
            replay[str(old['layer'])]=dict(flag_match=new['native_isFitValid']==old['native_isFitValid'],coefficients_match=all(math.isclose(new['parameters'][k]['value'],old['parameters'][k]['value'],rel_tol=1e-7,abs_tol=1e-9) if new['parameters'].get(k,{}).get('value') is not None and old['parameters'].get(k,{}).get('value') is not None else False for k in PARAMS))
        put(out/'Replay.json',replay)
    put(out/'Audit.json',info)
    if len(values)==8:
        new=[]
        for key,data in rows:
            p,r=values[key[1]];v=data.copy();v[:10]=p
            v[15]=r['objective_at_returned_parameters_mm2']/r['expected_NDF'];new.append((key,v))
        write_table(out/'Candidate_T2D.tsv',new)
        ensure(read_table(out/'Candidate_T2D.tsv')==new,'TSV readback')
    s.log(f'{n} free / {b} ns | native VALID {sum(i["native"] is True for i in info.values())}/8 | eligible {len(values)}/8')
