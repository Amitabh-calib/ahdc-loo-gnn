"""New reporting/installation glue; the fitted function is the native HitReader T2D.

No trajectory, seeding, propagation, waveform or hit-selection change is made here.
"""
from __future__ import annotations
import csv
import hashlib
import json
import math
import shutil
from collections import defaultdict
from datetime import datetime
from pathlib import Path

LAYERS = (11, 21, 22, 31, 32, 41, 42, 51)
WIRE_COUNTS = {11:47,21:56,22:56,31:72,32:72,41:87,42:87,51:99}
PARAMS = ('p1_int','p1_slope','p2_int','p2_slope','p3_int','p3_slope',
          't1_x0','t1_width','t2_x0','t2_width')
TABLE_PATH = '/calibration/alert/ahdc/time_to_distance_wire'

def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(4*1024*1024),b''): h.update(block)
    return h.hexdigest()

COLUMNS=('sector','layer','component',*PARAMS,'z0','z1','z2','extra1','extra2','chi2ndf')

def read_table(path):
    rows=[]
    seen=set()
    header=False
    for lineno,line in enumerate(Path(path).read_text(encoding='utf-8-sig').splitlines(),1):
        line=line.strip()
        comment=line.startswith('#')
        line=line.lstrip('#').split('#',1)[0].strip()
        if not line: continue
        fields=line.replace(',',' ').split()
        if fields[0].casefold()=='sector':
            if header or rows or tuple(x.casefold() for x in fields)!=COLUMNS:
                raise ValueError(f'{path}:{lineno}: unexpected T2D header or column order: {line}')
            header=True
            continue
        if comment:continue
        if len(fields)!=19:raise ValueError(f'{path}:{lineno}: expected 19 values, found {len(fields)}')
        try:
            key=tuple(int(x) for x in fields[:3])
            data=list(map(float,fields[3:]))
        except ValueError as exc: raise ValueError(f'{path}:{lineno}: {exc}') from exc
        if key in seen:raise ValueError(f'{path}:{lineno}: duplicate wire {key}')
        seen.add(key)
        if not all(math.isfinite(x) for x in data):
            raise ValueError(f'Nonfinite calibration row {key}')
        rows.append((key,data))
    expected={(1,layer,wire) for layer in LAYERS for wire in range(1,WIRE_COUNTS[layer]+1)}
    keys=[x[0] for x in rows]
    if set(keys)!=expected or len(keys)!=len(set(keys)):
        raise ValueError('T2D table must contain exactly the576distinct native wire identities')
    return sorted(rows)

def write_table(path,rows):
    with Path(path).open('w') as f:
        f.write('# sector layer component p1_int p1_slope p2_int p2_slope p3_int p3_slope t1_x0 t1_width t2_x0 t2_width z0 z1 z2 extra1 extra2 chi2ndf\n')
        for key,values in rows:
            f.write(' '.join(map(str,key))+' '+' '.join(format(v,'.17g') for v in values)+'\n')

def logistic(x):
    if x>=0:
        e=math.exp(-x); return 1/(1+e)
    e=math.exp(x); return e/(1+e)

def native_t2d(t,p):
    # Exact native blend. In particular the final term is t2*p3, not t1*t2*p3.
    if p[7]==0 or p[9]==0: return float('nan')
    u=logistic((t-p[6])/p[7]); v=logistic((t-p[8])/p[9])
    a=p[0]+p[1]*t; b=p[2]+p[3]*t; c=p[4]+p[5]*t
    return a*(1-u)+u*b*(1-v)+v*c

def native_derivative(t,p):
    u=logistic((t-p[6])/p[7]); v=logistic((t-p[8])/p[9])
    du=u*(1-u)/p[7]; dv=v*(1-v)/p[9]
    a=p[0]+p[1]*t; b=p[2]+p[3]*t; c=p[4]+p[5]*t
    return p[1]*(1-u)-a*du+du*b*(1-v)+u*p[3]*(1-v)-u*b*dv+dv*c+v*p[5]

def csv_rows(path):
    with Path(path).open(newline='') as f: return list(csv.DictReader(f))

def prepare_medians(loo_hits,output,config):
    import numpy as np
    bins=defaultdict(list)
    excluded=defaultdict(int)
    seen=set()
    for row in csv_rows(loo_hits):
        key=(row['event_ordinal'],row['fit_id'],row['hit_id'])
        if key in seen: raise ValueError(f'Duplicate exported LOO hit identity {key}')
        seen.add(key)
        if int(row['status'])!=1:
            excluded['unavailable_fit']+=1; continue
        t=float(row['time_ns']); d=float(row['predicted_doca_mm'])
        layer=int(row['layer_code'])
        if not math.isfinite(t) or not math.isfinite(d):
            excluded['nonfinite']+=1; continue
        if layer not in LAYERS: raise ValueError(f'Unknown physical layer {layer}')
        if not config['time_min_ns']<=t<=config['time_max_ns']:
            excluded['outside_time_range']+=1; continue
        last_bin=int(round((config['time_max_ns']-config['time_min_ns'])/config['bin_width_ns']))-1
        b=min(last_bin,int((t-config['time_min_ns'])/config['bin_width_ns']))
        bins[(layer,b)].append(d)
    output=Path(output); output.parent.mkdir(parents=True,exist_ok=True)
    with output.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['layer','time_ns','median_mm','count','q16_mm','q84_mm'])
        w.writeheader()
        for (layer,b),values in sorted(bins.items()):
            q=np.quantile(values,[.16,.5,.84],method='linear')
            w.writerow(dict(layer=layer,time_ns=config['time_min_ns']+(b+.5)*config['bin_width_ns'],median_mm=q[1],count=len(values),q16_mm=q[0],q84_mm=q[2]))
    return dict(points=len(bins),predictions=sum(map(len,bins.values())),excluded=dict(excluded),
                statistic='10ns-bin median; final330–340ns bin includes340ns;16–84% describes hit spread, not median uncertainty',
                selection='All finite status1 omitted-hit predictions; no230-parent common-success restriction',
                native_fit_weights='W: equal point weights')

def check_curve(parameters,config):
    import numpy as np
    p=list(parameters)
    reasons=[]
    if len(p)!=10 or not all(math.isfinite(x) for x in p):
        return dict(accepted=False,reasons=['nonfinite_or_wrong_parameter_count'])
    if p[7]<=0 or p[9]!=10:
        return dict(accepted=False,reasons=['require_positive_t1_width_and_t2_width10ns'])
    lo=config['time_min_ns'];hi=config['time_max_ns']
    times=np.linspace(lo,hi,int(round((hi-lo)/config['monotonic_check_step_ns']))+1)
    # Resolve narrow logistic transitions as well as the uniform overview grid.
    # This adds validation points only; it neither smooths nor alters a fit.
    for center,width in ((p[6],p[7]),(p[8],p[9])):
        if center+width==center:
            return dict(accepted=False,reasons=['transition_width_unresolved_at_floating_precision'])
        extra=center+width*np.linspace(-40,40,8001)
        times=np.union1d(times,extra[(extra>=lo)&(extra<=hi)])
    values=np.array([native_t2d(float(t),p) for t in times])
    derivatives=np.array([native_derivative(float(t),p) for t in times])
    if not np.isfinite(values).all() or not np.isfinite(derivatives).all(): reasons.append('nonfinite_curve')
    # Numerical sampling is reported as such; it is not a proof over the continuum.
    if np.any(derivatives<0): reasons.append('negative_derivative_on_validation_grid')
    def serializable(value):return float(value) if math.isfinite(float(value)) else None
    return dict(accepted=not reasons,reasons=reasons,min_distance_mm=serializable(np.min(values)),
                max_distance_mm=serializable(np.max(values)),min_derivative_mm_per_ns=serializable(np.min(derivatives)),
                grid_step_ns=config['monotonic_check_step_ns'],grid_points=len(times),
                additional_grid='8001 scaled samples within40widths of each logistic transition',
                d0_mm=serializable(native_t2d(0,p)),d340_mm=serializable(native_t2d(340,p)),
                endpoint_note='No forced zero, clamp, or invented endpoint condition',
                continuity='Native analytic form is continuous for finite nonzero transition widths',
                monotonicity_note='Derivative sampled on stated grid; not an interval-arithmetic proof')

def install_private_database(source,destination,candidate_table,config):
    """Use the official CCDB provider on a new local SQLite copy only."""
    import ccdb
    from ccdb.errors import UserNotFoundError
    source=Path(source).resolve(); destination=Path(destination).resolve()
    if destination.exists() or destination==source:
        raise ValueError('Candidate database must be a new private path')
    if destination.suffix!='.sqlite': raise ValueError('Only a private SQLite file is allowed')
    rows=read_table(candidate_table)
    destination.parent.mkdir(parents=True,exist_ok=True)
    source_hash=digest(source)
    shutil.copyfile(source,destination)
    provider=ccdb.AlchemyProvider()
    provider.connect('sqlite:///'+str(destination))
    try:
        # The identity is used only inside this new private database; no central DB connection exists.
        username='amitabh'
        try: provider.get_user(username)
        except UserNotFoundError:
            provider.create_user(username,user_info='Local private AHDC follow-up calibration study')
        provider.authentication.current_user_name=username
        when=datetime.strptime(config['ahdc_timestamp'],'%m/%d/%Y-%H:%M:%S')
        before=provider.get_assignment(TABLE_PATH,config['run'],config['variation'],when)
        data=[[str(v) for v in key]+[format(v,'.17g') for v in values] for key,values in rows]
        # Official SQLAlchemy context prevents a relationship lookup from
        # flushing the CCDB client's still-being-filled ConstantSet prematurely.
        # The unchanged CCDB method performs its own commit after filling data.
        with provider.session.no_autoflush:
            assignment=provider.create_assignment(data=data,path=TABLE_PATH,min_run=config['run'],
                        max_run=config['run'],variation_name=config['variation'],
                        comment='Private fresh LOO T2D follow-up; native function; equal-weight median fit; no reconstruction code fixes')
        # Official CCDB copy example preserves created because it is part of lookup selection.
        assignment.created=before.created
        provider.update_assignment(assignment)
        selected=provider.get_assignment(TABLE_PATH,config['run'],config['variation'],when)
        if selected.id!=assignment.id:
            raise RuntimeError('Candidate assignment is not effective at the exact runtime timestamp')
        actual=[[float(v) for v in row] for row in selected.constant_set.data_table]
        expected=[[float(v) for v in row] for row in data]
        if actual!=expected: raise RuntimeError('CCDB provider candidate readback differs')
        receipt=dict(status='PRIVATE_CCDB_PROVIDER_READBACK_PASS',source_sha256=source_hash,
                    source_assignment=before.id,candidate_assignment=assignment.id,
                    created=str(assignment.created),run=config['run'],variation=config['variation'],
                    timestamp=config['ahdc_timestamp'],rows=len(rows),
                    required_next_check='Fresh Java native effective-table readback before candidate recook')
    finally:
        provider.disconnect()
    receipt['output_sha256']=digest(destination)
    if digest(source)!=source_hash: raise RuntimeError('Original calibration database changed')
    return receipt
