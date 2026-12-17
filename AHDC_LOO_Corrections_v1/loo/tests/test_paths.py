"""Synthetic bookkeeping checks only. No detector data or results are supplied."""
import sys,tempfile,struct
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis'))
from paths import *
with tempfile.TemporaryDirectory() as root:
    p=Path(root)
    k=dict(event_ordinal=236,event=510,source_sha256='fixture')
    def vec(r):return dict(zip('x_mm y_mm z_mm px_mev py_mev pz_mev'.split(),r))
    a=np.array([.3,.1,5.5,-179.9,491.8,-407.3])
    b=np.array([0.,0.,-102.,-60.,227.,324.])
    write(p/'normal_tracks.csv',[dict(**k,track_id=1,**vec(a))])
    write(p/'observed_normal_status.csv',[dict(k,track_id=1,phase='DRIFT_COMPLETE',finite_state='true',**{'pass':2})])
    write(p/'normal_hits.csv',[dict(k,track_id=1,layer_code=l,wire=l,hit_id=l,residual_mm=0) for l in LAYERS])
    write(p/'loo_fits.csv',[dict(k,parent_track_id=1,fit_id=42,status=1,omitted_layer_code=11,**vec(b))])
    write(p/'observed_retained.csv',[dict(k,parent_track_id=1,hit_id=l,fit_id=42,loo_residual_mm=0) for l in LAYERS[1:]])
    write(p/'loo_hits.csv',[dict(k,parent_track_id=1,hit_id=11,fit_id=42,residual_loo_mm=0)])
    data=[]
    with (p/'steps.bin').open('wb') as f:
        for role,layers,y in [('normal',LAYERS,a),('retained',LAYERS[1:],b),('probe',[11],b)]:
            for l in layers:
                z=np.array([float(l),l*.1,-l if role=='normal' else l,2,3,4])
                data.append(dict(k,kind=role,fit=0 if role=='normal' else 42,parent=1,hit=l,layer=l,wire=l,ax=l+1,ay=l*.1,az=-200,bx=l+1,by=l*.1,bz=200,doca=1,pred=1,reached='true',**{'pass':2}))
                f.write(struct.pack('>i12d',2,*y,*z));y=z
    write(p/'paths.csv',data)
    draw(p,p)
    assert (p/'KF_Paths.pdf').stat().st_size>10000
    assert len(list(rows(p/'wire_comparison.csv')))==8
    assert len(list(rows(p/'display_steps.csv')))==32
    data[-1]['wire']=987
    write(p/'paths.csv',data)
    try:collect(p)
    except ValueError as e:assert 'wire identity mismatch' in str(e)
    else:raise AssertionError('Bad hit passed')
    print('PASS binary readback, event matching, eight wires, omitted probe, PDF and deliberate mismatch')
