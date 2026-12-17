"""Descriptive comparisons with explicit event, track and hit matching."""
from __future__ import annotations
import csv,json,math,statistics
from collections import defaultdict,Counter
from pathlib import Path
from calibration import LAYERS,csv_rows

def number(row,key,default=float('nan')):
    try:return float(row[key])
    except (KeyError,ValueError,TypeError):return default
def finite(values):return [float(x) for x in values if math.isfinite(float(x))]
def stats(values):
    values=finite(values)
    if not values:return dict(n=0,mean=None,median=None,sd=None,rms=None)
    return dict(n=len(values),mean=statistics.mean(values),median=statistics.median(values),
                sd=statistics.stdev(values) if len(values)>1 else None,
                rms=math.sqrt(statistics.mean(x*x for x in values)))
def momentum(row):
    p=[number(row,k) for k in ('px_mev','py_mev','pz_mev')]
    return math.hypot(*p) if all(map(math.isfinite,p)) else float('nan')
def event_key(row):return int(row['event_ordinal'])
def track_key(row,parent=False):return event_key(row),int(row['parent_track_id' if parent else 'track_id'])
def hit_key(row):return event_key(row),int(row['hit_id'])
def optional(path):return csv_rows(path) if Path(path).exists() else []

def dataset(folder):
    folder=Path(folder)
    d={name:optional(folder/(name+'.csv')) for name in ('events','normal_tracks','normal_hits','loo_fits','loo_hits','observed_retained','seeds','seed_points','cycles','observed_fit_failures','observed_normal_status','native_pair_probes','native_pair_memberships')}
    if not (folder/'observed_normal_status.csv').is_file():
        raise ValueError('Ordinary-fit completion observations are required; finite bank values alone do not establish completion')
    d['events_by_id']={event_key(r):r for r in d['events']}
    if len(d['events_by_id'])!=len(d['events']):raise ValueError('Repeated event ordinal')
    d['tracks_by_id']={track_key(r):r for r in d['normal_tracks']}
    if len(d['tracks_by_id'])!=len(d['normal_tracks']):raise ValueError('Repeated ordinary track identity')
    completed={track_key(r) for r in d['observed_normal_status'] if int(r['pass'])==2
        and r['phase']=='DRIFT_COMPLETE' and str(r['finite_state']).lower()=='true'}
    state_fields=('x_mm','y_mm','z_mm','px_mev','py_mev','pz_mev')
    d['completed_normal_tracks']={key for key in completed if key in d['tracks_by_id']
        and all(math.isfinite(number(d['tracks_by_id'][key],field)) for field in state_fields)
        and momentum(d['tracks_by_id'][key])>0}
    d['analysis_tracks']=[r for r in d['normal_tracks'] if track_key(r) in d['completed_normal_tracks']]
    d['analysis_hits']=[r for r in d['normal_hits'] if track_key(r) in d['completed_normal_tracks']]
    raw_groups=defaultdict(list)
    for row in d['normal_hits']:raw_groups[hit_key(row)].append(row)
    d['hits_by_id']={key:rows[0] for key,rows in raw_groups.items() if len(rows)==1}
    d['all_associated_hit_identities']=set(raw_groups)
    d['ambiguous_raw_hit_identities']={key:rows for key,rows in raw_groups.items() if len(rows)>1}
    groups=defaultdict(list)
    for r in d['normal_hits']:groups[track_key(r)].append(r)
    d['hits_by_track']=groups
    d['strict_parents']={key for key,rows in groups.items() if len(rows)==8 and {int(r['layer_code']) for r in rows}==set(LAYERS)}
    successful=defaultdict(set)
    for r in d['loo_fits']:
        if int(r['status'])==1 and track_key(r,True) in d['strict_parents']:
            successful[track_key(r,True)].add(int(r['omitted_layer_code']))
    d['common_parents']={key for key,layers in successful.items() if layers==set(LAYERS) and key in d['completed_normal_tracks']
        and all(math.isfinite(number(h,'residual_mm')) for h in groups[key])}
    return d

def residual_by_layer(rows,column):
    return {str(layer):stats(number(r,column) for r in rows if int(r['layer_code'])==layer) for layer in LAYERS}

def pair_diagnostic(d):
    cases={}
    for r in d['native_pair_probes']:
        key=(*track_key(r,True),int(r['omitted_layer_code']))
        if key in cases:raise ValueError('Duplicate native pair probe case')
        cases[key]=r
    membership=defaultdict(lambda:defaultdict(set));layers={}
    for r in d['native_pair_memberships']:
        key=(*track_key(r,True),int(r['omitted_layer_code']))
        membership[key][int(r['accepted_cluster_index'])].add(int(r['hit_id']))
        layers[(*track_key(r,True),int(r['hit_id']))]=int(r['layer_code'])
    result={}
    for layer in LAYERS:
        before=[];after=[];unaffected=0;missing=0;unavailable=0
        for parent in sorted(d['strict_parents']):
            full=cases.get((*parent,0));omit=cases.get((*parent,layer))
            if full is None or omit is None or full['probe_status']!='OK' or omit['probe_status']!='OK':
                unavailable+=1;continue
            before.append(int(full['n_clusters']));after.append(int(omit['n_clusters']))
            remain={frozenset(ids) for ids in membership[(*parent,layer)].values()}
            for ids in membership[(*parent,0)].values():
                if not any(layers[(*parent,hit)]==layer for hit in ids):
                    unaffected+=1;missing+=frozenset(ids) not in remain
        result[str(layer)]=dict(paired_parents=len(before),unavailable_parents=unavailable,
            full_parent_clusters=stats(before),omitted_parent_clusters=stats(after),
            full_clusters_not_touching_omitted_layer=unaffected,
            such_clusters_missing_after_omission=missing)
    return dict(scope='Strict eight-hit parents, paired successful extra native conventional-finder probes',
        all_probe_cases=len(cases),all_failed_probe_cases=sum(r['probe_status']!='OK' for r in cases.values()),
        by_layer=result)

def summarize(baseline,candidate=None):
    b=baseline
    summary={
      'baseline':dict(events=len(b['events']),ordinary_tracks=len(b['normal_tracks']),
        finite_positive_momentum_tracks=sum(math.isfinite(momentum(r)) and momentum(r)>0 for r in b['normal_tracks']),
        completed_normal_tracks=len(b['completed_normal_tracks']),normal_tracks_without_verified_completion=len(b['normal_tracks'])-len(b['completed_normal_tracks']),
        associated_hits=len(b['normal_hits']),completed_fit_associated_hits=len(b['analysis_hits']),ambiguous_raw_hit_identities=len(b['ambiguous_raw_hit_identities']),finite_residuals=stats(number(r,'residual_mm') for r in b['analysis_hits']),
        strict_one_hit_per_layer_parents=len(b['strict_parents']),common_all_eight_successful_parents=len(b['common_parents']),
        loo_attempts=len(b['loo_fits']),loo_successes=sum(int(r['status'])==1 for r in b['loo_fits']),
        loo_status_counts=dict(Counter(r['status'] for r in b['loo_fits'])),
        residual_by_layer=residual_by_layer(b['analysis_hits'],'residual_mm')),
      'statistics_definitions':{
        'mean':'Signed arithmetic mean; center relative to zero.',
        'SD':'Sample standard deviation about the sample mean; distribution spread, not error on mean.',
        'RMS':'Square root of mean squared residual; measured relative to zero.',
        'dependence':'Several omitted-layer comparisons reuse the same parent track and physical hits. No independent-observation significance claim is made.',
        'normal_availability':'Only observed pass2 DRIFT_COMPLETE with finite stored state and positive momentum magnitude is eligible for ordinary residual/state comparisons. Later ATOF exceptions do not erase completed AHDC residual availability. This is an observed stage-completion marker, not a native Minuit validity flag.',
        'chi2':'Native stored reduced residual objective, normalized by retained AHDC-hit count minus3; external constraints and native limitations prevent treating this automatically as a textbook probability test.'}}
    failures={};mom={}
    for layer in LAYERS:
        rows=[r for r in b['loo_fits'] if int(r['omitted_layer_code'])==layer]
        failures[str(layer)]=dict(Counter(r['status'] for r in rows))
        changes=[]
        for r in rows:
            if int(r['status'])!=1:continue
            if track_key(r,True) not in b['completed_normal_tracks']:continue
            normal=b['tracks_by_id'].get(track_key(r,True))
            if normal is None:continue
            p0=momentum(normal);p1=momentum(r)
            if math.isfinite(p0) and p0>0 and math.isfinite(p1):changes.append(100*(p1/p0-1))
        mom[str(layer)]=stats(changes)
    summary['loo_status_by_layer']=failures;summary['loo_momentum_change_percent_by_layer']=mom
    summary['native_same_finder_pair_diagnostic']=pair_diagnostic(b)
    matrix={};counts={}
    for omit in LAYERS:
        for layer in LAYERS:
            pairs=[]
            if layer==omit:
                for r in b['loo_hits']:
                    if int(r['layer_code'])==layer and int(r['status'])==1 and track_key(r,True) in b['common_parents']:
                        pairs.append((number(r,'normal_residual_mm'),number(r,'residual_loo_mm')))
            else:
                for r in b['observed_retained']:
                    if int(r['omitted_layer_code'])==omit and int(r['layer_code'])==layer and track_key(r,True) in b['common_parents']:
                        pairs.append((number(r,'normal_residual_mm'),number(r,'loo_residual_mm')))
            pairs=[x for x in pairs if all(map(math.isfinite,x))]
            matrix[f'{omit}:{layer}']={'normal':stats(x[0] for x in pairs),'loo':stats(x[1] for x in pairs)}
            counts[f'{omit}:{layer}']=len(pairs)
    summary['common_parent_residual_matrix']=matrix
    summary['common_parent_matrix_counts']=counts
    early={}
    for bound in (10,20,30):
        rows=[r for r in b['loo_hits'] if int(r['status'])==1 and 0<=number(r,'time_ns')<bound]
        early[str(bound)]=dict(predictions=len(rows),calibrated_distance=stats(number(r,'doca_mm') for r in rows),
             loo_distance=stats(number(r,'predicted_doca_mm') for r in rows),
             normal_residual=stats(number(r,'normal_residual_mm') for r in rows if track_key(r,True) in b['completed_normal_tracks']),
             paired_with_completed_normal=sum(track_key(r,True) in b['completed_normal_tracks'] and math.isfinite(number(r,'normal_residual_mm')) for r in rows),
             loo_residual=stats(number(r,'residual_loo_mm') for r in rows),
             negative_calibrated_distances=sum(number(r,'doca_mm')<0 for r in rows),
             negative_predicted_distances=sum(number(r,'predicted_doca_mm')<0 for r in rows))
    summary['early_time_all_parent_all_layer']=early
    if candidate is None:
        summary['comparison_status']='NO_CANDIDATE_RECOOK';return summary
    c=candidate
    if b['events_by_id'].keys()!=c['events_by_id'].keys():raise ValueError('Old/new event inventories differ')
    for key,old in b['events_by_id'].items():
        new=c['events_by_id'][key]
        for field in ('source_sha256','run','event'):
            if old[field]!=new[field]:raise ValueError(f'Old/new source identity differs at{key}:{field}')
    common={key for key in set(b['hits_by_id'])&set(c['hits_by_id'])
            if track_key(b['hits_by_id'][key]) in b['completed_normal_tracks']
            and track_key(c['hits_by_id'][key]) in c['completed_normal_tracks']}
    paired=[]
    for key in sorted(common):
        x=b['hits_by_id'][key];y=c['hits_by_id'][key]
        for field in ('layer_code','wire'):
            if x[field]!=y[field]:raise ValueError(f'Old/new raw hit identity differs at{key}:{field}')
        tx=number(x,'time_ns');ty=number(y,'time_ns')
        if tx!=ty and not (math.isnan(tx) and math.isnan(ty)):
            raise ValueError(f'Drift time changed although onlyT2Dshouldchange:{key}')
        a=number(x,'residual_mm');v=number(y,'residual_mm')
        if math.isfinite(a) and math.isfinite(v):paired.append(dict(x,old_residual_mm=a,new_residual_mm=v))
    def membership(d):
        result=defaultdict(list)
        for key,rows in d['hits_by_track'].items():
            if rows:result[(key[0],tuple(sorted(int(r['hit_id']) for r in rows)))].append(key)
        return result
    bm=membership(b);cm=membership(c);trackpairs=[];ambiguous=0
    for key in sorted(set(bm)&set(cm)):
        if len(bm[key])!=1 or len(cm[key])!=1:ambiguous+=1;continue
        if bm[key][0] not in b['completed_normal_tracks'] or cm[key][0] not in c['completed_normal_tracks']:continue
        x=b['tracks_by_id'].get(bm[key][0]);y=c['tracks_by_id'].get(cm[key][0])
        if x is None or y is None:continue
        p0=momentum(x);p1=momentum(y)
        if math.isfinite(p0) and p0>0 and math.isfinite(p1):
            trackpairs.append(dict(event_ordinal=key[0],old_track_id=bm[key][0][1],new_track_id=cm[key][0][1],
                         old_p_mev=p0,new_p_mev=p1,change_percent=100*(p1/p0-1),hit_count=len(key[1])))
    summary['candidate']=dict(events=len(c['events']),ordinary_tracks=len(c['normal_tracks']),
       finite_positive_momentum_tracks=sum(math.isfinite(momentum(r)) and momentum(r)>0 for r in c['normal_tracks']),
       completed_normal_tracks=len(c['completed_normal_tracks']),normal_tracks_without_verified_completion=len(c['normal_tracks'])-len(c['completed_normal_tracks']),
       associated_hits=len(c['normal_hits']),completed_fit_associated_hits=len(c['analysis_hits']),ambiguous_raw_hit_identities=len(c['ambiguous_raw_hit_identities']),finite_residuals=stats(number(r,'residual_mm') for r in c['analysis_hits']),
       residual_by_layer=residual_by_layer(c['analysis_hits'],'residual_mm'))
    summary['paired']=dict(raw_hit_pairs=len(common),finite_residual_pairs=len(paired),
         old=stats(r['old_residual_mm'] for r in paired),new=stats(r['new_residual_mm'] for r in paired),
         old_by_layer=residual_by_layer(paired,'old_residual_mm'),new_by_layer=residual_by_layer(paired,'new_residual_mm'),
         newly_available_associated_raw_hits=len(c['all_associated_hit_identities']-b['all_associated_hit_identities']),
         lost_associated_raw_hits=len(b['all_associated_hit_identities']-c['all_associated_hit_identities']),
         newly_uniquely_matchable_raw_hits=len(set(c['hits_by_id'])-set(b['hits_by_id'])),
         no_longer_uniquely_matchable_raw_hits=len(set(b['hits_by_id'])-set(c['hits_by_id'])),
         exact_membership_track_pairs=len(trackpairs),ambiguous_track_memberships=ambiguous,
         momentum_change_percent=stats(r['change_percent'] for r in trackpairs),
         track_matching='Same source event plus exact retained raw-hit-IDset; never track IDalone across recooks',
         hit_matching='Same source event and raw hit ID; ambiguous multiple associations are counted and excluded from paired comparisons, not from reconstruction')
    summary['comparison_status']='MATCHED_SOURCE_OLD_VS_NEW_NORMAL_RECONSTRUCTION'
    summary['_paired_hits']=paired;summary['_paired_tracks']=trackpairs
    return summary

def write_summary(summary,path):
    Path(path).write_text(json.dumps({k:v for k,v in summary.items() if not k.startswith('_')},indent=2,allow_nan=False)+'\n')
