#!/usr/bin/env python3
"""Generate the pinned overlay with private all-hit and single-omission controls.
All edits must reverse to the original source. Published banks are compared separately.
"""
import argparse
import hashlib
import json
from pathlib import Path

PREFIX='reconstruction/alert/src/main/java/'
PINS={
 'org/jlab/rec/ahdc/KalmanFilter/Propagator.java':'b7cd91f11b72065369f6356f3821bcdf2ee574d9cd781655e61bd9f874ca32f2',
 'org/jlab/service/alert/ALERTEngine.java':'fe82001de3f27e8f5088193d16a367be3cb8dd6cf18424ad1b181ae3aee0bdc0',
 'org/jlab/rec/ahdc/KalmanFilter/LeaveOneLayerOutFitter.java':'09f8b83b879739367e4688a84c110a0e5808f0505d28fa5b2a00039cd71078fd',
 'org/jlab/rec/ahdc/HelixFit/HelixFitJava.java':'9ba4f3dcb510e4e8c0c0fe8e3c4d2717ef05803099d2ff1fbc0cda24f6a5dcba',
 'org/jlab/rec/ahdc/KalmanFilter/KalmanFilter.java':'21f965b91a48ff64fe5f634aae274e542c55b423b986adc89e5735ba62d71cb4',
}
OB='org.jlab.ahdc.followup.TraceObserver.'
def sha(b):return hashlib.sha256(b).hexdigest()
def generate(source_root,output_root):
    output_root.mkdir(parents=True,exist_ok=False)
    manifest=[]
    for rel,expected in PINS.items():
        source=source_root/PREFIX/rel
        original=source.read_bytes()
        if sha(original)!=expected:raise RuntimeError('Source SHA256 mismatch: '+str(source))
        s=original.decode('utf-8');edits=[]
        def edit(old,new,label):
            nonlocal s
            if s.count(old)!=1:raise RuntimeError(f'{rel}: {label} anchor is not unique: {s.count(old)}')
            s=s.replace(old,new,1);edits.append({'label':label,'old':old,'new':new})
        def after(anchor,call,label):
            block='\n// BEGIN AHDC_FOLLOWUP_OBSERVER '+label+'\n'+call+'\n// END AHDC_FOLLOWUP_OBSERVER '+label+'\n'
            edit(anchor,anchor+block,label)
        if rel.endswith('/Propagator.java'):
            pl='org.jlab.ahdc.followup.PathLog.'
            after('boolean reachedMinimum = false;',pl+'start(stepper.y);','central')
            after('RK4.doOneStep(stepper);',pl+'step(stepper.y);','step')
            after('stepper.copyContent(prev_prev_stepper);',pl+'back(true);','rollback2')
            a='\tstepper.copyContent(prev_stepper);'
            assert s.count(a)==3
            b=a+pl+'back(false);'
            s=s.replace(a,b);edits.append(dict(old=a,new=b,count=3,label='rollback'))
            a='if (requireClosestApproach && !reachedMinimum)'
            edit(a,pl+'stop(reachedMinimum);'+a,'stop')
        elif rel.endswith('ALERTEngine.java'):
            a='KF.set_Niter(15);\n        KF.propagation(AHDC_tracks, magfield, IsMC);'
            after(a,"""if(!org.jlab.ahdc.followup.TraceObserver.hidden.isEmpty()){
                LeaveOneLayerOutFitter observerProbe=new LeaveOneLayerOutFitter(proton,40);
                for(double[] m:org.jlab.ahdc.followup.TraceObserver.hidden){
                    Hit held=new Hit((int)m[0],(int)m[1],(int)m[2],(int)m[3],m[4],(int)m[5],m[6]);
                    held.setWirePosition(AHDC);held.setADC((int)m[5]);held.setToT(m[7]);
                    for(Track t:AHDC_tracks)observerProbe.auditPrediction(t,held.copyForFit(),magfield);
                }
            }""",'post_only')
            after('boolean IsVertexDefined = false;',OB+'particles("engine",event);','electron_input')
            after('HelixFitJava h = new HelixFitJava();',OB+'beginNormalSeed(track);','normal_seed_context')
            old='h.helix_fit_with_doca_selection(docaClusters, 1)'
            new='/* AHDC_FOLLOWUP_OBSERVER normal_seed_identity BEGIN */ '+OB+'normalSeedResult('+old+', track, docaClusters) /* AHDC_FOLLOWUP_OBSERVER normal_seed_identity END */'
            edit(old,new,'normal_seed_identity')
        elif rel.endswith('LeaveOneLayerOutFitter.java'):
            a='public final class LeaveOneLayerOutFitter {'
            after(a,"""public void auditPrediction(Track track,Hit held,double field){
                try{
                    requireProbeHit(held);
                    KFitter f=newFitter(state(track),track.getErrorCovarianceMatrix().copy(),field);
                    f.predict(held,true);
                    RealVector v=f.getStateEstimationVector();
                    requireFiniteState(v.toArray());requireCovariance(f.getErrorCovarianceMatrix());
                    double dist=held.distance(new Point3D(v.getEntry(0),v.getEntry(1),v.getEntry(2)));
                    double res=f.residual(held);
                    if(!Double.isFinite(dist)||!Double.isFinite(res))throw new IllegalStateException("invalid probe");
                    org.jlab.ahdc.followup.TraceObserver.probeRow(track.get_trackId(),held,dist,res,"OK");
                }catch(Exception ex){
                    org.jlab.ahdc.followup.TraceObserver.probeRow(track.get_trackId(),held,Double.NaN,Double.NaN,ex.getClass().getName());
                }
            }""",'isolated_probe')
            after('List<Hit> inputHits = new ArrayList<>(nominal.getHits());',OB+'beginParent(nominal);','loo_parent')
            after('int trackId = nominal.get_trackId();',OB+'beginOmission(fitId, trackId, superlayer, layer);','loo_context')
            after('fitted.setPositionAndMomentumVec(initialState);',OB+'looSeed(fitted, seed, nSeedClusters, docaClusters, magfield, vertexDefined, vertexZ);','loo_seed')
            after('requireFiniteState(fitter.getStateEstimationVector().toArray());\n            requireCovariance(fitter.getErrorCovarianceMatrix());',OB+'cycle("LOO", fitted, 1, iteration + 1, iteration + 1, fitter.getStateEstimationVector(), fitter.getErrorCovarianceMatrix());','loo_cycles')
            edit('return List.copyOf(results);',OB+'looResults(results);\n        return List.copyOf(results);','loo_results')
            for phase,status,exc in [('seed','SEED_FAILED','RuntimeException'),('fit','FIT_FAILED','Exception'),('prediction','PREDICTION_FAILED','Exception')]:
                anchor='} catch ('+exc+' exception) {\n            return failure(fitId, trackId, superlayer, layer, '+status+','
                repl='} catch ('+exc+' exception) {\n            '+OB+'nativeException("'+phase+'", exception);\n            return failure(fitId, trackId, superlayer, layer, '+status+','
                edit(anchor,repl,'loo_exception_'+phase)
        elif rel.endswith('HelixFitJava.java'):
            after('double[][] szPosSel = new double[nPoints][3];','// Exact selected arrays are observed immediately before the existing native fit.','selected_arrays_note')
            anchor='HelixFitObject h = helix_fit_weighted(nPoints, szPosSel, null, fit_track_to_beamline);'
            edit(anchor,OB+'selectedSeedPoints(szPosSel, bestLayers);\n\t    '+anchor,'selected_seed_points')
            anchor='return normalizeFallbackAngles'
            if s.count(anchor)!=3:raise RuntimeError('Expected exactly 3 native seed fallback exits')
            new=OB+'fallbackSeedPoints(szPos, docaClusters, normalizeFallbackAngles);\n\t\t\t'+anchor
            old_s=s;s=s.replace(anchor,new)
            edits.append({'label':'fallback_seed_points','old':anchor,'new':new,'count':3})
        else:
            after('double[]     y   = new double[]{x0, y0, z0, px0, py0, pz0};',OB+'normalKfInitial(track, y, counter, Niter, magfield, IsVtxDefined, vz_constraint);','normal_kf_initial')
            after('track.setErrorCovarianceMatrix(TrackFitter.getErrorCovarianceMatrix());',OB+'normalStateSaved(track, counter);','normal_state_saved')
            anchor='// Fill values for AHDC::kftrack'
            edit(anchor,OB+'normalDriftComplete(track, counter);\n\t\t\t\t'+anchor,'normal_drift_complete')
            anchor='} catch (Exception e) {\n\t\t\tLOGGER.log(Level.FINE, "Kalman Filter propagation failed...", e);'
            edit(anchor,'} catch (Exception e) {\n\t\t\t'+OB+'normalNativeFailure(e, counter);\n\t\t\tLOGGER.log(Level.FINE, "Kalman Filter propagation failed...", e);','normal_caught_failure')

            anchor='\t\t\t    } // end loop over nb. iteration'
            call='\t\t\t\t'+OB+'cycle("NORMAL", track, counter, k + 1, (counter == 2 ? 25 : 0) + k + 1, TrackFitter.getStateEstimationVector(), TrackFitter.getErrorCovarianceMatrix());\n'
            edit(anchor,call+anchor,'normal_cycles')
        if rel.endswith('/KalmanFilter.java') or rel.endswith('/LeaveOneLayerOutFitter.java'):
            normal=rel.endswith('/KalmanFilter.java')
            if not normal:
                edit('if (nOmitted == 0) {','if (nOmitted == 0 && fitId != -1 && fitId != -2 && fitId != -3 && fitId != -4 && fitId != -300 && fitId != -400) {','control_guard')
                a='return List.copyOf(results);'
                edit(a,'if ('+OB+'strict(inputHits)) { '+OB+'seven(fitLayer(nominal,inputHits,-400,0,0,magfield,vertexDefined,vertexZ)); for(int auditArm : new int[]{100,300,400}) for(int ai=0;ai<LAYERS.length;ai++) '+OB+'seven(fitLayer(nominal,inputHits,-auditArm-ai-1,LAYERS[ai][0],LAYERS[ai][1],magfield,vertexDefined,vertexZ)); }'+a,'fixed_membership_controls')
                a=s[s.index('PreClusterFinder preclusterFinder = new PreClusterFinder();'):s.index('nSeedClusters = clusters.size();')]
                edit(a,'ArrayList<AHDCCluster> clusters; if(fitId<=-300){clusters='+OB+'group(retained);}else{'+a.replace('ArrayList<AHDCCluster> clusters =','clusters =')+'} '+OB+'members(fitId,trackId,clusters);','cluster_source')
                a='requireFiniteState(initialState);'
                after(a,'if(fitId<=-400){ for(int u=vertexDefined?3:2;u<6;u++) initialState[u]=(float)initialState[u]; }','bank_precision')
                edit(a,'if((fitId<=-2 && fitId>=-4) || (fitId<=-201 && fitId>=-208)) initialState='+OB+'replay(trackId);'+a,'replay_pass1')
                edit('runFit(fitted, magfield);','runFit(fitted, magfield, fitId);','pass_control_id')
                edit('void runFit(Track fitted, double magfield)','void runFit(Track fitted, double magfield, int auditId)','receive_control_id')
                a='for (int iteration = 0; iteration < iterations; iteration++) {'
                after(a,'''if(iteration==25 && (auditId==-3 || auditId==-4 || auditId<=-101)){
                    double[] restartState=fitter.getStateEstimationVector().toArray();
                    if(auditId==-4 || auditId<=-101){restartState[0]=0.0; restartState[1]=0.0;}
                    fitter=newFitter(restartState,fitter.getErrorCovarianceMatrix().copy(),magfield);
                }''','cycle_26_controls')
            obj='TrackFitter' if normal else 'fitter'
            args='true,track,counter,k+1,' if normal else 'false,fitted,1,iteration+1,'
            a=obj+'.correct('+('beam_hit' if normal else 'fitted.getBeamlineHit()')+');'
            def trace(flag):
                return OB+'beam('+args+flag+','+obj+'.getStateEstimationVector(),'+obj+'.getErrorCovarianceMatrix());'
            edit(a,trace('false')+a+trace('true'),'beam_updates')
        # Observe the actual native post-fit propagation, including the independent omitted probe.
        pl='org.jlab.ahdc.followup.PathLog.'
        for tag,obj,parent,ps in ([('normal','PostFitPropagator','track.get_trackId()','counter')] if rel.endswith('/KalmanFilter.java') else [('retained','postFit','parent','0'),('probe','probe','parent','0')] if rel.endswith('LeaveOneLayerOutFitter.java') else []):
            a=obj+'.predict(hit, true);'
            edit(a,pl+'arm(); try { '+a+' '+OB+'path("'+tag+'", '+('0' if parent=='parent' else parent)+', '+ps+', hit, '+obj+'.getStateEstimationVector()); } finally { '+pl+'clear(); }','path_'+tag)
        restored=s
        for e in reversed(edits):
            if restored.count(e['new'])!=e.get('count',1):raise RuntimeError('Reversal ambiguity: '+e['label'])
            restored=restored.replace(e['new'],e['old'],e.get('count',1))
        if restored.encode('utf-8')!=original:raise RuntimeError('Instrumentation altered native source outside recorded observers')
        dest=output_root/rel;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(s.encode('utf-8'))
        manifest.append({'source':str(source),'output':str(dest),'original_sha256':expected,'instrumented_sha256':sha(dest.read_bytes()),'reversed_sha256':sha(restored.encode()),'edits':edits})
    (output_root/'instrumentation.json').write_text(json.dumps({'schema_version':1,'extra_control':'private fixed-hit C F G and G full replay plus native postfit probes', 'published_algorithm_changed':False,'files':manifest},indent=2)+'\n')
    print('OBSERVER SOURCE REVERSAL VERIFIED:',len(manifest),'exact pinned sources',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-root',type=Path,required=True);p.add_argument('--output-root',type=Path,required=True);a=p.parse_args();generate(a.source_root.resolve(),a.output_root.resolve())
