#!/usr/bin/env python3
"""Fresh read-only diagnostics overlay for an exact pinned source tree.

Only the returned object is observed by the normal-seed identity wrapper. Every
other insertion reads native values after they exist. No native fit, membership,
covariance, iteration, failure status, or output bank expression is changed.
Reverse transformations are checked byte-for-byte against the pinned originals.
"""
import argparse
import hashlib
import json
from pathlib import Path

PREFIX='reconstruction/alert/src/main/java/'
PINS={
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
        if rel.endswith('ALERTEngine.java'):
            after('HelixFitJava h = new HelixFitJava();',OB+'beginNormalSeed(track);','normal_seed_context')
            old='h.helix_fit_with_doca_selection(docaClusters, 1)'
            new='/* AHDC_FOLLOWUP_OBSERVER normal_seed_identity BEGIN */ '+OB+'normalSeedResult('+old+', track, docaClusters) /* AHDC_FOLLOWUP_OBSERVER normal_seed_identity END */'
            edit(old,new,'normal_seed_identity')
        elif rel.endswith('LeaveOneLayerOutFitter.java'):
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
        restored=s
        for e in reversed(edits):
            if restored.count(e['new'])!=e.get('count',1):raise RuntimeError('Reversal ambiguity: '+e['label'])
            restored=restored.replace(e['new'],e['old'],e.get('count',1))
        if restored.encode('utf-8')!=original:raise RuntimeError('Instrumentation altered native source outside recorded observers')
        dest=output_root/rel;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(s.encode('utf-8'))
        manifest.append({'source':str(source),'output':str(dest),'original_sha256':expected,'instrumented_sha256':sha(dest.read_bytes()),'reversed_sha256':sha(restored.encode()),'edits':edits})
    (output_root/'instrumentation.json').write_text(json.dumps({'schema_version':1,'numerical_changes':False,'files':manifest},indent=2)+'\n')
    print('OBSERVER SOURCE REVERSAL VERIFIED:',len(manifest),'exact pinned sources',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-root',type=Path,required=True);p.add_argument('--output-root',type=Path,required=True);a=p.parse_args();generate(a.source_root.resolve(),a.output_root.resolve())
