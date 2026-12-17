package org.jlab.ahdc.followup;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.jlab.rec.ahdc.AHDCCluster.AHDCCluster;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.RealVector;
import org.jlab.rec.ahdc.DocaCluster.DocaCluster;
import org.jlab.rec.ahdc.HelixFit.HelixFitObject;
import org.jlab.rec.ahdc.Hit.Hit;
import org.jlab.rec.ahdc.KalmanFilter.LeaveOneLayerOutFitter;
import org.jlab.rec.alert.Track.Track;

/** Read-only observer. No seed, covariance, hit, track, or fitter is modified. */
public final class TraceObserver {
    private static boolean enabled;
    public static final java.util.List<double[]> hidden=new java.util.ArrayList<>();
    public static boolean strict(List<Hit> hits){
        java.util.Set<Integer> layers=new java.util.HashSet<>();
        for(Hit h:hits)layers.add(10*h.getSuperLayerId()+h.getLayerId());
        return hits.size()==8 && layers.equals(java.util.Set.of(11,21,22,31,32,41,42,51));
    }
    public static void probeRow(int id,Hit h,double pred,double residual,String status){
        row(probes,id,h.getId(),10*h.getSuperLayerId()+h.getLayerId(),h.getWireId(),h.getTime(),h.getDoca(),pred,residual,status);
    }
    private static CsvTable probes;
    private static double[] start236;
    public static boolean target(int id){return enabled && run==22522 && event==236 && id==1 && "97af19c1504e221e0843693775212f32783ba418296d34dd3f340c086689029c".equals(sourceSha);}
    public static double[] replay(int id){
        if(!target(id)||start236==null)throw new AssertionError("Missing pass 1");
        return start236.clone();
    }
    public static void checkReplay(LeaveOneLayerOutFitter.Result r){
        if(r.status()!=LeaveOneLayerOutFitter.SUCCESS||r.nHits()!=8||r.nOmitted()!=0)throw new AssertionError("Replay failed "+r.status());
    }
    private static CsvTable seeds, points, cycles, retained, failures, normalStatus;
    private static Track normalTrack;
    private static String normalPhase="NOT_STARTED";
    private static long ordinal; private static int run,event;
    private static String sourceSha,variant;
    private static int fitId, parentId, omittedLayer;
    private static String seedKind="NORMAL";
    private static String seedPath="unobserved",angleStorageUnit="unknown";
    private static final Map<Integer,Double> normalResiduals=new HashMap<>();
    private static final Map<Integer,String> nativeReasons=new HashMap<>();
    private static CsvTable paths, beam, particles, controls, sevenTable;
    static CsvTable membership;
    @SuppressWarnings("unchecked")
    public static ArrayList<AHDCCluster> group(List<Hit> retained){
        try {
            var method=org.jlab.rec.alert.AI.GNNPrediction.class.getDeclaredMethod("buildSuperlayerClusters",List.class);
            method.setAccessible(true);
            ArrayList<Hit> copies=new ArrayList<>();
            for(Hit h:retained) copies.add(h.copyForFit());
            return (ArrayList<AHDCCluster>)method.invoke(null,copies);
        } catch(java.lang.reflect.InvocationTargetException e){
            if(e.getCause() instanceof RuntimeException x)throw x;
            throw new AssertionError(e);
        } catch(ReflectiveOperationException e){throw new AssertionError(e);}
    }
    public static void members(int id,int parent,List<AHDCCluster> clusters){
        if(!enabled)return;
        int c=0;
        for(var group:clusters){
            for(var pc:group.get_PreClusters_list())for(Hit h:pc.get_hits_list())
                row(membership,parent,id,c,h.getId(),10*h.getSuperLayerId()+h.getLayerId(),h.getWireId());
            c++;
        }
    }
    public static void seven(LeaveOneLayerOutFitter.Result r){
        boolean ok=r.status()==LeaveOneLayerOutFitter.SUCCESS;
        if(ok && r.residuals().size()!=r.nOmitted())throw new AssertionError("Expected one probe");
        ok=ok && r.nOmitted()==1;var h=ok?r.residuals().get(0):null;
        row(sevenTable,r.trackId(),r.fitId(),10*r.superlayer()+r.layer(),r.status(),r.nHits(),r.nOmitted(),r.nSeedClusters(),
            ok?h.hitId():-1,ok?h.predictedDoca():Double.NaN,ok?h.residual():Double.NaN,nativeReasons.getOrDefault(r.fitId(),""));
    }
    public static void particles(String stage,org.jlab.io.base.DataEvent e){
        if(!enabled)return;
        boolean present=e.hasBank("REC::Particle");
        var b=present?e.getBank("REC::Particle"):null;
        int n=present?b.rows():0, count=0, first=-1, status=0;
        double vz=Double.NaN;
        for(int j=0;j<n;j++)if(b.getInt("pid",j)==11){
            count++;
            if(first<0){first=j;status=b.getShort("status",j);vz=10*b.getFloat("vz",j);}
        }
        row(particles,stage,present,n,count,first,status,vz);
    }
    public static void control(LeaveOneLayerOutFitter.Result result){
        row(controls,result.trackId(),result.status(),result.nHits(),result.nOmitted(),result.nSeedClusters());
    }
    public static void beam(boolean normal,Track track,int pass,int iteration,boolean after,RealVector x,RealMatrix cov){
        if(!enabled || after || iteration!=1)return;
        var h=track.getBeamlineHit();
        var m=h.getMeasurementVector();var noise=h.getMeasurementNoiseMatrix();
        row(beam,normal?"NORMAL":fitId<=-400?"BANK_PRECISION":fitId<=-300?"FIXED_MEMBERS":fitId<=-201?"SEVEN_ORIGINAL":fitId<=-101?"SEVEN_REBUILT":fitId==-4?"RESET_XY":fitId==-3?"RESTART":fitId==-2?"REPLAY":fitId<0?"ALL_REFIT":"LOO",track.get_trackId(),normal?0:fitId,normal?0:omittedLayer,pass,iteration,after?"after":"before",m.getEntry(0),m.getEntry(1),m.getEntry(2),noise.getEntry(0,0),noise.getEntry(1,1),noise.getEntry(2,2),track.getATOFHits()==null?-1:track.getATOFHits().size(),x.getEntry(0),x.getEntry(1),x.getEntry(2),x.getEntry(5),cov.getEntry(2,2));
    }
    public static void path(String kind,int id,int pass,Hit h,RealVector state){
        if(!enabled || (kind.equals("normal") && pass!=2))return;
        boolean normal=kind.equals("normal");
        var l=h.getLine();var a=l.origin();var b=l.end();
        var pt=new org.jlab.geom.prim.Point3D(state.getEntry(0),state.getEntry(1),state.getEntry(2));
        row(paths,kind,normal?id:parentId,normal?0:fitId,normal?0:omittedLayer,pass,h.getId(),10*h.getSuperLayerId()+h.getLayerId(),h.getWireId(),h.getTime(),h.getDoca(),h.distance(pt),a.x(),a.y(),a.z(),b.x(),b.y(),b.z(),PathLog.save(state.toArray()));
    }
    private TraceObserver(){}
    /** Error deliberately bypasses native catch(Exception): observer I/O failure must stop this stage. */
    public static final class ObserverFailure extends Error {
        ObserverFailure(Throwable cause){super("Read-only observer failed; no success receipt is permitted",cause);}
    }
    public static void open(Path dir,String name,boolean active) throws IOException {
        enabled=active; variant=name;NativePairProbe.open(dir,name,active); if(!active)return;
        String[] key={"event_ordinal","run","event","source_sha256","variant"};
        PathLog.open(dir);probes=new CsvTable(dir.resolve("gnn_probes.csv"),cat(key,"parent,hit,layer,wire,time,doca,pred,residual,status".split(",")));
        particles=new CsvTable(dir.resolve("particles.csv"),cat(key,"stage,bank,rows,electrons,first_row,status,vz_mm".split(",")));
        membership=new CsvTable(dir.resolve("membership.csv"),cat(key,"parent,fit,cluster,hit,layer,wire".split(",")));
        sevenTable=new CsvTable(dir.resolve("seven.csv"),cat(key,"parent,fit,omit,status,hits,omitted,clusters,hit,pred,residual,reason".split(",")));
        controls=new CsvTable(dir.resolve("controls.csv"),cat(key,"parent,status,hits,omitted,clusters".split(",")));
        beam=new CsvTable(dir.resolve("beam.csv"),cat(key,"kind,parent,fit,omit,pass,iteration,step,r,phi,z_target,var_r,var_phi,var_z,atof,x,y,z,pz,cov_zz".split(",")));
        paths=new CsvTable(dir.resolve("paths.csv"),cat(key,"kind,parent,fit,omit,pass,hit,layer,wire,time_ns,doca,pred,ax,ay,az,bx,by,bz,reached".split(",")));
        seeds=new CsvTable(dir.resolve("seeds.csv"), cat(key,new String[]{"kind","phase","track_id","parent_track_id","fit_id","omitted_layer_code","n_seed_clusters","n_seed_candidate_points","retained_count","x_mm","y_mm","z_mm","px_mev","py_mev","pz_mev","p_mev","pt_mev","momentum_phi_deg","momentum_theta_deg","helix_radius_mm","helix_phi_deg","helix_theta_deg","helix_z_mm","magfield_kG","vertex_defined","vertex_z_mm","seed_selection_path","helix_phi_raw","helix_theta_raw","helix_angle_storage_unit"}));
        points=new CsvTable(dir.resolve("seed_points.csv"),cat(key,new String[]{"kind","parent_track_id","fit_id","omitted_layer_code","point_role","selection_path","point_index","cluster_index","x_mm","y_mm","z_mm","weight","pattern"}));
        cycles=new CsvTable(dir.resolve("cycles.csv"),cat(key,new String[]{"kind","parent_track_id","fit_id","omitted_layer_code","pass","cycle","cycle_in_pass","x_mm","y_mm","z_mm","px_mev","py_mev","pz_mev","p_mev","pt_mev","phi_deg","theta_deg","cov_xx","cov_yy","cov_zz","cov_pxpx","cov_pypy","cov_pzpz"}));
        retained=new CsvTable(dir.resolve("observed_retained.csv"),cat(key,new String[]{"parent_track_id","fit_id","omitted_layer_code","layer_code","hit_id","wire","time_ns","doca_mm","normal_residual_mm","loo_residual_mm"}));
        failures=new CsvTable(dir.resolve("observed_fit_failures.csv"),cat(key,new String[]{"parent_track_id","fit_id","omitted_layer_code","status","retained_count","omitted_count","n_seed_clusters","reason"}));
        normalStatus=new CsvTable(dir.resolve("observed_normal_status.csv"),cat(key,new String[]{"track_id","pass","phase","retained_count","finite_state","finite_residuals","reason"}));
    }
    public static void beginEvent(long o,int r,int e,String sha) {
        hidden.clear();start236=null;ordinal=o;run=r;event=e;sourceSha=sha;NativePairProbe.beginEvent(o,r,e,sha);fitId=0;parentId=0;omittedLayer=0;
        normalResiduals.clear();nativeReasons.clear();normalTrack=null;normalPhase="NOT_STARTED";
    }
    private static String[] cat(String[] a,String[] b){String[] c=new String[a.length+b.length];System.arraycopy(a,0,c,0,a.length);System.arraycopy(b,0,c,a.length,b.length);return c;}
    private static Object[] keyed(Object... tail){Object[] a=new Object[5+tail.length];a[0]=ordinal;a[1]=run;a[2]=event;a[3]=sourceSha;a[4]=variant;System.arraycopy(tail,0,a,5,tail.length);return a;}
    private static void row(CsvTable table,Object... tail){try{table.row(keyed(tail));}catch(IOException|RuntimeException e){throw new ObserverFailure(e);}}
    private static double[] momentum(double px,double py,double pz){double pt=Math.hypot(px,py);return new double[]{Math.hypot(pt,pz),pt,Math.toDegrees(Math.atan2(py,px)),Math.toDegrees(Math.atan2(pt,pz))};}
    /** Return the very same seed object. The native fit is called exactly once by the caller. */
    public static HelixFitObject normalSeedResult(HelixFitObject seed,Track track,List<DocaCluster> clusters) {
        if(enabled){
            members(0,track.get_trackId(),track.get_Clusters());
            double px=seed.get_px(),py=seed.get_py(),pz=seed.get_pz();double[] p=momentum(px,py,pz);
            row(seeds,"NORMAL","HELIX",track.get_trackId(),track.get_trackId(),0,0,track.get_Clusters().size(),clusters.size(),track.getHits().size(),seed.get_X0(),seed.get_Y0(),seed.get_Z0(),px,py,pz,p[0],p[1],p[2],p[3],seed.get_Rho(),exportAngle(seed.get_Phi()),exportAngle(seed.get_Theta()),seed.get_Z0(),50.0,"",Double.NaN,seedPath,seed.get_Phi(),seed.get_Theta(),angleStorageUnit);
            emitPoints("NORMAL",track.get_trackId(),0,0,clusters);
        }
        return seed;
    }
    public static void normalKfInitial(Track track,double[] state,int pass,int niter,double field,boolean vertex,double vz) {
        if(!enabled)return;if(pass==1 && target(track.get_trackId()))start236=state.clone();normalTrack=track;normalPhase="STARTED";emitNormalStatus(track,pass,normalPhase,"");double[] p=momentum(state[3],state[4],state[5]);
        row(seeds,"NORMAL","KF_INIT_PASS"+pass,track.get_trackId(),track.get_trackId(),0,0,"","",track.getHits().size(),state[0],state[1],state[2],state[3],state[4],state[5],p[0],p[1],p[2],p[3],Double.NaN,Double.NaN,Double.NaN,Double.NaN,field,vertex,vz,"from_track_state",Double.NaN,Double.NaN,"");
    }
    private static boolean finiteState(Track track){return track!=null&&Double.isFinite(track.get_X0())&&Double.isFinite(track.get_Y0())&&Double.isFinite(track.get_Z0())&&Double.isFinite(track.get_px())&&Double.isFinite(track.get_py())&&Double.isFinite(track.get_pz());}
    private static void emitNormalStatus(Track track,int pass,String phase,String reason){
        boolean residuals=track!=null;if(track!=null)for(Hit hit:track.getHits())if(!Double.isFinite(hit.getResidual()))residuals=false;
        row(normalStatus,track==null?0:track.get_trackId(),pass,phase,track==null?0:track.getHits().size(),finiteState(track),residuals,reason);
    }
    public static void normalStateSaved(Track track,int pass){if(!enabled)return;normalTrack=track;normalPhase="KF_STATE_SAVED";emitNormalStatus(track,pass,normalPhase,"");}
    public static void normalDriftComplete(Track track,int pass){if(!enabled)return;normalTrack=track;normalPhase="DRIFT_COMPLETE";emitNormalStatus(track,pass,normalPhase,"");}
    public static void normalNativeFailure(Throwable error,int pass){if(!enabled)return;emitNormalStatus(normalTrack,pass,"CAUGHT_EXCEPTION","after "+normalPhase+": "+error.getClass().getName()+": "+String.valueOf(error.getMessage()));}
    public static void beginNormalSeed(Track track){if(!enabled)return;seedKind="NORMAL";seedPath="unobserved";angleStorageUnit="unknown";parentId=track.get_trackId();fitId=0;omittedLayer=0;}
    public static void beginParent(Track nominal){if(!enabled)return;normalResiduals.clear();for(Hit h:nominal.getHits())normalResiduals.put(h.getId(),h.getResidual());NativePairProbe.probe(nominal);}
    public static void beginOmission(int f,int parent,int sl,int layer){if(!enabled)return;nativeReasons.remove(f);fitId=f;parentId=parent;omittedLayer=sl*10+layer;seedKind="LOO";seedPath="unobserved";angleStorageUnit="unknown";}
    public static void looSeed(Track track,HelixFitObject seed,int clusters,List<DocaCluster> docas,double field,boolean vertex,double vz){
        if(!enabled)return;double[] p=momentum(track.get_px(),track.get_py(),track.get_pz());
        row(seeds,"LOO",((fitId<=-2 && fitId>=-4) || (fitId<=-201 && fitId>=-208))?"REPLAY_INIT":"HELIX_KF_INIT",track.get_trackId(),parentId,fitId,omittedLayer,clusters,docas.size(),track.getHits().size(),track.get_X0(),track.get_Y0(),track.get_Z0(),track.get_px(),track.get_py(),track.get_pz(),p[0],p[1],p[2],p[3],seed.get_Rho(),exportAngle(seed.get_Phi()),exportAngle(seed.get_Theta()),seed.get_Z0(),field,vertex,vz,seedPath,seed.get_Phi(),seed.get_Theta(),angleStorageUnit);
        emitPoints("LOO",parentId,fitId,omittedLayer,docas);
    }
    private static double exportAngle(double raw){return angleStorageUnit.equals("radian")?Math.toDegrees(raw):angleStorageUnit.equals("degree")?raw:Double.NaN;}
    private static void emitPoints(String kind,int parent,int f,int omitted,List<DocaCluster> docas){int i=0;for(DocaCluster d:docas)row(points,kind,parent,f,omitted,"CANDIDATE","supplied_to_native_selector",i++,d.get_ClusterIndex(),d.get_X(),d.get_Y(),d.get_Z(),d.get_Weight(),d.get_Pattern());}
    public static void selectedSeedPoints(double[][] positions,List<Integer> clusters){
        if(!enabled)return;seedPath="best_native_combination";angleStorageUnit="degree";for(int i=0;i<positions.length;i++)row(points,seedKind,parentId,fitId,omittedLayer,"SELECTED","best_native_combination",i,clusters.get(i),positions[i][0],positions[i][1],positions[i][2],1.0,"");
    }
    public static void fallbackSeedPoints(double[][] positions,List<DocaCluster> candidates,boolean normalized){
        if(!enabled)return;seedPath="native_fallback_all_points";angleStorageUnit=normalized?"degree":"radian";for(int i=0;i<positions.length;i++)row(points,seedKind,parentId,fitId,omittedLayer,"SELECTED","native_fallback_all_points",i,candidates.get(i).get_ClusterIndex(),positions[i][0],positions[i][1],positions[i][2],1.0,candidates.get(i).get_Pattern());
    }
    public static void cycle(String kind,Track track,int pass,int cycleInPass,int totalCycle,RealVector s,RealMatrix cov){
        if(!enabled || totalCycle!=40)return;
        double[] p=momentum(s.getEntry(3),s.getEntry(4),s.getEntry(5));
        row(cycles,kind,track.get_trackId(),kind.equals("LOO")?fitId:0,kind.equals("LOO")?omittedLayer:0,pass,totalCycle,cycleInPass,s.getEntry(0),s.getEntry(1),s.getEntry(2),s.getEntry(3),s.getEntry(4),s.getEntry(5),p[0],p[1],p[2],p[3],cov.getEntry(0,0),cov.getEntry(1,1),cov.getEntry(2,2),cov.getEntry(3,3),cov.getEntry(4,4),cov.getEntry(5,5));
    }
    public static void nativeException(String phase,Throwable e){if(enabled)nativeReasons.put(fitId,phase+": "+e.getClass().getName()+": "+String.valueOf(e.getMessage()));}
    public static void looResults(List<LeaveOneLayerOutFitter.Result> results){
        if(!enabled)return;
        for(LeaveOneLayerOutFitter.Result result:results){int omitted=result.superlayer()*10+result.layer();
            if(result.status()!=LeaveOneLayerOutFitter.SUCCESS){row(failures,result.trackId(),result.fitId(),omitted,result.status(),result.nHits(),result.nOmitted(),result.nSeedClusters(),nativeReasons.getOrDefault(result.fitId(),"native status before fitted output"));continue;}
            for(Hit hit:result.fittedTrack().getHits())row(retained,result.trackId(),result.fitId(),omitted,10*hit.getSuperLayerId()+hit.getLayerId(),hit.getId(),hit.getWireId(),hit.getTime(),hit.getDoca(),normalResiduals.getOrDefault(hit.getId(),Double.NaN),hit.getResidual());
        }
    }
    public static void flush(){if(!enabled)return;NativePairProbe.flush();try{PathLog.flush();for(CsvTable t:List.of(probes,membership,sevenTable,beam,particles,controls,paths,seeds,points,cycles,retained,failures,normalStatus))t.flush();}catch(IOException e){throw new ObserverFailure(e);}}
    public static void close(){if(!enabled)return;NativePairProbe.close();try{PathLog.close();for(CsvTable t:List.of(probes,membership,sevenTable,beam,particles,controls,paths,seeds,points,cycles,retained,failures,normalStatus))t.close();}catch(IOException e){throw new ObserverFailure(e);}finally{enabled=false;}}
}
