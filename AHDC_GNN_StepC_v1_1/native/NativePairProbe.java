package org.jlab.ahdc.followup;

import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashSet;
import java.util.IdentityHashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.math3.linear.RealMatrix;
import org.jlab.geom.prim.Line3D;
import org.jlab.rec.ahdc.AHDCCluster.AHDCCluster;
import org.jlab.rec.ahdc.AHDCCluster.AHDCClusterFinder;
import org.jlab.rec.ahdc.Hit.Hit;
import org.jlab.rec.ahdc.PreCluster.PreCluster;
import org.jlab.rec.ahdc.PreCluster.PreClusterFinder;
import org.jlab.rec.alert.Track.Track;
import org.json.JSONObject;

/**
 * Additional native clustering diagnostics on private measurement copies.
 *
 * <p>Each parent is probed once with all of its final accepted hits and once
 * for each complete physical-layer omission. Every case invokes new official
 * PreClusterFinder and AHDCClusterFinder instances on new copyForFit() hits.
 * No helix fit, DOCA refinement, Kalman fit, correction, covariance update or
 * trajectory propagation is performed. No diagnostic object is returned to
 * reconstruction. These independent probes do not replace the cluster count
 * or success/failure status of an actual LOO attempt.</p>
 */
public final class NativePairProbe {
    private static final int[] LAYERS={11,21,22,31,32,41,42,51};
    private static final String[] KEY={"event_ordinal","run","event","source_sha256","variant"};
    private static boolean enabled;
    private static Path directory;
    private static String variant,sourceSha;
    private static long ordinal,parents,cases,failedCases,clusteringCalls,verifiedParents,preservationFailures;
    private static int run,event;
    private static CsvTable probes,memberships;
    private static final Set<Integer> seenParents=new HashSet<>();
    private NativePairProbe(){}

    public static void open(Path dir,String name,boolean active) throws IOException {
        enabled=active;directory=dir;variant=name;
        parents=0;cases=0;failedCases=0;clusteringCalls=0;verifiedParents=0;preservationFailures=0;seenParents.clear();
        if(!enabled)return;
        probes=new CsvTable(dir.resolve("native_pair_probes.csv"),cat(KEY,new String[]{
            "parent_track_id","case_kind","omitted_layer_code","parent_hit_count",
            "supplied_hit_count","omitted_hit_count","n_preclusters","n_clusters",
            "probe_status","reason"}));
        memberships=new CsvTable(dir.resolve("native_pair_memberships.csv"),cat(KEY,new String[]{
            "parent_track_id","case_kind","omitted_layer_code","accepted_cluster_index",
            "precluster_index","member_index","hit_id","layer_code","wire","time_ns",
            "doca_mm","adc","cluster_x_mm","cluster_y_mm","cluster_z_mm",
            "cluster_radius_mm","cluster_phi_rad"}));
    }

    public static void beginEvent(long o,int r,int e,String sha){
        if(!enabled)return;
        ordinal=o;run=r;event=e;sourceSha=sha;seenParents.clear();
    }

    /** Probe only copied hits; verify that original membership and state survive exactly. */
    public static void probe(Track parent){
        if(!enabled)return;
        ParentState before=null;
        try {
            if(!seenParents.add(parent.get_trackId()))
                throw new IllegalStateException("Pair probe repeated for same event/parent");
            before=new ParentState(parent);
            parents++;
            runCase(parent,0);
            for(int omitted:LAYERS)runCase(parent,omitted);
        } catch(TraceObserver.ObserverFailure failure){
            throw failure;
        } catch(RuntimeException failure){
            throw new TraceObserver.ObserverFailure(failure);
        } finally {
            if(before!=null) {
                try {before.requireUnchanged(parent);verifiedParents++;}
                catch(RuntimeException failure){preservationFailures++;throw new TraceObserver.ObserverFailure(failure);}
            }
        }
    }

    private record Member(int cluster,int precluster,int member,int hitId,int layer,
                          int wire,double time,double doca,double adc,double x,
                          double y,double z,double radius,double phi){}

    private static void runCase(Track parent,int omitted){
        String kind=omitted==0?"FULL_PARENT":"OMIT_LAYER";
        int parentCount=parent.getHits().size(),omittedCount=0;
        ArrayList<Hit> copied=new ArrayList<>();
        IdentityHashMap<Hit,Boolean> copyIdentity=new IdentityHashMap<>();
        // Copy failure is an observer contract failure, never a new native fit status.
        for(Hit original:parent.getHits()) {
            if(omitted!=0&&layer(original)==omitted){omittedCount++;continue;}
            Hit copy=original.copyForFit();
            if(copy==original || (original.getLine()!=null&&copy.getLine()==original.getLine()))
                throw new TraceObserver.ObserverFailure(new IllegalStateException("copyForFit aliased original hit or line"));
            copied.add(copy);copyIdentity.put(copy,Boolean.TRUE);
        }
        int preCount=-1,clusterCount=-1;
        String status="OK",reason="";
        List<Member> exported=new ArrayList<>();
        try {
            copied.sort(Comparator.comparingDouble(Hit::getRadius));
            PreClusterFinder pre=new PreClusterFinder();
            clusteringCalls++;
            pre.findPreclusters(copied);
            preCount=pre.get_AHDCPreClusters().size();
            AHDCClusterFinder pairs=new AHDCClusterFinder();
            clusteringCalls++;
            pairs.findCluster(pre.get_AHDCPreClusters());
            List<AHDCCluster> accepted=pairs.get_AHDCClusters();
            clusterCount=accepted.size();
            for(int ci=0;ci<accepted.size();ci++) {
                AHDCCluster cluster=accepted.get(ci);
                List<PreCluster> components=cluster.get_PreClusters_list();
                for(int pi=0;pi<components.size();pi++) {
                    List<Hit> componentHits=components.get(pi).get_hits_list();
                    for(int hi=0;hi<componentHits.size();hi++) {
                        Hit h=componentHits.get(hi);
                        if(!copyIdentity.containsKey(h))
                            throw new TraceObserver.ObserverFailure(new IllegalStateException("Native probe returned a hit outside its private copied input"));
                        exported.add(new Member(ci,pi,hi,h.getId(),layer(h),h.getWireId(),
                            h.getTime(),h.getDoca(),h.getADC(),cluster.get_X(),cluster.get_Y(),
                            cluster.get_Z(),cluster.get_Radius(),cluster.get_Phi()));
                    }
                }
            }
        } catch(RuntimeException failure) {
            // An independent diagnostic cannot change the actual LOO success state.
            status="PROBE_FAILED";
            reason=failure.getClass().getName()+": "+String.valueOf(failure.getMessage());
            clusterCount=-1;exported.clear();failedCases++;
        }
        row(probes,parent.get_trackId(),kind,omitted,parentCount,copied.size(),omittedCount,
            preCount,clusterCount,status,reason);
        for(Member m:exported)row(memberships,parent.get_trackId(),kind,omitted,
            m.cluster(),m.precluster(),m.member(),m.hitId(),m.layer(),m.wire(),m.time(),
            m.doca(),m.adc(),m.x(),m.y(),m.z(),m.radius(),m.phi());
        cases++;
    }

    private static int layer(Hit hit){return hit.getSuperLayerId()*10+hit.getLayerId();}
    private static String[] cat(String[] a,String[] b){String[] c=Arrays.copyOf(a,a.length+b.length);System.arraycopy(b,0,c,a.length,b.length);return c;}
    private static void row(CsvTable table,Object... values){
        Object[] row=new Object[KEY.length+values.length];
        row[0]=ordinal;row[1]=run;row[2]=event;row[3]=sourceSha;row[4]=variant;
        System.arraycopy(values,0,row,KEY.length,values.length);
        try {table.row(row);}catch(IOException|RuntimeException failure){throw new TraceObserver.ObserverFailure(failure);}
    }

    private static long bits(double x){return Double.doubleToRawLongBits(x);}
    private static long[] hitState(Hit h){
        Line3D line=h.getLine();
        double[] geometry=line==null?new double[0]:new double[]{line.origin().x(),line.origin().y(),line.origin().z(),line.end().x(),line.end().y(),line.end().z()};
        long[] s=new long[24+geometry.length];
        s[0]=h.getId();s[1]=h.getSuperLayerId();s[2]=h.getLayerId();s[3]=h.getWireId();
        s[4]=bits(h.getDoca());s[5]=bits(h.getRawADC());s[6]=bits(h.getADC());s[7]=bits(h.getTime());
        s[8]=bits(h.getToT());s[9]=bits(h.getRadius());s[10]=h.getNbOfWires();s[11]=h.is_NoUsed()?1:0;
        s[12]=bits(h.getX());s[13]=bits(h.getY());s[14]=bits(h.getPhi());s[15]=bits(h.getResidual());
        s[16]=bits(h.getResidual_LR());s[17]=h.getTrackId();s[18]=bits(h.getResidualLoo());
        s[19]=bits(h.getDocaLoo());s[20]=h.getLooFitId();s[21]=h.getLooStatus();s[22]=line==null?0:1;s[23]=geometry.length;
        for(int i=0;i<geometry.length;i++)s[24+i]=bits(geometry[i]);
        return s;
    }
    private static long[] trackState(Track p){
        ArrayList<Long> values=new ArrayList<>();
        values.add((long)p.get_trackId());
        for(double v:new double[]{p.get_X0(),p.get_Y0(),p.get_Z0(),p.get_px(),p.get_py(),p.get_pz(),
                p.get_chi2(),p.get_sum_residuals(),p.get_path(),p.get_p_drift()})values.add(bits(v));
        RealMatrix covariance=p.getErrorCovarianceMatrix();
        values.add(covariance==null?-1L:(long)covariance.getRowDimension());
        values.add(covariance==null?-1L:(long)covariance.getColumnDimension());
        if(covariance!=null)for(int i=0;i<covariance.getRowDimension();i++)for(int j=0;j<covariance.getColumnDimension();j++)values.add(bits(covariance.getEntry(i,j)));
        long[] result=new long[values.size()];for(int i=0;i<result.length;i++)result[i]=values.get(i);return result;
    }
    private static final class ParentState {
        final List<Hit> original;final List<Line3D> lines;final List<long[]> hits;final long[] track;
        ParentState(Track p){
            original=new ArrayList<>(p.getHits());lines=new ArrayList<>();hits=new ArrayList<>();track=trackState(p);
            for(Hit h:original){lines.add(h.getLine());hits.add(hitState(h));}
        }
        void requireUnchanged(Track p){
            if(!Arrays.equals(track,trackState(p))||original.size()!=p.getHits().size())throw new IllegalStateException("Pair probe changed original parent state or hit membership");
            for(int i=0;i<original.size();i++)if(original.get(i)!=p.getHits().get(i)||lines.get(i)!=original.get(i).getLine()||!Arrays.equals(hits.get(i),hitState(original.get(i))))
                throw new IllegalStateException("Pair probe changed original hit, list order, geometry or measurement at index "+i);
        }
    }

    public static void flush(){
        if(!enabled)return;
        try {probes.flush();memberships.flush();}
        catch(IOException failure){throw new TraceObserver.ObserverFailure(failure);}
    }
    private static JSONObject origins() throws Exception {
        JSONObject result=new JSONObject();
        for(Class<?> c:List.of(NativePairProbe.class,PreClusterFinder.class,PreCluster.class,AHDCClusterFinder.class,AHDCCluster.class,Hit.class)) {
            MessageDigest digest=MessageDigest.getInstance("SHA-256");
            try(InputStream in=c.getResourceAsStream("/"+c.getName().replace('.','/')+".class")){
                if(in==null)throw new IOException("Cannot read loaded probe class: "+c.getName());
                byte[] buffer=new byte[8192];int n;while((n=in.read(buffer))!=-1)digest.update(buffer,0,n);
            }
            StringBuilder hash=new StringBuilder();for(byte b:digest.digest())hash.append(String.format("%02x",b&255));
            result.put(c.getName(),new JSONObject().put("code_source",String.valueOf(c.getProtectionDomain().getCodeSource().getLocation())).put("class_sha256",hash.toString()));
        }
        return result;
    }
    public static void close(){
        if(!enabled)return;
        try {
            probes.close();memberships.close();
            JSONObject receipt=new JSONObject();
            receipt.put("status","DIAGNOSTIC_CLOSED").put("study_success_claim",false)
                .put("variant",variant).put("parents",parents).put("probe_cases",cases)
                .put("probe_failed_cases",failedCases).put("accepted_membership_rows",memberships.rows())
                .put("extra_native_clustering_calls",clusteringCalls).put("extra_native_diagnostic_calls",true)
                .put("helix_or_trajectory_fit_calls",0).put("fresh_hit_and_geometry_copies_per_case",true)
                .put("original_parent_and_hit_state_checks_completed",verifiedParents)
                .put("original_state_preservation_failures",preservationFailures)
                .put("all_started_parent_state_checks_passed",verifiedParents==parents&&preservationFailures==0)
                .put("expected_probe_cases_for_started_parents",parents*9)
                .put("native_reconstruction_objects_returned",false)
                .put("meaning","Independent native full-parent/omission clustering probes, not actual LOO attempt status or GNN seed counts; no numerical fit was run")
                .put("class_origins",origins());
            Files.writeString(directory.resolve("Native_Pair_Probe_Receipt.json"),receipt.toString(2)+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        }catch(Exception failure){throw new TraceObserver.ObserverFailure(failure);}
        finally{enabled=false;}
    }
}
