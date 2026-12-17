package org.jlab.ahdc.followup;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.InputStream;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.nio.file.StandardOpenOption;
import java.security.MessageDigest;
import java.time.Instant;
import java.text.SimpleDateFormat;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;
import org.json.JSONArray;
import org.json.JSONObject;
import org.jlab.clas.reco.ReconstructionEngine;
import org.jlab.clas.swimtools.MagFieldsEngine;
import org.jlab.detector.calib.utils.DatabaseConstantProvider;
import org.jlab.io.base.DataEvent;
import org.jlab.io.hipo.HipoDataEvent;
import org.jlab.jnp.hipo4.data.Bank;
import org.jlab.jnp.hipo4.data.DataType;
import org.jlab.jnp.hipo4.data.Event;
import org.jlab.jnp.hipo4.data.Schema;
import org.jlab.jnp.hipo4.data.SchemaFactory;
import org.jlab.jnp.hipo4.io.HipoReader;
import org.jlab.jnp.hipo4.io.HipoWriter;
import org.jlab.rec.ahdc.KalmanFilter.LeaveOneLayerOutFitter;
import org.jlab.service.ahdc.AHDCEngine;
import org.jlab.service.atof.ATOFEngine;
import org.jlab.service.alert.ALERTEngine;
import org.jlab.utils.groups.IndexedTable;

/** Fresh farm runner: official HIPO and pinned native engines; no numerical repairs. */
public final class NativeStudy {
    private static final String[] KEY={"event_ordinal","run","event","source_sha256","variant"};
    private static final Set<String> LOO_FIELDS=Set.of("residual_loo","doca_loo","loo_fitid","loo_status");
    private static final Set<String> REBUILT_BANKS=Set.of("ATOF::hits","ATOF::clusters","AHDC::hits","AHDC::preclusters","AHDC::clusters","AHDC::track","AHDC::interclusters","AHDC::docaclusters","AHDC::ai:prediction","AHDC::mc","AHDC::kftrack","AHDC::kftrack_loo","ALERT::projections","ALERT::ai:projections","ALERT::ai:prepid","ALERT::ai:pid");
    private static final class ConfiguredAlert extends ALERTEngine {
        private final Map<String,String> cfg;
        ConfiguredAlert(Map<String,String> c){cfg=c;}
        @Override public String getEngineConfigString(String key,String def){return cfg.getOrDefault(key,def);}
        @Override public String getEngineConfigString(String key){return getEngineConfigString(key,null);}
    }
    private static final class ConfiguredFields extends MagFieldsEngine {
        private final Map<String,String> cfg;
        ConfiguredFields(Map<String,String> c){cfg=c;}
        @Override public String getEngineConfigString(String key,String def){return cfg.getOrDefault(key,def);}
        @Override public String getEngineConfigString(String key){return getEngineConfigString(key,null);}
    }
    private record Identity(long ordinal,int run,int event,int tag,String hash){}
    public static void main(String[] args) throws Exception {
        Locale.setDefault(Locale.ROOT);
        if(args.length!=2)throw new IllegalArgumentException("NativeStudy reconstruct|compare|tables CONFIG.json");
        JSONObject c=new JSONObject(Files.readString(Path.of(args[1]),StandardCharsets.UTF_8));
        switch(args[0]){case "reconstruct":reconstruct(c);break;case "compare":NativeCompare.compare(c);break;case "tables":checkEnvironment(c);tables(c);break;default:throw new IllegalArgumentException("Unknown command: "+args[0]);}
    }
    private static Path path(JSONObject c,String key){return Path.of(c.getString(key)).toAbsolutePath().normalize();}
    private static String hex(byte[] b){StringBuilder s=new StringBuilder();for(byte x:b)s.append(String.format("%02x",x&255));return s.toString();}
    private static String sha(Path path) throws Exception {MessageDigest d=MessageDigest.getInstance("SHA-256");try(InputStream in=Files.newInputStream(path)){byte[] b=new byte[1024*1024];int n;while((n=in.read(b))!=-1)d.update(b,0,n);}return hex(d.digest());}
    private static String eventSha(Event e) throws Exception {MessageDigest d=MessageDigest.getInstance("SHA-256");ByteBuffer b=e.getEventBuffer().duplicate();b.position(0);b.limit(e.getEventBufferSize());d.update(b);return hex(d.digest());}
    private static void json(Path p,JSONObject obj) throws IOException {Files.createDirectories(p.toAbsolutePath().getParent());Files.writeString(p,obj.toString(2)+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);}
    private static int requested(JSONObject c,int total){Object v=c.opt("events");if(v==null||"ALL".equalsIgnoreCase(v.toString()))return total;long n=Long.parseLong(v.toString());if(n<1||n>total)throw new IllegalArgumentException("Requested events "+n+" outside 1.."+total);return Math.toIntExact(n);}
    private static void checkEnvironment(JSONObject c) throws Exception {
        Path db=path(c,"db"), runtime=path(c,"runtime_dir");
        if(!Files.isRegularFile(db))throw new IOException("No private database: "+db);
        if(!("sqlite:///"+db).equals(System.getenv("CCDB_CONNECTION")))throw new IllegalStateException("CCDB_CONNECTION must equal sqlite:/// plus the configured absolute private DB path");
        if(!runtime.equals(Path.of(System.getenv("CLAS12DIR")).toAbsolutePath().normalize()))throw new IllegalStateException("CLAS12DIR differs from runtime_dir");
        for(String key:List.of("ahdc_timestamp","other_timestamp")){String value=c.getString(key);SimpleDateFormat f=new SimpleDateFormat("MM/dd/yyyy-HH:mm:ss",Locale.ROOT);f.setLenient(false);if(!f.format(f.parse(value)).equals(value))throw new IllegalArgumentException("Invalid native timestamp "+key);}
    }
    private static List<ReconstructionEngine> engines(JSONObject c) {
        String variant=c.getString("variation"), ahdcDate=c.getString("ahdc_timestamp"), otherDate=c.getString("other_timestamp");
        MagFieldsEngine fields=new ConfiguredFields(Map.of("magfieldSolenoidMap",c.optString("solenoid_map","Symm_solenoid_r601_phi1_z1201_13June2018.dat"),"magfieldTorusMap",c.optString("torus_map","Full_torus_r251_phi181_z251_25Jan2021.dat")));
        ATOFEngine atof=new ATOFEngine(); AHDCEngine ahdc=new AHDCEngine();
        ALERTEngine alert=new ConfiguredAlert(Map.of("Mode",c.optString("mode","AI_GNN"),"AHDCLeaveOneLayerOut",Boolean.toString(c.getBoolean("loo"))));
        List<ReconstructionEngine> result=List.of(fields,atof,ahdc,alert);
        for(ReconstructionEngine e:result){if(!e.init()||e.getFatal())throw new IllegalStateException("Native engine init failed: "+e.getClass().getName());e.setVariation(variant);e.setTimeStamp(e==ahdc?ahdcDate:otherDate);}
        return result;
    }
    private static JSONObject origins() throws Exception {
        JSONObject out=new JSONObject();
        for(Class<?> c:List.of(org.jlab.rec.ahdc.KalmanFilter.Propagator.class,NativeStudy.class,TraceObserver.class,NativePairProbe.class,ALERTEngine.class,AHDCEngine.class,ATOFEngine.class,MagFieldsEngine.class,LeaveOneLayerOutFitter.class,org.jlab.rec.ahdc.KalmanFilter.KalmanFilter.class,org.jlab.rec.ahdc.HelixFit.HelixFitJava.class,org.jlab.rec.ahdc.Hit.HitReader.class,org.jlab.rec.ahdc.Hit.Hit.class,org.jlab.rec.alert.Track.Track.class,org.jlab.rec.ahdc.PreCluster.PreClusterFinder.class,org.jlab.rec.ahdc.AHDCCluster.AHDCClusterFinder.class,org.jlab.rec.ahdc.DocaCluster.DocaClusterRefiner.class,Event.class,HipoReader.class,HipoWriter.class)){
            JSONObject row=new JSONObject();row.put("code_source",String.valueOf(c.getProtectionDomain().getCodeSource().getLocation()));
            try(InputStream in=c.getResourceAsStream("/"+c.getName().replace('.','/')+".class")){if(in==null)throw new IOException("Cannot read loaded class bytes: "+c.getName());MessageDigest d=MessageDigest.getInstance("SHA-256");in.transferTo(new java.io.OutputStream(){public void write(int b){d.update((byte)b);}public void write(byte[]b,int o,int n){d.update(b,o,n);}});row.put("class_sha256",hex(d.digest()));}
            out.put(c.getName(),row);
        }
        return out;
    }
    private static SchemaFactory outputSchemas(SchemaFactory source,Path runtime){
        SchemaFactory available=new SchemaFactory();available.initFromDirectory(runtime.resolve("etc/bankdefs/hipo4").toString());
        SchemaFactory out=new SchemaFactory();for(Schema s:source.getSchemaList())if(!REBUILT_BANKS.contains(s.getName()))out.addSchema(s);
        for(Schema s:available.getSchemaList())if(REBUILT_BANKS.contains(s.getName())||!out.hasSchema(s.getName()))out.addSchema(s);
        for(String name:REBUILT_BANKS)if(!out.hasSchema(name))throw new IllegalStateException("Runtime dictionary missing "+name);
        return out;
    }
    private static void requireMetadataLayouts(Event event,SchemaFactory source,SchemaFactory output){
        for(String name:REBUILT_BANKS){if(!source.hasSchema(name)||!event.hasBank(source.getSchema(name)))continue;Schema a=source.getSchema(name),b=output.getSchema(name);boolean same=a.getGroup()==b.getGroup()&&a.getItem()==b.getItem()&&Arrays.equals(a.getEntryArray(),b.getEntryArray());if(same)for(String field:a.getEntryArray())if(a.getType(field)!=b.getType(field))same=false;if(!same)throw new IllegalStateException("Metadata record contains a reconstructed bank whose runtime layout differs: "+name);}
    }
    private static void maskHits(DataEvent data,int mask,java.util.Set<Integer> targets,SchemaFactory schemas)throws Exception{
        String name="AHDC::hits";
        if(!data.hasBank(name))throw new IOException("Missing input hits");
        var a=data.getBank(name);
        int count=0;
        for(int i=0;i<a.rows();i++)if(!(mask>100 ? a.getShort("id",i)==mask-100 : 10*a.getByte("superlayer",i)+a.getByte("layer",i)==mask))count++;
        if(count==0 || (mask>0 && count==a.rows()))throw new IOException("No usable layer omission");
        for(int i=0;i<a.rows();i++)if(10*a.getByte("superlayer",i)+a.getByte("layer",i)==mask && targets.contains((int)a.getShort("id",i))){
            TraceObserver.hidden.add(new double[]{a.getShort("id",i),a.getByte("superlayer",i),a.getByte("layer",i),a.getInt("wire",i),a.getDouble("doca",i),a.getInt("adc",i),a.getDouble("time",i),a.getDouble("timeOverThreshold",i)});
        }
        if(TraceObserver.hidden.size()!=targets.size())throw new IOException("Missing target hit");
        if(mask>=0){
            var b=data.createBank(name,count);
            int j=0;
            for(int i=0;i<a.rows();i++){
                if((mask>100 ? a.getShort("id",i)==mask-100 : 10*a.getByte("superlayer",i)+a.getByte("layer",i)==mask))continue;
                for(String f:schemas.getSchema(name).getEntryArray()){
                    switch(f){
                        case "superlayer","layer","loo_status" -> b.setByte(f,j,a.getByte(f,i));
                        case "id" -> b.setShort(f,j,a.getShort(f,i));
                        case "wire","adc","trackid","loo_fitid" -> b.setInt(f,j,a.getInt(f,i));
                        case "doca","residual","residual_LR","residual_loo","doca_loo","time","timeOverThreshold" -> b.setDouble(f,j,a.getDouble(f,i));
                        default -> throw new IOException("Unexpected hit field "+f);
                    }
                }
                j++;
            }
            data.removeBank(name);data.appendBank(b);
        }
        var h=data.getBank(name);
        if(h.rows()!=count)throw new IOException("Readback hit count");
        for(int i=0;i<count;i++)if(10*h.getByte("superlayer",i)+h.getByte("layer",i)==mask)throw new IOException("mask failed");
    }
    private static void reconstruct(JSONObject c) throws Exception {
        checkEnvironment(c);Path input=path(c,"input"), out=path(c,"output_dir"), finalHipo=path(c,"output_hipo");
        Files.createDirectories(out);if(!Files.isRegularFile(input))throw new IOException("Missing input "+input);
        if(Files.exists(finalHipo)||Files.exists(out.resolve("receipt.json")))throw new IOException("Refusing existing stage output");
        String sourceStartHash=sha(input),databaseStartHash=sha(path(c,"db"));
        if(c.has("input_sha256")&&!c.getString("input_sha256").equals(sourceStartHash))throw new IllegalStateException("Input SHA256 mismatch");
        Files.createDirectories(finalHipo.getParent());Path partial=finalHipo.resolveSibling(finalHipo.getFileName()+".partial");if(Files.exists(partial))throw new IOException("Existing interrupted private output: "+partial);
        json(out.resolve("stage_config.json"),c);json(out.resolve("class_origins.json"),origins());
        tables(c);
        List<ReconstructionEngine> engines=engines(c);
        List<Identity> identities=new ArrayList<>();List<String> outputHashes=new ArrayList<>();
        HipoReader reader=new HipoReader();HipoWriter writer=null;boolean writerOpen=false;
        String variant=c.getString("variant");boolean observer=c.getBoolean("observer");TraceObserver.open(out,variant,observer);
        long start=System.nanoTime();int n=0,physics=0;
        int mask=c.optInt("mask",0);
        Map<Integer,String> wanted=new java.util.HashMap<>();
        Map<Integer,Set<Integer>> idsByOrd=new java.util.HashMap<>();
        if(mask>0)for(String line:Files.readAllLines(path(c,"plan"))){
            String[] f=line.split(",");
            int k=Integer.parseInt(f[0]);
            if(Integer.parseInt(f[2])==mask){wanted.put(k,f[1]);idsByOrd.computeIfAbsent(k,z->new java.util.HashSet<>()).add(Integer.parseInt(f[3]));}
        }
        try{
            reader.open(input.toString());if(reader.getErrorCode()!=HipoReader.NO_ERROR)throw new IOException("HIPO reader open error "+reader.getErrorCode());
            int count=requested(c,reader.getEventCount());SchemaFactory schemas=outputSchemas(reader.getSchemaFactory(),path(c,"runtime_dir"));
            writer=new HipoWriter(schemas);writer.setCompressionType(2);writer.open(partial.toString());writerOpen=true;
            while(n<count){if(!reader.hasNext())throw new IOException("Premature source EOF");Event e=new Event();reader.nextEvent(e);n++;
                Bank rb=bank(e,reader.getSchemaFactory(),"RUN::config");int run=rb==null||rb.getRows()==0?0:(int)value(rb,"run",0), event=rb==null||rb.getRows()==0?0:(int)value(rb,"event",0);
                if(run>0&&run!=c.getInt("run"))throw new IllegalStateException("Unexpected physics run "+run+" at ordinal "+n);
                Identity id=new Identity(n,run,event,e.getEventTag(),eventSha(e));identities.add(id);TraceObserver.beginEvent(n,run,event,id.hash());
                if(run<=0)requireMetadataLayouts(e,reader.getSchemaFactory(),schemas);
                HipoDataEvent data=new HipoDataEvent(e,schemas);
                if(run>0){TraceObserver.particles("skim",data);physics++;for(ReconstructionEngine engine:engines){engine.dropBanks(data);if(!engine.checkRunNumber(data))throw new IllegalStateException("Native run check rejected "+run);if(engine instanceof ConfiguredAlert && wanted.containsKey(n)){
                    if(!id.hash().equals(wanted.remove(n)))throw new IOException("Source changed");
                    maskHits(data,mask,idsByOrd.get(n),schemas);
                }
                engine.processDataEventUser(data);if(engine.getFatal())throw new IllegalStateException("Native engine fatal state: "+engine.getClass().getName());}}
                outputHashes.add(eventSha(data.getHipoEvent()));writer.addEvent(data.getHipoEvent());
                if(n%100==0||n==count){TraceObserver.flush();System.out.printf(Locale.ROOT,"EVENT %d / %d | %s | %.1f s%n",n,count,variant,(System.nanoTime()-start)/1e9);}
            }
            if(!wanted.isEmpty())throw new IOException("Mask events missing");writer.close();writerOpen=false;
        }finally{if(writerOpen)writer.close();reader.close();TraceObserver.close();}
        JSONObject totals=readbackAndExport(partial,out,variant,identities,outputHashes);
        String sourceEndHash=sha(input),databaseEndHash=sha(path(c,"db"));
        if(!sourceStartHash.equals(sourceEndHash)||!databaseStartHash.equals(databaseEndHash))throw new IllegalStateException("Source HIPO or private database changed during this stage");
        Files.move(partial,finalHipo,StandardCopyOption.ATOMIC_MOVE);
        JSONObject receipt=new JSONObject();receipt.put("status","COMPLETE_VERIFIED");receipt.put("events",n);receipt.put("physics_records",physics);receipt.put("metadata_records",n-physics);receipt.put("variant",variant);receipt.put("output_hipo",finalHipo.toString());receipt.put("output_sha256",sha(finalHipo));receipt.put("source_file",input.toString());receipt.put("source_file_sha256",sourceEndHash);receipt.put("db_sha256",databaseEndHash);receipt.put("source_and_private_db_unchanged_during_stage",true);receipt.put("raw_output_events_reopened_and_hash_compared",n);receipt.put("numerical_bug_fixes",new JSONArray(java.util.List.of("01","02","03","04","05","06","07")));receipt.put("counts",totals);receipt.put("completed_utc",Instant.now().toString());receipt.put("class_origins",origins());
        json(out.resolve("receipt.json"),receipt);System.out.println("COMPLETE VERIFIED_RECONSTRUCTION "+variant+" events="+n);
    }
    private static Bank bank(Event e,SchemaFactory sf,String name){if(!sf.hasSchema(name))return null;Schema s=sf.getSchema(name);if(!e.hasBank(s))return null;Bank b=new Bank(s);e.read(b);return b;}
    private static Number number(Bank b,String f,int r){return NativeCompare.number(b,f,r);}
    private static double value(Bank b,String f,int r){return number(b,f,r).doubleValue();}
    private static String[] cat(String[] a,String[] b){String[] o=Arrays.copyOf(a,a.length+b.length);System.arraycopy(b,0,o,a.length,b.length);return o;}
    private static Object[] keyed(Identity id,String variant,Object... rest){Object[] o=new Object[KEY.length+rest.length];o[0]=id.ordinal();o[1]=id.run();o[2]=id.event();o[3]=id.hash();o[4]=variant;System.arraycopy(rest,0,o,KEY.length,rest.length);return o;}
    private static JSONObject readbackAndExport(Path file,Path out,String variant,List<Identity> ids,List<String> hashes) throws Exception {
        JSONObject totals=new JSONObject();HipoReader r=new HipoReader();
        try(CsvTable events=new CsvTable(out.resolve("events.csv"),cat(KEY,new String[]{"event_tag","output_sha256","normal_tracks","normal_hits","ahdc_hit_rows","loo_attempts"}));
            CsvTable tracks=new CsvTable(out.resolve("normal_tracks.csv"),cat(KEY,new String[]{"track_id","x_mm","y_mm","z_mm","px_mev","py_mev","pz_mev","chi2","nhits","sum_residuals_mm","path_mm","sum_adc"}));
            CsvTable hits=new CsvTable(out.resolve("normal_hits.csv"),cat(KEY,new String[]{"track_id","hit_id","layer_code","wire","time_ns","doca_mm","residual_mm","residual_lr_mm","adc","time_over_threshold_ns"}));
            CsvTable allHits=new CsvTable(out.resolve("all_ahdc_hits.csv"),cat(KEY,new String[]{"track_id","hit_id","layer_code","wire","time_ns","doca_mm","residual_mm","residual_lr_mm","adc","time_over_threshold_ns","associated_with_kf"}));
            CsvTable fits=new CsvTable(out.resolve("loo_fits.csv"),cat(KEY,new String[]{"parent_track_id","fit_id","omitted_layer_code","layer_code","status","x_mm","y_mm","z_mm","px_mev","py_mev","pz_mev","chi2","retained_count","omitted_count","n_seed_clusters","atof_match","sum_residuals_mm"}));
            CsvTable looHits=new CsvTable(out.resolve("loo_hits.csv"),cat(KEY,new String[]{"parent_track_id","track_id","fit_id","layer_code","hit_id","wire","status","time_ns","doca_mm","predicted_doca_mm","residual_loo_mm","normal_residual_mm","adc"}))) {
            r.open(file.toString());if(r.getErrorCode()!=HipoReader.NO_ERROR||r.getEventCount()!=ids.size())throw new IOException("Reopened HIPO event count mismatch");
            int i=0;while(r.hasNext()){Event e=new Event();r.nextEvent(e);Identity id=ids.get(i);String h=eventSha(e);if(!h.equals(hashes.get(i)))throw new IllegalStateException("Output raw event readback mismatch at ordinal "+(i+1));
                Bank t=bank(e,r.getSchemaFactory(),"AHDC::kftrack"),b=bank(e,r.getSchemaFactory(),"AHDC::hits"),f=bank(e,r.getSchemaFactory(),"AHDC::kftrack_loo");
                Set<Integer> kfIds=new java.util.HashSet<>();if(t!=null)for(int row=0;row<t.getRows();row++)kfIds.add((int)value(t,"trackid",row));
                int associatedRows=0;if(b!=null)for(int row=0;row<b.getRows();row++)if(value(b,"trackid",row)>0&&kfIds.contains((int)value(b,"trackid",row)))associatedRows++;
                events.row(keyed(id,variant,e.getEventTag(),h,t==null?0:t.getRows(),associatedRows,b==null?0:b.getRows(),f==null?0:f.getRows()));
                if(t!=null)for(int row=0;row<t.getRows();row++)tracks.row(keyed(id,variant,number(t,"trackid",row),number(t,"x",row),number(t,"y",row),number(t,"z",row),number(t,"px",row),number(t,"py",row),number(t,"pz",row),number(t,"chi2",row),number(t,"n_hits",row),number(t,"sum_residuals",row),number(t,"path",row),number(t,"sum_adc",row)));
                if(b!=null)for(int row=0;row<b.getRows();row++){int layer=(int)value(b,"superlayer",row)*10+(int)value(b,"layer",row);
                    boolean associated=value(b,"trackid",row)>0&&kfIds.contains((int)value(b,"trackid",row));
                    allHits.row(keyed(id,variant,number(b,"trackid",row),number(b,"id",row),layer,number(b,"wire",row),number(b,"time",row),number(b,"doca",row),number(b,"residual",row),number(b,"residual_LR",row),number(b,"adc",row),number(b,"timeOverThreshold",row),associated));
                    if(associated)hits.row(keyed(id,variant,number(b,"trackid",row),number(b,"id",row),layer,number(b,"wire",row),number(b,"time",row),number(b,"doca",row),number(b,"residual",row),number(b,"residual_LR",row),number(b,"adc",row),number(b,"timeOverThreshold",row)));
                    if(associated&&b.getSchema().hasEntry("loo_status")&&(value(b,"loo_status",row)!=0||value(b,"loo_fitid",row)!=0))looHits.row(keyed(id,variant,number(b,"trackid",row),number(b,"trackid",row),number(b,"loo_fitid",row),layer,number(b,"id",row),number(b,"wire",row),number(b,"loo_status",row),number(b,"time",row),number(b,"doca",row),number(b,"doca_loo",row),number(b,"residual_loo",row),number(b,"residual",row),number(b,"adc",row)));
                }
                if(f!=null)for(int row=0;row<f.getRows();row++){int layer=(int)value(f,"superlayer",row)*10+(int)value(f,"layer",row);fits.row(keyed(id,variant,number(f,"parenttrackid",row),number(f,"fitid",row),layer,layer,number(f,"status",row),number(f,"x",row),number(f,"y",row),number(f,"z",row),number(f,"px",row),number(f,"py",row),number(f,"pz",row),number(f,"chi2",row),number(f,"n_hits",row),number(f,"n_omitted",row),number(f,"n_seed_clusters",row),number(f,"atof_match",row),number(f,"sum_residuals",row)));}
                i++;if(i%100==0||i==ids.size())System.out.printf("READBACK %d / %d%n",i,ids.size());
            }
            if(i!=ids.size())throw new IOException("Readback early EOF");totals.put("normal_tracks",tracks.rows());totals.put("normal_hits",hits.rows());totals.put("all_ahdc_hit_rows",allHits.rows());totals.put("unassociated_ahdc_hit_rows",allHits.rows()-hits.rows());totals.put("loo_fits",fits.rows());totals.put("loo_hits",looHits.rows());
        }finally{r.close();}return totals;
    }
    private static void request(JSONArray a,String engine,String path,int indices,String variation,String timestamp){a.put(new JSONObject().put("engine",engine).put("path",path).put("nindex",indices).put("variation",variation).put("timestamp",timestamp));}
    private static JSONArray defaultRequests(JSONObject c){JSONArray a=new JSONArray();String v=c.getString("variation"),d=c.getString("ahdc_timestamp"),o=c.getString("other_timestamp");request(a,"MAGFIELDS","/geometry/shifts/solenoid",3,v,o);for(String p:List.of("effective_velocity","time_walk","attenuation","time_offsets"))request(a,"ATOF","/calibration/alert/atof/"+p,p.equals("time_walk")||p.equals("time_offsets")?4:3,v,o);for(String p:List.of("time_offsets","time_to_distance_wire","raw_hit_cuts","gains","time_over_threshold"))request(a,"AHDC","/calibration/alert/ahdc/"+p,3,v,d);request(a,"ALERT","/calibration/alert/ahdc/gains",3,v,o);request(a,"GEOMETRY","/geometry/alert/ahdc/layer_alignment",2,"default","");request(a,"GEOMETRY","/geometry/alert/ahdc/wire_alignment",3,"default","");return a;}
    // Same geometry access as CalibrationPreflight and the detector geometry factory.
    private static int exportAlignment(DatabaseConstantProvider cp,String path,Path target) throws IOException {
        boolean layer=path.equals("/geometry/alert/ahdc/layer_alignment");
        if(!layer && !path.equals("/geometry/alert/ahdc/wire_alignment"))
            throw new IOException("Unexpected alignment table "+path);
        int count=layer?8:576;
        List<String> required=layer?List.of("sector","layer","upstream_rotZ","downstream_rotZ")
                                   :List.of("sector","layer","component","rotZ");
        cp.loadTable(path);
        List<String> names=new ArrayList<>();
        for(String key:cp.getEntrySet()) if(key.startsWith(path+"/")) names.add(key.substring(path.length()+1));
        Collections.sort(names);
        if(!names.containsAll(required))throw new IOException("Missing alignment fields in "+path+" received "+names);
        for(String name:names) if(cp.length(path+"/"+name)!=count)throw new IOException("Unexpected row count in "+path+"/"+name);
        try(BufferedWriter out=Files.newBufferedWriter(target,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW)){
            out.write(String.join("\t",names));out.newLine();
            for(int i=0;i<count;i++){
                List<String> row=new ArrayList<>();
                for(String name:names){
                    String key=path+"/"+name;
                    String raw=cp.getString(key,i);
                    if(raw==null||raw.isBlank()||raw.contains("\t")||raw.contains("\n")||raw.contains("\r"))
                        throw new IOException("Invalid cell "+key+" row "+i);
                    if(name.endsWith("rotZ")&&!Double.isFinite(cp.getDouble(key,i)))
                        throw new IOException("Nonfinite rotation "+key+" row "+i);
                    row.add(raw);
                }
                out.write(String.join("\t",row));out.newLine();
            }
        }
        return count;
    }
    @SuppressWarnings("unchecked") private static void tables(JSONObject c) throws Exception {
        Path out=path(c,"output_dir").resolve("effective_tables");Files.createDirectories(out);JSONArray requests=c.has("effective_requests")?c.getJSONArray("effective_requests"):defaultRequests(c),index=new JSONArray();
        for(int i=0;i<requests.length();i++){JSONObject request=requests.getJSONObject(i);String p=request.getString("path"),v=request.getString("variation"),date=request.optString("timestamp","");String file=String.format(Locale.ROOT,"%02d_%s_%s.tsv",i,request.optString("engine","TABLE"),p.substring(p.lastIndexOf('/')+1));Path target=out.resolve(file);if(Files.exists(target))throw new IOException("Existing effective table "+target);DatabaseConstantProvider cp=new DatabaseConstantProvider(c.getInt("run"),v,date);IndexedTable t;
            if(p.equals("/geometry/alert/ahdc/layer_alignment")||p.equals("/geometry/alert/ahdc/wire_alignment")){
                try{
                    int count=exportAlignment(cp,p,target);
                    index.put(new JSONObject(request.toString()).put("file",file).put("rows",count)
                              .put("columns",cp.getEntrySet().stream().filter(k->k.startsWith(p+"/")).count())
                              .put("sha256",sha(target)));
                    System.out.println("ALIGNMENT PASS "+p+" rows="+count);
                }finally{cp.disconnect();}
                continue;
            }
            try{t=cp.readTable(p,request.getInt("nindex"));}finally{cp.disconnect();}if(t.getRowCount()==0)throw new IllegalStateException("Empty effective native table: "+p);
            Map<Long,IndexedTable.IndexedEntry> rows=(Map<Long,IndexedTable.IndexedEntry>)t.getList().getMap();List<Long> keys=new ArrayList<>(rows.keySet());Collections.sort(keys);int ni=request.getInt("nindex");
            try(BufferedWriter w=Files.newBufferedWriter(target,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW)){w.write("# ");for(int col=0;col<t.getColumnCount();col++){if(col>0)w.write('\t');w.write(t.getColumnName(col));}w.newLine();for(long key:keys){for(int j=0;j<ni;j++){if(j>0)w.write('\t');w.write(Integer.toString(t.getList().getIndexGenerator().getIndex(key,j)));}IndexedTable.IndexedEntry row=rows.get(key);for(int j=0;j<row.getSize();j++){w.write('\t');w.write(row.getValue(j).toString());}w.newLine();}}
            JSONObject item=new JSONObject(request.toString());item.put("file",file);item.put("rows",t.getRowCount());item.put("columns",t.getColumnCount());item.put("sha256",sha(target));index.put(item);
        }
        JSONObject report=new JSONObject().put("run",c.getInt("run")).put("db",path(c,"db").toString()).put("db_sha256",sha(path(c,"db"))).put("tables",index);json(out.resolve("index.json"),report);
    }
}
