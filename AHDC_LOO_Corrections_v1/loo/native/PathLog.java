package org.jlab.ahdc.followup;
import java.io.*;
import java.nio.file.*;
import java.util.*;
/** Single threaded NativeStudy. Observe only the first (central) propagation per armed predict.
 * Shadow both native rollback snapshots by length. Never retain a mutable state reference. */
public final class PathLog {
 private static boolean armed, tracing, reached;
 private static int prev, older;
 private static final ArrayList<double[]> states=new ArrayList<>();
 private static DataOutputStream out;
 public static void open(Path dir)throws IOException{
   out=new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(dir.resolve("steps.bin"),StandardOpenOption.CREATE_NEW)));
 }
 public static void flush()throws IOException{if(out!=null)out.flush();}
 public static void close()throws IOException{if(out!=null)out.close();}
 public static void arm(){states.clear(); armed=true;tracing=false;reached=false;}
 public static void start(double[] y){
   tracing=armed;armed=false;
   if(tracing){states.add(y.clone());prev=older=1;}
 }
 public static void step(double[] y){
   if(tracing){older=prev;prev=states.size();states.add(y.clone());}
 }
 public static void back(boolean two){
   if(tracing)states.subList(two?older:prev,states.size()).clear();
 }
 public static void stop(boolean ok){if(tracing)reached=ok;tracing=false;}
 public static void clear(){armed=tracing=false;states.clear();}
 public static boolean save(double[] last){
   if(states.isEmpty()||!Arrays.equals(last,states.get(states.size()-1)))throw new AssertionError("Central prediction trace mismatch");
   try{
    out.writeInt(states.size());
    for(double[] v:states){if(v.length!=6)throw new AssertionError();for(double x:v)out.writeDouble(x);}
   }catch(IOException e){throw new IOError(e);}
   clear();return reached;
 }
}
