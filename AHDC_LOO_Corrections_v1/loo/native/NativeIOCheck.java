package org.jlab.ahdc.followup;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.ArrayList;
import java.util.List;
import org.json.JSONObject;
import org.jlab.jnp.hipo4.data.*;
import org.jlab.jnp.hipo4.io.*;

/** Small fixture gate exercising the actual output/comparison API, never study events. */
public final class NativeIOCheck {
    private static void require(boolean p,String why){if(!p)throw new IllegalStateException(why);}
    private static byte[] raw(Event e){byte[] out=new byte[e.getEventBufferSize()];e.getEventBuffer().duplicate().get(out);return out;}
    private static Path make(Path dir,String name,String change) throws Exception {
        SchemaFactory sf=new SchemaFactory();
        Schema.SchemaBuilder hb=new Schema.SchemaBuilder("AHDC::hits",22400,21);for(String f:List.of("residual","doca","residual_loo","doca_loo"))hb.addEntry(f,"D","");hb.addEntry("loo_fitid","I","");hb.addEntry("loo_status","B","");Schema hit=hb.build();sf.addSchema(hit);
        Schema values=new Schema.SchemaBuilder("CHECK::values",32000,1).addEntry("b","B","").addEntry("s","S","").addEntry("i","I","").addEntry("l","L","").addEntry("f","F","").addEntry("d","D","").build();sf.addSchema(values);
        Schema loo=new Schema.SchemaBuilder("AHDC::kftrack_loo",22400,99).addEntry("fitid","I","").build();sf.addSchema(loo);
        Path file=dir.resolve(name+".hipo");require(!Files.exists(file),"Fixture already exists "+file);HipoWriter w=new HipoWriter(sf);w.setCompressionType(2);w.open(file.toString());List<byte[]> expected=new ArrayList<>();
        for(int i=0;i<4;i++){Event e=new Event();e.setEventTag(i%2);Bank h=new Bank(hit,1);h.putDouble("residual",0,change.equals("ordinary")&&i==2?2.0:1.0);h.putDouble("doca",0,.5);h.putDouble("residual_loo",0,change.equals("loo")?123.0:1.0);h.putDouble("doca_loo",0,change.equals("loo")?456.0:1.5);h.putInt("loo_fitid",0,change.equals("loo")?2:1);h.putByte("loo_status",0,(byte)1);e.write(h);
            Bank v=new Bank(values,1);v.putByte("b",0,(byte)-12);v.putShort("s",0,(short)-1234);v.putInt("i",0,123456789);v.putLong("l",0,9007199254740993L+(change.equals("long")&&i==2?1:0));v.putFloat("f",0,change.equals("zero")&&i==2?0.0f:-0.0f);v.putDouble("d",0,change.equals("nan")?Double.longBitsToDouble(0x7ff8000000001234L):Double.NaN);e.write(v);
            if(!change.equals("loo")){Bank l=new Bank(loo,1);l.putInt("fitid",0,1);e.write(l);}expected.add(raw(e));w.addEvent(e);
        }w.close();HipoReader r=new HipoReader();r.open(file.toString());require(r.getErrorCode()==HipoReader.NO_ERROR&&r.getEventCount()==4,"Fixture readback count");int i=0;while(r.hasNext()){Event e=new Event();r.nextEvent(e);require(Arrays.equals(expected.get(i++),raw(e)),"HIPO changed event payload/order");}r.close();require(i==4,"Fixture EOF");return file;
    }
    private static void check(Path root,String name,Path left,Path right,boolean ignore,boolean expectedPass)throws Exception {
        Path output=root.resolve(name);Files.createDirectories(output);JSONObject c=new JSONObject().put("left",left.toString()).put("right",right.toString()).put("output_dir",output.toString()).put("events","ALL").put("ignore_loo",ignore);Path config=output.resolve("config.json");Files.writeString(config,c.toString(2));boolean passed=true;try{NativeCompare.compare(c);}catch(IllegalStateException e){passed=false;}
        require(Files.isRegularFile(output.resolve("comparison.json")),"Comparator did not write a result");require(passed==expectedPass,"Unexpected comparator result: "+name);System.out.println("IO CONTRACT PASS "+name);
    }
    public static void main(String[] args)throws Exception {
        if(args.length!=1)throw new IllegalArgumentException("NativeIOCheck NEW_OUTPUT_DIRECTORY");Path out=Path.of(args[0]).toAbsolutePath();Files.createDirectory(out);Path reference=make(out,"reference","none"),nan=make(out,"nan","nan"),loo=make(out,"loo","loo"),ordinary=make(out,"ordinary","ordinary"),longValue=make(out,"long","long"),zero=make(out,"zero","zero");
        check(out,"identical",reference,reference,false,true);check(out,"paired_nan",reference,nan,false,true);check(out,"loo_exemption",reference,loo,true,true);check(out,"loo_full_difference",reference,loo,false,false);check(out,"ordinary_change_rejected",reference,ordinary,true,false);check(out,"precise_long_change_rejected",reference,longValue,true,false);check(out,"signed_zero_change_rejected",reference,zero,true,false);
        Files.writeString(out.resolve("PASS.json"),new JSONObject().put("status","PASS").put("contracts",7).put("ordered_raw_payload_readbacks",24).toString(2)+"\n");System.out.println("COMPLETE NATIVE_IO_CONTRACTS_PASS");
    }
}
