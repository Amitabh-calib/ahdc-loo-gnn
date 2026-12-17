package org.jlab.ahdc.followup;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.*;
import org.json.JSONObject;
import org.jlab.jnp.hipo4.data.*;
import org.jlab.jnp.hipo4.io.HipoReader;
/** Shared reopened-field comparator, independently fixture-tested with the official HIPO library. */
public final class NativeCompare {
    private static final Set<String> LOO_FIELDS=Set.of("residual_loo","doca_loo","loo_fitid","loo_status");
    private static Path path(JSONObject c,String key){return Path.of(c.getString(key)).toAbsolutePath().normalize();}
    private static int requested(JSONObject c,int total){Object v=c.opt("events");if(v==null||"ALL".equalsIgnoreCase(v.toString()))return total;long n=Long.parseLong(v.toString());if(n<1||n>total)throw new IllegalArgumentException("Requested events "+n+" outside 1.."+total);return Math.toIntExact(n);}
    private static void json(Path p,JSONObject obj) throws IOException {Files.createDirectories(p.toAbsolutePath().getParent());Files.writeString(p,obj.toString(2)+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);}
    public static Number number(Bank b,String field,int row){
        if(!b.getSchema().hasEntry(field))throw new IllegalArgumentException("Missing bank field "+b.getSchema().getName()+"."+field);
        DataType type=DataType.getTypeById(b.getSchema().getType(field));
        return switch(type){case BYTE->b.getByte(field,row);case SHORT->b.getShort(field,row);case INT->b.getInt(field,row);case LONG->b.getLong(field,row);case FLOAT->b.getFloat(field,row);case DOUBLE->b.getDouble(field,row);default->throw new IllegalArgumentException("Unsupported scalar type "+type);};
    }
    private static boolean same(Number a,Number b,DataType t){if(t==DataType.FLOAT){float x=a.floatValue(),y=b.floatValue();return (Float.isNaN(x)&&Float.isNaN(y))||Float.floatToRawIntBits(x)==Float.floatToRawIntBits(y);}if(t==DataType.DOUBLE){double x=a.doubleValue(),y=b.doubleValue();return (Double.isNaN(x)&&Double.isNaN(y))||Double.doubleToRawLongBits(x)==Double.doubleToRawLongBits(y);}return a.longValue()==b.longValue();}
    private static Map<String,Bank> banks(Event e,SchemaFactory sf,boolean ignore){Map<String,Bank> m=new LinkedHashMap<>();List<Schema> schemas=new ArrayList<>(sf.getSchemaList());schemas.sort(Comparator.comparing(Schema::getName));for(Schema s:schemas)if(!(ignore&&s.getName().equals("AHDC::kftrack_loo"))&&e.hasBank(s)){Bank b=new Bank(s);e.read(b);m.put(s.getName(),b);}return m;}
    public static void compare(JSONObject c) throws Exception {
        Path out=path(c,"output_dir");Files.createDirectories(out);HipoReader left=new HipoReader(),right=new HipoReader();boolean ignore=c.optBoolean("ignore_loo",false);long cells=0;int n=0;String mismatch=null;
        try{left.open(path(c,"left").toString());right.open(path(c,"right").toString());if(left.getErrorCode()!=HipoReader.NO_ERROR||right.getErrorCode()!=HipoReader.NO_ERROR)throw new IOException("Cannot reopen control HIPO");if(left.getEventCount()!=right.getEventCount())throw new IllegalStateException("Control event counts differ");int count=requested(c,left.getEventCount());
            for(n=0;n<count;n++){Event a=new Event(),b=new Event();if(!left.hasNext()||!right.hasNext())throw new IOException("Premature control EOF");left.nextEvent(a);right.nextEvent(b);if(a.getEventTag()!=b.getEventTag()||a.getEventMask()!=b.getEventMask())throw new IllegalStateException("Event tag/mask differ at "+(n+1));Map<String,Bank> aa=banks(a,left.getSchemaFactory(),ignore),bb=banks(b,right.getSchemaFactory(),ignore);if(!aa.keySet().equals(bb.keySet()))throw new IllegalStateException("Bank presence differs at "+(n+1)+": "+aa.keySet()+" / "+bb.keySet());
                for(String name:aa.keySet()){Bank x=aa.get(name),y=bb.get(name);if(x.getSchema().getGroup()!=y.getSchema().getGroup()||x.getSchema().getItem()!=y.getSchema().getItem())throw new IllegalStateException("Bank identifiers differ: "+name);if(x.getRows()!=y.getRows())throw new IllegalStateException("Row count differs at event "+(n+1)+" "+name);TreeSet<String> xx=new TreeSet<>(Arrays.asList(x.getSchema().getEntryArray())),yy=new TreeSet<>(Arrays.asList(y.getSchema().getEntryArray()));if(ignore&&name.equals("AHDC::hits")){xx.removeAll(LOO_FIELDS);yy.removeAll(LOO_FIELDS);}if(!xx.equals(yy))throw new IllegalStateException("Columns differ: "+name);for(String field:xx){if(x.getSchema().getType(field)!=y.getSchema().getType(field))throw new IllegalStateException("Column type differs: "+name+"."+field);DataType t=DataType.getTypeById(x.getSchema().getType(field));for(int row=0;row<x.getRows();row++){cells++;if(!same(number(x,field,row),number(y,field,row),t))throw new IllegalStateException("Scalar mismatch event "+(n+1)+" "+name+" row="+row+" field="+field);}}}
            }
        }catch(Exception e){mismatch=e.toString();throw e;}finally{left.close();right.close();JSONObject result=new JSONObject();result.put("status",mismatch==null?"PASS":"FAIL");result.put("events_compared",n);result.put("scalar_cells_compared",cells);result.put("ignore_loo",ignore);result.put("paired_nan_equal",true);result.put("mismatch",mismatch==null?JSONObject.NULL:mismatch);result.put("left",path(c,"left").toString());result.put("right",path(c,"right").toString());json(out.resolve("comparison.json"),result);}
        System.out.println("CONTROL PASS: "+n+" ordered events; "+cells+" scalar cells compared; ignore_loo="+ignore);
    }
}
