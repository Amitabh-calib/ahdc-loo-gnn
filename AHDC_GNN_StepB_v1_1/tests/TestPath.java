import java.nio.file.*;import org.jlab.ahdc.followup.PathLog;
class TestPath{public static void main(String[] args)throws Exception{
Path d=Files.createTempDirectory("kf");PathLog.open(d);double[] a=new double[6];
for(int k=0;k<2;k++){
PathLog.arm();PathLog.start(a);for(int i=1;i<=4;i++){a[0]=i;PathLog.step(a);}PathLog.back(true);a[0]=2;PathLog.stop(true);
PathLog.start(a);PathLog.step(a);PathLog.stop(false);if(!PathLog.save(a))throw new Error();PathLog.flush();}
PathLog.close();if(Files.size(d.resolve("steps.bin"))!=296)throw new Error();Files.delete(d.resolve("steps.bin"));Files.delete(d);System.out.println("PASS");}}
