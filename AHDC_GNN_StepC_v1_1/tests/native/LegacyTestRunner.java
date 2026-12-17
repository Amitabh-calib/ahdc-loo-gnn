import org.junit.runner.JUnitCore;
import org.junit.runner.Request;
import org.junit.runner.Result;
import org.junit.runner.Description;
import org.junit.runner.manipulation.Filter;
import org.junit.runner.notification.Failure;

/** Retains original mechanics/bank tests; explicitly replaces only the obsolete unit-bug assertion. */
public final class LegacyTestRunner {
    public static void main(String[] args) throws Exception {
        boolean corrected=args[0].equals("corrected");
        Request request=Request.classes(
                Class.forName("org.jlab.rec.ahdc.KalmanFilter.LeaveOneLayerOutFitterTest"),
                Class.forName("org.jlab.rec.ahdc.Banks.LeaveOutBankRoundTripTest"));
        if(corrected) request=request.filterWith(new Filter(){
            public boolean shouldRun(Description d) {
                return !"diagnosticHelixFallbackConvertsAnglesWithoutChangingLegacySeed".equals(d.getMethodName());
            }
            public String describe(){return "Replace historical radians-as-degrees expectation with NativeHelixChecks fallback tests";}
        });
        Result result=new JUnitCore().run(request);
        for(Failure failure:result.getFailures()) System.out.println("LEGACY_FAILURE\t"+failure.toString());
        System.out.println("LEGACY\t"+result.getRunCount()+"\t"+result.getFailureCount()+"\t"+result.getIgnoreCount());
        if(!result.wasSuccessful()) System.exit(1);
    }
}
