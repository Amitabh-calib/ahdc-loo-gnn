package org.jlab.rec.ahdc.KalmanFilter;

import java.lang.reflect.Method;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.MatrixUtils;
import org.apache.commons.math3.linear.RealMatrix;
import org.jlab.clas.pdg.PDGDatabase;
import org.jlab.clas.pdg.PhysicsConstants;
import org.jlab.geom.detector.alert.ATOF.AlertTOFDetector;
import org.jlab.io.base.DataBank;
import org.jlab.io.base.DataEvent;
import org.jlab.io.hipo.HipoDataEvent;
import org.jlab.io.hipo.HipoDataSync;
import org.jlab.jnp.hipo4.data.Bank;
import org.jlab.jnp.hipo4.data.Event;
import org.jlab.jnp.hipo4.data.Schema;
import org.jlab.jnp.hipo4.data.SchemaFactory;
import org.jlab.jnp.hipo4.io.HipoReader;
import org.jlab.rec.ahdc.Banks.RecoBankWriter;
import org.jlab.rec.ahdc.Hit.Hit;
import org.jlab.rec.alert.Track.Track;
import org.jlab.rec.alert.Track.TrackCandidate;
import org.jlab.rec.alert.projections.TrackProjection;
import org.jlab.rec.alert.projections.TrackProjector;

/** Exercises actual native classes. Injected failures test control flow, not fit accuracy. */
public final class NativeCoreChecks {
    interface Checked { void run() throws Exception; }
    static SchemaFactory schemas;
    static void check(String id, Checked body) {
        try { body.run(); System.out.println("RESULT\t" + id + "\tPASS\t"); }
        catch (Throwable e) { System.out.println("RESULT\t" + id + "\tFAIL\t" + e.toString().replace('\n', ' ').replace('\t', ' ')); }
    }
    static void require(boolean condition, String message) { if (!condition) throw new AssertionError(message); }
    static void near(double actual, double expected, double tolerance, String what) {
        require(Double.isFinite(actual) && Double.isFinite(expected) && Math.abs(actual-expected) <= tolerance,
                what + ": actual=" + actual + ", expected=" + expected);
    }
    static int status(Track track, String getter) throws Exception {
        return (Integer)Track.class.getMethod(getter).invoke(track);
    }
    static String reason(Track track, String getter) throws Exception {
        return (String)Track.class.getMethod(getter).invoke(track);
    }
    static void straggling() throws Exception {
        KFitter fitter = new KFitter(new ArrayRealVector(new double[]{1,0,0,300,150,100}),
                MatrixUtils.createRealMatrix(6,6),
                new Propagator(new RungeKutta4(PDGDatabase.getParticleById(2212),6,new double[]{0,0,0.005})),
                MaterialMap.generateMaterials());
        fitter.predict(new RadialSurfaceKFHit(20), true);
        Stepper step = fitter.getStepper();
        double mass = PhysicsConstants.massProton()*1000, me = PhysicsConstants.massElectron()*1000;
        double energy = Math.sqrt(step.p()*step.p()+mass*mass), gamma = energy/mass;
        double beta2 = 1 - 1/(gamma*gamma), ratio = me/mass;
        double tmaxMeV = 2*me*(gamma*gamma-1)/(1+2*gamma*ratio+ratio*ratio);
        // PDG Table34.1: K=0.307075 MeV mol^-1 cm^2. tmaxMeV is already MeV.
        double varianceMeV2 = step.material.getDensity()*0.307075*step.material.getZoverA()
                /beta2*tmaxMeV*(step.s/10)*(1-beta2/2);
        double shiftedEnergy = energy + Math.abs(step.dEdx);
        double expectedMomentumTrace = varianceMeV2*shiftedEnergy*shiftedEnergy/(shiftedEnergy*shiftedEnergy-mass*mass);
        RealMatrix covariance = fitter.getErrorCovarianceMatrix();
        double actualTrace = covariance.getEntry(3,3)+covariance.getEntry(4,4)+covariance.getEntry(5,5);
        require(expectedMomentumTrace > 0, "Nonzero material/path fixture required");
        System.out.println("VALUE\tstraggling_ratio\t" + actualTrace/expectedMomentumTrace);
        near(actualTrace/expectedMomentumTrace, 1, 1e-9, "native predict process-noise unit ratio");
    }
    static List<TrackProjection> projections(boolean mc) {
        SchemaFactory factory = schemas;
        if (mc) {
            // Ownership-only MC fixture supplies the id field the existing method reads.
            // It does not assert that the production MC dictionary has that field.
            factory = new SchemaFactory();
            Schema.SchemaBuilder b = new Schema.SchemaBuilder("MC::Particle", 115, 1);
            for (String f : new String[]{"vx","vy","vz","px","py","pz"}) b.addEntry(f,"F",f);
            b.addEntry("id","S","fixture parent id"); factory.addSchema(b.build());
        }
        DataEvent event = new HipoDataEvent(new Event(),factory);
        DataBank bank = event.createBank(mc ? "MC::Particle" : "AHDC::track", 2);
        for (int i=0; i<2; i++) {
            if (mc) bank.setShort("id",i,(short)(i==0 ? 17:42));
            else bank.setInt("trackid",i,i==0 ? 17:42);
            for (String f : new String[]{"x","y","z"}) bank.setFloat(mc ? "v"+f : f,i,0);
            double scale = mc ? 1 : 1000;
            bank.setFloat("px",i,(float)((i==0 ? 0.35:0.10)*scale));
            bank.setFloat("py",i,(float)((i==0 ? 0.05:0.35)*scale));
            bank.setFloat("pz",i,(float)(0.12*scale));
        }
        event.appendBanks(bank);
        TrackProjector projector = new TrackProjector();
        if (mc) projector.projectMCTracks(event); else projector.projectTracks(event);
        return projector.getProjections();
    }
    static void projectionOwnership(boolean mc) {
        List<TrackProjection> p=projections(mc);
        require(p.size()==2 && p.get(0)!=p.get(1), "Each parent requires its own projection object");
        require(p.get(0).getBarIntersect().distance(p.get(1).getBarIntersect())>1,
                "Distinct input directions must retain distinct stored projection coordinates");
    }
    static Track makeTrack(int id, ArrayList<Hit> hits) {
        Track track = new Track(new TrackCandidate(hits)); track.set_trackId(id);
        track.setPositionAndMomentumVec(new double[]{99,98,3,300,100,80});
        return track;
    }
    static final class ThrowingTrack extends Track {
        ThrowingTrack(ArrayList<Hit> hits) { super(new TrackCandidate(hits)); }
        @Override public RealMatrix getErrorCovarianceMatrix() { throw new IllegalStateException("injected fixture covariance read failure"); }
    }
    static Track[] failureFixture() {
        Hit hit = new Hit(77,3,1,10,0.5,1000,80); hit.setADC(1000); hit.setTrackId(17);
        hit.setResidual(123); hit.setResidual_LR(456);
        ThrowingTrack bad = new ThrowingTrack(new ArrayList<>(List.of(hit))); bad.set_trackId(17);
        bad.setPositionAndMomentumVec(new double[]{99,98,3,300,100,80});
        Track next = makeTrack(42,new ArrayList<>());
        // Zero cycles isolates bookkeeping; it is not a physics fitting benchmark.
        new KalmanFilter(PDGDatabase.getParticleById(2212),0).propagation(new ArrayList<>(List.of(bad,next)),50,false);
        return new Track[]{bad,next};
    }
    static void containment() {
        Track[] tracks=failureFixture();
        near(tracks[1].get_X0(),0,0,"later parent must execute ordinary propagation after first parent's exception");
        near(tracks[1].get_px(),300,0,"successful control input momentum unchanged with zero fit cycles");
    }
    static void invalidation() throws Exception {
        Track bad=failureFixture()[0];
        require(Double.isNaN(bad.get_X0()) && Double.isNaN(bad.get_px()) && Double.isNaN(bad.get_chi2()),"seed/partial outputs unavailable");
        require(status(bad,"getDriftFitStatus")==-1,"failed ordinary status");
        require(reason(bad,"getDriftFitFailureReason").contains("injected fixture"),"failure reason retained");
        require(bad.get_trackId()==17 && bad.getHits().size()==1 && bad.getHits().get(0).getId()==77,"parent and hit identities preserved");
        require(Double.isNaN(bad.getHits().get(0).getResidual()) && Double.isNaN(bad.getHits().get(0).getResidual_LR()),"stale residuals unavailable");
    }
    static void nonfinite() throws Exception {
        Track bad=makeTrack(19,new ArrayList<>()); bad.setPositionAndMomentumVec(new double[]{0,0,0,Double.NaN,100,80});
        Track next=makeTrack(20,new ArrayList<>());
        new KalmanFilter(PDGDatabase.getParticleById(2212),0).propagation(new ArrayList<>(List.of(bad,next)),50,false);
        require(Double.isNaN(bad.get_X0()) && Double.isNaN(bad.get_py()),"whole unavailable state must be invalidated");
        require(status(bad,"getDriftFitStatus")==-1 && reason(bad,"getDriftFitFailureReason").contains("non-finite"),"non-finite state is an explicit failure");
        require(status(next,"getDriftFitStatus")==1,"next valid parent completes");
    }
    static final class EmptyAtofDetector extends AlertTOFDetector { EmptyAtofDetector() { super(); } }
    static void projectionFailure() throws Exception {
        Track first=makeTrack(17,new ArrayList<>()), next=makeTrack(42,new ArrayList<>());
        KalmanFilter kalman=new KalmanFilter(PDGDatabase.getParticleById(2212),0);
        // Missing test geometry causes an optional projection exception after drift completion.
        kalman.set_ATOF_detector(new EmptyAtofDetector());
        kalman.propagation(new ArrayList<>(List.of(first,next)),50,false);
        near(next.get_X0(),0,0,"next parent executes despite previous optional projection exception");
        for (Track track: List.of(first,next)) {
            require(status(track,"getDriftFitStatus")==1,"optional ATOF exception must preserve completed drift fit");
            require(status(track,"getAtofProjectionStatus")==-1,"projection failure reported separately");
            near(track.get_px(),300,0,"completed drift momentum retained");
            require(track.get_ATOF_S1_stepper()==null && track.get_ATOF_region()==0,"failed projection unavailable");
        }
        // A later surface failure must retain earlier completed finite projection records.
        Track partial=makeTrack(73,new ArrayList<>());
        Track.class.getMethod("beginDriftFit").invoke(partial);
        Track.class.getMethod("completeDriftFit").invoke(partial);
        Stepper s1=new Stepper(new double[]{60,0,10,300,100,80});
        Stepper s2=new Stepper(new double[]{70,0,12,300,100,80});
        partial.set_ATOF_S1_stepper(s1); partial.set_ATOF_S2_stepper(s2); partial.set_ATOF_region(2);
        Track.class.getMethod("failAtofProjection",String.class).invoke(partial,"fixture failure after S2");
        require(partial.get_ATOF_S1_stepper()==s1 && partial.get_ATOF_S2_stepper()==s2,
                "already-completed finite surfaces survive later projection failure");
        require(partial.get_ATOF_S3_stepper()==null && partial.get_ATOF_region()==2,
                "missing S3 is unavailable without discarding the reached region");
        require(status(partial,"getDriftFitStatus")==1 && status(partial,"getAtofProjectionStatus")==-1,
                "partial projection failure has independent status");
        DataEvent event=new HipoDataEvent(new Event(),schemas);
        DataBank bank=new RecoBankWriter().fillAHDCKFTrackBank(event,new ArrayList<>(List.of(partial)));
        near(bank.getFloat("atof_s2_x",0),70,0,"completed S2 stored");
        require(Float.isNaN(bank.getFloat("atof_s3_x",0)),"missing S3 stored as NaN");
    }
    static void failureBankRoundTrip() throws Exception {
        Track bad=failureFixture()[0]; DataEvent event=new HipoDataEvent(new Event(),schemas);
        event.appendBanks(new RecoBankWriter().fillAHDCKFTrackBank(event,new ArrayList<>(List.of(bad))));
        Path directory=Files.createTempDirectory("ahdc-native-failure-");
        Path file=directory.resolve("failure.hipo");
        try {
            HipoDataSync writer=new HipoDataSync(schemas);
            writer.open(file.toString()); writer.writeEvent(event); writer.close();
            HipoReader reader=new HipoReader(); reader.open(file.toString());
            Event reread=new Event(); reader.nextEvent(reread);
            Bank bank=new Bank(reader.getSchemaFactory().getSchema("AHDC::kftrack")); reread.read(bank); reader.close();
            require(bank.getRows()==1 && bank.getInt("trackid",0)==17,"failure row retains parent identity on disk");
            for (String field: new String[]{"x","y","z","px","py","pz","path","dEdx","p_drift","chi2","sum_residuals","atof_s1_x","atof_s2_p","atof_s3_path"})
                require(Float.isNaN(bank.getFloat(field,0)),"unavailable "+field+" must round-trip as NaN");
        } finally { Files.deleteIfExists(file); Files.deleteIfExists(directory); }
    }
    public static void main(String[] args) {
        schemas=new SchemaFactory(); schemas.initFromDirectory(args[0]);
        for (Class<?> c: new Class<?>[]{KFitter.class,KalmanFilter.class,Track.class,TrackProjector.class})
            System.out.println("SOURCE\t"+c.getSimpleName()+"\t"+c.getProtectionDomain().getCodeSource().getLocation());
        check("straggling_single_conversion",NativeCoreChecks::straggling);
        check("projection_object_ownership",()->projectionOwnership(false));
        check("projection_parent_id",()->{List<TrackProjection> p=projections(false);require(p.get(0).getTrackID()==17 && p.get(1).getTrackID()==42,"projection IDs must match stored parent IDs");});
        check("mc_projection_object_ownership",()->projectionOwnership(true));
        check("ordinary_failure_containment",NativeCoreChecks::containment);
        check("ordinary_failure_invalidation",NativeCoreChecks::invalidation);
        check("ordinary_nonfinite_state",NativeCoreChecks::nonfinite);
        check("optional_atof_failure_separation",NativeCoreChecks::projectionFailure);
        check("ordinary_failure_bank_roundtrip",NativeCoreChecks::failureBankRoundTrip);
    }
}
