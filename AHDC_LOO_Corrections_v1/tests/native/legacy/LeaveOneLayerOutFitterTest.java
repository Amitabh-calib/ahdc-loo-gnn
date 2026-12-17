package org.jlab.rec.ahdc.KalmanFilter;

import java.lang.reflect.Field;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.MatrixUtils;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.RealVector;
import org.jlab.clas.pdg.PDGDatabase;
import org.jlab.geom.prim.Line3D;
import org.jlab.geom.prim.Point3D;
import org.jlab.rec.ahdc.DocaCluster.DocaCluster;
import org.jlab.rec.ahdc.HelixFit.HelixFitJava;
import org.jlab.rec.ahdc.HelixFit.HelixFitObject;
import org.jlab.rec.ahdc.Hit.Hit;
import org.jlab.rec.alert.Track.Track;
import org.jlab.rec.alert.Track.TrackCandidate;
import org.junit.Test;

import static org.junit.Assert.*;

/** Numerical tests using synthetic stereo wires; no CCDB or field-map access. */
public class LeaveOneLayerOutFitterTest {

    private static final double FIELD = 50.0;
    private static final double[] TRUE_STATE = {0.0, 0.0, 0.0, 220.0, 20.0, 90.0};
    private static final int[][] LAYERS = {
        {1, 1}, {2, 1}, {2, 2}, {3, 1}, {3, 2}, {4, 1}, {4, 2}, {5, 1}
    };
    private static final double[] RADII = {32.0, 38.0, 42.0, 48.0, 52.0, 58.0, 62.0, 68.0};

    private static LeaveOneLayerOutFitter fitter() {
        return new LeaveOneLayerOutFitter(PDGDatabase.getParticleById(2212), 4);
    }

    @Test
    public void diagnosticHelixFallbackConvertsAnglesWithoutChangingLegacySeed() {
        double[][] points = {{30, 0, 5}, {40, 5, 10}, {50, 0, 15}};
        HelixFitJava helix = new HelixFitJava();
        HelixFitObject expected = helix.HelixFitWeighted(points.length, points, null, 1);
        expected.set_magfield(FIELD);
        // Captured from the original two-argument implementation before this
        // opt-in change. Its radians are historically read as degrees; keeping
        // that nominal result is intentional, not endorsing its unit mismatch.
        double[] legacyMomentum = {311.64785599788866, 0.8142655462453201,
                16081.26843478385};
        for (boolean sameIndex : new boolean[]{false, true}) {
            List<DocaCluster> clusters = List.of(
                    new DocaCluster(30, 0, 5, 1, 11, 0),
                    new DocaCluster(40, 5, 10, 1, 11, sameIndex ? 0 : 1),
                    new DocaCluster(50, 0, 15, 1, 11, sameIndex ? 0 : 2));
            // Distinct indices have collinear inner/outer points and no usable
            // selection; a shared index takes the insufficient-layer fallback.
            HelixFitObject legacy = helix.helix_fit_with_doca_selection(clusters, 1);
            HelixFitObject explicitLegacy =
                    helix.helix_fit_with_doca_selection(clusters, 1, false);
            HelixFitObject diagnostic =
                    helix.helix_fit_with_doca_selection(clusters, 1, true);
            legacy.set_magfield(FIELD);
            explicitLegacy.set_magfield(FIELD);
            diagnostic.set_magfield(FIELD);
            assertEquals(0.14970060644662464, legacy.get_Phi(), 1e-12);
            assertEquals(1.1102316309597224, legacy.get_Theta(), 1e-12);
            assertArrayEquals(legacyMomentum,
                    new double[]{legacy.get_px(), legacy.get_py(), legacy.get_pz()}, 1e-6);
            assertArrayEquals(legacyMomentum, new double[]{explicitLegacy.get_px(),
                    explicitLegacy.get_py(), explicitLegacy.get_pz()}, 1e-6);
            assertEquals(Math.toDegrees(legacy.get_Phi()), diagnostic.get_Phi(), 1e-12);
            assertEquals(Math.toDegrees(legacy.get_Theta()), diagnostic.get_Theta(), 1e-12);
            assertEquals(expected.get_Phi(), diagnostic.get_Phi(), 1e-12);
            assertEquals(expected.get_Theta(), diagnostic.get_Theta(), 1e-12);
            assertArrayEquals(new double[]{expected.get_px(), expected.get_py(), expected.get_pz()},
                    new double[]{diagnostic.get_px(), diagnostic.get_py(), diagnostic.get_pz()}, 1e-9);
        }
    }

    @Test
    public void strictPropagationRejectsFiniteOutputAtTheStepLimit() {
        RadialSurfaceKFHit farSurface = new RadialSurfaceKFHit(1.0e7);
        double[] highMomentum = {0, 0, 0, 1.0e6, 0, 0};
        Stepper strictStepper = new Stepper(highMomentum);
        strictStepper.initialize(true);
        Propagator strict = new Propagator(new RungeKutta4(
                PDGDatabase.getParticleById(2212), 6, new double[] {0, 0, 0}), true);
        IllegalStateException failure = assertThrows(IllegalStateException.class,
                () -> strict.f(strictStepper, farSurface, MaterialMap.generateMaterials()));
        assertTrue(failure.getMessage().contains("10000"));

        // Preserve the existing constructor's behavior for normal reconstruction.
        Stepper legacyStepper = new Stepper(highMomentum);
        legacyStepper.initialize(true);
        Propagator legacy = new Propagator(new RungeKutta4(
                PDGDatabase.getParticleById(2212), 6, new double[] {0, 0, 0}));
        RealVector legacyOutput = legacy.f(legacyStepper, farSurface,
                MaterialMap.generateMaterials());
        for (double value : legacyOutput.toArray()) assertTrue(Double.isFinite(value));
        assertTrue(legacyStepper.r() < farSurface.getRadius() / 100.0);
    }

    @Test
    public void productionIterationCountSucceedsForAllEightOmissions() throws Exception {
        LeaveOneLayerOutFitter production =
                new LeaveOneLayerOutFitter(PDGDatabase.getParticleById(2212), 40);
        List<LeaveOneLayerOutFitter.Result> results =
                production.fit(fixture(), 100, FIELD, true, 0.0);
        assertEquals(8, results.size());
        for (LeaveOneLayerOutFitter.Result result : results) {
            assertSuccess(result);
            assertEquals(7, result.nHits());
            assertEquals(1, result.nOmitted());
            assertEquals(3, result.nSeedClusters());
            assertEquals(1, result.residuals().size());
            assertTrue(Double.isFinite(result.residuals().get(0).predictedDoca()));
            assertTrue(Double.isFinite(result.residuals().get(0).residual()));
            assertTrue(Double.isFinite(result.fittedTrack().get_chi2()));
            assertTrue(result.fittedTrack().get_chi2() >= 0.0);
        }
        System.out.println("Production 40-iteration synthetic fixture: 8/8 omitted-layer fits SUCCESS");
    }

    @Test
    public void everyLayerHasAnExplicitAttemptWithStableIds() {
        Track empty = new Track(new TrackCandidate(new ArrayList<Hit>()));
        empty.set_trackId(19);
        List<LeaveOneLayerOutFitter.Result> results =
                fitter().fit(empty, 50, FIELD, true, 0.0);
        assertEquals(8, results.size());
        for (int index = 0; index < LAYERS.length; index++) {
            LeaveOneLayerOutFitter.Result result = results.get(index);
            assertEquals(50 + index, result.fitId());
            assertEquals(19, result.trackId());
            assertEquals(LAYERS[index][0], result.superlayer());
            assertEquals(LAYERS[index][1], result.layer());
            assertEquals(LeaveOneLayerOutFitter.NO_OMITTED_HITS, result.status());
            assertNull(result.fittedTrack());
            assertTrue(result.residuals().isEmpty());
        }
    }

    @Test
    public void missingSeedAndTooFewHitsAreNotReplacedByNominalSeed() throws Exception {
        Track nominal = fixture();
        nominal.getHits().subList(5, nominal.getHits().size()).clear();
        // Removing SL3/L2 leaves four hits, but only two complete seed pairs.
        LeaveOneLayerOutFitter.Result noSeed =
                result(fitter().fit(nominal, 1, FIELD, true, 0.0), 3, 2);
        assertEquals(4, noSeed.nHits());
        assertEquals(2, noSeed.nSeedClusters());
        assertEquals(LeaveOneLayerOutFitter.SEED_FAILED, noSeed.status());
        assertNull(noSeed.fittedTrack());

        nominal.getHits().remove(nominal.getHits().size() - 1);
        LeaveOneLayerOutFitter.Result tooFew =
                result(fitter().fit(nominal, 1, FIELD, true, 0.0), 3, 1);
        assertEquals(3, tooFew.nHits());
        assertEquals(LeaveOneLayerOutFitter.NOT_ENOUGH_HITS, tooFew.status());
        assertNull(tooFew.fittedTrack());
    }

    @Test
    public void allHitsInOmittedLayerAreExcludedAndTheOtherHitsAreRetained() throws Exception {
        Track nominal = fixture();
        Hit partner = makeHit(9, 3, 1, 11, RADII[3], 0.006);
        partner.setTrackId(nominal.get_trackId());
        nominal.getHits().add(partner);
        LeaveOneLayerOutFitter.Result omitted =
                result(fitter().fit(nominal, 10, FIELD, true, 0.0), 3, 1);
        assertSuccess(omitted);
        assertEquals(7, omitted.nHits());
        assertEquals(2, omitted.nOmitted());
        assertEquals(3, omitted.nSeedClusters());
        assertEquals(2, omitted.residuals().size());
        assertEquals(7, omitted.fittedTrack().getHits().size());
        for (Hit hit : omitted.fittedTrack().getHits()) {
            assertFalse(hit.getSuperLayerId() == 3 && hit.getLayerId() == 1);
        }
    }

    @Test
    public void heldOutDocaCannotPullTheFittedTrajectory() throws Exception {
        Track baseline = fixture();
        List<LeaveOneLayerOutFitter.Result> originalResults =
                fitter().fit(baseline, 1, FIELD, true, 0.0);
        LeaveOneLayerOutFitter.Result original = result(originalResults, 3, 1);
        assertSuccess(original);

        Track changed = fixture();
        final double delta = 2.5;
        Hit omitted = changed.getHits().get(3);
        changed.getHits().set(3, withDoca(omitted, omitted.getDoca() + delta));
        LeaveOneLayerOutFitter.Result perturbed =
                result(fitter().fit(changed, 1, FIELD, true, 0.0), 3, 1);
        assertSuccess(perturbed);
        assertArrayEquals(state(original.fittedTrack()), state(perturbed.fittedTrack()), 1e-12);
        assertEquals(original.residuals().get(0).predictedDoca(),
                perturbed.residuals().get(0).predictedDoca(), 1e-12);
        assertEquals(delta, perturbed.residuals().get(0).residual()
                - original.residuals().get(0).residual(), 1e-12);

        // The same changed measurement is retained for SL1/L1's fit, so that
        // separate fit is allowed to change. No assertion of global invariance
        // is made when the changed layer participates in the fit.
    }

    @Test
    public void fixedAtofConstraintIsCopiedAndDoesNotIntroduceHeldOutDocaDependence()
            throws Exception {
        Track nominal = fixture();
        KFitter projection = truthPropagator();
        projection.predict(new RadialSurfaceKFHit(85.0), true);
        RealVector point = projection.getStateEstimationVector();
        RadialKFHit atof = new RadialKFHit(point.getEntry(0), point.getEntry(1),
                point.getEntry(2));
        atof.setMeasurementNoise(MatrixUtils.createRealDiagonalMatrix(new double[] {
            20.0 * 20.0 / 12.0, Math.pow(Math.toRadians(6.0), 2) / 12.0,
            27.7 * 27.7 / 12.0
        }));
        nominal.setATOFHits(new ArrayList<>(List.of(atof)));
        double[] originalMeasurement = atof.getMeasurementVector().toArray();
        RealMatrix originalNoise = atof.getMeasurementNoiseMatrix().copy();
        LeaveOneLayerOutFitter.Result first =
                result(fitter().fit(nominal, 1, FIELD, true, 0.0), 3, 1);
        assertSuccess(first);
        assertEquals(1, first.fittedTrack().getATOFHits().size());
        assertNotSame(atof, first.fittedTrack().getATOFHits().get(0));

        Hit omitted = nominal.getHits().get(3);
        nominal.getHits().set(3, withDoca(omitted, omitted.getDoca() + 1.75));
        LeaveOneLayerOutFitter.Result changed =
                result(fitter().fit(nominal, 1, FIELD, true, 0.0), 3, 1);
        assertSuccess(changed);
        assertArrayEquals(state(first.fittedTrack()), state(changed.fittedTrack()), 1e-12);
        assertEquals(first.residuals().get(0).predictedDoca(),
                changed.residuals().get(0).predictedDoca(), 1e-12);
        assertEquals(1.75, changed.residuals().get(0).residual()
                - first.residuals().get(0).residual(), 1e-12);
        assertArrayEquals(originalMeasurement, atof.getMeasurementVector().toArray(), 0.0);
        assertEquals(originalNoise, atof.getMeasurementNoiseMatrix());
    }

    @Test
    public void nominalStateHitsCovarianceAndExternalMeasurementsAreUnchanged() throws Exception {
        Track nominal = fixture();
        Collections.reverse(nominal.getHits());
        List<Hit> originalOrder = new ArrayList<>(nominal.getHits());
        for (Hit hit : originalOrder) {
            hit.setUse(true);
            hit.setResidual(100.0 + hit.getId());
            hit.setResidual_LR(-200.0 - hit.getId());
        }
        double[] originalState = state(nominal);
        RealMatrix originalCovariance = nominal.getErrorCovarianceMatrix().copy();
        RealMatrix originalBeamCovariance = nominal.getBeamlineHit().getMeasurementNoiseMatrix().copy();

        LeaveOneLayerOutFitter.Result omitted =
                result(fitter().fit(nominal, 20, FIELD, true, 0.0), 3, 1);
        assertSuccess(omitted);
        assertArrayEquals(originalState, state(nominal), 0.0);
        assertEquals(originalCovariance, nominal.getErrorCovarianceMatrix());
        assertEquals(originalBeamCovariance, nominal.getBeamlineHit().getMeasurementNoiseMatrix());
        assertEquals(originalOrder, nominal.getHits());
        for (Hit hit : originalOrder) {
            assertFalse(hit.is_NoUsed());
            assertEquals(100.0 + hit.getId(), hit.getResidual(), 0.0);
            assertEquals(-200.0 - hit.getId(), hit.getResidual_LR(), 0.0);
            assertEquals(7, hit.getTrackId());
        }
        for (Hit copy : omitted.fittedTrack().getHits()) {
            for (Hit original : originalOrder) assertNotSame(original, copy);
        }
        assertNotSame(nominal.getBeamlineHit(), omitted.fittedTrack().getBeamlineHit());
        assertNotSame(nominal.getErrorCovarianceMatrix(),
                omitted.fittedTrack().getErrorCovarianceMatrix());
    }

    @Test
    public void invalidExternalConstraintAndProbeHaveExplicitFailureStatuses() throws Exception {
        Track invalidConstraint = fixture();
        invalidConstraint.getBeamlineHit().setMeasurementNoise(MatrixUtils.createRealMatrix(3, 3));
        LeaveOneLayerOutFitter.Result fitFailure =
                result(fitter().fit(invalidConstraint, 1, FIELD, true, 0.0), 3, 1);
        assertEquals(LeaveOneLayerOutFitter.FIT_FAILED, fitFailure.status());
        assertNull(fitFailure.fittedTrack());
        assertTrue(fitFailure.residuals().isEmpty());

        Track invalidProbe = fixture();
        invalidProbe.getHits().set(3, withDoca(invalidProbe.getHits().get(3), Double.NaN));
        LeaveOneLayerOutFitter.Result predictionFailure =
                result(fitter().fit(invalidProbe, 1, FIELD, true, 0.0), 3, 1);
        assertEquals(LeaveOneLayerOutFitter.PREDICTION_FAILED, predictionFailure.status());
        assertNull(predictionFailure.fittedTrack());
        assertTrue(predictionFailure.residuals().isEmpty());
    }

    private static LeaveOneLayerOutFitter.Result result(
            List<LeaveOneLayerOutFitter.Result> results, int superlayer, int layer) {
        return results.stream().filter(r -> r.superlayer() == superlayer && r.layer() == layer)
                .findFirst().orElseThrow();
    }

    private static void assertSuccess(LeaveOneLayerOutFitter.Result result) {
        assertEquals("status for SL" + result.superlayer() + "/L" + result.layer()
                + ", seed clusters=" + result.nSeedClusters(),
                LeaveOneLayerOutFitter.SUCCESS, result.status());
        assertNotNull(result.fittedTrack());
    }

    private static Track fixture() throws Exception {
        ArrayList<Hit> hits = new ArrayList<>();
        for (int index = 0; index < LAYERS.length; index++) {
            hits.add(makeHit(index + 1, LAYERS[index][0], LAYERS[index][1],
                    10, RADII[index], 0.003));
        }
        Track nominal = new Track(new TrackCandidate(hits));
        nominal.set_trackId(7);
        // Deliberately unrelated nominal seed/state: the diagnostic must rebuild.
        nominal.setPositionAndMomentumVec(new double[] {1, 2, 3, 11, 12, 13});
        RadialKFHit beam = new RadialKFHit(0, 0, 0);
        beam.setMeasurementNoise(MatrixUtils.createRealDiagonalMatrix(
                new double[] {0.09, 1e10, 64.0}));
        nominal.setBeamlineHit(beam);
        return nominal;
    }

    private static Hit makeHit(int id, int superlayer, int layer, int wire,
                                double radius, double phiOffset) throws Exception {
        double twist = (superlayer % 2 == 1 ? 1 : -1) * Math.PI / 6.0;
        KFitter radialProbe = truthPropagator();
        radialProbe.predict(new RadialSurfaceKFHit(radius * Math.cos(twist / 2.0)), true);
        RealVector point = radialProbe.getStateEstimationVector();
        double phi = Math.atan2(point.getEntry(1), point.getEntry(0))
                - twist * point.getEntry(2) / 300.0 + phiOffset;
        Line3D line = new Line3D(
                radius * Math.cos(phi - twist / 2.0),
                radius * Math.sin(phi - twist / 2.0), -150.0,
                radius * Math.cos(phi + twist / 2.0),
                radius * Math.sin(phi + twist / 2.0), 150.0);
        Hit geometry = geometryHit(id, superlayer, layer, wire, 0.5, line, radius);
        KFitter wireProbe = truthPropagator();
        wireProbe.predict(geometry, true);
        RealVector atWire = wireProbe.getStateEstimationVector();
        double doca = geometry.distance(new Point3D(atWire.getEntry(0),
                atWire.getEntry(1), atWire.getEntry(2)));
        assertTrue(Double.isFinite(doca));
        return geometryHit(id, superlayer, layer, wire, doca, line, radius);
    }

    private static KFitter truthPropagator() {
        RealMatrix covariance = MatrixUtils.createRealDiagonalMatrix(
                new double[] {50, 50, 900, 100, 100, 900});
        return new KFitter(new ArrayRealVector(TRUE_STATE), covariance,
                new Propagator(new RungeKutta4(PDGDatabase.getParticleById(2212),
                        6, new double[] {0, 0, FIELD / 10.0 * 0.001})),
                MaterialMap.generateMaterials());
    }

    private static Hit geometryHit(int id, int superlayer, int layer, int wire,
                                   double doca, Line3D line, double radius) throws Exception {
        Hit hit = new Hit(id, superlayer, layer, wire, doca, 1000, 100);
        hit.setADC(1000);
        hit.setToT(20.0);
        Point3D end = line.end();
        // Hit intentionally has no public arbitrary-geometry setter. Reflection
        // creates only this offline test fixture; production uses copyForFit().
        set(hit, "wireLine", new Line3D(line));
        set(hit, "radius", radius);
        set(hit, "nbOfWires", 112);
        set(hit, "phi", Math.atan2(end.y(), end.x()));
        set(hit, "x", end.x());
        set(hit, "y", end.y());
        return hit;
    }

    private static Hit withDoca(Hit source, double doca) throws Exception {
        Hit copy = geometryHit(source.getId(), source.getSuperLayerId(), source.getLayerId(),
                source.getWireId(), doca, source.getLine(), source.getRadius());
        copy.setTrackId(source.getTrackId());
        return copy;
    }

    private static void set(Hit hit, String name, Object value) throws Exception {
        Field field = Hit.class.getDeclaredField(name);
        field.setAccessible(true);
        field.set(hit, value);
    }

    private static double[] state(Track track) {
        return new double[] {track.get_X0(), track.get_Y0(), track.get_Z0(),
            track.get_px(), track.get_py(), track.get_pz()};
    }
}
