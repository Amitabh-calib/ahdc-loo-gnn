package org.jlab.rec.ahdc.Banks;

import java.io.IOException;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import org.jlab.io.base.DataBank;
import org.jlab.io.base.DataEvent;
import org.jlab.io.hipo.HipoDataEvent;
import org.jlab.io.hipo.HipoDataSync;
import org.jlab.jnp.hipo4.data.Event;
import org.jlab.jnp.hipo4.data.Schema;
import org.jlab.jnp.hipo4.data.SchemaFactory;
import org.jlab.jnp.hipo4.io.HipoReader;
import org.jlab.rec.ahdc.Hit.Hit;
import org.jlab.rec.ahdc.KalmanFilter.LeaveOneLayerOutFitter;
import org.jlab.rec.alert.Track.Track;
import org.jlab.rec.alert.Track.TrackCandidate;
import org.jlab.service.alert.ALERTEngine;
import org.junit.Test;

import static org.junit.Assert.*;

/** Actual HIPO serialization test; it does not claim detector-fit validation. */
public class LeaveOutBankRoundTripTest {

    private static final int[] LAYERS = {11, 21, 22, 31, 32, 41, 42, 51};

    private static Path schemaDirectory() {
        for (Path path = Path.of("").toAbsolutePath(); path != null; path = path.getParent()) {
            Path candidate = path.resolve("etc/bankdefs/hipo4");
            if (Files.isRegularFile(candidate.resolve("alert.json"))) return candidate;
        }
        throw new IllegalStateException("Cannot locate the checked-out HIPO schema directory");
    }

    private static SchemaFactory schemas() {
        SchemaFactory schemas = new SchemaFactory();
        schemas.initFromDirectory(schemaDirectory().toString());
        return schemas;
    }

    @Test
    public void skippedEventClearsStaleDiagnosticsWithoutChangingOrdinaryValues() {
        DataEvent event = new HipoDataEvent(new Event(), schemas());
        Hit hit = new Hit(1, 3, 1, 32, 1.125, 1900, 90);
        hit.setADC(1900);
        hit.setToT(25);
        hit.setTrackId(17);
        hit.setResidual(-0.03125);
        hit.setResidual_LR(0.015625);
        hit.setLeaveOutResult(4, 1, 1.0, 0.125);
        Track nominal = new Track(new TrackCandidate(new ArrayList<>(List.of(hit))));
        nominal.set_trackId(17);
        nominal.setPositionAndMomentumVec(new double[]{1, 2, 3, 100, 200, 300});
        nominal.set_chi2(0.03125);
        nominal.set_sum_residuals(-0.03125);

        RecoBankWriter writer = new RecoBankWriter();
        DataBank originalHits = writer.fillAHDCHitsBank(event, new ArrayList<>(List.of(hit)));
        DataBank originalTrack = writer.fillAHDCKFTrackBank(event, new ArrayList<>(List.of(nominal)));
        DataBank staleFits = event.createBank("AHDC::kftrack_loo", 1);
        staleFits.setInt("fitid", 0, 4);
        staleFits.setInt("parenttrackid", 0, 17);
        staleFits.setByte("status", 0, (byte) 1);
        event.appendBanks(originalHits, originalTrack, staleFits);

        // No AHDC::adc: exercise the actual early return, without engine init,
        // geometry, CCDB, model loading, or detector reconstruction.
        assertFalse(event.hasBank("AHDC::adc"));
        assertFalse(new ALERTEngine().processDataEventUser(event));
        assertFalse(event.hasBank("AHDC::kftrack_loo"));
        DataBank clearedHits = event.getBank("AHDC::hits");
        assertEquals(0, clearedHits.getInt("loo_fitid", 0));
        assertEquals(0, clearedHits.getByte("loo_status", 0));
        assertTrue(Double.isNaN(clearedHits.getDouble("residual_loo", 0)));
        assertTrue(Double.isNaN(clearedHits.getDouble("doca_loo", 0)));
        assertEquals(originalHits.getShort("id", 0), clearedHits.getShort("id", 0));
        for (String field : new String[]{"layer", "superlayer"}) {
            assertEquals(field, originalHits.getByte(field, 0), clearedHits.getByte(field, 0));
        }
        for (String field : new String[]{"wire", "adc", "trackid"}) {
            assertEquals(field, originalHits.getInt(field, 0), clearedHits.getInt(field, 0));
        }
        for (String field : new String[]{"doca", "residual", "residual_LR", "time", "timeOverThreshold"}) {
            assertEquals(field, originalHits.getDouble(field, 0), clearedHits.getDouble(field, 0), 0);
        }
        DataBank preservedTrack = event.getBank("AHDC::kftrack");
        assertEquals(1, preservedTrack.rows());
        for (String field : originalTrack.getDescriptor().getEntryList()) {
            switch (originalTrack.getDescriptor().getProperty("type", field)) {
                case 1 -> assertEquals(field, originalTrack.getByte(field, 0), preservedTrack.getByte(field, 0));
                case 3 -> assertEquals(field, originalTrack.getInt(field, 0), preservedTrack.getInt(field, 0));
                case 4 -> assertEquals(field, originalTrack.getFloat(field, 0), preservedTrack.getFloat(field, 0), 0);
                default -> fail("Unexpected ordinary-track field type: " + field);
            }
        }
    }

    @Test
    public void schemaGuardAcceptsCompleteDictionaryAndRejectsPartialOrWrongTypes() throws Exception {
        SchemaFactory full = schemas();
        Method guard = ALERTEngine.class.getDeclaredMethod("requireLeaveOutSchema", DataEvent.class);
        guard.setAccessible(true);
        guard.invoke(null, new HipoDataEvent(new Event(), full));

        Schema hits = full.getSchema("AHDC::hits");
        Schema fits = full.getSchema("AHDC::kftrack_loo");
        String[] partialFitFields = fits.getEntryList().stream()
                .filter(field -> !field.equals("sum_residuals")).toArray(String[]::new);
        Schema partialFits = fits.copyReduced(fits.getName(), fits.getGroup(), fits.getItem(), partialFitFields);
        assertSchemaRejected(guard, hits, partialFits);
        String[] partialHitFields = hits.getEntryList().stream()
                .filter(field -> !field.equals("residual_loo")).toArray(String[]::new);
        Schema partialHits = hits.copyReduced(hits.getName(), hits.getGroup(), hits.getItem(), partialHitFields);
        assertSchemaRejected(guard, partialHits, fits);
        assertSchemaRejected(guard, hits, withType(fits, "x", "F"));
        assertSchemaRejected(guard, withType(hits, "loo_status", "I"), fits);
    }

    @Test
    public void hitWriterAcceptsFullyLegacyDictionaryAndPreservesOrdinaryValues() {
        Schema fullHits = schemas().getSchema("AHDC::hits");
        String[] ordinaryFields = fullHits.getEntryList().stream()
                .filter(field -> !List.of("residual_loo", "doca_loo", "loo_fitid", "loo_status")
                        .contains(field)).toArray(String[]::new);
        Schema legacyHits = fullHits.copyReduced(fullHits.getName(), fullHits.getGroup(),
                fullHits.getItem(), ordinaryFields);
        Hit hit = writerFixtureHit();
        RecoBankWriter writer = new RecoBankWriter();
        ArrayList<Hit> hits = new ArrayList<>(List.of(hit));
        DataBank expected = writer.fillAHDCHitsBank(eventWith(fullHits), hits);
        DataBank actual = writer.fillAHDCHitsBank(eventWith(legacyHits), hits);
        assertEquals(1, actual.rows());
        for (String field : ordinaryFields) {
            switch (actual.getDescriptor().getProperty("type", field)) {
                case 1 -> assertEquals(field, expected.getByte(field, 0), actual.getByte(field, 0));
                case 2 -> assertEquals(field, expected.getShort(field, 0), actual.getShort(field, 0));
                case 3 -> assertEquals(field, expected.getInt(field, 0), actual.getInt(field, 0));
                case 5 -> assertEquals(field, expected.getDouble(field, 0), actual.getDouble(field, 0), 0.0);
                default -> fail("Unexpected ordinary hit field type: " + field);
            }
        }
        assertFalse(actual.getDescriptor().hasEntry("residual_loo"));
        assertFalse(actual.getDescriptor().hasEntry("loo_status"));
    }

    @Test
    public void hitWriterRejectsPartialAndMistypedDiagnosticsWithoutEngineGuard() {
        Schema hits = schemas().getSchema("AHDC::hits");
        RecoBankWriter writer = new RecoBankWriter();
        ArrayList<Hit> fixture = new ArrayList<>(List.of(writerFixtureHit()));
        for (String field : new String[]{"residual_loo", "doca_loo", "loo_fitid", "loo_status"}) {
            String[] fields = hits.getEntryList().stream()
                    .filter(name -> !name.equals(field)).toArray(String[]::new);
            Schema partial = hits.copyReduced(hits.getName(), hits.getGroup(), hits.getItem(), fields);
            IllegalStateException missing = assertThrows(IllegalStateException.class,
                    () -> writer.fillAHDCHitsBank(eventWith(partial), fixture));
            assertTrue(missing.getMessage().contains("AHDC::hits." + field));
            Schema wrongType = withType(hits, field, "S");
            IllegalStateException mistyped = assertThrows(IllegalStateException.class,
                    () -> writer.fillAHDCHitsBank(eventWith(wrongType), fixture));
            assertTrue(mistyped.getMessage().contains("AHDC::hits." + field));
        }
    }

    @Test
    public void fitWriterRejectsMissingAndMistypedFieldsWithoutEngineGuard() {
        Schema fits = schemas().getSchema("AHDC::kftrack_loo");
        String[] fields = fits.getEntryList().stream()
                .filter(name -> !name.equals("sum_residuals")).toArray(String[]::new);
        Schema partial = fits.copyReduced(fits.getName(), fits.getGroup(), fits.getItem(), fields);
        Schema wrongType = withType(fits, "x", "F");
        List<LeaveOneLayerOutFitter.Result> fixture = List.of(new LeaveOneLayerOutFitter.Result(
                1, 17, 1, 1, LeaveOneLayerOutFitter.SEED_FAILED, 7, 1, 2, null, List.of()));
        RecoBankWriter writer = new RecoBankWriter();
        IllegalStateException missing = assertThrows(IllegalStateException.class,
                () -> writer.fillAHDCKFLeaveOutBank(eventWith(partial), fixture));
        assertTrue(missing.getMessage().contains("AHDC::kftrack_loo.sum_residuals"));
        IllegalStateException mistyped = assertThrows(IllegalStateException.class,
                () -> writer.fillAHDCKFLeaveOutBank(eventWith(wrongType), fixture));
        assertTrue(mistyped.getMessage().contains("AHDC::kftrack_loo.x"));
    }

    private static DataEvent eventWith(Schema schema) {
        SchemaFactory factory = new SchemaFactory();
        factory.addSchema(schema);
        return new HipoDataEvent(new Event(), factory);
    }

    private static Hit writerFixtureHit() {
        Hit hit = new Hit(8, 4, 2, 32, 1.125, 1900, 90);
        hit.setADC(1800);
        hit.setToT(25.0);
        hit.setTrackId(17);
        hit.setResidual(-0.03125);
        hit.setResidual_LR(0.015625);
        hit.setLeaveOutResult(6, 1, 1.0, 0.125);
        return hit;
    }

    private static Schema withType(Schema source, String changedField, String changedType) {
        Schema.SchemaBuilder builder = new Schema.SchemaBuilder(source.getName(), source.getGroup(), source.getItem());
        for (String field : source.getEntryList()) {
            String type = switch (source.getType(field)) {
                case 1 -> "B";
                case 2 -> "S";
                case 3 -> "I";
                case 4 -> "F";
                case 5 -> "D";
                case 8 -> "L";
                default -> throw new IllegalArgumentException("Unexpected test schema type");
            };
            builder.addEntry(field, field.equals(changedField) ? changedType : type, "test fixture");
        }
        return builder.build();
    }

    private static void assertSchemaRejected(Method guard, Schema hits, Schema fits) {
        SchemaFactory factory = new SchemaFactory();
        factory.addSchema(hits);
        factory.addSchema(fits);
        DataEvent event = new HipoDataEvent(new Event(), factory);
        InvocationTargetException exception = assertThrows(InvocationTargetException.class,
                () -> guard.invoke(null, event));
        assertTrue(exception.getCause() instanceof IllegalStateException);
        assertTrue(exception.getCause().getMessage().contains("matching modified"));
    }

    @Test
    public void diagnosticsSurviveFileRoundTripWithoutMultiplyingOrdinaryTracks() throws IOException {
        SchemaFactory schemas = schemas();
        assertTrue(schemas.hasSchema("AHDC::kftrack_loo"));
        assertEquals(23000, schemas.getSchema("AHDC::kftrack_loo").getGroup());
        assertEquals(28, schemas.getSchema("AHDC::kftrack_loo").getItem());

        ArrayList<Hit> nominalHits = new ArrayList<>();
        for (int i = 0; i < LAYERS.length; i++) {
            Hit hit = new Hit(i + 1, LAYERS[i] / 10, LAYERS[i] % 10,
                    i + 3, 1.25 + i * 0.125, 1800, 80 + i);
            hit.setTrackId(17);
            hit.setResidual(-0.0625 + i * 0.015625);
            nominalHits.add(hit);
        }
        Track nominal = new Track(new TrackCandidate(nominalHits));
        nominal.set_trackId(17);
        nominal.setPositionAndMomentumVec(new double[]{1, 2, 3, 100, 200, 300});
        nominal.set_chi2(0.25);
        nominal.set_sum_residuals(0.125);

        List<LeaveOneLayerOutFitter.Result> variants = new ArrayList<>();
        for (int i = 0; i < LAYERS.length; i++) {
            int fitId = i + 1;
            Hit omitted = nominalHits.get(i);
            int status = i == 1 ? -3 : 1;
            Track fitted = null;
            List<LeaveOneLayerOutFitter.Residual> residuals = List.of();
            double predictedDoca = 1.0 + i * 0.125;
            double residual = omitted.getDoca() - predictedDoca;
            if (status == 1) {
                ArrayList<Hit> retained = new ArrayList<>();
                for (int j = 0; j < nominalHits.size(); j++) {
                    if (j != i) retained.add(nominalHits.get(j).copyForFit());
                }
                fitted = new Track(new TrackCandidate(retained));
                fitted.set_trackId(17);
                fitted.setPositionAndMomentumVec(new double[]{10.125 + i, 20, 30, 110, 210, 310});
                fitted.set_chi2(0.03125);
                fitted.set_sum_residuals(-0.0625);
                residuals = List.of(new LeaveOneLayerOutFitter.Residual(
                        omitted.getId(), predictedDoca, residual));
            }
            omitted.setLeaveOutResult(fitId, status, predictedDoca, residual);
            variants.add(new LeaveOneLayerOutFitter.Result(fitId, 17,
                    LAYERS[i] / 10, LAYERS[i] % 10, status, 7, 1,
                    status == 1 ? 4 : 2, fitted, residuals));
        }
        // Raw-hit output can also contain a hit for which diagnostics were not run.
        ArrayList<Hit> writtenHits = new ArrayList<>(nominalHits);
        Hit notRun = new Hit(99, 1, 1, 42, 0.75, 900, 60);
        notRun.setTrackId(-1);
        writtenHits.add(notRun);

        // HipoWriter refuses an existing path and may call System.exit(0).
        // Reserve a directory, not the output file, so a zero process exit
        // cannot masquerade as a completed JUnit round trip.
        Path directory = Files.createTempDirectory("ahdc-leave-layer-out-");
        Path file = directory.resolve("roundtrip.hipo");
        try {
            HipoDataSync output = new HipoDataSync(schemas);
            output.open(file.toString());
            try {
                DataEvent event = output.createEvent();
                RecoBankWriter banks = new RecoBankWriter();
                event.appendBanks(
                        banks.fillAHDCKFTrackBank(event, new ArrayList<>(List.of(nominal))),
                        banks.fillAHDCHitsBank(event, writtenHits),
                        banks.fillAHDCKFLeaveOutBank(event, variants));
                output.writeEvent(event);
            } finally {
                output.close();
            }

            HipoReader reader = new HipoReader();
            reader.open(file.toString());
            try {
                assertTrue(reader.hasNext());
                Event raw = new Event();
                reader.nextEvent(raw);
                DataEvent event = new HipoDataEvent(raw, reader.getSchemaFactory());
                assertFalse(reader.hasNext());

                DataBank ordinary = event.getBank("AHDC::kftrack");
                DataBank hits = event.getBank("AHDC::hits");
                DataBank fits = event.getBank("AHDC::kftrack_loo");
                assertEquals("Diagnostic variants must not become ordinary tracks", 1, ordinary.rows());
                assertEquals(17, ordinary.getInt("trackid", 0));
                assertEquals(8, ordinary.getInt("n_hits", 0));
                assertEquals(100, ordinary.getFloat("px", 0), 0);
                assertEquals(8, fits.rows());
                assertEquals(9, hits.rows());

                for (int i = 0; i < LAYERS.length; i++) {
                    assertEquals(i + 1, fits.getInt("fitid", i));
                    assertEquals(17, fits.getInt("parenttrackid", i));
                    assertEquals(LAYERS[i] / 10, fits.getByte("superlayer", i));
                    assertEquals(LAYERS[i] % 10, fits.getByte("layer", i));
                    assertEquals(7, fits.getInt("n_hits", i));
                    assertEquals(1, fits.getInt("n_omitted", i));
                    assertEquals(fits.getInt("fitid", i), hits.getInt("loo_fitid", i));
                    assertEquals(fits.getByte("status", i), hits.getByte("loo_status", i));
                    assertEquals("The normal residual must be preserved",
                            -0.0625 + i * 0.015625, hits.getDouble("residual", i), 0);
                    if (i == 1) {
                        assertEquals(-3, fits.getByte("status", i));
                        assertEquals(2, fits.getInt("n_seed_clusters", i));
                        for (String field : new String[]{"x", "y", "z", "px", "py", "pz", "chi2", "sum_residuals"}) {
                            assertTrue(field + " must be NaN for a failed fit", Double.isNaN(fits.getDouble(field, i)));
                        }
                        assertEquals(-1, fits.getByte("atof_match", i));
                        assertTrue(Double.isNaN(hits.getDouble("residual_loo", i)));
                        assertTrue(Double.isNaN(hits.getDouble("doca_loo", i)));
                    } else {
                        assertEquals(1, fits.getByte("status", i));
                        assertEquals(4, fits.getInt("n_seed_clusters", i));
                        assertEquals(10.125 + i, fits.getDouble("x", i), 0);
                        assertEquals(0.03125, fits.getDouble("chi2", i), 0);
                        assertEquals(-0.0625, fits.getDouble("sum_residuals", i), 0);
                        assertEquals(0.25, hits.getDouble("residual_loo", i), 0);
                        assertEquals(1.0 + i * 0.125, hits.getDouble("doca_loo", i), 0);
                    }
                }
                assertEquals(0, hits.getInt("loo_fitid", 8));
                assertEquals(0, hits.getByte("loo_status", 8));
                assertTrue(Double.isNaN(hits.getDouble("residual_loo", 8)));
                assertTrue(Double.isNaN(hits.getDouble("doca_loo", 8)));
            } finally {
                reader.close();
            }
        } finally {
            Files.deleteIfExists(file);
            Files.deleteIfExists(directory);
        }
    }
}
