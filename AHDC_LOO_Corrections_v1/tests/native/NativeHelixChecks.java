package org.jlab.rec.ahdc.HelixFit;

import java.util.ArrayList;
import java.util.List;
import org.jlab.rec.ahdc.DocaCluster.DocaCluster;

/** Runs actual HelixFitJava on small numerical inputs; no detector-performance claim. */
public final class NativeHelixChecks {
    interface Checked { void run() throws Exception; }
    static void check(String id, Checked body) {
        try { body.run(); System.out.println("RESULT\t" + id + "\tPASS\t"); }
        catch (Throwable e) {
            System.out.println("RESULT\t" + id + "\tFAIL\t" + e.toString().replace('\n', ' ').replace('\t', ' '));
        }
    }
    static void near(double actual, double expected, double tolerance, String what) {
        if (!Double.isFinite(actual) || !Double.isFinite(expected) || Math.abs(actual - expected) > tolerance)
            throw new AssertionError(what + ": actual=" + actual + ", expected=" + expected);
    }
    static double[][] points() {
        double[][] points = new double[12][3];
        for (int i = 0; i < points.length; i++) {
            double angle = 0.25 + 0.045*i;
            points[i][0] = 120 + 100*Math.cos(angle) + (i == 5 ? 0.15 : 0);
            points[i][1] = 100*Math.sin(angle);
            points[i][2] = -20 + 25*angle + (i%2 == 0 ? 0.08 : -0.08);
        }
        return points;
    }
    static void fallback(boolean explicitFalse) {
        // These two inputs exercise the insufficient-group and unsuccessful-selection fallbacks.
        double[][] xyz = {{30, 0, 5}, {40, 5, 10}, {50, 0, 15}};
        HelixFitJava fitter = new HelixFitJava();
        HelixFitObject expected = fitter.HelixFitWeighted(xyz.length, xyz, null, 1);
        for (boolean sameIndex : new boolean[]{false, true}) {
            List<DocaCluster> clusters = List.of(
                    new DocaCluster(30, 0, 5, 1, 11, 0),
                    new DocaCluster(40, 5, 10, 1, 11, sameIndex ? 0 : 1),
                    new DocaCluster(50, 0, 15, 1, 11, sameIndex ? 0 : 2));
            HelixFitObject result = explicitFalse
                    ? fitter.helix_fit_with_doca_selection(clusters, 1, false)
                    : fitter.helix_fit_with_doca_selection(clusters, 1);
            near(result.get_Theta(), expected.get_Theta(), 1e-12, "fallback theta in degrees");
            near(result.get_Phi(), expected.get_Phi(), 1e-12, "fallback phi in degrees");
            near(result.get_Mom(), expected.get_Mom(), 1e-9, "fallback momentum agrees with existing wrapper");
        }
    }
    static void chi2(boolean weighted) {
        double[][] xyz = points(); int n = xyz.length;
        double[] r = new double[n], phi = new double[n], w = new double[n], z = new double[n], wz = new double[n];
        double[] vv = new double[5], ee = new double[15], del = new double[n], delz = new double[n];
        for (int i = 0; i < n; i++) {
            r[i] = Math.hypot(xyz[i][0], xyz[i][1]); phi[i] = Math.atan2(xyz[i][1], xyz[i][0]);
            w[i] = weighted ? 1 + i*0.1 : 1; wz[i] = w[i]; z[i] = xyz[i][2];
        }
        HelixFitJava fitter = new HelixFitJava();
        // The old void return and corrected array return can both be ignored here.
        // Independently recover the two helper objectives from its residual outputs.
        fitter.rwfthc(n, r, phi, w, z, wz, 1, vv, ee, 0, 0, del, delz);
        double phiChi2 = 0, zChi2 = 0;
        for (int i = 0; i < n; i++) {
            phiChi2 += w[i]*r[i]*r[i]*del[i]*del[i];
            zChi2 += wz[i]*delz[i]*delz[i];
        }
        double expected = phiChi2 + zChi2/(n - 5); // Intentionally preserve the existing caller normalization.
        if (!(expected > 0)) throw new AssertionError("Fixture must have nonzero residuals");
        HelixFitObject result = weighted ? fitter.HelixFitWeighted(n, xyz, w, 0) : fitter.HelixFit(n, xyz, 0);
        near(result.get_Chi2(), expected, 1e-10, "helper chi-square reaches caller");
    }
    static void negativeAxis(boolean weighted) {
        double[][] exact = new double[12][3], nearby = new double[12][3];
        for (int i = 0; i < exact.length; i++) {
            double angle = 0.07*i;
            exact[i] = new double[]{-120 + 100*Math.cos(angle), 100*Math.sin(angle), 15*angle};
            nearby[i] = exact[i].clone();
        }
        nearby[0][1] = 1e-8; // The limit approaching x<0,y=0 from the upper half-plane.
        HelixFitJava fitter = new HelixFitJava();
        HelixFitObject onAxis = weighted ? fitter.HelixFitWeighted(exact.length, exact, null, 0)
                : fitter.HelixFit(exact.length, exact, 0);
        HelixFitObject limit = weighted ? fitter.HelixFitWeighted(nearby.length, nearby, null, 0)
                : fitter.HelixFit(nearby.length, nearby, 0);
        near(onAxis.get_Rho(), limit.get_Rho(), 1e-4, "negative-axis radius continuity");
        near(Math.abs(onAxis.get_Rho()), 100, 1e-4, "known input-circle radius at negative axis");
    }
    public static void main(String[] args) {
        System.out.println("SOURCE\tHelixFitJava\t" + HelixFitJava.class.getProtectionDomain().getCodeSource().getLocation());
        check("fallback_default_degrees", () -> fallback(false));
        check("fallback_explicit_false_degrees", () -> fallback(true));
        check("helper_chi2_unweighted", () -> chi2(false));
        check("helper_chi2_weighted", () -> chi2(true));
        check("negative_axis_unweighted", () -> negativeAxis(false));
        check("negative_axis_weighted", () -> negativeAxis(true));
    }
}
