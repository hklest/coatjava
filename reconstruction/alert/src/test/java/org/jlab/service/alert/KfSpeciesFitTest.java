package org.jlab.service.alert;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import org.apache.commons.math3.linear.MatrixUtils;
import org.jlab.clas.pdg.PDGDatabase;
import org.jlab.clas.pdg.PDGParticle;
import org.jlab.geom.base.ConstantProvider;
import org.jlab.geom.detector.alert.AHDC.AlertDCDetector;
import org.jlab.geom.detector.alert.AHDC.AlertDCFactory;
import org.jlab.geom.prim.Point3D;
import org.jlab.rec.ahdc.Hit.Hit;
import org.jlab.rec.ahdc.KalmanFilter.KalmanFilter;
import org.jlab.rec.ahdc.KalmanFilter.MaterialMap;
import org.jlab.rec.ahdc.KalmanFilter.RadialKFHit;
import org.jlab.rec.ahdc.KalmanFilter.RungeKutta4;
import org.jlab.rec.ahdc.KalmanFilter.Stepper;
import org.jlab.rec.alert.AlertTier1;
import org.jlab.rec.alert.Track.Track;
import org.jlab.rec.alert.Track.TrackCandidate;
import org.junit.After;
import org.junit.Test;

/** Noiseless deuteron and He4 tracks in the AHDC geometry, fitted with their own hypothesis and as protons. */
public class KfSpeciesFitTest {

    private static final int[] LAYERS = {11, 21, 22, 31, 32, 41, 42, 51};
    private static final double FIELD = -50; // kG

    private static final ConstantProvider ZERO_CP = new ConstantProvider() {
        @Override public boolean hasConstant(String name) { return false; }
        @Override public int length(String name) { return 0; }
        @Override public double getDouble(String name, int row) { return 0.0; }
        @Override public int getInteger(String name, int row) { return 0; }
    };

    private final AlertDCDetector ahdc = new AlertDCFactory().createDetectorCLAS(ZERO_CP);

    @After
    public void restoreTier1() {
        AlertTier1.set(false);
    }

    /** One hit per layer on the wire nearest to the trajectory from (0, 0, z), with its exact distance. */
    private ArrayList<Hit> hits(PDGParticle particle, double p, double theta, double phi, double z) {
        double[] best = new double[LAYERS.length];
        java.util.Arrays.fill(best, 1e9);
        int[] wire = new int[LAYERS.length];
        Stepper s = new Stepper(new double[] {1e-3, 0, z, p * Math.sin(theta) * Math.cos(phi), p * Math.sin(theta) * Math.sin(phi), p * Math.cos(theta)});
        s.initialize(true);
        RungeKutta4 rk = new RungeKutta4(particle, 6, new double[] {0, 0, FIELD / 10 * 0.001});
        var materials = MaterialMap.generateMaterials();
        while (s.r() < 72) {
            // the target wall of the filter's propagator, 60 um of Kapton at r = 3 mm, crossed in fine steps
            s.h = s.r() < 3.5 ? 0.003 : 0.05;
            s.material = materials.get(s.r() < 3 ? "deuteriumGas" : s.r() < 3.06 ? "Kapton" : "BONuS12Gas");
            rk.doOneStep(s);
            Point3D at = new Point3D(s.y[0], s.y[1], s.y[2]);
            for (int l = 0; l < LAYERS.length; l++) {
                var layer = ahdc.getSector(1).getSuperlayer(LAYERS[l] / 10).getLayer(LAYERS[l] % 10);
                Point3D m = layer.getComponent(1).getLine().midpoint();
                if (Math.abs(Math.hypot(m.x(), m.y()) - s.r()) > 6) continue;
                for (int w = 1; w <= layer.getNumComponents(); w++) {
                    double d = layer.getComponent(w).getLine().distance(at).length();
                    if (d < best[l]) { best[l] = d; wire[l] = w; }
                }
            }
        }
        ArrayList<Hit> out = new ArrayList<>();
        for (int l = 0; l < LAYERS.length; l++) {
            Hit h = new Hit(l + 1, LAYERS[l] / 10, LAYERS[l] % 10, wire[l], best[l], 500, 100);
            h.setWirePosition(ahdc);
            out.add(h);
        }
        return out;
    }

    /**
     * Fitted over true momentum, the median over the azimuth, after the two passes of the engine: a proton fit, then the
     * second pass under the given hypothesis. The momentum of a proton second pass of a charge-2 track is taken times Z.
     */
    private double ratio(PDGParticle truth, PDGParticle hypothesis, double p) {
        ArrayList<Double> ratio = new ArrayList<>();
        int trueZ = truth.charge();
        for (int i = 0; i < 15; i++) {
            double phi = -3 + 0.4 * i, theta = 1.4, q = p / trueZ;
            Track t = new Track(new TrackCandidate(hits(truth, p, theta, phi, 20)));
            t.set_trackId(1);
            t.setPositionAndMomentumVec(new double[] {0, 0, 20, q * Math.sin(theta) * Math.cos(phi), q * Math.sin(theta) * Math.sin(phi), q * Math.cos(theta)});
            RadialKFHit beam = new RadialKFHit(0, 0, 20);
            beam.setCenter(0, 0);
            beam.setMeasurementNoise(MatrixUtils.createRealDiagonalMatrix(new double[] {0.09, 1e10, 64}));
            t.setBeamlineHit(beam);
            ArrayList<Track> tracks = new ArrayList<>();
            tracks.add(t);
            KalmanFilter kf = new KalmanFilter(PDGDatabase.getParticleById(2212), 15);
            kf.propagation(tracks, FIELD, false);
            ALERTEngine.scaleToCharge(t, hypothesis.charge());
            kf.set_particle(hypothesis);
            kf.propagation(tracks, FIELD, false);
            assertFalse(t.is_kfFailed());
            double fitted = Math.sqrt(t.get_px() * t.get_px() + t.get_py() * t.get_py() + t.get_pz() * t.get_pz());
            ratio.add(fitted * trueZ / hypothesis.charge() / p);
        }
        ratio.sort(null);
        return ratio.get(ratio.size() / 2);
    }

    private void lessBias(int pid, double p) {
        PDGParticle truth = PDGDatabase.getParticleById(pid), proton = PDGDatabase.getParticleById(2212);
        for (boolean tier1 : new boolean[] {false, true}) {
            AlertTier1.set(tier1);
            double right = ratio(truth, truth, p), asProton = ratio(truth, proton, p);
            String m = "pid " + pid + " hcTier1 " + tier1 + ": own " + right + ", proton " + asProton;
            System.out.println(m);
            assertTrue(m, Math.abs(right - 1) < Math.abs(asProton - 1));
            assertEquals(m, 1, right, 0.08);
        }
    }

    @Test
    public void deuteronIsLessBiasedUnderItsOwnHypothesis() {
        lessBias(1000010020, 220);
    }

    @Test
    public void heliumIsLessBiasedUnderItsOwnHypothesis() {
        lessBias(1000020040, 360);
    }
}
