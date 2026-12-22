package org.jlab.rec.ahdc.KalmanFilter;

import java.util.HashMap;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.jlab.clas.pdg.PDGDatabase;
import org.jlab.clas.pdg.PhysicsConstants;
import org.jlab.clas.tracking.kalmanfilter.Material;
import org.junit.Test;

import static org.junit.Assert.*;

/** Energy-loss straggling noise of KFitter.predict. */
public class StragglingTest {

    private static final double P = 300; // MeV/c
    /** Just off the axis: from x = 0 a step ends exactly on r = 3 mm and the propagation misses the wall. */
    private static final double START = 0.01;

    /** KFitter after one field-free prediction of a proton at (x, 0, 0) with momentum along x, from a zero covariance. */
    private static KFitter predict(HashMap<String, Material> materials, double x, KFHit hit, boolean forward) throws Exception {
        Propagator prop = new Propagator(new RungeKutta4(PDGDatabase.getParticleById(2212), 6, new double[] {0, 0, 0}));
        KFitter fitter = new KFitter(new ArrayRealVector(new double[] {x, 0, 0, P, 0, 0}),
                new Array2DRowRealMatrix(6, 6), prop, materials);
        fitter.predict(hit, forward);
        return fitter;
    }

    /** Q(px,px) from the material of the last step and the whole path length. */
    private static double lastMaterialNoise(Stepper s) {
        return noise(s, s.material.getDensity() * 0.000307075 * s.material.getZoverA(), s.s);
    }

    private static double noise(Stepper s, double densKZA, double path) {
        double mass = PhysicsConstants.massProton() * 1000;
        double me = PhysicsConstants.massElectron() * 1000;
        double p = s.p();
        double tau = (Math.sqrt(mass * mass + p * p) - mass) / mass;
        double ratio = me / mass;
        double tmax = 2.0 * me * tau * (tau + 2.) / (1. + 2.0 * (tau + 1.) * ratio + ratio * ratio);
        double beta2 = tau * (tau + 2.0) / ((tau + 1.0) * (tau + 1.0));
        double sigma2 = densKZA / beta2 * tmax * path / 10 * (1.0 - beta2 / 2) * 1000 * 1000;
        double e = Math.sqrt(p * p + mass * mass);
        double dE = Math.abs(s.dEdx);
        double dpdE = (e + dE) / Math.sqrt((e + dE) * (e + dE) - mass * mass);
        return Math.pow(Math.abs(s.y[3]) / p, 2) * Math.pow(dpdE, 2) * sigma2;
    }

    @Test
    public void oneGasAgreesWithLastMaterial() throws Exception {
        KFitter f = predict(MaterialMap.generateMaterials(true), 40, new RadialSurfaceKFHit(60), true);
        double expected = lastMaterialNoise(f.getStepper());
        assertTrue(expected > 0);
        assertEquals(expected, f.getErrorCovarianceMatrix().getEntry(3, 3), 1e-12 * expected);
    }

    @Test
    public void beamToFirstLayerSumsEveryMaterial() throws Exception {
        HashMap<String, Material> m = MaterialMap.generateMaterials(true);
        Material wall = m.get("Kapton");
        // target out to 3 mm, 60 um of wall, helium out to 30 mm, AHDC gas to the first layer at 32 mm; g/cm3 mm
        double expected = densZA(m.get("deuteriumGas")) * 3 + densZA(wall) * 0.060
                + densZA(m.get(MaterialMap.HELIUM)) * (30 - 3.06) + densZA(m.get("BONuS12Gas")) * 2;
        double tolerance = densZA(wall) * 0.004; // about one step inside the wall
        KFitter[] fits = {
            predict(m, START, new RadialSurfaceKFHit(32), true),
            predict(m, 32, new RadialKFHit(0, 0, 0), false)
        };
        for (KFitter f : fits) {
            Stepper s = f.getStepper();
            assertEquals(expected, s.sumDensZA, tolerance);
            double q = noise(s, 0.000307075 * s.sumDensZA, 1);
            assertEquals(q, f.getErrorCovarianceMatrix().getEntry(3, 3), 1e-12 * q);
        }
    }

    @Test
    public void defaultMaterialsKeepLastMaterialNoise() throws Exception {
        HashMap<String, Material> m = MaterialMap.generateMaterials();
        KFitter[] fits = {
            predict(m, START, new RadialSurfaceKFHit(32), true),
            predict(m, 32, new RadialKFHit(0, 0, 0), false)
        };
        for (KFitter f : fits) {
            assertEquals(lastMaterialNoise(f.getStepper()), f.getErrorCovarianceMatrix().getEntry(3, 3), 0.0);
        }
    }

    private static double densZA(Material m) {
        return m.getDensity() * m.getZoverA();
    }
}
