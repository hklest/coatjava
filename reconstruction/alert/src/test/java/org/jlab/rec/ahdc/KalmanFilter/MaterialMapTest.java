package org.jlab.rec.ahdc.KalmanFilter;

import java.util.HashMap;
import org.jlab.clas.pdg.PDGDatabase;
import org.jlab.clas.tracking.kalmanfilter.Material;
import org.junit.Test;

import static org.junit.Assert.*;

/** Default and corrected gas of the AHDC Kalman filter. */
public class MaterialMapTest {

    private static final double M = PDGDatabase.getParticleById(2212).mass() * 1000; // MeV

    /** Kinetic energy [MeV] lost by a 300 MeV/c proton that leaves the clear space at r = 5 mm and reaches r = 60 mm, no field. */
    private static double energyLoss(HashMap<String, Material> materials) {
        Stepper s = new Stepper(new double[] {5.0, 0.0, 0.0, 300.0, 0.0, 0.0});
        s.initialize(true);
        Propagator prop = new Propagator(new RungeKutta4(PDGDatabase.getParticleById(2212), 6, new double[] {0.0, 0.0, 0.0}));
        prop.propagate(s, new RadialSurfaceKFHit(60.0), materials);
        assertEquals(60.0, s.r(), 0.1);
        double loss = Math.hypot(300.0, M) - Math.hypot(s.p(), M);
        // the fixed-path propagation of the Jacobian crosses the same materials
        Stepper fixed = new Stepper(new double[] {5.0, 0.0, 0.0, 300.0, 0.0, 0.0});
        fixed.initialize(true);
        prop.propagateFixedPath(fixed, 55.0, materials);
        assertEquals(loss, Math.hypot(300.0, M) - Math.hypot(fixed.p(), M), 0.02 * loss);
        return loss;
    }

    /** Energy loss [MeV] of a 300 MeV/c proton in a path [mm] of one material, at constant momentum. */
    private static double loss(Material m, double path) {
        return m.getEloss(0.3, M / 1000, 1) * 1000 * path / 10;
    }

    @Test
    public void defaultMaterialsAreUnchanged() {
        HashMap<String, Material> m = MaterialMap.generateMaterials();
        assertEquals(4, m.size());
        assertEquals(1.39735E-3, m.get("BONuS12Gas").getDensity(), 0.0);
        assertEquals(3.69401E+4, m.get("BONuS12Gas").getX0(), 0.0);
        double expected = loss(m.get("BONuS12Gas"), 55.0);
        assertEquals(expected, energyLoss(m), 0.03 * expected); // one gas everywhere outside the target
    }

    @Test
    public void correctedGasDensityAndHelium() {
        HashMap<String, Material> m = MaterialMap.generateMaterials(true);
        Material gas = m.get("BONuS12Gas");
        Material helium = m.get(MaterialMap.HELIUM);
        // volume fractions weight the densities at 1 atm and 20 C, mg/cm3
        assertEquals(0.8 * 0.1664 + 0.2 * 1.842, gas.getDensity() * 1e3, 1e-3);
        // the radiation length follows the mass fractions, g/cm2
        double wHe = 0.8 * 0.1664 / (0.8 * 0.1664 + 0.2 * 1.842);
        assertEquals(1 / (wHe / 94.32 + (1 - wHe) / 36.20), gas.getX0() * gas.getDensity(), 0.05);
        double expected = loss(helium, 25.0) + loss(gas, 30.0); // helium up to 30 mm, AHDC gas beyond
        assertEquals(expected, energyLoss(m), 0.03 * expected);
    }
}
