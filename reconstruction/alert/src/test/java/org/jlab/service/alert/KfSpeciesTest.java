package org.jlab.service.alert;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotEquals;

import java.util.ArrayList;
import org.apache.commons.math3.linear.RealMatrix;
import org.jlab.io.base.DataBank;
import org.jlab.rec.ahdc.Hit.Hit;
import org.jlab.rec.alert.Track.Track;
import org.jlab.rec.alert.Track.TrackCandidate;
import org.junit.Test;

/** The helpers of the kfSpecies key: momentum over charge to momentum and back, and the ATOF flight time. */
public class KfSpeciesTest {

    private static Track track() {
        Track t = new Track(new TrackCandidate(new ArrayList<Hit>()));
        t.setPositionAndMomentumVec(new double[] {1, 2, 3, 100.1, -50.3, 70.7});
        RealMatrix cov = t.getErrorCovarianceMatrix().copy();
        cov.setEntry(0, 3, 0.3);
        cov.setEntry(3, 0, 0.3);
        cov.setEntry(3, 4, 0.7);
        cov.setEntry(4, 3, 0.7);
        t.setErrorCovarianceMatrix(cov);
        return t;
    }

    private static double[] state(Track t) {
        return new double[] {t.get_X0(), t.get_Y0(), t.get_Z0(), t.get_px(), t.get_py(), t.get_pz()};
    }

    @Test
    public void chargeOneLeavesTheTrack() {
        Track t = track();
        RealMatrix cov = t.getErrorCovarianceMatrix();
        ALERTEngine.scaleToCharge(t, 1);
        assertArrayEquals(state(track()), state(t), 0);
        assertEquals(cov, t.getErrorCovarianceMatrix());
    }

    @Test
    public void chargeTwoScalesMomentumAndCovariance() {
        Track t = track();
        ALERTEngine.scaleToCharge(t, 2);
        assertArrayEquals(new double[] {1, 2, 3, 200.2, -100.6, 141.4}, state(t), 1e-12);
        RealMatrix cov = t.getErrorCovarianceMatrix(), old = track().getErrorCovarianceMatrix();
        for (int i = 0; i < 6; i++) {
            for (int j = 0; j < 6; j++) {
                double f = (i < 3 ? 1 : 2) * (j < 3 ? 1 : 2);
                assertEquals(f * old.getEntry(i, j), cov.getEntry(i, j), 1e-12);
            }
        }
    }

    /** The default keeps the proton mass of the wedge selection to the last bit; d and He4 are slower at the same p/Z. */
    @Test
    public void wedgeFlightTimeFollowsTheHypothesis() {
        double mp = 938.272, p0 = 250, p2 = 240;
        double proton = 0.5 * (Math.sqrt(1 + mp * mp / (p0 * p0)) + Math.sqrt(1 + mp * mp / (p2 * p2)));
        assertEquals(proton, ALERTEngine.wedgeInvBeta(p0, p2, 2212), 0);
        double md = 1876.12, ma = 3728.4;
        assertEquals(0.5 * (Math.hypot(1, md / p0) + Math.hypot(1, md / p2)), ALERTEngine.wedgeInvBeta(p0, p2, 1000010020), 1e-12);
        assertEquals(0.5 * (Math.hypot(1, ma / (2 * p0)) + Math.hypot(1, ma / (2 * p2))),
                ALERTEngine.wedgeInvBeta(p0, p2, 1000020040), 1e-12);
        assertNotEquals(proton, ALERTEngine.wedgeInvBeta(p0, p2, 1000020040), 1);
    }

    @Test
    public void gfitSeedIsMomentumOverCharge() {
        if (System.getProperty("CLAS12DIR") == null) System.setProperty("CLAS12DIR", "../../");
        org.jlab.io.hipo.HipoDataEvent event = org.jlab.analysis.physics.TestEvent.get(org.jlab.detector.base.DetectorType.ATOF);
        event.removeBanks(event.getBankList());
        DataBank kf = event.createBank("AHDC::kftrack", 1);
        kf.setFloat("px", 0, 300);
        kf.setFloat("py", 0, 400);
        kf.setFloat("pz", 0, 0);
        double[] one = GFitEngineAdapter.seed(kf, 0, null, 1);
        assertArrayEquals(one, GFitEngineAdapter.seed(kf, 0, null, 1, 1), 0);
        double[] two = GFitEngineAdapter.seed(kf, 0, null, 1, 2);
        assertEquals(0.25, two[1], 1e-12);
        for (int i : new int[] {0, 2, 3, 4}) assertEquals(one[i], two[i], 0);
        // the helix fit is momentum over charge already
        DataBank helix = event.createBank("AHDC::track", 1);
        helix.setInt("trackid", 0, 1);
        helix.setFloat("px", 0, 300);
        double[] h = GFitEngineAdapter.seed(kf, -1, helix, 1, 2);
        assertEquals(0.3, h[1], 1e-7);
        assertEquals(1, h[4], 0);
    }
}
