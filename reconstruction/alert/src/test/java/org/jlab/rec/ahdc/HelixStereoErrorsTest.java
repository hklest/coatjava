package org.jlab.rec.ahdc;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotEquals;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.List;
import org.jlab.geom.prim.Line3D;
import org.jlab.rec.ahdc.AHDCCluster.AHDCCluster;
import org.jlab.rec.ahdc.AHDCCluster.AHDCClusterFinder;
import org.jlab.rec.ahdc.DocaCluster.DocaCluster;
import org.jlab.rec.ahdc.DocaCluster.DocaClusterRefiner;
import org.jlab.rec.ahdc.HelixFit.HelixFitJava;
import org.jlab.rec.ahdc.HelixFit.HelixFitObject;
import org.jlab.rec.ahdc.Hit.Hit;
import org.jlab.rec.ahdc.PreCluster.PreCluster;
import org.junit.Test;

/** The parts of the ALERT helixStereoErrors switch, on synthetic input. */
public class HelixStereoErrorsTest {

    private static final double TWIST = 0.35; // rad, stereo twist of a wire over its 300 mm

    /** One-hit precluster at azimuth phi (cluster convention) on a wire twisted by +-TWIST. */
    private static PreCluster preCluster(int superLayer, double radius, double phi, double twist, int nWires) {
        return preCluster(superLayer, radius, phi, twist, nWires, 0.5);
    }

    /** As above, with the azimuth a (atan2 convention) of the wire at its lower end. */
    private static PreCluster preCluster(int superLayer, double radius, double phi, double twist, int nWires, double a) {
        Line3D wire = new Line3D(radius * Math.cos(a), radius * Math.sin(a), -150,
                radius * Math.cos(a + twist), radius * Math.sin(a + twist), 150);
        Hit hit = new Hit(1, superLayer, 1, 1, 0.5, 200, 100) {
            @Override public Line3D getLine() { return wire; }
            @Override public double getRadius() { return radius; }
            @Override public int getNbOfWires() { return nWires; }
            @Override public double getX() { return -radius * Math.sin(phi); }
            @Override public double getY() { return -radius * Math.cos(phi); }
        };
        return new PreCluster(new ArrayList<>(List.of(hit)));
    }

    private static AHDCCluster pair(double radius, double phi, int nWires) {
        return new AHDCCluster(preCluster(1, radius - 2, phi, TWIST, nWires), preCluster(2, radius + 2, phi + TWIST, -TWIST, nWires));
    }

    private static double sigmaZ(int nWires) {
        return 300 / (2 * TWIST) * Math.hypot(Math.PI / nWires, Math.PI / nWires);
    }

    @Test
    public void stereoZError() {
        assertEquals(sigmaZ(50), pair(40, 2.0, 50).get_ZError(), 1e-9);
        assertTrue(Double.isInfinite(new AHDCCluster(preCluster(1, 40, 2.0, TWIST, 50)).get_ZError()));
    }

    private static int nClusters(boolean requireZInChamber, double otherPhi) {
        return nClusters(requireZInChamber, otherPhi, 0.5);
    }

    private static int nClusters(boolean requireZInChamber, double otherPhi, double azimuth) {
        AHDCClusterFinder finder = new AHDCClusterFinder(requireZInChamber);
        finder.findCluster(List.of(preCluster(1, 32, 2.0, TWIST, 47, azimuth), preCluster(2, 44, otherPhi, -TWIST, 56, azimuth)));
        return finder.get_AHDCClusters().size();
    }

    @Test
    public void stereoPairCrossingOutsideTheChamberIsRejected() {
        assertEquals(1, nClusters(false, 2.35)); // z = 0
        assertEquals(1, nClusters(true, 2.35));
        assertEquals(1, nClusters(false, 1.8)); // z = 236 mm
        assertEquals(0, nClusters(true, 1.8));
        assertEquals(1, nClusters(true, 2.6, Math.PI - 0.1)); // the first wire passes azimuth pi
        assertEquals(1, nClusters(true, 2.6, -Math.PI + 0.1)); // the second one does
    }

    @Test
    public void singleLayerClusterAndZWeights() {
        List<AHDCCluster> clusters = List.of(pair(32, 2.0, 50), pair(50, 2.1, 100),
                new AHDCCluster(preCluster(3, 62, 2.2, TWIST, 72)));
        List<DocaCluster> off = DocaClusterRefiner.buildRefinedClusters(clusters);
        List<DocaCluster> on = DocaClusterRefiner.buildRefinedClusters(clusters, true);
        assertEquals(off.size() - 1, on.size());
        assertEquals(2, off.get(off.size() - 1).get_ClusterIndex());
        double mean = 0;
        for (DocaCluster dc : on) mean += Math.pow(sigmaZ(dc.get_ClusterIndex() == 0 ? 50 : 100), -2) / on.size();
        for (int i = 0; i < on.size(); i++) {
            double s = sigmaZ(on.get(i).get_ClusterIndex() == 0 ? 50 : 100);
            assertEquals(off.get(i).get_Weight() / (s * s * mean), on.get(i).get_Weight(), 1e-9);
            assertEquals(off.get(i).get_Z(), on.get(i).get_Z(), 0.0);
        }
        assertNotEquals(off.get(0).get_Weight(), on.get(0).get_Weight(), 1e-6);
    }

    private static double[] helix(boolean useWeights, double... weights) {
        double[][] p = {{32, 1, -20}, {44, 3, 5}, {56, 6, 8}, {68, 10, 40}};
        List<DocaCluster> points = new ArrayList<>();
        for (int i = 0; i < p.length; i++) points.add(new DocaCluster(p[i][0], p[i][1], p[i][2], weights[i], 0, i));
        HelixFitObject h = new HelixFitJava().helix_fit_with_doca_selection(points, 1, useWeights);
        return new double[]{h.get_Z0(), h.get_Theta(), h.get_px(), h.get_py(), h.get_pz()};
    }

    @Test
    public void helixFitUsesTheWeightsOnlyWhenAsked() {
        double[] equal = helix(false, 1, 1, 1, 1);
        assertArrayEquals(equal, helix(false, 5, 1, 0.2, 1), 0.0);
        assertArrayEquals(equal, helix(true, 1, 1, 1, 1), 0.0);
        assertNotEquals(equal[0], helix(true, 5, 1, 0.2, 1)[0], 1e-6);
    }
}
