package org.jlab.rec.ahdc.KalmanFilter;

import java.util.ArrayList;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.EigenDecomposition;
import org.apache.commons.math3.linear.MatrixUtils;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.RealVector;
import org.jlab.clas.pdg.PDGDatabase;
import org.jlab.geom.prim.Line3D;
import org.jlab.geom.prim.Point3D;
import org.jlab.rec.ahdc.Hit.Hit;
import org.jlab.rec.alert.Track.Track;
import org.jlab.rec.alert.Track.TrackCandidate;
import org.junit.Test;

import static org.junit.Assert.*;

/**
 * Unit tests for 3D Cartesian {@link VertexKFHit}, analytic SPD Cholesky
 * inversion, beam-wander off-diagonal {@code (R_xz, R_yz)} coupling, and
 * {@code r = 0} origin stability in {@link KFitter} and {@link KalmanFilter}.
 */
public class VertexKFHitTest {

    private static final class SyntheticWireHit extends Hit {
        private final Line3D line;

        SyntheticWireHit(int id, Line3D line) {
            super(id, 1, 1, id, 0.0, 100.0, 50.0);
            this.line = line;
        }

        @Override
        public Line3D getLine() {
            return line;
        }

        @Override
        public double distance(Point3D point3D) {
            return line.distance(point3D).length();
        }
    }

    private static ArrayList<Hit> buildStereoProtonHits(double vx, double vy, double vz,
            double phi0, double cotTheta) {
        double[] radii = {32.0, 38.0, 44.0, 52.0, 60.0};
        double[] stereoSlope = {0.004, -0.004, 0.004, -0.004, 0.004};
        ArrayList<Hit> hits = new ArrayList<>(radii.length);
        for (int i = 0; i < radii.length; i++) {
            double r = radii[i];
            double zHit = vz + r * cotTheta;
            double phiMid = phi0 - stereoSlope[i] * zHit;
            double xMid = vx + r * Math.cos(phiMid);
            double yMid = vy + r * Math.sin(phiMid);
            double xHit = vx + r * Math.cos(phi0);
            double yHit = vy + r * Math.sin(phi0);
            double scale = 150.0 / zHit;
            double hx = (xHit - xMid) * scale;
            double hy = (yHit - yMid) * scale;
            hits.add(new SyntheticWireHit(i + 1, new Line3D(
                    xMid - hx, yMid - hy, -150.0,
                    xMid + hx, yMid + hy, 150.0)));
        }
        return hits;
    }

    private static void assertSpdAndFinite(RealMatrix m, String label) {
        assertEquals(3, m.getRowDimension());
        assertEquals(3, m.getColumnDimension());
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                assertTrue(label + " non-finite at (" + i + "," + j + ")", Double.isFinite(m.getEntry(i, j)));
                assertEquals(label + " asymmetric at (" + i + "," + j + ")",
                        m.getEntry(i, j), m.getEntry(j, i), 1e-12 * Math.max(1.0, Math.abs(m.getEntry(i, j))));
            }
        }
        EigenDecomposition eig = new EigenDecomposition(m);
        for (double ev : eig.getRealEigenvalues()) {
            assertTrue(label + " non-SPD eigenvalue " + ev, ev > 0.0);
        }
    }

    @Test
    public void cartesian3d_projection_spd_guard_and_r_zero_stability() {
        double vx = -1.1;
        double vy = 0.35;
        double vz = -25.0;
        VertexKFHit hit = new VertexKFHit(vx, vy, vz);

        // Distance to beamline depends only on transverse displacement (z-invariant)
        assertEquals(0.0, hit.distance(new Point3D(vx, vy, 120.0)), 1e-12);
        assertEquals(5.0, hit.distance(new Point3D(vx + 3.0, vy - 4.0, -80.0)), 1e-12);

        // Exact r = 0 state: H must remain [I_3, 0_3] without polar collapse
        RealVector stateAtOrigin = new ArrayRealVector(new double[]{vx, vy, -19.0, 120.0, -90.0, 60.0});
        RealMatrix h = hit.getProjectionMatrix(stateAtOrigin);
        assertEquals(3, h.getRowDimension());
        assertEquals(6, h.getColumnDimension());
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 6; j++) {
                assertEquals(i == j ? 1.0 : 0.0, h.getEntry(i, j), 0.0);
            }
        }
        RealVector inn = hit.getInnovationVector(stateAtOrigin);
        assertArrayEquals(new double[]{0.0, 0.0, -6.0}, inn.toArray(), 1e-12);

        // SPD floor & correlation clamp + exact Cholesky inverse across extreme scale 0.09..1e10
        RealMatrix badCov = MatrixUtils.createRealMatrix(new double[][]{
                {1e-9, 0.02, 5.0},
                {0.0, 0.09, 0.0},
                {7.0, 0.0, 1.0}
        });
        hit.setMeasurementNoise(badCov);
        RealMatrix sanitized = hit.getMeasurementNoiseMatrix();
        assertSpdAndFinite(sanitized, "sanitized");
        assertTrue(sanitized.getEntry(0, 0) >= VertexKFHit.MIN_DIAG_VARIANCE_MM2);

        RealMatrix extremeCov = MatrixUtils.createRealMatrix(new double[][]{
                {0.09, 0.0, 0.0},
                {0.0, 0.09, 0.0},
                {0.0, 0.0, 1e10}
        });
        RealMatrix extInv = VertexKFHit.invertSpd3x3(extremeCov);
        RealMatrix prod = extremeCov.multiply(extInv);
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                assertEquals(i == j ? 1.0 : 0.0, prod.getEntry(i, j), 1e-10);
            }
        }

        // Single KFitter update at r = 0 produces finite SPD posterior covariance and zero NaNs
        hit.setMeasurementNoise(MatrixUtils.createRealMatrix(new double[][]{
                {0.09, 0.0, 0.50},
                {0.0, 0.09, -0.20},
                {0.50, -0.20, 64.0}
        }));
        RungeKutta4 rk4 = new RungeKutta4(PDGDatabase.getParticleById(2212), 6, new double[]{0.0, 0.0, 0.0});
        KFitter kfit = new KFitter(
                stateAtOrigin,
                MatrixUtils.createRealDiagonalMatrix(new double[]{5.0, 5.0, 100.0, 100.0, 100.0, 100.0}),
                new Propagator(rk4),
                MaterialMap.generateMaterials());
        kfit.correct(hit);
        RealVector xPost = kfit.getStateEstimationVector();
        RealMatrix pPost = kfit.getErrorCovarianceMatrix();
        assertTrue("chi2 should be finite positive, got " + kfit.chi2, Double.isFinite(kfit.chi2) && kfit.chi2 > 0.0);
        for (int i = 0; i < 6; i++) {
            assertTrue("Non-finite posterior entry " + i, Double.isFinite(xPost.getEntry(i)));
            assertTrue("Non-positive posterior variance " + i, pPost.getEntry(i, i) > 0.0);
        }
    }

    @Test
    public void offdiagonal_beam_wander_correlation_reduces_vz_bias() {
        // Elastic-like event with horizontal beam wander deltaX = +0.60 mm:
        // electron at phi_e=0, theta_e=10 deg measures z_FD = z_true - deltaX * cot(theta_e) at x=0;
        // proton at phi_p=pi, theta_p=45 deg extrapolated to x=0 arrives at z_PCA = z_true + deltaX * cot(theta_p).
        double deltaX = 0.60;
        double zTrue = -15.0;
        double cotE = 1.0 / Math.tan(Math.toRadians(10.0)); // ~5.6713
        double cotP = 1.0 / Math.tan(Math.toRadians(45.0)); // 1.0
        double sigmaB = 0.30;
        double sigmaB2 = sigmaB * sigmaB; // 0.09 mm^2
        double sigmaDc = 0.50;
        double varDc = sigmaDc * sigmaDc;

        double vzFd = zTrue - deltaX * cotE;
        double zPcaPred = zTrue + deltaX * cotP;
        RealVector predState = new ArrayRealVector(new double[]{0.0, 0.0, zPcaPred, -200.0, 0.0, 200.0});

        // Proton backward state covariance at PCA has uncertainty Sigma_s^2 = 100 mm^2 along track tangent (-1, 0, cotP)
        double sigS2 = 100.0;
        RealMatrix predCov = MatrixUtils.createRealMatrix(new double[][]{
                {sigS2, 0.0, -sigS2 * cotP, 0.0, 0.0, 0.0},
                {0.0, 0.04, 0.0, 0.0, 0.0, 0.0},
                {-sigS2 * cotP, 0.0, sigS2 * cotP * cotP, 0.0, 0.0, 0.0},
                {0.0, 0.0, 0.0, 100.0, 0.0, 0.0},
                {0.0, 0.0, 0.0, 0.0, 100.0, 0.0},
                {0.0, 0.0, 0.0, 0.0, 0.0, 100.0}
        });
        double varZTot = varDc + sigmaB2 * cotE * cotE;
        double rxz = sigmaB2 * cotE; // positive covariance E[(-dx)(-dx*cotE)] = +sigmaB^2 * cotE

        RungeKutta4 rk4 = new RungeKutta4(PDGDatabase.getParticleById(2212), 6, new double[]{0.0, 0.0, 0.0});
        MaterialMap.generateMaterials();

        // 1) Correlated 3x3 VertexKFHit with exact +R_xz
        VertexKFHit hitCorr = new VertexKFHit(0.0, 0.0, vzFd, MatrixUtils.createRealMatrix(new double[][]{
                {sigmaB2, 0.0, rxz},
                {0.0, sigmaB2, 0.0},
                {rxz, 0.0, varZTot}
        }));
        KFitter fitCorr = new KFitter(predState.copy(), predCov.copy(), new Propagator(rk4), MaterialMap.generateMaterials());
        fitCorr.correct(hitCorr);
        double xCorr = fitCorr.getStateEstimationVector().getEntry(0);
        double zCorr = fitCorr.getStateEstimationVector().getEntry(2);
        double sigZCorr = Math.sqrt(fitCorr.getErrorCovarianceMatrix().getEntry(2, 2));

        // 2) Diagonal-only VertexKFHit (R_xz = 0)
        VertexKFHit hitDiag = new VertexKFHit(0.0, 0.0, vzFd,
                MatrixUtils.createRealDiagonalMatrix(new double[]{sigmaB2, sigmaB2, varZTot}));
        KFitter fitDiag = new KFitter(predState.copy(), predCov.copy(), new Propagator(rk4), MaterialMap.generateMaterials());
        fitDiag.correct(hitDiag);
        double zDiag = fitDiag.getStateEstimationVector().getEntry(2);
        double sigZDiag = Math.sqrt(fitDiag.getErrorCovarianceMatrix().getEntry(2, 2));

        assertTrue("Correlated R_xz should pull x toward true beam wander +" + deltaX + " (got x=" + xCorr + ")",
                xCorr > 0.35);
        assertTrue("Correlated R_xz must reduce |z_post - z_true| vs diagonal R (corr="
                        + Math.abs(zCorr - zTrue) + ", diag=" + Math.abs(zDiag - zTrue) + ")",
                Math.abs(zCorr - zTrue) < Math.abs(zDiag - zTrue));
        assertEquals("Correlated update should recover z_true to < 0.15 mm when sigma_DC=0.5 mm",
                zTrue, zCorr, 0.15);
        assertTrue("Correlated posterior sigma_z (" + sigZCorr + ") must tighten vs diagonal (" + sigZDiag + ")",
                sigZCorr < sigZDiag);

        // 3) Negative sign (-R_xz) would degrade |z_post - z_true| far worse than correlated +R_xz
        VertexKFHit hitWrongSign = new VertexKFHit(0.0, 0.0, vzFd, MatrixUtils.createRealMatrix(new double[][]{
                {sigmaB2, 0.0, -rxz},
                {0.0, sigmaB2, 0.0},
                {-rxz, 0.0, varZTot}
        }));
        KFitter fitWrong = new KFitter(predState.copy(), predCov.copy(), new Propagator(rk4), MaterialMap.generateMaterials());
        fitWrong.correct(hitWrongSign);
        double zWrong = fitWrong.getStateEstimationVector().getEntry(2);
        assertTrue("Wrong-sign -R_xz worsens z_true residual (" + Math.abs(zWrong - zTrue) + " vs " + Math.abs(zCorr - zTrue) + ")",
                Math.abs(zWrong - zTrue) > 5.0 * Math.abs(zCorr - zTrue));
    }

    @Test
    public void fitv2_integrates_vertexkfhit_and_ndf_parity() throws Exception {
        double vx = -1.1;
        double vy = 0.3;
        double vz = -15.0;
        double phi0 = 0.7;
        double cot = 0.4;
        double pt = 280.0;

        ArrayList<Hit> hits1 = buildStereoProtonHits(vx, vy, vz, phi0, cot);
        Track tCart = new Track(new TrackCandidate(hits1));
        tCart.set_trackId(1);

        ArrayList<Hit> hits2 = buildStereoProtonHits(vx, vy, vz, phi0, cot);
        Track tRad = new Track(new TrackCandidate(hits2));
        tRad.set_trackId(2);

        KalmanFilter kf = new KalmanFilter(PDGDatabase.getParticleById(2212), 25);
        Propagator propagator = new Propagator(
                new RungeKutta4(PDGDatabase.getParticleById(2212), 6, new double[]{0.0, 0.0, 0.0}));
        RealVector startAtBeam = new ArrayRealVector(new double[]{
                vx, vy, vz, pt * Math.cos(phi0), pt * Math.sin(phi0), pt * cot});

        VertexKFHit cartConstrained = new VertexKFHit(vx, vy, vz, MatrixUtils.createRealMatrix(new double[][]{
                {0.09, 0.0, 0.35},
                {0.0, 0.09, 0.0},
                {0.35, 0.0, 16.0}
        }));
        RadialKFHit radConstrained = new RadialKFHit(vx, vy, vz);
        radConstrained.setCenter(vx, vy);
        radConstrained.setMeasurementNoise(MatrixUtils.createRealDiagonalMatrix(new double[]{0.09, 1e10, 16.0}));

        KFitter fCart = kf.fitV2(tCart, startAtBeam, hits1, cartConstrained, propagator);
        KFitter fRad = kf.fitV2(tRad, startAtBeam, hits2, radConstrained, propagator);
        assertEquals(fRad.getStateEstimationVector().getDimension(), fCart.getStateEstimationVector().getDimension());
        assertEquals(tRad.get_fit_ndf(), tCart.get_fit_ndf());
        RealVector xCart = fCart.getStateEstimationVector();
        for (int i = 0; i < 6; i++) {
            assertTrue(Double.isFinite(xCart.getEntry(i)));
        }
        assertEquals(vx, xCart.getEntry(0), 0.35);
        assertEquals(vy, xCart.getEntry(1), 0.35);
        assertEquals(vz, xCart.getEntry(2), 1.5);

        // Unconstrained z (R_zz = 1e10) yields nBeam = 1 just like RadialKFHit
        ArrayList<Hit> hitsFreeZ = buildStereoProtonHits(vx, vy, vz, phi0, cot);
        Track tFreeZ = new Track(new TrackCandidate(hitsFreeZ));
        tFreeZ.set_trackId(3);
        VertexKFHit cartFreeZ = new VertexKFHit(vx, vy, 0.0,
                MatrixUtils.createRealDiagonalMatrix(new double[]{0.09, 0.09, 1e10}));
        KFitter fFreeZ = kf.fitV2(tFreeZ, startAtBeam, hitsFreeZ, cartFreeZ, propagator);
        assertNotNull(fFreeZ);
        assertEquals(tCart.get_fit_ndf() - 1, tFreeZ.get_fit_ndf());
    }

    @Test
    public void stockFitAcceptsVertexKfHit() {
        double vx = -1.1;
        double vy = 0.3;
        double vz = -15.0;
        double phi0 = 0.7;
        double pt = 280.0;
        Track track = new Track(new TrackCandidate(buildStereoProtonHits(vx, vy, vz, phi0, 0.4)));
        track.set_trackId(1);
        track.setPositionAndMomentumVec(new double[]{0.0, 0.0, vz, pt * Math.cos(phi0), pt * Math.sin(phi0), pt * 0.4});
        track.setBeamlineHit(new VertexKFHit(vx, vy, vz,
                MatrixUtils.createRealDiagonalMatrix(new double[]{0.09, 0.09, 16.0})));

        KalmanFilter kf = new KalmanFilter(PDGDatabase.getParticleById(2212), 5);
        ArrayList<Track> tracks = new ArrayList<>();
        tracks.add(track);
        kf.propagation(tracks, 50.0, false);

        assertFalse(track.is_kfFailed());
        assertEquals(vx, track.get_X0(), 0.5);
        assertEquals(vy, track.get_Y0(), 0.5);
    }
}
