package org.jlab.service.alert;

import java.util.ArrayList;
import java.util.List;
import org.apache.commons.math3.linear.MatrixUtils;
import org.apache.commons.math3.linear.RealMatrix;
import org.jlab.io.base.DataBank;
import org.jlab.io.base.DataEvent;
import org.jlab.rec.ahdc.KalmanFilter.VertexKFHit;

/**
 * 3D electron vertex of the event as a beamline hit of the AHDC Kalman filter (YAML kfVertex3d).
 *
 * <p>z is the vz of the first REC::Particle electron outside the forward tagger. Its variance is C33 of REC::CovMat, or a polar
 * angle estimate when C33 is missing or too small, plus the part of the beam-spot width times cot(theta) that it does not contain yet, with the matching x-z and y-z
 * covariances. Charged forward-detector tracks with compatible vz are combined with it, which also shifts x and y. Without such an
 * electron z is unconstrained and only the beam line is constrained. Lengths are in mm, the banks in cm.
 */
final class ElectronVertex3d {

    /** minimum beam-spot sigma in x and y. */
    private static final double BEAMSPOT_SIGMA_MM = 0.30;
    /** a vz sigma of REC::CovMat below this is not used. */
    private static final double COLLAPSE_SIGMA_MM = 1.8;
    /** range of the vz sigma. */
    private static final double MIN_SIGMA_Z_MM = 1.5;
    private static final double MAX_SIGMA_Z_MM = 50.0;
    /** vz sigma without a usable C33: hypot(FALLBACK_THETA / sin(theta), FALLBACK_FLOOR). */
    private static final double FALLBACK_THETA_SIGMA_MM = 1.5;
    private static final double FALLBACK_FLOOR_SIGMA_MM = 8.0;
    /** a track is combined with the electron if the vz difference is within this many sigma. */
    private static final double FUSION_NSIG = 3.0;
    /** z variance of an unconstrained z. */
    private static final double FREE_Z_VAR_MM2 = 1e10;

    private ElectronVertex3d() {}

    /** Vertex constraint of one event: z in the lab frame, x and y as a shift from the beam position. */
    static final class Constraint {
        final boolean defined;
        final double deltaVxMm;
        final double deltaVyMm;
        final double vzLabMm;
        final RealMatrix cov3x3Mm2;
        final int nFusedTracks;

        private Constraint(boolean defined, double deltaVxMm, double deltaVyMm, double vzLabMm, RealMatrix cov3x3Mm2,
                int nFusedTracks) {
            this.defined = defined;
            this.deltaVxMm = deltaVxMm;
            this.deltaVyMm = deltaVyMm;
            this.vzLabMm = vzLabMm;
            this.cov3x3Mm2 = cov3x3Mm2;
            this.nFusedTracks = nFusedTracks;
        }
    }

    /** Vertex term of one track. */
    private static final class TrackTerm {
        double vzMm;
        double sigXMm;
        double sigYMm;
        double varZMm2;
        double rXz;
        double rYz;
        /** variance of z at fixed x and y. */
        double varZDcMm2;
    }

    /**
     * @param beamErrXMm error of the beam position in x, 0 if unknown
     * @param beamErrYMm error of the beam position in y, 0 if unknown
     */
    static Constraint extract(DataEvent event, double beamErrXMm, double beamErrYMm) {
        boolean hasBeamErrX = Double.isFinite(beamErrXMm) && beamErrXMm > 0.0;
        boolean hasBeamErrY = Double.isFinite(beamErrYMm) && beamErrYMm > 0.0;
        double sigX0 = hasBeamErrX ? Math.max(BEAMSPOT_SIGMA_MM, beamErrXMm) : BEAMSPOT_SIGMA_MM;
        double sigY0 = hasBeamErrY ? Math.max(BEAMSPOT_SIGMA_MM, beamErrYMm) : BEAMSPOT_SIGMA_MM;
        Constraint undefined = new Constraint(false, 0.0, 0.0, 0.0,
                MatrixUtils.createRealDiagonalMatrix(new double[] {sigX0 * sigX0, sigY0 * sigY0, FREE_Z_VAR_MM2}), 0);

        if (!event.hasBank("REC::Particle")) return undefined;
        DataBank recBank = event.getBank("REC::Particle");
        int electron = -1;
        for (int row = 0; row < recBank.rows() && electron < 0; row++) {
            boolean forwardTagger = Math.abs(recBank.getShort("status", row)) / 1000 == 1;
            if (recBank.getInt("pid", row) == 11 && !forwardTagger && Float.isFinite(recBank.getFloat("vz", row))) electron = row;
        }
        if (electron < 0) return undefined;

        DataBank covBank = event.hasBank("REC::CovMat") ? event.getBank("REC::CovMat") : null;
        TrackTerm trigger = trackTerm(recBank, electron, covBank, sigX0, sigY0, !hasBeamErrX && !hasBeamErrY, true);
        RealMatrix singleCov = VertexKFHit.sanitizeCovariance(MatrixUtils.createRealMatrix(new double[][] {
            {trigger.sigXMm * trigger.sigXMm, 0.0, trigger.rXz},
            {0.0, trigger.sigYMm * trigger.sigYMm, trigger.rYz},
            {trigger.rXz, trigger.rYz, trigger.varZMm2}
        }));
        Constraint single = new Constraint(true, 0.0, 0.0, trigger.vzMm, singleCov, 1);
        if (covBank == null) return single;

        List<TrackTerm> compatible = new ArrayList<>();
        compatible.add(trigger);
        for (int row = 0; row < recBank.rows(); row++) {
            if (row == electron) continue;
            int status = Math.abs(recBank.getShort("status", row));
            if (status < 2000 || status >= 4000) continue;
            int pid = Math.abs(recBank.getInt("pid", row));
            boolean charged = recBank.getByte("charge", row) != 0
                    || pid == 11 || pid == 13 || pid == 211 || pid == 321 || pid == 2212;
            if (!charged || !Float.isFinite(recBank.getFloat("vz", row))) continue;
            TrackTerm term = trackTerm(recBank, row, covBank, trigger.sigXMm, trigger.sigYMm, false, false);
            if (term == null) continue;
            double sigDeltaZ = Math.sqrt(trigger.varZMm2 + term.varZMm2);
            if (Math.abs(term.vzMm - trigger.vzMm) <= FUSION_NSIG * sigDeltaZ) compatible.add(term);
        }
        if (compatible.size() <= 1) return single;

        // weighted least squares for the shift from (beam x, beam y, electron vz)
        double sx2 = trigger.sigXMm * trigger.sigXMm;
        double sy2 = trigger.sigYMm * trigger.sigYMm;
        double[][] lambda = {
            {1.0 / sx2, 0.0, 0.0},
            {0.0, 1.0 / sy2, 0.0},
            {0.0, 0.0, 0.0}
        };
        double[] eta = {0.0, 0.0, 0.0};
        for (TrackTerm term : compatible) {
            double w = 1.0 / Math.max(VertexKFHit.MIN_DIAG_VARIANCE_MM2, term.varZDcMm2);
            double[] h = {-term.rXz / (term.sigXMm * term.sigXMm), -term.rYz / (term.sigYMm * term.sigYMm), 1.0};
            double dz = term.vzMm - trigger.vzMm;
            for (int i = 0; i < 3; i++) {
                eta[i] += w * dz * h[i];
                for (int j = 0; j < 3; j++) {
                    lambda[i][j] += w * h[i] * h[j];
                }
            }
        }
        RealMatrix cov = VertexKFHit.sanitizeCovariance(VertexKFHit.invertSpd3x3(MatrixUtils.createRealMatrix(lambda)));
        double[] delta = cov.operate(eta);
        if (!Double.isFinite(delta[0]) || !Double.isFinite(delta[1]) || !Double.isFinite(delta[2])) return single;
        return new Constraint(true, delta[0], delta[1], trigger.vzMm + delta[2], cov, compatible.size());
    }

    /**
     * Beamline hit of the constraint: x and y are the beam position of the run plus the vertex shift and the raster position.
     *
     * @param vzMm z of the constraint in the AHDC frame
     */
    static VertexKFHit beamHit(DataEvent event, Constraint vertex, double beamXMm, double beamYMm, double vzMm) {
        double rasterXMm = 0.0;
        double rasterYMm = 0.0;
        if (event.hasBank("RASTER::position") && event.getBank("RASTER::position").rows() > 0) {
            DataBank raster = event.getBank("RASTER::position");
            double x = raster.getFloat("x", 0);
            double y = raster.getFloat("y", 0);
            if (Double.isFinite(x)) rasterXMm = 10.0 * x;
            if (Double.isFinite(y)) rasterYMm = 10.0 * y;
        }
        return new VertexKFHit(beamXMm + vertex.deltaVxMm + rasterXMm, beamYMm + vertex.deltaVyMm + rasterYMm, vzMm,
                vertex.cov3x3Mm2);
    }

    /**
     * Vertex term of a row of REC::Particle. A track other than the electron needs a usable C33, else the term is null.
     *
     * @param inferBeamErr widen the beam spot to the REC::CovMat error along the track direction (no beam position error)
     */
    private static TrackTerm trackTerm(DataBank recBank, int row, DataBank covBank, double sigX0, double sigY0,
            boolean inferBeamErr, boolean isElectron) {
        double px = recBank.getFloat("px", row);
        double py = recBank.getFloat("py", row);
        double pz = recBank.getFloat("pz", row);
        double pt = Math.hypot(px, py);
        double p = Math.hypot(pt, pz);
        boolean hasDir = Double.isFinite(pt) && Double.isFinite(p) && pt > 1e-4 && p > 0.05;
        double ux = hasDir ? px / pt : 1.0;
        double uy = hasDir ? py / pt : 0.0;
        double cotTheta = hasDir ? pz / pt : 0.0;
        double sinTheta = hasDir ? Math.max(pt / p, 0.05) : 0.15;

        int covRow = -1;
        if (covBank != null) {
            for (int i = 0; i < covBank.rows() && covRow < 0; i++) {
                if (covBank.getShort("pindex", i) == row) covRow = i;
            }
        }

        double sigX = sigX0;
        double sigY = sigY0;
        boolean validC33 = false;
        double c33Mm2 = Double.NaN;
        double varParCov = 0.0; // position variance of REC::CovMat along the transverse track direction, 0 if unusable
        double cParZMm2 = 0.0;
        if (covRow >= 0) {
            double c33 = covBank.getFloat("C33", covRow);
            if (Double.isFinite(c33) && c33 > 0.0) {
                c33Mm2 = 100.0 * c33;
                validC33 = Math.sqrt(c33Mm2) >= COLLAPSE_SIGMA_MM;
            }
            if (validC33 && hasDir) {
                double c11 = covBank.getFloat("C11", covRow);
                double c12 = covBank.getFloat("C12", covRow);
                double c22 = covBank.getFloat("C22", covRow);
                double c13 = covBank.getFloat("C13", covRow);
                double c23 = covBank.getFloat("C23", covRow);
                if (Double.isFinite(c11) && Double.isFinite(c12) && Double.isFinite(c22)
                        && Double.isFinite(c13) && Double.isFinite(c23)) {
                    double vPar = 100.0 * (c11 * ux * ux + 2.0 * c12 * ux * uy + c22 * uy * uy);
                    if (Double.isFinite(vPar) && vPar >= 0.01) {
                        varParCov = vPar;
                        // projected on the track direction: the drift-chamber correlation across it is left out
                        cParZMm2 = 100.0 * (c13 * ux + c23 * uy);
                        if (inferBeamErr) {
                            double sigB = Math.min(2.0, Math.sqrt(varParCov));
                            sigX = Math.max(sigX, sigB);
                            sigY = Math.max(sigY, sigB);
                        }
                    }
                }
            }
        }
        if (!isElectron && !validC33) return null;

        double minVar = MIN_SIGMA_Z_MM * MIN_SIGMA_Z_MM;
        double maxVar = MAX_SIGMA_Z_MM * MAX_SIGMA_Z_MM;
        double sx2 = sigX * sigX;
        double sy2 = sigY * sigY;
        double varZMm2;
        double rXz;
        double rYz;
        if (varParCov > 0.0) {
            double varParBeam = sx2 * ux * ux + sy2 * uy * uy;
            double extraBeamZ = varParBeam > varParCov ? (varParBeam - varParCov) * cotTheta * cotTheta : 0.0;
            varZMm2 = Math.max(minVar, Math.min(maxVar, c33Mm2 + extraBeamZ));
            rXz = cParZMm2 * (sx2 / varParCov) * ux;
            rYz = cParZMm2 * (sy2 / varParCov) * uy;
        } else {
            double fallback = Math.hypot(FALLBACK_THETA_SIGMA_MM / sinTheta, FALLBACK_FLOOR_SIGMA_MM);
            double varZDc = validC33 ? c33Mm2 : fallback * fallback;
            double varBeamZ = hasDir ? (sx2 * ux * ux + sy2 * uy * uy) * cotTheta * cotTheta : 0.0;
            varZMm2 = Math.max(minVar, Math.min(maxVar, varZDc + varBeamZ));
            // a beam shift dx moves the point by -dx in x and its z by -dx*cot(theta)*cos(phi)
            rXz = hasDir ? sx2 * cotTheta * ux : 0.0;
            rYz = hasDir ? sy2 * cotTheta * uy : 0.0;
        }

        // keep the x, y part of the z variance below the total
        double coupledZ = rXz * rXz / sx2 + rYz * rYz / sy2;
        if (coupledZ >= 0.95 * varZMm2) {
            double scale = Math.sqrt((0.90 * varZMm2) / coupledZ);
            rXz *= scale;
            rYz *= scale;
            coupledZ = rXz * rXz / sx2 + rYz * rYz / sy2;
        }

        TrackTerm term = new TrackTerm();
        term.vzMm = 10.0 * recBank.getFloat("vz", row);
        term.sigXMm = sigX;
        term.sigYMm = sigY;
        term.varZMm2 = varZMm2;
        term.rXz = rXz;
        term.rYz = rYz;
        term.varZDcMm2 = Math.max(0.25 * minVar, varZMm2 - coupledZ);
        return term;
    }
}
