package org.jlab.service.alert;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import org.jlab.io.base.DataBank;
import org.jlab.io.base.DataEvent;
import org.jlab.rec.ahdc.KalmanFilter.VertexKFHit;
import org.junit.Test;

/** 3D electron vertex of the ALERT Kalman filter. */
public class ElectronVertex3dTest {

    private static DataEvent newEvent() {
        if (System.getProperty("CLAS12DIR") == null) System.setProperty("CLAS12DIR", "../../");
        org.jlab.io.hipo.HipoDataEvent ev = org.jlab.analysis.physics.TestEvent.get(org.jlab.detector.base.DetectorType.ATOF);
        ev.removeBanks(ev.getBankList());
        return ev;
    }

    private static void setRow(DataBank rec, int row, int pid, int status, int charge, double px, double py, double pz, double vzCm) {
        rec.setInt("pid", row, pid);
        rec.setShort("status", row, (short) status);
        rec.setByte("charge", row, (byte) charge);
        rec.setFloat("px", row, (float) px);
        rec.setFloat("py", row, (float) py);
        rec.setFloat("pz", row, (float) pz);
        rec.setFloat("vz", row, (float) vzCm);
    }

    private static void setCovRow(DataBank cov, int row, int pindex, double c11, double c12, double c13, double c22, double c23,
            double c33) {
        cov.setShort("pindex", row, (short) pindex);
        cov.setFloat("C11", row, (float) c11);
        cov.setFloat("C12", row, (float) c12);
        cov.setFloat("C13", row, (float) c13);
        cov.setFloat("C22", row, (float) c22);
        cov.setFloat("C23", row, (float) c23);
        cov.setFloat("C33", row, (float) c33);
    }

    /** one forward electron at phi, theta = 12 deg, with one covariance row (none if c33 is NaN). */
    private static DataEvent electron(double phi, double vzCm, double c11, double c12, double c13, double c22, double c23,
            double c33) {
        double theta = Math.toRadians(12.0);
        DataEvent ev = newEvent();
        DataBank rec = ev.createBank("REC::Particle", 1);
        setRow(rec, 0, 11, -2000, -1, 2.2 * Math.sin(theta) * Math.cos(phi), 2.2 * Math.sin(theta) * Math.sin(phi),
                2.2 * Math.cos(theta), vzCm);
        ev.appendBank(rec);
        if (!Double.isNaN(c33)) {
            DataBank cov = ev.createBank("REC::CovMat", 1);
            setCovRow(cov, 0, 0, c11, c12, c13, c22, c23, c33);
            ev.appendBank(cov);
        }
        return ev;
    }

    @Test
    public void forwardTaggerElectronSkipped() {
        DataEvent ev = newEvent();
        DataBank rec = ev.createBank("REC::Particle", 2);
        setRow(rec, 0, 11, -1000, -1, 0.1, 0.0, 2.0, -5.0);
        setRow(rec, 1, 11, -2000, -1, 0.4, 0.0, 2.0, 2.5);
        ev.appendBank(rec);
        ElectronVertex3d.Constraint v = ElectronVertex3d.extract(ev, 0.0, 0.0);
        assertTrue(v.defined);
        assertEquals(25.0, v.vzLabMm, 1e-4);
    }

    @Test
    public void forwardTaggerOnlyOrNoBankLeavesVertexUndefined() {
        DataEvent ev = newEvent();
        DataBank rec = ev.createBank("REC::Particle", 1);
        setRow(rec, 0, 11, -1000, -1, 0.1, 0.0, 2.0, -5.0);
        ev.appendBank(rec);
        for (DataEvent event : new DataEvent[] {ev, newEvent()}) {
            ElectronVertex3d.Constraint v = ElectronVertex3d.extract(event, 0.0, 0.0);
            assertFalse(v.defined);
            assertEquals(0.09, v.cov3x3Mm2.getEntry(0, 0), 1e-9);
            assertEquals(1e10, v.cov3x3Mm2.getEntry(2, 2), 1.0);
        }
    }

    @Test
    public void covarianceAndBeamSpot() {
        double cot = 1.0 / Math.tan(Math.toRadians(12.0));
        // C33 = 0.16 cm^2 (4 mm), no beam spot in C11..C22: the 0.30 mm beam spot is added to z
        ElectronVertex3d.Constraint v1 = ElectronVertex3d.extract(electron(0, 1.5, 1e-6, 0, 0, 0.12, 0, 0.16), 0.0, 0.0);
        assertEquals(15.0, v1.vzLabMm, 1e-4);
        assertEquals(0.09, v1.cov3x3Mm2.getEntry(0, 0), 1e-6);
        assertEquals(0.09 * cot, v1.cov3x3Mm2.getEntry(0, 2), 1e-4);
        assertEquals(0.0, v1.cov3x3Mm2.getEntry(1, 2), 1e-6);
        assertEquals(Math.sqrt(16.0 + 0.09 * cot * cot), Math.sqrt(v1.cov3x3Mm2.getEntry(2, 2)), 1e-3);

        // covariance with a 0.33 mm beam spot and a 4 mm drift-chamber error across the track, and a correlation of the
        // latter with vz that must be projected out
        double phi = Math.toRadians(35.0);
        double ux = Math.cos(phi);
        double uy = Math.sin(phi);
        double b = 0.033 * 0.033;
        double perp = 0.16;
        double perpZ = 0.12;
        DataEvent ev = electron(phi, -2.0, b * ux * ux + perp * uy * uy, (b - perp) * ux * uy, b * cot * ux - perpZ * uy,
                b * uy * uy + perp * ux * ux, b * cot * uy + perpZ * ux, 0.85);
        ElectronVertex3d.Constraint v2 = ElectronVertex3d.extract(ev, 0.33, 0.33);
        assertEquals(0.33 * 0.33, v2.cov3x3Mm2.getEntry(0, 0), 1e-6);
        assertEquals(100.0 * b * cot * ux, v2.cov3x3Mm2.getEntry(0, 2), 1e-4);
        assertEquals(100.0 * b * cot * uy, v2.cov3x3Mm2.getEntry(1, 2), 1e-4);
        assertEquals(85.0, v2.cov3x3Mm2.getEntry(2, 2), 1e-3);
        // beam position error below the floor: the floor applies
        ElectronVertex3d.Constraint v3 = ElectronVertex3d.extract(ev, 0.25, 0.25);
        assertEquals(0.09 * cot * ux, v3.cov3x3Mm2.getEntry(0, 2), 1e-4);
    }

    @Test
    public void collapsedOrMissingCovarianceUsesThetaEstimate() {
        double theta = Math.toRadians(12.0);
        double cot = 1.0 / Math.tan(theta);
        double sigma = Math.hypot(Math.hypot(1.5 / Math.sin(theta), 8.0), 0.30 * cot);
        for (double c33 : new double[] {0.016, Double.NaN}) {
            ElectronVertex3d.Constraint v = ElectronVertex3d.extract(electron(0, 0.0, 0, 0, 0, 0, 0, c33), 0.0, 0.0);
            assertTrue(v.defined);
            assertEquals(sigma, Math.sqrt(v.cov3x3Mm2.getEntry(2, 2)), 1e-3);
            assertEquals(0.09 * cot, v.cov3x3Mm2.getEntry(0, 2), 1e-4);
        }
    }

    @Test
    public void multiTrackFusionRejectsOutlierNeutralAndForwardTagger() {
        double th1 = Math.toRadians(12.0);
        double th2 = Math.toRadians(15.0);
        DataEvent ev = newEvent();
        DataBank rec = ev.createBank("REC::Particle", 5);
        setRow(rec, 0, 11, -2000, -1, 2.0 * Math.sin(th1), 0.0, 2.0 * Math.cos(th1), 1.0);
        setRow(rec, 1, 211, 2000, 1, -1.5 * Math.sin(th2), 0.0, 1.5 * Math.cos(th2), 1.6);
        setRow(rec, 2, -211, 2000, -1, Math.sin(th2), 0.0, Math.cos(th2), 9.0);
        setRow(rec, 3, 22, 2000, 0, 0.1, 0.2, 1.0, 1.2);
        setRow(rec, 4, 11, 1000, -1, 0.1, 0.0, 2.0, 1.2);
        ev.appendBank(rec);
        DataBank cov = ev.createBank("REC::CovMat", 3);
        for (int i = 0; i < 3; i++) setCovRow(cov, i, i, 0, 0, 0, 0, 0, 1.0);
        ev.appendBank(cov);

        ElectronVertex3d.Constraint fused = ElectronVertex3d.extract(ev, 0.0, 0.0);
        assertEquals(2, fused.nFusedTracks);
        assertEquals(13.0, fused.vzLabMm, 0.3);
        assertTrue(Math.sqrt(fused.cov3x3Mm2.getEntry(2, 2)) < 7.8);
        assertTrue(fused.cov3x3Mm2.getEntry(0, 0) <= 0.09 + 1e-6);
        // at the common z both track lines are at positive x
        assertTrue(fused.deltaVxMm > 1e-3 && fused.deltaVxMm < 1.0);
        assertEquals(0.0, fused.deltaVyMm, 1e-6);
        assertEquals(0.5 + fused.deltaVxMm, ElectronVertex3d.beamHit(ev, fused, 0.5, 0.0, 51.0).getVx(), 1e-9);
    }

    @Test
    public void beamHitAddsBeamShiftAndRaster() {
        DataEvent ev = electron(0, 1.5, 0, 0, 0, 0, 0, 0.16);
        ElectronVertex3d.Constraint v = ElectronVertex3d.extract(ev, 0.0, 0.0);
        VertexKFHit noRaster = ElectronVertex3d.beamHit(ev, v, 0.5, -0.25, 51.0);
        assertEquals(0.5, noRaster.getVx(), 1e-9);
        assertEquals(-0.25, noRaster.getVy(), 1e-9);
        assertEquals(51.0, noRaster.getVz(), 1e-9);

        DataBank raster = ev.createBank("RASTER::position", 1);
        raster.setFloat("x", 0, 0.1f);
        raster.setFloat("y", 0, -0.2f);
        ev.appendBank(raster);
        VertexKFHit withRaster = ElectronVertex3d.beamHit(ev, v, 0.5, -0.25, 51.0);
        assertEquals(1.5, withRaster.getVx(), 1e-6);
        assertEquals(-2.25, withRaster.getVy(), 1e-6);
        assertEquals(v.cov3x3Mm2.getEntry(2, 2), withRaster.getMeasurementNoiseMatrix().getEntry(2, 2), 1e-9);
    }
}
