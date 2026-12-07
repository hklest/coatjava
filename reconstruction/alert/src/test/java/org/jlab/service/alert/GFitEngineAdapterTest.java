package org.jlab.service.alert;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.jlab.io.base.DataBank;
import org.jlab.io.base.DataEvent;
import org.jlab.rec.ahdc.GlobalFit.AtofPositionTable;
import org.jlab.rec.ahdc.GlobalFit.AtofTerm;
import org.jlab.rec.ahdc.GlobalFit.CcdbConstants;
import org.jlab.rec.ahdc.GlobalFit.CellGeometry;
import org.jlab.rec.ahdc.GlobalFit.FieldGrid;
import org.jlab.rec.ahdc.GlobalFit.GFitConfig;
import org.jlab.rec.ahdc.GlobalFit.GFitEvent;
import org.jlab.rec.ahdc.GlobalFit.GFitResult;
import org.jlab.rec.ahdc.GlobalFit.GFitTrack;
import org.jlab.rec.ahdc.GlobalFit.GFitWorkspace;
import org.jlab.rec.ahdc.GlobalFit.GlobalTrackFitter;
import org.jlab.rec.ahdc.GlobalFit.HitRecovery;
import org.jlab.rec.ahdc.GlobalFit.MaterialStack;
import org.jlab.rec.ahdc.GlobalFit.Propagator;
import org.jlab.rec.ahdc.GlobalFit.TrackCost;
import org.jlab.rec.ahdc.Hit.Hit;
import org.jlab.rec.ahdc.Hit.HitReader;
import org.jlab.utils.groups.IndexedTable;
import org.junit.Test;

/**
 * GFitEngineAdapter input building, recovery pool, rows, regime selection, per-track failure handling and the
 * AHDC::gtrack schema, on synthetic input and without engine init().
 */
public class GFitEngineAdapterTest {

    /** An event without banks that carries the full dictionary (the ATOF test event with its banks removed). */
    private static DataEvent emptyEvent() {
        if (System.getProperty("CLAS12DIR") == null) System.setProperty("CLAS12DIR", "../../");
        org.jlab.io.hipo.HipoDataEvent ev = org.jlab.analysis.physics.TestEvent.get(org.jlab.detector.base.DetectorType.ATOF);
        ev.removeBanks(ev.getBankList());
        return ev;
    }

    /** Eight layers of axial wires at the nominal layer radii, 47 to 99 wires, between the end plates. */
    private static CellGeometry geometry() {
        int[] nw = {47, 56, 56, 72, 72, 87, 87, 99};
        double[] rad = {32., 38., 42., 48., 52., 58., 62., 68.};
        int[] layoff = new int[9];
        for (int i = 0; i < 8; i++) layoff[i + 1] = layoff[i] + nw[i];
        double[] wo = new double[3 * layoff[8]], we = new double[3 * layoff[8]];
        for (int li = 0; li < 8; li++) {
            for (int w = 0; w < nw[li]; w++) {
                int g = layoff[li] + w;
                double a = 2 * Math.PI * w / nw[li];
                wo[3 * g] = we[3 * g] = rad[li] * Math.cos(a);
                wo[3 * g + 1] = we[3 * g + 1] = rad[li] * Math.sin(a);
                wo[3 * g + 2] = -188.0;
                we[3 * g + 2] = 162.5;
            }
        }
        return CellGeometry.fromWireEnds(wo, we, layoff);
    }

    /** A uniform 5 T solenoid on the grid of the engine. */
    private static FieldGrid field() {
        int n = GFitEngineAdapter.FIELD_NR * GFitEngineAdapter.FIELD_NZ;
        double[] bz = new double[n];
        java.util.Arrays.fill(bz, 5.0);
        return FieldGrid.fromArrays(GFitEngineAdapter.FIELD_STEP, GFitEngineAdapter.FIELD_STEP, GFitEngineAdapter.FIELD_ZMIN, 0.0,
            GFitEngineAdapter.FIELD_NR, GFitEngineAdapter.FIELD_NZ, new double[n], bz);
    }

    private static Propagator propagator(double[] beam) {
        return new Propagator(field(), MaterialStack.standard(), beam[0], beam[1]);
    }

    private static AtofPositionTable[] atofTables() {
        AtofPositionTable t = AtofPositionTable.fromKeys(k -> 0.0, new double[2 * 2 * AtofPositionTable.NBAR], "deployed");
        return new AtofPositionTable[] {t, t};
    }

    private static GFitEngineAdapter.Fits fits(GFitConfig cfg, double[] beam) {
        return new GFitEngineAdapter.Fits(cfg, beam, propagator(beam), geometry(), atofTables(), true);
    }

    /** an event whose AHDC::adc rows are (layer byte, component) pairs, raw ADC 100 + row, leading edge 300 + row. */
    private static GFitEvent event(CellGeometry geo, int[] layer, int[] comp, double start) {
        GFitEvent ev = new GFitEvent();
        int n = layer.length;
        ev.startTime = start;
        ev.rAdc = new int[n]; ev.rWf = new int[n]; ev.rLet = new double[n]; ev.rTot = new double[n]; ev.rPed = new double[n];
        for (int r = 0; r < n; r++) { ev.rAdc[r] = 100 + r; ev.rLet[r] = 300 + r; ev.rTot[r] = 50; ev.rPed[r] = 200; }
        GFitEngineAdapter.wires(layer, comp, geo.layoff, ev);
        return ev;
    }

    @Test
    public void layerAndWireFromLayerByte() {
        CellGeometry geo = geometry();
        GFitEvent ev = event(geo, new int[] {11, 21, 51, 51, 12, 22, 51}, new int[] {1, 3, 99, 1, 1, 0, 100}, 30);
        int[] lo = geo.layoff;
        assertArrayEquals(new int[] {0, 1, 7, 7, -1, -1, -1}, ev.rLi);
        assertArrayEquals(new int[] {0, 2, 98, 0, -1, -1, -1}, ev.rWire);
        assertArrayEquals(new int[] {lo[0], lo[1] + 2, lo[7] + 98, lo[7], -1, -1, -1}, ev.eg);
    }

    @Test
    public void seedFromMomentum() {
        double[] s = GFitEngineAdapter.seed(100.0, 100.0, 0.0, 12.5);
        assertEquals(Math.PI / 4, s[0], 1e-15);
        assertEquals(Math.sqrt(2) * 0.1, s[1], 1e-15);
        assertEquals(Math.PI / 2, s[2], 1e-15);
        assertEquals(12.5, s[3], 0);
        assertTrue(Double.isNaN(GFitEngineAdapter.seed(Double.NaN, 1, 1, 0)[1]));
        assertEquals(67.0 + 10 * 0.5, GFitEngineAdapter.zElectron(0.5, 1.0, false), 1e-12);
        assertEquals(36.0 + 10 * 0.5, GFitEngineAdapter.zElectron(0.5, -1.0, false), 1e-12);
        assertEquals(5.0, GFitEngineAdapter.zElectron(0.5, 1.0, true), 0);
        assertEquals(6.7, GFitEngineAdapter.zShiftCm(1.0, false), 0);
        assertEquals(3.6, GFitEngineAdapter.zShiftCm(-1.0, false), 0);
        assertEquals(0.0, GFitEngineAdapter.zShiftCm(1.0, true), 0);
        assertEquals(1, GFitEngineAdapter.half(15));
        assertEquals(0, GFitEngineAdapter.half(-4));
    }

    @Test
    public void trackInputs() {
        CellGeometry geo = geometry();
        GFitEvent ev = event(geo, new int[] {11, 21, 22, 31, 32}, new int[] {5, 6, 7, 8, 9}, 30);
        List<Hit> hits = new ArrayList<>();
        hits.add(new Hit(4, 3, 1, 8, 1.2, 0, 150.0));      // row 3
        hits.add(new Hit(1, 1, 1, 5, 0.4, 0, -5.0));       // row 0
        hits.add(new Hit(2, 2, 1, 6, Double.NaN, 0, 80));  // row 1, NaN doca: left out
        hits.add(new Hit(4, 3, 1, 8, 1.2, 0, 150.0));      // row 3 again: taken once
        hits.add(new Hit(3, 2, 2, 7, 2.0, 0, -30.0));      // row 2
        boolean[] in = new boolean[5];
        GFitTrack t = GFitEngineAdapter.track(7, hits, ev, geo, 2.0, new double[] {0.1, 0.4, 1.2, 3.0, 0}, in);
        assertEquals(7, t.trackid);
        assertArrayEquals(new int[] {0, 2, 3}, t.hrow);
        assertArrayEquals(new int[] {ev.eg[0], ev.eg[2], ev.eg[3]}, t.hg);
        assertArrayEquals(new double[] {0.4, 2.0, 1.2}, t.hm, 0);
        assertArrayEquals(new int[] {1, 2, 0}, t.hism);
        assertArrayEquals(new int[] {0, 2, 3}, t.hcls);
        assertEquals(2.0 * HitRecovery.kfError(100, -5.0), t.hsig[0], 0);
        assertEquals(2.0 * HitRecovery.kfError(103, 150.0), t.hsig[2], 0);
        assertEquals(geo.half[ev.eg[2]], t.hh[1], 0);
        assertEquals(0.4, t.seedP, 0);
        assertNull(t.hwft);
        assertArrayEquals(new boolean[] {true, true, true, true, false}, in);      // the NaN-doca row is on the track: not a candidate
    }

    private static IndexedTable t0Table(double t0) {
        IndexedTable t = new IndexedTable(3, "t0");
        for (int l : GFitEngineAdapter.LAYERS) for (int w = 1; w <= 99; w++) {
            t.addEntry(1, l, w);
            t.setDoubleValue(t0, "t0", 1, l, w);
        }
        return t;
    }

    private static IndexedTable t2dTable() {
        String[] c = new String[16];
        for (int i = 0; i < 16; i++) c[i] = "c" + i;
        IndexedTable t = new IndexedTable(3, String.join(":", c));
        double[] v = {0.1, 0.02, 0.3, 0.015, 0.5, 0.01, 60, 10, 160, 20, 0, 0, 0, 0, 0, 0};
        for (int l : GFitEngineAdapter.LAYERS) for (int w = 1; w <= 99; w++) {
            t.addEntry(1, l, w);
            for (int i = 0; i < 16; i++) t.setDoubleValue(v[i], c[i], 1, l, w);
        }
        return t;
    }

    @Test
    public void poolFromRowsOnNoTrack() {
        CellGeometry geo = geometry();
        GFitEvent ev = event(geo, new int[] {11, 21, 22, 12}, new int[] {5, 6, 7, 1}, 30);
        IndexedTable t2d = t2dTable();
        boolean[] in = {true, false, false, false};      // row 0 on a track, rows 1, 2 pruned or never on one, row 3 unknown layer
        GFitEngineAdapter.pool(ev, in, GFitConfig.stockDefault(), t0Table(200), t2d);
        assertArrayEquals(new int[] {1, 2}, ev.pEv);
        assertArrayEquals(new int[] {ev.eg[1], ev.eg[2]}, ev.pG);
        assertEquals(301 - 200 - 30, ev.pTime[0], 0);
        assertEquals(HitReader.timeToDistance(1, 21, 6, 71.0, t2d), ev.pDoca[0], 0);
        assertEquals(50.0, ev.pTot[1], 0);
        GFitEvent nostart = event(geo, new int[] {11, 21}, new int[] {5, 6}, Double.NaN);
        GFitEngineAdapter.pool(nostart, new boolean[2], GFitConfig.stockDefault(), t0Table(200), t2d);
        assertEquals(0, nostart.nPool());
    }

    /** a fit stub: status 0 at a fixed state, throws for the track with id 2. */
    private static final class Stub implements GFitEngineAdapter.TrackFit {
        @Override
        public int fit(GFitTrack t, GFitEvent ev, boolean zPrior, GFitWorkspace ws, GFitResult out) {
            if (t.trackid == 2) throw new IllegalStateException("stub");
            out.status = 0; out.u[0] = 0.5; out.u[1] = 0.3; out.u[2] = Math.log(0.25); out.u[3] = -12; out.u[4] = 1.1;
            out.cov[0] = 0.04; out.cov[1] = 0.001; out.cov[2 * GFitConfig.NPAR + 2] = 0.002; out.cost = 7.5; out.nh = t.nHits();
            return 1;
        }

        @Override
        public int[] atof(GFitResult r, GFitEvent ev, GFitEngineAdapter.Scratch s) { return new int[] {3, 1, 4}; }

        @Override
        public double[] beam() { return new double[] {-1.05, 0.0}; }
    }

    private static GFitTrack stubTrack(int id) {
        return new GFitTrack(id, new int[] {1, 2, 3}, new double[3], new double[3], new double[3], new int[3], new int[3],
            new int[3], 0, 0.3, 1, 0);
    }

    @Test
    public void fitThrows() {
        GFitTrack[] t = {stubTrack(1), stubTrack(2), stubTrack(3)};
        GFitEngineAdapter.Row[] rows = new GFitEngineAdapter.Row[3];
        GFitEvent ev = new GFitEvent();
        ev.ze = 70;
        GFitEngineAdapter.fitTracks(new Stub(), t, new int[] {0, 128, 0}, ev, true, new GFitEngineAdapter.Scratch(), rows);
        for (int k : new int[] {0, 2}) {
            assertEquals(k + 1, rows[k].trackid);
            assertEquals(0, rows[k].status);
            assertEquals(250.0, rows[k].p, 1e-12);
            assertEquals(1, rows[k].nAdded);
            assertEquals(3, rows[k].atofSector);
        }
        assertEquals(2, rows[1].trackid);
        assertEquals(4, rows[1].status);
        assertEquals(128, rows[1].flags);
        assertTrue(Double.isNaN(rows[1].p) && Double.isNaN(rows[1].cost));
        assertEquals(-1, rows[1].atofSector);
        assertEquals(70, ev.ze, 0);
    }

    /** a track in skip is left as the caller set it (gfitMinHits). */
    @Test
    public void skippedTrackKeepsItsRow() {
        GFitTrack[] t = {stubTrack(1), stubTrack(3)};
        GFitEngineAdapter.Row kept = new GFitEngineAdapter.Row();
        kept.trackid = 3;
        kept.status = GFitEngineAdapter.STATUS_KF_ONLY;
        GFitEngineAdapter.Row[] rows = {null, kept};
        GFitEngineAdapter.fitTracks(new Stub(), t, new int[] {0, 0}, new GFitEvent(), true, new GFitEngineAdapter.Scratch(), rows,
            new boolean[] {false, true});
        assertEquals(0, rows[0].status);
        assertSame(kept, rows[1]);
    }

    @Test
    public void rowFromResult() {
        GFitResult r = new GFitResult(10);
        new Stub().fit(stubTrack(1), null, true, null, r);
        r.flags = 9;
        GFitEngineAdapter.Row w = GFitEngineAdapter.Row.of(5, r, 64, 2, new int[] {-1, -1, -1}, new double[] {-1.05, 0.0});
        assertEquals(9 | 64, w.flags);
        assertEquals(-1.05 - 0.5 * Math.sin(0.3), w.x, 1e-12);
        assertEquals(0.5 * Math.cos(0.3), w.y, 1e-12);
        assertEquals(-12, w.z, 0);
        assertEquals(250 * Math.sin(1.1) * Math.cos(0.3), w.px, 1e-9);
        assertEquals(250 * Math.cos(1.1), w.pz, 1e-9);
        assertEquals(0.04, w.cov[0], 0);       // c00
        assertEquals(0.001, w.cov[1], 0);      // c01
        assertEquals(0.002, w.cov[9], 0);      // c22 (ln p)
        r.u[1] = 3 * Math.PI / 2;
        assertEquals(-Math.PI / 2, GFitEngineAdapter.Row.of(5, r, 0, 0, new int[] {-1, -1, -1}, new double[2]).phi0, 1e-12);
        r.status = 1;
        GFitEngineAdapter.Row bad = GFitEngineAdapter.Row.of(5, r, 0, 0, new int[] {-1, -1, -1}, new double[2]);
        assertTrue(Double.isNaN(bad.p) && Double.isNaN(bad.x) && Double.isNaN(bad.cov[0]));
        assertEquals(7.5, bad.cost, 0);
    }

    /** a track kept out of the fit by gfitMinHits: Kalman-filter state, status 5, flag 4096. */
    @Test
    public void kalmanOnlyRow() {
        DataEvent event = emptyEvent();
        DataBank kf = event.createBank("AHDC::kftrack", 1);
        kf.setFloat("x", 0, -1.0f); kf.setFloat("y", 0, 2.0f); kf.setFloat("z", 0, 30.0f);
        kf.setFloat("px", 0, 100.0f); kf.setFloat("py", 0, 100.0f); kf.setFloat("pz", 0, 0.0f);
        GFitEngineAdapter.Row w = GFitEngineAdapter.Row.kalman(9, kf, 0, GFitEngineAdapter.FLAG_NO_ELECTRON, 4, new double[] {-1.0, 0.0});
        assertEquals(GFitEngineAdapter.STATUS_KF_ONLY, w.status);
        assertEquals(GFitEngineAdapter.FLAG_KF_ONLY | GFitEngineAdapter.FLAG_NO_ELECTRON, w.flags);
        assertEquals(4, w.nHits);
        assertEquals(Math.sqrt(2) * 100.0, w.p, 1e-4);
        assertEquals(Math.PI / 4, w.phi0, 1e-6);
        assertEquals(Math.PI / 2, w.theta, 1e-6);
        assertEquals(30.0, w.z0, 0);
        assertEquals(-1, w.atofSector);
        assertTrue(Double.isNaN(w.cost) && Double.isNaN(w.cov[0]));
    }

    private static IndexedTable beam(double x, double y) {
        IndexedTable t = new IndexedTable(3, "x_offset:y_offset");
        t.addEntry(0, 0, 0);
        t.setDoubleValue(x, "x_offset", 0, 0, 0);
        t.setDoubleValue(y, "y_offset", 0, 0, 0);
        return t;
    }

    @Test
    public void beamIsTheRunBeamPosition() {
        Map<String, IndexedTable> m = new HashMap<>();
        m.put(CcdbConstants.BEAM, beam(0.052, -0.023));
        double[] b = new CcdbConstants((run, name) -> m.get(name)).beamXY(1);
        assertArrayEquals(new double[] {0.52, -0.23}, b, 1e-12);
        GFitEngineAdapter.Fits f = fits(GFitConfig.stockDefault(), b);
        assertEquals(0.52, f.cfg.beamX(), 1e-12);
        assertEquals(-0.23, f.cfg.beamY(), 1e-12);
        assertArrayEquals(b, f.beam(), 0);
    }

    /** a run without a table of the fit gets no AHDC::gtrack bank, and the event is left alone. */
    @Test
    public void missingTableSkipsTheFit() {
        GFitEngineAdapter adapter = new GFitEngineAdapter(true, true, GFitConfig.Regime.HIGH, 0, Double.NaN);
        DataEvent event = emptyEvent();
        adapter.process(event, 1, null, (run, name) -> null, new ArrayList<>(), null, null, null, false);
        assertFalse(event.hasBank("AHDC::gtrack"));
    }

    /** the occupancy gate: fewer than 14 raw wedges per event on average selects the low-rate fits, more the high-rate ones. */
    @Test
    public void regimeSelection() {
        double[] beam = {-1.05, 0.0};
        GFitEngineAdapter.Fits high = fits(GFitConfig.highRateDefault(), beam), low = fits(GFitConfig.lowRateDefault(), beam);
        GFitEngineAdapter.RunContext single = new GFitEngineAdapter.RunContext(1, null, Collections.emptyList(), high, null, null, null,
            GFitEngineAdapter.WEDGES_THRESH);
        assertSame(high, single.selectFits(emptyEvent()));

        GFitEngineAdapter.RunContext lowRun = new GFitEngineAdapter.RunContext(1, null, Collections.emptyList(), high, low, null, null,
            GFitEngineAdapter.WEDGES_THRESH);
        assertSame(low, lowRun.selectFits(atofEvent(9)));
        GFitEngineAdapter.RunContext highRun = new GFitEngineAdapter.RunContext(2, null, Collections.emptyList(), high, low, null, null,
            GFitEngineAdapter.WEDGES_THRESH);
        assertSame(high, highRun.selectFits(atofEvent(20)));
        assertEquals(14.0, GFitEngineAdapter.WEDGES_THRESH, 0);
    }

    /** an event with n wedge rows (component other than 10) in ATOF::hits. */
    private static DataEvent atofEvent(int n) {
        DataEvent ev = emptyEvent();
        DataBank atof = ev.createBank("ATOF::hits", n + 1);
        for (int r = 0; r < n; r++) atof.setInt("component", r, 1);
        atof.setInt("component", n, 10);      // a bar row does not count
        ev.appendBank(atof);
        return ev;
    }

    @Test
    public void highRateAndLowRateConfigurations() {
        String prev = System.getProperty("alert.tier1");
        try {
            System.setProperty("alert.tier1", "true");
            GFitConfig high = GFitEngineAdapter.config(true, GFitConfig.Regime.HIGH);
            assertEquals(1.5, high.errScale(), 1e-12);
            assertEquals(1.0, high.dboxClip(), 1e-12);
            assertEquals(1, high.recRounds());
            assertEquals(80, high.maxit());
            assertTrue(high.atofTaper());
            assertTrue(high.safeKfError());
            assertTrue(high.barFilterB3t());
            assertTrue(high.reattachAfterFit());
            assertTrue(high.atofTimeHasStartSub());
            assertEquals(1.3, high.tWinOverride(), 1e-12);
            assertEquals(2.4, high.irlsPullCut(), 1e-12);
            assertEquals(4, high.minCleanHits());
            assertEquals(6, high.minCleanHitsNoWedge());
            assertEquals(2.5, high.maxRmsPull(), 1e-12);

            // AUTO builds the high-rate configuration; the low-rate one is picked per run by the occupancy
            assertEquals(1.5, GFitEngineAdapter.config(true, GFitConfig.Regime.AUTO).errScale(), 1e-12);

            GFitConfig low = GFitEngineAdapter.config(true, GFitConfig.Regime.LOW);
            assertEquals(2.0, low.errScale(), 1e-12);
            assertEquals(2.0, low.dboxClip(), 1e-12);
            assertEquals(2, low.recRounds());
            assertEquals(0.0, low.irlsPullCut(), 0);
            assertFalse(low.reattachAfterFit());
            assertEquals(0, low.minCleanHits());
            assertEquals(0.0, low.maxRmsPull(), 0);

            assertFalse(GFitEngineAdapter.config(false, GFitConfig.Regime.HIGH).atofTimeHasStartSub());
        } finally {
            if (prev == null) System.clearProperty("alert.tier1"); else System.setProperty("alert.tier1", prev);
        }
    }

    @Test
    public void keyOffGivesStockFitConfig() {
        String prev = System.getProperty("alert.tier1");
        try {
            System.setProperty("alert.tier1", "false");
            GFitConfig py = GFitConfig.stockDefault();
            for (GFitConfig c : new GFitConfig[] {
                    GFitEngineAdapter.config(true, GFitConfig.Regime.HIGH),
                    GFitEngineAdapter.config(true, GFitConfig.Regime.AUTO)}) {
                assertEquals(py.errScale(), c.errScale(), 0);
                assertEquals(py.dboxClip(), c.dboxClip(), 0);
                assertEquals(py.recRounds(), c.recRounds());
                assertEquals(py.maxit(), c.maxit());
                assertFalse(c.atofTaper());
                assertFalse(c.safeKfError());
                assertFalse(c.barFilterB3t());
                assertFalse(c.barVetoC4());
                assertFalse(c.reattachAfterFit());
                assertFalse(c.atofTimeHasStartSub());
                assertEquals(0.0, c.irlsPullCut(), 0);
                assertEquals(0, c.minCleanHits());
                assertEquals(0.0, c.maxRmsPull(), 0);
            }
        } finally {
            if (prev == null) System.clearProperty("alert.tier1"); else System.setProperty("alert.tier1", prev);
        }
    }

    /** the columns Row writes are exactly those of the bank definition (AHDC::gtrack in etc/bankdefs/hipo4/alert.json). */
    @Test
    public void bankColumnsMatchRow() {
        DataEvent event = emptyEvent();
        DataBank b = event.createBank("AHDC::gtrack", 2);
        GFitResult r = new GFitResult(10);
        new Stub().fit(stubTrack(1), null, true, null, r);
        GFitEngineAdapter.Row.of(5, r, 64, 2, new int[] {3, 1, 4}, new double[] {-1.05, 0.0}).write(b, 0);
        r.status = 1;
        GFitEngineAdapter.Row.of(6, r, 0, 0, new int[] {-1, -1, -1}, new double[2]).write(b, 1);
        String[] names = {"trackid", "status", "flags", "x", "y", "z", "px", "py", "pz", "d0", "phi0", "p", "z0", "theta", "cost",
            "n_hits", "n_added", "n_iter", "n_min", "atof_sector", "atof_layer", "atof_component"};
        for (String n : names) assertTrue(n, b.getDescriptor().hasEntry(n));
        for (String n : GFitEngineAdapter.Row.COV) assertTrue(n, b.getDescriptor().hasEntry(n));
        assertFalse(b.getDescriptor().hasEntry("p_dedx"));
        assertFalse(b.getDescriptor().hasEntry("sig_p_dedx"));
        assertEquals(5, b.getInt("trackid", 0));
        assertEquals(0, b.getByte("status", 0));
        assertEquals(64, b.getShort("flags", 0));
        assertEquals(250.0f, b.getFloat("p", 0), 1e-3);
        assertEquals(0.04f, b.getFloat("c00", 0), 1e-9);
        assertEquals(2, b.getShort("n_added", 0));
        assertEquals(4, b.getByte("atof_component", 0));
        assertEquals(1, b.getByte("status", 1));
        assertTrue(Float.isNaN(b.getFloat("p", 1)));
        assertEquals(-1, b.getByte("atof_sector", 1));
    }

    @Test
    public void b3tBarFilterAndKfErrorSafe() {
        GFitEvent ev = new GFitEvent();
        ev.startTime = 50.0;
        ev.atofTimeHasStartSub = true;
        // 5 bar rows: r0 sec 2 dt=1.0 (kept), r1 sec 2 dt=2.5 (<3ns crosstalk dropped), r2 sec 2 dt=4.5 (>=3ns kept),
        // r3 sec 4 z=210 (out of |z|<=199.85 dropped), r4 sec 5 energy=0 (dropped)
        ev.isBar = new boolean[] {true, true, true, true, true};
        ev.sector = new int[] {2, 2, 2, 4, 5};
        ev.layer = new int[] {0, 1, 2, 0, 0};
        ev.comp = new int[] {10, 10, 10, 10, 10};
        ev.ax = new double[5]; ev.ay = new double[5];
        ev.az = new double[] {10.0, 12.0, 14.0, 210.0, 10.0};
        ev.tBank = new double[] {1.0, 2.5, 4.5, 2.0, 2.0};
        ev.tFinal = ev.tBank;
        ev.aEnergy = new double[] {2.5, 2.0, 2.0, 2.0, 0.0};
        boolean[] keep = AtofTerm.filterBarCandidates(ev, GFitConfig.highRateDefault());
        assertArrayEquals(new boolean[] {true, false, true, false, false}, keep);
        assertEquals(5, ev.nAtof()); // candidate-only: never mutates ev.nAtof()

        double ref0 = HitRecovery.kfErrorSafe(0.0, 0.0);
        assertEquals(ref0, HitRecovery.kfErrorSafe(-25.0, -37.81), 1e-12);
        assertTrue(Double.isFinite(HitRecovery.kfErrorSafe(-5.0, Double.NaN)));
    }

    @Test
    public void neighbourBarCrosstalkVeto() {
        GFitEvent ev = new GFitEvent();
        ev.startTime = 50.0;
        ev.atofTimeHasStartSub = true;
        // Neighbor bars mod 60: r0 bi=59 (sec 14, layer 3) dt=1.0, r1 bi=0 (sec 0, layer 0) dt=1.8 -> r1 vetoed
        ev.isBar = new boolean[] {true, true, true, true};
        ev.sector = new int[] {14, 0, 1, 2};
        ev.layer = new int[] {3, 0, 0, 0}; // bi = 59, 0, 4, 8 (59 and 0 are adjacent mod 60; 4 and 8 are isolated)
        ev.comp = new int[] {10, 10, 10, 10};
        ev.ax = new double[4]; ev.ay = new double[4];
        ev.az = new double[] {10.0, 10.0, 10.0, 10.0};
        ev.tBank = new double[] {1.0, 1.8, 3.0, 1.0};
        ev.tFinal = ev.tBank;
        ev.aEnergy = new double[] {2.0, 2.0, 2.0, 2.0};
        assertArrayEquals(new boolean[] {true, false, true, true}, AtofTerm.filterBarCandidates(ev, GFitConfig.highRateDefault()));
        assertArrayEquals(new boolean[] {true, true, true, true},
            AtofTerm.filterBarCandidates(ev, GFitConfig.highRateDefault().withBarVetoC4(false)));
    }

    @Test
    public void irlsPruningAndQualitySummaryNonDestructive() {
        int[] hg = {0, 1, 2, 3, 4, 5};
        double[] hm = {1.0, 1.0, 1.0, 1.0, 1.0, 3.0};
        double[] hsig = {0.4, 0.4, 0.4, 0.4, 0.4, 0.4};
        double[] hh = {2.0, 2.0, 2.0, 2.0, 2.0, 2.0};
        int[] hism = new int[6], hcls = {0, 1, 2, 3, 4, 5}, hrow = {0, 1, 2, 3, 4, 5};
        GFitTrack trk = new GFitTrack(1, hg, hm, hsig, hh, hism, hcls, hrow, 0.1, 0.3, 1.4, 0.0);
        GFitResult res = new GFitResult(10);
        res.status = 0; res.nh = 6;
        for (int i = 0; i < 6; i++) {
            res.hitKind[i] = 0; res.hitRow[i] = i;
            res.hitD[i] = 1.0; // row 5 residual = 2.0 mm -> pull = 5.0 > 2.4
        }
        GFitConfig hr = GFitConfig.highRateDefault();
        GFitTrack pruned = GlobalTrackFitter.pruneOutliers(trk, res, hr);
        assertEquals(5, pruned.nHits());
        assertArrayEquals(new int[] {0, 1, 2, 3, 4}, pruned.hrow);

        // Quality summary on failed RMS / low clean hits sets FLAG_QUALITY_FAIL (1024) without altering status
        double[] beam = {-1.05, 0.0};
        GlobalTrackFitter fitter = new GlobalTrackFitter(new TrackCost(propagator(beam), geometry(), hr), propagator(beam), geometry(), hr);
        GFitWorkspace ws = new GFitWorkspace(16);
        ws.atof.ncand = 0;
        fitter.evaluateWireQuality(trk, new GFitEvent(), true, ws, res);
        assertEquals(0, res.status);
        assertEquals(5, res.nCleanHits);
        assertTrue((res.flags & GFitResult.FLAG_QUALITY_FAIL) != 0); // < 6 clean hits with no wedge match
    }
}
