package org.jlab.service.alert;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.Map;
import java.util.Set;
import org.apache.commons.math3.linear.MatrixUtils;
import org.jlab.io.base.DataEvent;
import org.jlab.rec.ahdc.GlobalFit.GFitConfig;
import org.jlab.rec.ahdc.GlobalFit.GFitConstants;
import org.jlab.rec.ahdc.Hit.Hit;
import org.jlab.rec.ahdc.KalmanFilter.Stepper;
import org.jlab.rec.alert.AlertTier1;
import org.jlab.rec.alert.Track.Track;
import org.jlab.rec.alert.Track.TrackCandidate;
import org.junit.Test;

/** YAML keys of the ALERT global track fit. */
public class ALERTEngineConfigTest {

    private static ALERTEngine configured(Map<String, String> config, boolean[] ok) {
        ALERTEngine engine = new ALERTEngine();
        ok[0] = engine.readGfitConfig(config::get);
        return engine;
    }

    @Test
    public void gfitOffByDefault() {
        boolean[] ok = new boolean[1];
        ALERTEngine engine = configured(new HashMap<>(), ok);
        assertTrue(ok[0]);
        assertFalse(engine.isGfitOn());
        assertTrue(engine.isGfitRecovery());
        assertEquals(0, engine.getGfitMinHits());
        assertTrue(Double.isNaN(engine.getGfitWallUm()));
    }

    @Test
    public void gfitSwitchesParsed() {
        Map<String, String> config = new HashMap<>();
        config.put("gfit", "true");
        config.put("gfitRecovery", "false");
        boolean[] ok = new boolean[1];
        ALERTEngine engine = configured(config, ok);
        assertTrue(ok[0]);
        assertTrue(engine.isGfitOn());
        assertFalse(engine.isGfitRecovery());
    }

    @Test
    public void gfitBadValue() {
        for (String key : new String[] {"gfit", "gfitRecovery", "useBeamOffsetTable"}) {
            Map<String, String> config = new HashMap<>();
            config.put(key, "maybe");
            boolean[] ok = new boolean[1];
            configured(config, ok);
            assertFalse(key, ok[0]);
        }
    }

    @Test
    public void beamOffsetIsOptIn() {
        boolean[] ok = new boolean[1];
        assertFalse(configured(new HashMap<>(), ok).isBeamOffsetOn());
        assertTrue(ok[0]);
        assertFalse(configured(Map.of("useBeamOffsetTable", "false"), ok).isBeamOffsetOn());
        assertTrue(configured(Map.of("useBeamOffsetTable", "true"), ok).isBeamOffsetOn());
        assertTrue(ok[0]);
    }

    @Test
    public void gfitMinHitsValues() {
        boolean[] ok = new boolean[1];
        Map<String, String> config = new HashMap<>();
        config.put("gfitMinHits", " 5 ");
        ALERTEngine engine = configured(config, ok);
        assertTrue(ok[0]);
        assertEquals(5, engine.getGfitMinHits());
        for (String b : new String[] {"-1", "1.5", "abc", ""}) {
            Map<String, String> bad = new HashMap<>();
            bad.put("gfitMinHits", b);
            configured(bad, ok);
            assertFalse(b, ok[0]);
        }
    }

    @Test
    public void gfitWallUmValues() {
        boolean[] ok = new boolean[1];
        ALERTEngine absent = configured(new HashMap<>(), ok);
        assertTrue(ok[0]);
        assertTrue(Double.isNaN(absent.getGfitWallUm()));
        Map<String, String> config = new HashMap<>();
        config.put("gfitWallUm", " 55 ");
        ALERTEngine engine = configured(config, ok);
        assertTrue(ok[0]);
        assertEquals(55.0, engine.getGfitWallUm(), 0.0);
        // no key leaves the wall of the configuration unchanged
        GFitEngineAdapter off = new GFitEngineAdapter(true, GFitConfig.Regime.HIGH, 0, Double.NaN);
        assertEquals(GFitConfig.stockDefault().wallUm(), off.fitConfig().wallUm(), 0.0);
        GFitEngineAdapter on = new GFitEngineAdapter(true, GFitConfig.Regime.HIGH, 0, 55.0);
        assertEquals(55.0, on.fitConfig().wallUm(), 0.0);
        for (String b : new String[] {"-1", "1000", "abc", "NaN", "off"}) {
            Map<String, String> bad = new HashMap<>();
            bad.put("gfitWallUm", b);
            configured(bad, ok);
            assertFalse(b, ok[0]);
        }
    }

    @Test
    public void kfOptionValues() {
        boolean[] ok = new boolean[1];
        ALERTEngine absent = configured(new HashMap<>(), ok);
        assertTrue(ok[0]);
        assertFalse(absent.isKfAtofChi2Gate());
        assertTrue(Double.isNaN(absent.getKfSeedPtMax()));
        assertTrue(Double.isNaN(absent.getKfWallUm()));
        assertTrue(Double.isNaN(absent.getKfSeedZSigma()));
        assertEquals(3.5, configured(Map.of("kfSeedZSigma", " 3.5 "), ok).getKfSeedZSigma(), 0.0);
        assertTrue(ok[0]);
        ALERTEngine engine = configured(Map.of("kfAtofChi2Gate", "true", "kfSeedPtMax", " 1500 ", "kfWallUm", "55"), ok);
        assertTrue(ok[0]);
        assertTrue(engine.isKfAtofChi2Gate());
        assertEquals(1500.0, engine.getKfSeedPtMax(), 0.0);
        assertEquals(55.0, engine.getKfWallUm(), 0.0);
        String[][] bad = {{"kfSeedZSigma", "0", "-1", "100", "NaN", "abc", ""},
            {"kfAtofChi2Gate", "yes", ""}, {"kfSeedPtMax", "80", "abc", "NaN", "Infinity", ""},
            {"kfWallUm", "0", "-1", "1000", "NaN", "abc"}};
        for (String[] key : bad) {
            for (int i = 1; i < key.length; i++) {
                configured(Map.of(key[0], key[i]), ok);
                assertFalse(key[0] + " " + key[i], ok[0]);
            }
        }
    }

    /** the gate drops a wedge far from the electron vertex, only when it is on and the vertex z has a finite error. */
    @Test
    public void atofChi2Gate() {
        Track track = new Track(new TrackCandidate(new ArrayList<Hit>()));
        track.setPositionAndMomentumVec(new double[] {0, 0, 10, 200, 0, 100});
        track.setErrorCovarianceMatrix(MatrixUtils.createRealDiagonalMatrix(new double[] {50, 50, 900, 100, 100, 100}));
        track.set_ATOF_S2_stepper(new Stepper(new double[] {90, 0, 55, 220, 0, 0}));
        // vertex at 10 mm, the track gains 45 mm in z up to the wedge
        double consistent = 55, sigma = Math.sqrt(27.7 * 27.7 / 12 + 64 + 90 * 90 * 100 * (0.0025 * 0.0025 + 0.005 * 0.005));
        boolean[] ok = new boolean[1];
        ALERTEngine off = configured(new HashMap<>(), ok);
        ALERTEngine on = configured(Map.of("kfAtofChi2Gate", "true"), ok);
        assertTrue(off.keepsWedge(track, consistent + 3.1 * sigma, true, 10, 64));
        assertTrue(on.keepsWedge(track, consistent + 2.9 * sigma, true, 10, 64));
        assertFalse(on.keepsWedge(track, consistent + 3.1 * sigma, true, 10, 64));
        assertFalse(on.keepsWedge(track, consistent - 3.1 * sigma, true, 10, 64));
        assertTrue("no vertex", on.keepsWedge(track, consistent + 3.1 * sigma, false, 10, 64));
        assertTrue("Forward Tagger electron", on.keepsWedge(track, consistent + 1000, true, 10, 1e10));
    }

    /** a wrong value stops the engine: the framework does not look at what init() returns. */
    @Test
    public void invalidValueStopsTheEngine() {
        ALERTEngine engine = new ALERTEngine() {
            @Override
            public String getEngineConfigString(String key) { return "gfit".equals(key) ? "yes" : null; }
        };
        try {
            assertFalse(engine.init());
            assertTrue(engine.getFatal());
            assertFalse(engine.processDataEventUser(allBanks()));
        } finally {
            AlertTier1.set(false);
        }
    }

    /** the master key picks the fit configuration: high-rate when on, the stock fit when off. */
    @Test
    public void fitConfigFollowsMasterKey() {
        try {
            AlertTier1.set(true);
            GFitConfig on = GFitEngineAdapter.config(GFitConfig.Regime.AUTO);
            assertEquals(GFitConfig.highRateDefault().errScale(), on.errScale(), 0.0);
            assertEquals(GFitConfig.lowRateDefault().errScale(), GFitEngineAdapter.config(GFitConfig.Regime.LOW).errScale(), 0.0);
            AlertTier1.set(false);
            GFitConfig off = GFitEngineAdapter.config(GFitConfig.Regime.AUTO);
            assertEquals(GFitConfig.stockDefault().errScale(), off.errScale(), 0.0);
        } finally {
            AlertTier1.set(false);
        }
    }

    /** the recovery adds the two AHDC time tables to the beam position and the two new ATOF tables of the fit. */
    @Test
    public void requiredTablesFollowRecovery() {
        GFitEngineAdapter withRecovery = new GFitEngineAdapter(true, GFitConfig.Regime.HIGH, 0, Double.NaN);
        GFitEngineAdapter noRecovery = new GFitEngineAdapter(false, GFitConfig.Regime.HIGH, 0, Double.NaN);
        Map<String, Integer> with = withRecovery.requiredTables();
        Map<String, Integer> without = noRecovery.requiredTables();
        assertEquals(3, with.size());
        assertEquals(1, without.size());
        assertTrue(with.containsKey("/calibration/alert/ahdc/time_offsets"));
        assertFalse(without.containsKey("/calibration/alert/ahdc/time_to_distance_wire"));
        assertTrue(without.containsKey("/geometry/beam/position"));
    }

    /**
     * the engine requires (requireConstants) only the tables of the official CCDB: the two new ATOF tables and the beam offset are not in it and are read
     * through the tolerant loader instead, so a CCDB without them cannot halt the engine.
     */
    @Test
    public void onlyOfficialTablesAreRequiredFromTheConstantsManager() {
        assertEquals(Set.of("/calibration/alert/atof/gfit_position", "/calibration/alert/atof/gfit_bar_z",
            "/geometry/alert/ahdc/beam_offset"), GFitEngineAdapter.NEW_TABLES);
        Map<String, Integer> with = new GFitEngineAdapter(true, GFitConfig.Regime.HIGH, 0, Double.NaN).officialTables();
        Map<String, Integer> without = new GFitEngineAdapter(false, GFitConfig.Regime.HIGH, 0, Double.NaN).officialTables();
        assertEquals(Set.of("/geometry/beam/position", "/calibration/alert/ahdc/time_offsets",
            "/calibration/alert/ahdc/time_to_distance_wire"), with.keySet());
        assertEquals(Set.of("/geometry/beam/position"), without.keySet());
        for (String name : GFitEngineAdapter.NEW_TABLES) assertFalse(name, with.containsKey(name));
        assertEquals(Integer.valueOf(GFitConstants.DEPTH), without.get("/geometry/beam/position"));
    }

    private static DataEvent allBanks() {
        if (System.getProperty("CLAS12DIR") == null) System.setProperty("CLAS12DIR", "../../");
        org.jlab.io.hipo.HipoDataEvent ev = org.jlab.analysis.physics.TestEvent.get(org.jlab.detector.base.DetectorType.ATOF);
        ev.removeBanks(ev.getBankList());
        ev.appendBank(ev.createBank("AHDC::gtrack", 1));
        return ev;
    }

    /** AHDC::gtrack is registered as an output bank only with gfit on: dropBanks removes exactly the registered ones. */
    @Test
    public void gtrackRegisteredOnlyWithGfit() {
        for (String gfit : new String[] {"false", "true"}) {
            Map<String, String> config = new HashMap<>();
            config.put("gfit", gfit);
            boolean[] ok = new boolean[1];
            ALERTEngine engine = configured(config, ok);
            assertTrue(gfit, ok[0]);
            DataEvent ev = allBanks();
            engine.dropBanks(ev);
            assertEquals(gfit, "false".equals(gfit), ev.hasBank("AHDC::gtrack"));
        }
    }
}
