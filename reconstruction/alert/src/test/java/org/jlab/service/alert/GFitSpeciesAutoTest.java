package org.jlab.service.alert;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertTrue;

import java.util.Map;

import org.jlab.io.base.DataBank;
import org.jlab.io.base.DataEvent;
import org.jlab.rec.ahdc.GlobalFit.CcdbConstants;
import org.jlab.rec.ahdc.GlobalFit.GFitConfig;
import org.jlab.rec.ahdc.GlobalFit.GFitEvent;
import org.jlab.rec.ahdc.GlobalFit.GFitResult;
import org.jlab.rec.ahdc.GlobalFit.GFitTrack;
import org.jlab.rec.ahdc.GlobalFit.GFitWorkspace;
import org.jlab.rec.ahdc.GlobalFit.MaterialStack;
import org.jlab.rec.ahdc.GlobalFit.Species;
import org.jlab.rec.ahdc.GlobalFit.SpeciesScores;
import org.junit.Test;

/** gfitSpecies auto: key, tables and the AHDC::gspecies and AHDC::gparticle rows. */
public class GFitSpeciesAutoTest {

    private static final String[] TABLES = {CcdbConstants.SPECIES_DEDX, CcdbConstants.SPECIES_FLOOR,
        CcdbConstants.SPECIES_RESPONSE, CcdbConstants.SPECIES_RULE};

    @Test
    public void keyAndTables() {
        for (String key : new String[] {"auto", " AUTO "}) {
            ALERTEngine e = new ALERTEngine();
            assertTrue(e.readGfitConfig(Map.of("gfitSpecies", key)::get));
            assertSame(Species.P, e.getGfitSpecies());
            assertTrue(e.isGfitSpeciesAuto());
        }
        ALERTEngine e = new ALERTEngine();
        assertTrue(e.readGfitConfig(Map.of("gfitSpecies", "p")::get));
        assertFalse(e.isGfitSpeciesAuto());

        GFitEngineAdapter auto = new GFitEngineAdapter(true, true, GFitConfig.Regime.HIGH, 0, Double.NaN, false, false, Species.P, true);
        GFitEngineAdapter p = new GFitEngineAdapter(true, true, GFitConfig.Regime.HIGH, 0, Double.NaN, false, false, Species.P);
        assertSame(Species.P, auto.fitConfig().species());
        assertEquals(MaterialStack.WALL_UM_SPECIES, auto.fitConfig().wallUm(), 0.0);
        assertTrue(auto.officialTables().containsKey(CcdbConstants.TIME_OFFSETS));
        assertFalse(p.officialTables().containsKey(CcdbConstants.TIME_OFFSETS));
        assertFalse(auto.requiredTables().containsKey(CcdbConstants.TIME_OFFSETS));
        for (String t : TABLES) {
            assertTrue(t, GFitEngineAdapter.NEW_TABLES.contains(t));
            assertFalse(t, auto.requiredTables().containsKey(t));
        }
    }

    private static DataEvent emptyEvent() {
        if (System.getProperty("CLAS12DIR") == null) System.setProperty("CLAS12DIR", "../../");
        org.jlab.io.hipo.HipoDataEvent ev = org.jlab.analysis.physics.TestEvent.get(org.jlab.detector.base.DetectorType.ATOF);
        ev.removeBanks(ev.getBankList());
        return ev;
    }

    private static GFitEngineAdapter.Row row() {
        GFitEngineAdapter.Row g = new GFitEngineAdapter.Row();
        g.trackid = 3;
        g.p = 300; g.px = 300; g.py = 0; g.pz = 0; g.x = 1; g.y = 2; g.z = 30; g.theta = Math.PI / 2; g.cost = 7; g.nHits = 8;
        return g;
    }

    /** He4 chosen and refitted, d pruned, t vetoed for the test, He3 failed. */
    private static SpeciesScores scores() {
        SpeciesScores sc = new SpeciesScores();
        sc.ok = true;
        int[] status = {SpeciesScores.FITTED, SpeciesScores.PRUNED, SpeciesScores.VETOED, SpeciesScores.FAILED, SpeciesScores.FITTED};
        System.arraycopy(status, 0, sc.status, 0, 5);
        for (int i = 0; i < 5; i++) {
            sc.pv[i] = 0.3 + 0.1 * i;
            sc.llDedx[i] = -i;
            sc.llTof[i] = 0.5;
            sc.nDedx[i] = 8;
        }
        sc.u[4][1] = Math.PI / 2; sc.u[4][2] = Math.log(0.7); sc.u[4][3] = 40; sc.u[4][4] = Math.PI / 2;
        sc.cost[0] = 7; sc.nHits[0] = 8;
        sc.cost[4] = 9; sc.nHits[4] = 7;
        sc.chosen = 4;
        sc.chi2pid = 2.5;
        sc.flags[4] = SpeciesScores.FLAG_CHOSEN;
        sc.pidStatus = SpeciesScores.PID_NO_TIME;
        return sc;
    }

    @Test
    public void speciesRows() {
        DataEvent event = emptyEvent();
        DataBank b = event.createBank("AHDC::gspecies", 10);
        double[] beam = {0.0, 0.0};
        GFitEngineAdapter.writeSpecies(b, 0, row(), scores(), beam);
        GFitEngineAdapter.writeSpecies(b, 1, row(), null, beam);
        for (Species h : Species.values()) assertEquals(h.pid, b.getInt("pid", h.ordinal()));
        assertEquals(3, b.getShort("trackid", 0));
        assertEquals(300f, b.getFloat("p", 0), 0f);
        assertEquals(7f, b.getFloat("cost", 0), 0f);
        assertEquals(400f, b.getFloat("py", 1) + b.getFloat("px", 1), 1e-3f);      // proton-fit direction
        assertTrue(Float.isNaN(b.getFloat("cost", 1)));
        assertEquals(8, b.getShort("n_hits", 1));
        assertEquals(SpeciesScores.VETOED, b.getByte("status", 2));
        assertTrue(Float.isNaN(b.getFloat("p", 3)));
        assertEquals(0f, b.getFloat("ll_tof", 3), 0f);
        assertEquals(0, b.getShort("n_dedx", 3));
        assertEquals(700f, b.getFloat("py", 4), 1e-3f);      // its own fit
        assertEquals(40f, b.getFloat("z", 4), 0f);
        assertEquals(7, b.getShort("n_hits", 4));
        assertEquals(SpeciesScores.FLAG_CHOSEN, b.getByte("flags", 4));
        for (int r = 5; r < 10; r++) {
            assertEquals(SpeciesScores.FAILED, b.getByte("status", r));
            assertTrue(Float.isNaN(b.getFloat("p", r)) && Float.isNaN(b.getFloat("ll_dedx", r)));
        }
    }

    @Test
    public void particleRows() {
        DataEvent event = emptyEvent();
        DataBank b = event.createBank("AHDC::gparticle", 4);
        double[] beam = {0.0, 0.0};
        GFitEngineAdapter.writeParticle(b, 0, row(), scores(), beam, 3.0);
        SpeciesScores none = scores();
        none.chosen = -1;
        none.pidStatus = SpeciesScores.PID_NO_LABEL;
        GFitEngineAdapter.writeParticle(b, 1, row(), none, beam, 0.0);
        GFitEngineAdapter.Row kf = row();
        kf.status = GFitEngineAdapter.STATUS_KF_ONLY;
        GFitEngineAdapter.writeParticle(b, 2, kf, null, beam, 0.0);
        GFitEngineAdapter.Row bad = row();
        bad.status = 1;
        GFitEngineAdapter.writeParticle(b, 3, bad, scores(), beam, 0.0);
        assertEquals(Species.HE4.pid, b.getInt("pid", 0));
        assertEquals(2, b.getByte("charge", 0));
        assertEquals(0.7f, b.getFloat("py", 0), 1e-6f);
        assertEquals(1.0f, b.getFloat("vz", 0), 1e-6f);
        assertEquals(2.5f, b.getFloat("chi2pid", 0), 0f);
        assertEquals(0, b.getInt("pid", 1));
        assertEquals(0.3f, b.getFloat("px", 1), 1e-6f);
        assertEquals(SpeciesScores.PID_NO_LABEL | GFitEngineAdapter.PID_KF_ONLY, b.getShort("status", 2));
        assertEquals(0.3f, b.getFloat("px", 2), 1e-6f);
        assertEquals(SpeciesScores.PID_NO_LABEL, b.getShort("status", 3));
        assertTrue(Float.isNaN(b.getFloat("px", 3)) && Float.isNaN(b.getFloat("vt", 3)));
    }

    /** scoring the tracks, also when it throws for one, leaves the fit rows as they are without it. */
    @Test
    public void scoringLeavesTheFitRows() throws IllegalAccessException {
        GFitEngineAdapter.TrackFit toy = new GFitEngineAdapter.TrackFit() {
            @Override
            public int fit(GFitTrack t, GFitEvent ev, boolean zPrior, GFitWorkspace ws, GFitResult out) {
                out.u[2] = Math.log(0.1 * t.trackid);
                out.u[4] = 1.0;
                out.cost = t.trackid;
                out.nh = t.nHits();
                return 0;
            }

            @Override
            public int[] atof(GFitResult r, GFitEvent ev, GFitEngineAdapter.Scratch s) { return new int[] {3, 1, 4}; }

            @Override
            public double[] beam() { return new double[2]; }

            @Override
            public boolean score(GFitTrack t, GFitEvent ev, GFitEngineAdapter.Scratch s, SpeciesScores out) {
                if (t.trackid == 2) throw new IllegalStateException("toy");
                out.ok = true;
                return true;
            }
        };
        GFitTrack[] t = new GFitTrack[3];
        for (int k = 0; k < 3; k++)
            t[k] = new GFitTrack(k + 1, new int[3], new double[3], new double[3], new double[3], new int[3], new int[3], new int[3], 0, 0.3, 1, 0);
        GFitEngineAdapter.Row[] plain = new GFitEngineAdapter.Row[3], scored = new GFitEngineAdapter.Row[3];
        SpeciesScores[] scores = new SpeciesScores[3];
        GFitEngineAdapter.fitTracks(toy, t, new int[3], new GFitEvent(), true, new GFitEngineAdapter.Scratch(), plain);
        GFitEngineAdapter.fitTracks(toy, t, new int[3], new GFitEvent(), true, new GFitEngineAdapter.Scratch(), scored, scores, null);
        assertTrue(scores[0].ok && scores[1] == null && scores[2].ok);
        for (int k = 0; k < 3; k++) {
            for (java.lang.reflect.Field f : GFitEngineAdapter.Row.class.getDeclaredFields()) {
                if (java.lang.reflect.Modifier.isStatic(f.getModifiers())) continue;
                Object a = f.get(plain[k]), b = f.get(scored[k]);
                if (a instanceof double[]) assertArrayEquals(f.getName(), (double[]) a, (double[]) b, 0.0);
                else assertEquals(f.getName(), a, b);
            }
        }
    }
}
