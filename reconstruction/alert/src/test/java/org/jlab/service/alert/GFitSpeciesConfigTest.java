package org.jlab.service.alert;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertTrue;

import java.util.Map;

import org.jlab.rec.ahdc.GlobalFit.CcdbConstants;
import org.jlab.rec.ahdc.GlobalFit.GFitConfig;
import org.jlab.rec.ahdc.GlobalFit.MaterialStack;
import org.jlab.rec.ahdc.GlobalFit.Species;
import org.junit.Test;

/** The gfitSpecies key. */
public class GFitSpeciesConfigTest {

    private static GFitEngineAdapter adapter(double wallUm, Species species) {
        return new GFitEngineAdapter(true, true, GFitConfig.Regime.HIGH, 0, wallUm, false, false, species);
    }

    @Test
    public void values() {
        ALERTEngine e = new ALERTEngine();
        assertTrue(e.readGfitConfig(Map.of("gfit", "true")::get));
        assertNull(e.getGfitSpecies());
        String[] keys = {"p", "d", "t", "he3", "He4"};
        for (int i = 0; i < keys.length; i++) {
            assertTrue(e.readGfitConfig(Map.of("gfitSpecies", keys[i])::get));
            assertSame(Species.values()[i], e.getGfitSpecies());
        }
        assertTrue(e.readGfitConfig(Map.of("gfitSpecies", "off")::get));
        assertNull(e.getGfitSpecies());
        for (String bad : new String[] {"automatic", "alpha", "", "true"})
            assertFalse(bad, new ALERTEngine().readGfitConfig(Map.of("gfitSpecies", bad)::get));
    }

    @Test
    public void adapterConfiguration() {
        GFitConfig off = adapter(Double.NaN, null).fitConfig();
        assertFalse(off.speciesOn());
        assertEquals(MaterialStack.WALL_UM, off.wallUm(), 0.0);
        GFitConfig he = adapter(Double.NaN, Species.HE4).fitConfig();
        assertSame(Species.HE4, he.species());
        assertEquals(MaterialStack.WALL_UM_SPECIES, he.wallUm(), 0.0);
        assertEquals(58.0, adapter(58.0, Species.HE4).fitConfig().wallUm(), 0.0);
        assertTrue(GFitEngineAdapter.NEW_TABLES.contains(CcdbConstants.VERTEX_PRIOR));
        assertFalse(adapter(Double.NaN, Species.HE4).requiredTables().containsKey(CcdbConstants.VERTEX_PRIOR));
    }
}
