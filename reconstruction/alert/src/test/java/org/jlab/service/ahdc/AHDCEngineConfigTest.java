package org.jlab.service.ahdc;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.util.Map;
import org.jlab.rec.ahdc.Hit.HitReader;
import org.jlab.rec.alert.AlertTier1;
import org.junit.Test;

/** YAML keys hitWalk and simHitCuts of the AHDC engine. */
public class AHDCEngineConfigTest {

    @Test
    public void offByDefault() {
        AHDCEngine engine = new AHDCEngine();
        assertTrue(engine.readHitConfig(Map.<String, String>of()::get));
        assertEquals(HitReader.Walk.OFF, engine.getHitWalk());
        assertFalse(engine.isSimHitCuts());
    }

    @Test
    public void valuesParsed() {
        AHDCEngine engine = new AHDCEngine();
        assertTrue(engine.readHitConfig(Map.of("hitWalk", "cubic", "simHitCuts", "true")::get));
        assertEquals(HitReader.Walk.CUBIC, engine.getHitWalk());
        assertTrue(engine.isSimHitCuts());
        assertTrue(engine.readHitConfig(Map.of("hitWalk", "cubic2", "simHitCuts", "false")::get));
        assertEquals(HitReader.Walk.CUBIC2, engine.getHitWalk());
        assertFalse(engine.isSimHitCuts());
        assertTrue(engine.readHitConfig(Map.of("hitWalk", "off")::get));
        assertEquals(HitReader.Walk.OFF, engine.getHitWalk());
    }

    @Test
    public void invalidValues() {
        for (Map<String, String> bad : java.util.List.of(Map.of("hitWalk", "on"), Map.of("hitWalk", ""), Map.of("simHitCuts", "yes"))) {
            assertFalse(bad.toString(), new AHDCEngine().readHitConfig(bad::get));
        }
    }

    /** a wrong value stops the engine: the framework does not look at what init() returns. */
    @Test
    public void invalidValueStopsTheEngine() {
        AHDCEngine engine = new AHDCEngine() {
            @Override
            public String getEngineConfigString(String key) { return "hitWalk".equals(key) ? "on" : null; }
        };
        try {
            assertFalse(engine.init());
            assertTrue(engine.getFatal());
        } finally {
            AlertTier1.set(false);
        }
    }
}
