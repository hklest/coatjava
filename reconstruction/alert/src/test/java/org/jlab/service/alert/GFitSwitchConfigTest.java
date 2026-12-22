package org.jlab.service.alert;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.logging.Handler;
import java.util.logging.Level;
import java.util.logging.LogRecord;

import org.jlab.rec.ahdc.GlobalFit.CcdbConstants;
import org.jlab.rec.ahdc.GlobalFit.GFitConfig;
import org.junit.Test;

/** The gfitTime and gfitDedx keys and their optional tables. */
public class GFitSwitchConfigTest {

    private static GFitEngineAdapter adapter(boolean time, boolean dedx) {
        return new GFitEngineAdapter(true, true, GFitConfig.Regime.HIGH, 0, Double.NaN, time, dedx);
    }

    @Test
    public void keys() {
        ALERTEngine e = new ALERTEngine();
        assertTrue(e.readGfitConfig(Map.of("gfit", "true")::get));
        assertFalse(e.isGfitTime());
        assertFalse(e.isGfitDedx());
        assertTrue(e.readGfitConfig(Map.of("gfit", "true", "gfitTime", "true", "gfitDedx", "true")::get));
        assertTrue(e.isGfitTime());
        assertTrue(e.isGfitDedx());
        assertFalse(new ALERTEngine().readGfitConfig(Map.of("gfitTime", "yes")::get));
        assertFalse(new ALERTEngine().readGfitConfig(Map.of("gfitDedx", "1")::get));
    }

    @Test
    public void tablesOnlyWithTheirKey() {
        GFitEngineAdapter off = adapter(false, false);
        assertFalse(off.fitConfig().timeOn() || off.fitConfig().dedxOn());
        assertFalse(off.requiredTables().containsKey(CcdbConstants.TIME_OFFSETS));
        assertEquals(Integer.valueOf(CcdbConstants.TIME_OFFSETS_DEPTH), adapter(true, false).officialTables().get(CcdbConstants.TIME_OFFSETS));
        for (String t : CcdbConstants.switchTables(true, true)) assertFalse(t, adapter(true, true).requiredTables().containsKey(t));
        CcdbConstants unread = new CcdbConstants((run, name) -> {
            throw new AssertionError("read " + name);
        });
        assertNull(off.timeTerm(unread, 1, null));
        assertNull(off.dedxTerm(unread, 1));
    }

    @Test
    public void missingTableTurnsTheTermOff() {
        CcdbConstants none = new CcdbConstants((run, name) -> null);
        GFitEngineAdapter on = adapter(true, true);
        List<String> warnings = new ArrayList<>();
        Handler handler = new Handler() {
            @Override public void publish(LogRecord r) {
                if (r.getLevel() == Level.WARNING) warnings.add(r.getMessage());
            }
            @Override public void flush() {}
            @Override public void close() {}
        };
        GFitEngineAdapter.LOGGER.addHandler(handler);
        try {
            for (int i = 0; i < 2; i++) {
                assertNull(on.timeTerm(none, 1, none.atofPosition(1)));
                assertNull(on.dedxTerm(none, 1));
            }
        } finally {
            GFitEngineAdapter.LOGGER.removeHandler(handler);
        }
        assertEquals(2, warnings.size());
        assertTrue(warnings.get(0), warnings.get(0).contains("ATOF time") && warnings.get(0).contains(CcdbConstants.ATOF_POSITION));
        assertTrue(warnings.get(1), warnings.get(1).contains("dE/dx"));
    }
}
