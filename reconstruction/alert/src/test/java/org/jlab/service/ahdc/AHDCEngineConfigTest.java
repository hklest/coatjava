package org.jlab.service.ahdc;

import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;
import org.junit.Test;

/** Configuration keys of {@link AHDCEngine}. */
public class AHDCEngineConfigTest {

    @Test
    public void pulseKeepBothPeaks() {
        AHDCEngine e = new AHDCEngine();
        assertTrue(e.readPulseConfig(null));
        assertFalse("off by default", e.isKeepBothPeaks());
        assertTrue(e.readPulseConfig("true"));
        assertTrue(e.isKeepBothPeaks());
        assertTrue(e.readPulseConfig("false"));
        assertFalse(e.isKeepBothPeaks());
        assertFalse("invalid value", e.readPulseConfig("yes"));
    }
}
