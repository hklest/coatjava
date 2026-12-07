package org.jlab.rec.ahdc.Hit;

import static org.junit.Assert.*;

import java.lang.reflect.Proxy;
import org.jlab.detector.base.AlertTier1;
import org.jlab.io.base.DataEvent;
import org.junit.AfterClass;
import org.junit.BeforeClass;
import org.junit.Test;

public class HitReaderStageATest {

    private static String previousTier1;

    // Tier-1 behaviour under test; set before the classes under test load.
    @BeforeClass
    public static void tier1On() {
        previousTier1 = System.getProperty(AlertTier1.PROPERTY);
        System.setProperty(AlertTier1.PROPERTY, "true");
    }

    @AfterClass
    public static void restoreTier1() {
        if (previousTier1 == null) System.clearProperty(AlertTier1.PROPERTY);
        else System.setProperty(AlertTier1.PROPERTY, previousTier1);
    }

    private static DataEvent emptyEventStub() {
        return (DataEvent) Proxy.newProxyInstance(
                DataEvent.class.getClassLoader(),
                new Class<?>[] { DataEvent.class },
                (proxy, method, args) -> {
                    if ("hasBank".equals(method.getName())) return false;
                    throw new UnsupportedOperationException(method.getName());
                });
    }

    @Test
    public void testHitReaderHandlesMissingAdcBankWithoutCcdb() {
        HitReader reader = new HitReader(emptyEventStub(), null, false, null, null, null, null, null);
        assertNotNull(reader.get_AHDCHits());
        assertTrue(reader.get_AHDCHits().isEmpty());
        assertNull(reader.get_TrueAHDCHits());
    }
}
