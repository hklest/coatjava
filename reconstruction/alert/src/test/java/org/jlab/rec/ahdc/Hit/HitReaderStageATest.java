package org.jlab.rec.ahdc.Hit;

import static org.junit.Assert.*;

import java.lang.reflect.Proxy;
import org.jlab.detector.base.AlertTier1;
import org.jlab.io.base.DataBank;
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

    private static DataBank wfBankStub(final int cols, final short[][] rows) {
        return (DataBank) Proxy.newProxyInstance(
                DataBank.class.getClassLoader(),
                new Class<?>[] { DataBank.class },
                (proxy, method, args) -> {
                    switch (method.getName()) {
                        case "rows":
                            return rows.length;
                        case "columns":
                            return cols;
                        case "getShort":
                            int col = (Integer) args[0];
                            int row = (Integer) args[1];
                            return rows[row][col];
                        default:
                            throw new UnsupportedOperationException(method.getName());
                    }
                });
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
    public void testEffectivePedMaxDefaultIsExactPedMax() {
        DataBank wf = wfBankStub(10, new short[][] { { 0, 0, 0, 0, 0, 500, 0, 0, 300, 0 } });
        assertEquals(375.0, HitReader.effectivePedMax(375.0, Double.NaN, 3, wf, 0), 1e-9);
        assertEquals(375.0, HitReader.effectivePedMax(375.0, Double.NaN, 0, wf, 0), 1e-9);
    }

    @Test
    public void testTailRecoveredHitDetectionAndPedMaxRelaxation() {
        // row 0: decaying pre-pulse (s1=450 > s4=410 + 10)
        // row 1: flat high noise (s1=450, s4=445 -> diff 5 <= 10)
        DataBank wf = wfBankStub(10, new short[][] {
            { 0, 0, 0, 0, 0, 450, 430, 420, 410, 0 },
            { 0, 0, 0, 0, 0, 450, 448, 446, 445, 0 }
        });

        assertTrue(HitReader.isTailRecoveredHit(3, null, -1));
        assertTrue(HitReader.isTailRecoveredHit(0, wf, 0));
        assertFalse(HitReader.isTailRecoveredHit(0, wf, 1));
        assertFalse(HitReader.isTailRecoveredHit(0, wf, -1));
        assertFalse(HitReader.isTailRecoveredHit(0, wf, 2));
        assertFalse(HitReader.isTailRecoveredHit(0, wfBankStub(8, new short[1][8]), 0));

        assertEquals(420.0, HitReader.effectivePedMax(375.0, 420.0, 3, null, -1), 1e-9);
        assertEquals(420.0, HitReader.effectivePedMax(375.0, 420.0, 0, wf, 0), 1e-9);
        assertEquals(375.0, HitReader.effectivePedMax(375.0, 420.0, 0, wf, 1), 1e-9);
        assertEquals(375.0, HitReader.effectivePedMax(375.0, 420.0, 0, null, -1), 1e-9);
        assertEquals(375.0, HitReader.effectivePedMax(375.0, 350.0, 3, wf, 0), 1e-9);
    }

    @Test
    public void testHitReaderHandlesMissingAdcBankWithoutCcdb() {
        HitReader reader = new HitReader(emptyEventStub(), null, false, null, null, null, null, null);
        assertNotNull(reader.get_AHDCHits());
        assertTrue(reader.get_AHDCHits().isEmpty());
        assertNull(reader.get_TrueAHDCHits());
    }
}
