package org.jlab.service.alert;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;

import org.jlab.utils.groups.IndexedTable;
import org.junit.Test;

/** Tests for the optional CCDB /geometry/alert/alignment deltaZ handling in ALERTEngine. */
public class AlertAlignmentOffsetTest {

    private static final String COLUMNS = "deltaX/D:deltaY/D:deltaZ/D";

    @Test
    public void absentEntryFallsBackToTorusDefaults() {
        assertNull(ALERTEngine.alignmentDeltaZFromTable(null));
        assertNull(ALERTEngine.alignmentDeltaZFromTable(new IndexedTable(3, COLUMNS)));
        IndexedTable noDeltaZ = new IndexedTable(3, "deltaX/D:deltaY/D:dw/D");
        noDeltaZ.addEntry(0, 0, 0);
        assertNull(ALERTEngine.alignmentDeltaZFromTable(noDeltaZ));
        IndexedTable nan = new IndexedTable(3, COLUMNS);
        nan.addEntry(0, 0, 0);
        nan.setDoubleValue(Double.NaN, "deltaZ", 0, 0, 0);
        assertNull(ALERTEngine.alignmentDeltaZFromTable(nan));
        assertEquals(-67.0, ALERTEngine.resolveVzShiftMm(1.0, null), 0.0);
        assertEquals(-36.0, ALERTEngine.resolveVzShiftMm(-1.0, null), 0.0);
    }

    @Test
    public void deltaZOverridesTorusDefaults() {
        IndexedTable table = new IndexedTable(3, COLUMNS);
        table.addEntry(0, 0, 0);
        table.setDoubleValue(-50.0, "deltaZ", 0, 0, 0);
        Double deltaZ = ALERTEngine.alignmentDeltaZFromTable(table);
        assertEquals(-50.0, deltaZ, 0.0);
        assertEquals(-50.0, ALERTEngine.resolveVzShiftMm(1.0, deltaZ), 0.0);
        assertEquals(-50.0, ALERTEngine.resolveVzShiftMm(-1.0, deltaZ), 0.0);
    }
}
