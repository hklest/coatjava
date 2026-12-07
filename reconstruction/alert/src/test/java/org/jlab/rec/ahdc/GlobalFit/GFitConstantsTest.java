package org.jlab.rec.ahdc.GlobalFit;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.util.Map;
import org.junit.Test;

public class GFitConstantsTest {

	private static final String[] FOUR = {"/geometry/beam/position", "/geometry/alert/ahdc/beam_offset",
		"/calibration/alert/atof/gfit_position", "/calibration/alert/atof/gfit_bar_z"};
	private static final String[] TIME = {"/calibration/alert/ahdc/time_offsets", "/calibration/alert/ahdc/time_to_distance_wire"};

	@Test
	public void requiredTables() {
		Map<String, Integer> off = GFitConstants.requiredTables(false);
		assertEquals(4, off.size());
		for (String t : FOUR) assertEquals(Integer.valueOf(GFitConstants.DEPTH), off.get(t));
		for (String t : TIME) assertFalse(off.containsKey(t));
		Map<String, Integer> on = GFitConstants.requiredTables(true);
		assertEquals(6, on.size());
		for (String t : FOUR) assertTrue(on.containsKey(t));
		for (String t : TIME) assertEquals(Integer.valueOf(GFitConstants.DEPTH), on.get(t));
	}

	@Test
	public void tableNamesMatchCcdbConstants() {
		Map<String, Integer> m = GFitConstants.requiredTables(false);
		assertTrue(m.containsKey(CcdbConstants.BEAM));
		assertTrue(m.containsKey(CcdbConstants.BEAM_OFFSET));
		assertTrue(m.containsKey(CcdbConstants.ATOF_POSITION));
		assertTrue(m.containsKey(CcdbConstants.ATOF_BAR_Z));
	}
}
