package org.jlab.rec.ahdc.GlobalFit;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;
import static org.junit.Assert.fail;

import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.jlab.detector.base.AlertTier1;
import org.jlab.utils.groups.IndexedTable;
import org.junit.Test;

/** CcdbConstants on in-memory tables with made-up values. */
public class GFitCcdbConstantsTest {

	private static final String[] SPATIAL = {"wz_len", "wz_sig", "wz_off", "row_w", "wphi_sig", "wphi_off", "bz_off", "bz_sig1",
		"bz_sig2", "bz_f2", "bphi_sig", "bphi_off", "eta_w", "eta_b", "rho_w", "rho_b"};
	private static final String[] TIME = {"off", "s1", "s2", "f2", "mlate", "slate", "flate", "fbg"};

	/** beam (0.05, -0.02) cm plus offset (-0.15, 0.03) cm; spatial column i has the value 1 + i, time column j the value 100 + j. */
	private static Map<String, IndexedTable> tables() {
		Map<String, IndexedTable> m = new HashMap<>();
		IndexedTable beam = new IndexedTable(3, "x_offset:y_offset");
		beam.addEntry(0, 0, 0);
		beam.setDoubleValue(0.05, "x_offset", 0, 0, 0);
		beam.setDoubleValue(-0.02, "y_offset", 0, 0, 0);
		m.put(CcdbConstants.BEAM, beam);
		IndexedTable off = new IndexedTable(3, "x_offset:y_offset");
		off.addEntry(0, 0, 0);
		off.setDoubleValue(-0.15, "x_offset", 0, 0, 0);
		off.setDoubleValue(0.03, "y_offset", 0, 0, 0);
		m.put(CcdbConstants.BEAM_OFFSET, off);

		String[] names = new String[SPATIAL.length + 1 + TIME.length];
		for (int i = 0; i < SPATIAL.length; i++) names[i] = SPATIAL[i];
		names[SPATIAL.length] = "t_win";
		for (int i = 0; i < TIME.length; i++) names[SPATIAL.length + 1 + i] = "t_" + TIME[i];
		IndexedTable pos = new IndexedTable(3, String.join(":", names));
		pos.addEntry(0, 0, 0);
		for (int i = 0; i < SPATIAL.length; i++) pos.setDoubleValue(1.0 + i, SPATIAL[i], 0, 0, 0);
		pos.setDoubleValue(1.25, "t_win", 0, 0, 0);
		for (int j = 0; j < TIME.length; j++) pos.setDoubleValue(100.0 + j, "t_" + TIME[j], 0, 0, 0);
		m.put(CcdbConstants.ATOF_POSITION, pos);

		IndexedTable bar = new IndexedTable(3, "offset:scale");
		for (int b = 0; b < 60; b++) {
			bar.addEntry(b / 4, b % 4, 10);
			bar.setDoubleValue(0.1 * b, "offset", b / 4, b % 4, 10);
			bar.setDoubleValue(1.0 + 0.001 * b, "scale", b / 4, b % 4, 10);
		}
		m.put(CcdbConstants.ATOF_BAR_Z, bar);
		return m;
	}

	@Test
	public void beamPositionInMillimetres() {
		Map<String, IndexedTable> m = tables();
		CcdbConstants c = new CcdbConstants((run, name) -> m.get(name));
		assertTrue(c.missing(1).isEmpty());
		assertArrayEquals(new double[] {-1.0, 0.1}, c.beamXY(1), 1e-12);
	}

	@Test
	public void atofPositionParsing() {
		Map<String, IndexedTable> m = tables();
		CcdbConstants c = new CcdbConstants((run, name) -> m.get(name));
		for (int h = 0; h < 2; h++) {
			AtofPositionTable t = c.atofPosition(1, h);
			double[] p = t.par();
			assertEquals(AtofPositionTable.NP, p.length);
			for (int i = 0; i < SPATIAL.length; i++) assertEquals(SPATIAL[i], 1.0 + i, p[i], 0.0);
			assertEquals(1.25, p[AtofTerm.P_TWIN], 0.0);
			for (int j = 0; j < TIME.length; j++) assertEquals(TIME[j], 100.0 + j, p[AtofTerm.P_TOFF + j], 0.0);
			assertEquals(1.0, p[AtofTerm.P_BARON], 0.0);
			assertEquals(AlertTier1.on() ? 1.0 : 0.0, p[AtofTerm.P_FORCEW], 0.0);
			for (int b = 0; b < 60; b++) {
				assertEquals(0.1 * b, t.recalOffset()[b], 1e-12);
				assertEquals(1.0 + 0.001 * b, t.recalScale()[b], 1e-12);
			}
		}
	}

	@Test
	public void missingTableIsReported() {
		for (String gone : new String[] {CcdbConstants.BEAM, CcdbConstants.BEAM_OFFSET, CcdbConstants.ATOF_POSITION, CcdbConstants.ATOF_BAR_Z}) {
			Map<String, IndexedTable> m = tables();
			m.remove(gone);
			CcdbConstants c = new CcdbConstants((run, name) -> m.get(name));
			assertEquals(Arrays.asList(gone), c.missing(1));
			try {
				if (gone.startsWith("/geometry")) c.beamXY(1); else c.atofPosition(1, 0);
				fail("no exception for missing " + gone);
			} catch (CcdbConstants.MissingTableException e) {
				assertEquals(List.of(gone), e.tables());
				assertTrue(e.getMessage().contains(gone));
			}
		}
	}

	@Test
	public void allTablesMissing() {
		CcdbConstants c = new CcdbConstants((run, name) -> null);
		assertEquals(4, c.missing(1).size());
	}
}
