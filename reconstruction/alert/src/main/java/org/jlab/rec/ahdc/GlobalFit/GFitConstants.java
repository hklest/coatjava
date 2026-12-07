package org.jlab.rec.ahdc.GlobalFit;

import java.util.LinkedHashMap;
import java.util.Map;

/**
 * Per-run constants of the global track fit: the beam position and the ATOF position table (the position parameters and the
 * bar recalibration). The engine implementation reads CCDB
 * ({@code CcdbConstants}); a test implementation can serve fixed tables.
 */
public interface GFitConstants {

	/** CCDB index depth of every table of the fit (as AHDCEngine and ATOFEngine request their tables). */
	int DEPTH = 3;

	/** beam position (x, y) in mm, AHDC frame. */
	double[] beamXY(int run);

	/** ATOF position parameters and bar recalibration for tracks of {@code half} (0 or 1) of run {@code run}. */
	AtofPositionTable atofPosition(int run, int half);

	/**
	 * tables of the fit, name to index depth, as ReconstructionEngine.requireConstants takes them; {@code recovery} adds the two
	 * AHDC time tables of the hit recovery.
	 */
	static Map<String, Integer> requiredTables(boolean recovery) {
		Map<String, Integer> m = new LinkedHashMap<>();
		m.put("/geometry/beam/position", DEPTH);
		m.put("/geometry/alert/ahdc/beam_offset", DEPTH);
		m.put("/calibration/alert/atof/gfit_position", DEPTH);
		m.put("/calibration/alert/atof/gfit_bar_z", DEPTH);
		if (recovery) {
			m.put("/calibration/alert/ahdc/time_offsets", DEPTH);
			m.put("/calibration/alert/ahdc/time_to_distance_wire", DEPTH);
		}
		return m;
	}
}
