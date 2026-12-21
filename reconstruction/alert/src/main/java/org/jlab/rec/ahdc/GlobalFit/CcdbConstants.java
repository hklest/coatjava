package org.jlab.rec.ahdc.GlobalFit;

import java.util.ArrayList;
import java.util.List;
import org.jlab.rec.alert.AlertTier1;
import org.jlab.utils.groups.IndexedTable;

/**
 * {@link GFitConstants} read from CCDB tables. The tables come through a {@link TableSource} that the caller provides
 * (the ALERT engine passes its constants lookup); this class is the only one of the package that knows
 * {@link IndexedTable}. The beam position is 10 x /geometry/beam/position, cm to mm,
 * index (0, 0, 0). The ATOF table comes from /calibration/alert/atof/gfit_position and gfit_bar_z; its time columns
 * {@code t_off ... t_fbg} are the bank-time entries of the position table.
 * <p>
 * A value asked for from a table the source does not have (null) throws {@link MissingTableException} naming the tables;
 * the engine adapter checks its required tables once per run and skips the fit for a run that lacks one.
 */
public final class CcdbConstants implements GFitConstants {

	public static final String BEAM = "/geometry/beam/position",
		ATOF_POSITION = "/calibration/alert/atof/gfit_position", ATOF_BAR_Z = "/calibration/alert/atof/gfit_bar_z";

	private static final String[] BEAM_TABLES = {BEAM}, ATOF_TABLES = {ATOF_POSITION, ATOF_BAR_Z};

	/** run and table name to the table of that run, null when CCDB has none. */
	@FunctionalInterface
	public interface TableSource {
		IndexedTable table(int run, String name);
	}

	/** a table of the fit is not in CCDB for the run; {@link #tables()} names them. */
	public static final class MissingTableException extends RuntimeException {
		private static final long serialVersionUID = 1L;
		private final transient List<String> tables;

		MissingTableException(int run, List<String> tables) {
			super("CCDB table(s) missing for run " + run + ": " + String.join(", ", tables));
			this.tables = tables;
		}

		public List<String> tables() { return tables; }
	}

	private final TableSource source;

	/** constants read through {@code source}. */
	public CcdbConstants(TableSource source) {
		this.source = source;
	}

	private IndexedTable[] tables(int run, String[] names) {
		IndexedTable[] t = new IndexedTable[names.length];
		List<String> m = new ArrayList<>();
		for (int i = 0; i < names.length; i++) {
			t[i] = source.table(run, names[i]);
			if (t[i] == null) m.add(names[i]);
		}
		if (!m.isEmpty()) throw new MissingTableException(run, m);
		return t;
	}

	@Override
	public double[] beamXY(int run) {
		IndexedTable[] t = tables(run, BEAM_TABLES);
		return new double[] {10.0 * t[0].getDoubleValue("x_offset", 0, 0, 0), 10.0 * t[0].getDoubleValue("y_offset", 0, 0, 0)};
	}

	@Override
	public AtofPositionTable atofPosition(int run) {
		IndexedTable[] t = tables(run, ATOF_TABLES);
		double[] bz = new double[2 * 2 * AtofPositionTable.NBAR];      // bz_recal flat 2 x 60 x 2: [0, b, 0] offset, [1, b, 0] scale
		for (int b = 0; b < AtofPositionTable.NBAR; b++) {
			bz[2 * b] = t[1].getDoubleValue("offset", b / 4, b % 4, 10);
			bz[2 * AtofPositionTable.NBAR + 2 * b] = t[1].getDoubleValue("scale", b / 4, b % 4, 10);
		}
		return AtofPositionTable.fromKeys(k -> t[0].getDoubleValue(column(k), 0, 0, 0), bz).withForceW(AlertTier1.on());
	}

	/** column of gfit_position of a key of {@link AtofPositionTable#fromKeys}. */
	private static String column(String key) {
		if (key.equals("bz_off_wW")) return "bz_off";
		if (key.startsWith("t_deployed_entry_")) return "t_" + key.substring("t_deployed_entry_".length());
		return key;
	}
}
