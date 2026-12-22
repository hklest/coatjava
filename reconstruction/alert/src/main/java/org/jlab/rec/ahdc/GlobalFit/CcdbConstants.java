package org.jlab.rec.ahdc.GlobalFit;

import java.util.ArrayList;
import java.util.List;
import java.util.function.ToDoubleFunction;
import org.jlab.rec.alert.AlertTier1;
import org.jlab.utils.groups.IndexedTable;

/**
 * {@link GFitConstants} read from CCDB tables. The tables come through a {@link TableSource} that the caller provides
 * (the ALERT engine passes its constants lookup); this class is the only one of the package that knows
 * {@link IndexedTable}. The beam position is 10 x (/geometry/beam/position + /geometry/alert/ahdc/beam_offset), cm to mm,
 * index (0, 0, 0); the second table is optional, and without it, without its row, or in simulation the offset is zero. The ATOF table comes from
 * /calibration/alert/atof/gfit_position and gfit_bar_z; its time columns
 * {@code t_off ... t_fbg} are the bank-time entries of the position table.
 * <p>
 * The two ATOF tables are optional. Without gfit_position, or its row (0, 0, 0), the ATOF term contributes nothing (response eta_w = eta_b = 0,
 * all other values 1, as a present table with those values); without gfit_bar_z, or for a bar
 * with no row in it, the bar recalibration has offset 0 and scale 1. A value asked for from the beam table, or from a table of
 * the time or dE/dx term, when the source does not have it (null) throws {@link MissingTableException}.
 */
public final class CcdbConstants implements GFitConstants {

	public static final String BEAM = "/geometry/beam/position", BEAM_OFFSET = "/geometry/alert/ahdc/beam_offset",
		ATOF_POSITION = "/calibration/alert/atof/gfit_position", ATOF_BAR_Z = "/calibration/alert/atof/gfit_bar_z";

	/** optional table of the key gfitSpecies: vertex prior per electron polar-angle bin, rows (0, 0, bin). */
	public static final String VERTEX_PRIOR = "/calibration/alert/ahdc/gfit_vertex_prior";

	/** optional tables of gfitSpecies auto: gains and ln c per half, floor and widths, response per hypothesis, decision rule. */
	public static final String SPECIES_DEDX = "/calibration/alert/ahdc/gfit_species_dedx",
		SPECIES_FLOOR = "/calibration/alert/ahdc/gfit_species_floor", SPECIES_RESPONSE = "/calibration/alert/ahdc/gfit_species_response",
		SPECIES_RULE = "/calibration/alert/ahdc/gfit_species_rule";

	/** tables of the ATOF time term; time_offsets is the official one of the ATOF engine, depth {@link #TIME_OFFSETS_DEPTH}. */
	public static final String TIME_KEYS = "/calibration/alert/atof/gfit_time_keys", TIME_CHANNEL = "/calibration/alert/atof/gfit_time_channel",
		TIME_WALK = "/calibration/alert/atof/gfit_time_walk", TIME_OFFSETS = "/calibration/alert/atof/time_offsets";
	/** depth of {@link #TIME_OFFSETS} (sector, layer, component, order). */
	public static final int TIME_OFFSETS_DEPTH = 4;
	/** tables of the dE/dx term, in the order {@link #dedx} reads them. */
	static final String[] DEDX_TABLES = {"/calibration/alert/ahdc/gfit_dedx", "/calibration/alert/ahdc/gfit_dedx_offset",
		"/calibration/alert/ahdc/gfit_dedx_toy", "/calibration/alert/ahdc/gfit_dedx_pdf", "/calibration/alert/ahdc/gfit_dedx_classvar"};

	/** the tables of the time and dE/dx terms that are not in the official CCDB. */
	public static List<String> switchTables(boolean time, boolean dedx) {
		List<String> m = new ArrayList<>();
		if (time) m.addAll(List.of(TIME_KEYS, TIME_CHANNEL, TIME_WALK));
		if (dedx) m.addAll(List.of(DEDX_TABLES));
		return m;
	}

	private static final String[] BEAM_TABLES = {BEAM};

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
	public double[] beamXY(int run, boolean simulation) {
		IndexedTable beam = tables(run, BEAM_TABLES)[0], offset = simulation ? null : source.table(run, BEAM_OFFSET);
		double x = beam.getDoubleValue("x_offset", 0, 0, 0), y = beam.getDoubleValue("y_offset", 0, 0, 0);
		if (offset != null && offset.hasEntry(0, 0, 0)) {
			x += offset.getDoubleValue("x_offset", 0, 0, 0);
			y += offset.getDoubleValue("y_offset", 0, 0, 0);
		}
		return new double[] {10.0 * x, 10.0 * y};
	}

	/** Whether the run has the ATOF position parameters: a gfit_position table with its row (0, 0, 0). */
	public boolean hasAtofPosition(int run) {
		IndexedTable pos = source.table(run, ATOF_POSITION);
		return pos != null && pos.hasEntry(0, 0, 0);
	}

	@Override
	public AtofPositionTable atofPosition(int run) {
		IndexedTable pos = hasAtofPosition(run) ? source.table(run, ATOF_POSITION) : null, barZ = source.table(run, ATOF_BAR_Z);
		double[] bz = new double[2 * 2 * AtofPositionTable.NBAR];      // bz_recal flat 2 x 60 x 2: [0, b, 0] offset, [1, b, 0] scale
		for (int b = 0; b < AtofPositionTable.NBAR; b++) {
			boolean row = barZ != null && barZ.hasEntry(b / 4, b % 4, 10);      // a missing row reads as scale 0
			bz[2 * b] = row ? barZ.getDoubleValue("offset", b / 4, b % 4, 10) : 0.0;
			bz[2 * AtofPositionTable.NBAR + 2 * b] = row ? barZ.getDoubleValue("scale", b / 4, b % 4, 10) : 1.0;
		}
		ToDoubleFunction<String> key = pos == null ? k -> k.startsWith("eta_") ? 0.0 : 1.0 : k -> pos.getDoubleValue(column(k), 0, 0, 0);
		return AtofPositionTable.fromKeys(key, bz).withForceW(AlertTier1.on());
	}

	/** the tables of the ATOF time term that are missing for {@code run}; gfit_position is one, without it there is no ATOF term. */
	public List<String> missingTimeTables(int run) {
		List<String> m = new ArrayList<>();
		for (String n : new String[] {ATOF_POSITION, TIME_KEYS, TIME_CHANNEL, TIME_WALK, TIME_OFFSETS})
			if (n.equals(ATOF_POSITION) ? !hasAtofPosition(run) : source.table(run, n) == null) m.add(n);
		return m;
	}

	/** column of gfit_position of a key of {@link AtofPositionTable#fromKeys}. */
	private static String column(String key) {
		if (key.equals("bz_off_wW")) return "bz_off";
		if (key.startsWith("t_deployed_entry_")) return "t_" + key.substring("t_deployed_entry_".length());
		return key;
	}

	/**
	 * gfit_vertex_prior rows (0, 0, bin) for bin = 0, 1, 2, ... while the row exists (theta_lo, theta_hi, dz, sigz); null when the
	 * table is absent or has no bin 0.
	 */
	public VertexPrior vertexPrior(int run) {
		IndexedTable t = source.table(run, VERTEX_PRIOR);
		if (t == null) return null;
		int n = 0;
		while (t.hasEntry(0, 0, n)) n++;
		if (n == 0) return null;
		double[] lo = new double[n], hi = new double[n], dz = new double[n], sg = new double[n];
		for (int b = 0; b < n; b++) {
			lo[b] = t.getDoubleValue("theta_lo", 0, 0, b);
			hi[b] = t.getDoubleValue("theta_hi", 0, 0, b);
			dz[b] = t.getDoubleValue("dz", 0, 0, b);
			sg[b] = t.getDoubleValue("sigz", 0, 0, b);
		}
		return new VertexPrior(lo, hi, dz, sg);
	}

	/**
	 * gfit_species_dedx rows (0, 0, h) (lnc_run, eta, lnG_norm, f0..f11) and gfit_species_floor row (0, 0, 0) (sig_inst, eps0, w_thr,
	 * doca_median, a_thr0..7, a_off0..7); null when either table is absent for the run or lacks a row. Both are optional.
	 */
	public SpeciesDedxConstants speciesDedx(int run) {
		IndexedTable d = source.table(run, SPECIES_DEDX), f = source.table(run, SPECIES_FLOOR);
		if (d == null || f == null || !d.hasEntry(0, 0, 0) || !d.hasEntry(0, 0, 1) || !f.hasEntry(0, 0, 0)) return null;
		double[] eta = new double[2], norm = new double[2], aThr = new double[SpeciesDedxConstants.NLAYER], aOff = new double[SpeciesDedxConstants.NLAYER];
		double[][] f3 = new double[2][SpeciesDedxConstants.NF3];
		for (int h = 0; h < 2; h++) {
			eta[h] = d.getDoubleValue("eta", 0, 0, h);
			norm[h] = d.getDoubleValue("lnG_norm", 0, 0, h);
			for (int i = 0; i < SpeciesDedxConstants.NF3; i++) f3[h][i] = d.getDoubleValue("f" + i, 0, 0, h);
		}
		for (int i = 0; i < SpeciesDedxConstants.NLAYER; i++) {
			aThr[i] = f.getDoubleValue("a_thr" + i, 0, 0, 0);
			aOff[i] = f.getDoubleValue("a_off" + i, 0, 0, 0);
		}
		return new SpeciesDedxConstants(aOff, aThr, f.getDoubleValue("w_thr", 0, 0, 0), f.getDoubleValue("sig_inst", 0, 0, 0),
			f.getDoubleValue("eps0", 0, 0, 0), d.getDoubleValue("lnc_run", 0, 0, 0), eta, norm, f3, f.getDoubleValue("doca_median", 0, 0, 0));
	}

	/** gfit_species_response rows (0, 0, k), k = Species.ordinal() (pid, a, b, s, L0, flag); null when the table or a row is absent. */
	public SpeciesResponse[] speciesResponse(int run) {
		IndexedTable t = source.table(run, SPECIES_RESPONSE);
		if (t == null) return null;
		Species[] sp = Species.values();
		SpeciesResponse[] r = new SpeciesResponse[sp.length];
		for (int k = 0; k < sp.length; k++) {
			if (!t.hasEntry(0, 0, k) || t.getIntValue("pid", 0, 0, k) != sp[k].pid) return null;
			r[k] = new SpeciesResponse(t.getDoubleValue("a", 0, 0, k), t.getDoubleValue("b", 0, 0, k), t.getDoubleValue("s", 0, 0, k),
				t.getDoubleValue("L0", 0, 0, k), t.getIntValue("flag", 0, 0, k));
		}
		return r;
	}

	/** gfit_species_rule row (0, 0, 0) (t_zd, t_zp, t_dp, prune_dll); null when the table or the row is absent. The table is optional. */
	public SpeciesRule speciesRule(int run) {
		IndexedTable t = source.table(run, SPECIES_RULE);
		if (t == null || !t.hasEntry(0, 0, 0)) return null;
		return new SpeciesRule(t.getDoubleValue("t_zd", 0, 0, 0), t.getDoubleValue("t_zp", 0, 0, 0), t.getDoubleValue("t_dp", 0, 0, 0),
			t.getDoubleValue("prune_dll", 0, 0, 0));
	}

	private static final String[] TIME_COLUMNS = {"off", "s1", "s2", "f2", "mlate", "slate", "flate", "fbg"};

	/** gfit_time_keys row (0, 0, half), columns off ... fbg: the row of the half that uses it. */
	public SwitchConstants.TimeKeys timeKeys(int run, int half) {
		IndexedTable t = tables(run, new String[] {TIME_KEYS})[0];
		double[] v = new double[TIME_COLUMNS.length];
		for (int i = 0; i < v.length; i++) v[i] = t.getDoubleValue(TIME_COLUMNS[i], 0, 0, half);
		return new SwitchConstants.TimeKeys(v);
	}

	/**
	 * gfit_time_channel (sector 0-14, layer 0-3, component 0-9; t0, p50), gfit_time_walk (0, 0, group; x0..x11, w0..w11) and
	 * time_offsets (sector, layer, component, order 0; t0, extra1 = slope, extra2 = intercept). The gain group follows from
	 * p50 (0 below 1200, 2 above 2800, else 1).
	 */
	public SwitchConstants.TimeChannels timeChannels(int run) {
		IndexedTable[] t = tables(run, new String[] {TIME_CHANNEL, TIME_WALK, TIME_OFFSETS});
		int n = SwitchConstants.NCH;
		double[] t0 = new double[n], p50 = new double[n], dt0 = new double[n], slope = new double[n], icpt = new double[n];
		int[] group = new int[n];
		for (int s = 0; s < 15; s++)
			for (int l = 0; l < 4; l++)
				for (int c = 0; c < 10; c++) {
					int ch = SwitchConstants.channel(s, l, c);
					t0[ch] = t[0].getDoubleValue("t0", s, l, c);
					p50[ch] = t[0].getDoubleValue("p50", s, l, c);
					group[ch] = SwitchConstants.groupOf(p50[ch]);
					dt0[ch] = t[2].getDoubleValue("t0", s, l, c, 0);
					slope[ch] = t[2].getDoubleValue("extra1", s, l, c, 0);
					icpt[ch] = t[2].getDoubleValue("extra2", s, l, c, 0);
				}
		double[][] wx = new double[SwitchConstants.NGROUP][SwitchConstants.NNODE], ww = new double[SwitchConstants.NGROUP][SwitchConstants.NNODE];
		for (int g = 0; g < SwitchConstants.NGROUP; g++)
			for (int k = 0; k < SwitchConstants.NNODE; k++) {
				wx[g][k] = t[1].getDoubleValue("x" + k, 0, 0, g);
				ww[g][k] = t[1].getDoubleValue("w" + k, 0, 0, g);
			}
		return new SwitchConstants.TimeChannels(t0, p50, group, wx, ww, dt0, slope, icpt);
	}

	private static final String[] F3_COLUMNS = {"gain_21", "gain_22", "gain_31", "gain_32", "gain_41", "gain_42", "gain_51", "doca_per_mm", "ped_per_50", "path_exp"};

	/**
	 * the dE/dx constants of the five {@link #DEDX_TABLES}: gfit_dedx row (0, 0, half) (a, g, lnc_ref, lnc
	 * and the run-wide values are read from half 0; F3 and f3_norm per half, the half that uses them, never swapped),
	 * gfit_dedx_offset (0, li, 0), gfit_dedx_toy (half, n, k; bg, tau, sig), gfit_dedx_pdf (half, n, iz) and gfit_dedx_classvar
	 * (half, prompt, class), the class variance. The z grid is the fixed linspace(-6, 10, 321); n = 0 rows are zeros.
	 */
	public SwitchConstants.DedxConstants dedx(int run) {
		IndexedTable[] t = tables(run, DEDX_TABLES);
		int nn = SwitchConstants.DX_NN, nbg = SwitchConstants.DX_NBG, nz = SwitchConstants.DX_NZ;
		double[] offset = new double[SwitchConstants.DX_NLAYER], f3Norm = new double[2], toyBg = new double[nbg], zgrid = new double[nz];
		double[][] f3 = new double[2][SwitchConstants.DX_NF3];
		double[][][] tau = new double[2][nn][nbg], sig = new double[2][nn][nbg], pdf = new double[2][nn][nz - 1], cv = new double[2][2][3];
		for (int li = 0; li < offset.length; li++) offset[li] = t[1].getDoubleValue("offset", 0, li, 0);
		for (int h = 0; h < 2; h++) {
			f3Norm[h] = t[0].getDoubleValue("f3_norm", 0, 0, h);
			for (int i = 0; i < F3_COLUMNS.length; i++) f3[h][i] = t[0].getDoubleValue(F3_COLUMNS[i], 0, 0, h);
			for (int n = 0; n < nn; n++) {
				for (int k = 0; k < nbg; k++) {
					tau[h][n][k] = t[2].getDoubleValue("tau", h, n, k);
					sig[h][n][k] = t[2].getDoubleValue("sig", h, n, k);
				}
				for (int iz = 0; iz < nz - 1; iz++) pdf[h][n][iz] = t[3].getDoubleValue("pdf", h, n, iz);
			}
			for (int w = 0; w < 2; w++)
				for (int c = 0; c < 3; c++) cv[h][w][c] = t[4].getDoubleValue("var", h, w, c);
		}
		for (int k = 0; k < nbg; k++) toyBg[k] = t[2].getDoubleValue("bg", 0, nn - 1, k);
		for (int k = 0; k < nz; k++) zgrid[k] = k == nz - 1 ? 10.0 : -6.0 + k * 0.05;
		return new SwitchConstants.DedxConstants(t[0].getDoubleValue("a", 0, 0, 0), t[0].getDoubleValue("g", 0, 0, 0),
			t[0].getDoubleValue("lnc_ref", 0, 0, 0), t[0].getDoubleValue("lnc", 0, 0, 0), offset, f3, f3Norm, toyBg, tau, sig, zgrid, pdf, cv);
	}
}
