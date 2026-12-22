package org.jlab.rec.ahdc.GlobalFit;

import static org.jlab.rec.ahdc.GlobalFit.AtofTerm.*;

import java.util.function.ToDoubleFunction;

/**
 * Immutable ATOF position parameters: the vector {@code par} of 33 values in the P_* order of
 * {@link AtofTerm}, and the bar recalibration (offset and scale per bar, 60 each). {@link #fromKeys} builds
 * one table from named calibration values with the default fit settings (bar candidates used, track association on,
 * mid-bar z reach, time term off, entry-time mode, response (0, 1), forced reach weight); the recalibration
 * comes from the {@code bz_recal} array. The arrays are shared, not copied: callers must not modify them.
 */
public final class AtofPositionTable {

	/** parameter count and P_* indices are those of {@link AtofTerm}. */
	public static final int NP = AtofTerm.NP, NBAR = 60;

	private static final String[] SPATIAL = {"wz_len", "wz_sig", "wz_off", "row_w", "wphi_sig", "wphi_off", "bz_off", "bz_sig1",
		"bz_sig2", "bz_f2", "bphi_sig", "bphi_off", "eta_w", "eta_b", "rho_w", "rho_b"};
	private static final String[] TIME = {"off", "s1", "s2", "f2", "mlate", "slate", "flate", "fbg"};

	private final double[] par, offset, scale;

	public AtofPositionTable(double[] par, double[] offset, double[] scale) {
		if (par.length != NP || offset.length != NBAR || scale.length != NBAR)
			throw new IllegalArgumentException("ATOF table needs " + NP + " parameters and " + NBAR + " bars");
		this.par = par;
		this.offset = offset;
		this.scale = scale;
	}

	/** the 33 parameters in P_* order. */
	public double[] par() { return par; }

	/** bar recalibration z_cal = (z - offset) / scale, per bar b = 4 sector + layer. */
	public double[] recalOffset() { return offset; }

	public double[] recalScale() { return scale; }

	/**
	 * Builds the table from the named values of one calibration table. {@code key} returns the value of a key of the
	 * calibration table ({@code wz_len ... rho_b}, {@code bz_off_wW}, {@code t_win},
	 * {@code t_deployed_entry_<off|s1|s2|f2|mlate|slate|flate|fbg>}, the entry times of the bank ATOF times). The recalibration comes from
	 * {@code bz_recal} (2 x 60 x 2, row-major) as {@link #recalFromBzRecal}.
	 */
	public static AtofPositionTable fromKeys(ToDoubleFunction<String> key, double[] bzRecal) {
		double[] p = new double[NP];
		for (int i = 0; i < SPATIAL.length; i++) p[i] = key.applyAsDouble(SPATIAL[i]);
		p[P_BZOFF] = key.applyAsDouble("bz_off_wW");      // bar z offset
		p[P_TWIN] = key.applyAsDouble("t_win");
		p[P_BARON] = 1.0;
		p[P_TRA] = 0.0;
		p[P_TRB] = 1.0;
		p[P_ZMID] = 1.0;
		for (int i = 0; i < TIME.length; i++) p[P_TOFF + i] = key.applyAsDouble("t_deployed_entry_" + TIME[i]);
		p[P_TON] = 0.0;
		p[P_TMODE] = 0.0;
		p[P_FORCEW] = 1.0;
		p[P_TASSOC] = 1.0;
		double[][] r = recalFromBzRecal(bzRecal);
		return new AtofPositionTable(p, r[0], r[1]);
	}

	/** Copy with {@code P_FORCEW} set (1.0 when true, 0.0 for legacy unforced reach weight). */
	public AtofPositionTable withForceW(boolean forceW) {
		double[] p = par.clone();
		p[P_FORCEW] = forceW ? 1.0 : 0.0;
		return new AtofPositionTable(p, offset, scale);
	}

	/**
	 * Table of the charge-2 hypotheses, a modified copy: the reach weight of the position term is the geometric 0/1 flag
	 * (P_FORCEW, no range gradient) and the z likelihoods of the wedge and the bar are flat (length and widths 1000 mm, the
	 * background densities rescaled by the same factors so the association odds stay); the azimuth likelihoods are kept.
	 */
	public AtofPositionTable helium() {
		double[] p = par.clone();
		p[P_FORCEW] = 1.0;
		p[P_RHOW] *= p[P_WZLEN] / 1000.0;
		p[P_WZLEN] = 1000.0;
		double f2 = p[P_BZF2], s1 = p[P_BZS1], s2 = p[P_BZS2];
		p[P_RHOB] *= (1.0 / 1000.0) / ((1 - f2) / s1 + f2 / s2);
		p[P_BZS1] = 1000.0;
		p[P_BZS2] = 1000.0;
		return new AtofPositionTable(p, offset, scale);
	}

	/**
	 * The time-term configuration of this table: a copy with P_TON 1, P_TASSOC 0 and the eight time keys
	 * {@code off s1 s2 f2 mlate slate flate fbg} of {@code keys} in P_TOFF..P_TFB. Built once per run and half by the caller,
	 * never per track; the fit then reads the wedge time from {@link GFitEvent#aTime} (see {@link AtofTerm#attach}).
	 */
	public AtofPositionTable withTime(SwitchConstants.TimeKeys keys) {
		double[] p = par.clone(), k = keys.values();
		for (int i = 0; i < TIME.length; i++) p[P_TOFF + i] = k[i];
		p[P_TON] = 1.0;
		p[P_TASSOC] = 0.0;
		return new AtofPositionTable(p, offset, scale);
	}

	/** {offset, scale} = the offset row and the scale row (first component) of a flat 2 x 60 x 2 array. */
	public static double[][] recalFromBzRecal(double[] bzRecal) {
		double[] o = new double[NBAR], s = new double[NBAR];
		for (int b = 0; b < NBAR; b++) {
			o[b] = bzRecal[2 * b];
			s[b] = bzRecal[2 * NBAR + 2 * b];
		}
		return new double[][] {o, s};
	}
}
