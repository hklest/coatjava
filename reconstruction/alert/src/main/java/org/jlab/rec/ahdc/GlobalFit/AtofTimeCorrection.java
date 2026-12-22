package org.jlab.rec.ahdc.GlobalFit;

/**
 * The ATOF time correction of the time term: the bank time of a wedge row is brought back to the time before any T0 (the deployed
 * T0 of time_offsets is added back), then the channel T0 and the gain-group walk of the fit's own calibration are applied:
 * <pre>
 *   t = t_bank + dep_t0 + (run - dep_icpt) * dep_slope - t0[ch] - W_g(x)
 *   ToT = rint(energy / TOT2ENERGY_WEDGE / ATT)                        (the inverse of the wedge ToT to energy conversion)
 *   x   = ln(max(ToT, 1) / p50[ch]),  g = group[ch]
 *   W_g = linear interpolation of (walkX[g], walkW[g]), clamped at the end nodes
 * </pre>
 * Bar rows (component 10) keep the bank time. The start time is not subtracted here. Pure function of the row and the constants;
 * allocation-free except for {@code ev.aTime} when it is null or shorter than the number of ATOF rows.
 */
public final class AtofTimeCorrection {

	/** ToT to energy of a wedge and its attenuation factor. */
	public static final double TOT2ENERGY_WEDGE = 1.956 * 2.0 / 1000, ATT = Math.exp(10.0 / 1600.0);

	private AtofTimeCorrection() {}

	/** fills {@code ev.aTime} (rows 0 .. nAtof-1) from {@code ev.tBank}, {@code ev.aEnergy}, {@code ev.sector/layer/comp/isBar} for run number {@code run}. */
	public static void correct(GFitEvent ev, SwitchConstants.TimeChannels tc, int run) {
		int n = ev.nAtof();
		if (ev.aTime == null || ev.aTime.length < n) ev.aTime = new double[n];
		for (int i = 0; i < n; i++) {
			if (ev.isBar[i]) {
				ev.aTime[i] = ev.tBank[i];
				continue;
			}
			int ch = SwitchConstants.channel(ev.sector[i], ev.layer[i], ev.comp[i]);
			double tot = Math.rint(ev.aEnergy[i] / TOT2ENERGY_WEDGE / ATT);
			double x = Math.log(Math.max(tot, 1.0) / tc.p50[ch]);
			ev.aTime[i] = ev.tBank[i] + tc.depT0[ch] + (run - tc.depIcpt[ch]) * tc.depSlope[ch] - tc.t0[ch]
				- interp(x, tc.walkX[tc.group[ch]], tc.walkW[tc.group[ch]]);
		}
	}

	/** interpolation on ascending nodes: end values outside, linear between (NaN stays NaN). */
	static double interp(double x, double[] xp, double[] fp) {
		int n = xp.length;
		if (x != x) return x;
		if (x <= xp[0]) return fp[0];
		if (x >= xp[n - 1]) return fp[n - 1];
		int j = 0;
		while (xp[j + 1] <= x) j++;
		return (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j]) * (x - xp[j]) + fp[j];
	}
}
