package org.jlab.rec.ahdc.GlobalFit;

/**
 * Range bound of the fit under a gfitSpecies hypothesis: p_min of a state is the smallest vertex momentum whose kink-free
 * propagation (kinks of the state set to zero) reaches the transverse radius of the outermost hit wire of the track. The fit
 * never goes below it (start clamp and projected bound in {@link LevMar}), and the start ladder of {@link GlobalTrackFitter}
 * starts at {@link #LADDER} times p_min. Static and allocation free; uses ws.out, ws.nn and the propagator scratch, so it must
 * not run between a propagation and the reading of its results.
 */
final class StartBound {

	/** multiples of p_min of the extra starts of the ladder. */
	static final double[] LADDER = {1.15, 1.5, 2.0};
	/** bisection steps. */
	static final int ITER = 28;
	private static final double LN_LO = Math.log(0.03), LN_HI = Math.log(3.0);

	private StartBound() {}

	/** transverse radius of the outermost wire of the loaded hits (mean of the two wire ends' radii). */
	static double outermostRadius(GFitWorkspace ws, CellGeometry geo) {
		double r = 0.0;
		for (int k = 0; k < ws.nh; k++) {
			int g = ws.lg[k];
			double ro = Math.hypot(geo.wo[3 * g], geo.wo[3 * g + 1]), re = Math.hypot(geo.we[3 * g], geo.we[3 * g + 1]);
			r = Math.max(r, 0.5 * (ro + re));
		}
		return r;
	}

	/** momentum of the kink-free propagation of u (ln p set to lnp) where it first reaches transverse radius R; -1 when never. */
	static double pAtR(Propagator prop, double[] u, double lnp, double R, GFitWorkspace ws) {
		final double[] v = ws.pminU;
		System.arraycopy(u, 0, v, 0, 5);
		for (int j = 5; j < GFitWorkspace.NPAR; j++) v[j] = 0.0;
		v[2] = lnp;
		int nn = prop.run(v, ws);
		final double[] out = ws.out;
		final int nc = GFitWorkspace.NC;
		double rp = Math.hypot(out[1], out[2]);
		for (int i = 1; i < nn; i++) {
			double r = Math.hypot(out[i * nc + 1], out[i * nc + 2]);
			if (r >= R && r > rp) {
				double f = (R - rp) / (r - rp);
				return out[(i - 1) * nc + 7] + f * (out[i * nc + 7] - out[(i - 1) * nc + 7]);
			}
			rp = r;
		}
		return -1.0;
	}

	/** ln p_min of state u for radius R: bisection in ln p on [0.03, 3.0] GeV/c (3.0 if not reached even at 3, 0.03 if reached at 0.03). */
	static double lnPMin(Propagator prop, double[] u, double R, GFitWorkspace ws) {
		boolean save = ws.saveSnapshots;
		ws.saveSnapshots = false;
		try {
			if (pAtR(prop, u, LN_HI, R, ws) < 0.0) return LN_HI;
			if (pAtR(prop, u, LN_LO, R, ws) >= 0.0) return LN_LO;
			double lo = LN_LO, hi = LN_HI;
			for (int i = 0; i < ITER; i++) {
				double mid = 0.5 * (lo + hi);
				if (pAtR(prop, u, mid, R, ws) >= 0.0) hi = mid;
				else lo = mid;
			}
			return hi;
		} finally {
			ws.saveSnapshots = save;
		}
	}
}
