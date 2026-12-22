package org.jlab.rec.ahdc.GlobalFit;

/**
 * Species dE/dx log-likelihood of one track at a trial vertex momentum: per-hit left-truncated, censored amplitude model with the
 * time-over-threshold floor, outlier mixture and the detection-count term. The hit geometry (path, grammage X) is that of the proton
 * fit for every hypothesis; the hypothesis' own range tables, mass and charge convert X to the kinetic energy at the hit. Stateless
 * and allocation free; the tables are shared by all threads.
 */
final class SpeciesDedxKernel {
	private static final double LEPS1 = Math.log(1.0 - SpeciesDedxTables.EPS_OUT);
	private static final double LEPSU = Math.log(SpeciesDedxTables.EPS_OUT / SpeciesDedxTables.OUT_WIDTH);
	/** largest and smallest reachable index fractions of the trilinear lookup (n - 1.000001). */
	private static final double EDGE = 1.000001;

	private SpeciesDedxKernel() {}

	/** a hit enters the likelihood: (adc_corr > 0 or saturated) and a finite ln G. */
	static boolean used(SpeciesHitSet h, int i) {
		return (h.adcCorr[i] > 0 || h.sat[i]) && Double.isFinite(h.lnG[i]);
	}

	/** number of hits that enter the likelihood . */
	static int nUsed(SpeciesHitSet h) {
		int n = 0;
		for (int i = 0; i < h.n; i++) if (used(h, i)) n++;
		return n;
	}

	/**
	 * The dE/dx log-likelihood of the track under the hypothesis of the tables at vertex momentum {@code p} [GeV]: -nll, with the conventions
	 * NaN if p is not finite, -Inf if p is not positive or the nll is not finite (a used hit beyond the stopping point).
	 * ln c is the track's {@link SpeciesHitSet#lnc} plus the response shift of the hypothesis.
	 */
	static double llDedx(SpeciesDedxTables t, SpeciesHitSet h, double p) {
		if (!Double.isFinite(p)) return Double.NaN;
		if (!(p > 0)) return Double.NEGATIVE_INFINITY;
		double v = nll(t, h, Math.log(p), h.lnc + t.lncShift, t.eps0);
		return Double.isFinite(v) ? -v : Double.NEGATIVE_INFINITY;
	}

	/**
	 * Negative log-likelihood at ln p = {@code lnp} and kernel ln c = {@code lnc} (already including the response shift, see
	 * {@link SpeciesDedxTables#lncShift}); {@code eps0} is the plateau detection efficiency of the run. +Inf if a used hit lies beyond the stopping
	 * point of the hypothesis; crossed cells beyond it are skipped.
	 */
	static double nll(SpeciesDedxTables t, SpeciesHitSet h, double lnp, double lnc, double eps0) {
		final double p = Math.exp(lnp);
		final double m = t.mass;
		final double tv = (Math.sqrt(p * p + m * m) - m) * 1e3;
		final double leps0 = Math.log(eps0);
		double s = 0.0;
		for (int i = 0; i < h.n; i++) {
			if (!used(h, i)) continue;
			double chord = Math.min(Math.max(h.path[i], 0.3), 14.0);
			double th = tHit(t, tv, h.x[i]);
			if (th < 0.05) return Double.POSITIVE_INFINITY;
			double e = th * 1e-3 + m;
			double pp = Math.sqrt(e * e - m * m);
			double beta = pp / e;
			double xi = SpeciesDedxTables.xi(beta, t.z2, t.zoa, chord);
			double ldp = Math.log(SpeciesDedxTables.dp(beta, t.gasI, xi) * 1e3);
			double lbg = Math.log(pp / m);
			if (ldp != ldp) return Double.POSITIVE_INFINITY;
			double mu = lnc + t.gr * (ldp - SpeciesDedxTables.LNDP_REF) + SpeciesDedxTables.LNDP_REF;
			double lnG = h.lnG[i];
			double fb = clampB(lbg), fc = clampC(Math.log(chord));
			int ib = (int) fb, ic = (int) fc;
			double wb = fb - ib, wc = fc - ic;
			int cell = ib * SpeciesDedxTables.NC + ic;
			double lz = lin(t.lnz, cell, wb, wc, SpeciesDedxTables.NT, mu + lnG - t.lnAthr[h.li[i]], SpeciesDedxTables.T0, SpeciesDedxTables.DT, 0.0);
			double lm;
			if (h.sat[i]) {
				double lnAs = Math.log(Math.max(h.asatCorr[i], 1.0)) - lnG;
				double c = lin(t.cdf, cell, wb, wc, SpeciesDedxTables.NY, lnAs - mu, SpeciesDedxTables.Y0, SpeciesDedxTables.DY, 0.0);
				lm = Math.log(Math.max(1.0 - c, 1e-300)) - lz;
			} else {
				double lnA = Math.log(Math.max(h.adcCorr[i], 1.0)) - lnG;
				lm = lin(t.lnf, cell, wb, wc, SpeciesDedxTables.NY, lnA - mu, SpeciesDedxTables.Y0, SpeciesDedxTables.DY, 50.0) - lz;
			}
			double x1 = LEPS1 + lm;
			double mx = Math.max(x1, LEPSU);
			s += mx + Math.log(Math.exp(x1 - mx) + Math.exp(LEPSU - mx));
			s += leps0 + lz;
		}
		double e0 = Math.exp(leps0);
		for (int i = 0; i < h.m; i++) {
			double chord = Math.min(Math.max(h.cPath[i], 0.3), 14.0);
			double th = tHit(t, tv, h.cX[i]);
			if (th < 0.05) continue;  // cell beyond the stopping point: no deposit, no information
			double e = th * 1e-3 + m;
			double pp = Math.sqrt(e * e - m * m);
			double beta = pp / e;
			double xi = SpeciesDedxTables.xi(beta, t.z2, t.zoa, chord);
			double ldp = Math.log(SpeciesDedxTables.dp(beta, t.gasI, xi) * 1e3);
			double lbg = Math.log(pp / m);
			if (ldp != ldp) continue;
			double mu = lnc + t.gr * (ldp - SpeciesDedxTables.LNDP_REF) + SpeciesDedxTables.LNDP_REF;
			double fb = clampB(lbg), fc = clampC(Math.log(chord));
			int ib = (int) fb, ic = (int) fc;
			double wb = fb - ib, wc = fc - ic;
			double zc = Math.exp(lin(t.lnz, ib * SpeciesDedxTables.NC + ic, wb, wc, SpeciesDedxTables.NT,
				mu + h.cLnG[i] - t.lnAthr[h.cLi[i]], SpeciesDedxTables.T0, SpeciesDedxTables.DT, 0.0));
			s += Math.log(Math.max(1.0 - e0 * zc, 1e-12));
		}
		return -s;
	}

	/** with the hypothesis' range tables: kinetic energy [MeV] after the grammage X [g/cm2] from tvert [MeV]; 0 if stopped. */
	private static double tHit(SpeciesDedxTables t, double tvert, double x) {
		double r0 = t.st.rangeG(StoppingTables.GAS, tvert * t.mscale) / t.mscale;
		double rr = r0 - x;
		if (rr <= 0) return 0.0;
		return t.st.tFromRange(StoppingTables.GAS, rr * t.mscale) / t.mscale;
	}

	/** clamped fractional index on the ln beta*gamma axis. */
	private static double clampB(double lbg) {
		double fb = (lbg - SpeciesDedxTables.LNBG_AX[0]) / (SpeciesDedxTables.LNBG_AX[1] - SpeciesDedxTables.LNBG_AX[0]);
		return Math.min(Math.max(fb, 0.0), SpeciesDedxTables.NB - EDGE);
	}

	/** the same on the ln chord axis. */
	private static double clampC(double lch) {
		double fc = (lch - SpeciesDedxTables.LNCH_AX[0]) / (SpeciesDedxTables.LNCH_AX[1] - SpeciesDedxTables.LNCH_AX[0]);
		return Math.min(Math.max(fc, 0.0), SpeciesDedxTables.NC - EDGE);
	}

	/**
	 * trilinear lookup in a flat table [cell * n + ix] at the cell (ib, ic) = cell / NC, cell % NC and weights (wb, wc); along the third axis
	 * the argument is clamped, minus pen times the distance outside (pen > 0 for the log density).
	 */
	private static double lin(double[] tab, int cell, double wb, double wc, int n, double x, double x0, double dx, double pen) {
		double fx = (x - x0) / dx;
		double out = 0.0;
		if (fx < 0.0) out = -pen * (-fx) * dx;
		else if (fx > n - EDGE) out = -pen * (fx - (n - EDGE)) * dx;
		fx = Math.min(Math.max(fx, 0.0), n - EDGE);
		int ix = (int) fx;
		double wx = fx - ix;
		final int nc = SpeciesDedxTables.NC;
		double s = 0.0;
		for (int a = 0; a < 2; a++) {
			for (int b = 0; b < 2; b++) {
				double ww = (a == 1 ? wb : 1.0 - wb) * (b == 1 ? wc : 1.0 - wc);
				int o = (cell + a * nc + b) * n + ix;
				s += ww * ((1.0 - wx) * tab[o] + wx * tab[o + 1]);
			}
		}
		return s + out;
	}
}
