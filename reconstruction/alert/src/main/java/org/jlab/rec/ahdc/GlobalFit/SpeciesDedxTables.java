package org.jlab.rec.ahdc.GlobalFit;

import java.util.EnumMap;
import java.util.Map;
import java.util.stream.IntStream;

/**
 * Per-hypothesis tables of the species dE/dx likelihood: for every cell of the (ln beta*gamma, ln chord) axes the log density lnf of
 * y = ln(deposit / Delta_p) on the y grid, its CDF, and ln Z(t) of the floor normaliser on the t grid. The density is the truncated
 * Landau of ln(deposit / Delta_p) folded with LogNormal(0, sigma_inst), the normaliser is taken against the time-over-threshold
 * survival Phi((t + y) / w_thr); for the Z = 2 hypotheses (He3, He4) the cells with Wmax / Delta_p < 1.5 are rebuilt from the
 * Vavilov spectrum, and the response stretch of the y axis ({@link SpeciesResponse#s}) is applied. The response slope and shift
 * travel with the table: {@link #gr} = b and {@link #lncShift} = {@link SpeciesResponse#kernelShift}. Immutable after construction;
 * the arrays are read by {@link SpeciesDedxKernel}.
 */
final class SpeciesDedxTables {
	static final int NB = 64, NC = 16, NY = 1001, NT = 361;
	/** y grid: y = ln(deposit / Delta_p); t grid: t = mu + ln G - ln a_thr. */
	static final double Y0 = -3.0, DY = 0.01, T0 = -8.0, DT = 0.05;
	/** pivot of the response slope (ln 1.5 keV), outlier fraction and flat outlier width in y. */
	static final double LNDP_REF = Math.log(1.5), EPS_OUT = 0.01, OUT_WIDTH = 10.0;
	/** reference chord of the Landau model, standard Landau mode, mass of the electron and the gas density. */
	static final double LAMBDA_MODE = -0.22278, ME_MEV = 0.51099895, RHO_GAS = 5.015e-4;
	/** ln beta*gamma axis (ln 0.03 to ln 4, 64 points) and ln chord axis (ln 0.3 to ln 14, 16 points). */
	static final double[] LNBG_AX = linspace(Math.log(0.03), Math.log(4.0), NB), LNCH_AX = linspace(Math.log(0.3), Math.log(14.0), NC);

	private static final double WR_MIN = 1.5, KAPPA_GAUSS = 10.0;

	/** kernel slope g_r (= b of the response) and the shift added to ln c of the track (a + (b - 1)(LNDP_REF - L0)). */
	final double gr, lncShift;
	/** the plateau detection efficiency eps0 of the run (detection-count term). */
	final double eps0;
	/** ln a_thr by layer. */
	final double[] lnAthr = new double[SpeciesDedxConstants.NLAYER];
	/** hypothesis mass [GeV], tsc = m_ref / m, z^2, Z/A of the gas, mean excitation energy of the gas [MeV]. */
	final double mass, mscale, z2, zoa, gasI;
	final StoppingTables st;
	/** tables, flat [(ib * NC + ic) * NY + iy] for lnf and cdf and [(ib * NC + ic) * NT + it] for lnz. */
	final double[] lnf, cdf, lnz;

	private SpeciesDedxTables(Species sp, SpeciesDedxConstants c, SpeciesResponse resp) {
		this.gr = resp.b;
		this.lncShift = resp.kernelShift(LNDP_REF);
		this.eps0 = c.eps0;
		for (int l = 0; l < lnAthr.length; l++) lnAthr[l] = c.lnAthr(l);
		this.mass = sp.mass;
		this.mscale = sp.tsc;
		this.z2 = sp.z * sp.z;
		this.st = StoppingTables.forFamily(sp.family);
		this.zoa = st.zoa[StoppingTables.GAS];
		this.gasI = Math.exp(DedxPrediction.GAS_LN_I);
		lnf = new double[NB * NC * NY];
		cdf = new double[NB * NC * NY];
		lnz = new double[NB * NC * NT];
	}

	/**
	 * Builds the tables of hypothesis {@code sp} for the run constants {@code c} (sigma_inst, floor) and the response {@code resp}.
	 * Takes about a second per hypothesis for p, d, t and a few seconds more the first time a Z = 2 hypothesis is built (the Vavilov rows
	 * are cached per hypothesis, they do not depend on the constants).
	 */
	static SpeciesDedxTables build(Species sp, SpeciesDedxConstants c, SpeciesResponse resp) {
		SpeciesDedxTables t = new SpeciesDedxTables(sp, c, resp);
		final double sig = c.sigInst, w = c.wThr, s = resp.s;
		final double[] ye = new double[NY + 1], yc = new double[NY];
		for (int k = 0; k <= NY; k++) ye[k] = Y0 - 0.5 * DY + DY * k;
		for (int k = 0; k < NY; k++) yc[k] = Y0 + DY * k;
		final int kh = (int) Math.ceil(6 * Math.max(sig, 1e-3) / DY);
		final double[] ker = new double[2 * kh + 1];
		double ks = 0.0;
		final double sg = Math.max(sig, 1e-6);
		for (int k = 0; k < ker.length; k++) {
			double kx = DY * (k - kh);
			ker[k] = Math.exp(-0.5 * (kx / sg) * (kx / sg));
			ks += ker[k];
		}
		for (int k = 0; k < ker.length; k++) ker[k] /= ks;
		final double[] phi = new double[NT * NY];
		for (int a = 0; a < NT; a++) {
			double tg = T0 + DT * a;
			for (int b = 0; b < NY; b++) phi[a * NY + b] = ndtr((tg + yc[b]) / w);
		}
		final double[][] vav = sp.z == 2 ? vavilovRows(sp, t) : null;
		final boolean[] isVav = vav == null ? null : vavMask(sp, t);
		final double[] lnbgAx = LNBG_AX, lnchAx = LNCH_AX;
		Landau.cdfLambda(0.0);  // initialise the Landau table before the parallel region
		IntStream.range(0, NB * NC).parallel().forEach(cell -> {
			int ib = cell / NC, ic = cell % NC;
			double[] p = new double[NY], p2 = new double[NY], fold = new double[NY + 1];
			if (isVav != null && isVav[cell]) {
				System.arraycopy(vav[cell], 0, p, 0, NY);
			} else {
				landauRow(t, Math.exp(lnbgAx[ib]), Math.exp(lnchAx[ic]), ye, p);
			}
			finishCell(t, cell, p, p2, fold, ker, kh, s, phi, ye);
		});
		return t;
	}

	// ------------------------------------------------------------------------------------------------------------------ physics 
	/** xi [MeV] of a chord [mm] of gas at velocity beta (PDG 34.12). */
	static double xi(double beta, double z2, double zoa, double chord) {
		double b2 = beta * beta;
		return 0.153537 * z2 * zoa * RHO_GAS * (chord / 10.0) / b2;
	}

	/** most probable deposit [MeV] (j = 0.200, no density effect) given xi. */
	static double dp(double beta, double gasI, double xi) {
		double b2 = beta * beta;
		double g2 = 1.0 / (1.0 - b2);
		return xi * (Math.log(2 * ME_MEV * b2 * g2 / gasI) + Math.log(xi / gasI) + 0.200 - b2);
	}

	/** kinematic limit Wmax [MeV]. */
	static double wmax(double beta, double mass) {
		double b2 = beta * beta;
		double g2 = 1.0 / (1.0 - b2);
		double mr = ME_MEV / (mass * 1e3);
		return 2 * ME_MEV * b2 * g2 / (1 + 2 * Math.sqrt(g2) * mr + mr * mr);
	}

	// ------------------------------------------------------------------------------------------------------------------ rows
	/** unsmeared bin probabilities of one cell (truncated Landau), zeros if Delta_p is not positive. */
	private static void landauRow(SpeciesDedxTables t, double bg, double chord, double[] ye, double[] out) {
		double beta = bg / Math.sqrt(1 + bg * bg);
		double xi = xi(beta, t.z2, t.zoa, chord);
		double dp = dp(beta, t.gasI, xi);
		java.util.Arrays.fill(out, 0.0);
		if (!(dp > 0 && Double.isFinite(dp))) return;
		double kap = xi / wmax(beta, t.mass);
		double cut = Math.log(xi / kap / dp);
		double prev = 0.0;
		for (int e = 0; e <= NY; e++) {
			double lam = LAMBDA_MODE + (Math.exp(ye[e]) - 1.0) * dp / xi;
			double f = ye[e] >= cut ? 1.0 : Landau.cdfLambda(lam);
			if (e == NY) f = 1.0;
			if (e > 0) out[e - 1] = f - prev;
			prev = f;
		}
	}

	/** smear, normalise, stretch and finish one cell . p holds the raw bin probabilities. */
	private static void finishCell(SpeciesDedxTables t, int cell, double[] p, double[] p2, double[] fold, double[] ker, int kh, double s, double[] phi,
		double[] ye) {
		// P = max(convolve(P, ker, 'same'), 0)
		for (int i = 0; i < NY; i++) {
			int j0 = Math.max(0, kh - i), j1 = Math.min(2 * kh, NY - 1 + kh - i);
			double acc = 0.0;
			for (int j = j0; j <= j1; j++) acc += ker[j] * p[i + j - kh];
			p2[i] = Math.max(acc, 0.0);
		}
		double mass = 0.0;
		for (int i = 0; i < NY; i++) mass += p2[i];
		if (!(mass > 0)) {
			java.util.Arrays.fill(p2, 1.0);
			mass = NY;
		}
		for (int i = 0; i < NY; i++) p2[i] /= mass;
		double[] pf = p2;
		if (s != 1.0) {
			// F'(y') = F(y' / s) on the old edges, linear interpolation, 0 below and 1 above
			double cs = 0.0;
			fold[0] = 0.0;
			for (int i = 0; i < NY; i++) {
				cs += p2[i];
				fold[i + 1] = cs;
			}
			double prev = 0.0, sum = 0.0;
			for (int e = 0; e <= NY; e++) {
				double f = interp(ye[e] / s, ye, fold);
				if (e > 0) {
					p[e - 1] = f - prev;
					sum += p[e - 1];
				}
				prev = f;
			}
			if (!(sum > 0)) java.util.Arrays.fill(p, 1.0 / NY);
			else for (int i = 0; i < NY; i++) p[i] /= sum;
			pf = p;
		}
		int of = cell * NY, oz = cell * NT;
		double cum = 0.0;
		for (int i = 0; i < NY; i++) {
			cum += pf[i];
			t.lnf[of + i] = Math.log(Math.max(pf[i] / DY, 1e-300));
			t.cdf[of + i] = cum;
		}
		for (int a = 0; a < NT; a++) {
			double z = 0.0;
			int o = a * NY;
			for (int b = 0; b < NY; b++) z += pf[b] * phi[o + b];
			t.lnz[oz + a] = Math.log(Math.max(z, 1e-300));
		}
	}

	/** linear interpolation of fp on increasing xp, 0 below and 1 above the range. */
	private static double interp(double x, double[] xp, double[] fp) {
		int n = xp.length;
		if (x < xp[0]) return 0.0;
		if (x > xp[n - 1]) return 1.0;
		int lo = 0, hi = n - 1;
		while (hi - lo > 1) {
			int mid = (lo + hi) >>> 1;
			if (xp[mid] <= x) lo = mid;
			else hi = mid;
		}
		if (lo == n - 1 || x == xp[lo]) return fp[lo];
		double slope = (fp[lo + 1] - fp[lo]) / (xp[lo + 1] - xp[lo]);
		return slope * (x - xp[lo]) + fp[lo];
	}

	/** standard normal CDF. */
	static double ndtr(double x) {
		return 0.5 * GFitMath.erfc(-x * 0.7071067811865476);
	}

	/** n equally spaced points from a to b, both included. */
	static double[] linspace(double a, double b, int n) {
		double[] o = new double[n];
		double step = (b - a) / (n - 1);
		for (int k = 0; k < n; k++) o[k] = k * step + a;
		o[n - 1] = b;
		return o;
	}

	// ------------------------------------------------------------------------------------------------------------------ Z = 2 rows
	private static final double EULER = 0.5772156649015329, DV = 0.004, VMAX = 24.0, XCUT = 220.0, Q_CUT = 1e-13;
	private static final Map<Species, double[][]> VAV_ROWS = new EnumMap<>(Species.class);

	/** cells that are rebuilt: Delta_p > 0 and Wmax / Delta_p < WR_MIN. */
	private static boolean[] vavMask(Species sp, SpeciesDedxTables t) {
		boolean[] m = new boolean[NB * NC];
		for (int ib = 0; ib < NB; ib++) {
			double bg = Math.exp(LNBG_AX[ib]), beta = bg / Math.sqrt(1 + bg * bg);
			for (int ic = 0; ic < NC; ic++) {
				double xi = xi(beta, t.z2, t.zoa, Math.exp(LNCH_AX[ic]));
				double dp = dp(beta, t.gasI, xi);
				double kap = xi / wmax(beta, t.mass);
				if (dp > 0 && Double.isFinite(dp)) {
					double ratio = xi / kap / dp;
					m[ib * NC + ic] = Double.isFinite(ratio) && ratio < WR_MIN;
				}
			}
		}
		return m;
	}

	/** unsmeared Vavilov bin probabilities of the rebuilt cells of a Z = 2 hypothesis, cached per hypothesis: row [ib * NC + ic], null elsewhere. */
	private static synchronized double[][] vavilovRows(Species sp, SpeciesDedxTables t) {
		double[][] rows = VAV_ROWS.get(sp);
		if (rows != null) return rows;
		final boolean[] mask = vavMask(sp, t);
		final double[] ye = new double[NY + 1];
		for (int k = 0; k <= NY; k++) ye[k] = Y0 - 0.5 * DY + DY * k;
		final double[][] out = new double[NB * NC][];
		IntStream.range(0, NB * NC).parallel().filter(c -> mask[c]).forEach(cell -> {
			int ib = cell / NC, ic = cell % NC;
			double bg = Math.exp(LNBG_AX[ib]), beta = bg / Math.sqrt(1 + bg * bg), b2 = beta * beta;
			double xi = xi(beta, t.z2, t.zoa, Math.exp(LNCH_AX[ic]));
			double dp = dp(beta, t.gasI, xi);
			double kap = xi / wmax(beta, t.mass);
			out[cell] = vavP(t, dp, xi, kap, b2, ye);
		});
		VAV_ROWS.put(sp, out);
		return out;
	}

	/** bin probabilities of ln(D / Delta_p) on the edges ye, Vavilov (Gaussian above KAPPA_GAUSS). */
	private static double[] vavP(SpeciesDedxTables t, double dp, double xi, double kap, double b2, double[] ye) {
		double W = xi / kap;
		double g2 = 1.0 / (1.0 - b2);
		double mean = xi * (Math.log(2 * ME_MEV * b2 * g2 * W / (t.gasI * t.gasI)) - 2 * b2);
		int n = ye.length;
		double[] f = new double[n];
		if (kap > KAPPA_GAUSS) {
			double sd = Math.sqrt(xi * W * (1 - 0.5 * b2));
			for (int e = 0; e < n; e++) f[e] = ndtr((dp * Math.exp(ye[e]) - mean) / sd);
		} else {
			double[] x = new double[n];
			for (int e = 0; e < n; e++) x[e] = dp * Math.exp(ye[e]) / xi - mean / xi;
			vavCdf(x, kap, b2, f);
		}
		f[n - 1] = 1.0;
		double run = 0.0;
		for (int e = 0; e < n; e++) {
			double v = Math.min(Math.max(f[e], 0.0), 1.0);
			run = Math.max(run, v);
			f[e] = run;
		}
		double[] p = new double[n - 1];
		for (int e = 0; e < n - 1; e++) p[e] = f[e + 1] - f[e];
		return p;
	}

	/** CDF of the zero-mean compound-Poisson variable X / xi at x (Gil-Pelaez inversion of the exact characteristic function on a midpoint grid). */
	private static void vavCdf(double[] x, double kappa, double b2, double[] out) {
		int nv = (int) (VMAX / DV);
		double[] pr = new double[nv], pim = new double[nv];
		int nk = 0;
		double[] si = new double[2];
		double a = 1.0 / kappa;
		for (int k = 0; k < nv; k++) {
			double v = (k + 0.5) * DV;
			double xx = v * a;
			sici(xx, si);
			double gr = si[1] - EULER - Math.log(xx), gi = si[0];
			double re = -kappa * (Math.cos(xx) - 1.0) - v * gi - b2 * kappa * gr;
			double im = -kappa * (Math.sin(xx) - xx) + v * gr - b2 * kappa * (gi - xx);
			double m = Math.exp(re);
			pr[k] = m * Math.cos(im) / v;
			pim[k] = m * Math.sin(im) / v;
			if (Math.hypot(pr[k], pim[k]) > Q_CUT) nk = k + 1;
		}
		for (int e = 0; e < x.length; e++) {
			if (!(x[e] < XCUT)) {
				out[e] = 1.0;
				continue;
			}
			double d = x[e] * DV, cd = Math.cos(d), sd = Math.sin(d);
			double c = Math.cos(0.5 * d), s = Math.sin(0.5 * d);
			double acc = 0.0;
			for (int k = 0; k < nk; k++) {
				if ((k & 511) == 0 && k > 0) {
					double ang = (k + 0.5) * d;
					c = Math.cos(ang);
					s = Math.sin(ang);
				}
				acc += pim[k] * c - pr[k] * s;
				double cn = c * cd - s * sd;
				s = s * cd + c * sd;
				c = cn;
			}
			out[e] = 0.5 - acc * DV / Math.PI;
		}
	}

	/** Si(x) in out[0] and Ci(x) in out[1], x > 0 (power series up to 4, Lentz continued fraction of the auxiliary functions beyond). */
	static void sici(double x, double[] out) {
		double t = Math.abs(x);
		if (t > 4.0) {
			double bre = 1.0, bim = t;
			double fp = 1e-300;
			double cre = 1.0 / fp, cim = 0.0;
			double dn = bre * bre + bim * bim;
			double dre = bre / dn, dim = -bim / dn;
			double hre = dre, him = dim;
			for (int i = 2; i < 100000; i++) {
				double aa = -(double) (i - 1) * (i - 1);
				bre += 2.0;
				// d = 1 / (a d + b)
				double tre = aa * dre + bre, tim = aa * dim + bim;
				dn = tre * tre + tim * tim;
				dre = tre / dn;
				dim = -tim / dn;
				// c = b + a / c
				double cn = cre * cre + cim * cim;
				cre = bre + aa * cre / cn;
				cim = bim - aa * cim / cn;
				double delre = cre * dre - cim * dim, delim = cre * dim + cim * dre;
				double nhre = hre * delre - him * delim, nhim = hre * delim + him * delre;
				hre = nhre;
				him = nhim;
				if (Math.abs(delre - 1.0) + Math.abs(delim) < 1e-16) break;
			}
			double cs = Math.cos(t), sn = Math.sin(t);
			double gre = cs * hre + sn * him, gim = cs * him - sn * hre;
			out[1] = -gre;
			out[0] = Math.PI / 2 + gim;
		} else {
			double sum = 0.0, sums = 0.0, sumc = 0.0, sign = 1.0, fact = 1.0;
			boolean odd = true;
			for (int k = 1; k < 1000; k++) {
				fact *= t / k;
				double term = fact / k;
				sum += sign * term;
				double err = term / Math.abs(sum);
				if (odd) {
					sign = -sign;
					sums = sum;
					sum = sumc;
				} else {
					sumc = sum;
					sum = sums;
				}
				if (err < 1e-17) break;
				odd = !odd;
			}
			out[0] = sums;
			out[1] = sumc + Math.log(t) + EULER;
		}
		if (x < 0) out[0] = -out[0];
	}

	// ------------------------------------------------------------------------------------------------------------------ Landau CDF
	/**
	 * The standard Landau CDF on the grid [linspace(-4, 10, 2801), geomspace(10.02, 200, 1200)] by cumulative
	 * trapezoid of the density, normalised with the 1 / 200 tail, linear interpolation inside and the 1 / lambda tail beyond.
	 * The density phi(x) = (1 / 2 pi i) int exp(s ln s + x s) ds is integrated along Re s = c, c = 1 for x <= 0 and 1 / (1 + x) above, with 8-point
	 * Gauss-Legendre panels no wider than 0.35 |s| and 2 / (|x| + 1).
	 */
	static final class Landau {
		static final double[] LG, CDF;
		private static final double[] GX = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
			0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
		private static final double[] GW = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
			0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};

		static {
			int n1 = 2801, n2 = 1200, n = n1 + n2;
			double[] lg = new double[n];
			double[] a = linspace(-4.0, 10.0, n1);
			System.arraycopy(a, 0, lg, 0, n1);
			double[] e = linspace(Math.log10(10.02), Math.log10(200.0), n2);
			for (int k = 0; k < n2; k++) lg[n1 + k] = Math.pow(10.0, e[k]);
			lg[n - 1] = 200.0;
			double[] phi = new double[n];
			// sequential on purpose: a parallel stream in a static initialiser deadlocks on the class lock
			for (int k = 0; k < n; k++) phi[k] = Math.max(density(lg[k]), 0.0);
			double[] cdf = new double[n];
			double cum = 0.0;
			for (int k = 1; k < n; k++) {
				cum += 0.5 * (phi[k] + phi[k - 1]) * (lg[k] - lg[k - 1]);
				cdf[k] = cum;
			}
			double norm = cdf[n - 1] + 1.0 / lg[n - 1];
			for (int k = 0; k < n; k++) cdf[k] /= norm;
			LG = lg;
			CDF = cdf;
		}

		/** standard Landau density. */
		static double density(double x) {
			double c = x <= 0 ? 1.0 : 1.0 / (1.0 + x);
			double tmax = 26.0, t = 0.0, acc = 0.0;
			double wcap = 2.0 / (Math.abs(x) + 1.0);
			while (t < tmax) {
				double s = Math.hypot(c, t);
				double w = Math.min(Math.min(0.35 * s, wcap), tmax - t);
				for (int g = 0; g < 8; g++) {
					double tt = t + 0.5 * w * (GX[g] + 1.0);
					double lr = 0.5 * Math.log(c * c + tt * tt), th = Math.atan2(tt, c);
					double re = c * lr - tt * th + x * c;
					double im = tt * lr + c * th + x * tt;
					acc += 0.5 * w * GW[g] * Math.exp(re) * Math.cos(im);
				}
				t += w;
			}
			return acc / Math.PI;
		}

		/** linear interpolation of CDF on LG, 0 below, with the 1 / lambda tail beyond the table. */
		static double cdfLambda(double lam) {
			int n = LG.length;
			if (lam < LG[0]) return 0.0;
			if (lam > LG[n - 1]) return 1.0 - (1.0 - CDF[n - 1]) * LG[n - 1] / lam;
			int lo = 0, hi = n - 1;
			while (hi - lo > 1) {
				int mid = (lo + hi) >>> 1;
				if (LG[mid] <= lam) lo = mid;
				else hi = mid;
			}
			if (lo == n - 1 || lam == LG[lo]) return CDF[lo];
			double slope = (CDF[lo + 1] - CDF[lo]) / (LG[lo + 1] - LG[lo]);
			return slope * (lam - LG[lo]) + CDF[lo];
		}
	}
}
