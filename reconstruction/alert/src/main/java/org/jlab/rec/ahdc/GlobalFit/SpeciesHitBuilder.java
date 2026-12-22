package org.jlab.rec.ahdc.GlobalFit;

/**
 * Fills the {@link SpeciesHitSet} of one track from its proton fit. The hit geometry (cell path, grammage X, PCA arc length) is
 * {@link DedxHits}, by composition: the on-track hits are its kept hits (kind 0 with a bank row, PCA ok, path &gt; 0.05 mm). This class
 * adds the gain with the z terms, the crossed cells that carry no on-track hit, and ln c. One instance per thread, never shared.
 *
 * <p>Cross-fit: the constants of {@link SpeciesDedxConstants} are indexed by the half of the coefficient set, and the set fitted on
 * half h applies to the tracks of half 1 - h, so a track of half {@code half} uses f3, lnGNorm and eta of index 1 - half.
 *
 * <p>The doca term of the gain of a missing cell uses one run constant, the median doca of the on-track hits
 * ({@link SpeciesDedxConstants#docaMedian}, CCDB column doca_median of gfit_species_floor).
 */
final class SpeciesHitBuilder {
	/** build() results: 0 ok, 1 fit status != 0, 2 propagation failed (fewer than 3 nodes), 3 hAdc, hPed or the event's rWf missing. */
	static final int OK = 0, FIT_FAILED = 1, PROP_FAILED = 2, NO_INPUT = 3;
	/** saturation level of the ADC peak: saturated if ADC >= SAT_LEVEL - ped. */
	static final double SAT_LEVEL = 3600.0;
	/** minimum cell path [mm] of a missing cell. */
	static final double MIN_CELL_PATH = 0.5;
	/** crossed-cell scan: step along the trajectory [mm], radial window of the scan, half width around a layer radius, capacity. */
	static final double SCAN_STEP = 0.1, R_LO = 27.0, R_HI = 75.0, R_NEAR = 2.6;
	static final int SCAN_MAX = 64;
	/** mean layer radii [mm] of the cell polygons (8 layers 11 21 22 31 32 41 42 51). */
	private static final double[] RAD = {32., 38., 42., 48., 52., 58., 62., 68.};
	private static final double M = Propagator.MASS;
	private static final int NC = GFitWorkspace.NC, C_P = 7;
	private static final int[] DW = {0, -1, 1};

	private final DedxHits dh;
	private final CellGeometry geo;
	private final StoppingTables tab;
	private final double[] c4 = new double[4];
	/** scan results: layer index, wire in layer, path [mm], mean arc length of the crossed cells (count in {@code nx}). */
	private final int[] xLi = new int[SCAN_MAX], xW = new int[SCAN_MAX];
	private final double[] xPath = new double[SCAN_MAX], xS = new double[SCAN_MAX];
	private int nx;
	/** scan state per layer. */
	private final int[] curW = new int[8];
	private final double[] curPath = new double[8], curS = new double[8];

	SpeciesHitBuilder(Propagator prop, CellGeometry geo, StoppingTables tab, int maxHits) {
		this.geo = geo;
		this.tab = tab;
		this.dh = new DedxHits(prop, geo, tab, maxHits);
	}

	/**
	 * Hit set of the track fitted in {@code r} (u = d0, phi0, ln p, z0, theta, 10 kinks; nh, hitKind, hitRow, hitWire of the final hit
	 * list; only kind 0 hits with a row are used). {@code t.hAdc}, {@code t.hPed} and {@code t.hm}
	 * (the bank doca [mm]) are per hit, indexed like the result's hit list (original hits first); the waveform type of a hit is
	 * {@code ev.rWf[t.hrow[k]]} (indexed by AHDC::adc row). {@code half} is the track's half
	 * (tag parity, GFitEvent.half); {@code docaMedian} is the run's median on-track hit doca (class comment; 0 when the table is empty).
	 * Fills {@code out} (cleared first) and returns {@link #OK}, or another status with {@code out} empty.
	 */
	int build(GFitResult r, GFitTrack t, GFitEvent ev, int half, SpeciesDedxConstants c, double docaMedian, SpeciesHitSet out) {
		out.clear();
		if (r.status != 0) return FIT_FAILED;
		if (t.hAdc == null || t.hPed == null || ev.rWf == null) return NO_INPUT;
		final int hs = 1 - half;
		final double[] f3 = c.f3[hs];
		final double norm = c.lnGNorm[hs];
		int s = dh.compute(r, t.hAdc, t.hPed, t.hm, c.aOff, f3, norm);  // only the geometry is used here; f3 holds 12 coefficients, compute reads 10
		if (s != 0) return s == 1 ? FIT_FAILED : PROP_FAILED;
		final double theta = r.u[4], ct = Math.cos(theta), zv = r.u[3];
		final int nh = r.nh;
		out.ensureHits(nh);
		int n = 0;
		double sumZ = 0.0;
		for (int k = 0; k < nh; k++) {
			if (!dh.kept[k]) continue;
			int li = geo.layerOf(r.hitWire[k]);
			double adc = t.hAdc[k], ped = t.hPed[k];
			double z = zv + dh.s[k] * ct;
			sumZ += z;
			out.li[n] = li;
			out.adcCorr[n] = adc - c.aOff[li];
			out.sat[n] = ev.rWf[t.hrow[k]] == 1 || adc >= SAT_LEVEL - ped;
			out.asatCorr[n] = Math.min(adc, SAT_LEVEL - ped) - c.aOff[li];
			out.path[n] = dh.path[k];
			out.x[n] = dh.X[k];
			out.lnG[n] = lnGain(f3, li, t.hm[k], (ped - DedxHits.PED_REF) / 50.0, dh.path[k], z / 100.0) - norm;
			n++;
		}
		out.n = n;
		final double zt = sumZ / Math.max(n, 1) / 100.0;  // mean z of the on-track hits (0 for none), as z/100
		final double[] a = dh.nodes();
		final int nn = dh.nNodes;
		scan(a, nn);
		out.ensureCells(nx);
		int m = 0;
		final int[] layoff = geo.layoff;
		for (int q = 0; q < nx; q++) {
			int i = DedxHits.seg(a, nn, xS[q], 0);
			if (i < 0) continue;  // no segment at this arc length: the cell is dropped
			int g = layoff[xLi[q]] + xW[q];
			boolean has = false;
			for (int k = 0; k < nh && !has; k++) has = dh.kept[k] && r.hitWire[k] == g;
			if (has || xPath[q] < MIN_CELL_PATH) continue;
			double d = a[(i + 1) * NC] - a[i * NC];
			double tau = (xS[q] - a[i * NC]) / d;
			double pr = a[i * NC + C_P] * (1 - tau) + a[(i + 1) * NC + C_P] * tau;
			double th = (Math.sqrt(pr * pr + M * M) - M) * 1e3;
			out.cLi[m] = xLi[q];
			out.cPath[m] = xPath[q];
			out.cX[m] = (tab.rangeG(StoppingTables.GAS, dh.tVert) - tab.rangeG(StoppingTables.GAS, Math.max(th, 1e-3))) / 1.0;
			out.cLnG[m] = lnGain(f3, xLi[q], docaMedian, 0.0, xPath[q], zt) - norm;
			m++;
		}
		out.m = m;
		out.lnc = c.lnCRun + c.eta[hs] * Math.log(Math.sin(theta) / Math.sin(SpeciesDedxConstants.TH_REF));
		return OK;
	}

	/** gain of a hit, design row . coefficients: layer dummies 1..7, doca, (ped - 262)/50, ln(max(path, 0.2)/4), z/100, (z/100)^2; NaN coefficients count as 0. */
	private static double lnGain(double[] f3, int li, double doca, double pedTerm, double path, double z100) {
		double g = li >= 1 ? nz(f3[li - 1]) : 0.0;
		g += doca * nz(f3[7]);
		g += pedTerm * nz(f3[8]);
		g += Math.log(Math.max(path, 0.2) / DedxHits.CHORD) * nz(f3[9]);
		g += z100 * nz(f3[10]);
		g += z100 * z100 * nz(f3[11]);
		return g;
	}

	private static double nz(double v) { return Double.isNaN(v) ? 0.0 : v; }

	/**
	 * Cells crossed by the trajectory between r 27 and 75 mm in steps of 0.1 mm: layer index, wire in layer, path in the cell, mean s of the
	 * steps in it, in order of leaving the cell. Result in xLi, xW, xPath, xS, count nx.
	 */
	private void scan(double[] a, int nn) {
		nx = 0;
		for (int li = 0; li < 8; li++) { curW[li] = -1; curPath[li] = 0.0; curS[li] = 0.0; }
		final double s1 = a[(nn - 1) * NC];
		final double[] wo = geo.wo, we = geo.we;
		final int[] layoff = geo.layoff;
		double s = a[0];
		int i0 = 0;
		while (s < s1) {
			int i = DedxHits.seg(a, nn, s, Math.max(i0 - 1, 0));  // s increases: an earlier segment cannot match (one back for a node hit)
			if (i < 0) {
				s += SCAN_STEP;
				continue;
			}
			i0 = i;
			double d = a[(i + 1) * NC] - a[i * NC];
			double tau = (s - a[i * NC]) / d;
			double t2 = tau * tau, t3 = tau * tau * tau;
			double h00 = 2 * t3 - 3 * t2 + 1, h10 = t3 - 2 * t2 + tau, h01 = -2 * t3 + 3 * t2, h11 = t3 - t2;
			int p = i * NC, q = (i + 1) * NC;
			double x = h00 * a[p + 1] + h10 * d * a[p + 4] + h01 * a[q + 1] + h11 * d * a[q + 4];
			double y = h00 * a[p + 2] + h10 * d * a[p + 5] + h01 * a[q + 2] + h11 * d * a[q + 5];
			double z = h00 * a[p + 3] + h10 * d * a[p + 6] + h01 * a[q + 3] + h11 * d * a[q + 6];
			double r = Math.sqrt(x * x + y * y);
			if (r > R_HI) break;
			if (r > R_LO) {
				double ph = Math.atan2(y, x);
				for (int li = 0; li < 8; li++) {
					int hitW = -1;
					if (Math.abs(r - RAD[li]) <= R_NEAR) {
						double best = 1e9;
						int bw = 0;
						for (int g = layoff[li]; g < layoff[li + 1]; g++) {
							double t = (z - wo[g * 3 + 2]) / (we[g * 3 + 2] - wo[g * 3 + 2]);
							double wx = wo[g * 3] + (we[g * 3] - wo[g * 3]) * t, wy = wo[g * 3 + 1] + (we[g * 3 + 1] - wo[g * 3 + 1]) * t;
							double dd = Math.abs(Math.atan2(wy, wx) - ph);
							if (dd > Math.PI) dd = 2 * Math.PI - dd;
							if (dd < best) {
								best = dd;
								bw = g - layoff[li];
							}
						}
						int nw = layoff[li + 1] - layoff[li];
						for (int dw : DW) {
							int w = Math.floorMod(bw + dw, nw);
							geo.eval(li, w, x, y, z, c4);
							if (c4[0] > 0) {
								hitW = w;
								break;
							}
						}
					}
					if (hitW != curW[li]) {
						if (curW[li] >= 0) emit(li);
						curW[li] = hitW; curPath[li] = 0.0; curS[li] = 0.0;
					}
					if (hitW >= 0) {
						curPath[li] += SCAN_STEP;
						curS[li] += s;
					}
				}
			}
			s += SCAN_STEP;
		}
		for (int li = 0; li < 8; li++) if (curW[li] >= 0) emit(li);
	}

	private void emit(int li) {
		if (nx >= SCAN_MAX) return;
		xLi[nx] = li; xW[nx] = curW[li]; xPath[nx] = curPath[li];
		xS[nx] = curS[li] / Math.max(curPath[li] / SCAN_STEP, 1.0);
		nx++;
	}
}
