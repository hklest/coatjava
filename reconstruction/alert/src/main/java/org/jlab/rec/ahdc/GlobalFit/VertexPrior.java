package org.jlab.rec.ahdc.GlobalFit;

/**
 * Electron-vertex prior per electron polar-angle bin: the centre of the z prior is the electron vertex plus {@code dz} and its
 * width is {@code sigz}, both of the bin of the electron polar angle theta [deg]. Rows (theta_lo, theta_hi, dz, sigz) are
 * sorted by bin. A theta below the first edge is bin 0, a theta at or above the last edge is the last bin, and a theta
 * exactly on an edge is the bin that starts there. Immutable.
 */
public final class VertexPrior {

	private final double[] lo, hi, dz, sigz;

	/** one array per column, equal length &gt; 0, bins in increasing theta order. */
	public VertexPrior(double[] thetaLo, double[] thetaHi, double[] dz, double[] sigz) {
		int n = thetaLo.length;
		if (n == 0 || thetaHi.length != n || dz.length != n || sigz.length != n) throw new IllegalArgumentException("vertex prior columns");
		this.lo = thetaLo.clone();
		this.hi = thetaHi.clone();
		this.dz = dz.clone();
		this.sigz = sigz.clone();
	}

	public int nbin() { return lo.length; }

	/** bin of theta [deg]; -1 for NaN. */
	public int bin(double thetaDeg) {
		if (Double.isNaN(thetaDeg)) return -1;
		int n = lo.length;
		// number of edges <= theta, minus one
		int k = 0;
		for (int i = 0; i < n; i++) if (lo[i] <= thetaDeg) k++;
		if (hi[n - 1] <= thetaDeg) k++;
		return Math.min(Math.max(k - 1, 0), n - 1);
	}

	public double dz(int bin) { return dz[bin]; }
	public double sigz(int bin) { return sigz[bin]; }

	/**
	 * Applies the prior of the electron polar angle to the event: ev.ze = zElectron + dz and ev.sigZ = sigz of the bin. A NaN
	 * theta leaves ev.ze and ev.sigZ as they are (config defaults).
	 */
	public void apply(GFitEvent ev, double zElectron, double thetaDeg) {
		int b = bin(thetaDeg);
		if (b < 0) return;
		ev.ze = zElectron + dz[b];
		ev.sigZ = sigz[b];
	}
}
