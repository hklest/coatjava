package org.jlab.rec.ahdc.GlobalFit;

/**
 * Run constants of the species dE/dx likelihood: ADC offsets by layer, the time-over-threshold floor (a_thr by layer, w_thr), the
 * instrumental width, the detection efficiency eps0, ln c_run and the polar-angle term eta, and the gain coefficients with their
 * normalisation lnG_norm. Per-half arrays are indexed by the half of the coefficient set: the set fitted on half h is applied to the
 * tracks of half 1 - h. Immutable; arrays are shared, callers must not modify them. Built from CCDB by {@code CcdbConstants.speciesDedx}.
 */
public final class SpeciesDedxConstants {
	public static final int NLAYER = 8, NF3 = 12;
	/** reference polar angle of the eta term, u = ln(sin(theta) / sin(TH_REF)). */
	public static final double TH_REF = Math.toRadians(75.0);
	/** ADC offsets and floor amplitudes by layer index (0..7, layers 11 21 22 31 32 41 42 51). */
	public final double[] aOff, aThr;
	public final double wThr, sigInst, eps0, lnCRun;
	/** eta[h] and lnGNorm[h], f3[h][12] of the coefficient set fitted on half h (order: gain_21 .. gain_51, doca_per_mm, ped_per_50, path_exp, z_per_100mm, z2_per_100mm2). */
	public final double[] eta, lnGNorm;
	public final double[][] f3;
	/** median doca [mm] of the on-track hits of the run's calibration table (the doca term of the gain of missing cells); NaN = not given. */
	public final double docaMedian;

	public SpeciesDedxConstants(double[] aOff, double[] aThr, double wThr, double sigInst, double eps0, double lnCRun, double[] eta, double[] lnGNorm, double[][] f3, double docaMedian) {
		if (aOff.length != NLAYER || aThr.length != NLAYER || eta.length != 2 || lnGNorm.length != 2 || f3.length != 2 || f3[0].length != NF3 || f3[1].length != NF3)
			throw new IllegalArgumentException("species dedx constants: bad array length");
		this.aOff = aOff; this.aThr = aThr; this.wThr = wThr; this.sigInst = sigInst; this.eps0 = eps0; this.lnCRun = lnCRun;
		this.docaMedian = docaMedian;
		this.eta = eta; this.lnGNorm = lnGNorm; this.f3 = f3;
	}

	/** ln a_thr by layer: ln(max(a_thr, 1)). */
	public double lnAthr(int li) { return Math.log(Math.max(aThr[li], 1.0)); }
}
