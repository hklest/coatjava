package org.jlab.rec.ahdc.GlobalFit;

/**
 * Calibrated decision rule of the species fit, one set for all runs and targets: the three thresholds of
 * {@link SpeciesChooser#label} (Z2 minus d, Z2 minus p, d minus p, in units of log-likelihood) and the pruning window
 * {@code pruneDll} of the proton-fit scores. Immutable.
 */
public final class SpeciesRule {
	public final double tZd, tZp, tDp, pruneDll;

	/** @throws IllegalArgumentException when a value is not finite or {@code pruneDll} is negative */
	public SpeciesRule(double tZd, double tZp, double tDp, double pruneDll) {
		if (!Double.isFinite(tZd) || !Double.isFinite(tZp) || !Double.isFinite(tDp) || !Double.isFinite(pruneDll) || pruneDll < 0.0)
			throw new IllegalArgumentException("species rule: thresholds must be finite and prune_dll >= 0");
		this.tZd = tZd;
		this.tZp = tZp;
		this.tDp = tDp;
		this.pruneDll = pruneDll;
	}
}
