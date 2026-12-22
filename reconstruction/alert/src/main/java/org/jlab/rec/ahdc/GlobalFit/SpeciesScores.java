package org.jlab.rec.ahdc.GlobalFit;

import java.util.Arrays;

/**
 * Per-track result of the species scoring: for each hypothesis (index {@link Species#ordinal()}) the vertex momentum that has the
 * rigidity of the proton fit, the dE/dx and time-of-flight log-likelihoods, the number of dE/dx hits, the row flags of
 * AHDC::gspecies and the decision. Mutable and reusable per thread; {@link #clear()} before each track.
 */
public final class SpeciesScores {
	public static final int NS = 5;
	/** AHDC::gspecies flag bits (bit 1, chosen, is set on the chosen row by {@link SpeciesChooser#decide}). */
	public static final int FLAG_CHOSEN = 1, FLAG_NO_TIME = 2, FLAG_SCALED = 4, FLAG_NO_DEDX = 8;

	/** false when the fit failed or no vertex momentum could be derived: all other fields are then NaN / 0. */
	public boolean ok;
	/** vertex momentum [GeV] of each hypothesis, ll_dedx, ll_tof, hits used by the dE/dx likelihood, row flags. */
	public final double[] pv = new double[NS], llDedx = new double[NS], llTof = new double[NS];
	public final int[] nDedx = new int[NS], flags = new int[NS];

	/** per-hypothesis status of the decision ({@link SpeciesFit#run}): fitted under the hypothesis, pruned by the score window, vetoed by a wedge hit, fit failed. */
	public static final int FITTED = 0, PRUNED = 1, VETOED = 2, FAILED = 3;
	/** pidStatus bits: no time of flight in the call, no dE/dx, wedge hit (He4 vetoed), Z2 test passed but the call was blocked, best score is a scaled hypothesis,
	 *  Z2 call with s[He3] >= s[He4], no label. */
	public static final int PID_NO_TIME = 1, PID_NO_DEDX = 2, PID_WEDGE = 4, PID_Z2_BLOCKED = 8, PID_SCALED_BEST = 16, PID_HE3_LIKE = 32, PID_NO_LABEL = 64;

	/** status of each hypothesis (FITTED ... FAILED); after clear() all FAILED. */
	public final int[] status = new int[NS];
	/** combined score at the proton fit (llDedx + llTof) and the score the decision used (own fit for FITTED rows, proton fit for PRUNED / VETOED, -inf for FAILED). */
	public final double[] sA = new double[NS], s = new double[NS];
	/** own-fit kinematics of the FITTED rows (u[h] = d0, phi0, ln p, z0, theta as GFitResult.u[0..4]; the P row is the proton fit), cost and number of hits of the fit; NaN / 0 otherwise. */
	public final double[][] u = new double[NS][5];
	public final double[] cost = new double[NS];
	public final int[] nHits = new int[NS];
	/** the wedge-layer posterior of the proton fit exceeds {@link SpeciesChooser#WEDGE_POST} (He4 vetoed). */
	public boolean wedge;
	/** chosen hypothesis (Species ordinal, -1 none), signed margin of the calibrated decision (NaN when none), pidStatus bits. */
	public int chosen = -1;
	public double chi2pid = Double.NaN;
	public int pidStatus;

	public SpeciesScores() { clear(); }

	public void clear() {
		ok = false;
		Arrays.fill(pv, Double.NaN);
		Arrays.fill(llDedx, Double.NaN);
		Arrays.fill(llTof, 0.0);
		Arrays.fill(nDedx, 0);
		Arrays.fill(flags, 0);
		Arrays.fill(status, FAILED);
		Arrays.fill(sA, Double.NaN);
		Arrays.fill(s, Double.NaN);
		for (double[] r : u) Arrays.fill(r, Double.NaN);
		Arrays.fill(cost, Double.NaN);
		Arrays.fill(nHits, 0);
		wedge = false;
		chosen = -1;
		chi2pid = Double.NaN;
		pidStatus = 0;
	}
}
