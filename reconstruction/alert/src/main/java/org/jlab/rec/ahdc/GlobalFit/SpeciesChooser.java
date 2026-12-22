package org.jlab.rec.ahdc.GlobalFit;

/**
 * Pruning and default label of the species fit; pure static functions, no state. Classes p, d and Z2 (marked on the He4 row): Z2 when
 * Z2-minus-d and Z2-minus-p both exceed their thresholds, else d when d-minus-p exceeds its threshold, else p; a wedge hit or a He4
 * that was not fitted sends a Z2 call to the d / p test. Z2 = log(exp(s[He3]) + exp(s[He4])). The scores are log-likelihoods, NaN
 * counted as -inf.
 */
public final class SpeciesChooser {
	private SpeciesChooser() {}

	/** wedge-layer posterior above which the track has a wedge hit (He4 vetoed). */
	public static final double WEDGE_POST = 0.5;

	private static final double CLAMP = 99.0;
	private static final int P = Species.P.ordinal(), D = Species.D.ordinal(), HE3 = Species.HE3.ordinal(), HE4 = Species.HE4.ordinal();

	/** combined log-likelihood of hypothesis i (dE/dx plus wedge time); NaN becomes -infinity. */
	static double combined(SpeciesScores sc, int i) {
		double v = sc.llDedx[i] + sc.llTof[i];
		return Double.isNaN(v) ? Double.NEGATIVE_INFINITY : v;
	}

	/**
	 * Selection of the hypotheses to refit from the proton-fit scores sA: p is always FITTED; He4 is VETOED when {@code wedge}; best = the largest finite sA of the
	 * non-vetoed hypotheses; a hypothesis is PRUNED only when its sA is finite and below best - pruneDll (boundary inclusive: kept), else FITTED.
	 * A non-finite proton-fit score does not prune: a -infinity at the momentum mapped from the proton fit is an artefact of the mapping (own fits of
	 * such tracks are finite); when no score is finite every non-vetoed hypothesis is FITTED.
	 */
	public static void prune(double[] sA, boolean wedge, double pruneDll, int[] status) {
		double best = Double.NEGATIVE_INFINITY;
		for (int i = 0; i < SpeciesScores.NS; i++) {
			if (i == HE4 && wedge) continue;
			if (Double.isFinite(sA[i]) && sA[i] > best) best = sA[i];
		}
		for (int i = 0; i < SpeciesScores.NS; i++) {
			if (i == P) status[i] = SpeciesScores.FITTED;
			else if (i == HE4 && wedge) status[i] = SpeciesScores.VETOED;
			else status[i] = Double.isFinite(sA[i]) && sA[i] < best - pruneDll ? SpeciesScores.PRUNED : SpeciesScores.FITTED;
		}
	}

	/** log(exp(a) + exp(b)); -infinity for two -infinity . */
	static double lse(double a, double b) {
		double m = Math.max(a, b);
		if (m == Double.NEGATIVE_INFINITY) return m;
		return m + Math.log(Math.exp(a - m) + Math.exp(b - m));
	}

	private static double z2(double[] s) { return lse(s[HE3], s[HE4]); }

	/** Z2 test of the rule (NaN compares false). */
	static boolean testZ2(double[] s, SpeciesRule r) {
		double z = z2(s);
		return z - s[D] > r.tZd && z - s[P] > r.tZp;
	}

	private static boolean z2Called(double[] s, int[] status, boolean wedge, SpeciesRule r) {
		return testZ2(s, r) && !wedge && status[HE4] == SpeciesScores.FITTED;
	}

	/** chosen hypothesis (Species ordinal; Z2 gives He4, never t or He3), -1 when no score is finite or p is chosen with a non-finite score. */
	public static int label(double[] s, int[] status, boolean wedge, SpeciesRule r) {
		boolean any = false;
		for (double v : s) any |= Double.isFinite(v);
		if (!any) return -1;
		// a He4 call needs a finite z2 and a fitted He4 row (its own score may be -inf when He3 carries z2: status bit 32), a D call a finite s[D];
		// a P call without a finite s[P] gets no label
		if (z2Called(s, status, wedge, r)) return HE4;
		int c = s[D] - s[P] > r.tDp ? D : P;
		return c == P && !Double.isFinite(s[P]) ? -1 : c;
	}

	/** signed margin L of the calibrated decision of {@code chosen} (positive: the call is inside its region); NaN when chosen is -1. */
	public static double margin(double[] s, int chosen, SpeciesRule r) {
		if (chosen < 0) return Double.NaN;
		double z = z2(s);
		double mZ2 = Math.min(z - s[D] - r.tZd, z - s[P] - r.tZp);
		if (Double.isNaN(mZ2)) mZ2 = Double.NEGATIVE_INFINITY;
		double dm = s[D] - s[P] - r.tDp;
		if (Double.isNaN(dm)) dm = Double.NEGATIVE_INFINITY;
		if (chosen == HE4) return mZ2;
		if (chosen == D) return Math.min(dm, -mZ2);
		return Math.min(-dm, -mZ2);
	}

	/** signum(L) sqrt(2 |L|) clamped to [-99, 99]; NaN for NaN. */
	public static double chi2pid(double margin) {
		if (Double.isNaN(margin)) return Double.NaN;
		return Math.max(-CLAMP, Math.min(CLAMP, Math.signum(margin) * Math.sqrt(2.0 * Math.abs(margin))));
	}

	/** pidStatus bits ({@link SpeciesScores#PID_NO_TIME} ...) of the decision {@code chosen}; flags are the row flags (of the chosen row, of p when none). */
	public static int pidStatus(double[] s, int[] status, int[] flags, boolean wedge, SpeciesRule r, int chosen) {
		int b = 0;
		int row = chosen >= 0 ? chosen : P;
		if ((flags[row] & SpeciesScores.FLAG_NO_TIME) != 0) b |= SpeciesScores.PID_NO_TIME;
		if ((flags[row] & SpeciesScores.FLAG_NO_DEDX) != 0) b |= SpeciesScores.PID_NO_DEDX;
		if (wedge) b |= SpeciesScores.PID_WEDGE;
		boolean z2 = r != null && testZ2(s, r);
		if (z2 && (wedge || status[HE4] != SpeciesScores.FITTED)) b |= SpeciesScores.PID_Z2_BLOCKED;
		int best = -1;
		for (int i = 0; i < SpeciesScores.NS; i++) if (Double.isFinite(s[i]) && (best < 0 || s[i] > s[best])) best = i;
		if (best >= 0 && (flags[best] & SpeciesScores.FLAG_SCALED) != 0) b |= SpeciesScores.PID_SCALED_BEST;
		if (chosen == HE4 && s[HE3] >= s[HE4]) b |= SpeciesScores.PID_HE3_LIKE;
		if (chosen < 0) b |= SpeciesScores.PID_NO_LABEL;
		return b;
	}

	/**
	 * Decision from out.s, out.status, out.wedge: sets chosen, chi2pid and pidStatus, and FLAG_CHOSEN on the chosen row.
	 * Needs a rule; with none the track is not labelled (pidStatus no-label bit).
	 */
	public static void decide(SpeciesScores out, SpeciesRule r) {
		out.chosen = -1;
		out.chi2pid = Double.NaN;
		if (r == null) {
			out.pidStatus = pidStatus(out.s, out.status, out.flags, out.wedge, null, -1);
			return;
		}
		int c = label(out.s, out.status, out.wedge, r);
		out.chosen = c;
		out.chi2pid = chi2pid(margin(out.s, c, r));
		if (c >= 0) out.flags[c] |= SpeciesScores.FLAG_CHOSEN;
		out.pidStatus = pidStatus(out.s, out.status, out.flags, out.wedge, r, c);
	}
}
