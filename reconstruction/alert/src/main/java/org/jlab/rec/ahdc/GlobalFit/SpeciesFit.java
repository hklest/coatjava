package org.jlab.rec.ahdc.GlobalFit;

import java.util.Arrays;

/**
 * Species fit of one track: scores the proton fit, prunes, refits each surviving hypothesis once, re-scores it at its own fit and
 * labels the track ({@link SpeciesChooser}). Static; the caller owns one {@link SpeciesLikelihood.Workspace} and one scratch
 * {@link GFitResult} per thread, nothing here is shared.
 */
public final class SpeciesFit {
	private SpeciesFit() {}

	/** Fits the track under hypothesis {@code h} into {@code out} (cleared by the caller); true when out.status == 0. */
	public interface Refit {
		boolean fit(Species h, GFitResult out);
	}

	/**
	 * Posterior hit probability of the wedge layer at the fitted state of the proton fit (AtofTerm.associate, out[2]); NaN when pfit.status != 0.
	 * {@code ws.atof} must hold the proton fit's ATOF attach state: call this right after the proton fit. {@code rec} has length >= {@link AtofTerm#NI},
	 * {@code assoc} length >= 4.
	 */
	public static double wedgePosterior(GFitResult pfit, Propagator protonProp, GFitWorkspace ws, double[] rec, double[] assoc) {
		if (pfit.status != 0) return Double.NaN;
		AtofTerm.associate(pfit.u, protonProp, ws, ws.atof, rec, assoc);
		return assoc[2];
	}

	/**
	 * Keeps at most {@code max} hypotheses other than p FITTED, ranked by the proton-fit score sA (finite before non-finite, ties to the
	 * lower index); the other FITTED ones become PRUNED. p and VETOED rows are untouched.
	 */
	static void capRefits(double[] sA, int[] status, int max) {
		final int p = Species.P.ordinal();
		boolean[] kept = new boolean[SpeciesScores.NS];
		int nKept = 0;
		while (true) {
			int best = -1;
			for (int i = 0; i < SpeciesScores.NS; i++) {
				if (i == p || kept[i] || status[i] != SpeciesScores.FITTED) continue;
				if (best < 0 || Double.isFinite(sA[i]) && (!Double.isFinite(sA[best]) || sA[i] > sA[best])) best = i;
			}
			if (best < 0) return;
			if (nKept < max) {
				kept[best] = true;
				nKept++;
			} else status[best] = SpeciesScores.PRUNED;
		}
	}

	private static void setFailed(SpeciesScores out, int i) {
		out.status[i] = SpeciesScores.FAILED;
		out.pv[i] = Double.NaN;
		out.llDedx[i] = Double.NaN;
		out.llTof[i] = 0.0;
		out.nDedx[i] = 0;
		Arrays.fill(out.u[i], Double.NaN);
		out.cost[i] = Double.NaN;
		out.nHits[i] = 0;
	}

	private static void setOwn(SpeciesScores out, int i, GFitResult f) {
		System.arraycopy(f.u, 0, out.u[i], 0, 5);
		out.cost[i] = f.cost;
		out.nHits[i] = f.nh;
	}

	/**
	 * Scores the proton fit {@code pfit} of track {@code t} (as {@link SpeciesLikelihood#score}), then, when the scoring
	 * worked and a {@code rule} and {@code refit} are given, prunes with rule.pruneDll, refits every FITTED hypothesis other than p with
	 * {@code refit} into {@code scratch} (an exception or status != 0 marks the row FAILED), re-scores it at its own fit
	 * ({@link SpeciesLikelihood#scoreOwn}) and labels the track. Without rule or refit (or when the scoring failed) pv, llDedx, llTof, nDedx and
	 * flags are exactly those of score(), no label (pidStatus no-label bit). {@code wedgePost} is {@link #wedgePosterior}; above
	 * {@link SpeciesChooser#WEDGE_POST} He4 is vetoed.
	 */
	public static void run(SpeciesLikelihood like, SpeciesLikelihood.Workspace w, GFitTrack t, GFitEvent ev, GFitResult pfit, int half,
			AtofPositionTable timeTab, double[] aTimeCorr, double wedgePost, SpeciesRule rule, Refit refit, GFitResult scratch, SpeciesScores out) {
		run(like, w, t, ev, pfit, half, timeTab, aTimeCorr, wedgePost, rule, refit, scratch, out, 0);
	}

	/**
	 * As above; {@code maxRefits} &gt; 0 (YAML gfitSpeciesMaxRefits, 0 = off) refits at most that many hypotheses other than p: of those
	 * the window leaves FITTED, the ones with the largest proton-fit scores ({@link #capRefits}); the others become PRUNED.
	 */
	public static void run(SpeciesLikelihood like, SpeciesLikelihood.Workspace w, GFitTrack t, GFitEvent ev, GFitResult pfit, int half,
			AtofPositionTable timeTab, double[] aTimeCorr, double wedgePost, SpeciesRule rule, Refit refit, GFitResult scratch, SpeciesScores out,
			int maxRefits) {
		like.score(w, t, ev, pfit, half, timeTab, aTimeCorr, out);
		out.wedge = wedgePost > SpeciesChooser.WEDGE_POST;
		final int p = Species.P.ordinal();
		if (!out.ok) {
			out.pidStatus = SpeciesChooser.pidStatus(out.s, out.status, out.flags, out.wedge, null, -1);
			return;
		}
		Arrays.fill(out.status, SpeciesScores.PRUNED);
		out.status[p] = SpeciesScores.FITTED;
		for (int i = 0; i < SpeciesScores.NS; i++) out.sA[i] = out.s[i] = SpeciesChooser.combined(out, i);
		setOwn(out, p, pfit);
		if (rule == null || refit == null) {
			out.pidStatus = SpeciesChooser.pidStatus(out.s, out.status, out.flags, out.wedge, null, -1);
			return;
		}
		SpeciesChooser.prune(out.sA, out.wedge, rule.pruneDll, out.status);
		if (maxRefits > 0) capRefits(out.sA, out.status, maxRefits);
		for (Species h : Species.values()) {
			final int i = h.ordinal();
			if (i == p || out.status[i] != SpeciesScores.FITTED) continue;
			scratch.clear();
			boolean ok;
			try {
				ok = refit.fit(h, scratch) && scratch.status == 0;
			} catch (RuntimeException e) {
				ok = false;
			}
			if (ok) {
				like.scoreOwn(w, h, scratch, out);
				setOwn(out, i, scratch);
			} else setFailed(out, i);
		}
		for (int i = 0; i < SpeciesScores.NS; i++) {
			if (out.status[i] == SpeciesScores.FITTED) out.s[i] = SpeciesChooser.combined(out, i);
			else if (out.status[i] == SpeciesScores.FAILED) out.s[i] = Double.NEGATIVE_INFINITY;
			else out.s[i] = out.sA[i];
		}
		SpeciesChooser.decide(out, rule);
	}
}
