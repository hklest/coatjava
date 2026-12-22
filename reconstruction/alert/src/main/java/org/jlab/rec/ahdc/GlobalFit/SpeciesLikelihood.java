package org.jlab.rec.ahdc.GlobalFit;

import java.util.Arrays;

/**
 * Per-hypothesis dE/dx and time-of-flight log-likelihoods of a track, first at the proton fit with no refit, then at the own fit of a
 * hypothesis. Built once per run from the run constants (immutable, thread-safe: the five dE/dx tables are built in the constructor);
 * each thread owns a {@link Workspace}. The rigidity mapping and the time term are {@link SpeciesTimeOfFlight}, the hit set
 * {@link SpeciesHitBuilder}, the per-hit model {@link SpeciesDedxKernel}.
 *
 * <p>The dE/dx hit geometry (path, grammage) is that of the proton fit. The time term needs the corrected wedge times of the event and
 * the time table of the track's half (null: no calibrated time, ll_tof 0 with {@link SpeciesScores#FLAG_NO_TIME}). Rows whose response
 * is not calibrated carry {@link SpeciesScores#FLAG_SCALED}.
 */
public final class SpeciesLikelihood {
	private final SpeciesDedxConstants dx;
	private final SpeciesResponse[] resp;
	private final SpeciesDedxTables[] tables;
	private final Propagator[] props;
	private final CellGeometry geo;
	private final StoppingTables stp;
	private final GFitConfig cfg;

	/**
	 * @param dx run constants of the dE/dx likelihood, null when the run has none (ll_dedx then NaN with flag 8)
	 * @param resp response per hypothesis (index Species.ordinal()), null with dx null
	 * @param props the five hypotheses' propagators of the run ({@link SpeciesTimeOfFlight#propagators})
	 * @param cfg configuration of the time attach (the attach reads this configuration)
	 */
	public SpeciesLikelihood(SpeciesDedxConstants dx, SpeciesResponse[] resp, Propagator[] props, CellGeometry geo, GFitConfig cfg) {
		boolean have = dx != null && resp != null && Double.isFinite(dx.docaMedian);
		this.dx = have ? dx : null;
		this.resp = have ? resp : null;
		this.props = props;
		this.geo = geo;
		this.cfg = cfg;
		this.stp = StoppingTables.proton();
		if (have) {
			tables = new SpeciesDedxTables[SpeciesScores.NS];
			for (Species s : Species.values()) tables[s.ordinal()] = SpeciesDedxTables.build(s, dx, resp[s.ordinal()]);
		} else tables = null;
	}

	/** true when dE/dx likelihoods are computed (constants and responses present). */
	public boolean hasDedx() { return dx != null; }

	/** per-thread scratch. */
	public final class Workspace {
		final SpeciesHitBuilder builder;
		final SpeciesHitSet hits = new SpeciesHitSet();
		final SpeciesTimeOfFlight tof = new SpeciesTimeOfFlight(props, new GFitWorkspace(0));
		final GFitWorkspace wsAttach = new GFitWorkspace(0);
		final AtofTerm.TrackState st = new AtofTerm.TrackState();
		final double[] pv = new double[SpeciesScores.NS], ll = new double[SpeciesScores.NS];
		/** per-hit inputs aligned to the fit's hit list (see buildHits). */
		double[] va = new double[0], vp = new double[0], vd = new double[0];
		int[] vr = new int[0], sk = new int[0];
		final int cap;
		/** from the last score(): the dE/dx hit set of the scored fit was built (w.hits valid), and the llTof status of that call. */
		boolean dedxBuilt;
		int tofStatus = SpeciesTimeOfFlight.NO_TIME_CAL;
		final double[] pvOwn = new double[SpeciesScores.NS];

		Workspace(int maxHits) {
			cap = maxHits;
			builder = new SpeciesHitBuilder(props[Species.P.ordinal()], geo, stp, maxHits);
		}
	}

	public Workspace workspace(int maxHits) { return new Workspace(maxHits); }

	/** capacity (largest hit list) the workspace was built for. */
	public static int capacity(Workspace w) { return w.cap; }

	/**
	 * Hit set of the fitted hit list: the inputs of the original track {@code t} (ADC, pedestal, doca, event row) are mapped to the index of the
	 * fit's hit list by event row, because the fit may hold recovered hits (appended, not in t) or a pruned copy of the hit list (compacted
	 * indices). A hit of r whose row is not a hit of t (a recovered hit) is left out (kind marked -1 for the call, restored) and its cell counts as crossed without a hit, since the hit table is that of the fit without recovery. Hit rows are unique in a track.
	 */
	private boolean buildHits(Workspace w, GFitTrack t, GFitEvent ev, GFitResult r, int half) {
		final int nh = r.nh;
		if (t.hAdc == null || t.hPed == null) return false;
		if (w.va.length < nh) {
			w.va = new double[nh]; w.vp = new double[nh]; w.vd = new double[nh]; w.vr = new int[nh]; w.sk = new int[nh];
		}
		double[] va = w.va, vp = w.vp, vd = w.vd;
		int[] vr = w.vr, sk = w.sk;
		for (int k = 0; k < nh; k++) {
			sk[k] = r.hitKind[k];
			int row = r.hitRow[k], j = -1;
			for (int q = 0; q < t.hrow.length; q++) if (t.hrow[q] == row) { j = q; break; }
			if (r.hitKind[k] == 0 && j >= 0) {
				va[k] = t.hAdc[j]; vp[k] = t.hPed[j]; vd[k] = t.hm[j]; vr[k] = row;
			} else {
				va[k] = 0.0; vp[k] = 0.0; vd[k] = 0.0; vr[k] = Math.max(row, 0);
				if (r.hitKind[k] == 0) r.hitKind[k] = -1;
			}
		}
		GFitTrack tv = new GFitTrack(t.trackid, new int[nh], vd, new double[nh], new double[nh], new int[nh], new int[nh], Arrays.copyOf(vr, nh),
			t.seedPhi, t.seedP, t.seedTheta, t.seedZ);
		tv.hAdc = Arrays.copyOf(va, nh);
		tv.hPed = Arrays.copyOf(vp, nh);
		try {
			return w.builder.build(r, tv, ev, half, dx, dx.docaMedian, w.hits) == SpeciesHitBuilder.OK;
		} finally {
			for (int k = 0; k < nh; k++) r.hitKind[k] = sk[k];
		}
	}

	/**
	 * Scores the proton fit {@code r} (track {@code t}, event {@code ev}, {@code half} = tag parity) into {@code out}.
	 * {@code timeTab}: the time table of the half (AtofPositionTable.withTime) and {@code aTimeCorr} the corrected ATOF times of the event
	 * (AtofTimeCorrection), both null when the run has no calibrated time. {@code ev.aTime} is swapped for {@code aTimeCorr} during the call and restored.
	 */
	public void score(Workspace w, GFitTrack t, GFitEvent ev, GFitResult r, int half, AtofPositionTable timeTab,
			double[] aTimeCorr, SpeciesScores out) {
		out.clear();
		w.dedxBuilt = false;
		w.tofStatus = SpeciesTimeOfFlight.NO_TIME_CAL;
		if (r.status != 0 || !w.tof.vertexMomenta(r, w.pv)) return;
		out.ok = true;
		System.arraycopy(w.pv, 0, out.pv, 0, SpeciesScores.NS);
		for (Species h : Species.values()) {
			int i = h.ordinal();
			if (resp != null && (resp[i].flags & SpeciesResponse.FLAG_SCALED) != 0) out.flags[i] |= SpeciesScores.FLAG_SCALED;
			else if (resp == null && (h == Species.T || h == Species.HE3)) out.flags[i] |= SpeciesScores.FLAG_SCALED;
		}
		// dE/dx
		boolean dedx = dx != null && buildHits(w, t, ev, r, half);
		w.dedxBuilt = dedx;
		if (dedx) {
			int n = SpeciesDedxKernel.nUsed(w.hits);
			for (int i = 0; i < SpeciesScores.NS; i++) {
				out.llDedx[i] = SpeciesDedxKernel.llDedx(tables[i], w.hits, w.pv[i]);
				out.nDedx[i] = n;
			}
		} else {
			for (int i = 0; i < SpeciesScores.NS; i++) out.flags[i] |= SpeciesScores.FLAG_NO_DEDX;
		}
		// time of flight
		int status = SpeciesTimeOfFlight.NO_TIME_CAL;
		if (timeTab != null && aTimeCorr != null) {
			double[] saved = ev.aTime;
			ev.aTime = aTimeCorr;
			try {
				AtofTerm.attach(t, ev, timeTab.par(), timeTab.recalOffset(), timeTab.recalScale(), false, props[Species.P.ordinal()], cfg, w.wsAttach, w.st);
				status = w.tof.llTof(r, w.pv, w.st, w.ll, true);
			} finally {
				ev.aTime = saved;
			}
		}
		w.tofStatus = status;
		if (status == SpeciesTimeOfFlight.OK) System.arraycopy(w.ll, 0, out.llTof, 0, SpeciesScores.NS);
		else for (int i = 0; i < SpeciesScores.NS; i++) out.flags[i] |= SpeciesScores.FLAG_NO_TIME;
	}

	/**
	 * Own-fit scoring of hypothesis {@code h}: {@code fit} is the fit of the track under h, {@code out} the scores of the proton fit
	 * of the same track, filled by {@link #score} with {@code w} immediately before (its hit set and time attach are those of the proton
	 * fit). Sets out.pv[h] = p of the fit; out.llDedx[h] / nDedx[h] = the dE/dx likelihood of the proton-fit hit geometry at that momentum (NaN
	 * and 0 when the proton fit had no hit set); out.llTof[h] = the wedge time term at the fit of h, evaluated only when the proton-fit time
	 * status was OK (the gate is that of the proton fit), else 0. Flags of the row are not touched.
	 */
	public void scoreOwn(Workspace w, Species h, GFitResult fit, SpeciesScores out) {
		final int i = h.ordinal();
		final double p = fit.p();
		out.pv[i] = p;
		if (w.dedxBuilt) {
			out.llDedx[i] = SpeciesDedxKernel.llDedx(tables[i], w.hits, p);
			out.nDedx[i] = SpeciesDedxKernel.nUsed(w.hits);
		} else {
			out.llDedx[i] = Double.NaN;
			out.nDedx[i] = 0;
		}
		out.llTof[i] = 0.0;
		if (w.tofStatus == SpeciesTimeOfFlight.OK) {
			Arrays.fill(w.pvOwn, Double.NaN);
			w.pvOwn[i] = p;
			if (w.tof.llTof(fit, w.pvOwn, w.st, w.ll, false) == SpeciesTimeOfFlight.OK) out.llTof[i] = w.ll[i];
		}
	}
}
