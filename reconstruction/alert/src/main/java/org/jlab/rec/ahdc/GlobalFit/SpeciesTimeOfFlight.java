package org.jlab.rec.ahdc.GlobalFit;

/**
 * Rigidity mapping and wedge time-of-flight log-likelihood of the five hypotheses at one fit. The proton fit gives the momentum p and
 * the momentum at the reference radius {@link #R_REF} (mid chamber); every other hypothesis h is started at the vertex with the
 * momentum pv[h] that reaches R_REF with the same rigidity (Newton iteration of at most 5 propagations, fallback Z_h p when it does
 * not converge to 1e-3 GeV). Under h the state of the fit (d0, phi0, z0, theta, kinks) is propagated with pv[h]; the wedge entry (or
 * mid) time of flight and the intercept give ll_tof[h] = -0.5 (C_on - C_off) of the wedge layer, C_on with the time term and the time
 * widths inflated by the flight-time error sigma_t = |t_flight| m^2 / (p^2 + m^2) sigma_p / p of the fit, C_off without time.
 *
 * <p>One instance per thread. It owns the scratch of the propagation, so it must be given a {@link GFitWorkspace} that no fit is
 * using at the same time (a workspace of its own, {@code new GFitWorkspace(0)}).
 *
 * <p>Inputs of {@link #llTof}: the fit (state {@code u}, covariance entry {@code cov[2 * NPAR + 2]} for the relative momentum error,
 * {@code status}); {@code st}, the ATOF candidates of the track attached with the proton model and the time table of the track's half
 * ({@link AtofPositionTable#withTime}, {@code ev.aTime} set), so that {@code st.par} carries P_TON = 1 and the time keys, and
 * {@code st.ct} holds time - start of every candidate; a run without calibrated ATOF time passes a state whose {@code par} has
 * P_TON = 0 (or null) and gets {@link #NO_TIME_CAL} with all ll = 0. The candidates are those of the proton attach for every
 * hypothesis.
 */
public final class SpeciesTimeOfFlight {

	/** reference radius [mm] of the rigidity mapping. */
	public static final double R_REF = 55.0;

	/** llTof status: ll valid; no calibrated ATOF time in this run (ll = 0, flag for the adapter); no bar candidate with a finite time;
	 *  the fit is not usable (status != 0 or p not positive); the proton wedge posterior without time is below 0.5 (ll = 0). */
	public static final int OK = 0, NO_TIME_CAL = 1, NO_TIME_CANDIDATE = 2, BAD_FIT = 3, NOT_USABLE = 4;

	private static final int NS = Species.values().length;
	private static final int NC = GFitWorkspace.NC;
	private static final int C_X = 1, C_Y = 2, C_P = 7;
	private static final int NEWTON = 5;
	private static final double NEWTON_TOL = 1e-3;

	private final Propagator[] prop;
	private final GFitWorkspace ws;
	private final double[] uu = new double[GFitWorkspace.NPAR];
	private final double[] x = new double[4], rec = new double[AtofTerm.NI];
	private final double[] pon = new double[AtofTerm.NP], poff = new double[AtofTerm.NP];

	/** @param prop one propagator per hypothesis, index Species.ordinal(), same field map and material stack ({@link #propagators}) */
	public SpeciesTimeOfFlight(Propagator[] prop, GFitWorkspace ws) {
		if (prop.length != NS) throw new IllegalArgumentException("one propagator per species");
		for (int i = 0; i < NS; i++)
			if (prop[i].species() != Species.values()[i]) throw new IllegalArgumentException("propagator " + i + " is not " + Species.values()[i]);
		this.prop = prop;
		this.ws = ws;
	}

	/** the five propagators of a field map and material stack, index Species.ordinal(). */
	public static Propagator[] propagators(FieldGrid f, MaterialStack s, double beamX, double beamY) {
		Propagator[] p = new Propagator[NS];
		for (Species sp : Species.values()) p[sp.ordinal()] = new Propagator(f, s, sp, beamX, beamY);
		return p;
	}

	/**
	 * momentum of hypothesis h at the reference radius when started with pVertex at the vertex from the state u (linear interpolation of the node momenta across R_REF); NaN when the track stops or never reaches R_REF.
	 */
	double momAt(Species h, double[] u, double pVertex) {
		System.arraycopy(u, 0, uu, 0, uu.length);
		uu[2] = Math.log(pVertex);
		int nn = prop[h.ordinal()].run(uu, ws);
		final double[] out = ws.out;
		final double r2 = R_REF * R_REF;
		int i = -1;
		for (int k = 0; k < nn; k++) {
			double xx = out[k * NC + C_X], yy = out[k * NC + C_Y];
			if (Math.sqrt(xx * xx + yy * yy) >= R_REF) {
				i = k;
				break;
			}
		}
		if (i <= 0) return Double.NaN;
		double ra = Math.hypot(out[(i - 1) * NC + C_X], out[(i - 1) * NC + C_Y]), rb = Math.hypot(out[i * NC + C_X], out[i * NC + C_Y]);
		double f = (R_REF - ra) / Math.max(rb - ra, 1e-9);
		return out[(i - 1) * NC + C_P] + f * (out[i * NC + C_P] - out[(i - 1) * NC + C_P]);
	}

	/**
	 * Vertex momenta of the five hypotheses with the mid-chamber rigidity of the proton fit. pv[Species.ordinal()] = momentum of the
	 * hypothesis, pv[P] = p of the fit; Z_h p when the iteration does not converge (or the fit has no rigidity at R_REF).
	 *
	 * @return false when the fit is not usable (status != 0 or p not positive): pv is then all NaN
	 */
	public boolean vertexMomenta(GFitResult fit, double[] pv) {
		for (int h = 0; h < NS; h++) pv[h] = Double.NaN;
		final double ps = fit.p();
		if (fit.status != 0 || !(ps > 0.0)) return false;
		pv[Species.P.ordinal()] = ps;
		final double rig = momAt(Species.P, fit.u, ps);
		for (Species h : Species.values()) {
			final int hi = h.ordinal();
			if (h == Species.P) continue;
			final double p0 = h.z * ps;
			if (!Double.isFinite(rig)) {
				pv[hi] = p0;
				continue;
			}
			final double tgt = h.z * rig;
			double p = p0, mm = Double.NaN;
			for (int it = 0; it < NEWTON; it++) {
				mm = momAt(h, fit.u, p);
				if (!Double.isFinite(mm)) break;
				p = p + (tgt - mm);
			}
			boolean good = Double.isFinite(mm) && Math.abs(tgt - mm) < NEWTON_TOL;
			pv[hi] = good ? p : p0;
		}
		return true;
	}

	/**
	 * Time-of-flight log-likelihood of the five hypotheses at {@code fit}. ll[Species.ordinal()] = -0.5 (C_on - C_off) of the wedge
	 * layer with the vertex momentum pv[h]; 0 for a hypothesis with a non-finite pv, a layer not reached or a failed propagation, and
	 * 0 for all when the status is not {@link #OK}. With {@code gate} the proton wedge posterior without time must reach 0.5
	 * ({@link #NOT_USABLE}); without it that check is skipped (own fit of a hypothesis, gated by the proton fit). st.par, st.atofTaper
	 * and st.tWinOverride are restored.
	 *
	 * @return the status
	 */
	public int llTof(GFitResult fit, double[] pv, AtofTerm.TrackState st, double[] ll, boolean gate) {
		for (int h = 0; h < NS; h++) ll[h] = 0.0;
		final double[] par0 = st.par;
		if (par0 == null || !(par0[AtofTerm.P_TON] > 0.5)) return NO_TIME_CAL;
		boolean any = false;
		for (int c = 0; c < st.ncand; c++)
			if (st.cbar[c] == 1 && Double.isFinite(st.ct[c])) {      // a candidate with cbar == 1 (bar) and a finite time
				any = true;
				break;
			}
		if (!any) return NO_TIME_CANDIDATE;
		final double ps = fit.p();
		if (fit.status != 0 || !(ps > 0.0)) return BAD_FIT;
		final double sigRel = Math.sqrt(Math.abs(fit.cov[2 * GFitConfig.NPAR + 2]));
		final double relsig = Double.isFinite(sigRel) ? sigRel : 0.0;
		final boolean oldTaper = st.atofTaper;
		final double oldWin = st.tWinOverride;
		st.atofTaper = false;
		st.tWinOverride = 0.0;
		boolean usable = false;
		try {
			for (Species h : Species.values()) {
				final int hi = h.ordinal();
				final double p = pv[hi];
				if (!Double.isFinite(p)) continue;
				System.arraycopy(fit.u, 0, uu, 0, uu.length);
				uu[2] = Math.log(p);
				final Propagator pr = prop[hi];
				final int nn = pr.run(uu, ws);
				Propagator.atofIntercepts(ws.out, nn, ws.regnode, ws.aux, pr.stack().rOut, rec, 0);
				final boolean zm = par0[AtofTerm.P_ZMID] > 0.5;
				x[0] = zm ? rec[18] : rec[8];
				x[1] = zm ? rec[19] : rec[9];
				final double tflight = par0[AtofTerm.P_TMODE] > 0.5 ? rec[11] : rec[10];
				x[2] = par0[AtofTerm.P_TRA] + par0[AtofTerm.P_TRB] * tflight;
				x[3] = rec[13];
				if (!(x[3] > 0)) continue;
				final double mm = h.mass;
				final double sg = Math.abs(tflight) * (mm * mm / (p * p + mm * mm)) * relsig;
				System.arraycopy(par0, 0, pon, 0, AtofTerm.NP);
				pon[AtofTerm.P_TON] = 1.0;
				pon[AtofTerm.P_TS1] = Math.sqrt(par0[AtofTerm.P_TS1] * par0[AtofTerm.P_TS1] + sg * sg);
				pon[AtofTerm.P_TS2] = Math.sqrt(par0[AtofTerm.P_TS2] * par0[AtofTerm.P_TS2] + sg * sg);
				pon[AtofTerm.P_TSL] = Math.sqrt(par0[AtofTerm.P_TSL] * par0[AtofTerm.P_TSL] + sg * sg);
				System.arraycopy(par0, 0, poff, 0, AtofTerm.NP);
				poff[AtofTerm.P_TON] = 0.0;
				poff[AtofTerm.P_TASSOC] = 0.0;
				st.par = pon;
				final double cOn = AtofTerm.layerEval(1, x, st, false);
				st.par = poff;
				final double cOff = AtofTerm.layerEval(1, x, st, false);
				ll[hi] = -0.5 * (cOn - cOff);
				if (h == Species.P) usable = st.info[0] >= 0.5;      // info of the last call (C_off)
			}
		} finally {
			st.par = par0;
			st.atofTaper = oldTaper;
			st.tWinOverride = oldWin;
		}
		if (gate && !usable) {
			for (int h = 0; h < NS; h++) ll[h] = 0.0;
			return NOT_USABLE;
		}
		return OK;
	}
}
