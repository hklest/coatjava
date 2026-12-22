package org.jlab.rec.ahdc.GlobalFit;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import java.util.HashMap;
import java.util.Map;

import org.jlab.utils.groups.IndexedTable;
import org.junit.BeforeClass;
import org.junit.Test;

/** Species likelihoods, pruning, wedge veto, decision rule and tables of gfitSpecies auto, on synthetic inputs only. */
public class GFitSpeciesLikelihoodTest {

	private static final GFitConfig CFG = GFitConfig.stockDefault().withBeam(GFitToy.BEAM_X, 0.0).withSpecies(Species.P);
	private static final SpeciesRule RULE = new SpeciesRule(1.0, 1.0, 1.0, 20.0);
	private static SpeciesDedxConstants dx;
	private static SpeciesResponse[] resp;
	private static SpeciesDedxTables[] tables;
	private static SpeciesLikelihood like;
	private static CellGeometry geo;
	private static Propagator[] props;

	@BeforeClass
	public static void build() {
		double[] aThr = new double[8];
		java.util.Arrays.fill(aThr, 30.0);
		dx = new SpeciesDedxConstants(new double[8], aThr, 0.2, 0.15, 0.95, Math.log(500.0), new double[2], new double[2],
			new double[2][SpeciesDedxConstants.NF3], 0.7);
		resp = new SpeciesResponse[SpeciesScores.NS];
		for (Species s : Species.values()) resp[s.ordinal()] = new SpeciesResponse(0.0, 1.0, 1.0, 0.0,
			s == Species.T || s == Species.HE3 ? SpeciesResponse.FLAG_SCALED : 0);
		geo = GFitToy.geometry();
		props = SpeciesTimeOfFlight.propagators(GFitToy.field(-CFG.bz()), MaterialStack.standard(CFG.wallUm()), GFitToy.BEAM_X, 0.0);
		like = new SpeciesLikelihood(dx, resp, props, geo, GFitConfig.stockDefault());
		tables = new SpeciesDedxTables[SpeciesScores.NS];
		for (Species s : Species.values()) tables[s.ordinal()] = SpeciesDedxTables.build(s, dx, resp[s.ordinal()]);
	}

	/** eight hits whose amplitude is the most probable one of hypothesis s at momentum p, times exp(dy); saturated at it when sat. */
	private static SpeciesHitSet hits(Species s, double p, double dy, boolean sat) {
		SpeciesDedxTables t = tables[s.ordinal()];
		SpeciesHitSet h = new SpeciesHitSet();
		h.ensureHits(8);
		h.lnc = dx.lnCRun;
		double tv = (Math.sqrt(p * p + s.mass * s.mass) - s.mass) * 1e3;
		for (int i = 0; i < 8; i++) {
			double x = 0.0005 + 0.0004 * i;
			double r = t.st.rangeG(StoppingTables.GAS, tv * t.mscale) / t.mscale - x;
			double e = t.st.tFromRange(StoppingTables.GAS, r * t.mscale) / t.mscale * 1e-3 + s.mass;
			double beta = Math.sqrt(e * e - s.mass * s.mass) / e;
			double ldp = Math.log(SpeciesDedxTables.dp(beta, t.gasI, SpeciesDedxTables.xi(beta, t.z2, t.zoa, 4.0)) * 1e3);
			h.li[i] = i;
			h.path[i] = 4.0;
			h.x[i] = x;
			h.lnG[i] = 0.0;
			h.sat[i] = sat;
			h.adcCorr[i] = h.asatCorr[i] = Math.exp(h.lnc + ldp - SpeciesDedxTables.LNDP_REF + SpeciesDedxTables.LNDP_REF + dy);
		}
		h.n = 8;
		return h;
	}

	private static double ll(Species s, SpeciesHitSet h, double pOfProton) {
		return SpeciesDedxKernel.llDedx(tables[s.ordinal()], h, s.z * pOfProton);
	}

	@Test
	public void likelihoodFavoursTheTrueSpecies() {
		for (Species truth : new Species[] {Species.P, Species.D, Species.HE4}) {
			SpeciesHitSet h = hits(truth, truth.z * 0.35, 0.0, false);
			for (Species s : new Species[] {Species.P, Species.D, Species.HE4})
				if (s != truth) assertTrue(truth + " vs " + s, ll(truth, h, 0.35) > ll(s, h, 0.35));
		}
		assertTrue(Double.isNaN(SpeciesDedxKernel.llDedx(tables[0], hits(Species.P, 0.35, 0.0, false), Double.NaN)));
		// a momentum at which the hypothesis stops before the last hit
		assertEquals(Double.NEGATIVE_INFINITY, SpeciesDedxKernel.llDedx(tables[4], hits(Species.P, 0.35, 0.0, false), 0.05), 0.0);
	}

	@Test
	public void saturatedHitsAreCensored() {
		SpeciesHitSet low = hits(Species.P, 0.35, 0.0, true), high = hits(Species.P, 0.35, 1.0, true);
		for (int i = 0; i < 8; i++) low.adcCorr[i] = high.adcCorr[i] = 0.0;
		assertEquals(8, SpeciesDedxKernel.nUsed(low));
		assertTrue(Double.isFinite(ll(Species.P, low, 0.35)));
		// a higher saturation threshold favours the heavier, more ionising hypothesis
		assertTrue(ll(Species.D, high, 0.35) - ll(Species.P, high, 0.35) > ll(Species.D, low, 0.35) - ll(Species.P, low, 0.35));
		low.sat[0] = false;
		assertEquals(7, SpeciesDedxKernel.nUsed(low));
	}

	@Test
	public void pruningWindowAndWedgeVeto() {
		double[] sA = {0.0, 10.0, -10.0, -10.5, Double.NEGATIVE_INFINITY};
		int[] st = new int[5];
		SpeciesChooser.prune(sA, false, 20.0, st);
		assertEquals(SpeciesScores.FITTED, st[2]);      // boundary kept
		assertEquals(SpeciesScores.PRUNED, st[3]);
		assertEquals(SpeciesScores.FITTED, st[4]);      // a non-finite score does not prune
		sA[4] = 100.0;
		SpeciesChooser.prune(sA, true, 20.0, st);
		assertEquals(SpeciesScores.VETOED, st[4]);
		assertEquals(SpeciesScores.FITTED, st[2]);      // the vetoed score does not set the best one
		assertEquals(SpeciesScores.FITTED, st[0]);
	}

	@Test
	public void thresholdRule() {
		int[] st = new int[5];
		double[] z2 = {0.0, 0.0, -50.0, -50.0, 3.0};
		assertEquals(Species.HE4.ordinal(), SpeciesChooser.label(z2, st, false, RULE));
		assertEquals(Species.P.ordinal(), SpeciesChooser.label(z2, st, true, RULE));      // wedge hit
		assertEquals(Species.D.ordinal(), SpeciesChooser.label(new double[] {0.0, 2.0, 0.0, 0.0, 3.0}, st, true, RULE));
		assertEquals(Species.P.ordinal(), SpeciesChooser.label(new double[] {0.0, 0.5, 0.0, -9.0, -9.0}, st, false, RULE));
		double inf = Double.NEGATIVE_INFINITY;
		assertEquals(-1, SpeciesChooser.label(new double[] {inf, inf, inf, inf, inf}, st, false, RULE));
		assertEquals(-1, SpeciesChooser.label(new double[] {inf, inf, 1.0, inf, inf}, st, false, RULE));
		assertTrue(Double.isNaN(SpeciesChooser.margin(z2, -1, RULE)));
		assertEquals(2.0, SpeciesChooser.chi2pid(2.0), 0.0);
		assertEquals(-99.0, SpeciesChooser.chi2pid(-1e9), 0.0);
		int[] flags = new int[5];
		assertEquals(SpeciesScores.PID_WEDGE | SpeciesScores.PID_Z2_BLOCKED, SpeciesChooser.pidStatus(z2, st, flags, true, RULE, 0));
		assertEquals(SpeciesScores.PID_NO_LABEL, SpeciesChooser.pidStatus(z2, st, flags, false, null, -1));
	}

	/** proton fit of a toy track with per-hit amplitudes, pedestals and waveform types. */
	private static final class Toy {
		final GFitEvent ev = GFitToy.emptyEvent();
		final GFitTrack t;
		final GFitResult fit = new GFitResult(64);
		final GFitWorkspace ws = new GFitWorkspace(64);

		Toy() {
			t = GFitToy.track(props[0], geo, GFitToy.truth(), 0.0, null, 0.72, 0.42, 1.5, GFitToy.ZE);
			int n = t.nHits();
			t.hAdc = new double[n];
			t.hPed = new double[n];
			ev.rWf = new int[n];
			java.util.Arrays.fill(t.hAdc, 400.0);
			java.util.Arrays.fill(t.hPed, 262.0);
			new GlobalTrackFitter(new TrackCost(props[0], geo, CFG), props[0], geo, CFG).fit(t, ev, GFitToy.silentAtofTable(), false, ws, fit);
			assertEquals(0, fit.status);
		}
	}

	@Test
	public void refitsAndLabelsAToyTrack() {
		Toy toy = new Toy();
		SpeciesScores sc = new SpeciesScores();
		int[] calls = {0};
		SpeciesFit.Refit refit = (h, o) -> {
			calls[0]++;
			if (h == Species.D) throw new IllegalStateException("toy failure");
			o.copyFrom(toy.fit);
			return true;
		};
		SpeciesRule wide = new SpeciesRule(1.0, 1.0, 1.0, 1e9);
		SpeciesFit.run(like, like.workspace(64), toy.t, toy.ev, toy.fit, 0, null, null, 0.9, wide, refit, new GFitResult(64), sc);
		assertTrue(sc.ok && sc.wedge);
		assertEquals(3, calls[0]);      // d, t, He3; He4 is vetoed
		assertEquals(SpeciesScores.FAILED, sc.status[1]);
		assertEquals(Double.NEGATIVE_INFINITY, sc.s[1], 0.0);
		assertEquals(SpeciesScores.VETOED, sc.status[4]);
		assertEquals(toy.fit.p(), sc.pv[0], 0.0);
		assertTrue(sc.pv[4] > 1.8 * sc.pv[0]);
		for (int i : new int[] {0, 2, 3, 4}) {
			assertEquals(0.0, sc.llTof[i], 0.0);      // no time calibration
			assertTrue((sc.flags[i] & SpeciesScores.FLAG_NO_TIME) != 0);
			assertTrue(Double.isFinite(sc.pv[i]));
		}
		assertEquals(toy.t.nHits(), sc.nDedx[0]);
		assertTrue((sc.flags[2] & SpeciesScores.FLAG_SCALED) != 0);
		assertTrue(sc.chosen >= 0 && (sc.flags[sc.chosen] & SpeciesScores.FLAG_CHOSEN) != 0);
		// without a rule: scored, not refitted, no label
		calls[0] = 0;
		SpeciesFit.run(like, like.workspace(64), toy.t, toy.ev, toy.fit, 0, null, null, 0.0, null, refit, new GFitResult(64), sc);
		assertEquals(0, calls[0]);
		assertEquals(-1, sc.chosen);
		assertTrue((sc.pidStatus & SpeciesScores.PID_NO_LABEL) != 0);
		// without dE/dx constants
		SpeciesLikelihood none = new SpeciesLikelihood(null, null, props, geo, GFitConfig.stockDefault());
		assertFalse(none.hasDedx());
		SpeciesFit.run(none, none.workspace(64), toy.t, toy.ev, toy.fit, 0, null, null, 0.0, RULE, refit, new GFitResult(64), sc);
		assertTrue(Double.isNaN(sc.llDedx[0]));
		assertTrue((sc.flags[0] & SpeciesScores.FLAG_NO_DEDX) != 0);
		assertEquals(-1, sc.chosen);
	}

	/** with a refit cap only the best proton-fit scores besides p are refitted, the others are pruned; a cap of 0 is the uncapped run. */
	@Test
	public void refitCapLimitsTheRefits() {
		Toy toy = new Toy();
		SpeciesRule wide = new SpeciesRule(1.0, 1.0, 1.0, 1e9);
		int[] calls = {0};
		SpeciesFit.Refit refit = (h, o) -> {
			calls[0]++;
			o.copyFrom(toy.fit);
			return true;
		};
		SpeciesScores all = new SpeciesScores(), zero = new SpeciesScores(), one = new SpeciesScores();
		SpeciesFit.run(like, like.workspace(64), toy.t, toy.ev, toy.fit, 0, null, null, 0.0, wide, refit, new GFitResult(64), all);
		assertEquals(4, calls[0]);
		calls[0] = 0;
		SpeciesFit.run(like, like.workspace(64), toy.t, toy.ev, toy.fit, 0, null, null, 0.0, wide, refit, new GFitResult(64), zero, 0);
		assertEquals(4, calls[0]);
		assertArrayEquals(all.status, zero.status);
		assertArrayEquals(all.s, zero.s, 0.0);
		assertEquals(all.chosen, zero.chosen);
		calls[0] = 0;
		SpeciesFit.run(like, like.workspace(64), toy.t, toy.ev, toy.fit, 0, null, null, 0.0, wide, refit, new GFitResult(64), one, 1);
		assertEquals(1, calls[0]);
		int fitted = 0;
		for (int i = 1; i < SpeciesScores.NS; i++) {
			if (one.status[i] != SpeciesScores.FITTED) {
				assertEquals(SpeciesScores.PRUNED, one.status[i]);
				continue;
			}
			fitted++;
			for (int j = 1; j < SpeciesScores.NS; j++) assertTrue(one.sA[i] >= one.sA[j]);
		}
		assertEquals(1, fitted);
	}

	/** a wedge row at the proton time and place gives the proton a better time likelihood than the slower deuteron. */
	@Test
	public void timeOfFlightFavoursTheHypothesisOfTheTime() {
		Toy toy = new Toy();
		SpeciesTimeOfFlight tof = new SpeciesTimeOfFlight(props, new GFitWorkspace(0));
		double[] pv = new double[5], ll = new double[5], rec = new double[AtofTerm.NI];
		assertTrue(tof.vertexMomenta(toy.fit, pv));
		assertEquals(toy.fit.p(), pv[0], 0.0);
		assertEquals(toy.fit.p(), pv[1], 0.05);      // same rigidity
		assertEquals(2.0 * toy.fit.p(), pv[4], 0.1);
		GFitWorkspace ws = new GFitWorkspace(0);
		int nn = props[0].run(toy.fit.u, ws);
		Propagator.atofIntercepts(ws.out, nn, ws.regnode, ws.aux, props[0].stack().rOut, rec, 0);
		double[] par = GFitToy.silentAtofTable().par().clone();
		par[AtofTerm.P_ETAW] = 0.9;
		par[AtofTerm.P_RHOW] = 1e-4;
		par[AtofTerm.P_TRB] = 1.0;
		par[AtofTerm.P_TS1] = par[AtofTerm.P_TS2] = par[AtofTerm.P_TSL] = 0.3;
		par[AtofTerm.P_TON] = 1.0;
		AtofTerm.TrackState st = new AtofTerm.TrackState();
		st.par = par;
		st.ncand = 2;
		st.cbar[0] = 0; st.cphi[0] = rec[18]; st.cz[0] = rec[19]; st.ct[0] = rec[11 - (par[AtofTerm.P_TMODE] > 0.5 ? 0 : 1)];
		st.cbar[1] = 1; st.cphi[1] = rec[16]; st.cz[1] = rec[17]; st.ct[1] = st.ct[0];
		assertEquals(SpeciesTimeOfFlight.OK, tof.llTof(toy.fit, pv, st, ll, true));
		assertTrue(ll[0] + " " + ll[1], ll[0] > ll[1]);
		assertTrue(st.par == par);
		st.par = null;
		assertEquals(SpeciesTimeOfFlight.NO_TIME_CAL, tof.llTof(toy.fit, pv, st, ll, true));
		assertEquals(0.0, ll[0], 0.0);
	}

	private static IndexedTable table(String columns, int rows) {
		IndexedTable t = new IndexedTable(3, columns);
		for (int i = 0; i < rows; i++) t.addEntry(0, 0, i);
		return t;
	}

	@Test
	public void ccdbTables() {
		Map<String, IndexedTable> m = new HashMap<>();
		CcdbConstants c = new CcdbConstants((run, name) -> m.get(name));
		assertNull(c.speciesDedx(1));
		assertNull(c.speciesResponse(1));
		assertNull(c.speciesRule(1));
		String d = "lnc_run:eta:lnG_norm";
		for (int i = 0; i < 12; i++) d += ":f" + i;
		String f = "w_thr:sig_inst:eps0:doca_median";
		for (int i = 0; i < 8; i++) f += ":a_thr" + i + ":a_off" + i;
		IndexedTable dedx = table(d, 2), floor = table(f, 1), res = table("pid/I:a:b:s:L0:flag/I", 5), rule = table("t_zd:t_zp:t_dp:prune_dll", 1);
		dedx.setDoubleValue(6.0, "lnc_run", 0, 0, 0);
		dedx.setDoubleValue(0.5, "f11", 0, 0, 1);
		floor.setDoubleValue(3.0, "a_off7", 0, 0, 0);
		rule.setDoubleValue(4.0, "prune_dll", 0, 0, 0);
		for (Species s : Species.values()) res.setIntValue(s.pid, "pid", 0, 0, s.ordinal());
		m.put(CcdbConstants.SPECIES_DEDX, dedx);
		assertNull(c.speciesDedx(1));      // floor table missing
		m.put(CcdbConstants.SPECIES_FLOOR, floor);
		m.put(CcdbConstants.SPECIES_RESPONSE, res);
		m.put(CcdbConstants.SPECIES_RULE, rule);
		SpeciesDedxConstants k = c.speciesDedx(1);
		assertEquals(6.0, k.lnCRun, 0.0);
		assertEquals(0.5, k.f3[1][11], 0.0);
		assertEquals(3.0, k.aOff[7], 0.0);
		assertEquals(5, c.speciesResponse(1).length);
		assertEquals(4.0, c.speciesRule(1).pruneDll, 0.0);
		res.setIntValue(1, "pid", 0, 0, 4);
		assertNull(c.speciesResponse(1));
	}
}
