package org.jlab.rec.ahdc.GlobalFit;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotEquals;
import static org.junit.Assert.assertTrue;

import java.util.Arrays;

import org.jlab.utils.groups.IndexedTable;
import org.junit.Test;

/** The ATOF time term and the dE/dx term of the fit, on the synthetic track of {@link GFitToy} and hand-made constants. */
public class GFitSwitchTermsTest {

	private static final GFitConfig CFG = GFitConfig.stockDefault().withBeam(GFitToy.BEAM_X, 0.0);
	private final CellGeometry geo = GFitToy.geometry();

	private GFitTrack toyTrack(Propagator prop) {
		return GFitToy.track(prop, geo, GFitToy.truth(), 0.0, null, 0.7, 0.42, Math.toRadians(83.0), GFitToy.ZE);
	}

	private GlobalTrackFitter fitter(Propagator prop, GFitConfig cfg) {
		return new GlobalTrackFitter(new TrackCost(prop, geo, cfg), prop, geo, cfg);
	}

	/** an ATOF table with a wedge term and time keys. */
	private static AtofPositionTable wedgeTable() {
		double[] p = GFitToy.silentAtofTable().par().clone();
		p[AtofTerm.P_ETAW] = 0.9; p[AtofTerm.P_WZSIG] = 5.0; p[AtofTerm.P_TWIN] = 1.5; p[AtofTerm.P_TRB] = 1.0;
		AtofPositionTable t = GFitToy.silentAtofTable();
		return new AtofPositionTable(p, t.recalOffset(), t.recalScale());
	}

	private static AtofPositionTable timeTable() {
		return wedgeTable().withTime(new SwitchConstants.TimeKeys(new double[] {0.0, 0.3, 0.8, 0.2, 1.0, 1.0, 0.1, 0.05}));
	}

	/** one wedge row on the trajectory of the toy truth, its time {@code late} ns after the predicted one. */
	private GFitEvent wedgeEvent(Propagator prop, double late) {
		GFitWorkspace ws = new GFitWorkspace(0);
		int nn = prop.run(GFitToy.truth(), ws);
		double[] rec = new double[AtofTerm.NI];
		Propagator.atofIntercepts(ws.out, nn, ws.regnode, ws.aux, prop.stack().rOut, rec, 0);
		assertEquals("wedge reached", 1, ((int) rec[15]) & 1);
		GFitEvent ev = GFitToy.emptyEvent();
		ev.ax = new double[] {80 * Math.cos(rec[18])};
		ev.ay = new double[] {80 * Math.sin(rec[18])};
		ev.az = new double[] {rec[19]};
		ev.tBank = new double[] {0.0};
		ev.tFinal = ev.tBank;
		ev.aTime = new double[] {rec[10] + late};
		ev.isBar = new boolean[1]; ev.sector = new int[1]; ev.layer = new int[1]; ev.comp = new int[1];
		return ev;
	}

	@Test
	public void correctedWedgeTime() {
		int n = SwitchConstants.NCH;
		double[] t0 = new double[n], p50 = new double[n], dt0 = new double[n], slope = new double[n], icpt = new double[n];
		Arrays.fill(t0, 1.0); Arrays.fill(p50, 100.0); Arrays.fill(dt0, 3.0); Arrays.fill(slope, 0.5); Arrays.fill(icpt, 8.0);
		double[][] x = new double[SwitchConstants.NGROUP][SwitchConstants.NNODE], w = new double[SwitchConstants.NGROUP][SwitchConstants.NNODE];
		for (int g = 0; g < SwitchConstants.NGROUP; g++)
			for (int k = 0; k < SwitchConstants.NNODE; k++) { x[g][k] = k - 5.0; w[g][k] = 0.25 * (k - 5.0); }
		SwitchConstants.TimeChannels tc = new SwitchConstants.TimeChannels(t0, p50, new int[n], x, w, dt0, slope, icpt);
		GFitEvent ev = new GFitEvent();
		ev.ax = new double[2];
		ev.isBar = new boolean[] {false, true};
		ev.sector = new int[2]; ev.layer = new int[2]; ev.comp = new int[] {4, 10};
		ev.tBank = new double[] {20.0, 30.0};
		double tot = 200.0;
		ev.aEnergy = new double[] {tot * AtofTimeCorrection.TOT2ENERGY_WEDGE * AtofTimeCorrection.ATT, 1.0};
		AtofTimeCorrection.correct(ev, tc, 10);
		assertEquals(20.0 + 3.0 + (10 - 8) * 0.5 - 1.0 - 0.25 * Math.log(2.0), ev.aTime[0], 1e-9);
		assertEquals("bar keeps the bank time", 30.0, ev.aTime[1], 0.0);
	}

	@Test
	public void timeResidualEntersTheWedgeCostAndItsGradient() {
		AtofTerm.TrackState st = new AtofTerm.TrackState();
		st.par = timeTable().par();
		st.cbar[0] = 0; st.ct[0] = 5.2; st.ncand = 1;
		double[] x = {0.0, 0.0, 5.0, 1.0};
		AtofTerm.layerEval(1, x, st, true);
		double grad = st.Cx[2], h = 1e-5;
		x[2] = 5.0 + h;
		double up = AtofTerm.layerEval(1, x, st, false);
		x[2] = 5.0 - h;
		double down = AtofTerm.layerEval(1, x, st, false);
		assertNotEquals(0.0, grad, 1e-3);
		assertEquals((up - down) / (2 * h), grad, 1e-5);
		st.par = wedgeTable().par();
		st.ct[0] = 1.0;
		x[2] = 5.0;
		AtofTerm.layerEval(1, x, st, true);
		assertEquals("no time dependence without the term", 0.0, st.Cx[2], 0.0);
	}

	@Test
	public void timeTermInTheFit() {
		GFitConfig on = CFG.withSwitches(true, false);
		Propagator prop = GFitToy.propagator(CFG);
		GFitTrack t = toyTrack(prop);
		GFitWorkspace ws = new GFitWorkspace(t.nHits());
		GFitResult a = new GFitResult(t.nHits()), b = new GFitResult(t.nHits());
		fitter(prop, on).fit(t, wedgeEvent(prop, 0.0), timeTable(), true, ws, a);
		fitter(prop, on).fit(t, wedgeEvent(prop, 0.8), timeTable(), true, ws, b);
		assertEquals(0, a.status);
		assertTrue((a.flags & 256) != 0);
		assertTrue("a late hit pulls the momentum down", b.p() < a.p());
		assertTrue(b.cost > a.cost);

		// without the time table the switch changes nothing
		fitter(prop, CFG).fit(t, wedgeEvent(prop, 0.8), wedgeTable(), true, ws, a);
		fitter(prop, on).fit(t, wedgeEvent(prop, 0.8), wedgeTable(), true, ws, b);
		assertArrayEquals(a.u, b.u, 0.0);
		assertEquals(a.cost, b.cost, 0.0);
		assertEquals(a.flags, b.flags);
		assertEquals(0, b.flags & 256);
	}

	private static SwitchConstants.DedxConstants dedxConstants() {
		int nn = SwitchConstants.DX_NN, nbg = SwitchConstants.DX_NBG, nz = SwitchConstants.DX_NZ;
		double[] bg = new double[nbg], z = new double[nz];
		for (int k = 0; k < nbg; k++) bg[k] = 0.12 * Math.pow(1.4 / 0.12, k / (nbg - 1.0));
		for (int k = 0; k < nz; k++) z[k] = -6.0 + 0.05 * k;
		double[][][] tau = new double[2][nn][nbg], sig = new double[2][nn][nbg], pdf = new double[2][nn][nz - 1], cv = new double[2][2][3];
		for (int h = 0; h < 2; h++) {
			for (int n = 0; n < nn; n++) {
				Arrays.fill(sig[h][n], 0.1);
				for (int k = 0; k < nz - 1; k++) pdf[h][n][k] = Math.exp(-0.5 * Math.pow(z[k] + 0.025, 2)) / Math.sqrt(2 * Math.PI);
			}
			for (double[] c : cv[h]) Arrays.fill(c, 0.1);
		}
		return new SwitchConstants.DedxConstants(0.0, 1.0, 0.0, 0.0, new double[8], new double[2][10], new double[2], bg, tau, sig, z, pdf, cv);
	}

	@Test
	public void predictionRisesAsTheMomentumFalls() {
		DedxPrediction pred = new DedxPrediction(StoppingTables.proton());
		pred.compute(new double[] {0.001, 0.002, 0.003}, 3, 3, 0, dedxConstants());
		double slow = DedxPrediction.atLnp(pred.pred0, Math.log(0.3)), mid = DedxPrediction.atLnp(pred.pred0, Math.log(0.4)),
			fast = DedxPrediction.atLnp(pred.pred0, Math.log(0.55));
		assertTrue(slow > mid && mid > fast);
	}

	@Test
	public void profileMinimumNearTheTrueMomentum() {
		Propagator prop = GFitToy.propagator(CFG);
		GFitTrack t = toyTrack(prop);
		GFitWorkspace ws = new GFitWorkspace(t.nHits());
		GFitResult r = new GFitResult(t.nHits());
		fitter(prop, CFG).fit(t, GFitToy.emptyEvent(), GFitToy.silentAtofTable(), true, ws, r);
		SwitchConstants.DedxConstants c = dedxConstants();
		double[] adc = new double[t.nHits()], ped = new double[t.nHits()];
		Arrays.fill(adc, 1000.0);
		DedxHits hits = new DedxHits(prop, geo, StoppingTables.proton(), t.nHits());
		assertEquals(0, hits.compute(r, adc, ped, t.hm, c.offset, c.f3[0], c.f3Norm[0]));
		assertEquals(t.nHits(), hits.nUsed);
		for (int k = 1; k < t.nHits(); k++) assertTrue("grammage grows outwards", hits.X[k] > hits.X[k - 1]);

		int n = t.nHits();
		double truth = Math.exp(GFitToy.truth()[2]), base = 1.15 * truth;
		DedxProfile prof = new DedxProfile(StoppingTables.proton());
		prof.pred.compute(hits.X, n, n, 0, c);
		double expected = DedxPrediction.atLnp(prof.pred.pred0, Math.log(truth));
		double[] lnu = new double[n];
		Arrays.fill(lnu, expected);
		boolean[] use = new boolean[n];
		Arrays.fill(use, true);
		prof.evaluate(hits.X, lnu, use, n, base, 0.05, 0, false, 0, c);
		assertEquals(truth, Math.exp(prof.dedxLnp), 0.01 * truth);
		assertEquals(truth, prof.pDedx, 0.04 * truth);
		assertTrue(prof.sigPDedx > 0);
		prof.evaluate(hits.X, lnu, use, 2, base, 0.05, 0, false, 0, c);
		assertEquals("too few hits keep the fit", base, prof.pDedx, 0.0);
		assertEquals(DedxProfile.FLAG_FEWHITS, prof.flags);
	}

	@Test
	public void dedxStepLeavesTheFitUnchanged() {
		GFitConfig on = CFG.withSwitches(false, true);
		Propagator prop = GFitToy.propagator(CFG);
		GFitTrack t = toyTrack(prop);
		GFitWorkspace ws = new GFitWorkspace(t.nHits());
		GFitResult a = new GFitResult(t.nHits()), b = new GFitResult(t.nHits());
		fitter(prop, CFG).fit(t, GFitToy.emptyEvent(), GFitToy.silentAtofTable(), true, ws, a);
		t.hAdc = new double[t.nHits()];
		t.hPed = new double[t.nHits()];
		Arrays.fill(t.hAdc, 1000.0);
		SwitchedFit sw = new SwitchedFit(fitter(prop, on), null, prop, geo, StoppingTables.proton());
		sw.run(t, GFitToy.emptyEvent(), GFitToy.silentAtofTable(), null, true, dedxConstants(), ws, b);
		assertArrayEquals(a.u, b.u, 0.0);
		assertArrayEquals(a.cov, b.cov, 0.0);
		assertEquals(a.cost, b.cost, 0.0);
		assertTrue(Double.isNaN(a.pDedx));
		assertTrue(b.pDedx > 0);
		assertEquals(t.nHits(), b.dedxN);
	}

	@Test
	public void bothTermsFitAsTheTimeTermAlone() {
		Propagator prop = GFitToy.propagator(CFG);
		GFitTrack t = toyTrack(prop);
		GFitWorkspace ws = new GFitWorkspace(t.nHits());
		GFitResult a = new GFitResult(t.nHits()), b = new GFitResult(t.nHits());
		fitter(prop, CFG.withSwitches(true, false)).fit(t, wedgeEvent(prop, 0.4), timeTable(), true, ws, a);
		t.hAdc = new double[t.nHits()];
		t.hPed = new double[t.nHits()];
		Arrays.fill(t.hAdc, 1000.0);
		SwitchedFit sw = new SwitchedFit(fitter(prop, CFG.withSwitches(true, true)), null, prop, geo, StoppingTables.proton());
		sw.run(t, wedgeEvent(prop, 0.4), wedgeTable(), timeTable(), true, dedxConstants(), ws, b);
		assertArrayEquals(a.u, b.u, 0.0);
		assertArrayEquals(a.cov, b.cov, 0.0);
		assertEquals(a.cost, b.cost, 0.0);
		assertTrue(Double.isFinite(b.pDedx));
	}

	@Test
	public void constantsFromTables() {
		IndexedTable keys = new IndexedTable(3, "off:s1:s2:f2:mlate:slate:flate:fbg");
		keys.addEntry(0, 0, 1);
		keys.setDoubleValue(0.5, "s1", 0, 0, 1);
		IndexedTable ch = new IndexedTable(3, "t0:p50"), walk = new IndexedTable(3, "x0:x1:x2:x3:x4:x5:x6:x7:x8:x9:x10:x11:w0:w1:w2:w3:w4:w5:w6:w7:w8:w9:w10:w11");
		ch.addEntry(1, 2, 3);
		ch.setDoubleValue(3000.0, "p50", 1, 2, 3);
		IndexedTable off = new IndexedTable(4, "t0:extra1:extra2");
		CcdbConstants some = new CcdbConstants((run, name) -> name.equals(CcdbConstants.TIME_KEYS) ? keys
			: name.equals(CcdbConstants.TIME_CHANNEL) ? ch : name.equals(CcdbConstants.TIME_WALK) ? walk
			: name.equals(CcdbConstants.TIME_OFFSETS) ? off : null);
		assertEquals(0.5, some.timeKeys(1, 1).values()[1], 0.0);
		assertEquals(2, some.timeChannels(1).group[SwitchConstants.channel(1, 2, 3)]);
		try {
			some.dedx(1);
			throw new AssertionError("expected a missing table");
		} catch (CcdbConstants.MissingTableException e) {
			assertEquals(Arrays.asList(CcdbConstants.DEDX_TABLES), e.tables());
		}
	}
}
