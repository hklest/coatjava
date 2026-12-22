package org.jlab.rec.ahdc.GlobalFit;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import org.junit.Test;

/** The range bound of the outermost hit and the fit that uses it. */
public class GFitStartLadderTest {

	private static final GFitConfig CFG = GFitConfig.stockDefault().withBeam(GFitToy.BEAM_X, 0.0).withSpecies(Species.P);

	private static Propagator propagator(Species s) {
		return new Propagator(GFitToy.field(-CFG.bz()), MaterialStack.standard(CFG.wallUm()), s, GFitToy.BEAM_X, 0.0);
	}

	@Test
	public void rangeBound() {
		Propagator p = propagator(Species.P);
		GFitWorkspace ws = new GFitWorkspace(64);
		double[] u = GFitToy.truth();
		double lo = StartBound.lnPMin(p, u, 60.0, ws);
		assertTrue("p_min " + Math.exp(lo), lo > Math.log(0.03) && lo < u[2]);
		assertTrue(StartBound.pAtR(p, u, lo, 60.0, ws) >= 0.0);
		assertTrue(StartBound.pAtR(p, u, lo - 1e-4, 60.0, ws) < 0.0);
		assertTrue(StartBound.lnPMin(p, u, 70.0, ws) > lo);
		assertTrue(StartBound.lnPMin(propagator(Species.D), u, 60.0, ws) > lo);
		assertEquals(Math.log(3.0), StartBound.lnPMin(p, u, 1000.0, ws), 0.0);
		assertTrue(LevMar.inb(u, u[2]));
		assertFalse(LevMar.inb(u, u[2] + 1e-3));
		assertTrue(LevMar.inb(u, -1e9));
	}

	/** a seed far below the range bound: the fit stays above the bound and finds the track. */
	@Test
	public void lowSeedIsRecoveredAboveTheBound() {
		CellGeometry geo = GFitToy.geometry();
		Propagator prop = propagator(Species.P);
		double[] truth = GFitToy.truth();
		GFitTrack t = GFitToy.track(prop, geo, truth, 0.0, null, truth[1], 0.05, truth[4], truth[3]);
		GlobalTrackFitter fitter = new GlobalTrackFitter(new TrackCost(prop, geo, CFG), prop, geo, CFG);
		GFitWorkspace ws = new GFitWorkspace(64);
		GFitResult out = new GFitResult(64);
		fitter.fit(t, GFitToy.emptyEvent(), GFitToy.silentAtofTable(), false, ws, out);
		assertTrue("status " + out.status, out.status == 0 || out.status == 1);
		assertEquals(0.4, out.p(), 0.4 * 0.04);
		assertEquals(0, out.flags & GFitResult.FLAG_NO_MOVE);
		assertTrue(ws.lnpLo > Math.log(0.05) && out.u[2] >= ws.lnpLo - 1e-6);
	}
}
