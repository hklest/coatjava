package org.jlab.rec.ahdc.GlobalFit;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import org.junit.Test;

/** The gates of the start ladder (gfitLadderStuckOnly, gfitLadderMaxHits) and the refit cap (gfitSpeciesMaxRefits). */
public class GFitTimingSwitchTest {

	private static final GFitConfig CFG = GFitConfig.stockDefault().withBeam(GFitToy.BEAM_X, 0.0).withSpecies(Species.P);

	private static GFitResult fit(GFitConfig cfg, Propagator prop, CellGeometry geo, GFitTrack t) {
		GlobalTrackFitter fitter = new GlobalTrackFitter(new TrackCost(prop, geo, cfg), prop, geo, cfg);
		GFitResult out = new GFitResult(64);
		fitter.fit(t, GFitToy.emptyEvent(), GFitToy.silentAtofTable(), false, new GFitWorkspace(64), out);
		return out;
	}

	@Test
	public void gateDefaultsOff() {
		assertFalse(CFG.ladderStuckOnly());
		assertEquals(0, CFG.ladderMaxHits());
		GFitConfig g = CFG.withLadderGate(true, 5);
		assertTrue(g.ladderStuckOnly());
		assertEquals(5, g.ladderMaxHits());
		assertTrue("the gate survives withSpecies (refit configurations)", g.withSpecies(Species.HE4).ladderStuckOnly());
		assertEquals(5, g.withSpecies(Species.D).ladderMaxHits());
	}

	@Test(expected = IllegalArgumentException.class)
	public void negativeMaxHitsRejected() {
		CFG.withLadderGate(false, -1);
	}

	@Test
	public void stuckFirstConditions() {
		double[] u = new double[GFitConfig.NPAR];
		u[2] = Math.log(0.4);
		assertTrue("ended at the clamped start", GlobalTrackFitter.stuckFirst(u, Math.log(0.4), Math.log(0.3), -1e9));
		assertTrue("ended at the raw start", GlobalTrackFitter.stuckFirst(u, Math.log(0.5), Math.log(0.4), -1e9));
		assertTrue("ended at p_min", GlobalTrackFitter.stuckFirst(u, Math.log(0.5), Math.log(0.5), Math.log(0.4)));
		assertFalse("moved, inside the bounds", GlobalTrackFitter.stuckFirst(u, Math.log(0.5), Math.log(0.6), Math.log(0.2)));
		u[2] = Math.log(2.995);
		assertTrue("at the 3 GeV/c bound", GlobalTrackFitter.stuckFirst(u, Math.log(0.5), Math.log(0.6), Math.log(0.2)));
	}

	/**
	 * A gate that lets the track through gives the ungated fit bit for bit; a hit limit below the track and the stuck-only gate on a
	 * track whose first fits move run fewer fits (fewer minimizer iterations) and still find it.
	 */
	@Test
	public void gatedLadderRunsFewerFits() {
		CellGeometry geo = GFitToy.geometry();
		Propagator prop = new Propagator(GFitToy.field(-CFG.bz()), MaterialStack.standard(CFG.wallUm()), Species.P, GFitToy.BEAM_X, 0.0);
		double[] truth = GFitToy.truth();
		GFitTrack t = GFitToy.track(prop, geo, truth, 0.0, null, truth[1], 0.05, truth[4], truth[3]);
		GFitResult full = fit(CFG, prop, geo, t);
		GFitResult open = fit(CFG.withLadderGate(false, t.nHits()), prop, geo, t);
		assertArrayEquals(full.u, open.u, 0.0);
		assertEquals(full.cost, open.cost, 0.0);
		assertEquals(full.niter, open.niter);
		for (GFitConfig gated : new GFitConfig[] {CFG.withLadderGate(false, t.nHits() - 1), CFG.withLadderGate(true, 0)}) {
			GFitResult r = fit(gated, prop, geo, t);
			assertTrue(r.niter + " < " + full.niter, r.niter < full.niter);
			assertEquals(0.4, r.p(), 0.4 * 0.04);
		}
	}

	@Test
	public void capKeepsTheBestProtonFitScores() {
		final int F = SpeciesScores.FITTED, R = SpeciesScores.PRUNED, V = SpeciesScores.VETOED;
		double ninf = Double.NEGATIVE_INFINITY;
		// p, d, t, He3, He4
		int[] st = {F, F, F, F, F};
		SpeciesFit.capRefits(new double[] {-1, -3, -2, ninf, -9}, st, 2);
		assertArrayEquals("best two of d, t, He3, He4; non-finite last", new int[] {F, F, F, R, R}, st);
		st = new int[] {F, F, F, F, F};
		SpeciesFit.capRefits(new double[] {-1, -30, -2, ninf, -9}, st, 2);
		assertArrayEquals("order by score, not by index", new int[] {F, R, F, R, F}, st);
		st = new int[] {F, F, F, F, F};
		SpeciesFit.capRefits(new double[] {-1, ninf, -5, ninf, ninf}, st, 2);
		assertArrayEquals("one finite, then the lower index among non-finite", new int[] {F, F, F, R, R}, st);
		st = new int[] {F, F, R, F, V};
		SpeciesFit.capRefits(new double[] {-1, -4, -2, -4, -1}, st, 1);
		assertArrayEquals("tie to the lower index; pruned and vetoed rows untouched", new int[] {F, F, R, R, V}, st);
		st = new int[] {F, R, F, R, R};
		SpeciesFit.capRefits(new double[] {-1, -2, -3, -4, -5}, st, 2);
		assertArrayEquals("fewer survivors than the cap: unchanged", new int[] {F, R, F, R, R}, st);
	}
}
