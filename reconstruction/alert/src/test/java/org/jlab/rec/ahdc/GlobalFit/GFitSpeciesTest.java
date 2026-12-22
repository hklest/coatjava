package org.jlab.rec.ahdc.GlobalFit;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertTrue;

import org.junit.Test;

/** Particle hypotheses: stopping tables, propagation, configuration, the charge-2 ATOF table and fits of toy tracks. */
public class GFitSpeciesTest {

	private static final GFitConfig CFG = GFitConfig.stockDefault().withBeam(GFitToy.BEAM_X, 0.0);

	/** the field of the toy is that of the proton; {@link GFitConfig#withSpecies} scales the helix field by Z. */
	private static Propagator propagator(Species s, double wallUm) {
		return new Propagator(GFitToy.field(-CFG.bz()), MaterialStack.standard(wallUm), s, GFitToy.BEAM_X, 0.0);
	}

	@Test
	public void labels() {
		assertSame(Species.HE3, Species.fromLabel(" he3 "));
		assertSame(Species.HE4, Species.fromLabel("He4"));
		assertSame(Species.D, Species.fromLabel("D"));
		for (String bad : new String[] {null, "", "off", "auto", "alpha"}) assertNull(bad, Species.fromLabel(bad));
		assertEquals(1.0, Species.P.tsc, 0.0);
		assertEquals(1.0, Species.HE4.tsc, 0.0);
	}

	/** NIST ASTAR values, and the alpha stopping power at high energy is Z^2 = 4 times the proton one at the same velocity. */
	@Test
	public void stoppingTables() {
		assertSame(StoppingTables.proton(), StoppingTables.forFamily(Species.Family.PSTAR));
		StoppingTables a = StoppingTables.forFamily(Species.Family.ASTAR), p = StoppingTables.proton();
		assertEquals(954.4, a.stop(StoppingTables.HE, 5.0), 1e-3 * 954.4);
		assertEquals(2440.0, a.stop(StoppingTables.H2, 4.5), 1e-3 * 2440.0);
		assertEquals(4.0, a.stop(StoppingTables.HE, 200.0) / p.stop(StoppingTables.HE, 200.0 * Species.P.mass / Species.HE4.mass), 0.08);
	}

	@Test
	public void protonHypothesisIsTheProtonPropagation() {
		Propagator plain = GFitToy.propagator(CFG), p = propagator(Species.P, MaterialStack.WALL_UM);
		GFitWorkspace a = new GFitWorkspace(0), b = new GFitWorkspace(0);
		double[] u = GFitToy.truth();
		u[2] = Math.log(0.25);
		int n = plain.run(u, a);
		assertEquals(n, p.run(u, b));
		assertArrayEquals(a.out, b.out, 0.0);
		assertArrayEquals(a.theta0, b.theta0, 0.0);
		assertEquals(CFG.bz(), CFG.withSpecies(Species.P).bz(), 0.0);
		assertEquals(CFG.bzHelix(), CFG.withSpecies(Species.P).bzHelix(), 0.0);
	}

	/** kinetic energy [MeV] lost up to r = 70 mm at rigidity 0.4 GeV. */
	private static double loss(Species s) {
		double[] u = GFitToy.truth();
		u[2] = Math.log(0.4 * s.z);
		GFitWorkspace ws = new GFitWorkspace(0);
		int nn = propagator(s, MaterialStack.WALL_UM).run(u, ws);
		int last = 0;
		for (int i = 0; i < nn && Math.hypot(ws.out[i * GFitWorkspace.NC + 1], ws.out[i * GFitWorkspace.NC + 2]) <= 70.0; i++) last = i;
		double p0 = ws.out[7], p1 = ws.out[last * GFitWorkspace.NC + 7];
		return 1e3 * (Math.sqrt(p0 * p0 + s.mass * s.mass) - Math.sqrt(p1 * p1 + s.mass * s.mass));
	}

	@Test
	public void heavierAndDoublyChargedLoseMore() {
		double p = loss(Species.P), d = loss(Species.D), a = loss(Species.HE4);
		assertTrue(p + " " + d + " " + a, p > 0.0 && d > 1.5 * p && a > 3.0 * d);
	}

	@Test
	public void configuration() {
		GFitConfig a = CFG.withSpecies(Species.HE4);
		assertEquals(2.0 * CFG.bz(), a.bz(), 0.0);
		assertEquals(CFG.bzHelix(), a.withSpecies(Species.D).bzHelix(), 0.0);
		assertTrue(a.speciesOn() && !CFG.speciesOn());
		assertEquals(MaterialStack.WALL_UM, CFG.wallUm(), 0.0);
		assertEquals(MaterialStack.WALL_UM_SPECIES, a.wallUm(), 0.0);
		assertEquals(58.0, CFG.withWallUm(58.0).withSpecies(Species.P).wallUm(), 0.0);
		assertEquals(58.0, a.withWallUm(58.0).withBeam(0.0, 0.0).wallUm(), 0.0);
	}

	@Test
	public void heliumTableHasFlatZAndGeometricReach() {
		AtofPositionTable stock = GFitToy.silentAtofTable().withForceW(false), he = stock.helium();
		double[] s = stock.par(), h = he.par();
		assertEquals(1.0, h[AtofTerm.P_FORCEW], 0.0);
		assertEquals(1000.0, h[AtofTerm.P_WZLEN], 0.0);
		assertEquals(1000.0, h[AtofTerm.P_BZS1], 0.0);
		assertEquals(1000.0, h[AtofTerm.P_BZS2], 0.0);
		assertEquals(s[AtofTerm.P_RHOW] * s[AtofTerm.P_WZLEN] / 1000.0, h[AtofTerm.P_RHOW], 1e-15);
		assertEquals(s[AtofTerm.P_RHOB] * 1e-3, h[AtofTerm.P_RHOB], 1e-15);
		assertEquals(s[AtofTerm.P_BPSIG], h[AtofTerm.P_BPSIG], 0.0);
		assertEquals(s[AtofTerm.P_WPSIG], h[AtofTerm.P_WPSIG], 0.0);
		assertEquals(0.0, s[AtofTerm.P_FORCEW], 0.0);
	}

	/** noiseless toy hits of a d and a He4 track of rigidity 0.4 GeV are recovered by the fit of that hypothesis. */
	@Test
	public void fitRecoversToyDeuteronAndAlpha() {
		CellGeometry geo = GFitToy.geometry();
		for (Species s : new Species[] {Species.D, Species.HE4}) {
			GFitConfig cfg = CFG.withSpecies(s);
			Propagator prop = propagator(s, cfg.wallUm());
			double[] truth = GFitToy.truth();
			truth[2] = Math.log(0.4 * s.z);
			GFitTrack t = GFitToy.track(prop, geo, truth, 0.0, null, truth[1] + 0.03, 0.46, truth[4] + 0.05, truth[3]);
			assertTrue("hits " + t.nHits(), t.nHits() >= 5);
			GlobalTrackFitter fitter = new GlobalTrackFitter(new TrackCost(prop, geo, cfg), prop, geo, cfg);
			GFitResult out = new GFitResult(64);
			AtofPositionTable tab = s.z >= 2 ? GFitToy.silentAtofTable().helium() : GFitToy.silentAtofTable();
			fitter.fit(t, GFitToy.emptyEvent(), tab, false, new GFitWorkspace(64), out);
			assertTrue(s + " status " + out.status, out.status == 0 || out.status == 1);
			assertEquals(s.label, 0.4 * s.z, out.p(), 0.4 * s.z * 0.04);
			assertEquals(s.label, truth[4], out.u[4], 0.03);
			assertEquals(s.label, truth[3], out.u[3], 3.0);
		}
	}

	@Test(expected = IllegalArgumentException.class)
	public void fitterRejectsMismatchedPropagator() {
		CellGeometry geo = GFitToy.geometry();
		Propagator prop = GFitToy.propagator(CFG);
		GFitConfig cfg = CFG.withSpecies(Species.D);
		new GlobalTrackFitter(new TrackCost(prop, geo, cfg), prop, geo, cfg);
	}
}
