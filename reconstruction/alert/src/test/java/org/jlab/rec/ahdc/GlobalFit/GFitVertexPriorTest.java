package org.jlab.rec.ahdc.GlobalFit;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import org.jlab.utils.groups.IndexedTable;
import org.junit.Test;

/** The vertex prior per electron polar-angle bin, its CCDB table and its width in the fit cost. */
public class GFitVertexPriorTest {

	private static final VertexPrior PRIOR = new VertexPrior(new double[] {10, 20}, new double[] {20, 30}, new double[] {1, -2},
		new double[] {5, 7});

	@Test
	public void binsAtTheEdges() {
		assertEquals(0, PRIOR.bin(0));
		assertEquals(0, PRIOR.bin(10));
		assertEquals(0, PRIOR.bin(Math.nextDown(20.0)));
		assertEquals(1, PRIOR.bin(20));
		assertEquals(1, PRIOR.bin(30));
		assertEquals(1, PRIOR.bin(90));
		assertEquals(-1, PRIOR.bin(Double.NaN));
	}

	@Test
	public void applySetsCentreAndWidth() {
		GFitEvent ev = GFitToy.emptyEvent();
		PRIOR.apply(ev, 3.0, Double.NaN);
		assertEquals(GFitToy.ZE, ev.ze, 0.0);
		assertTrue(Double.isNaN(ev.sigZ));
		PRIOR.apply(ev, 3.0, 25.0);
		assertEquals(1.0, ev.ze, 0.0);
		assertEquals(7.0, ev.sigZ, 0.0);
	}

	@Test
	public void readsTheTableAndAcceptsNone() {
		assertNull(new CcdbConstants((run, name) -> null).vertexPrior(1));
		IndexedTable t = new IndexedTable(3, "theta_lo:theta_hi:dz:sigz");
		for (int b = 0; b < 2; b++) {
			t.addEntry(0, 0, b);
			t.setDoubleValue(10.0 + 10 * b, "theta_lo", 0, 0, b);
			t.setDoubleValue(20.0 + 10 * b, "theta_hi", 0, 0, b);
			t.setDoubleValue(1.0 + b, "dz", 0, 0, b);
			t.setDoubleValue(5.0 + b, "sigz", 0, 0, b);
		}
		VertexPrior v = new CcdbConstants((run, name) -> CcdbConstants.VERTEX_PRIOR.equals(name) ? t : null).vertexPrior(1);
		assertEquals(2, v.nbin());
		assertEquals(2.0, v.dz(1), 0.0);
		assertEquals(6.0, v.sigz(1), 0.0);
	}

	@Test
	public void eventWidthEntersTheZPrior() {
		GFitConfig cfg = GFitConfig.stockDefault();
		CellGeometry geo = GFitToy.geometry();
		Propagator prop = GFitToy.propagator(cfg);
		TrackCost tc = new TrackCost(prop, geo, cfg);
		GFitWorkspace ws = new GFitWorkspace(8);
		double[] u = GFitToy.truth(), th0 = new double[GFitWorkspace.NPL];
		tc.cost(u, 1, 5, false, GFitToy.ZE - 4.0, th0, ws);
		assertEquals(Math.pow(4.0 / cfg.sigZ(), 2), ws.fZ, 1e-12);
		ws.sigZ = 8.0;
		tc.cost(u, 1, 5, false, GFitToy.ZE - 4.0, th0, ws);
		assertEquals(0.25, ws.fZ, 1e-12);
	}
}
