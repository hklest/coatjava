package org.jlab.service.alert;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;

import java.util.Arrays;
import org.jlab.rec.ahdc.GlobalFit.AtofPositionTable;
import org.jlab.rec.ahdc.GlobalFit.CellGeometry;
import org.jlab.rec.ahdc.GlobalFit.FieldGrid;
import org.jlab.rec.ahdc.GlobalFit.GFitConfig;
import org.jlab.rec.ahdc.GlobalFit.GFitEvent;
import org.jlab.rec.ahdc.GlobalFit.GFitTrack;
import org.jlab.rec.ahdc.GlobalFit.GFitWorkspace;
import org.jlab.rec.ahdc.GlobalFit.HitTerm;
import org.jlab.rec.ahdc.GlobalFit.MaterialStack;
import org.jlab.rec.ahdc.GlobalFit.Propagator;
import org.junit.Test;

/** gfitRescue: the pool rows taken on the seed trajectory of a track, on synthetic axial wires in a uniform field. */
public class GFitRescueTest {

    private static GFitEngineAdapter.Fits fits() {
        int[] nw = {47, 56, 56, 72, 72, 87, 87, 99};
        double[] rad = {32., 38., 42., 48., 52., 58., 62., 68.};
        int[] layoff = new int[9];
        for (int i = 0; i < 8; i++) layoff[i + 1] = layoff[i] + nw[i];
        double[] wo = new double[3 * layoff[8]], we = new double[3 * layoff[8]];
        for (int li = 0; li < 8; li++) {
            for (int w = 0; w < nw[li]; w++) {
                int g = layoff[li] + w;
                double a = 2 * Math.PI * w / nw[li];
                wo[3 * g] = we[3 * g] = rad[li] * Math.cos(a);
                wo[3 * g + 1] = we[3 * g + 1] = rad[li] * Math.sin(a);
                wo[3 * g + 2] = -188.0;
                we[3 * g + 2] = 162.5;
            }
        }
        int n = GFitEngineAdapter.FIELD_NR * GFitEngineAdapter.FIELD_NZ;
        double[] bz = new double[n];
        Arrays.fill(bz, -5.0);
        FieldGrid field = FieldGrid.fromArrays(GFitEngineAdapter.FIELD_STEP, GFitEngineAdapter.FIELD_STEP, GFitEngineAdapter.FIELD_ZMIN, 0.0,
            GFitEngineAdapter.FIELD_NR, GFitEngineAdapter.FIELD_NZ, new double[n], bz);
        return new GFitEngineAdapter.Fits(GFitConfig.highRateDefault(), new double[2], new Propagator(field, MaterialStack.standard(), 0, 0),
            CellGeometry.fromWireEnds(wo, we, layoff), AtofPositionTable.fromKeys(k -> 0.0, new double[2 * 2 * AtofPositionTable.NBAR]), true);
    }

    /** pool rows (layer, global wire, doca). */
    private static void setPool(GFitEvent ev, int[] li, int[] g, double[] doca) {
        int n = li.length;
        ev.pLi = li; ev.pG = g; ev.pDoca = doca; ev.pEv = new int[n]; ev.pAdc = new int[n]; ev.pWf = new int[n]; ev.pTime = new double[n];
        Arrays.fill(ev.pAdc, 800);
        Arrays.fill(ev.pTime, 120.0);
        for (int q = 0; q < n; q++) ev.pEv[q] = 10 + q;
    }

    @Test
    public void bestRowWithinThreeWiresAndThreeSigma() {
        GFitEngineAdapter.Fits f = fits();
        GFitEngineAdapter.Scratch s = new GFitEngineAdapter.Scratch();
        s.ensure(1);
        int lo = f.geo.layoff[2], nw = f.geo.layoff[3] - lo;
        GFitTrack t = new GFitTrack(1, new int[] {0}, new double[] {1}, new double[] {0.3}, new double[] {f.geo.half[0]}, new int[1], new int[1],
            new int[1], 0.7, 0.4, 1.45, 5.0);
        int nn = f.prop.runSeed(t.seedPhi, t.seedP, t.seedTheta, t.seedZ, s.ws);
        double[] d = new double[nw], res = new double[11];
        int star = 0;
        for (int w = 0; w < nw; w++) {
            HitTerm.pca1(s.ws.out, nn, f.geo.wo, f.geo.we, lo + w, new double[GFitWorkspace.NMAX], new double[GFitWorkspace.NMAX], res);
            d[w] = Math.abs(res[0]);
            if (d[w] < d[star]) star = w;
        }
        int[] w = {star, (star + 2) % nw, (star + 1) % nw, (star + 5) % nw};
        int[] g = {lo + w[0], lo + w[1], lo + w[2], lo + w[3]};
        GFitEvent ev = new GFitEvent();
        // row 0 is 5 mm off (beyond 3 sigma), row 3 is 5 wires away (outside the window), row 1 has the smaller residual of 1 and 2
        setPool(ev, new int[] {2, 2, 2, 2}, g, new double[] {d[w[0]] + 5.0, d[w[1]] + 0.001, d[w[2]] + 0.01, d[w[3]]});
        int[] pick = GFitEngineAdapter.rescueScan(f, ev, t, s);
        assertArrayEquals(new int[] {-1, -1, 1, -1, -1, -1, -1, -1}, pick);
        GFitTrack r = GFitEngineAdapter.rescued(t, ev, pick, f.cfg, f.geo);
        assertEquals(2, r.nHits());
        assertEquals(g[1], r.hg[1]);
        assertEquals(2, r.hcls[1]);
        assertEquals(11, r.hrow[1]);
        assertEquals(d[w[1]] + 0.001, r.hm[1], 0.0);
        assertEquals(f.geo.half[g[1]], r.hh[1], 0.0);

        // the fit of the rescued track leaves the pool as it was
        int[] layers = ev.pLi.clone(), flags = {0};
        GFitTrack[] in = {t};
        ev.ax = ev.ay = ev.az = ev.tBank = ev.tFinal = new double[0];
        ev.isBar = new boolean[0];
        ev.sector = ev.layer = ev.comp = new int[0];
        ev.pTot = ev.pPed = ev.pLet = new double[4];
        ev.pSrc = new int[4];
        GFitEngineAdapter.Row[] rows = new GFitEngineAdapter.Row[1];
        new GFitEngineAdapter(true, GFitConfig.Regime.HIGH, 2, Double.NaN, true).rescueTracks(f, in, flags, ev, false, s, rows, new boolean[] {true});
        assertArrayEquals(layers, ev.pLi);
        assertEquals(GFitEngineAdapter.FLAG_RESCUED, rows[0].flags & GFitEngineAdapter.FLAG_RESCUED);
        assertEquals(2, in[0].nHits());

        // a layer the track already has takes no row
        setPool(ev, new int[] {0}, new int[] {1}, new double[] {1.0});
        assertEquals(-1, GFitEngineAdapter.rescueScan(f, ev, t, s)[0]);
    }
}
