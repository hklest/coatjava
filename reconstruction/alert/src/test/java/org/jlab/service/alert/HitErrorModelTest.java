package org.jlab.service.alert;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;

import org.jlab.analysis.physics.TestEvent;
import org.jlab.detector.base.DetectorType;
import org.jlab.io.base.DataBank;
import org.jlab.io.hipo.HipoDataEvent;
import org.jlab.rec.ahdc.Hit.Hit;
import org.jlab.rec.ahdc.Hit.HitErrorModel;
import org.jlab.utils.groups.IndexedTable;
import org.junit.Test;

/** The doca error model of the key hitErrorModel, on synthetic tables. */
public class HitErrorModelTest {

    private static final String[] PAR = {"adc_edge0", "adc_edge1", "adc_edge2", "adc_edge3", "adc_edge4",
        "const0", "const1", "const2", "const3", "const4", "slope0", "slope1", "slope2", "slope3", "slope4",
        "occ_coef", "occ_ref", "occ_off", "occ_cap", "flag_coef", "flag_dped", "sigma_min", "sigma_max",
        "tail_dped", "tail_coef", "tail_scale"};
    private static final double[] VAL = {0, 100, 200, 300, 400,
        -1.0, -1.1, -1.2, -1.3, -1.4, 0.1, 0.1, 0.1, 0.1, 0.1,
        0.5, 80, 10, 250, 0.3, 20, 0.01, 5,
        0, 0.2, 20};

    private static IndexedTable par() {
        IndexedTable t = new IndexedTable(3, String.join("/D:", PAR) + "/D");
        t.addEntry(0, 0, 0);
        for (int i = 0; i < PAR.length; i++) t.setDoubleValue(VAL[i], PAR[i], 0, 0, 0);
        return t;
    }

    private static IndexedTable pedestals() {
        IndexedTable t = new IndexedTable(3, "ped/D");
        t.addEntry(1, 11, 3);
        t.setDoubleValue(200.0, "ped", 1, 11, 3);
        return t;
    }

    private static double expected(int k, double d, int occ, boolean flag, double tail) {
        return 0.75 * Math.exp(VAL[5 + k] + 0.1 * d + 0.5 * (Math.log(Math.min(occ, 250) + 10) - Math.log(80))
                + (flag ? 0.3 : 0) + 0.2 * Math.log1p(tail / 20));
    }

    @Test
    public void sigmaOfTheTables() {
        HitErrorModel m = new HitErrorModel(par(), pedestals());
        assertEquals(expected(2, 1.0, 50, false, 0), m.sigma(-1.0, 250, 50, 11, 3, 220, 0), 1e-12);
        assertEquals("raised pedestal", expected(2, 1.0, 50, true, 0), m.sigma(1.0, 250, 50, 11, 3, 221, 0), 1e-12);
        assertEquals("wire without median", expected(4, 2.6, 250, false, 0), m.sigma(9.0, 900, 900, 11, 4, 500, 0), 1e-12);
        assertEquals("tail", expected(0, 0.0, 50, true, 30), m.sigma(0.0, 0, 50, 11, 4, 500, 30), 1e-12);
    }

    @Test
    public void missingTablesGiveNoModel() {
        assertNull(ALERTEngine.errorModel(null, pedestals(), 1));
        assertNull(ALERTEngine.errorModel(par(), null, 1));
        assertNull(ALERTEngine.errorModel(new IndexedTable(3, "ped/D"), pedestals(), 1));
        assertNotNull(ALERTEngine.errorModel(par(), pedestals(), 1));
    }

    /** the model replaces the formula error of the hit it is applied to, from the AHDC::adc and AHDC::wf rows of the hit. */
    @Test
    public void modelReplacesTheFormulaError() {
        if (System.getProperty("CLAS12DIR") == null) System.setProperty("CLAS12DIR", "../../");
        HipoDataEvent event = TestEvent.get(DetectorType.ATOF);
        event.removeBanks(event.getBankList());
        DataBank adc = event.createBank("AHDC::adc", 2);
        adc.setFloat("ped", 1, 200f);
        adc.setShort("windex", 1, (short) 0);
        DataBank wf = event.createBank("AHDC::wf", 1);
        for (String s : new String[] {"s1", "s2", "s3", "s4"}) wf.setShort(s, 0, (short) 230);
        Hit hit = new Hit(2, 1, 1, 3, 1.0, 250, 100);
        double formula = hit.getDocaVariance();
        HitErrorModel model = new HitErrorModel(par(), pedestals());
        ALERTEngine.applyErrorModel(model, new Hit(3, 1, 1, 3, 1.0, 250, 100), adc, wf); // no such row
        assertEquals(formula, hit.getDocaVariance(), 0.0);
        ALERTEngine.applyErrorModel(model, hit, adc, wf);
        assertEquals(Math.pow(expected(2, 1.0, 2, true, 30), 2), hit.getDocaVariance(), 1e-12);
        ALERTEngine.applyErrorModel(model, hit, adc, null);
        assertEquals(Math.pow(expected(2, 1.0, 2, false, 0), 2), hit.getDocaVariance(), 1e-12);
    }
}
