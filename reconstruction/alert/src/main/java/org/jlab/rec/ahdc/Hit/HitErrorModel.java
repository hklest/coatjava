package org.jlab.rec.ahdc.Hit;

import org.jlab.utils.groups.IndexedTable;

/**
 * Doca error of an AHDC hit, parametrised in data:
 * <pre>sigma[mm] = 0.75 * clamp(exp(const[k] + slope[k]*|d| + occ_coef*(ln(min(occ, occ_cap) + occ_off) - ln(occ_ref))
 *                          + flag_coef*flag + tail_coef*ln(1 + tail/tail_scale)), sigma_min, sigma_max)</pre>
 * k is the ADC class (lower edges adc_edge0..4), d the distance [mm], occ the number of AHDC::adc rows of the event, tail the
 * excess [ADC counts] of the pre-pulse samples over the pedestal. flag is 1 when the pedestal exceeds the median of the wire by
 * more than flag_dped, or tail exceeds tail_dped (flag_dped if tail_dped is not positive). The parameters are row (0, 0, 0) of
 * {@link #TABLE}, the medians the column ped of {@link #PED_TABLE} (sector, superlayer*10 + layer, wire). Immutable.
 */
public final class HitErrorModel {

    public static final String TABLE = "/calibration/alert/ahdc/kf_errmodel";
    public static final String PED_TABLE = "/calibration/alert/ahdc/kf_median_pedestal";

    /** factor on the error given by the table parameters. */
    private static final double SCALE = 0.75;
    private static final int CLASSES = 5;

    private final double[] edges = new double[CLASSES], cst = new double[CLASSES], slope = new double[CLASSES];
    private final double occCoef, occRef, occOff, occCap, flagCoef, flagDped, sigmaMin, sigmaMax, tailDped, tailCoef, tailScale;
    private final IndexedTable pedestals;

    public HitErrorModel(IndexedTable par, IndexedTable pedestals) {
        for (int i = 0; i < CLASSES; i++) {
            edges[i] = par.getDoubleValue("adc_edge" + i, 0, 0, 0);
            cst[i] = par.getDoubleValue("const" + i, 0, 0, 0);
            slope[i] = par.getDoubleValue("slope" + i, 0, 0, 0);
        }
        occCoef = par.getDoubleValue("occ_coef", 0, 0, 0);
        occRef = par.getDoubleValue("occ_ref", 0, 0, 0);
        occOff = par.getDoubleValue("occ_off", 0, 0, 0);
        occCap = par.getDoubleValue("occ_cap", 0, 0, 0);
        flagCoef = par.getDoubleValue("flag_coef", 0, 0, 0);
        flagDped = par.getDoubleValue("flag_dped", 0, 0, 0);
        sigmaMin = par.getDoubleValue("sigma_min", 0, 0, 0);
        sigmaMax = par.getDoubleValue("sigma_max", 0, 0, 0);
        tailDped = par.getDoubleValue("tail_dped", 0, 0, 0);
        tailCoef = par.getDoubleValue("tail_coef", 0, 0, 0);
        tailScale = par.getDoubleValue("tail_scale", 0, 0, 0);
        this.pedestals = pedestals;
    }

    /**
     * @param doca      distance of the hit, mm
     * @param adc       ADC of the hit without gain correction
     * @param occupancy AHDC::adc rows of the event
     * @param layer     superlayer*10 + layer
     * @param wire      wire id
     * @param ped       pedestal of the hit
     * @param tail      pre-pulse excess over the pedestal, 0 if unknown
     * @return the doca error, mm
     */
    public double sigma(double doca, double adc, int occupancy, int layer, int wire, double ped, double tail) {
        double d = Double.isFinite(doca) ? Math.min(Math.abs(doca), 2.6) : 0.0;
        double a = Double.isFinite(adc) ? Math.max(adc, 0.0) : 0.0;
        int k = 0;
        while (k + 1 < CLASSES && a >= edges[k + 1]) k++;
        boolean raised = pedestals.hasEntry(1, layer, wire) && ped - pedestals.getDoubleValue("ped", 1, layer, wire) > flagDped;
        boolean flag = raised || tail > (tailDped > 0.0 ? tailDped : flagDped);
        double tailTerm = tailCoef != 0.0 && tail > 0.0 ? tailCoef * Math.log1p(tail / Math.max(tailScale, 1e-3)) : 0.0;
        double ls = cst[k] + slope[k] * d
                + occCoef * (Math.log(Math.min(occupancy, occCap) + occOff) - Math.log(occRef))
                + (flag ? flagCoef : 0)
                + tailTerm;
        return SCALE * Math.max(sigmaMin, Math.min(sigmaMax, Math.exp(ls)));
    }
}
