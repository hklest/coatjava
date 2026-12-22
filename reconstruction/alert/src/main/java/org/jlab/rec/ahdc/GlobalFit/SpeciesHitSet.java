package org.jlab.rec.ahdc.GlobalFit;

import java.util.Arrays;

/**
 * Per-track input of the species dE/dx likelihood, taken from the proton fit: the on-track hits and the crossed cells that have no
 * on-track hit. The hit geometry (path, grammage) is that of the proton fit for every hypothesis. Filled by {@code SpeciesHitBuilder},
 * read by {@code SpeciesDedxKernel}. One instance per thread; reusable, {@link #clear()} between tracks; arrays grow on demand.
 */
final class SpeciesHitSet {
	/** on-track hits (hit kind 0 of the proton fit that were kept): layer index 0..7, ADC - a_off[layer], saturation flag
	 * (wftype 1 or adc >= 3600 - ped), min(adc, 3600 - ped) - a_off, cell path [mm], gas-equivalent grammage X vertex-to-hit
	 * [g/cm2], ln G (gain of the track's cross-fit half minus its normalisation; NaN = hit not used). */
	int n;
	int[] li = new int[32];
	double[] adcCorr = new double[32], asatCorr = new double[32], path = new double[32], x = new double[32], lnG = new double[32];
	boolean[] sat = new boolean[32];
	/** crossed cells with no on-track hit and cell path >= 0.5 mm (missing cells): layer index, path [mm], grammage X, ln G of the cell. */
	int m;
	int[] cLi = new int[32];
	double[] cPath = new double[32], cX = new double[32], cLnG = new double[32];
	/** ln c of the track: ln c_run + eta(other half) * u(theta). */
	double lnc;

	void clear() { n = 0; m = 0; lnc = Double.NaN; }

	void ensureHits(int k) {
		if (k <= li.length) return;
		int c = Math.max(k, 2 * li.length);
		li = Arrays.copyOf(li, c); adcCorr = Arrays.copyOf(adcCorr, c); asatCorr = Arrays.copyOf(asatCorr, c);
		path = Arrays.copyOf(path, c); x = Arrays.copyOf(x, c); lnG = Arrays.copyOf(lnG, c); sat = Arrays.copyOf(sat, c);
	}

	void ensureCells(int k) {
		if (k <= cLi.length) return;
		int c = Math.max(k, 2 * cLi.length);
		cLi = Arrays.copyOf(cLi, c); cPath = Arrays.copyOf(cPath, c); cX = Arrays.copyOf(cX, c); cLnG = Arrays.copyOf(cLnG, c);
	}
}
