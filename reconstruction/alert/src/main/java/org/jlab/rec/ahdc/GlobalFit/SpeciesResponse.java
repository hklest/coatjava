package org.jlab.rec.ahdc.GlobalFit;

/**
 * Chamber response of one hypothesis (ln A - ln c_trk = L0 + a + b (ln D - L0), y axis stretched by s), from the database table
 * gfit_species_response. A row flagged {@link #FLAG_SCALED} is not calibrated on data (t, He3). Immutable.
 */
public final class SpeciesResponse {
	/** flag bit: the row is not calibrated on data (t, He3). */
	public static final int FLAG_SCALED = 4;
	public final double a, b, s, l0;
	public final int flags;

	public SpeciesResponse(double a, double b, double s, double l0, int flags) {
		this.a = a; this.b = b; this.s = s; this.l0 = l0; this.flags = flags;
	}

	/** the kernel shift a + (b - 1) (LNDP_REF - L0). */
	public double kernelShift(double lndpRef) { return a + (b - 1.0) * (lndpRef - l0); }
}
