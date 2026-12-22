package org.jlab.rec.ahdc.GlobalFit;

/**
 * Inputs shared by the tracks of one event: electron vertex ze, start time, the ATOF rows, the AHDC wires of
 * the event and the recovery pool (rows with trackid &lt; 0). A plain holder: the engine adapter fills the public fields once.
 */
public final class GFitEvent {
	/** electron vertex z [mm]. */
	public double ze;
	/** width of the z prior of this event [mm] (vertex prior bin); NaN = the config value. */
	public double sigZ = Double.NaN;
	/** half 0/1 of the event (event number parity): row of the half-indexed constants of the time and dE/dx terms. */
	public int half;
	/** start time [ns]. */
	public double startTime;
	/** true when {@link #tBank}/{@link #tFinal} already have REC::Event.startTime subtracted (ATOF engine key UseStartTime); {@link #startTime} is kept for the recovery pool. */
	public boolean atofTimeHasStartSub;

	/** ATOF rows: position, bar flag, sector, layer, component, bank time, final time. */
	public double[] ax, ay, az, tBank, tFinal;
	public boolean[] isBar;
	/** ATOF energy per row (ATOF::hits.energy); when not null, a bar row with a non-finite or non-positive energy is no candidate. */
	public double[] aEnergy;
	/** corrected ATOF time per row ({@link AtofTimeCorrection}); null unless the time term is on. */
	public double[] aTime;
	/** corrected ATOF time per row for the species time of flight (gfitSpecies auto), null without calibrated time. */
	public double[] aTimeSp;
	public int[] sector, layer, comp;

	/** global wire index of every AHDC row of the event, in row order. */
	public int[] eg;

	/** recovery pool: row in event, wire, layer index, time, doca, source (0 stock, 1 derived), let, tot, adc, wf, ped. */
	public int[] pEv, pG, pLi, pSrc, pAdc, pWf;
	public double[] pTime, pDoca, pLet, pTot, pPed;

	/**
	 * raw AHDC::adc rows of the event, in row order (same length as {@link #eg}): layer index 0-7 in the order of
	 * CellGeometry.layoff, wire index within the layer, leading edge [ns], ToT, ADC, waveform type, pedestal.
	 * Input of RecoveryPool.fromRawRows; null when the event carries no raw rows.
	 */
	public int[] rLi, rWire, rAdc, rWf;
	public double[] rLet, rTot, rPed;

	public int nAtof() { return ax == null ? 0 : ax.length; }

	public int nPool() { return pG == null ? 0 : pG.length; }
}
