package org.jlab.rec.ahdc.GlobalFit;

/**
 * Immutable configuration of the global track fit: the fit settings (propagator model, dbox hit term, ATOF term on,
 * fallback off), their packing into the primitive configuration arrays {@code cf()}/{@code ci()}, the start-grid constants and
 * finite-difference steps, and the recovery windows.
 * {@link #pythonDefault()} is the stock fit configuration; {@link #forRegime} gives the high-rate and low-rate
 * settings with the tapered wedge time pdf, the outlier pruning and the quality gate; the {@code with*} methods return
 * modified copies. The fit is the proton hypothesis only.
 */
public final class GFitConfig {

	/** Operating regime: HIGH = high-rate settings, LOW = low-rate settings, AUTO = chosen per run from the ATOF wedge occupancy by the caller. */
	public enum Regime { HIGH, LOW, AUTO }

	/** Starting points: seed only ("b0") or grid plus seed ("grid+b0"). */
	public enum Starts {
		B0(2), GRID_B0(3);
		public final int code;
		Starts(int code) { this.code = code; }
	}

	/** speed-of-light factor applied to the field scale. */
	public static final double SOL = 1.00414;
	/** grid of the start search (NG, SMAX, DS, NPL, NK, NPAR, NADD, NMISS). */
	public static final int NG = 131;
	public static final double SMAX = 129.75;
	public static final double DS = SMAX / (NG - 1);
	public static final int NPL = 6, NK = 10, NPAR = 15, NADD = 8, NMISS = 40;
	/** forward-difference steps of u0..u4 and of the kinks. */
	private static final double[] STEPS_U = {1e-3, 1e-5, 1e-6, 1e-3, 1e-5};
	public static final double STEP_KINK = 1e-5;

	// stock fit fields
	private double bz = 5.0 * SOL;
	private double beamX = -1.05, beamY = 0.0;
	private double sigZ = 13.8, sigD0 = 0.3, dz = 0.0;
	private double boxEdge = 0.3, boxEps = 0.02, dboxClip = 2.0;
	private double delta = 0.020, wMin = 1e-2;
	private double[] fMs = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
	private double tolCost = 1e-4, tolStep = 1e-3;
	private double bzHelix = 5.0 * SOL;
	private double b0Pscale = 1.0;
	/** diagnostic overrides of atofPosition() and wallUm(); null = default. */
	private Boolean atofPositionOverride = null;
	private Double wallUmOverride = null;
	private boolean zOn = true, d0On = true, prefit = true, atofOn = true, atofFallback = false;
	private int nFlip = 2, maxit = 40, npass = 4, th0Mode = 0;
	private Starts starts = Starts.GRID_B0;
	/** hit term: 1 = dbox (ci[1]). */
	private final int hitTerm = 1;
	// recovery windows and pool half-width
	private double recTLo = -60.0, recTHi = 240.0, recTotMin = 0.0, recAdcMin = 0.0, recWfMax = 6.0, recKRes = 3.0;
	private double recQ = 1.466250985505345;
	private int recRounds = 2, recPoolW = 3;
	/** hit sigma scale of recovery rows (sigma = errScale x the KF error estimate) and the drop-worst retry of the recovery. */
	private double errScale = 2.0;
	private boolean recDropWorst = true;
	/** true when ATOF bank times already have REC::Event.startTime subtracted. */
	private boolean atofTimeHasStartSub = false;
	// high-rate and low-rate settings (inactive in the stock configuration, pythonDefault(), for exact legacy parity)
	private boolean atofTaper = false, safeKfError = false, barFilterB3t = false, barVetoC4 = false, reattachAfterFit = false, irlsDpedOn = false;
	private double tWinOverride = 0.0;
	private double wedgeWinRows = AtofTerm.WIN_ROWS;
	private double irlsPullCut = 0.0, irlsWft2PullCut = 0.0, irlsDpedMin = -45.0, irlsDpedMax = 95.0;
	private int irlsNDrop = 2, irlsMinKeep = 4;
	private double cleanPullCut = 0.0, cleanResMax = 0.0, cleanDpedMin = -45.0, cleanDpedMax = 95.0, maxRmsPull = 0.0;
	private int minCleanHits = 0, minCleanHitsNoWedge = 0;
	private double promptTwin = 1.0;

	private GFitConfig() {}

	private GFitConfig copy() {
		GFitConfig c = new GFitConfig();
		c.bz = bz; c.beamX = beamX; c.beamY = beamY; c.sigZ = sigZ; c.sigD0 = sigD0; c.dz = dz;
		c.boxEdge = boxEdge; c.boxEps = boxEps; c.dboxClip = dboxClip; c.delta = delta; c.wMin = wMin;
		c.fMs = fMs.clone(); c.tolCost = tolCost; c.tolStep = tolStep; c.bzHelix = bzHelix; c.b0Pscale = b0Pscale;
		c.atofPositionOverride = atofPositionOverride; c.wallUmOverride = wallUmOverride;
		c.zOn = zOn; c.d0On = d0On; c.prefit = prefit; c.atofOn = atofOn; c.atofFallback = atofFallback;
		c.nFlip = nFlip; c.maxit = maxit; c.npass = npass; c.th0Mode = th0Mode; c.starts = starts;
		c.recTLo = recTLo; c.recTHi = recTHi; c.recTotMin = recTotMin; c.recAdcMin = recAdcMin; c.recWfMax = recWfMax;
		c.recKRes = recKRes; c.errScale = errScale; c.recDropWorst = recDropWorst; c.recQ = recQ; c.recRounds = recRounds; c.recPoolW = recPoolW;
		c.atofTimeHasStartSub = atofTimeHasStartSub;
		c.atofTaper = atofTaper; c.safeKfError = safeKfError; c.barFilterB3t = barFilterB3t; c.barVetoC4 = barVetoC4;
		c.reattachAfterFit = reattachAfterFit; c.irlsDpedOn = irlsDpedOn; c.tWinOverride = tWinOverride;
		c.wedgeWinRows = wedgeWinRows;
		c.irlsPullCut = irlsPullCut; c.irlsNDrop = irlsNDrop; c.irlsMinKeep = irlsMinKeep;
		c.irlsWft2PullCut = irlsWft2PullCut; c.irlsDpedMin = irlsDpedMin; c.irlsDpedMax = irlsDpedMax;
		c.cleanPullCut = cleanPullCut; c.cleanResMax = cleanResMax; c.cleanDpedMin = cleanDpedMin; c.cleanDpedMax = cleanDpedMax;
		c.minCleanHits = minCleanHits; c.minCleanHitsNoWedge = minCleanHitsNoWedge; c.maxRmsPull = maxRmsPull;
		c.promptTwin = promptTwin;
		return c;
	}

	/** the stock fit configuration. */
	public static GFitConfig pythonDefault() { return new GFitConfig(); }

	/** high-rate settings: dbox clip 1.0, error scale 1.5, one recovery round, tapered wedge time pdf, IRLS pruning, ATOF reattach and the clean-hit quality gate. */
	public static GFitConfig highRateDefault() {
		GFitConfig c = new GFitConfig();
		c.dboxClip = 1.0;
		c.errScale = 1.5;
		c.recRounds = 1;
		c.maxit = 80;
		c.atofTaper = true;
		c.safeKfError = true;
		c.barFilterB3t = true;
		c.barVetoC4 = true;
		c.tWinOverride = 1.3;
		c.wedgeWinRows = 6.0;
		c.irlsPullCut = 2.4;
		c.irlsNDrop = 2;
		c.irlsMinKeep = 4;
		c.irlsWft2PullCut = 2.0;
		c.irlsDpedOn = true;
		c.reattachAfterFit = true;
		c.cleanPullCut = 2.3;
		c.cleanResMax = 1.35;
		c.minCleanHits = 4;
		c.minCleanHitsNoWedge = 6;
		c.maxRmsPull = 2.5;
		c.promptTwin = 1.5;
		return c;
	}

	/** low-rate settings: no IRLS pruning, no reattach, error scale 2.0, dbox clip 2.0, two recovery rounds. */
	public static GFitConfig lowRateDefault() {
		GFitConfig c = new GFitConfig();
		c.dboxClip = 2.0;
		c.errScale = 2.0;
		c.recRounds = 2;
		c.maxit = 80;
		c.atofTaper = true;
		c.safeKfError = true;
		c.barFilterB3t = true;
		c.barVetoC4 = true;
		c.tWinOverride = 1.3;
		c.wedgeWinRows = 6.0;
		c.reattachAfterFit = false;
		c.irlsPullCut = 0.0;
		c.irlsWft2PullCut = 0.0;
		c.irlsDpedOn = false;
		c.minCleanHits = 0;
		c.minCleanHitsNoWedge = 0;
		c.maxRmsPull = 0.0;
		c.promptTwin = 1.5;
		return c;
	}

	/** {@link #lowRateDefault()} for LOW, {@link #highRateDefault()} otherwise (AUTO is resolved by the caller). */
	public static GFitConfig forRegime(Regime r) {
		return r == Regime.LOW ? lowRateDefault() : highRateDefault();
	}

	public GFitConfig withNFlip(int n) { GFitConfig c = copy(); c.nFlip = n; return c; }

	public GFitConfig withStarts(Starts s) { GFitConfig c = copy(); c.starts = s; return c; }

	/** beam position (x, y) in mm, AHDC frame: the CCDB value of the run in place of the stock default (-1.05, 0). */
	public GFitConfig withBeam(double x, double y) { GFitConfig c = copy(); c.beamX = x; c.beamY = y; return c; }

	/** electron-vertex z prior on or off (off for an event without an electron). */
	public GFitConfig withZPrior(boolean on) { GFitConfig c = copy(); c.zOn = on; return c; }

	/** whether ATOF bank times already have REC::Event.startTime subtracted (false in legacy inputs, true for ATOFEngine UseStartTime=true). */
	public GFitConfig withAtofTimeHasStartSub(boolean hasSub) { GFitConfig c = copy(); c.atofTimeHasStartSub = hasSub; return c; }

	public double bz() { return bz; }
	public double beamX() { return beamX; }
	public double beamY() { return beamY; }
	public double sigZ() { return sigZ; }
	public double sigD0() { return sigD0; }
	public double dz() { return dz; }
	public double boxEdge() { return boxEdge; }
	public double boxEps() { return boxEps; }
	public double dboxClip() { return dboxClip; }
	public double delta() { return delta; }
	public double wMin() { return wMin; }
	public double fMs(int plane) { return fMs[plane]; }
	public double tolCost() { return tolCost; }
	public double tolStep() { return tolStep; }
	public double bzHelix() { return bzHelix; }
	public double b0Pscale() { return b0Pscale; }

	/** ATOF position cost term used; a diagnostic override can switch it off. */
	public boolean atofPosition() { return atofPositionOverride != null ? atofPositionOverride : true; }

	/** Kapton wall of the propagation stack [um]: {@link MaterialStack#WALL_UM} unless overridden by {@link #withWallUm}. */
	public double wallUm() { return wallUmOverride != null ? wallUmOverride : MaterialStack.WALL_UM; }

	/** diagnostic override of {@link #atofPosition()}. */
	public GFitConfig withAtofPosition(boolean on) { GFitConfig c = copy(); c.atofPositionOverride = on; return c; }

	/** copy with the Kapton wall [um] of the propagation stack. */
	public GFitConfig withWallUm(double um) { GFitConfig c = copy(); c.wallUmOverride = um; return c; }
	public boolean zOn() { return zOn; }
	public boolean d0On() { return d0On; }
	public boolean prefit() { return prefit; }
	public boolean atofOn() { return atofOn; }
	public boolean atofFallback() { return atofFallback; }
	public int nFlip() { return nFlip; }
	public int maxit() { return maxit; }
	public int npass() { return npass; }
	public int th0Mode() { return th0Mode; }
	public Starts starts() { return starts; }
	public boolean atofTimeHasStartSub() { return atofTimeHasStartSub; }
	public boolean atofTaper() { return atofTaper; }
	public boolean safeKfError() { return safeKfError; }
	public boolean barFilterB3t() { return barFilterB3t; }
	public boolean barVetoC4() { return barVetoC4; }
	public GFitConfig withBarVetoC4(boolean on) { GFitConfig c = copy(); c.barVetoC4 = on; return c; }
	public boolean reattachAfterFit() { return reattachAfterFit; }
	public boolean irlsDpedOn() { return irlsDpedOn; }
	public double tWinOverride() { return tWinOverride; }
	/** half-width of the wedge candidate window in ATOF rows. */
	public double wedgeWinRows() { return wedgeWinRows; }
	public double irlsPullCut() { return irlsPullCut; }
	public int irlsNDrop() { return irlsNDrop; }
	public int irlsMinKeep() { return irlsMinKeep; }
	public double irlsWft2PullCut() { return irlsWft2PullCut; }
	public double irlsDpedMin() { return irlsDpedMin; }
	public double irlsDpedMax() { return irlsDpedMax; }
	public double cleanPullCut() { return cleanPullCut; }
	public double cleanResMax() { return cleanResMax; }
	public double cleanDpedMin() { return cleanDpedMin; }
	public double cleanDpedMax() { return cleanDpedMax; }
	public int minCleanHits() { return minCleanHits; }
	public int minCleanHitsNoWedge() { return minCleanHitsNoWedge; }
	public double maxRmsPull() { return maxRmsPull; }
	public double promptTwin() { return promptTwin; }
	public GFitConfig withBarFilterB3t(boolean on) { GFitConfig c = copy(); c.barFilterB3t = on; return c; }
	public GFitConfig withIrls(double pullCut, int nDrop, int minKeep, double wft2PullCut) { GFitConfig c = copy(); c.irlsPullCut = pullCut; c.irlsNDrop = nDrop; c.irlsMinKeep = minKeep; c.irlsWft2PullCut = wft2PullCut; return c; }
	public GFitConfig withReattachAfterFit(boolean on) { GFitConfig c = copy(); c.reattachAfterFit = on; return c; }
	public GFitConfig withQualityGate(double pullCut, double resMax, int minClean, int minCleanNoWedge, double maxRms) { GFitConfig c = copy(); c.cleanPullCut = pullCut; c.cleanResMax = resMax; c.minCleanHits = minClean; c.minCleanHitsNoWedge = minCleanNoWedge; c.maxRmsPull = maxRms; return c; }
	public double recTLo() { return recTLo; }
	public double recTHi() { return recTHi; }
	public double recTotMin() { return recTotMin; }
	public double recAdcMin() { return recAdcMin; }
	public double recWfMax() { return recWfMax; }
	public double recKRes() { return recKRes; }
	public double recQ() { return recQ; }
	public double errScale() { return errScale; }
	public boolean recDropWorst() { return recDropWorst; }
	public int recRounds() { return recRounds; }
	public int recPoolW() { return recPoolW; }

	/** forward-difference step of u0..u4. */
	public static double stepU(int k) { return STEPS_U[k]; }

	/** the floating-point configuration array of the fit, 24 entries. */
	public double[] cf() {
		double[] cf = new double[24];
		cf[0] = bz; cf[1] = beamX; cf[2] = beamY; cf[3] = 1.0; cf[4] = sigZ; cf[5] = sigD0; cf[6] = dz;
		cf[7] = boxEdge; cf[8] = boxEps; cf[9] = dboxClip; cf[10] = delta; cf[11] = wMin;
		System.arraycopy(fMs, 0, cf, 12, 6);
		cf[18] = tolCost; cf[19] = tolStep; cf[20] = bzHelix; cf[21] = b0Pscale;
		return cf;
	}

	/** the integer configuration array of the fit, 16 entries. */
	public int[] ci() {
		int[] ci = new int[16];
		ci[0] = 1; ci[1] = hitTerm; ci[2] = zOn ? 1 : 0; ci[3] = d0On ? 1 : 0; ci[4] = 0; ci[5] = nFlip;
		ci[6] = 0; ci[7] = 0; ci[8] = maxit; ci[9] = npass; ci[10] = th0Mode; ci[11] = prefit ? 1 : 0;
		ci[12] = starts.code; ci[13] = atofOn ? 1 : 0; ci[14] = atofFallback ? 1 : 0;
		return ci;
	}
}
