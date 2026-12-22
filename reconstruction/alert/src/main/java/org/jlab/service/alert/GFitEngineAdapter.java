package org.jlab.service.alert;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.atomic.AtomicLong;
import java.util.logging.Level;
import java.util.logging.Logger;

import org.jlab.clas.swimtools.Swim;
import org.jlab.rec.alert.AlertTier1;
import org.jlab.clas.swimtools.Swimmer;
import org.jlab.geom.detector.alert.AHDC.AlertDCDetector;
import org.jlab.geom.detector.alert.AHDC.AlertDCLayer;
import org.jlab.geom.prim.Line3D;
import org.jlab.io.base.DataBank;
import org.jlab.io.base.DataEvent;
import org.jlab.rec.ahdc.GlobalFit.AtofPositionTable;
import org.jlab.rec.ahdc.GlobalFit.AtofTerm;
import org.jlab.rec.ahdc.GlobalFit.AtofTimeCorrection;
import org.jlab.rec.ahdc.GlobalFit.CcdbConstants;
import org.jlab.rec.ahdc.GlobalFit.CellGeometry;
import org.jlab.rec.ahdc.GlobalFit.FieldGrid;
import org.jlab.rec.ahdc.GlobalFit.GFitConfig;
import org.jlab.rec.ahdc.GlobalFit.GFitConstants;
import org.jlab.rec.ahdc.GlobalFit.GFitEvent;
import org.jlab.rec.ahdc.GlobalFit.GFitResult;
import org.jlab.rec.ahdc.GlobalFit.GFitTrack;
import org.jlab.rec.ahdc.GlobalFit.GFitWorkspace;
import org.jlab.rec.ahdc.GlobalFit.GlobalTrackFitter;
import org.jlab.rec.ahdc.GlobalFit.HelixModel;
import org.jlab.rec.ahdc.GlobalFit.HitRecovery;
import org.jlab.rec.ahdc.GlobalFit.MaterialStack;
import org.jlab.rec.ahdc.GlobalFit.Propagator;
import org.jlab.rec.ahdc.GlobalFit.RecoveryPool;
import org.jlab.rec.ahdc.GlobalFit.Species;
import org.jlab.rec.ahdc.GlobalFit.SpeciesDedxConstants;
import org.jlab.rec.ahdc.GlobalFit.SpeciesFit;
import org.jlab.rec.ahdc.GlobalFit.SpeciesLikelihood;
import org.jlab.rec.ahdc.GlobalFit.SpeciesResponse;
import org.jlab.rec.ahdc.GlobalFit.SpeciesRule;
import org.jlab.rec.ahdc.GlobalFit.SpeciesScores;
import org.jlab.rec.ahdc.GlobalFit.SpeciesTimeOfFlight;
import org.jlab.rec.ahdc.GlobalFit.StoppingTables;
import org.jlab.rec.ahdc.GlobalFit.SwitchConstants;
import org.jlab.rec.ahdc.GlobalFit.SwitchedFit;
import org.jlab.rec.ahdc.GlobalFit.TrackCost;
import org.jlab.rec.ahdc.GlobalFit.VertexPrior;
import org.jlab.rec.ahdc.Hit.Hit;
import org.jlab.rec.ahdc.Hit.HitReader;
import org.jlab.rec.alert.Track.Track;
import org.jlab.service.atof.ATOFEngine;
import org.jlab.utils.groups.IndexedTable;

/**
 * Engine side of the global track fit (package org.jlab.rec.ahdc.GlobalFit): builds the fit inputs of one event from the
 * engine's objects and banks, runs the fit (and the hit recovery) for every Kalman-filter track and fills AHDC::gtrack.
 * Constructed by ALERTEngine only when the {@code gfit} key is on.
 * <p>
 * Inputs: the hits of a track are its hits after the second Kalman pass, in AHDC::adc row order, with the AHDC::hits doca
 * and time, sigma = the error scale of the configuration times the Kalman-filter error of the row's raw AHDC::adc ADC;
 * the seed is the AHDC::kftrack state, or the AHDC::track helix fit where that is not finite (flag 128); the electron vertex
 * is the first pid-11 row of REC::Particle (none, or one in the Forward Tagger, whose vz is not measured: z prior off, flag 64); the start time is REC::Event startTime (a value
 * &le; 0 counts as none); the ATOF rows are ATOF::hits with their bank times. The recovery pool is every AHDC::adc row on
 * no track and not masked by the channel status, converted with {@link HitReader#calibratedTime} and {@link HitReader#timeToDistance}.
 * The fit is for protons only unless {@code gfitSpecies} is set, with the energy loss of a hydrogen gas target.
 * <p>
 * Per run: field grid sampled from the solenoid map as MAGFIELDS configured it, at the position of the AHDC in the map, and the
 * magnitude and sign of the helix-model field from it, wire geometry from the engine's detector,
 * beam position and ATOF tables from CCDB. The tables come through a {@link CcdbConstants.TableSource}. The beam position (and,
 * with recovery, the AHDC time tables) are in the official CCDB and are required by the engine through
 * {@code requireConstants} ({@link #officialTables()}). The two ATOF tables and the ALERT beam offset ({@link #NEW_TABLES}) do not exist in the official
 * CCDB and are optional: the engine must not require them (the ConstantsManager would halt the whole ALERT engine for a missing
 * one), so the source it passes reads them through a tolerant loader that returns null for a missing table; see
 * {@link CcdbConstants} for the values used then.
 * The fit runs either way; a missing beam table skips it for the run (no AHDC::gtrack bank), logged once.
 * <p>
 * Optional terms, both off by default: with the time term the per-half time tables (gfit_time_keys) and the corrected wedge
 * times of {@link AtofTimeCorrection} (ATOF::hits time and energy, time_offsets, gfit_time_channel, gfit_time_walk); with the
 * dE/dx term the per-hit AHDC::adc ADC and ped and the gfit_dedx* constants. Their gfit_* tables are in {@link #NEW_TABLES}; a
 * term with a missing table is off for the run, with one WARNING, and the fit is otherwise unchanged.
 * <p>
 * With a forced hypothesis (YAML gfitSpecies) every fit uses it; for charge 2 the ATOF table is
 * {@link AtofPositionTable#helium}. The optional gfit_vertex_prior table (also in {@link #NEW_TABLES}, read only then) shifts and
 * widens the z prior per electron polar-angle bin; without it the configured prior is kept, with one WARNING per run. The time
 * term uses the flight time of the hypothesis with constants calibrated on protons; the dE/dx term keeps its proton model.
 * <p>
 * With gfitSpecies auto the fit is that of the forced proton. Each track is then scored, the surviving hypotheses are refitted and a
 * default label is chosen ({@link SpeciesFit#run}); AHDC::gspecies and AHDC::gparticle are appended. The optional gfit_species_* and
 * time tables are read; a failure there never changes AHDC::gtrack.
 */
class GFitEngineAdapter {

    static final Logger LOGGER = Logger.getLogger(GFitEngineAdapter.class.getName());

    /** AHDC layers (10 superlayer + layer) in the layer order of the fit's wire table. */
    static final int[] LAYERS = {11, 21, 22, 31, 32, 41, 42, 51};
    static final String T0_TABLE = "/calibration/alert/ahdc/time_offsets", T2D_TABLE = "/calibration/alert/ahdc/time_to_distance_wire";
    static final int FLAG_NO_ELECTRON = 64, FLAG_HELIX_SEED = 128;
    /** the run has no gfit_position parameters: fit without the ATOF term. */
    static final int FLAG_NO_ATOF_TERM = 8192;
    /** gfitMinHits: AHDC::gtrack row of a track with fewer fit hits than the minimum, not fitted: status 5 with the Kalman-filter state, flag 4096. */
    static final int STATUS_KF_ONLY = 5, FLAG_KF_ONLY = 4096;
    /** AHDC::gparticle status bit of such a track (no label; kinematics of the Kalman filter). */
    static final int PID_KF_ONLY = 128;
    /** mean raw ATOF wedges per event below which the automatic regime selects the low-rate fit configuration. */
    static final double WEDGES_THRESH = 14.0;
    /** field grid: rho 0-120 mm, z_map -400-400 mm, 5 mm steps. */
    static final int FIELD_NR = 25, FIELD_NZ = 161;
    static final double FIELD_STEP = 5.0, FIELD_ZMIN = -400.0;

    private final GFitConfig cfg;
    /** target wall override [um], NaN = none. */
    private final double wallUm;
    private final GFitConfig.Regime regime;
    private final boolean recovery;
    /** no global fit for a track with fewer than minHits fit hits (YAML gfitMinHits), 0 = off. */
    private final int minHits;
    /** gfitSpecies auto: the fit is the forced proton one, followed by the species fit and label of every track. */
    private final boolean auto;
    /** gates of the start ladder (YAML gfitLadderStuckOnly, gfitLadderMaxHits), part of the fit configurations; false and 0 = off. */
    private final boolean ladderStuckOnly;
    private final int ladderMaxHits;
    /** at most this many hypotheses other than p refitted per track (YAML gfitSpeciesMaxRefits), 0 = off. */
    private final int maxRefits;
    private volatile RunContext ctx;
    /** runs already reported (missing table or failure), to log once per run. */
    private final Set<Integer> reported = Collections.synchronizedSet(new HashSet<>());
    /** (term, run) already reported as off for a missing table. */
    private final Set<String> reportedTerms = Collections.synchronizedSet(new HashSet<>());
    private final ThreadLocal<Scratch> scratch = ThreadLocal.withInitial(Scratch::new);

    /**
     * @param recovery            run the hit recovery after the fit
     * @param regime              rate regime of the fit (only with the Tier-1 key; AUTO picks low or high by the wedge occupancy of the run)
     * @param minHits             minimum fit hits of a track, 0 = off
     * @param wallUm              target wall override [um], NaN = the default wall of the fit
     */
    GFitEngineAdapter(boolean recovery, GFitConfig.Regime regime, int minHits, double wallUm) {
        this(recovery, regime, minHits, wallUm, false, false);
    }

    /** as above with the ATOF time term ({@code time}) and the dE/dx term ({@code dedx}). */
    GFitEngineAdapter(boolean recovery, GFitConfig.Regime regime, int minHits, double wallUm, boolean time, boolean dedx) {
        this(recovery, regime, minHits, wallUm, time, dedx, null);
    }

    /** as above with the forced hypothesis of every fit (YAML gfitSpecies), null for off (the proton fit). */
    GFitEngineAdapter(boolean recovery, GFitConfig.Regime regime, int minHits, double wallUm, boolean time, boolean dedx, Species species) {
        this(recovery, regime, minHits, wallUm, time, dedx, species, false);
    }

    /** as above; {@code auto} is gfitSpecies auto ({@code species} is then {@link Species#P}). */
    GFitEngineAdapter(boolean recovery, GFitConfig.Regime regime, int minHits, double wallUm, boolean time, boolean dedx, Species species,
            boolean auto) {
        this(recovery, regime, minHits, wallUm, time, dedx, species, auto, false, 0, 0);
    }

    /** as above with the ladder gates ({@link GFitConfig#withLadderGate}) and the refit cap; false and 0: off. */
    GFitEngineAdapter(boolean recovery, GFitConfig.Regime regime, int minHits, double wallUm, boolean time, boolean dedx, Species species,
            boolean auto, boolean ladderStuckOnly, int ladderMaxHits, int maxRefits) {
        if (auto && species != Species.P) throw new IllegalArgumentException("gfitSpecies auto needs the proton hypothesis");
        this.auto = auto;
        this.regime = regime;
        this.minHits = minHits;
        this.ladderStuckOnly = ladderStuckOnly;
        this.ladderMaxHits = ladderMaxHits;
        this.maxRefits = maxRefits;
        GFitConfig c = config(regime).withSwitches(time, dedx);
        this.wallUm = wallUm;
        if (!Double.isNaN(wallUm)) c = c.withWallUm(wallUm);
        this.cfg = ladderGate(species == null ? c : c.withSpecies(species));
        this.recovery = recovery;
    }

    /** the ladder gates of the engine applied to c (unchanged with both off). */
    private GFitConfig ladderGate(GFitConfig c) {
        return ladderStuckOnly || ladderMaxHits > 0 ? c.withLadderGate(ladderStuckOnly, ladderMaxHits) : c;
    }

    /** the fit configuration of the stage (tests). */
    GFitConfig fitConfig() { return cfg; }

    /**
     * the fit configuration of the engine's switches, built here only (the beam and the field of the run are added in {@link Fits}).
     * With the Tier-1 key on it is the high-rate (or, for AUTO, the high-rate then low-rate) configuration; with the key off it is the stock fit.
     */
    static GFitConfig config(GFitConfig.Regime regime) {
        return AlertTier1.on() ? GFitConfig.forRegime(regime) : GFitConfig.stockDefault();
    }

    /** the tables of the fit that are not in the official CCDB: the ATOF position parameters, the bar z recalibration, the ALERT beam offset,
     * the tables of the time and dE/dx terms, the vertex prior of gfitSpecies and the species tables of gfitSpecies auto. */
    static final Set<String> NEW_TABLES = newTables();

    private static Set<String> newTables() {
        Set<String> s = new HashSet<>(CcdbConstants.switchTables(true, true));
        s.addAll(List.of(CcdbConstants.ATOF_POSITION, CcdbConstants.ATOF_BAR_Z, CcdbConstants.BEAM_OFFSET, CcdbConstants.VERTEX_PRIOR,
                CcdbConstants.SPECIES_DEDX, CcdbConstants.SPECIES_FLOOR, CcdbConstants.SPECIES_RESPONSE, CcdbConstants.SPECIES_RULE));
        return Set.copyOf(s);
    }

    /** all CCDB tables the fit needs, name to index depth; the per-run check uses this list. */
    Map<String, Integer> requiredTables() {
        Map<String, Integer> m = GFitConstants.requiredTables(recovery);
        if (cfg.timeOn()) m.put(CcdbConstants.TIME_OFFSETS, CcdbConstants.TIME_OFFSETS_DEPTH);
        return m;
    }

    /**
     * the required tables that exist in the official CCDB, i.e. all but {@link #NEW_TABLES}: the ones the engine may pass to
     * ReconstructionEngine.requireConstants. {@link #NEW_TABLES} must be read through a tolerant loader instead.
     */
    Map<String, Integer> officialTables() {
        Map<String, Integer> m = new LinkedHashMap<>(requiredTables());
        m.keySet().removeAll(NEW_TABLES);
        if (auto) m.put(CcdbConstants.TIME_OFFSETS, CcdbConstants.TIME_OFFSETS_DEPTH);      // official, for the species time of flight
        return m;
    }

    // ================================================================== per run

    /** the fit of one track as fitTracks uses it; {@link Fits} in the engine, a stub in tests. */
    interface TrackFit {
        /** fits t (and recovers hits) into out; returns the rows added by recovery. */
        int fit(GFitTrack t, GFitEvent ev, boolean zPrior, GFitWorkspace ws, GFitResult out);

        /** (sector, layer, component) of the ATOF hit associated with the fitted track, -1 when none. */
        int[] atof(GFitResult r, GFitEvent ev, Scratch s);

        /** beam position (x, y) in mm. */
        double[] beam();

        /**
         * Species fit of the track just fitted into {@code s.r} (gfitSpecies auto): fills {@code out}; returns false when there is
         * none (the default).
         */
        default boolean score(GFitTrack t, GFitEvent ev, Scratch s, SpeciesScores out) { return false; }
    }

    /** fitters, recovery and constants of one run; immutable. */
    static final class Fits implements TrackFit {
        final GFitConfig cfg;
        final Propagator prop;
        final CellGeometry geo;
        final AtofPositionTable table;
        /** time table per half (null with the time term off), dE/dx constants (null with the dE/dx term off) and the sequence of
         * the two per z-prior index (null with both off). */
        final AtofPositionTable[] tableTime;
        final SwitchConstants.DedxConstants dx;
        final SwitchedFit[] sw;
        /** species scoring of the run (gfitSpecies auto), null otherwise; set by the engine context after construction. */
        SpeciesStage species;
        /** fits of the hypotheses d, t, He3, He4 (index Species.ordinal(), null for p) for the refits, null without a decision rule. */
        Fits[] refits;
        /** index 0 with the electron-vertex z prior, 1 without. */
        final GlobalTrackFitter[] fitter = new GlobalTrackFitter[2];
        final HitRecovery[] rec = new HitRecovery[2];

        Fits(GFitConfig base, double[] beam, Propagator prop, CellGeometry geo, AtofPositionTable table, boolean recovery) {
            this(base, beam, prop, geo, table, null, null, recovery);
        }

        /** as above; {@code base} has the time and dE/dx switches on exactly when {@code tableTime} and {@code dx} are given. */
        Fits(GFitConfig base, double[] beam, Propagator prop, CellGeometry geo, AtofPositionTable table, AtofPositionTable[] tableTime,
                SwitchConstants.DedxConstants dx, boolean recovery) {
            this.tableTime = tableTime;
            this.dx = dx;
            this.sw = tableTime != null || dx != null ? new SwitchedFit[2] : null;
            this.cfg = base.withBeam(beam[0], beam[1]).withBz(helixField(prop.field()));
            this.geo = geo;
            this.table = table;
            this.prop = prop;
            for (int z = 0; z < 2; z++) {
                GFitConfig c = cfg.withZPrior(z == 0);
                TrackCost tc = new TrackCost(prop, geo, c);
                fitter[z] = new GlobalTrackFitter(tc, prop, geo, c);
                if (recovery) rec[z] = new HitRecovery(fitter[z], tc, geo, c);
                if (sw != null) sw[z] = new SwitchedFit(fitter[z], rec[z], prop, geo, StoppingTables.proton());
            }
        }

        @Override
        public int fit(GFitTrack t, GFitEvent ev, boolean zPrior, GFitWorkspace ws, GFitResult out) {
            int z = zPrior ? 0 : 1;
            if (sw != null) return sw[z].run(t, ev, table, tableTime == null ? null : tableTime[ev.half], true, dx, ws, out);
            fitter[z].fit(t, ev, table, true, ws, out);
            return rec[z] != null ? rec[z].recover(t, ev, table, true, out, ws, out) : 0;
        }

        /**
         * ATOF wedge hit associated at the fitted state: the most probable wedge candidate, -1 when there is none, the fit did not
         * converge (status other than 0) or the fit has no ATOF term (eta_w = eta_b = 0, e.g. gfit_position absent).
         */
        @Override
        public int[] atof(GFitResult r, GFitEvent ev, Scratch s) {
            double[] par = table.par();
            if (r.status != 0 || (par[AtofTerm.P_ETAW] == 0 && par[AtofTerm.P_ETAB] == 0)) return new int[] {-1, -1, -1};
            AtofTerm.TrackState st = s.ws.atof;
            AtofTerm.associate(r.u, prop, s.ws, st, s.rec, s.assoc);
            int c = (int) s.assoc[3];
            if (c < 0) return new int[] {-1, -1, -1};
            int row = st.crow[c];
            return new int[] {ev.sector[row], ev.layer[row], ev.comp[row]};
        }

        @Override
        public double[] beam() { return new double[] {cfg.beamX(), cfg.beamY()}; }

        @Override
        public boolean score(GFitTrack t, GFitEvent ev, Scratch s, SpeciesScores out) {
            if (species == null) return false;
            if (s.spw == null || s.spwOwner != species.like || SpeciesLikelihood.capacity(s.spw) < s.cap) {
                s.spw = species.like.workspace(s.cap);
                s.spwOwner = species.like;
            }
            // s.r is the proton fit; its row and ATOF association were taken by fitTracks before this call
            final double wedge = SpeciesFit.wedgePosterior(s.r, prop, s.ws, s.rec, s.assoc);
            final SpeciesFit.Refit refit = species.rule == null || refits == null ? null
                    : (h, o) -> {
                        refits[h.ordinal()].fit(t, ev, s.zPrior, s.ws, o);
                        return o.status == 0;
                    };
            SpeciesFit.run(species.like, s.spw, t, ev, s.r, ev.half, species.timeTab == null ? null : species.timeTab[ev.half], ev.aTimeSp,
                    wedge, species.rule, refit, s.refitResult(), out, species.maxRefits);
            return true;
        }
    }

    /** the species scoring of one run: the likelihoods and, when the run has calibrated ATOF time, the time table per half and the channel constants. */
    static final class SpeciesStage {
        final SpeciesLikelihood like;
        final AtofPositionTable[] timeTab;
        final SwitchConstants.TimeChannels tc;
        /** decision rule of the run (null: no gfit_species_rule or gfit_position table, no refits and no label). */
        final SpeciesRule rule;

        /** gfitSpeciesMaxRefits (0 = no cap). */
        final int maxRefits;

        SpeciesStage(SpeciesLikelihood like, AtofPositionTable[] timeTab, SwitchConstants.TimeChannels tc, SpeciesRule rule) {
            this(like, timeTab, tc, rule, 0);
        }

        SpeciesStage(SpeciesLikelihood like, AtofPositionTable[] timeTab, SwitchConstants.TimeChannels tc, SpeciesRule rule, int maxRefits) {
            this.like = like; this.timeTab = timeTab; this.tc = tc; this.rule = rule; this.maxRefits = maxRefits;
        }
    }

    static final class RunContext {
        final int run;
        final AlertDCDetector det;
        final boolean mc;
        /** the run has the ATOF position parameters. */
        final boolean atofTerm;
        /** missing CCDB tables; the fit is skipped when not empty. */
        final List<String> missing;
        final Fits fits, fitsLow;
        final IndexedTable t0, t2d;
        final double wedgesThresh;
        /** wedge time constants of the run (null with the time term off). */
        final SwitchConstants.TimeChannels tc;
        /** vertex prior of the run (null with gfitSpecies off or without the table). */
        final VertexPrior prior;
        final AtomicLong autoEvents = new AtomicLong(), autoWedges = new AtomicLong();

        RunContext(int run, AlertDCDetector det, boolean mc, boolean atofTerm, List<String> missing, Fits fits, Fits fitsLow, IndexedTable t0, IndexedTable t2d,
                double wedgesThresh) {
            this(run, det, mc, atofTerm, missing, fits, fitsLow, t0, t2d, wedgesThresh, null);
        }

        RunContext(int run, AlertDCDetector det, boolean mc, boolean atofTerm, List<String> missing, Fits fits, Fits fitsLow, IndexedTable t0, IndexedTable t2d,
                double wedgesThresh, SwitchConstants.TimeChannels tc) {
            this(run, det, mc, atofTerm, missing, fits, fitsLow, t0, t2d, wedgesThresh, tc, null);
        }

        RunContext(int run, AlertDCDetector det, boolean mc, boolean atofTerm, List<String> missing, Fits fits, Fits fitsLow, IndexedTable t0, IndexedTable t2d,
                double wedgesThresh, SwitchConstants.TimeChannels tc, VertexPrior prior) {
            this.prior = prior;
            this.tc = tc;
            this.run = run; this.det = det; this.mc = mc; this.atofTerm = atofTerm; this.missing = missing; this.fits = fits; this.fitsLow = fitsLow;
            this.t0 = t0; this.t2d = t2d; this.wedgesThresh = wedgesThresh;
        }

        /**
         * AUTO regime: the low-rate fit while the running mean of ATOF wedge hits per event is below {@code wedgesThresh};
         * otherwise the high-rate fit. The mean counts the events of this run that had tracks and were processed so far
         * (this one included; events without tracks never get here), so for the first events of a file the choice
         * depends on the processing order, and with several threads it can differ between two runs of the same file.
         */
        Fits selectFits(DataEvent event) {
            if (fitsLow == null) return fits;
            int w = 0;
            if (event.hasBank("ATOF::hits")) {
                DataBank a = event.getBank("ATOF::hits");
                for (int r = 0; r < a.rows(); r++) if (a.getInt("component", r) != 10) w++;
            }
            long nEv = autoEvents.incrementAndGet();
            long nW = autoWedges.addAndGet(w);
            return ((double) nW / Math.max(nEv, 1L)) < wedgesThresh ? fitsLow : fits;
        }
    }

    private RunContext context(int run, AlertDCDetector det, boolean mc, double vzShift, CcdbConstants.TableSource src) {
        RunContext c = ctx;
        if (c != null && c.run == run && c.det == det && c.mc == mc) return c;
        synchronized (this) {
            c = ctx;
            if (c != null && c.run == run && c.det == det && c.mc == mc) return c;
            List<String> missing = new ArrayList<>();
            for (String name : requiredTables().keySet()) if (src.table(run, name) == null) missing.add(name);
            Fits fits = null, fitsLow = null;
            boolean atofTerm = false;
            IndexedTable t0 = null, t2d = null;
            SwitchConstants.TimeChannels tc = null;
            VertexPrior prior = null;
            SpeciesStage stage = null;
            if (missing.isEmpty()) {
                CcdbConstants consts = new CcdbConstants(src);
                AtofPositionTable tab = consts.atofPosition(run);
                atofTerm = consts.hasAtofPosition(run);
                if (cfg.species().z >= 2) tab = tab.helium();
                double[] beam = consts.beamXY(run, mc);
                CellGeometry geo = geometry(det);
                FieldGrid field = field(vzShift);
                Propagator prop = new Propagator(field, MaterialStack.standard(cfg.wallUm()), cfg.species(), beam[0], beam[1]);
                TimeTerm time = timeTerm(consts, run, tab);
                AtofPositionTable[] tabTime = time == null ? null : time.tables;
                tc = time == null ? null : time.channels;
                SwitchConstants.DedxConstants dx = dedxTerm(consts, run);
                fits = new Fits(cfg.withSwitches(tabTime != null, dx != null), beam, prop, geo, tab, tabTime, dx, recovery);
                if (AlertTier1.on() && regime == GFitConfig.Regime.AUTO) {
                    GFitConfig lowCfg = GFitConfig.forRegime(GFitConfig.Regime.LOW);
                    if (!Double.isNaN(wallUm)) lowCfg = lowCfg.withWallUm(wallUm);
                    if (cfg.speciesOn()) lowCfg = lowCfg.withSpecies(cfg.species());
                    lowCfg = ladderGate(lowCfg);
                    fitsLow = new Fits(lowCfg.withSwitches(tabTime != null, dx != null), beam, prop, geo, tab, tabTime, dx, recovery);
                }
                if (auto) {
                    try {
                        stage = speciesStage(run, consts, field, beam, geo, tab);
                        if (stage.rule != null) {
                            fits.refits = speciesFits(fits, field, beam, geo, tab, time, consts, run);
                            if (fitsLow != null) fitsLow.refits = speciesFits(fitsLow, field, beam, geo, tab, time, consts, run);
                        }
                    } catch (RuntimeException e) {      // the species rows are optional: a failure here must not stop AHDC::gtrack
                        LOGGER.log(Level.SEVERE, "ALERT global fit, run " + run + ": species scoring disabled", e);
                        stage = null;
                    }
                    fits.species = stage;
                    if (fitsLow != null) fitsLow.species = stage;
                }
                if (cfg.speciesOn()) {
                    prior = consts.vertexPrior(run);
                    if (prior == null && reportedTerms.add("vertex prior " + run)) LOGGER.warning("ALERT global fit, run " + run
                            + ": no " + CcdbConstants.VERTEX_PRIOR + " table, the z prior keeps its configured width and no shift");
                }
                if (recovery) {
                    t0 = src.table(run, T0_TABLE);
                    t2d = src.table(run, T2D_TABLE);
                }
            } else if (reported.add(run)) {
                LOGGER.severe("ALERT global fit skipped for run " + run + " (no AHDC::gtrack): CCDB table(s) missing: "
                        + String.join(", ", missing));
            }
            c = new RunContext(run, det, mc, atofTerm, missing, fits, fitsLow, t0, t2d, WEDGES_THRESH, tc, prior);
            ctx = c;
            return c;
        }
    }

    /**
     * The fits of the hypotheses d, t, He3 and He4 for the refits (index {@link Species#ordinal()}, null at p): each is the fit a forced
     * gfitSpecies of that hypothesis makes, with the configuration, recovery, time and dE/dx constants of the proton fit {@code p}, a
     * propagator of the hypothesis and, for charge 2, the helium ATOF table.
     */
    private Fits[] speciesFits(Fits p, FieldGrid field, double[] beam, CellGeometry geo, AtofPositionTable tab, TimeTerm time,
            CcdbConstants consts, int run) {
        Fits[] f = new Fits[Species.values().length];
        for (Species h : Species.values()) {
            if (h == Species.P) continue;
            GFitConfig hc = p.cfg.withSpecies(h);
            Propagator prop = new Propagator(field, MaterialStack.standard(hc.wallUm()), h, beam[0], beam[1]);
            AtofPositionTable t = h.z >= 2 ? tab.helium() : tab;
            AtofPositionTable[] tt = time == null ? null
                    : new AtofPositionTable[] {t.withTime(consts.timeKeys(run, 0)), t.withTime(consts.timeKeys(run, 1))};
            f[h.ordinal()] = new Fits(hc, beam, prop, geo, t, tt, p.dx, recovery);
        }
        return f;
    }

    /**
     * Species scoring of the run: the dE/dx constants and responses when the run has them, the time table of each half with the channel
     * constants when the run has all the time tables (with or without gfitTime; the attach is made with the proton table and
     * propagator), and the decision rule. What is missing is named in one WARNING.
     */
    private SpeciesStage speciesStage(int run, CcdbConstants consts, FieldGrid field, double[] beam, CellGeometry geo, AtofPositionTable tab) {
        SpeciesDedxConstants dxc = consts.speciesDedx(run);
        SpeciesResponse[] resp = dxc == null ? null : consts.speciesResponse(run);
        List<String> noTime = consts.missingTimeTables(run);
        AtofPositionTable[] tt = null;
        SwitchConstants.TimeChannels tcs = null;
        if (noTime.isEmpty()) {
            tt = new AtofPositionTable[] {tab.withTime(consts.timeKeys(run, 0)), tab.withTime(consts.timeKeys(run, 1))};
            tcs = consts.timeChannels(run);
        }
        SpeciesRule rule = consts.speciesRule(run);
        Propagator[] props = SpeciesTimeOfFlight.propagators(field, MaterialStack.standard(cfg.wallUm()), beam[0], beam[1]);
        SpeciesLikelihood like = new SpeciesLikelihood(dxc, resp, props, geo, GFitConfig.stockDefault());
        List<String> off = new ArrayList<>();
        if (!like.hasDedx()) off.add("no species dE/dx constants (gfit_species_dedx, gfit_species_floor, gfit_species_response): ll_dedx is NaN");
        if (!noTime.isEmpty()) off.add("no ATOF time constants (" + String.join(", ", noTime) + "): ll_tof is 0");
        if (rule == null) off.add("no " + CcdbConstants.SPECIES_RULE + " table: no hypothesis is refitted and no label is made (AHDC::gparticle pid 0)");
        if (noTime.contains(CcdbConstants.ATOF_POSITION)) {      // without it the wedge veto of He4 cannot work
            rule = null;
            off.add("no " + CcdbConstants.ATOF_POSITION + " table: no He4 wedge veto, so nothing is refitted or labelled (status bit 64)");
        }
        if (!off.isEmpty() && reportedTerms.add("species " + run))
            LOGGER.warning("ALERT gfitSpecies auto, run " + run + ": " + String.join("; ", off));
        return new SpeciesStage(like, tt, tcs, rule, maxRefits);
    }

    /** time table per half and channel constants of one run. */
    static final class TimeTerm {
        final AtofPositionTable[] tables;
        final SwitchConstants.TimeChannels channels;

        TimeTerm(AtofPositionTable[] tables, SwitchConstants.TimeChannels channels) {
            this.tables = tables; this.channels = channels;
        }
    }

    /** the time term of the run on the position table {@code tab}; null when it is off or one of its tables is missing. */
    TimeTerm timeTerm(CcdbConstants consts, int run, AtofPositionTable tab) {
        if (!cfg.timeOn()) return null;
        List<String> missing = consts.missingTimeTables(run);
        if (!missing.isEmpty()) {
            termOff("ATOF time", run, missing);
            return null;
        }
        AtofPositionTable[] t = {tab.withTime(consts.timeKeys(run, 0)), tab.withTime(consts.timeKeys(run, 1))};
        return new TimeTerm(t, consts.timeChannels(run));
    }

    /** the dE/dx constants of the run; null when the term is off or one of its tables is missing. */
    SwitchConstants.DedxConstants dedxTerm(CcdbConstants consts, int run) {
        if (!cfg.dedxOn()) return null;
        try {
            return consts.dedx(run);
        } catch (CcdbConstants.MissingTableException e) {
            termOff("dE/dx", run, e.tables());
            return null;
        }
    }

    private void termOff(String term, int run, List<String> tables) {
        if (reportedTerms.add(term + " " + run))
            LOGGER.warning("ALERT global fit: " + term + " term off for run " + run + ": CCDB table(s) missing: " + String.join(", ", tables));
    }

    /** field of the fit; replaced in tests, which have no field maps. */
    FieldGrid field(double vzShift) {
        return fieldFromSwim(new Swim(), vzShift);
    }

    /**
     * the solenoid map of MAGFIELDS (its scale and z shift) on the fit grid, for z in the AHDC frame: z_map = z + zsh with
     * zsh = vzShift [mm] - 10 x map shift [cm].
     */
    static FieldGrid fieldFromSwim(Swim swim, double vzShift) {
        double zsh = -10.0 * Swimmer.get_zShift();
        double[] br = new double[FIELD_NR * FIELD_NZ], bz = new double[FIELD_NR * FIELD_NZ];
        float[] b = new float[3];
        for (int i = 0; i < FIELD_NR; i++) {
            for (int j = 0; j < FIELD_NZ; j++) {
                double zmap = FIELD_ZMIN + j * FIELD_STEP;
                swim.BfieldLab(i * FIELD_STEP / 10.0, 0.0, (zmap - zsh) / 10.0, b);
                br[i * FIELD_NZ + j] = b[0];
                bz[i * FIELD_NZ + j] = b[2];
            }
        }
        return FieldGrid.fromArrays(FIELD_STEP, FIELD_STEP, FIELD_ZMIN, zsh + vzShift, FIELD_NR, FIELD_NZ, br, bz);
    }

    /** field [T] of the helix model: minus the Bz of the map (see {@link HelixModel}) on the axis at the AHDC centre; at least 1 mT, the model needs a curvature. */
    static double helixField(FieldGrid field) {
        double[] b = new double[3];
        field.field(0, 0, 0, b);
        return Math.abs(b[2]) < 1e-3 ? 1e-3 : -b[2];
    }

    /** wire table of the fit from the engine's AHDC geometry: layers in {@link #LAYERS} order, wires 1..n of each layer. */
    static CellGeometry geometry(AlertDCDetector det) {
        int[] layoff = new int[LAYERS.length + 1];
        for (int li = 0; li < LAYERS.length; li++) layoff[li + 1] = layoff[li] + layer(det, li).getNumComponents();
        int n = layoff[LAYERS.length];
        double[] wo = new double[3 * n], we = new double[3 * n];
        for (int li = 0; li < LAYERS.length; li++) {
            AlertDCLayer layer = layer(det, li);
            for (int w = 0; w < layoff[li + 1] - layoff[li]; w++) {
                Line3D line = layer.getComponent(w + 1).getLine();
                int g = layoff[li] + w;
                wo[3 * g] = line.origin().x(); wo[3 * g + 1] = line.origin().y(); wo[3 * g + 2] = line.origin().z();
                we[3 * g] = line.end().x(); we[3 * g + 1] = line.end().y(); we[3 * g + 2] = line.end().z();
            }
        }
        return CellGeometry.fromWireEnds(wo, we, layoff);
    }

    private static AlertDCLayer layer(AlertDCDetector det, int li) {
        return det.getSector(1).getSuperlayer(LAYERS[li] / 10).getLayer(LAYERS[li] % 10);
    }

    // ================================================================== per event

    /**
     * Fits every track of the event and appends AHDC::gtrack: one row per AHDC::track row, in the same order, matched to
     * AHDC::kftrack by trackid (a track without a kftrack row has a NaN Kalman-filter state); appends nothing when a table of
     * the run is missing.
     * {@code vzShiftMm} is the Kalman filter's AHDC frame offset of the run [mm] (lab z = AHDC z + vzShiftMm), so both fits
     * use the same electron vertex constraint; not used in simulation, which has no such offset. {@code status} is the AHDC channel
     * status for the recovery pool, null without masking.
     */
    void process(DataEvent event, int run, AlertDCDetector det, CcdbConstants.TableSource src, List<Track> tracks,
            DataBank kfBank, DataBank trackBank, double vzShiftMm, boolean mc, IndexedTable status) {
        try {
            fill(event, run, det, src, tracks, kfBank, trackBank, mc ? 0.0 : vzShiftMm, mc, status);
        } catch (RuntimeException e) {      // the fit must never change the other banks
            if (reported.add(run)) LOGGER.log(Level.SEVERE, "ALERT global fit failed for an event of run " + run + "; no AHDC::gtrack for it", e);
        }
    }

    private void fill(DataEvent event, int run, AlertDCDetector det, CcdbConstants.TableSource src, List<Track> tracks,
            DataBank kfBank, DataBank trackBank, double vzShift, boolean mc, IndexedTable status) {
        RunContext c = context(run, det, mc, vzShift, src);
        if (!c.missing.isEmpty()) return;
        Row[] rows = new Row[tracks.size()];
        SpeciesScores[] scores = auto ? new SpeciesScores[tracks.size()] : null;
        if (!tracks.isEmpty()) {
            Fits activeFits = c.selectFits(event);
            GFitConfig activeCfg = activeFits.cfg;
            double[] el = electron(event);
            double ze = el == null ? Double.NaN : 10 * el[0] - vzShift; // as the constraint of the Kalman filter
            double start = mc ? 0.0 : startTime(event);
            GFitEvent ev = event(event, ze, start, activeFits.geo);
            ev.atofTimeHasStartSub = ATOFEngine.isStartTimeSubtracted();
            if (el != null && c.prior != null) c.prior.apply(ev, ze, electronThetaDeg(el));
            if (AlertTier1.on()) ev.aEnergy = atofEnergy(event);
            if (activeCfg.timeOn() || activeCfg.dedxOn() || auto) ev.half = half(eventNumber(event));
            if (activeCfg.timeOn()) {
                if (ev.aEnergy == null) ev.aEnergy = atofEnergy(event);
                AtofTimeCorrection.correct(ev, c.tc, run);
            }
            if (activeFits.species != null && activeFits.species.tc != null) {
                double[] e0 = ev.aEnergy, t0s = ev.aTime;
                try {
                    if (e0 == null) ev.aEnergy = atofEnergy(event);
                    ev.aTime = null;
                    AtofTimeCorrection.correct(ev, activeFits.species.tc, run);
                    ev.aTimeSp = ev.aTime;
                } catch (RuntimeException e) {
                    LOGGER.log(Level.FINE, "ALERT species time correction failed", e);
                    ev.aTimeSp = null;
                } finally {
                    ev.aEnergy = e0;
                    ev.aTime = t0s;
                }
            }
            GFitTrack[] in = new GFitTrack[tracks.size()];
            int[] flags = new int[tracks.size()];
            boolean[] inTrack = new boolean[ev.eg.length];
            boolean[] kfOnly = minHits > 0 ? new boolean[tracks.size()] : null;
            for (int k = 0; k < tracks.size(); k++) {
                Track t = tracks.get(k);
                int kr = kfRow(kfBank, t.get_trackId());    // RecoBankWriter drops invalid kftrack rows, so match by trackid
                double[] seed = seed(kfBank, kr, trackBank, t.get_trackId());
                flags[k] = (seed[4] != 0 ? FLAG_HELIX_SEED : 0) | (el == null ? FLAG_NO_ELECTRON : 0) | (c.atofTerm ? 0 : FLAG_NO_ATOF_TERM);
                in[k] = track(t.get_trackId(), t.getHits(), ev, activeFits.geo, activeCfg, seed, inTrack);
                if (activeCfg.dedxOn() || auto) dedxInputs(in[k], ev);
                if (kfOnly != null && in[k].nHits() < minHits) {
                    kfOnly[k] = true;
                    rows[k] = Row.kalman(t.get_trackId(), kfBank, kr, flags[k], in[k].nHits(), activeFits.beam());
                }
            }
            if (recovery) pool(ev, inTrack, activeCfg, c.t0, c.t2d, status, mc);
            fitTracks(activeFits, in, flags, ev, el != null, scratch.get(), rows, scores, kfOnly);
        }
        DataBank bank = event.createBank("AHDC::gtrack", rows.length);
        for (int k = 0; k < rows.length; k++) rows[k].write(bank, k);
        event.appendBank(bank);
        if (scores != null) {
            DataBank sb = event.createBank("AHDC::gspecies", SpeciesScores.NS * rows.length);
            double[] beam = c.fits.beam();
            for (int k = 0; k < rows.length; k++) writeSpecies(sb, k, rows[k], scores[k], beam);
            event.appendBank(sb);
            DataBank pb = event.createBank("AHDC::gparticle", rows.length);
            double zShiftCm = vzShift == 0 ? 0.0 : -vzShift / 10.0;
            for (int k = 0; k < rows.length; k++) writeParticle(pb, k, rows[k], scores[k], beam, zShiftCm);
            event.appendBank(pb);
        }
    }

    /**
     * Kinematics of hypothesis {@code i} of a scored track as AHDC::gspecies carries them: {p, px, py, pz [MeV], x, y, z [mm],
     * theta}. The p row is the AHDC::gtrack row; a FITTED row its own fit (state u as {@link Row#of}, with the beam); a PRUNED or VETOED row the
     * momentum of the same rigidity along the direction and from the vertex of the proton fit; a FAILED row NaN.
     */
    static double[] kinematics(Row g, SpeciesScores sc, int i, double[] beam) {
        double[] k = new double[8];
        int st = sc.status[i];
        if (st == SpeciesScores.FAILED) {
            Arrays.fill(k, Double.NaN);
        } else if (i == Species.P.ordinal()) {
            k[0] = g.p; k[1] = g.px; k[2] = g.py; k[3] = g.pz; k[4] = g.x; k[5] = g.y; k[6] = g.z; k[7] = g.theta;
        } else if (st == SpeciesScores.FITTED) {
            double[] u = sc.u[i];
            double ph = u[1], th = u[4], pm = 1000.0 * Math.exp(u[2]);
            k[0] = pm;
            k[1] = pm * Math.sin(th) * Math.cos(ph); k[2] = pm * Math.sin(th) * Math.sin(ph); k[3] = pm * Math.cos(th);
            k[4] = beam[0] - u[0] * Math.sin(ph); k[5] = beam[1] + u[0] * Math.cos(ph); k[6] = u[3]; k[7] = th;
        } else {
            double p = 1000.0 * sc.pv[i], sth = Math.sin(g.theta);
            k[0] = p; k[1] = p * sth * Math.cos(g.phi0); k[2] = p * sth * Math.sin(g.phi0); k[3] = p * Math.cos(g.theta);
            k[4] = g.x; k[5] = g.y; k[6] = g.z; k[7] = g.theta;
        }
        return k;
    }

    /**
     * The five AHDC::gspecies rows of a track (rows 5k .. 5k+4, hypotheses in {@link Species} order): status and flags as
     * {@link SpeciesScores}; the p row equals AHDC::gtrack; FITTED rows hold their own fit (kinematics, cost, n_hits) and its likelihoods, PRUNED and VETOED rows the proton-fit values (the
     * vertex momentum of the same rigidity along the proton-fit direction); FAILED rows NaN kinematics, ll_dedx NaN, ll_tof 0, n_dedx 0. A track
     * whose fit failed or that was not scored gets status 3 on every row.
     */
    static void writeSpecies(DataBank b, int k, Row g, SpeciesScores sc, double[] beam) {
        boolean ok = sc != null && sc.ok && g.status == 0;
        for (Species h : Species.values()) {
            int i = h.ordinal(), r = SpeciesScores.NS * k + i;
            boolean fitted = ok && sc.status[i] == SpeciesScores.FITTED, failed = !ok || sc.status[i] == SpeciesScores.FAILED;
            double[] kin = ok ? kinematics(g, sc, i, beam) : null;
            b.setShort("trackid", r, (short) g.trackid);
            b.setInt("pid", r, h.pid);
            b.setByte("status", r, (byte) (ok ? sc.status[i] : SpeciesScores.FAILED));
            b.setByte("flags", r, (byte) (ok ? sc.flags[i] : 0));
            b.setFloat("p", r, (float) (ok ? kin[0] : Double.NaN));
            b.setFloat("px", r, (float) (ok ? kin[1] : Double.NaN));
            b.setFloat("py", r, (float) (ok ? kin[2] : Double.NaN));
            b.setFloat("pz", r, (float) (ok ? kin[3] : Double.NaN));
            b.setFloat("x", r, (float) (ok ? kin[4] : Double.NaN));
            b.setFloat("y", r, (float) (ok ? kin[5] : Double.NaN));
            b.setFloat("z", r, (float) (ok ? kin[6] : Double.NaN));
            b.setFloat("theta", r, (float) (ok ? kin[7] : Double.NaN));
            b.setFloat("cost", r, (float) (fitted ? sc.cost[i] : Double.NaN));
            b.setShort("n_hits", r, (short) (fitted ? sc.nHits[i] : ok && !failed ? g.nHits : 0));
            b.setFloat("ll_dedx", r, (float) (failed ? Double.NaN : sc.llDedx[i]));
            b.setFloat("ll_tof", r, (float) (failed ? 0.0 : sc.llTof[i]));
            b.setShort("n_dedx", r, (short) (failed ? 0 : sc.nDedx[i]));
        }
    }

    private static final String[] PXYZ = {"px", "py", "pz"}, VXYZ = {"vx", "vy", "vz"};

    /**
     * The AHDC::gparticle row of track k, in the layout and units of REC::Particle: the chosen hypothesis' own fit (momentum
     * GeV, vertex cm, vz the lab z: the AHDC frame z less {@code zShiftCm}), pid and charge of that hypothesis, vt and beta NaN, chi2pid the signed margin of the
     * decision, status the pidStatus bits. Without a label (pid 0, charge 0, status bit 64) the kinematics are those of the proton fit; a track
     * whose fit failed has NaN kinematics and status 64; a track kept out of the fit by gfitMinHits has the Kalman-filter kinematics, pid 0 and
     * status 64 | 128.
     */
    static void writeParticle(DataBank b, int k, Row g, SpeciesScores sc, double[] beam, double zShiftCm) {
        double[] kin = null;
        int pid = 0, charge = 0, status = SpeciesScores.PID_NO_LABEL;
        double chi2 = Double.NaN;
        if (g.status == STATUS_KF_ONLY) {
            status |= PID_KF_ONLY;
            kin = new double[] {g.p, g.px, g.py, g.pz, g.x, g.y, g.z, g.theta};
        } else if (sc != null && sc.ok && g.status == 0) {
            status = sc.pidStatus;
            int c = sc.chosen;
            if (c >= 0) {
                pid = Species.values()[c].pid;
                charge = (int) Species.values()[c].z;
                chi2 = sc.chi2pid;
            }
            kin = kinematics(g, sc, c >= 0 ? c : Species.P.ordinal(), beam);
        }
        b.setShort("trackid", k, (short) g.trackid);
        b.setInt("pid", k, pid);
        for (int j = 0; j < 3; j++) b.setFloat(PXYZ[j], k, (float) (kin == null ? Double.NaN : kin[1 + j] / 1000.0));
        for (int j = 0; j < 3; j++) b.setFloat(VXYZ[j], k, (float) (kin == null ? Double.NaN : kin[4 + j] / 10.0 - (j == 2 ? zShiftCm : 0.0)));
        b.setFloat("vt", k, Float.NaN);
        b.setByte("charge", k, (byte) charge);
        b.setFloat("beta", k, Float.NaN);
        b.setFloat("chi2pid", k, (float) chi2);
        b.setShort("status", k, (short) status);
    }

    /** ATOF::hits energy per row, in the row order of {@link #event}. */
    static double[] atofEnergy(DataEvent event) {
        DataBank a = event.hasBank("ATOF::hits") ? event.getBank("ATOF::hits") : null;
        int m = a == null ? 0 : a.rows();
        double[] e = new double[m];
        for (int r = 0; r < m; r++) e[r] = a.getFloat("energy", r);
        return e;
    }

    /** per-hit AHDC::adc ADC and ped of the track's hits through their AHDC::adc row (dE/dx term only). */
    static void dedxInputs(GFitTrack t, GFitEvent ev) {
        int n = t.nHits();
        t.hAdc = new double[n];
        t.hPed = new double[n];
        for (int i = 0; i < n; i++) {
            t.hAdc[i] = ev.rAdc[t.hrow[i]];
            t.hPed[i] = ev.rPed[t.hrow[i]];
        }
    }

    /** table half of an event: event number parity (the split of the half-indexed constants). */
    static int half(int eventNumber) {
        return Math.floorMod(eventNumber, 2);
    }

    /** RUN::config event, 0 when the bank is absent. */
    private static int eventNumber(DataEvent event) {
        return event.hasBank("RUN::config") ? event.getBank("RUN::config").getInt("event", 0) : 0;
    }

    /**
     * vz [cm], px, py, pz of the first pid-11 row of REC::Particle (as the Kalman filter's vertex); null when there is none or it is in
     * the Forward Tagger (|status| 1000 to 1999), which does not measure vz.
     */
    static double[] electron(DataEvent event) {
        if (!event.hasBank("REC::Particle")) return null;
        DataBank b = event.getBank("REC::Particle");
        for (int r = 0; r < b.rows(); r++)
            if (b.getInt("pid", r) == 11) return Math.abs(b.getShort("status", r)) / 1000 == 1 ? null : new double[] {b.getFloat("vz", r), b.getFloat("px", r), b.getFloat("py", r), b.getFloat("pz", r)};
        return null;
    }

    /** electron polar angle [deg] of an {@link #electron} row. */
    static double electronThetaDeg(double[] el) {
        return Math.toDegrees(Math.atan2(Math.hypot(el[1], el[2]), el[3]));
    }

    /** REC::Event startTime, NaN when absent or not positive. */
    static double startTime(DataEvent event) {
        if (!event.hasBank("REC::Event")) return Double.NaN;
        DataBank b = event.getBank("REC::Event");
        if (b.rows() == 0) return Double.NaN;
        double t = b.getFloat("startTime", 0);
        return t > 0 ? t : Double.NaN;
    }

    /** event inputs: AHDC::adc rows (global wire, raw columns), ATOF::hits rows, ze, start time. */
    static GFitEvent event(DataEvent event, double ze, double start, CellGeometry geo) {
        GFitEvent ev = new GFitEvent();
        ev.ze = ze;
        ev.startTime = start;
        DataBank adc = event.getBank("AHDC::adc");
        int n = adc == null ? 0 : adc.rows();
        int[] layer = new int[n], comp = new int[n];
        ev.rAdc = new int[n]; ev.rWf = new int[n]; ev.rLet = new double[n]; ev.rTot = new double[n]; ev.rPed = new double[n];
        for (int r = 0; r < n; r++) {
            layer[r] = adc.getByte("layer", r);
            comp[r] = adc.getShort("component", r);
            ev.rAdc[r] = adc.getInt("ADC", r);
            ev.rWf[r] = adc.getShort("wfType", r);
            ev.rLet[r] = adc.getFloat("leadingEdgeTime", r);
            ev.rTot[r] = adc.getFloat("timeOverThreshold", r);
            ev.rPed[r] = adc.getFloat("ped", r);
        }
        wires(layer, comp, geo.layoff, ev);
        DataBank a = event.hasBank("ATOF::hits") ? event.getBank("ATOF::hits") : null;
        int m = a == null ? 0 : a.rows();
        ev.ax = new double[m]; ev.ay = new double[m]; ev.az = new double[m]; ev.tBank = new double[m];
        ev.isBar = new boolean[m]; ev.sector = new int[m]; ev.layer = new int[m]; ev.comp = new int[m];
        for (int r = 0; r < m; r++) {
            ev.ax[r] = a.getFloat("x", r); ev.ay[r] = a.getFloat("y", r); ev.az[r] = a.getFloat("z", r);
            ev.tBank[r] = a.getFloat("time", r);
            ev.sector[r] = a.getInt("sector", r); ev.layer[r] = a.getInt("layer", r); ev.comp[r] = a.getInt("component", r);
            ev.isBar[r] = ev.comp[r] == 10;
        }
        ev.tFinal = ev.tBank;
        return ev;
    }

    /**
     * Layer index, wire index and global wire of AHDC::adc rows from the bank's layer byte (10 superlayer + layer) and
     * component (wire 1..n): rLi, rWire (component - 1) and eg; a row whose layer or wire is not in the table gets -1 in all three.
     */
    static void wires(int[] layer, int[] comp, int[] layoff, GFitEvent ev) {
        int n = layer.length;
        ev.eg = new int[n]; ev.rLi = new int[n]; ev.rWire = new int[n];
        for (int r = 0; r < n; r++) {
            int li = -1;
            for (int k = 0; k < LAYERS.length; k++) if (LAYERS[k] == layer[r]) li = k;
            int w = comp[r] - 1;
            if (li < 0 || w < 0 || w >= layoff[li + 1] - layoff[li]) {
                ev.eg[r] = -1; ev.rLi[r] = -1; ev.rWire[r] = -1;
            } else {
                ev.eg[r] = layoff[li] + w; ev.rLi[r] = li; ev.rWire[r] = w;
            }
        }
    }

    /**
     * Seed (phi rad, p GeV, theta rad, z mm, helix flag) of kftrack row k, or of the AHDC::track row of trackid when the
     * kftrack state is not finite.
     */
    static double[] seed(DataBank kf, int k, DataBank helix, int trackid) {
        double[] s = k < 0 ? new double[] {Double.NaN, Double.NaN, Double.NaN, Double.NaN}
                : seed(kf.getFloat("px", k), kf.getFloat("py", k), kf.getFloat("pz", k), kf.getFloat("z", k));
        if (finite(s)) return new double[] {s[0], s[1], s[2], s[3], 0};
        if (helix != null) {
            for (int r = 0; r < helix.rows(); r++) {
                if (helix.getInt("trackid", r) != trackid) continue;
                double[] h = seed(helix.getFloat("px", r), helix.getFloat("py", r), helix.getFloat("pz", r), helix.getFloat("z", r));
                return new double[] {h[0], h[1], h[2], h[3], 1};
            }
        }
        return new double[] {s[0], s[1], s[2], s[3], 0};
    }

    /** Row of trackid in AHDC::kftrack, -1 when the bank is absent or the track has no (valid) row. */
    static int kfRow(DataBank kf, int trackid) {
        if (kf == null) return -1;
        for (int r = 0; r < kf.rows(); r++) if (kf.getInt("trackid", r) == trackid) return r;
        return -1;
    }

    /** (phi, p, theta, z) from a momentum in MeV and z in mm. */
    static double[] seed(double px, double py, double pz, double z) {
        double phi = Math.toRadians(Math.toDegrees(Math.atan2(py, px)));
        double theta = Math.toRadians(Math.toDegrees(Math.atan2(Math.hypot(px, py), pz)));
        return new double[] {phi, Math.sqrt(px * px + py * py + pz * pz) / 1000.0, theta, z};
    }

    private static boolean finite(double[] s) {
        for (int i = 0; i < 4; i++) if (!Double.isFinite(s[i])) return false;
        return true;
    }

    /**
     * Fit inputs of one track: its hits in AHDC::adc row order (row = hit id - 1; a row taken once), rows
     * with a non-finite doca or time or an unknown wire left out; doca, smear class (time &lt; -20: 2, &lt; 0: 1), sigma =
     * errScale x the Kalman-filter error of the row's raw ADC, half pitch, layer class. Marks the rows in inTrack.
     */
    static GFitTrack track(int trackid, List<Hit> hits, GFitEvent ev, CellGeometry geo, double errScale, double[] seed,
            boolean[] inTrack) {
        return track(trackid, hits, ev, geo, errScale, false, false, seed, inTrack);
    }

    static GFitTrack track(int trackid, List<Hit> hits, GFitEvent ev, CellGeometry geo, GFitConfig cfg, double[] seed,
            boolean[] inTrack) {
        return track(trackid, hits, ev, geo, cfg.errScale(), cfg.safeKfError(), AlertTier1.on(), seed, inTrack);
    }

    private static GFitTrack track(int trackid, List<Hit> hits, GFitEvent ev, CellGeometry geo, double errScale,
            boolean safeKfErr, boolean fillWfType, double[] seed, boolean[] inTrack) {
        int nh = hits.size();
        long[] o = new long[nh];      // (id, index in the list), sorted by id
        for (int i = 0; i < nh; i++) o[i] = ((long) hits.get(i).getId() << 32) | i;
        Arrays.sort(o);
        int[] hg = new int[nh], hism = new int[nh], hcls = new int[nh], hrow = new int[nh];
        int[] hwft = fillWfType ? new int[nh] : null;
        double[] hm = new double[nh], hsig = new double[nh], hh = new double[nh];
        int n = 0, last = -1;
        for (int i = 0; i < nh; i++) {
            Hit h = hits.get((int) o[i]);
            int row = h.getId() - 1;
            if (row == last) continue;
            last = row;
            if (row < 0 || row >= ev.eg.length || ev.eg[row] < 0) continue;
            inTrack[row] = true;      // a track row is never a recovery candidate, even when the fit leaves it out
            double doca = h.getDoca(), time = h.getTime();
            if (!Double.isFinite(doca) || !Double.isFinite(time)) continue;
            int g = ev.eg[row];
            hg[n] = g; hm[n] = doca; hism[n] = time < -20 ? 2 : time < 0 ? 1 : 0;
            hsig[n] = errScale * (safeKfErr ? HitRecovery.kfErrorSafe(ev.rAdc[row], time) : HitRecovery.kfError(ev.rAdc[row], time));
            hh[n] = geo.half[g]; hcls[n] = ev.rLi[row]; hrow[n] = row;
            if (fillWfType) hwft[n] = ev.rWf[row];
            n++;
        }
        GFitTrack out = new GFitTrack(trackid, Arrays.copyOf(hg, n), Arrays.copyOf(hm, n), Arrays.copyOf(hsig, n), Arrays.copyOf(hh, n),
                Arrays.copyOf(hism, n), Arrays.copyOf(hcls, n), Arrays.copyOf(hrow, n), seed[0], seed[1], seed[2], seed[3]);
        if (fillWfType) out.hwft = Arrays.copyOf(hwft, n);
        return out;
    }

    /**
     * Recovery pool of the event: AHDC::adc rows on no track, with a known wire and not masked by {@code status} (null: no masking),
     * with the time and distance of {@link HitReader}; empty without a start time.
     */
    static void pool(GFitEvent ev, boolean[] inTrack, GFitConfig cfg, IndexedTable t0, IndexedTable t2d, IndexedTable status, boolean mc) {
        boolean[] skip = inTrack.clone();
        for (int r = 0; r < skip.length; r++) if (ev.eg[r] < 0 || !Double.isFinite(ev.startTime) || masked(status, LAYERS[ev.rLi[r]], ev.rWire[r] + 1)) skip[r] = true;
        RecoveryPool.fromRawRows(ev, cfg, skip,
                (li, w, le) -> HitReader.calibratedTime(le, t0.getDoubleValue("t0", 1, LAYERS[li], w + 1), ev.startTime, mc),
                (li, w, time) -> HitReader.timeToDistance(1, LAYERS[li], w + 1, time, t2d));
    }

    private static boolean masked(IndexedTable status, int layer, int comp) {
        return status != null && status.hasEntry(1, layer, comp) && status.getIntValue("status", 1, layer, comp) != 0;
    }

    // ================================================================== fit and rows

    /** per-thread workspace and result, grown with the largest track. */
    static final class Scratch {
        int cap = -1;
        GFitWorkspace ws;
        GFitResult r;
        final double[] rec = new double[20], assoc = new double[4];
        /** species scoring workspace of this thread and the scoring object it belongs to. */
        SpeciesLikelihood.Workspace spw;
        SpeciesLikelihood spwOwner;
        /** whether the fit just made used the electron-vertex z prior (the refits use the same), and the scratch result of the refits. */
        boolean zPrior;
        private GFitResult r2;
        private int r2Cap = -1;

        /** the refit scratch result, cleared by the caller, with the capacity of {@link #r}. */
        GFitResult refitResult() {
            if (r2 == null || r2Cap != cap) {
                r2 = new GFitResult(cap);
                r2Cap = cap;
            }
            return r2;
        }

        /** room for maxHits hits plus the rows recovery can add (two rounds of at most one per layer). */
        void ensure(int maxHits) {
            int need = maxHits + 2 * LAYERS.length;
            if (need <= cap) return;
            cap = Math.max(need, 64);
            ws = new GFitWorkspace(cap);
            r = new GFitResult(cap);
        }
    }

    /**
     * Fits tracks[k] (z prior when the event has an electron; without one the grid starts at the seed z, or 0) into rows[k];
     * an exception inside one track gives status 4 for it and leaves the others alone.
     */
    static void fitTracks(TrackFit fit, GFitTrack[] tracks, int[] flags, GFitEvent ev, boolean zPrior, Scratch s, Row[] rows) {
        fitTracks(fit, tracks, flags, ev, zPrior, s, rows, null);
    }

    /** as above; tracks with {@code skip[k]} (gfitMinHits) are not fitted: rows[k] is left as the caller set it. */
    static void fitTracks(TrackFit fit, GFitTrack[] tracks, int[] flags, GFitEvent ev, boolean zPrior, Scratch s, Row[] rows,
            boolean[] skip) {
        fitTracks(fit, tracks, flags, ev, zPrior, s, rows, null, skip);
    }

    /**
     * as above; with {@code scores} not null also the species fit of each fitted track into scores[k] (null where there is none,
     * including skipped tracks).
     */
    static void fitTracks(TrackFit fit, GFitTrack[] tracks, int[] flags, GFitEvent ev, boolean zPrior, Scratch s, Row[] rows,
            SpeciesScores[] scores, boolean[] skip) {
        int maxHits = 0;
        for (GFitTrack t : tracks) maxHits = Math.max(maxHits, t.nHits());
        s.ensure(maxHits);
        double ze = ev.ze;
        for (int k = 0; k < tracks.length; k++) {
            if (skip != null && skip[k]) continue;
            GFitTrack t = tracks[k];
            ev.ze = zPrior ? ze : Double.isFinite(t.seedZ) ? t.seedZ : 0.0;
            try {
                s.r.clear();
                int added = fit.fit(t, ev, zPrior, s.ws, s.r);
                rows[k] = Row.of(t.trackid, s.r, flags[k], added, fit.atof(s.r, ev, s), fit.beam());
                if (scores != null) {
                    SpeciesScores sc = new SpeciesScores();
                    s.zPrior = zPrior;
                    try {
                        scores[k] = fit.score(t, ev, s, sc) ? sc : null;
                    } catch (RuntimeException e) {      // a scoring failure leaves the fit row alone: the species rows of the track are status 3
                        LOGGER.log(Level.FINE, "ALERT species scoring failed for track " + t.trackid, e);
                        scores[k] = null;
                    }
                }
            } catch (RuntimeException e) {
                LOGGER.log(Level.FINE, "ALERT global fit failed for track " + t.trackid, e);
                GFitResult bad = s.r;
                bad.clear();
                bad.status = 4;
                rows[k] = Row.of(t.trackid, bad, flags[k], 0, new int[] {-1, -1, -1}, fit.beam());
            }
        }
        ev.ze = ze;
    }

    /** one AHDC::gtrack row (bank definition in etc/bankdefs/hipo4/alert.json). */
    static final class Row {
        int trackid, status, flags, nHits, nAdded, nIter, nMin, atofSector, atofLayer, atofComp;
        double x, y, z, px, py, pz, d0, phi0, p, z0, theta, cost;
        double pDedx = Double.NaN, sigPDedx = Double.NaN;
        final double[] cov = new double[15];

        /** row of a fit result: state, momentum and covariance only for status 0 (NaN otherwise). */
        static Row of(int trackid, GFitResult r, int flags, int added, int[] atof, double[] beam) {
            Row w = new Row();
            w.trackid = trackid;
            w.status = r.status;
            w.flags = r.flags | flags;
            w.cost = r.status == 2 || r.status == 4 ? Double.NaN : r.cost;
            w.nHits = r.nh; w.nAdded = added; w.nIter = r.niter; w.nMin = r.nmin;
            w.pDedx = 1000.0 * r.pDedx; w.sigPDedx = 1000.0 * r.sigPDedx;      // GeV to MeV as p; NaN unless gfitDedx
            w.atofSector = atof[0]; w.atofLayer = atof[1]; w.atofComp = atof[2];
            if (r.status != 0) {
                w.x = w.y = w.z = w.px = w.py = w.pz = w.d0 = w.phi0 = w.p = w.z0 = w.theta = Double.NaN;
                Arrays.fill(w.cov, Double.NaN);
                return w;
            }
            double[] u = r.u;
            double ph = u[1], th = u[4], pm = 1000.0 * Math.exp(u[2]);
            w.d0 = u[0];
            w.phi0 = ph - 2 * Math.PI * Math.floor((ph + Math.PI) / (2 * Math.PI));
            w.p = pm; w.z0 = u[3]; w.theta = th;
            w.x = beam[0] - u[0] * Math.sin(ph); w.y = beam[1] + u[0] * Math.cos(ph); w.z = u[3];
            w.px = pm * Math.sin(th) * Math.cos(ph); w.py = pm * Math.sin(th) * Math.sin(ph); w.pz = pm * Math.cos(th);
            int q = 0;
            for (int i = 0; i < 5; i++) for (int j = i; j < 5; j++) w.cov[q++] = r.cov[i * GFitConfig.NPAR + j];
            return w;
        }

        /**
         * row of a track that gfitMinHits keeps out of the fit: status {@link #STATUS_KF_ONLY}, flag {@link #FLAG_KF_ONLY}, the state of
         * AHDC::kftrack row k (NaN when k < 0; vertex x, y, z in mm, momentum in MeV; d0 and phi0 with respect to the beam), cost and covariance NaN, n_hits the
         * number of fit hits, no ATOF association.
         */
        static Row kalman(int trackid, DataBank kf, int k, int flags, int nHits, double[] beam) {
            Row w = new Row();
            w.trackid = trackid;
            w.status = STATUS_KF_ONLY;
            w.flags = flags | FLAG_KF_ONLY;
            w.cost = Double.NaN;
            w.nHits = nHits;
            w.atofSector = w.atofLayer = w.atofComp = -1;
            boolean none = k < 0;   // the track has no (valid) kftrack row: NaN state
            w.x = none ? Double.NaN : kf.getFloat("x", k); w.y = none ? Double.NaN : kf.getFloat("y", k); w.z = none ? Double.NaN : kf.getFloat("z", k);
            w.px = none ? Double.NaN : kf.getFloat("px", k); w.py = none ? Double.NaN : kf.getFloat("py", k); w.pz = none ? Double.NaN : kf.getFloat("pz", k);
            w.p = Math.sqrt(w.px * w.px + w.py * w.py + w.pz * w.pz);
            w.phi0 = Math.atan2(w.py, w.px);
            w.theta = Math.atan2(Math.hypot(w.px, w.py), w.pz);
            w.d0 = -(w.x - beam[0]) * Math.sin(w.phi0) + (w.y - beam[1]) * Math.cos(w.phi0);
            w.z0 = w.z;
            Arrays.fill(w.cov, Double.NaN);
            return w;
        }

        static final String[] COV = {"c00", "c01", "c02", "c03", "c04", "c11", "c12", "c13", "c14", "c22", "c23", "c24", "c33", "c34", "c44"};

        void write(DataBank b, int k) {
            b.setInt("trackid", k, trackid);
            b.setByte("status", k, (byte) status);
            b.setShort("flags", k, (short) flags);
            b.setFloat("x", k, (float) x); b.setFloat("y", k, (float) y); b.setFloat("z", k, (float) z);
            b.setFloat("px", k, (float) px); b.setFloat("py", k, (float) py); b.setFloat("pz", k, (float) pz);
            b.setFloat("d0", k, (float) d0); b.setFloat("phi0", k, (float) phi0); b.setFloat("p", k, (float) p);
            b.setFloat("z0", k, (float) z0); b.setFloat("theta", k, (float) theta);
            for (int i = 0; i < 15; i++) b.setFloat(COV[i], k, (float) cov[i]);
            b.setFloat("cost", k, (float) cost);
            b.setShort("n_hits", k, (short) nHits); b.setShort("n_added", k, (short) nAdded);
            b.setShort("n_iter", k, (short) nIter); b.setShort("n_min", k, (short) nMin);
            b.setByte("atof_sector", k, (byte) atofSector); b.setByte("atof_layer", k, (byte) atofLayer);
            b.setByte("atof_component", k, (byte) atofComp);
            b.setFloat("p_dedx", k, (float) pDedx); b.setFloat("sig_p_dedx", k, (float) sigPDedx);
        }
    }
}
