package org.jlab.analysis.eventmerger;

import java.io.File;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import org.jlab.detector.base.DetectorType;
import org.jlab.detector.pulse.ModeAHDC;
import org.jlab.detector.pulse.Pulse;
import org.jlab.io.base.DataBank;
import org.jlab.io.base.DataEvent;
import org.jlab.io.hipo.HipoDataBank;
import org.jlab.io.hipo.HipoDataEvent;
import org.jlab.io.hipo.HipoDataSync;
import org.jlab.jnp.hipo4.data.Bank;
import org.jlab.jnp.hipo4.data.Event;
import org.jlab.jnp.hipo4.data.Schema;
import org.jlab.jnp.hipo4.data.SchemaFactory;
import org.junit.BeforeClass;
import org.junit.Test;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertTrue;

/**
 * Tests of the ALERT (AHDC::wf, ATOF::tdc) background merging on synthetic banks
 */
public class AlertMergerTest {

    private static final String[] ORDERS = {"NOMINAL","BGADDED_NOMINAL","BGREMOVED","BGREMOVED_BG"};
    private static final int NS = ADCTDCMerger.WF.NSAMPLES;

    private static SchemaFactory schema;

    @BeforeClass
    public static void loadSchema() {
        File dir = new File(System.getProperty("user.dir")).getAbsoluteFile();
        while(dir!=null && !new File(dir, "etc/bankdefs/hipo4").isDirectory()) dir = dir.getParentFile();
        assertNotNull("etc/bankdefs/hipo4 not found above " + System.getProperty("user.dir"), dir);
        schema = new SchemaFactory();
        schema.initFromDirectory(new File(dir, "etc/bankdefs/hipo4").getPath());
    }

    // ---------------------------------------------------------------- helpers

    private static DataEvent newEvent() {
        DataEvent event = new HipoDataEvent(new Event(1<<20), schema);
        DataBank run = event.createBank("RUN::config", 1);
        run.setInt("run", 0, 11);
        run.setInt("event", 0, 1);
        event.appendBank(run);
        return event;
    }

    private static int[] flat(int ped) {
        int[] s = new int[NS];
        Arrays.fill(s, ped);
        return s;
    }

    private static void appendWF(DataEvent event, int[][] chan, long[] ts, int[] time, int[][] samples) {
        DataBank b = event.createBank("AHDC::wf", chan.length);
        for(int r=0; r<chan.length; r++) {
            b.setByte("sector",     r, (byte) chan[r][0]);
            b.setByte("layer",      r, (byte) chan[r][1]);
            b.setShort("component", r, (short) chan[r][2]);
            b.setByte("order",      r, (byte) chan[r][3]);
            b.setLong("timestamp",  r, ts[r]);
            for(int i=0; i<NS; i++) b.setShort("s"+(i+1), r, (short) samples[r][i]);
            b.setInt("time",        r, time[r]);
        }
        event.appendBank(b);
    }

    // rows: {sector, layer, component, order, TDC, ToT, trigger}, timestamp = 1000*row + 7
    private static void appendATOF(DataEvent event, int[][] rows) {
        DataBank b = event.createBank("ATOF::tdc", rows.length);
        for(int r=0; r<rows.length; r++) {
            b.setByte("sector",     r, (byte) rows[r][0]);
            b.setByte("layer",      r, (byte) rows[r][1]);
            b.setShort("component", r, (short) rows[r][2]);
            b.setByte("order",      r, (byte) rows[r][3]);
            b.setInt("TDC",         r, rows[r][4]);
            b.setInt("ToT",         r, rows[r][5]);
            b.setLong("timestamp",  r, 1000L*r + 7);
            b.setInt("trigger",     r, rows[r][6]);
        }
        event.appendBank(b);
    }

    private static EventMerger merger(boolean suppress, boolean order, String... dets) {
        return new EventMerger(dets, schema, ORDERS, suppress, order);
    }

    private static void assertSameRow(Bank a, int ra, Bank b, int rb) {
        Schema s = a.getSchema();
        for(int e=0; e<s.getElements(); e++) {
            String name = s.getElementName(e);
            if(s.getType(e)==8)
                assertEquals(name + " row " + ra, a.getLong(name, ra), b.getLong(name, rb));
            else
                assertEquals(name + " row " + ra, a.getValue(name, ra), b.getValue(name, rb), 0.0);
        }
    }

    private static void assertSameBank(DataBank expected, DataBank actual) {
        assertNotNull(actual);
        Bank a = ((HipoDataBank) expected).getBank();
        Bank b = ((HipoDataBank) actual).getBank();
        assertEquals(a.getRows(), b.getRows());
        for(int r=0; r<a.getRows(); r++) assertSameRow(a, r, b, r);
    }

    private static int[][] mcSamples() {
        int[][] s = new int[3][];
        for(int r=0; r<3; r++) {
            s[r] = flat(100 + r);
            s[r][1] = 99 + r; s[r][2] = 101 + r;
            for(int i=8; i<16; i++) s[r][i] += 600 - 40*Math.abs(i-11) + 10*r;
        }
        return s;
    }

    private static final int[][] MC_CHAN = {{1,11,5,0},{1,21,7,0},{1,11,6,0}};
    private static final long[]  MC_TS   = {0x12345L, 0x22342L, 0x32340L};
    private static final int[]   MC_TIME = {0, 0, 1};

    private static ADCTDCMerger.WF readWF(DataEvent event, int row) {
        ADCTDCMerger m = new ADCTDCMerger(new EventMergerConstants(), event, Arrays.asList(event));
        ADCTDCMerger.WF wf = m.new WF(DetectorType.AHDC);
        wf.readFromBank(event.getBank("AHDC::wf"), row);
        return wf;
    }

    // ---------------------------------------------------------------- tests

    /** identity_empty_bg: MC + bg event without ALERT banks -> AHDC::wf and ATOF::tdc unchanged */
    @Test
    public void identityEmptyBackground() {
        DataEvent mc = newEvent();
        appendWF(mc, MC_CHAN, MC_TS, MC_TIME, mcSamples());
        appendATOF(mc, new int[][]{{1,0,10,0,1000,500,3},{1,0,10,1,1100,40000,3},{1,0,10,0,1300,200,3},{2,3,4,0,900,700,3}});
        DataBank wf0  = mc.getBank("AHDC::wf");
        DataBank tdc0 = mc.getBank("ATOF::tdc");

        EventMerger merger = merger(false, true, "AHDC", "ATOF");
        merger.setTimeShift(DetectorType.AHDC, -150);
        merger.setTimeShift(DetectorType.ATOF, 400);
        merger.mergeEvents(mc, Arrays.asList(newEvent(), newEvent()));

        assertSameBank(wf0,  mc.getBank("AHDC::wf"));
        assertSameBank(tdc0, mc.getBank("ATOF::tdc"));
    }

    /** "ALL" does not select ALERT detectors: ALERT banks are not merged */
    @Test
    public void allDoesNotMergeAlert() {
        DataEvent mc = newEvent();
        appendWF(mc, MC_CHAN, MC_TS, MC_TIME, mcSamples());
        appendATOF(mc, new int[][]{{1,0,10,0,1000,500,3}});
        DataBank wf0  = mc.getBank("AHDC::wf");
        DataBank tdc0 = mc.getBank("ATOF::tdc");

        DataEvent bg = newEvent();
        appendWF(bg, new int[][]{{1,11,5,0},{2,11,9,0}}, new long[]{0,0}, new int[]{0,0}, new int[][]{flat(300), flat(300)});
        appendATOF(bg, new int[][]{{1,0,10,0,2000,300,1}});

        merger(true, true, "ALL").mergeEvents(mc, Arrays.asList(bg, newEvent()));

        assertSameBank(wf0,  mc.getBank("AHDC::wf"));
        assertSameBank(tdc0, mc.getBank("ATOF::tdc"));
    }

    /** non-ALERT merging does not depend on the ALERT time shifts */
    @Test
    public void nonAlertUnchangedByAlertOptions() {
        DataBank[] out = new DataBank[2];
        for(int k=0; k<2; k++) {
            DataEvent mc = newEvent();
            DataBank b = mc.createBank("HTCC::adc", 2);
            DataEvent bg = newEvent();
            DataBank g = bg.createBank("HTCC::adc", 2);
            for(int r=0; r<2; r++) {
                b.setByte("sector", r, (byte) 1); b.setByte("layer", r, (byte) 1);
                b.setShort("component", r, (short) (r+1)); b.setInt("ADC", r, 100+r); b.setFloat("time", r, 10.5f+r);
                g.setByte("sector", r, (byte) 1); g.setByte("layer", r, (byte) 2);
                g.setShort("component", r, (short) (r+1)); g.setInt("ADC", r, 50+r); g.setFloat("time", r, 3.5f+r);
            }
            mc.appendBank(b);
            bg.appendBank(g);
            EventMerger merger = merger(true, true, "HTCC");
            if(k==1) {
                merger.setTimeShift(DetectorType.AHDC, -150);
                merger.setTimeShift(DetectorType.ATOF, 400);
            }
            merger.mergeEvents(mc, Arrays.asList(bg, newEvent()));
            out[k] = mc.getBank("HTCC::adc");
        }
        assertEquals(4, out[0].rows());
        assertSameBank(out[0], out[1]);
    }

    /** bg_only_channel: bg row on a channel without MC row -> appended after MC rows, shifted by delta */
    @Test
    public void backgroundOnlyChannel() {
        DataEvent mc = newEvent();
        appendWF(mc, MC_CHAN, MC_TS, MC_TIME, mcSamples());
        DataBank wf0 = mc.getBank("AHDC::wf");

        int[] bgs = flat(280);
        bgs[12] = 900;
        long bgTs = 0xABC8L | 3;    // phase 3
        DataEvent bg = newEvent();
        appendWF(bg, new int[][]{{1,31,2,0}}, new long[]{bgTs}, new int[]{2}, new int[][]{bgs});

        EventMerger merger = merger(false, true, "AHDC");
        merger.setTimeShift(DetectorType.AHDC, -150);
        merger.mergeEvents(mc, Arrays.asList(bg, newEvent()));

        DataBank out = mc.getBank("AHDC::wf");
        assertEquals(4, out.rows());
        Bank a = ((HipoDataBank) wf0).getBank();
        Bank b = ((HipoDataBank) out).getBank();
        for(int r=0; r<3; r++) assertSameRow(a, r, b, r);
        // 3*8 - 150 = -126 ns = -3 samples + 18 ns -> phase round(18/8) = 2
        assertEquals(31, out.getByte("layer", 3));
        assertEquals(0, out.getByte("order", 3));   // ALERT order is not labeled
        assertEquals(2 - 3, out.getInt("time", 3));
        assertEquals(0xABC8L | 2, out.getLong("timestamp", 3));
        for(int i=0; i<NS; i++) assertEquals(bgs[i], out.getShort("s"+(i+1), 3));
        assertEquals(1, merger.getWFMergeLog().bgRows);
        assertEquals(0, merger.getWFMergeLog().summedRows);
    }

    /** time shift: whole samples to time, remainder to the 8 ns phase, 48 ns carry, residual <= 4 ns */
    @Test
    public void shiftCarryAndResidual() {
        for(int phase=0; phase<8; phase++) {
            for(int delta=-300; delta<=300; delta++) {
                DataEvent ev = newEvent();
                long ts = 0x7F0L | phase;
                appendWF(ev, new int[][]{{1,11,1,0}}, new long[]{ts}, new int[]{5}, new int[][]{flat(100)});
                ADCTDCMerger.WF wf = readWF(ev, 0);
                wf.shift(delta);
                int newPhase = (int) (wf.getTimestamp() & 7);
                assertTrue(newPhase>=0 && newPhase<6);
                assertEquals(0x7F0L, wf.getTimestamp() & ~7L);
                double moved = (wf.getTime()-5)*48.0 + (newPhase-phase)*8.0;
                assertTrue("phase " + phase + " delta " + delta + " moved " + moved, Math.abs(moved-delta)<=4.0);
            }
        }
        // explicit carry: phase 5 + 6 ns = 46 ns -> phase 6 -> next sample, phase 0
        DataEvent ev = newEvent();
        appendWF(ev, new int[][]{{1,11,1,0}}, new long[]{5}, new int[]{0}, new int[][]{flat(100)});
        ADCTDCMerger.WF wf = readWF(ev, 0);
        wf.shift(6);
        assertEquals(1, wf.getTime());
        assertEquals(0, wf.getTimestamp());
    }

    /** shared_channel_sum: MC window kept, s_out = s_mc - ped_mc + s_bg[i+k], clipped */
    @Test
    public void sharedChannelSum() {
        int[] mcs = flat(100);
        mcs[0] = 99; mcs[1] = 101; mcs[2] = 101; mcs[3] = 102;       // ped_mc = 100.75
        for(int i=8; i<16; i++) mcs[i] = 100 + 500 - 50*Math.abs(i-11);
        mcs[10] = 4000;                                               // + bg -> above 4095
        mcs[20] = 40;                                                 // with bg[21] = 20 -> below 0
        int[] bgs = new int[NS];
        for(int j=0; j<NS; j++) bgs[j] = 300 + (j%5);
        bgs[21] = 20;
        long mcTs = 0x1000L | 2, bgTs = 0x2000L | 2;

        DataEvent mc = newEvent();
        appendWF(mc, new int[][]{{1,11,5,0}}, new long[]{mcTs}, new int[]{0}, new int[][]{mcs});
        DataEvent bg = newEvent();
        appendWF(bg, new int[][]{{1,11,5,0}}, new long[]{bgTs}, new int[]{1}, new int[][]{bgs});

        // dt = (0-1)*48 + (2-2)*8 + 96 = 48 ns -> k = 1
        double delta = -96;
        assertEquals(1, readWF(mc, 0).sampleOffset(readWF(bg, 0), delta));
        assertEquals(1, readWF(mc, 0).sampleOffset(readWF(bg, 0), -100));   // 52 ns
        assertEquals(2, readWF(mc, 0).sampleOffset(readWF(bg, 0), -130));   // 82 ns
        assertEquals(0, readWF(mc, 0).sampleOffset(readWF(bg, 0), -60));    // 12 ns

        EventMerger merger = merger(false, true, "AHDC");
        merger.setTimeShift(DetectorType.AHDC, delta);
        merger.mergeEvents(mc, Arrays.asList(bg, newEvent()));

        DataBank out = mc.getBank("AHDC::wf");
        assertEquals(1, out.rows());
        assertEquals(0, out.getInt("time", 0));
        assertEquals(mcTs, out.getLong("timestamp", 0));
        double pedMc = 100.75, pedBg = (300+301+302+303)/4.0;
        for(int i=0; i<NS; i++) {
            double b = (i+1<NS) ? bgs[i+1] : pedBg;
            long expected = Math.max(0, Math.min(4095, Math.round(mcs[i] - pedMc + b)));
            assertEquals("sample " + i, expected, out.getShort("s"+(i+1), 0));
        }
        assertEquals(4095, out.getShort("s11", 0));
        assertEquals(0, out.getShort("s21", 0));
        ADCTDCMerger.WFMergeLog log = merger.getWFMergeLog();
        assertEquals(1, log.summedRows);
        assertEquals(0, log.bgRows);
        assertEquals(1, log.droppedSamples);
        assertEquals(2, log.clippedSamples);
    }

    /** hitn_preserved: after merge and AHDC pulse extraction, MC rows keep their AHDC::adc row */
    @Test
    public void hitnPreserved() {
        DataEvent mc = newEvent();
        appendWF(mc, MC_CHAN, MC_TS, MC_TIME, mcSamples());
        DataEvent ref = newEvent();
        appendWF(ref, MC_CHAN, MC_TS, MC_TIME, mcSamples());
        new ModeAHDC().update(NS, null, ref, "AHDC::wf", "AHDC::adc");
        DataBank adc0 = ref.getBank("AHDC::adc");
        assertEquals(3, adc0.rows());

        DataEvent bg = newEvent();
        appendWF(bg, new int[][]{{2,41,3,0},{1,21,7,0},{3,51,8,0}}, new long[]{1,2,3}, new int[]{0,0,0},
                 new int[][]{flat(300), flat(310), flat(320)});
        EventMerger merger = merger(false, true, "AHDC");
        merger.setTimeShift(DetectorType.AHDC, -24);
        merger.mergeEvents(mc, Arrays.asList(bg, newEvent()));
        new ModeAHDC().update(NS, null, mc, "AHDC::wf", "AHDC::adc");

        DataBank adc = mc.getBank("AHDC::adc");
        assertEquals(5, adc.rows());
        for(int r=0; r<3; r++) {
            assertEquals(adc0.getByte("sector", r),     adc.getByte("sector", r));
            assertEquals(adc0.getByte("layer", r),      adc.getByte("layer", r));
            assertEquals(adc0.getShort("component", r), adc.getShort("component", r));
        }
        assertEquals(41, adc.getByte("layer", 3));
        assertEquals(51, adc.getByte("layer", 4));
    }

    /** atof_tot_kept: every hit kept with -s 0, ToT/timestamp/trigger copied, bg TDC shifted, multi-hit order */
    @Test
    public void atofMultiHit() {
        int[][] mcRows = {{1,0,10,0,1000,500,3},{1,0,10,1,1050,600,3}};
        int[][] bgRows = {{1,0,10,0,1500,40000,5},{4,2,3,0,800,250,5},{1,0,10,0,700,350,5}};
        int shift = 400;

        // preserved order: MC rows first, then bg rows in input order
        DataEvent mc = newEvent();
        appendATOF(mc, mcRows);
        DataEvent bg = newEvent();
        appendATOF(bg, bgRows);
        EventMerger merger = merger(false, true, "ATOF");
        merger.setTimeShift(DetectorType.ATOF, shift);
        merger.mergeEvents(mc, Arrays.asList(bg, newEvent()));
        DataBank out = mc.getBank("ATOF::tdc");
        assertEquals(5, out.rows());
        for(int r=0; r<5; r++) {
            boolean isBg = r>=2;
            int[] in = isBg ? bgRows[r-2] : mcRows[r];
            int inRow = isBg ? r-2 : r;
            assertEquals(in[0], out.getByte("sector", r));
            assertEquals(in[1], out.getByte("layer", r));
            assertEquals(in[2], out.getShort("component", r));
            assertEquals(in[3], out.getByte("order", r));
            assertEquals(in[4] + (isBg ? shift : 0), out.getInt("TDC", r));
            assertEquals(in[5], out.getInt("ToT", r));
            assertEquals(1000L*inRow + 7, out.getLong("timestamp", r));
            assertEquals(in[6], out.getInt("trigger", r));
        }

        // sorted order (-l 0): by sector, layer, component, order, TDC
        mc = newEvent();
        appendATOF(mc, mcRows);
        bg = newEvent();
        appendATOF(bg, bgRows);
        merger = merger(false, false, "ATOF");
        merger.setTimeShift(DetectorType.ATOF, shift);
        merger.mergeEvents(mc, Arrays.asList(bg, newEvent()));
        out = mc.getBank("ATOF::tdc");
        assertEquals(5, out.rows());
        int[][] expected = {{1,10,0,1000},{1,10,0,1100},{1,10,0,1900},{1,10,1,1050},{4,3,0,1200}};
        for(int r=0; r<5; r++) {
            assertEquals(expected[r][0], out.getByte("sector", r));
            assertEquals(expected[r][1], out.getShort("component", r));
            assertEquals(expected[r][2], out.getByte("order", r));
            assertEquals(expected[r][3], out.getInt("TDC", r));
        }

        // default suppression (no shift) keeps only the earliest hit per channel: on (1,0,10,0)
        // the bg hit at 700 wins over MC 1000 and bg 1500; removed hits are not written for
        // ALERT (no order label), even when BGREMOVED is selected
        mc = newEvent();
        appendATOF(mc, mcRows);
        bg = newEvent();
        appendATOF(bg, bgRows);
        merger(true, true, "ATOF").mergeEvents(mc, Arrays.asList(bg, newEvent()));
        out = mc.getBank("ATOF::tdc");
        assertEquals(3, out.rows());
        assertEquals(1050, out.getInt("TDC", 0));
        assertEquals(800,  out.getInt("TDC", 1));
        assertEquals(700,  out.getInt("TDC", 2));
    }

    /** multi_bg_tail: -xAHDC 2 superposes (s_bg - ped_quiet) on MC+BG and BG+BG channels keeping 1 ped_quiet and MC rows first */
    @Test
    public void multiBackgroundTailSuperposition() {
        double pedQuiet = 267.0;
        int[] mcS = flat(302);
        mcS[9] = 900; mcS[10] = 1100; // MC signal row on (1,11,5,0), nSig = 30
        DataEvent mc = newEvent();
        appendWF(mc, new int[][]{{1,11,5,0},{1,21,7,0}}, new long[]{0L, 0L}, new int[]{0, 0},
                 new int[][]{mcS, flat(302)});

        // bg1 hits MC ch (1,11,5,0) with tail +80 at [0..3], and new ch (1,31,9,0) with tail +100 at [0..3]
        int[] b1mc = flat(267); for (int i = 0; i < 4; i++) b1mc[i] += 80 - 15 * i;
        int[] b1bg = flat(267); for (int i = 0; i < 4; i++) b1bg[i] += 100 - 20 * i;
        DataEvent bg1 = newEvent();
        appendWF(bg1, new int[][]{{1,11,5,0},{1,31,9,0}}, new long[]{0L, 0L}, new int[]{0, 0},
                 new int[][]{b1mc, b1bg});

        // bg2 hits BOTH channels again: +50 tail on (1,11,5,0) and +60 tail on (1,31,9,0)
        int[] b2mc = flat(267); for (int i = 0; i < 4; i++) b2mc[i] += 50 - 10 * i;
        int[] b2bg = flat(267); for (int i = 0; i < 4; i++) b2bg[i] += 60 - 10 * i;
        DataEvent bg2 = newEvent();
        appendWF(bg2, new int[][]{{1,11,5,0},{1,31,9,0}}, new long[]{0L, 0L}, new int[]{0, 0},
                 new int[][]{b2mc, b2bg});

        EventMerger merger = merger(false, true, "AHDC");
        merger.setXAHDC(2);
        merger.setAhdcPedQuiet(pedQuiet);
        merger.mergeEvents(mc, Arrays.asList(bg1, bg2));

        DataBank out = mc.getBank("AHDC::wf");
        // 2 MC rows (indices 0,1 unchanged) + 1 shared BG row (index 2, NOT duplicated!)
        assertEquals(3, out.rows());
        assertEquals(11, out.getByte("layer", 0));
        assertEquals(5,  out.getShort("component", 0));
        assertEquals(21, out.getByte("layer", 1));
        assertEquals(7,  out.getShort("component", 1));
        assertEquals(31, out.getByte("layer", 2));
        assertEquals(9,  out.getShort("component", 2));

        // On MC row 0: s0 = mcS[0]-302 + b1mc[0] + (b2mc[0] - 267) = 267 + 80 + 50 = 397
        assertEquals(397, out.getShort("s1", 0));
        assertEquals(267, out.getShort("s5", 0)); // quiet sample preserves single pedQuiet = 267
        assertEquals(1100 - 302 + 267, out.getShort("s11", 0)); // MC peak preserved above pedQuiet

        // On BG-only row 2: s0 = b1bg[0] + (b2bg[0] - 267) = 267 + 100 + 60 = 427
        assertEquals(427, out.getShort("s1", 2));
        assertEquals(267, out.getShort("s5", 2)); // quiet sample preserves single pedQuiet = 267
    }

    /** atof_shifted_neg: valid ATOF::tdc (>0 pre-shift) shifted <= 0 survives; INT_MIN and pre-shift <=0 drop; stale ATOF::hits removed */
    @Test
    public void atofNegativeShiftedTdcSurvives() {
        DataEvent mc = newEvent();
        appendATOF(mc, new int[][]{{1,0,10,0,6000,500,3},{1,0,10,1,Integer.MIN_VALUE,0,3}});
        DataBank staleHits = mc.createBank("ATOF::hits", 1);
        staleHits.setInt("sector", 0, 1);
        mc.appendBank(staleHits);

        DataEvent bg1 = newEvent();
        appendATOF(bg1, new int[][]{{2,1,5,0,2000,800,5},{3,2,1,0,12000,900,5}});
        DataEvent bg2 = newEvent();
        appendATOF(bg2, new int[][]{{4,0,2,0,4000,700,5},{5,1,3,0,-5,100,5}}); // -5 pre-shift invalid

        EventMerger merger = merger(false, true, "ATOF");
        merger.setXATOF(2);
        merger.setTimeShift(DetectorType.ATOF, -5878);
        merger.mergeEvents(mc, Arrays.asList(bg1, bg2));

        assertTrue("stale ATOF::hits removed", !mc.hasBank("ATOF::hits"));
        DataBank out = mc.getBank("ATOF::tdc");
        // MC row 0 (6000) + bg1 rows (2000-5878=-3878, 12000-5878=6122) + bg2 row 0 (4000-5878=-1878) = 4 rows
        assertEquals(4, out.rows());
        assertEquals(6000,  out.getInt("TDC", 0));
        assertEquals(-3878, out.getInt("TDC", 1));
        assertEquals(6122,  out.getInt("TDC", 2));
        assertEquals(-1878, out.getInt("TDC", 3));
    }

    /** split_scale_fetch: -xAHDC 3 -xATOF 2 fetches max(3,2)=3 bg events (not 2*scale=6) and passes exact slices */
    @Test
    public void splitScaleExactSlices() {
        DataEvent mc = newEvent();
        appendWF(mc, new int[][]{{1,11,1,0}}, new long[]{0L}, new int[]{0}, new int[][]{flat(302)});
        appendATOF(mc, new int[][]{{1,0,10,0,6000,500,3}});

        DataEvent b1 = newEvent();
        appendWF(b1, new int[][]{{1,21,1,0}}, new long[]{0L}, new int[]{0}, new int[][]{flat(267)});
        appendATOF(b1, new int[][]{{2,0,1,0,7000,500,5}});
        DataEvent b2 = newEvent();
        appendWF(b2, new int[][]{{1,31,1,0}}, new long[]{0L}, new int[]{0}, new int[][]{flat(267)});
        appendATOF(b2, new int[][]{{3,0,1,0,7100,500,5}});
        DataEvent b3 = newEvent();
        appendWF(b3, new int[][]{{1,41,1,0}}, new long[]{0L}, new int[]{0}, new int[][]{flat(267)});
        appendATOF(b3, new int[][]{{4,0,1,0,7200,500,5}});

        EventMerger merger = merger(false, true, "AHDC", "ATOF");
        merger.setXAHDC(3);
        merger.setXATOF(2);
        merger.mergeEvents(mc, Arrays.asList(b1, b2, b3));

        assertEquals(4, mc.getBank("AHDC::wf").rows()); // 1 MC + 3 AHDC bg slices
        assertEquals(3, mc.getBank("ATOF::tdc").rows()); // 1 MC + 2 ATOF bg slices
    }

    /** storedSamples handles padded trailing zeros (< 30 samples) cleanly across addBackground and addBackgroundTail */
    @Test
    public void sharedChannelStoredSamples() {
        int[] mcS = new int[NS]; // nSig = 25 (last 5 trailing zeros)
        Arrays.fill(mcS, 0, 25, 302);
        mcS[8] = 800;

        DataEvent mc = newEvent();
        appendWF(mc, new int[][]{{1,11,5,0}}, new long[]{0L}, new int[]{0}, new int[][]{mcS});

        int[] bg1S = new int[NS]; // nBg1 = 22 (last 8 trailing zeros), pulse +40 at [12..15] (beyond NPED=4)
        Arrays.fill(bg1S, 0, 22, 267);
        for (int i = 12; i < 16; i++) bg1S[i] += 40;
        DataEvent bg1 = newEvent();
        appendWF(bg1, new int[][]{{1,11,5,0}}, new long[]{0L}, new int[]{0}, new int[][]{bg1S});

        int[] bg2S = new int[NS]; // nBg2 = 20 (last 10 trailing zeros), pulse +25 at [12..15]
        Arrays.fill(bg2S, 0, 20, 267);
        for (int i = 12; i < 16; i++) bg2S[i] += 25;
        DataEvent bg2 = newEvent();
        appendWF(bg2, new int[][]{{1,11,5,0}}, new long[]{0L}, new int[]{0}, new int[][]{bg2S});

        EventMerger merger = merger(false, true, "AHDC");
        merger.setXAHDC(2);
        merger.setAhdcPedQuiet(267.0);
        merger.mergeEvents(mc, Arrays.asList(bg1, bg2));

        DataBank out = mc.getBank("AHDC::wf");
        assertEquals(1, out.rows());
        assertEquals(267 + 40 + 25, out.getShort("s13", 0));
        assertEquals(800 - 302 + 267, out.getShort("s9", 0));
        // Samples 21..25 (1-based) exceed nBg1/nBg2 but are <= nSig: must receive bgPed=267 (no negative dip)
        assertEquals(267, out.getShort("s24", 0));
        // Samples 26..30 (1-based) exceed nSig=25: trailing padded zeros remain untouched at 0
        assertEquals(0, out.getShort("s26", 0));
        assertEquals(0, out.getShort("s30", 0));
    }

    /** setBgFiles + mergeEvents(DataEvent) fetches max(xAHDC,xATOF) events (not 2*scale) and mixes files */
    @Test
    public void splitScaleFileFetch() throws Exception {
        Path tmp = Files.createTempDirectory("alert-merger-test-");
        try {
            Path bgA = tmp.resolve("bgA.hipo");
            Path bgB = tmp.resolve("bgB.hipo");

            HipoDataSync wA = new HipoDataSync(schema);
            wA.open(bgA.toString());
            for (int i = 0; i < 2; i++) {
                DataEvent e = newEvent();
                appendWF(e, new int[][]{{1,21,i+1,0}}, new long[]{0L}, new int[]{0}, new int[][]{flat(267)});
                appendATOF(e, new int[][]{{2,0,i+1,0,7000+i,500,5}});
                wA.writeEvent(e);
            }
            wA.close();

            HipoDataSync wB = new HipoDataSync(schema);
            wB.open(bgB.toString());
            for (int i = 0; i < 2; i++) {
                DataEvent e = newEvent();
                appendWF(e, new int[][]{{1,31,i+1,0}}, new long[]{0L}, new int[]{0}, new int[][]{flat(267)});
                appendATOF(e, new int[][]{{3,0,i+1,0,7100+i,500,5}});
                wB.writeEvent(e);
            }
            wB.close();

            DataEvent mc = newEvent();
            appendWF(mc, new int[][]{{1,11,1,0}}, new long[]{0L}, new int[]{0}, new int[][]{flat(302)});
            appendATOF(mc, new int[][]{{1,0,10,0,6000,500,3}});
            DataBank staleAhdc = mc.createBank("AHDC::hits", 1);
            mc.appendBank(staleAhdc);
            DataBank staleAtof = mc.createBank("ATOF::hits", 1);
            mc.appendBank(staleAtof);

            EventMerger merger = merger(false, true, "AHDC", "ATOF");
            merger.setXAHDC(3);
            merger.setXATOF(2);
            merger.setMixBgFiles(true);
            assertTrue(merger.setBgFiles(Arrays.asList(bgA.toString(), bgB.toString()), 1, false));
            assertTrue(merger.mergeEvents(mc));
            merger.closeBgReaders();

            assertTrue("stale AHDC::hits stripped", !mc.hasBank("AHDC::hits"));
            assertTrue("stale ATOF::hits stripped", !mc.hasBank("ATOF::hits"));
            // 1 MC + 3 bg AHDC rows (2 from bgA/bgB alternating: slot 0=bgA, 1=bgB, 2=bgA)
            assertEquals(4, mc.getBank("AHDC::wf").rows());
            // 1 MC + 2 bg ATOF rows (bgA, bgB)
            assertEquals(3, mc.getBank("ATOF::tdc").rows());
            assertEquals(21, mc.getBank("AHDC::wf").getByte("layer", 1));
            assertEquals(31, mc.getBank("AHDC::wf").getByte("layer", 2));
            assertEquals(21, mc.getBank("AHDC::wf").getByte("layer", 3));
        } finally {
            Files.walk(tmp)
                 .sorted((a, b) -> b.compareTo(a))
                 .forEach(p -> p.toFile().delete());
        }
    }

    /** C1 & C2: MC overlap thinning uses ahdcKeepOverlap (even when keepNew=0, thinStart=0) and out-of-window j uses pedQuiet */
    @Test
    public void mcOverlapUsesKeepOverlapAndPedQuietOutOfWindow() {
        int[] mcS = new int[NS];
        Arrays.fill(mcS, 0, 20, 302);
        mcS[8] = 900;
        DataEvent mc = newEvent();
        appendWF(mc, new int[][]{{1,11,5,0}}, new long[]{0L}, new int[]{0}, new int[][]{mcS});

        // Short bg waveform (nBg = 15, shifted so k = +3 -> j >= 15 for i = 12..19) with elevated bg[0..3]=600
        int[] bgS = new int[NS];
        Arrays.fill(bgS, 0, 15, 267);
        bgS[0] = 600; bgS[1] = 560; bgS[2] = 520; bgS[3] = 480; // elevated bg.pedestal() = 540
        DataEvent bg = newEvent();
        appendWF(bg, new int[][]{{1,11,5,0},{1,21,9,0}}, new long[]{0L, 0L}, new int[]{0, 0},
                 new int[][]{bgS, flat(267)});

        EventMerger merger = merger(false, true, "AHDC");
        merger.setXAHDC(1);
        merger.setAhdcThinStart(0);
        merger.setAhdcKeepNew(0.0);     // drops new bg ch (1,21,9,0)
        merger.setAhdcKeepOverlap(1.0); // keeps overlap on MC ch (1,11,5,0)
        merger.setAhdcPedQuiet(267.0);
        merger.setTimeShift(DetectorType.AHDC, -144.0); // dt = +144 ns -> k = +3
        merger.mergeEvents(mc, Arrays.asList(bg));

        DataBank out = mc.getBank("AHDC::wf");
        assertEquals(1, out.rows()); // MC ch kept with overlap applied; new BG ch dropped
        // Sample s1 (i=0, j=3): 302 - 302 + bgS[3] = 480 (overlap applied)
        assertEquals(480, out.getShort("s1", 0));
        // Sample s19 (i=18, j=21 >= nBg=15): filled with pedQuiet=267, NOT bg.pedestal()=540
        assertEquals(267, out.getShort("s19", 0));
        assertEquals(0, out.getShort("s21", 0));
    }

    /** C3 & C4: non-ALERT bg1/bg2 respects bgScale under -xAHDC, and ped_quiet calibration rejects >= 450 plateaus */
    @Test
    public void nonAlertSlicingAndQuietUpperBound() throws Exception {
        Path tmp = Files.createTempDirectory("alert-c34-test-");
        try {
            Path bgFile = tmp.resolve("bg.hipo");
            HipoDataSync w = new HipoDataSync(schema);
            w.open(bgFile.toString());
            for (int i = 0; i < 4; i++) {
                DataEvent e = newEvent();
                int[] quiet265 = flat(265);
                int[] sat900 = flat(900); // plateau > 450 must be excluded from ped_quiet
                appendWF(e, new int[][]{{1,11,5,0},{1,11,6,0}}, new long[]{0L, 0L}, new int[]{0, 0},
                         new int[][]{quiet265, sat900});
                DataBank htcc = e.createBank("HTCC::adc", 1);
                htcc.setByte("sector", 0, (byte) 1); htcc.setByte("layer", 0, (byte) 1);
                htcc.setShort("component", 0, (short) (i + 1)); htcc.setInt("ADC", 0, 50); htcc.setFloat("time", 0, 5.0f);
                e.appendBank(htcc);
                w.writeEvent(e);
            }
            w.close();

            DataEvent mc = newEvent();
            int[] mcShort = new int[NS];
            Arrays.fill(mcShort, 0, 10, 302);
            appendWF(mc, new int[][]{{1,11,6,0}}, new long[]{0L}, new int[]{0}, new int[][]{mcShort});

            EventMerger merger = merger(false, true, "HTCC", "AHDC");
            merger.setXAHDC(3);
            assertTrue(merger.setBgFiles(Arrays.asList(bgFile.toString()), 1, false));
            assertTrue(merger.mergeEvents(mc));
            merger.closeBgReaders();

            // HTCC uses only bgScale=1 event (1 row), not all 3 events fetched for -xAHDC 3
            assertEquals(1, mc.getBank("HTCC::adc").rows());
            // Wire (1,11,6,0) only saw 900 (>=450 rejected) -> uses calibrated fallback 265 (not 267 or 900):
            // 900 + 2 * (900 - 265) = 2170
            assertEquals(2170, mc.getBank("AHDC::wf").getShort("s1", 0));
        } finally {
            Files.walk(tmp).sorted((a, b) -> b.compareTo(a)).forEach(p -> p.toFile().delete());
        }
    }

    /** All 14 stale AHDC/ALERT downstream banks and 2 ATOF downstream banks are stripped while AHDC::wf and ATOF::tdc survive */
    @Test
    public void staleBanks14Stripped() {
        String[] ahdcStale = {
            "AHDC::adc", "AHDC::hits", "AHDC::preclusters", "AHDC::clusters",
            "AHDC::interclusters", "AHDC::docaclusters", "AHDC::track", "AHDC::kftrack",
            "AHDC::mc", "AHDC::ai:prediction",
            "ALERT::projections", "ALERT::ai:pid", "ALERT::ai:prepid", "ALERT::ai:projections"
        };
        String[] atofStale = {"ATOF::hits", "ATOF::clusters"};

        DataEvent mc = newEvent();
        appendWF(mc, MC_CHAN, MC_TS, MC_TIME, mcSamples());
        appendATOF(mc, new int[][]{{1,0,10,0,1000,500,3}});
        for (String b : ahdcStale) {
            assertTrue("schema missing for " + b, schema.hasSchema(b));
            mc.appendBank(mc.createBank(b, 1));
            assertTrue("failed to append " + b, mc.hasBank(b));
        }
        for (String b : atofStale) {
            assertTrue("schema missing for " + b, schema.hasSchema(b));
            mc.appendBank(mc.createBank(b, 1));
            assertTrue("failed to append " + b, mc.hasBank(b));
        }

        DataEvent bg = newEvent();
        appendWF(bg, new int[][]{{1,31,2,0}}, new long[]{0L}, new int[]{0}, new int[][]{flat(267)});
        appendATOF(bg, new int[][]{{2,0,1,0,1200,400,1}});

        EventMerger merger = merger(false, true, "AHDC", "ATOF");
        merger.mergeEvents(mc, Arrays.asList(bg, newEvent()));

        assertTrue(mc.hasBank("AHDC::wf"));
        assertTrue(mc.hasBank("ATOF::tdc"));
        assertEquals(4, mc.getBank("AHDC::wf").rows());
        assertEquals(2, mc.getBank("ATOF::tdc").rows());
        for (String b : ahdcStale) assertFalse("stale bank not stripped: " + b, mc.hasBank(b));
        for (String b : atofStale) assertFalse("stale bank not stripped: " + b, mc.hasBank(b));
    }

    /** -ahdcSigBase preserves early bleed at time=0 while keeping s[0..3] CM subtraction for time>0 */
    @Test
    public void sigBaseTime0PreservesEarlyBleedAndKeepsTimeGt0CM() {
        int[] wireA = flat(261);
        Arrays.fill(wireA, 0, 4, 600); // base 261 + early bleed +339
        wireA[6] = 1261;

        int[] wireB = flat(285);
        Arrays.fill(wireB, 0, 4, 285); // base 261 + L42 CM offset +24
        wireB[6] = 585;

        int[] bgSamples = flat(280);
        bgSamples[6] = 350;  // aligned with wireA s[6] at time=0 (k=0)
        bgSamples[18] = 350; // aligned with wireB s[6] at time=12 (k=12)

        int[][] chans = {{1,11,5,0}, {1,42,7,0}};
        long[] ts = {0L, 0L};

        DataEvent mcWithBase = newEvent();
        appendWF(mcWithBase, chans, ts, new int[]{0, 12}, new int[][]{wireA, wireB});
        DataEvent mcNoBase = newEvent();
        appendWF(mcNoBase, chans, ts, new int[]{0, 12}, new int[][]{wireA, wireB});

        DataEvent bg = newEvent();
        appendWF(bg, chans, ts, new int[]{0, 0}, new int[][]{bgSamples, bgSamples});

        EventMerger withBase = merger(false, true, "AHDC");
        withBase.setAhdcPedQuiet(280.0);
        withBase.setAhdcTailScale(1.0);
        withBase.setAhdcSigBase(261.0);
        withBase.mergeEvents(mcWithBase, Arrays.asList(bg, newEvent()));

        EventMerger noBase = merger(false, true, "AHDC");
        noBase.setAhdcPedQuiet(280.0);
        noBase.setAhdcTailScale(1.0);
        noBase.setAhdcSigBase(-1.0);
        noBase.mergeEvents(mcNoBase, Arrays.asList(bg, newEvent()));

        DataBank outWithBase = mcWithBase.getBank("AHDC::wf");
        DataBank outNoBase = mcNoBase.getBank("AHDC::wf");
        // Wire A (time=0): 1261 - 261 + 350 = 1350 with sigBase=261, vs 1261 - 600 + 350 = 1011 with sigBase=-1
        assertTrue("Wire A peak with sigBase=261: " + outWithBase.getShort("s7", 0),
                   Math.abs(outWithBase.getShort("s7", 0) - 1350) <= 2);
        assertEquals(619, outWithBase.getShort("s1", 0)); // 600 - 261 + 280
        assertTrue("Wire A peak with sigBase=-1: " + outNoBase.getShort("s7", 0),
                   Math.abs(outNoBase.getShort("s7", 0) - 1011) <= 2);
        // Wire B (time=12 > 0): keeps s[0..3] pedestal=285 -> 585 - 285 + 350 = 650 (NOT 674)
        assertTrue("Wire B peak with sigBase=261: " + outWithBase.getShort("s7", 1),
                   Math.abs(outWithBase.getShort("s7", 1) - 650) <= 2);
        assertTrue("Wire B must not subtract sigBase=261 (would be 674): " + outWithBase.getShort("s7", 1),
                   Math.abs(outWithBase.getShort("s7", 1) - 674) > 10);
        assertTrue("Wire B peak with sigBase=-1: " + outNoBase.getShort("s7", 1),
                   Math.abs(outNoBase.getShort("s7", 1) - 650) <= 2);
    }

    private static int[] dreamPulse(int base, double amp, double t0, double tp, int nAct) {
        int[] s = new int[NS];
        for (int i = 0; i < nAct; i++) {
            double v = base;
            if (i > t0) {
                double u = (i - t0) / tp;
                v += amp * u * u * Math.exp(2.0 * (1.0 - u));
            }
            s[i] = (int) Math.round(v);
        }
        return s;
    }

    /** Slice 2: per-layer gain sag curve across L21..L51 at 300 nA (occ=0.242) and exact 1.000 inert at 75 nA (occ=0.107 <= 0.125) */
    @Test
    public void gainSagLayerCurveAnd75nAInert() {
        int[] layers = {21, 22, 31, 32, 41, 42, 51};
        double[] sag = {0.055, 0.060, 0.068, 0.075, 0.085, 0.095, 0.105, 0.110};
        int[][] chans = new int[layers.length][];
        long[] ts = new long[layers.length];
        int[] times = new int[layers.length];
        int[][] samples = new int[layers.length][];
        for (int r = 0; r < layers.length; r++) {
            chans[r] = new int[]{1, layers[r], r + 1, 0};
            ts[r] = 0L;
            times[r] = 10;
            samples[r] = dreamPulse(261, 600.0, 5.0, 4.0, 26);
        }

        DataEvent mc75 = newEvent();
        appendWF(mc75, chans, ts, times, samples);
        EventMerger m75 = merger(false, true, "AHDC");
        m75.setAhdcOccRef(0.125);
        m75.setAhdcOcc300(0.242);
        m75.setAhdcOccOverride(0.107);
        m75.setAhdcGainSag(sag);
        m75.mergeEvents(mc75, Collections.singletonList(newEvent()));

        DataBank out75 = mc75.getBank("AHDC::wf");
        assertEquals(layers.length, out75.rows());
        for (int r = 0; r < layers.length; r++) {
            for (int i = 0; i < NS; i++) {
                assertEquals("75nA inert row " + r + " s" + (i + 1), samples[r][i], out75.getShort("s" + (i + 1), r));
            }
        }

        DataEvent mc300 = newEvent();
        appendWF(mc300, chans, ts, times, samples);
        EventMerger m300 = merger(false, true, "AHDC");
        m300.setAhdcOccRef(0.125);
        m300.setAhdcOcc300(0.242);
        m300.setAhdcOccOverride(0.242);
        m300.setAhdcGainSag(sag);
        m300.mergeEvents(mc300, Collections.singletonList(newEvent()));

        DataBank out300 = mc300.getBank("AHDC::wf");
        assertEquals(layers.length, out300.rows());
        double prevRatio = 2.0;
        for (int r = 0; r < layers.length; r++) {
            double pedOut = (out300.getShort("s1", r) + out300.getShort("s2", r)
                           + out300.getShort("s3", r) + out300.getShort("s4", r)) / 4.0;
            assertTrue("s[0..3] baseline unchanged at layer " + layers[r] + ": " + pedOut,
                       Math.abs(pedOut - 261.0) <= 0.5);
            double ratio = (out300.getShort("s10", r) - 261.0) / 600.0;
            assertTrue("layer " + layers[r] + " ratio=" + ratio, ratio >= 0.88 && ratio <= 0.95);
            assertTrue("non-monotonic sag at layer " + layers[r], ratio < prevRatio);
            prevRatio = ratio;
        }

        // Default zero-suppression disabled (ahdcHcZsThr == 0): hcAlpha == 1.0 preserves low-ADC signal rows
        DataEvent mcLow = newEvent();
        int[][] lowChans = {{1, 21, 1, 0}, {1, 31, 2, 0}};
        int[][] lowSamples = {
            dreamPulse(261, 40.0, 5.0, 4.0, 26),
            dreamPulse(261, 300.0, 5.0, 4.0, 26)
        };
        appendWF(mcLow, lowChans, new long[]{0L, 0L}, new int[]{10, 10}, lowSamples);
        EventMerger mLow = merger(false, true, "AHDC");
        mLow.setAhdcOccRef(0.125);
        mLow.setAhdcOcc300(0.242);
        mLow.setAhdcOccOverride(0.242);
        mLow.setAhdcGainSag(sag);
        mLow.setAhdcTotDroopNs(19.5);
        mLow.setAhdcScJitterBaseNs(8.0);
        mLow.setAhdcScJitterLayerSlopeNs(1.5);
        mLow.mergeEvents(mcLow, Collections.singletonList(newEvent()));

        DataBank outLow = mcLow.getBank("AHDC::wf");
        assertEquals("default ahdcHcZsThr=0 must not drop signal rows", lowChans.length, outLow.rows());
        for (int r = 0; r < lowChans.length; r++) {
            assertEquals(lowChans[r][1], outLow.getByte("layer", r));
            assertEquals(lowChans[r][2], outLow.getShort("component", r));
        }
    }

    /** Regression guard (C1): HC zero-suppression drops sub-threshold AHDC::wf rows and remaps MC::True (detector=25) hitn */
    @Test
    public void mcTrueHitnRemappedOnHcZsDrop() {
        DataEvent mcZs = newEvent();
        int[][] chans = {{1, 21, 1, 0}, {1, 31, 2, 0}, {1, 41, 3, 0}};
        int[][] samples = {
            dreamPulse(261, 40.0, 5.0, 4.0, 26),
            dreamPulse(261, 300.0, 5.0, 4.0, 26),
            dreamPulse(261, 250.0, 5.0, 4.0, 26)
        };
        appendWF(mcZs, chans, new long[]{0L, 0L, 0L}, new int[]{10, 10, 10}, samples);

        DataBank mct = mcZs.createBank("MC::True", 5);
        for (int r = 0; r < 3; r++) {
            mct.setByte("detector", r, (byte) 25); // AHDC in GEMC MC::True
            mct.setInt("hitn", r, r + 1);
            mct.setInt("pid", r, 2212);
        }
        for (int r = 0; r < 2; r++) {
            mct.setByte("detector", 3 + r, (byte) 24); // ATOF in GEMC MC::True (must stay untouched)
            mct.setInt("hitn", 3 + r, r + 1);
            mct.setInt("pid", 3 + r, 2212);
        }
        mcZs.appendBank(mct);

        EventMerger mZs = merger(false, true, "AHDC");
        mZs.setAhdcOccRef(0.125);
        mZs.setAhdcOcc300(0.242);
        mZs.setAhdcOccOverride(0.242);
        mZs.setAhdcHcZsThr(80.0);
        mZs.setAhdcHcZsSig(0.0);
        mZs.mergeEvents(mcZs, Collections.singletonList(newEvent()));

        DataBank outWf = mcZs.getBank("AHDC::wf");
        assertEquals("row 0 (40 ADC) should be dropped below ahdcHcZsThr=80", 2, outWf.rows());
        assertEquals(2, outWf.getShort("component", 0));
        assertEquals(3, outWf.getShort("component", 1));

        DataBank outMct = mcZs.getBank("MC::True");
        assertEquals(0, outMct.getInt("hitn", 0));
        assertEquals(1, outMct.getInt("hitn", 1));
        assertEquals(2, outMct.getInt("hitn", 2));
        assertEquals(1, outMct.getInt("hitn", 3));
        assertEquals(2, outMct.getInt("hitn", 4));
    }

    /** Slice 2: falling-edge ToT compression shifts 150 ADC ToT by -19 +/- 5 ns and rolls off to |delta_ToT| <= 6 ns at 1000 ADC */
    @Test
    public void totCompression100To200AndHighAdcRollOff() {
        int[] p150 = dreamPulse(261, 150.0, 5.0, 4.0, 26);
        int[] p1000 = dreamPulse(261, 1000.0, 5.0, 4.0, 26);
        short[] s150Ref = new short[NS];
        short[] s1000Ref = new short[NS];
        for (int i = 0; i < NS; i++) {
            s150Ref[i] = (short) p150[i];
            s1000Ref[i] = (short) p1000[i];
        }
        ModeAHDC mode = new ModeAHDC();
        float tot150Ref = mode.extract(null, 0, 0L, 10L, s150Ref).get(0).timeOverThreshold;
        float tot1000Ref = mode.extract(null, 0, 0L, 10L, s1000Ref).get(0).timeOverThreshold;

        DataEvent mc = newEvent();
        appendWF(mc, new int[][]{{1, 21, 5, 0}, {1, 21, 6, 0}}, new long[]{0L, 0L}, new int[]{10, 10},
                 new int[][]{p150, p1000});
        ADCTDCMerger m = new ADCTDCMerger(new EventMergerConstants(), mc, Collections.singletonList(newEvent()));
        m.setAhdcOccRef(0.125);
        m.setAhdcOcc300(0.242);
        m.setAhdcOccOverride(0.242);
        m.setAhdcTotDroopNs(22.0);
        m.setAhdcTotRollKnee(300.0);
        m.setAhdcTotRollPower(2.5);
        DataBank out = m.mergeWFs(DetectorType.AHDC, null, Collections.singletonList("AHDC::wf"),
                                  Collections.singletonList(newEvent()));

        short[] s150Out = new short[NS];
        short[] s1000Out = new short[NS];
        for (int i = 0; i < NS; i++) {
            s150Out[i] = out.getShort("s" + (i + 1), 0);
            s1000Out[i] = out.getShort("s" + (i + 1), 1);
        }
        float tot150Out = mode.extract(null, 0, 0L, 10L, s150Out).get(0).timeOverThreshold;
        float tot1000Out = mode.extract(null, 0, 0L, 10L, s1000Out).get(0).timeOverThreshold;

        double delta150 = tot150Out - tot150Ref;
        double delta1000 = tot1000Out - tot1000Ref;
        assertTrue("150 ADC delta_ToT=" + delta150 + " expected -19 +/- 5 ns", Math.abs(delta150 + 19.0) <= 5.0);
        assertTrue("1000 ADC |delta_ToT|=" + Math.abs(delta1000) + " expected <= 6 ns", Math.abs(delta1000) <= 6.0);
    }

    /** Slice 2: Catmull-Rom sub-sample shift has linear leadingEdgeTime slope ~1.0, <1.5% integral drift, and s[0..3] stable */
    @Test
    public void subsampleShiftLinearityAndIntegral() {
        int nAct = 26;
        int[] refInt = dreamPulse(261, 400.0, 5.0, 4.0, nAct);
        short[] refShort = new short[NS];
        double origPosInt = 0.0;
        for (int i = 0; i < nAct; i++) {
            refShort[i] = (short) refInt[i];
            origPosInt += Math.max(0.0, refInt[i] - 261.0);
        }

        ModeAHDC mode = new ModeAHDC();
        double[] dts = {-16.0, -8.0, 8.0, 16.0};
        double[] tLeads = new double[dts.length];
        double sumY = 0.0;
        for (int k = 0; k < dts.length; k++) {
            double[] ex = new double[nAct];
            for (int i = 0; i < nAct; i++) ex[i] = refInt[i] - 261.0;
            ADCTDCMerger.shiftExcessCatmullRom(ex, nAct, dts[k] / 48.0);

            double posInt = 0.0;
            short[] shifted = new short[NS];
            for (int i = 0; i < nAct; i++) {
                posInt += Math.max(0.0, ex[i]);
                shifted[i] = (short) Math.round(261.0 + ex[i]);
            }
            double drift = Math.abs(posInt - origPosInt) / origPosInt;
            assertTrue("integral drift " + drift + " at dt=" + dts[k], drift < 0.015);
            for (int i = 0; i < 4; i++) {
                assertTrue("s[" + i + "] drifted at dt=" + dts[k] + ": " + shifted[i],
                           Math.abs(shifted[i] - 261) <= 1);
            }
            List<Pulse> pulses = mode.extract(null, 0, 0L, 10L, shifted);
            tLeads[k] = pulses.get(0).leadingEdgeTime;
            sumY += tLeads[k];
        }
        double meanY = sumY / dts.length;
        double num = 0.0, den = 0.0;
        for (int k = 0; k < dts.length; k++) {
            num += dts[k] * (tLeads[k] - meanY);
            den += dts[k] * dts[k];
        }
        double slope = num / den;
        assertTrue("leadingEdgeTime vs dt slope=" + slope + " expected 1.0 +/- 0.15", Math.abs(slope - 1.0) <= 0.15);
    }

    /** Slice 2: fractional Bernoulli mixing (-xAHDCf 1.20 -xATOFf 1.40) and azimuthal slice rotation (-bgPhiRot 1) */
    @Test
    public void fractional325nAMixingAndPhiRot() throws Exception {
        Path tmp = Files.createTempDirectory("alert-slice2-test-");
        try {
            Path bgFile = tmp.resolve("bg.hipo");
            HipoDataSync w = new HipoDataSync(schema);
            w.open(bgFile.toString());
            for (int i = 0; i < 200; i++) {
                DataEvent bg = newEvent();
                appendWF(bg,
                         new int[][]{{1, 11, 5, 0}, {1, 21, 10, 0}, {1, 31, 15, 0}, {1, 41, 20, 0}},
                         new long[]{0L, 0L, 0L, 0L},
                         new int[]{0, 0, 0, 0},
                         new int[][]{flat(267), flat(267), flat(267), flat(267)});
                appendATOF(bg, new int[][]{{1, 0, 10, 0, 7000, 500, 5}, {2, 1, 3, 0, 7100, 500, 5}});
                w.writeEvent(bg);
            }
            w.close();

            EventMerger merger = merger(false, true, "AHDC", "ATOF");
            merger.setXAHDCf(1.20);
            merger.setXATOFf(1.40);
            merger.setBgPhiRot(true);
            merger.setSeed(20261120L);
            assertTrue(merger.setBgFiles(Collections.singletonList(bgFile.toString()), 1, true));

            long totalBgWf = 0;
            long totalBgTdc = 0;
            Set<Integer> seenAhdcL11Comps = new HashSet<>();
            Set<Integer> seenAtofSectors = new HashSet<>();
            int nEvents = 1000;
            for (int ev = 0; ev < nEvents; ev++) {
                DataEvent mc = newEvent();
                appendWF(mc, new int[][]{{1, 51, 1, 0}}, new long[]{0L}, new int[]{0}, new int[][]{flat(302)});
                appendATOF(mc, new int[][]{{0, 0, 10, 0, 6000, 500, 3}});
                assertTrue(merger.mergeEvents(mc));

                DataBank outWf = mc.getBank("AHDC::wf");
                assertEquals(51, outWf.getByte("layer", 0));
                assertEquals(1, outWf.getShort("component", 0));
                totalBgWf += outWf.rows() - 1;
                for (int r = 1; r < outWf.rows(); r++) {
                    if (outWf.getByte("layer", r) == 11) {
                        seenAhdcL11Comps.add((int) outWf.getShort("component", r));
                    }
                }

                DataBank outTdc = mc.getBank("ATOF::tdc");
                totalBgTdc += outTdc.rows() - 1;
                for (int r = 1; r < outTdc.rows(); r++) {
                    seenAtofSectors.add((int) outTdc.getByte("sector", r));
                }
            }
            merger.closeBgReaders();

            double ahdcRatio = (totalBgWf / (double) nEvents) / 4.0;
            double atofRatio = (totalBgTdc / (double) nEvents) / 2.0;
            assertTrue("AHDC::wf/ev ratio=" + ahdcRatio + " expected 1.20 +/- 0.06",
                       Math.abs(ahdcRatio - 1.20) <= 0.06);
            assertTrue("ATOF::tdc/ev ratio=" + atofRatio + " expected 1.40 +/- 0.06",
                       Math.abs(atofRatio - 1.40) <= 0.06);
            assertTrue("expected rotated AHDC L11 components, got " + seenAhdcL11Comps,
                       seenAhdcL11Comps.size() > 5);
            assertTrue("expected rotated ATOF sectors, got " + seenAtofSectors,
                       seenAtofSectors.size() > 5);
        } finally {
            Files.walk(tmp).sorted((a, b) -> b.compareTo(a)).forEach(p -> p.toFile().delete());
        }
    }

    /** Wave B: hcAlpha == 0 leaves signal waveforms and MC::True untouched even with ahdcScDelayBaseNs > 0 and ahdcBgOverlapDropProb > 0 */
    @Test
    public void hcDelayAndOverlapDropInertAt75nA() {
        int[][] chans = {{1, 21, 1, 0}, {1, 31, 2, 0}};
        int[][] samples = {
            dreamPulse(261, 400.0, 6.0, 4.0, 26),
            dreamPulse(261, 350.0, 6.0, 4.0, 26)
        };
        DataEvent mc = newEvent();
        appendWF(mc, chans, new long[]{0L, 0L}, new int[]{10, 10}, samples);

        DataBank mct = mc.createBank("MC::True", 2);
        for (int r = 0; r < 2; r++) {
            mct.setByte("detector", r, (byte) 25);
            mct.setInt("hitn", r, r + 1);
            mct.setInt("pid", r, 2212);
        }
        mc.appendBank(mct);

        DataEvent bg = newEvent();
        appendWF(bg, new int[][]{{1, 21, 1, 0}}, new long[]{0L}, new int[]{10}, new int[][]{flat(261)});

        EventMerger m = merger(false, true, "AHDC");
        m.setAhdcOccRef(0.125);
        m.setAhdcOcc300(0.242);
        m.setAhdcOccOverride(0.107);
        m.setAhdcPedQuiet(261.0);
        m.setAhdcScDelayBaseNs(24.0);
        m.setAhdcBgOverlapDropProb(1.0);
        m.mergeEvents(mc, Collections.singletonList(bg));

        DataBank outWf = mc.getBank("AHDC::wf");
        assertEquals(2, outWf.rows());
        for (int r = 0; r < 2; r++) {
            assertEquals(chans[r][1], outWf.getByte("layer", r));
            assertEquals(chans[r][2], outWf.getShort("component", r));
            for (int i = 0; i < NS; i++) {
                assertEquals("row " + r + " s" + (i + 1), samples[r][i], outWf.getShort("s" + (i + 1), r));
            }
        }
        DataBank outMct = mc.getBank("MC::True");
        assertEquals(1, outMct.getInt("hitn", 0));
        assertEquals(2, outMct.getInt("hitn", 1));
        assertEquals(0, m.getWFMergeLog().bgRows);
        assertEquals(1, m.getWFMergeLog().summedRows);
    }

    /** Wave B: ahdcScDelayBaseNs at hcAlpha == 1.0 shifts ModeAHDC leadingEdgeTime by ~delayNs while preserving s[0..3] */
    @Test
    public void scDelayBaseNsShiftsLeadingEdgeTimeAndPreservesBaseline() {
        int[] pulse = dreamPulse(261, 400.0, 6.0, 4.0, 26);
        short[] refShort = new short[NS];
        for (int i = 0; i < NS; i++) refShort[i] = (short) pulse[i];
        ModeAHDC mode = new ModeAHDC();
        float tLead0 = mode.extract(null, 0, 0L, 10L, refShort).get(0).leadingEdgeTime;

        double delayNs = 18.0;
        DataEvent mc = newEvent();
        appendWF(mc, new int[][]{{1, 21, 5, 0}}, new long[]{0L}, new int[]{10}, new int[][]{pulse});

        EventMerger m = merger(false, true, "AHDC");
        m.setAhdcOccRef(0.125);
        m.setAhdcOcc300(0.242);
        m.setAhdcOccOverride(0.242);
        m.setAhdcScDelayBaseNs(delayNs);
        m.mergeEvents(mc, Collections.singletonList(newEvent()));

        DataBank outWf = mc.getBank("AHDC::wf");
        assertEquals(1, outWf.rows());
        short[] outShort = new short[NS];
        for (int i = 0; i < NS; i++) outShort[i] = outWf.getShort("s" + (i + 1), 0);
        for (int i = 0; i < 4; i++) {
            assertTrue("s[" + i + "] quiet baseline drifted: " + outShort[i], Math.abs(outShort[i] - 261) <= 1);
        }
        float tLeadOut = mode.extract(null, 0, 0L, 10L, outShort).get(0).leadingEdgeTime;
        double deltaT = tLeadOut - tLead0;
        assertTrue("expected leadingEdgeTime shift ~" + delayNs + " ns, got " + deltaT,
                   Math.abs(deltaT - delayNs) <= 3.0);
    }

    /** Wave B: ahdcBgOverlapDropProb captures signal WFs, applies BG transforms + 2nd-slice addBackgroundTail, and remaps MC::True once */
    @Test
    public void overlapDropCapturesSignalAppliesBgTailAndRemapsMcTrueOnce() {
        DataEvent mc = newEvent();
        int[][] chans = {{1, 21, 1, 0}, {1, 21, 2, 0}, {1, 21, 3, 0}, {1, 31, 4, 0}};
        int[][] samples = {
            dreamPulse(261, 40.0, 6.0, 4.0, 26),
            dreamPulse(261, 400.0, 6.0, 4.0, 26),
            dreamPulse(261, 400.0, 6.0, 4.0, 26),
            dreamPulse(261, 400.0, 6.0, 4.0, 26)
        };
        appendWF(mc, chans, new long[]{0L, 0L, 0L, 0L}, new int[]{10, 10, 10, 10}, samples);

        DataBank mct = mc.createBank("MC::True", 6);
        for (int r = 0; r < 4; r++) {
            mct.setByte("detector", r, (byte) 25);
            mct.setInt("hitn", r, r + 1);
            mct.setInt("pid", r, 2212);
        }
        for (int r = 0; r < 2; r++) {
            mct.setByte("detector", 4 + r, (byte) 24);
            mct.setInt("hitn", 4 + r, r + 1);
            mct.setInt("pid", 4 + r, 2212);
        }
        mc.appendBank(mct);

        int[] b1S = flat(267);
        b1S[8] = 367; // +100 excess -> scaled by 1.5 -> 417 -> +10 pedShift -> 427
        DataEvent bg1 = newEvent();
        appendWF(bg1, new int[][]{{1, 21, 3, 0}}, new long[]{0L}, new int[]{0}, new int[][]{b1S});

        int[] b2S = flat(267);
        b2S[8] = 317; // +50 excess -> scaled by 1.5 -> +75 via addBackgroundTail -> 502
        DataEvent bg2 = newEvent();
        appendWF(bg2, new int[][]{{1, 21, 3, 0}}, new long[]{0L}, new int[]{0}, new int[][]{b2S});

        EventMerger m = merger(false, true, "AHDC");
        m.setXAHDC(2);
        // Effective drop probability is capped at 0.8; seed 42 makes the single overlap draw fire.
        m.setSeed(42L);
        m.setAhdcOccRef(0.125);
        m.setAhdcOcc300(0.242);
        m.setAhdcOccOverride(0.242);
        m.setAhdcHcZsThr(80.0);
        m.setAhdcHcZsSig(0.0);
        m.setAhdcBgOverlapDropProb(1.0);
        m.setAhdcPedQuiet(267.0);
        m.setAhdcTailScale(1.5);
        m.setAhdcPedShift(10.0);
        m.setTimeShift(DetectorType.AHDC, -48.0);
        m.mergeEvents(mc, Arrays.asList(bg1, bg2));

        DataBank outWf = mc.getBank("AHDC::wf");
        assertEquals(3, outWf.rows());
        // Row 0: signal (1,21,2,0); Row 1: signal (1,31,4,0); Row 2: captured BG (1,21,3,0)
        assertEquals(21, outWf.getByte("layer", 0));
        assertEquals(2,  outWf.getShort("component", 0));
        assertEquals(31, outWf.getByte("layer", 1));
        assertEquals(4,  outWf.getShort("component", 1));
        assertEquals(21, outWf.getByte("layer", 2));
        assertEquals(3,  outWf.getShort("component", 2));
        assertEquals(-1, outWf.getInt("time", 2));
        assertEquals(277, outWf.getShort("s5", 2));
        assertEquals(502, outWf.getShort("s9", 2));

        DataBank outMct = mc.getBank("MC::True");
        assertEquals(0, outMct.getInt("hitn", 0)); // HC-ZS dropped
        assertEquals(1, outMct.getInt("hitn", 1)); // surviving row 0
        assertEquals(0, outMct.getInt("hitn", 2)); // overlap-captured drop
        assertEquals(2, outMct.getInt("hitn", 3)); // surviving row 1
        assertEquals(1, outMct.getInt("hitn", 4)); // ATOF untouched
        assertEquals(2, outMct.getInt("hitn", 5)); // ATOF untouched

        assertEquals(1, m.getWFMergeLog().bgRows);
        assertEquals(1, m.getWFMergeLog().summedRows);
    }

    /** Slice 2 Unit 2C: ahdcScJitterInnerNs is gated by hcAlpha == 0 and widens L11 only at hcAlpha == 1.0 */
    @Test
    public void testAhdcScJitterInnerNsL11AndHcAlphaGate() {
        int[] layers = ADCTDCMerger.AHDC_LAYER_CODES;
        int[][] chans = new int[layers.length][];
        long[] ts = new long[layers.length];
        int[] times = new int[layers.length];
        int[][] samples = new int[layers.length][];
        for (int r = 0; r < layers.length; r++) {
            chans[r] = new int[]{1, layers[r], r + 1, 0};
            ts[r] = 0L;
            times[r] = 10;
            samples[r] = dreamPulse(261, 400.0, 6.0, 4.0, 26);
        }

        // (a) hcAlpha == 0.0: ahdcScJitterInnerNs = 15.0 produces bit-identical AHDC::wf and MC::True vs 0.0
        DataEvent[] gatedEv = new DataEvent[2];
        for (int k = 0; k < 2; k++) {
            DataEvent mc = newEvent();
            appendWF(mc, chans, ts, times, samples);
            DataBank mct = mc.createBank("MC::True", layers.length);
            for (int r = 0; r < layers.length; r++) {
                mct.setByte("detector", r, (byte) 25);
                mct.setInt("hitn", r, r + 1);
                mct.setInt("pid", r, 2212);
            }
            mc.appendBank(mct);

            EventMerger m = merger(false, true, "AHDC");
            m.setSeed(20261207L);
            m.setAhdcOccRef(0.125);
            m.setAhdcOcc300(0.242);
            m.setAhdcOccOverride(0.107);
            m.setAhdcScJitterInnerNs(k == 0 ? 0.0 : 15.0);
            m.mergeEvents(mc, Collections.singletonList(newEvent()));
            gatedEv[k] = mc;
        }
        assertSameBank(gatedEv[0].getBank("AHDC::wf"), gatedEv[1].getBank("AHDC::wf"));
        assertSameBank(gatedEv[0].getBank("MC::True"), gatedEv[1].getBank("MC::True"));

        // (b) hcAlpha == 1.0 with ahdcScJitterBaseNs == 0, slope == 0, ahdcScJitterInnerNs > 0:
        // L11 (layerIdx == 0) timing widens significantly while L21..L51 (layerIdx > 0) stay nominal
        ModeAHDC mode = new ModeAHDC();
        short[] refShort = new short[NS];
        for (int i = 0; i < NS; i++) refShort[i] = (short) samples[0][i];
        float tLeadNom = mode.extract(null, 0, 0L, 10L, refShort).get(0).leadingEdgeTime;

        EventMerger mHc = merger(false, true, "AHDC");
        mHc.setSeed(20261207L);
        mHc.setAhdcOccRef(0.125);
        mHc.setAhdcOcc300(0.242);
        mHc.setAhdcOccOverride(0.242);
        mHc.setAhdcScJitterBaseNs(0.0);
        mHc.setAhdcScJitterLayerSlopeNs(0.0);
        mHc.setAhdcScJitterInnerNs(12.0);

        int nTrials = 80;
        double[] l11Times = new double[nTrials];
        double sumL11 = 0.0;
        for (int ev = 0; ev < nTrials; ev++) {
            DataEvent mc = newEvent();
            appendWF(mc, chans, ts, times, samples);
            mHc.mergeEvents(mc, Collections.singletonList(newEvent()));
            DataBank outWf = mc.getBank("AHDC::wf");
            assertEquals(layers.length, outWf.rows());

            for (int r = 0; r < layers.length; r++) {
                short[] outS = new short[NS];
                for (int i = 0; i < NS; i++) outS[i] = outWf.getShort("s" + (i + 1), r);
                if (r == 0) {
                    assertEquals(11, outWf.getByte("layer", r));
                    float tLead = mode.extract(null, 0, 0L, 10L, outS).get(0).leadingEdgeTime;
                    l11Times[ev] = tLead;
                    sumL11 += tLead;
                } else {
                    for (int i = 0; i < NS; i++) {
                        assertEquals("L" + layers[r] + " should have zero extra broadening at trial " + ev,
                                     samples[r][i], outS[i]);
                    }
                    float tLead = mode.extract(null, 0, 0L, 10L, outS).get(0).leadingEdgeTime;
                    assertEquals("L" + layers[r] + " leadingEdgeTime shifted", tLeadNom, tLead, 0.0f);
                }
            }
        }
        double meanL11 = sumL11 / nTrials;
        double varL11 = 0.0;
        for (double t : l11Times) varL11 += (t - meanL11) * (t - meanL11);
        double stdL11 = Math.sqrt(varL11 / (nTrials - 1));
        assertTrue("Expected L11 leadingEdgeTime std > 5.0 ns for ahdcScJitterInnerNs=12.0, got " + stdL11,
                   stdL11 > 5.0);
    }
}
