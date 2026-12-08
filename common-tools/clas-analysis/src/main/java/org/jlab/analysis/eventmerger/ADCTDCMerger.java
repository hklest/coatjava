package org.jlab.analysis.eventmerger;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.EnumMap;
import java.util.HashMap;
import java.util.HashSet;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.Set;
import org.jlab.detector.banks.RawBank;
import org.jlab.detector.banks.RawBank.OrderType;
import org.jlab.detector.base.DetectorDescriptor;
import org.jlab.detector.base.DetectorType;
import org.jlab.io.base.DataBank;
import org.jlab.io.base.DataEvent;

/**
 * Class for merging of ADC and TDC banks from two events
 * Operates on selectable list of detectors (default DC, FTOF)
 * 
 * @author ziegler
 * @author devita
 */

public class ADCTDCMerger {
    
    private final boolean debug = false;
    
    private boolean suppressDoubleHits = true;
    private boolean preserveHitOrder = true;
    private OrderType[] selectedOrders = {OrderType.NOMINAL, OrderType.BGADDED_NOMINAL, OrderType.BGREMOVED};
    private EventMergerConstants constants;
            
    private DataEvent         event;
    private List<DataEvent>[] bgEvents;
    private int run;

    public static final double DEFAULT_AHDC_PED_QUIET = 267.0;

    // time shift applied to background hits: TDC counts for TDC banks, ns for waveform banks
    private final Map<DetectorType,Double> timeShifts = new EnumMap<>(DetectorType.class);
    private WFMergeLog wfLog = new WFMergeLog();
    private double ahdcPedQuiet = -1.0;
    private double ahdcSigBase = -1.0;
    private double ahdcFallbackPedQuiet = -1.0;
    private Map<Long, Double> ahdcWirePedQuiet = Collections.emptyMap();
    private double ahdcTailScale = 1.0;
    private double ahdcKeepNew = 1.0;
    private double ahdcKeepOverlap = 1.0;
    private int ahdcThinStart = 1;
    private boolean bgPhiRot = false;
    private double ahdcOccOverride = -1.0;
    private double ahdcOccRef = -1.0;
    private double ahdcOcc300 = 0.242;
    private double ahdcHcMaxAlpha = 1.6;
    private double ahdcCalibratedBgMeanWfPerEv = -1.0;
    private double ahdcMeanX = 1.0;
    private double ahdcPedShift = 0.0;
    private double[] ahdcGainSag = null;
    private double ahdcTotDroopNs = 0.0;
    private double ahdcTotRollKnee = 300.0;
    private double ahdcTotRollPower = 2.5;
    private double ahdcScJitterBaseNs = 0.0;
    private double ahdcScJitterLayerSlopeNs = 0.0;
    private double ahdcScJitterInnerNs = 0.0;
    private double ahdcScDelayBaseNs = 0.0;
    private double ahdcHcZsThr = 0.0;
    private double ahdcHcZsSig = 12.0;
    private double ahdcPileupExtraProb = 0.0;
    private double ahdcBgOverlapDropProb = 0.0;
    private Random rng = new Random(20261118L);

    public static final int[] AHDC_LAYER_CODES = {11, 21, 22, 31, 32, 41, 42, 51};
    public static final int[] AHDC_WIRE_COUNTS = {47, 56, 56, 72, 72, 87, 87, 99};
    public static final int   ATOF_NSECTORS    = 15;
    
    /**
     * ADC-TDC merger tool: merges raw hits from physics and background events, 
     * accounting for pile-ups
     * @param constants 
     * @param signal physics events
     * @param bgs background events
     */
    public ADCTDCMerger(EventMergerConstants constants, DataEvent signal, List<DataEvent>... bgs) {
        this.constants = constants;
        this.event = signal;
        this.bgEvents = bgs;
        if(bgEvents.length!=0 && !bgEvents[0].isEmpty() && bgEvents[0].get(0).hasBank("RUN::config"))
            run = bgEvents[0].get(0).getBank("RUN::config").getInt("run", 0);                
    }

    /**
     * Set pile-up operation mode:
     * keep first hit in time if true or both if false
     * @param value
     */
    public void setSuppressDoubleHits(boolean value) {
        this.suppressDoubleHits = value;
    }

    /**
     * Set flag to control the final hit list order
     * @param value
     */
    public void setPreserveHitOrder(boolean value) {
        this.preserveHitOrder = value;
    }

    /**
     * Set list or order types to save
     * @param orders
     */
    public void setSelectedOrders(OrderType[] orders) {
        this.selectedOrders = orders;
    }

    /**
     * Set the time shift applied to background hits of the selected detector:
     * TDC counts for TDC banks (e.g. ATOF::tdc), ns for waveform banks (AHDC::wf)
     * @param detector
     * @param shift
     */
    public void setTimeShift(DetectorType detector, double shift) {
        this.timeShifts.put(detector, shift);
    }

    private double getTimeShift(DetectorType detector) {
        return this.timeShifts.getOrDefault(detector, 0.0);
    }

    /**
     * Set the counters filled by the waveform merging
     * @param log
     */
    public void setWFMergeLog(WFMergeLog log) {
        this.wfLog = log;
    }

    public void setAhdcPedQuiet(double pedQuiet) {
        this.ahdcPedQuiet = pedQuiet;
    }

    public void setAhdcSigBase(double base) {
        this.ahdcSigBase = base;
    }

    public void setAhdcFallbackPedQuiet(double fallbackPedQuiet) {
        this.ahdcFallbackPedQuiet = fallbackPedQuiet;
    }

    public void setAhdcWirePedQuiet(Map<Long, Double> wirePedQuiet) {
        this.ahdcWirePedQuiet = (wirePedQuiet != null) ? wirePedQuiet : Collections.emptyMap();
    }

    public void setAhdcTailScale(double tailScale) {
        this.ahdcTailScale = tailScale;
    }

    public void setAhdcKeepNew(double keepNew) {
        this.ahdcKeepNew = keepNew;
    }

    public void setAhdcKeepOverlap(double keepOverlap) {
        this.ahdcKeepOverlap = keepOverlap;
    }

    public void setAhdcThinStart(int thinStart) {
        this.ahdcThinStart = thinStart;
    }

    public void setRandom(Random rng) {
        if (rng != null) this.rng = rng;
    }

    public void setBgPhiRot(boolean bgPhiRot) {
        this.bgPhiRot = bgPhiRot;
    }

    public void setAhdcOccOverride(double occ) {
        this.ahdcOccOverride = occ;
    }

    public void setAhdcOccRef(double occRef) {
        this.ahdcOccRef = occRef;
    }

    public void setAhdcOcc300(double occ300) {
        this.ahdcOcc300 = occ300;
    }

    public void setAhdcHcMaxAlpha(double maxAlpha) {
        this.ahdcHcMaxAlpha = maxAlpha;
    }

    public void setAhdcCalibratedBgMeanWfPerEv(double meanWfPerEv) {
        this.ahdcCalibratedBgMeanWfPerEv = meanWfPerEv;
    }

    public void setAhdcMeanX(double meanX) {
        this.ahdcMeanX = meanX;
    }

    public void setAhdcPedShift(double shift) {
        this.ahdcPedShift = shift;
    }

    public void setAhdcGainSag(double[] sag) {
        this.ahdcGainSag = normalizeGainSag(sag);
    }

    public void setAhdcGainSag(String spec) {
        this.ahdcGainSag = parseGainSag(spec);
    }

    public void setAhdcTotDroopNs(double droopNs) {
        this.ahdcTotDroopNs = droopNs;
    }

    public void setAhdcTotRollKnee(double knee) {
        this.ahdcTotRollKnee = knee;
    }

    public void setAhdcTotRollPower(double power) {
        this.ahdcTotRollPower = power;
    }

    public void setAhdcScJitterBaseNs(double baseNs) {
        this.ahdcScJitterBaseNs = baseNs;
    }

    public void setAhdcScJitterLayerSlopeNs(double slopeNs) {
        this.ahdcScJitterLayerSlopeNs = slopeNs;
    }

    public void setAhdcScJitterInnerNs(double innerNs) {
        this.ahdcScJitterInnerNs = innerNs;
    }

    public void setAhdcScDelayBaseNs(double delayNs) {
        this.ahdcScDelayBaseNs = delayNs;
    }

    public void setAhdcHcZsThr(double thr) {
        this.ahdcHcZsThr = thr;
    }

    public void setAhdcHcZsSig(double sig) {
        this.ahdcHcZsSig = sig;
    }

    public void setAhdcPileupExtraProb(double prob) {
        this.ahdcPileupExtraProb = prob;
    }

    public void setAhdcBgOverlapDropProb(double prob) {
        this.ahdcBgOverlapDropProb = prob;
    }

    public static int ahdcLayerIndex(int layer) {
        for (int i = 0; i < AHDC_LAYER_CODES.length; i++) {
            if (AHDC_LAYER_CODES[i] == layer) return i;
        }
        return -1;
    }

    public static double[] normalizeGainSag(double[] sag) {
        if (sag == null) return null;
        if (sag.length != AHDC_LAYER_CODES.length) {
            throw new IllegalArgumentException("ahdcGainSag requires 8 values for layers {11,21,22,31,32,41,42,51}, got " + sag.length);
        }
        return Arrays.copyOf(sag, sag.length);
    }

    public static double[] parseGainSag(String spec) {
        if (spec == null || spec.trim().isEmpty()) return null;
        String[] parts = spec.split(",");
        if (parts.length != AHDC_LAYER_CODES.length) {
            throw new IllegalArgumentException("ahdcGainSag requires 8 comma-separated values for layers {11,21,22,31,32,41,42,51}, got: " + spec);
        }
        double[] out = new double[AHDC_LAYER_CODES.length];
        for (int i = 0; i < out.length; i++) {
            out[i] = Double.parseDouble(parts[i].trim());
        }
        return out;
    }

    public double computeOccEff(List<DataEvent> bgSlice) {
        if (this.ahdcOccOverride >= 0.0) return this.ahdcOccOverride;
        if (this.ahdcCalibratedBgMeanWfPerEv >= 0.0) {
            return (this.ahdcCalibratedBgMeanWfPerEv * this.ahdcMeanX) / 576.0;
        }
        if (bgSlice != null && !bgSlice.isEmpty()) {
            long totalRows = 0;
            for (DataEvent bg : bgSlice) {
                if (bg.hasBank("AHDC::wf")) totalRows += bg.getBank("AHDC::wf").rows();
            }
            return totalRows / 576.0;
        }
        return 0.0;
    }

    public double computeHcAlpha(double occEff) {
        if (this.ahdcOccRef < 0.0) return 0.0;
        double denom = Math.max(this.ahdcOcc300 - this.ahdcOccRef, 1e-6);
        double raw = (occEff - this.ahdcOccRef) / denom;
        return Math.max(0.0, Math.min(this.ahdcHcMaxAlpha, raw));
    }

    private double pedQuietFor(long channel, WF bgFallback) {
        if (this.ahdcPedQuiet >= 0.0) return this.ahdcPedQuiet;
        Double wire = this.ahdcWirePedQuiet.get(channel);
        if (wire != null) return wire;
        if (this.ahdcFallbackPedQuiet >= 0.0) return this.ahdcFallbackPedQuiet;
        return (bgFallback != null) ? bgFallback.pedestal() : DEFAULT_AHDC_PED_QUIET;
    }
              
    /**
     * Reads  ADC bank and returns list of hits
     * 
     * @param detector: detector identifier
     * @param bank: selected DataBank
     * @return list of ADC hits
     */
    public List<DGTZ> readADCs(DetectorType detector,DataBank bank) {
        List<DGTZ> adcStore   = new ArrayList<>();
                        
        if(bank!=null) {
            for (int i = 0; i < bank.rows(); i++) {
                ADC adcData = new ADC(detector);
                adcData.readFromBank(bank, i);

                if(!adcData.isGood()) adcData.skip();
                
                adcStore.add(adcData);
            }
            if(debug) System.out.println("Reading bank " + detector.getName() + "::adc with " + bank.rows() + ", collected " + adcStore.size() + " hits");
        }
        
        return adcStore;
    }
     
    /**
     * Read TDC bank and return list of hit
     * 
     * @param detector: detector identifier
     * @param bank: selected DataBank  
     * @return list of TDC hits
     */
    public List<DGTZ> readTDCs(DetectorType detector, DataBank bank) {
        List<DGTZ> tdcStore   = new ArrayList<>();
                 
        if(bank!=null) {
            boolean tot = false;
            for(String column : bank.getColumnList()) {
                if(column.equals("ToT")) {
                    tot = true;
                    break;
                }
            }
            for (int i = 0; i < bank.rows(); i++) {
                TDC tdcData = new TDC(detector);
                tdcData.readFromBank(bank, i);
                if(tot) {
                    tdcData.readToT(bank, i);
                }
                if(detector==DetectorType.ATOF) {
                    tdcData.readATOF(bank, i);
                }

                if(!tdcData.isRawGood()) tdcData.skip();

                tdcStore.add(tdcData);
            }
        }
        return tdcStore;
    }
    
    
    /**
     * Merge ADC banks for data (signal) and background events for the selected detector and layers
     * In case of multiple hit on same detector element, only first hit in time is kept 
     * unless the double-hit suppression flag, suppressDoubleHits, is set to false
     *
     * @param detector
     * @param layers
     * @param banks
     * @return
     */
    public DataBank mergeADCs(DetectorType detector, List<Integer> layers, List<String> banks){
        
        String bank = banks.get(0);
       
        List<DGTZ> ADCs = new ArrayList<>();
        ADCs.addAll(readADCs(detector,event.getBank(bank)));
        
        List<DataEvent> bgs = bgEvents[0];
        List<DGTZ> bgADCs = new ArrayList<>();
        for(DataEvent bg : bgs) {
            if(!bg.hasBank(bank))
                continue;
            for(DGTZ dgtz : readADCs(detector,bg.getBank(bank))) {
                if(layers==null || layers.contains(dgtz.getLayer()))
                    bgADCs.add((ADC) dgtz);
            }
        }
        if(bgADCs.isEmpty())
            return this.writeToBank(detector, ADCs, bank);
        else 
            return this.writeToBank(detector, this.merge(ADCs, bgADCs), bank);
    }
    
    /**
     * Merge TDC banks for data (signal) and background events for the selected detector and layers
     * Use two background events shifted in time to extend the time range of the backgrounds
     * Multiple hits on the same components are kept if the time distance exceeds the holdoff time
     * 
     * @param detector
     * @param layers
     * @param banks
     * @return
     */
    public DataBank mergeTDCs(DetectorType detector, List<Integer> layers, List<String> banks){
        return mergeTDCs(detector, layers, banks, null);
    }

    public DataBank mergeTDCs(DetectorType detector, List<Integer> layers, List<String> banks, List<DataEvent> bgSlice){

        // get physics event hits
        List<DGTZ> TDCs = new ArrayList<>();
        for(String bank : banks) {
            if(event.hasBank(bank)) {
                TDCs.addAll(readTDCs(detector, event.getBank(bank)));
            }
        }

        int bgShift = (int) Math.round(this.getTimeShift(detector));
        List<DGTZ> bgTDCs = new ArrayList<>();
        if (bgSlice != null) {
            for (int bgIdx = 0; bgIdx < bgSlice.size(); bgIdx++) {
                DataEvent bg = bgSlice.get(bgIdx);
                boolean doRot = (detector == DetectorType.ATOF && this.bgPhiRot && bgIdx >= 1);
                int secShift = doRot ? (int) Math.round(this.rng.nextDouble() * ATOF_NSECTORS) : 0;
                for (String bank : banks) {
                    if (bg.hasBank(bank)) {
                        int jitter = this.getTDCJitter(detector, bg);
                        for (DGTZ dgtz : readTDCs(detector, bg.getBank(bank))) {
                            TDC tdc = (TDC) dgtz;
                            int layer = tdc.getLayer();
                            if (layers == null || layers.contains(layer)) {
                                if (doRot) {
                                    int newSec = Math.floorMod(tdc.getSector() + secShift, ATOF_NSECTORS);
                                    tdc.setSectorLayerComponent(newSec, layer, tdc.getComponent());
                                }
                                tdc.shift(jitter + bgShift);
                                bgTDCs.add(tdc);
                            }
                        }
                    }
                }
            }
        } else {
            // get background hits using multiple events depending on detector
            int bgSize = constants.getInt(detector, EventMergerEnum.MERGE_SIZE);
            if(TDCs.isEmpty()) bgSize = 1;
            for(int i=0; i<Math.min(bgSize, bgEvents.length); i++) {
                for(DataEvent bg : bgEvents[i]) {
                    for(String bank : banks) {
                        if(bg.hasBank(bank)) {
                            // get TDCs, correct them for jitter and shift them in time
                            int jitter = this.getTDCJitter(detector, bg);
                            for(DGTZ dgtz : readTDCs(detector, bg.getBank(bank))) {
                                TDC tdc = (TDC) dgtz;
                                int layer  = tdc.getLayer();
                                int comp   = tdc.getComponent();
                                if(layers==null || layers.contains(layer)) {
                                    int offset = constants.getInt(run, detector, EventMergerEnum.READOUT_WINDOW, 0, layer, comp);
                                    tdc.shift(jitter-i*offset+bgShift);
                                    bgTDCs.add(tdc);
                                }
                            }
                        }
                    }
                }
            }
        }
        // if no background hits were found, return signal event banks
        if(bgTDCs.isEmpty())
            return this.writeToBank(detector, TDCs, banks.get(0));
        else {
            // merge physics and bg hit
            return this.writeToBank(detector, this.merge(TDCs, bgTDCs), banks.get(0));
        }
    }    

    /**
     * Merge physics signals hit with background hits
     * @param signal
     * @param background
     * @return merged list
     */
    public final List<DGTZ> merge(List<DGTZ> signal, List<DGTZ> background) {
                
        for(DGTZ b : background) b.markAsBackground();
        
        List<DGTZ> all = new ArrayList<>();
        all.addAll(signal);
        all.addAll(background);
        Collections.sort(all);
        
        List<DGTZ> merged = new ArrayList<>();
        
        for(int i = 0; i < all.size(); i++) {
            DGTZ dgtz = all.get(i);
            if(dgtz.isRemoved() || !dgtz.isGood()) {
                continue;
            }           
            else if(merged.isEmpty()) {
                if(debug) {
                    System.out.println("\tSkipping DGTZ " + i +"\t");
                    System.out.println(dgtz);
                }
                merged.add(dgtz);
            }
            else {
                DGTZ dgtzOld = merged.get(merged.size()-1);
                if(!dgtz.pilesUp(dgtzOld) || !this.suppressDoubleHits) {
                    if(debug) {
                        System.out.println("Keeping DGTZ " + i);
                        System.out.println(dgtz);
                    }
                    merged.add(dgtz);
                }
                else {
                    if(debug) {
                        System.out.println("\tSkipping DGTZ " + i +"\t");
                        System.out.println(dgtz);
                    }
                    dgtz.remove();
                }
            }
        }
        
        if(this.preserveHitOrder || signal.isEmpty()) {
            all.clear();
            all.addAll(signal);
            all.addAll(background);
        }
        return all;
    }

    /**
     * Write list of hits to bank based on hit status
     * @param detector detector type
     * @param dgtzs list of hits
     * @param name bank name
     * @return hipo bank
     */
    public final DataBank writeToBank(DetectorType detector, List<DGTZ> dgtzs, String name) {
        int size = 0;
        for(DGTZ dgtz : dgtzs) {
            if(dgtz.status()) size++;
        }
        if(size==0) return null;
        
        DataBank bank = event.createBank(name, size);
        boolean tot = false;
        for(String column : bank.getColumnList()) {
            if(column.equals("ToT")) {
                tot = true;
                break;
            }
        }
        int row = 0;
        for (DGTZ dgtz : dgtzs) {
            if(dgtz.status()) {
                dgtz.addToBank(bank, row);
                if(tot) ((TDC) dgtz).addToT(bank, row);
                row++;
            }
        }
        return bank;
    }

    /**
     * Reads a waveform bank (AHDC::wf) and returns the list of hits
     *
     * @param detector detector identifier
     * @param bank selected DataBank
     * @return list of waveform hits
     */
    public List<WF> readWFs(DetectorType detector, DataBank bank) {
        List<WF> wfStore = new ArrayList<>();
        if(bank!=null) {
            for (int i = 0; i < bank.rows(); i++) {
                WF wf = new WF(detector);
                wf.readFromBank(bank, i);
                wfStore.add(wf);
            }
        }
        return wfStore;
    }

    /**
     * Merge waveform banks (AHDC::wf) of the physics (MC) event and of the first background
     * event list, sample by sample:
     * - background row on a channel without signal row: appended after the signal rows,
     *   shifted in time by the detector time shift (ns), see {@link WF#shift(double)};
     * - signal row only: copied unchanged;
     * - signal and background row on the same channel: the signal row keeps its time window
     *   (time, timestamp) and the shifted background samples are added on top of the signal
     *   pulse minus its pedestal, see {@link WF#addBackground(WF, double, WFMergeLog)}.
     * Signal rows keep their position, so that MC::True hitn (AHDC::adc row) keeps its meaning.
     * The generic pile-up suppression and the hit order flag are not applied.
     *
     * @param detector
     * @param layers
     * @param banks
     * @return merged bank
     */
    public DataBank mergeWFs(DetectorType detector, List<Integer> layers, List<String> banks) {
        return mergeWFs(detector, layers, banks, (bgEvents != null && bgEvents.length > 0) ? bgEvents[0] : Collections.emptyList());
    }

    private static double evalCatmullRom(double[] orig, int nAct, double x, double leftVal) {
        if (x <= 0.0) return leftVal;
        if (x >= nAct - 1) {
            return orig[nAct - 1] * Math.exp(-0.55 * (x - (nAct - 1)));
        }
        int k = (int) Math.floor(x);
        if (k >= nAct - 1) k = nAct - 2;
        double t = x - k;
        double p1 = orig[k];
        double p2 = orig[k + 1];
        double p0 = (k - 1 >= 0) ? orig[k - 1] : leftVal;
        double p3 = (k + 2 < nAct) ? orig[k + 2] : orig[nAct - 1] * Math.exp(-0.55);
        double t2 = t * t;
        double t3 = t2 * t;
        double val = 0.5 * ((2.0 * p1)
                + (-p0 + p2) * t
                + (2.0 * p0 - 5.0 * p1 + 4.0 * p2 - p3) * t2
                + (-p0 + 3.0 * p1 - 3.0 * p2 + p3) * t3);
        double minP = Math.min(Math.min(p0, p1), Math.min(p2, p3));
        double maxP = Math.max(Math.max(p0, p1), Math.max(p2, p3));
        double span = maxP - minP;
        double lo = minP - 0.05 * span;
        double hi = maxP + 0.15 * span;
        if (val < lo) val = lo;
        if (val > hi) val = hi;
        return val;
    }

    public static void shiftExcessCatmullRom(double[] ex, int nAct, double shiftSamples) {
        shiftExcessCatmullRom(ex, nAct, shiftSamples, true);
    }

    public static void shiftExcessCatmullRom(double[] ex, int nAct, double shiftSamples, boolean timeGtZero) {
        if (ex == null || nAct <= 1 || shiftSamples == 0.0) return;
        double[] orig = Arrays.copyOf(ex, nAct);
        double leftVal = timeGtZero ? 0.0 : orig[0];
        double origPosSum = 0.0;
        for (int i = 0; i < nAct; i++) {
            if (orig[i] > 0.0) origPosSum += orig[i];
        }
        for (int i = 0; i < nAct; i++) {
            if (timeGtZero && i < 4 && orig[i] < 10.0 && Math.abs(orig[Math.min(i + 1, nAct - 1)]) < 10.0) {
                ex[i] = orig[i];
            } else {
                ex[i] = evalCatmullRom(orig, nAct, i - shiftSamples, leftVal);
            }
        }
        double newPosSum = 0.0;
        for (int i = 0; i < nAct; i++) {
            if (ex[i] > 0.0) newPosSum += ex[i];
        }
        if (origPosSum > 1e-6 && newPosSum > 1e-6) {
            double scale = origPosSum / newPosSum;
            for (int i = 0; i < nAct; i++) {
                if (ex[i] > 0.0) ex[i] *= scale;
            }
        }
    }

    public static void compressTotTail(double[] ex, int nAct, boolean timeGtZero,
                                       double hcAlpha, double totDroopNs,
                                       double totRollKnee, double totRollPower) {
        if (ex == null || nAct <= 2 || totDroopNs <= 0.0 || hcAlpha <= 0.0) return;
        int start = timeGtZero ? Math.min(4, nAct - 1) : 0;
        int binPeak = start;
        for (int i = start + 1; i < nAct; i++) {
            if (ex[i] > ex[binPeak]) binPeak = i;
        }
        double amp = ex[binPeak];
        if (amp <= 20.0) return;
        double ampScale = 1.0 / (1.0 + Math.pow(amp / totRollKnee, totRollPower));
        double dtFallBins = (totDroopNs / WF.PITCH) * hcAlpha * ampScale;
        if (dtFallBins <= 0.0) return;
        double[] orig = Arrays.copyOf(ex, nAct);
        double leftVal = timeGtZero ? 0.0 : orig[0];
        for (int i = binPeak + 1; i < nAct; i++) {
            double ramp = (i == binPeak + 1) ? 0.25 : 1.0;
            ex[i] = evalCatmullRom(orig, nAct, i + ramp * dtFallBins, leftVal);
        }
    }

    public static boolean isTwoPeakWF3Topology(short[] samples, int nStored) {
        if (samples == null) return false;
        int effN = Math.min(nStored, samples.length);
        if (effN <= WF.NPED) return false;
        double ped = 0.0;
        for (int i = 0; i < WF.NPED; i++) ped += samples[i];
        ped /= WF.NPED;
        int[] ex = new int[effN];
        for (int b = 0; b < effN; b++) {
            ex[b] = (short) Math.max(samples[b] - (float) ped, 0.0f);
        }
        List<Integer> rawPeaks = new ArrayList<>();
        for (int b = WF.NPED; b < effN; b++) {
            if (ex[b] < 60) continue;
            int lo = Math.max(WF.NPED, b - 2);
            int hi = Math.min(effN - 1, b + 2);
            boolean isMax = true;
            for (int j = lo; j <= hi; j++) {
                if (ex[j] > ex[b] || (j < b && ex[j] == ex[b])) {
                    isMax = false;
                    break;
                }
            }
            if (isMax) rawPeaks.add(b);
        }
        List<Integer> peaks = new ArrayList<>();
        for (int b : rawPeaks) {
            if (peaks.isEmpty()) {
                peaks.add(b);
            } else {
                int last = peaks.get(peaks.size() - 1);
                if (b - last < 4) {
                    if (ex[b] > ex[last]) peaks.set(peaks.size() - 1, b);
                } else {
                    peaks.add(b);
                }
            }
        }
        if (peaks.size() < 2) return false;
        for (int k = 0; k < peaks.size() - 1; k++) {
            int cand1 = peaks.get(k);
            int cand2 = peaks.get(k + 1);
            if (cand2 - cand1 < 4) continue;
            int v = cand1 + 1;
            for (int b = cand1 + 2; b < cand2; b++) {
                if (ex[b] < ex[v]) v = b;
            }
            int minPeak = Math.min(ex[cand1], ex[cand2]);
            if (minPeak - ex[v] >= 50 && ex[v] <= 0.72 * minPeak) {
                return true;
            }
        }
        return false;
    }

    public static boolean injectPileupSecondPeak(short[] samples, int nStored, double basePed, Random rng) {
        if (samples == null) return false;
        int effN = Math.min(nStored, samples.length);
        if (effN <= WF.NPED + 1) return false;
        double ped = 0.0;
        for (int i = 0; i < WF.NPED; i++) ped += samples[i];
        ped /= WF.NPED;
        int p1 = WF.NPED;
        double maxEx = -1.0;
        for (int b = WF.NPED; b < effN; b++) {
            double e = samples[b] - ped;
            if (e > maxEx) {
                maxEx = e;
                p1 = b;
            }
        }
        if (maxEx < 80.0) return false;
        int p2;
        if (p1 <= 19) {
            p2 = Math.min(WF.NSAMPLES - 4, p1 + 6 + rng.nextInt(3));
        } else {
            p2 = p1 - 7 - rng.nextInt(Math.min(3, Math.max(1, p1 - 12)));
        }
        if (p2 < WF.NPED + 3 || p2 >= WF.NSAMPLES || Math.abs(p2 - p1) < 6) return false;

        int fillEnd = Math.min(WF.NSAMPLES - 1, Math.max(p1, p2) + 4);
        short fillPed = (short) Math.max(1, Math.min(WF.ADCMAX, Math.round(basePed > 0 ? basePed : ped)));
        for (int b = effN; b <= fillEnd; b++) {
            if (samples[b] == 0) samples[b] = fillPed;
        }

        double frac = 0.50 + 0.40 * rng.nextDouble();
        double amp2 = Math.max(85.0, Math.min(280.0, frac * maxEx));
        int[] dOff = {-2, -1, 0, 1, 2, 3, 4};
        double[] wOff = {0.12, 0.52, 1.00, 0.65, 0.30, 0.12, 0.04};
        for (int idx = 0; idx < dOff.length; idx++) {
            int b = p2 + dOff[idx];
            if (b >= WF.NPED && b < WF.NSAMPLES) {
                long val = Math.round(samples[b] + amp2 * wOff[idx]);
                samples[b] = (short) Math.max(0, Math.min(WF.ADCMAX, val));
            }
        }

        int loP = Math.min(p1, p2);
        int hiP = Math.max(p1, p2);
        double minPkEx = Math.min(samples[p1] - ped, samples[p2] - ped);
        double maxAllowedValleyEx = Math.min(0.55 * minPkEx, minPkEx - 60.0);
        int vMid = (loP + hiP) / 2;
        if (vMid > loP && vMid < hiP && maxAllowedValleyEx >= 0.0) {
            double curVEx = samples[vMid] - ped;
            if (curVEx > maxAllowedValleyEx) {
                samples[vMid] = (short) Math.max(1, Math.min(WF.ADCMAX, Math.round(ped + maxAllowedValleyEx)));
            }
        }
        return true;
    }

    public boolean applyHcSignalPhysics(WF s, double hcAlpha) {
        if (hcAlpha <= 0.0) return true;
        int nStored = s.storedSamples();
        if (nStored <= 0) return true;
        int lastPos = -1;
        for (int i = nStored - 1; i >= 0; i--) {
            if (s.samples[i] > 0) {
                lastPos = i;
                break;
            }
        }
        int nAct = Math.max(lastPos + 1, Math.min(WF.NPED, nStored));
        double baseEff = (this.ahdcSigBase >= 0.0 && s.time == 0) ? this.ahdcSigBase : s.pedestal();
        double[] ex = new double[nAct];
        for (int i = 0; i < nAct; i++) {
            ex[i] = s.samples[i] - baseEff;
        }
        int layerIdx = ahdcLayerIndex(s.getLayer());
        if (layerIdx >= 0) {
            double delayNs = hcAlpha * this.ahdcScDelayBaseNs;
            double sigmaNs = hcAlpha * (this.ahdcScJitterBaseNs + this.ahdcScJitterLayerSlopeNs * (layerIdx / 7.0));
            if (layerIdx == 0) sigmaNs += hcAlpha * this.ahdcScJitterInnerNs;
            if (sigmaNs > 0.0 || delayNs != 0.0) {
                double jitterNs = (sigmaNs > 0.0) ? Math.max(-3.0 * sigmaNs, Math.min(3.0 * sigmaNs, this.rng.nextGaussian() * sigmaNs)) : 0.0;
                double dtNs = delayNs + jitterNs;
                shiftExcessCatmullRom(ex, nAct, dtNs / WF.PITCH, s.time > 0);
            }
        }
        if (this.ahdcTotDroopNs > 0.0) {
            compressTotTail(ex, nAct, s.time > 0, hcAlpha, this.ahdcTotDroopNs, this.ahdcTotRollKnee, this.ahdcTotRollPower);
        }
        double sag = (this.ahdcGainSag != null && layerIdx >= 0) ? this.ahdcGainSag[layerIdx] : 0.0;
        double gSc = Math.max(0.2, 1.0 - hcAlpha * sag);
        double maxExAfter = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < nAct; i++) {
            long v = Math.round(baseEff + gSc * ex[i]);
            s.samples[i] = (short) Math.max(0, Math.min(WF.ADCMAX, v));
            double curEx = s.samples[i] - baseEff;
            if (curEx > maxExAfter) maxExAfter = curEx;
        }
        if (this.ahdcHcZsThr > 0.0) {
            double thr = hcAlpha * this.ahdcHcZsThr + this.rng.nextGaussian() * this.ahdcHcZsSig;
            if (maxExAfter < thr) return false;
        }
        return true;
    }

    private static void rotateAhdcWf(WF b, double u) {
        int idx = ahdcLayerIndex(b.getLayer());
        if (idx < 0) return;
        int nw = AHDC_WIRE_COUNTS[idx];
        int oldComp = b.getComponent();
        int newComp = 1 + Math.floorMod(oldComp - 1 + (int) Math.round(u * nw), nw);
        b.setSectorLayerComponent(b.getSector(), b.getLayer(), newComp);
    }

    private void remapAhdcMcTrueHitn(int[] signalRowRemap) {
        if (signalRowRemap == null || event == null || !event.hasBank("MC::True")) return;
        DataBank mct = event.getBank("MC::True");
        boolean changed = false;
        for (int r = 0; r < mct.rows(); r++) {
            if (mct.getByte("detector", r) == 25) {
                int h = mct.getInt("hitn", r);
                int newH = (h >= 1 && h <= signalRowRemap.length) ? signalRowRemap[h - 1] : 0;
                if (newH != h) {
                    mct.setInt("hitn", r, newH);
                    changed = true;
                }
            }
        }
        if (changed) {
            event.removeBanks("MC::True");
            event.appendBanks(mct);
        }
    }

    public DataBank mergeWFs(DetectorType detector, List<Integer> layers, List<String> banks, List<DataEvent> bgSlice) {

        String bank = banks.get(0);
        double shift = this.getTimeShift(detector);
        double occEff = computeOccEff(bgSlice);
        double hcAlpha = computeHcAlpha(occEff);

        List<WF> signal = new ArrayList<>();
        if(event.hasBank(bank)) signal.addAll(readWFs(detector, event.getBank(bank)));

        List<WF> survivingSignal = new ArrayList<>(signal.size());
        IdentityHashMap<WF, Integer> sigOrigIdx = new IdentityHashMap<>();
        boolean anySignalDropped = false;
        for (int i = 0; i < signal.size(); i++) {
            WF s = signal.get(i);
            if (hcAlpha > 0.0 && !applyHcSignalPhysics(s, hcAlpha)) {
                anySignalDropped = true;
                continue;
            }
            survivingSignal.add(s);
            sigOrigIdx.put(s, i);
        }

        List<DGTZ> merged = new ArrayList<>(survivingSignal);
        if(bgSlice != null && !bgSlice.isEmpty()) {
            // first row of each channel (surviving MC rows stay first; MC::True hitn remapped on drops)
            Map<Long,WF> channels = new HashMap<>();
            for(WF wf : survivingSignal) channels.putIfAbsent(wf.channel(), wf);
            for(int bgIdx = 0; bgIdx < bgSlice.size(); bgIdx++) {
                DataEvent bg = bgSlice.get(bgIdx);
                if(!bg.hasBank(bank))
                    continue;
                boolean allowThin = (bgIdx >= this.ahdcThinStart);
                boolean doRot = (this.bgPhiRot && bgIdx >= 1);
                double rotU = doRot ? this.rng.nextDouble() : 0.0;
                for(WF b : readWFs(detector, bg.getBank(bank))) {
                    if(layers!=null && !layers.contains(b.getLayer()))
                        continue;
                    if(doRot) rotateAhdcWf(b, rotU);
                    long ch = b.channel();
                    WF s = channels.get(ch);
                    double pq = pedQuietFor(ch, b);
                    if(s == null) {
                        if(allowThin && this.ahdcKeepNew < 1.0 && this.rng.nextDouble() >= this.ahdcKeepNew)
                            continue;
                        b.markAsBackground();
                        b.shift(shift);
                        if(this.ahdcTailScale != 1.0)
                            b.scaleExcess(pq, this.ahdcTailScale);
                        if(this.ahdcPedShift != 0.0)
                            b.shiftBaseline(this.ahdcPedShift);
                        b.setDataBaseline(true);
                        channels.put(ch, b);
                        merged.add(b);
                        wfLog.bgRows++;
                    }
                    else if(!s.hasDataBaseline()) {
                        if(allowThin && this.ahdcKeepOverlap < 1.0 && this.rng.nextDouble() >= this.ahdcKeepOverlap)
                            continue;
                        Integer origIdx = (detector == DetectorType.AHDC) ? sigOrigIdx.get(s) : null;
                        if (origIdx != null && hcAlpha > 0.0 && this.ahdcBgOverlapDropProb > 0.0
                                && this.rng.nextDouble() < Math.min(0.8, hcAlpha * this.ahdcBgOverlapDropProb)) {
                            merged.remove(s);
                            anySignalDropped = true;
                            b.markAsBackground();
                            b.shift(shift);
                            if (this.ahdcTailScale != 1.0)
                                b.scaleExcess(pq, this.ahdcTailScale);
                            if (this.ahdcPedShift != 0.0)
                                b.shiftBaseline(this.ahdcPedShift);
                            b.setDataBaseline(true);
                            channels.put(ch, b);
                            merged.add(b);
                            wfLog.bgRows++;
                        } else {
                            b.markAsBackground();
                            s.addBackground(b, shift, pq, this.ahdcTailScale, this.ahdcSigBase, this.ahdcPedShift, wfLog);
                            s.setDataBaseline(true);
                        }
                    }
                    else {
                        if(allowThin && this.ahdcKeepOverlap < 1.0 && this.rng.nextDouble() >= this.ahdcKeepOverlap)
                            continue;
                        b.markAsBackground();
                        s.addBackgroundTail(b, shift, pq, this.ahdcTailScale, wfLog);
                    }
                }
            }
        }
        if (detector == DetectorType.AHDC && anySignalDropped) {
            int[] finalRemap = new int[signal.size()];
            for (int m = 0; m < merged.size(); m++) {
                DGTZ d = merged.get(m);
                if (d instanceof WF) {
                    Integer orig = sigOrigIdx.get((WF) d);
                    if (orig != null) finalRemap[orig] = m + 1;
                }
            }
            remapAhdcMcTrueHitn(finalRemap);
        }
        if (hcAlpha > 0.0 && this.ahdcPileupExtraProb > 0.0) {
            double pPileup = Math.min(0.5, hcAlpha * this.ahdcPileupExtraProb);
            for (DGTZ dgtz : merged) {
                WF wf = (WF) dgtz;
                if (this.rng.nextDouble() < pPileup) {
                    int nStored = wf.storedSamples();
                    if (!isTwoPeakWF3Topology(wf.samples, nStored)) {
                        injectPileupSecondPeak(wf.samples, nStored, wf.pedestal(), this.rng);
                    }
                }
            }
        }
        wfLog.signalRows += signal.size();
        return this.writeToBank(detector, merged, bank);
    }

    private int getTDCJitter(DetectorType detector, DataEvent bg) {
        int offset = getJitterCorrection(event, detector)
                   - getJitterCorrection(bg, detector);
        return offset;
    }
    
    private int getJitterCorrection(DataEvent event, DetectorType detector) {
        // calculate the trigger time jitter correction
        int run = event.getBank("RUN::config").getInt("run", 0);        
        double tdcconv     = constants.getDouble(detector, EventMergerEnum.TDC_CONV);
        double period      = constants.getDouble(run, detector, EventMergerEnum.JITTER_PERIOD);
        int    phase       = constants.getInt(run, detector, EventMergerEnum.JITTER_PHASE);
        int    cycles      = constants.getInt(run, detector, EventMergerEnum.JITTER_CYCLES);
        
        double triggerphase=0;
        long   timestamp = event.getBank("RUN::config").getLong("timestamp", 0);
        if(cycles > 0) triggerphase=period*((timestamp+phase)%cycles);
        int    tdcjitter = (int) (triggerphase/tdcconv);
        return tdcjitter;
    }

    
    public class ADC extends DGTZ {
 
        private int adc;
        private float time;
        private short pedestal;
        private long timestamp;
        private int integral;
        private int amplitude;
        
        public ADC(DetectorType detector) {
            super(detector);
        }
        
        public int getAdc() {
            return adc;
        }

        public float getTime() {
            return time;
        }

        public short getPedestal() {
            return pedestal;
        }

        public long getTimestamp() {
            return timestamp;
        }

        public int getIntegral() {
            return integral;
        }

        public int getAmplitude() {
            return amplitude;
        }
        
        @Override
        public boolean isGood() {
            if(this.getType()==DetectorType.BST || this.getType()==DetectorType.BMT) 
                return super.isGood();
            else
                return super.isGood() && this.adc>0;          
        }

        @Override
        public void addToBank(DataBank bank, int row) {
            super.addToBank(bank, row);
            bank.setInt("ADC",    row, adc);
            bank.setFloat("time", row, time);
            bank.setShort("ped",  row, pedestal);
            if(this.getType()==DetectorType.BST)
                bank.setLong("timestamp", row, timestamp);
            else if(this.getType()==DetectorType.BMT || this.getType()==DetectorType.FMT || this.getType()==DetectorType.FTTRK) {
                bank.setLong("timestamp", row, timestamp);
                bank.setInt("integral",   row, integral);
            }
            else if(this.getType()==DetectorType.BAND)
                bank.setInt("amplitude",  row, amplitude);
        }

        @Override
        public void readFromBank(DataBank bank, int row) {
            super.readFromBank(bank, row);
            this.adc      = bank.getInt("ADC",    row);
            this.time     = bank.getFloat("time", row);
            this.pedestal = bank.getShort("ped",  row);  
            if(this.getType()==DetectorType.BST)
                this.timestamp = bank.getLong("timestamp", row);
            else if(this.getType()==DetectorType.BMT || this.getType()==DetectorType.FMT || this.getType()==DetectorType.FTTRK) {
                this.timestamp = bank.getLong("timestamp", row);
                this.integral  = bank.getInt("integral", row);
            }
            else if(this.getType()==DetectorType.BAND)
                this.amplitude = bank.getInt("amplitude", row);            
        }

        @Override
        public int compareTo(DetectorDescriptor other) {
            ADC o = (ADC) other;
            int CompSec = this.getSector()    < o.getSector()    ? -1 : this.getSector()   == o.getSector() ? 0 : 1;
            int CompLay = this.getLayer()     < o.getLayer()     ? -1 : this.getLayer()    == o.getLayer() ? 0 : 1;
            int CompCom = this.getComponent() < o.getComponent() ? -1 : this.getComponent()== o.getComponent()? 0 : 1;
            int CompOrd = this.getOrder()     < o.getOrder()     ? -1 : this.getOrder()    == o.getOrder()? 0 : 1;
            int CompTim = this.getTime()      < o.getTime()      ? -1 : this.getTime()     == o.getTime()? 0 : 1;

            int value3 = ((CompOrd == 0) ? CompTim : CompOrd);
            int value2 = ((CompCom == 0) ? value3 : CompCom);
            int value1 = ((CompLay == 0) ? value2 : CompLay);
            int value = ((CompSec == 0) ? value1 : CompSec);

            return value;
        }
        
        public void show() {
            System.out.println(this.toString() + " ADC: " + adc + " time: " + time);
        }
    }
    
    public class TDC extends DGTZ {
        
        private int tdc = 0;
        private int tot = -1;
        private long timestamp = 0;
        private int trigger = 0;
        
        public TDC(DetectorType detector) {
            super(detector);
        }

        public int getTdc() {
            return tdc;
        }

        public void setTdc(int tdc) {
            this.tdc = tdc;
        }

        public void shift(int offset) {
            this.tdc += offset;
        }
        
        public boolean isRawGood() {
            return super.isGood() && this.tdc>0;
        }

        @Override
        public boolean isGood() {
            if(this.getType()==DetectorType.ATOF) {
                return super.isGood() && this.tdc!=Integer.MIN_VALUE;
            }
            return super.isGood() && this.tdc>0;
        }

        @Override
        public void addToBank(DataBank bank, int row) {
            super.addToBank(bank, row);
            bank.setInt("TDC", row, tdc);
            if(this.getType()==DetectorType.ATOF) {
                bank.setLong("timestamp", row, timestamp);
                bank.setInt("trigger",    row, trigger);
            }
        }
        
        public void addToT(DataBank bank, int row) {
            if(this.getType()==DetectorType.ATOF)
                bank.setInt("ToT", row, tot);
            else
                bank.setShort("ToT", row, (short) tot);
        }
        
        @Override
        public void readFromBank(DataBank bank, int row) {
            super.readFromBank(bank, row);
            this.tdc = bank.getInt("TDC", row);
        }        
        
        public void readToT(DataBank bank, int row) {
            if(this.getType()==DetectorType.ATOF)
                this.tot = bank.getInt("ToT", row);
            else
                this.tot = bank.getShort("ToT", row);
        }        

        /**
         * Read the ATOF::tdc columns not handled by the generic TDC
         * @param bank
         * @param row
         */
        public void readATOF(DataBank bank, int row) {
            this.timestamp = bank.getLong("timestamp", row);
            this.trigger   = bank.getInt("trigger", row);
        }
        
        @Override
        public boolean pilesUp(DGTZ other){
            TDC o = (TDC) other;
            double delta = constants.getInt(run, this.getType(), EventMergerEnum.READOUT_HOLDOFF, 0, this.getLayer(), this.getComponent())
                         / constants.getDouble(this.getType(), EventMergerEnum.TDC_CONV);                                   
            if(delta==0) delta = Double.MAX_VALUE;
                
            return  this.getSector()    == o.getSector()    &&
                    this.getLayer()     == o.getLayer()     &&
                    this.getComponent() == o.getComponent() &&
                    this.getOrder()     == o.getOrder()     &&
                    this.tdc-o.tdc<delta;
        }
        
        @Override
        public boolean isInTime() {
            double delta = constants.getInt(run, this.getType(), EventMergerEnum.READOUT_WINDOW, 0, this.getLayer(), this.getComponent());
            return (delta==0 || (this.tdc>0 && this.tdc<delta));
        }
        
        @Override
        public int compareTo(DetectorDescriptor other) {
            TDC o = (TDC) other;
            int CompSec = this.getSector()    < o.getSector()    ? -1 : this.getSector()   == o.getSector() ? 0 : 1;
            int CompLay = this.getLayer()     < o.getLayer()     ? -1 : this.getLayer()    == o.getLayer() ? 0 : 1;
            int CompCom = this.getComponent() < o.getComponent() ? -1 : this.getComponent()== o.getComponent()? 0 : 1;
            int CompOrd = this.getOrder()     < o.getOrder()     ? -1 : this.getOrder()    == o.getOrder()? 0 : 1;
            int CompTim = this.getTdc()       < o.getTdc()       ? -1 : this.getTdc()      == o.getTdc()? 0 : 1;

            int value3 = ((CompOrd == 0) ? CompTim : CompOrd);
            int value2 = ((CompCom == 0) ? value3 : CompCom);
            int value1 = ((CompLay == 0) ? value2 : CompLay);
            int value = ((CompSec == 0) ? value1 : CompSec);

            return value;
        }
        
        public void show() {
            System.out.println(this.toString() + " TDC: " + tdc);
        }
    }

    /**
     * Counters filled by the waveform merging
     */
    public static class WFMergeLog {
        public long signalRows = 0;     // signal (MC) waveform rows read
        public long bgRows = 0;         // background rows appended on channels without signal
        public long summedRows = 0;     // background rows summed into a signal row
        public long droppedSamples = 0; // background samples outside the signal time window
        public long clippedSamples = 0; // summed samples clipped to the ADC range

        @Override
        public String toString() {
            return String.format("waveform merge: signal rows %d, background rows appended %d, background rows summed %d, background samples dropped %d, samples clipped %d",
                                 signalRows, bgRows, summedRows, droppedSamples, clippedSamples);
        }
    }

    public class WF extends DGTZ {

        public static final int    NSAMPLES = 30;     // AHDC::wf s1..s30
        public static final double PITCH    = 48.0;   // ns per sample (ModeAHDC samplingTime)
        public static final double TICK     = 8.0;    // ns per fine-timestamp unit (timestamp & 7)
        public static final int    NPED     = 4;      // samples used for the pedestal
        public static final int    ADCMAX   = 4095;

        private long timestamp;
        private int time;
        private boolean dataBaseline = false;
        private final short[] samples = new short[NSAMPLES];

        public WF(DetectorType detector) {
            super(detector);
        }

        public boolean hasDataBaseline() {
            return dataBaseline;
        }

        public void setDataBaseline(boolean value) {
            this.dataBaseline = value;
        }

        public long getTimestamp() {
            return timestamp;
        }

        public int getTime() {
            return time;
        }

        public long channel() {
            return (((long) this.getSector()*256 + this.getLayer())*65536 + this.getComponent())*256 + this.getOrder();
        }

        /**
         * @return mean of the first NPED samples
         */
        public double pedestal() {
            double sum = 0;
            for(int i=0; i<NPED; i++) sum += samples[i];
            return sum/NPED;
        }

        /**
         * @return number of stored samples: index of the last non-zero sample + 1
         */
        public int storedSamples() {
            for(int i=NSAMPLES-1; i>=0; i--)
                if(samples[i]!=0) return i+1;
            return 0;
        }

        public short[] getSamples() {
            return samples;
        }

        public void scaleExcess(double pedQuiet, double tailScale) {
            int nSig = this.storedSamples();
            for(int i=0; i<nSig; i++) {
                long value = Math.round(pedQuiet + tailScale * (samples[i] - pedQuiet));
                samples[i] = (short) Math.max(0, Math.min(ADCMAX, value));
            }
        }

        public void shiftBaseline(double pedShift) {
            if(pedShift == 0.0) return;
            int nSig = this.storedSamples();
            long delta = Math.round(pedShift);
            for(int i=0; i<nSig; i++) {
                long value = samples[i] + delta;
                samples[i] = (short) Math.max(0, Math.min(ADCMAX, value));
            }
        }

        private int phase() {
            return (int) (timestamp & 7);
        }

        /**
         * Shift the waveform in time by delta (ns): whole samples go to time (time_ZS), the
         * remainder to the fine-timestamp phase (timestamp &amp; 7, 8 ns ticks), carrying into
         * time whenever the phase reaches one sample (48 ns). Residual &le; 4 ns.
         * @param delta time shift in ns
         */
        public void shift(double delta) {
            double total = this.phase()*TICK + delta;
            int    carry = (int) Math.floor(total/PITCH);
            int    phase = (int) Math.round((total - carry*PITCH)/TICK);
            int    ticksPerSample = (int) Math.round(PITCH/TICK);
            if(phase>=ticksPerSample) {
                carry++;
                phase -= ticksPerSample;
            }
            this.time += carry;
            this.timestamp = (this.timestamp & ~7L) | phase;
        }

        /**
         * Sample offset k such that background sample i+k, shifted by delta (ns), is the
         * nearest in time to signal sample i
         * @param bg background waveform
         * @param delta background time shift in ns
         * @return k
         */
        public int sampleOffset(WF bg, double delta) {
            double dt = (this.time - bg.time)*PITCH + (this.phase() - bg.phase())*TICK - delta;
            return (int) Math.round(dt/PITCH);
        }

        /**
         * Add a background waveform on this (signal) waveform, keeping this time window:
         * s[i] = s[i] - ped + s_bg[i+k], clipped to [0, ADCMAX], with ped the mean of the
         * first NPED signal samples. Signal samples without a background sample in the window
         * take the background pedestal instead of s_bg[i+k].
         * @param bg background waveform
         * @param delta background time shift in ns
         * @param log counters
         */
        public void addBackground(WF bg, double delta, WFMergeLog log) {
            addBackground(bg, delta, bg.pedestal(), 1.0, -1.0, log);
        }

        public void addBackground(WF bg, double delta, double pedQuiet, double tailScale, WFMergeLog log) {
            addBackground(bg, delta, pedQuiet, tailScale, -1.0, log);
        }

        public void addBackground(WF bg, double delta, double pedQuiet, double tailScale, double sigBase, WFMergeLog log) {
            addBackground(bg, delta, pedQuiet, tailScale, sigBase, 0.0, log);
        }

        public void addBackground(WF bg, double delta, double pedQuiet, double tailScale, double sigBase, double pedShift, WFMergeLog log) {
            int    k     = this.sampleOffset(bg, delta);
            double ped   = (sigBase >= 0.0 && this.time == 0) ? sigBase : this.pedestal();
            int    nSig  = this.storedSamples();
            int    nBg   = bg.storedSamples();
            for(int i=0; i<nSig; i++) {
                int j = i + k;
                double bgValue = (j>=0 && j<nBg) ? bg.samples[j] : pedQuiet;
                if(tailScale != 1.0) {
                    bgValue = pedQuiet + tailScale * (bgValue - pedQuiet);
                }
                bgValue += pedShift;
                long value = Math.round(samples[i] - ped + bgValue);
                if(value<0 || value>ADCMAX) {
                    value = Math.max(0, Math.min(ADCMAX, value));
                    log.clippedSamples++;
                }
                samples[i] = (short) value;
            }
            int overlap = Math.max(0, Math.min(nBg, nSig + k) - Math.max(0, k));
            log.droppedSamples += nBg - overlap;
            log.summedRows++;
        }

        /**
         * Superpose an additional background waveform's tail excess (s_bg[i+k] - pedQuiet) onto
         * a waveform that already holds one data baseline, keeping one pedQuiet and clipping to
         * [0, ADCMAX].
         */
        public void addBackgroundTail(WF bg, double delta, double pedQuiet, double tailScale, WFMergeLog log) {
            int k    = this.sampleOffset(bg, delta);
            int nSig = this.storedSamples();
            int nBg  = bg.storedSamples();
            for(int i=0; i<nSig; i++) {
                int j = i + k;
                if(j>=0 && j<nBg) {
                    double excess = tailScale * (bg.samples[j] - pedQuiet);
                    long value = Math.round(samples[i] + excess);
                    if(value<0 || value>ADCMAX) {
                        value = Math.max(0, Math.min(ADCMAX, value));
                        log.clippedSamples++;
                    }
                    samples[i] = (short) value;
                }
            }
            int overlap = Math.max(0, Math.min(nBg, nSig + k) - Math.max(0, k));
            log.droppedSamples += nBg - overlap;
            log.summedRows++;
        }

        @Override
        public void addToBank(DataBank bank, int row) {
            super.addToBank(bank, row);
            bank.setLong("timestamp", row, timestamp);
            for(int i=0; i<NSAMPLES; i++)
                bank.setShort("s"+(i+1), row, samples[i]);
            bank.setInt("time", row, time);
        }

        @Override
        public void readFromBank(DataBank bank, int row) {
            super.readFromBank(bank, row);
            this.timestamp = bank.getLong("timestamp", row);
            for(int i=0; i<NSAMPLES; i++)
                this.samples[i] = bank.getShort("s"+(i+1), row);
            this.time = bank.getInt("time", row);
        }
    }

    public class DGTZ extends DetectorDescriptor {

        private boolean background = false;
        private boolean removed = false;
        private boolean skip = false;
        
        public DGTZ(DetectorType detector) {
            super(detector);
        }

        public DGTZ(DetectorType detector, byte sector, byte layer, short component, byte order) {
            super(detector);
            this.setSectorLayerComponent(sector, layer, component);
            this.setOrderAndType(order);
        }

        public final void setOrderAndType(int order) {
            OrderType type = OrderType.getType(order);
            this.setOrder(order - type.getTypeId());
            if(type==OrderType.DECREMOVED) 
                this.skip       = true;
            else if(type==OrderType.DECREMOVED_BG) { 
                this.skip       = true;
                this.background = true;                
            }
            else if(type==OrderType.BGREMOVED) 
                this.removed    = true;
            else if(type==OrderType.BGADDED_NOMINAL) 
                this.background = true;
            else if(type==OrderType.BGREMOVED_BG) {
                this.removed    = true;
                this.background = true;                
            }
        }
        
        public boolean isGood() {
            return !skip;
        }

        public boolean isAlert() {
            return this.getType()==DetectorType.AHDC || this.getType()==DetectorType.ATOF;
        }

        public void skip() {
            this.skip = true;
        }
        
        public boolean isRemoved() {
            return removed;
        }

        public void remove() {
            this.removed = true;
        }

        public boolean isBackground() {
            return background;
        }

        public void markAsBackground() {
            this.background = true;
        }

        public boolean status() {
            if(!this.isInTime())
                return false;
            else if(this.isAlert() && this.getOrderType()!=OrderType.NOMINAL && this.getOrderType()!=OrderType.BGADDED_NOMINAL)
                return false;
            else {
                for(OrderType o : selectedOrders) {
                    if(this.getOrderType()==o)
                        return true;
                }
            }
            return false;
        }

        public RawBank.OrderType getOrderType() {
            if(this.isBackground() && !this.isGood())
                return OrderType.DECREMOVED_BG;
            else if(!this.isGood())
                return OrderType.DECREMOVED;
            else if(this.isBackground() && this.isRemoved())
                return OrderType.BGREMOVED_BG;
            else if(this.isBackground())
                return OrderType.BGADDED_NOMINAL;
            else if(this.isRemoved())
                return OrderType.BGREMOVED;
            else
                return OrderType.NOMINAL;

        }

        public int getLabeledOrder() {
            // ALERT reconstruction reads the raw order (e.g. ATOF bar up/down, ATOFHit), so the
            // merging status is not encoded in it and only retained hits are written (status)
            if(this.isAlert())
                return this.getOrder();
            return this.getOrder()+this.getOrderType().getTypeId();
        }

        public void addToBank(DataBank bank, int row) {
            bank.setByte("sector",     row, (byte)  this.getSector());
            bank.setByte("layer",      row, (byte)  this.getLayer());
            bank.setShort("component", row, (short) this.getComponent());
            bank.setByte("order",      row, (byte)  this.getLabeledOrder()); 
        }

        public void readFromBank(DataBank bank, int row) {
            byte sector     = bank.getByte("sector",     row);
            byte layer      = bank.getByte("layer",      row);
            short component = bank.getShort("component", row);
            byte order      = bank.getByte("order",      row);
            this.setSectorLayerComponent(sector, layer, component);
            this.setOrderAndType(order);
        }

        public boolean pilesUp(DGTZ o){
            return  this.getSector()    == o.getSector()    &&
                    this.getLayer()     == o.getLayer()     &&
                    this.getComponent() == o.getComponent() &&
                    this.getOrder()     == o.getOrder();
        }

        public boolean isInTime() {
            return true;
        }

        @Override
        public String toString() {
            String s = "Sector/Layer/Component/Order: " + this.getSector() + 
                                                    "/" + this.getLayer() + 
                                                    "/" + this.getComponent() + 
                                                    "/" + this.getOrder();
            s += " Good/Bg/Rm:" +this.isGood() + "/" + this.isBackground() + "/" + this.isRemoved();
            return s;
        }
    }

}
