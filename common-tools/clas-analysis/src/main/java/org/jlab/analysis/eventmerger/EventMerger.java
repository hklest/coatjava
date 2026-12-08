package org.jlab.analysis.eventmerger;
import java.io.File;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.Set;
import java.util.logging.Level;
import java.util.logging.Logger;
import org.jlab.detector.banks.RawBank;
import org.jlab.detector.banks.RawBank.OrderType;
import org.jlab.detector.base.DetectorType;
import org.jlab.io.base.DataBank;
import org.jlab.io.base.DataEvent;
import org.jlab.io.hipo.HipoDataSource;
import org.jlab.io.hipo.HipoDataSync;
import org.jlab.jnp.hipo4.data.SchemaFactory;
import org.jlab.utils.benchmark.ProgressPrintout;
import org.jlab.utils.options.OptionParser;
import org.jlab.utils.system.ClasUtilsFile;

/**
 * Tool for merging of signal and background events
 *      
 *     Usage : bg-merger -i [signal event file] -o [merged file]  [input1] [input2] ....
 *
 *  Options :
 *       -d : list of detectors, for example "DC,FTOF,HTCC" or "ALL" for all available detectors. Use DC1, DC2 or DC3 to select the DC region (default = ALL)
 *       -l : preserve initial hit order (for compatibility with truth matching, 0-false, 1-true (default = 1)
 *       -n : maximum number of events to process (default = -1)
 *       -r : reuse background events: 0-false, 1-true (default = 1)
 *       -s : suppress double TDC hits on the same component, 0-no suppression, 1-suppression (default = 1)
 *       -t : list of hit OrderTypes to be saved (default = NOMINAL,BGADDED_NOMINAL,BGREMOVED,BGREMOVED_BG,DECREMOVED,DECREMOVED_BG)
 *       -x : background scale factor (default = 1)
 *       -ahdcShift : time shift of background AHDC::wf rows in ns (default = 0)
 *       -atofShift : time shift of background ATOF::tdc hits in TDC counts (default = 0)
 *
 *  AHDC and ATOF are merged only when named in -d (not with ALL); use -s 0 to keep
 *  all ATOF hits (no ATOF holdoff is defined, so suppression drops every second hit)
 *
 * @author ziegler
 * @author devita
 * 
 * FIXME: event tags are not preserved
 */

public class EventMerger {
   
    private boolean suppressDoubleHits = true;
    private boolean preserveHitOrder = true;
    private EventMergerConstants constants = new EventMergerConstants();
    
    private Map<DetectorType,List<Integer>> detectors;
    private OrderType[] orders;
    
    private SchemaFactory schemaFactory = new SchemaFactory();
    private final Map<DetectorType,List<String>> ADCs = new HashMap<>();                                         
    private final Map<DetectorType,List<String>> TDCs = new HashMap<>();
    private final Map<DetectorType,List<String>> WFs  = new HashMap<>();
    private final Map<DetectorType,Double> timeShifts = new HashMap<>();
    private final ADCTDCMerger.WFMergeLog wfLog = new ADCTDCMerger.WFMergeLog();
    
    private List<String> bgFileNames;
    private boolean reuseBgEvents = false;
    private int bgScale = 1;
    private int xAHDC = -1;
    private int xATOF = -1;
    private double xAHDCf = -1.0;
    private double xATOFf = -1.0;
    private boolean bgPhiRot = false;
    private double ahdcPedQuiet = -1.0;
    private double ahdcSigBase = -1.0;
    private double ahdcFallbackPedQuiet = -1.0;
    private Map<Long, Double> ahdcWirePedQuiet = Collections.emptyMap();
    private double calibratedBgMeanWfPerEv = -1.0;
    private double ahdcTailScale = 1.0;
    private double ahdcKeepNew = 1.0;
    private double ahdcKeepOverlap = 1.0;
    private int ahdcThinStart = 1;
    private double ahdcOccOverride = -1.0;
    private double ahdcOccRef = -1.0;
    private double ahdcOcc300 = 0.242;
    private double ahdcHcMaxAlpha = 1.6;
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
    private boolean mixBgFiles = false;
    private Random rng = new Random(20261118L);
    private int bgFileIndex = 0;
    private HipoDataSource bgReader;
    private final Map<String, HipoDataSource> bgMixReaders = new HashMap<>();
    private int bgMixSlot = 0;
    
    public EventMerger() {
        detectors = this.getDetectors(DetectorType.DC.getName(), DetectorType.FTOF.getName());
        orders = this.getOrders(OrderType.NOMINAL.name(),OrderType.BGADDED_NOMINAL.name(),OrderType.BGREMOVED.name(),OrderType.BGREMOVED_BG.name());
        printConfiguration();
    }

    public EventMerger(String[] dets, String[] types, boolean dhits, boolean ohits) {
        suppressDoubleHits = dhits;
        preserveHitOrder = ohits;
        detectors = this.getDetectors(dets);
        orders = this.getOrders(types);
        printConfiguration();
    }
    
    public EventMerger(String[] dets, SchemaFactory schema, String[] types, boolean dhits, boolean ohits) {
        suppressDoubleHits = dhits;
        preserveHitOrder = ohits;
        detectors = this.getDetectors(schema, dets);
        orders = this.getOrders(types);
        printConfiguration();
    }
    
    
    private Map<DetectorType,List<Integer>> getDetectors(String... dets) {
        SchemaFactory schema = new SchemaFactory();
        schema.initFromDirectory(ClasUtilsFile.getResourceDir("CLAS12DIR", "etc/bankdefs/hipo4"));
        return this.getDetectors(schema, dets);
    }

    private Map<DetectorType,List<Integer>> getDetectors(SchemaFactory schema, String... dets) {
        schemaFactory = schema;
        for(String det : EventMergerConstants.ADCDETECTORS) {
            for(String type : EventMergerConstants.ADCBANKTYPES) {
                String bank = DetectorType.getType(det) + "::" + type;
                if(schemaFactory.hasSchema(bank)) {
                    if(!ADCs.containsKey(DetectorType.getType(det)))
                        ADCs.put(DetectorType.getType(det), new ArrayList<>());
                    ADCs.get(DetectorType.getType(det)).add(bank);
                }
            }
        }
        for(String det : EventMergerConstants.TDCDETECTORS) {
            for(String type : EventMergerConstants.TDCBANKTYPES) {
                String bank = DetectorType.getType(det) + "::" + type;
                if(schemaFactory.hasSchema(bank)) {
                    if(!TDCs.containsKey(DetectorType.getType(det)))
                        TDCs.put(DetectorType.getType(det), new ArrayList<>());
                    TDCs.get(DetectorType.getType(det)).add(bank);
                }
            }
        }
        for(String det : EventMergerConstants.WFDETECTORS) {
            for(String type : EventMergerConstants.WFBANKTYPES) {
                String bank = DetectorType.getType(det) + "::" + type;
                if(schemaFactory.hasSchema(bank)) {
                    if(!WFs.containsKey(DetectorType.getType(det)))
                        WFs.put(DetectorType.getType(det), new ArrayList<>());
                    WFs.get(DetectorType.getType(det)).add(bank);
                }
            }
        }
        Map<DetectorType,List<Integer>> all = new HashMap<>();
        if(dets.length==1 && dets[0].equals("ALL")) {
            for(DetectorType t : ADCs.keySet()) {
                if(!EventMergerConstants.isExplicitOnly(t)) all.put(t, null);
            }
            for(DetectorType d : TDCs.keySet()) {
                if(!all.containsKey(d) && !EventMergerConstants.isExplicitOnly(d)) all.put(d, null);
            }
        }
        else {
            for(String d : dets) {
                String[] dn = d.split("(?<=\\D)(?=\\d)");
                DetectorType type = dn.length>0 ? DetectorType.getType(dn[0]) : DetectorType.UNDEFINED;
                if(type == DetectorType.UNDEFINED) {
                    throw new IllegalArgumentException("Unknown detector type " + type);
                }
                else if(dn.length==2 && type==DetectorType.DC && dn[1].matches("[1-3]+")) {
                    int region = Integer.parseInt(dn[1]);
                    if(!all.containsKey(DetectorType.DC))
                        all.put(DetectorType.DC, new ArrayList<>());
                    for(int il=0; il<12; il++) {
                        int layer = (region-1)*12+il+1;
                        if(!all.get(DetectorType.DC).contains(layer))
                            all.get(DetectorType.DC).add(layer);
                    }
                }
                else {    
                    all.put(type, null);
                }
            }
            for(DetectorType type : all.keySet()) {
                if(all.get(type)!=null)
                    Collections.sort(all.get(type));
            }
        }
        return all;
    }
    
    private OrderType[] getOrders(String... type) {
        try {
            return RawBank.createFilterGroup(type);
        } catch (NoSuchFieldException ex) {
            Logger.getLogger(EventMerger.class.getName()).log(Level.SEVERE, null, ex);
        } catch (IllegalArgumentException ex) {
            Logger.getLogger(EventMerger.class.getName()).log(Level.SEVERE, null, ex);
        } catch (IllegalAccessException ex) {
            Logger.getLogger(EventMerger.class.getName()).log(Level.SEVERE, null, ex);
        }
        return null;
    }
    
    public boolean setBgFiles(List<String> filenames, int scale, boolean reuse) {
        bgFileNames = new ArrayList<>();
        for (String filename : filenames) {
            File f = new File(filename);
            if (!f.exists() || !f.isFile() || !f.canRead()) {
                Logger.getLogger(EventMerger.class.getName()).log(Level.SEVERE,"Background filename {0} invalid.",filename);
                return false;
            }
            Logger.getLogger(EventMerger.class.getName()).log(Level.INFO,"Background files: reading {0}",filename);
            bgFileNames.add(filename);
        }        
        if(scale>=0) bgScale = scale;
        reuseBgEvents = reuse;
        bgFileIndex = 0;
        bgReader = null;
        bgMixReaders.clear();
        bgMixSlot = 0;
        ahdcWirePedQuiet = Collections.emptyMap();
        ahdcFallbackPedQuiet = -1.0;
        calibratedBgMeanWfPerEv = -1.0;
        if (detectors.containsKey(DetectorType.AHDC)
                && (ahdcPedQuiet < 0.0 || (ahdcOccRef >= 0.0 && ahdcOccOverride < 0.0))) {
            calibrateAhdcWirePedQuiet();
        }
        return true;
    }

    private void calibrateAhdcWirePedQuiet() {
        Map<Long, List<Double>> byWire = new HashMap<>();
        List<Double> global = new ArrayList<>();
        int maxPerFile = Math.max(1000, 3000 / Math.max(1, bgFileNames.size()));
        Set<String> seen = new HashSet<>();
        int nEventsScanned = 0;
        long totalWfRows = 0;
        for (String path : bgFileNames) {
            if (!seen.add(path)) continue;
            HipoDataSource r = new HipoDataSource();
            r.open(path);
            int n = 0;
            while (r.hasEvent() && n < maxPerFile) {
                DataEvent ev = r.getNextEvent();
                if (!ev.hasBank("RUN::config")) continue;
                n++;
                nEventsScanned++;
                if (!ev.hasBank("AHDC::wf")) continue;
                DataBank wf = ev.getBank("AHDC::wf");
                totalWfRows += wf.rows();
                if (ahdcPedQuiet >= 0.0) continue;
                for (int i = 0; i < wf.rows(); i++) {
                    short s0 = wf.getShort("s1", i), s1 = wf.getShort("s2", i);
                    short s2 = wf.getShort("s3", i), s3 = wf.getShort("s4", i);
                    int maxDiff = Math.max(Math.abs(s3 - s0), Math.max(Math.abs(s1 - s0), Math.abs(s2 - s1)));
                    if (maxDiff <= 15 && s0 > 100 && s0 < 450 && s3 > 100 && s3 < 450) {
                        double p = (s0 + s1 + s2 + s3) / 4.0;
                        long ch = (((long) wf.getByte("sector", i) * 256L + wf.getByte("layer", i)) * 65536L + wf.getShort("component", i)) * 256L + wf.getByte("order", i);
                        byWire.computeIfAbsent(ch, k -> new ArrayList<>()).add(p);
                        global.add(p);
                    }
                }
            }
            r.close();
        }
        this.calibratedBgMeanWfPerEv = nEventsScanned > 0 ? (double) totalWfRows / nEventsScanned : -1.0;
        if (ahdcPedQuiet < 0.0) {
            Map<Long, Double> wireMap = new HashMap<>();
            double fallback = ADCTDCMerger.DEFAULT_AHDC_PED_QUIET;
            if (!global.isEmpty()) {
                Collections.sort(global);
                fallback = global.get(global.size() / 2);
                for (Map.Entry<Long, List<Double>> e : byWire.entrySet()) {
                    List<Double> vals = e.getValue();
                    if (vals.size() >= 3) {
                        Collections.sort(vals);
                        wireMap.put(e.getKey(), vals.get(vals.size() / 2));
                    }
                }
            }
            this.ahdcWirePedQuiet = wireMap;
            this.ahdcFallbackPedQuiet = fallback;
            Logger.getLogger(EventMerger.class.getName()).log(Level.INFO,
                    "AHDC ped_quiet calibrated: {0} wires, global median {1}, mean wf/ev {2}",
                    new Object[]{wireMap.size(), fallback, calibratedBgMeanWfPerEv});
        } else {
            Logger.getLogger(EventMerger.class.getName()).log(Level.INFO,
                    "AHDC mean wf/ev calibrated: {0}", calibratedBgMeanWfPerEv);
        }
    }
    
    private boolean openNextFile() {
        if(bgFileIndex == bgFileNames.size()) {
            if (reuseBgEvents) {
                Logger.getLogger(EventMerger.class.getName()).info("Reopening previously used background file");
                bgFileIndex = 0;
            }
            else {
                Logger.getLogger(EventMerger.class.getName()).info("Ran out of background events");
                return false;
            }
        }
        if(bgReader!=null) {
            bgReader.close();
            bgReader = null;
        }
        bgReader = new HipoDataSource();
        bgReader.open(bgFileNames.get(bgFileIndex));
        bgFileIndex++;
        return true;
    }

    public void closeBgReaders() {
        if (bgReader != null) {
            bgReader.close();
            bgReader = null;
        }
        for (HipoDataSource r : bgMixReaders.values()) {
            if (r != null) r.close();
        }
        bgMixReaders.clear();
    }

    private DataEvent nextEventFromMixSlot() {
        String path = bgFileNames.get(bgMixSlot);
        bgMixSlot = (bgMixSlot + 1) % bgFileNames.size();
        HipoDataSource r = bgMixReaders.get(path);
        while (true) {
            if (r == null || !r.hasEvent()) {
                if (r != null && !reuseBgEvents) {
                    Logger.getLogger(EventMerger.class.getName()).info("Ran out of background events in " + path);
                    return null;
                }
                if (r != null) {
                    Logger.getLogger(EventMerger.class.getName()).info("Reopening previously used background file " + path);
                    r.close();
                }
                r = new HipoDataSource();
                r.open(path);
                bgMixReaders.put(path, r);
            }
            DataEvent ev = r.getNextEvent();
            if (ev.hasBank("RUN::config")) return ev;
        }
    }

    synchronized public List<DataEvent> getBackgroundEvents(int n) {
        List<DataEvent> events = new ArrayList<>();
        if (n <= 0) return events;
        if (mixBgFiles) {
            bgMixSlot = 0;
            for (int i = 0; i < n; i++) {
                DataEvent ev = nextEventFromMixSlot();
                if (ev == null) return null;
                events.add(ev);
            }
            return events;
        }
        for(int i=0; i<n; i++) {
            while (true) {
                if (bgReader==null || !bgReader.hasEvent()) {
                    if(!openNextFile())
                        return null;
                }
                DataEvent ev = bgReader.getNextEvent();
                if (ev.hasBank("RUN::config")) {
                    events.add(ev);
                    break;
                }
            }
        }
        return events;
    }
    
    public void setXAHDC(int x) { this.xAHDC = x; }
    public void setXATOF(int x) { this.xATOF = x; }
    public void setXAHDCf(double x) { this.xAHDCf = x; }
    public void setXATOFf(double x) { this.xATOFf = x; }
    public void setBgPhiRot(boolean rot) { this.bgPhiRot = rot; }
    public int effectiveXAHDC() { return xAHDC >= 0 ? xAHDC : bgScale; }
    public int effectiveXATOF() { return xATOF >= 0 ? xATOF : bgScale; }
    public double meanXAHDC() { return xAHDCf >= 0.0 ? xAHDCf : effectiveXAHDC(); }
    public double getCalibratedBgMeanWfPerEv() { return calibratedBgMeanWfPerEv; }
    public void setAhdcPedQuiet(double v) { this.ahdcPedQuiet = v; }
    public void setAhdcSigBase(double base) { this.ahdcSigBase = base; }
    public void setAhdcTailScale(double s) { this.ahdcTailScale = s; }
    public void setAhdcKeepNew(double p) { this.ahdcKeepNew = p; }
    public void setAhdcKeepOverlap(double p) { this.ahdcKeepOverlap = p; }
    public void setAhdcThinStart(int idx) { this.ahdcThinStart = idx; }
    public void setAhdcOccOverride(double occ) { this.ahdcOccOverride = occ; }
    public void setAhdcOccRef(double occRef) { this.ahdcOccRef = occRef; }
    public void setAhdcOcc300(double occ300) { this.ahdcOcc300 = occ300; }
    public void setAhdcHcMaxAlpha(double maxAlpha) { this.ahdcHcMaxAlpha = maxAlpha; }
    public void setAhdcPedShift(double shift) { this.ahdcPedShift = shift; }
    public void setAhdcGainSag(double[] sag) { this.ahdcGainSag = ADCTDCMerger.normalizeGainSag(sag); }
    public void setAhdcGainSag(String spec) { this.ahdcGainSag = ADCTDCMerger.parseGainSag(spec); }
    public void setAhdcTotDroopNs(double droopNs) { this.ahdcTotDroopNs = droopNs; }
    public void setAhdcTotRollKnee(double knee) { this.ahdcTotRollKnee = knee; }
    public void setAhdcTotRollPower(double power) { this.ahdcTotRollPower = power; }
    public void setAhdcScJitterBaseNs(double baseNs) { this.ahdcScJitterBaseNs = baseNs; }
    public void setAhdcScJitterLayerSlopeNs(double slopeNs) { this.ahdcScJitterLayerSlopeNs = slopeNs; }
    public void setAhdcScJitterInnerNs(double innerNs) { this.ahdcScJitterInnerNs = innerNs; }
    public void setAhdcScDelayBaseNs(double delayNs) { this.ahdcScDelayBaseNs = delayNs; }
    public void setAhdcHcZsThr(double thr) { this.ahdcHcZsThr = thr; }
    public void setAhdcHcZsSig(double sig) { this.ahdcHcZsSig = sig; }
    public void setAhdcPileupExtraProb(double prob) { this.ahdcPileupExtraProb = prob; }
    public void setAhdcBgOverlapDropProb(double prob) { this.ahdcBgOverlapDropProb = prob; }
    public void setMixBgFiles(boolean mix) { this.mixBgFiles = mix; }
    public void setSeed(long seed) { this.rng = new Random(seed); }

    /**
     * Set the time shift applied to background hits of the selected detector:
     * TDC counts for TDC banks (ATOF::tdc), ns for waveform banks (AHDC::wf)
     * @param detector
     * @param shift
     */
    public void setTimeShift(DetectorType detector, double shift) {
        timeShifts.put(detector, shift);
        System.out.println("Background time shift for " + detector.getName() + " set to " + shift);
    }

    /**
     * @return counters of the waveform merging
     */
    public ADCTDCMerger.WFMergeLog getWFMergeLog() {
        return wfLog;
    }

    private void printConfiguration() {
        System.out.println();
        System.out.println("Double hits suppression flag set to " + suppressDoubleHits);
        System.out.println("Preserve hit list order flag set to " + preserveHitOrder);
        if(suppressDoubleHits && detectors.containsKey(DetectorType.ATOF))
            System.out.println("WARNING: double hits suppression drops multiple ATOF hits on a channel, use -s 0");
        this.printDetectors();
        this.printOrders();
    }

    private void printDetectors() {
        System.out.print("\nMerging activated for detectors: ");
        for(DetectorType det : detectors.keySet()) {
            System.out.print(det.getName());
            if(detectors.get(det)!=null) {
                System.out.print("(layers: ");
                for(int il=0; il<detectors.get(det).size(); il++) {
                    int layer = detectors.get(det).get(il);
                    if(il<detectors.get(det).size()-1)
                        System.out.print(layer + ",");
                    else
                        System.out.print(layer + ") ");
                }
            }
            else
                System.out.print(" ");
        }
        System.out.print("\n\treading banks: ");
        List<String> banks = new ArrayList<>();
        for(DetectorType det : detectors.keySet()) {
            if(ADCs.get(det)!=null)
                banks.addAll(ADCs.get(det));
            if(TDCs.get(det)!=null)
                banks.addAll(TDCs.get(det));
            if(WFs.get(det)!=null)
                banks.addAll(WFs.get(det));
        }
        if(!banks.isEmpty()) {
            for(int ib=0; ib<banks.size(); ib++) {
                String bank = banks.get(ib);
                System.out.print(bank);
                if(ib<banks.size()-1)
                    System.out.print(", ");
            }
        }
        else
            System.out.print("none");
        System.out.print("\n\twriting banks: ");
        banks.clear();
        for(DetectorType det : detectors.keySet()) {
            if(ADCs.get(det)!=null)
                banks.add(ADCs.get(det).get(0));
            if(TDCs.get(det)!=null)
                banks.add(TDCs.get(det).get(0));
            if(WFs.get(det)!=null)
                banks.add(WFs.get(det).get(0));
        }
        if(!banks.isEmpty()) {
            for(int ib=0; ib<banks.size(); ib++) {
                String bank = banks.get(ib);
                System.out.print(bank);
                if(ib<banks.size()-1)
                    System.out.print(", ");
            }
        }
        else
            System.out.print("none");
        System.out.println();
    }
    
    private void printOrders() {
        System.out.print("\nSaving hits for the following categories: ");
        for(OrderType order : orders) System.out.print(order.name()+ " ");
        System.out.println("\n");
    }
    
    private boolean hasNonAlertDetectors() {
        for (DetectorType det : detectors.keySet()) {
            if (det != DetectorType.AHDC && det != DetectorType.ATOF) return true;
        }
        return false;
    }

    private boolean needsBg2() {
        for (DetectorType det : detectors.keySet()) {
            if (det != DetectorType.AHDC && det != DetectorType.ATOF
                    && TDCs.containsKey(det)
                    && constants.getInt(det, EventMergerEnum.MERGE_SIZE) > 1) {
                return true;
            }
        }
        return false;
    }

    private int drawNAhdc(int scale) {
        if (!detectors.containsKey(DetectorType.AHDC)) return 0;
        if (xAHDCf >= 0.0) {
            double fl = Math.floor(xAHDCf);
            return (int) fl + (rng.nextDouble() < (xAHDCf - fl) ? 1 : 0);
        }
        return xAHDC >= 0 ? xAHDC : scale;
    }

    private int drawNAtof(int scale) {
        if (!detectors.containsKey(DetectorType.ATOF)) return 0;
        if (xATOFf >= 0.0) {
            double fl = Math.floor(xATOFf);
            return (int) fl + (rng.nextDouble() < (xATOFf - fl) ? 1 : 0);
        }
        return xATOF >= 0 ? xATOF : scale;
    }

    void mergeEvents(DataEvent event, List<DataEvent> bgs) {
        mergeEventsWithCounts(event, bgs, drawNAhdc(bgScale), drawNAtof(bgScale));
    }

    private void mergeEventsWithCounts(DataEvent event, List<DataEvent> bgs, int drawnAhdc, int drawnAtof) {

        if(!event.hasBank("RUN::config"))
            return;
        if(bgs==null)
            return;
        boolean hasNonAlert = hasNonAlertDetectors();
        int needAlert = Math.max(drawnAhdc, drawnAtof);
        if(bgs.isEmpty() && (hasNonAlert || needAlert > 0))
            return;
        for(DataEvent bg : bgs)
            if(!bg.hasBank("RUN::config"))
                return;

        if(event.hasBank("DC::doca")) event.removeBank("DC::doca");
        if(detectors.containsKey(DetectorType.ATOF))
            event.removeBanks("ATOF::hits", "ATOF::clusters");
        if(detectors.containsKey(DetectorType.AHDC))
            event.removeBanks("AHDC::adc", "AHDC::hits", "AHDC::preclusters", "AHDC::clusters",
                              "AHDC::interclusters", "AHDC::docaclusters", "AHDC::track", "AHDC::kftrack",
                              "AHDC::mc", "AHDC::ai:prediction",
                              "ALERT::projections", "ALERT::ai:pid", "ALERT::ai:prepid", "ALERT::ai:projections");

        List<DataEvent> bg1;
        List<DataEvent> bg2;
        if (hasNonAlert) {
            int n1 = Math.min(bgScale, bgs.size());
            bg1 = bgs.subList(0, n1);
            if (needsBg2() && bgs.size() > n1) {
                bg2 = bgs.subList(n1, Math.min(2 * bgScale, bgs.size()));
            } else {
                bg2 = Collections.emptyList();
            }
        } else {
            bg1 = bgs;
            bg2 = Collections.emptyList();
        }
        ADCTDCMerger merger = new ADCTDCMerger(constants, event, bg1, bg2);
        merger.setSuppressDoubleHits(suppressDoubleHits);
        merger.setPreserveHitOrder(preserveHitOrder);
        merger.setSelectedOrders(orders);
        merger.setWFMergeLog(wfLog);
        merger.setAhdcPedQuiet(ahdcPedQuiet);
        merger.setAhdcSigBase(ahdcSigBase);
        merger.setAhdcFallbackPedQuiet(ahdcFallbackPedQuiet);
        merger.setAhdcWirePedQuiet(ahdcWirePedQuiet);
        merger.setAhdcTailScale(ahdcTailScale);
        merger.setAhdcKeepNew(ahdcKeepNew);
        merger.setAhdcKeepOverlap(ahdcKeepOverlap);
        merger.setAhdcThinStart(ahdcThinStart);
        merger.setBgPhiRot(bgPhiRot);
        merger.setAhdcOccRef(ahdcOccRef);
        merger.setAhdcOcc300(ahdcOcc300);
        merger.setAhdcHcMaxAlpha(ahdcHcMaxAlpha);
        if (ahdcOccOverride >= 0.0) {
            merger.setAhdcOccOverride(ahdcOccOverride);
        } else if (calibratedBgMeanWfPerEv >= 0.0) {
            merger.setAhdcCalibratedBgMeanWfPerEv(calibratedBgMeanWfPerEv);
            merger.setAhdcMeanX(meanXAHDC());
        } else if (ahdcOccRef >= 0.0) {
            int nAhdcSlice = Math.min(drawnAhdc, bgs.size());
            long totalRows = 0;
            for (int i = 0; i < nAhdcSlice; i++) {
                DataEvent bg = bgs.get(i);
                if (bg.hasBank("AHDC::wf")) totalRows += bg.getBank("AHDC::wf").rows();
            }
            merger.setAhdcOccOverride(totalRows / 576.0);
        }
        merger.setAhdcPedShift(ahdcPedShift);
        merger.setAhdcGainSag(ahdcGainSag);
        merger.setAhdcTotDroopNs(ahdcTotDroopNs);
        merger.setAhdcTotRollKnee(ahdcTotRollKnee);
        merger.setAhdcTotRollPower(ahdcTotRollPower);
        merger.setAhdcScJitterBaseNs(ahdcScJitterBaseNs);
        merger.setAhdcScJitterLayerSlopeNs(ahdcScJitterLayerSlopeNs);
        merger.setAhdcScJitterInnerNs(ahdcScJitterInnerNs);
        merger.setAhdcScDelayBaseNs(ahdcScDelayBaseNs);
        merger.setAhdcHcZsThr(ahdcHcZsThr);
        merger.setAhdcHcZsSig(ahdcHcZsSig);
        merger.setAhdcPileupExtraProb(ahdcPileupExtraProb);
        merger.setAhdcBgOverlapDropProb(ahdcBgOverlapDropProb);
        merger.setRandom(rng);
        for(Map.Entry<DetectorType,Double> shift : timeShifts.entrySet())
            merger.setTimeShift(shift.getKey(), shift.getValue());

        for(DetectorType det : detectors.keySet()) {

            List<DataBank> banks = new ArrayList<>();
            List<String>   names = new ArrayList<>();

            List<Integer> layers = detectors.get(det);

            boolean knownDet = false;
            if(ADCs.containsKey(det)) {
                knownDet = true;
                for(String name : ADCs.get(det))
                    names.add(name);
                DataBank b = merger.mergeADCs(det, layers, ADCs.get(det));
                if(b != null) banks.add(b);
            }
            if(TDCs.containsKey(det)) {
                knownDet = true;
                for(String name : TDCs.get(det))
                    names.add(name);
                DataBank b;
                if (det == DetectorType.ATOF) {
                    int nAtof = Math.min(drawnAtof, bgs.size());
                    b = merger.mergeTDCs(det, layers, TDCs.get(det), bgs.subList(0, nAtof));
                } else {
                    b = merger.mergeTDCs(det, layers, TDCs.get(det));
                }
                if(b != null) banks.add(b);
            }
            if(WFs.containsKey(det)) {
                knownDet = true;
                for(String name : WFs.get(det))
                    names.add(name);
                DataBank b;
                if (det == DetectorType.AHDC) {
                    int nAhdc = Math.min(drawnAhdc, bgs.size());
                    b = merger.mergeWFs(det, layers, WFs.get(det), bgs.subList(0, nAhdc));
                } else {
                    b = merger.mergeWFs(det, layers, WFs.get(det));
                }
                if(b != null) banks.add(b);
            }
            if(!knownDet)
                System.out.println("Unknown detector:" + det);
            else {
                event.removeBanks(names.toArray(String[]::new));
                if(!banks.isEmpty())
                    event.appendBanks(banks.toArray(DataBank[]::new));
            }
        }
    }

    /**
     * Append merged banks to hipo event
     * 
     * @param event
     * @return 
     */
    public boolean mergeEvents(DataEvent event) {

        return this.mergeEvents(event, bgScale);
    }


    private boolean mergeEvents(DataEvent event, int scale) {

        int nAhdc = drawNAhdc(scale);
        int nAtof = drawNAtof(scale);
        int nFetch = Math.max(nAhdc, nAtof);
        if (needsBg2()) {
            nFetch = Math.max(nFetch, 2 * scale);
        } else if (hasNonAlertDetectors()) {
            nFetch = Math.max(nFetch, scale);
        }
        List<DataEvent> eventsBg = this.getBackgroundEvents(nFetch);

        if(eventsBg==null) return false;

        this.mergeEventsWithCounts(event, eventsBg, nAhdc, nAtof);
        return true;
    }

    public static void main(String[] args)  {

        OptionParser parser = new OptionParser("bg-merger");
        parser.addRequired("-o"    ,"merged file");
        parser.addRequired("-i"    ,"signal event file");
        parser.setRequiresInputList(true);
        parser.addOption("-n"    ,"-1", "maximum number of events to process");
        parser.addOption("-d"    ,"ALL", "list of detectors, for example \"DC,FTOF,HTCC\" or \"ALL\" for all available detectors. Use DC1, DC2 or DC3 to select the DC region");
        parser.addOption("-r"    ,"1", "reuse background events: 0-false, 1-true");
        parser.addOption("-s"    ,"1", "suppress double TDC hits on the same component, 0-no suppression, 1-suppression");
        parser.addOption("-l"    ,"1", "preserve initial hit order (for compatibility with truth matching, 0-false, 1-true");
        parser.addOption("-t"    ,"NOMINAL,BGADDED_NOMINAL,BGREMOVED,BGREMOVED_BG,DECREMOVED,DECREMOVED_BG", "list of hit OrderTypes to be saved");
        parser.addOption("-x"    ,"1", "background scale factor");
        parser.addOption("-xAHDC","-1", "AHDC background scale factor (-1 inherits -x)");
        parser.addOption("-xATOF","-1", "ATOF background scale factor (-1 inherits -x)");
        parser.addOption("-xAHDCf","-1", "fractional AHDC background scale factor (<0 inherits -xAHDC / -x)");
        parser.addOption("-xATOFf","-1", "fractional ATOF background scale factor (<0 inherits -xATOF / -x)");
        parser.addOption("-bgPhiRot","0", "apply random azimuthal rotation to background slices >= 1 (0-false, 1-true)");
        parser.addOption("-ahdcKeepNew",     "1.0", "keep fraction for new AHDC background channels in thinned passes");
        parser.addOption("-ahdcKeepOverlap", "1.0", "keep fraction for overlapping AHDC background channels in thinned passes");
        parser.addOption("-ahdcThinStart",   "1",   "0-based background slice index where AHDC thinning begins");
        parser.addOption("-ahdcTailScale",   "1.0", "scale factor on (s_bg - ped_quiet) for AHDC background waveforms");
        parser.addOption("-ahdcPedQuiet",    "-1",  "AHDC quiet pedestal baseline (<0 auto-calibrates per wire from bg files)");
        parser.addOption("-ahdcSigBase",     "-1",  "AHDC signal baseline for time=0 early-bleed waveforms (<0 uses per-row s[0..3] pedestal)");
        parser.addOption("-ahdcOccOverride", "-1",  "override AHDC effective occupancy for HC signal modifiers (<0 auto-computes)");
        parser.addOption("-ahdcOccRef",      "-1",  "AHDC reference occupancy below which HC signal modifiers are inert (<0 disables HC modifiers)");
        parser.addOption("-ahdcOcc300",      "0.242", "AHDC 300 nA occupancy scale point for hcAlpha=1");
        parser.addOption("-ahdcHcMaxAlpha",  "1.6", "maximum hcAlpha clamp for high-current AHDC scaling");
        parser.addOption("-ahdcPedShift",    "0",   "baseline pedestal shift (ADC) applied to AHDC background waveforms");
        parser.addOption("-ahdcGainSag",     "",    "comma-separated 8 per-layer space-charge gain sag fractions for layers {11,21,22,31,32,41,42,51}");
        parser.addOption("-ahdcTotDroopNs",  "0",   "AHDC falling-edge ToT compression droop in ns at hcAlpha=1");
        parser.addOption("-ahdcTotRollKnee", "300.0", "AHDC ToT compression amplitude roll-off knee in ADC");
        parser.addOption("-ahdcTotRollPower","2.5", "AHDC ToT compression amplitude roll-off power");
        parser.addOption("-ahdcScJitterBaseNs",       "0", "AHDC space-charge sub-sample jitter base sigma in ns");
        parser.addOption("-ahdcScJitterLayerSlopeNs", "0", "AHDC space-charge sub-sample jitter layer slope sigma in ns");
        parser.addOption("-ahdcScJitterInnerNs",      "0", "AHDC space-charge sub-sample jitter extra L11 sigma in ns");
        parser.addOption("-ahdcScDelayBaseNs",        "0", "AHDC space-charge positive drift delay in ns at hcAlpha=1");
        parser.addOption("-ahdcHcZsThr",     "0",   "AHDC HC zero-suppression excess threshold in ADC at hcAlpha=1 (0 disables)");
        parser.addOption("-ahdcHcZsSig",     "12.0","AHDC HC zero-suppression threshold noise sigma in ADC");
        parser.addOption("-ahdcPileupExtraProb", "0", "extra probability per waveform of injecting a wfType==3 second pileup peak at hcAlpha=1");
        parser.addOption("-ahdcBgOverlapDropProb", "0", "AHDC same-wire early-BG channel capture drop probability at hcAlpha=1");
        parser.addOption("-bgMix",           "0",   "mix background files round-robin per event slot (0-false, 1-true)");
        parser.addOption("-seed",            "20261118", "random seed for AHDC thinning");
        parser.addOption("-ahdcShift", "0", "time shift of background AHDC::wf rows in ns");
        parser.addOption("-atofShift", "0", "time shift of background ATOF::tdc hits in TDC counts");
        parser.parse(args);

        if(parser.hasOption("-i") && parser.hasOption("-o")){

            String dataFile   = parser.getOption("-i").stringValue();
            String outputFile = parser.getOption("-o").stringValue();
            List<String> bgFiles = parser.getInputList();

            int     maxEvents   = parser.getOption("-n").intValue();
            String  detectors   = parser.getOption("-d").stringValue();
            String  ordertypes  = parser.getOption("-t").stringValue();
            boolean doubleHits  = (parser.getOption("-s").intValue()==1);
            int     bgScale     = parser.getOption("-x").intValue();
            int     xAhdc       = parser.getOption("-xAHDC").intValue();
            int     xAtof       = parser.getOption("-xATOF").intValue();
            double  xAhdcF      = parser.getOption("-xAHDCf").doubleValue();
            double  xAtofF      = parser.getOption("-xATOFf").doubleValue();
            boolean bgPhiRot    = (parser.getOption("-bgPhiRot").intValue()==1);
            double  keepNew     = parser.getOption("-ahdcKeepNew").doubleValue();
            double  keepOverlap = parser.getOption("-ahdcKeepOverlap").doubleValue();
            int     thinStart   = parser.getOption("-ahdcThinStart").intValue();
            double  tailScale   = parser.getOption("-ahdcTailScale").doubleValue();
            double  pedQuiet    = parser.getOption("-ahdcPedQuiet").doubleValue();
            double  sigBase     = parser.getOption("-ahdcSigBase").doubleValue();
            double  occOverride = parser.getOption("-ahdcOccOverride").doubleValue();
            double  occRef      = parser.getOption("-ahdcOccRef").doubleValue();
            double  occ300      = parser.getOption("-ahdcOcc300").doubleValue();
            double  hcMaxAlpha  = parser.getOption("-ahdcHcMaxAlpha").doubleValue();
            double  pedShift    = parser.getOption("-ahdcPedShift").doubleValue();
            String  gainSagSpec = parser.getOption("-ahdcGainSag").stringValue();
            double  totDroopNs  = parser.getOption("-ahdcTotDroopNs").doubleValue();
            double  totRollKnee = parser.getOption("-ahdcTotRollKnee").doubleValue();
            double  totRollPow  = parser.getOption("-ahdcTotRollPower").doubleValue();
            double  scJitBase   = parser.getOption("-ahdcScJitterBaseNs").doubleValue();
            double  scJitSlope  = parser.getOption("-ahdcScJitterLayerSlopeNs").doubleValue();
            double  scJitInner  = parser.getOption("-ahdcScJitterInnerNs").doubleValue();
            double  scDelayBase = parser.getOption("-ahdcScDelayBaseNs").doubleValue();
            double  hcZsThr     = parser.getOption("-ahdcHcZsThr").doubleValue();
            double  hcZsSig     = parser.getOption("-ahdcHcZsSig").doubleValue();
            double  puProb      = parser.getOption("-ahdcPileupExtraProb").doubleValue();
            double  ovDropProb  = parser.getOption("-ahdcBgOverlapDropProb").doubleValue();
            boolean bgMix       = (parser.getOption("-bgMix").intValue()==1);
            long    seed        = parser.getOption("-seed").longValue();
            boolean reuseBG     = (parser.getOption("-r").intValue()==1);
            boolean hitOrder    = (parser.getOption("-l").intValue()==1);
            double  ahdcShift   = parser.getOption("-ahdcShift").doubleValue();
            int     atofShift   = parser.getOption("-atofShift").intValue();


            // Reader for signal events
            HipoDataSource readerData = new HipoDataSource();
            readerData.open(dataFile);

            //Writer
            HipoDataSync writer = readerData.createWriter();
            writer.setCompressionType(2);
            writer.open(outputFile);

            EventMerger merger = new EventMerger(detectors.split(","),
                                                 readerData.getReader().getSchemaFactory(),
                                                 ordertypes.split(","),
                                                 doubleHits,hitOrder);
            merger.setXAHDC(xAhdc);
            merger.setXATOF(xAtof);
            merger.setXAHDCf(xAhdcF);
            merger.setXATOFf(xAtofF);
            merger.setBgPhiRot(bgPhiRot);
            merger.setAhdcKeepNew(keepNew);
            merger.setAhdcKeepOverlap(keepOverlap);
            merger.setAhdcThinStart(thinStart);
            merger.setAhdcTailScale(tailScale);
            merger.setAhdcPedQuiet(pedQuiet);
            merger.setAhdcSigBase(sigBase);
            merger.setAhdcOccOverride(occOverride);
            merger.setAhdcOccRef(occRef);
            merger.setAhdcOcc300(occ300);
            merger.setAhdcHcMaxAlpha(hcMaxAlpha);
            merger.setAhdcPedShift(pedShift);
            merger.setAhdcGainSag(gainSagSpec);
            merger.setAhdcTotDroopNs(totDroopNs);
            merger.setAhdcTotRollKnee(totRollKnee);
            merger.setAhdcTotRollPower(totRollPow);
            merger.setAhdcScJitterBaseNs(scJitBase);
            merger.setAhdcScJitterLayerSlopeNs(scJitSlope);
            merger.setAhdcScJitterInnerNs(scJitInner);
            merger.setAhdcScDelayBaseNs(scDelayBase);
            merger.setAhdcHcZsThr(hcZsThr);
            merger.setAhdcHcZsSig(hcZsSig);
            merger.setAhdcPileupExtraProb(puProb);
            merger.setAhdcBgOverlapDropProb(ovDropProb);
            merger.setMixBgFiles(bgMix);
            merger.setSeed(seed);
            if(!merger.setBgFiles(bgFiles, bgScale, reuseBG))
                System.exit(1);
            if(ahdcShift!=0) merger.setTimeShift(DetectorType.AHDC, ahdcShift);
            if(atofShift!=0) merger.setTimeShift(DetectorType.ATOF, atofShift);
                
            int counter = 0;

            ProgressPrintout  progress = new ProgressPrintout();
            while (readerData.hasEvent()) {

                counter++;

                //System.out.println("************************************************************* ");
                DataEvent eventData = readerData.getNextEvent();
                
                if(merger.mergeEvents(eventData))
                    writer.writeEvent(eventData);
                else
                    maxEvents = counter;
                
                progress.updateStatus();
                if(maxEvents>0){
                    if(counter>=maxEvents) break;
                }
            }
            progress.showStatus();
            writer.close();
            merger.closeBgReaders();
            readerData.close();
            if(merger.WFs.keySet().stream().anyMatch(merger.detectors::containsKey))
                System.out.println(merger.getWFMergeLog());
        }

    }

}
