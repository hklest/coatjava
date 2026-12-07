package org.jlab.detector.pulse;

import java.util.List;
import java.util.ArrayList;
import org.jlab.detector.base.AlertTier1;
import org.jlab.io.base.DataBank;
import org.jlab.io.base.DataEvent;
import org.jlab.jnp.hipo4.data.Bank;
import org.jlab.utils.groups.IndexedTable;
import org.jlab.utils.groups.NamedEntry;

/**
 * A new extraction method dedicated to the AHDC signal waveform
 *
 * Some blocks of code are inspired by MVTFitter.java and Bonus12 (`createBonusBank()`)
 *
 * To do list:
 * - read pedestal from the DB when a baseline cannot be computed
 * - change the definition of ADC to be the max of the peak?
 * - fit waveforms to define arrival time (and charge)
 *
 * @author ftouchte, pilleux
 */
public class ModeAHDC extends HipoExtractor  {
    
    //Parameters, to be read from DB?
    
    //Saturation threshold should be 4095 (2^12-1)
    //But in practice waveforms saturate below it
    private final short ADC_LIMIT = 3600;
    //number of consecutive samples exceeding threshold to consider a saturation plateau
    private final int consecutiveSaturatingSamples = 3;
    //Sampling time in ns
    private final float samplingTime = 48.0f;
    //CF threshold
    private final float amplitudeFractionCFA = 0.5f;
    //For the CFD algo
    private final int binDelayCFD = 5;
    private final float fractionCFD = 0.5f;
    //Number of samples defining the baseline
    private final int nBaselineSamples = 4;
    //threshold for the slope to consider part of a wf flat
    private final int flateness = 200;
    //ADC offset to be considered as the default baseline
    private final float defaultBaseline = 300;
    // dream clock for fine timestamp correction
    private final float dream_clock = 8.0f;

    // Tier-1 tail-aware waveform extraction (tail baseline fit, first threshold crossing, falling-edge clip fix,
    // pile-up waveform type 3, early-rise baseline fix, ToT cut of 225 ns), all enabled with the AlertTier1 key.
    // Read lazily on first use: the extractor is constructed before the engines apply the key.
    private boolean TIER1;
    private boolean switchesLoaded = false;
    //Tail baseline model: decay constant of the tail in samples, quiet pedestal, ridge weight of the pedestal prior
    private static final double TAIL_TAU = 5.75;
    private static final double PED_QUIET = 260.1;
    private static final double TAIL_LAM = 2.0;

    private void ensureSwitches() {
        if (switchesLoaded) return;
        switchesLoaded = true;
        TIER1 = AlertTier1.on();
    }
    
    //Waveform types:
    //wfType 6 ⇒ too small (nsamples <= 10)
    //wfType 5 ⇒ decreasing baseline (or leadingEdgeTime fails)
    //wfType 4 ⇒ bad ToT (ToT < 300)
    //wfType 3 ⇒ pileUp // TO BE DONE
    //wfType 2 ⇒ bad trailingEdgeTime
    //wfType 1 ⇒ saturing
    //wfType 0 ⇒ OK
    // warnings: The ToT does not make sense for type 1 and 2
    //           We shoudl not apply a ToT cut on them
    
    private static class AHDCPulse extends Pulse {
        private long time_ZS;
        private int binMax;
        private int numberOfBins;
        private int effectiveNumberOfBins;
        private short[] samples;
        private double tailAmp = 0.0;
    }
    
    /**
     *
     */
    public void preProcess(AHDCPulse p) {
        assignValidType(0, p);
        p.numberOfBins = p.samples.length;
        // check if the signal is too short
        int countNotZeros = 0;
        boolean FirstNonZeroFromTheTailReached = false;
        for (int i = p.samples.length-1; i >= 0; i--) {
            if (p.samples[i] > 0) {
                countNotZeros++;
                if (!FirstNonZeroFromTheTailReached) {
                    FirstNonZeroFromTheTailReached = true;
                    p.effectiveNumberOfBins = i+1; // this value can be identified as the effective number of bins
                }
            }
        }
        if (countNotZeros <= 10) assignInvalidType(p);
    }
    
    /**
     * This method computes the waveform baseline
     * from the average of the first few samples
     */
    public void baselineComputation(AHDCPulse p)
    {
        ensureSwitches();
        //Default baseline
        float adcOffset = 0;
        
        //Check if the wf has sufficient length, if not it is invalid
        if (p.numberOfBins >= this.nBaselineSamples+1){
            
            //The baseline is the average of the first few samples
            for(int i=0; i<this.nBaselineSamples;i++){
                adcOffset += p.samples[i];
            }
            adcOffset = adcOffset/this.nBaselineSamples;
        }
        else {this.assignInvalidType(p);}//invalid, too short wf
        p.pedestal = adcOffset;
    }

    /**
     * Tail-aware baseline estimation.
     * Regime 1 fits y_i = b0 + A * exp(-t_i / TAIL_TAU) with a Ridge prior pulling b0 toward PED_QUIET.
     * Regime 2 recovers quiet pedestal when the signal starts rising inside samples[0..3].
     */
    private void fitTailBaseline(AHDCPulse p) {
        double ped4 = p.pedestal;
        p.tailAmp = 0.0;
        int effN = Math.min(p.effectiveNumberOfBins, p.numberOfBins);
        if (effN <= 0) return;

        // Regime 1: decaying tail from an earlier hit
        if (ped4 > PED_QUIET + 30.0 && p.samples[0] > p.samples[Math.min(3, effN - 1)] + 10) {
            int kMin = 0;
            int maxWalk = Math.min(20, effN);
            for (int b = 1; b < maxWalk; b++) {
                if (p.samples[b] < p.samples[kMin]) {
                    kMin = b;
                }
                int lookEnd = Math.min(b + 5, effN);
                int maxAhead = p.samples[b];
                for (int j = b + 1; j < lookEnd; j++) {
                    if (p.samples[j] > maxAhead) maxAhead = p.samples[j];
                }
                if (maxAhead - p.samples[kMin] > 40 && p.samples[b] > p.samples[kMin] + 5) {
                    break;
                }
            }

            int kEnd = Math.max(3, Math.min(kMin, 14));
            int limit = Math.min(kEnd, effN - 1);
            int[] idx = new int[limit + 1];
            int count = 0;
            int last = 0;
            idx[count++] = 0;
            for (int bi = 1; bi <= limit; bi++) {
                if (p.samples[bi] <= p.samples[last] + 25) {
                    idx[count++] = bi;
                    last = bi;
                } else {
                    break;
                }
            }

            if (count >= 3) {
                double sumE = 0.0, sumE2 = 0.0, sumY = 0.0, sumEY = 0.0;
                for (int i = 0; i < count; i++) {
                    int bi = idx[i];
                    double e = Math.exp(-bi / TAIL_TAU);
                    double y = p.samples[bi];
                    sumE += e;
                    sumE2 += e * e;
                    sumY += y;
                    sumEY += e * y;
                }
                double m00 = count + TAIL_LAM;
                double m01 = sumE;
                double m11 = sumE2;
                double r0 = sumY + TAIL_LAM * PED_QUIET;
                double r1 = sumEY;
                double det = m00 * m11 - m01 * m01;
                if (Math.abs(det) > 1e-12) {
                    double b0 = (m11 * r0 - m01 * r1) / det;
                    double amp = (m00 * r1 - m01 * r0) / det;
                    if (amp > 0.0) {
                        if (b0 < 180.0 || (b0 > 340.0 && b0 <= 410.0)) {
                            b0 = Math.max(180.0, Math.min(340.0, b0));
                            amp = (m11 > 1e-12) ? Math.max(0.0, (r1 - b0 * m01) / m11) : 0.0;
                        }
                        if (amp > 15.0) {
                            p.pedestal = (float) b0;
                            p.tailAmp = amp;
                        }
                    }
                }
            }
        }

        // Regime 2: early rise inside baseline window samples[0..3]
        if (TIER1 && p.tailAmp == 0.0) {
            if (ped4 > PED_QUIET + 30.0
                    && p.samples[0] <= 340
                    && p.samples[3] > p.samples[0] + 20
                    && p.samples[1] >= p.samples[0] - 10
                    && p.samples[2] >= p.samples[0] - 5) {
                double sum = p.samples[0];
                int cnt = 1;
                for (int j = 1; j < 3; j++) {
                    if (p.samples[j] <= p.samples[0] + 15) {
                        sum += p.samples[j];
                        cnt++;
                    } else {
                        break;
                    }
                }
                double b0 = Math.max(180.0, Math.min(340.0, sum / cnt));
                p.pedestal = (float) b0;
            }
        }
    }
    
    /**
     * This method assigns a new type to the waveform
     * by checking if another more restrictive type had already
     * been assigned
     *
     * @param type an int that is the new wf type to be applied
     */
    public void assignValidType(int type, AHDCPulse p){
        // if a signal has already been classified as type 1 (saturated), do nothing
        if (p.wftype != 1) {
            //We only assign a new type if a more restrictive type was not defined before
            if(type>p.wftype) p.wftype = (short) type;
        }   
    }
    
    /**
     * This method assigns an invalid type (-1) to the waveform
     */
    public void assignInvalidType(AHDCPulse p){
        p.wftype = 6;
    }
    
    /**
     * This method subtracts the baseline,
     * computes the max ADC and corresponding time
     * and the integral of the wf
     *
     * @return an int for status
     *
     */
    public int waveformADCProcessing(AHDCPulse p)
    {
        ensureSwitches();
        //int numberOfBins = this.samples.length;
        
        //Initialize to dummy values
        p.adcMax = -99;
        p.binMax = -99;
        
        //For invalid wf, dummy values kept
        //if(this.pulse.wftype == 6) return 0;
        
        //Checking for saturation
        int nsaturating = 0;
        int maxNsaturating = 0;
        //beginning and end of the saturation plateau
        int startPlateau = -99;
        int endPlateau = -99;
        
        //Looping through samples
        for (int bin = 0; bin < p.numberOfBins; bin++){
            float pedBin = (TIER1 && p.tailAmp > 0.0)
                    ? (float) (p.pedestal + p.tailAmp * Math.exp(-bin / TAIL_TAU))
                    : p.pedestal;
            //Baseline subtraction
            p.samples[bin] = (short) Math.max(p.samples[bin] - pedBin, 0);
            //Look for maximum
            if ((p.adcMax < p.samples[bin]) && (bin >= nBaselineSamples)) { // the max should not be in the baseline
                p.adcMax = p.samples[bin];
                p.binMax = bin;
            }
            //Integration
            p.integral += p.samples[bin];
            
            //Check for saturation: if the sample exceeds the ths
            //and if it belongs to a group of saturating samples
            if(p.samples[bin]>(this.ADC_LIMIT-pedBin)){
                //if this is the first sample saturating, start a new plateau
                if(nsaturating==0) startPlateau = bin;
                //else continue the plateau
                else endPlateau = bin;
                nsaturating++;
                //we store the maximum length of consecutive saturating samples
                if(nsaturating>maxNsaturating) maxNsaturating = nsaturating;
            }
            else nsaturating = 0;//this sample is not in a row of saturating samples
        }
        
        //Saturating samples: if the number of consecutive saturating samples
        //is greater than the limit, we consider the wf saturated
        if(maxNsaturating>=this.consecutiveSaturatingSamples){
            this.assignValidType(1, p);
            //The time is taken as the middle of the plateau
            p.binMax = (startPlateau + endPlateau)/2;
        }
        
        //Define the pulse time as the peak time
        p.time = (p.binMax + p.time_ZS)*this.samplingTime;

        // Compute adcMax
        if (p.adcMax == 0) { 
            assignValidType(5, p);
            return 0;
        } // classification before the fit


        //If there are 2*npts+1 points around the peak
        //(if the peak is not at an edge of the window)
        //Then the peak ADC value is revisited to be the average of these
        //TO DO: just use the adcmax???
        int npts = 1;
        if ((p.binMax - npts >= 0) && (p.binMax + npts <= p.numberOfBins - 1)){
            p.adcMax = 0;
            for (int bin = p.binMax - npts; bin <= p.binMax + npts; bin++) p.adcMax += p.samples[bin];
            p.adcMax = p.adcMax/(2*npts+1);
        }
        
        
        return 0;
    }
    
    /**
     * This method computes the leading edge time
     * and time over threshold
     * over a constant fraction of the peak value
     *
     * @return an int for status
     *
     */
    public int waveformCFAprocessing(AHDCPulse p){
        ensureSwitches();
        
        //Initialization
        p.leadingEdgeTime = -9999;
        p.trailingEdgeTime = -9999;
        p.timeOverThreshold = -9999;

        if (p.binMax < 0) return 0;

        // update adcMax for saturated signals
        float slope_max = 0;
        int bin_slope_max = -1;
        if (p.wftype == 1) {
            for (int bin = 0; bin < p.binMax; bin++) {
                float slope = (p.samples[bin+1] - p.samples[bin])/samplingTime;
                if (slope > slope_max) {
                    slope_max = slope;
                    bin_slope_max = bin;
                }
            }
            // update adcMax: empirical formula
            p.adcMax = -16.371574f + 191.277306f*slope_max;
        }

        // threshold
        float threshold = this.amplitudeFractionCFA*p.adcMax;

        if (threshold < ADC_LIMIT) {

            //Crossing the threshold before the peak
            int binRise = -99;
            float slopeRise = 0;
            int riseMax = TIER1 ? p.binMax : p.binMax - 1;
            for (int bin = 0; bin < riseMax; bin++){
                if (p.samples[bin] < threshold && p.samples[bin+1] >= threshold && p.samples[bin+1] < ADC_LIMIT) {
                    binRise = bin; //Here we keep only the last time the signal crosses the threshold
                    slopeRise = p.samples[binRise+1] - p.samples[binRise];
                    if (TIER1) break;
                } 
                else if (bin > 0 && p.samples[bin] < threshold && p.samples[bin+1] >= threshold) { // we enter here if p.samples[bin+1] >= ADC_LIMIT; in that scenario, the slope is underestimated
                    binRise = bin;
                    slopeRise = p.samples[binRise] - p.samples[binRise-1]; // we extrapolate using the previous slope
                    if (TIER1) break;
                }
            }
            //If the waveform does not cross the ths before the peak
            //it was early or remant from a previous event and we cannot define a leading time
            //we set the time at zero
            if(binRise==-99) {
                this.assignValidType(5, p);
                p.leadingEdgeTime = (0 + p.time_ZS)*this.samplingTime;
            }
            else
            {
                //linear interpolation
                //threshold = leadingtime*(ADC1-ADC0)+ADC0
                float fittedBinRise = (slopeRise == 0) ? binRise : binRise + (threshold - p.samples[binRise])/slopeRise;
                p.leadingEdgeTime = (fittedBinRise + p.time_ZS)*this.samplingTime;
            }
            
            //Crossing the threshold back down after the peak
            int binFall = -99;
            for (int bin = p.binMax; bin < p.numberOfBins-1; bin++){
                if (p.samples[bin] > threshold
                    && p.samples[bin+1] <= threshold
                    && p.samples[bin]>0
                    && (p.samples[bin+1]>0 || (TIER1 && bin + 1 < p.effectiveNumberOfBins))){
                    binFall = bin+1;
                    break; //We keep only the first time the signal crosses back the threshold
                }
            }
            //If the waveform does not cross the ths again
            //it was late and falling edge cannot be defined
            //the time correspond to the end of the signal
            if(binFall==-99) {
                this.assignValidType(2, p);
                p.trailingEdgeTime = (p.effectiveNumberOfBins -1 + p.time_ZS)*this.samplingTime;
            }
            else
            {
                float slopeFall = 0;
                if (binFall - 1 >= 0)
                    slopeFall = p.samples[binFall] - p.samples[binFall-1];
                float fittedBinFall = (slopeFall == 0) ? binFall : binFall-1 + (threshold - p.samples[binFall-1])/slopeFall;
                p.trailingEdgeTime = (fittedBinFall + p.time_ZS)*this.samplingTime;
            }
            
            p.timeOverThreshold = p.trailingEdgeTime - p.leadingEdgeTime;
            // if binFall == -99, the ToT does not make sense
            if (p.timeOverThreshold < (TIER1 ? 225 : 300) && binFall > 0) this.assignValidType(4, p); // tot too small
        } 
        else { // there are necessary type 1, so we use the slope_max
            if (p.wftype == 1) {
                // extraplote the leading edge of the signal using the slope: caution, slope_max is in ADC/ns
                float extrapolatedTime = (threshold-p.samples[bin_slope_max])/slope_max + samplingTime*bin_slope_max;
                p.leadingEdgeTime = extrapolatedTime + p.time_ZS*samplingTime;
                p.timeOverThreshold = p.effectiveNumberOfBins*samplingTime - extrapolatedTime;
            } else { // unexpected behavior
                p.leadingEdgeTime = 0;
                p.timeOverThreshold = 0;
            }
        }
        
        
        
        return 0;
    }
    
    /**
     * This methods extracts a time using the Constant Fraction Discriminator (CFD) algorithm
     * as described in https://commons.wikimedia.org/wiki/File:CFD_Diagram1.jpg for example
     *
     * @return an int for status
     *
     */
    public int computeTimeUsingConstantFractionDiscriminator(AHDCPulse p){
        ensureSwitches();
        //Dummy values for hits for which the leading edge is not defined
        p.constantFractionTime = -99;
        if(p.wftype>=4) return 0;
        
        //int numberOfBins = this.samples.length;
        float[] signal = new float[p.numberOfBins];
        
        // signal generation
        for (int bin = 0; bin < p.numberOfBins; bin++){
            signal[bin] = (1 - this.fractionCFD)*p.samples[bin]; // we fill it with a fraction of the original signal
            if (bin < p.numberOfBins - this.binDelayCFD)
                signal[bin] += -1*this.fractionCFD*p.samples[bin + this.binDelayCFD]; // we advance and invert a complementary fraction of the original signal and superimpose it to the previous signal
        }
        // determine the two humps
        int binHumpSup = 0;
        int binHumpInf = 0;
        for (int bin = 0; bin < p.numberOfBins; bin++){
            if (signal[bin] > signal[binHumpSup])
                binHumpSup = bin;
        }
        for (int bin = 0; bin < binHumpSup; bin++){ // this loop has been added to be sure : binHumpInf < binHumpSup
            if (signal[bin] < signal[binHumpInf])
                binHumpInf = bin;
        }
        // research for zero
        int binZero = 0;
        for (int bin = binHumpInf; bin <= binHumpSup; bin++){
            if (signal[bin] < 0)
                binZero = bin; // last pass below zero
        } // at this stage : binZero < constantFractionTime/samplingTime <= binZero + 1 // constantFractionTime is determined by assuming a linear fit between binZero and binZero + 1
        float slopeCFD = 0;
        if (binZero + 1 <= p.numberOfBins)
            slopeCFD = signal[binZero+1] - signal[binZero];
        float fittedBinZero = (slopeCFD == 0) ? binZero : binZero + (0 - signal[binZero])/slopeCFD;
        p.constantFractionTime = (fittedBinZero + p.time_ZS)*this.samplingTime;
        
        return 0;
    }
    
    private AHDCPulse copyBoundedMeta(AHDCPulse src, short[] subSamples, int effN, int binMax, int winStart, int winEnd) {
        AHDCPulse out = new AHDCPulse();
        out.id = src.id;
        out.timestamp = src.timestamp;
        out.time_ZS = src.time_ZS;
        out.pedestal = src.pedestal;
        out.tailAmp = src.tailAmp;
        out.numberOfBins = src.numberOfBins;
        out.effectiveNumberOfBins = effN;
        out.samples = subSamples;
        out.binMax = binMax;
        out.time = (binMax + src.time_ZS) * this.samplingTime;
        float sum = 0.0f;
        for (int b = winStart; b <= winEnd; b++) {
            sum += subSamples[b];
        }
        out.integral = sum;
        if (binMax - 1 >= winStart && binMax + 1 <= winEnd) {
            out.adcMax = (subSamples[binMax - 1] + subSamples[binMax] + subSamples[binMax + 1]) / 3.0f;
        } else {
            out.adcMax = subSamples[binMax];
        }
        return out;
    }

    private void runBoundedCFA(AHDCPulse p, int winStart, int winEnd, boolean isFirstPeak) {
        p.leadingEdgeTime = -9999;
        p.trailingEdgeTime = -9999;
        p.timeOverThreshold = -9999;
        if (p.binMax < winStart) {
            this.assignValidType(5, p);
            return;
        }

        float threshold = this.amplitudeFractionCFA * p.adcMax;
        if (threshold < ADC_LIMIT) {
            int binRise = -99;
            float slopeRise = 0;
            int riseMax = TIER1 ? p.binMax : p.binMax - 1;
            for (int bin = winStart; bin < riseMax; bin++) {
                if (p.samples[bin] < threshold && p.samples[bin + 1] >= threshold && p.samples[bin + 1] < ADC_LIMIT) {
                    binRise = bin;
                    slopeRise = p.samples[binRise + 1] - p.samples[binRise];
                    if (TIER1) break;
                } else if (bin > winStart && p.samples[bin] < threshold && p.samples[bin + 1] >= threshold) {
                    binRise = bin;
                    slopeRise = p.samples[binRise] - p.samples[binRise - 1];
                    if (TIER1) break;
                }
            }
            if (binRise == -99) {
                p.leadingEdgeTime = (winStart + p.time_ZS) * this.samplingTime;
            } else {
                float fittedBinRise = (slopeRise == 0) ? binRise : binRise + (threshold - p.samples[binRise]) / slopeRise;
                p.leadingEdgeTime = (fittedBinRise + p.time_ZS) * this.samplingTime;
            }

            int binFall = -99;
            int fallLimit = isFirstPeak ? winEnd : p.numberOfBins - 1;
            for (int bin = p.binMax; bin < fallLimit; bin++) {
                if (p.samples[bin] > threshold
                        && p.samples[bin + 1] <= threshold
                        && p.samples[bin] > 0
                        && (p.samples[bin + 1] > 0 || (TIER1 && bin + 1 < p.effectiveNumberOfBins))) {
                    binFall = bin + 1;
                    break;
                }
            }
            if (binFall != -99) {
                float slopeFall = p.samples[binFall] - p.samples[binFall - 1];
                float fittedBinFall = (slopeFall == 0) ? binFall : binFall - 1 + (threshold - p.samples[binFall - 1]) / slopeFall;
                p.trailingEdgeTime = (fittedBinFall + p.time_ZS) * this.samplingTime;
            } else if (isFirstPeak) {
                double slope = (p.samples[winEnd] - p.samples[p.binMax]) / (double) Math.max(1, winEnd - p.binMax);
                double extraBins = (slope < -1e-6) ? (threshold - p.samples[winEnd]) / slope : 0.0;
                extraBins = Math.max(0.0, Math.min(extraBins, 8.0));
                p.trailingEdgeTime = ((float) (winEnd + extraBins) + p.time_ZS) * this.samplingTime;
            } else {
                p.trailingEdgeTime = (p.effectiveNumberOfBins - 1 + p.time_ZS) * this.samplingTime;
            }

            p.timeOverThreshold = p.trailingEdgeTime - p.leadingEdgeTime;
            if (binRise == -99) {
                this.assignValidType(5, p);
            } else if (p.timeOverThreshold < 225) {
                this.assignValidType(4, p);
            } else {
                this.assignValidType(3, p);
            }
        } else {
            this.assignValidType(5, p);
        }
    }

    private AHDCPulse extractPeak1Bounded(AHDCPulse src, short[] origSamples, int p1, int v) {
        short[] sub = new short[src.numberOfBins];
        System.arraycopy(origSamples, 0, sub, 0, v + 1);
        AHDCPulse out = copyBoundedMeta(src, sub, v + 1, p1, 0, v);
        runBoundedCFA(out, 0, v, true);
        return out;
    }

    private AHDCPulse extractPeak2Bounded(AHDCPulse src, short[] origSamples, int v, int effN) {
        short[] sub = new short[src.numberOfBins];
        double vAmp = origSamples[v];
        int binMax2 = v;
        for (int b = v; b < effN; b++) {
            double tailEst = vAmp * Math.exp(-(b - v) / TAIL_TAU);
            sub[b] = (short) Math.max(origSamples[b] - (float) tailEst, 0);
            if (sub[b] > sub[binMax2]) {
                binMax2 = b;
            }
        }
        AHDCPulse out = copyBoundedMeta(src, sub, effN, binMax2, v, effN - 1);
        runBoundedCFA(out, v, effN - 1, false);
        return out;
    }

    /**
     * Pileup detection and bounded sub-window extraction (wftype = 3).
     * Returns null if no separated pileup peaks with a qualifying valley are found.
     */
    private List<AHDCPulse> resolvePileupWF3(AHDCPulse p) {
        int effN = Math.min(p.effectiveNumberOfBins, p.numberOfBins);
        if (effN <= nBaselineSamples) return null;

        List<Integer> rawPeaks = new ArrayList<>();
        for (int b = nBaselineSamples; b < effN; b++) {
            if (p.samples[b] < 60) continue;
            int lo = Math.max(nBaselineSamples, b - 2);
            int hi = Math.min(effN - 1, b + 2);
            boolean isMax = true;
            for (int j = lo; j <= hi; j++) {
                if (p.samples[j] > p.samples[b] || (j < b && p.samples[j] == p.samples[b])) {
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
                    if (p.samples[b] > p.samples[last]) {
                        peaks.set(peaks.size() - 1, b);
                    }
                } else {
                    peaks.add(b);
                }
            }
        }
        if (peaks.size() < 2) return null;

        int bestP1 = -1, bestP2 = -1, bestV = -1, bestMinPeak = -1;
        for (int k = 0; k < peaks.size() - 1; k++) {
            int cand1 = peaks.get(k);
            int cand2 = peaks.get(k + 1);
            if (cand2 - cand1 < 4) continue;
            int v = cand1 + 1;
            for (int b = cand1 + 2; b < cand2; b++) {
                if (p.samples[b] < p.samples[v]) v = b;
            }
            int minPeak = Math.min(p.samples[cand1], p.samples[cand2]);
            if (minPeak - p.samples[v] >= 50 && p.samples[v] <= 0.72 * minPeak) {
                if (minPeak > bestMinPeak) {
                    bestMinPeak = minPeak;
                    bestP1 = cand1;
                    bestP2 = cand2;
                    bestV = v;
                }
            }
        }
        if (bestP1 < 0) return null;

        short[] origSamples = p.samples;
        List<AHDCPulse> out = new ArrayList<>();
        boolean earlyPrePulse = (bestP1 <= 5 && origSamples[bestP2] > origSamples[bestP1]);
        if (earlyPrePulse) {
            out.add(extractPeak2Bounded(p, origSamples, bestV, effN));
        } else {
            out.add(extractPeak1Bounded(p, origSamples, bestP1, bestV));
        }
        return out;
    }

    /**
     * Apply fine timestamp correction
     *
     * adapted from decode/MVTFitter.java
     *
     * @param timestamp for fine time correction
     * @param fineTimeStampResolution correspond to the dream clock (usually equals to 8; but to be checked!)
     */
    
    private void fineTimeStampCorrection(long timestamp, float fineTimeStampResolution, AHDCPulse p) {
        long fineTimeStamp = timestamp & 0x00000007; // keep and convert last 3 bits of binary timestamp
        p.leadingEdgeTime += (double) ((fineTimeStamp+0.5) * fineTimeStampResolution); //fineTimeStampCorrection, only on the leadingEdgeTime for the moment (we don't use timeMax or constantFractionTime in the reconstruction yet)
    }
    
    /**
     * This method extracts relevant information from the waveform
     * and builds a pulse from it
     *
     * @param pars CCDB row
     * @param id link to row in source bank
     * @param timestamp ...
     * @param time_ZS time_ZS time bin of the first channel of the AHDC pulse (linked to zero suppression; if ZS=0, time_ZS == 0)
     * @param samples ADC samples
     */
    @Override
    public List<Pulse> extract(NamedEntry pars, int id, long timestamp, long time_ZS, short... samples){
        ensureSwitches();
        
        //Initialize everything each time a new wf is read
        //and new adc information is extracted.
        //This is messy but avoids feeding the same arguments to all methods
        AHDCPulse pulse = new AHDCPulse();
        pulse.id = id;
        pulse.timestamp = timestamp;
        pulse.time_ZS = time_ZS;
        pulse.samples = samples;
        pulse.binMax = -99;
        
        // Pre Process
        this.preProcess(pulse);

        //Baseline computation
        this.baselineComputation(pulse);

        if (TIER1 && pulse.wftype != 6 && pulse.numberOfBins >= nBaselineSamples + 1) {
            this.fitTailBaseline(pulse);
        }
        
        //Get the ADC information from the pulse (peak ADC and time, integral)
        this.waveformADCProcessing(pulse);

        List<AHDCPulse> resolved = null;
        if (TIER1 && pulse.wftype != 6 && pulse.wftype != 1 && pulse.binMax >= 0 && pulse.adcMax > 0) {
            resolved = this.resolvePileupWF3(pulse);
        }

        List<Pulse> output = new ArrayList<>();
        if (resolved != null) {
            for (AHDCPulse rp : resolved) {
                this.computeTimeUsingConstantFractionDiscriminator(rp);
                this.fineTimeStampCorrection(timestamp, dream_clock, rp);
                output.add(rp);
            }
        } else {
            //Get the time overr threshold
            this.waveformCFAprocessing(pulse);
            
            //Get the CFD time
            this.computeTimeUsingConstantFractionDiscriminator(pulse);
            
            // Fine timestamp correction on leadingEdgeTime
            this.fineTimeStampCorrection(timestamp, dream_clock, pulse);
            
            output.add(pulse);
        }
        return output;
    }
    
    @Override
    public void update(int n, IndexedTable it, DataEvent event, String wfBankName, String adcBankName) {
        DataBank wf = event.getBank(wfBankName);
        if (wf.rows() > 0) {
            event.removeBank(adcBankName);
            List<Pulse> pulses = getPulses(n, it, wf);
            if (pulses != null && !pulses.isEmpty()) {
                DataBank adc = event.createBank(adcBankName, pulses.size());
                for (int i=0; i<pulses.size(); ++i) {
                    copyIndices(wf, adc, TIER1 ? pulses.get(i).id : i, i);
                    adc.setInt("ADC", i, (int)pulses.get(i).adcMax);
                    adc.setFloat("time", i, pulses.get(i).time);
                    adc.setFloat("leadingEdgeTime", i, pulses.get(i).leadingEdgeTime);
                    adc.setFloat("timeOverThreshold", i, pulses.get(i).timeOverThreshold);
                    adc.setFloat("constantFractionTime", i, pulses.get(i).constantFractionTime);
                    adc.setInt("integral", i, (int)pulses.get(i).integral);
                    adc.setFloat("ped", i, pulses.get(i).pedestal);
                    adc.setShort("wfType", i, pulses.get(i).wftype);
                }
                event.appendBank(adc);
            }
        }
    }
    
    @Override
    protected void update(int n, IndexedTable it, Bank wfBank, Bank adcBank) {
        if (wfBank.getRows() > 0) {
            List<Pulse> pulses = getPulses(n, it, wfBank);
            adcBank.reset();
            adcBank.setRows(pulses!=null ? pulses.size() : 0);
            if (pulses!=null && !pulses.isEmpty()) {
                for (int i=0; i<pulses.size(); ++i) {
                    copyIndices(wfBank, adcBank, pulses.get(i).id, i);
                    adcBank.putInt("ADC", i, (int)pulses.get(i).adcMax);
                    adcBank.putFloat("time", i, pulses.get(i).time);
                    adcBank.putFloat("leadingEdgeTime", i, pulses.get(i).leadingEdgeTime);
                    adcBank.putFloat("timeOverThreshold", i, pulses.get(i).timeOverThreshold);
                    adcBank.putFloat("constantFractionTime", i, pulses.get(i).constantFractionTime);
                    adcBank.putInt("integral", i, (int)pulses.get(i).integral);
                    adcBank.putFloat("ped", i, pulses.get(i).pedestal);
                    adcBank.putShort("wfType", i, pulses.get(i).wftype);
                }
            }
        }
    }
}
