package org.jlab.rec.ahdc.Banks;

import java.io.File;
import java.util.ArrayList;
import org.jlab.analysis.physics.TestEvent;
import org.jlab.detector.base.AlertTier1;
import org.jlab.detector.base.DetectorType;
import org.jlab.io.base.DataBank;
import org.jlab.io.base.DataEvent;
import org.jlab.io.hipo.HipoDataEvent;
import org.jlab.rec.alert.Track.Track;
import org.jlab.rec.alert.Track.TrackCandidate;
import org.junit.After;
import org.junit.Before;
import org.junit.Test;
import static org.junit.Assert.*;

/** With the Tier-1 key, a track list holding a null entry gives one bank row per non-null track and no unwritten rows. */
public class RecoBankWriterTest {

    private String previousTier1;

    @Before
    public void tier1On() {
        previousTier1 = System.getProperty(AlertTier1.PROPERTY);
        System.setProperty(AlertTier1.PROPERTY, "true");
    }

    @After
    public void restoreTier1() {
        if (previousTier1 == null) System.clearProperty(AlertTier1.PROPERTY);
        else System.setProperty(AlertTier1.PROPERTY, previousTier1);
    }

    private static DataEvent emptyEvent() {
        if (System.getProperty("CLAS12DIR") == null) {
            if (new File("../../etc/bankdefs/hipo4").isDirectory()) {
                System.setProperty("CLAS12DIR", "../../");
            } else if (new File("etc/bankdefs/hipo4").isDirectory()) {
                System.setProperty("CLAS12DIR", ".");
            }
        }
        HipoDataEvent ev = TestEvent.get(DetectorType.ATOF);
        ev.removeBanks(ev.getBankList());
        return ev;
    }

    private static Track track(int id, double chi2) {
        Track t = new Track(new TrackCandidate(new ArrayList<org.jlab.rec.ahdc.Hit.Hit>()));
        t.set_trackId(id);
        t.set_chi2(chi2);
        return t;
    }

    private static ArrayList<Track> listWithNull() {
        ArrayList<Track> l = new ArrayList<>();
        l.add(track(1, 1.5));
        l.add(null);
        l.add(track(3, 3.5));
        return l;
    }

    @Test
    public void kfTrackBankHasNoUnwrittenRow() {
        DataBank b = new RecoBankWriter().fillAHDCKFTrackBank(emptyEvent(), listWithNull());
        assertEquals(2, b.rows());
        assertEquals(1, b.getInt("trackid", 0));
        assertEquals(3, b.getInt("trackid", 1));
        assertEquals(1.5f, b.getFloat("chi2", 0), 1e-6);
        assertEquals(3.5f, b.getFloat("chi2", 1), 1e-6);
    }

    @Test
    public void trackBankHasNoUnwrittenRow() {
        DataBank b = new RecoBankWriter().fillAHDCTrackBank(emptyEvent(), listWithNull());
        assertEquals(2, b.rows());
        assertEquals(1, b.getInt("trackid", 0));
        assertEquals(3, b.getInt("trackid", 1));
        assertEquals(3.5f, b.getFloat("chi2", 1), 1e-6);
    }
}
