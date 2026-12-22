package org.jlab.rec.ahdc.Distance;

import static org.junit.Assert.assertEquals;

import java.util.ArrayList;
import java.util.List;
import org.jlab.rec.ahdc.AHDCCluster.AHDCCluster;
import org.jlab.rec.ahdc.PreCluster.PreCluster;
import org.jlab.rec.alert.Track.TrackCandidate;
import org.junit.Test;

/** Distance track finder with and without short tracks, on synthetic clusters without hits. */
public class DistanceTest {

    private static AHDCCluster cluster(double radius, double phi) {
        AHDCCluster c = new AHDCCluster(-radius * Math.sin(phi), -radius * Math.cos(phi), 0) {
            @Override
            public ArrayList<PreCluster> get_PreClusters_list() { return new ArrayList<>(); }
        };
        c.set_Radius(radius);
        c.set_Phi(phi);
        return c;
    }

    /** clusters on a slightly curved road, one per radius. */
    private static List<AHDCCluster> road(double... radii) {
        List<AHDCCluster> clusters = new ArrayList<>();
        for (int i = 0; i < radii.length; i++) clusters.add(cluster(radii[i], 1.0 + 0.04 * i + 0.005 * i * i));
        return clusters;
    }

    private static List<TrackCandidate> find(boolean shortTracks, List<AHDCCluster> clusters) {
        Distance distance = new Distance(shortTracks);
        distance.find_track(clusters);
        return distance.get_AHDCTrackCandidates();
    }

    @Test
    public void threeClustersNeedShortTracks() {
        assertEquals(0, find(false, road(35, 45, 55)).size());
        List<AHDCCluster> clusters = road(35, 45, 55);
        List<AHDCCluster> expected = new ArrayList<>(clusters);
        List<TrackCandidate> tracks = find(true, clusters);
        assertEquals(1, tracks.size());
        assertEquals(expected, tracks.get(0).get_Clusters());
    }

    @Test
    public void threeClustersNeedDistinctRadii() {
        assertEquals(0, find(true, road(35, 45, 45)).size());
    }

    @Test
    public void fourClusterTrackUnchanged() {
        List<AHDCCluster> clusters = road(35, 45, 55, 65);
        List<TrackCandidate> off = find(false, new ArrayList<>(clusters));
        List<TrackCandidate> on = find(true, new ArrayList<>(clusters));
        assertEquals(1, off.size());
        assertEquals(1, on.size());
        assertEquals(clusters, off.get(0).get_Clusters());
        assertEquals(clusters, on.get(0).get_Clusters());
    }

    @Test
    public void radiusToleranceOnlyWithShortTracks() {
        assertEquals(0, find(false, road(35.5, 45.5, 55.5, 65.5)).size());
        List<TrackCandidate> on = find(true, road(35.5, 45.5, 55.5, 65.5));
        assertEquals(1, on.size());
        assertEquals(4, on.get(0).get_Clusters().size());
    }
}
