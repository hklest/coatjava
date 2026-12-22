package org.jlab.rec.ahdc.AHDCCluster;

import org.jlab.geom.prim.Line3D;
import org.jlab.rec.ahdc.PreCluster.PreCluster;

import java.util.ArrayList;
import java.util.List;

/** AHDCClusterFinder
 *
 * \todo description of what it does and how it works
 *
 */
public class AHDCClusterFinder {

	private final ArrayList<AHDCCluster> _AHDCClusters                 = new ArrayList<>();
	private final ArrayList<AHDCCluster> _list_with_maybe_same_cluster = new ArrayList<>();

	private final boolean requireZInChamber; ///< reject stereo pairs crossing outside the chamber

	public AHDCClusterFinder() {this(false);}

	public AHDCClusterFinder(boolean requireZInChamber) {this.requireZInChamber = requireZInChamber;}

	/** The two wire layers must cross at a z inside the chamber, [-198, 172.5] mm. */
	private boolean acceptableStereoPair(PreCluster first, PreCluster second) {
		if (!requireZInChamber) return true;
		Line3D line1 = first.get_hits_list().isEmpty() ? null : first.get_hits_list().get(0).getLine();
		Line3D line2 = second.get_hits_list().isEmpty() ? null : second.get_hits_list().get(0).getLine();
		if (line1 == null || line2 == null) return false;
		double twist1 = Math.atan2(line1.end().y(), line1.end().x()) - Math.atan2(line1.origin().y(), line1.origin().x());
		double twist2 = Math.atan2(line2.end().y(), line2.end().x()) - Math.atan2(line2.origin().y(), line2.origin().x());
		double dTwist = twist1 - twist2;
		if (Math.abs(dTwist) < 1.0e-3 || Math.abs(first.get_Phi() - second.get_Phi()) > Math.PI) return false;
		double z = (first.get_Phi() - second.get_Phi()) / dTwist * (line1.end().z() - line1.origin().z()) + line1.end().z();
		return z >= -198.0 && z <= 172.5;
	}

	private void find_associate_cluster(PreCluster precluster, List<PreCluster> AHDC_precluster_list, int window, int minimal_distance, int super_layer, int layer, int associate_super_layer) {
	    //System.out.println(" precluster superlayer " + precluster.get_Super_layer() + " ref superlayer " + super_layer + " layer " + precluster.get_Layer() + " ref " + layer);
		if (precluster.get_Super_layer() == super_layer && precluster.get_Layer() == layer && !precluster.is_Used()) {
			ArrayList<PreCluster> possible_precluster_list = new ArrayList<>();

			double phi_mean = precluster.get_Phi() + 0.1 * Math.pow(-1, precluster.get_Super_layer()-1);
			double x        = -precluster.get_Radius() * Math.sin(phi_mean);
			double y        = -precluster.get_Radius() * Math.cos(phi_mean);
			for (PreCluster other_precluster : AHDC_precluster_list) {
			    //System.out.println(" othercluster superlayer " + other_precluster.get_Super_layer() + " ref " + associate_super_layer + " layer " + other_precluster.get_Layer() + " ref 1 now");
				if (other_precluster.get_Super_layer() == associate_super_layer && other_precluster.get_Layer() == 1 && !other_precluster.is_Used()) {
					double x_start = x - window;
					double x_end   = x + window;
					double y_start = y - window;
					double y_end   = y + window;
					if (other_precluster.get_X() > x_start && other_precluster.get_X() < x_end && other_precluster.get_Y() > y_start && other_precluster.get_Y() < y_end) {
						possible_precluster_list.add(other_precluster);
					}
				}
			}

			if (possible_precluster_list.size() > 0) {
				double     distance_min    = Double.MAX_VALUE;
				PreCluster best_precluster = null;
				for (PreCluster possible_precluster : possible_precluster_list) {
					double distance      = Math.sqrt((x - possible_precluster.get_X()) * (x - possible_precluster.get_X()) + (y - possible_precluster.get_Y()) * (y - possible_precluster.get_Y()));
					double distance_real = Math.sqrt((precluster.get_X() - possible_precluster.get_X()) * (precluster.get_X() - possible_precluster.get_X()) + (precluster.get_Y() - possible_precluster.get_Y()) * (precluster.get_Y() - possible_precluster.get_Y()));
					if (distance < distance_min && distance_real > minimal_distance) {
						distance_min    = distance;
						best_precluster = possible_precluster;
					}
				}
				if (best_precluster != null && acceptableStereoPair(precluster, best_precluster)) {
					precluster.set_Used(true);
					best_precluster.set_Used(true);
					AHDCCluster new_Cluster = new AHDCCluster(precluster, best_precluster);
					_list_with_maybe_same_cluster.add(new_Cluster);
				}
			}
		}
	}

	public void findCluster(List<PreCluster> AHDC_precluster_list) {
            /// \todo parameters should be exposed 
		int window           = 30;
		int minimal_distance = 10;

		for (PreCluster precluster : AHDC_precluster_list) {
			for (PreCluster other_precluster : AHDC_precluster_list) {
				if (precluster.get_Phi() == 0.0 && 6.0 < other_precluster.get_Phi() && other_precluster.get_Phi() < 2 * Math.PI) {
					precluster.set_Phi(2 * Math.PI);
				}
			}
		}

		// Collections.sort(AHDC_precluster_list);

		for (PreCluster precluster : AHDC_precluster_list) {
			find_associate_cluster(precluster, AHDC_precluster_list, window, minimal_distance, 1, 1, 2);
			find_associate_cluster(precluster, AHDC_precluster_list, window, minimal_distance, 2, 2, 3);
			find_associate_cluster(precluster, AHDC_precluster_list, window, minimal_distance, 3, 2, 4);
			find_associate_cluster(precluster, AHDC_precluster_list, window, minimal_distance, 4, 2, 5);
		}

		for (AHDCCluster cluster : _list_with_maybe_same_cluster) {
			if (!containsCluster(_AHDCClusters, cluster.get_Phi(), cluster.get_Radius())) {
				_AHDCClusters.add(cluster);
			}
		}
	}

	public boolean containsCluster(final List<AHDCCluster> list, double phi, double radius) {
		return list.stream().anyMatch(o -> o.get_Radius() == (radius) && o.get_Phi() == phi);
	}

	public ArrayList<AHDCCluster> get_AHDCClusters() {
		return _AHDCClusters;
	}

}



