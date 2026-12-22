package org.jlab.rec.ahdc.KalmanFilter;

import org.jlab.clas.tracking.kalmanfilter.Material;
import org.jlab.clas.tracking.kalmanfilter.Units;

import java.util.HashMap;

/**
 * TO DO: use/rename the relevant materials for ALERT
 * 
 * @author Mathieu Ouillon
 * @author Éric Fuchey 
 * @author Felix Touchte Codjo
 */
public class MaterialMap {

	/** Name of the helium between the target and the AHDC, present only in the corrected materials. */
	static final String HELIUM = "heliumGas";
	/** Outer radius of that helium, mm. */
	static final double HELIUM_RMAX = 30;

	/** The default materials. */
	public static HashMap<String, Material> generateMaterials() {
		return generateMaterials(false);
	}

	/**
	 * @param correctedGas true: AHDC gas (He:CO2 80:20 by volume) with its density at 1 atm and 20 C, 0.8*0.1664 + 0.2*1.842 =
	 *        0.5015 mg/cm3, and helium inside {@link #HELIUM_RMAX}. The default density, 1.39735 mg/cm3, comes from the same sum
	 *        with the mass fractions (0.265, 0.735) in place of the volume fractions.
	 */
	public static HashMap<String, Material> generateMaterials(boolean correctedGas) {
		Units units = Units.CM;

		String name_De      = "deuteriumGas";
		double thickness_De = 1;
		double density_De   = 9.37E-4;
		double ZoverA_De    = 0.496499;
		double X0_De        = 1.3445E+5;
		double IeV_De       = 19.2;

		org.jlab.clas.tracking.kalmanfilter.Material deuteriumGas = new org.jlab.clas.tracking.kalmanfilter.Material(name_De, thickness_De, density_De, ZoverA_De, X0_De, IeV_De, units);

		String name_Bo      = "BONuS12Gas";//80% He, 20% CO2
		double thickness_Bo = 1;
		double density_Bo   = correctedGas ? 5.015E-4 : 1.39735E-3;
		double ZoverA_Bo    = 0.49983;
		double X0_Bo        = correctedGas ? 43.26 / density_Bo : 3.69401E+4; // cm; 43.26 g/cm2 from 1/X0 = 0.265/94.32 + 0.735/36.20
		double IeV_Bo       = 73.5338;

		org.jlab.clas.tracking.kalmanfilter.Material BONuS12 = new org.jlab.clas.tracking.kalmanfilter.Material(name_Bo, thickness_Bo, density_Bo, ZoverA_Bo, X0_Bo, IeV_Bo, units);

		String name_My      = "Mylar";
		double thickness_My = 1;
		double density_My   = 1.4;
		double ZoverA_My    = 0.52037;
		double X0_My        = 28.54;
		double IeV_My       = 78.7;

		org.jlab.clas.tracking.kalmanfilter.Material Mylar = new org.jlab.clas.tracking.kalmanfilter.Material(name_My, thickness_My, density_My, ZoverA_My, X0_My, IeV_My, units);

		String name_Ka      = "Kapton";
		double thickness_Ka = 1;
		double density_Ka   = 1.42;
		double ZoverA_Ka    = 0.51264;
		double X0_Ka        = 28.57;
		double IeV_Ka       = 79.6;

		org.jlab.clas.tracking.kalmanfilter.Material Kapton = new org.jlab.clas.tracking.kalmanfilter.Material(name_Ka, thickness_Ka, density_Ka, ZoverA_Ka, X0_Ka, IeV_Ka, units);

		// density at 1 atm and 20 C
		double density_He = 1.664E-4;
		org.jlab.clas.tracking.kalmanfilter.Material helium = new org.jlab.clas.tracking.kalmanfilter.Material(HELIUM, 1, density_He, 0.49968, 94.32 / density_He, 41.8, units);

		return new HashMap<String, Material>() {
			{
				put("deuteriumGas", deuteriumGas);
				put("Kapton", Kapton);
				put("Mylar", Mylar);
				put("BONuS12Gas", BONuS12);
				if (correctedGas) put(HELIUM, helium);
			}
		};
	}

}
