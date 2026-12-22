package org.jlab.rec.ahdc.GlobalFit;

/**
 * Particle hypothesis of the global fit. It sets the propagation mass and charge, the curvature charge (KAPPA Z, the helix
 * field and the seed rigidity), the stopping and range tables and the Highland scattering priors. {@link #P} reproduces the
 * proton fit bit for bit.
 */
public enum Species {
	P("p", 0.938272088, 1, Family.PSTAR, 2212),
	D("d", 1.875612762, 1, Family.PSTAR, 1000010020),
	T("t", 2.808921136, 1, Family.PSTAR, 1000010030),
	HE3("He3", 2.808391586, 2, Family.ASTAR, 1000020030),
	HE4("He4", 3.727379378, 2, Family.ASTAR, 1000020040);

	/** stopping-table family: NIST PSTAR (protons, scaled for d and t) or ASTAR (alphas, scaled for He3). */
	public enum Family { PSTAR, ASTAR }

	private static final double M_P = 0.938272088, M_HE4 = 3.727379378;

	/** the name used by the YAML key gfitSpecies. */
	public final String label;
	/** mass (GeV) and charge number. */
	public final double mass, z;
	public final Family family;
	/** kinetic-energy scale onto the family's reference particle: its mass over {@link #mass}. */
	public final double tsc;

	/** PDG code. */
	public final int pid;

	Species(String label, double mass, int z, Family family, int pid) {
		this.pid = pid;
		this.label = label;
		this.mass = mass;
		this.z = z;
		this.family = family;
		this.tsc = (family == Family.PSTAR ? M_P : M_HE4) / mass;
	}

	/** the hypothesis of a gfitSpecies value (p, d, t, He3, He4; case-insensitive), null for anything else. */
	public static Species fromLabel(String s) {
		if (s == null) return null;
		for (Species x : values()) if (x.label.equalsIgnoreCase(s.trim())) return x;
		return null;
	}
}
