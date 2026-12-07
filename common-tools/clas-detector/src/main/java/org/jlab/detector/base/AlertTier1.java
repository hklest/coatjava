package org.jlab.detector.base;

/**
 * Master key of the ALERT high-occupancy (Tier-1) reconstruction changes: AHDC pulse
 * extraction, hit selection, Kalman-filter and ATOF upgrades, and the global-fit high-rate gate.
 * Off by default, so the stock ALERT output is unchanged. It is on when the JVM property
 * {@code alert.tier1} is {@code true}, set with {@code -Dalert.tier1=true} or by the
 * {@code hcTier1: "true"} engine configuration key (global section of the YAML), which the
 * AHDC, ATOF and ALERT engines apply at the start of {@code init()}.
 */
public final class AlertTier1 {

    public static final String PROPERTY = "alert.tier1";
    public static final String YAML_KEY = "hcTier1";

    private AlertTier1() {}

    /** True when the Tier-1 changes are enabled. */
    public static boolean on() {
        return Boolean.getBoolean(PROPERTY);
    }

    /** The default of a switch: {@code tier1} when the key is on, {@code stock} otherwise. */
    public static String pick(String tier1, String stock) {
        return on() ? tier1 : stock;
    }

    /** Applies the engine configuration value of {@link #YAML_KEY}; null (key absent) leaves the property as it is. */
    public static void configure(String yamlValue) {
        if (yamlValue != null) System.setProperty(PROPERTY, Boolean.toString(Boolean.parseBoolean(yamlValue.trim())));
    }
}
