package org.jlab.service.alert;

import java.io.BufferedReader;
import java.io.File;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardCopyOption;
import java.sql.Connection;
import java.sql.DriverManager;
import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.sql.Statement;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.jlab.analysis.physics.TestEvent;
import org.jlab.clara.engine.EngineData;
import org.jlab.clara.engine.EngineDataType;
import org.jlab.detector.base.DetectorType;
import org.jlab.geom.base.ConstantProvider;
import org.jlab.geom.base.Detector;
import org.jlab.geom.detector.alert.AHDC.AlertDCDetector;
import org.jlab.geom.detector.alert.AHDC.AlertDCFactory;
import org.jlab.geom.detector.alert.ATOF.AlertTOFFactory;
import org.jlab.io.base.DataBank;
import org.jlab.io.base.DataEvent;
import org.jlab.io.hipo.HipoDataEvent;
import org.jlab.jnp.hipo4.data.Event;
import org.jlab.jnp.hipo4.data.SchemaFactory;
import org.jlab.rec.ahdc.Hit.Hit;
import org.jlab.rec.ahdc.Hit.HitReader;
import org.jlab.rec.atof.hit.ATOFHit;
import org.jlab.rec.atof.hit.BarHit;
import org.jlab.rec.atof.hit.HitFinder;
import org.jlab.service.ahdc.AHDCEngine;
import org.jlab.service.atof.ATOFEngine;
import org.jlab.utils.CLASResources;
import org.jlab.utils.groups.IndexedTable;
import org.junit.Assume;
import org.junit.Test;

import static org.junit.Assert.*;

/**
 * Tests for guarded CCDB /calibration/alert/ahdc/status loading and 0 < status < 5 hit filtering.
 */
public class AlertStatusMapTest {

    private static final Map<Integer, Integer> AHDC_LAYER_WIRES = new LinkedHashMap<>();

    private static Path resolveBaseCcdbSqlite() {
        String prop = System.getProperty("alert.test.ccdb.sqlite");
        if (prop != null && !prop.isBlank()) {
            return Paths.get(prop.trim());
        }
        String conn = System.getenv("CCDB_CONNECTION");
        if (conn != null && conn.startsWith("sqlite:///")) {
            return Paths.get(conn.substring("sqlite:///".length()));
        }
        return null;
    }

    static {
        AHDC_LAYER_WIRES.put(11, 47);
        AHDC_LAYER_WIRES.put(21, 56);
        AHDC_LAYER_WIRES.put(22, 56);
        AHDC_LAYER_WIRES.put(31, 72);
        AHDC_LAYER_WIRES.put(32, 72);
        AHDC_LAYER_WIRES.put(41, 87);
        AHDC_LAYER_WIRES.put(42, 87);
        AHDC_LAYER_WIRES.put(51, 99);
    }

    private static SchemaFactory loadSchemas() {
        if (System.getProperty("CLAS12DIR") == null) {
            if (new File("../../etc/bankdefs/hipo4").isDirectory()) {
                System.setProperty("CLAS12DIR", "../../");
            } else if (new File("etc/bankdefs/hipo4").isDirectory()) {
                System.setProperty("CLAS12DIR", ".");
            }
        }
        SchemaFactory sf = new SchemaFactory();
        sf.initFromDirectory(CLASResources.getResourcePath("etc/bankdefs/hipo4"));
        return sf;
    }

    private static AlertDCDetector createZeroAlignedAHDCDetector() {
        ConstantProvider zeroCp = new ConstantProvider() {
            @Override public boolean hasConstant(String name) { return false; }
            @Override public int length(String name) { return 0; }
            @Override public double getDouble(String name, int row) { return 0.0; }
            @Override public int getInteger(String name, int row) { return 0; }
        };
        return new AlertDCFactory().createDetectorCLAS(zeroCp);
    }

    private static Detector createZeroAlignedATOFDetector() {
        ConstantProvider zeroCp = new ConstantProvider() {
            @Override public boolean hasConstant(String name) { return false; }
            @Override public int length(String name) { return 0; }
            @Override public double getDouble(String name, int row) { return 0.0; }
            @Override public int getInteger(String name, int row) { return 0; }
        };
        return new AlertTOFFactory().createDetectorCLAS(zeroCp);
    }

    private static DataEvent buildSyntheticAtofTdcEvent(SchemaFactory sf, int run, int[][] rows) {
        DataEvent event = new HipoDataEvent(new Event(), sf);
        if (run > 0) {
            DataBank runCfg = event.createBank("RUN::config", 1);
            runCfg.setInt("run", 0, run);
            event.appendBank(runCfg);
        }
        DataBank tdc = event.createBank("ATOF::tdc", rows.length);
        for (int i = 0; i < rows.length; i++) {
            tdc.setByte("sector", i, (byte) rows[i][0]);
            tdc.setByte("layer", i, (byte) rows[i][1]);
            tdc.setShort("component", i, (short) rows[i][2]);
            tdc.setByte("order", i, (byte) rows[i][3]);
            tdc.setInt("TDC", i, rows[i].length > 4 ? rows[i][4] : 5000);
            tdc.setInt("ToT", i, rows[i].length > 5 ? rows[i][5] : 500);
        }
        event.appendBank(tdc);
        return event;
    }

    private static DataEvent buildSyntheticAdcEvent(SchemaFactory sf, int run, int[][] hits) {
        DataEvent event = new HipoDataEvent(new Event(), sf);
        if (run > 0) {
            DataBank runCfg = event.createBank("RUN::config", 1);
            runCfg.setInt("run", 0, run);
            event.appendBank(runCfg);
        }
        DataBank adc = event.createBank("AHDC::adc", hits.length);
        for (int i = 0; i < hits.length; i++) {
            adc.setByte("sector", i, (byte) hits[i][0]);
            adc.setByte("layer", i, (byte) hits[i][1]);
            adc.setShort("component", i, (short) hits[i][2]);
            adc.setByte("order", i, (byte) 0);
            adc.setInt("ADC", i, 500);
            adc.setFloat("time", i, 300.0f);
            adc.setFloat("ped", i, 200.0f);
            adc.setShort("windex", i, (short) i);
            adc.setInt("integral", i, 1000);
            adc.setFloat("leadingEdgeTime", i, 300.0f);
            adc.setFloat("timeOverThreshold", i, 450.0f);
            adc.setFloat("constantFractionTime", i, 300.0f);
            adc.setShort("wfType", i, (short) 0);
        }
        event.appendBank(adc);
        return event;
    }

    private static void addCalibrationWire(
            int sector, int layer, int wire,
            IndexedTable rawHitCuts, IndexedTable timeOffsets,
            IndexedTable t2d, IndexedTable tot, IndexedTable gains) {
        rawHitCuts.addEntry(sector, layer, wire);
        rawHitCuts.setDoubleValue(0.0, "t_min", sector, layer, wire);
        rawHitCuts.setDoubleValue(500.0, "t_max", sector, layer, wire);
        rawHitCuts.setDoubleValue(100.0, "tot_min", sector, layer, wire);
        rawHitCuts.setDoubleValue(800.0, "tot_max", sector, layer, wire);
        rawHitCuts.setDoubleValue(0.0, "adc_min", sector, layer, wire);
        rawHitCuts.setDoubleValue(10000.0, "adc_max", sector, layer, wire);
        rawHitCuts.setDoubleValue(0.0, "ped_min", sector, layer, wire);
        rawHitCuts.setDoubleValue(500.0, "ped_max", sector, layer, wire);

        timeOffsets.addEntry(sector, layer, wire);
        timeOffsets.setDoubleValue(100.0, "t0", sector, layer, wire);

        t2d.addEntry(sector, layer, wire);
        t2d.setDoubleValue(0.0, "p1_int", sector, layer, wire);
        t2d.setDoubleValue(0.01, "p1_slope", sector, layer, wire);
        t2d.setDoubleValue(0.0, "p2_int", sector, layer, wire);
        t2d.setDoubleValue(0.01, "p2_slope", sector, layer, wire);
        t2d.setDoubleValue(0.0, "p3_int", sector, layer, wire);
        t2d.setDoubleValue(0.01, "p3_slope", sector, layer, wire);
        t2d.setDoubleValue(100.0, "t1_x0", sector, layer, wire);
        t2d.setDoubleValue(10.0, "t1_width", sector, layer, wire);
        t2d.setDoubleValue(200.0, "t2_x0", sector, layer, wire);
        t2d.setDoubleValue(10.0, "t2_width", sector, layer, wire);

        tot.addEntry(sector, layer, wire);
        tot.setDoubleValue(1.0, "totCorr", sector, layer, wire);

        gains.addEntry(sector, layer, wire);
        gains.setDoubleValue(1.0, "gainCorr", sector, layer, wire);
    }

    @Test
    public void hitReaderFiltersStatusesAndKeepsZeroFiveMissingAndNullTable() {
        SchemaFactory sf = loadSchemas();
        AlertDCDetector detector = createZeroAlignedAHDCDetector();

        IndexedTable rawHitCuts = new IndexedTable(3,
                "t_min/D:t_max/D:tot_min/D:tot_max/D:adc_min/D:adc_max/D:ped_min/D:ped_max/D");
        IndexedTable timeOffsets = new IndexedTable(3, "t0/D");
        IndexedTable t2d = new IndexedTable(3,
                "p1_int/D:p1_slope/D:p2_int/D:p2_slope/D:p3_int/D:p3_slope/D:t1_x0/D:t1_width/D:t2_x0/D:t2_width/D");
        IndexedTable tot = new IndexedTable(3, "totCorr/D");
        IndexedTable gains = new IndexedTable(3, "gainCorr/D");

        for (int wire = 1; wire <= 7; wire++) {
            addCalibrationWire(1, 11, wire, rawHitCuts, timeOffsets, t2d, tot, gains);
        }

        IndexedTable statusTable = new IndexedTable(3, "status/I");
        int[] statuses = {0, 1, 2, 3, 4, 5};
        for (int i = 0; i < statuses.length; i++) {
            int wire = i + 1;
            statusTable.addEntry(1, 11, wire);
            statusTable.setIntValue(statuses[i], "status", 1, 11, wire);
        }
        // Wire 8 has status=1 and intentionally NO entry in calibration/T2D tables,
        // verifying status filtering executes before calibration and T2D lookups.
        statusTable.addEntry(1, 11, 8);
        statusTable.setIntValue(1, "status", 1, 11, 8);

        int[][] hitsWithWire8 = {
                {1, 11, 1}, {1, 11, 2}, {1, 11, 3}, {1, 11, 4},
                {1, 11, 5}, {1, 11, 6}, {1, 11, 7}, {1, 11, 8}
        };
        DataEvent event = buildSyntheticAdcEvent(sf, 11, hitsWithWire8);

        HitReader filtered = new HitReader(event, detector, false,
                rawHitCuts, timeOffsets, t2d, tot, gains, statusTable);
        List<Integer> keptWires = new ArrayList<>();
        for (Hit h : filtered.get_AHDCHits()) {
            keptWires.add(h.getWireId());
        }
        assertEquals(Arrays.asList(1, 6, 7), keptWires);

        int[][] calibratedHits = {
                {1, 11, 1}, {1, 11, 2}, {1, 11, 3}, {1, 11, 4},
                {1, 11, 5}, {1, 11, 6}, {1, 11, 7}
        };
        DataEvent eventNoWire8 = buildSyntheticAdcEvent(sf, 11, calibratedHits);

        HitReader nullTableReader = new HitReader(eventNoWire8, detector, false,
                rawHitCuts, timeOffsets, t2d, tot, gains, null);
        assertEquals(7, nullTableReader.get_AHDCHits().size());

        HitReader eightArgReader = new HitReader(eventNoWire8, detector, false,
                rawHitCuts, timeOffsets, t2d, tot, gains);
        assertEquals(7, eightArgReader.get_AHDCHits().size());
    }

    @Test
    public void statusApplyAndRunResolutionPrecedence() {
        String prevApply = System.getProperty("alert.status.apply");
        String prevRun = System.getProperty("alert.status.run");
        try {
            System.clearProperty("alert.status.apply");
            assertTrue(AHDCEngine.isStatusApplyEnabled());

            System.setProperty("alert.status.apply", "  ");
            assertTrue(AHDCEngine.isStatusApplyEnabled());

            System.setProperty("alert.status.apply", "false");
            assertFalse(AHDCEngine.isStatusApplyEnabled());

            System.setProperty("alert.status.apply", " true ");
            assertTrue(AHDCEngine.isStatusApplyEnabled());

            AHDCEngine defaultEngine = new AHDCEngine();
            System.clearProperty("alert.status.run");
            assertEquals(11, AHDCEngine.resolveStatusRun(defaultEngine, 11));
            assertEquals(11, AHDCEngine.resolveStatusRun(null, 11));

            AHDCEngine yamlEngine = new AHDCEngine();
            EngineData cfg = new EngineData();
            cfg.setData(EngineDataType.JSON.toString(), "{\"statusRun\":\"22981\"}");
            yamlEngine.configure(cfg);
            assertEquals(22981, AHDCEngine.resolveStatusRun(yamlEngine, 11));

            System.setProperty("alert.status.run", "23000");
            assertEquals(23000, AHDCEngine.resolveStatusRun(yamlEngine, 11));

            System.setProperty("alert.status.run", "-1");
            assertEquals(11, AHDCEngine.resolveStatusRun(yamlEngine, 11));

            System.setProperty("alert.status.run", "0");
            assertEquals(11, AHDCEngine.resolveStatusRun(yamlEngine, 11));

            System.setProperty("alert.status.run", "not-a-number");
            assertEquals(22981, AHDCEngine.resolveStatusRun(yamlEngine, 11));

            System.clearProperty("alert.status.run");
            EngineData zeroCfg = new EngineData();
            zeroCfg.setData(EngineDataType.JSON.toString(), "{\"statusRun\":\"0\"}");
            yamlEngine.configure(zeroCfg);
            assertEquals(11, AHDCEngine.resolveStatusRun(yamlEngine, 11));
        } finally {
            restoreProperty("alert.status.apply", prevApply);
            restoreProperty("alert.status.run", prevRun);
        }
    }

    @Test
    public void missingStatusTableFallbackInForkedJvm() throws Exception {
        Path baseDb = resolveBaseCcdbSqlite();
        Assume.assumeTrue("Optional base CCDB SQLite unavailable (set -Dalert.test.ccdb.sqlite=...)",
                baseDb != null && Files.isRegularFile(baseDb));
        String baselineOut = runForkedChild(baseDb, "missing-table", null);
        String disabledOut = runForkedChild(baseDb, "missing-table", null,
                "-Dalert.status.apply=false");
        int baseHits = parseIntMetric(baselineOut, "HITS=");
        int disabledHits = parseIntMetric(disabledOut, "HITS=");
        assertTrue("Expected non-zero AHDC::hits in TestEvent", baseHits > 0);
        assertEquals(baseHits, disabledHits);
    }

    @Test
    public void sqliteStatusTableMaskingAndOverridesInForkedJvm() throws Exception {
        Path baseDb = resolveBaseCcdbSqlite();
        Assume.assumeTrue("Optional base CCDB SQLite unavailable (set -Dalert.test.ccdb.sqlite=...)",
                baseDb != null && Files.isRegularFile(baseDb));
        Path tmpDb = Files.createTempFile("sup-ahdc-status-", ".sqlite");
        assertTrue(tmpDb.getFileName().toString().startsWith("sup-"));
        try {
            Files.copy(baseDb, tmpDb, StandardCopyOption.REPLACE_EXISTING);
            insertAhdcStatusTable(tmpDb);

            String defaultOut = runForkedChild(tmpDb, "db-mode", null);
            assertEquals(9, parseIntMetric(defaultOut, "HITS="));

            String propMaskedOut = runForkedChild(tmpDb, "db-mode", null, "-Dalert.status.run=22981");
            assertEquals(3, parseIntMetric(propMaskedOut, "HITS="));
            assertEquals("4:2:1,4:2:2,5:1:1", parseStringMetric(propMaskedOut, "KEPT="));

            String yamlMaskedOut = runForkedChild(tmpDb, "db-mode", "{\"statusRun\":\"22981\"}");
            assertEquals(3, parseIntMetric(yamlMaskedOut, "HITS="));
            assertEquals("4:2:1,4:2:2,5:1:1", parseStringMetric(yamlMaskedOut, "KEPT="));

            String disabledOut = runForkedChild(tmpDb, "db-mode", null,
                    "-Dalert.status.run=22981", "-Dalert.status.apply=false");
            assertEquals(9, parseIntMetric(disabledOut, "HITS="));
        } finally {
            Files.deleteIfExists(tmpDb);
        }
    }

    @Test
    public void hitFinderFiltersWedgeStatusesAndKeepsZeroFiveMissingAndNullTable() {
        SchemaFactory sf = loadSchemas();
        Detector atof = createZeroAlignedATOFDetector();
        IndexedTable effectiveVelocity = new IndexedTable(3, "veff/D");

        IndexedTable statusTable = new IndexedTable(4, "status/I");
        int[] statuses = {0, 1, 2, 3, 4, 5};
        for (int comp = 0; comp < statuses.length; comp++) {
            statusTable.addEntry(0, 0, comp, 0);
            statusTable.setIntValue(statuses[comp], "status", 0, 0, comp, 0);
        }
        // Component 6 intentionally omitted from statusTable to verify missing entries are kept.
        int[][] wedgeRows = {
                {0, 0, 0, 0, 5000, 700},
                {0, 0, 1, 0, 5000, 650},
                {0, 0, 2, 0, 5000, 600},
                {0, 0, 3, 0, 5000, 550},
                {0, 0, 4, 0, 5000, 500},
                {0, 0, 5, 0, 5000, 450},
                {0, 0, 6, 0, 5000, 400}
        };
        DataEvent event = buildSyntheticAtofTdcEvent(sf, 11, wedgeRows);

        HitFinder hf = new HitFinder();
        hf.findHits(event, atof, null, null, effectiveVelocity, 11, statusTable);
        List<Integer> keptComponents = new ArrayList<>();
        for (ATOFHit hit : hf.getWedgeHits()) {
            keptComponents.add(hit.getComponent());
        }
        assertEquals(Arrays.asList(0, 5, 6), keptComponents);
        assertEquals(0, hf.getBarHits().size());

        hf.findHits(event, atof, null, null, effectiveVelocity, 11, null);
        assertEquals(7, hf.getWedgeHits().size());

        hf.findHits(event, atof, null, null, effectiveVelocity, 11);
        assertEquals(7, hf.getWedgeHits().size());
    }

    @Test
    public void hitFinderDropsHalfDeadBarAndKeepsStatusFiveBar() {
        SchemaFactory sf = loadSchemas();
        Detector atof = createZeroAlignedATOFDetector();
        IndexedTable effectiveVelocity = new IndexedTable(3, "veff/D");
        effectiveVelocity.addEntry(0, 0, 10);
        effectiveVelocity.setDoubleValue(200.0, "veff", 0, 0, 10);
        effectiveVelocity.addEntry(0, 1, 10);
        effectiveVelocity.setDoubleValue(200.0, "veff", 0, 1, 10);

        IndexedTable statusTable = new IndexedTable(4, "status/I");
        // Half-dead bar in sector=0, layer=0: order 0 masked (status=1), order 1 good (status=0)
        statusTable.addEntry(0, 0, 10, 0);
        statusTable.setIntValue(1, "status", 0, 0, 10, 0);
        statusTable.addEntry(0, 0, 10, 1);
        statusTable.setIntValue(0, "status", 0, 0, 10, 1);
        // Weak-end bar in sector=0, layer=1: order 0 status=5, order 1 status=0 -> must still pair
        statusTable.addEntry(0, 1, 10, 0);
        statusTable.setIntValue(5, "status", 0, 1, 10, 0);
        statusTable.addEntry(0, 1, 10, 1);
        statusTable.setIntValue(0, "status", 0, 1, 10, 1);

        int[][] halfDeadOnlyRows = {
                {0, 0, 10, 0, 5000, 600},
                {0, 0, 10, 1, 5000, 600}
        };
        DataEvent halfDeadEvent = buildSyntheticAtofTdcEvent(sf, 11, halfDeadOnlyRows);
        HitFinder hf = new HitFinder();
        hf.findHits(halfDeadEvent, atof, null, null, effectiveVelocity, 11, statusTable);
        assertEquals(0, hf.getBarHits().size());
        hf.findHits(halfDeadEvent, atof, null, null, effectiveVelocity, 11, null);
        assertEquals(1, hf.getBarHits().size());

        int[][] bothBarsRows = {
                {0, 0, 10, 0, 5000, 600},
                {0, 0, 10, 1, 5000, 600},
                {0, 1, 10, 0, 5000, 500},
                {0, 1, 10, 1, 5000, 500}
        };
        DataEvent bothBarsEvent = buildSyntheticAtofTdcEvent(sf, 11, bothBarsRows);
        hf.findHits(bothBarsEvent, atof, null, null, effectiveVelocity, 11, statusTable);
        assertEquals(1, hf.getBarHits().size());
        BarHit keptBar = hf.getBarHits().get(0);
        assertEquals(0, keptBar.getSector());
        assertEquals(1, keptBar.getLayer());
        assertEquals(10, keptBar.getComponent());
    }

    @Test
    public void atofMissingStatusTableFallbackInForkedJvm() throws Exception {
        Path baseDb = resolveBaseCcdbSqlite();
        Assume.assumeTrue("Optional base CCDB SQLite unavailable (set -Dalert.test.ccdb.sqlite=...)",
                baseDb != null && Files.isRegularFile(baseDb));
        String baselineOut = runForkedChild(baseDb, "atof-missing-table",
                "{\"UseStartTime\":\"false\"}");
        String disabledOut = runForkedChild(baseDb, "atof-missing-table",
                "{\"UseStartTime\":\"false\"}", "-Dalert.status.apply=false");
        int baseHits = parseIntMetric(baselineOut, "HITS=");
        int disabledHits = parseIntMetric(disabledOut, "HITS=");
        assertTrue("Expected non-zero ATOF::hits in TestEvent", baseHits > 0);
        assertEquals(baseHits, disabledHits);
    }

    @Test
    public void atofSqliteStatusTableMaskingAndOverridesInForkedJvm() throws Exception {
        Path baseDb = resolveBaseCcdbSqlite();
        Assume.assumeTrue("Optional base CCDB SQLite unavailable (set -Dalert.test.ccdb.sqlite=...)",
                baseDb != null && Files.isRegularFile(baseDb));
        Path tmpDb = Files.createTempFile("sup-atof-status-", ".sqlite");
        assertTrue(tmpDb.getFileName().toString().startsWith("sup-"));
        try {
            Files.copy(baseDb, tmpDb, StandardCopyOption.REPLACE_EXISTING);
            insertAhdcStatusTable(tmpDb);
            insertAtofStatusTable(tmpDb);

            String defaultOut = runForkedChild(tmpDb, "atof-db-mode", "{\"UseStartTime\":\"false\"}");
            assertEquals(5, parseIntMetric(defaultOut, "HITS="));

            String propAllMaskedOut = runForkedChild(tmpDb, "atof-db-mode", "{\"UseStartTime\":\"false\"}",
                    "-Dalert.status.run=22981");
            assertEquals(0, parseIntMetric(propAllMaskedOut, "HITS="));

            String yamlAllMaskedOut = runForkedChild(tmpDb, "atof-db-mode",
                    "{\"statusRun\":\"22981\",\"UseStartTime\":\"false\"}");
            assertEquals(0, parseIntMetric(yamlAllMaskedOut, "HITS="));

            String partialMaskedOut = runForkedChild(tmpDb, "atof-db-mode", "{\"UseStartTime\":\"false\"}",
                    "-Dalert.status.run=22712");
            assertEquals(3, parseIntMetric(partialMaskedOut, "HITS="));
            assertEquals("0:0:3,0:1:4,0:1:10", parseStringMetric(partialMaskedOut, "KEPT="));

            String halfDeadBarOut = runForkedChild(tmpDb, "atof-half-dead-bar", "{\"UseStartTime\":\"false\"}",
                    "-Dalert.status.run=22712");
            assertEquals(0, parseIntMetric(halfDeadBarOut, "HITS="));

            String disabledOut = runForkedChild(tmpDb, "atof-db-mode", "{\"UseStartTime\":\"false\"}",
                    "-Dalert.status.run=22981", "-Dalert.status.apply=false");
            assertEquals(5, parseIntMetric(disabledOut, "HITS="));
        } finally {
            Files.deleteIfExists(tmpDb);
        }
    }

    private static void restoreProperty(String key, String prev) {
        if (prev == null) {
            System.clearProperty(key);
        } else {
            System.setProperty(key, prev);
        }
    }

    private static void insertAhdcStatusTable(Path dbPath) throws Exception {
        String baselineVault = buildAhdcStatusVault(false);
        String maskedVault = buildAhdcStatusVault(true);

        try (Connection conn = DriverManager.getConnection("jdbc:sqlite:" + dbPath.toAbsolutePath())) {
            conn.setAutoCommit(false);

            int ahdcDirId;
            try (PreparedStatement ps = conn.prepareStatement(
                    "SELECT d.id FROM directories d "
                            + "JOIN directories p ON d.parentId = p.id "
                            + "JOIN directories gp ON p.parentId = gp.id "
                            + "WHERE gp.name = 'calibration' AND p.name = 'alert' AND d.name = 'ahdc'")) {
                try (ResultSet rs = ps.executeQuery()) {
                    if (!rs.next()) {
                        throw new IllegalStateException("Missing /calibration/alert/ahdc directory in CCDB sqlite");
                    }
                    ahdcDirId = rs.getInt(1);
                }
            }

            int typeId;
            try (PreparedStatement ps = conn.prepareStatement(
                    "INSERT INTO typeTables (directoryId, name, nRows, nColumns, nAssignments, authorId, comment) "
                            + "VALUES (?, 'status', 576, 4, 2, 1, 'unit test ahdc status')",
                    Statement.RETURN_GENERATED_KEYS)) {
                ps.setInt(1, ahdcDirId);
                ps.executeUpdate();
                try (ResultSet rs = ps.getGeneratedKeys()) {
                    rs.next();
                    typeId = rs.getInt(1);
                }
            }

            String[][] cols = {
                    {"sector", "int", "0"},
                    {"layer", "int", "1"},
                    {"component", "int", "2"},
                    {"status", "int", "3"}
            };
            try (PreparedStatement ps = conn.prepareStatement(
                    "INSERT INTO columns (name, typeId, columnType, \"order\") VALUES (?, ?, ?, ?)")) {
                for (String[] col : cols) {
                    ps.setString(1, col[0]);
                    ps.setInt(2, typeId);
                    ps.setString(3, col[1]);
                    ps.setInt(4, Integer.parseInt(col[2]));
                    ps.executeUpdate();
                }
            }

            int runRangeAllId = 1;
            int runRange22981Id;
            try (PreparedStatement ps = conn.prepareStatement(
                    "SELECT id FROM runRanges WHERE runMin = 22981 AND runMax = 22981")) {
                try (ResultSet rs = ps.executeQuery()) {
                    if (rs.next()) {
                        runRange22981Id = rs.getInt(1);
                    } else {
                        try (PreparedStatement ins = conn.prepareStatement(
                                "INSERT INTO runRanges (name, runMin, runMax, comment) VALUES ('', 22981, 22981, '')",
                                Statement.RETURN_GENERATED_KEYS)) {
                            ins.executeUpdate();
                            try (ResultSet grs = ins.getGeneratedKeys()) {
                                grs.next();
                                runRange22981Id = grs.getInt(1);
                            }
                        }
                    }
                }
            }

            insertAssignment(conn, typeId, runRangeAllId, baselineVault, "2026-11-29 00:00:00");
            insertAssignment(conn, typeId, runRange22981Id, maskedVault, "2026-11-30 00:00:00");
            conn.commit();
        }
    }

    private static int getOrInsertRunRange(Connection conn, int run) throws Exception {
        try (PreparedStatement ps = conn.prepareStatement(
                "SELECT id FROM runRanges WHERE runMin = ? AND runMax = ?")) {
            ps.setInt(1, run);
            ps.setInt(2, run);
            try (ResultSet rs = ps.executeQuery()) {
                if (rs.next()) {
                    return rs.getInt(1);
                }
            }
        }
        try (PreparedStatement ins = conn.prepareStatement(
                "INSERT INTO runRanges (name, runMin, runMax, comment) VALUES ('', ?, ?, '')",
                Statement.RETURN_GENERATED_KEYS)) {
            ins.setInt(1, run);
            ins.setInt(2, run);
            ins.executeUpdate();
            try (ResultSet grs = ins.getGeneratedKeys()) {
                grs.next();
                return grs.getInt(1);
            }
        }
    }

    private static void insertAtofStatusTable(Path dbPath) throws Exception {
        String baselineVault = buildAtofStatusVault(0);
        String allMaskedVault = buildAtofStatusVault(22981);
        String partialVault = buildAtofStatusVault(22712);

        try (Connection conn = DriverManager.getConnection("jdbc:sqlite:" + dbPath.toAbsolutePath())) {
            conn.setAutoCommit(false);

            int atofDirId;
            try (PreparedStatement ps = conn.prepareStatement(
                    "SELECT d.id FROM directories d "
                            + "JOIN directories p ON d.parentId = p.id "
                            + "JOIN directories gp ON p.parentId = gp.id "
                            + "WHERE gp.name = 'calibration' AND p.name = 'alert' AND d.name = 'atof'")) {
                try (ResultSet rs = ps.executeQuery()) {
                    if (!rs.next()) {
                        throw new IllegalStateException("Missing /calibration/alert/atof directory in CCDB sqlite");
                    }
                    atofDirId = rs.getInt(1);
                }
            }

            int typeId;
            try (PreparedStatement ps = conn.prepareStatement(
                    "INSERT INTO typeTables (directoryId, name, nRows, nColumns, nAssignments, authorId, comment) "
                            + "VALUES (?, 'status', 720, 5, 3, 1, 'unit test atof status')",
                    Statement.RETURN_GENERATED_KEYS)) {
                ps.setInt(1, atofDirId);
                ps.executeUpdate();
                try (ResultSet rs = ps.getGeneratedKeys()) {
                    rs.next();
                    typeId = rs.getInt(1);
                }
            }

            String[][] cols = {
                    {"sector", "int", "0"},
                    {"layer", "int", "1"},
                    {"component", "int", "2"},
                    {"order", "int", "3"},
                    {"status", "int", "4"}
            };
            try (PreparedStatement ps = conn.prepareStatement(
                    "INSERT INTO columns (name, typeId, columnType, \"order\") VALUES (?, ?, ?, ?)")) {
                for (String[] col : cols) {
                    ps.setString(1, col[0]);
                    ps.setInt(2, typeId);
                    ps.setString(3, col[1]);
                    ps.setInt(4, Integer.parseInt(col[2]));
                    ps.executeUpdate();
                }
            }

            int runRangeAllId = 1;
            int runRange22981Id = getOrInsertRunRange(conn, 22981);
            int runRange22712Id = getOrInsertRunRange(conn, 22712);

            insertAssignment(conn, typeId, runRangeAllId, baselineVault, "2026-11-29 00:00:00");
            insertAssignment(conn, typeId, runRange22981Id, allMaskedVault, "2026-11-30 00:00:00");
            insertAssignment(conn, typeId, runRange22712Id, partialVault, "2026-11-30 00:00:00");
            conn.commit();
        }
    }

    private static void insertAssignment(
            Connection conn, int typeId, int runRangeId, String vault, String created) throws Exception {
        int constantSetId;
        try (PreparedStatement ps = conn.prepareStatement(
                "INSERT INTO constantSets (created, modified, vault, constantTypeId) VALUES (?, ?, ?, ?)",
                Statement.RETURN_GENERATED_KEYS)) {
            ps.setString(1, created);
            ps.setString(2, created);
            ps.setString(3, vault);
            ps.setInt(4, typeId);
            ps.executeUpdate();
            try (ResultSet rs = ps.getGeneratedKeys()) {
                rs.next();
                constantSetId = rs.getInt(1);
            }
        }

        try (PreparedStatement ps = conn.prepareStatement(
                "INSERT INTO assignments (created, modified, variationId, runRangeId, eventRangeId, constantSetId, authorId, comment) "
                        + "VALUES (?, ?, 1, ?, NULL, ?, 1, 'unit test')")) {
            ps.setString(1, created);
            ps.setString(2, created);
            ps.setInt(3, runRangeId);
            ps.setInt(4, constantSetId);
            ps.executeUpdate();
        }
    }

    private static String buildAhdcStatusVault(boolean masked22981) {
        StringBuilder sb = new StringBuilder(576 * 12);
        int rows = 0;
        for (Map.Entry<Integer, Integer> entry : AHDC_LAYER_WIRES.entrySet()) {
            int layer = entry.getKey();
            int nWires = entry.getValue();
            for (int wire = 1; wire <= nWires; wire++) {
                int status = 0;
                if (masked22981) {
                    if (layer <= 41) {
                        status = 1;
                    } else if (layer == 42 && wire == 1) {
                        status = 5;
                    }
                }
                if (rows > 0) {
                    sb.append('|');
                }
                sb.append("1|").append(layer).append('|').append(wire).append('|').append(status);
                rows++;
            }
        }
        assertEquals(576, rows);
        return sb.toString();
    }

    private static String buildAtofStatusVault(int modeRun) {
        StringBuilder sb = new StringBuilder(720 * 12);
        int rows = 0;
        for (int sector = 0; sector < 15; sector++) {
            for (int layer = 0; layer < 4; layer++) {
                for (int comp = 0; comp <= 10; comp++) {
                    int maxOrder = (comp == 10) ? 1 : 0;
                    for (int order = 0; order <= maxOrder; order++) {
                        int status = 0;
                        if (modeRun == 22981) {
                            status = 1;
                        } else if (modeRun == 22712) {
                            if (sector == 0 && layer == 0 && comp == 10 && order == 0) {
                                status = 1; // half-dead bar: order 0 masked, order 1 stays 0
                            } else if (sector == 0 && layer == 0 && comp == 2 && order == 0) {
                                status = 1; // dead wedge
                            } else if (sector == 0 && layer == 0 && comp == 3 && order == 0) {
                                status = 5; // weak wedge (kept)
                            } else if (sector == 0 && layer == 1 && comp == 10 && order == 0) {
                                status = 5; // weak bar end (kept and paired)
                            }
                        }
                        if (rows > 0) {
                            sb.append('|');
                        }
                        sb.append(sector).append('|').append(layer).append('|')
                          .append(comp).append('|').append(order).append('|').append(status);
                        rows++;
                    }
                }
            }
        }
        assertEquals(720, rows);
        return sb.toString();
    }

    private static String runForkedChild(Path dbPath, String mode, String jsonConfig, String... jvmArgs) throws Exception {
        String javaBin = Paths.get(System.getProperty("java.home"), "bin", "java").toString();
        String classpath = System.getProperty("java.class.path");
        String clas12Dir = System.getProperty("CLAS12DIR");
        if (clas12Dir == null) {
            clas12Dir = new File("../../etc/bankdefs/hipo4").isDirectory() ? "../../" : ".";
        }

        List<String> cmd = new ArrayList<>();
        cmd.add(javaBin);
        cmd.add("-Xmx512m");
        cmd.add("-DCLAS12DIR=" + clas12Dir);
        cmd.addAll(Arrays.asList(jvmArgs));
        cmd.add("-cp");
        cmd.add(classpath);
        cmd.add(AlertStatusMapTest.class.getName());
        cmd.add(mode);
        cmd.add(jsonConfig == null ? "" : jsonConfig);

        ProcessBuilder pb = new ProcessBuilder(cmd);
        pb.environment().put("CCDB_CONNECTION", "sqlite:///" + dbPath.toAbsolutePath());
        pb.redirectErrorStream(true);
        Process proc = pb.start();

        StringBuilder out = new StringBuilder();
        try (BufferedReader br = new BufferedReader(new InputStreamReader(proc.getInputStream(), StandardCharsets.UTF_8))) {
            String line;
            while ((line = br.readLine()) != null) {
                out.append(line).append('\n');
            }
        }
        int exit = proc.waitFor();
        assertEquals("Child JVM failed (" + mode + "):\n" + out, 0, exit);
        return out.toString();
    }

    private static int parseIntMetric(String output, String prefix) {
        return Integer.parseInt(parseStringMetric(output, prefix));
    }

    private static String parseStringMetric(String output, String prefix) {
        for (String line : output.split("\\R")) {
            if (line.startsWith(prefix)) {
                return line.substring(prefix.length()).trim();
            }
        }
        fail("Missing metric '" + prefix + "' in output:\n" + output);
        return "";
    }

    public static void main(String[] args) {
        if (args.length < 1) {
            throw new IllegalArgumentException("Expected mode arg");
        }
        String mode = args[0];
        String jsonConfig = (args.length > 1 && !args[1].isEmpty()) ? args[1] : null;

        if (mode.startsWith("atof-")) {
            ATOFEngine engine = new ATOFEngine();
            if (jsonConfig != null) {
                EngineData cfg = new EngineData();
                cfg.setData(EngineDataType.JSON.toString(), jsonConfig);
                engine.configure(cfg);
            }
            if (!engine.init()) {
                throw new IllegalStateException("ATOFEngine.init() returned false");
            }

            DataEvent event;
            if ("atof-missing-table".equals(mode)) {
                event = TestEvent.get(DetectorType.ATOF);
            } else if ("atof-db-mode".equals(mode)) {
                SchemaFactory sf = loadSchemas();
                int[][] testHits = {
                        {0, 0, 2, 0, 5000, 700},
                        {0, 0, 3, 0, 5000, 600},
                        {0, 1, 4, 0, 5000, 500},
                        {0, 0, 10, 0, 5000, 600},
                        {0, 0, 10, 1, 5000, 600},
                        {0, 1, 10, 0, 5000, 500},
                        {0, 1, 10, 1, 5000, 500}
                };
                event = buildSyntheticAtofTdcEvent(sf, 11, testHits);
            } else if ("atof-half-dead-bar".equals(mode)) {
                SchemaFactory sf = loadSchemas();
                int[][] halfDeadBarHits = {
                        {0, 0, 10, 0, 5000, 600},
                        {0, 0, 10, 1, 5000, 600}
                };
                event = buildSyntheticAtofTdcEvent(sf, 11, halfDeadBarHits);
            } else {
                throw new IllegalArgumentException("Unknown mode: " + mode);
            }

            engine.processDataEvent(event);

            int nHits = event.hasBank("ATOF::hits") ? event.getBank("ATOF::hits").rows() : 0;
            StringBuilder kept = new StringBuilder();
            if (nHits > 0) {
                DataBank hitsBank = event.getBank("ATOF::hits");
                for (int i = 0; i < nHits; i++) {
                    if (i > 0) kept.append(',');
                    kept.append(hitsBank.getInt("sector", i))
                        .append(':').append(hitsBank.getInt("layer", i))
                        .append(':').append(hitsBank.getInt("component", i));
                }
            }
            System.out.println("HITS=" + nHits);
            System.out.println("KEPT=" + kept);
            return;
        }

        AHDCEngine engine = new AHDCEngine();
        if (jsonConfig != null) {
            EngineData cfg = new EngineData();
            cfg.setData(EngineDataType.JSON.toString(), jsonConfig);
            engine.configure(cfg);
        }
        if (!engine.init()) {
            throw new IllegalStateException("AHDCEngine.init() returned false");
        }

        DataEvent event;
        if ("missing-table".equals(mode)) {
            event = TestEvent.get(DetectorType.AHDC);
        } else if ("db-mode".equals(mode)) {
            SchemaFactory sf = loadSchemas();
            int[][] testWires = {
                    {1, 11, 1},
                    {1, 21, 1},
                    {1, 22, 1},
                    {1, 31, 1},
                    {1, 32, 1},
                    {1, 41, 1},
                    {1, 42, 1},
                    {1, 42, 2},
                    {1, 51, 1}
            };
            event = buildSyntheticAdcEvent(sf, 11, testWires);
        } else {
            throw new IllegalArgumentException("Unknown mode: " + mode);
        }

        engine.processDataEvent(event);

        int nHits = event.hasBank("AHDC::hits") ? event.getBank("AHDC::hits").rows() : 0;
        StringBuilder kept = new StringBuilder();
        if (nHits > 0) {
            DataBank hitsBank = event.getBank("AHDC::hits");
            for (int i = 0; i < nHits; i++) {
                if (i > 0) kept.append(',');
                kept.append(hitsBank.getByte("superlayer", i))
                    .append(':').append(hitsBank.getByte("layer", i))
                    .append(':').append(hitsBank.getInt("wire", i));
            }
        }
        System.out.println("HITS=" + nHits);
        System.out.println("KEPT=" + kept);
    }
}
