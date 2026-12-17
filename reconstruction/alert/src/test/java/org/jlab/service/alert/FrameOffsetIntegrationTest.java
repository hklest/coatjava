package org.jlab.service.alert;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;

import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.sql.Connection;
import java.sql.DriverManager;
import java.sql.Statement;
import java.util.ArrayList;
import java.util.List;
import org.junit.After;
import org.junit.Test;

/** Unit and synthetic-CCDB integration tests for ALERT /geometry/alert/frame_offset handling. */
public class FrameOffsetIntegrationTest {

    private String savedFrameOffset;
    private String savedFrameCcdb;
    private boolean savedProps;

    private void snapshotProps() {
        if (!savedProps) {
            savedFrameOffset = System.getProperty("ahdc.kf.frameoffset");
            savedFrameCcdb = System.getProperty("ahdc.kf.frame.ccdb");
            savedProps = true;
        }
    }

    private static void restoreProp(String key, String value) {
        if (value == null) {
            System.clearProperty(key);
        } else {
            System.setProperty(key, value);
        }
    }

    @After
    public void cleanupProps() {
        if (savedProps) {
            restoreProp("ahdc.kf.frameoffset", savedFrameOffset);
            restoreProp("ahdc.kf.frame.ccdb", savedFrameCcdb);
            savedProps = false;
        }
    }

    @Test
    public void resolveFrameOffsetDefaultsCcdbAndOverrides() {
        snapshotProps();
        System.clearProperty("ahdc.kf.frameoffset");
        System.clearProperty("ahdc.kf.frame.ccdb");

        // Torus defaults when CCDB value is absent or non-finite
        assertEquals(-67.0, ALERTEngine.resolveFrameOffsetMm(1.0, null), 0.0);
        assertEquals(-36.0, ALERTEngine.resolveFrameOffsetMm(-1.0, null), 0.0);
        assertEquals(-36.0, ALERTEngine.resolveFrameOffsetMm(0.0, null), 0.0);
        assertEquals(-67.0, ALERTEngine.resolveFrameOffsetMm(1.0, Double.NaN), 0.0);

        // CCDB value overrides torus defaults
        assertEquals(-40.5271, ALERTEngine.resolveFrameOffsetMm(1.0, -40.5271), 1e-12);
        assertEquals(-40.5271, ALERTEngine.resolveFrameOffsetMm(-1.0, -40.5271), 1e-12);

        // ahdc.kf.frame.ccdb=false suppresses CCDB value
        System.setProperty("ahdc.kf.frame.ccdb", "false");
        assertEquals(-67.0, ALERTEngine.resolveFrameOffsetMm(1.0, -40.5271), 0.0);
        assertEquals(-36.0, ALERTEngine.resolveFrameOffsetMm(-1.0, -40.5271), 0.0);

        // Explicit ahdc.kf.frameoffset property overrides both CCDB and ahdc.kf.frame.ccdb=false
        System.setProperty("ahdc.kf.frameoffset", "-52.5");
        assertEquals(-52.5, ALERTEngine.resolveFrameOffsetMm(1.0, -40.5271), 1e-12);
        assertEquals(-52.5, ALERTEngine.resolveFrameOffsetMm(-1.0, null), 1e-12);
    }

    @Test
    public void loadAlertFrameOffsetFromSyntheticSqliteCcdb() throws Exception {
        Path tmpDb = Files.createTempFile("sup-frame-offset-", ".sqlite");
        try {
            createSyntheticFrameOffsetSqlite(tmpDb);

            String javaBin = Paths.get(System.getProperty("java.home"), "bin", "java").toString();
            String classpath = System.getProperty("java.class.path");

            List<String> cmd = new ArrayList<>();
            cmd.add(javaBin);
            cmd.add("-Xmx256m");
            cmd.add("-cp");
            cmd.add(classpath);
            cmd.add(FrameOffsetIntegrationTest.class.getName());

            ProcessBuilder pb = new ProcessBuilder(cmd);
            pb.environment().put("CCDB_CONNECTION", "sqlite:///" + tmpDb.toAbsolutePath());
            pb.redirectErrorStream(true);
            Process proc = pb.start();

            StringBuilder out = new StringBuilder();
            try (BufferedReader br = new BufferedReader(
                    new InputStreamReader(proc.getInputStream(), StandardCharsets.UTF_8))) {
                String line;
                while ((line = br.readLine()) != null) {
                    out.append(line).append('\n');
                }
            }
            int exit = proc.waitFor();
            assertEquals("Synthetic SQLite child JVM failed:\n" + out, 0, exit);
        } finally {
            Files.deleteIfExists(tmpDb);
        }
    }

    private static void createSyntheticFrameOffsetSqlite(Path dbPath) throws Exception {
        try (Connection conn = DriverManager.getConnection("jdbc:sqlite:" + dbPath.toAbsolutePath());
                Statement st = conn.createStatement()) {
            st.executeUpdate("CREATE TABLE schemaVersions (id INTEGER NOT NULL PRIMARY KEY, schemaVersion INTEGER NOT NULL DEFAULT 1)");
            st.executeUpdate("INSERT INTO schemaVersions (id, schemaVersion) VALUES (1, 4)");

            st.executeUpdate("CREATE TABLE directories (id INTEGER NOT NULL PRIMARY KEY AUTOINCREMENT, created TIMESTAMP DEFAULT CURRENT_TIMESTAMP, modified TIMESTAMP DEFAULT '2007-01-01 00:00:00', name VARCHAR(255) NOT NULL, parentId INTEGER NOT NULL DEFAULT 0, authorId INTEGER NOT NULL DEFAULT 1, comment TEXT DEFAULT NULL)");
            st.executeUpdate("INSERT INTO directories (id, name, parentId) VALUES (1, 'geometry', 0)");
            st.executeUpdate("INSERT INTO directories (id, name, parentId) VALUES (2, 'alert', 1)");

            st.executeUpdate("CREATE TABLE variations (id INTEGER NOT NULL PRIMARY KEY AUTOINCREMENT, created TIMESTAMP DEFAULT '2007-01-01 00:00:00', modified TIMESTAMP DEFAULT CURRENT_TIMESTAMP, name VARCHAR(100) NOT NULL, description VARCHAR(255), authorId INTEGER NOT NULL DEFAULT 1, comment TEXT, parentId INTEGER NOT NULL DEFAULT 1)");
            st.executeUpdate("INSERT INTO variations (id, name, parentId) VALUES (1, 'default', 1)");

            st.executeUpdate("CREATE TABLE runRanges (id INTEGER NOT NULL PRIMARY KEY AUTOINCREMENT, created TIMESTAMP DEFAULT '2007-01-01 00:00:00', modified TIMESTAMP DEFAULT CURRENT_TIMESTAMP, name VARCHAR(45), runMin INTEGER NOT NULL, runMax INTEGER NOT NULL, comment TEXT)");
            st.executeUpdate("INSERT INTO runRanges (id, name, runMin, runMax) VALUES (1, 'all', 0, 2147483647)");
            st.executeUpdate("INSERT INTO runRanges (id, name, runMin, runMax) VALUES (2, '', 21284, 23065)");

            st.executeUpdate("CREATE TABLE eventRanges (id INTEGER NOT NULL PRIMARY KEY AUTOINCREMENT, created TIMESTAMP DEFAULT CURRENT_TIMESTAMP, modified TIMESTAMP DEFAULT '2007-01-01 00:00:00', runNumber INTEGER NOT NULL, eventMin INTEGER NOT NULL, eventMax INTEGER NOT NULL, comment TEXT)");
            st.executeUpdate("CREATE TABLE typeTables (id INTEGER NOT NULL PRIMARY KEY AUTOINCREMENT, created TIMESTAMP DEFAULT CURRENT_TIMESTAMP, modified TIMESTAMP DEFAULT '2007-01-01 00:00:00', directoryId INTEGER NOT NULL, name VARCHAR(255) NOT NULL, nRows INTEGER NOT NULL DEFAULT 1, nColumns INTEGER NOT NULL, nAssignments INTEGER NOT NULL DEFAULT 0, authorId INTEGER NOT NULL DEFAULT 1, comment TEXT)");
            st.executeUpdate("INSERT INTO typeTables (id, directoryId, name, nRows, nColumns, nAssignments, comment) VALUES (1, 2, 'frame_offset', 1, 6, 1, 'unit test frame_offset')");

            st.executeUpdate("CREATE TABLE columns (id INTEGER NOT NULL PRIMARY KEY AUTOINCREMENT, created TIMESTAMP DEFAULT CURRENT_TIMESTAMP, modified TIMESTAMP DEFAULT '2007-01-01 00:00:00', name VARCHAR(45) NOT NULL, typeId INTEGER NOT NULL, columnType TEXT, \"order\" INTEGER NOT NULL, comment TEXT)");
            st.executeUpdate("INSERT INTO columns (name, typeId, columnType, \"order\") VALUES ('sector', 1, 'int', 0)");
            st.executeUpdate("INSERT INTO columns (name, typeId, columnType, \"order\") VALUES ('layer', 1, 'int', 1)");
            st.executeUpdate("INSERT INTO columns (name, typeId, columnType, \"order\") VALUES ('component', 1, 'int', 2)");
            st.executeUpdate("INSERT INTO columns (name, typeId, columnType, \"order\") VALUES ('dx', 1, 'double', 3)");
            st.executeUpdate("INSERT INTO columns (name, typeId, columnType, \"order\") VALUES ('dy', 1, 'double', 4)");
            st.executeUpdate("INSERT INTO columns (name, typeId, columnType, \"order\") VALUES ('dz', 1, 'double', 5)");

            st.executeUpdate("CREATE TABLE constantSets (id INTEGER NOT NULL PRIMARY KEY AUTOINCREMENT, created TIMESTAMP DEFAULT CURRENT_TIMESTAMP, modified TIMESTAMP DEFAULT '2007-01-01 00:00:00', vault LONGTEXT NOT NULL, constantTypeId INTEGER NOT NULL)");
            st.executeUpdate("INSERT INTO constantSets (id, vault, constantTypeId) VALUES (1, '0|0|0|0.0684|0.9016|-40.5271', 1)");

            st.executeUpdate("CREATE TABLE assignments (id INTEGER NOT NULL PRIMARY KEY AUTOINCREMENT, created TIMESTAMP DEFAULT CURRENT_TIMESTAMP, modified TIMESTAMP DEFAULT '2007-01-01 00:00:00', variationId INTEGER NOT NULL, runRangeId INTEGER DEFAULT NULL, eventRangeId INTEGER DEFAULT NULL, constantSetId INTEGER NOT NULL, authorId INTEGER NOT NULL DEFAULT 1, comment TEXT)");
            st.executeUpdate("INSERT INTO assignments (id, created, modified, variationId, runRangeId, eventRangeId, constantSetId, comment) VALUES (1, '2026-12-08 00:00:00', '2026-12-08 00:00:00', 1, 2, NULL, 1, 'unit test')");
        }
    }

    public static void main(String[] args) {
        System.clearProperty("ahdc.kf.frameoffset");
        System.clearProperty("ahdc.kf.frame.ccdb");

        ALERTEngine engine = new ALERTEngine();
        for (int dataRun : new int[] {23011, 23014}) {
            engine.loadAlertFrameOffset(dataRun);
            Double loaded = engine.getCcdbFrameOffsetMm();
            assertNotNull("Run " + dataRun + " should load /geometry/alert/frame_offset dz", loaded);
            assertEquals(-40.5271, loaded, 1e-6);
            assertEquals(-40.5271, ALERTEngine.resolveFrameOffsetMm(1.0, loaded), 1e-6);
        }

        // Run 11 has no assignment in /geometry/alert/frame_offset -> null / torus fallback
        engine.loadAlertFrameOffset(11);
        assertNull("Run 11 without frame_offset entry should fall back to null", engine.getCcdbFrameOffsetMm());
        assertEquals(-67.0, ALERTEngine.resolveFrameOffsetMm(1.0, engine.getCcdbFrameOffsetMm()), 0.0);
        assertEquals(-36.0, ALERTEngine.resolveFrameOffsetMm(-1.0, engine.getCcdbFrameOffsetMm()), 0.0);

        // ahdc.kf.frame.ccdb=false skips CCDB lookup
        System.setProperty("ahdc.kf.frame.ccdb", "false");
        engine.loadAlertFrameOffset(23014);
        assertNull(engine.getCcdbFrameOffsetMm());
    }
}
