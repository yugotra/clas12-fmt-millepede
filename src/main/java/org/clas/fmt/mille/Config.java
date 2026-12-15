package org.clas.fmt.mille;

import java.io.FileInputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.List;
import java.util.Properties;
import java.util.TreeSet;

/**
 * Key/value configuration: a Java properties file plus command line overrides
 * of the form --key=value.  All getters take a default so that a missing key is
 * never fatal; the effective configuration is dumped at start-up.
 */
public class Config {

    private final Properties props = new Properties();
    private final Properties used  = new Properties();

    public Config() {}

    public void loadFile(String file) throws IOException {
        try (FileInputStream in = new FileInputStream(file)) {
            props.load(in);
        }
    }

    /** Accepts "--key=value" or "key=value". */
    public void override(String kv) {
        String s = kv.startsWith("--") ? kv.substring(2) : kv;
        int i = s.indexOf('=');
        if (i <= 0) throw new IllegalArgumentException("bad override '" + kv + "', expected key=value");
        props.setProperty(s.substring(0, i).trim(), s.substring(i + 1).trim());
    }

    public boolean has(String key) { return props.containsKey(key); }

    /** Strips an inline comment ("  # ..." or "  ! ...") from a property value. */
    private static String stripComment(String v) {
        if (v == null) return null;
        for (int i = 1; i < v.length(); i++) {
            char c = v.charAt(i);
            if ((c == '#' || c == '!') && Character.isWhitespace(v.charAt(i - 1))) return v.substring(0, i).trim();
        }
        return v.trim();
    }

    public String get(String key, String def) {
        String v = stripComment(props.getProperty(key));
        if (v == null || v.trim().isEmpty()) v = def;
        if (v != null) used.setProperty(key, v);
        return v;
    }

    public double getD(String key, double def) {
        String v = get(key, Double.toString(def));
        return Double.parseDouble(v);
    }

    public int getI(String key, int def) {
        String v = get(key, Integer.toString(def));
        return Integer.parseInt(v);
    }

    public boolean getB(String key, boolean def) {
        String v = get(key, Boolean.toString(def)).toLowerCase();
        return v.equals("true") || v.equals("1") || v.equals("yes") || v.equals("on");
    }

    public List<Integer> getIntList(String key, String def) {
        List<Integer> out = new ArrayList<>();
        for (String s : get(key, def).split("[,; ]+")) {
            if (s.trim().isEmpty()) continue;
            out.add(Integer.parseInt(s.trim()));
        }
        return out;
    }

    public List<Double> getDoubleList(String key, String def) {
        List<Double> out = new ArrayList<>();
        for (String s : get(key, def).split("[,; ]+")) {
            if (s.trim().isEmpty()) continue;
            out.add(Double.parseDouble(s.trim()));
        }
        return out;
    }

    public List<String> getStringList(String key, String def) {
        List<String> out = new ArrayList<>();
        for (String s : get(key, def).split("[,; ]+")) {
            if (!s.trim().isEmpty()) out.add(s.trim());
        }
        return out;
    }

    /** Dump every key that was actually consulted, with its effective value. */
    public void dumpUsed(PrintStream out) {
        for (String k : new TreeSet<>(used.stringPropertyNames())) {
            out.println("  " + k + " = " + used.getProperty(k));
        }
    }

    public Properties raw() { return props; }
}
