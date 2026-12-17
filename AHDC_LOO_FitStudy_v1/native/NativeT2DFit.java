import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.AtomicMoveNotSupportedException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardCopyOption;
import java.nio.file.StandardOpenOption;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlab.groot.data.GraphErrors;
import org.jlab.groot.fitter.DataFitter;
import org.jlab.groot.math.F1D;
import org.jlab.groot.math.UserParameter;

public final class NativeT2DFit {
    private static final int[] LAYERS = {11,21,22,31,32,41,42,51};
    // This is the pinned HitReader/CCDB schema order, NOT F1D's parser order.
    private static final String[] TABLE_PARAMETERS = {
        "p1_int","p1_slope","p2_int","p2_slope","p3_int","p3_slope",
        "t1_x0","t1_width","t2_x0","t2_width",
        "z0","z1","z2","extra1","extra2","chi2ndf"
    };
    private static int bin; private static int nfree;
    private static List<String> FREE_PARAMETERS = Collections.unmodifiableList(
        Arrays.asList(Arrays.copyOf(TABLE_PARAMETERS, 9)));
    private static final String T1 = "(1.0/(1.0+exp(-(x-[t1_x0])/[t1_width])))";
    private static final String T2 = "(1.0/(1.0+exp(-(x-[t2_x0])/10.0)))";
    private static final String EXPRESSION =
        "([p1_int]+[p1_slope]*x)*(1.0-" + T1 + ")+" +
        T1 + "*([p2_int]+[p2_slope]*x)*(1.0-" + T2 + ")+" +
        T2 + "*([p3_int]+[p3_slope]*x)";

    private static final class Point {
        int layer;
        double time, median, q16, q84;
        long count;
    }
    private static final class Baseline {
        final Map<String,Double> initial = new LinkedHashMap<String,Double>();
        final List<String> errors = new ArrayList<String>();
        int wires;
        int referenceWire;
    }

    private static boolean knownLayer(int layer) {
        for (int candidate : LAYERS) if (candidate == layer) return true;
        return false;
    }
    private static double finite(String text, String where) {
        double value = Double.parseDouble(text);
        if (!Double.isFinite(value)) throw new IllegalArgumentException(where + ": nonfinite value");
        return value;
    }
    private static String clean(String text) {
        return text.replace("\ufeff", "").trim();
    }

    private static Map<Integer,List<Point>> readPoints(Path path) throws IOException {
        Map<Integer,List<Point>> result = new LinkedHashMap<Integer,List<Point>>();
        Map<String,Integer> columns = null;
        Set<String> keys = new HashSet<String>();
        for (int layer : LAYERS) result.put(layer, new ArrayList<Point>());
        try (BufferedReader in = Files.newBufferedReader(path, StandardCharsets.UTF_8)) {
            String raw;
            int line = 0;
            while ((raw = in.readLine()) != null) {
                line++;
                raw = clean(raw);
                if (raw.isEmpty() || raw.startsWith("#")) continue;
                String[] fields = raw.split(",", -1);
                for (int i=0; i<fields.length; i++) fields[i] = clean(fields[i]);
                if (columns == null) {
                    columns = new LinkedHashMap<String,Integer>();
                    for (int i=0; i<fields.length; i++) {
                        if (columns.put(fields[i], i) != null)
                            throw new IllegalArgumentException("Duplicate CSV header " + fields[i]);
                    }
                    for (String name : Arrays.asList("layer","time_ns","median_mm","count","q16_mm","q84_mm"))
                        if (!columns.containsKey(name)) throw new IllegalArgumentException("Missing CSV header " + name);
                    continue;
                }
                if (fields.length != columns.size()) throw new IllegalArgumentException("CSV line " + line + ": field count differs from header");
                Point p = new Point();
                p.layer = Integer.parseInt(fields[columns.get("layer")]);
                if (!knownLayer(p.layer)) throw new IllegalArgumentException("CSV line " + line + ": unknown packed AHDC layer " + p.layer);
                p.time = finite(fields[columns.get("time_ns")], "CSV time line " + line);
                p.median = finite(fields[columns.get("median_mm")], "CSV median line " + line);
                p.q16 = finite(fields[columns.get("q16_mm")], "CSV q16 line " + line);
                p.q84 = finite(fields[columns.get("q84_mm")], "CSV q84 line " + line);
                p.count = Long.parseLong(fields[columns.get("count")]);
                if (p.count < 1 || p.time < 0.0 || p.time > 340.0 || p.q16 > p.median || p.median > p.q84)
                    throw new IllegalArgumentException("CSV line " + line + ": invalid count/time/quantile ordering");
                // The caller supplies centers of configured bins; do not silently fit another binning.
                double index = (p.time-bin/2.0)/bin;
                if (Math.abs(index - Math.rint(index)) > 1e-9 || index < 0.0 || index >= 340.0/bin)
                    throw new IllegalArgumentException("CSV line " + line + ": time is not a configured bin center in 0..340 ns");
                String key = p.layer + ":" + Math.round(index);
                if (!keys.add(key)) throw new IllegalArgumentException("CSV duplicate layer/time bin: " + key);
                result.get(p.layer).add(p);
            }
        }
        if (columns == null) throw new IllegalArgumentException("CSV has no header");
        for (List<Point> values : result.values())
            Collections.sort(values, Comparator.comparingDouble(p -> p.time));
        return result;
    }

    private static Map<Integer,Baseline> readBaseline(Path path) throws IOException {
        Map<Integer,Baseline> result = new LinkedHashMap<Integer,Baseline>();
        Set<String> indices = new HashSet<String>();
        for (int layer : LAYERS) result.put(layer, new Baseline());
        int rowCount = 0;
        try (BufferedReader in = Files.newBufferedReader(path, StandardCharsets.UTF_8)) {
            String raw;
            int line = 0;
            while ((raw = in.readLine()) != null) {
                line++;
                raw = clean(raw);
                if (raw.isEmpty() || raw.startsWith("#")) continue;
                int comment = raw.indexOf('#');
                if (comment >= 0) raw = raw.substring(0, comment).trim();
                String[] fields = raw.split("\\s+");
                if (fields[0].equalsIgnoreCase("sector")) {
                    if (fields.length != 19) throw new IllegalArgumentException("CCDB header must have 3 indices +16 named parameters");
                    for (int i=0; i<TABLE_PARAMETERS.length; i++)
                        if (!TABLE_PARAMETERS[i].equals(fields[i+3]))
                            throw new IllegalArgumentException("CCDB schema mismatch at column " + (i+3) + ": expected " + TABLE_PARAMETERS[i]);
                    continue;
                }
                if (fields.length != 19) throw new IllegalArgumentException("CCDB line " + line + ": expected 3 indices +16 values, found " + fields.length);
                int sector = Integer.parseInt(fields[0]);
                int layer = Integer.parseInt(fields[1]);
                int wire = Integer.parseInt(fields[2]);
                if (sector != 1 || !knownLayer(layer) || wire < 1)
                    throw new IllegalArgumentException("CCDB line " + line + ": unexpected sector/layer/wire");
                String index = sector + ":" + layer + ":" + wire;
                if (!indices.add(index)) throw new IllegalArgumentException("CCDB duplicate index " + index);
                double[] values = new double[16];
                for (int i=0; i<16; i++) values[i] = finite(fields[i+3], "CCDB " + index + " " + TABLE_PARAMETERS[i]);
                Baseline baseline = result.get(layer);
                if (baseline.wires == 0) {
                    baseline.referenceWire = wire;
                    for (int i=0; i<10; i++) baseline.initial.put(TABLE_PARAMETERS[i], values[i]);
                } else {
                    for (int i=0; i<10; i++) {
                        if (baseline.initial.get(TABLE_PARAMETERS[i]).doubleValue() != values[i]) {
                            if (baseline.errors.size() < 12)
                                baseline.errors.add("Nonuniform " + TABLE_PARAMETERS[i] + " at wire " + wire + "; reference wire " + baseline.referenceWire);
                        }
                    }
                }
                if (values[9] != 10.0 && baseline.errors.size() < 12)
                    baseline.errors.add("t2_width is not exactly 10 ns at wire " + wire);
                if (values[7] <= 0.0 && baseline.errors.size() < 12)
                    baseline.errors.add("Initial t1_width is not positive at wire " + wire);
                baseline.wires++;
                rowCount++;
            }
        }
        if (rowCount != 576) throw new IllegalArgumentException("CCDB table must have 576 unique wire rows; found " + rowCount);
        for (int layer : LAYERS) if (result.get(layer).wires == 0)
            result.get(layer).errors.add("No baseline rows for layer");
        return result;
    }

    private static Map<String,Object> fitLayer(int layer, List<Point> points, Baseline baseline,
                                               List<String> globalErrors) {
        Map<String,Object> out = new LinkedHashMap<String,Object>();
        List<String> reasons = new ArrayList<String>(globalErrors);
        if (baseline != null) reasons.addAll(baseline.errors);
        out.put("layer", layer);
        out.put("point_count", points == null ? 0 : points.size());
        out.put("minimum_points", nfree+1);
        out.put("native_fit_valid", null);
        out.put("native_isFitValid", null);
        out.put("reasons", reasons);
        out.put("parameters", new LinkedHashMap<String,Object>());
        if (baseline != null) {
            out.put("baseline_wire_rows", baseline.wires);
            out.put("initial_values", baseline.initial);
            out.put("first_ten_parameters_uniform_within_layer", baseline.errors.isEmpty() && baseline.wires > 0);
        }
        if (points == null || points.size() <= nfree) reasons.add("INSUFFICIENT_BINS: need positive NDF");
        if (!reasons.isEmpty()) {
            out.put("status", "INPUT_REJECTED");
            return out;
        }
        try {
            GraphErrors graph = new GraphErrors("median_layer_" + layer);
            for (Point p : points) graph.addPoint(p.time, p.median, 0.0, 0.0);
            // One newly parsed F1D for each fit. No reused fit-validity state and no fixed parameter.
            String expression=EXPRESSION;
            for(String name:baseline.initial.keySet())if(!FREE_PARAMETERS.contains(name)){
                String dec=java.math.BigDecimal.valueOf(baseline.initial.get(name)).toPlainString();
                String token=dec.startsWith("-")?"(0.0-"+dec.substring(1)+")":"("+dec+")";
                expression=expression.replace("["+name+"]",token);
            }
            out.put("actual_expression",expression);
            F1D function = new F1D("t2d_layer_" + layer, expression, 0.0, 340.0);
            if (function.getNPars() != nfree) throw new IllegalStateException("Unexpected count of free F1D parameters");
            Map<String,UserParameter> byName = new LinkedHashMap<String,UserParameter>();
            List<String> actualOrder = new ArrayList<String>();
            for (int i=0; i<function.getNPars(); i++) {
                UserParameter parameter = function.parameter(i);
                if (!FREE_PARAMETERS.contains(parameter.name()) || byName.put(parameter.name(), parameter) != null)
                    throw new IllegalStateException("Unexpected or duplicate parsed F1D parameter " + parameter.name());
                actualOrder.add(parameter.name());
                parameter.setValue(baseline.initial.get(parameter.name()));
            }
            if (!byName.keySet().equals(new HashSet<String>(FREE_PARAMETERS)))
                throw new IllegalStateException("F1D parameter-name set differs from official schema");
            out.put("f1d_parameter_order", actualOrder);
            // W is explicitly equal weights in GROOT FitterFunction. No Q/global stream mutation.
            DataFitter.fit(function, graph, "W");
            boolean nativeValid = function.isFitValid();
            out.put("native_fit_valid", nativeValid);
            out.put("native_isFitValid", nativeValid);
            out.put("native_reported_objective", function.getChiSquare());
            out.put("native_NDF", function.getNDF());
            out.put("expected_NDF", points.size() - nfree);
            Map<String,Object> parameters = new LinkedHashMap<String,Object>();
            boolean finiteParameters = true;
            for (String name : FREE_PARAMETERS) {
                UserParameter parameter = byName.get(name);
                Map<String,Object> item = new LinkedHashMap<String,Object>();
                item.put("value", parameter.value());
                item.put("error", parameter.error());
                item.put("initial", baseline.initial.get(name));
                item.put("free", true);
                parameters.put(name, item);
                finiteParameters &= Double.isFinite(parameter.value()) && Double.isFinite(parameter.error()) && parameter.error() >= 0.0;
            }
            for(String name:baseline.initial.keySet())if(!FREE_PARAMETERS.contains(name))
                parameters.put(name,Map.of("free",false,"literal",true,"initial",baseline.initial.get(name),"value",baseline.initial.get(name),"error",0.0));
            Map<String,Object> literalWidth = new LinkedHashMap<String,Object>();
            literalWidth.put("value", 10.0);
            literalWidth.put("error", 0.0);
            literalWidth.put("initial", baseline.initial.get("t2_width"));
            literalWidth.put("free", false);
            literalWidth.put("literal", true);
            literalWidth.put("error_meaning", "Exact configured constant; not an estimated Minuit uncertainty");
            parameters.put("t2_width", literalWidth);
            out.put("parameters", parameters);
            out.put("t2_width_ns", 10.0);
            out.put("t2_width_implementation", "literal in expression; not a fixed fit parameter");
            double objective = 0.0;
            for (Point point : points) {
                double residual = function.evaluate(point.time) - point.median;
                objective += residual * residual;
            }
            // Native getChiSquare can contain the last objective evaluation rather than
            // the value at the returned parameters; preserve both without patching GROOT.
            out.put("objective_at_returned_parameters_mm2", objective);
            out.put("native_objective_minus_recomputed", function.getChiSquare() - objective);
            if (!nativeValid) reasons.add("Native isFitValid returned false");
            if (!finiteParameters || !Double.isFinite(objective)) reasons.add("Nonfinite parameter, uncertainty, or returned-parameter objective");
            if (function.getNDF() != points.size() - nfree) reasons.add("Native NDF does not equal point_count minus number free");
            out.put("status", reasons.isEmpty() ? "NATIVE_VALID_REQUIRES_CURVE_QC" : "FIT_REJECTED");
        } catch (Exception error) {
            reasons.add(error.getClass().getName() + ": " + String.valueOf(error.getMessage()));
            out.put("status", "FIT_EXCEPTION");
        }
        return out;
    }

    private static String sha256(Path path) throws Exception {
        MessageDigest digest = MessageDigest.getInstance("SHA-256");
        try (InputStream in = Files.newInputStream(path)) {
            byte[] buffer = new byte[65536];
            int n;
            while ((n = in.read(buffer)) != -1) digest.update(buffer, 0, n);
        }
        StringBuilder text = new StringBuilder();
        for (byte value : digest.digest()) text.append(String.format("%02x", value & 255));
        return text.toString();
    }
    private static String origin(Class<?> type) {
        try {
            if (type.getProtectionDomain().getCodeSource() == null) return "UNAVAILABLE";
            return type.getProtectionDomain().getCodeSource().getLocation().toExternalForm();
        } catch (SecurityException error) { return "UNAVAILABLE: " + error.getClass().getName(); }
    }
    private static String quote(String value) {
        StringBuilder result = new StringBuilder("\"");
        for (int i=0; i<value.length(); i++) {
            char c = value.charAt(i);
            if (c == '"' || c == '\\') result.append('\\').append(c);
            else if (c == '\n') result.append("\\n");
            else if (c == '\r') result.append("\\r");
            else if (c == '\t') result.append("\\t");
            else if (c < 32) result.append(String.format("\\u%04x", (int)c));
            else result.append(c);
        }
        return result.append('"').toString();
    }
    private static String json(Object value) {
        if (value == null) return "null";
        if (value instanceof String) return quote((String)value);
        if (value instanceof Boolean) return value.toString();
        if (value instanceof Number) {
            if ((value instanceof Double || value instanceof Float) && !Double.isFinite(((Number)value).doubleValue())) return "null";
            return value.toString();
        }
        if (value instanceof Map) {
            List<String> fields = new ArrayList<String>();
            for (Object entryObject : ((Map<?,?>)value).entrySet()) {
                Map.Entry<?,?> entry = (Map.Entry<?,?>)entryObject;
                fields.add(quote(String.valueOf(entry.getKey())) + ":" + json(entry.getValue()));
            }
            return "{" + String.join(",", fields) + "}";
        }
        if (value instanceof Iterable) {
            List<String> fields = new ArrayList<String>();
            for (Object item : (Iterable<?>)value) fields.add(json(item));
            return "[" + String.join(",", fields) + "]";
        }
        throw new IllegalArgumentException("Unsupported JSON value " + value.getClass());
    }

    public static void main(String[] args) throws Exception {
        if (args.length != 5) {
            System.err.println("Usage: java NativeT2DFit median_points.csv baseline_t2d.tsv fit_status.json bin free");
            System.exit(64);
        }
        bin=Integer.parseInt(args[3]);nfree=Integer.parseInt(args[4]);
        if(bin!=5 && bin!=10)throw new IllegalArgumentException("bin");
        FREE_PARAMETERS=switch(nfree){
          case 9 -> FREE_PARAMETERS;
          case 5 -> List.of("p2_int","p2_slope","p3_int","p3_slope","t2_x0");
          case 4 -> List.of("p2_int","p2_slope","p3_int","p3_slope");
          case 2 -> List.of("p2_int","p3_int");
          default -> throw new IllegalArgumentException("free");};
        Path pointsPath = Paths.get(args[0]).toAbsolutePath().normalize();
        Path baselinePath = Paths.get(args[1]).toAbsolutePath().normalize();
        Path output = Paths.get(args[2]).toAbsolutePath().normalize();
        if (Files.exists(output)) throw new IOException("Refusing to overwrite existing fit status: " + output);
        Map<String,Object> report = new LinkedHashMap<String,Object>();
        report.put("schema", "AHDC_NATIVE_T2D_FIT_V1");
        report.put("recipe_status", "The fitting recipe is an implementation choice for this study.");
        report.put("template", EXPRESSION);report.put("free",FREE_PARAMETERS);report.put("bin_ns",bin);
        report.put("options", "W");
        report.put("objective_kind", "Unweighted sum of squared median-distance residuals (mm^2), not a calibrated statistical chi-square");
        report.put("spread_is_median_uncertainty", false);
        report.put("curve_validation_required", "Finite, monotone, positive-width and calibration-policy checks must pass in the caller before use");
        report.put("java_version", System.getProperty("java.version"));
        Map<String,Object> origins = new LinkedHashMap<String,Object>();
        origins.put("F1D", origin(F1D.class));
        origins.put("GraphErrors", origin(GraphErrors.class));
        origins.put("DataFitter", origin(DataFitter.class));
        report.put("runtime_class_origins", origins);
        report.put("points_file", pointsPath.toString());
        report.put("baseline_file", baselinePath.toString());
        List<String> globalErrors = new ArrayList<String>();
        Map<Integer,List<Point>> points = null;
        Map<Integer,Baseline> baselines = null;
        try {
            report.put("points_sha256", sha256(pointsPath));
            points = readPoints(pointsPath);
        } catch (Exception error) {
            globalErrors.add("Points input: " + error.getClass().getName() + ": " + error.getMessage());
        }
        try {
            report.put("baseline_sha256", sha256(baselinePath));
            baselines = readBaseline(baselinePath);
        } catch (Exception error) {
            globalErrors.add("Baseline input: " + error.getClass().getName() + ": " + error.getMessage());
        }
        report.put("input_errors", globalErrors);
        List<Object> fits = new ArrayList<Object>();
        boolean allNativeValid = true;
        for (int layer : LAYERS) {
            Map<String,Object> fit = fitLayer(layer, points == null ? null : points.get(layer),
                baselines == null ? null : baselines.get(layer), globalErrors);
            fits.add(fit);
            boolean accepted = "NATIVE_VALID_REQUIRES_CURVE_QC".equals(fit.get("status"));
            allNativeValid &= accepted;
            System.out.println("LAYER " + layer + " | " + fit.get("status") + " | " + fit.get("reasons"));
        }
        report.put("layers", fits);
        report.put("all_native_flags_true",fits.stream().allMatch(o->Boolean.TRUE.equals(((Map<?,?>)o).get("native_isFitValid"))));report.put("all_helper_checks_pass",allNativeValid);
        report.put("status", allNativeValid ? "NATIVE_FITS_COMPLETE_CURVE_QC_REQUIRED" : "REJECTED");
        Files.createDirectories(output.getParent());
        Path temp = Files.createTempFile(output.getParent(), ".fit-status-", ".json");
        try {
            Files.write(temp, (json(report) + "\n").getBytes(StandardCharsets.UTF_8), StandardOpenOption.WRITE, StandardOpenOption.TRUNCATE_EXISTING);
            if (Files.exists(output)) throw new IOException("Output appeared while fitting; will not replace it: " + output);
            try { Files.move(temp, output, StandardCopyOption.ATOMIC_MOVE); }
            catch (AtomicMoveNotSupportedException error) { Files.move(temp, output); }
        } finally { Files.deleteIfExists(temp); }
        System.out.println("FIT STATUS " + output);
        if (!allNativeValid) System.exit(2);
    }
}
