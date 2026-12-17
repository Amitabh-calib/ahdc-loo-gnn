#!/usr/bin/env python3
"""Compile and test actual original/corrected ALERT Java sources, without a cook.

Uses AHDC_JAVA if set. Dependencies are the explicitly supplied farm/runtime jars
plus bundled JUnit/Hamcrest. Reconstruction classes are compiled from the source
contract and placed first on the runtime classpath. No mock reconstruction,
automatic download, detector data reconstruction or numerical retuning occurs.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parents[1]
CHECKS = {
    "fallback_default_degrees": "01_fallback_angle_units",
    "fallback_explicit_false_degrees": "01_fallback_angle_units",
    "helper_chi2_unweighted": "02_helper_chi2_return",
    "helper_chi2_weighted": "02_helper_chi2_return",
    "negative_axis_unweighted": "03_axis_azimuth",
    "negative_axis_weighted": "03_axis_azimuth",
    "straggling_single_conversion": "04_straggling_units",
    "projection_object_ownership": "05_projection_ownership_id",
    "projection_parent_id": "05_projection_ownership_id",
    "mc_projection_object_ownership": "05_projection_ownership_id",
    "ordinary_failure_containment": "06_ordinary_failure_containment",
    "ordinary_failure_invalidation": "06_ordinary_failure_containment",
    "ordinary_nonfinite_state": "06_ordinary_failure_containment",
    "optional_atof_failure_separation": "06_ordinary_failure_containment",
    "ordinary_failure_bank_roundtrip": "06_ordinary_failure_containment",
}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def command(args, log, cwd=None):
    started = time.monotonic()
    process = subprocess.run(args, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             text=True, timeout=300)
    log.write_text(process.stdout, encoding="utf-8")
    result = {"argv": args, "cwd": str(cwd) if cwd else None, "returncode": process.returncode,
              "seconds": round(time.monotonic()-started, 3), "log": str(log), "log_sha256": digest(log)}
    if process.returncode:
        raise RuntimeError(f"Command failed ({process.returncode}); see {log}\n{process.stdout[-4000:]}")
    return process.stdout, result


def verify_sources(source, expected):
    expected_java = {name for name in expected if name.endswith(".java")}
    actual_java = {p.relative_to(source).as_posix()
                   for p in (source / "reconstruction/alert/src/main/java").rglob("*.java")}
    if actual_java != expected_java:
        raise ValueError(f"Unexpected Java source set in {source}")
    for name, sha256 in expected.items():
        path = source / name
        if not path.is_file() or digest(path) != sha256:
            raise ValueError(f"Source contract mismatch: {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", required=True, type=Path)
    parser.add_argument("--corrected", required=True, type=Path)
    parser.add_argument("--classpath", required=True)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    original, corrected, output = args.original.resolve(), args.corrected.resolve(), args.out.resolve()
    for source in (original, corrected):
        if output == source or output in source.parents or source in output.parents:
            raise ValueError("Test output must be outside both source directories")
    output.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((PACKAGE / "fixes/manifest.json").read_text())
    verify_sources(original, manifest["baseline_files"])
    verify_sources(corrected, manifest["corrected_files"])
    dependencies = []
    for entry in args.classpath.split(os.pathsep) + [str(p) for p in sorted((HERE / "lib").glob("*.jar"))]:
        path = Path(entry).resolve()
        if not path.is_file():
            raise ValueError(f"Classpath must contain explicit existing jar files: {entry}")
        if path not in dependencies:
            dependencies.append(path)
    classpath = os.pathsep.join(str(p) for p in dependencies)
    java = os.environ.get("AHDC_JAVA") or shutil.which("java")
    if not java:
        raise RuntimeError("Java21 required; set AHDC_JAVA or select Java21 on PATH")
    java = str(Path(java).resolve())
    version, version_command = command([java, "-version"], output / "java-version.log")
    receipt = {"schema": 1, "utc": datetime.now(timezone.utc).isoformat(), "status": "RUNNING",
               "baseline_commit": manifest["base_commit"], "java": version.strip(),
               "runtime_dependencies": [{"path": str(p), "sha256": digest(p)} for p in dependencies],
               "source_contract": "67 exact SHA-256 source/schema files in each variant; 66 Java classes compiled",
               "checks": CHECKS,
               "legacy_replacement": {"method": "diagnosticHelixFallbackConvertsAnglesWithoutChangingLegacySeed",
                    "reason": "This old assertion deliberately preserved radians-as-degrees for ordinary fallback; bugfix01 removes that mismatch.",
                    "replacement": ["fallback_default_degrees", "fallback_explicit_false_degrees"],
                    "corrected_unchanged_methods": 15, "original_methods": 16},
               "limits": ["Software fixtures and serialization checks; no fresh data cook or physical trajectory validation.",
                          "The energy-variance test checks the one unit conversion, not the complete process-noise model.",
                          "Exception-control fixtures intentionally use zero cycles and injected exceptions to isolate bookkeeping.",
                          "The MC ownership fixture supplies the id field expected by the existing code; MC identity and charge semantics are not validated."],
               "variants": {}, "commands": [version_command]}
    try:
        for mode, source, expected in (("original", original, "FAIL"), ("corrected", corrected, "PASS")):
            directory = output / mode
            directory.mkdir(exist_ok=True)
            classes = directory / "classes"
            if classes.exists():
                shutil.rmtree(classes)
            classes.mkdir()
            sources = sorted((source / "reconstruction/alert/src/main/java").rglob("*.java"))
            test_sources = sorted(HERE.glob("*.java")) + sorted((HERE / "legacy").glob("*.java"))
            print(f"Compile {mode}: {len(sources)} actual ALERT sources and native/archived test classes", flush=True)
            _, result = command([java, "-m", "jdk.compiler/com.sun.tools.javac.Main", "-encoding", "UTF-8",
                                 "-cp", classpath, "-d", str(classes), *[str(p) for p in sources + test_sources]],
                                directory / "compile.log")
            receipt["commands"].append(result)
            runtime_cp = str(classes) + os.pathsep + classpath
            results, origins, values = {}, {}, {}
            for main_class, tail in (("org.jlab.rec.ahdc.HelixFit.NativeHelixChecks", []),
                                     ("org.jlab.rec.ahdc.KalmanFilter.NativeCoreChecks", [str(source / "etc/bankdefs/hipo4")])):
                print(f"Check {mode}: {main_class.rsplit('.',1)[-1]}", flush=True)
                text, result = command([java, "-cp", runtime_cp, main_class, *tail],
                                       directory / (main_class.rsplit(".", 1)[-1] + ".log"), source)
                receipt["commands"].append(result)
                for line in text.splitlines():
                    fields = line.split("\t", 3)
                    if fields[0] == "RESULT":
                        _, name, state, detail = fields
                        if name in results:
                            raise ValueError(f"Duplicate native check: {name}")
                        results[name] = {"status": state, "detail": detail}
                    elif fields[0] == "SOURCE":
                        origins[fields[1]] = fields[2]
                    elif fields[0] == "VALUE":
                        values[fields[1]] = fields[2]
            expected_origin = classes.as_uri().replace("file:///", "file:/") + "/"
            if set(origins) != {"HelixFitJava", "KFitter", "KalmanFilter", "Track", "TrackProjector"} or any(
                    origin != expected_origin for origin in origins.values()):
                raise ValueError(f"Native reconstruction loaded from unexpected classes: {origins}")
            if set(results) != set(CHECKS) or any(item["status"] != expected for item in results.values()):
                raise AssertionError(f"{mode} native check results differ from expected {expected}: {results}")
            print(f"Check {mode}: original omission/isolation/bank regression suite", flush=True)
            text, result = command([java, "-cp", runtime_cp, "LegacyTestRunner", mode], directory / "legacy-tests.log", source)
            receipt["commands"].append(result)
            summaries = [line.split("\t") for line in text.splitlines() if line.startswith("LEGACY\t")]
            expected_count = 16 if mode == "original" else 15
            if summaries != [["LEGACY", str(expected_count), "0", "0"]]:
                raise AssertionError(f"Unexpected legacy-test summary: {summaries}")
            receipt["variants"][mode] = {"native_checks": results, "class_origins": origins, "values": values,
                    "legacy_tests": {"run": expected_count, "failures": 0, "ignored": 0}, "compiled_sources": len(sources)}
            print(f"Verified {mode}: {len(results)} targeted checks have expected {expected}; {expected_count} archival checks PASS", flush=True)
        receipt["status"] = "PASS"
    except Exception as error:
        receipt["status"] = "FAIL"
        receipt["error"] = str(error)
        raise
    finally:
        (output / "native_validation_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(f"Native validation complete: {output / 'native_validation_receipt.json'}", flush=True)


if __name__ == "__main__":
    main()
