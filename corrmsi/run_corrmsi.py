"""corrMSI launcher: checked, versioned runs driven by YAML files kept in each study folder.

    corrmsi.bat check        <processing.yaml | stats_report.yaml>
    corrmsi.bat processing   <processing.yaml>
    corrmsi.bat stats_report <stats_report.yaml> [--input-dir RUN_FOLDER]
    corrmsi.bat tests
    (the older words pipeline / report still work for processing / stats_report)

processing    io.out_dir in the YAML is the dataset's results folder. Every run gets a new
              <io.out_dir>/<YYYYMMDD-HHMMSS>/ holding analysis/ (all processing CSVs and maps),
              the frozen config, the log and a manifest. Existing outputs are never touched.
stats_report  Uses the newest complete run of the YAML's processing_config (or --input-dir).
              Donor/animal-level contrasts (biological_summary) are written to
              <run>/analysis/biological/ first when the report has two conditions. The HTML goes
              to output_dir as <output stem>_<run>.html; the frozen config, log and the
              spatial-structure cache stay in the run folder.
study_workbook  Optional in both YAMLs: one .xlsx per study with the sheets samples, features,
              cells and pairs (see study_workbook.py). The launcher reads it and freezes what it
              used into the run, so the R report and the processing code see plain settings.
"""
from __future__ import annotations
import argparse
import copy
import csv
from datetime import datetime
import hashlib
import importlib.metadata as metadata
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import yaml

PKG = Path(__file__).resolve().parent
REPO = PKG.parent
if str(PKG) not in sys.path:   # plain-name imports, as in the other corrMSI modules
    sys.path.insert(0, str(PKG))
import study_workbook  # noqa: E402
PACKAGES = ["spatialdata", "anndata", "geopandas", "shapely", "libpysal", "esda",
    "scikit-learn", "numpy", "pandas", "scipy", "matplotlib", "pyyaml", "statsmodels", "zarr", "numba"]
PIXELS = "pixels_with_annotation_combined.csv"
OUTSIDE = "outside ROIs"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def get(cfg, dotted, default=None):
    for key in dotted.split("."):
        if not isinstance(cfg, dict) or key not in cfg:
            return default
        cfg = cfg[key]
    return cfg


def put(cfg, dotted, value):
    keys = dotted.split(".")
    for key in keys[:-1]:
        cfg = cfg.setdefault(key, {})
    cfg[keys[-1]] = value


def read_yaml(path):
    with Path(path).open(encoding="utf-8-sig") as handle:
        value = yaml.safe_load(handle)
    if not isinstance(value, dict):
        raise ValueError(f"Expected a YAML mapping: {path}")
    return value


def absolute(value, folder):
    if value is None:
        return None
    path = Path(value).expanduser()
    return str(path.resolve() if path.is_absolute() else (folder / path).resolve())


def resolve_paths(cfg, path, mode):
    """Relative paths in a YAML are relative to that YAML's folder."""
    keys = ["io.zarr_path", "io.out_dir", "analysis.mask_path", "study_workbook"] if mode == "pipeline" else [
        "processing_config", "pipeline_config", "out_dir", "output_dir", "design.sample_metadata",
        "metabolites.metadata", "cell_levels.metadata", "spatial_structure.output_dir", "study_workbook"]
    for key in keys:
        value = get(cfg, key)
        if value:
            put(cfg, key, absolute(value, Path(path).parent))
    if mode == "report":
        # processing_config is the current name; pipeline_config (older YAMLs) is what the R side reads
        new, old = cfg.get("processing_config"), cfg.get("pipeline_config")
        if new and old and Path(new) != Path(old):
            raise ValueError("processing_config and pipeline_config name different files; keep processing_config only")
        if new:
            cfg["pipeline_config"] = new
    return cfg


def config_kind(cfg):
    if "io" in cfg:
        return "pipeline"
    if "processing_config" in cfg or "pipeline_config" in cfg:
        return "report"
    raise ValueError("Not a corrMSI config: a processing YAML has io:, a stats-report YAML has processing_config:")


# user-facing command words -> internal kind (the older words still work)
MODES = {"processing": "pipeline", "pipeline": "pipeline", "stats_report": "report", "report": "report"}
WORD = {"pipeline": "processing", "report": "stats_report"}


def versions():
    answer = {}
    for package in PACKAGES:
        try:
            answer[package] = metadata.version(package)
        except metadata.PackageNotFoundError:
            answer[package] = None
    return {"python": sys.version, "executable": sys.executable, "packages": answer}


def configure_environment():
    env = os.environ.copy()
    prefix = Path(sys.executable).parent
    extra = [str(prefix), str(prefix / "Library/bin"), str(prefix / "Scripts")]
    env["PATH"] = os.pathsep.join(extra + [env.get("PATH", "")])
    env["PYTHONPATH"] = os.pathsep.join([str(REPO)] + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else []))
    env["PYTHONUTF8"] = "1"
    env["PYTHONIOENCODING"] = "utf-8"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env.setdefault("NUMBA_CACHE_DIR", str(Path(tempfile.gettempdir()) / "corrMSI/numba"))
    Path(env["NUMBA_CACHE_DIR"]).mkdir(parents=True, exist_ok=True)
    return env


def metadata_check(path, paired=False):
    if not path or not Path(path).is_file():
        return ["sample metadata CSV is missing"]
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not {"sample", "bio_id", "condition", "sex"}.issubset(reader.fieldnames or []):
            return ["metadata needs sample,bio_id,condition,sex columns"]
        rows = list(reader)
    if len({r["sample"] for r in rows}) != len(rows):
        return ["sample metadata contains duplicate section names"]
    missing = any(not (r.get("bio_id") or "").strip() for r in rows)
    return ["biological IDs are unverified" + (" (paired report requires them)" if paired else "")] if missing else []


def pipeline_errors(cfg):
    errors = []
    zarr = get(cfg, "io.zarr_path")
    if not zarr or not Path(zarr).is_dir():
        errors.append("input Zarr directory is missing")
    if not get(cfg, "io.out_dir"):
        errors.append("io.out_dir (the dataset results folder) is not set")
    mask = get(cfg, "analysis.mask_path")
    if get(cfg, "analysis.require_tissue_mask", False) and not mask:
        errors.append("an independent tissue-mask CSV is required")
    if mask:
        if not Path(mask).is_file():
            errors.append(f"independent tissue mask is missing: {mask}")
        else:
            with Path(mask).open(encoding="utf-8-sig", newline="") as handle:
                reader = csv.DictReader(handle)
                fields = set(reader.fieldnames or [])
                if "include" not in fields or not ({"sample", "obs_name"}.issubset(fields) or "pixel_id" in fields):
                    errors.append("mask needs sample,obs_name,include or composite pixel_id,include")
                else:
                    seen = set(); count = 0
                    for row in reader:
                        count += 1
                        key = (row.get("sample"), row.get("obs_name")) if {"sample", "obs_name"}.issubset(fields) else row.get("pixel_id")
                        if key in seen:
                            errors.append("mask contains duplicate pixel identities"); break
                        seen.add(key)
                        if str(row.get("include", "")).strip().lower() not in {"0", "1", "true", "false"}:
                            errors.append("mask include values must be 0/1 or true/false"); break
                    if not count:
                        errors.append("mask contains no pixel decisions")
        source = str(get(cfg, "analysis.mask_source", "") or "").strip()
        if not source or source.upper().startswith("REQUIRED"):
            errors.append("analysis.mask_source must describe the actual independent mask and version")
    if get(cfg, "moran.permutations.enabled", False) and versions()["packages"]["esda"] != "2.8.1":
        errors.append("permutation tail conversion requires the tested esda 2.8.1")
    return errors


def report_errors(cfg):
    out = cfg.get("out_dir")
    errors = []
    if not out or not (Path(out) / PIXELS).is_file():
        errors.append("no processing output yet: run processing first, or pass --input-dir")
    meta_errors = metadata_check(get(cfg, "design.sample_metadata"), get(cfg, "design.type") == "paired")
    errors.extend(e for e in meta_errors if "biological IDs" not in e or "paired report" in e)
    if str(get(cfg, "tissue.mask", "none")).lower() != "none":
        errors.append("report-side tissue masks are disabled; mask upstream and set tissue.mask: none")
    if str(get(cfg, "spatial_structure.inference", "biological")).lower() == "none":
        errors.append("spatial_structure.inference: none was removed; set p_values: false to hide p-values")
    if get(cfg, "spatial_structure.input_mask_verified", False) and out:
        manifest_path = Path(out) / "run_manifest.json"
        manifest = json.loads(manifest_path.read_text(encoding="utf-8-sig")) if manifest_path.is_file() else {}
        if not manifest.get("mask", {}).get("applied", False):
            errors.append("input_mask_verified conflicts with the source run: a tissue-masked run_manifest.json is required")
    return errors


def r_check(rscript, env):
    if not rscript or not Path(rscript).is_file():
        return {"ready": False, "message": "Rscript was not found; set CORRMSI_RSCRIPT or --rscript"}
    run = subprocess.run([rscript, str(REPO / "report/check_report_environment.R")],
        cwd=REPO, env=env, capture_output=True, text=True, encoding="utf-8", errors="replace")
    for line in run.stdout.splitlines():
        if line.startswith("CORRMSI_R_ENV="):
            return json.loads(line.split("=", 1)[1])
    return {"ready": False, "message": (run.stdout + run.stderr)[-1500:]}


def execute(command, log, env):
    print("Running:", " ".join(str(x) for x in command), flush=True)
    with Path(log).open("w", encoding="utf-8") as handle:
        process = subprocess.Popen([str(x) for x in command], cwd=REPO, env=env,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace")
        for line in process.stdout:
            print(line, end="", flush=True); handle.write(line); handle.flush()
        status = process.wait()
    if status:
        raise RuntimeError(f"Command exited with code {status}; see {log}")


def stamp():
    return datetime.now().strftime("%Y%m%d-%H%M%S")


def run_folders(root):
    """Complete pipeline runs under a dataset results folder, newest first."""
    root = Path(root)
    found = []
    if root.is_dir():
        for run in root.iterdir():
            manifest = run / "launch_manifest.json"
            if run.is_dir() and (run / "analysis" / PIXELS).is_file() and manifest.is_file():
                try:
                    if json.loads(manifest.read_text(encoding="utf-8")).get("complete"):
                        found.append(run)
                except ValueError:
                    pass
    return sorted(found, key=lambda p: p.name, reverse=True)


def pipeline_root_of(report_cfg):
    path = report_cfg.get("processing_config") or report_cfg.get("pipeline_config")
    if not path or not Path(path).is_file():
        raise ValueError(f"processing_config not found: {path}")
    pipe = resolve_paths(read_yaml(path), Path(path), "pipeline")
    return Path(get(pipe, "io.out_dir")), pipe


def dataset_of(report_cfg):
    """The dataset a stats report belongs to: its processing YAML's results-folder name."""
    try:
        return pipeline_root_of(report_cfg)[0].name
    except ValueError:
        return ""


def resolve_input(input_dir, report_cfg):
    """-> (analysis folder, run folder). Default: newest complete run of the pipeline_config."""
    if input_dir:
        p = Path(input_dir).resolve()
        analysis = p if (p / PIXELS).is_file() else p / "analysis"
        if not (analysis / PIXELS).is_file():
            raise ValueError(f"No {PIXELS} in {p} or {p / 'analysis'}")
        return analysis, (analysis.parent if analysis.name == "analysis" else analysis)
    root, _ = pipeline_root_of(report_cfg)
    runs = run_folders(root)
    if not runs:
        raise ValueError(f"No complete processing run under {root}; run processing first")
    return runs[0] / "analysis", runs[0]


def condition_levels(cfg):
    cond = cfg.get("conditions") or {}
    levels = []
    for value in (cond.values() if isinstance(cond, dict) else []):
        if value not in levels:
            levels.append(str(value))
    return levels


def run_biological(cfg, analysis, env, log):
    """Donor/animal contrasts for the report (section 3). Never blocks the report."""
    levels = condition_levels(cfg)
    metadata_csv = get(cfg, "design.sample_metadata")
    if len(levels) < 2 or not metadata_csv or not Path(metadata_csv).is_file():
        return "skipped: needs two conditions and design.sample_metadata"
    import pandas as pd
    out = analysis / "biological"
    out.mkdir(exist_ok=True)
    try:
        ann = pd.read_csv(analysis / PIXELS, usecols=lambda c: c == "annotation", dtype=str,
                          keep_default_na=False)
        labels = sorted(set(ann["annotation"])) if "annotation" in ann else [""]
        proc = cfg.get("processing_config") or cfg.get("pipeline_config")
        pipe = read_yaml(proc) if proc else {}
        group_rx = get(cfg, "roi.group_regex") or get(pipe, "roi.roi_group_regex") or r"(?i)^(.*)$"
        rows = []
        for label in labels:
            if not label.strip():
                rows.append((label, OUTSIDE)); continue
            m = re.match(group_rx.replace("(?i)", ""), label, flags=re.IGNORECASE)
            rows.append((label, (m.group(1) if m and m.groups() else label).lower()))
        pd.DataFrame(rows, columns=["annotation", "compartment"]).to_csv(out / "annotation_map.csv", index=False)
        # p_values in the stats-report YAML (default true) decides whether p-values and intervals are kept
        show = bool(get(cfg, "p_values", True))
        command = [sys.executable, "-m", "corrmsi.biological_summary",
            "--pixels", analysis / PIXELS, "--features", analysis / "desi_features.csv",
            "--metadata", metadata_csv, "--design", get(cfg, "design.type", "unpaired"),
            "--reference", levels[0], "--treatment", levels[1], "--out-dir", out,
            "--annotation-map", out / "annotation_map.csv", "--reference-compartment", OUTSIDE]
        if get(cfg, "design.type", "unpaired") == "unpaired" and get(cfg, "spatial_structure.adjust_sex", False):
            command.append("--adjust-sex")
        command.append("--show-p-values" if show else "--exploratory-unmasked")
        execute(command, log, env)
        return "ok" + ("" if show else " (p_values off: estimates only)")
    except Exception as error:  # descriptive extra; the report still renders
        (out / "FAILED.txt").write_text(str(error), encoding="utf-8")
        return f"failed: {error}"


def run_tests(args, env):
    r = r_check(args.rscript, env)
    if not r.get("ready"):
        raise ValueError(str(r))
    parent = Path(args.output_root).resolve() if args.output_root else REPO / ".test-output"
    run = parent / (stamp() + "_tests")
    run.mkdir(parents=True, exist_ok=False)
    env["CORRMSI_TEST_OUTPUT"] = str(run)
    record = {"mode": "tests", "started": run.name, "environment": versions(), "complete": False}
    (run / "launch_manifest.json").write_text(json.dumps(record, indent=2), encoding="utf-8")
    for label, command in [
            ("launcher_regressions", [sys.executable, REPO / "tests/test_launcher.py"]),
            ("python_regressions", [sys.executable, REPO / "tests/test_publication_regressions.py"]),
            ("pipeline_smoke", [sys.executable, REPO / "tests/smoke_pipeline.py"]),
            ("cells_multisection_smoke", [sys.executable, REPO / "tests/smoke_cells_multisection.py"]),
            ("spatial_structure", [args.rscript, REPO / "tests/test_spatial_structure.R"]),
            ("hotspots", [args.rscript, REPO / "tests/test_hotspots.R"]),
            ("reading_guide", [args.rscript, REPO / "tests/test_reading_guide.R"]),
            ("report_smoke", [args.rscript, REPO / "tests/smoke_report.R"])]:
        execute(command, run / (label + ".log"), env)
    record["complete"] = True
    (run / "launch_manifest.json").write_text(json.dumps(record, indent=2), encoding="utf-8")
    print("Completed:", run)
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("mode", choices=["check", "processing", "stats_report", "tests", "pipeline", "report"])
    parser.add_argument("config", nargs="?", help="processing or stats-report YAML (not needed for tests)")
    parser.add_argument("--input-dir", help="stats_report: a processing run folder or its analysis folder (default: newest run)")
    parser.add_argument("--output-root", help="tests: where test outputs go (default .test-output)")
    parser.add_argument("--rscript", default=os.environ.get("CORRMSI_RSCRIPT", shutil.which("Rscript") or "C:/R/R-4.6.2/bin/Rscript.exe"))
    parser.add_argument("--replicate-level", choices=["donor", "roi", "pixel"])
    parser.add_argument("--inference", choices=["biological", "selected_units"],
                        help="how p-values are computed; p_values in the stats-report YAML decides whether")
    args = parser.parse_args(argv)
    env = configure_environment()
    installed = versions()
    missing = [p for p, v in installed["packages"].items() if v is None and p != "statsmodels"]
    if missing:
        raise ValueError("Wrong/incomplete Python environment; missing: " + ", ".join(missing))
    if args.mode == "tests":
        return run_tests(args, env)
    if not args.config:
        raise ValueError(f"{args.mode} needs a config YAML")
    path = Path(args.config).resolve()
    if not path.is_file():
        raise ValueError(f"Config not found: {path}")
    raw = read_yaml(path)
    kind = config_kind(raw)
    cfg = resolve_paths(raw, path, kind)
    workbook_issues = study_workbook.check(cfg["study_workbook"]) if cfg.get("study_workbook") else []

    if args.mode == "check":
        status = {"config": str(path), "kind": WORD[kind], "environment": installed["packages"]}
        if kind == "pipeline":
            issues = pipeline_errors(cfg) + workbook_issues
            if cfg.get("study_workbook") and not workbook_issues:
                status["study_workbook"] = study_workbook.apply_processing(cfg, Path(get(cfg, "io.out_dir")).name)
            status.update(results_folder=get(cfg, "io.out_dir"),
                          newest_run=str(run_folders(get(cfg, "io.out_dir"))[0]) if run_folders(get(cfg, "io.out_dir")) else None)
        else:
            try:
                analysis, run = resolve_input(args.input_dir, cfg)
                cfg["out_dir"] = str(analysis); status["input_run"] = str(run)
            except ValueError as error:
                status["input_run"] = None; status["note"] = str(error)
            if cfg.get("study_workbook") and not workbook_issues:
                with tempfile.TemporaryDirectory() as tmp:
                    status["study_workbook"] = study_workbook.apply_report(cfg, dataset_of(cfg), tmp)
                    issues = report_errors(cfg)
            else:
                issues = report_errors(cfg)
            issues += workbook_issues
            status["R"] = r_check(args.rscript, env)
        status.update(ready=not issues, issues=issues)
        print(json.dumps(status, indent=2))
        return 0

    if MODES[args.mode] != kind:
        raise ValueError(f"{path.name} is a {WORD[kind]} YAML; use mode '{WORD[kind]}'")
    if workbook_issues:
        raise ValueError("Not ready:\n - " + "\n - ".join(workbook_issues))
    code = {str(p.relative_to(REPO)): sha(p) for p in [PKG / "run_desi_from_config.py", PKG / "desi_spatial_helpers.py",
            PKG / "publication_utils.py", PKG / "biological_summary.py", PKG / "study_workbook.py",
            REPO / "report/spatial_report.Rmd", REPO / "report/spatial_structure.R",
            REPO / "report/spatial_reading_guide.R", Path(__file__)]}

    if kind == "pipeline":
        issues = pipeline_errors(cfg)
        if issues:
            raise ValueError("Not ready:\n - " + "\n - ".join(issues))
        root = Path(get(cfg, "io.out_dir"))
        # the workbook's pairs sheet sets the LISA pair subsets; the frozen config keeps the result
        workbook = study_workbook.apply_processing(cfg, root.name) if cfg.get("study_workbook") else {}
        if workbook:
            print("Study workbook:", json.dumps(workbook), flush=True)
        run = root / stamp()
        run.mkdir(parents=True, exist_ok=False)
        put(cfg, "io.out_dir", str(run / "analysis"))
        put(cfg, "analysis.allow_existing_outputs", False)
        frozen = run / "pipeline_config_used.yaml"
        frozen.write_text(yaml.safe_dump(cfg, sort_keys=False, allow_unicode=True), encoding="utf-8")
        record = {"mode": "processing", "run_directory": str(run), "complete": False, "environment": installed,
                  "source_config": str(path), "source_config_sha256": sha(path), "code_sha256": code,
                  "study_workbook": workbook}
        manifest = run / "launch_manifest.json"
        manifest.write_text(json.dumps(record, indent=2), encoding="utf-8")
        execute([sys.executable, "-m", "corrmsi.run_desi_from_config", frozen], run / "pipeline.log", env)
        record["complete"] = True
        manifest.write_text(json.dumps(record, indent=2), encoding="utf-8")
        print("Completed:", run)
        return 0

    # stats report
    analysis, run = resolve_input(args.input_dir, cfg)
    cfg["out_dir"] = str(analysis)
    if args.inference:
        put(cfg, "spatial_structure.inference", args.inference)
    if args.replicate_level:
        put(cfg, "spatial_structure.replicate_level", args.replicate_level)
    dataset = dataset_of(cfg)
    if cfg.get("study_workbook"):
        with tempfile.TemporaryDirectory() as tmp:   # check what the workbook supplies, then freeze it below
            probe = copy.deepcopy(cfg)
            study_workbook.apply_report(probe, dataset, tmp)
            issues = report_errors(probe)
    else:
        issues = report_errors(cfg)
    r = r_check(args.rscript, env)
    if not r.get("ready"):
        issues.append("R report dependencies are missing: " + str(r))
    if issues:
        raise ValueError("Not ready:\n - " + "\n - ".join(issues))
    now = stamp()
    stem = Path(cfg.get("output") or "spatial_report.html").stem
    # one work folder per report and start time; reports of the same run may start together
    k = 1
    while True:
        work = run / (f"report_{stem}_{now}" + (f"_{k}" if k > 1 else ""))
        try:
            work.mkdir()
            break
        except FileExistsError:
            k += 1
    out_dir = Path(cfg.get("output_dir") or (run.parent.parent / "reports"))
    out_dir.mkdir(parents=True, exist_ok=True)
    name = f"{stem}_{run.name}.html"
    if (out_dir / name).exists():
        name = f"{stem}_{run.name}_r{now}.html"
    cfg["output_dir"] = str(out_dir)
    cfg["output"] = name
    put(cfg, "spatial_structure.output_dir", str(run / "spatial_structure_cache"))
    # the workbook's tables, as CSVs in this report's folder: what the report used, kept with it
    workbook = study_workbook.apply_report(cfg, dataset, work / "study_workbook") if cfg.get("study_workbook") else {}
    if workbook:
        print("Study workbook:", json.dumps(workbook), flush=True)
    bio = run_biological(cfg, analysis, env, work / "biological_summary.log")
    print("Biological summary:", bio, flush=True)
    frozen = work / "report_config_used.yaml"
    frozen.write_text(yaml.safe_dump(cfg, sort_keys=False, allow_unicode=True), encoding="utf-8")
    pixel_sha = sha(analysis / PIXELS)
    record = {"mode": "stats_report", "run_directory": str(run), "report_folder": str(work), "complete": False,
              "report_HTML": str(out_dir / name), "pixel_input_sha256": pixel_sha, "biological_summary": bio,
              "study_workbook": workbook,
              "source_config": str(path), "source_config_sha256": sha(path), "code_sha256": code, "environment": installed}
    manifest = work / "launch_manifest.json"
    manifest.write_text(json.dumps(record, indent=2), encoding="utf-8")
    execute([args.rscript, REPO / "report/render_report.R", frozen], work / "report.log", env)
    if not (out_dir / name).is_file():
        raise RuntimeError("Renderer returned without the expected HTML")
    if pixel_sha != sha(analysis / PIXELS):
        raise RuntimeError("Pixel source CSV changed during reporting")
    record["complete"] = True
    manifest.write_text(json.dumps(record, indent=2), encoding="utf-8")
    print("Open report:", out_dir / name)
    return 0


def cli(argv=None):
    try:
        return main(argv)
    except (ValueError, RuntimeError, OSError) as error:
        print(str(error), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(cli())
