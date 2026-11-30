"""Small, independently testable publication safeguards for corrMSI.

Spatial randomisation tests assess a map, not the treatment effect across animals.
Biological inference belongs in biological_summary.py after explicit ID mapping.
"""
from __future__ import annotations

from contextlib import contextmanager
from pathlib import Path
import hashlib
import importlib.metadata
import json
import platform
import numpy as np
import pandas as pd


def permutation_count(value):
    """None/0 explicitly disables permutations; reject truncation and negatives."""
    if value is None:
        return 0
    if isinstance(value, bool) or not np.isfinite(value) or int(value) != value or value < 0:
        raise ValueError("permutations must be a non-negative integer, or None")
    return int(value)


def validate_output_directory(path, allow_existing=False):
    path = Path(path)
    if path.exists() and any(path.iterdir()) and not allow_existing:
        raise ValueError("Output directory is not empty. Choose a new versioned directory; existing outputs are protected.")


def validate_esda_tail_version():
    # 2.8.1 announces a future change in its default permutation alternative.
    # Prevent that future change silently being followed by another doubling.
    version = importlib.metadata.version("esda")
    if version != "2.8.1":
        raise ValueError(f"Permutation tail conversion was validated with esda 2.8.1, found {version}; revalidate the tail API before running inference")


def stable_seed(seed, *labels):
    payload = json.dumps([int(seed), *map(str, labels)], ensure_ascii=False).encode()
    return int.from_bytes(hashlib.sha256(payload).digest()[:4], "little")


@contextmanager
def numpy_random_seed(seed):
    """Isolate legacy esda global RNG use; the runner executes tests sequentially."""
    state = np.random.get_state()
    np.random.seed(seed)
    try:
        yield
    finally:
        np.random.set_state(state)


def local_p_values(obj, permutations, source="auto", two_tailed=True):
    """Declared doubled-minimum-tail p, without a hidden analytic fallback.

    esda 2.8.1 p_sim is a smaller-tail permutation p. Doubling and capping at 1
    declares a conventional two-tail rule; it is not an absolute-deviation test.
    """
    if not permutation_count(permutations):
        return np.full(len(obj.Is), np.nan), "disabled"
    source = "p_sim" if source == "auto" else source
    if source not in {"p_sim", "p_z_sim"}:
        raise ValueError("Local p_source must be auto, p_sim or p_z_sim; no analytic fallback is used")
    values = getattr(obj, source, None)
    if values is None:
        raise ValueError(f"esda did not provide the requested local {source}")
    p = np.asarray(values, dtype=float)
    return np.minimum(1., p * (2. if two_tailed else 1.)), source


def cell_join_keys(links, cells):
    """Local cell_idx values are unique only within a sample."""
    keys = ["sample", "cell_idx"] if "sample" in links and "sample" in cells else ["cell_idx"]
    if cells.duplicated(keys).any():
        raise ValueError(f"Ambiguous cell identifiers: cell_meta must be unique on {keys}")
    if "sample" in cells and cells["sample"].nunique() > 1 and "sample" not in links:
        raise ValueError("Multi-sample pixel-cell links must retain sample")
    return keys


def cell_feature_links(radius_links, cells, assignment="radius"):
    """Keep cell presence/counts distinct from a pixel-centre radius intersection.

    Publication configs use each cell's assigned pixel, including small cells that
    never intersect a DESI pixel centre. Radius links remain an explicit legacy mode.
    """
    if assignment == "radius":
        return radius_links
    if assignment != "centroid":
        raise ValueError("cell feature_assignment must be centroid or radius")
    required = ["sample", "cell_idx", "pixel_id"]
    if not set(required).issubset(cells):
        raise ValueError("Centroid cell features require per-cell pixel_id placement; use the spatialdata cell mapper")
    return cells[required].dropna(subset=["pixel_id"]).copy()


def _strict_bool(series):
    text = series.astype(str).str.strip().str.lower()
    accepted = {"true": True, "false": False, "1": True, "0": False}
    if not text.isin(accepted).all():
        raise ValueError("Mask include values must be true/false or 1/0, with no missing values")
    return text.map(accepted).astype(bool)


def validate_mask_configuration(mask_path=None, require=False, source=None):
    """Fail before expensive image processing when a required mask is absent."""
    if not mask_path:
        if require:
            raise ValueError("analysis.mask_path is required: supply an independent morphology-derived tissue mask")
        return
    if not Path(mask_path).is_file():
        raise FileNotFoundError(f"Tissue mask file does not exist: {mask_path}")
    if not source or not str(source).strip() or str(source).strip().upper().startswith("REQUIRED"):
        raise ValueError("analysis.mask_source must describe the independent mask and version")
    columns = set(pd.read_csv(mask_path, nrows=0).columns)
    if "include" not in columns or not ({"sample", "obs_name"}.issubset(columns) or "pixel_id" in columns):
        raise ValueError("Mask CSV requires include and sample + obs_name (or composite pixel_id)")


def apply_analysis_mask(pixels, mask_path=None, require=False, source=None):
    """Apply one external tissue mask before all analytical exports.

    CSV: sample,obs_name,include OR pixel_id,include. Every analysed input pixel
    needs an explicit decision. Extra rows (e.g. before an earlier crop) are logged.
    A mask must come from independent morphology; gene detection is not tissue.
    """
    validate_mask_configuration(mask_path, require, source)
    if not pixels.index.is_unique:
        raise ValueError("pixel_id index must be unique before masking")
    ledger = pd.DataFrame({"pixel_id": pixels.index.astype(str),
                           "sample": pixels["sample"].astype(str).to_numpy()})
    if not mask_path:
        if require:
            raise ValueError("analysis.mask_path is required: supply a morphology-derived tissue mask")
        ledger["include"] = True
        return pixels.copy(), ledger, {"applied": False, "source": "unmasked exploratory", "n_input": len(pixels)}
    if not source or not str(source).strip() or str(source).strip().upper().startswith("REQUIRED"):
        raise ValueError("analysis.mask_source must describe the independent mask and version")
    mask = pd.read_csv(mask_path, dtype=str, keep_default_na=False)
    if {"sample", "obs_name"}.issubset(mask):
        ids = mask["sample"] + "__" + mask["obs_name"]
    elif "pixel_id" in mask:
        ids = mask["pixel_id"]
    else:
        raise ValueError("Mask requires sample + obs_name, or composite pixel_id")
    if ids.duplicated().any() or "include" not in mask:
        raise ValueError("Mask needs unique pixel identifiers and an include column")
    keep = pd.Series(_strict_bool(mask["include"]).to_numpy(), index=ids)
    decisions = keep.reindex(pixels.index.astype(str))
    if decisions.isna().any():
        raise ValueError(f"Mask lacks {decisions.isna().sum()} input pixels; no silent exclusion allowed")
    ledger["include"] = decisions.to_numpy(bool)
    selected = pixels.loc[ledger["include"].to_numpy()].copy()
    if selected.empty or set(selected["sample"]) != set(pixels["sample"]):
        raise ValueError("Tissue mask removes every pixel of at least one sample")
    info = {"applied": True, "path": str(Path(mask_path).resolve()), "source": str(source),
            "sha256": hashlib.sha256(Path(mask_path).read_bytes()).hexdigest(),
            "n_input": len(pixels), "n_included": len(selected),
            "n_unused_mask_rows": int((~ids.isin(pixels.index.astype(str))).sum())}
    return selected, ledger, info


def spatial_pattern_metrics(values, detection_threshold=None, quantile=.9):
    """Separate extent and concentration; neither metric measures diffusion.

    Detection threshold must be externally calibrated. Above-zero fraction is
    reported separately and must not be called detected extent or LOD coverage.
    Use Moran's I at a declared scale as a third, independent clumping metric.
    """
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    if not 0 < quantile < 1 or not len(v):
        raise ValueError("Need finite values and 0 < quantile < 1")
    if np.any(v < 0):
        raise ValueError("Concentration metrics require non-negative signals; review baseline correction")
    total = v.sum()
    n_top = max(1, int(np.ceil((1 - quantile) * len(v))))
    return {"n_pixels": len(v), "mean_signal": float(v.mean()),
            "above_zero_fraction": float((v > 0).mean()),
            "detected_extent": float((v > detection_threshold).mean()) if detection_threshold is not None else np.nan,
            "detection_threshold": detection_threshold,
            "top_decile_signal_share": float(np.sort(v)[-n_top:].sum() / total) if total > 0 else np.nan,
            "top_fraction_requested": 1 - quantile,
            "top_fraction_actual": n_top / len(v),
            "threshold_for_upper_quantile": float(np.quantile(v, quantile)),
            "upper_quantile_fraction_strict_gt": float((v > np.quantile(v, quantile)).mean())}


def write_run_manifest(path, config_path, zarr_path, mask_info, **settings):
    root = Path(__file__).resolve().parent
    code = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p in [root / "publication_utils.py", root / "desi_spatial_helpers.py", root / "run_desi_from_config.py"]}
    versions = {}
    for name in ["numpy", "pandas", "scipy", "spatialdata", "esda", "libpysal", "shapely", "zarr"]:
        try:
            versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            versions[name] = "not installed"
    # Metadata fingerprint only: explicitly not a checksum of the zarr data chunks.
    zroot = Path(zarr_path)
    zmeta = {str(p.relative_to(zroot)): hashlib.sha256(p.read_bytes()).hexdigest()
             for p in zroot.rglob("*") if p.name in {".zattrs", ".zarray", ".zgroup", "zarr.json"}}
    manifest = {"config_path": str(Path(config_path).resolve()),
                "config_sha256": hashlib.sha256(Path(config_path).read_bytes()).hexdigest(),
                "code_sha256": code, "python": platform.python_version(), "packages": versions,
                "zarr_path": str(zroot), "zarr_metadata_sha256": zmeta,
                "zarr_hash_scope": "metadata files only; not data chunks", "mask": mask_info,
                "settings": settings}
    Path(path).write_text(json.dumps(manifest, indent=2, default=str), encoding="utf-8")
