# desi_spatial_helpers.py
from __future__ import annotations

import re
import itertools
import hashlib
import pickle
import logging
import shapely
from publication_utils import (permutation_count, stable_seed, numpy_random_seed,
                               local_p_values, cell_join_keys)
from collections import defaultdict
from typing import Dict, List, Optional, Sequence, Tuple, Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr, chi2, norm

import matplotlib.pyplot as plt

try:
    from statsmodels.stats.multitest import multipletests
    _HAS_STATSMODELS = True
except Exception:
    _HAS_STATSMODELS = False

from spatialdata import SpatialData
import time
import warnings
import spatialdata as sd

try:
    import geopandas as gpd
except Exception:
    gpd = None

try:
    from libpysal.weights import DistanceBand
    from esda.moran import Moran, Moran_BV
    from esda.moran import Moran_Local
    from esda.moran import Moran_Local_BV
except Exception:
    DistanceBand = None
    Moran = None
    Moran_BV = None
    Moran_Local = None
    Moran_Local_BV = None

from libpysal.weights import KNN
from shapely.geometry import Point, Polygon, MultiPolygon
from sklearn.neighbors import KDTree


# ----------------------------
# Detection
# ----------------------------

def get_cs_names(sdata: SpatialData) -> List[str]:
    cs = sdata.coordinate_systems
    return list(cs.keys()) if hasattr(cs, "keys") else list(cs)

def _match_any(name: str, patterns: Sequence[str]) -> bool:
    return any(re.search(p, name, flags=re.IGNORECASE) for p in patterns)

def find_desi_tables(sdata: SpatialData, prefer_regex: Sequence[str]) -> List[str]:
    keys = list(getattr(sdata, "tables", {}).keys())
    ranked = [k for k in keys if _match_any(k, prefer_regex)]
    ranked = sorted(ranked, key=lambda x: (0 if re.search(r"_obs$", x, re.I) else 1, len(x), x))
    return ranked

def find_grid_shapes(sdata: SpatialData, grid_suffix_candidates: Sequence[str]) -> List[str]:
    keys = list(getattr(sdata, "shapes", {}).keys())
    grids = [k for k in keys if any(k.endswith(suf) for suf in grid_suffix_candidates)]
    return sorted(grids)

def find_roi_label_shapes(sdata: SpatialData, roi_suffix_candidates: Sequence[str]) -> List[str]:
    keys = list(getattr(sdata, "shapes", {}).keys())
    rois = []
    for k in keys:
        if any(k.endswith(suf) for suf in roi_suffix_candidates) or _match_any(k, (r"anat", r"roi", r"label")):
            rois.append(k)
    return sorted(set(rois))

def find_cell_tables(sdata: SpatialData, cell_table_regex: Sequence[str]) -> List[str]:
    keys = list(getattr(sdata, "tables", {}).keys())
    cands = [k for k in keys if _match_any(k, cell_table_regex)]
    return sorted(cands)

def choose_sample_from_shape_name(shape_name: str, cs_names: Sequence[str]) -> Optional[str]:
    for cs in cs_names:
        if shape_name.startswith(cs):
            return cs
    return None


# ----------------------------
# Data extraction / ROI
# ----------------------------

def _geom_to_polygon(geom):
    """Repair polygonal ROIs while preserving holes and disconnected components.

    This intentionally corrects the older notebook's exterior-only behaviour.
    Non-polygonal repair remnants are rejected rather than silently annotated.
    """
    if geom is None or geom.is_empty:
        raise ValueError("ROI geometry is empty")
    if geom.geom_type not in {"Polygon", "MultiPolygon"}:
        raise ValueError(f"Expected polygonal ROI, got {geom.geom_type}")
    fixed = geom if geom.is_valid else shapely.make_valid(geom)
    if fixed.geom_type not in {"Polygon", "MultiPolygon"} or fixed.is_empty:
        raise ValueError("ROI repair produced non-polygonal remnants; review the annotation")
    return fixed


def annotate_pixels_with_roi_strtree(
    sdata,
    pixels: pd.DataFrame,
    roi_shapes: list[str],
    roi_label_col: str = "name",
    output_col: str = "ROI_annotation",
    chunk_size: int = 200_000,  # kept for API compatibility, not used
    desi_table_name: str = "DESI_NORM_obs",
    roi_subset: Optional[Sequence[str]] = None,
    roi_exclude_regex: Optional[str] = None,
) -> pd.DataFrame:
    """
    ROI annotation using sd.polygon_query (coordinate-system aware).

    Parameters
    ----------
    sdata            : SpatialData object
    pixels           : pixel DataFrame with columns [sample, x, y] and index = pixel_id
    roi_shapes       : list of shape names to use as ROI sources
    roi_label_col    : column in the ROI GeoDataFrame that holds the region name
    output_col       : column name to write annotations into
    chunk_size       : unused, kept for backward compatibility
    desi_table_name  : name of the DESI table in sdata (needed for polygon_query lookup)
    roi_subset       : if provided, only annotate pixels within these named ROIs
                       (e.g. ["Cortex", "Hippocampus"]). Useful to speed up test runs.
    roi_exclude_regex: ROI labels matching this regex (case-insensitive) are ignored -
                       their pixels stay unannotated, as if the polygon were not drawn.
    """
    roi_subset_set = set(roi_subset) if roi_subset else None
    out_parts = []
    samples = sorted(pixels["sample"].unique().tolist())

    # Query only the DESI table and the grids it annotates. polygon_query on the
    # full object also crops every image in the coordinate system, which is what
    # made this step slow (~48 s vs ~2 s per ROI with a large DAPI image).
    _attrs = {}
    if desi_table_name in sdata.tables:
        _attrs = sdata.tables[desi_table_name].uns.get("spatialdata_attrs", {}) or {}
    _regions = _attrs.get("region", [])
    _regions = [_regions] if isinstance(_regions, str) else list(_regions or [])
    n_samples = len(samples)

    for si, sample in enumerate(samples, start=1):
        t0 = time.time()
        g = pixels.loc[pixels["sample"] == sample].copy()
        g[output_col] = pd.NA

        roi_name = next((k for k in roi_shapes if k.startswith(sample)), roi_shapes[0])
        roi_gdf = sdata.shapes[roi_name]

        if roi_label_col not in roi_gdf.columns:
            raise ValueError(
                f"[roi] roi_label_col='{roi_label_col}' not in {roi_name} columns: {list(roi_gdf.columns)}"
            )

        n_rois = len(roi_gdf)
        if roi_subset_set:
            available = set(roi_gdf[roi_label_col].astype(str))
            missing = roi_subset_set - available
            if missing:
                print(f"[roi]   warning: roi_subset names not found in {roi_name}: {sorted(missing)}")
            print(f"[roi] ({si}/{n_samples}) sample={sample} pixels={len(g):,} rois={n_rois} "
                  f"(subset: {sorted(roi_subset_set & available)}) method=polygon_query")
        else:
            print(f"[roi] ({si}/{n_samples}) sample={sample} pixels={len(g):,} rois={n_rois} method=polygon_query")

        sdata_q = sdata
        _grids = [r for r in _regions if r in sdata.shapes and str(r).startswith(sample)]
        if _grids:
            try:
                with warnings.catch_warnings():
                    # the table still lists the other samples' grids as regions
                    warnings.filterwarnings("ignore", message=".*is not present in the SpatialData object.*")
                    sdata_q = sdata.subset(_grids + [desi_table_name], filter_tables=True)
            except Exception as e:
                print(f"[roi]   subset failed ({e}); querying the full object")

        # Build a map: plain obs_name (str) -> composite pixel_id index used in g
        # g.index = "sample__obsname", g["obs_name"] = plain obsname
        obs_to_pixel_id = pd.Series(g.index, index=g["obs_name"].astype(str)).to_dict()

        assigned = 0
        n_excluded = 0
        for i in range(n_rois):
            roi_label = str(roi_gdf[roi_label_col].iloc[i])

            # Skip if a subset is requested and this ROI is not in it
            if roi_subset_set and roi_label not in roi_subset_set:
                continue
            if roi_exclude_regex and re.search(roi_exclude_regex, roi_label, flags=re.IGNORECASE):
                n_excluded += 1
                continue
            geom = roi_gdf.geometry.iloc[i]
            roi_poly = _geom_to_polygon(geom)

            try:
                with warnings.catch_warnings():
                    warnings.filterwarnings("ignore", message=".*is not present in the SpatialData object.*")
                    crop = sd.polygon_query(sdata_q, roi_poly, target_coordinate_system=sample)
            except Exception as e:
                if "at least one element" in str(e):
                    print(f"[roi]   roi='{roi_label}': no DESI pixels inside this polygon - skipped")
                else:
                    print(f"[roi]   skipping roi='{roi_label}': polygon_query error: {e}")
                continue

            if desi_table_name not in crop.tables:
                continue

            # polygon_query returns plain obs_names — map back to composite pixel_id index
            roi_plain_ids = crop.tables[desi_table_name].obs_names.astype(str)
            roi_pixel_ids = [obs_to_pixel_id[oid] for oid in roi_plain_ids if oid in obs_to_pixel_id]
            if len(roi_pixel_ids) == 0:
                continue

            # Assign label only where not yet assigned (first-label-wins)
            unassigned_mask = g.loc[roi_pixel_ids, output_col].isna()
            targets = [pid for pid, is_na in zip(roi_pixel_ids, unassigned_mask) if is_na]
            if targets:
                g.loc[targets, output_col] = roi_label
                assigned += len(targets)

        g[output_col] = g[output_col].astype("category")
        dt = time.time() - t0
        frac = g[output_col].notna().mean() * 100.0
        excl = f" ignored={n_excluded} ROI(s) matching {roi_exclude_regex!r}" if n_excluded else ""
        print(f"[roi]   done sample={sample} assigned={assigned:,}/{len(g):,} ({frac:.1f}%) time={dt:.1f}s{excl}")

        out_parts.append(g)

    return pd.concat(out_parts, axis=0)

def densify_X(adata) -> np.ndarray:
    X = adata.X
    return X.toarray() if hasattr(X, "toarray") else np.asarray(X)

def grid_centroids_xy(grid_gdf: "gpd.GeoDataFrame") -> pd.DataFrame:
    cent = grid_gdf.geometry.centroid
    return pd.DataFrame({"x": cent.x.to_numpy(), "y": cent.y.to_numpy()},
                        index=grid_gdf.index.astype(str))

def _guess_roi_label_col(gdf: "gpd.GeoDataFrame") -> str:
    for c in gdf.columns:
        if c.lower() == "geometry":
            continue
        if c.lower() in ("label", "labels", "annotation", "name", "region", "roi", "class"):
            return c
    for c in gdf.columns:
        if c.lower() != "geometry":
            return c
    raise ValueError("Could not guess ROI label column (GeoDataFrame has only geometry?)")

def extract_desi_pixels_for_grid(
    sdata: SpatialData,
    desi_table_name: str,
    grid_shape_name: str,
    metabolite_cols: Optional[Sequence[str]] = None,
) -> pd.DataFrame:
    if gpd is None:
        raise ImportError("geopandas required for grid operations.")

    cs_names = get_cs_names(sdata)
    sample = choose_sample_from_shape_name(grid_shape_name, cs_names) or "sample"

    grid_gdf = sdata.shapes[grid_shape_name]
    grid_ids = grid_gdf.index.astype(str)

    adata = sdata.tables[desi_table_name]

    obs_names = adata.obs_names.astype(str)
    common = np.intersect1d(obs_names, grid_ids)
    if len(common) == 0:
        possible_cols = [c for c in adata.obs.columns if re.search(r"(grid|pixel|spot|bin|id)", c, re.I)]
        found = None
        for c in possible_cols:
            vals = adata.obs[c].astype(str).to_numpy()
            inter = np.intersect1d(vals, grid_ids)
            if len(inter) > 0:
                found = c
                adata = adata[adata.obs[c].astype(str).isin(inter)].copy()
                adata.obs_names = adata.obs[c].astype(str)
                break
        if found is None:
            raise ValueError(
                f"Could not match DESI table '{desi_table_name}' rows to grid '{grid_shape_name}'."
            )
    else:
        adata = adata[obs_names.isin(common)].copy()

    X = densify_X(adata)
    var_names = adata.var_names.astype(str).to_list()

    if metabolite_cols is None:
        use_idx = np.arange(len(var_names))
        use_names = var_names
    else:
        metabolite_cols = [str(m) for m in metabolite_cols]
        idx_map = {n: i for i, n in enumerate(var_names)}
        missing = [m for m in metabolite_cols if m not in idx_map]
        if missing:
            raise ValueError(f"Requested metabolites not in '{desi_table_name}': {missing[:10]}")
        use_idx = np.array([idx_map[m] for m in metabolite_cols], dtype=int)
        use_names = metabolite_cols

    df = pd.DataFrame(X[:, use_idx], index=adata.obs_names.astype(str), columns=use_names)

    xy = grid_centroids_xy(grid_gdf.loc[grid_gdf.index.astype(str).isin(df.index)])
    df = df.join(xy, how="inner")

    df["sample"] = sample
    df.index.name = "pixel_id"
    return df

def add_roi_annotations_points_in_polygons(
    pixels_df: pd.DataFrame,
    roi_gdf: "gpd.GeoDataFrame",
    roi_label_col: Optional[str] = None,
    output_col: str = "ROI_annotation",
) -> pd.DataFrame:
    if gpd is None:
        raise ImportError("geopandas required for ROI operations.")

    if roi_label_col is None:
        roi_label_col = _guess_roi_label_col(roi_gdf)

    pts = gpd.GeoDataFrame(
        pixels_df.copy(),
        geometry=gpd.points_from_xy(pixels_df["x"], pixels_df["y"]),
        crs=getattr(roi_gdf, "crs", None),
    )
    joined = gpd.sjoin(pts, roi_gdf[[roi_label_col, "geometry"]], how="left", predicate="within")
    joined = joined[~joined.index.duplicated(keep="first")]

    out = pd.DataFrame(joined.drop(columns=["geometry", "index_right"], errors="ignore"))
    out[output_col] = out[roi_label_col].astype("category")
    out = out.drop(columns=[roi_label_col], errors="ignore")
    return out

def make_roi_binary_columns(
    df: pd.DataFrame,
    roi_col: str = "ROI_annotation",
    prefix: str = "ROI__",
    group_regex: Optional[str] = None,
) -> pd.DataFrame:
    """Create binary indicator columns from ROI annotation labels.

    Parameters
    ----------
    df          : pixel DataFrame containing roi_col
    roi_col     : column with per-pixel ROI label (or NA)
    prefix      : prefix for generated binary columns
    group_regex : optional regex with ONE capture group to map full ROI labels to
                  group names before binarising.  E.g.
                  ``"(?:Ctrl_|Treated_)?([A-Za-z]+)"`` maps
                  ``"Ctrl_airway_01"`` → ``"airway"`` and
                  ``"Treated_Airway_06"`` → ``"Airway"``.
                  When None the full label is used as-is (one column per ROI).
    """
    if roi_col not in df.columns:
        return df

    labels = df[roi_col].astype(object)  # keep NA as NaN

    if group_regex is not None:
        def _extract(val):
            if pd.isna(val):
                return val
            m = re.search(group_regex, str(val), flags=re.IGNORECASE)
            return m.group(1).lower() if m else val  # lowercase for case-insensitive grouping

        labels = labels.map(_extract)
        # Report the mapping for transparency
        mapping = (
            df[[roi_col]]
            .assign(_group=labels)
            .dropna(subset=[roi_col])
            .drop_duplicates()
            .sort_values(roi_col)
        )
        print(f"[roi] group_regex mapping ({len(mapping)} unique labels → "
              f"{labels.nunique(dropna=True)} groups):")
        for _, row in mapping.iterrows():
            print(f"       {row[roi_col]!r:40s} → {row['_group']!r}")

    dummies = pd.get_dummies(labels.astype("category"), prefix=prefix, prefix_sep="", dtype=int)
    return pd.concat([df, dummies], axis=1)


def add_roi_distance_columns(
    df: pd.DataFrame,
    roi_bin_cols: Sequence[str],
    x_col: str = "x",
    y_col: str = "y",
    radius: float = 10.0,
    decay: str = "linear",      # "linear" | "gaussian" | "binary"
    suffix: str = "_decay",
    sample_col: str = "sample",
) -> pd.DataFrame:
    """Add continuous distance-decay columns alongside each ROI binary column.

    For each binary ROI column (0/1), creates ``<col><suffix>`` where:

    * Pixels **inside** the ROI → 1.0
    * Pixels **outside within radius** → decayed value in (0, 1)
    * Pixels **beyond radius** → 0.0

    Distance is the Euclidean distance (in the same x/y coordinate units as the
    pixel table — raw grid pixel units for DESI) to the nearest inside-ROI pixel,
    computed per-sample via a KD-tree.

    Decay modes
    -----------
    ``"binary"``
        Step function: 1 inside + within radius, 0 beyond.
    ``"linear"``
        ``1 - d / radius``, clipped to [0, 1].
    ``"gaussian"``
        ``exp(-0.5 * (d / sigma)^2)`` where ``sigma = radius / 3``.
        Hard cutoff at radius so very distant pixels are exactly 0.

    Parameters
    ----------
    radius
        In the same units as x/y (raw grid pixel units for this pipeline).
        DESI pixels are ~1 unit apart in this space, so radius=5 ≈ 5 pixels ≈ 500 µm
        at 100 µm pixel spacing.
    """
    from sklearn.neighbors import KDTree

    df = df.copy()

    for col in roi_bin_cols:
        new_col = col + suffix
        df[new_col] = 0.0

        for sample in df[sample_col].unique():
            mask_sample = df[sample_col] == sample
            g = df.loc[mask_sample]

            inside = g[col].astype(bool)
            xy_inside = g.loc[inside, [x_col, y_col]].to_numpy(float)

            if len(xy_inside) == 0:
                continue

            # Inside pixels always 1.0
            df.loc[g.index[inside], new_col] = 1.0

            # Outside pixels: distance to nearest inside pixel
            outside = ~inside
            if not outside.any():
                continue

            xy_outside = g.loc[outside, [x_col, y_col]].to_numpy(float)
            tree = KDTree(xy_inside)
            dists = tree.query(xy_outside, k=1, return_distance=True)[0].ravel()

            if decay == "binary":
                vals = (dists <= radius).astype(float)
            elif decay == "linear":
                vals = np.clip(1.0 - dists / radius, 0.0, 1.0)
            elif decay == "gaussian":
                sigma = radius / 3.0
                vals = np.exp(-0.5 * (dists / sigma) ** 2)
                vals[dists > radius] = 0.0   # hard cutoff
            else:
                raise ValueError(
                    f"Unknown decay mode: {decay!r}. Choose 'binary', 'linear', or 'gaussian'."
                )

            df.loc[g.index[outside], new_col] = vals

        n_nonzero = (df[new_col] > 0).sum()
        frac = n_nonzero / len(df) * 100
        print(
            f"[roi_halo] {col} → {new_col}: "
            f"{n_nonzero:,}/{len(df):,} pixels > 0 ({frac:.1f}%)  "
            f"radius={radius} decay={decay}"
        )

    return df


def add_cell_halo_columns(
    pixels: pd.DataFrame,
    cell_meta: pd.DataFrame,
    cell_feature_cols: Sequence[str],
    x_col: str = "x",
    y_col: str = "y",
    halo_radius: float = 10.0,
    decay: str = "linear",      # "linear" | "gaussian" | "binary"
    suffix: str = "_halo",
    sample_col: str = "sample",
    cell_x_col: str = "cell_x",
    cell_y_col: str = "cell_y",
    cell_type_col: str = "cell_type",
    radius_col: str = "cell_radius",
    pixel_xy: Optional[pd.DataFrame] = None,
) -> pd.DataFrame:
    """Add continuous distance-decay halo columns for each CELL__* binary column.

    For each cell-type binary column (0/1), creates ``<col><suffix>`` where:

    * Pixels whose centre lies **inside** a cell of that type → 1.0
    * Pixels **outside but within halo_radius of any cell boundary** → decayed value in (0, 1)
    * Pixels **beyond halo_radius from every cell boundary** → 0.0

    The cell body is each cell's true radius (``radius_col``, from its area), so it
    mimics the cell boundary. Distance is measured from the nearest cell's boundary
    (centroid distance minus that radius), and the halo extends halo_radius beyond
    it - the same width for every cell type. ``cell_radius_scalar`` does not apply
    here; it only sets the radius-rule pixel links.

    Decay modes — same as add_roi_distance_columns:
    ``"linear"``, ``"gaussian"`` (sigma = halo_radius / 3), ``"binary"``.

    Parameters
    ----------
    halo_radius
        In DESI pixels. Without ``pixel_xy`` the pixels' own x/y are used, so this is
        raw grid units. With ``pixel_xy`` it is converted per sample with that sample's
        pixel spacing in the ``pixel_xy`` units.
    pixel_xy
        Optional DataFrame (index = pixel ids, columns x, y) giving each pixel's
        position in the coordinate system of ``cell_meta`` - the coordinates the
        cells were matched in. Needed whenever cells are not in raw grid units;
        otherwise halo distances compare two different coordinate systems.
    cell_feature_cols
        The CELL__* binary column names already present in pixels (from
        pixel_celltype_features).  A halo column is added for each.
    """
    from sklearn.neighbors import KDTree

    if not np.isfinite(halo_radius) or halo_radius <= 0:
        raise ValueError("halo_radius must be positive and finite")
    pixels = pixels.copy()

    # pixel coordinates (and halo radius in those units) per sample
    sample_xy: Dict[str, Tuple[np.ndarray, pd.Index, float]] = {}
    for sample in pixels[sample_col].unique():
        g = pixels.loc[pixels[sample_col] == sample]
        if pixel_xy is not None:
            xy = pixel_xy.reindex(g.index)[["x", "y"]].to_numpy(float)
            ok = np.isfinite(xy).all(axis=1)
            idx, xy = g.index[ok], xy[ok]
            if len(xy) > 1:
                d = KDTree(xy).query(xy, k=2)[0][:, 1]
                spacing = float(np.median(d))
            else:
                spacing = 1.0
        else:
            idx, xy, spacing = g.index, g[[x_col, y_col]].to_numpy(float), 1.0
        sample_xy[sample] = (xy, idx, halo_radius * spacing)

    for col in cell_feature_cols:
        # Recover cell type name by stripping the prefix
        # col looks like "CELL__Macrophage"
        cell_type = col.split("__", 1)[-1] if "__" in col else col
        new_col = col + suffix
        pixels[new_col] = 0.0

        for sample in pixels[sample_col].unique():
            all_xy, all_idx, r_units = sample_xy[sample]
            if not len(all_idx):
                continue
            g = pixels.loc[all_idx]

            # Cells of this type in this sample
            if "sample" in cell_meta.columns:
                cm = cell_meta.loc[cell_meta["sample"] == sample]
            else:
                cm = cell_meta
            cm_type = cm.loc[cm[cell_type_col].astype(str) == cell_type]

            if cm_type.empty:
                continue

            cell_xy = cm_type[[cell_x_col, cell_y_col]].to_numpy(float)
            cell_radii = cm_type[radius_col].to_numpy(float)

            # Evaluate actual circular edge distances for every pixel centre.
            # A CELL presence/count feature can instead represent a cell centroid
            # assigned anywhere inside the pixel and is not a geometric inside flag.
            outside_mask = pd.Series(True, index=g.index)

            pix_xy = all_xy[outside_mask.to_numpy()]
            tree = KDTree(cell_xy)

            # A farther centroid can have the closest edge when radii differ.
            # Every cell that can affect the halo lies within max(radius)+halo.
            if not np.isfinite(cell_radii).all() or (cell_radii < 0).any():
                raise ValueError("Cell radii must be finite and non-negative")
            candidates = tree.query_radius(pix_xy, r=float(cell_radii.max()) + r_units)
            edge_dist = np.full(len(pix_xy), np.inf)
            for pi, cand in enumerate(candidates):
                if len(cand):
                    d = np.linalg.norm(cell_xy[cand] - pix_xy[pi], axis=1) - cell_radii[cand]
                    edge_dist[pi] = max(0., float(d.min()))

            if decay == "binary":
                vals = (edge_dist <= r_units).astype(float)
            elif decay == "linear":
                vals = np.clip(1.0 - edge_dist / r_units, 0.0, 1.0)
            elif decay == "gaussian":
                sigma = r_units / 3.0
                vals = np.exp(-0.5 * (edge_dist / sigma) ** 2)
                vals[edge_dist > r_units] = 0.0
            else:
                raise ValueError(
                    f"Unknown decay mode: {decay!r}. Choose 'binary', 'linear', or 'gaussian'."
                )

            pixels.loc[g.index[outside_mask], new_col] = vals

        n_nonzero = (pixels[new_col] > 0).sum()
        frac = n_nonzero / len(pixels) * 100
        print(
            f"[cell_halo] {col} → {new_col}: "
            f"{n_nonzero:,}/{len(pixels):,} pixels > 0 ({frac:.1f}%)  "
            f"halo_radius={halo_radius} decay={decay}"
        )

    return pixels


def validate_halo_radius(
    pixels: pd.DataFrame,
    radius: float,
    physical_pixel_size_um: float,
    label: str = "halo",
    min_mm: float = 0.05,
    max_mm: float = 10.0,
    sample_n: int = 5000,
    sample_col: str = "sample",
    x_col: str = "x",
    y_col: str = "y",
) -> float:
    """Validate a halo/decay radius against the pixel coordinate spacing.

    Computes the median nearest-neighbour distance between pixels (in coordinate
    units) for the first sample, converts the supplied radius to millimetres
    using ``physical_pixel_size_um``, and raises ``ValueError`` if the result
    falls outside [min_mm, max_mm].

    Returns the estimated radius in millimetres so the caller can log it.

    Parameters
    ----------
    radius
        Radius in the same coordinate units as pixel x/y.
    physical_pixel_size_um
        Physical size of one coordinate unit in micrometres.
        For this pipeline (raw grid centroids, 1 unit = 1 DESI pixel): use 100.
    label
        Name used in error/print messages (e.g. "roi_halo", "cell_halo").
    min_mm, max_mm
        Acceptable physical radius range in millimetres.
    sample_n
        Max pixels to subsample for the NN distance estimate.
    """
    from sklearn.neighbors import NearestNeighbors

    # Use the first sample only — spacing is the same across samples
    first_sample = pixels[sample_col].iloc[0]
    g = pixels.loc[pixels[sample_col] == first_sample, [x_col, y_col]].to_numpy(float)

    if len(g) > sample_n:
        rng = np.random.default_rng(0)
        g = g[rng.choice(len(g), size=sample_n, replace=False)]

    nn = NearestNeighbors(n_neighbors=2).fit(g)
    dists, _ = nn.kneighbors(g)
    median_spacing = float(np.median(dists[:, 1]))  # nearest neighbour (col 0 is self = 0)

    radius_mm = radius * median_spacing * physical_pixel_size_um / 1000.0

    print(
        f"[{label}] coordinate spacing ≈ {median_spacing:.3f} units  "
        f"({physical_pixel_size_um} µm/unit)  →  "
        f"radius {radius} units ≈ {radius_mm:.2f} mm"
    )

    if not (min_mm <= radius_mm <= max_mm):
        raise ValueError(
            f"[{label}] radius={radius} units resolves to {radius_mm:.3f} mm, "
            f"which is outside the expected range [{min_mm}, {max_mm}] mm.\n"
            f"  coordinate spacing ≈ {median_spacing:.3f} units  "
            f"  physical_pixel_size_um = {physical_pixel_size_um}\n"
            f"  If your coordinates are in µm rather than pixel-index units, "
            f"set physical_pixel_size_um: 1 in your config and increase radius accordingly.\n"
            f"  To override this check, adjust min_mm / max_mm in the config."
        )

    return radius_mm


def validate_cell_coordinate_space(
    pixels: pd.DataFrame,
    cell_meta: pd.DataFrame,
    sample_col: str = "sample",
    x_col: str = "x",
    y_col: str = "y",
    cell_x_col: str = "cell_x",
    cell_y_col: str = "cell_y",
    max_range_ratio: float = 20.0,
) -> None:
    """Raise ValueError if cell and pixel coordinates appear to be in different units.

    Compares the x/y range of pixels vs cells within the same sample.
    If cell range is more than ``max_range_ratio`` × larger than pixel range,
    it is almost certainly in a different coordinate space (e.g. µm vs pixel-index).
    """
    for sample in pixels[sample_col].unique():
        pix = pixels.loc[pixels[sample_col] == sample, [x_col, y_col]]
        if "sample" in cell_meta.columns:
            cel = cell_meta.loc[cell_meta["sample"] == sample, [cell_x_col, cell_y_col]]
        else:
            cel = cell_meta[[cell_x_col, cell_y_col]]

        if cel.empty:
            continue

        pix_xrange = float(pix[x_col].max() - pix[x_col].min())
        cel_xrange = float(cel[cell_x_col].max() - cel[cell_x_col].min())

        if pix_xrange == 0:
            continue

        ratio = cel_xrange / pix_xrange
        print(
            f"[cell_coords] sample={sample}  "
            f"pixel x-range={pix_xrange:.1f}  cell x-range={cel_xrange:.1f}  "
            f"ratio={ratio:.1f}"
        )

        if ratio > max_range_ratio or ratio < 1.0 / max_range_ratio:
            raise ValueError(
                f"[cell_coords] Cell and pixel coordinates appear to be in DIFFERENT units "
                f"for sample='{sample}'.\n"
                f"  pixel x-range = {pix_xrange:.1f} units\n"
                f"  cell  x-range = {cel_xrange:.1f} units  (ratio = {ratio:.1f})\n"
                f"  Halo radius values will be meaningless across these spaces.\n"
                f"  Check that sd.transform() is putting cells into the same "
                f"coordinate system as the pixel grid centroids."
            )


# ----------------------------
# Pair / sample sets
# ----------------------------

def make_upper_triangle_pairs(cols: Sequence[str]) -> List[Tuple[str, str]]:
    cols = list(cols)
    return [(cols[i], cols[j]) for i in range(len(cols)) for j in range(i + 1, len(cols))]

def make_pairs(a: Sequence[str], b: Sequence[str], allow_self: bool = False) -> List[Tuple[str, str]]:
    pairs = []
    for x in a:
        for y in b:
            if (not allow_self) and (x == y):
                continue
            pairs.append((x, y))
    return pairs

def make_sample_sets(samples: Sequence[str], mode: str, custom: Optional[List[List[str]]] = None) -> List[List[str]]:
    samples = list(dict.fromkeys(list(samples)))
    if mode == "custom":
        if not custom:
            raise ValueError("mode='custom' requires custom sample sets.")
        return [list(s) for s in custom]
    sets: List[List[str]] = []
    if mode in ("each", "each+all"):
        sets.extend([[s] for s in samples])
    if mode in ("all", "each+all"):
        sets.append(samples)
    if mode == "pairwise":
        sets.extend([list(p) for p in itertools.combinations(samples, 2)])
    return sets


def find_table_by_regex(sdata: SpatialData, name_regex: str) -> Optional[str]:
    keys = list(getattr(sdata, "tables", {}).keys())
    for k in keys:
        if re.search(name_regex, k, re.IGNORECASE):
            return k
    return None

def pick_first_existing_col_df(df: pd.DataFrame, candidates: Sequence[str]) -> Optional[str]:
    """Return the first candidate column name that exists in df, or None."""
    for c in candidates:
        if c in df.columns:
            return c
    return None

def pick_first_existing_col(columns: Sequence[str], candidates: Sequence[str]) -> Optional[str]:
    """Return the first candidate that exists in a column list, or None."""
    col_set = set(columns)
    for c in candidates:
        if c in col_set:
            return c
    return None


def find_shapes_by_regex(sdata: SpatialData, name_regex: str) -> List[str]:
    keys = list(getattr(sdata, "shapes", {}).keys())
    return sorted([k for k in keys if re.search(name_regex, k, re.IGNORECASE)])


def align_series_to_shapes(
    cell_gdf_t: "gpd.GeoDataFrame",
    adata,
    value_col: str,
    region: Optional[str] = None,
) -> pd.Series:
    """Align a table obs column to a transformed cell shapes GeoDataFrame.

    Tries:
      0) region match: when the table annotates shape elements (spatialdata
         region_key + instance_key) and ``region`` names the shapes element,
         only that region's rows are used, matched by instance_key. A table
         that covers several sections usually restarts its row names at 0 in
         each, so names alone would mix sections.
      1) direct match: shapes index ~ obs_names (unique names only)
      2) ID column match (cell_id/Object_ID/etc., unique IDs only)
      3) NN fallback on x/y columns in table
    """
    shape_idx = pd.Index(cell_gdf_t.index.astype(str))
    obs_names = pd.Index(adata.obs_names.astype(str))

    # Case 0: the rows of this shapes element, by instance key
    attrs = adata.uns.get("spatialdata_attrs", {}) or {}
    rk, ik = attrs.get("region_key"), attrs.get("instance_key")
    if region is not None and rk in adata.obs.columns and ik in adata.obs.columns:
        sub = adata.obs.loc[adata.obs[rk].astype(str).to_numpy() == str(region)]
        if len(sub):
            keys = pd.Index(sub[ik].astype(str))
            if not keys.is_unique:
                raise ValueError(f"'{ik}' repeats within region '{region}': cannot match table rows to cells")
            share = shape_idx.isin(keys).mean()
            if share < 0.98:
                raise ValueError(f"only {share:.1%} of the '{region}' shapes have a row in the table "
                                 f"(matched by '{ik}')")
            out = pd.Series(sub[value_col].to_numpy(), index=keys, name=value_col).reindex(shape_idx)
            out.index = shape_idx
            return out

    # Case 1: direct match
    if obs_names.is_unique and shape_idx.isin(obs_names).mean() > 0.98:
        out = adata.obs.loc[shape_idx, value_col]
        out.index = shape_idx
        return out
    if not obs_names.is_unique and shape_idx.isin(obs_names).mean() > 0.98:
        raise ValueError(f"Row names repeat in the table holding '{value_col}' (e.g. 0..n in every section) "
                         "and it has no region annotation for these shapes: cannot match rows to cells")

    # Case 2: id columns
    candidate_id_cols = ["cell_id", "Cell_ID", "object_id", "Object_ID", "roi", "ROI", "Number", "id"]
    id_col = next((c for c in candidate_id_cols
                   if c in adata.obs.columns and adata.obs[c].astype(str).is_unique), None)
    if id_col is not None:
        map_df = (
            pd.DataFrame({
                "id": adata.obs[id_col].astype(str).values,
                "val": adata.obs[value_col].values,
            })
            .drop_duplicates("id")
        )
        if shape_idx.isin(map_df["id"]).mean() > 0.9:
            out = pd.Series(shape_idx, index=shape_idx, name="id").to_frame()
            out = out.merge(map_df, on="id", how="left")["val"]
            out.index = shape_idx
            return out

    # Case 3: NN fallback on x/y in obs
    if ("x" in adata.obs.columns) and ("y" in adata.obs.columns):
        tab_xy = adata.obs[["x", "y"]].to_numpy(float)
        shp_xy = np.c_[
            cell_gdf_t.geometry.centroid.x.to_numpy(float),
            cell_gdf_t.geometry.centroid.y.to_numpy(float),
        ]
        tree = KDTree(tab_xy)
        _, nn = tree.query(shp_xy, k=1)
        nn = nn.flatten()
        out = adata.obs.iloc[nn][value_col]
        out.index = shape_idx
        return out

    raise KeyError(f"Could not align '{value_col}' to shapes.")

def build_pixel_to_cell_radius_map_spatialdata(
    sdata: SpatialData,
    pixels_df: pd.DataFrame,
    sample: str,
    cell_shapes_name: str,
    target_coordinate_system: str,
    cell_type_table_name: str,
    cell_type_col: str,
    cell_area_table_name: str,
    cell_area_col: str,
    rm_cell_types: Optional[Sequence[str]] = None,
    cell_radius_scalar: float = 1.0,
    progress_every_pixels: int = 5000,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Coordinate-system aware pixel->cell radius assignment (notebook-derived).

    Uses:
      - sd.transform(cell shapes -> target_coordinate_system)
      - cell type/area pulled from sdata tables, aligned to shapes
      - KDTree radius containment assignment (many-to-many)

    Returns:
      pixel_cell: columns [pixel_id, cell_idx, sample]
      cell_meta:  columns [cell_idx, cell_id, cell_type, cell_area, cell_radius, effective_radius, cell_x, cell_y, sample, pixel_id]
    """
    # transform cell shapes into the CS used by pixels for this sample
    if gpd is None:
        raise ImportError("geopandas required for cell shape operations.")
    cell_gdf_t = sd.transform(sdata.shapes[cell_shapes_name], to_coordinate_system=target_coordinate_system)

    # pixel xy for this sample (already in sample CS from grid centroids)
    g = pixels_df.loc[pixels_df["sample"] == sample]
    desi_xy = g[["x", "y"]].to_numpy(float)

    # cell centroids
    cell_xy_all = np.c_[
        cell_gdf_t.geometry.centroid.x.to_numpy(float),
        cell_gdf_t.geometry.centroid.y.to_numpy(float),
    ]

    # pull tables
    ad_ct = sdata.tables[cell_type_table_name]
    ad_ar = sdata.tables[cell_area_table_name]

    cell_types_raw = align_series_to_shapes(cell_gdf_t, ad_ct, cell_type_col, region=cell_shapes_name)
    cell_area_all = pd.to_numeric(align_series_to_shapes(cell_gdf_t, ad_ar, cell_area_col,
                                                         region=cell_shapes_name), errors="coerce").to_numpy(float)
    # shapes without a table row have no type: leave them out rather than inventing a "nan" type
    no_type = cell_types_raw.isna().to_numpy()
    if no_type.any():
        print(f"[cell] {cell_shapes_name}: {int(no_type.sum()):,} shapes have no row in "
              f"'{cell_type_table_name}' and are left out")
    cell_types_all = cell_types_raw.astype(str)

    keep_mask = ~no_type
    if rm_cell_types:
        rm_set = set(map(str, rm_cell_types))
        keep_mask &= ~cell_types_all.astype(str).isin(rm_set).to_numpy()

    cell_xy = cell_xy_all[keep_mask]
    cell_types = cell_types_all.to_numpy()[keep_mask].astype(str)
    cell_area = cell_area_all[keep_mask].astype(float)
    cell_ids = cell_gdf_t.index.astype(str).to_numpy()[keep_mask]

    cell_radius = np.sqrt(cell_area / np.pi)
    effective_radius = float(cell_radius_scalar) * cell_radius

    cell_meta = pd.DataFrame({
        "cell_idx": np.arange(cell_xy.shape[0], dtype=int),
        "cell_id": cell_ids,
        "cell_type": cell_types,
        "cell_area": cell_area,
        "cell_radius": cell_radius,
        "effective_radius": effective_radius,
        "cell_x": cell_xy[:, 0],
        "cell_y": cell_xy[:, 1],
        "sample": sample,
    })

    # The pixel each cell sits in (nearest pixel centre, within ~half a pixel).
    # The radius mapping below only links cells whose radius reaches a pixel
    # centre; this column places every cell, so cell counts per area use them all.
    cell_meta["pixel_id"] = None
    if desi_xy.shape[0] > 1 and cell_xy.shape[0]:
        ptree = KDTree(desi_xy)
        spacing = float(np.median(ptree.query(desi_xy, k=2)[0][:, 1]))
        d_c, i_c = ptree.query(cell_xy, k=1)
        pid = np.asarray(g.index, dtype=object)[i_c.ravel()]
        pid[d_c.ravel() > 0.75 * spacing] = None
        cell_meta["pixel_id"] = pid

    # Build containment mapping
    tree = KDTree(cell_xy)
    max_r = np.nanmax(effective_radius[np.isfinite(effective_radius)]) if cell_xy.shape[0] else 0.0
    cand_lists = tree.query_radius(desi_xy, r=max_r)

    rows = []
    for pix_i, cand in enumerate(cand_lists):
        if progress_every_pixels and (pix_i % int(progress_every_pixels) == 0) and pix_i > 0:
            print(f"[cell] sample={sample} processed {pix_i:,}/{desi_xy.shape[0]:,} pixels...")
        if len(cand) == 0:
            continue
        d = np.linalg.norm(cell_xy[cand] - desi_xy[pix_i], axis=1)
        inside = cand[d <= effective_radius[cand]]
        for c in inside:
            rows.append((g.index[pix_i], int(c), sample))

    pixel_cell = pd.DataFrame(rows, columns=["pixel_id", "cell_idx", "sample"])
    return pixel_cell, cell_meta


def build_pixel_to_cell_radius_map_from_table(
    pixels_df: pd.DataFrame,
    cell_df: pd.DataFrame,
    cell_x_col: str,
    cell_y_col: str,
    cell_area_col: str,
    cell_type_col: str,
    rm_cell_types: Optional[Sequence[str]] = None,
    cell_radius_scalar: float = 1.0,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    cell_df must have centroid x/y + area + type.
    Computes radius from area, scales it, then assigns pixels to cells by distance.
    Returns:
      pixel_cell: [pixel_id, cell_idx]
      cell_meta:  [cell_idx, cell_type, cell_area, cell_radius, effective_radius, cell_x, cell_y]
    """
    cdf = cell_df.copy()

    # remove unwanted types
    if rm_cell_types:
        keep_mask = ~cdf[cell_type_col].astype(str).isin(list(rm_cell_types))
        print(f"Removing {(~keep_mask).sum():,} unwanted cells")
        print(f"Keeping {keep_mask.sum():,}/{len(keep_mask):,} cells")
        cdf = cdf.loc[keep_mask].copy()

    cell_xy = cdf[[cell_x_col, cell_y_col]].to_numpy(float)
    cell_area = cdf[cell_area_col].to_numpy(float)
    cell_types = cdf[cell_type_col].astype(str).to_numpy()

    cell_radius = np.sqrt(cell_area / np.pi)
    effective_radius = float(cell_radius_scalar) * cell_radius

    cell_meta = pd.DataFrame({
        "cell_idx": np.arange(len(cdf), dtype=int),
        "cell_type": cell_types,
        "cell_area": cell_area,
        "cell_radius": cell_radius,
        "effective_radius": effective_radius,
        "cell_x": cell_xy[:, 0],
        "cell_y": cell_xy[:, 1],
    })

    desi_xy = pixels_df[["x", "y"]].to_numpy(float)

    tree = KDTree(cell_xy)
    finite_radii = effective_radius[np.isfinite(effective_radius)]
    if len(finite_radii) == 0:
        return pd.DataFrame(columns=["pixel_index", "cell_index", "distance"])
    max_r = np.nanmax(finite_radii)
    cand_lists = tree.query_radius(desi_xy, r=max_r)

    rows = []
    eff = effective_radius
    for pix_i, cand in enumerate(cand_lists):
        if len(cand) == 0:
            continue
        d = np.linalg.norm(cell_xy[cand] - desi_xy[pix_i], axis=1)
        inside = cand[d <= eff[cand]]
        for c in inside:
            rows.append((pixels_df.index[pix_i], int(c)))

    pixel_cell = pd.DataFrame(rows, columns=["pixel_id", "cell_idx"])
    return pixel_cell, cell_meta

def pixel_celltype_features(
    pixels_df: pd.DataFrame,
    pixel_cell: pd.DataFrame,
    cell_meta: pd.DataFrame,
    mode: str = "onehot_any",   # onehot_any | counts
    prefix: str = "CELL__",
) -> Tuple[pd.DataFrame, List[str]]:
    if pixel_cell.empty:
        return pixels_df, []

    keys = cell_join_keys(pixel_cell, cell_meta)
    merged = pixel_cell.merge(cell_meta[keys + ["cell_type"]], on=keys, how="left", validate="many_to_one")
    if merged["cell_type"].isna().any():
        raise ValueError("Pixel-cell links contain unknown cells")
    ct = merged.groupby(["pixel_id", "cell_type"]).size().unstack(fill_value=0)

    if mode == "onehot_any":
        ct = (ct > 0).astype(int)

    ct.columns = [f"{prefix}{c}" for c in ct.columns]

    out = pixels_df.join(ct, how="left")
    out[ct.columns] = out[ct.columns].fillna(0).astype(int if mode == "onehot_any" else float)
    return out, list(ct.columns)
    
# ----------------------------
# Spearman
# ----------------------------

def spearman_pairs(
    df: pd.DataFrame,
    pairs: Sequence[Tuple[str, str]],
    sample_sets: Sequence[Sequence[str]],
    sample_col: str = "sample",
    iid_pvalues: bool = False,
) -> pd.DataFrame:
    rows = []
    for ss in sample_sets:
        ss = list(ss)
        label = "+".join(ss)
        g = df[df[sample_col].isin(ss)]
        for a, b in pairs:
            x = g[a].to_numpy(float)
            y = g[b].to_numpy(float)
            if np.nanstd(x) == 0 or np.nanstd(y) == 0:
                continue
            rho, p = spearmanr(x, y, nan_policy="omit")
            rows.append(dict(method="spearman", sample_set=label, x_var=a, y_var=b,
                             n=int(np.sum(~np.isnan(x) & ~np.isnan(y))), stat=float(rho), p=float(p) if iid_pvalues else np.nan, inference="iid_pixels_exploratory" if iid_pvalues else "descriptive"))
    return pd.DataFrame(rows)


def pearson_pairs(
    df: pd.DataFrame,
    pairs: Sequence[Tuple[str, str]],
    sample_sets: Sequence[Sequence[str]],
    sample_col: str = "sample",
    iid_pvalues: bool = False,
) -> pd.DataFrame:
    """Compute Pearson r for each pair across each sample set."""
    rows = []
    for ss in sample_sets:
        ss = list(ss)
        label = "+".join(ss)
        g = df[df[sample_col].isin(ss)]
        for a, b in pairs:
            x = g[a].to_numpy(float)
            y = g[b].to_numpy(float)
            # drop rows where either value is NaN
            mask = ~np.isnan(x) & ~np.isnan(y)
            x, y = x[mask], y[mask]
            if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
                continue
            r, p = pearsonr(x, y)
            rows.append(dict(method="pearson", sample_set=label, x_var=a, y_var=b,
                             n=int(len(x)), stat=float(r), p=float(p) if iid_pvalues else np.nan, inference="iid_pixels_exploratory" if iid_pvalues else "descriptive"))
    return pd.DataFrame(rows)


# ----------------------------
# Moran weights
# ----------------------------

_log = logging.getLogger(__name__)

# Module-level in-memory cache: {cache_key: (w, meta)}
# Survives for the lifetime of the Python process so repeated calls within one
# pipeline run (e.g. univariate then bivariate on the same sample) reuse the
# already-built weights object without any disk I/O.
_WEIGHTS_CACHE: Dict[str, Any] = {}


def _weights_cache_key(xy: np.ndarray, wtype: str, threshold: Optional[float],
                        threshold_multiplier: float, knn_k: int, binary: bool) -> str:
    """Stable hash key for a weights configuration."""
    h = hashlib.md5()
    h.update(b"corrMSI-weights-v2-full-grid-spacing")
    h.update(xy.tobytes())
    h.update(f"{wtype}|{threshold}|{threshold_multiplier}|{knn_k}|{binary}".encode())
    return h.hexdigest()


def _estimate_distance_threshold(xy: np.ndarray, sample_size: int = 5000) -> float:
    """Query a deterministic subset against the full lattice, without thinning it."""
    from sklearn.neighbors import NearestNeighbors
    xy = np.asarray(xy, dtype=float)
    if len(xy) < 2 or not np.isfinite(xy).all() or sample_size < 1:
        raise ValueError("Need >=2 finite coordinates and a positive query sample size")
    query = xy
    if len(xy) > sample_size:
        query = xy[np.random.default_rng(0).choice(len(xy), size=sample_size, replace=False)]
    d = NearestNeighbors(n_neighbors=2).fit(xy).kneighbors(query)[0][:, 1]
    if np.median(d) <= 0:
        raise ValueError("Duplicate pixel coordinates prevent estimation of lattice spacing")
    return float(np.median(d) * 1.01)


def build_weights(
    xy: np.ndarray,
    wtype: str = "distanceband",
    threshold: Optional[float] = None,
    threshold_multiplier: float = 1.0,
    knn_k: int = 8,
    binary: bool = True,
    cache_dir: Optional[str] = None,   # if set, persist weights to disk as well
) -> Tuple[Any, Dict]:
    """Build (or retrieve from cache) a libpysal spatial weights object.

    Caching strategy
    ----------------
    1. Check the in-process memory cache first — zero cost if already built this
       session (e.g. univariate + bivariate called on the same sample/config).
    2. If ``cache_dir`` is provided, look for a pickled file on disk — useful
       when re-running only part of the pipeline or across Python sessions.
    3. Build from scratch, store in both caches.

    The cache key is an MD5 hash of the coordinate array bytes + config string,
    so different samples or multiplier values never collide.
    """
    key = _weights_cache_key(xy, wtype, threshold, threshold_multiplier, knn_k, binary)

    # ── 1. in-process memory cache ────────────────────────────────────────────
    if key in _WEIGHTS_CACHE:
        _log.debug("build_weights: memory cache hit (%s)", key[:8])
        return _WEIGHTS_CACHE[key]

    # ── 2. disk cache ─────────────────────────────────────────────────────────
    if cache_dir is not None:
        import os
        os.makedirs(cache_dir, exist_ok=True)
        disk_path = os.path.join(cache_dir, f"weights_{key[:16]}.pkl")
        if os.path.exists(disk_path):
            _log.info("build_weights: disk cache hit  → %s", disk_path)
            with open(disk_path, "rb") as fh:
                result = pickle.load(fh)
            _WEIGHTS_CACHE[key] = result
            return result

    # ── 3. build ──────────────────────────────────────────────────────────────
    _log.info("build_weights: building %s (n=%d) …", wtype, len(xy))
    t0 = time.time()

    if wtype.lower() == "distanceband":
        if threshold is None:
            threshold = _estimate_distance_threshold(xy)
        threshold = float(threshold) * float(threshold_multiplier)
        w = DistanceBand(xy, threshold=threshold, binary=binary, silence_warnings=True)
        w.transform = "R"
        meta = {"type": "distanceband", "threshold": threshold, "binary": binary}

    elif wtype.lower() == "knn":
        w = KNN.from_array(xy, k=int(knn_k))
        w.transform = "R"
        meta = {"type": "knn", "k": int(knn_k)}

    else:
        raise ValueError(f"Unknown weights.type={wtype!r}")

    elapsed = time.time() - t0
    _log.info("build_weights: done in %.1fs  (mean neighbours/pixel: %.1f)",
              elapsed, np.mean([len(v) for v in w.neighbors.values()]))

    result = (w, meta)
    _WEIGHTS_CACHE[key] = result

    if cache_dir is not None:
        with open(disk_path, "wb") as fh:
            pickle.dump(result, fh, protocol=4)
        _log.info("build_weights: saved to disk → %s", disk_path)

    return result


def clear_weights_cache() -> None:
    """Evict all in-process cached weights (call if memory is a concern)."""
    _WEIGHTS_CACHE.clear()
    _log.info("build_weights: in-process cache cleared")

def _moran_extract(mi_obj) -> Dict[str, float]:
    I = float(getattr(mi_obj, "I"))
    p_norm = float(getattr(mi_obj, "p_norm", np.nan))
    z_norm = getattr(mi_obj, "z_norm", None)
    z_norm = float(z_norm) if z_norm is not None else (float(norm.isf(p_norm / 2.)) * np.sign(I) if np.isfinite(p_norm) else np.nan)

    # permutation stats if present
    p_sim = getattr(mi_obj, "p_sim", None)
    z_sim = getattr(mi_obj, "z_sim", None)
    p_sim = float(p_sim) if p_sim is not None else np.nan
    z_sim = float(z_sim) if z_sim is not None else np.nan

    # variance/se if available
    var = None
    for attr in ("VI_norm", "VI_rand", "VI_sim", "VI"):
        if hasattr(mi_obj, attr):
            try:
                var = float(getattr(mi_obj, attr))
                break
            except Exception:
                pass
    se = np.nan
    if var is not None and var > 0:
        se = float(np.sqrt(var))
    elif np.isfinite(z_norm) and z_norm != 0:
        se = float(abs(I / z_norm))

    return dict(I=I, p_norm=p_norm, z_norm=z_norm, p_sim=p_sim, z_sim=z_sim, se=se)

def moran_univariate_per_sample(
    df: pd.DataFrame,
    value_cols: Sequence[str],
    sample_col: str = "sample",
    x_col: str = "x",
    y_col: str = "y",
    wtype: str = "distanceband",
    threshold: Optional[float] = None,
    threshold_multiplier: float = 1.0,
    knn_k: int = 8,
    binary: bool = True,
    permutations: Optional[int] = None,
    seed: int = 0,
    two_tailed: bool = True,
    cache_dir: Optional[str] = None,
) -> pd.DataFrame:
    if Moran is None:
        raise ImportError("esda required for Moran.")
    rows = []
    n_cols = len(value_cols)
    for sample, g in df.groupby(sample_col, sort=True):
        xy = g[[x_col, y_col]].to_numpy(float)
        w, _ = build_weights(
            xy, wtype=wtype, threshold=threshold,
            threshold_multiplier=threshold_multiplier, knn_k=knn_k,
            binary=binary, cache_dir=cache_dir)
        for i, c in enumerate(value_cols, 1):
            print(f"  [univariate moran] {sample}  {i}/{n_cols}: {c}", flush=True)
            valid = np.isfinite(g[c].to_numpy(float))
            gv = g.loc[valid]
            v = gv[c].to_numpy(float)
            if len(gv) < 4 or np.std(v) == 0:
                continue
            wp, wmeta = build_weights(gv[[x_col, y_col]].to_numpy(float), wtype=wtype,
                threshold=threshold, threshold_multiplier=threshold_multiplier,
                knn_k=min(knn_k, len(gv)-1), binary=binary, cache_dir=cache_dir)
            nperm = permutation_count(permutations)
            with numpy_random_seed(stable_seed(seed, sample, c, "global_uni")):
                mi = Moran(v, wp, two_tailed=two_tailed, permutations=nperm)
            ext = _moran_extract(mi)
            ext["p_sim_raw"] = ext.get("p_sim", np.nan)
            if two_tailed:
                ext["p_sim"] = min(1., 2. * ext["p_sim"]) if np.isfinite(ext["p_sim"]) else np.nan
            ext.update(permutations=nperm, seed=seed, two_tailed=two_tailed,
                       permutation_tail_rule="doubled_min_tail" if two_tailed else "esda_min_tail")
            rows.append(dict(method="moran_univariate", sample=sample, x_var=c, y_var=None, n=len(v), **ext))
    return pd.DataFrame(rows)

def moran_bivariate_per_sample(
    df: pd.DataFrame,
    pairs: Sequence[Tuple[str, str]],
    sample_col: str = "sample",
    x_col: str = "x",
    y_col: str = "y",
    wtype: str = "distanceband",
    threshold: Optional[float] = None,
    threshold_multiplier: float = 1.0,
    knn_k: int = 8,
    binary: bool = True,
    permutations: Optional[int] = None,
    seed: int = 0,
    two_tailed: bool = True,
    cache_dir: Optional[str] = None,
) -> pd.DataFrame:
    if Moran_BV is None:
        raise ImportError("esda required for Moran_BV.")
    rows = []
    n_pairs = len(pairs)
    for sample, g in df.groupby(sample_col, sort=True):
        xy = g[[x_col, y_col]].to_numpy(float)
        w, _ = build_weights(
            xy, wtype=wtype, threshold=threshold,
            threshold_multiplier=threshold_multiplier, knn_k=knn_k,
            binary=binary, cache_dir=cache_dir)
        for i, (a, b) in enumerate(pairs, 1):
            print(f"  [bivariate moran] {sample}  {i}/{n_pairs}: {a} ~ {b}", flush=True)
            valid = np.isfinite(g[[a, b]].to_numpy(float)).all(axis=1)
            gv = g.loc[valid]
            x, y = gv[a].to_numpy(float), gv[b].to_numpy(float)
            if len(gv) < 4 or np.std(x) == 0 or np.std(y) == 0:
                continue
            wp, wmeta = build_weights(gv[[x_col, y_col]].to_numpy(float), wtype=wtype,
                threshold=threshold, threshold_multiplier=threshold_multiplier,
                knn_k=min(knn_k, len(gv)-1), binary=binary, cache_dir=cache_dir)
            nperm = permutation_count(permutations)
            with numpy_random_seed(stable_seed(seed, sample, a, b, "global_bv")):
                mbv = Moran_BV(x, y, wp, permutations=nperm)
            ext = _moran_extract(mbv)
            ext["p_sim_raw"] = ext.get("p_sim", np.nan)
            if two_tailed:
                ext["p_sim"] = min(1., 2. * ext["p_sim"]) if np.isfinite(ext["p_sim"]) else np.nan
            ext.update(permutations=nperm, seed=seed, two_tailed=two_tailed,
                       permutation_tail_rule="doubled_min_tail" if two_tailed else "esda_min_tail")
            rows.append(dict(method="moran_bivariate", sample=sample, x_var=a, y_var=b, n=len(x), **ext))
    return pd.DataFrame(rows)


# ----------------------------
# Combining per-sample Moran (weighted mean I + Fisher + Stouffer + RE)
# ----------------------------

def combine_moran_effects(
    per_sample: pd.DataFrame,
    group_cols: Sequence[str],
    p_source: str = "p_norm",  # or "p_sim"
    z_source: str = "z_norm",  # or "z_sim" (often present if permutations)
    stouffer_weight: str = "sqrt_n",  # sqrt_n | n | equal | inv_se
) -> pd.DataFrame:
    # Auto-fallback if requested columns are missing or all-NaN
    if (p_source not in per_sample.columns or per_sample[p_source].isna().all()) \
            and "p_sim" in per_sample.columns:
        p_source = "p_sim"
    if (z_source not in per_sample.columns or per_sample[z_source].isna().all()) \
            and "z_sim" in per_sample.columns:
        z_source = "z_sim"

    if p_source not in per_sample.columns or z_source not in per_sample.columns:
        raise ValueError(f"Requested p/z sources not found: {p_source}, {z_source}")

    rows = []
    for key, g in per_sample.groupby(list(group_cols), sort=False):
        g = g.dropna(subset=["I", p_source, z_source], how="any").copy()
        if g.empty:
            continue

        n = g["n"].to_numpy(float)
        I = g["I"].to_numpy(float)

        # size-weighted mean I
        w_size = n / np.sum(n)
        I_size_weighted = float(np.sum(w_size * I))

        # Fisher
        p = np.clip(g[p_source].to_numpy(float), 1e-300, 1.0)
        chi_stat = float(-2.0 * np.sum(np.log(p)))
        df_chi = 2 * len(p)
        p_fisher = float(chi2.sf(chi_stat, df=df_chi))

        # Stouffer
        z = g[z_source].to_numpy(float)
        if stouffer_weight == "sqrt_n":
            w = np.sqrt(n)
        elif stouffer_weight == "n":
            w = n
        elif stouffer_weight == "inv_se":
            se = g.get("se", pd.Series([np.nan] * len(g))).to_numpy(float)
            w = np.where(np.isfinite(se) & (se > 0), 1.0 / se, 0.0)
            if np.all(w == 0):
                w = np.sqrt(n)
        else:
            w = np.ones_like(z)

        z_st = float(np.sum(w * z) / np.sqrt(np.sum(w * w))) if np.sum(w * w) > 0 else float(np.mean(z))
        p_stouffer = float(2.0 * norm.sf(abs(z_st)))

        # Random-effects (DerSimonian–Laird) on I using se if available
        I_re = se_re = z_re = p_re = tau2 = np.nan
        if "se" in g.columns and g["se"].notna().any():
            se = g["se"].to_numpy(float)
            mask = np.isfinite(se) & (se > 0)
            if np.sum(mask) >= 2:
                I_m = I[mask]
                se_m = se[mask]
                v = se_m**2
                w_fe = 1.0 / v
                I_fe = np.sum(w_fe * I_m) / np.sum(w_fe)
                Q = np.sum(w_fe * (I_m - I_fe) ** 2)
                dfQ = len(I_m) - 1
                c = np.sum(w_fe) - (np.sum(w_fe ** 2) / np.sum(w_fe))
                tau2 = float(max(0.0, (Q - dfQ) / c)) if c > 0 else 0.0
                w_re = 1.0 / (v + tau2)
                I_re = float(np.sum(w_re * I_m) / np.sum(w_re))
                se_re = float(np.sqrt(1.0 / np.sum(w_re)))
                z_re = float(I_re / se_re) if se_re > 0 else np.nan
                p_re = float(2.0 * norm.sf(abs(z_re))) if np.isfinite(z_re) else np.nan

        out = dict(
            k_samples=int(g.shape[0]),
            p_source=p_source,
            z_source=z_source,
            I_size_weighted=I_size_weighted,
            p_fisher=p_fisher,
            z_stouffer=z_st,
            p_stouffer=p_stouffer,
            I_random_effects=I_re,
            se_random_effects=se_re,
            z_random_effects=z_re,
            p_random_effects=p_re,
            tau2=tau2,
        )

        if isinstance(key, tuple):
            for col, val in zip(group_cols, key):
                out[col] = val
        else:
            out[group_cols[0]] = key

        rows.append(out)

    return pd.DataFrame(rows)

# ----------------------------
# Local moran Univariate
# -----------------------
def local_moran_univariate_summary_per_sample(
    df: pd.DataFrame,
    value_cols: Sequence[str],
    sample_col: str = "sample",
    x_col: str = "x",
    y_col: str = "y",
    wtype: str = "distanceband",
    threshold: Optional[float] = None,
    threshold_multiplier: float = 1.0,
    knn_k: int = 8,
    binary: bool = True,
    permutations: Optional[int] = None,
    seed: int = 0,
    two_tailed: bool = True,
    alpha: float = 0.05,
    fdr_on_local_p: bool = True,
    p_source: str = "auto",  # auto|p_sim|p_z_sim|p_norm
    cache_dir: Optional[str] = None,
) -> pd.DataFrame:
    if Moran_Local is None:
        raise ImportError("esda Moran_Local not available; please update esda.")

    rows = []
    n_cols = len(value_cols)
    for sample, g in df.groupby(sample_col, sort=True):
        xy = g[[x_col, y_col]].to_numpy(float)
        w, wmeta = build_weights(
            xy, wtype=wtype, threshold=threshold, threshold_multiplier=threshold_multiplier,
            knn_k=knn_k, binary=binary, cache_dir=cache_dir
        )

        for i, c in enumerate(value_cols, 1):
            print(f"  [local moran uni] {sample}  {i}/{n_cols}: {c}", flush=True)
            valid = np.isfinite(g[c].to_numpy(float))
            gv = g.loc[valid]
            x = gv[c].to_numpy(float)
            if len(gv) < 4 or np.std(x) == 0:
                continue
            wp, wmeta = build_weights(gv[[x_col, y_col]].to_numpy(float), wtype=wtype,
                threshold=threshold, threshold_multiplier=threshold_multiplier,
                knn_k=min(knn_k, len(gv)-1), binary=binary, cache_dir=cache_dir)
            nperm = permutation_count(permutations)
            ml = Moran_Local(x, wp, permutations=nperm,
                             seed=stable_seed(seed, sample, c, "local_uni"),
                             keep_simulations=(p_source == "p_z_sim"), n_jobs=1)

            pvals, actual_p_source = local_p_values(ml, nperm, p_source, two_tailed)
            inference_available = bool(nperm)

            # optional FDR across pixels for THIS metabolite within this sample
            if fdr_on_local_p:
                qvals = bh_fdr(pvals)
                sig = qvals <= alpha
            else:
                sig = pvals <= alpha

            q = getattr(ml, "q", None)  # quadrant labels: 1 HH, 2 LH, 3 LL, 4 HL
            if q is None:
                q = np.full_like(sig, 0, dtype=int)
            q = np.asarray(q, dtype=int)

            n = len(sig)
            n_sig = int(np.sum(sig))

            # hotspot/cluster breakdown (only meaningful if q exists)
            hh = int(np.sum(sig & (q == 1)))
            lh = int(np.sum(sig & (q == 2)))
            ll = int(np.sum(sig & (q == 3)))
            hl = int(np.sum(sig & (q == 4)))

            rows.append(dict(
                method="local_moran_univariate_summary",
                sample=sample,
                x_var=c,
                n=n,
                n_sig=n_sig if inference_available else np.nan,
                frac_sig=n_sig / n if n and inference_available else np.nan,
                n_sig_HH=hh if inference_available else np.nan, n_sig_LH=lh if inference_available else np.nan,
                n_sig_LL=ll if inference_available else np.nan, n_sig_HL=hl if inference_available else np.nan,
                frac_sig_HH=hh / n if n and inference_available else np.nan,
                mean_I_local=float(np.nanmean(ml.Is)),
                mean_I_local_sig=float(np.nanmean(np.where(sig, ml.Is, np.nan))) if n_sig else np.nan,
                weights_type=wmeta.get("type"),
                weights_param=wmeta.get("threshold", wmeta.get("k")),
                permutations=nperm, seed=seed, p_source=actual_p_source,
                two_tailed=two_tailed, inference_available=inference_available,
                alpha=alpha,
                fdr_on_local_p=fdr_on_local_p,
            ))

    return pd.DataFrame(rows)

# ----------------------------
# Local moran BV
# ----------------------------

def local_moran_bivariate_summary_per_sample(
    df: pd.DataFrame,
    pairs: Sequence[Tuple[str, str]],
    sample_col: str = "sample",
    x_col: str = "x",
    y_col: str = "y",
    wtype: str = "distanceband",
    threshold: Optional[float] = None,
    threshold_multiplier: float = 1.0,
    knn_k: int = 8,
    binary: bool = True,
    permutations: Optional[int] = None,
    seed: int = 0,
    two_tailed: bool = True,
    alpha: float = 0.05,
    fdr_on_local_p: bool = True,
    pixel_out_dir: Optional[str] = None,   # if set, write per-pixel CSVs here
    pixel_index_col: Optional[str] = None, # column to use as pixel identifier (e.g. obs_name)
    cache_dir: Optional[str] = None,
) -> pd.DataFrame:
    """Compute local bivariate Moran summary per sample.

    If ``pixel_out_dir`` is provided, also writes one CSV per (sample, pair)
    containing per-pixel local_I, quadrant, p-value — matching the reference
    format with columns:
      pixel_idx, x, y, metA, metB, local_I, p_val, quadrant, quadrant_label, sig
    """
    if Moran_Local_BV is None:
        raise ImportError("esda Moran_Local_BV not available in your esda version.")

    _quadrant_labels = {1: "HH", 2: "LH", 3: "LL", 4: "HL", 0: "NS"}

    import os

    summary_rows = []
    for sample, g in df.groupby(sample_col, sort=True):
        xy = g[[x_col, y_col]].to_numpy(float)
        w, wmeta = build_weights(
            xy, wtype=wtype, threshold=threshold, threshold_multiplier=threshold_multiplier,
            knn_k=knn_k, binary=binary, cache_dir=cache_dir
        )

        n_pairs = len(pairs)
        for i, (a, b) in enumerate(pairs, 1):
            print(f"  [local bv moran]  {sample}  {i}/{n_pairs}: {a} ~ {b}", flush=True)
            valid = np.isfinite(g[[a, b]].to_numpy(float)).all(axis=1)
            gv = g.loc[valid]
            xv, yv = gv[a].to_numpy(float), gv[b].to_numpy(float)
            if len(gv) < 4 or np.std(xv) == 0 or np.std(yv) == 0:
                continue
            wp, wmeta = build_weights(gv[[x_col, y_col]].to_numpy(float), wtype=wtype,
                threshold=threshold, threshold_multiplier=threshold_multiplier,
                knn_k=min(knn_k, len(gv)-1), binary=binary, cache_dir=cache_dir)

            nperm = permutation_count(permutations)
            ml = Moran_Local_BV(xv, yv, wp, permutations=nperm,
                                seed=stable_seed(seed, sample, a, b, "local_bv"),
                                keep_simulations=False, n_jobs=1)

            pvals, actual_p_source = local_p_values(ml, nperm, "p_sim", two_tailed)
            inference_available = bool(nperm)

            if fdr_on_local_p:
                qvals = bh_fdr(pvals)
                sig = qvals <= alpha
            else:
                sig = pvals <= alpha

            q = np.asarray(getattr(ml, "q", np.zeros(len(ml.Is), dtype=int)), dtype=int)
            n = len(sig)
            n_sig = int(np.sum(sig))

            # --- per-pixel CSV ---
            if pixel_out_dir is not None:
                os.makedirs(pixel_out_dir, exist_ok=True)
                # sanitise var names for filename
                def _safe(s):
                    return re.sub(r"[^\w\-]", "_", str(s))
                fname = f"local_bv__{sample}__{_safe(a)}__{_safe(b)}.csv"
                fpath = os.path.join(pixel_out_dir, fname)

                pix_ids = (
                    gv[pixel_index_col].to_numpy() if pixel_index_col and pixel_index_col in g.columns
                    else gv.index.to_numpy()
                )
                pixel_df = pd.DataFrame({
                    "pixel_idx":     pix_ids,
                    "sample":        sample,
                    "x":             gv[x_col].to_numpy(),
                    "y":             gv[y_col].to_numpy(),
                    "metA":          a,
                    "metB":          b,
                    "local_I":       ml.Is,
                    "p_val":         pvals,
                    "sig":           sig if inference_available else pd.array([pd.NA] * len(sig), dtype="boolean"),
                    "inference_available": inference_available,
                    "p_source": actual_p_source,
                    "permutations": nperm,
                    "seed": seed,
                    "two_tailed": two_tailed,
                    "quadrant":      q,
                    "quadrant_label": [_quadrant_labels.get(qi, "NS") for qi in q],
                    "is_HH":         q == 1,
                })
                pixel_df.to_csv(fpath, index=False)
                print(f"[local_bv] wrote {fname}  (n_sig={n_sig}/{n})")

            summary_rows.append(dict(
                method="local_moran_bivariate_summary",
                sample=sample,
                x_var=a,
                y_var=b,
                n=n,
                n_sig=n_sig if inference_available else np.nan,
                frac_sig=n_sig / n if n and inference_available else np.nan,
                mean_I_local=float(np.nanmean(ml.Is)),
                mean_I_local_sig=float(np.nanmean(np.where(sig, ml.Is, np.nan))) if n_sig else np.nan,
                weights_type=wmeta.get("type"),
                weights_param=wmeta.get("threshold", wmeta.get("k")),
                permutations=nperm, seed=seed, p_source=actual_p_source,
                two_tailed=two_tailed, inference_available=inference_available,
                alpha=alpha,
                fdr_on_local_p=fdr_on_local_p,
            ))

    return pd.DataFrame(summary_rows)

# ----------------------------
# FDR BH
# ----------------------------

def bh_fdr(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    q = np.full_like(p, np.nan, dtype=float)
    mask = np.isfinite(p)
    if not np.any(mask):
        return q
    pv = p[mask]
    if _HAS_STATSMODELS:
        qv = multipletests(pv, alpha=0.05, method="fdr_bh")[1]
    else:
        n = pv.size
        order = np.argsort(pv)
        ranked = pv[order]
        qtmp = ranked * n / (np.arange(1, n + 1))
        qtmp = np.minimum.accumulate(qtmp[::-1])[::-1]
        qv = np.empty_like(qtmp)
        qv[order] = np.clip(qtmp, 0, 1)
    q[mask] = qv
    return q

def add_fdr_columns(df: pd.DataFrame, p_cols: Sequence[str], prefix: str = "q_") -> pd.DataFrame:
    out = df.copy()
    for c in p_cols:
        if c in out.columns:
            out[prefix + c] = bh_fdr(out[c].to_numpy(float))
    return out

def _plot_points(ax, x, y, max_points=30000, title=None):
    if len(x) > max_points:
        idx = np.random.default_rng(0).choice(len(x), size=max_points, replace=False)
        x = x[idx]
        y = y[idx]
    ax.scatter(x, y, s=1, alpha=0.35)
    ax.set_aspect("equal")
    if title:
        ax.set_title(title)

def _qc_grid_name(sdata, sample, grid_name=None):
    if grid_name is not None:
        if grid_name not in sdata.shapes:
            raise ValueError(f"QC grid not found: {grid_name}")
        return grid_name
    candidates = [k for k in sdata.shapes if k.startswith(sample) and "grid" in k.lower()]
    if len(candidates) != 1:
        raise ValueError(f"QC requires an explicit grid for {sample}: {candidates}")
    return candidates[0]


def qc_plot_roi_overlay(sdata, pixels, sample, roi_shapes, out_png, max_points=30000, grid_name=None):
    roi_name = next((k for k in roi_shapes if k.startswith(sample)), roi_shapes[0])

    # Transform ROI polygons into the sample's coordinate system (physical space)
    roi_gdf_t = sd.transform(sdata.shapes[roi_name], to_coordinate_system=sample)

    # Transform DESI grid into the same coordinate system for pixel positions
    grid_name = _qc_grid_name(sdata, sample, grid_name)
    g = pixels.loc[pixels["sample"] == sample]
    if grid_name is not None:
        grid_t = sd.transform(sdata.shapes[grid_name], to_coordinate_system=sample)
        if "obs_name" in g:
            grid_t = grid_t.loc[grid_t.index.astype(str).isin(g["obs_name"].astype(str))]
        px = grid_t.geometry.centroid.x.to_numpy()
        py = grid_t.geometry.centroid.y.to_numpy()
    else:
        # Fallback: use whatever x/y are already in pixels (may be raw coords)
        px = g["x"].to_numpy()
        py = g["y"].to_numpy()

    fig, ax = plt.subplots(figsize=(9, 9))
    _plot_points(ax, px, py, max_points=max_points,
                 title=f"{sample} – DESI pixels + ROIs ({roi_name})")

    for _, row in roi_gdf_t.iterrows():
        geom = row.geometry
        name = row.get("name", "")
        parts = list(geom.geoms) if geom.geom_type == "MultiPolygon" else [geom]
        for part in parts:
            x, y = part.exterior.xy
            ax.plot(x, y, linewidth=1)
        cx, cy = geom.centroid.x, geom.centroid.y
        ax.text(cx, cy, str(name), fontsize=6, ha="center", va="center")

    ax.set_aspect("equal")
    ax.invert_yaxis()  # image coords: y increases downward
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)

def qc_plot_cell_overlay(sdata, pixels, sample, cell_shape_name, out_png, max_points=30000, n_cells=2000,
                         roi_shapes=None, pixels_before_crop=None, grid_name=None):
    # Transform DESI grid to physical CS
    grid_name = _qc_grid_name(sdata, sample, grid_name)
    g = pixels.loc[pixels["sample"] == sample]
    if grid_name is not None:
        grid_t = sd.transform(sdata.shapes[grid_name], to_coordinate_system=sample)
        # All grid centroids (full set — for "before" panel)
        px_all = grid_t.geometry.centroid.x.to_numpy()
        py_all = grid_t.geometry.centroid.y.to_numpy()
        # Cropped set: only pixels whose obs_name is in the (already-cropped) pixels table
        # (grid index = obs_name; pixel_id is composite sample__obs_name)
        keep_obs = set(g["obs_name"].astype(str).tolist()) if "obs_name" in g.columns else None
        if keep_obs is not None:
            obs_idx = grid_t.index.astype(str)
            mask = np.isin(obs_idx, list(keep_obs))
            px = px_all[mask]
            py = py_all[mask]
        else:
            px = px_all
            py = py_all
    else:
        if pixels_before_crop is not None:
            g_before = pixels_before_crop.loc[pixels_before_crop["sample"] == sample]
            px_all = g_before["x"].to_numpy()
            py_all = g_before["y"].to_numpy()
        else:
            px_all = g["x"].to_numpy()
            py_all = g["y"].to_numpy()
        px = g["x"].to_numpy()
        py = g["y"].to_numpy()

    # Transform cell shapes to physical CS
    cell_gdf_t = sd.transform(sdata.shapes[cell_shape_name], to_coordinate_system=sample)
    cell_cx = cell_gdf_t.geometry.centroid.x.to_numpy()
    cell_cy = cell_gdf_t.geometry.centroid.y.to_numpy()

    # Subsample cells so the plot isn't overwhelmed
    if len(cell_cx) > n_cells:
        idx = np.random.default_rng(0).choice(len(cell_cx), size=n_cells, replace=False)
        cell_cx_sub = cell_cx[idx]
        cell_cy_sub = cell_cy[idx]
    else:
        cell_cx_sub = cell_cx
        cell_cy_sub = cell_cy

    def _add_roi_outlines(ax):
        if roi_shapes:
            roi_name = next((k for k in roi_shapes if k.startswith(sample)), roi_shapes[0])
            roi_gdf_t = sd.transform(sdata.shapes[roi_name], to_coordinate_system=sample)
            for _, row in roi_gdf_t.iterrows():
                geom = row.geometry
                name = row.get("name", "")
                parts = list(geom.geoms) if geom.geom_type == "MultiPolygon" else [geom]
                for part in parts:
                    x, y = part.exterior.xy
                    ax.plot(x, y, linewidth=1, color="red", alpha=0.8)
                cx, cy = geom.centroid.x, geom.centroid.y
                ax.text(cx, cy, str(name), fontsize=6, ha="center", va="center", color="red")

    if pixels_before_crop is not None:
        # Two-panel: before (all pixels) | after (cropped pixels)
        fig, axes = plt.subplots(1, 2, figsize=(18, 9))

        ax0 = axes[0]
        _plot_points(ax0, px_all, py_all, max_points=max_points,
                     title=f"Before crop ({len(px_all):,} px)")
        ax0.scatter(cell_cx_sub, cell_cy_sub, s=2, alpha=0.4, color="orange", label="cells")
        _add_roi_outlines(ax0)
        ax0.set_aspect("equal")
        ax0.invert_yaxis()

        ax1 = axes[1]
        _plot_points(ax1, px, py, max_points=max_points,
                     title=f"After crop ({len(px):,} px)")
        ax1.scatter(cell_cx_sub, cell_cy_sub, s=2, alpha=0.4, color="orange", label="cells")
        _add_roi_outlines(ax1)
        ax1.set_aspect("equal")
        ax1.invert_yaxis()

        fig.suptitle(f"{sample} – DESI pixels + cells ({cell_shape_name})", fontsize=11)
    else:
        # Single panel (no crop)
        fig, ax = plt.subplots(figsize=(9, 9))
        _plot_points(ax, px_all, py_all, max_points=max_points,
                     title=f"{sample} – DESI pixels + cells ({cell_shape_name})")
        ax.scatter(cell_cx_sub, cell_cy_sub, s=2, alpha=0.4, color="orange", label="cells")
        _add_roi_outlines(ax)
        ax.set_aspect("equal")
        ax.invert_yaxis()

    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)

# ----------------------------
# Gene expression -> pixel features
# ----------------------------

def pixel_gene_features(
    pixels_df: pd.DataFrame,
    pixel_cell: pd.DataFrame,
    cell_meta: pd.DataFrame,
    gene_adata,
    gene_subset: Optional[Sequence[str]] = None,
    agg: str = "mean",
    prefix: str = "GENE__",
) -> Tuple[pd.DataFrame, List[str]]:
    """Aggregate per-cell gene expression onto DESI pixels.

    Reuses the pixel->cell mapping already built for cell-type features, so a
    pixel's gene values come from exactly the cells that produced its CELL__*
    columns. cell_meta must carry a 'cell_id' column whose values match
    gene_adata.obs_names.

    agg is "mean" (average across the cells in the pixel) or "sum" (total).
    Pixels with no assigned cell get 0.
    """
    if pixel_cell.empty or "cell_id" not in cell_meta.columns:
        return pixels_df, []

    keys = cell_join_keys(pixel_cell, cell_meta)
    id_map = cell_meta[keys + ["cell_id"]]
    merged = pixel_cell.merge(id_map, on=keys, how="left", validate="many_to_one").dropna(subset=["cell_id"])
    if merged.empty:
        return pixels_df, []

    obs = pd.Index(gene_adata.obs_names.astype(str))
    if not obs.is_unique:
        raise ValueError("Legacy gene mapper requires globally unique cell_id; use the spatial mapper for sample-local IDs")
    pos = obs.get_indexer(pd.Index(merged["cell_id"].astype(str)))
    ok = pos >= 0
    n_missing = int((~ok).sum())
    if n_missing:
        print(f"[gene] {n_missing:,}/{len(pos):,} pixel-cell links have no row in the gene table")
    if not ok.any():
        print("[gene] no cell_id overlap between cell shapes and gene table - skipping")
        return pixels_df, []

    var_names = [str(v) for v in gene_adata.var_names]
    if gene_subset:
        wanted = [str(g) for g in gene_subset]
        missing = [g for g in wanted if g not in var_names]
        if missing:
            print(f"[gene] requested genes not present in table: {missing}")
        cols_idx = [var_names.index(g) for g in wanted if g in var_names]
    else:
        cols_idx = list(range(len(var_names)))
    if not cols_idx:
        print("[gene] no usable genes after subsetting - skipping")
        return pixels_df, []
    use_names = [var_names[i] for i in cols_idx]

    if agg not in ("mean", "sum"):
        raise ValueError(f"gene agg must be 'mean' or 'sum', got {agg!r}")

    X = gene_adata.X
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    expr = pd.DataFrame(
        np.asarray(X[pos[ok]][:, cols_idx], dtype=float),
        columns=[f"{prefix}{n}" for n in use_names],
    )
    expr["pixel_id"] = merged.loc[ok, "pixel_id"].to_numpy()
    per_pixel = expr.groupby("pixel_id").agg(agg)

    out = pixels_df.join(per_pixel, how="left")
    gene_cols = list(per_pixel.columns)
    out[gene_cols] = out[gene_cols].fillna(0.0).astype(float)

    n_cov = int((out[gene_cols].abs().sum(axis=1) > 0).sum())
    print(f"[gene] added {len(gene_cols)} {prefix}* columns (agg={agg}); "
          f"{n_cov:,}/{len(out):,} pixels carry non-zero expression")
    return out, gene_cols


def pixel_gene_features_spatial(
    sdata,
    pixels_df: pd.DataFrame,
    pixel_xy: pd.DataFrame,
    gene_table: str,
    gene_subset: Optional[Sequence[str]] = None,
    agg: str = "mean",
    prefix: str = "GENE__",
) -> Tuple[pd.DataFrame, List[str]]:
    """Aggregate per-cell gene expression onto DESI pixels by position.

    Each row of ``gene_table`` belongs to a cell shape (spatialdata region_key +
    instance_key). Per sample, the cells of that sample's region are put into
    the shared coordinate system and assigned to the pixel that contains them
    (nearest pixel centre within 0.75 pixel: an approximation, not exact polygon
    containment). A pixel's value is the mean (or sum) over assigned cells;
    pixels without cells are NA, and QC__n_cells records actual assigned cells.

    ``pixel_xy``: DataFrame indexed like ``pixels_df`` with x, y in the sample's
    own coordinate system (the one the cell shapes are registered to).

    Matching by position avoids two traps: gene tables whose row names repeat
    across sections, and cell-type shapes that list the same cells in a
    different order from the gene shapes.
    """
    from scipy import sparse
    from scipy.spatial import cKDTree

    ad = sdata.tables[gene_table]
    attrs = ad.uns.get("spatialdata_attrs", {}) or {}
    rk, ik = attrs.get("region_key"), attrs.get("instance_key")
    regions = attrs.get("region")
    regions = [regions] if isinstance(regions, str) else list(regions or [])
    if rk not in ad.obs.columns or ik not in ad.obs.columns or not regions:
        print(f"[gene] '{gene_table}' has no region/instance annotation - cannot place cells; skipping genes")
        return pixels_df, []

    var_names = [str(v) for v in ad.var_names]
    if gene_subset:
        missing = [g for g in gene_subset if str(g) not in var_names]
        if missing:
            print(f"[gene] requested genes not present in table: {missing}")
        cols_idx = [var_names.index(str(g)) for g in gene_subset if str(g) in var_names]
    else:
        cols_idx = list(range(len(var_names)))
    if not cols_idx:
        print("[gene] no usable genes after subsetting - skipping")
        return pixels_df, []
    if agg not in ("mean", "sum"):
        raise ValueError(f"gene agg must be 'mean' or 'sum', got {agg!r}")
    names = [f"{prefix}{var_names[i]}" for i in cols_idx]

    X = ad.X
    X = X.tocsr() if sparse.issparse(X) else sparse.csr_matrix(np.asarray(X, dtype=float))
    X = X[:, cols_idx]
    reg_all = ad.obs[rk].astype(str).to_numpy()

    out = pd.DataFrame(np.nan, index=pixels_df.index, columns=names)
    qc = pd.DataFrame(np.nan, index=pixels_df.index, columns=["QC__n_cells", "QC__gene_sum"])
    for sample in pixels_df["sample"].unique():
        cand = [r for r in regions if str(r).startswith(str(sample)) and r in sdata.shapes]
        if not cand:
            print(f"[gene] {sample}: no gene cell region for this sample - left at 0")
            continue
        region = sorted(cand, key=len)[0]
        rows = np.where(reg_all == region)[0]
        shp = sdata.shapes[region]
        inst = ad.obs[ik].to_numpy()[rows]
        pos = pd.Index(shp.index).get_indexer(inst)
        if (pos < 0).any():
            pos = pd.Index(shp.index.astype(str)).get_indexer(inst.astype(str))
        ok = pos >= 0
        geom = shp.geometry.iloc[pos[ok]]
        cxy = np.c_[geom.centroid.x.to_numpy(float), geom.centroid.y.to_numpy(float)]
        m, cs = grid_affine_to_cs(sdata, region, prefer_cs=str(sample))
        cxy = np.c_[cxy, np.ones(len(cxy))] @ m.T
        pid = pixels_df.index[pixels_df["sample"] == sample]
        pxy = pixel_xy.reindex(pid)[["x", "y"]].to_numpy(float)
        good = np.isfinite(pxy).all(axis=1)
        pid, pxy = pid[good], pxy[good]
        if len(pxy) < 2 or not len(cxy):
            continue
        sp = _median_spacing(pxy)
        d, j = cKDTree(pxy).query(cxy[:, :2])
        inside = d <= 0.75 * sp
        cell_rows = rows[ok][inside]
        A = sparse.csr_matrix((np.ones(inside.sum()), (j[inside], np.arange(inside.sum()))),
                              shape=(len(pid), inside.sum()))
        S = (A @ X[cell_rows]).toarray()
        n = np.asarray(A.sum(axis=1)).ravel()
        V = S / np.maximum(n, 1)[:, None] if agg == "mean" else S
        V[n == 0] = np.nan
        out.loc[pid, names] = V
        qc.loc[pid, "QC__n_cells"] = n
        qc.loc[pid, "QC__gene_sum"] = S.sum(axis=1)
        print(f"[gene] {sample}: {inside.sum():,}/{len(rows):,} cells of '{region}' placed in "
              f"{int((n > 0).sum()):,}/{len(pid):,} pixels (median {np.median(n[n > 0]) if (n > 0).any() else 0:.0f} cells per pixel)")
    res = pixels_df.join(out).join(qc)
    print(f"[gene] added {len(names)} {prefix}* columns (agg={agg}, every cell in its containing pixel)")
    return res, names


# ----------------------------
# Merge acquisitions on a shared pixel lattice
# ----------------------------

def grid_affine_to_cs(sdata, grid_name: str, prefer_cs: Optional[str] = None):
    """3x3 affine taking a grid's raw x/y into a shared coordinate system.

    Require the requested common coordinate system, or an unambiguous single
    registered system. Never silently switch acquisitions to different systems.
    Returns (matrix, cs_name). Coordinate units still require acquisition QC.
    """
    from spatialdata.transformations import get_transformation
    tr = get_transformation(sdata.shapes[grid_name], get_all=True) or {}
    if not tr:
        raise ValueError(f"{grid_name}: no registered coordinate system")
    if prefer_cs is not None:
        if prefer_cs not in tr:
            raise ValueError(f"{grid_name}: requested common coordinate system {prefer_cs!r} is absent; available: {list(tr)}")
        cs = prefer_cs
    elif len(tr) == 1:
        cs = next(iter(tr))
    else:
        raise ValueError(f"{grid_name}: select one explicit common coordinate system from {list(tr)}")
    m = np.asarray(tr[cs].to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y")), float)
    return m, cs


def _median_spacing(xy: np.ndarray) -> float:
    from scipy.spatial import cKDTree
    if len(xy) < 2:
        return 1.0
    return float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1]))


def _lattice_index(df: pd.DataFrame) -> Tuple[np.ndarray, np.ndarray]:
    """Integer lattice indices of a section's pixels from its own raw grid x/y (axis-aligned there)."""
    xy = df[["x", "y"]].to_numpy(float)
    step = _median_spacing(xy)
    if not np.isfinite(step) or step <= 0:
        step = 1.0
    return (np.rint((xy[:, 0] - xy[:, 0].min()) / step).astype(int),
            np.rint((xy[:, 1] - xy[:, 1].min()) / step).astype(int))


def merge_shift_check(ix: np.ndarray, iy: np.ndarray, a: np.ndarray, b: np.ndarray, max_shift: int = 3) -> dict:
    """Displacement of footprint b relative to footprint a on one lattice (best Jaccard overlap).

    a, b: boolean per pixel (e.g. "any signal" in each acquisition). With good registration the
    overlap peaks at (0, 0); otherwise (dx, dy) estimates how far b sits from a, in pixels.
    """
    a = np.asarray(a, bool); b = np.asarray(b, bool)
    out = {"shift_dx_px": np.nan, "shift_dy_px": np.nan, "overlap_at_zero": np.nan, "overlap_best": np.nan}
    if not a.any() or not b.any():
        return out
    pa = set(zip(ix[a].tolist(), iy[a].tolist()))
    pb = list(zip(ix[b].tolist(), iy[b].tolist()))
    best = (-1.0, 0, 0)
    for dx in range(-max_shift, max_shift + 1):
        for dy in range(-max_shift, max_shift + 1):
            sb = {(x + dx, y + dy) for x, y in pb}
            j = len(pa & sb) / len(pa | sb)
            if dx == 0 and dy == 0:
                out["overlap_at_zero"] = j
            # ties go to the smaller shift, so a flat optimum reports (0, 0)
            if j > best[0] + 1e-12 or (abs(j - best[0]) <= 1e-12 and abs(dx) + abs(dy) < abs(best[1]) + abs(best[2])):
                best = (j, dx, dy)
    # moving b by (dx, dy) aligns it, so b sits at (-dx, -dy) from a (0 + 0 keeps a plain zero)
    out.update(shift_dx_px=0 - best[1], shift_dy_px=0 - best[2], overlap_best=best[0])
    return out


def merge_pixel_tables(
    tables: Sequence[Tuple[str, pd.DataFrame]],
    join: str = "inner",
    decimals: int = 3,
    allow_raw_lattice: bool = False,
    qc: Optional[list] = None,
) -> pd.DataFrame:
    """Merge pixel tables from separate acquisitions of one tissue (e.g. DESI neg + pos).

    The first entry is the primary: its pixel_id index, obs_name, Pixel_num and x/y
    survive, and later tables contribute only their measurement columns.

    When every table carries ``_xt``/``_yt`` (pixel centres in a coordinate system
    shared by all acquisitions - see grid_affine_to_cs) the match is spatial, per
    sample: a secondary acquisition at the same or finer resolution is averaged
    into the primary pixel that contains each of its pixel centres (nearest primary
    centre, within 0.75 primary pixel); a coarser one gives each primary pixel the
    value of the nearest secondary pixel (within 0.75 secondary pixel). Acquisitions
    rarely share a lattice - different pixel size, origin or rotation - so this is
    the default whenever coordinates are available.

    Without shared coordinates, fail unless the caller explicitly confirms a
    shared raw lattice with allow_raw_lattice=True (exploratory legacy mode).

    join is "inner" (keep pixels present in every acquisition) or "left" (keep
    all primary pixels, NaN elsewhere).

    qc: optional list; one dict per sample and secondary acquisition is appended with the
    matched coverage both ways, pixels averaged per primary pixel, the centre offset of the
    matches (lattice phase, not a landmark registration error) and the best integer shift of
    the secondary's signal footprint against the primary's (see merge_shift_check).
    """
    if not tables:
        raise ValueError("merge_pixel_tables: no tables given")
    if join not in ("inner", "left"):
        raise ValueError(f"join must be 'inner' or 'left', got {join!r}")

    meta_cols = {"x", "y", "sample", "obs_name", "Pixel_num", "pixel_id", "_xt", "_yt"}
    spatial = all({"_xt", "_yt"} <= set(df.columns) for _, df in tables)
    if not spatial and not allow_raw_lattice:
        raise ValueError("Acquisition merging requires registered shared coordinates; raw x/y equality does not establish alignment")
    if spatial:
        from scipy.spatial import cKDTree
        prim_name, prim = tables[0]
        out = prim.copy()
        n_prim_vals = len([c for c in out.columns if c not in meta_cols])
        print(f"[merge] primary '{prim_name}': {len(out):,} pixels, {n_prim_vals} measurement columns "
              f"(spatial match in the shared coordinate system)")
        for name, df in tables[1:]:
            val_cols = [c for c in df.columns if c not in meta_cols]
            clash = [c for c in val_cols if c in out.columns]
            other = df.rename(columns={c: f"{c}__{name}" for c in clash})
            if clash:
                print(f"[merge] '{name}': {len(clash)} clashing column names suffixed with __{name}")
            val_cols = [f"{c}__{name}" if c in clash else c for c in val_cols]
            pieces = []
            for s in out["sample"].unique():
                P = out[out["sample"] == s]
                S = other[other["sample"] == s]
                if P.empty or S.empty:
                    continue
                pxy = P[["_xt", "_yt"]].to_numpy(float)
                sxy = S[["_xt", "_yt"]].to_numpy(float)
                sp_p, sp_s = _median_spacing(pxy), _median_spacing(sxy)
                if sp_s <= 1.05 * sp_p:
                    d, i = cKDTree(pxy).query(sxy)
                    ok = d <= 0.75 * sp_p
                    vals = S.loc[ok, val_cols].copy()
                    vals.index = P.index[i[ok]]
                    agg = vals.groupby(level=0).mean()
                    per = np.bincount(i[ok], minlength=len(P))
                    how = f"{per[per > 0].mean():.1f} {name} pixels averaged per pixel"
                    sec_matched, prim_covered = float(ok.mean()), float((per > 0).mean())
                    per_pixel = float(per[per > 0].mean()) if (per > 0).any() else np.nan
                    offset = d[ok] / sp_p
                else:
                    d, i = cKDTree(sxy).query(pxy)
                    ok = d <= 0.75 * sp_s
                    agg = S.iloc[i[ok]][val_cols].copy()
                    agg.index = P.index[ok]
                    how = f"nearest {name} pixel"
                    prim_covered = float(ok.mean())
                    sec_matched = float(len(np.unique(i[ok])) / len(S)) if len(S) else np.nan
                    per_pixel, offset = np.nan, d[ok] / sp_s
                if qc is not None:
                    pvals = [c for c in P.columns if c not in meta_cols]
                    a = (P[pvals].fillna(0).to_numpy(float) > 0).any(axis=1) if pvals else np.zeros(len(P), bool)
                    b = np.zeros(len(P), bool)
                    if len(agg):
                        hit = (agg[val_cols].fillna(0).to_numpy(float) > 0).any(axis=1)
                        b[P.index.get_indexer(agg.index[hit])] = True
                    ix, iy = _lattice_index(P)
                    qc.append({"sample": s, "acquisition": name, "primary_pixels": int(len(P)),
                               "acquisition_pixels": int(len(S)), "pitch_ratio": float(sp_s / sp_p),
                               "acquisition_matched_fraction": sec_matched,
                               "primary_covered_fraction": prim_covered,
                               "pixels_per_primary_pixel": per_pixel,
                               "centre_offset_median_px": float(np.median(offset)) if len(offset) else np.nan,
                               "centre_offset_p95_px": float(np.quantile(offset, 0.95)) if len(offset) else np.nan,
                               **merge_shift_check(ix, iy, a, b)})
                pieces.append(agg)
                print(f"[merge] '{name}' {s}: pixel spacing primary {sp_p:.1f} vs {name} {sp_s:.1f} "
                      f"(shared units); {len(agg):,}/{len(P):,} primary pixels matched, {how}")
            agg_all = pd.concat(pieces) if pieces else pd.DataFrame(columns=val_cols)
            before = len(out)
            out = out.join(agg_all, how=join)
            print(f"[merge] '{name}': {len(df):,} pixels, {len(val_cols)} measurement columns "
                  f"-> {join} join {before:,} -> {len(out):,}")
        out = out.drop(columns=["_xt", "_yt"])
        out.index.name = "pixel_id"
        if out.empty:
            raise ValueError("merge_pixel_tables produced an empty table - the acquisitions do not overlap "
                             "in the shared coordinate system.")
        return out

    print("[merge] WARNING: no shared coordinates - joining on raw grid x/y, which is only right if the "
          "acquisitions share one pixel lattice")

    prim_name, prim = tables[0]
    out = prim.reset_index()
    out["_kx"] = out["x"].astype(float).round(decimals)
    out["_ky"] = out["y"].astype(float).round(decimals)
    n_prim_vals = len([c for c in out.columns if c not in meta_cols and not c.startswith("_k")])
    print(f"[merge] primary '{prim_name}': {len(out):,} pixels, {n_prim_vals} measurement columns")

    for name, df in tables[1:]:
        other = df.reset_index()
        other["_kx"] = other["x"].astype(float).round(decimals)
        other["_ky"] = other["y"].astype(float).round(decimals)
        val_cols = [c for c in other.columns if c not in meta_cols and not c.startswith("_k")]

        clash = [c for c in val_cols if c in out.columns]
        if clash:
            ren = {c: f"{c}__{name}" for c in clash}
            other = other.rename(columns=ren)
            val_cols = [ren.get(c, c) for c in val_cols]
            print(f"[merge] '{name}': {len(clash)} clashing column names suffixed with __{name}")

        keep = other[["sample", "_kx", "_ky"] + val_cols].drop_duplicates(["sample", "_kx", "_ky"])
        before = len(out)
        out = out.merge(keep, on=["sample", "_kx", "_ky"], how=join)
        print(f"[merge] '{name}': {len(df):,} pixels, {len(val_cols)} measurement columns "
              f"-> {join} join {before:,} -> {len(out):,}")

    out = out.drop(columns=["_kx", "_ky"]).set_index("pixel_id")
    if out.empty:
        raise ValueError(
            "merge_pixel_tables produced an empty table - the acquisitions share no pixel "
            "coordinates. Check they are in the same coordinate system and on the same lattice."
        )
    return out
