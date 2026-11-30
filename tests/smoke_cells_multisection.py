"""End-to-end check of the cell step on a tiny two-section SpatialData store.

Mimics a multi-section zarr layout: one cell-type table for both sections whose row names restart
at 0 in each section, and each section in its own coordinate system at its own scale.
Every cell must be counted in the pixel it sits in, in its own section.
"""
from pathlib import Path
import os
import sys
os.environ.pop('NUMBA_DISABLE_JIT', None)
ROOT = Path(__file__).resolve().parents[1]
BASE = Path(os.environ.get('CORRMSI_TEST_OUTPUT', str(ROOT / '.test-output'))) / 'cells_multisection'
BASE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault('NUMBA_CACHE_DIR', str(BASE / 'numba_cache'))
print('Starting two-section cell integration test', flush=True)
import numpy as np
import pandas as pd
import geopandas as gpd
import anndata as ad
import spatialdata as sd
from spatialdata.models import ShapesModel, TableModel
from spatialdata.transformations import Affine, Identity
from shapely.geometry import Point
import yaml

sys.path.insert(0, str(ROOT / 'corrmsi'))
from run_desi_from_config import run_from_yaml

# Section A: grid scale 10 CS units per pixel; section B: scale 20 plus an offset.
AFFINE = {'A': np.array([[10., 0, 0], [0, 10., 0], [0, 0, 1]]),
          'B': np.array([[20., 0, 5], [0, 20., 7], [0, 0, 1]])}
# Cells in CS units: (x, y, type). Each sits within ~0.1 pixel of a pixel centre.
CELLS = {'A': [(10.5, 0.2, 'mac'), (9.6, -0.3, 'mac'), (30.4, 29.8, 'epi'), (0.3, 0.1, 'undefined')],
         'B': [(45.6, 27.3, 'epi'), (44.4, 26.8, 'fib'), (5.5, 66.6, 'mac')]}
EXPECTED = {('A', 1, 0): {'mac': 2}, ('A', 3, 3): {'epi': 1},
            ('B', 2, 1): {'epi': 1, 'fib': 1}, ('B', 0, 3): {'mac': 1}}

fixture = BASE / 'fixture'
fixture.mkdir(exist_ok=True)
store = fixture / 'two_sections.zarr'
if not store.exists():
    shapes, desi_obs, desi_x, ct_rows = {}, [], [], []
    for s in ['B', 'A']:   # B first: table order must not stand in for identity
        A = AFFINE[s]
        tr = Affine(A, input_axes=('x', 'y'), output_axes=('x', 'y'))
        xy = np.stack(np.meshgrid(np.arange(4), np.arange(4)), axis=-1).reshape(-1, 2)
        grid = gpd.GeoDataFrame(geometry=[Point(float(x), float(y)) for x, y in xy], index=range(16))
        grid['radius'] = .4
        shapes[f'{s}_DESI_grid'] = ShapesModel.parse(grid, transformations={s: tr})
        for i, (x, y) in enumerate(xy):
            desi_obs.append({'name': f'{s}_p{i}', 'region': f'{s}_DESI_grid', 'instance': i})
            desi_x.append([float(i + 1), float(17 - i)])
        cells = gpd.GeoDataFrame(geometry=[Point(cx, cy) for cx, cy, _ in CELLS[s]],
                                 index=range(len(CELLS[s])))
        cells['radius'] = 1.
        shapes[f'{s}_cell_types_cells'] = ShapesModel.parse(cells, transformations={s: Identity()})
        for i, (_, _, t) in enumerate(CELLS[s]):
            ct_rows.append({'name': str(i), 'Cell.type': t, 'Area': float(np.pi),
                            'region_key': f'{s}_cell_types_cells', 'Index': i})
    dobs = pd.DataFrame(desi_obs).set_index('name')
    dobs['region'] = dobs['region'].astype('category')
    desi = TableModel.parse(ad.AnnData(np.array(desi_x), obs=dobs,
                                       var=pd.DataFrame(index=['mediatorA', 'mediatorB'])),
                            region=[k for k in shapes if k.endswith('_DESI_grid')],
                            region_key='region', instance_key='instance')
    cobs = pd.DataFrame(ct_rows).set_index('name')     # row names repeat: 0.. in each section
    cobs.index.name = None
    cobs['region_key'] = cobs['region_key'].astype('category')
    ctab = ad.AnnData(np.zeros((len(cobs), 0)), obs=cobs)
    ctab = TableModel.parse(ctab, region=[k for k in shapes if k.endswith('_cell_types_cells')],
                            region_key='region_key', instance_key='Index')
    sd.SpatialData(shapes=shapes, tables={'DESI_test_obs': desi, 'cell_types': ctab}).write(store)

i = 1
while (fixture / f'run_v{i}').exists():
    i += 1
out = fixture / f'run_v{i}'
config = {
    'io': {'zarr_path': str(store), 'out_dir': str(out)},
    'detect': {'grid_suffix_candidates': ['_DESI_grid'], 'desi_table_regex': ['^DESI_test_obs$']},
    'roi': {'join_roi': False, 'write_pixel_table': True},
    'cell': {'enabled': True, 'coordinate_system': '{sample}', 'mode': 'spatialdata',
             'crop_pixels_to_cell_extent': False, 'shapes': {'name_regex': 'cell_types_cells$'},
             'rm_cell_types': ['undefined'],
             'radius_assignment': {'enabled': True, 'cell_radius_scalar': 3, 'pixel_feature_mode': 'counts',
                                   'feature_assignment': 'centroid', 'prefix': 'CELL__',
                                   'halo': {'enabled': True, 'radius': 1, 'decay': 'gaussian', 'suffix': '_halo'}},
             'table': {'type_col_candidates': ['Cell.type'], 'area_col_candidates': ['Area']}},
    'genes': {'enabled': False},
    'analysis': {'require_tissue_mask': False},
    'moran': {'enabled': False},
    'spearman': {'enabled': False}, 'pearson': {'enabled': False},
}
cp = fixture / f'config_v{i}.yaml'
cp.write_text(yaml.safe_dump(config), encoding='utf-8')
run_from_yaml(str(cp))

pix = pd.read_csv(out / 'pixels_with_annotation_combined.csv')
cell_cols = sorted(c for c in pix if c.startswith('CELL__') and not c.endswith('_halo'))
assert cell_cols == ['CELL__epi', 'CELL__fib', 'CELL__mac'], cell_cols   # undefined dropped
for (s, x, y), want in EXPECTED.items():
    row = pix[(pix['sample'] == s) & np.isclose(pix['x'], x + .0) & np.isclose(pix['y'], y + .0)]
    if not len(row):   # pixel x/y may be written as centres at +0.5
        row = pix[(pix['sample'] == s) & np.isclose(pix['x'], x + .5) & np.isclose(pix['y'], y + .5)]
    assert len(row) == 1, (s, x, y, len(row))
    got = {c[6:]: int(row[c].iloc[0]) for c in cell_cols if row[c].iloc[0] > 0}
    assert got == want, ((s, x, y), got, want)
    for t in want:
        assert np.isclose(row[f'CELL__{t}_halo'].iloc[0], 1.0), ((s, x, y), t)
totals = {s: int(g[cell_cols].sum().sum()) for s, g in pix.groupby('sample')}
assert totals == {'A': 3, 'B': 3}, totals
meta = pd.read_csv(out / 'cell_meta.csv')
assert meta.groupby('sample')['cell_type'].apply(sorted).to_dict() == {
    'A': ['epi', 'mac', 'mac'], 'B': ['epi', 'fib', 'mac']}
print('PASS: two sections, repeated cell row names, per-section coordinate systems, '
      'cells counted in their own pixels', flush=True)
