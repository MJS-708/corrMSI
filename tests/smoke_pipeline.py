"""End-to-end smoke test on a tiny, deliberately shuffled real SpatialData store."""
from pathlib import Path
import json
import sys
import os
os.environ.pop('NUMBA_DISABLE_JIT',None)
ROOT=Path(__file__).resolve().parents[1]
BASE=Path(os.environ.get('CORRMSI_TEST_OUTPUT',str(ROOT/'.test-output')))/'pipeline'
BASE.mkdir(parents=True,exist_ok=True)
cache_dir=BASE/'numba_cache'
cache_dir.mkdir(exist_ok=True)
os.environ['NUMBA_CACHE_DIR']=str(cache_dir)
import faulthandler
faulthandler.dump_traceback_later(45,repeat=True)
print('Starting small SpatialData pipeline integration test',flush=True)
import numpy as np
import pandas as pd
import geopandas as gpd
import anndata as ad
import spatialdata as sd
print('Imported SpatialData',flush=True)
from spatialdata.models import ShapesModel,TableModel
from shapely.geometry import Point
import yaml

STAGE=ROOT/'corrmsi'
sys.path.insert(0,str(STAGE))
from run_desi_from_config import run_from_yaml

fixture=BASE/'small_pipeline_fixture'
fixture.mkdir(exist_ok=True)
shapes={};obs=[];values=[];mask=[]
for sample in ['A','B']:
    grid=sample+'_DESI_grid'
    xy=np.stack(np.meshgrid(np.arange(4),np.arange(4)),axis=-1).reshape(-1,2)
    geo=gpd.GeoDataFrame(geometry=[Point(float(x),float(y)) for x,y in xy],index=range(16))
    geo['radius']=.4
    shapes[grid]=ShapesModel.parse(geo)
    for i,(x,y) in enumerate(xy):
        name=f'{sample}_p{i}'
        obs.append({'name':name,'region':grid,'instance':i})
        values.append([float(i+1+(2 if sample=='B' else 0)),float(17-i)])
        mask.append({'sample':sample,'obs_name':name,'include':int(x<3)})
obs=pd.DataFrame(obs).set_index('name');obs['region']=obs.region.astype('category')
adata=ad.AnnData(np.array(values),obs=obs,var=pd.DataFrame(index=['mediatorA','mediatorB']))
# Reverse the table order to verify region+instance mapping rather than positional slicing.
adata=adata[np.arange(len(adata))[::-1]].copy()
adata=TableModel.parse(adata,region=list(shapes),region_key='region',instance_key='instance')
store=fixture/'tiny.zarr'
if not store.exists():sd.SpatialData(shapes=shapes,tables={'DESI_test_obs':adata}).write(store)
pd.DataFrame(mask).to_csv(fixture/'mask.csv',index=False)
out=fixture/'run_v1'
if out.exists():
    # Each verification gets a new output directory; never overwrite a prior run.
    i=2
    while (fixture/f'run_v{i}').exists():i+=1
    out=fixture/f'run_v{i}'
config={'io':{'zarr_path':str(store),'out_dir':str(out)},
  'detect':{'grid_suffix_candidates':['_DESI_grid'],'desi_table_regex':['^DESI_test_obs$']},
  'roi':{'join_roi':False,'write_pixel_table':True},'cell':{'enabled':False},'genes':{'enabled':False},
  'analysis':{'require_tissue_mask':True,'mask_path':str(fixture/'mask.csv'),'mask_source':'synthetic geometry x<3; integration fixture only'},
  'weights':{'type':'knn','knn_k':2},
  'moran':{'enabled':True,'seed':12,'permutations':{'enabled':True,'n':19},'combine':{'enabled':False},
    'outputs':{'global':{'univariate':True,'bivariate_desi_desi':True,'bivariate_desi_cell':False,'bivariate_desi_roi':False},
      'local':{'enabled':True,'p_source':'p_sim','write_pixel_maps':True,
          'bivariate_desi_desi':{'enabled':True},'bivariate_desi_roi':{'enabled':False}}}},
  'spearman':{'enabled':True,'sample_sets':{'mode':'each'}},'pearson':{'enabled':True,'sample_sets':{'mode':'each'}}}
cp=fixture/'config.yaml';cp.write_text(yaml.safe_dump(config),encoding='utf-8')
run_from_yaml(str(cp))
pix=pd.read_csv(out/'pixels_with_annotation_combined.csv')
assert len(pix)==24,len(pix)
assert pix.groupby('sample').size().to_dict()=={'A':12,'B':12}
for s,g in pix.groupby('sample'):
    # Input shuffled, output still aligns the correct mediator to its original centre.
    expected=1+g.x+4*g.y+(2 if s=='B' else 0)
    np.testing.assert_allclose(g.mediatorA,expected)
for file in ['moran_univariate_per_sample.csv','moran_bivariate_desi_vs_desi_per_sample.csv',
             'local_moran_univariate_summary.csv','spatial_pattern_metrics.csv']:
    d=pd.read_csv(out/file)
    ncol='n_pixels' if 'n_pixels' in d else 'n'
    assert (d[ncol]==12).all(),(file,d[ncol].to_list())
assert pd.read_csv(out/'spearman_desi_vs_desi.csv').p.isna().all()
assert pd.read_csv(out/'pearson_desi_vs_desi.csv').p.isna().all()
manifest=json.loads((out/'run_manifest.json').read_text())
assert manifest['mask']['n_included']==24
assert manifest['settings']['permutations']==19
assert manifest['settings']['seed']==12
assert len(manifest['code_sha256'])==3
maps=list((out/'local_bv').rglob('local_bv__*.csv'))
assert len(maps)==2
for file in maps:
    d=pd.read_csv(file);assert len(d)==12;assert d.inference_available.all()
try:
    run_from_yaml(str(cp))
except ValueError as e:
    assert 'not empty' in str(e)
else:raise AssertionError('Existing output protection failed')
(BASE/'small_pipeline_validation.json').write_text(json.dumps({'passed':True,
    'input_pixels':32,'masked_pixels':24,'samples':2,'shuffled_instance_mapping':True,
    'same_mask_global_local_and_csv':True,'existing_outputs_protected':True,'local_maps':len(maps),
    'output':str(out),'scope':'tiny synthetic real SpatialData fixture; not a production zarr rerun'},indent=2),encoding='utf-8')
print('PASS: tiny end-to-end pipeline, consistent masks, mapping, provenance and output protection',flush=True)
faulthandler.cancel_dump_traceback_later()
