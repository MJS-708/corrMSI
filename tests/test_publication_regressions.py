"""Focused regressions against the actual staged functions, plus small real ESDA tests.

The AST loader avoids importing the large SpatialData stack for isolated functions;
it does not replace their function bodies. A full zarr pipeline rerun is separate.
"""
import ast
from pathlib import Path
import sys
import tempfile
import unittest
from types import SimpleNamespace
import typing
import logging
import itertools
import hashlib
import pickle
import re
import warnings
import time
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr, norm, chi2
from sklearn.neighbors import KDTree
import shapely
from shapely.geometry import Point, Polygon, MultiPolygon

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'corrmsi'))
from publication_utils import (apply_analysis_mask, local_p_values, permutation_count,
    stable_seed, numpy_random_seed, cell_join_keys, spatial_pattern_metrics, write_run_manifest)
from publication_utils import validate_output_directory, validate_mask_configuration, cell_feature_links
from biological_summary import aggregate_biological, biological_contrasts, validate_metadata


def helpers():
    source=ast.parse((ROOT/'corrmsi'/'desi_spatial_helpers.py').read_text(encoding='utf-8-sig'))
    nodes=[ast.ImportFrom(module='__future__',names=[ast.alias(name='annotations')],level=0)]
    nodes += [n for n in source.body if isinstance(n,ast.FunctionDef)]
    module=ast.fix_missing_locations(ast.Module(body=nodes,type_ignores=[]))
    env={**globals(),**vars(typing),'_WEIGHTS_CACHE':{},'_HAS_STATSMODELS':False,
         '_log':logging.getLogger('corrMSI-regression')}
    exec(compile(module,str(ROOT/'corrmsi'/'desi_spatial_helpers.py'),'exec'),env)
    return env


class IdentityGeometryTests(unittest.TestCase):
    def setUp(self):
        self.h=helpers()

    def test_cell_indices_are_sample_local(self):
        px=pd.DataFrame({'sample':['A','B']},index=['A__p','B__p'])
        links=pd.DataFrame({'sample':['A','B'],'cell_idx':[0,0],'pixel_id':px.index})
        cm=pd.DataFrame({'sample':['A','B'],'cell_idx':[0,0],'cell_type':['mac','epi']})
        out,_=self.h['pixel_celltype_features'](px,links,cm,mode='counts')
        self.assertEqual(out.loc['A__p','CELL__epi'],0)
        self.assertEqual(out.loc['B__p','CELL__mac'],0)
        self.assertEqual(out.loc['B__p','CELL__epi'],1)

    def test_small_cells_not_dropped_from_cell_features(self):
        cells=pd.DataFrame({'sample':['A','A'],'cell_idx':[0,1],
                            'cell_type':['small','large'],'pixel_id':['A__p','A__p']})
        radius=pd.DataFrame({'sample':['A'],'cell_idx':[1],'pixel_id':['A__p']})
        links=cell_feature_links(radius,cells,'centroid')
        px=pd.DataFrame({'sample':['A']},index=['A__p'])
        out,_=self.h['pixel_celltype_features'](px,links,cells,mode='counts')
        self.assertEqual(out.loc['A__p','CELL__small'],1)
        self.assertEqual(out.loc['A__p','CELL__large'],1)

    def test_ambiguous_cell_ids_fail(self):
        with self.assertRaises(ValueError):
            cell_join_keys(pd.DataFrame({'cell_idx':[0]}),pd.DataFrame({'cell_idx':[0,0],'sample':['A','B']}))

    def test_legacy_gene_mapper_does_not_cross_samples(self):
        px=pd.DataFrame({'sample':['A','B']},index=['A__p','B__p'])
        links=pd.DataFrame({'sample':['A','B'],'cell_idx':[0,0],'pixel_id':px.index})
        cm=pd.DataFrame({'sample':['A','B'],'cell_idx':[0,0],'cell_id':['A__c','B__c']})
        genes=SimpleNamespace(obs_names=pd.Index(['A__c','B__c']),var_names=pd.Index(['G']),X=np.array([[1.],[99.]]))
        out,_=self.h['pixel_gene_features'](px,links,cm,genes)
        self.assertEqual(out.loc['B__p','GENE__G'],99.)

    def test_holes_and_disconnected_rois_survive(self):
        hole=Polygon([(0,0),(10,0),(10,10),(0,10)],holes=[[(2,2),(8,2),(8,8),(2,8)]])
        multi=MultiPolygon([Point(0,0).buffer(1),Point(10,10).buffer(2)])
        for geom in [hole,multi]:
            out=self.h['_geom_to_polygon'](geom)
            self.assertAlmostEqual(out.area,geom.area)
            self.assertTrue(out.equals(geom))

    def test_nearest_edge_not_nearest_centroid(self):
        px=pd.DataFrame({'sample':['A'],'x':[0.],'y':[0.],'CELL__T':[0]},index=['p'])
        cells=pd.DataFrame({'sample':['A','A'],'cell_type':['T','T'],'cell_x':[2.,4.],
                            'cell_y':[0.,0.],'cell_radius':[.1,3.5]})
        out=self.h['add_cell_halo_columns'](px,cells,['CELL__T'],halo_radius=1.)
        self.assertAlmostEqual(out.loc['p','CELL__T_halo'],.5)

    def test_halo_starts_at_true_cell_radius_not_scaled_radius(self):
        # true radius 1 -> boundary 1 unit from the pixel -> linear halo of 2 gives 0.5;
        # the scaled radius (3) would put the pixel inside the cell (1.0)
        px=pd.DataFrame({'sample':['A'],'x':[0.],'y':[0.],'CELL__T':[0]},index=['p'])
        cells=pd.DataFrame({'sample':['A'],'cell_type':['T'],'cell_x':[2.],'cell_y':[0.],
                            'cell_radius':[1.],'effective_radius':[3.]})
        out=self.h['add_cell_halo_columns'](px,cells,['CELL__T'],halo_radius=2.,decay='linear')
        self.assertAlmostEqual(out.loc['p','CELL__T_halo'],.5)

    def test_spacing_queries_the_full_grid(self):
        xy=np.stack(np.meshgrid(np.arange(150),np.arange(150)),axis=-1).reshape(-1,2)
        self.assertAlmostEqual(self.h['_estimate_distance_threshold'](xy,sample_size=100),1.01)

    def test_qc_requires_the_selected_acquisition(self):
        sd=SimpleNamespace(shapes={'S1_grid_neg':None,'S1_grid_pos':None})
        with self.assertRaises(ValueError):
            self.h['_qc_grid_name'](sd,'S1')
        self.assertEqual(self.h['_qc_grid_name'](sd,'S1','S1_grid_pos'),'S1_grid_pos')

    def test_unregistered_acquisitions_cannot_silently_merge(self):
        table=pd.DataFrame({'sample':['A'],'x':[0.],'y':[0.],'v':[1.]},index=['p'])
        with self.assertRaises(ValueError):self.h['merge_pixel_tables']([('neg',table),('pos',table)])

    def test_merge_qc_reports_coverage_and_footprint_shift(self):
        # 12x12 primary lattice; a finer secondary (half pitch) whose signal footprint is the
        # primary's tissue block shifted by one primary pixel in x: the check must find (1, 0).
        g=np.array([(x,y) for x in range(12) for y in range(12)],float)
        tissue=(g[:,0]>=3)&(g[:,0]<9)&(g[:,1]>=3)&(g[:,1]<9)
        prim=pd.DataFrame({'sample':'A','x':g[:,0],'y':g[:,1],'_xt':g[:,0],'_yt':g[:,1],'neg':tissue*1.},
                          index=[f'p{i}' for i in range(len(g))])
        f=np.array([(x,y) for x in np.arange(0,12,.5) for y in np.arange(0,12,.5)],float)
        ftissue=(f[:,0]>=4)&(f[:,0]<10)&(f[:,1]>=3)&(f[:,1]<9)
        sec=pd.DataFrame({'sample':'A','x':f[:,0]*2,'y':f[:,1]*2,'_xt':f[:,0],'_yt':f[:,1],'pos':ftissue*1.},
                         index=[f's{i}' for i in range(len(f))])
        qc=[]
        out=self.h['merge_pixel_tables']([('neg',prim),('pos',sec)],join='left',qc=qc)
        self.assertEqual(len(out),len(prim)); self.assertEqual(len(qc),1)
        r=qc[0]
        self.assertAlmostEqual(r['pixels_per_primary_pixel'],4.0,delta=0.6)
        self.assertGreater(r['primary_covered_fraction'],0.9)
        self.assertEqual((r['shift_dx_px'],r['shift_dy_px']),(1,0))
        self.assertGreater(r['overlap_best'],r['overlap_at_zero'])
        # registered footprints peak at zero shift
        ix=np.arange(5).repeat(5); iy=np.tile(np.arange(5),5); a=(ix>0)&(iy>0)
        self.assertEqual({k:v for k,v in self.h['merge_shift_check'](ix,iy,a,a).items() if k.startswith('shift')},
                         {'shift_dx_px':0,'shift_dy_px':0})

    def test_gene_zero_panel_cells_are_counted(self):
        # Four pixel centres; two cells in first pixel, one has a zero-count panel.
        from scipy.sparse import csr_matrix
        shapes=pd.DataFrame({'geometry':[Point(0,0),Point(.1,.1)]},index=[10,11])
        # A tiny GeoSeries stand-in exercises actual positional aggregation.
        class GeometrySeries(pd.Series):
            @property
            def _constructor(self):return GeometrySeries
            @property
            def centroid(self):return self
            @property
            def x(self):return pd.Series([p.x for p in self],index=self.index)
            @property
            def y(self):return pd.Series([p.y for p in self],index=self.index)
        class ShapeFrame(pd.DataFrame):
            @property
            def geometry(self):return GeometrySeries(self['geometry'])
        shape=ShapeFrame(shapes)
        ad=SimpleNamespace(uns={'spatialdata_attrs':{'region_key':'region','instance_key':'id','region':['A_cells']}},
            obs=pd.DataFrame({'region':['A_cells','A_cells'],'id':[10,11]}),var_names=pd.Index(['G']),X=csr_matrix([[0.],[4.]]))
        sd=SimpleNamespace(tables={'genes':ad},shapes={'A_cells':shape})
        px=pd.DataFrame({'sample':['A']*4,'x':[0,1,0,1],'y':[0,0,1,1]},index=['p0','p1','p2','p3'])
        self.h['grid_affine_to_cs']=lambda *a,**k:(np.eye(3),'A')
        out,_=self.h['pixel_gene_features_spatial'](sd,px,px[['x','y']],'genes')
        self.assertEqual(out.loc['p0','QC__n_cells'],2)
        self.assertEqual(out.loc['p0','GENE__G'],2.)
        self.assertEqual(out.loc['p1','QC__n_cells'],0)
        self.assertTrue(np.isnan(out.loc['p1','GENE__G']))

    def _two_section_cell_table(self):
        # One table for two sections; row names restart at 0 in each (as in a multi-section zarr),
        # and section B is stored first so position cannot stand in for identity.
        obs=pd.DataFrame({'Cell.type':['epi','epi','epi','mac','mac','mac','fib'],
                          'Area':[1.,1.,1.,9.,9.,9.,4.],
                          'region_key':['B_cells']*3+['A_cells']*4,'Index':[2,0,1,0,1,2,3]},
                         index=['2','0','1','0','1','2','3'])
        return SimpleNamespace(obs=obs,obs_names=obs.index,
            uns={'spatialdata_attrs':{'region_key':'region_key','instance_key':'Index',
                                      'region':['A_cells','B_cells']}})

    def test_cell_types_match_their_own_section(self):
        ad=self._two_section_cell_table()
        shapes_a=pd.DataFrame(index=[0,1,2,3]); shapes_b=pd.DataFrame(index=[0,1,2])
        a=self.h['align_series_to_shapes'](shapes_a,ad,'Cell.type',region='A_cells')
        b=self.h['align_series_to_shapes'](shapes_b,ad,'Cell.type',region='B_cells')
        self.assertEqual(a.tolist(),['mac','mac','mac','fib'])
        self.assertEqual(b.tolist(),['epi','epi','epi'])
        area=self.h['align_series_to_shapes'](shapes_a,ad,'Area',region='A_cells')
        self.assertEqual(area.tolist(),[9.,9.,9.,4.])

    def test_repeated_row_names_without_region_fail(self):
        ad=self._two_section_cell_table()
        with self.assertRaises(ValueError):
            self.h['align_series_to_shapes'](pd.DataFrame(index=[0,1,2]),ad,'Cell.type')

    def test_shapes_missing_from_the_table_fail(self):
        ad=self._two_section_cell_table()
        with self.assertRaises(ValueError):
            self.h['align_series_to_shapes'](pd.DataFrame(index=[0,1,2,7,8]),ad,'Cell.type',region='B_cells')

    def test_cell_step_uses_each_sections_coordinate_system(self):
        # The pipeline reads cell.coordinate_system; "{sample}" (also written unquoted in YAML,
        # which parses as a mapping) must resolve to each section's own coordinate system.
        src=(ROOT/'corrmsi'/'run_desi_from_config.py').read_text(encoding='utf-8-sig')
        self.assertIn('str(cell_coord_system).format(sample=sample)',src)
        self.assertIn('target_coordinate_system=cs_for_sample',src)
        self.assertIn('to_coordinate_system=cs_for_sample',src)
        import yaml
        self.assertEqual(yaml.safe_load('cs: {sample}')['cs'],{'sample':None})
        self.assertIn('list(cell_coord_system) == ["sample"]',src)
        self.assertEqual('{sample}'.format(sample='Treated_male'),'Treated_male')
        self.assertEqual('section_1'.format(sample='section_1'),'section_1')


class PermutationTests(unittest.TestCase):
    def test_disabled_local_inference_is_missing(self):
        obj=SimpleNamespace(Is=np.ones(3),p_sim=np.array([.001,.1,.4]))
        p,source=local_p_values(obj,0)
        self.assertTrue(np.isnan(p).all());self.assertEqual(source,'disabled')
        p,source=local_p_values(obj,999)
        np.testing.assert_allclose(p,[.002,.2,.8])

    def test_invalid_permutation_counts_fail(self):
        for n in [-1,1.5,True,np.inf]:
            with self.assertRaises(ValueError):permutation_count(n)
        self.assertEqual(permutation_count(None),0)

    def test_all_four_calls_pass_zero_and_drop_missing_without_imputation(self):
        h=helpers();calls=[]
        class Spy:
            def __init__(self,y,*args,permutations=999,**kwargs):
                calls.append((permutations,len(y),kwargs))
                self.I=.2;self.Is=np.ones(len(y))*.2;self.q=np.ones(len(y),int)
        h.update(Moran=Spy,Moran_BV=Spy,Moran_Local=Spy,Moran_Local_BV=Spy,
                 build_weights=lambda *a,**k:(None,{'type':'knn','k':2}))
        d=pd.DataFrame({'sample':['A']*5,'x':range(5),'y':0,'a':[1,2,3,4,np.nan],'b':[4,3,2,1,5]})
        for f,args in [('moran_univariate_per_sample',{'value_cols':['a']}),
                       ('moran_bivariate_per_sample',{'pairs':[('a','b')]}),
                       ('local_moran_univariate_summary_per_sample',{'value_cols':['a']}),
                       ('local_moran_bivariate_summary_per_sample',{'pairs':[('a','b')]})]:
            for n in [None,0,19]:
                if n:
                    # Add fake permutation fields only when a spy is asked to run them.
                    def init(self,y,*args,permutations=999,**kwargs):
                        calls.append((permutations,len(y),kwargs));self.I=.2;self.Is=np.ones(len(y))*.2
                        self.q=np.ones(len(y),int);self.p_sim=np.full(len(y),.2) if 'local' in f else .2
                    Spy.__init__=init
                else:
                    def init(self,y,*args,permutations=999,**kwargs):
                        calls.append((permutations,len(y),kwargs));self.I=.2;self.Is=np.ones(len(y))*.2;self.q=np.ones(len(y),int)
                    Spy.__init__=init
                out=h[f](d,permutations=n,**args)
                self.assertEqual(calls[-1][0],n or 0);self.assertEqual(calls[-1][1],4)
                if 'local' in f and not n:self.assertTrue(np.isnan(out.iloc[0].n_sig))

    def test_seed_preserves_callers_rng(self):
        np.random.seed(123);state=np.random.get_state()
        with numpy_random_seed(stable_seed(1,'A')):a=np.random.random(4)
        with numpy_random_seed(stable_seed(1,'A')):b=np.random.random(4)
        np.testing.assert_array_equal(a,b)
        current=np.random.get_state();np.testing.assert_array_equal(state[1],current[1])
        self.assertEqual(state[2],current[2])

    def test_real_esda_seed_and_zero_permutations(self):
        try:
            from esda.moran import Moran,Moran_BV,Moran_Local,Moran_Local_BV
            from libpysal.weights import KNN
        except ImportError:
            self.skipTest('ESDA is not installed in this interpreter')
        h=helpers();h.update(Moran=Moran,Moran_BV=Moran_BV,Moran_Local=Moran_Local,Moran_Local_BV=Moran_Local_BV,KNN=KNN,DistanceBand=None)
        xy=np.stack(np.meshgrid(np.arange(4),np.arange(4)),axis=-1).reshape(-1,2)
        d=pd.DataFrame({'sample':['A']*16,'x':xy[:,0],'y':xy[:,1],
                        'a':np.arange(16.)+.2,'b':np.arange(16.)[::-1]+1})
        for f,args in [('moran_univariate_per_sample',{'value_cols':['a']}),
                       ('moran_bivariate_per_sample',{'pairs':[('a','b')]}),
                       ('local_moran_univariate_summary_per_sample',{'value_cols':['a']}),
                       ('local_moran_bivariate_summary_per_sample',{'pairs':[('a','b')]})]:
            a=h[f](d,wtype='knn',knn_k=2,permutations=19,seed=15,**args)
            b=h[f](d,wtype='knn',knn_k=2,permutations=19,seed=15,**args)
            pd.testing.assert_frame_equal(a,b)
            zero=h[f](d,wtype='knn',knn_k=2,permutations=0,**args)
            if 'local' in f:self.assertTrue(np.isnan(zero.iloc[0].n_sig))
            else:self.assertTrue(np.isnan(zero.iloc[0].p_sim))


class MaskAndPatternTests(unittest.TestCase):
    def test_missing_masks_fail_preflight(self):
        with tempfile.TemporaryDirectory() as td:
            with self.assertRaises(FileNotFoundError):
                validate_mask_configuration(Path(td)/'absent.csv',True,'H&E v1')
            invalid=Path(td)/'invalid.csv';invalid.write_text('sample,include\nA,1\n')
            with self.assertRaises(ValueError):validate_mask_configuration(invalid,True,'H&E v1')

    def test_existing_outputs_are_protected(self):
        with tempfile.TemporaryDirectory() as td:
            validate_output_directory(td)
            (Path(td)/'result.csv').write_text('original')
            with self.assertRaises(ValueError):validate_output_directory(td)
            self.assertEqual((Path(td)/'result.csv').read_text(),'original')

    def test_mask_is_complete_strict_and_sample_preserving(self):
        pixels=pd.DataFrame({'sample':['A','A','B'],'x':[0,1,0]},index=['A__1','A__2','B__1'])
        with tempfile.TemporaryDirectory() as td:
            path=Path(td)/'mask.csv'
            pd.DataFrame({'sample':['A','A','B'],'obs_name':['1','2','1'],'include':[1,0,1]}).to_csv(path,index=False)
            out,ledger,info=apply_analysis_mask(pixels,path,True,'H&E mask v1')
            self.assertEqual(list(out.index),['A__1','B__1']);self.assertEqual(info['n_included'],2)
            self.assertEqual(len(ledger),3)
            path.write_text('pixel_id,include\nA__1,1\n')
            with self.assertRaises(ValueError):apply_analysis_mask(pixels,path,True,'H&E')
            path.write_text('pixel_id,include\nA__1,1\nA__2,1\nB__1,unknown\n')
            with self.assertRaises(ValueError):apply_analysis_mask(pixels,path,True,'H&E')
        with self.assertRaises(ValueError):apply_analysis_mask(pixels,require=True)

    def test_uniform_field_is_broad_not_artificial_quantile_hotspot(self):
        m=spatial_pattern_metrics(np.ones(100))
        self.assertAlmostEqual(m['top_decile_signal_share'],.1)
        self.assertTrue(np.isnan(m['detected_extent']))
        self.assertEqual(m['upper_quantile_fraction_strict_gt'],0.)
        m=spatial_pattern_metrics(np.ones(100),detection_threshold=.5)
        self.assertEqual(m['detected_extent'],1.)


class BiologicalInferenceTests(unittest.TestCase):
    def test_animals_not_lobes_or_pixels(self):
        meta=[];px=[]
        for condition in ['Ctrl','Treated']:
            for i in range(7):
                animal=f'{condition}_{i}'
                for section in range(2):
                    sample=f'{animal}_L{section}'
                    meta.append(dict(sample=sample,bio_id=animal,condition=condition,sex='M' if i<3 else 'F'))
                    for pixel in range(5):px.append(dict(sample=sample,PGE=10+i+(8 if condition=='Treated' else 0)+section+pixel/10))
        sec,bio=aggregate_biological(pd.DataFrame(px),['PGE'],pd.DataFrame(meta),'unpaired')
        self.assertEqual(len(sec),28);self.assertEqual(len(bio),14)
        r=biological_contrasts(bio,['PGE'],'Ctrl','Treated','unpaired',adjust_sex=True).iloc[0]
        self.assertEqual(r.n_reference,7);self.assertEqual(r.n_treatment,7);self.assertEqual(r.df,11)
        self.assertGreater(r.fold,1);self.assertTrue(0<=r.q<=1)

    def test_three_pairs_have_two_df(self):
        meta=[];px=[]
        for i,ratio in enumerate([2,3,4]):
            for condition,mult in [('Ctrl',1),('antiIgE',ratio)]:
                sample=f'P{i}_{condition}'
                meta.append(dict(sample=sample,bio_id=f'P{i}',condition=condition,sex='unknown'))
                px += [dict(sample=sample,PG=10*mult)]*10
        sec,bio=aggregate_biological(pd.DataFrame(px),['PG'],pd.DataFrame(meta),'paired')
        r=biological_contrasts(bio,['PG'],'Ctrl','antiIgE','paired').iloc[0]
        self.assertEqual(r.n_pairs,3);self.assertEqual(r.df,2)
        self.assertAlmostEqual(r.log2_effect,np.mean(np.log2([2,3,4])))

    def test_unpaired_ids_cannot_fake_sex_pairs(self):
        meta=pd.DataFrame({'sample':['s1','s2'],'bio_id':['female','female'],
                           'condition':['Ctrl','Treated'],'sex':['F','F']})
        with self.assertRaises(ValueError):validate_metadata(meta,['s1','s2'],'unpaired')

    def test_one_animal_per_group_is_effect_only(self):
        b=pd.DataFrame({'bio_id':['a','b'],'condition':['Ctrl','Treated'],'sex':['F','F'],
                        'compartment':['tissue']*2,'PG':[1.,3.]})
        r=biological_contrasts(b,['PG'],'Ctrl','Treated','unpaired').iloc[0]
        self.assertAlmostEqual(r.fold,3);self.assertTrue(np.isnan(r.p));self.assertTrue(np.isnan(r.df))

    def test_compartment_interaction_uses_biological_df(self):
        rows=[]
        for cond in ['Ctrl','Treated']:
            for i in range(4):
                for comp,scale in [('parenchyma',1),('airway',2 if cond=='Ctrl' else 4)]:
                    rows.append(dict(bio_id=f'{cond}{i}',condition=cond,sex='F',compartment=comp,
                                     PG=(10+i)*scale*(1+i*.01 if comp=='airway' else 1)))
        r=biological_contrasts(pd.DataFrame(rows),['PG'],'Ctrl','Treated','unpaired',reference_compartment='parenchyma')
        interaction=r.loc[r.contrast=='treatment_x_compartment'].iloc[0]
        self.assertEqual(interaction.df,6);self.assertAlmostEqual(interaction.fold,2)


if __name__=='__main__':
    unittest.main(verbosity=2)
