"""Small operational checks: paths, mask preflight, run selection and immutable run configs."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location("run_corrmsi",ROOT/"corrmsi/run_corrmsi.py")
launch=importlib.util.module_from_spec(spec);spec.loader.exec_module(launch)


def fake_run(root,name,complete=True):
    run=Path(root)/name;(run/'analysis').mkdir(parents=True)
    (run/'analysis'/launch.PIXELS).write_text('sample,x,y\nA,0,0\n')
    (run/'launch_manifest.json').write_text(json.dumps({'complete':complete}))
    return run


class LauncherTests(unittest.TestCase):
    def test_relative_pipeline_inputs_resolve_against_yaml(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"study/config.yaml"
            cfg=launch.resolve_paths({'io':{'zarr_path':'input.zarr','out_dir':'results'},'analysis':{'mask_path':'mask.csv'}},p,'pipeline')
            self.assertEqual(Path(cfg['io']['zarr_path']),p.parent/'input.zarr')
            self.assertEqual(Path(cfg['analysis']['mask_path']),p.parent/'mask.csv')

    def test_missing_mask_fails_without_creating_outputs(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);(p/'input.zarr').mkdir()
            cfg={'io':{'zarr_path':str(p/'input.zarr'),'out_dir':str(p/'results')},
                 'analysis':{'require_tissue_mask':True,'mask_path':str(p/'missing.csv'),'mask_source':'H&E v1'}}
            self.assertTrue(any('mask is missing' in e for e in launch.pipeline_errors(cfg)))
            self.assertFalse((p/'results').exists())

    def test_unmasked_config_passes_mask_checks(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);(p/'input.zarr').mkdir()
            cfg={'io':{'zarr_path':str(p/'input.zarr'),'out_dir':str(p/'results')},
                 'analysis':{'require_tissue_mask':False,'mask_path':None}}
            self.assertEqual(launch.pipeline_errors(cfg),[])

    def test_header_only_mask_is_not_a_real_mask(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);(p/'input.zarr').mkdir();(p/'mask.csv').write_text('sample,obs_name,include\n')
            cfg={'io':{'zarr_path':str(p/'input.zarr'),'out_dir':str(p)},'analysis':{'mask_path':str(p/'mask.csv'),'mask_source':'H&E v1'}}
            self.assertIn('mask contains no pixel decisions',launch.pipeline_errors(cfg))

    def test_duplicate_mask_pixels_are_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);(p/'input.zarr').mkdir();(p/'mask.csv').write_text('sample,obs_name,include\nA,p0,1\nA,p0,0\n')
            cfg={'io':{'zarr_path':str(p/'input.zarr'),'out_dir':str(p)},'analysis':{'mask_path':str(p/'mask.csv'),'mask_source':'H&E v1'}}
            self.assertIn('mask contains duplicate pixel identities',launch.pipeline_errors(cfg))

    def test_bad_mask_decisions_are_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);(p/'input.zarr').mkdir();(p/'mask.csv').write_text('sample,obs_name,include\nA,p0,maybe\n')
            cfg={'io':{'zarr_path':str(p/'input.zarr'),'out_dir':str(p)},'analysis':{'mask_path':str(p/'mask.csv'),'mask_source':'H&E v1'}}
            self.assertTrue(any('include values' in e for e in launch.pipeline_errors(cfg)))

    def test_verified_flag_requires_masked_source_manifest(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);(p/launch.PIXELS).write_text('sample,x,y\nA,0,0\n')
            (p/'metadata.csv').write_text('sample,bio_id,condition,sex\nA,a,Ctrl,F\n')
            cfg={'out_dir':str(p),'design':{'sample_metadata':str(p/'metadata.csv'),'type':'unpaired'},
                 'spatial_structure':{'input_mask_verified':True}}
            self.assertTrue(any('conflicts' in e for e in launch.report_errors(cfg)))
            (p/'run_manifest.json').write_text(json.dumps({'mask':{'applied':True}}))
            self.assertFalse(launch.report_errors(cfg))

    def test_inference_none_is_rejected_with_a_hint(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);(p/launch.PIXELS).write_text('sample,x,y\nA,0,0\n')
            (p/'metadata.csv').write_text('sample,bio_id,condition,sex\nA,a,Ctrl,F\n')
            cfg={'out_dir':str(p),'design':{'sample_metadata':str(p/'metadata.csv'),'type':'unpaired'},
                 'spatial_structure':{'inference':'none'}}
            self.assertTrue(any('p_values: false' in e for e in launch.report_errors(cfg)))
            cfg['spatial_structure']['inference']='biological'
            self.assertFalse(launch.report_errors(cfg))

    def test_paired_metadata_cannot_use_blank_bio_ids(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'metadata.csv';p.write_text('sample,bio_id,condition,sex\nA,,Ctrl,unknown\n')
            self.assertTrue(any('paired report' in e for e in launch.metadata_check(str(p),True)))

    def test_config_kind_is_detected(self):
        self.assertEqual(launch.config_kind({'io':{}}),'pipeline')
        self.assertEqual(launch.config_kind({'pipeline_config':'p.yaml'}),'report')
        with self.assertRaises(ValueError):
            launch.config_kind({'title':'x'})

    def test_newest_complete_run_is_used(self):
        with tempfile.TemporaryDirectory() as d:
            fake_run(d,'20261124-100000');fake_run(d,'20261125-090000')
            fake_run(d,'20261126-080000',complete=False)
            runs=launch.run_folders(d)
            self.assertEqual([r.name for r in runs],['20261125-090000','20261124-100000'])
            analysis,run=launch.resolve_input(str(runs[1]),{})
            self.assertEqual(run.name,'20261124-100000');self.assertEqual(analysis.name,'analysis')

    def test_condition_order_follows_yaml(self):
        self.assertEqual(launch.condition_levels({'conditions':{'A':'Ctrl','B':'Treated','C':'Ctrl'}}),['Ctrl','Treated'])
        self.assertEqual(launch.condition_levels({'conditions':None}),[])

    def test_processing_and_stats_report_names(self):
        self.assertEqual(launch.config_kind({'processing_config':'p.yaml'}),'report')
        self.assertEqual({launch.MODES[w] for w in ['processing','pipeline']},{'pipeline'})
        self.assertEqual({launch.MODES[w] for w in ['stats_report','report']},{'report'})
        with tempfile.TemporaryDirectory() as d:
            y=Path(d)/'a_stats_report.yaml'
            cfg=launch.resolve_paths({'processing_config':'a_processing.yaml'},y,'report')
            self.assertEqual(cfg['pipeline_config'],str((Path(d)/'a_processing.yaml').resolve()))
            with self.assertRaises(ValueError):
                launch.resolve_paths({'processing_config':'a.yaml','pipeline_config':'b.yaml'},y,'report')


def write_xlsx(path, sheets):
    """Minimal .xlsx writer for tests: {sheet: rows}; strings shared, numbers as numbers."""
    import zipfile
    from xml.sax.saxutils import escape
    shared=[]
    def cell(ref,v):
        if isinstance(v,(int,float)):return f'<c r="{ref}"><v>{v}</v></c>'
        if v not in shared:shared.append(v)
        return f'<c r="{ref}" t="s"><v>{shared.index(v)}</v></c>'
    parts={}
    for n,(name,rows) in enumerate(sheets.items(),start=1):
        body=''.join(f'<row r="{i}">'+''.join(cell(f'{chr(65+j)}{i}',v) for j,v in enumerate(r) if v!='')+'</row>'
                     for i,r in enumerate(rows,start=1))
        parts[f'xl/worksheets/sheet{n}.xml']=('<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
                                            f'<sheetData>{body}</sheetData></worksheet>')
    M='http://schemas.openxmlformats.org/spreadsheetml/2006/main'
    R='http://schemas.openxmlformats.org/officeDocument/2006/relationships'
    parts['xl/workbook.xml']=(f'<workbook xmlns="{M}" xmlns:r="{R}"><sheets>'+''.join(
        f'<sheet name="{escape(k)}" sheetId="{n}" r:id="rId{n}"/>' for n,k in enumerate(sheets,start=1))+'</sheets></workbook>')
    parts['xl/_rels/workbook.xml.rels']=('<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'+''.join(
        f'<Relationship Id="rId{n}" Type="{R}/worksheet" Target="worksheets/sheet{n}.xml"/>' for n in range(1,len(sheets)+1))+'</Relationships>')
    parts['xl/sharedStrings.xml']=f'<sst xmlns="{M}">'+''.join(f'<si><t>{escape(s)}</t></si>' for s in shared)+'</sst>'
    with zipfile.ZipFile(path,'w') as z:
        for k,v in parts.items():z.writestr(k,v)


class StudyWorkbookTests(unittest.TestCase):
    def book(self,d,pairs):
        p=Path(d)/'study.xlsx'
        write_xlsx(p,{'README':[['notes']],
            'samples':[['sample','bio_id','condition','sex'],['A','m1','Ctrl','female'],['B','m2','Treated','male']],
            'features':[['Feature','Group'],['PGE2','COX'],['AA','FFA']],
            'cells':[['Cell_type','Lineage'],['AT2','Epithelial']],
            'pairs':[['dataset','feature','partner','map','show']]+pairs})
        return p

    def test_reader_keeps_cells_in_their_columns(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'w.xlsx';write_xlsx(p,{'s':[['a','b','c'],['x','',3]]})
            book=launch.study_workbook.read_xlsx(p)
            self.assertEqual(book['s'],[['a','b','c'],['x','','3']])

    def test_pairs_sheet_sets_lisa_subsets_per_kind(self):
        pairs=[['run_a','PGE2','AA','yes',''],['run_a','PGE2','CELL__AT2','yes',''],
               ['run_a','PGE2','CELL__AT2_halo','no','yes'],['run_b','PGE2','GENE__Ptgs2','no','']]
        with tempfile.TemporaryDirectory() as d:
            cfg={'study_workbook':str(self.book(d,pairs))}
            info=launch.study_workbook.apply_processing(cfg,'run_a')
            m=cfg['moran']['outputs']['local']
            self.assertIsNone(m['bivariate_desi_desi']['pair_subset'])          # every listed pair yes: all pairs
            self.assertEqual(m['bivariate_desi_cell']['pair_subset'],[['PGE2','CELL__AT2']])
            self.assertNotIn('genes',cfg)                                          # run_b rows do not apply to run_a
            self.assertIn('1 of 2',info['cell'])

    def test_report_tables_and_shown_pairs_come_from_the_workbook(self):
        pairs=[['','PGE2','ROI__airway','','yes'],['run_a','AA','GENE__Alox15','','no']]
        with tempfile.TemporaryDirectory() as d:
            cfg={'study_workbook':str(self.book(d,pairs)),'lisa':{'include':[['TXB2','PGE2']]}}
            launch.study_workbook.apply_report(cfg,'run_a',Path(d)/'frozen')
            self.assertTrue(Path(cfg['design']['sample_metadata']).is_file())
            self.assertEqual(launch.metadata_check(cfg['design']['sample_metadata']),[])
            self.assertEqual(Path(cfg['metabolites']['metadata']).read_text(encoding='utf-8').splitlines()[1],'PGE2,COX')
            self.assertEqual(cfg['lisa']['include'],[['TXB2','PGE2'],['PGE2','ROI__airway']])
            explicit={'study_workbook':cfg['study_workbook'],'design':{'sample_metadata':'mine.csv'}}
            launch.study_workbook.apply_report(explicit,'run_a',Path(d)/'f2')
            self.assertEqual(explicit['design']['sample_metadata'],'mine.csv')   # YAML setting wins

    def test_bad_flags_and_missing_columns_are_reported(self):
        with tempfile.TemporaryDirectory() as d:
            p=self.book(d,[['run_a','PGE2','AA','maybe','']])
            self.assertTrue(any('yes or no' in e for e in launch.study_workbook.check(p)))
            q=Path(d)/'bad.xlsx';write_xlsx(q,{'samples':[['sample','condition'],['A','Ctrl']]})
            self.assertTrue(any('samples sheet needs' in e for e in launch.study_workbook.check(q)))
            self.assertTrue(launch.study_workbook.check(Path(d)/'none.xlsx'))


if __name__=='__main__':unittest.main(verbosity=2)
