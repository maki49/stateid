"""JSON/CLI integration against ABACUS and FHI-aims output."""
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

from stateid.cli import load_config, run_workflow
from stateid.io import AbacusReader
from stateid.io.aims import AimsReader
from stateid.models import OrbitalData, Structure
from stateid.workflows import analyze_orbitals

FIXTURE = Path(__file__).parent/'fixtures/nv_non_gamma'
EXAMPLES = Path(__file__).resolve().parents[1]/'examples'
HAS_SYMMETRY = all(importlib.util.find_spec(p) for p in ('spgrep','spglib'))


class WorkflowTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        out = self.root/'run/OUT.stateid'
        (out/'WFC').mkdir(parents=True)
        shutil.copyfile(FIXTURE/'STRU',self.root/'run/STRU')
        for name in ('STRU_FINAL','running_scf.log','INPUT.info','KPT.info','Orbital'):
            shutil.copyfile(FIXTURE/name,out/name)
        for name in ('srg1_nao.csr','wfk1s2g1_nao.txt'):
            target = out/('WFC' if name.endswith('.txt') else '')/name
            target.write_bytes(gzip.decompress((FIXTURE/(name+'.gz')).read_bytes()))
        self.raw = dict(schema_version=1,task='little_group',run_directory='run',
            kpoint={'index':1},spin='beta',selection={'mode':'band_edges'},labels={'mode':'c3v'})
        self.path = self.root/'config.json'

    def config(self,raw=None):
        self.path.write_text(json.dumps(self.raw if raw is None else raw))
        return load_config(self.path)

    def test_reader_detection_and_override(self):
        raw = dict(schema_version=1,task='little_group',run_directory='run',kpoint={'index':1})
        self.assertEqual(self.config(raw).reader,'abacus')
        self.assertEqual(self.config(raw | {'reader':'aims'}).reader,'aims')
        (self.root/'run/geometry.in').touch()
        self.assertEqual(self.config(raw).reader,'aims')
        self.assertEqual(self.config(raw | {'reader':'abacus'}).reader,'abacus')

    def test_configuration_errors_and_duplicate_keys(self):
        variants = [self.raw | {'unexpected':1},self.raw | {'schema_version':True},
            self.raw | {'reader':'unknown'},self.raw | {'reader':'abacus','kpoint':{'band_segment':1,'index':1}},
            self.raw | {'task':'unknown'},self.raw | {'kpoint':{}},
            self.raw | {'kpoint':{'index':1,'fractional':[0,0,0]}},
            self.raw | {'selection':{'mode':'bands','bands':[[1,1]]}},
            self.raw | {'labels':{'mode':'irrep'}},
            self.raw | {'verify_hamiltonian':'false'},
            self.raw | {'tolerances':{'occupation_tol':.5}},
            self.raw | {'tolerances':{'atol':True}},
            self.raw | {'tolerances':{'atol':'1e-5'}},
            self.raw | {'kpoint':{'fractional':[True,0,0]}},
            self.raw | {'selection':{'mode':'band_edges','full_occupation':True}}]
        for value in variants:
            with self.subTest(value=value), self.assertRaises(ValueError):
                self.config(value)
        self.path.write_text('{"task":"little_group","task":"other"}')
        with self.assertRaisesRegex(ValueError,'duplicate'):
            load_config(self.path)

    @unittest.skipUnless(HAS_SYMMETRY,'optional symmetry dependencies not installed')
    def test_reader_and_generic_workflow_match_configured_report(self):
        config = self.config()
        self.assertEqual(config.reader,'abacus')
        expected = run_workflow(config)
        inputs = AbacusReader().read_orbital_inputs(config.run_directory,k_index=1,spin='beta')
        self.assertIsInstance(inputs['orbitals'],OrbitalData)
        self.assertIsInstance(inputs['cell'],Structure)
        self.assertEqual(inputs['full_occupation'],.125)
        self.assertEqual(inputs['kpoint_index'],1)
        self.assertEqual(inputs['orbitals'].k_index,9)  # global index in the beta WFC header
        self.assertIn(str(config.source),expected['sha256'])
        # A loaded block must remain usable after the run directory disappears.
        config.run_directory.rename(self.root/'moved')
        report = analyze_orbitals(**inputs,labels='c3v')
        expected.pop('run_directory')
        expected['sha256'].pop(str(config.source))
        self.assertEqual(report,expected)

    @unittest.skipUnless(HAS_SYMMETRY,'optional symmetry dependencies not installed')
    def test_real_selected_k_and_spin_without_other_wfc_files(self):
        report = run_workflow(self.config())
        self.assertEqual(report['little_group_order'],6)
        self.assertEqual(report['subspaces'][0]['band_numbers'],[14])
        self.assertEqual(report['subspaces'][0]['irreps'],{'A1':1})
        self.assertEqual(report['subspaces'][1]['band_numbers'],[15,16])
        self.assertEqual(report['subspaces'][1]['irreps'],{'E':1})
        self.assertEqual(report['kpoint_index'],1)
        for subspace in report['subspaces']:
            for op in subspace['operations']:
                self.assertAlmostEqual(sum(op['eigenvalues_real']),op['character_real'])
                self.assertAlmostEqual(sum(op['eigenvalues_imag']),op['character_imag'])
        # Neither alpha nor other k-point WFC files are present.
        self.assertEqual(len(list((self.root/'run/OUT.stateid/WFC').iterdir())),1)
        raw = self.raw | {'reader':'abacus','kpoint':{'fractional':report['kpoint_fractional']},
            'selection':{'mode':'bands','bands':[[14],[15,16]]}}
        selected = run_workflow(self.config(raw))
        self.assertEqual([s['irreps'] for s in selected['subspaces']], [{'A1':1},{'E':1}])

    @unittest.skipUnless(HAS_SYMMETRY,'optional symmetry dependencies not installed')
    def test_cli_json_and_relative_output(self):
        self.config(self.raw | {'output':'results/report.json'})
        result = subprocess.run([sys.executable,'-m','stateid',str(self.path)],capture_output=True,text=True)
        self.assertEqual(result.returncode,0,result.stderr)
        self.assertEqual(result.stdout,'')
        report = json.loads((self.root/'results/report.json').read_text())
        self.assertEqual(report['subspaces'][1]['irreps'],{'E':1})
        self.config()
        result = subprocess.run([sys.executable,'-m','stateid',str(self.path)],capture_output=True,text=True)
        self.assertEqual(result.returncode,0,result.stderr)
        self.assertEqual(json.loads(result.stdout)['task'],'little_group')
        original = self.path.read_text()
        result = subprocess.run([sys.executable,'-m','stateid',str(self.path),'-o',str(self.path)],capture_output=True,text=True)
        self.assertEqual(result.returncode,2)
        self.assertEqual(self.path.read_text(),original)

    def test_cli_invalid_task_returns_error_without_output(self):
        self.path.write_text(json.dumps(self.raw | {'task':'unknown'}))
        result = subprocess.run([sys.executable,'-m','stateid',str(self.path)],capture_output=True,text=True)
        self.assertEqual(result.returncode,2)
        self.assertEqual(result.stdout,'')
        self.assertIn('supported task',result.stderr)

    @unittest.skipUnless(HAS_SYMMETRY,'optional symmetry dependencies not installed')
    def test_bad_spin_k_band_and_single_e_component(self):
        variants = [(self.raw | {'spin':'unspecified'},'explicit'),
            (self.raw | {'kpoint':{'fractional':[.1,.2,.3]}},'sampled'),
            (self.raw | {'selection':{'mode':'bands','bands':[[999]]}},'absent'),
            (self.raw | {'selection':{'mode':'bands','bands':[[15]]}},'not closed'),
            (self.raw | {'verify_hamiltonian':True},'')]
        for raw,message in variants:
            with self.subTest(raw=raw), self.assertRaisesRegex((ValueError,FileNotFoundError),message):
                run_workflow(self.config(raw))


class AimsWorkflowTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.path = self.root/'config.json'

    def test_aims_configuration_errors(self):
        raw = json.loads((EXAMPLES/'aims_h2.json').read_text())
        raw['run_directory'] = str((EXAMPLES/raw['run_directory']).resolve())
        for change in ({'spin':'alpha'}, {'suffix':'stateid'}, {'verify_hamiltonian':True},
                       {'kpoint':{'fractional':[0,0,0]}}, {'kpoint':{'index':0}},
                       {'kpoint':{'index':1,'band_segment':False}}, {'kpoint':{'band_segment':2}}):
            self.path.write_text(json.dumps(raw | change))
            with self.subTest(change=change), self.assertRaises(ValueError):
                load_config(self.path)

    @unittest.skipUnless(HAS_SYMMETRY,'optional symmetry dependencies not installed')
    def test_cli_matches_aims_reader(self):
        cases = [('aims_h2',1)] + [('aims_si_k333',index) for index in (1,6,9,13)]
        for name, index in cases:
            with self.subTest(name=name, index=index):
                path = EXAMPLES/f'{name}.json'
                run = FIXTURE.parent/name
                if name == 'aims_h2':
                    run = run/'spd'
                elif index != 9:
                    raw = json.loads(path.read_text())
                    raw.update(run_directory=str(run.resolve()), kpoint={'index':index})
                    self.path.write_text(json.dumps(raw))
                    path = self.path
                result = subprocess.run([sys.executable,'-m','stateid',str(path)],capture_output=True,text=True)
                self.assertEqual(result.returncode,0,result.stderr)
                report = json.loads(result.stdout)
                self.assertEqual(report.pop('run_directory'),str(run.resolve()))
                digest = report['sha256'].pop(str(path.resolve()))
                self.assertEqual(digest,hashlib.sha256(path.read_bytes()).hexdigest())
                inputs = AimsReader().read_orbital_inputs(run,k_index=index)
                self.assertEqual(report,analyze_orbitals(**inputs))

    @unittest.skipUnless(HAS_SYMMETRY,'optional symmetry dependencies not installed')
    def test_cli_protects_aims_inputs(self):
        run = shutil.copytree(FIXTURE.parent/'aims_h2/spd',self.root/'run')
        raw = json.loads((EXAMPLES/'aims_h2.json').read_text())
        self.path.write_text(json.dumps(raw | {'run_directory':'run'}))
        for name in ('aims.out','basis-indices.out','geometry.in_plot_band','KS_eigenvectors.band_1.kpt_1.out',
                     'KS_overlap_matrix.band_1.kpt_1.out','control.in','geometry.in'):
            with self.subTest(name=name):
                path = run/name
                if not path.exists():
                    path.write_text('original input')
                original = path.read_bytes()
                result = subprocess.run([sys.executable,'-m','stateid',str(self.path),'-o',str(path)],
                                        capture_output=True,text=True)
                self.assertEqual(result.returncode,2,result.stderr)
                self.assertIn('must not overwrite',result.stderr)
                self.assertEqual(path.read_bytes(),original)
