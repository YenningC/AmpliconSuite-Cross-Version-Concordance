"""Public AC-only CLI, manifest and reporting checks, without patient data or BAM."""
import csv
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from ascompare.cohort import ac_panel, load_cohort_manifest
from ascompare.concordance import main, run_concordance
from test_parsing import write_fixture_run


class CohortCliTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.source = write_fixture_run(self.root / 'EXAMPLE', labels=('ecDNA', 'BFB'))
        (self.root / 'ref' / 'hg19').mkdir(parents=True)
        self.manifest = self.root / 'config.json'
        self.settings = {'reference': {'build': 'hg19', 'aa_data_repo': 'ref'},
                         'samples': [{'sample_id': 'S', 'aa_dir': 'EXAMPLE/aa'}]}
        self.out = self.root / 'out'
        self.save()

    def save(self):
        self.manifest.write_text(json.dumps(self.settings))

    def execute(self, action='run'):
        return main([action, '--manifest', str(self.manifest), '--out', str(self.out)])

    def test_with_bam_rejected_before_input_or_output(self):
        self.settings = {'mode': 'with_bam'}
        self.save()
        self.assertEqual(self.execute(), 2)
        self.assertFalse(self.out.exists())
        with self.assertRaisesRegex(ValueError, 'reconstruction is unavailable'):
            run_concordance(self.settings, {}, {}, self.out)

    def test_multiple_versions_same_archive_classification_and_report_replay(self):
        self.settings.update(ac_versions=['1.5.2', '2.0.1'])
        self.save()
        inputs = []
        def classify(source, entry, runtime, ref, job):
            inputs.append((source['aa_identity'], entry['ac']['version']))
            return dict(status='ok', reason='', aa_identity=source['aa_identity'],
                        aa_scope=source['aa_scope'], sample_complete=True,
                        amplicons=[dict(amplicon_id='amplicon1', labels=['ecDNA', 'BFB'], intervals=[])],
                        supported_labels=entry['supported_classes'])
        with patch('ascompare.cohort_ac.classify_archive', side_effect=classify):
            self.assertEqual(self.execute(), 0)
        self.assertEqual(inputs[0][0], inputs[1][0])
        self.assertEqual([v for _, v in inputs], ['1.5.2', '2.0.1'])
        records = json.loads((self.out/'cohort_records.json').read_text())
        self.assertTrue(all(not r['sample_complete'] and not r['patient_id'] for r in records))
        self.assertTrue((self.out/'unified_amplicon_calls.tsv').is_file())
        self.assertTrue((self.out/'figure_index.tsv').is_file())
        dest = self.root/'copy'
        args = ['report', '--from-run', str(self.out), '--out', str(dest)]
        self.assertEqual(main(args), 0)
        self.assertEqual((dest/'amplicon_changes.tsv').read_bytes(), (self.out/'amplicon_changes.tsv').read_bytes())
        (self.out/'cohort_records.json').write_text('[]')
        self.assertEqual(main(['report', '--out', str(self.out)]), 2)

    def test_missing_environment_reported_and_inputs_untouched(self):
        aa = self.source/'aa'
        before = {p: p.read_bytes() for p in aa.iterdir() if p.is_file()}
        self.assertEqual(self.execute('check'), 2)
        self.assertEqual(self.execute(), 2)
        self.assertEqual(json.loads((self.out/'cohort_records.json').read_text())[0]['status'], 'missing')
        self.assertEqual(json.loads((self.out/'cohort_status.json').read_text())['state'], 'partial')
        self.assertEqual(before, {p:p.read_bytes() for p in before})

    def test_sample_sheet_is_relative_to_sheet_and_locks_are_distinct(self):
        (self.root/'tables').mkdir()
        sheet = self.root/'tables/samples.tsv'
        with sheet.open('w', newline='') as f:
            writer = csv.writer(f, delimiter='\t')
            writer.writerows([['sample_id','aa_dir','stages_json'], ['S','../EXAMPLE/aa','']])
        del self.settings['samples']
        self.settings['samples_tsv'] = 'tables/samples.tsv'
        self.save()
        sample = load_cohort_manifest(self.manifest)['samples'][0]
        self.assertEqual(Path(sample['aa_dir']), self.source/'aa')
        self.assertNotIn('stages_json', sample)
        self.assertEqual(len(ac_panel()), len({e['ac']['commit'] for e in ac_panel().values()}))

    def test_reject_case_collisions_and_ignored_flags(self):
        self.settings['samples'].append(dict(sample_id='s', aa_dir='somewhere_else'))
        self.save()
        with self.assertRaisesRegex(ValueError, 'Duplicate sample'):
            load_cohort_manifest(self.manifest)
        self.settings['samples'].pop()
        self.settings['ac_parameters'] = {'min_size': 50000}
        self.save()
        self.assertEqual(self.execute(), 2)
        self.assertFalse(self.out.exists())
