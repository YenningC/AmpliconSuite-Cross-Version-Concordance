"""Fixed-archive cohort tests; fixtures have no human data and run no AA."""
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from ascompare.cohort_ac import classify_archive, prepare_archive
from ascompare.parsing import LABELS
from test_parsing import write_fixture_run


class FixedArchiveTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.raw = write_fixture_run(self.root / 'original', labels=('ecDNA', 'BFB'))
        self.spec = {'aa_dir': self.raw / 'aa', 'ac_dir': self.raw / 'ac', 'aa_version': 'SYNTHETIC'}
        self.entry = {'id': 'ac-2.0.1', 'ac': {'version': '2.0.1'}, 'supported_classes': LABELS}

    def archive(self, **spec):
        return prepare_archive('EXAMPLE', {**self.spec, **spec}, self.root / 'imports', reference_build='hg19',
                               historical_entry=self.entry)

    def test_multilabel_history_and_source_version_execution_are_separate(self):
        src, historical = self.archive()
        self.assertTrue(src['sample_complete'])
        self.assertEqual(historical['status'], 'ok')
        self.assertFalse(historical['historical_verified'])
        self.assertEqual(set(historical['amplicons'][0]['label_intervals']), {'ecDNA', 'BFB'})
        with patch('ascompare.cohort_ac.reclassify_cached', return_value={
            'status': 'not_detected', 'supported_labels': LABELS, 'ac_executed': True,
        }) as run:
            actual = classify_archive(src, self.entry, {'id': self.entry['id']}, {'build': 'hg19'}, self.root/'jobs')
        self.assertTrue(actual['ac_executed'])
        self.assertEqual(actual['status'], 'ok')
        self.assertEqual(actual['aa_identity'], src['aa_identity'])
        self.assertEqual(run.call_args.args[3]['parameter_policy'], 'suite_defaults')

    def test_summary_missing_restricts_scope_and_preserves_inputs(self):
        full, _ = self.archive()
        (self.raw / 'aa/reconstruction_summary.txt').unlink()
        partial, historical = self.archive()
        self.assertEqual(partial['status'], 'ok')
        self.assertEqual(partial['aa_scope'], 'provided_pairs')
        self.assertEqual(partial['aa_identity'], full['aa_identity'])
        self.assertFalse(historical['sample_complete'])
        self.assertFalse((self.raw / 'aa/reconstruction_summary.txt').exists())

    def test_summary_count_mismatch_is_blocked_even_with_one_paired_graph(self):
        (self.raw / 'aa/reconstruction_summary.txt').write_text('#Amplicons = 3\n')
        src, historical = self.archive()
        self.assertEqual(src['status'], 'incomplete')
        self.assertEqual(historical['amplicons'], [])
        with patch('ascompare.cohort_ac.reclassify_cached') as run:
            row = classify_archive(src, self.entry, {}, {}, self.root/'jobs')
        self.assertEqual(row['status'], 'incomplete')
        run.assert_not_called()

    def test_zero_requires_native_summary_and_success_record(self):
        zero = write_fixture_run(self.root / 'zero', count=0)
        spec = {'aa_dir': zero / 'aa', 'ac_dir': zero / 'ac'}
        self.assertEqual(self.archive(**spec)[0]['status'], 'missing')
        source, historical = self.archive(**spec, stages_json=zero / 'stages.json')
        self.assertEqual(source['status'], 'zero_amplicons')
        self.assertEqual(historical['status'], 'zero_amplicons')
        (zero / 'stages.json').write_text(json.dumps({'aa': {'status': 'failed'}}))
        self.assertEqual(self.archive(**spec, stages_json=zero/'stages.json')[0]['status'], 'failed')

    def test_failed_historical_classifier_does_not_block_archive(self):
        stage = self.raw/'stages.json'
        stage.write_text(json.dumps({'aa': {'status': 'complete'}, 'ac': {'status': 'failed'}}))
        source, hist = self.archive(stages_json=stage)
        self.assertEqual((source['status'], hist['status']), ('ok', 'failed'))
        self.assertEqual(classify_archive(source, self.entry, None, {'build': 'hg19'}, 'unused')['status'], 'missing')
        self.assertEqual(classify_archive(source, self.entry, None, {'build': 'GRCh38'}, 'unused')['status'], 'unsupported')

    def test_mixed_prefixes_fail(self):
        p = self.raw / 'aa/reconstruction_summary.txt'
        p.rename(p.with_name('other_summary.txt'))
        self.assertEqual(self.archive()[0]['status'], 'incomplete')
