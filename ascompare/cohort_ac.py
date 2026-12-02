"""Classify fixed, read-only archived AA reconstructions with verified AC releases."""
from __future__ import annotations

import csv
import json
from pathlib import Path

from .common import atomic_json
from .concordance_import import (
    _aa_identity, _artifacts, _copy_artifacts, _new_output, _stable_hash,
    reclassify_cached,
)
from .parsing import (
    LABELS, OutputError, _amplicon_files, _read_graph_pair, _summary_count,
    merge_intervals, parse_run,
)


def _status_record(status, reason, source, supported_labels=()):
    return {
        'status': status, 'reason': reason, 'amplicons': [],
        'supported_labels': sorted(supported_labels), 'aa_identity': source.get('aa_identity'),
        'aa_scope': source.get('aa_scope', 'unknown'),
        'sample_complete': source.get('sample_complete', False),
        'run_dir': source['run_dir'], 'ac_executed': False, 'cache_hit': False,
    }


def _normalize(raw, source):
    status = {'not_detected': 'ok', 'invalid': 'incomplete'}.get(raw['status'], raw['status'])
    result = _status_record(status, raw.get('reason', ''), source, raw.get('supported_labels', []))
    result.update({key: raw[key] for key in ('run_dir', 'cache_hit', 'ac_executed', 'cache_signature',
                                               'ac_executed_this_invocation', 'ac_runtime_verified',
                                               'stage', 'issues') if key in raw})
    if status == 'ok' and source.get('aa_scope') == 'provided_pairs':
        result['reason'] = 'AC completed on the supplied graph/cycles pairs; sample completeness is unknown'
    features_by_amp = {}
    for feature in raw.get('features', []):
        labels = features_by_amp.setdefault(feature['amplicon_id'], {})
        labels.setdefault(feature['label'], []).extend(feature['intervals'])
    for amp in raw.get('amplicons', []):
        intervals = features_by_amp.get(amp['amplicon_id'], {})
        result['amplicons'].append({
            **amp, 'label_intervals': {label: merge_intervals(rows) for label, rows in intervals.items()},
        })
    return result


def _caps(entry):
    return [] if not entry else list(entry.get('supported_labels', entry.get('supported_classes', [])))


def _validate_archive(archive, stages, lengths):
    summaries = list(archive.glob('*_summary.txt'))
    graphs = _amplicon_files(sorted(archive.glob('*_amplicon*_graph.txt')), 'graph')
    cycles = _amplicon_files(sorted(archive.glob('*_amplicon*_cycles.txt')), 'cycles')
    if len(summaries) > 1:
        raise OutputError('Multiple AA summaries in a single sample archive', 'incomplete')
    count = _summary_count(summaries[0]) if summaries else None
    if summaries and count is None:
        raise OutputError('Unrecognized native AA summary count', 'incomplete')
    if set(graphs) != set(cycles) or (count is not None and count != len(graphs)):
        raise OutputError('AA summary or graph/cycles counts and identifiers disagree', 'incomplete')
    if not graphs:
        if count == 0 and stages.get('aa', {}).get('status') == 'complete':
            return 'zero_amplicons', 'native_zero_with_completion'
        raise OutputError('No graph/cycles pairs with evidenced successful zero-amplicon completion', 'missing')
    prefixes = {prefix for _, prefix in [*graphs.values(), *cycles.values()]}
    if len(prefixes) != 1:
        raise OutputError('AA files have different sample prefixes', 'incomplete')
    prefix, = prefixes
    if summaries and summaries[0].name != prefix + '_summary.txt':
        raise OutputError('Native AA summary and graph sample prefixes disagree', 'incomplete')
    for amp, graph in graphs.items():
        _read_graph_pair(graph, cycles[amp], lengths, ())
    if summaries:
        return 'ok', 'native_summary_matched'

    # The legacy AC adapter expects a summary path alongside its native .input.
    # This count inventories the supplied records only. All reports retain that scope.
    (archive / (prefix + '_summary.txt')).write_text(
        '# Concordance supplied-pair inventory only; original AA summary unavailable.\n'
        f'#Amplicons = {len(graphs)}\n'
    )
    return 'ok', 'provided_pairs'


def _read_stages(spec, out, inputs):
    path = spec.get('stages_json')
    if path is None:
        return {}
    staged = Path('source_stages.json')
    inputs.extend(_copy_artifacts([(Path(path), staged)], out))
    stages = json.loads((out / staged).read_text())
    if not isinstance(stages, dict) or any(not isinstance(stages.get(name, {}), dict)
                                         for name in ('input_check', 'seed_processing', 'aa', 'ac')):
        raise ValueError('Malformed archived stage evidence')
    for name in ('input_check', 'seed_processing', 'aa'):
        stage = stages.get(name, {})
        if (stage and stage.get('status') not in ('complete', 'ok', 'cached', 'success')
                or stage.get('returncode', 0) != 0):
            raise OutputError(f'Archived {name} stage: {stage.get("reason") or stage.get("status")}', 'failed')
    return stages


def _historical_record(spec, out, source, entry, stages, inputs):
    support = _caps(entry)
    if source['status'] != 'ok':
        return _status_record(source['status'], source['reason'], source, support)
    ac_dir = Path(spec['ac_dir'])
    try:
        if not ac_dir.is_dir():
            raise FileNotFoundError('Historical AC directory missing')
        ac_paths = [(path, relative) for path, relative in _artifacts(out / 'aa', ac_dir)
                    if relative.parts[0] == 'ac']
        inputs.extend(_copy_artifacts(ac_paths, out))
        # Source completion claims are retained verbatim in source_stages.json.
        # Positive archive results without logs can only establish artifact consistency.
        evidence = dict(aa={'status': 'complete'}, ac=stages.get('ac', {'status': 'complete'}))
        atomic_json(out / 'stages.json', evidence)
        profiles = list((out / 'ac').glob('*_amplicon_classification_profiles.tsv'))
        parse_support = support
        if not support and len(profiles) == 1:
            with profiles[0].open() as stream:
                header = next(csv.reader(stream, delimiter='\t'), [])
            parse_support = [label for label in LABELS if label != 'FAN' or 'FAN+' in header]
        raw = parse_run(out, source['sample_id'], '__whole_result__', 'historical', parse_support,
                        source.get('reference_lengths'))
        record = _normalize(raw, source)
        # Even correctly named features cannot independently prove which graph
        # bytes, settings and environment produced the historical classification.
        record.update(historical_verified=False, supported_labels=support,
                      completion_evidence='archived_stage_record' if 'ac' in stages else 'artifact_consistency_only')
        return record
    except (OSError, ValueError, csv.Error) as exc:
        return _status_record('missing' if isinstance(exc, FileNotFoundError) else 'incomplete',
                              str(exc), source, support)


def prepare_archive(sample_id, spec, destination, *, reference_build, historical_entry=None,
                    reference_lengths=None):
    """Snapshot one native AA directory. Returns (AA source record, optional historical AC record).

    Each invocation gets an independent input snapshot, with source paths and full
    file hashes. Native summary-less data are usable only at supplied-amplicon scope.
    """
    aa_dir = Path(spec['aa_dir']).resolve()
    sources = [aa_dir, *[Path(spec[key]) for key in ('ac_dir', 'stages_json') if spec.get(key)]]
    destination = Path(destination).resolve()
    existing = [int(p.name[8:]) for p in destination.glob('attempt_*') if p.name[8:].isdigit()]
    out = _new_output(destination / f'attempt_{max(existing, default=0) + 1:04d}', sources)
    inputs = []
    source = dict(sample_id=sample_id, reference_build=reference_build, reference_lengths=reference_lengths,
                  aa_version=spec.get('aa_version'), run_dir=str(out), aa_identity=None, aa_scope='unknown',
                  sample_complete=False, aa_artifact_sha256={})
    stages = {}
    try:
        if not reference_build or spec.get('reference_build', reference_build) != reference_build:
            raise ValueError('Archived and requested reference builds differ or are missing')
        if not aa_dir.is_dir():
            raise FileNotFoundError('AA archive directory missing')
        stages = _read_stages(spec, out, inputs)
        inputs.extend(_copy_artifacts(_artifacts(aa_dir), out))
        archive = out / 'aa'
        archive.mkdir(exist_ok=True)
        status, scope = _validate_archive(archive, stages, reference_lengths)
        hashes, _ = _aa_identity(out)
        graph_hashes = {name: sha for name, sha in hashes.items() if name.endswith(('_graph.txt', '_cycles.txt'))}
        source.update(status=status, reason={'provided_pairs': 'Only the supplied paired AA amplicons can be classified',
                      'native_summary_matched': 'AA graph/cycles match the native summary',
                      'native_zero_with_completion': 'Completed source AA reported zero amplicons'}[scope],
                      aa_scope=scope, sample_complete=scope != 'provided_pairs',
                      aa_identity=_stable_hash(graph_hashes), aa_artifact_sha256=hashes)
    except OutputError as exc:
        source.update(status='incomplete' if exc.status == 'invalid' else exc.status, reason=str(exc))
    except (OSError, ValueError) as exc:
        source.update(status='missing' if isinstance(exc, FileNotFoundError) else 'incomplete', reason=str(exc))
    historical = (_historical_record(spec, out, source, historical_entry, stages, inputs)
                  if spec.get('ac_dir') else None)
    atomic_json(out / 'archive.json', dict(source=source, input_artifacts=inputs, historical=historical))
    return source, historical


def classify_archive(source_record, entry, runtime, reference, job_dir):
    """Run or revalidate one AC on fixed archived AA, including same-source AC versions."""
    support = _caps(entry)
    if source_record['status'] != 'ok':
        return _status_record(source_record['status'], source_record['reason'], source_record, support)
    if source_record['reference_build'] != reference.get('build'):
        return _status_record('unsupported', 'Archive and target AC reference builds differ', source_record, support)
    if not runtime:
        return _status_record('missing', 'No runtime configured for this AC release', source_record, support)
    ac_id = 'ac-' + entry['ac']['version']
    if runtime.get('id') != entry['id']:
        return _status_record('unsupported', 'Runtime identifier differs from the selected lock entry', source_record, support)
    # AC-specific IDs request native AC defaults without any Suite wrapper flags.
    config = {'reference': reference, 'parameter_policy': 'suite_defaults'}
    raw = reclassify_cached(source_record, {**runtime, 'id': ac_id}, {**entry, 'id': ac_id}, config, job_dir)
    return _normalize(raw, source_record)
