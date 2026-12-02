"""Batch reclassification of archived AA reconstructions with pinned AC releases."""
from __future__ import annotations

import csv
import fcntl
import hashlib
import json
import os
import sys
from pathlib import Path

from . import __version__
from .common import atomic_json, digest, now, table
from .inputs import safe_id
from .versions import load_lock, prepare_component


DEFAULT_AC = '2.0.1'
ACCEPTED = {'ok', 'zero_amplicons'}
SAMPLE_FIELDS = {'sample_id', 'patient_id', 'cancer_type', 'reference_build', 'aa_dir',
                 'aa_version', 'reconstruction_scope', 'ac_dir', 'source_ac', 'stages_json'}


def ac_panel():
    entries = {}
    for item in load_lock()['versions']:
        if not item.get('suite'):
            continue
        version = item['ac']['version']
        entry = {k: item[k] for k in ('ac', 'bfb', 'supported_classes') if k in item}
        entry['id'] = 'ac-' + version
        if version in entries and entries[version] != entry:
            raise ValueError(f'Ambiguous lock for AC {version}')
        entries[version] = entry
    return entries


def prepare_ac(versions, out):
    panel = ac_panel()
    if any(v not in panel for v in versions):
        raise ValueError('Unknown AC release. See asconcordance ac-versions.')
    sources = []
    for version in dict.fromkeys(versions):
        entry = panel[version]
        root = prepare_component(entry['ac'], out)
        row = {'ac_version': version, 'ac_script': str(root / entry['ac']['entrypoint'])}
        if entry.get('bfb'):
            row['bfb_source'] = str(prepare_component(entry['bfb'], out))
        sources.append(row)
    atomic_json(Path(out) / 'ac_sources.json', sources)
    return sources


def _keys(value, allowed, where):
    if not isinstance(value, dict):
        raise ValueError(f'{where} must be an object')
    extra = set(value) - allowed
    if extra:
        raise ValueError(f'Unsupported fields in {where}: {", ".join(sorted(extra))}')


def _path(root, value, *, interpreter=False):
    if not isinstance(value, str) or not value.strip():
        raise ValueError('A nonempty local path is required')
    p = root / Path(value).expanduser()
    return str(p.absolute() if interpreter else p.resolve())


def load_cohort_manifest(path):
    path = Path(path).resolve(strict=True)
    cfg = json.loads(path.read_text())
    _keys(cfg, {'mode', 'reference_ac', 'ac_versions', 'reference', 'runtimes', 'samples',
                'samples_tsv'}, 'cohort manifest')
    if cfg.get('mode', 'ac_cohort') != 'ac_cohort':
        raise ValueError('Use mode ac_cohort with archived AA graphs and cycles')
    panel = ac_panel()
    reference_ac = cfg.get('reference_ac', DEFAULT_AC)
    versions = cfg.get('ac_versions', [reference_ac])
    if (not isinstance(versions, list) or not versions or not all(isinstance(v, str) for v in versions)
            or len(set(versions)) != len(versions) or reference_ac not in versions
            or set(versions) - panel.keys()):
        raise ValueError('ac_versions must be unique locked AC versions and include reference_ac')
    ref = cfg.get('reference')
    _keys(ref, {'build', 'aa_data_repo'}, 'reference')
    repo = _path(path.parent, ref.get('aa_data_repo'))
    if ref.get('build'):
        safe_id(ref['build'])
    runtimes = {}
    for row in cfg.get('runtimes', []):
        _keys(row, {'ac_version', 'ac_python', 'ac_script', 'extra_path', 'library_path', 'dependency_overrides'}, 'AC runtime')
        v = row.get('ac_version')
        if v not in versions or v in runtimes:
            raise ValueError(f'Unexpected or duplicate AC runtime: {v}')
        extra = row.get('extra_path', [])
        if not isinstance(extra, list):
            raise ValueError('extra_path must be a list of local directories')
        runtimes[v] = {'id': panel[v]['id'],
                       'ac_python': _path(path.parent, row.get('ac_python'), interpreter=True),
                       'ac_script': _path(path.parent, row.get('ac_script')),
                       'extra_path': [_path(path.parent, p) for p in extra]}
        if row.get('dependency_overrides'):
            overrides = []
            for item in row['dependency_overrides']:
                _keys(item, {'path', 'sha256'}, 'dependency override')
                sha = item.get('sha256', '')
                if len(sha) != 64 or any(c not in '0123456789abcdef' for c in sha):
                    raise ValueError('Supply the expected SHA256 for each dependency override')
                overrides.append({'path': _path(path.parent, item['path']), 'sha256': sha})
            runtimes[v]['dependency_overrides'] = overrides
        if 'library_path' in row:
            if not isinstance(row['library_path'], list):
                raise ValueError('library_path must be a list of local directories')
            env_key = 'DYLD_LIBRARY_PATH' if sys.platform == 'darwin' else 'LD_LIBRARY_PATH'
            runtimes[v]['env'] = {env_key: os.pathsep.join(_path(path.parent, p) for p in row['library_path'])}
    if ('samples' in cfg) == ('samples_tsv' in cfg):
        raise ValueError('Supply exactly one of samples or samples_tsv')
    sample_root = path.parent
    if 'samples_tsv' in cfg:
        sample_file = Path(_path(path.parent, cfg['samples_tsv']))
        sample_root = sample_file.parent
        with sample_file.open(newline='', encoding='utf-8-sig') as fh:
            reader = csv.DictReader(fh, delimiter='\t')
            if len(set(reader.fieldnames or [])) != len(reader.fieldnames or []):
                raise ValueError('Duplicate sample TSV columns')
            rows = list(reader)
    else:
        rows = cfg['samples']
    if not isinstance(rows, list) or not rows:
        raise ValueError('At least one sample is required')
    samples = []
    seen_ids = set()
    seen_archives = set()
    for row in rows:
        _keys(row, SAMPLE_FIELDS, 'sample')
        sid = safe_id(row.get('sample_id', ''))
        aa_dir = _path(sample_root, row.get('aa_dir'))
        if sid.casefold() in seen_ids or aa_dir in seen_archives:
            raise ValueError(f'Duplicate sample ID or reused AA directory: {sid}')
        seen_ids.add(sid.casefold())
        seen_archives.add(aa_dir)
        build = row.get('reference_build') or ref.get('build')
        if not build:
            raise ValueError(f'{sid}: supply the reference build used by AA')
        sample = dict(row, sample_id=sid, aa_dir=aa_dir, reference_build=safe_id(build),
                      patient_id=row.get('patient_id') or '', cancer_type=row.get('cancer_type') or 'unspecified')
        scope = row.get('reconstruction_scope') or 'unknown'
        if scope not in {'whole_sample', 'selected_regions', 'unknown'}:
            raise ValueError(f'{sid}: reconstruction_scope must be whole_sample, selected_regions or unknown')
        sample['reconstruction_scope'] = scope
        for key in ('ac_dir', 'stages_json'):
            if row.get(key):
                sample[key] = _path(sample_root, row[key])
            else:
                sample.pop(key, None)
        if bool(sample.get('ac_dir')) != bool(sample.get('source_ac')):
            raise ValueError(f'{sid}: supply both ac_dir and source_ac for historical calls')
        if sample.get('source_ac'):
            safe_id(sample['source_ac'])
        samples.append(sample)
    return dict(reference_ac=reference_ac, ac_versions=versions, reference_repo=repo,
                runtimes=runtimes, samples=samples, manifest=str(path),
                samples_tsv=str(sample_file) if 'samples_tsv' in cfg else None)


def _input_paths(config):
    paths = [config['reference_repo'], config['manifest'], config['samples_tsv']]
    for r in config['runtimes'].values():
        paths.extend([str(Path(r['ac_script']).parent), str(Path(r['ac_python']).parent)])
        paths.extend(r['extra_path'])
        paths.extend(dep['path'] for dep in r.get('dependency_overrides', []))
        for locations in r.get('env', {}).values():
            paths.extend(locations.split(os.pathsep))
    for s in config['samples']:
        paths.extend(s.get(k) for k in ('aa_dir', 'ac_dir', 'stages_json'))
    return [Path(p).resolve() for p in paths if p]


def _archive_record(source, sample, ac, role):
    source = dict(source)
    scope = sample['reconstruction_scope']
    if scope != 'whole_sample':
        source.update(sample_complete=False, aa_scope=scope)
    return dict(source, reconstruction_scope=scope, sample_id=sample['sample_id'], patient_id=sample['patient_id'],
                cancer_type=sample['cancer_type'], aa_id=sample.get('aa_version') or 'archived',
                ac_id=ac, reference_build=sample['reference_build'], role=role)



def _reference_lengths(directory):
    """Use the chromosome lengths named by this AA reference, when supplied."""
    listing = directory / 'file_list.txt'
    if not listing.is_file():
        return None
    for line in listing.read_text().splitlines():
        words = line.partition('#')[0].split()
        if len(words) == 2 and words[0] == 'chrLen_file':
            index = directory / words[1]
            if not index.is_file():
                return None
            return {fields[0]: int(fields[1]) for line in index.read_text().splitlines()
                    if (fields := line.split())}
    return None


def _run_locked(cfg, out, check):
    from .cohort_ac import prepare_archive, classify_archive
    from .concordance_import import _ac_environment, _verify_ac_runtime

    panel = ac_panel()
    identity = hashlib.sha256(json.dumps([__version__, cfg, {v: panel[v] for v in cfg['ac_versions']}],
                                         sort_keys=True).encode()).hexdigest()
    state = out / 'cohort_run.json'
    if state.is_file():
        if json.loads(state.read_text())['identity'] != identity:
            raise ValueError('Output belongs to a different cohort/configuration; use a new directory')
    elif any(p.name != '.cohort.lock' for p in out.iterdir()):
        raise ValueError('Use a new directory or resume the original cohort run')
    else:
        atomic_json(state, dict(identity=identity, program_version=__version__, manifest=cfg['manifest'],
                                created_utc=now(), config=cfg, aa_executed=False))
    if not check:
        atomic_json(out / 'cohort_status.json', {'state': 'running', 'started_utc': now()})
    checks, records = [], []
    refrepo = Path(cfg['reference_repo'])
    versions = cfg['ac_versions']
    if check:
        for v in versions:
            error = ''
            try:
                runtime = cfg['runtimes'].get(v)
                if not runtime:
                    raise ValueError('No AC runtime configured')
                env = _ac_environment(runtime)
                env.update(AA_DATA_REPO=str(refrepo), MPLCONFIGDIR=str(out / 'runtime_checks' / 'mplcache'))
                for dep in runtime.get('dependency_overrides', []):
                    if digest(dep['path']) != dep['sha256']:
                        raise ValueError('Dependency checksum differs from the manifest: ' + dep['path'])
                evidence = _verify_ac_runtime(runtime, panel[v], env)
                atomic_json(out / 'runtime_checks' / (v + '.json'), evidence)
            except (OSError, ValueError, KeyError, RuntimeError) as exc:
                error = str(exc)
            checks.append(dict(stage='ac_environment', id=v, status='failed' if error else 'ok', reason=error))
    for i, sample in enumerate(cfg['samples'], 1):
        sid = sample['sample_id']
        print(f"[{i}/{len(cfg['samples'])}] {sid} | archived AA | AC {', '.join(versions)}", flush=True)
        location = out / 'imports' / sid
        archive, historical = prepare_archive(sid, sample, location, reference_build=sample['reference_build'],
                                              historical_entry=panel.get(sample.get('source_ac')),
                                              reference_lengths=_reference_lengths(refrepo / sample['reference_build']))
        checks.append(dict(stage='archive', id=sid, status=archive['status'], reason=archive.get('reason', '')))
        ref = {'build': sample['reference_build'], 'aa_data_repo': str(refrepo)}
        build_present = (refrepo / ref['build']).is_dir()
        if not build_present:
            checks.append(dict(stage='reference', id=sid, status='missing', reason='Missing reference build: ' + ref['build']))
        if historical:
            checks.append(dict(stage='historical_ac', id=sid, status=historical['status'], reason=historical.get('reason', '')))
            records.append(_archive_record(historical, sample, sample['source_ac'], 'historical'))
        if check:
            continue
        for version in versions:
            if build_present:
                row = classify_archive(archive, panel[version], cfg['runtimes'].get(version),
                                       ref, out / 'jobs' / sid / version)
            else:
                row = dict(status='missing', reason='Reference build directory missing', amplicons=[],
                           aa_identity=archive.get('aa_identity'), supported_labels=panel[version]['supported_classes'])
            records.append(_archive_record(row, sample, version, 'executed'))
            atomic_json(out / 'cohort_records.json', records)
            print(f"  AC {version} | {row['status']}", flush=True)
    table(out / 'input_check.tsv', checks)
    evaluated = checks if check else records
    complete = all(r['status'] in ACCEPTED for r in evaluated)
    if not check:
        _render_reports(out, records, cfg['reference_ac'])
        atomic_json(out / 'cohort_status.json', {
            'state': 'complete' if complete else 'partial', 'completed_utc': now(),
            'reference_ac': cfg['reference_ac'], 'records_sha256': digest(out / 'cohort_records.json'),
        })
        print(f"Cohort report: {out / 'cohort_report.html'}", flush=True)
    return 0 if complete else 2


def run_cohort(manifest, out, *, check=False):
    cfg = load_cohort_manifest(manifest)
    out = Path(out).resolve()
    for source in _input_paths(cfg):
        if out == source or out in source.parents or source in out.parents:
            raise ValueError('Choose a separate output directory outside input and runtime paths')
    out.mkdir(parents=True, exist_ok=True)
    with (out / '.cohort.lock').open('a+') as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError('Another process is already using this cohort output directory') from exc
        return _run_locked(cfg, out, check)

def _render_reports(out, records, reference_ac, *, synthetic=False):
    from .cohort_report import write_cohort_report
    from .cohort_html import write_cohort_html

    write_cohort_report(out, records, reference_ac)
    if synthetic:
        report = out / 'cohort_report.md'
        report.write_text('# 人工数据演示\n\n以下数值仅演示报告格式，未执行 AC，也没有使用患者数据。\n\n' + report.read_text())
    write_cohort_html(out)


def redraw_cohort(source, output=None):
    """Redraw a completed or partial cohort without executing a classifier."""
    source = Path(source).resolve()
    out = Path(output).resolve() if output else source
    with (source / '.cohort.lock').open('r') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        state = json.loads((source / 'cohort_status.json').read_text())
        payload = (source / 'cohort_records.json').read_bytes()
        if (state.get('state') not in {'complete', 'partial'}
                or state.get('records_sha256') != hashlib.sha256(payload).hexdigest()):
            raise ValueError('Cohort execution is incomplete or its saved classification records have changed')
        cfg = json.loads((source / 'cohort_run.json').read_text())['config']
        if state['reference_ac'] != cfg['reference_ac']:
            raise ValueError('Reference AC changed since classification')
        if output:
            if source == out or source in out.parents or out in source.parents:
                raise ValueError('Detached report needs a new separate directory')
            for p in _input_paths(cfg):
                if out == p or out in p.parents or p in out.parents:
                    raise ValueError('Detached report overlaps input or runtime paths')
            out.mkdir(parents=True, exist_ok=False)
        _render_reports(out, json.loads(payload), state['reference_ac'])
        if output:
            atomic_json(out / 'report_source.json', dict(source=str(source), records_sha256=state['records_sha256']))
