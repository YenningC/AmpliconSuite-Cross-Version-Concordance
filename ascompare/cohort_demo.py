"""Render a clearly labelled, synthetic fixed-AA multi-AC example without external software."""
from pathlib import Path

from .cohort import _render_reports, ac_panel


def demo(output):
    out = Path(output).resolve()
    out.mkdir(parents=True, exist_ok=False)
    panel = ac_panel()
    records = []
    for i in range(2):
        sample = f'SYNTHETIC_0{i + 1}'
        for version in ('1.5.2', '2.0.1'):
            reference = version == '2.0.1'
            label = 'ecDNA' if reference and i == 0 else 'Linear'
            end = 2100 if reference and i == 0 else 2000
            intervals = [['chr1', 1000, end]]
            records.append(dict(sample_id=sample, patient_id=sample, cancer_type='EXAMPLE',
                                reference_build='hg19', aa_identity=sample, aa_id='synthetic_archive',
                                sample_complete=True, aa_scope='native_summary_matched', reconstruction_scope='whole_sample',
                                ac_id=version, status='ok', reason='Synthetic example; AC was not executed',
                                supported_labels=panel[version]['supported_classes'], role='executed',
                                ac_executed=False, amplicons=[dict(amplicon_id='amplicon1', status='ok',
                                labels=[label], intervals=intervals, label_intervals={label: intervals})]))
    _render_reports(out, records, '2.0.1', synthetic=True)
    print(f"Synthetic example: {out / 'cohort_report.html'}")
