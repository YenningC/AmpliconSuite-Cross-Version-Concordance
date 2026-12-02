"""Render the generated cohort Markdown and its local figure index without JavaScript."""
from __future__ import annotations

import csv
from html import escape
from pathlib import Path, PurePosixPath
import re
from tempfile import NamedTemporaryFile

_TABLES = {
    'unified_amplicon_calls.tsv': '参考 AC 的统一分类',
    'amplicon_changes.tsv': '逐扩增子分类与区段变化',
    'sample_pairs.tsv': '逐样本配对结果',
    'cohort_concordance.tsv': '队列和癌种统计',
    'amplicon_calls.tsv': '各 AC 版本的原始分类标签',
    'classification_runs.tsv': '运行状态及缺失原因',
    'historical_label_changes.tsv': '历史标签对照',
    'input_check.tsv': '输入检查',
    'figure_index.tsv': '全部图页索引',
}
_INLINE = re.compile(r'\*\*([^*\n]+)\*\*|\[([^\]\n]+)\]\(([^)\n]+)\)')
_SEP = re.compile(r':?-{3,}:?')
_PATH = re.compile(r'[a-zA-Z0-9_.~/\-]+')
_STYLE = """
:root{color-scheme:light;font:16px/1.65 "Source Sans 3","PingFang SC","Microsoft YaHei",sans-serif;color:#202c33;background:#f4f6f7}
*{box-sizing:border-box}
body{margin:0}
main{background:white;margin:2rem auto;padding:2.2rem 3rem 3rem;max-width:72rem;border:1px solid #dce2e5}
h1{font-size:clamp(1.6rem,4vw,2.25rem);margin:.2rem 0 .8rem;line-height:1.25}
h2{font-size:1.3rem;margin:2rem 0 .7rem}
p{max-width:78ch;margin:.7rem 0}
a{color:#175b70;text-underline-offset:.18em}
a:focus-visible,summary:focus-visible{outline:2px solid #116985;outline-offset:.15em}
strong{color:#143f50}
.scroll{overflow-x:auto;margin:1.2rem 0}
table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}
th,td{padding:.5rem .7rem;text-align:left;border-bottom:1px solid #e0e6e9}
th{background:#eff4f5;color:#2a414c;line-height:1.4;font-size:.92rem;white-space:normal}
tbody tr:nth-child(even){background:#fafbfc}
td.num,th.num{text-align:right}
td.num{white-space:nowrap}
figure{margin:0}
figure img{display:block;max-width:100%;height:auto}
figcaption{font-size:.9rem;color:#54626b}
details{border-top:1px solid #e0e6e9;padding:.5rem 0}
summary{cursor:pointer;font-weight:600}
.page{display:inline-block;margin-right:.8rem}
ul.files{padding-left:1.2rem;columns:2;column-gap:2rem}
li{break-inside:avoid;padding:.12rem 0}
@media(max-width:760px){main{margin:0;padding:1.2rem 1rem;border:none}
th,td{padding:.4rem .45rem}
ul.files{columns:1}}
@media print{@page{margin:15mm}
body,main{background:white}
main{border:none;max-width:none;margin:0;padding:0}
.scroll{overflow:visible}
table{font-size:9pt}
thead{display:table-header-group}
tr,figure{break-inside:avoid}
h1,h2,figcaption{break-after:avoid}
a{color:inherit}
img{max-height:180mm;object-fit:contain}
.sample-index,.files-index{break-before:auto}}
"""


def _href(out, value):
    # The renderer links only known local artifacts. The same policy also covers
    # externally edited Markdown/index files and symlinks in the output directory.
    if not isinstance(value, str) or not _PATH.fullmatch(value):
        return None
    path = PurePosixPath(value)
    if path.is_absolute() or '..' in path.parts or value != path.as_posix():
        return None
    if len(path.parts) == 1:
        allowed = (value in _TABLES or value == 'cohort_report.md' or
                   re.fullmatch(r'cohort_ladder(?:_ref_AC_[a-zA-Z0-9_.-]+)?\.png', value))
    else:
        allowed = len(path.parts) == 2 and path.parts[0] == 'sample_figures' and path.suffix == '.png'
    if not allowed:
        return None
    try:
        target = (out / value).resolve(strict=True)
    except (OSError, RuntimeError):
        return None
    return value if out in target.parents and target.is_file() else None


def _inline(line, out):
    chunks = []
    pos = 0
    for m in _INLINE.finditer(line):
        chunks.append(escape(line[pos:m.start()]))
        if m[1]:
            chunks.append('<strong>' + escape(m[1]) + '</strong>')
        else:
            label = escape(m[2])
            href = _href(out, m[3])
            chunks.append(f'<a href="{escape(href, quote=True)}">{label}</a>' if href else label)
        pos = m.end()
    return ''.join(chunks) + escape(line[pos:])


def _cells(line):
    return [col.strip() for col in line.strip().strip('|').split('|')]


def _markdown(md, out):
    """Render the headings, paragraphs, and GFM tables emitted by cohort_report."""
    result = []
    lines = md.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        i += 1
        if not line:
            continue
        if line.startswith(('# ', '## ')):
            level = 1 if line.startswith('# ') else 2
            result.append(f'<h{level}>{_inline(line[level+1:], out)}</h{level}>')
        elif line.startswith('|') and i < len(lines) and lines[i].lstrip().startswith('|'):
            header, fmt = _cells(line), _cells(lines[i])
            if len(header) != len(fmt) or not all(_SEP.fullmatch(col) for col in fmt):
                result.append('<p>' + _inline(line, out) + '</p>')
                continue
            i += 1
            numeric = [' class="num"' if col.endswith(':') else '' for col in fmt]
            headings = ''.join(f'<th scope="col"{cl}>{_inline(val, out)}</th>' for val, cl in zip(header, numeric))
            result.append('<div class="scroll"><table><thead><tr>' + headings + '</tr></thead><tbody>')
            while i < len(lines) and lines[i].lstrip().startswith('|'):
                cells = _cells(lines[i])
                if len(cells) != len(header):
                    break
                values = ''.join(f'<td{cl}>{_inline(val, out)}</td>' for val, cl in zip(cells, numeric))
                result.append('<tr>' + values + '</tr>')
                i += 1
            result.append('</tbody></table></div>')
        elif line.startswith('[版本天梯图]('):
            # These Markdown footer links are presented in the typed indexes below.
            continue
        else:
            result.append('<p>' + _inline(line, out) + '</p>')
    return '\n'.join(result)


def _figures(out):
    if not _href(out, 'figure_index.tsv'):
        return ''
    samples = {}
    ladders = []
    with (out/'figure_index.tsv').open(encoding='utf-8', newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            href = _href(out, row.get('path'))
            if not href:
                continue
            if row.get('figure') == 'cohort_ladder' and href.startswith('cohort_ladder'):
                ladders.append((href, row.get('reference_ac') or ''))
            elif row.get('figure') == 'sample_classification' and href.startswith('sample_figures/'):
                sample = row.get('sample_id') or ''
                page = row.get('page') or ''
                samples.setdefault(sample, []).append((href, page))
    body = []
    if ladders:
        body.append('<section><h2>队列版本天梯图</h2>')
        for href, ref in ladders:
            label = escape(f'各 AC 版本与参考 AC {ref} 的一致性')
            body.append(f'<figure><a href="{href}"><img src="{href}" alt="{label}"></a>'
                        '<figcaption>点击图可查看原图。</figcaption></figure>')
        body.append('</section>')
    if samples:
        body.append('<section class="sample-index"><h2>样本分类图</h2>')
        items = list(samples.items())
        for offset in range(0, len(items), 25):
            group = items[offset:offset+25]
            if len(items) > 25:
                body.append(f'<details><summary>样本 {offset+1}–{offset+len(group)}</summary>')
            body.append('<div class="scroll"><table><thead><tr><th scope="col">样本</th>'
                        '<th scope="col">分类图</th></tr></thead><tbody>')
            for sample, figures in group:
                links = ' '.join(f'<a class="page" href="{href}">第 {escape(page)} 页</a>'
                                 for href, page in figures)
                body.append(f'<tr><th scope="row">{escape(sample)}</th><td>{links}</td></tr>')
            body.append('</tbody></table></div>')
            if len(items) > 25:
                body.append('</details>')
        body.append('</section>')
    return '\n'.join(body)


def write_cohort_html(out: Path):
    """Write cohort_report.html next to its source Markdown and relative artifacts."""
    out = Path(out).resolve()
    if not _href(out, 'cohort_report.md'):
        raise FileNotFoundError('Local cohort_report.md is required to render HTML')
    md = (out / 'cohort_report.md').read_text(encoding='utf-8')
    files = {**_TABLES, 'cohort_report.md': 'Markdown 版报告'}
    file_links = ''.join(f'<li><a href="{name}">{escape(label)}</a></li>'
                         for name, label in files.items() if _href(out, name))
    policy = "default-src 'none'; img-src 'self' file:; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'"
    page = (f'<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">'
            f'<meta http-equiv="Content-Security-Policy" content="{policy}">'
            '<meta name="viewport" content="width=device-width, initial-scale=1">'
            '<title>AC 分类结果对照</title><style>' + _STYLE + '</style></head><body><main>'
            + _markdown(md, out) + _figures(out) + '<section class="files-index"><h2>数据与报告文件</h2>'
            + '<ul class="files">' + file_links + '</ul></section></main></body></html>\n')
    dest = out / 'cohort_report.html'
    staged = NamedTemporaryFile('w', encoding='utf-8', dir=out, delete=False)
    temp = Path(staged.name)
    try:
        with staged:
            staged.write(page)
        temp.replace(dest)
    finally:
        temp.unlink(missing_ok=True)
    return dest
