import csv
from html.parser import HTMLParser
from pathlib import Path
import tempfile
import unittest

from ascompare.cohort_html import write_cohort_html


class Page(HTMLParser):
    def __init__(self, path):
        super().__init__()
        self.tags = []
        self.attrs = []
        self.text = []
        self.feed(path.read_text(encoding='utf-8'))

    def handle_data(self, text):
        self.text.append(text)

    def handle_starttag(self, tag, attrs):
        self.tags.append(tag)
        self.attrs.append(dict(attrs))


class CohortHTMLTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.out = self.base / 'report'
        self.out.mkdir()
        self.md = self.out / 'cohort_report.md'
        self.md.write_text('# AC 分类结果对照\n\n已锁定 **AC 2.0.1**。\n\n'
                           '| 版本 | 正向差异 |\n|---|---:|\n| 2.0.0 | 1/5 |\n', encoding='utf-8')

    def index(self, rows):
        with (self.out / 'figure_index.tsv').open('w', newline='', encoding='utf-8') as stream:
            writer = csv.writer(stream, delimiter='\t')
            writer.writerow(['figure', 'sample_id', 'reference_ac', 'page', 'path'])
            writer.writerows(rows)

    def test_existing_markdown_table_figure_and_local_download(self):
        png = self.out / 'cohort_ladder_ref_AC_2.0.1.png'
        png.touch()
        (self.out / 'unified_amplicon_calls.tsv').touch()
        self.index([['cohort_ladder', '', '2.0.1', '', png.name]])
        before = self.md.read_bytes()
        page = Page(write_cohort_html(self.out))
        self.assertEqual(self.md.read_bytes(), before)
        self.assertIn('table', page.tags)
        self.assertIn('strong', page.tags)
        self.assertIn('1/5', page.text)
        self.assertIn(png.name, [a.get('src') for a in page.attrs])
        self.assertIn('unified_amplicon_calls.tsv', [a.get('href') for a in page.attrs])
        self.assertNotIn('script', page.tags)

    def test_escape_and_keep_external_or_traversal_links_inert(self):
        self.md.write_text(
            '<script>alert(1)</script>\n[unsafe](javascript:alert) [bad](//host/x.png) '
            '[bad2](../secret.tsv) [encoded](%2e%2e/x) [fake](extra.svg) [out](input_check.tsv)',
            encoding='utf-8')
        outside = self.base / 'outside'
        outside.write_text('outside')
        (self.out / 'input_check.tsv').symlink_to(outside)
        (self.out / 'sample_figures').mkdir()
        (self.out / 'sample_figures' / 'sample.png').touch()
        self.index([['sample_classification', 'S"><img onerror=1>', '2.0.1', '"><script>', 'sample_figures/sample.png'],
                    ['cohort_ladder', '', '', '', 'https://example.invalid/leak.png']])
        page = Page(write_cohort_html(self.out))
        links = [a[k] for a in page.attrs for k in ('href', 'src') if k in a]
        self.assertEqual(set(links), {'sample_figures/sample.png', 'figure_index.tsv', 'cohort_report.md'})
        self.assertNotIn('script', page.tags)
        self.assertNotIn('img', page.tags)
        self.assertIn('S"><img onerror=1>', page.text)

    def test_large_sample_index_keeps_every_figure_page(self):
        folder = self.out / 'sample_figures'
        folder.mkdir()
        rows = []
        for ix in range(27):
            for page in (1, 2):
                path = folder / f'S{ix}_p{page}.png'
                path.touch()
                rows.append(['sample_classification', f'S{ix}', '2.0.1', page, str(path.relative_to(self.out))])
        self.index(rows)
        result = Page(write_cohort_html(self.out))
        self.assertEqual(result.tags.count('details'), 2)
        links = [a['href'] for a in result.attrs if 'href' in a and a['href'].startswith('sample_figures/')]
        self.assertCountEqual(links, [row[-1] for row in rows])
