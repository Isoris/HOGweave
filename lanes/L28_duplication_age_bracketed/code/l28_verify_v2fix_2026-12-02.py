"""Verify L28_FIG_duplication_landscape_2026-12-01_LA_v2fix_2026-12-02. Writes RESULTS/VERIFY_L28_FIG_duplication_landscape_v2fix_2026-12-02.tsv.
usage: python -B l28_verify_v2fix_2026-12-02.py"""
import collections, json, os, sys
sys.dont_write_bytecode = True
import pymupdf
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(os.path.dirname(HERE), 'RESULTS'); sys.path.insert(0, HERE)
from figfix_verify_lib_v2fix import *
from banded_png_v2fix import wait_ram
TAG = 'v2fix_2026-12-02'; r = lambda n: os.path.join(RES, n)
OLD = 'L28_FIG_duplication_landscape_2026-12-01_LA'; NEW = OLD + '_' + TAG
REC = {r('L28_duplication_nodes_2026-12-01.tsv'): '7cc81f446132538013d25086957e19b4', r('L28_profile_rows_2026-12-01.tsv'): '325bb6efe6e8fcf1f1ba0f0ba9545887',
       r(OLD + '.png'): '15edb95e395736094edb9096ae340ef9', r(OLD + '.pdf'): 'a35dbf9518e37bdab97037f75aba0ef6', r(OLD + '_source_data.tsv'): 'dc995658ed65ef2715484e72b6476ba9',
       os.path.join(HERE, 'l28_figure.py'): 'de3214091e6d230844c058fa9b895032'}
R = Report()
for f, m in REC.items(): R.add('SRC-' + os.path.basename(f), 'input / earlier file untouched (md5 recorded before the rebuild)', m, md5(f), md5(f) == m)

# ---- run of record
info = json.load(open(r('L28_run_info_2026-12-01.json'), encoding='utf-8'))
firsts = [open(r(n), encoding='utf-8').readline().split('.')[0] for n in ('L28_duplication_nodes_2026-12-01.tsv', 'L28_profile_rows_2026-12-01.tsv')]
R.add('RECORD', 'tables drawn (tag 2026-12-01) carry the label RUN OF RECORD (run info + first line of both tables)', 'RUN OF RECORD x3', [info['label']] + firsts,
      info['label'] == 'RUN OF RECORD' and all(f == '# RUN OF RECORD' for f in firsts))
first_test = open(r('L28_duplication_nodes_2026-11-30_TEST.tsv'), encoding='utf-8').readline().split('.')[0]
R.add('NEG-RECORD', 'same label test on the node table of tag 2026-11-30_TEST', '# RUN OF RECORD', first_test, first_test == '# RUN OF RECORD', neg=True)

# ---- data: every mark and bar segment identical to the 1 Dec source data
body = lambda p: [l for l in open(p, encoding='utf-8').read().splitlines() if not l.startswith('#')]
a, b = body(r(OLD + '_source_data.tsv')), body(r(NEW + '_source_data.tsv'))
R.add('DATA-source', f'source-data rows of v2fix ({len(b)}) = rows of the 1 Dec figure ({len(a)}), header comment aside (marks, bounds, jitter y, bar counts)', 'identical', 'identical' if a == b else 'different', a == b and len(a) > 500)
b2 = list(b); b2[500] = b2[500] + '1'
R.add('NEG-DATA-source', 'same test with one character added to row 500 of the v2fix rows (in memory)', 'identical', 'different', a == b2, neg=True)


def shapes(pdf):
    c = collections.Counter()
    for d in pymupdf.open(pdf)[0].get_drawings():
        rc = d['rect']; c[(d['type'], str(d.get('fill')), str(d.get('color')), round(rc.x0, 1), round(rc.y0, 1), round(rc.x1, 1), round(rc.y1, 1))] += 1
    return c


so, sn = shapes(r(OLD + '.pdf')), shapes(r(NEW + '.pdf'))
R.add('DATA-shapes', f'vector shapes of the 1 Dec PDF ({sum(so.values())}) = shapes of the v2fix PDF ({sum(sn.values())}): type, colours, bounding box to 0.1 pt; shapes in one only',
      (0, 0), (sum((so - sn).values()), sum((sn - so).values())), so == sn and sum(so.values()) > 500)

# ---- text
words = lambda pdf: collections.Counter(w[4] for w in pymupdf.open(pdf)[0].get_text('words'))
wo, wn = words(r(OLD + '.pdf')), words(r(NEW + '.pdf')); gone = sorted((wo - wn).elements()); came = sorted((wn - wo).elements())
R.add('TXT-gone', 'words of the 1 Dec PDF missing in v2fix', sorted('- TEST TREES, NOT THE RUN OF RECORD TRIM16-like:'.split()), gone, gone == sorted('- TEST TREES, NOT THE RUN OF RECORD TRIM16-like:'.split()))
R.add('TXT-new', 'words new in v2fix', ['TRIM', 'family:'], came, came == ['TRIM', 'family:'])
txt = ' '.join(w[4] for w in pymupdf.open(r(NEW + '.pdf'))[0].get_text('words'))
R.add('TXT-title', '"TEST TREES" / "TRIM16-like" not on the figure; "TRIM family: duplication nodes" present', 'absent, absent, present',
      ('TEST' in txt, 'TRIM16' in txt, 'TRIM family: duplication nodes' in txt), 'TEST' not in txt and 'TRIM16' not in txt and 'TRIM family: duplication nodes' in txt)
txt0 = ' '.join(w[4] for w in pymupdf.open(r(OLD + '.pdf'))[0].get_text('words'))
R.add('NEG-TXT-title', 'same test on the 1 Dec PDF', 'absent, absent, present', ('TEST' in txt0, 'TRIM16' in txt0), 'TEST' not in txt0 and 'TRIM16' not in txt0, neg=True)
ev = EVAL.findall(txt); R.add('TXT-evaluative', 'evaluative or parent word', 'none', ev or 'none', not ev)

# ---- picture
wait_ram(0.8)
png_checks(R, r(NEW + '.png'), r(NEW + '.pdf'), size_expected=(12000, 12480))
from PIL import Image
d0 = Image.open(r(OLD + '.png')).info['dpi'][0]
R.add('NEG-PNG-dpi', 'dpi test on the 1 Dec PNG', 1200, round(d0, 1), abs(d0 - 1200) < 1, neg=True)
sys.exit(1 if R.write(r(f'VERIFY_L28_FIG_duplication_landscape_{TAG}.tsv'), [r(NEW + '.png'), r(NEW + '.pdf'), r(NEW + '_source_data.tsv')]) else 0)
