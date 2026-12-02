"""L28 duplication-age figure ([NEW: Supplementary Fig. DUP-AGE], ledger row RP04), v2fix 2026-12-02 (figure-fix lane).
Rebuilt from the tables of the run of record (tag 2026-12-01; the node table and L28_run_info_2026-12-01.json carry the
label RUN OF RECORD, checked here before anything is drawn; otherwise the script stops with {data version}).
l28_figure.py (md5 checked) is read, the replacements in PATCH are applied to its text, and the patched text is run with
--tag 2026-12-01 --ensemble LA. Marks, counts and the seed of the vertical jitter are those of l28_figure.py.
usage: python -B l28_figure_v2fix_2026-12-02.py [preview]"""
import hashlib, json, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(os.path.dirname(HERE), 'RESULTS'); sys.path.insert(0, HERE)
TAG = 'v2fix_2026-12-02'; SRC = os.path.join(HERE, 'l28_figure.py'); SRC_MD5 = 'de3214091e6d230844c058fa9b895032'
PREVIEW = 'preview' in sys.argv[1:]
PATCH = [
    ('title: the label "TEST TREES, NOT THE RUN OF RECORD" removed (the 1 Dec tables are the run of record)',
     'fig.suptitle("Duplication brackets (node names, not dates) - TEST TREES, NOT THE RUN OF RECORD\\n" + f"{ens_name}; segments = bracket, arrows = one-sided", fontsize=12, y=0.985)',
     'fig.suptitle("Duplication brackets (node names, not dates)\\n" + f"{ens_name}; segments = bracket, arrows = one-sided", fontsize=12, y=0.985)'),
    ('panel title: "TRIM family" (the family as a whole), was "TRIM16-like"',
     'ax.set_title(f"{L.FAMNAME[fam]}: duplication nodes", fontsize=12, loc="left")',
     'ax.set_title(f"{dict(TRIM=\'TRIM family\').get(fam, L.FAMNAME[fam])}: duplication nodes", fontsize=12, loc="left")'),
    ('output names carry the v2fix tag', 'out = os.path.join(RES, f"L28_FIG_duplication_landscape_{a.tag}_{a.ensemble}")',
     'out = os.path.join(RES, f"L28_FIG_duplication_landscape_{a.tag}_{a.ensemble}_v2fix_2026-12-02")'),
    ('1200-dpi PNG rasterised in bands from the vector PDF of this build (was a 500-dpi Agg PNG)', 'fig.savefig(out + ".png", dpi=500); fig.savefig(out + ".pdf")',
     '''import banded_png_v2fix as BP
    if PREVIEW:
        fig.savefig(out + "_preview.png", dpi=110); raise SystemExit("preview written")
    BP.wait_ram(0.8); fig.savefig(out + ".pdf")
    import rasterise_pdf_1200_v2fix as RP          # dashed "Gar-Mac split" lines and hatched NEG- bars: raster from the vector PDF (band-independent)
    RP.run(dict(pdf=out + ".pdf", pdf_md5_recorded=RP.md5(out + ".pdf"), out=out + ".png"))'''),
    ('header line of the source-data table', 'one row per mark (landscape) or per bar segment (profile). TEST TREES, NOT THE RUN OF RECORD unless the tag says otherwise.",',
     'one row per mark (landscape) or per bar segment (profile). RUN OF RECORD (tables of tag 2026-12-01).",'),
]


def record_check():
    info = json.load(open(os.path.join(RES, 'L28_run_info_2026-12-01.json'), encoding='utf-8'))
    first = open(os.path.join(RES, 'L28_duplication_nodes_2026-12-01.tsv'), encoding='utf-8').readline()
    first_p = open(os.path.join(RES, 'L28_profile_rows_2026-12-01.tsv'), encoding='utf-8').readline()
    ok = info.get('label') == 'RUN OF RECORD' and info['args'].get('record') is True and first.startswith('# RUN OF RECORD') and first_p.startswith('# RUN OF RECORD')
    if not ok:
        raise SystemExit('{data version} the tables of tag 2026-12-01 do not all carry the label RUN OF RECORD: title not changed, figure not rebuilt')
    return info


if __name__ == '__main__':
    info = record_check()
    raw = open(SRC, 'rb').read()
    if hashlib.md5(raw).hexdigest() != SRC_MD5: raise SystemExit('{execution version} l28_figure.py md5 differs from the recorded script: stop')
    s = raw.decode('utf-8').replace('\r\n', '\n')
    for what, a, b in PATCH:
        if s.count(a) != 1: raise SystemExit(f'patch target found {s.count(a)} times: {a[:60]}')
        s = s.replace(a, b)
    with open(os.path.join(RES, f'CHANGED_L28_FIG_duplication_landscape_2026-12-01_LA_{TAG}.md'), 'w', encoding='utf-8', newline='\n') as o:
        o.write(f'# CHANGED: L28_FIG_duplication_landscape_2026-12-01_LA, {TAG}\n\nSource: code/l28_figure.py (md5 {SRC_MD5}) run with --tag 2026-12-01 --ensemble LA and the replacements below. '
                f'Run of record: L28_run_info_2026-12-01.json label "{info["label"]}", trees {info["args"]["trees_dir"]}, B4 {info["args"]["b4"]}. Tables, marks, counts: unchanged.\n\n')
        for i, (what, a, b) in enumerate(PATCH, 1): o.write(f'{i}. {what}\n   - was: `{a}`\n   - now: `{b}`\n')
        o.write('\nNot changed: canvas 10 x 10.4 in, colours, lane and axis labels, the POS- line (L28_control_POS_cells_2026-11-30.tsv; POS- does not depend on the trees).\n')
    sys.argv = [SRC, '--tag', '2026-12-01', '--ensemble', 'LA']
    exec(compile(s, SRC + ' + PATCH', 'exec'), {'__name__': '__main__', '__file__': SRC, 'PREVIEW': PREVIEW})
