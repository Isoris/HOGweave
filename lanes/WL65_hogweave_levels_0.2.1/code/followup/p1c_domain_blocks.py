"""Phase 1c / 1d of the NLR follow-up (2026-12-07): domain-specific alignments and trees of subset NLR_S01, and a window screen.
    python -B -X utf8 p1c_domain_blocks.py prepare <out folder>
    python -B -X utf8 p1c_domain_blocks.py tree <out folder> <block>            (one IQ-TREE run; the pid is written to <block>.pid.txt)
    python -B -X utf8 p1c_domain_blocks.py compare <out folder> <levels_per_copy_NLR table> <P1_supported_sister_pairs table>

prepare  The untrimmed alignment of the subset (the alignment of the full tree) is cut into two blocks of columns:
           NBD = columns where the aligned residues of the domain-annotated Gar / Mac proteins lie in FISNA (PF14484), NACHT (PF05729),
                 NLRC4 HD2 (PF17776) or NOD2 winged helix (PF17779);   LRR = the same for leucine-rich repeats (PF13516).
         A column belongs to a block when at least half of the annotated proteins with a residue in the column have that residue inside a
         domain of the block. Columns with more than 50 % gaps over the 100 sequences are dropped; a sequence with fewer than 30 % of the
         block columns filled is left out of the block tree and listed. No new alignment is computed (same homology statement as the full tree).
tree     IQ-TREE 2.4.0 with the options of the tree lane (-m MFP -mset JTT,JTTDCMut,LG,WAG,Q.pfam -merit BIC -B 1000 -alrt 1000 -T 2 -seed 20261129).
compare  Gar-Mac sister pairs of each block tree against the full tree; per-record partner by block; 1d window screen on the trimmed alignment
         (nearest sequence by p-distance in windows of 150 columns, step 50): a screen for local changes of the nearest relative, NOT a test of gene conversion."""
import collections, csv, os, re, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p1_tree_evidence as P1
S01 = P1.S01DIR + r"\NLR_S01_17taxa_T1"
IQ = "F:/data/gene_trees_loci_2026-10-30/tools/iqtree/iqtree-2.4.0-Windows/bin/iqtree2.exe"
BLOCKS = {"NBD": ("PF14484", "PF05729", "PF17776", "PF17779"), "LRR": ("PF13516",)}
WIN, STEP = 150, 50


def leaf_tables():
    sm = [r for r in P1.rd(P1.SUBMAP) if r["subset_id"] == "NLR_S01"]
    return {r["leaf_id"]: r for r in sm}


def block_columns(aln, dom_of_leaf, blocks=None):
    """aln {leaf: aligned sequence}; dom_of_leaf {leaf: [(accession, start, end)] in residue coordinates of the ungapped protein} (annotated leaves only)
    -> {block: (columns of the block, columns kept)}; 0-based. A column belongs to a block when at least half of the annotated proteins with a
    residue in it have that residue inside a domain of the block; kept = at most 50 % gaps over all sequences."""
    blocks = blocks or BLOCKS; n = len(next(iter(aln.values())))
    inblock = {b: [0] * n for b in blocks}; filled = [0] * n
    for l, ds in dom_of_leaf.items():
        pos = 0
        for i, ch in enumerate(aln[l]):
            if ch in "-?":
                continue
            pos += 1; filled[i] += 1
            for b, accs in blocks.items():
                if any(a in accs and s <= pos <= e for a, s, e in ds):
                    inblock[b][i] += 1
    gapshare = [sum(1 for l in aln if aln[l][i] in "-?") / len(aln) for i in range(n)]
    res = {}
    for b in blocks:
        cols = [i for i in range(n) if filled[i] and inblock[b][i] / filled[i] >= 0.5]
        res[b] = (cols, [i for i in cols if gapshare[i] <= 0.5])
    return res


def window_nearest(aln, l, a, win=None):
    """nearest sequences of leaf l in the window that starts at column a (0-based): lowest p-distance over columns filled in both; a candidate needs
    half of the window columns filled in both. Every sequence at the lowest distance is returned (ties are kept, never broken by id order).
    -> None or (distance, sorted tied leaves, fewest columns compared among them)"""
    win = win or WIN; best = None; tied = []; ncmp = []
    for m in sorted(aln):
        if m == l:
            continue
        cmp_ = [(x, y) for x, y in zip(aln[l][a:a + win], aln[m][a:a + win]) if x not in "-?X" and y not in "-?X"]
        if len(cmp_) < win * 0.5:
            continue
        dist = sum(1 for x, y in cmp_ if x != y) / len(cmp_)
        if best is None or dist < best - 1e-12:
            best = dist; tied = [m]; ncmp = [len(cmp_)]
        elif abs(dist - best) <= 1e-12:
            tied.append(m); ncmp.append(len(cmp_))
    return None if best is None else (best, tied, min(ncmp))


def prepare(out):
    os.makedirs(out, exist_ok=True); aln = P1.fasta(S01 + ".aln.faa"); lm = leaf_tables(); n = len(next(iter(aln.values())))
    dom = collections.defaultdict(list)
    for r in P1.rd(P1.DOM):
        if r["analysis"] == "Pfam":
            dom[r["panel_protein_id"]].append((r["accession"], int(r["start"]), int(r["end"])))
    ann = [l for l in aln if lm[l]["seq_id"] in dom]
    bc = block_columns(aln, {l: dom[lm[l]["seq_id"]] for l in ann})
    rows = []; info = []
    for b in BLOCKS:
        cols, keep = bc[b]
        seqs = {l: "".join(aln[l][i] for i in keep) for l in aln}
        cov = {l: sum(1 for x in s if x not in "-?") / len(keep) for l, s in seqs.items()} if keep else {}
        use = sorted(l for l in seqs if cov[l] >= 0.3)
        d = os.path.join(out, b); os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, f"NLR_S01_{b}.faa"), "w", encoding="utf-8", newline="\n") as f:
            for l in use:
                f.write(f">{l}\n{seqs[l]}\n")
        info.append(dict(block=b, pfam=";".join(BLOCKS[b]), n_annotated_proteins_used=len(ann), columns_of_the_untrimmed_alignment=n, block_columns=len(cols), block_columns_kept=len(keep),
                         first_column=min(cols) + 1 if cols else "", last_column=max(cols) + 1 if cols else "", n_sequences_in_block_tree=len(use), n_sequences_left_out=len(seqs) - len(use),
                         sequences_left_out=";".join(sorted(l for l in seqs if l not in use)) or "none"))
        for l in sorted(seqs):
            rows.append(dict(block=b, leaf_id=l, seq_id=lm[l]["seq_id"], species=lm[l]["species"], copy_id=lm[l]["copy_id"] or "panel protein", filled_share_of_block_columns=round(cov[l], 3), in_block_tree="yes" if l in use else "no",
                             domain_rows_for_this_protein="yes" if lm[l]["seq_id"] in dom else "no"))
    H = ["source alignment: " + S01 + ".aln.faa (alignment of the full tree, untrimmed)", "domain table: " + P1.DOM]
    P1.wr(os.path.join(out, "P1c_block_definition_2026-12-07.tsv"), info, H)
    P1.wr(os.path.join(out, "P1c_block_coverage_per_leaf_2026-12-07.tsv"), rows, H)
    for i in info:
        print(i)


def tree(out, b):
    d = os.path.join(out, b); pre = os.path.join(d, f"NLR_S01_{b}")
    cmd = [IQ, "-s", pre + ".faa", "--prefix", pre, "-m", "MFP", "-mset", "JTT,JTTDCMut,LG,WAG,Q.pfam", "-merit", "BIC", "-B", "1000", "-alrt", "1000", "-T", "2", "-mem", "4G", "-seed", "20261129"]
    t0 = time.time(); p = subprocess.Popen(cmd, stdout=open(pre + ".stdout.txt", "w"), stderr=subprocess.STDOUT)
    open(pre + ".pid.txt", "w").write(f"{p.pid}\t{time.strftime('%Y-%m-%d %H:%M:%S')}\t{' '.join(cmd)}\n")
    rc = p.wait(); print(b, "iqtree exit", rc, round(time.time() - t0), "s"); sys.exit(rc)


def compare(out, levp, pairp):
    lev = {r["copy_id"]: r for r in P1.rd(levp)}; lm = leaf_tables(); full = P1.rd(pairp); full = [r for r in full if r["subset_id"] == "NLR_S01"]
    fullpairs = {frozenset([r["Gar_leaf"], r["Mac_leaf"]]): r for r in full}
    hap = {l: (r["copy_id"].split(":")[0] if r["copy_id"] else "") for l, r in lm.items()}
    row = {r["copy_id"] for r in P1.rd(P1.ROW)}
    res = {}; rows = []; H = ["full tree pairs: " + pairp, f"supported = SH-aLRT >= {P1.SH_MIN:g} AND UFBoot >= {P1.UF_MIN:g}"]
    for b in BLOCKS:
        tf = os.path.join(out, b, f"NLR_S01_{b}.treefile")
        if not os.path.exists(tf):
            print(b, "tree not found: not assessed"); continue
        nodes, root = P1.parse(open(tf, encoding="utf-8").read()); ch = P1.cherries(nodes, root); leaves = nodes[root]["leaves"]
        gm = {pr: s for pr, s in ch.items() if {hap.get(x) for x in pr} == {"Gar", "Mac"}}
        res[b] = (gm, leaves, ch)
        both = set(gm) & set(fullpairs)
        print(b, "leaves", len(leaves), "Gar-Mac sister pairs", len(gm), "supported", sum(1 for s in gm.values() if s[0] is not None and s[0] >= P1.SH_MIN and s[1] >= P1.UF_MIN), "| also pairs of the full tree", len(both), "of", len(fullpairs))
    part = lambda pairs, l: next((next(iter(pr - {l})) for pr in pairs if l in pr), None)
    for l in sorted(lm):
        if hap[l] not in ("Gar", "Mac"):
            continue
        pf = part(fullpairs, l); d = dict(leaf_id=l, copy_id=lm[l]["copy_id"], hap=hap[l], on_LG12_row="yes" if lm[l]["copy_id"] in row else "no",
                                          full_tree_partner=lm[pf]["copy_id"] if pf else "no Gar-Mac sister pair", full_tree_pair_supported=fullpairs[frozenset([l, pf])]["supported"] if pf else "no pair")
        for b in BLOCKS:
            if b not in res:
                d[f"{b}_tree_partner"] = "not assessed: no block tree"; d[f"{b}_pair_support"] = ""; d[f"{b}_same_partner_as_full_tree"] = "not assessed"; continue
            gm, leaves, ch = res[b]
            if l not in leaves:
                d[f"{b}_tree_partner"] = "not assessed: sequence left out of the block (fewer than 30 % of the block columns)"; d[f"{b}_pair_support"] = ""; d[f"{b}_same_partner_as_full_tree"] = "not assessed"; continue
            pb = part(gm, l); anyp = part(ch, l)
            d[f"{b}_tree_partner"] = lm[pb]["copy_id"] if pb else ("no Gar-Mac sister pair (sister leaf: " + (lm[anyp]["copy_id"] or lm[anyp]["species"]) + ")" if anyp else "no sister leaf (sister is a clade)")
            s = gm.get(frozenset([l, pb])) if pb else None
            d[f"{b}_pair_support"] = f"{s[0]}/{s[1]}" if s else ""
            d[f"{b}_same_partner_as_full_tree"] = ("yes" if pb == pf else "no: other partner" if pb and pf else "no: pair in one tree only") if (pb or pf) else "no pair in either tree"
        rows.append(d)
    if rows:
        P1.wr(os.path.join(out, "P1c_partner_by_block_2026-12-07.tsv"), rows, H + ["one row per Gar / Mac leaf of NLR_S01: the Gar-Mac sister-pair partner in the full tree and in each block tree"])
        for b in res:
            c = collections.Counter(r[f"{b}_same_partner_as_full_tree"] for r in rows); print(b, "partner vs full tree (all Gar/Mac leaves):", dict(c))
            c = collections.Counter(r[f"{b}_same_partner_as_full_tree"] for r in rows if r["on_LG12_row"] == "yes"); print(b, "partner vs full tree (LG12 row):", dict(c))
    # ---- 1d window screen on the trimmed alignment (ties kept; verify finding E)
    aln = P1.fasta(S01 + ".trim.faa"); n = len(next(iter(aln.values()))); ls = sorted(aln); wrows = []; summ = []
    starts = list(range(0, max(1, n - WIN + 1), STEP)); unwin = n - (starts[-1] + WIN)
    kcls = lambda l, m: "other-species copy" if hap[m] in ("Gar", "Mac") and hap[m] != hap[l] else "same-species copy" if hap[m] == hap[l] else "leaf of another species"
    for l in ls:
        if hap[l] not in ("Gar", "Mac"):
            continue
        base = dict(leaf_id=l, copy_id=lm[l]["copy_id"], hap=hap[l], on_LG12_row="yes" if lm[l]["copy_id"] in row else "no", n_windows=len(starts))
        ok = [(a, w) for a, w in ((a, window_nearest(aln, l, a)) for a in starts) if w]
        if not ok:
            summ.append(dict(base, n_windows_assessed=0, screen="not assessed: fewer than half of the window columns filled in every window")); continue
        cls = []; split = collections.Counter()
        for a, (dist, tied, ncmp) in ok:
            ks = sorted({kcls(l, m) for m in tied}); k = ks[0] if len(ks) == 1 else "tie between classes"
            cls.append(k)
            for x in ks:
                split[x] += 1 / len(ks)
            wrows.append(dict(leaf_id=l, copy_id=lm[l]["copy_id"], window_start_column=a + 1, window_end_column=min(a + WIN, n), n_nearest_at_equal_distance=len(tied), nearest_leaves=";".join(tied),
                              nearest_copies=";".join(lm[m]["copy_id"] or lm[m]["species"] for m in tied), nearest_class=k, classes_at_equal_distance=";".join(ks), fewest_columns_compared=ncmp, p_distance=round(dist, 4)))
        pf = part(fullpairs, l); unt = [x for x in cls if x != "tie between classes"]; sw = sum(1 for x, y in zip(unt, unt[1:]) if x != y)
        summ.append(dict(base, n_windows_assessed=len(ok), n_windows_tie_between_classes=cls.count("tie between classes"), n_untied_windows=len(unt),
                         untied__n_nearest_other_species_copy=unt.count("other-species copy"), untied__n_nearest_same_species_copy=unt.count("same-species copy"), untied__n_nearest_leaf_of_another_species=unt.count("leaf of another species"),
                         untied__share_nearest_other_species_copy=round(unt.count("other-species copy") / len(unt), 4) if unt else "no untied window",
                         ties_split__n_nearest_other_species_copy=round(split["other-species copy"], 2), ties_split__n_nearest_same_species_copy=round(split["same-species copy"], 2), ties_split__n_nearest_leaf_of_another_species=round(split["leaf of another species"], 2),
                         ties_split__share_nearest_other_species_copy=round(split["other-species copy"] / len(ok), 4),
                         n_distinct_nearest=len({m for a, (dist, tied, ncmp) in ok for m in tied}), n_changes_of_nearest_class_along_the_alignment_untied_windows=sw,
                         full_tree_partner_is_among_the_nearest_in_n_windows=sum(1 for a, (dist, tied, ncmp) in ok if pf in tied) if pf else "no Gar-Mac sister pair in the full tree",
                         screen=("nearest class changes along the alignment" if sw else "one nearest class over the alignment") + " (untied windows)"))
    allcols = [r["fewest_columns_compared"] for r in wrows]; wl = [r for r in wrows if r["copy_id"] in row]
    HW = ["alignment: " + S01 + f".trim.faa ({n} columns); windows of {WIN} columns, step {STEP} ({len(starts)} windows; the last {unwin} columns are in no window); nearest = lowest p-distance over columns filled in both; a window needs half of its columns filled in both sequences.",
          f"each candidate is compared on its own shared columns: fewest columns compared for a nearest sequence = {min(allcols)}; {sum(1 for x in allcols if x < 100)} of {len(allcols)} windows compare fewer than 100 shared columns "
          f"(leaves of the LG12 row: fewest {min(r['fewest_columns_compared'] for r in wl)}; {sum(1 for r in wl if r['fewest_columns_compared'] < 100)} of {len(wl)}).",
          f"TIES: {sum(1 for r in wrows if r['nearest_class'] == 'tie between classes')} of {len(wrows)} windows have nearest sequences of more than one class at equal distance (leaves of the LG12 row: {sum(1 for r in wl if r['nearest_class'] == 'tie between classes')} of {len(wl)}; "
          f"windows with more than one nearest sequence of any class: {sum(1 for r in wrows if r['n_nearest_at_equal_distance'] > 1)} of {len(wrows)}). Ties are never broken by id order: columns untied__* count untied windows only, "
          "columns ties_split__* give each class present in a tie an equal part of the window. Both are reported.",
          "SCREEN ONLY: a change of the nearest relative along the alignment is compatible with gene conversion, with domain-specific rates, with alignment gaps and with chance among close paralogues. It is not a test of gene conversion."]
    cols = list(max(summ, key=len)); summ = [{k: r.get(k, "not assessed") for k in cols} for r in summ]
    P1.wr(os.path.join(out, "P1d_window_nearest_per_window_2026-12-07.tsv"), wrows, HW)
    P1.wr(os.path.join(out, "P1d_window_screen_per_leaf_2026-12-07.tsv"), summ, HW)
    import statistics
    lg = [r for r in summ if r["on_LG12_row"] == "yes" and r["n_windows_assessed"]]
    med = lambda rs, k: round(statistics.median([r[k] for r in rs if not isinstance(r[k], str)]), 4) if [r for r in rs if not isinstance(r[k], str)] else "none"
    print("1d", HW[0][-150:]); print("1d", HW[1]); print("1d", HW[2][:330])
    print("1d LG12 leaves", len(lg), "| median windows", med(lg, "n_windows_assessed"), "| class changes along the alignment (untied windows):", sum(1 for r in lg if r["n_changes_of_nearest_class_along_the_alignment_untied_windows"]),
          "| nearest same-species in every untied window:", sum(1 for r in lg if r["untied__n_nearest_same_species_copy"] == r["n_untied_windows"]), "| nearest other-species in every untied window:", sum(1 for r in lg if r["untied__n_nearest_other_species_copy"] == r["n_untied_windows"]))
    for scope, rs in (("all LG12 leaves", lg), ("Gar", [r for r in lg if r["hap"] == "Gar"]), ("Mac", [r for r in lg if r["hap"] == "Mac"])):
        print("1d median share of windows with an other-species nearest |", scope, len(rs), "| untied windows only", med(rs, "untied__share_nearest_other_species_copy"), "| ties split", med(rs, "ties_split__share_nearest_other_species_copy"))


if __name__ == "__main__":
    {"prepare": lambda: prepare(sys.argv[2]), "tree": lambda: tree(sys.argv[2], sys.argv[3]), "compare": lambda: compare(sys.argv[2], sys.argv[3], sys.argv[4])}[sys.argv[1]]()
