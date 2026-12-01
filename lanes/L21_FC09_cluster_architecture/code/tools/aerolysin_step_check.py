"""Check of one open pilot question (W37 report finding 5): the aerolysin cluster of the C. macrocephalus haplotype repeats
every 11.76 kb, but three steps are about 22.2 kb and one 39.0 kb. Do the long steps hold an unannotated copy of the gene or
of the repeat unit? Exact shared 20-mers (both strands) between a reference piece and 1-kb windows of every step.
Reads the assembly FASTA through its .fai (one chromosome interval). Descriptive; no call."""
import sys
FA = r"D:\fClaHyb_v1.0.2_2026-11-29\fClaHyb_v1.0.2_Mac_LG.fa"
CH = "C_mac_LG02"
GENES = [(35448175, 35449161), (35459938, 35460940), (35471699, 35472701), (35493962, 35494964), (35505686, 35506688),
         (35517411, 35518413), (35529175, 35530177), (35551436, 35552438), (35590479, 35591481), (35612688, 35613690)]   # start0, end of the 10 members
K = 20


def fetch(ch, s, e):
    for line in open(FA + ".fai"):
        n, ln, off, lb, lw = line.split("\t")[:5]
        if n == ch:
            ln, off, lb, lw = int(ln), int(off), int(lb), int(lw)
            with open(FA, "rb") as fh:
                fh.seek(off + s // lb * lw + s % lb)
                raw = fh.read((e - s) // lb * lw + lw + lb)
            return raw.replace(b"\n", b"").replace(b"\r", b"")[:e - s].decode().upper()
    raise KeyError(ch)


def rc(x):
    return x[::-1].translate(str.maketrans("ACGT", "TGCA"))


def kmers(x):
    return {x[i:i + K] for i in range(len(x) - K + 1) if "N" not in x[i:i + K]}


lo, hi = GENES[0][0] - 2000, GENES[-1][1] + 2000
seq = fetch(CH, lo, hi)
gene = seq[GENES[1][0] - lo:GENES[1][1] - lo]                        # member 2 (complete model) as the gene reference
unit = seq[GENES[1][0] - lo:GENES[2][0] - lo]                        # gene 2 start to gene 3 start = one 11.76-kb unit
gk = kmers(gene) | kmers(rc(gene))
uk = kmers(unit) | kmers(rc(unit))
out = open(sys.argv[1], "w", encoding="utf-8", newline="\n")
out.write("# aerolysin cluster, C. macrocephalus haplotype, %s:%d-%d (assembly v1.0.2); exact shared %d-mers, both strands\n" % (CH, lo, hi, K))
out.write("# reference gene = member 2 (%d bp); reference unit = start of member 2 to start of member 3 (%d bp)\n" % (len(gene), len(unit)))
out.write("step\tfrom_member\tto_member\tstart_to_start_bp\tintergenic_bp\tN_bp\tshare_of_intergenic_20mers_in_the_unit\twindows_1kb\twindows_with_gene_20mers_ge50\tbest_window_gene_20mers\tbest_window_start0\tstep_over_unit\n")
for i in range(len(GENES) - 1):
    a, b = GENES[i][1], GENES[i + 1][0]
    s = seq[a - lo:b - lo]
    km = [s[j:j + K] for j in range(len(s) - K + 1)]
    inu = sum(1 for x in km if x in uk) / max(1, len(km))
    best, bpos, nwin, nhit = 0, -1, 0, 0
    for w in range(0, max(1, len(s) - 1000 + 1), 250):
        c = sum(1 for j in range(w, min(w + 1000, len(s)) - K + 1) if s[j:j + K] in gk)
        nwin += 1
        nhit += c >= 50
        if c > best:
            best, bpos = c, a + w
    out.write("%d\t%d\t%d\t%d\t%d\t%d\t%.3f\t%d\t%d\t%d\t%d\t%.2f\n" % (i + 1, i + 1, i + 2, GENES[i + 1][0] - GENES[i][0], b - a, s.count("N"), inu, nwin, nhit, best, bpos,
                                                                (GENES[i + 1][0] - GENES[i][0]) / len(unit)))
out.close()
print(open(sys.argv[1]).read())
