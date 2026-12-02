# A synthetic genome with spliced genes, read pairs from their transcripts,
# and independent readers of STAR's outputs for the star suite.
import gzip
import os
import random
import struct
import tempfile

_dir = None


def tmp_path(name):
    global _dir
    if _dir is None:
        _dir = tempfile.mkdtemp(prefix="star-test-")
    return os.path.join(_dir, name)


def _rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


# gene: (contig, strand, exons as 0-based [start, end))
GENES = {
    "g1": ("c1", "+", [(1000, 1400), (2400, 2800), (4000, 4500)]),
    "g2": ("c1", "-", [(10000, 10600), (11500, 12000)]),
    "g3": ("c2", "+", [(3000, 3700), (5200, 5900)]),
}


def write_inputs(seed):
    """genome.fa, genes.gtf and r_1.fq / r_2.fq (pairs from transcripts) in
    a fresh directory, which is returned."""
    rng = random.Random(seed)
    d = tmp_path("in%d" % seed)
    os.makedirs(d, exist_ok=True)
    seqs = {"c1": [rng.choice("ACGT") for _ in range(30000)], "c2": [rng.choice("ACGT") for _ in range(20000)]}
    for c, s, exons in GENES.values():
        for (a, b), (x, y) in zip(exons, exons[1:]):
            donor, acceptor = ("GT", "AG") if s == "+" else ("CT", "AC")
            seqs[c][b : b + 2] = list(donor)
            seqs[c][x - 2 : x] = list(acceptor)
    seqs = {c: "".join(v) for c, v in seqs.items()}
    with open(os.path.join(d, "genome.fa"), "w") as f:
        for c, s in seqs.items():
            f.write(">%s\n" % c)
            for i in range(0, len(s), 60):
                f.write(s[i : i + 60] + "\n")
    with open(os.path.join(d, "genes.gtf"), "w") as f:
        for g, (c, s, exons) in GENES.items():
            t = "t" + g[1:]
            for a, b in exons:
                f.write('%s\tsim\texon\t%d\t%d\t.\t%s\t.\tgene_id "%s"; transcript_id "%s";\n' % (c, a + 1, b, s, g, t))
    txs = []
    for c, s, exons in GENES.values():
        t = "".join(seqs[c][a:b] for a, b in exons)
        txs.append(_rc(t) if s == "-" else t)
    with open(os.path.join(d, "r_1.fq"), "w") as f1, open(os.path.join(d, "r_2.fq"), "w") as f2:
        for i in range(3000):
            t = rng.choice(txs)
            ins = rng.randint(200, 350)
            p = rng.randrange(0, len(t) - ins)
            frag = t[p : p + ins]
            m1, m2 = frag[:75], _rc(frag)[:75]
            f1.write("@p%d\n%s\n+\n%s\n" % (i, m1, "I" * 75))
            f2.write("@p%d\n%s\n+\n%s\n" % (i, m2, "I" * 75))
    return d


def nfcore_sa_bases(n):
    """nf-core's gawk: printf "%.0f" of min(14, log2(n) / 2 - 1)."""
    import math
    x = math.log(n) / math.log(2) / 2 - 1
    return int("%.0f" % (14 if x > 14 else x))


def annotated_introns():
    """(contig, first intron base, last intron base), 1-based, as SJ.out.tab
    writes them."""
    out = []
    for c, s, exons in GENES.values():
        for (a, b), (x, y) in zip(exons, exons[1:]):
            out.append((c, b + 1, x))
    return sorted(out)


def junctions(path):
    """Annotated junctions STAR reports with reads: (contig, start, end)."""
    out = []
    with open(path) as f:
        for line in f:
            c, a, b, strand, motif, annotated, uniq, multi, overhang = line.split("\t")
            if annotated == "1" and int(uniq) + int(multi) > 0:
                out.append((c, int(a), int(b)))
    return sorted(out)


def _bam_records(path):
    data = gzip.open(path).read()
    if data[:4] != b"BAM\x01":
        raise ValueError("not a BAM file: " + path)
    l_text = struct.unpack_from("<i", data, 4)[0]
    at = 8 + l_text
    n_ref = struct.unpack_from("<i", data, at)[0]
    at += 4
    refs = []
    for _ in range(n_ref):
        l = struct.unpack_from("<i", data, at)[0]
        refs.append(data[at + 4 : at + 4 + l - 1].decode())
        at += 4 + l + 4
    while at < len(data):
        size = struct.unpack_from("<i", data, at)[0]
        rec = data[at + 4 : at + 4 + size]
        ref, pos, l_name, mapq, bin_, n_cigar, flag = struct.unpack_from("<iiBBHHH", rec, 0)
        name = rec[32 : 32 + l_name - 1].decode()
        yield refs, name, flag, (refs[ref] if ref >= 0 else None)
        at += 4 + size


def bam_reads(path):
    """Read pairs with a primary alignment, and the reference names."""
    names, refs = set(), []
    for rs, name, flag, ref in _bam_records(path):
        refs = rs
        if not flag & 0x904 and not flag & 0x4:
            names.add(name)
    return (len(names), refs)


def read_text(path):
    with open(path) as f:
        return f.read()


def is_absolute(p):
    return os.path.isabs(p) and os.path.exists(p)
