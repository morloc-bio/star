# star

STAR genome indexing and spliced alignment of RNA-seq reads, with nf-core/rnaseq's arguments

## Installation

Install Morloc, build an environment if you do not have one, then enter a
shell in it and install this module and its Rust implementation:

```sh
curl -fsSL https://morloc.io/install.sh | sh
mim new      # build the environment
mim shell    # enter the environment
morloc install morloc-bio/star
morloc install morloc-bio/star-rust
```

Details on Morloc and its installation are in the
[documentation](https://morloc-project.github.io/docs/).

## Examples

Import star with its implementation and build a tool from it:

```sh
cat > tools.loc << 'EOF'
module tools (saBases, index, align, stats)

import root
import bio/star
import bio/star-rust

--' STAR's suffix array index bases for a genome length
saBases :: Int -> Int
saBases n = saIndexBases n

--' Build a STAR index of a genome and its annotation
index :: Str -> Str -> Str -> <IO> Str
index fa gtf dir = buildStarIndex {threads = 1} fa gtf dir

--' Align single-end reads with STAR
align :: Str -> Str -> Str -> Str -> <IO> StarRun
align gtf dir fq prefix = alignStarReads {threads = 1, gtf = gtf} dir [fq] prefix

--' Parse STAR's Log.final.out
stats :: Str -> StarStats
stats log = starStats log
EOF
morloc make -o tools tools.loc

# a 1500-base chromosome with a GT..AG intron at 501-1000
awk 'BEGIN { s = 1; printf ">chr1\n"
  for (i = 1; i <= 1500; i++) { s = (s * 69069 + 1) % 4294967296; b = substr("ACGT", int(s / 16777216) % 4 + 1, 1)
    if (i == 501) b = "G"; if (i == 502) b = "T"; if (i == 999) b = "A"; if (i == 1000) b = "G"
    printf "%s", b }
  print "" }' > genome.fa
printf 'chr1\tsim\texon\t%s\t%s\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n' 201 500 1001 1300 > genes.gtf
G=$(sed -n 2p genome.fa); Q=$(printf 'I%.0s' $(seq 1 100))
printf '@%s\n%s\n+\n%s\n' r1 "$(echo "$G" | cut -c 251-350)" "$Q" \
  r2 "$(echo "$G" | cut -c 451-500)$(echo "$G" | cut -c 1001-1050)" "$Q" > reads.fq
```

Find the suffix array index bases nf-core gives STAR for a tiny and a human-sized genome:

```sh
./tools saBases 1500 && ./tools saBases 3000000000
4
14
```

Build a STAR index with the annotated junctions:

```sh
./tools index genome.fa genes.gtf idx > /dev/null && ls idx | head -n 3
Genome
Log.out
SA
```

Align reads, one of them across the intron, and list the junctions found:

```sh
./tools align genes.gtf idx reads.fq out/s1. > /dev/null && cat out/s1.SJ.out.tab
chr1	501	1000	1	1	1	1	0	50
```

Read the alignment statistics from STAR's log:

```sh
./tools stats "$(cat out/s1.Log.final.out)"
{"inputReads":2,"uniquelyMapped":2,"multiMapped":0,"tooManyLoci":0,"unmappedTooShort":0,"unmappedOther":0,"splices":1,"mismatchRate":0}
```
