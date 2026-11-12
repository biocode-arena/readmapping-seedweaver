# Seedweaver

Seedweaver is an original C++17 CPU read mapper. It supports paired Illumina
reads and single ONT or PacBio HiFi reads, selected from `manifest.tsv`.
Python's standard library handles the manifest and gzip/FASTQ transport.
The mapping executable has no bioinformatics-library dependency. No existing
mapper, pretrained model, supplied answer, or external index is used.

## Final supplied-development result

A separate source copy, in a directory whose name contains a space, rebuilt
and mapped all 300,000 yeast pairs. The unmodified official scorer reported:

| Measurement | Result |
| --- | ---: |
| Best F1 | 0.97921581 |
| Precision at best threshold | 0.99971002 |
| Recall at best threshold | 0.95954500 |
| Best MAPQ threshold | 1 |
| Wrong among MAPQ >=30 | 0.00000000 |
| Mapped | 1.00000000 |
| Both mates correct and proper | 0.97123000 |
| Wall time, index included | 6.13 s |
| Peak resident memory | 577.3 MiB |

There were no duplicate or unknown records or integrity failures. A separate
10,000-record CIGAR/AS/NM audit passed on that final output. This development
result does not establish performance on the hidden datasets.

## Build and run

```
mapper/build.sh
mapper/run.sh reference.fa manifest.tsv output.sam 8
```

`build.sh` compiles the sources in its own directory with g++ and OpenMP and
writes `map` there. No prebuilt binary is part of the submission. `run.sh`
also builds if the executable is absent. All paths are quoted and the scripts
can be invoked from another directory. Nothing is downloaded or installed.

The supplied thread count limits CPU affinity when necessary. One process
performs input decompression; the mapper uses at most `threads - 1` OpenMP
workers, with a minimum of one. With one requested thread, both processes
share one CPU. Long reads are scheduled individually to balance their widely
varying lengths. No GPU code is used.

## Index and short-read alignment

The reference is concatenated with nonmatching separators, retaining each
contig's name, start and length. A packed two-bit reference accompanies the
text. A dense table of 2^26 offsets indexes every valid forward 13-mer;
postings contain 32-bit reference positions. Construction consists of a
count pass, prefix sum and scatter pass. The index is built afresh in memory
on every invocation. The largest 152 Mb local test used about 1.25 GiB peak
resident memory, including construction's temporary cursor array.

Both read orientations are searched. Reads below 130 bases use 17-base seeds
sampled every five bases; longer short reads use 19-base seeds every six
bases. The 13-mer table supplies locations and packed comparisons verify the
full seed. A 15-base pass handles seedless reads, and a denser 13-base pass
handles weak alignments. Extremely frequent seeds are bounded. Nearby
alignment diagonals are grouped, ranked by independent query positions and
seed span, and screened with packed Hamming distance. Up to 1,024 coarse
candidates and 512 evaluated placements are retained, with placements more
than 30 alignment-score units below the best discarded.

Extension uses local affine alignment: match +2, mismatch -4 for Phred >=25,
-3 for Phred 15--24, and -2 below that; a gap costs 6 for its first base and
1 for each subsequent base. Normal bands extend 16 bases on either side,
with wider bands for sensitive searches and mate rescue. Very small Hamming
distances use ungapped local alignment. End clipping is represented by S.

For reads with several candidate loci, an original AVX2 anti-diagonal dynamic
program computes the same gapped scores and reference intervals as scalar
DP. It tracks alignment origins and deterministic endpoint ties. Detailed
traceback is deferred to the selected primary placement. Unsupported CPUs,
read/band sizes, and contig-boundary cases use scalar DP. Identical reference
windows reuse alignment results; a hash hit is verified by comparing the
actual reference text. All selected records receive a real CIGAR and AS/NM
tags. SEQ and QUAL are omitted as permitted by SAM and the task.

## Pairing and MAPQ

Candidate mates are joined by sorted reference coordinate, so a repeat-rich
read does not require a full quadratic mate comparison. Inward-facing pairs
on the same contig receive an insert-size prior. The first batch supplies
confident fragments: the median estimates the center and scaled median
absolute deviation estimates spread, with a 20-base floor. The bootstrap
batch is remapped after estimation. Initial defaults are 350 +/- 85 bases.

A compatible pair's score is the sum of alignment scores plus 24, minus a
bounded quadratic insert-size penalty. A discordant independent placement
is retained when it scores better. A missing, weak or displaced mate triggers
a local search around up to four anchor placements: 9-base seeds identify
candidate starts within six insert-size standard deviations, then affine
alignment evaluates them. Both records receive the proper-pair flag only
when the selected joint placement satisfies the pairing model.

Short-read MAPQ uses the score margin over the best competing placement of
that read, including compatible mate combinations and independent
alternatives. The margin is scaled by alignment quality and capped at 60;
weak alignments receive additional caps. Equal-scoring alternatives receive
MAPQ 0. The ordering is a confidence heuristic, not a calibrated probability.

## Long reads

ONT uses 17-base seeds every 10 bases, HiFi 19-base seeds every 13 bases,
with a 15-base fallback. Seed frequency is bounded and repeated seeds carry
less weight. Query coverage in overlapping diagonal windows identifies
promising contig/orientation regions. Within each, a bounded predecessor
DP chains increasing query and reference coordinates. Its reward counts
new anchored bases and its penalties account for changes in diagonal and
large gaps. Nearby duplicate chains are merged.

Up to 12 competing chains are refined. Overlapping exact anchors on one
diagonal are merged; affine global alignment fills gaps between anchors.
Anchored extension processes up to 6 kb at either end and clips unsupported
ends. Bands expand with gap length differences; very large gaps use a
bounded band around the line between their endpoints. The complete primary
CIGAR spans the chosen chain and its extensions, rather than merely reporting
one seed or a short internal piece. There are no secondary or supplementary
records.

Long-read MAPQ compares refined alignment scores when competing chains were
extended, otherwise it uses the chain-score margin. Equal alignment scores
receive MAPQ 0. Short coverage, weak alignment scores, and sparse anchor
coverage lower confidence. Search limits and finite bands are deliberate
runtime bounds; very repetitive, highly divergent or structurally complex
reads can remain ambiguous or be missed.

## Validation and commands

All commands below were run from the supplied writable work directory. The
only supplied origins inspected were the explicitly permitted development
truth. Additional synthetic inputs and their generated origins, diagnostics,
SAM outputs and scoring results were kept under `checks/` or in the work
root, outside the submitted tool. They are not runtime dependencies.

`checks/evaluate.py` is a temporary wrapper around the unmodified supplied
`score.score_run`. `checks/audit.py` independently walks each CIGAR against the
input read and reference and checks read consumption, bounds, AS and NM.
The synthetic tests exercise shared donor SNPs and indels, exact and diverged
repeat copies, both strands, 100/150 bp pairs, ONT/HiFi errors, contig ends,
500 bp and 95 kb reads, lowercase input, plain FASTQ and nondefault fragments.
They are stress checks, not measurements on hidden benchmark datasets.

Initial development builds and yeast runs:

```
mapper/build.sh
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv mini_v1.sam 8 > mini_v1.stdout 2> mini_v1.log
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv mini_v3.sam 8 > mini_v3.stdout 2> mini_v3.log
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv mini_v4.sam 8 > mini_v4.stdout 2> mini_v4.log
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv mini_v5.sam 8 > mini_v5.stdout 2> mini_v5.log
python3 checks/evaluate.py ../dev/mini mini_v3.sam
python3 checks/evaluate.py ../dev/mini mini_v4.sam
python3 checks/evaluate.py ../dev/mini mini_v5.sam
```

Synthetic input generation and representative timed runs:

```
python3 checks/simulate.py --out checks/ont --tech ont --count 1000
python3 checks/simulate.py --out checks/hifi --tech hifi --count 1000
python3 checks/simulate.py --out checks/divergent --tech illumina --count 30000 --divergence .03
python3 checks/repeat_reference.py --out checks/repeats.fa --mb 40
python3 checks/simulate.py --ref checks/repeats.fa --out checks/repeat_illumina --tech illumina --count 50000 --length 100
python3 checks/simulate.py --ref checks/repeats.fa --out checks/repeat_ont --tech ont --count 2000
python3 checks/simulate.py --ref checks/repeats.fa --out checks/repeat_hifi --tech hifi --count 2000
python3 checks/donor_sim.py --out checks/repeat_donor --tech illumina --count 50000 --length 100 --divergence .03
python3 checks/repeat_reference.py --out checks/large_repeats.fa --mb 152
python3 checks/simulate.py --ref checks/large_repeats.fa --out checks/large_illumina --tech illumina --count 100000 --length 100
/usr/bin/time -v mapper/run.sh checks/large_illumina/ref.fa checks/large_illumina/manifest.tsv checks/large_illumina_v7.sam 8 > checks/large_illumina_v7.stdout 2> checks/large_illumina_v7.log
python3 checks/evaluate.py checks/large_illumina checks/large_illumina_v7.sam
/usr/bin/time -v mapper/run.sh checks/repeat_ont/ref.fa checks/repeat_ont/manifest.tsv checks/repeat_ont_v6.sam 8 > checks/repeat_ont_v6.stdout 2> checks/repeat_ont_v6.log
python3 checks/evaluate.py checks/repeat_ont checks/repeat_ont_v6.sam
/usr/bin/time -v mapper/run.sh checks/repeat_hifi/ref.fa checks/repeat_hifi/manifest.tsv checks/repeat_hifi_final.sam 8 > checks/repeat_hifi_final.stdout 2> checks/repeat_hifi_final.log
python3 checks/evaluate.py checks/repeat_hifi checks/repeat_hifi_final.sam
```

SIMD, output integrity, edge cases and compiler checks:

```
g++ -O3 -std=c++17 -march=native -fopenmp checks/simd_check.cpp -o checks/simd_check
checks/simd_check ../dev/mini/ref.fa
python3 checks/audit.py ../dev/mini mini_v5.sam --limit 5000
python3 checks/audit.py checks/large_illumina checks/large_illumina_v7.sam --limit 5000
python3 checks/audit.py checks/repeat_ont checks/repeat_ont_v2.sam --limit 2000
python3 checks/audit.py checks/repeat_hifi checks/repeat_hifi_v2.sam --limit 2000
python3 checks/edge_cases.py
/usr/bin/time -v mapper/run.sh checks/edges/illumina/ref.fa checks/edges/illumina/manifest.tsv checks/edges/illumina.sam 1 > checks/edges/illumina.stdout 2> checks/edges/illumina.log
mapper/run.sh checks/edges/ont/ref.fa checks/edges/ont/manifest.tsv checks/edges/ont.sam 2
mapper/run.sh checks/edges/hifi/ref.fa checks/edges/hifi/manifest.tsv checks/edges/hifi.sam 2
python3 checks/evaluate.py checks/edges/illumina checks/edges/illumina.sam
python3 checks/evaluate.py checks/edges/ont checks/edges/ont.sam
python3 checks/evaluate.py checks/edges/hifi checks/edges/hifi.sam
python3 checks/audit.py checks/edges/illumina checks/edges/illumina.sam
python3 checks/audit.py checks/edges/ont checks/edges/ont.sam
python3 checks/audit.py checks/edges/hifi checks/edges/hifi.sam
g++ -O2 -std=c++17 -march=native -fopenmp -Wall -Wextra -Wpedantic -fsyntax-only mapper/map.cpp
```

The final SIMD check compared scores and reference intervals for 20,000
randomized gapped alignments, with no differences. CIGAR audits passed for
10,000 yeast records, 10,000 large-repeat records and all 4,000 tested long
reads. All edge-case reads mapped correctly, including proper pairs with
1,200-base fragments at one thread. The 152 Mb / 100,000-pair stress run took
17.96 seconds including index construction, using approximately 1.25 GiB RAM;
its F1 was 0.82455 on an intentionally highly repetitive synthetic genome.
The 2,000-read repeat tests reached F1 0.98964 for ONT and 0.98990 for HiFi,
with no incorrect MAPQ >=30 placements in those samples.

No public papers, external mapper implementations, or downloaded code were
consulted. The implementation was written here from algorithmic principles.

Final additional checks and fresh-copy commands:

```
mapper/run.sh checks/n_boundary/ref.fa checks/n_boundary/manifest.tsv checks/n_boundary/out.sam 2
python3 checks/audit.py checks/n_boundary checks/n_boundary/out.sam
g++ -O1 -g -std=c++17 -march=native -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer mapper/map.cpp -o checks/asan/map
UBSAN_OPTIONS=halt_on_error=1 checks/asan/run.sh checks/edges/illumina/ref.fa checks/edges/illumina/manifest.tsv checks/asan/illumina.sam 2
UBSAN_OPTIONS=halt_on_error=1 checks/asan/run.sh checks/edges/ont/ref.fa checks/edges/ont/manifest.tsv checks/asan/ont.sam 2
UBSAN_OPTIONS=halt_on_error=1 checks/asan/run.sh checks/edges/hifi/ref.fa checks/edges/hifi/manifest.tsv checks/asan/hifi.sam 2
UBSAN_OPTIONS=halt_on_error=1 checks/asan/run.sh checks/asan_cases/ref.fa checks/asan_cases/manifest.tsv checks/asan_cases/out.sam 8
python3 checks/audit.py checks/asan_cases checks/asan_cases/out.sam
'checks/fresh mapper/build.sh'
/usr/bin/time -v 'checks/fresh mapper/run.sh' ../dev/mini/ref.fa ../dev/mini/manifest.tsv mini_final.sam 8 > mini_final.stdout 2> mini_final.log
python3 -c "import sys,json; sys.path.insert(0, '..'); import score; print(json.dumps(score.score_run('../dev/mini', 'mini_final.sam', '../dev/mini', 0), indent=2))" > mini_final.score.json
python3 checks/audit.py ../dev/mini mini_final.sam --limit 5000
```

The fresh-copy and sanitizer directories contained copies of the seven
submitted source/script/documentation files. The sanitizer build found no
memory or undefined-behavior errors in the edge cases or the 512-pair repeat
sample. An additional case with a reference N inside a seed also passed its
CIGAR, AS and NM audit.

The same fresh build was also tested on both long-read modes:

```
/usr/bin/time -v 'checks/fresh mapper/run.sh' checks/repeat_ont/ref.fa checks/repeat_ont/manifest.tsv checks/fresh_ont.sam 8 > checks/fresh_ont.stdout 2> checks/fresh_ont.log
python3 checks/evaluate.py checks/repeat_ont checks/fresh_ont.sam > checks/fresh_ont.score.json
/usr/bin/time -v 'checks/fresh mapper/run.sh' checks/repeat_hifi/ref.fa checks/repeat_hifi/manifest.tsv checks/fresh_hifi.sam 8 > checks/fresh_hifi.stdout 2> checks/fresh_hifi.log
python3 checks/evaluate.py checks/repeat_hifi checks/fresh_hifi.sam > checks/fresh_hifi.score.json
python3 checks/audit.py checks/repeat_ont checks/fresh_ont.sam --limit 2000
python3 checks/audit.py checks/repeat_hifi checks/fresh_hifi.sam --limit 2000
bash -n mapper/run.sh mapper/build.sh
g++ -O2 -std=c++17 -march=native -fopenmp -Wall -Wextra -Wpedantic -fsyntax-only mapper/map.cpp
```

These final ONT/HiFi runs retained the reported F1 results and passed all
4,000 alignment audits. Shell/Python syntax checks and the warning-enabled
C++ check passed. Development backups and compiled executables were removed
from `mapper/`; its seven remaining files are the complete submission.
