# selscan regression suite

```
cd src && make check                         # build, then run the suite on ./selscan
./tests/run_tests.sh --bin path/to/selscan   # any binary
./tests/run_tests.sh ihs xp-swap             # selected cases (see --list)
./tests/run_tests.sh --regen                 # re-record tests/expected/ (see below)
```

Runtime is about 90 s on a laptop. Needs only bash, awk, gzip, cmp and diff.
`make check` first builds and runs `pbwt_unit.cpp`, which compares the code in
`src/pbwt/` with brute-force counts on random matrices (`make unit` runs it alone).

## What is checked

- **golden**: 30 output tables (every statistic, phased and unphased; VCF,
  hap, thap and TPED input; `selscan norm` for each mode and for `--bp-win`)
  compared column by column with `tests/expected/*.tsv.gz`. Headers and
  integer fields must match exactly, floats to `--rtol` (default 1e-5, one unit in the sixth significant digit, so builds for other CPUs pass). A
  failure names the column, the number of rows and the worst relative
  deviation. Each golden case also checks the exit status separately
  (`status:<case>`), so "crashed after writing correct output" and "wrong
  output" are different failures.
- **invariant**: properties that need no golden. Identical output at 1 and 4
  threads; every statistic in a combined run equal to the same statistic run
  alone; `--multi-param` sets equal to the equivalent single runs; XP-EHH/XP-nSL
  antisymmetric when the populations are swapped; `--max-gap` actually removes
  cores across a 300 kb gap; fixed differences between populations reach the XP
  output; the same data as TPED and as VCF give identical results; single-bin
  normalisation is linear and writes every row; frequency-1.0 loci are excluded
  from iHS normalisation and reported.
- **pbwt**: `--algorithm pbwt` gives the rows and scores of `classic`. Each case
  in `PBWT_CASES` is also compared with its golden, and the `pbwt-*` cases run
  both algorithms on the harder settings (no limits, very few haplotypes or
  loci, gaps, all haplotypes unique) and compare the scores and the WARNING
  lines of the log. Floats may also differ by 1e-9 absolute, for scores that
  are zero up to rounding. Goldens are only ever recorded from `classic`
  (the golden cases pass `--algorithm classic`); all other cases that do not name
  an algorithm run the default, `pbwt`.
- **status**: bad input exits 1 with a message rather than crashing.

Fixtures (a map with an inserted gap, VCFs with planted fixed differences, TPED
converted from VCF) are derived at run time from `example/`. No test data is
committed apart from the expected tables.

## Known failures

`KNOWN_FAIL` at the top of `run_tests.sh` lists checks that fail on purpose,
each tagged with the finding in the code review that explains it. They print as
`xfail` and do not fail the run. A listed check that passes prints `XPASS` and
DOES fail the run, so the commit that fixes a finding must delete its entries.

## Changing a golden

The goldens were recorded from the unmodified v3.0.1 source (7a93ff1). A
commit that intentionally changes output re-records the affected goldens with
`--regen` and states in its message which tables changed and by how much. The
`norm-*` goldens are computed from the recorded statistic tables (not from a
fresh run), so a change to a statistic only moves its own golden, unless it
changes a table that norm reads; regenerate both in that case.

## PBWT benchmark

```
./tests/bench_pbwt.sh                        # 2,000 haplotypes x 20,000 loci
./tests/bench_pbwt.sh --haps 200 --loci 4000 --reps 1
```

times `--algorithm pbwt` against `classic` on mosaics of the example haplotypes
(`make_mosaic.py`, seed 1) and exits 1 if any score differs. It needs python3
and is not part of `make check`.

Whole runs, file reading included, best of 3, on an Apple M5 Ultra (36 cores:
12 fast and 24 slower; Apple clang 21.0.0, `-O3`), 17 December 2026. All
scores agreed.

| | classic, 1 thread | pbwt, 1 thread | classic, 8 threads | pbwt, 8 threads |
|---|---|---|---|---|
| iHS | 7.43 s, 16 MB | 0.53 s, 13 MB | 1.26 s, 17 MB | 0.27 s, 14 MB |
| nSL | 5.63 s, 16 MB | 0.42 s, 16 MB | 1.05 s, 17 MB | 0.25 s, 14 MB |
| iHH12 | 3.47 s, 16 MB | 0.51 s, 16 MB | 0.65 s, 17 MB | 0.29 s, 14 MB |
| XP-EHH (2 x 1,000) | 6.45 s, 14 MB | 0.58 s, 17 MB | 1.21 s, 21 MB | 0.37 s, 19 MB |

### Large data, and comparison with gensel

gensel (Han and Manica 2026) computes the same statistics with the PBWT. We
built commit e329931c356aa678ab35ebc3946e5394cf019857 (v0.1.0, libdeflate 1.27)
with CMake and Homebrew libomp, and ran both programs on the same machine.

The data are one simulated chromosome: 10,000 phased individuals (20,000
haplotypes) x 1,000,000 biallelic sites, 4.20-196.49 Mb, written as a 40 GB
VCF (two halves of 5,000 individuals for XP-EHH) with a genetic map at
1 cM/Mb. They come from msprime 1.3.4 (`sim_ancestry`, seed 2026; binary
mutations, seed 2027), with N = 10,000, recombination rate 1e-8 and mutation
rate 1.25e-8 per bp per generation. A partial sweep sits at 100.2 Mb
(`SweepGenicSelection`, s = 0.05, from frequency 1/(2N) to 0.7, dt = 1.9e-11,
then the standard coalescent). 283,320 sites have minor allele frequency
>= 0.05.

Seconds, whole runs, file reading included. pbwt and gensel are the best of
3; classic is one run, and its one-thread runs were on a second, identical
machine, where pbwt took within 5% of the times below. Memory (peak resident)
was about 0.86-0.92 GB for pbwt, 2.85-2.90 GB for gensel and 0.9 GB for
classic; for XP-EHH, 3.0-3.1 GB, 9.8 GB and 3.0-3.3 GB.

| | threads | classic | pbwt | gensel |
|---|---|---|---|---|
| iHS | 1 | 2704 | 55.6 | 24.0 |
| | 8 | 361 | 8.6 | 6.0 |
| | 16 | 192 | 5.8 | 5.3 |
| | 24 | 135 | 5.1 | 4.9 |
| nSL | 1 | 656 | 51.5 | 22.4 |
| | 8 | 88.2 | 7.8 | 5.7 |
| | 16 | 46.8 | 5.2 | 5.1 |
| | 24 | 33.1 | 4.5 | 4.7 |
| iHH12 | 1 | 1004 | 53.4 | 21.3 |
| | 8 | 136 | 8.5 | 5.7 |
| | 16 | 69.0 | 6.0 | 5.1 |
| | 24 | 47.0 | 5.8 | 4.7 |
| XP-EHH (2 x 10,000) | 1 | 3170 | 136.3 | 53.4 |
| | 8 | 426 | 22.1 | 10.5 |
| | 16 | 218 | 14.0 | 8.2 |
| | 24 | 148 | 11.8 | 7.9 |

Each program gave the same output at 1, 8, 16 and 24 threads, and the three
programs scored the same loci (282,312 for iHS, 283,120 for nSL, 283,142 for
iHH12, 999,739 for XP-EHH). At every one of these loci, the unstandardised
scores of the three programs agree to printed precision.

On three smaller data sets (2,000 haplotypes x 20,000 and x 100,000 loci;
10,000 haplotypes x 20,000 loci), from 1 to 24 threads, scores agreed in the
same way, and pbwt took 1.2-2.9 times as long as gensel. With `--unphased`,
selscan also scores loci that gensel leaves out of its output (188 and 1,076
on the first two sets). On the example data, gensel marks such loci
`too_few`: loci only selscan scores must all have a class with fewer than two
members.

With `--alt`, the programs use different rules for XP-EHH and XP-nSL:
selscan stops integrating a population once all its members are unique, and
gensel keeps going. All comparisons above use the default settings.

These comparisons are not part of CI.
