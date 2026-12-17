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

Whole runs, file reading included, best of 3, on an Apple M5 Ultra (36 cores;
Apple clang 21.0.0, `-O3`), 17 December 2026. All scores agreed. Runs of
`pbwt` and of `classic` iHS and nSL include up to 0.1 s of waiting for the
progress bar.

| | classic, 1 thread | pbwt, 1 thread | classic, 8 threads | pbwt, 8 threads |
|---|---|---|---|---|
| iHS | 7.76 s, 16 MB | 0.65 s, 12 MB | 1.26 s, 18 MB | 0.32 s, 14 MB |
| nSL | 5.95 s, 16 MB | 0.53 s, 12 MB | 1.04 s, 17 MB | 0.31 s, 14 MB |
| iHH12 | 3.57 s, 16 MB | 0.53 s, 13 MB | 0.64 s, 17 MB | 0.31 s, 14 MB |
| XP-EHH (2 x 1,000) | 6.67 s, 18 MB | 0.64 s, 18 MB | 1.21 s, 21 MB | 0.42 s, 21 MB |
