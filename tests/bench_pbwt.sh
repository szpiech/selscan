#!/bin/bash
# Time --algorithm pbwt against classic on a mosaic data set, and check that
# the scores agree.
#
#   ./tests/bench_pbwt.sh [--bin PATH] [--haps 2000] [--loci 20000] [--reps 3] [--threads "1 8"]
#
# Prints one line per statistic, algorithm and thread count: the best wall
# time (whole run, file reading included) and the peak memory. Exits 1 if any
# score differs. Needs python3 and /usr/bin/time; not part of `make check`.
set -u

TESTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="$TESTS_DIR/../src/selscan"; HAPS=2000; LOCI=20000; REPS=3; THREADS="1 8"
while [ $# -gt 0 ]; do
    [ $# -ge 2 ] || { echo "missing value for $1" >&2; exit 64; }
    case "$1" in
        --bin) BIN="$(cd "$(dirname "$2")" && pwd)/$(basename "$2")" ;;
        --haps) HAPS=$2 ;;
        --loci) LOCI=$2 ;;
        --reps) REPS=$2 ;;
        --threads) THREADS=$2 ;;
        *) echo "unknown option $1" >&2; exit 64 ;;
    esac
    shift 2
done

RTOL=1e-5
. "$TESTS_DIR/table_diff.sh"
ATOL=1e-9

WORK="$(mktemp -d "${TMPDIR:-/tmp}/selscan-bench.XXXXXX")" || exit 70
trap 'rm -rf "$WORK"' EXIT
cd "$WORK" || exit 70
python3 "$TESTS_DIR/make_mosaic.py" --haps "$HAPS" --loci "$LOCI" --seed 1 --out all || exit 70
cut -d ' ' -f 1-$((HAPS / 2)) all.thap > a.thap
cut -d ' ' -f $((HAPS / 2 + 1))- all.thap > b.thap

# timed <log> command... : sets SEC and MB
timed() {
    local log="$1"; shift
    if [ "$(uname -s)" = Darwin ]; then
        /usr/bin/time -l -o time.txt "$@" > "$log" 2>&1 || return 1
        SEC=$(awk '/ real / {print $1; exit}' time.txt)
        MB=$(awk '/maximum resident set size/ {printf "%.0f", $1/1048576}' time.txt)
    else
        /usr/bin/time -f '%e %M' -o time.txt "$@" > "$log" 2>&1 || return 1
        SEC=$(awk 'END {print $1}' time.txt)
        MB=$(awk 'END {printf "%.0f", $2/1024}' time.txt)
    fi
}

echo "$HAPS haplotypes x $LOCI loci, best of $REPS"
printf '%-6s %-8s %7s %10s %8s\n' stat algorithm threads seconds MB
bad=0
for st in ihs nsl ihh12 xpehh; do
    in="--thap all.thap"; [ $st = xpehh ] && in="--thap a.thap --thap-ref b.thap"
    for alg in classic pbwt; do for t in $THREADS; do
        best=; peak=0
        for r in $(seq "$REPS"); do
            timed run.log "$BIN" --$st $in --map all.map --algorithm $alg --threads "$t" --out "$alg$t" \
                || { echo "selscan failed:" >&2; tail -5 run.log >&2; exit 70; }
            best=$(awk -v a="${best:-$SEC}" -v b="$SEC" 'BEGIN {print (b+0 < a+0) ? b : a}')
            [ "$MB" -gt "$peak" ] && peak=$MB
        done
        printf '%-6s %-8s %7s %10s %8s\n' $st $alg "$t" "$best" "$peak"
    done; done
    ref="classic${THREADS%% *}.$st.out"
    rows=$(($(wc -l < "$ref") - 1))
    for t in $THREADS; do
        d=$(table_diff "$ref" "pbwt$t.$st.out")
        if [ "$rows" -lt 1 ]; then echo "  $st: no core scored"; bad=1
        elif [ -n "$d" ]; then echo "  $st, $t threads: SCORES DIFFER: $d"; bad=1
        else echo "  $st, $t threads: $rows scores agree"; fi
    done
done
exit $bad
