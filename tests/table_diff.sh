# Sourced by run_tests.sh and bench_pbwt.sh. The caller sets RTOL.

# table_diff <expected> <actual> [noheader] : prints how the tables differ, or
# nothing. A float within ATOL of the expected value is equal; the default is
# 0, and only the pbwt checks set it (scores that are zero up to rounding).
ATOL=0
table_diff() {
    awk -v rtol="$RTOL" -v atol="$ATOL" -v nohdr="${3:-}" '
        function isnum(x) { return (x ~ /^[+-]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][+-]?[0-9]+)?$/) }
        function isint(x) { return (x ~ /^[+-]?[0-9]+$/) }
        FNR==NR {
            if (FNR==1 && nohdr=="") { ehdr=$0; en=NF; for(i=1;i<=NF;i++) ename[i]=$i; next }
            if (FNR==1) { en=NF; for(i=1;i<=NF;i++) ename[i]="col" i }
            for(i=1;i<=NF;i++) E[FNR,i]=$i; erows=FNR; enf[FNR]=NF
            next
        }
        {
            if (FNR==1 && nohdr=="") { if ($0 != ehdr) { print "header differs"; bad=1; exit } next }
            if (FNR > erows) { print "actual has more rows than golden"; bad=1; exit }
            if (NF != enf[FNR]) { print "row " FNR ": " NF " fields, golden has " enf[FNR]; bad=1; exit }
            for (i=1;i<=NF;i++) {
                e=E[FNR,i]; a=$i
                if (e==a) continue
                if (!isnum(e) || !isnum(a) || (isint(e) && isint(a))) { diffcol[i]++; if (!(i in first)) first[i]=FNR; continue }
                d = e-a; if (d<0) d=-d
                if (d <= atol) continue
                d = (e==0) ? (a==0?0:1) : (e-a)/e; if (d<0) d=-d
                if (d > maxd[i]) maxd[i]=d
                if (d > rtol) { diffcol[i]++; if (!(i in first)) first[i]=FNR }
            }
            arows=FNR
        }
        END {
            if (bad) exit
            if (arows != erows) { print "row count differs: golden " erows " actual " arows; exit }
            msg=""
            for (i=1;i<=en;i++) if (diffcol[i])
                msg = msg sprintf("%s: %d rows differ, first at line %d (max rel %.3g); ", ename[i], diffcol[i], first[i], maxd[i])
            if (msg != "") print msg
        }
    ' "$1" "$2"
}
