// Brute-force checks of src/pbwt/. Built and run by `make unit` (and `make
// check`) in src/. Exits 1 at the first failed check.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "../src/pbwt/ehh_curve.h"
#include "../src/pbwt/pbwt.h"

using std::vector;
using std::string;

#define CHECK(cond) do { if (!(cond)) { \
        std::fprintf(stderr, "%s:%d: check failed: %s\n", __FILE__, __LINE__, #cond); std::exit(1); } } while (0)

static std::mt19937 rng(20261217);
static int rnd(int lo, int hi) { return std::uniform_int_distribution<int>(lo, hi)(rng); }

// syms[k][h]: symbol of haplotype h at step k
typedef vector<vector<uint8_t>> Matrix;

static Matrix randomMatrix(int M, int L, int nsym) {
    Matrix x(L, vector<uint8_t>(M));
    for (auto &site : x) {
        const double f = rnd(0, 10) / 10.0;   // 0 and 1 give monomorphic sites
        for (auto &s : site) s = std::uniform_real_distribution<double>(0, 1)(rng) < f ? rnd(1, nsym - 1) : 0;
    }
    for (int i = 0; i < M / 4; i++) {         // duplicated haplotypes, for long matches
        const int a = rnd(0, M - 1), b = rnd(0, M - 1), from = rnd(0, L - 1);
        for (int k = from; k < L; k++) x[k][a] = x[k][b];
    }
    return x;
}

// symbols of haplotype h at offsets 0..t from step q
static string key(const Matrix &x, int h, int q, int t) {
    string s;
    for (int j = 0; j <= t; j++) s += char('0' + x[q - j][h]);
    return s;
}

static int64_t pairsOf(int64_t n) { return n * (n - 1) / 2; }

// group sizes at offset t among the haplotypes in `who`
static vector<int> groupSizes(const Matrix &x, const vector<int> &who, int q, int t) {
    std::map<string, int> g;
    for (int h : who) g[key(x, h, q, t)]++;
    vector<int> n;
    for (auto &e : g) n.push_back(e.second);
    std::sort(n.rbegin(), n.rend());
    return n;
}

static int64_t brutePairs(const Matrix &x, const vector<int> &who, int q, int t) {
    int64_t p = 0;
    for (int n : groupSizes(x, who, q, t)) p += pairsOf(n);
    return p;
}

static int indexAt(const vector<int> &offset, int t) {
    return int(std::upper_bound(offset.begin(), offset.end(), t) - offset.begin()) - 1;
}

static void checkCurve(const pbwt::StepCurve &c, const Matrix &x, const vector<int> &who, int q, int cap) {
    CHECK(!c.offset.empty() && c.offset[0] == 0 && c.offset.size() == c.pairs.size());
    CHECK(c.offset.back() <= std::max(cap, 0));
    for (int t = 0; t <= std::min(q, cap); t++) CHECK(c.pairs[indexAt(c.offset, t)] == brutePairs(x, who, q, t));
}

static void testMatrix(int M, int L, int nsym) {
    const Matrix x = randomMatrix(M, L, nsym);
    const int start = rnd(0, L - 1), n1 = rnd(0, M);
    pbwt::Pbwt full(M, 0), late(M, start);
    pbwt::CurveBuilder cb;
    vector<int> all, popA, popB;
    for (int h = 0; h < M; h++) { all.push_back(h); (h < n1 ? popA : popB).push_back(h); }

    for (int q = 0; q < L; q++) {
        full.advance(x[q].data(), nsym, q);
        if (q >= start) late.advance(x[q].data(), nsym, q);
        const vector<int> &a = full.order(), &d = full.div();

        vector<int> sorted = a;
        std::sort(sorted.begin(), sorted.end());
        CHECK(sorted == all);
        CHECK(d[0] == q + 1);
        for (int i = 1; i < M; i++) {
            CHECK(key(x, a[i - 1], q, q) <= key(x, a[i], q, q));
            int s = q + 1;
            while (s > 0 && x[s - 1][a[i - 1]] == x[s - 1][a[i]]) s--;
            CHECK(d[i] == s);
        }

        const int caps[] = {q, 0, 1, q / 2, q + 1};
        for (int cap : caps) {
            for (int lo = 0; lo < M;) {        // one block per core symbol
                int hi = lo;
                vector<int> who;
                while (hi < M && x[q][a[hi]] == x[q][a[lo]]) who.push_back(a[hi++]);
                pbwt::StepCurve c;
                cb.block(d, lo, hi, q, cap, c);
                checkCurve(c, x, who, q, cap);
                lo = hi;
            }
            pbwt::StepCurve p[3];
            cb.pooled(a, d, n1, q, cap, p);
            checkCurve(p[0], x, popA, q, cap);
            checkCurve(p[1], x, popB, q, cap);
            checkCurve(p[2], x, all, q, cap);

            pbwt::StepCurve sum;
            pbwt::addCurves(p[0], p[1], sum);
            for (int t = 0; t <= std::min(q, cap); t++)
                CHECK(sum.pairs[indexAt(sum.offset, t)] == brutePairs(x, popA, q, t) + brutePairs(x, popB, q, t));

            pbwt::Ehh12Curve e;
            pbwt::ehh12Curve(d, q, cap, e);
            CHECK(e.offset[0] == 0 && e.offset.back() <= std::max(cap, 0));
            for (int t = 0; t <= std::min(q, cap); t++) {
                const int i = indexAt(e.offset, t);
                const vector<int> g = groupSizes(x, all, q, t);
                CHECK(e.pairs[i] == brutePairs(x, all, q, t));
                CHECK(e.top1[i] == g[0]);
                CHECK(e.top2[i] == (g.size() > 1 ? g[1] : 0));
                CHECK(e.groups[i] == int(g.size()));
            }
        }
        if (q >= start) {                      // a sweep started late is exact up to its start
            pbwt::StepCurve p[3];
            cb.pooled(late.order(), late.div(), n1, q, q - start, p);
            for (int j = 0; j < 3; j++) checkCurve(p[j], x, j == 0 ? popA : j == 1 ? popB : all, q, q - start);
        }
    }
}

int main() {
    for (int r = 0; r < 300; r++) testMatrix(rnd(1, 70), rnd(1, 60), 2 + r % 2);
    // few haplotypes, many sites: ehh12Curve sorts by comparison when cap > 8M + 64
    for (int r = 0; r < 4; r++) testMatrix(rnd(2, 4), 130, 2 + r % 2);
    std::printf("pbwt_unit: all checks passed\n");
    return 0;
}
