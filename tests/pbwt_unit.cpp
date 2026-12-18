// Brute-force checks of src/pbwt/ and of the chunk reader. Built and run by `make unit` (and `make
// check`) in src/. Exits 1 at the first failed check.

#include <atomic>
#include <chrono>
#include <iostream>
#include <stdexcept>
#include <thread>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "../src/gzchunkreader.h"
#include "../src/pbwt/ehh_curve.h"
#include "../src/pbwt/pbwt.h"
#include "../src/pbwt/pbwt_scan.h"
#include "../src/pbwt/sweep_axis.h"
#include "../src/progress_bar.h"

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

static bool close(double a, double b) { return std::fabs(a - b) <= 1e-12 * std::max(1.0, std::fabs(b)); }

static pbwt::AxisOptions axisOptions() {
    pbwt::AxisOptions o;
    o.gapScale = 20000; o.maxGap = 200000; o.unitDistance = false; o.countLimit = false; o.maxExtend = 1000000;
    return o;
}

static vector<pbwt::SiteInfo> sitesAt(const vector<int> &bp, const vector<double> &gen) {
    vector<pbwt::SiteInfo> s;
    for (size_t i = 0; i < bp.size(); i++) s.push_back({int(i) + 5, bp[i], gen[i]});
    return s;
}

static void testAxisValues() {
    pbwt::AxisOptions o = axisOptions();
    {   // the 100 kb interval is scaled by 20000 / 100000
        pbwt::SweepAxis up(sitesAt({0, 10000, 110000}, {0, 1, 3}), false, o);   // reversed: step 0 is the last site
        CHECK(up.size() == 3 && up.locus(0) == 7 && up.locus(2) == 5);
        CHECK(close(up.dist(2, 1), 1) && close(up.dist(2, 2), 1 + 2 * 0.2));
        pbwt::SweepAxis down(sitesAt({0, 10000, 110000}, {0, 1, 3}), true, o);
        CHECK(down.locus(0) == 5);
        CHECK(close(down.dist(2, 1), 2 * 0.2) && close(down.dist(2, 2), 1 + 2 * 0.2));
        o.unitDistance = true;
        pbwt::SweepAxis unit(sitesAt({0, 10000, 110000}, {0, 1, 3}), true, o);
        CHECK(close(unit.dist(2, 1), 0.2) && close(unit.dist(2, 2), 1.2));
        o.unitDistance = false;
    }
    {   // same bp: not scaled; same genetic position: length 0
        pbwt::SweepAxis a(sitesAt({100, 100, 200}, {1, 1.5, 1.5}), true, o);
        CHECK(close(a.dist(1, 1), 0.5) && close(a.dist(2, 1), 0) && close(a.dist(2, 2), 0.5));
    }
    {   // gaps and edges; gaps of 300 kb (steps 1-2) and 400 kb (steps 3-4)
        pbwt::SweepAxis a(sitesAt({0, 10, 300010, 300020, 700020, 700030}, {0, 1, 2, 3, 4, 5}), true, o);
        CHECK(a.resolve(5, 1, false).stop == pbwt::Stop::Ok && a.resolve(5, 1, false).T == 1);
        CHECK(a.resolve(5, 0, false).stop == pbwt::Stop::Ok);
        CHECK(a.resolve(5, 2, false).stop == pbwt::Stop::Gap && a.resolve(5, 2, false).gapBp == 400000);
        CHECK(a.resolve(5, 5, false).gapBp == 400000);
        CHECK(a.resolve(3, 2, false).stop == pbwt::Stop::Gap && a.resolve(3, 2, false).gapBp == 300000);
        CHECK(a.resolve(3, 1, false).stop == pbwt::Stop::Ok);
        CHECK(a.resolve(3, 4, true).stop == pbwt::Stop::Gap);          // gap before edge
        CHECK(a.resolve(3, pbwt::NO_STOP, true).stop == pbwt::Stop::Gap);
        CHECK(a.resolve(1, 2, false).stop == pbwt::Stop::Edge);
        CHECK(a.resolve(1, pbwt::NO_STOP, true).stop == pbwt::Stop::EdgeTruncated && a.resolve(1, 2, true).T == 1);
        CHECK(a.resolve(0, 1, true).stop == pbwt::Stop::EdgeTruncated && a.resolve(0, 1, true).T == 0);
    }
    {   // a gap of exactly max-gap is allowed
        pbwt::SweepAxis a(sitesAt({0, 200000}, {0, 1}), true, o);
        CHECK(a.resolve(1, 1, false).stop == pbwt::Stop::Ok);
    }
    {   // maximum extension: the first site at or beyond the limit is included
        o.maxExtend = 100;
        pbwt::SweepAxis a(sitesAt({0, 50, 99, 100, 150}, {0, 1, 2, 3, 4}), true, o);
        CHECK(a.maxOffset(4) == 3 && a.maxOffset(3) == 3 && a.maxOffset(2) == 3 && a.maxOffset(0) == 1);
        o.maxExtend = 1;
        pbwt::SweepAxis b(sitesAt({0, 50, 99}, {0, 1, 2}), true, o);
        CHECK(b.maxOffset(2) == 1);
        o.countLimit = true;
        o.maxExtend = 2;
        pbwt::SweepAxis c(sitesAt({0, 50, 99, 100}, {0, 1, 2, 3}), true, o);
        CHECK(c.maxOffset(3) == 2 && c.maxOffset(2) == 2 && c.maxOffset(1) == 2 && c.maxOffset(0) == 1);
    }
}

static void testIntegrate() {
    const int n = rnd(1, 40);
    vector<int> bp(n, 0);
    vector<double> gen(n, 0);
    for (int i = 1; i < n; i++) { bp[i] = bp[i - 1] + rnd(0, 40000); gen[i] = gen[i - 1] + rnd(0, 5) / 7.0; }
    pbwt::AxisOptions o = axisOptions();
    o.unitDistance = rnd(0, 1);
    const bool down = rnd(0, 1);
    pbwt::SweepAxis axis(sitesAt(bp, gen), down, o);
    if (!down) { std::reverse(bp.begin(), bp.end()); std::reverse(gen.begin(), gen.end()); }
    const int q = rnd(0, n - 1), T = rnd(0, q);
    pbwt::ValueCurve v;
    double x = 1;
    for (int t = 0; t <= q + 1; t++) if (t == 0 || rnd(0, 3) == 0) { v.offset.push_back(t); v.value.push_back(x); x *= 0.8; }
    double sum = 0;
    for (int t = 1; t <= T; t++) {
        const double d = std::abs(bp[q - t] - bp[q - t + 1]);
        const double g = (o.unitDistance ? 1 : std::fabs(gen[q - t] - gen[q - t + 1])) * (d > o.gapScale ? o.gapScale / d : 1);
        sum += 0.5 * (v.value[indexAt(v.offset, t - 1)] + v.value[indexAt(v.offset, t)]) * g;
    }
    CHECK(close(axis.integrate(v, q, T), sum));
}

// An error in a scan must reach the caller: the bar's thread has to end even
// though the count never reaches the total.
static void testProgressBarError() {
    bool caught = false;
    try {
        ProgressBar bar(1000);
        bar.count += 10;
        throw std::runtime_error("scan failed");
    } catch (const std::runtime_error &) { caught = true; }
    CHECK(caught);
}

// A scan on one thread reports progress while it runs, and every site once.
static void testScanProgress(int threads, bool cores) {
    const int M = 200, L = 30000;
    HapData pop;
    pop.initHapData(M, L);
    vector<pbwt::SiteInfo> sites;
    for (int l = 0; l < L; l++) {
        MyBitset* b = pop.hapEntries[l].hapbitset;
        for (int h = 0; h < M; h++) if (rnd(0, 3) == 0 || h < 2) { b->set_bit(h); b->num_1s++; }
        sites.push_back({l, 100 * l, l * 1e-4});
    }
    std::atomic<int> progress(0);
    const pbwt::ScanOptions opt = {pbwt::Kind::Single, false, false, false, false, 0.05, threads, &progress};
    pbwt::AxisOptions a = axisOptions();
    a.maxExtend = 100000;
    std::atomic<bool> done(false);
    bool between = false;
    std::thread watch([&] { while (!done) { const int x = progress; if (x > 0 && x < 2 * L) between = true; } });
    pbwt::scanBothDirections(pop, nullptr, pbwt::SweepAxis(sites, true, a), pbwt::SweepAxis(sites, false, a), vector<char>(L, cores), opt);
    done = true;
    watch.join();
    CHECK(progress == 2 * L);
    if (cores) CHECK(between);
}

// The blocks of a scan depend on the number of threads; its results do not.
static void testScanThreads(int maxExtend) {
    const int M = 40, L = 20000;
    HapData pop;
    pop.initHapData(M, L);
    vector<pbwt::SiteInfo> sites;
    for (int l = 0; l < L; l++) {
        MyBitset* b = pop.hapEntries[l].hapbitset;
        for (int h = 0; h < M; h++) if (rnd(0, 3) == 0 || h < 2) { b->set_bit(h); b->num_1s++; }
        sites.push_back({l, 100 * l, l * 1e-4});
    }
    pbwt::AxisOptions a = axisOptions();
    a.maxExtend = maxExtend;
    const pbwt::SweepAxis down(sites, true, a), up(sites, false, a);
    auto scan = [&](int threads) {
        const pbwt::ScanOptions opt = {pbwt::Kind::Single, false, false, false, false, 0.05, threads};
        return pbwt::scanBothDirections(pop, nullptr, down, up, vector<char>(L, 1), opt);
    };
    const auto one = scan(1);
    int ok = 0;
    for (int threads : {2, 3, 8, 24}) {
        const auto many = scan(threads);
        for (int d = 0; d < 2; d++) for (int l = 0; l < L; l++) {
            const pbwt::CoreResult &x = one[d][l], &y = many[d][l];
            CHECK(x.stop == y.stop && x.gapBp == y.gapBp && x.v[0] == y.v[0] && x.v[1] == y.v[1]);
            ok += x.stop == pbwt::Stop::Ok;
        }
    }
    CHECK(ok > L);
}

// Chunks hold whole lines, in order, and together are the file.
static void testChunks(const std::string &text, size_t chunk, bool gz) {
    const char* name = "chunk_unit.tmp";
    gzFile f = gzopen(name, gz ? "wb" : "wbT");
    CHECK(f);
    if (!text.empty()) CHECK(gzwrite(f, text.data(), unsigned(text.size())) == int(text.size()));
    gzclose(f);
    std::string got;
    {
        GzChunkReader r(name, chunk);
        CHECK(!r.fail());
        TextChunk c;
        bool last = false;
        while (r.next(c)) {
            CHECK(!last && c.size > 0);
            last = c.data()[c.size - 1] != '\n';     // only the last chunk may lack it
            got.append(c.data(), c.size);
        }
        CHECK(!r.next(c));
    }
    std::remove(name);
    CHECK(got == text);
}

static void testChunkReader() {
    CHECK(GzChunkReader("no/such/file", 10).fail());
    for (bool gz : {false, true}) {
        testChunks("", 16, gz);
        testChunks("\n", 16, gz);
        testChunks("no newline", 4, gz);
        testChunks("\n\nab\r\n" + std::string(1000, 'x') + "\nlast", 8, gz);
        for (int r = 0; r < 200; r++) {
            std::string t;
            for (int n = rnd(0, 30); n > 0; n--) t += std::string(rnd(0, 40), char('a' + n % 26)) + (n == 1 && r % 2 ? "" : "\n");
            testChunks(t, rnd(1, 60), gz);
        }
    }
}

// After one call with a large cap, small calls must not walk the whole offset
// range again: compare their time with that of a builder that never saw it.
static void testCollectAfterLargeCap() {
    const int M = 40, q = 30, reps = 100000;
    vector<int> d(M);
    for (int i = 0; i < M; i++) d[i] = q + 1 - (i * 7) % 20;   // offsets 1..20
    auto run = [&](pbwt::CurveBuilder& cb) {
        pbwt::StepCurve c;
        const auto t0 = std::chrono::steady_clock::now();
        for (int r = 0; r < reps; r++) cb.block(d, 0, M, q, 25, c);
        CHECK(c.offset.size() > 1);
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };
    pbwt::CurveBuilder fresh, used;
    pbwt::StepCurve big, small;
    used.block(d, 0, M, q, 4000000, big);
    fresh.block(d, 0, M, q, 25, small);
    CHECK(big.offset == small.offset && big.pairs == small.pairs);
    const double base = run(fresh), after = run(used);
    if (after > 5 * base + 0.2) {
        std::fprintf(stderr, "small blocks after a large cap: %.3f s, without: %.3f s\n", after, base);
        CHECK(after <= 5 * base + 0.2);
    }
}

int main() {
    std::streambuf* out = std::cout.rdbuf(nullptr);     // the loader and the bar print here
    testProgressBarError();
    testScanProgress(1, true);
    testScanProgress(4, true);
    testScanProgress(1, false);
    testScanThreads(100000);
    testScanThreads(2000000000);      // no limit: every block starts at the first site
    std::cout.rdbuf(out);
    testChunkReader();
    testAxisValues();
    testCollectAfterLargeCap();
    for (int r = 0; r < 2000; r++) testIntegrate();
    for (int r = 0; r < 300; r++) testMatrix(rnd(1, 70), rnd(1, 60), 2 + r % 2);
    // few haplotypes, many sites: ehh12Curve sorts by comparison when cap > 8M + 64
    for (int r = 0; r < 4; r++) testMatrix(rnd(2, 4), 130, 2 + r % 2);
    std::printf("pbwt_unit: all checks passed\n");
    return 0;
}
