/* selscan -- a program to calculate EHH-based scans for positive selection in genomes
   Copyright (C) 2014-2026  Zachary A Szpiech
   This program is free software; you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published by
   the Free Software Foundation; either version 3 of the License, or
   (at your option) any later version.
   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.
   You should have received a copy of the GNU General Public License
   along with this program; if not, write to the Free Software Foundation,
   Inc., 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301  USA

   The method is that of

   J-X Han and A Manica (2026) tidygensel and gensel: exact EHH-based selection
   scans with the positional Burrows-Wheeler transform. bioRxiv
   2026.12.15.774234. https://doi.org/10.64898/2026.12.15.774234

   R Durbin (2014) Efficient haplotype matching and storage using the positional
   Burrows-Wheeler transform (PBWT). Bioinformatics 30: 1266-1272.
   https://doi.org/10.1093/bioinformatics/btu014

   This is an independent implementation written from the papers.
*/
#include "ehh_curve.h"

#include <algorithm>

namespace pbwt {

static inline int64_t choose2(int64_t n) { return n * (n - 1) / 2; }

void CurveBuilder::reserveOffsets(int cap, int ncurves) {
    const size_t n = size_t(std::max(cap, 0)) + 1;
    if (drop.size() < n * ncurves) drop.resize(n * ncurves, 0);
    if (used.size() < n / 64 + 1) used.resize(n / 64 + 1, 0);
}

// Read the drops in increasing order of offset, and clear them. Only the words
// up to the largest offset with a drop are read: the bitset keeps the size of
// the largest cap seen, which can be far beyond this curve.
void CurveBuilder::collect(int ncurves, const int64_t* pairs0, StepCurve* const* out) {
    int64_t P[3];
    for (int c = 0; c < ncurves; c++) {
        P[c] = pairs0[c];
        out[c]->offset.assign(1, 0);
        out[c]->pairs.assign(1, P[c]);
    }
    const size_t words = top < 0 ? 0 : size_t(top >> 6) + 1;
    top = -1;
    for (size_t w = 0; w < words; w++) {
        uint64_t bits = used[w];
        used[w] = 0;
        while (bits) {
            const size_t t = w * 64 + size_t(__builtin_ctzll(bits));
            bits &= bits - 1;
            for (int c = 0; c < ncurves; c++) {
                int64_t& x = drop[t * ncurves + c];
                if (x != 0) {
                    P[c] -= x;
                    out[c]->offset.push_back(int(t));
                    out[c]->pairs.push_back(P[c]);
                    x = 0;
                }
            }
        }
    }
}

// The match length of two haplotypes is the smallest one over the edges
// between them. Each pair is attributed to its rightmost smallest edge u, so
// u takes (u - left)(right - u) pairs, where left is the nearest edge before u
// that is strictly shorter and right the nearest edge after it that is not
// longer. Both are found with a stack of edges of increasing length.

void CurveBuilder::block(const std::vector<int>& div, int lo, int hi, int q, int cap, StepCurve& out) {
    reserveOffsets(cap, 1);
    if (int(kept.size()) < hi - lo + 1) { kept.resize(hi - lo + 1); stack.resize(hi - lo + 1); }

    // Edges longer than the cap bound no shorter edge, so they can be dropped.
    int K = 0;
    for (int u = lo + 1; u < hi; u++) {
        const int o = q + 1 - div[u];
        kept[K].u = u;
        kept[K].offset = o;
        K += (o <= cap);
    }

    int n = 0;
    auto pop = [&](int right) {
        const Edge e = stack[--n];
        const int left = n > 0 ? stack[n - 1].u : lo;
        drop[e.offset] += int64_t(e.u - left) * (right - e.u);
        used[e.offset >> 6] |= uint64_t(1) << (e.offset & 63);
        top = std::max(top, e.offset);
    };
    for (int i = 0; i < K; i++) {
        while (n > 0 && kept[i].offset <= stack[n - 1].offset) pop(kept[i].u);
        stack[n++] = kept[i];
    }
    while (n > 0) pop(hi);

    const int64_t pairs0 = choose2(hi - lo);
    StepCurve* const o[1] = {&out};
    collect(1, &pairs0, o);
}

void CurveBuilder::pooled(const std::vector<int>& order, const std::vector<int>& div,
                          int n1, int q, int cap, StepCurve out[3]) {
    const int M = int(order.size());
    reserveOffsets(cap, 3);
    if (int(kept.size()) < M + 1) { kept.resize(M + 1); stack.resize(M + 1); }

    const int limit = std::max(cap, 0);   // edges between core alleles (offset 0) are bounds
    int K = 0, before = M > 0 && order[0] < n1;
    for (int u = 1; u < M; u++) {
        const int o = q + 1 - div[u];
        kept[K].u = u;
        kept[K].offset = o;
        kept[K].before = before;
        K += (o <= limit);
        before += (order[u] < n1);
    }

    int64_t pairs0[3] = {0, 0, 0};
    int n = 0;
    auto pop = [&](int right, int rightBefore) {
        const Edge e = stack[--n];
        if (e.offset == 0) return;
        const int left = n > 0 ? stack[n - 1].u : 0, leftBefore = n > 0 ? stack[n - 1].before : 0;
        const int64_t l = e.u - left, r = right - e.u;
        const int64_t l1 = e.before - leftBefore, r1 = rightBefore - e.before;
        int64_t* x = &drop[size_t(e.offset) * 3];
        x[0] += l1 * r1;
        x[1] += (l - l1) * (r - r1);
        x[2] += l * r;
        used[e.offset >> 6] |= uint64_t(1) << (e.offset & 63);
        top = std::max(top, e.offset);
    };
    int blockU = 0, blockBefore = 0;      // start of the current core-allele block
    auto endBlock = [&](int u, int b) {
        pairs0[0] += choose2(b - blockBefore);
        pairs0[1] += choose2((u - blockU) - (b - blockBefore));
        pairs0[2] += choose2(u - blockU);
        blockU = u;
        blockBefore = b;
    };
    for (int i = 0; i < K; i++) {
        while (n > 0 && kept[i].offset <= stack[n - 1].offset) pop(kept[i].u, kept[i].before);
        stack[n++] = kept[i];
        if (kept[i].offset == 0) endBlock(kept[i].u, kept[i].before);
    }
    while (n > 0) pop(M, before);
    endBlock(M, before);

    StepCurve* const o[3] = {&out[0], &out[1], &out[2]};
    collect(3, pairs0, o);
}

void addCurves(const StepCurve& a, const StepCurve& b, StepCurve& out) {
    out.offset.clear();
    out.pairs.clear();
    size_t i = 0, j = 0;
    int t = 0;
    while (true) {
        while (i + 1 < a.offset.size() && a.offset[i + 1] <= t) i++;
        while (j + 1 < b.offset.size() && b.offset[j + 1] <= t) j++;
        out.offset.push_back(t);
        out.pairs.push_back(a.pairs[i] + b.pairs[j]);
        const bool moreA = i + 1 < a.offset.size(), moreB = j + 1 < b.offset.size();
        if (!moreA && !moreB) return;
        t = !moreB ? a.offset[i + 1] : !moreA ? b.offset[j + 1] : std::min(a.offset[i + 1], b.offset[j + 1]);
    }
}

void ehh12Curve(const std::vector<int>& div, int q, int cap, Ehh12Curve& out) {
    const int M = int(div.size());
    cap = std::max(cap, 0);
    out.offset.clear(); out.pairs.clear(); out.top1.clear(); out.top2.clear(); out.groups.clear();

    // Groups at offset t are runs of the order joined by edges longer than t.
    // Start from the groups at the cap and join runs down to the core.
    std::vector<int> other(M);               // first position of a run <-> its last position
    std::vector<int> sizes(M + 1, 0);        // number of groups of each size
    std::vector<uint64_t> present(M / 64 + 1, 0);
    std::vector<std::pair<int, int>> edges;  // (offset, u), 1 <= offset <= cap
    int groups = 0, top1 = 0;
    int64_t P = 0;

    auto add = [&](int n) {
        if (sizes[n]++ == 0) present[n >> 6] |= uint64_t(1) << (n & 63);
        top1 = std::max(top1, n);
        P += choose2(n);
        groups++;
    };
    auto remove = [&](int n) {
        if (--sizes[n] == 0) present[n >> 6] &= ~(uint64_t(1) << (n & 63));
        P -= choose2(n);
        groups--;
    };
    auto record = [&](int t) {
        int top2 = 0;
        if (sizes[top1] > 1) top2 = top1;
        else {
            int w = top1 >> 6;
            uint64_t bits = present[w] & ((uint64_t(1) << (top1 & 63)) - 1);
            while (bits == 0 && w > 0) bits = present[--w];
            if (bits) top2 = w * 64 + 63 - __builtin_clzll(bits);
        }
        out.offset.push_back(t);
        out.pairs.push_back(P);
        out.top1.push_back(top1);
        out.top2.push_back(top2);
        out.groups.push_back(groups);
    };

    int runStart = 0;
    for (int u = 1; u <= M; u++) {
        const int o = u < M ? q + 1 - div[u] : 0;
        if (u < M && o > cap) continue;
        if (u < M && o > 0) edges.emplace_back(o, u);
        other[runStart] = u - 1;
        other[u - 1] = runStart;
        add(u - runStart);
        runStart = u;
    }

    if (cap <= 8 * M + 64) {                 // counting sort, longest first
        std::vector<int> at(cap + 2, 0);
        for (auto &e : edges) at[cap - e.first + 1]++;
        for (int i = 1; i <= cap + 1; i++) at[i] += at[i - 1];
        std::vector<std::pair<int, int>> sorted(edges.size());
        for (auto &e : edges) sorted[at[cap - e.first]++] = e;
        edges.swap(sorted);
    } else {
        std::sort(edges.begin(), edges.end(), [](const std::pair<int, int> &x, const std::pair<int, int> &y) { return x.first > y.first; });
    }

    for (size_t i = 0; i < edges.size(); ) {
        const int t = edges[i].first;
        record(t);                           // groups before joining hold from offset t
        for (; i < edges.size() && edges[i].first == t; i++) {
            const int u = edges[i].second;
            const int lo = other[u - 1], hi = other[u];
            remove(u - lo);
            remove(hi - u + 1);
            add(hi - lo + 1);
            other[lo] = hi;
            other[hi] = lo;
        }
    }
    record(0);
    std::reverse(out.offset.begin(), out.offset.end());
    std::reverse(out.pairs.begin(), out.pairs.end());
    std::reverse(out.top1.begin(), out.top1.end());
    std::reverse(out.top2.begin(), out.top2.end());
    std::reverse(out.groups.begin(), out.groups.end());
}

}
