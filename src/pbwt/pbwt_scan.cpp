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
#include "pbwt_scan.h"

#include <algorithm>
#include <future>
#include <stdexcept>

#include "../thread_pool.h"
#include "ehh_curve.h"
#include "pbwt.h"

namespace pbwt {

namespace {

const int MIN_CHUNK = 2000;        // sites; a chunk also repeats the sites its first core reaches

// Homozygosity term of m haplotypes with P matching pairs, and its value when
// all of them match. Same definitions as twice_num_pair_or_square().
double homozygosity(int64_t P, int m, bool alt) { return alt ? double(m) + 2.0 * double(P) : 2.0 * double(P); }
double normalizer(int m, bool alt) { return alt ? double(m) * m : (m < 2 ? 0 : double(m) * (m - 1)); }

void toEhh(const StepCurve& c, int m, bool alt, ValueCurve& out) {
    const double norm = normalizer(m, alt);
    out.offset = c.offset;
    out.value.resize(c.pairs.size());
    for (size_t i = 0; i < c.pairs.size(); i++) out.value[i] = homozygosity(c.pairs[i], m, alt) / norm;
}

int firstAtOrBelow(const ValueCurve& v, double cutoff) {
    for (size_t i = 0; i < v.value.size(); i++) if (v.value[i] <= cutoff) return v.offset[i];
    return NO_STOP;
}

int firstUnique(const StepCurve& c) {
    return c.pairs.back() == 0 ? c.offset[c.pairs.size() - 1] : NO_STOP;
}

// One thread's sweep over part of the axis.
class Worker {
public:
    Worker(const HapData& pop1, const SweepAxis& axis, const std::vector<char>& isCore,
           const ScanOptions& opt, std::vector<CoreResult>& result)
        : pop1(pop1), axis(axis), isCore(isCore), opt(opt), result(result),
          M(pop1.nhaps), sym(M) {}

    // Scores the cores at steps lo..hi-1.
    void run(int lo, int hi) {
        int q0 = lo;
        while (q0 < hi && !isCore[axis.locus(q0)]) q0++;
        if (q0 < hi) {
            // Later cores reach no farther back than the first one.
            const int start = std::max(0, q0 - axis.maxOffset(q0));
            Pbwt pbwt(M, start);
            int lastCore = -1, lastT = 0;
            for (int q = start; q < hi; q++) {
                loadSymbols(axis.locus(q));
                pbwt.advance(sym.data(), 2, q);
                if (q < q0 || !isCore[axis.locus(q)]) continue;
                // Offsets beyond the limit are never needed; the cap guesses
                // from the last core how many of them are.
                const int limit = std::min(axis.maxOffset(q), q);
                int cap = limit;
                if (lastCore >= 0 && !opt.nsl) cap = std::min(limit, lastT + lastT / 4 + 8);
                result[axis.locus(q)] = single(pbwt, q, cap, limit, lastT);
                lastCore = q;
            }
        }
        if (opt.progress) *opt.progress += hi - lo;
    }

private:
    void loadSymbols(int locus) {
        const uint64_t* bits = pop1.hapEntries[locus].hapbitset->bits;
        for (int h = 0; h < M; h++) sym[h] = (bits[h >> 6] >> (h & 63)) & 1;
    }

    CoreResult single(const Pbwt& pbwt, int q, int cap, int limit, int& lastT) {
        const int n1 = pop1.hapEntries[axis.locus(q)].hapbitset->num_1s, n0 = M - n1;
        int T, cut1 = NO_STOP, cut0 = NO_STOP;
        while (true) {
            builder.block(pbwt.div(), 0, n0, q, cap, pairs0);
            builder.block(pbwt.div(), n0, M, q, cap, pairs1);
            toEhh(pairs1, n1, opt.alt, ehh1);
            toEhh(pairs0, n0, opt.alt, ehh0);
            if (!opt.nsl) {
                cut1 = firstAtOrBelow(ehh1, opt.cutoff);
                cut0 = firstAtOrBelow(ehh0, opt.cutoff);
            }
            const int unique = std::max(1, std::max(firstUnique(pairs1), firstUnique(pairs0)));
            T = std::min(std::max(cut1, cut0), unique);
            if (T != NO_STOP || cap >= limit) break;
            cap = std::min(limit, 4 * cap + 64);
        }
        T = std::min(T, axis.maxOffset(q));
        lastT = std::min(T, q);

        CoreResult r;
        const Extent e = axis.resolve(q, T, opt.trunc);
        r.stop = e.stop;
        r.gapBp = e.gapBp;
        if (e.stop == Stop::Ok || e.stop == Stop::EdgeTruncated) {
            r.v[0] = axis.integrate(ehh1, q, std::min(e.T, cut1));
            r.v[1] = axis.integrate(ehh0, q, std::min(e.T, cut0));
        }
        return r;
    }

    const HapData& pop1;
    const SweepAxis& axis;
    const std::vector<char>& isCore;
    const ScanOptions& opt;
    std::vector<CoreResult>& result;
    const int M;
    std::vector<uint8_t> sym;
    CurveBuilder builder;
    StepCurve pairs0, pairs1;
    ValueCurve ehh0, ehh1;
};

}

std::vector<CoreResult> scanDirection(const HapData& pop1, const HapData*,
    const SweepAxis& axis, const std::vector<char>& isCore, const ScanOptions& opt) {
    if (opt.kind != Kind::Single) throw std::logic_error("PBWT scan: statistic not implemented");

    std::vector<CoreResult> result(isCore.size());
    const int n = axis.size();
    const int chunks = std::max(1, std::min(opt.threads, n / MIN_CHUNK));
    auto work = [&](int c) {
        Worker(pop1, axis, isCore, opt, result).run(int(int64_t(n) * c / chunks), int(int64_t(n) * (c + 1) / chunks));
    };
    if (chunks == 1) {
        work(0);
        return result;
    }
    std::vector<std::future<void>> done;
    ThreadPool pool(chunks);
    for (int c = 0; c < chunks; c++) done.push_back(pool.enqueue(work, c));
    for (auto& d : done) d.get();
    return result;
}

}
