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

#include "../thread_pool.h"
#include "ehh_curve.h"
#include "pbwt.h"

namespace pbwt {

namespace {

const int PROGRESS_STEP = 256;     // sites between updates of the progress count
const int MIN_BLOCK = 2000;        // sites; a block also repeats the sites its first core reaches

// Homozygosity term of m haplotypes with P matching pairs, and its value when
// all of them match. Same definitions as twice_num_pair_or_square().
double homozygosity(int64_t P, int m, bool alt) { return alt ? double(m) + 2.0 * double(P) : 2.0 * double(P); }
double normalizer(int m, bool alt) { return alt ? double(m) * m : (m < 2 ? 0 : double(m) * (m - 1)); }

void toHomozygosity(const StepCurve& c, int m, bool alt, double norm, ValueCurve& out) {
    out.offset = c.offset;
    out.value.resize(c.pairs.size());
    for (size_t i = 0; i < c.pairs.size(); i++) out.value[i] = homozygosity(c.pairs[i], m, alt) / norm;
}

// EHH of m haplotypes with the same allele at the core. A class with no pairs
// to compare (normalizer 0) has EHH 1 at the core and 0 beyond it.
void toEhh(const StepCurve& c, int m, bool alt, ValueCurve& out) {
    const double norm = normalizer(m, alt);
    if (norm == 0) {
        out.offset = {0, 1};
        out.value = {1, 0};
        return;
    }
    toHomozygosity(c, m, alt, norm, out);
}

// EHH of m individuals that carry two different genotypes at the core: 1 at
// the core by definition, and the homozygosity of the whole set beyond it.
void toComplementEhh(const StepCurve& c, int m, bool alt, ValueCurve& out) {
    const double norm = normalizer(m, alt);
    out.offset = {0, 1};
    out.value = {1, 0};
    for (size_t i = 0; i < c.pairs.size(); i++) {
        const double v = norm == 0 ? 0 : homozygosity(c.pairs[i], m, alt) / norm;
        if (c.offset[i] <= 1) out.value[1] = v;
        else {
            out.offset.push_back(c.offset[i]);
            out.value.push_back(v);
        }
    }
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
    Worker(const HapData& pop1, const HapData* pop2, const SweepAxis& axis, const std::vector<char>& isCore,
           const ScanOptions& opt, std::vector<CoreResult>& result)
        : pop1(pop1), pop2(pop2), axis(axis), isCore(isCore), opt(opt), result(result),
          unphased(opt.kind == Kind::SingleUnphased || (opt.kind == Kind::Cross && pop1.unphased)),
          M(pop1.nhaps + (pop2 ? pop2->nhaps : 0)), sym(M) {}

    // Scores the cores at steps lo..hi-1.
    void run(int lo, int hi) {
        int reported = lo;         // sites added to the progress count
        auto report = [&](int upTo) {
            if (opt.progress) *opt.progress += upTo - reported;
            reported = upTo;
        };
        int q0 = lo;
        while (q0 < hi && !isCore[axis.locus(q0)]) q0++;
        if (q0 < hi) {
            // Later cores reach no farther back than the first one.
            const int start = std::max(0, q0 - axis.maxOffset(q0));
            Pbwt pbwt(M, start);
            int lastCore = -1, lastT = 0;
            for (int q = start; q < hi; q++) {
                if (q - reported >= PROGRESS_STEP) report(q);
                loadSymbols(axis.locus(q));
                pbwt.advance(sym.data(), unphased ? 3 : 2, q);
                if (q < q0 || !isCore[axis.locus(q)]) continue;
                // Offsets beyond the limit are never needed; the cap tells
                // from the last core how many of them are.
                const int limit = std::min(axis.maxOffset(q), q);
                int cap = limit;
                CoreResult& r = result[axis.locus(q)];
                switch (opt.kind) {
                case Kind::Cross:
                case Kind::Ihh12:
                    // Haplotypes identical from here to the site where the last
                    // core stopped are also identical from that core, so this
                    // core stops there at the latest.
                    if (lastCore >= 0) cap = std::min(limit, lastT + (q - lastCore));
                    r = opt.kind == Kind::Cross ? cross(pbwt, q, cap, limit, lastT) : ihh12(pbwt, q, cap, limit, lastT);
                    break;
                case Kind::SingleUnphased:
                    if (lastCore >= 0 && !opt.nsl) cap = std::min(limit, lastT + lastT / 4 + 8);   // a guess
                    r = singleUnphased(pbwt, q, cap, limit, lastT);
                    break;
                default:
                    if (lastCore >= 0 && !opt.nsl) cap = std::min(limit, lastT + lastT / 4 + 8);   // a guess
                    r = single(pbwt, q, cap, limit, lastT);
                }
                lastCore = q;
            }
        }
        report(hi);
    }

private:
    void loadSymbols(int locus) {
        load(pop1, locus, sym.data());
        if (pop2) load(*pop2, locus, sym.data() + pop1.nhaps);
    }

    void load(const HapData& pop, int locus, uint8_t* out) const {
        const uint64_t* bits = pop.hapEntries[locus].hapbitset->bits;
        for (int h = 0; h < pop.nhaps; h++) out[h] = (bits[h >> 6] >> (h & 63)) & 1;
        if (unphased) {      // genotypes: xorbitset marks the 2s
            const uint64_t* twos = pop.hapEntries[locus].xorbitset->bits;
            for (int h = 0; h < pop.nhaps; h++) out[h] |= ((twos[h >> 6] >> (h & 63)) & 1) << 1;
        }
    }

    // The offset at which the extension from step q stops. stopBy(cap) builds
    // the curves up to the cap and returns the offset at which they meet a
    // stopping rule, or NO_STOP; it is called again with a larger cap until
    // one is met or the curves reach the limit.
    template <class StopBy>
    int findStop(int q, int cap, int limit, int& lastT, StopBy stopBy) {
        int T;
        while ((T = stopBy(cap)) == NO_STOP && cap < limit) cap = std::min(limit, 4 * cap + 64);
        T = std::min(T, axis.maxOffset(q));
        lastT = std::min(T, q);
        return T;
    }

    CoreResult single(const Pbwt& pbwt, int q, int cap, int limit, int& lastT) {
        const int n1 = pop1.hapEntries[axis.locus(q)].hapbitset->num_1s, n0 = M - n1;
        int cut1 = NO_STOP, cut0 = NO_STOP;
        const int T = findStop(q, cap, limit, lastT, [&](int c) {
            builder.block(pbwt.div(), 0, n0, q, c, pairs0);
            builder.block(pbwt.div(), n0, M, q, c, pairs1);
            toEhh(pairs1, n1, opt.alt, ehh1);
            toEhh(pairs0, n0, opt.alt, ehh0);
            if (!opt.nsl) {
                cut1 = firstAtOrBelow(ehh1, opt.cutoff);
                cut0 = firstAtOrBelow(ehh0, opt.cutoff);
            }
            const int unique = std::max(1, std::max(firstUnique(pairs1), firstUnique(pairs0)));
            return std::min(std::max(cut1, cut0), unique);
        });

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

    // Genotypes: the order holds the classes 0, 1 (heterozygotes) and 2 in turn.
    CoreResult singleUnphased(const Pbwt& pbwt, int q, int cap, int limit, int& lastT) {
        const HapEntry& core = pop1.hapEntries[axis.locus(q)];
        const int n1 = core.hapbitset->num_1s, n2 = core.xorbitset->num_1s, n0 = M - n1 - n2;
        int cut2 = NO_STOP, cut0 = NO_STOP;
        const int T = findStop(q, cap, limit, lastT, [&](int c) {
            builder.block(pbwt.div(), 0, n0, q, c, pairs0);
            builder.block(pbwt.div(), n0, n0 + n1, q, c, pairs1);
            builder.block(pbwt.div(), n0 + n1, M, q, c, pairs2);
            toEhh(pairs2, n2, opt.alt, ehh2);
            toEhh(pairs0, n0, opt.alt, ehh0);
            if (!opt.nsl) {
                cut2 = firstAtOrBelow(ehh2, opt.cutoff);
                cut0 = firstAtOrBelow(ehh0, opt.cutoff);
            }
            const int unique = std::max({1, firstUnique(pairs0), firstUnique(pairs1), firstUnique(pairs2)});
            return std::min(std::max(cut2, cut0), unique);
        });

        CoreResult r;
        const Extent e = axis.resolve(q, T, opt.trunc);
        r.stop = e.stop;
        r.gapBp = e.gapBp;
        if (e.stop == Stop::Ok || e.stop == Stop::EdgeTruncated) {
            r.v[0] = axis.integrate(ehh2, q, std::min(e.T, cut2));
            r.v[1] = axis.integrate(ehh0, q, std::min(e.T, cut0));
            addCurves(pairs0, pairs1, pairs01);
            addCurves(pairs1, pairs2, pairs12);
            toComplementEhh(pairs01, n0 + n1, opt.alt, complement);
            r.v[2] = axis.integrate(complement, q, e.T);
            toComplementEhh(pairs12, n1 + n2, opt.alt, complement);
            r.v[3] = axis.integrate(complement, q, e.T);
        }
        return r;
    }

    // The pooled sample decides where the extension stops. Each population is
    // integrated up to there, or until its own haplotypes are all different.
    CoreResult cross(const Pbwt& pbwt, int q, int cap, int limit, int& lastT) {
        const int T = findStop(q, cap, limit, lastT, [&](int c) {
            builder.pooled(pbwt.order(), pbwt.div(), pop1.nhaps, q, c, pooled);
            toEhh(pooled[2], M, opt.alt, ehh0);
            return firstAtOrBelow(ehh0, opt.cutoff);
        });

        CoreResult r;
        const Extent e = axis.resolve(q, T, opt.trunc);
        r.stop = e.stop;
        r.gapBp = e.gapBp;
        if (e.stop == Stop::Ok || e.stop == Stop::EdgeTruncated) {
            const HapData* pop[2] = {&pop1, pop2};
            for (int i = 0; i < 2; i++) {
                const int end = std::min(e.T, firstUnique(pooled[i]));
                if (end == 0) continue;          // nothing to integrate, and the normalizer may be 0
                const double norm = opt.wagh && !opt.alt ? waghNormalizer(*pop[i], axis.locus(q))
                                                         : normalizer(pop[i]->nhaps, opt.alt);
                toHomozygosity(pooled[i], pop[i]->nhaps, opt.alt, norm, ehh1);
                r.v[i] = axis.integrate(ehh1, q, end);
            }
        }
        return r;
    }

    // --wagh: pairs that carry the same allele at the core, times 2
    static double waghNormalizer(const HapData& pop, int locus) {
        const int n1 = pop.hapEntries[locus].hapbitset->num_1s;
        return normalizer(n1, false) + normalizer(pop.nhaps - n1, false);
    }

    CoreResult ihh12(const Pbwt& pbwt, int q, int cap, int limit, int& lastT) {
        const double norm = normalizer(M, opt.alt);
        const int T = findStop(q, cap, limit, lastT, [&](int c) {
            ehh12Curve(pbwt.div(), q, c, groups);
            ehh0.offset = groups.offset;
            ehh0.value.resize(groups.offset.size());
            int unique = NO_STOP;
            for (size_t i = 0; i < groups.offset.size(); i++) {
                ehh0.value[i] = (homozygosity(groups.pairs[i], M, opt.alt) + 2.0 * groups.top1[i] * groups.top2[i]) / norm;
                if (unique == NO_STOP && groups.groups[i] == M) unique = std::max(1, groups.offset[i]);
            }
            return std::min(firstAtOrBelow(ehh0, opt.cutoff), unique);
        });

        CoreResult r;
        const Extent e = axis.resolve(q, T, opt.trunc);
        r.stop = e.stop;
        r.gapBp = e.gapBp;
        if (e.stop == Stop::Ok || e.stop == Stop::EdgeTruncated) r.v[0] = axis.integrate(ehh0, q, e.T);
        return r;
    }

    const HapData& pop1;
    const HapData* pop2;
    const SweepAxis& axis;
    const std::vector<char>& isCore;
    const ScanOptions& opt;
    std::vector<CoreResult>& result;
    const bool unphased;
    const int M;                   // haplotypes (individuals if unphased) of all populations
    std::vector<uint8_t> sym;
    CurveBuilder builder;
    StepCurve pairs0, pairs1, pairs2, pairs01, pairs12, pooled[3];
    Ehh12Curve groups;
    ValueCurve ehh0, ehh1, ehh2, complement;
};

}

std::array<std::vector<CoreResult>, 2> scanBothDirections(const HapData& pop1, const HapData* pop2,
    const SweepAxis& down, const SweepAxis& up, const std::vector<char>& isCore, const ScanOptions& opt) {
    std::array<std::vector<CoreResult>, 2> result;
    const SweepAxis* axis[2] = {&down, &up};
    for (auto& r : result) r.resize(isCore.size());
    auto work = [&](int d, int lo, int hi) { Worker(pop1, pop2, *axis[d], isCore, opt, result[d]).run(lo, hi); };
    if (opt.threads <= 1) {
        for (int d = 0; d < 2; d++) work(d, 0, axis[d]->size());
        return result;
    }
    // Both directions share the threads, so one that is done early takes a block
    // of the other direction. Smaller blocks were not faster.
    std::vector<std::future<void>> done;
    ThreadPool pool(opt.threads);
    for (int d = 0; d < 2; d++) {
        const int n = axis[d]->size();
        const int blocks = std::max(1, std::min(opt.threads, n / MIN_BLOCK));
        for (int b = 0; b < blocks; b++)
            done.push_back(pool.enqueue(work, d, int(int64_t(n) * b / blocks), int(int64_t(n) * (b + 1) / blocks)));
    }
    for (auto& f : done) f.get();
    return result;
}

}
