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
#include "sweep_axis.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>

namespace pbwt {

SweepAxis::SweepAxis(std::vector<SiteInfo> sites, bool downstream, const AxisOptions& opt_)
    : site(std::move(sites)), opt(opt_), cum(site.size(), 0), lastGap(site.size(), 0) {
    if (!downstream) std::reverse(site.begin(), site.end());
    for (int k = 1; k < size(); k++) {
        const int bp = bpBetween(k - 1, k);
        double length = opt.unitDistance ? 1 : std::fabs(site[k].gen - site[k - 1].gen);
        if (bp > opt.gapScale) length *= double(opt.gapScale) / bp;
        cum[k] = cum[k - 1] + length;
        lastGap[k] = bp > opt.maxGap ? k : lastGap[k - 1];
    }
}

int SweepAxis::bpBetween(int i, int j) const { return std::abs(site[i].bp - site[j].bp); }

int SweepAxis::maxOffset(int q) const {
    if (opt.countLimit) return std::min(std::max(1, opt.maxExtend), q + 1);
    int lo = 1, hi = q + 1;                  // the answer is in lo..hi
    while (lo < hi) {
        const int mid = lo + (hi - lo) / 2;
        if (bpBetween(q - mid, q) >= opt.maxExtend) hi = mid;
        else lo = mid + 1;
    }
    return lo;
}

Extent SweepAxis::resolve(int q, int T, bool trunc) const {
    const int reach = std::min(T, q);
    const int s = lastGap[q];
    if (s > 0 && s > q - reach) return {Stop::Gap, 0, bpBetween(s - 1, s)};
    if (T > q) return {trunc ? Stop::EdgeTruncated : Stop::Edge, q, 0};
    return {Stop::Ok, T, 0};
}

double SweepAxis::integrate(const ValueCurve& v, int q, int T) const {
    double sum = 0;
    for (size_t i = 0; i < v.offset.size() && v.offset[i] <= T; i++) {
        const int from = v.offset[i];
        if (i > 0) sum += 0.5 * (v.value[i - 1] + v.value[i]) * (cum[q - from + 1] - cum[q - from]);
        const int to = i + 1 < v.offset.size() ? std::min(T, v.offset[i + 1] - 1) : T;
        if (to > from) sum += v.value[i] * (cum[q - from] - cum[q - to]);
    }
    return sum;
}

}
