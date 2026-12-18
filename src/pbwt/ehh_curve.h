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
#ifndef __PBWT_EHH_CURVE_H__
#define __PBWT_EHH_CURVE_H__

#include <cstdint>
#include <vector>

namespace pbwt {

// Offsets count sites away from the core, which is the last step q added to
// the PBWT. P(t) is the number of pairs of haplotypes identical at offsets
// 0..t. All functions are exact for t <= cap and store no offset above cap.

// P(t) = pairs[i] for offset[i] <= t < offset[i+1]; offset[0] = 0.
struct StepCurve {
    std::vector<int> offset;
    std::vector<int64_t> pairs;
};

// Computes P(t) from the divergence array. Owns scratch buffers, so each
// thread needs its own.
class CurveBuilder {
public:
    // Haplotypes at positions lo..hi-1 of the order, which must all carry the
    // same allele at the core.
    void block(const std::vector<int>& div, int lo, int hi, int q, int cap, StepCurve& out);

    // All haplotypes: out[0] for those with id < n1, out[1] for the others,
    // out[2] for the pooled sample.
    void pooled(const std::vector<int>& order, const std::vector<int>& div,
                int n1, int q, int cap, StepCurve out[3]);

private:
    // an edge joins positions u-1 and u of the order
    struct Edge { int u, offset, before; };   // before: ids < n1 at positions < u
    std::vector<Edge> kept, stack;
    std::vector<int64_t> drop;     // pairs lost at each offset, ncurves per offset
    std::vector<uint64_t> used;    // bitset of the offsets with a drop
    int top = -1;                  // largest offset with a drop, -1 if none

    void reserveOffsets(int cap, int ncurves);
    void collect(int ncurves, const int64_t* pairs0, StepCurve* const* out);
};

// P(t) of two disjoint sets with no matching pairs between them.
void addCurves(const StepCurve& a, const StepCurve& b, StepCurve& out);

// As StepCurve, with the sizes of the two largest groups of identical
// haplotypes (top2 = 0 if there is one group) and the number of groups.
struct Ehh12Curve {
    std::vector<int> offset;
    std::vector<int64_t> pairs;
    std::vector<int> top1, top2, groups;
};

void ehh12Curve(const std::vector<int>& div, int q, int cap, Ehh12Curve& out);

}

#endif
