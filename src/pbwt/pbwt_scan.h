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
#ifndef __PBWT_SCAN_H__
#define __PBWT_SCAN_H__

#include <array>
#include <atomic>
#include <vector>

#include "../hapmap/hapdata.h"
#include "sweep_axis.h"

namespace pbwt {

enum class Kind { Single, SingleUnphased, Cross, Ihh12 };

struct CoreResult {
    Stop stop = Stop::NotCore;
    int gapBp = 0;                 // with Stop::Gap
    double v[4] = {0, 0, 0, 0};    // one-sided integrals, with Ok and EdgeTruncated
};

struct ScanOptions {
    Kind kind;
    bool nsl;                      // no EHH cutoff (nSL; not used by Cross, as XP-nSL has one)
    bool alt, wagh, trunc;         // --alt, --wagh, --trunc-ok
    double cutoff;                 // --cutoff
    int threads;
    std::atomic<int>* progress = nullptr;   // grows to the number of sites of both axes
};

// Extends every core in both directions. result[0] is that of the axis down and
// result[1] that of up, each indexed by locus, as is isCore; every core must be
// a site of both axes. pop2 is nullptr except for
// Kind::Cross. The result does not depend on the number of threads.
// v holds, by kind:
//   Single          iHH1, iHH0
//   SingleUnphased  iHH2, iHH0, ciHH2, ciHH0
//   Cross           population 1, population 2
//   Ihh12           iHH12
std::array<std::vector<CoreResult>, 2> scanBothDirections(const HapData& pop1, const HapData* pop2,
    const SweepAxis& down, const SweepAxis& up, const std::vector<char>& isCore, const ScanOptions& opt);

}

#endif
