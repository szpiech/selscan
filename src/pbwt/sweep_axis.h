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
#ifndef __PBWT_SWEEP_AXIS_H__
#define __PBWT_SWEEP_AXIS_H__

#include <limits>
#include <vector>

namespace pbwt {

struct SiteInfo {
    int locus;     // index in MapData and HapData
    int bp;        // physical position
    double gen;    // genetic position
};

struct AxisOptions {
    int gapScale, maxGap;   // --gap-scale, --max-gap
    bool unitDistance;      // one unit per site (nSL, XP-nSL), not genetic distance
    bool countLimit;        // maxExtend is a number of sites, not of bp
    int maxExtend;
};

enum class Stop { NotCore, Ok, EdgeTruncated, Edge, Gap };

struct Extent {
    Stop stop;
    int T;         // offset at which the integration ends (Ok, EdgeTruncated)
    int gapBp;     // size of the gap reached (Gap)
};

const int NO_STOP = std::numeric_limits<int>::max();

// values[i] holds from offset[i] up to the next offset; offset[0] = 0.
struct ValueCurve {
    std::vector<int> offset;
    std::vector<double> value;
};

// The sites of one sweep in the order they are added to the PBWT, with the
// distance and stopping rules of selscan. Step q is the core, and offset t is
// step q - t. A downstream extension (towards lower positions) is read from a
// sweep in increasing position, and an upstream one from the reverse.
class SweepAxis {
public:
    SweepAxis(std::vector<SiteInfo> sites, bool downstream, const AxisOptions& opt);

    int size() const { return int(site.size()); }
    int locus(int q) const { return site[q].locus; }

    // Scaled distance from the core to offset t.
    double dist(int q, int t) const { return cum[q] - cum[q - t]; }

    // First offset t >= 1 that reaches the maximum extension, or q + 1 if the
    // sweep holds no such site.
    int maxOffset(int q) const;

    // What an extension does whose stopping rules are met at offset T.
    Extent resolve(int q, int T, bool trunc) const;

    // Trapezoid rule over offsets 0..T, T <= q.
    double integrate(const ValueCurve& v, int q, int T) const;

private:
    std::vector<SiteInfo> site;
    AxisOptions opt;
    std::vector<double> cum;     // scaled distance from step 0
    std::vector<int> lastGap;    // last step s <= k with a gap between s - 1 and s, or 0
    int bpBetween(int i, int j) const;
};

}

#endif
