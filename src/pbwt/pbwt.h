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
#ifndef __PBWT_H__
#define __PBWT_H__

#include <cstdint>
#include <vector>

namespace pbwt {

// Positional Burrows-Wheeler transform of a set of haplotypes (or of
// multilocus genotypes), updated one site ("step") at a time.
class Pbwt {
public:
    // The first call to advance() must be for step `start`. Matches that
    // would begin before `start` are recorded as beginning there.
    Pbwt(int nhaps, int start);

    // Add step k. sym[h] is the symbol of haplotype h, 0 <= sym[h] < nsym <= 3.
    void advance(const uint8_t* sym, int nsym, int k);

    // Haplotypes sorted by their sequences read backwards from the last step.
    const std::vector<int>& order() const { return a; }

    // div()[i] is the first step from which order()[i-1] and order()[i] are
    // identical up to the last step k, or k+1 if they differ at k. div()[0] = k+1.
    const std::vector<int>& div() const { return d; }

private:
    std::vector<int> a, d, a2, d2;
};

}

#endif
