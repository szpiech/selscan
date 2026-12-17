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
#include "pbwt.h"

#include <algorithm>

namespace pbwt {

Pbwt::Pbwt(int nhaps, int start) : a(nhaps), d(nhaps, start), a2(nhaps), d2(nhaps) {
    for (int h = 0; h < nhaps; h++) a[h] = h;
}

void Pbwt::advance(const uint8_t* sym, int nsym, int k) {
    const int M = int(a.size());
    int count[3] = {0, 0, 0};
    for (int h = 0; h < M; h++) count[sym[h]]++;

    if (count[0] == M || count[1] == M || count[2] == M) {   // splits nothing
        if (M > 0) d[0] = k + 1;
        return;
    }

    // Stable partition by symbol. Two haplotypes that become adjacent have
    // matched since the largest divergence between them in the old order.
    const int first[3] = {0, count[0], count[0] + count[1]};
    int next[3] = {first[0], first[1], first[2]};
    if (nsym == 2) {
        int p0 = k + 1, p1 = k + 1;
        int n0 = next[0], n1 = next[1];
        for (int i = 0; i < M; i++) {
            const int h = a[i], di = d[i];
            p0 = std::max(p0, di);
            p1 = std::max(p1, di);
            if (sym[h]) { a2[n1] = h; d2[n1++] = p1; p1 = 0; }
            else        { a2[n0] = h; d2[n0++] = p0; p0 = 0; }
        }
    } else {
        int p[3] = {k + 1, k + 1, k + 1};
        for (int i = 0; i < M; i++) {
            const int h = a[i], di = d[i], s = sym[h];
            for (int j = 0; j < 3; j++) p[j] = std::max(p[j], di);
            a2[next[s]] = h;
            d2[next[s]++] = p[s];
            p[s] = 0;
        }
    }
    for (int s = 0; s < 3; s++) if (count[s] > 0) d2[first[s]] = k + 1;
    a.swap(a2);
    d.swap(d2);
}

}
