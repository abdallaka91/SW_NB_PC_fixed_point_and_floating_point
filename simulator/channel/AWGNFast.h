/*
 * simulator/channel/AWGNFast.h
 *
 * Copyright (c) 2026 Bertrand LE GAL <bertrand.le-gal@irisa.fr>
 *                    IRISA / Univ. of Rennes / ENSSAT
 *
 * This file is part of the NB polar decoder project (software-nb-polar-decoder).
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along
 * with this program; if not, see <https://www.gnu.org/licenses/>.
 */

//
// Bruit blanc gaussien rapide, repris de CChanelAWGN_FAST (LDPC_NB_decoder_x86) sans la dépendance à CTrame.
//
// std::mt19937 pour les uniformes, Box-Muller sans branchement (log / sin / cos par les polynômes de cephes)
// écrit pour être vectorisé (SSE, AVX, NEON ; AVX2 / AVX-512 en intrinsèques). Chaque objet possède son
// générateur : un objet par thread donne des bruits indépendants et une simulation reproductible pour un nombre
// de threads donné. Les uniformes ont 31 bits, ce qui borne le bruit à environ 6.5 sigma.
//
#ifndef CLASS_AWGNFast
#define CLASS_AWGNFast

#include <random>

class AWGNFast
{
	std::mt19937 rng;

public:
	explicit AWGNFast(const int seed);

	// out[i] += N(0, sigma^2), i < n
	void add_noise(float* out, const int n, const float sigma);
};

#endif
