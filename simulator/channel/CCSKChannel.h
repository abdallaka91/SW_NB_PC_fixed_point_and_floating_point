/*
 * simulator/channel/CCSKChannel.h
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
// Canal CCSK (Cyclic Code Shift Keying) du simulateur, porté depuis LDPC_NB_decoder_x86/simulation
// (CModulationCCSK, CChanelAWGN_FAST, CSymbolProbabilityCCSK) sans la dépendance à CTrame :
//
//   symboles -> modulation CCSK (q chips +-1 par symbole) -> AWGN -> corrélation avec les q décalages
//            -> coûts (max_k c_k - c_g) / llr_sigma^2 -> probabilités exp(-coût) normalisées
//
// Le symbole s de GF(q) est envoyé comme la séquence de base décalée cycliquement de s positions
// (chip i = a[(i - s) mod q]). Les séquences et la corrélation (directe ou FFT, sans FFTW) sont celles de
// CCSKSequences / CCSKCorrelator.
//
// Les ressources (générateurs, corrélateur, buffers) sont propres à chaque thread : thread_id < num_threads.
//
#ifndef CLASS_CCSKChannel
#define CLASS_CCSKChannel

#include <cstdint>
#include <memory>
#include <random>
#include <vector>

#include "AWGNFast.h"
#include "CCSKCorrelator.h"

class CCSKChannel
{
	struct ThreadResources
	{
		std::mt19937                       rng;        // source des symboles
		std::uniform_int_distribution<int> sym_dist;
		AWGNFast                           noise;
		CCSKCorrelator                     corr;
		std::vector<float>                 signal;     // N * q chips reçus
		std::vector<float>                 proba;      // N * q probabilités

		ThreadResources(const int q, const int N, const int seed, const CCSKCorrelator::Engine engine);
	};

	const int          _q;
	const int          _N;
	const float        _noise_sigma;
	const float        _llr_sigma;
	std::vector<float> _chips;                         // séquence de base en +-1, répétée deux fois (2 q)

	std::vector<std::unique_ptr<ThreadResources>> _res;

	ThreadResources& res(const int thread_id);

public:
	CCSKChannel(const int q, const int N, const float noise_sigma, const float llr_sigma, const int num_threads = 1,
	            const CCSKCorrelator::Engine engine = CCSKCorrelator::AUTO);

	// q chips +-1 de la séquence décalée de 's'
	const float* chips(const int s) const { return &_chips[(_q - s) & (_q - 1)]; }

	const char* engine() const { return _res.front()->corr.name(); }

	// K symboles aléatoires uniformes dans GF(q)
	void generate_random_symbols(uint16_t* tx_symbol, const int K, const int thread_id = 0);

	// Modulation + bruit + démodulation des N symboles : renvoie N * q probabilités (buffer du thread)
	float* simulate_frame(const uint16_t* tx_symbol, const int thread_id = 0);

	// Étapes séparées (tests) : modulation seule, puis coûts à partir de N * q chips reçus
	void modulate(const uint16_t* tx_symbol, float* signal) const;
	void costs(const float* signal, float* cost, const int thread_id = 0);
};

#endif
