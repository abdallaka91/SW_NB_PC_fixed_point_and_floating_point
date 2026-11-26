/*
 * Copyright Université Rennes and Université Bretagne Sud
 * contributor(s) : Bertrand Le Gal   (2025-2026),
 *                  Abdallah Abdallah (2025-2026),
 *                  Camille  Monière  (2025-2026)
 *
 * bertrand.le-gal@univ-rennes.fr,
 * abdallah.abdallah@univ-ubs.fr,
 * camille.moniere@univ-ubs.fr
 *
 * This software is governed by the CeCILL license under French law and
 * abiding by the rules of distribution of free software.  You can  use,
 * modify and/ or redistribute the software under the terms of the CeCILL
 * license as circulated by CEA, CNRS and INRIA at the following URL
 * "http://www.cecill.info".
 *
 * As a counterpart to the access to the source code and  rights to copy,
 * modify and redistribute granted by the license, users are provided only
 * with a limited warranty  and the software's author,  the holder of the
 * economic rights,  and the successive licensors  have only  limited
 * liability.
 *
 * In this respect, the user's attention is drawn to the risks associated
 * with loading,  using,  modifying and/or developing or reproducing the
 * software by the user in light of its specific status of free software,
 * that may mean  that it is complicated to manipulate,  and  that  also
 * therefore means  that it is reserved for developers  and  experienced
 * professionals having in-depth computer knowledge. Users are therefore
 * encouraged to load and test the software's suitability as regards their
 * requirements in conditions enabling the security of their systems and/or
 * data to be ensured and,  more generally, to use and operate it in the
 * same conditions as regards security.
 *
 * The fact that you are presently reading this means that you have had
 * knowledge of the CeCILL license and that you accept its terms.
 */
#include "naive_scf_oracle.hpp"
#include "impl/f_function.hpp"
#include "impl/g_function.hpp"
#include <algorithm>
//
//
//
//
bool compareByValue(const scf_oracle_data &a, const scf_oracle_data &b)
{
	return a.v > b.v;
}
//
//
//
//
float sum(std::vector<float> &data)
{
	float sum = data[0];
	for (int i = 1; i < (int) data.size(); i++)
	{
		sum += data[i];
	}
	return sum;
}
//
//
//
//
int sum(std::vector<int> &data)
{
	int sum = data[0];
	for (int i = 1; i < (int) data.size(); i++)
	{
		sum += data[i];
	}
	return sum;
}
//
//
//
//
template <int gf_size>
scf_couple argmax_dist(const float *value, const int idx)
{
	std::vector<scf_oracle_data> liste;
	for (int i = 0; i < (int) gf_size; i++)
	{
		const scf_oracle_data v = {value[i], i};
		liste.push_back(v);
	}
	std::sort(liste.begin(), liste.end(), compareByValue);
	for (int i = 0; i < (int) gf_size; i++)
	{
		// printf("%2d %6.3f - ", liste[i].idx, liste[i].v);
		if (liste[i].idx == idx)
		{
			// printf("\n");
			return scf_couple {i, liste[i].v};
		}
	}
	return {0, 0.f};
}
//
//
//
//
template <int gf_size>
naive_scf_oracle<gf_size>::naive_scf_oracle(const int n, const int *frozen_symb, const int L, const int M, const bool _debug)
	: decoder(gf_size, n, frozen_symb), nFlips(L), maxDist(M), debug(_debug), distance(nFlips), error_pos(nFlips), nCorrected(nFlips), error_proba(nFlips),  p_order(n), n_lists(n)
{
	channel = new symbols_t[N];
	internal = new symbols_t[N];
	symbols = new uint16_t[N];
	results = new uint16_t[N]; // les données pour le mode genie aided !

	for (int f = 0; f < nFlips; f++)
	{
		distance[f].resize(gf_size);
		for (int i = 0; i < (int) distance.size(); i++)
		{
			distance[f][i] = 0;
		}
	}

	for (int f = 0; f < nFlips; f++)
	{
		error_pos[f].resize(N);
		for (int i = 0; i < (int) error_pos[f].size(); i++)
		{
			error_pos[f][i] = 0;
		}
	}

	for (int f = 0; f < nFlips; f++)
	{
		nCorrected[f] = 0;
	}

	for (int f = 0; f < nFlips; f++)
	{
		error_proba[f].resize(N);
		for (int n = 0; n < N; n++)
		{
			error_proba[f][n].resize(10);
			for (int i = 0; i < (int) error_proba[f][n].size(); i++)
			{
				error_proba[f][n][i] = 0;
			}
		}
	}
}
//
//
//
//
template <int gf_size>
naive_scf_oracle<gf_size>::naive_scf_oracle()
	: decoder(0, 0, nullptr), nFlips(0), maxDist(0), debug(false),  p_order(0), n_lists(0)
{
	internal = nullptr;
	symbols = nullptr;
	printf("(EE) Error we should never be there...\n");
	printf("(EE) %s %d\n", __FILE__, __LINE__);
	exit(EXIT_FAILURE);
}
//
//
//
//
template <int gf_size>
naive_scf_oracle<gf_size>::~naive_scf_oracle()
{
	if (debug >= 1)
	{
		printf("(DD)\n");
		printf("(DD)\n");
		printf("(DD) Dumping decoder statistics\n");
		//
		// Gestion de la probabilité des argmax sur les erreurs
		//
		for (int f = 0; f < nFlips; f++)
		{
			printf("(DD) #frames corrected %d-symbol flipped = %6d\n", f, nCorrected[f]);
		}
		printf("(DD)\n");
		for (int f = 0; f < nFlips; f++)
		{
			color_bgreen();
			printf("(DD) Statistics for Flip(%d)\n", f);
			color_reset();

			const float scale = ((float)sum(distance[f])) / 100.f;
			int idx = 0;
			for (int i = 0; i < N; i++)
			{
				const float p = (float)distance[f][i] / scale;
				idx = (p >= 0.1) ? i : idx;
			}
			color_bgreen();
			std::cout << "(DD) Argmax dist[" << idx << "] : ";
			color_reset();

			for (int i = 1; i < idx - 1; i++)
			{
				printf("%d ", i);
			}
			float pSum = 0.f;
			std::cout << std::endl;
			for (int i = 1; i < idx - 1; i++)
			{
				const float p = (float)distance[f][i] / scale;
				if (p >= 0.1f)
				{
					pSum += p;
					printf("(DD)    [%2d %5.2f%% %6.2f%%]\n", i, p, pSum);
				}
			}
			//
			// Gestion de la probabilité d'erreur des différents symbols
			//
			const float scErr = ((float)sum(error_pos[f])) / 100.f;
			color_bgreen();
			std::cout << "(DD) Error positons in K [" << idx << "] : ";
			color_reset();
			for (int i = 1; i < N - 1; i++)
			{
				if (frozen[i] == false)
				{
					if (error_pos[f][i] != 0)
					{
						printf("%d ", i);
					}
				}
			}
			std::cout << std::endl;
			float eSum = 0.f;
			for (int i = 1; i < N - 1; i++)
			{
				if ( p_order[i] <= 4 ) color_byellow();
				if (frozen[i] == false)
				{
					const float p = (float)error_pos[f][i] / scErr;
					if (p >= 0.1f)
					{
						eSum += p;
						printf("(DD)    [Node id: %2d | relibility: %2d | %5.2f%% %6.2f%%] : (", i, p_order[i], p, eSum);
						//
						const float ss = (float)sum(error_proba[f][i]) / 100.f;
						for (int q = 0; q < 10; q++)
						{
							if (error_proba[f][i][q] == 0)
								printf("--- ");
							else
							{
								const float ff = ((float)error_proba[f][i][q]) / ss;
								printf("%3d ", (int)ff);
							}
						}
						printf("\n");
					}
				}
				if ( p_order[i] <= K/4 ) color_reset();
			}
			std::cout << "(DD)" << std::endl;
			printf("(DD)\n");
		}
	}

	delete[] channel;
	delete[] internal;
	delete[] symbols;
	delete[] results;
}
//
//
//
//
//
inline bool isCorrectlyCorrected(const uint16_t *dec, const uint16_t *ref, const int N)
{
	bool is_correct = true;
	for (int i = 0; i < N; i++)
	{
		is_correct &= (dec[i] == ref[i]);
	}
	return is_correct;
}
//
//
//
//
//
template <int gf_size>
void naive_scf_oracle<gf_size>::execute(void *s_channel, uint16_t *decoded)
{
	dec_start();
	//
	nFixs = nFlips;
	//
	//
	execute_real(s_channel, decoded);
	//
	//
	if (nFixs == nFlips)
	{
		dec_stop();
		return;
	}

	// if ( isCorrectlyCorrected(decoded, results, N) ) {
	nCorrected[nFlips - nFixs - 1] += 1;
	//    return;
	//}
	//
	//
	//
	//
	dec_stop();
}
//
//
//
//
template <int gf_size>
void naive_scf_oracle<gf_size>::execute_real(void *s_channel, uint16_t *decoded)
{
	//
	//
	//
	symbols_s<gf_size> *i_channel = static_cast<symbols_s<gf_size> *>(s_channel);
	for (int i = 0; i < N; i++)
	{
		channel[i] = convert_to_symbols_tagged<gf_size>(i_channel[i].value,  false);
	}
	const int n = N / 2; // Assuming size is the number of symbols
	//
	for (int i = 0; i < n; i++)
	{
		f_function(internal + i, channel + i, channel + n + i);
	}
	//
	middle_node(internal, internal + n, decoded, symbols, n, 0); // On descend à gauche
	//
	for (int i = 0; i < n; i++)
	{
		g_function(internal + i, channel + i, channel + n + i, symbols[i]);
	}
	//
	middle_node(internal, internal + n, decoded, symbols, n, n); // On descend à droite
	//
	//
	//
}
//
//
//
//
//
template <int gf_size>
void naive_scf_oracle<gf_size>::middle_node(
	symbols_tagged<gf_size>*inputs,	 // Inputs are the symbols from the channel (from the right)
	symbols_tagged<gf_size>*internal, // Internal nodes are the symbols computed during the process (to the left)
	uint16_t *decoded,	 // Decoded symbols are the final output of the decoder (done on the left)
	uint16_t *symbols,	 // Symbols are the ones going from leafs to root (done on the left)
	int size,			 // Size is the number of symbols (should be a power of 2)
	const int symbol_id) // Symbol ID is the index of the FIRST symbol in the symbols array
{
	const int n = size / 2; // Assuming size is the number of symbols
	//
	for (int i = 0; i < n; i++)
	{
		f_function(internal + i, inputs + i, inputs + n + i);
	}
	//
	if (n == 1)
	{
		leaf_node(internal, decoded, symbols, symbol_id);
	}
	else
	{
		middle_node(internal, internal + n, decoded, symbols, n, symbol_id);
	}
	//
	for (int i = 0; i < n; i++)
	{
		g_function(internal + i, inputs + i, inputs + n + i, symbols[symbol_id + i]);
	}
	//
	if (n == 1)
	{
		leaf_node(internal, decoded, symbols, symbol_id + n);
	}
	else
	{
		middle_node(internal, internal + n, decoded, symbols, n, symbol_id + n);
	}
	//
	for (int i = 0; i < n; i++)
	{
		symbols[symbol_id + i] ^= symbols[symbol_id + n + i];
	}
	//
}
//
//
//
//
template <int gf_size>
void naive_scf_oracle<gf_size>::leaf_node(
	symbols_tagged<gf_size>*var,
	uint16_t *decoded,
	uint16_t *symbols,
	const int symbol_id)
{
	//
	// Switch from frequency to time domain if needed
	//
	if (frozen[symbol_id] == true)
	{
		decoded[symbol_id] = 0;
		symbols[symbol_id] = 0;
		return;
	}

	if (var->is_freq)
	{
		FWHT<gf_size>(var->value);
		var->is_freq = false;
	}
	normalize<gf_size>(var->value);

	// show<gf_size>(var->value);

	int max_index = argmax<gf_size>(var->value);

	//
	// On corrige ou pas l'erreur si il y en a une...
	//
	if (max_index != results[symbol_id]) // on a une erreur de décodage...
	{
		if (nFixs > 0)
		{ // il nous reste encore des jetons de correction ?
			//
			// On indique que ce symbol est problematique
			//
			error_pos[nFlips - nFixs][symbol_id] += 1;
			//
			// On calcule la position du bon symbol dans l'ordre des argmax
			//
			const scf_couple d_argmax = argmax_dist<gf_size>(var->value, results[symbol_id]);
			const int slice = 99.f * d_argmax.p;
			const int cell = slice / 10;
			error_proba[nFlips - nFixs][symbol_id][cell] += 1;
			//
			distance[nFlips - nFixs][d_argmax.idx] += 1;
			//
			// On corrige la décision qui a été prise (si inf. distance max)
			//
			if (d_argmax.idx <= maxDist)
			{
				max_index = results[symbol_id];
			}
			nFixs -= 1;
		}
	}

	decoded[symbol_id] = max_index;
	symbols[symbol_id] = max_index;
}
//
//
//
//
//
//
//
// ============================================================
//  Fonction d'allocation externe
// ============================================================
//
decoder* allocate_scf_oracle(const int GF, const int N, const int* f_vector, const int size, const int dist, const bool debg)
{
	decoder* ptr = nullptr;
	if (GF ==    8) ptr = new naive_scf_oracle<   8>(N, f_vector, size, dist, debg);
	else if (GF ==   16) ptr = new naive_scf_oracle<  16>(N, f_vector, size, dist, debg);
	else if (GF ==   32) ptr = new naive_scf_oracle<  32>(N, f_vector, size, dist, debg);
	else if (GF ==   64) ptr = new naive_scf_oracle<  64>(N, f_vector, size, dist, debg);
	else if (GF ==  128) ptr = new naive_scf_oracle< 128>(N, f_vector, size, dist, debg);
	else if (GF ==  256) ptr = new naive_scf_oracle< 256>(N, f_vector, size, dist, debg);
	else if (GF ==  512) ptr = new naive_scf_oracle< 512>(N, f_vector, size, dist, debg);
	else if (GF == 1024) ptr = new naive_scf_oracle<1024>(N, f_vector, size, dist, debg);
	else if (GF == 2048) ptr = new naive_scf_oracle<2048>(N, f_vector, size, dist, debg);
	else if (GF == 4096) ptr = new naive_scf_oracle<4096>(N, f_vector, size, dist, debg);
	return ptr;
}
//
//
//
//
//
