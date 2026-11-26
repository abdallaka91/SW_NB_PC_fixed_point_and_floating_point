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
#include "naive_scf.hpp"
#include "./impl/f_function.hpp"
#include "./impl/g_function.hpp"
#include <algorithm>
//
//
inline bool compareByValue(const scf_data &a, const scf_data &b)
{
	return a.v < b.v;
}
//
//
template <int gf_size>
inline void show(const float *symb, const bool freq)
{
	if (freq) printf("Frequency values\n");
	else printf("Probability values\n");
	for (int i = 0; i < (int) gf_size; i++)
	{
		if (i == 0)
			printf("%3d :", i);
		else if (i % 8 == 0)
			printf("\n%3d :", i);
		printf("%+1.3f ", symb[i]);
	}
	printf("\n");
}
//
//
//
template <int gf_size>
naive_scf<gf_size>::naive_scf(const int n, const int *frozen_symb, const int L, const int P, const bool debug)
	: decoder(gf_size, n, frozen_symb), nFlips(L), nArgs(P), dump(debug)
{
	channel  = new symbols_t[N];
	internal = new symbols_t[N];
	symbols  = new uint16_t[N];
	results  = new uint16_t[N]; // les données pour le mode genie aided !
	reliab.resize(N);
	p_order.resize(N);
}
//
//
//
//
//
template <int gf_size>
naive_scf<gf_size>::naive_scf()
	: decoder(0, 0, nullptr), nFlips(0), nArgs(0), dump(false)
{
	internal = nullptr;
	symbols  = nullptr;
	printf("(EE) Error we should never be there...\n");
	printf("(EE) %s %d\n", __FILE__, __LINE__);
	exit(EXIT_FAILURE);
}
//
//
//
//
//
template <int gf_size>
naive_scf<gf_size>::~naive_scf()
{
	delete[] channel;
	delete[] internal;
	delete[] symbols;
	delete[] results;
}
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
template <int gf_size>
void naive_scf<gf_size>::execute(void *s_channel, uint16_t *decoded)
{
	dec_start();
	//
	corr_mode = false;
	smallest_idx = -1;
	//
	for (int i = 0; i < N; i++)
	{
		reliab[i].v = 2.f;
		reliab[i].idx = i;
	}
	//
	execute_real(s_channel, decoded);
	//
	//
	if (isCorrectlyCorrected(decoded, results, N))
	{
		dec_stop();
		return; // on arrete le decoding !
	}
	//
	// Utilisée pour colorer le mode debug/dump
	//
	int first_error  = -1;
	int correct_symb = -1;
	if (dump == true)
	{
		for (int i = 0; i < N; i++)
		{
			if (frozen[i] == false)
			{
				if (decoded[i] != results[i])
				{
					first_error = i;
					correct_symb = results[i];
					break;
				}
			}
		}
	}
	//
	//
	std::sort(reliab.begin(), reliab.end(), compareByValue);
	//
	//
	corr_mode = true;
	for (int a = 1; a <= nArgs; a += 1)
	{

		// la distance entre l'argmax1 et celui utilisé...
		argmax_idx = a;

		for (int t = 0; t < nFlips; t += 1)
		{
			//
			//
			smallest_idx = reliab[t].idx;
			//
			//
			execute_real(s_channel, decoded);
			//
			//
			if (isCorrectlyCorrected(decoded, results, N))
			{
				dec_stop();
				return; // on arrete le decoding !
			}
			//
			//
		}
	}
	//
	//
	//
	if (dump == true)
	{
		const int n_symb = 8;
		//
		//
		//
		printf("\n");
		printf("first_error = %d [symb reliab = %d]- correct_symb = %d \n", first_error, p_order[first_error], correct_symb);
		printf("Decis : ");
		for (int i = 0; i < n_symb; i++)
		{
			if (frozen[reliab[i].idx] == false)
			{ // la position est elle frozen ?
				if (reliab[i].idx == first_error)
				{
					printf("\e[1;32m%5d\e[0m ", reliab[i].idx);
				}
				else
				{
					printf("\e[1;31m%5d\e[0m ", reliab[i].idx);
				}
			}
		}
		//
		//
		//
		printf("\n");
		printf("Score : ");
		for (int i = 0; i < n_symb; i++)
		{
			if (frozen[reliab[i].idx] == false)
			{
				if (reliab[i].idx == first_error)
				{
					printf("\e[1;32m%1.3f\e[0m ", reliab[i].v);
				}
				else
				{
					printf("\e[1;31m%1.3f\e[0m ", reliab[i].v);
				}
			}
		}
		//
		//
		printf("\n--------");
		for (int i = 0; i < n_symb; i++)
			printf("----- ");
		//
		//
		printf("\nc1.id : ");
		for (int i = 0; i < n_symb; i++)
		{
			if (frozen[reliab[i].idx] == false)
			{
				if ((reliab[i].idx == first_error) && (reliab[i].c1.idx == correct_symb))
				{
					printf("\e[1;32m%5d\e[0m ", reliab[i].c1.idx);
				}
				else if ((reliab[i].idx == first_error) && (reliab[i].c1.idx != correct_symb))
				{
					printf("\e[1;33m%5d\e[0m ", reliab[i].c1.idx);
				}
				else
				{
					printf("\e[1;31m%5d\e[0m ", reliab[i].c1.idx);
				}
			}
		}
		//
		printf("\nc1.pb : ");
		for (int i = 0; i < n_symb; i++)
		{
			if (frozen[reliab[i].idx] == false)
			{
				if ((reliab[i].idx == first_error) && (reliab[i].c1.idx == correct_symb))
				{
					printf("\e[1;32m%1.3f\e[0m ", reliab[i].c1.p);
				}
				else if ((reliab[i].idx == first_error) && (reliab[i].c1.idx != correct_symb))
				{
					printf("\e[1;33m%1.3f\e[0m ", reliab[i].c1.p);
				}
				else
				{
					printf("\e[1;31m%1.3f\e[0m ", reliab[i].c1.p);
				}
			}
		}
		//
		//
		printf("\n--------");
		for (int i = 0; i < n_symb; i++)
			printf("----- ");
		//
		//
		printf("\nc2.id : ");
		for (int i = 0; i < n_symb; i++)
		{
			if (frozen[reliab[i].idx] == false)
			{
				if ((reliab[i].idx == first_error) && (reliab[i].c2.idx == correct_symb))
				{
					printf("\e[1;32m%5d\e[0m ", reliab[i].c2.idx);
				}
				else if ((reliab[i].idx == first_error) && (reliab[i].c2.idx != correct_symb))
				{
					printf("\e[1;33m%5d\e[0m ", reliab[i].c2.idx);
				}
				else
				{
					printf("\e[1;31m%5d\e[0m ", reliab[i].c2.idx);
				}
			}
		}
		//
		printf("\nc2.pb : ");
		for (int i = 0; i < n_symb; i++)
		{
			if (frozen[reliab[i].idx] == false)
			{
				if ((reliab[i].idx == first_error) && (reliab[i].c2.idx == correct_symb))
				{
					printf("\e[1;32m%1.3f\e[0m ", reliab[i].c2.p);
				}
				else if ((reliab[i].idx == first_error) && (reliab[i].c2.idx != correct_symb))
				{
					printf("\e[1;33m%1.3f\e[0m ", reliab[i].c2.p);
				}
				else
				{
					printf("\e[1;31m%1.3f\e[0m ", reliab[i].c2.p);
				}
			}
		}
		//
		printf("\nc3.id : ");
		for (int i = 0; i < n_symb; i++)
		{
			if (frozen[reliab[i].idx] == false)
			{
				if ((reliab[i].idx == first_error) && (reliab[i].c3.idx == correct_symb))
				{
					printf("\e[1;32m%5d\e[0m ", reliab[i].c3.idx);
				}
				else if ((reliab[i].idx == first_error) && (reliab[i].c3.idx != correct_symb))
				{
					printf("\e[1;33m%5d\e[0m ", reliab[i].c3.idx);
				}
				else
				{
					printf("\e[1;31m%5d\e[0m ", reliab[i].c3.idx);
				}
			}
		}
		//
		printf("\nc3.pb : ");
		for (int i = 0; i < n_symb; i++)
		{
			if (frozen[reliab[i].idx] == false)
			{
				if ((reliab[i].idx == first_error) && (reliab[i].c3.idx == correct_symb))
				{
					printf("\e[1;32m%1.3f\e[0m ", reliab[i].c3.p);
				}
				else if ((reliab[i].idx == first_error) && (reliab[i].c3.idx != correct_symb))
				{
					printf("\e[1;33m%1.3f\e[0m ", reliab[i].c3.p);
				}
				else
				{
					printf("\e[1;31m%1.3f\e[0m ", reliab[i].c3.p);
				}
			}
		}
		//
		printf("\nc4.id : ");
		for (int i = 0; i < n_symb; i++)
		{
			if (frozen[reliab[i].idx] == false)
			{
				if ((reliab[i].idx == first_error) && (reliab[i].c4.idx == correct_symb))
				{
					printf("\e[1;32m%5d\e[0m ", reliab[i].c4.idx);
				}
				else if ((reliab[i].idx == first_error) && (reliab[i].c4.idx != correct_symb))
				{
					printf("\e[1;33m%5d\e[0m ", reliab[i].c4.idx);
				}
				else
				{
					printf("\e[1;31m%5d\e[0m ", reliab[i].c4.idx);
				}
			}
		}
		//
		printf("\nc4.pb : ");
		for (int i = 0; i < n_symb; i++)
		{
			if (frozen[reliab[i].idx] == false)
			{
				if ((reliab[i].idx == first_error) && (reliab[i].c4.idx == correct_symb))
				{
					printf("\e[1;32m%1.3f\e[0m ", reliab[i].c4.p);
				}
				else if ((reliab[i].idx == first_error) && (reliab[i].c4.idx != correct_symb))
				{
					printf("\e[1;33m%1.3f\e[0m ", reliab[i].c4.p);
				}
				else
				{
					printf("\e[1;31m%1.3f\e[0m ", reliab[i].c4.p);
				}
			}
		}
		printf("\n");
		//
		//
		//
		printf("\n");
	}
	dec_stop();
}
//
//
//
//
template <int gf_size>
void naive_scf<gf_size>::execute_real(void *s_channel, uint16_t *decoded)
{
	//
	//
	//
	symbols_s<gf_size> *i_channel = static_cast<symbols_s<gf_size> *>(s_channel);
	for (int i = 0; i < N; i++)
	{
		channel[i] = convert_to_symbols_tagged<gf_size>(i_channel[i].value, false);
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
void naive_scf<gf_size>::middle_node(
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
template <int gf_size>
void naive_scf<gf_size>::leaf_node(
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

	const int max1 = argmax<gf_size>(var->value);
	const float val1 = var->value[max1];

	//
	// On collecte les statistiques sur la premiere iteration
	//
	if (corr_mode == false)
	{

		var->value[max1] = 0;
		const int max2 = argmax<gf_size>(var->value);
		const float val2 = var->value[max2];

		var->value[max2] = 0;
		const int max3 = argmax<gf_size>(var->value);
		const float val3 = var->value[max3];

		var->value[max3] = 0;
		const int max4 = argmax<gf_size>(var->value);
		const float val4 = var->value[max3];

		reliab[symbol_id].v = val1 - val2;
		reliab[symbol_id].c1 = {max1, val1};
		reliab[symbol_id].c2 = {max2, val2};
		reliab[symbol_id].c3 = {max3, val3};
		;
		reliab[symbol_id].c4 = {max4, val4};
	}

	//
	// On realise un flip !
	//
	int resultat = max1;
	if ((corr_mode == true) && (smallest_idx == symbol_id))
	{
		var->value[max1] = 0;

		//
		// On cherche ne P_eme argmax
		// - argmax_idx = 1 => on veut l'arg_2
		// - argmax_idx = 2 => on veut l'arg_3
		// - etc ...
		//
		for (int i = 0; i < argmax_idx; i++)
		{
			resultat = argmax<gf_size>(var->value);
			var->value[resultat] = 0;
		}
	} // argmax_idx

	decoded[symbol_id] = resultat;
	symbols[symbol_id] = resultat;
}
//
//
//
//
//
#if (_GF_ == 8) || defined(ALL_GFs)
template class naive_scf<8>;
#endif
#if (_GF_ == 16) || defined(ALL_GFs)
template class naive_scf<16>;
#endif
#if (_GF_ == 32) || defined(ALL_GFs)
template class naive_scf<32>;
#endif
#if (_GF_ == 64) || defined(ALL_GFs)
template class naive_scf<64>;
#endif
#if (_GF_ == 128) || defined(ALL_GFs)
template class naive_scf<128>;
#endif
#if (_GF_ == 256) || defined(ALL_GFs)
template class naive_scf<256>;
#endif
#if (_GF_ == 512) || defined(ALL_GFs)
template class naive_scf<512>;
#endif
#if (_GF_ == 1024) || defined(ALL_GFs)
template class naive_scf<1024>;
#endif
#if (_GF_ == 2048) || defined(ALL_GFs)
template class naive_scf<2048>;
#endif
#if (_GF_ == 4096) || defined(ALL_GFs)
template class naive_scf<4096>;
#endif
//
//
//
//
//
