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
#include "decoder_basic.hpp"
//
//
//
//
//
template <int gf_size>
decoder_basic<gf_size>::decoder_basic(const int n, const int *frozen_symb)
	: decoder(gf_size, n, frozen_symb)
{
	internal = new symbols_s<gf_size>[N];
	symbols = new uint16_t[N];
}
//
//
//
//
//
template <int gf_size>
decoder_basic<gf_size>::decoder_basic()
	: decoder(0, 0, nullptr)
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
//
template <int gf_size>
decoder_basic<gf_size>::~decoder_basic()
{
	delete[] internal;
	delete[] symbols;
}
//
//
//
//
//
template <int gf_size>
void decoder_basic<gf_size>::execute(void *s_channel, uint16_t *decoded)
{
	dec_start();
	//
	symbols_s<gf_size> *channel = static_cast<symbols_s<gf_size> *>(s_channel);
	const int n = N / 2; // Assuming size is the number of symbols
	//
	for (int i = 0; i < n; i++)
	{
		f_function_proba_only(internal + i, channel + i, channel + n + i);
	}
	//
	middle_node(internal, internal + n, decoded, symbols, n, 0); // On descend à gauche
	//
	for (int i = 0; i < n; i++)
	{
		g_function_proba_only(internal + i, channel + i, channel + n + i, symbols[i]);
	}
	//
	middle_node(internal, internal + n, decoded, symbols, n, n); // On descend à droite
	//
	// No H computations as we are at the top node and we have a non systematic code !!!
	//
	dec_stop();
}
//
//
//
//
//
template <int gf_size>
void decoder_basic<gf_size>::middle_node(
	symbols_s<gf_size> *inputs,	  // Inputs are the symbols from the channel (from the right)
	symbols_s<gf_size> *internal, // Internal nodes are the symbols computed during the process (to the left)
	uint16_t *decoded,			  // Decoded symbols are the final output of the decoder (done on the left)
	uint16_t *symbols,			  // Symbols are the ones going from leafs to root (done on the left)
	int size,					  // Size is the number of symbols (should be a power of 2)
	const int symbol_id)		  // Symbol ID is the index of the FIRST symbol in the symbols array
{
	const int n = size / 2; // Assuming size is the number of symbols
	//
	for (int i = 0; i < n; i++)
	{
		f_function_proba_only(internal + i, inputs + i, inputs + n + i);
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
		g_function_proba_only(internal + i, inputs + i, inputs + n + i, symbols[symbol_id + i]);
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
//
template <int gf_size>
void decoder_basic<gf_size>::leaf_node(
	symbols_s<gf_size> *var,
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
	//
	const int max_index = argmax<gf_size>(var->value);
	decoded[symbol_id] = max_index;
	symbols[symbol_id] = max_index;
}
//
//
//
//
//
template <int gf_size>
void decoder_basic<gf_size>::f_function_proba_only(symbols_s<gf_size> *__restrict dst, symbols_s<gf_size> *__restrict src_a, symbols_s<gf_size> *__restrict src_b)
{
	symbols_s<gf_size> tmp_a = *src_a;
	symbols_s<gf_size> tmp_b = *src_b;

	FWHT<gf_size>(tmp_a.value);
	FWHT<gf_size>(tmp_b.value);

	for (size_t i = 0; i < gf_size; i++)
	{
		dst->value[i] = tmp_a.value[i] * tmp_b.value[i];
	}

	FWHT<gf_size>(dst->value);

	normalize<gf_size>(dst->value);
#if FWHT_COUNTER_ENABLE
	fwht_call_counter += 3;
#endif
}
//
//
//
//
//
template <int gf_size>
void decoder_basic<gf_size>::g_function_proba_only(
	symbols_s<gf_size> *__restrict dst,	  // the data to be computed for the left side of the graph
	symbols_s<gf_size> *__restrict src_a, // the upper value set from the right side of the graph
	symbols_s<gf_size> *__restrict src_b, // the lower value set from the right side of the graph
	uint32_t src_c)						  // the computed symbols coming from the left side of the graph
{
	for (size_t i = 0; i < gf_size; i++)
	{
		const int idx = src_c ^ i;
		dst->value[idx] = src_a->value[i];
	}

	for (size_t i = 0; i < gf_size; i++)
	{
		dst->value[i] = dst->value[i] * src_b->value[i];
	}

	normalize<gf_size>(dst->value); // temporal
}
//
//
//
//
//
#if (_GF_ == 8) || defined(ALL_GFs)
template class decoder_basic<8>;
#endif
#if (_GF_ == 16) || defined(ALL_GFs)
template class decoder_basic<16>;
#endif
#if (_GF_ == 32) || defined(ALL_GFs)
template class decoder_basic<32>;
#endif
#if (_GF_ == 64) || defined(ALL_GFs)
template class decoder_basic<64>;
#endif
#if (_GF_ == 128) || defined(ALL_GFs)
template class decoder_basic<128>;
#endif
#if (_GF_ == 256) || defined(ALL_GFs)
template class decoder_basic<256>;
#endif
#if (_GF_ == 512) || defined(ALL_GFs)
template class decoder_basic<512>;
#endif
#if (_GF_ == 1024) || defined(ALL_GFs)
template class decoder_basic<1024>;
#endif
#if (_GF_ == 2048) || defined(ALL_GFs)
template class decoder_basic<2048>;
#endif
#if (_GF_ == 4096) || defined(ALL_GFs)
template class decoder_basic<4096>;
#endif
//
//
//
//
//
