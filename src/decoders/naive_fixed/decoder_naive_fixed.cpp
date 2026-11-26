
#include "decoder_naive_fixed.hpp"
#include "arch/f_fwht.hpp"
#include "arch/f_fwht_norm.hpp"
#include "arch/f_normalize.hpp"
#include "impl/f_argmax.hpp"
#include "impl/f_function.hpp"
#include "impl/g_function.hpp"

#include "definitions/custom_types.hpp"

template <int gf_size>
symbols_f<gf_size> conversion(const symbols_s<gf_size> s)
{
	symbols_f<gf_size> f;
	for (int i = 0; i < (int) gf_size; i++)
	{
		f.value[i] = s.value[i];
	}
	f.is_freq = false;
	return f;
}
//
//
//
//
//
template <int gf_size>
decoder_naive_fixed<gf_size>::decoder_naive_fixed(const int n, const int * frozen_symbols)
	: decoder(gf_size, n, frozen_symbols)
{
	symbols = new uint16_t[n];
	f_channel = new symbols_f<gf_size>[n];
	f_internal = new symbols_f<gf_size>[n];
}

template <int gf_size>
decoder_naive_fixed<gf_size>::~decoder_naive_fixed()
{
	delete[] symbols;
	delete[] f_channel;
	delete[] f_internal;
}

template <int gf_size>
void decoder_naive_fixed<gf_size>::execute(void *s_channel, uint16_t *decoded)
{
	dec_start();
	//
	symbols_s<gf_size> *channel = static_cast<symbols_s<gf_size> *>(s_channel);
	//
	const int n = N / 2; // Assuming size is the number of symbols
	//
	for (int i = 0; i < N; i++)
	{
		f_channel[i] = conversion<gf_size>(channel[i]);
	}
	//
	for (int i = 0; i < n; i++)
	{
		f_function<gf_size>(f_internal + i, f_channel + i, f_channel + n + i);
	}
	//
	middle_node(f_internal, f_internal + n, decoded, symbols, n, 0); // On descend à gauche
	//
	for (int i = 0; i < n; i++)
	{
		g_function<gf_size>(f_internal + i, f_channel + i, f_channel + n + i, symbols[i]);
	}
	//
	middle_node(f_internal, f_internal + n, decoded, symbols, n, n); // On descend à droite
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
void decoder_naive_fixed<gf_size>::middle_node(
	symbols_f<gf_size> *inputs,	 // Inputs are the symbols from the channel (from the right)
	symbols_f<gf_size> *internal, // Internal nodes are the symbols computed during the process (to the left)
	uint16_t *decoded,	 // Decoded symbols are the final output of the decoder (done on the left)
	uint16_t *symbols,	 // Symbols are the ones going from leafs to root (done on the left)
	int size,			 // Size is the number of symbols (should be a power of 2)
	const int symbol_id) // Symbol ID is the index of the FIRST symbol in the symbols array
{
	const int n = size / 2; // Assuming size is the number of symbols
	//
	//
	//
	for (int i = 0; i < n; i++)
	{
		f_function<gf_size>(internal + i, inputs + i, inputs + n + i);
	}
	//
	//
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
	//
	//
	for (int i = 0; i < n; i++)
	{
		g_function<gf_size>(internal + i, inputs + i, inputs + n + i, symbols[symbol_id + i]);
	}
	//
	//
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
	//
	//
	for (int i = 0; i < n; i++)
	{
		symbols[symbol_id + i] ^= symbols[symbol_id + n + i];
	}
	//
	//
	//
}
//
//
//
template <int gf_size>
void decoder_naive_fixed<gf_size>::leaf_node(
	symbols_f<gf_size> *var,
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
		const float factor = norm_factor_lwht<gf_size>();
		f_normalize<gf_size>(var->value, factor);
		f_normalize<gf_size>(var->value, factor);
		fwht_fixed<gf_size>(var->value);
		var->is_freq = false;
	}

	const int max_index = f_argmax<gf_size>(var->value);
	decoded[symbol_id] = max_index;
	symbols[symbol_id] = max_index;
}
//
//
//
//
//
template class decoder_naive_fixed<8>;
template class decoder_naive_fixed<16>;
template class decoder_naive_fixed<32>;
template class decoder_naive_fixed<64>;
template class decoder_naive_fixed<128>;
template class decoder_naive_fixed<256>;
template class decoder_naive_fixed<512>;
template class decoder_naive_fixed<1024>;
template class decoder_naive_fixed<2048>;
template class decoder_naive_fixed<4096>;
