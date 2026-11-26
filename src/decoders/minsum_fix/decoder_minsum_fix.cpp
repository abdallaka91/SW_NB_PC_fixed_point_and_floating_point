#include "decoder_minsum_fix.hpp"
#include "./impl/f_function.hpp"
#include "./impl/g_function.hpp"
//
//
//
//
//
template <int gf_size>
decoder_minsum_fix<gf_size>::decoder_minsum_fix(const int n, const int *frozen_symb, const float _scale, const int _clamp)
	: decoder(gf_size, n, frozen_symb), scale(_scale), clamp(_clamp)
{
	if ( clamp > 255 ) {
		printf("(EE) Error we should never be there [%s:%d]\n", __FILE__, __LINE__);
		printf("(EE) fixed-MinSum decoder does not support clamp > 255\n");
		exit(EXIT_FAILURE);
	}
	channel  = new symbols_t[N];
	internal = new symbols_t[N];
	symbols  = new uint16_t[N];
}
//
//
//
//
//
template <int gf_size>
decoder_minsum_fix<gf_size>::decoder_minsum_fix()
	: decoder(0, 0, nullptr), scale(1.f), clamp(1)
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
decoder_minsum_fix<gf_size>::~decoder_minsum_fix()
{
	delete[] channel;
	delete[] internal;
	delete[] symbols;
}

template <int gf_size>
void decoder_minsum_fix<gf_size>::execute(void *s_channel, uint16_t *decoded)
{
	dec_start();

	symbols_s<gf_size>* i_channel = static_cast<symbols_s<gf_size> *>(s_channel);
	for (int i = 0; i < N; i++)
	{
		symbols_s<gf_size> tmp = convert_to_symbols_s_llr<gf_size>(i_channel[i].value);
		int buff[gf_size];
		for (int x = 0; x < gf_size; x++) {
			const int v = std::round( scale * tmp.value[x] );
			buff[x] = v;
		}

		// Values are p bits fixed-point information
		int minv = clamp;
		for (int x = 0; x < gf_size; x++)
			minv = (buff[x] < minv) ? buff[x] : minv;

		// LLR values are normalized according to best proba
		for (int x = 0; x < gf_size; x++) {
			const int value = buff[x] - minv;
			const int resul = (value > clamp) ? clamp : value;
			channel[i].value[x] = resul;
		}
		//for (int j = 0; j < gf_size; j++)
		//	printf("%2d :: %f => %d\n", j, (float)i_channel[i].value[j], channel[i].value[j]);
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
void decoder_minsum_fix<gf_size>::middle_node(
	symbols_t*inputs,	 // Inputs are the symbols from the channel (from the right)
	symbols_t*internal, // Internal nodes are the symbols computed during the process (to the left)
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
void decoder_minsum_fix<gf_size>::leaf_node(
	symbols_t*var,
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

	const int max_index = argmin<gf_size>(var->value);
	decoded[symbol_id] = max_index;
	symbols[symbol_id] = max_index;
}
//
//
//
//
//
#if (_GF_ == 8) || defined(ALL_GFs)
template class decoder_minsum_fix<8>;
#endif
#if (_GF_ == 16) || defined(ALL_GFs)
template class decoder_minsum_fix<16>;
#endif
#if (_GF_ == 32) || defined(ALL_GFs)
template class decoder_minsum_fix<32>;
#endif
#if (_GF_ == 64) || defined(ALL_GFs)
template class decoder_minsum_fix<64>;
#endif
#if (_GF_ == 128) || defined(ALL_GFs)
template class decoder_minsum_fix<128>;
#endif
#if (_GF_ == 256) || defined(ALL_GFs)
template class decoder_minsum_fix<256>;
#endif
#if (_GF_ == 512) || defined(ALL_GFs)
template class decoder_minsum_fix<512>;
#endif
#if (_GF_ == 1024) || defined(ALL_GFs)
template class decoder_minsum_fix<1024>;
#endif
#if (_GF_ == 2048) || defined(ALL_GFs)
template class decoder_minsum_fix<2048>;
#endif
#if (_GF_ == 4096) || defined(ALL_GFs)
template class decoder_minsum_fix<4096>;
#endif
//
//
//
//
//
