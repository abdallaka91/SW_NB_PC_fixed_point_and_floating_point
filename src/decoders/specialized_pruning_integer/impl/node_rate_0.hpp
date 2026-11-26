#pragma once
//
//
//
//
//
#include "../decoder_specialized_pruning_integer.hpp"
//
//
//
//
//
template <int gf_size, int nbits>
inline __attribute__((always_inline)) void decoder_specialized_pruning_integer<gf_size, nbits>::middle_node_pruned_rate_0(
	symbols_i32<gf_size> *,		  // Inputs are the symbols from the channel (from the right)
	symbols_i32<gf_size> *,		  // Internal nodes are the symbols computed during the process (to the left)
	uint16_t *__restrict decoded, // Decoded symbols are the final output of the decoder (done on the left)
	uint16_t *__restrict symbols, // Symbols are the ones going from leafs to root (done on the left)
	int size,					  // Size is the number of symbols (should be a power of 2)
	const int symbol_id			  // Symbol ID is the index of the FIRST symbol in the symbols array
)
{
	for (int i = 0; i < size; i++)
	{
		symbols[symbol_id + i] = 0;
		decoded[symbol_id + i] = 0;
	}
}
//
//
//
//
//
