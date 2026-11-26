#pragma once

#include "./scl_spec_zc_f32.hpp"
#include "./impl/f_function.hpp"
#include "./impl/g_function.hpp"
#include "./node_leaf.hpp"

template <int gf_size>
void scl_spec_zc_f32<gf_size>::middle_node_after_f(
	const int o_inputs,		// Inputs are the symbols from the channel (from the right)
	const int o_internal,	// Internal nodes are the symbols computed during the process (to the left)
	const int o_decoded,	// Decoded symbols are the final output of the decoder (done on the left)
	const int o_symbols,	// Symbols are the ones going from leafs to root (done on the left)
	const int size,			// Size is the number of symbols (should be a power of 2)
	const int symbol_id,	// Symbol ID is the index of the FIRST symbol in the symbols array
	const int level
)
{
	const int n = size / 2; // Assuming size is the number of symbols
	//
	//
	//
	if (debug == true) {
		printf("(DD) spec_scl_zc<gf_size>::middle_node_after_f::f_function_freq_in (size = %d, level = %d)\n", size, level);
	}
	//
	for (int l = 0; l < maxLists; l++)
	{
		const int idx_in = c_l_items[l][level];	// identifiant des données d'entrée
		const int idx_ou = l;					// identifiant des données de sortie
		symbols_s<gf_size>* src_1 = c_internal[idx_in] + o_inputs;
		symbols_s<gf_size>* src_2 = c_internal[idx_in] + o_inputs + n;
		symbols_s<gf_size>* dst   = c_internal[idx_ou] + o_internal;
		if ( debug == true )
			printf("FF - Indicies [%d <+ %d %d] = ", idx_ou, idx_in, idx_in);
		for (int i = 0; i < n; i++) {
			f_function_freq_in(dst + i, src_1 + i, src_2 + i);
		}
		if ( debug == true )
			printf("\n");
		//if ( l == 1 ) show<gf_size>(dst->value);
		c_l_items[l][level+1] = l;
	}
	//
	//
	//
	if (n == 1)
	{
		leaf_node_after_f(o_internal, symbol_id, frozen[symbol_id]);
	}
	else
	{
		middle_node_after_f(o_internal, o_internal + n, o_decoded, o_symbols, n, symbol_id, level + 1);
	}
	//
	//
	//
	if (debug == true) {
		printf("(DD) spec_scl_zc<gf_size>::middle_node_after_f::g_function_freq_in (size = %d)\n", size);
	}
	//
	for (int l = 0; l < maxLists; l++)
	{
		const int idx_in = c_l_items[l][level];	// identifiant des données d'entrée
		const int idx_ou = l;					// identifiant des données de sortie
		symbols_s<gf_size>* src_1 = c_internal[idx_in] + o_inputs;
		symbols_s<gf_size>* src_2 = c_internal[idx_in] + o_inputs + n;
		symbols_s<gf_size>* dst   = c_internal[idx_ou] + o_internal;
		if ( debug == true)
			printf("FG - Indicies [%d <+ %d %d] = ", idx_ou, idx_in, idx_in);
		for (int i = 0; i < n; i++) {
			if ( debug == true )
				printf("%d ", c_tSymbol[l][symbol_id + i]);
			g_function_freq_in<gf_size>(dst + i, src_1 + i, src_2 + i, c_tSymbol[l][symbol_id + i]);
		}
		if ( debug == true )
			printf("\n");
		//if ( l == 1 ) show<gf_size>(src_1->value);
		//if ( l == 1 ) show<gf_size>(src_2->value);
		//if ( l == 1 ) show<gf_size>(dst->value);
		c_l_items[l][level+1] = l;
	}

	//
	//
	//
	if (n == 1)
	{
		leaf_node_after_g(o_internal, symbol_id + n, frozen[symbol_id + n]);
	}
	else
	{
		middle_node_after_g(o_internal, o_internal + n, o_decoded, o_symbols, n, symbol_id + n, level + 1);
	}
	//
	//
	//
	for (int l = 0; l < maxLists; l++) {
		for (int i = 0; i < n; i++) {
			c_tSymbol[l][symbol_id + i] ^= c_tSymbol[l][symbol_id + n + i];
		}
	}
	//
	//
	//
}
