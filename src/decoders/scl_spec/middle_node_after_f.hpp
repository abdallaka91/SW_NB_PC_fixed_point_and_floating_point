#pragma once

#include "./scl_spec.hpp"
#include "./impl/f_function.hpp"
#include "./impl/g_function.hpp"
#include "./node_leaf.hpp"

template <int gf_size>
void scl_spec<gf_size>::middle_node_after_f(
	const int o_inputs,	  // Inputs are the symbols from the channel (from the right)
	const int o_internal, // Internal nodes are the symbols computed during the process (to the left)
	const int o_decoded,			  // Decoded symbols are the final output of the decoder (done on the left)
	const int o_symbols,			  // Symbols are the ones going from leafs to root (done on the left)
	const int size,					  // Size is the number of symbols (should be a power of 2)
	const int symbol_id			  // Symbol ID is the index of the FIRST symbol in the symbols array
)
{
	const int n = size / 2; // Assuming size is the number of symbols
	//
	//
	//
	//if (debug == true) {
	//	printf("(DD) spec_scl<gf_size>::middle_node_after_f::f_function_freq_in (size = %d)\n", size);
	//}
	//
	for (int l = 0; l < maxLists; l++)
	{
		symbols_s<gf_size>* src_1 = c_internal[l] + o_inputs;
		symbols_s<gf_size>* src_2 = c_internal[l] + o_inputs + n;
		symbols_s<gf_size>* dst   = c_internal[l] + o_internal;
		for (int i = 0; i < n; i++)
		{
			f_function_freq_in(dst + i, src_1 + i, src_2 + i);
		}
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
		middle_node_after_f(o_internal, o_internal + n, o_decoded, o_symbols, n, symbol_id);
	}
	//
	//
	//
	//if (debug == true) {
	//	printf("(DD) spec_scl<gf_size>::middle_node_after_f::g_function_freq_in (size = %d)\n", size);
	//}
	//
	for (int l = 0; l < maxLists; l++)
	{
		symbols_s<gf_size>* src_1 = c_internal[l] + o_inputs;
		symbols_s<gf_size>* src_2 = c_internal[l] + o_inputs + n;
		symbols_s<gf_size>* dst   = c_internal[l] + o_internal;
		for (int i = 0; i < n; i++)
		{
			g_function_freq_in<gf_size>(dst + i, src_1 + i, src_2 + i, c_tSymbol[l][symbol_id + i]);
		}
		//if ( l == 1 ) show<gf_size>(src_1->value);
		//if ( l == 1 ) show<gf_size>(src_2->value);
		//if ( l == 1 ) show<gf_size>(dst->value);
	}
	//show<gf_size>(c_internal[0][o_internal].value);

	//
	//
	//
	if (n == 1)
	{
		leaf_node_after_g(o_internal, symbol_id + n, frozen[symbol_id + n]);
	}
	else
	{
		middle_node_after_g(o_internal, o_internal + n, o_decoded, o_symbols, n, symbol_id + n);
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
