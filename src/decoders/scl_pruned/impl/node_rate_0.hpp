#pragma once
//
//
//
//
//
#include "../scl_pruned.hpp"
//
//
//
//
//
template <int gf_size>
inline __attribute__((always_inline)) void scl_pruned<gf_size>::middle_node_pruned_rate_0_after_f(
	const int o_var,		// Inputs are the symbols from the channel (from the right)
	const int size,			// Size is the number of symbols (should be a power of 2)
	const int symbol_id		// Symbol ID is the index of the FIRST symbol in the symbols array
)
{
	//
	for (int l = 0; l < maxLists; l++)
	{
		for (int i = 0; i < size; i++)
		{
			c_tSymbol[l][symbol_id + i] = 0;
			c_dSymbol[l][symbol_id + i] = 0;
		}
	}
	//
	if ( first_leaf == true ) {
		return;
	}
	//
	if (debug == true)
	{
		printf("Symbol processing in middle_node_pruned_rate_0_after_f (symbol_id = %d and size = %d)\n", symbol_id, size);
	}
	//
	for (int l = 0; l < maxLists; l++) {
		for (int i = 0; i < size; i++)
		{
			FWHT<gf_size>(c_internal[l][o_var+i].value);
			normalize<gf_size>(c_internal[l][o_var+i].value);
			penalize_frozen(l, c_internal[l][o_var+i].value);
		}
	}
	//
}
//
//
//
//
//
template <int gf_size>
inline __attribute__((always_inline)) void scl_pruned<gf_size>::middle_node_pruned_rate_0_after_g(
	const int o_var,     // Inputs are the symbols from the channel (from the right)
	const int size,		 // Size is the number of symbols (should be a power of 2)
	const int symbol_id	 // Symbol ID is the index of the FIRST symbol in the symbols array
)
{
	//
	for (int l = 0; l < maxLists; l++)
	{
		for (int i = 0; i < size; i++)
		{
			c_tSymbol[l][symbol_id + i] = 0;
			c_dSymbol[l][symbol_id + i] = 0;
		}
	}
	//
	if ( first_leaf == true ) {
		return;
	}
	//
	if (debug == true)
	{
		printf("Symbol processing in middle_node_pruned_rate_0_after_f (symbol_id = %d and size = %d)\n", symbol_id, size);
	}
	//
	for (int l = 0; l < maxLists; l++) {
		for (int i = 0; i < size; i++)
		{
			normalize<gf_size>(c_internal[l][o_var+i].value); // normalement c'est déjà réalisé en sortie de fx G
			penalize_frozen(l, c_internal[l][o_var+i].value);
		}
	}
	//
}
//
//
//
//
//
