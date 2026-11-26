#pragma once
//
//
//
//
//
#include "../scl_pruned.hpp"
#include "decoders/dedicated/fix_xor_list.hpp"
//
//
//
//
//
inline void remove_xors(uint16_t *values, int size)
{
	if (size == 1)
	{
		return;
	}
	for (int i = 0; i < size / 2; i += 1)
	{
		values[i] ^= values[i + size / 2];
	}
	remove_xors(values, size / 2);
	remove_xors(values + size / 2, size / 2);
}
//
//
//
//
//
template <int gf_size>
void scl_pruned<gf_size>::middle_node_pruned_spc_after_f(
	const int o_inputs, // Inputs are the symbols from the channel (from the right)
	const int size,							   // Size is the number of symbols (should be a power of 2)
	const int symbol_id)				   // Symbol ID is the index of the FIRST symbol in the symbols array
{
	//
	if (debug == true)
	{
		printf("Symbol processing in middle_node_pruned_spc_after_f (symbol_id = %d and size = %d)\n", symbol_id, size);
	}
	//
	if ( first_leaf == true ) {
		printf("ERROR in %s located in %s:%d\n", __FUNCTION__, __FILE__, __LINE__);
		exit( EXIT_FAILURE );
	}
	//
	for (int i = 0; i < size; i++)
	{
		for (int l = 0; l < maxLists; l++) {
			float* ptr_data = c_internal[l][o_inputs + i].value;
			FWHT<gf_size>(ptr_data);
			//
			// Normalize ? Zero Pad ?
			//
			create_list( l, ptr_data );
		}

		//
		// On lance le tri des listes puis on met a jour le symbole décidé
		//
		update_lists(symbol_id + i);
	}

	//
	// On supprime les XOR des symboles décidés (Un)
	//
	for (int l = 0; l < maxLists; l++) {
		local_remove_xors(c_dSymbol[l] + symbol_id, size);
	}
}
//
//
//
//
//
template <int gf_size>
void scl_pruned<gf_size>::middle_node_pruned_spc_after_g(
	const int o_inputs,		// Inputs are the symbols from the channel (from the right)
	const int size,			// Size is the number of symbols (should be a power of 2)
	const int symbol_id)	// Symbol ID is the index of the FIRST symbol in the symbols array
{
	//
	//
	if (debug == true)
	{
		printf("Symbol processing in middle_node_pruned_spc_after_g (symbol_id = %d and size = %d)\n", symbol_id, size);
	}
	//
	//
	if ( first_leaf == true ) {
		printf("ERROR in %s located in %s:%d\n", __FUNCTION__, __FILE__, __LINE__);
		exit( EXIT_FAILURE );
	}
	//
	//
	for (int i = 0; i < size; i++)
	{
		for (int l = 0; l < maxLists; l++)
		{
			float* ptr_data = c_internal[l][o_inputs + i].value;
			normalize<gf_size>(ptr_data);
			create_list( l, ptr_data );
		}
		//
		// On lance le tri des listes puis on met à jour le symbole décidé
		//
		update_lists(symbol_id + i);
	}
	//
	// On supprime les XOR des symboles décidés (Un)
	//
	for (int l = 0; l < maxLists; l++) {
		local_remove_xors(c_dSymbol[l] + symbol_id, size);
	}
}
//
//
//
//
//
