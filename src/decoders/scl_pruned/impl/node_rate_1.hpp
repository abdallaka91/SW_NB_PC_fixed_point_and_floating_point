#pragma once
//
//
//
//
//
#include "../scl_pruned.hpp"
#include "utilities/utility_functions.hpp"
//
//
//
//
//
template <int gf_size>
void scl_pruned<gf_size>::middle_node_pruned_rate_1_after_f(
	const int o_inputs,		// Inputs are the symbols from the channel (from the right)
	const int size,			// Size is the number of symbols (should be a power of 2)
	const int symbol_id)	// Symbol ID is the index of the FIRST symbol in the symbols array
{
		//
	if (debug == true)
	{
		printf("Symbol processing in middle_node_pruned_rate_1_after_f (symbol_id = %d and size = %d)\n", symbol_id, size);
	}
	//
	if ( (first_leaf == true) && (size != 1) ) {
		printf("ERROR in %s located in %s:%d\n", __FUNCTION__, __FILE__, __LINE__);
		exit( EXIT_FAILURE );
	}
	//
	// Creation de la liste si on est sur la premiere leaf non frozen
	//
	if ( first_leaf == true ) {
		float* ptr_data = c_internal[0][o_inputs].value;
		FWHT<gf_size>(ptr_data);
		normalize<gf_size>(ptr_data);
		if (debug == true)
			show<gf_size>(ptr_data);
		initia_lists( ptr_data, symbol_id );
		first_leaf = false;
		return;
	}

	//
	for (int i = 0; i < size; i++)
	{
		for (int l = 0; l < maxLists; l++)
		{
			float* ptr_data = c_internal[l][o_inputs + i].value;
			FWHT<gf_size>(ptr_data);
			normalize<gf_size>(ptr_data);
			create_list( l, ptr_data );
		}
		update_lists(symbol_id);
	}
	//
	for (int l = 0; l < maxLists; l++) {
		local_remove_xors(c_dSymbol[l] + symbol_id, size);
	}
	//
}
//
//
//
//
//
template <int gf_size>
void scl_pruned<gf_size>::middle_node_pruned_rate_1_after_g(
	const int o_inputs,		// Inputs are the symbols from the channel (from the right)
	const int size,			// Size is the number of symbols (should be a power of 2)
	const int symbol_id)	// Symbol ID is the index of the FIRST symbol in the symbols array
{
	//
	if (debug == true)
	{
		printf("Symbol processing in middle_node_pruned_rate_1_after_g (o_inputs = %d, symbol_id = %d and size = %d)\n", o_inputs, symbol_id, size);
	}
	//
	//
	if ( (first_leaf == true) && (size != 1) ) {
		printf("ERROR in %s located in %s:%d\n", __FUNCTION__, __FILE__, __LINE__);
		exit( EXIT_FAILURE );
	}
	//
	// Creation de la liste si on est sur la premiere leaf non frozen
	//
	if ( first_leaf == true ) {
		float* ptr_data = c_internal[0][o_inputs].value;
		normalize<gf_size>(ptr_data); // au cas ou... mais surement a virer
		if (debug == true)
			show<gf_size>(ptr_data);
		initia_lists( ptr_data, symbol_id );
		first_leaf = false;
		return;
	}
	//
	//
	//
	for (int i = 0; i < size; i++)
	{
		//
		for (int l = 0; l < maxLists; l++)
		{
			float* ptr_data = c_internal[l][o_inputs + i].value;
			normalize<gf_size>(ptr_data); // au cas ou... a virer surement
			create_list( l, ptr_data );
		}
		//
		update_lists(symbol_id + i);
	}
	//
	for (int l = 0; l < maxLists; l++) {
		local_remove_xors(c_dSymbol[l] + symbol_id, size);
	}
	//
}
//
//
//
//
//
