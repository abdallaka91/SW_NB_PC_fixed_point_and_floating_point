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
#define abd_normalize 1

template <int gf_size>
void scl_pruned<gf_size>::middle_node_pruned_rep_after_f(
	const int o_inputs,		// Inputs are the symbols from the channel (from the right)
	const int size,			// Size is the number of symbols (should be a power of 2)
	const int symbol_id		// Symbol ID is the index of the FIRST symbol in the symbols array
)
{
	if (debug == true) {
		printf("middle_node_pruned_rep_after_f(o_inputs = %d, size = %d, symbol_id = %d)\n", o_inputs, size, symbol_id);
	}
	//
	//
	if ( first_leaf == true ) {
		float* dst = c_internal[0][o_inputs].value;
		FWHT<gf_size>(dst);
		normalize<gf_size>(dst);

		for (int i = 0; i < size; i++)
		{
			float* ptr_data = c_internal[0][o_inputs + i].value;
			FWHT<gf_size>(ptr_data);
			for (int j = 0; j < gf_size; j++) {
				dst[j] *= ptr_data[j];
			}
			normalize<gf_size>(dst);
		}

		if (debug == true)
			show<gf_size>(dst);
		initia_lists( dst, symbol_id );

		//
		// Le probleme c que initia_lists ne gere pas les noeuds REP !
		//
		for (int l = 0; l < maxLists; l++) {
			const uint16_t Sf = c_dSymbol[l][symbol_id]; // initia_lists a mis le symbol decodé ici...
			for (int i = 0; i < size; i++) {
				c_dSymbol[l][symbol_id + i] = 0;
				c_tSymbol[l][symbol_id + i] = Sf;
			}
			c_dSymbol[l][symbol_id + size - 1] = Sf;
		}
		//
		//
		//

		first_leaf = false;
		return;
	}

	for (int l = 0; l < maxLists; l++)
	{
		float* dst = c_internal[l][o_inputs].value;
		FWHT<gf_size>(dst);
		normalize<gf_size>(dst);

		for (int i = 1; i < size; i++)
		{
			float* ptr_data = c_internal[l][o_inputs + i].value;
			FWHT<gf_size>(ptr_data);
			for (int j = 0; j < gf_size; j++) {
				dst[j] *= ptr_data[j];
			}
			normalize<gf_size>(dst);
		}
		vec_max<gf_size>(dst, 1e-8);
#if 0
		for (int i = 0; i < size - 1; i++) {
			float* ptr_data = c_internal[l][o_inputs + i].value;
			penalize_frozen(l, dst);
		}
#endif
		create_list( l, dst );
	}

	update_lists(symbol_id); // symbol id is isuless because of following computations

	for (int l = 0; l < maxLists; l++) {
		const uint16_t Sf = c_dSymbol[l][symbol_id]; // initia_lists a mis le symbol decodé ici...
		for (int i = 0; i < size; i++) {
			c_dSymbol[l][symbol_id + i] = 0;
			c_tSymbol[l][symbol_id + i] = Sf;
		}
		c_dSymbol[l][symbol_id + size - 1] = Sf;
	}
}
//
//
//
//
//
template <int gf_size>
void scl_pruned<gf_size>::middle_node_pruned_rep_after_g(
	const int o_inputs,		// Inputs are the symbols from the channel (from the right)
	const int size,			// Size is the number of symbols (should be a power of 2)
	const int symbol_id)
{
	if (debug == true) {
		printf("middle_node_pruned_rep_after_g(o_inputs = %d, size = %d, symbol_id = %d)\n", o_inputs, size, symbol_id);
	}
	//
	//
	if ( first_leaf == true ) {
		float* dst = c_internal[0][o_inputs].value;
		for (int i = 0; i < size; i++)
		{
			float* ptr_data = c_internal[0][o_inputs + i].value;
			for (int j = 0; j < gf_size; j++) {
				dst[j] *= ptr_data[j];
			}
			normalize<gf_size>(dst);
		}

		initia_lists( dst, symbol_id );

		//
		// Le probleme c que initia_lists ne gere pas les noeuds REP !
		//
		for (int l = 0; l < maxLists; l++) {
			const uint16_t Sf = c_dSymbol[l][symbol_id]; // initia_lists a mis le symbol decodé ici...
			for (int i = 0; i < size; i++) {
				c_dSymbol[l][symbol_id + i] = 0;
				c_tSymbol[l][symbol_id + i] = Sf;
			}
			c_dSymbol[l][symbol_id + size - 1] = Sf;
		}
		//
		//
		//

		first_leaf = false;
		return;
	}

	for (int l = 0; l < maxLists; l++)
	{
		float* dst = c_internal[l][o_inputs].value;
		for (int i = 1; i < size; i++)
		{
			float* ptr_data = c_internal[l][o_inputs + i].value;
			for (int j = 0; j < gf_size; j++) {
				dst[j] *= ptr_data[j];
			}
			normalize<gf_size>(dst);
		}
		vec_max<gf_size>(dst, 1e-8);
#if 0
		for (int i = 0; i < size - 1; i++) {
			float* ptr_data = c_internal[l][o_inputs + i].value;
			penalize_frozen(l, dst);
		}
#endif
		create_list( l, dst );
	}

	update_lists(symbol_id); // symbol id is isuless because of following computations

	for (int l = 0; l < maxLists; l++) {
		const uint16_t Sf = c_dSymbol[l][symbol_id]; // initia_lists a mis le symbol decodé ici...
		for (int i = 0; i < size; i++) {
			c_dSymbol[l][symbol_id + i] = 0;
			c_tSymbol[l][symbol_id + i] = Sf;
		}
		c_dSymbol[l][symbol_id + size - 1] = Sf;
	}
}
//
//
//
//
//
