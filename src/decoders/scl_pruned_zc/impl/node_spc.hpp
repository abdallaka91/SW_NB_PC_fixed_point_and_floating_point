#pragma once
//
// pruned_scl_zc : node_spc.hpp
//
// Nœud SPC (Single-Parity-Check) : un symbole gelé, les autres libres.
// On décide séquentiellement puis on supprime le XOR d'arbre.
// Lecture de c_internal via c_l_items[l][level] (zero-copy).
//
#include "../scl_pruned_zc.hpp"
#include "decoders/dedicated/fix_xor_list.hpp"
//
//
//
//
//
#include "decoders/dedicated/fix_xor_list.hpp"

template <int gf_size>
void scl_pruned_zc<gf_size>::middle_node_spc_after_f(
	const int o_inputs,
	const int size,
	const int symbol_id,
	const int level)
{
	printf("NOT YET DONE => middle_node_spc_after_f (symbol_id=%d, size=%d)\n", symbol_id, size);
	exit( EXIT_FAILURE );

	if (debug)
		printf("middle_node_spc_after_f (symbol_id=%d, size=%d)\n", symbol_id, size);
	//
	if (first_leaf)
	{
		printf("(EE) first_leaf in %s:%d\n", __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	//
	// Décision séquentielle des size symboles
	//
	for (int i = 0; i < size; i++)
	{
		for (int l = 0; l < maxLists; l++)
		{
			const int idx_in   = c_l_items[l][level];
			float    *ptr_data = c_internal[idx_in][o_inputs + i].value;
			FWHT<gf_size>(ptr_data);
			create_list(l, ptr_data);
		}
		update_lists(symbol_id + i, level);
	}
	//
	// Suppression des XOR
	for (int l = 0; l < maxLists; l++)
		local_remove_xors(c_dSymbol[l] + symbol_id, size);
}
//
//
//
//
//
template <int gf_size>
void scl_pruned_zc<gf_size>::middle_node_spc_after_g(
	const int o_inputs,
	const int size,
	const int symbol_id,
	const int level)
{

	if (debug)
		printf("middle_node_spc_after_g (symbol_id=%d, size=%d)\n", symbol_id, size);
	//
	if (first_leaf)
	{
		printf("(EE) first_leaf in %s:%d\n", __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	//
	// Décision séquentielle (sortie G déjà en proba)
	//
	for (int l = 0; l < maxLists; l++)
	{
		const int idx_in = c_l_items[l][level];
		uint16_t arg_v1[512];
		uint16_t xor_initial = 0;;
		for (int i = 0; i < size; i++)
		{
			const int idx_in   = c_l_items[l][level];
			float    *ptr_data = c_internal[idx_in][o_inputs + i].value;
			const int value    = argmax<gf_size>(ptr_data);
			arg_v1[i]          = value;
			xor_initial       ^= value;
		}
		//
		//	Tout est nickel, on a trouvé une liste qui matche
		//

		if ( xor_initial != 0 ) {
			uint16_t arg_v2[512];
			for (int i = 0; i < size; i++)
			{
				float    *ptr_data    = c_internal[idx_in][o_inputs + i].value;
				const int value       = ptr_data[ arg_v1[i] ];
				ptr_data[ arg_v1[i] ] = 0;      // On annule la contribution 1
				const int backup      = argmax<gf_size>(ptr_data);
				ptr_data[ arg_v1[i] ] = backup; // On remet la contribution 1
				arg_v2[i]             = value;
			}
			//
			fix_xor_list(arg_v1, arg_v2, c_internal[idx_in] + o_inputs, size);
		}

		for (int j = 0; j < size; j++)
		{
				const int symb = arg_v1[j];
				c_tSymbol[l][symbol_id + j] = arg_v1[j];
				c_dSymbol[l][symbol_id + j] = arg_v1[j];
				const float p_Smax  = c_internal[idx_in][o_inputs + j].value[symb];
				const float p_score = penalties->symbol_penalty(p_Smax, p_Smax);
				const float n_score = l_scores[l].score + p_score;
				l_scores[l].score  += n_score;
		}
		//
		//
	}

	//
	for (int l = 0; l < maxLists; l++)
		local_remove_xors(c_dSymbol[l] + symbol_id, size);
}
//
//
//
//
//
