#pragma once
//
// pruned_scl_zc : node_rep.hpp
//
// Nœud Répétition : un seul symbole libre, répété sur tous les positions.
// Lecture de c_internal via c_l_items[l][level] (zero-copy).
//
#include "../scl_pruned_zc_static.hpp"
#include "features/set_lower_value.hpp"
//
//
//
//
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::middle_node_rep_after_f(
	const int o_inputs,
	const int size,
	const int symbol_id,
	const int level)
{
	if (debug)
		printf("middle_node_rep_after_f (o_inputs=%d, size=%d, symbol_id=%d)\n", o_inputs, size, symbol_id);

	//
	// Cas premier leaf non-gelé
	//
	int final_index = -1;
	for (int l = 0; l < nLists; l++)
	{
		const int idx_in = c_l_items[l][level];
		symbols_s<gf_size>* data = c_internal[idx_in];
		int offset =  o_inputs;
		int l_size   = size;
		bool first_loop = true;
		final_index = o_inputs;
		do {
			if ( first_loop ) {
				g_function_freq_in_after_rate_0(data + offset + l_size, data + offset, data + offset + l_size/2, l_size/2);
			}
			else {
				g_function_proba_in_after_rate_0(data + offset + l_size, data + offset, data + offset + l_size/2, l_size/2);
			}
			final_index = offset + l_size; // pour retrouver la données terminale facilement...
			first_loop = false;
			offset   += l_size;
			l_size /= 2;
		}while (l_size > 1);
	}

	//
	// Cas premier leaf non-gelé : initialisation des listes
	//
	if (first_leaf)
	{
		// Produit de tous les vecteurs de probabilités (domaine fréquentiel → proba)
		const int idx_in = c_l_items[0][level];
		float *dst = c_internal[idx_in][final_index].value;
		normalize<gf_size>(dst);

		if (debug) show_exp<gf_size>(dst);
		initia_lists(dst, symbol_id, level);

		// Un nœud REP impose le même symbole sur toutes les positions
		for (int l = 0; l < nLists; l++)
		{
			const uint16_t Sf = c_dSymbol[l][symbol_id];
			for (int i = 0; i < size; i++)
			{
				c_dSymbol[l][symbol_id + i] = 0;
				c_tSymbol[l][symbol_id + i] = Sf;
			}
			c_dSymbol[l][symbol_id + size - 1] = Sf;
		}
		first_leaf = false;
		return;
	}
	//
	// Cas général
	//
	for (int l = 0; l < nLists; l++)
	{
		const int idx_in = c_l_items[l][level];
		float *dst = c_internal[idx_in][final_index].value;

		//
		// Il faut que l'on pénalise les liste (frozen bits)
		// On utilise un seul et unique FROZEN (a dsicuter...)
		//
		float* tmp = c_internal[idx_in][o_inputs].value;
		float tmp_v[gf_size];				    // PATCH : zero-copy
		for (int i = 0; i < int(gf_size); i++)  // PATCH : zero-copy
			tmp_v[i] = tmp[i];		            // PATCH : zero-copy
		for (int i = 1; i < size; i++) {
			tmp = c_internal[idx_in][o_inputs + i].value;
			for (int i = 0; i < int(gf_size); i++)  // PATCH : zero-copy
				tmp_v[i] *= tmp[i];
		}
		FWHT<gf_size>(tmp_v);
		normalize<gf_size>(tmp_v);
		penalize_frozen(l, tmp_v);
		normalize<gf_size>(dst);
		create_list(l, dst);
	}
	update_lists(symbol_id, level);

	for (int l = 0; l < nLists; l++)
	{
		const uint16_t Sf = c_dSymbol[l][symbol_id];
		for (int i = 0; i < size; i++)
		{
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
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::middle_node_rep_after_g(
	const int o_inputs,
	const int size,
	const int symbol_id,
	const int level)
{
	printf("NOT TESTED YET !middle_node_rep_after_g (o_inputs=%d, size=%d, symbol_id=%d)\n", o_inputs, size, symbol_id);
	exit( EXIT_FAILURE );
	if (debug)
		printf("middle_node_rep_after_g (o_inputs=%d, size=%d, symbol_id=%d)\n", o_inputs, size, symbol_id);
	//
	// Cas premier leaf non-gelé
	//
	uint16_t zeros[16] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
	int final_index = -1;
	for (int l = 0; l < nLists; l++)
	{
		const int idx_in = c_l_items[l][level];
		symbols_s<gf_size>* data = c_internal[idx_in];
		int offset =  o_inputs;
		int l_size   = size;
		final_index = o_inputs;
		do {
			g_function_proba_in(data + offset + l_size, data + offset, data + offset + l_size/2, zeros, l_size/2);
			final_index = offset + l_size; // pour retrouver la données terminale facilement...
			offset   += l_size;
			l_size /= 2;
		}while (l_size > 1);
	}
	//
	//
	//
	if (first_leaf)
	{
		// Produit de tous les vecteurs de probabilités (domaine fréquentiel → proba)
		const int idx_in = c_l_items[0][level];
		float *dst = c_internal[idx_in][final_index].value;
		normalize<gf_size>(dst);

		if (debug) show_exp<gf_size>(dst);
		initia_lists(dst, symbol_id, level);

		// Un nœud REP impose le même symbole sur toutes les positions
		for (int l = 0; l < nLists; l++)
		{
			const uint16_t Sf = c_dSymbol[l][symbol_id];
			for (int i = 0; i < size; i++)
			{
				c_dSymbol[l][symbol_id + i] = 0;
				c_tSymbol[l][symbol_id + i] = Sf;
			}
			c_dSymbol[l][symbol_id + size - 1] = Sf;
		}
		first_leaf = false;
		return;
	}
	//
	// Cas général
	//
	for (int l = 0; l < nLists; l++)
	{
		const int idx_in = c_l_items[l][level];
		float *dst = c_internal[idx_in][final_index].value;

		//
		// Il faut que l'on pénalise les liste (frozen bits)
		// On utilise un seul et unique FROZEN (a dsicuter...)
		//
		float* tmp = c_internal[idx_in][o_inputs].value;
		float tmp_v[gf_size];				// PATCH : zero-copy
		for (int i = 0; i < int(gf_size); i++)  // PATCH : zero-copy
			tmp_v[i] = tmp[i];		// PATCH : zero-copy
		for (int i = 1; i < size; i++) {
			tmp = c_internal[idx_in][o_inputs + i].value;
			for (int i = 0; i < int(gf_size); i++)  // PATCH : zero-copy
				tmp_v[i] *= tmp[i];
		}
		FWHT<gf_size>(tmp_v);
		normalize<gf_size>(tmp_v);
		penalize_frozen(l, tmp_v);
		normalize<gf_size>(dst);
		create_list(l, dst);
	}

	update_lists(symbol_id, level);

	for (int l = 0; l < nLists; l++)
	{
		const uint16_t Sf = c_dSymbol[l][symbol_id];
		for (int i = 0; i < size; i++)
		{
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
