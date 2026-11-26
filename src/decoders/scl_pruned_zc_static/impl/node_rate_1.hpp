#pragma once
//
// pruned_scl_zc : node_rate_1.hpp
//
// Nœud Rate-1 : tous les symboles sont libres → on décide chaque symbole
// de façon optimale en utilisant create_list / update_lists.
// Le zero-copy est respecté : lecture de c_internal via c_l_items[l][level].
//
#include "../scl_pruned_zc_static.hpp"
//
//
//
//
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::middle_node_rate_1_after_f(
	const int o_inputs,
	const int size,
	const int symbol_id,
	const int level)
{
	if (debug)
		printf("middle_node_rate_1_after_f (symbol_id=%d, size=%d)\n", symbol_id, size);
	//
	// Cas premier leaf non-gelé
	//
	if (first_leaf)
	{
		if (size != 1)
		{
			printf("(EE) first_leaf with size != 1 in %s:%d\n", __FILE__, __LINE__);
			exit(EXIT_FAILURE);
		}
		const int idx_in   = c_l_items[0][level];
		float    *ptr_data = c_internal[idx_in][o_inputs].value;

		symbols_s<gf_size> tmp_v;				// PATCH : zero-copy
		for (int i = 0; i < int(gf_size); i++)  // PATCH : zero-copy
			tmp_v.value[i] = ptr_data[i]; // PATCH : zero-copy

		FWHT<gf_size>(tmp_v.value);
		normalize<gf_size>(tmp_v.value);
		if (debug) show<gf_size>(tmp_v.value);
		initia_lists(tmp_v.value, symbol_id, level);
		first_leaf = false;
		return;
	}
	//
	// Cas général : size symboles libres
	//
	for (int i = 0; i < size; i++)
	{
		for (int l = 0; l < nLists; l++)
		{
			const int idx_in   = c_l_items[l][level];
			float    *ptr_data = c_internal[idx_in][o_inputs + i].value;

			symbols_s<gf_size> tmp_v;				// PATCH : zero-copy
			for (int i = 0; i < int(gf_size); i++)  // PATCH : zero-copy
				tmp_v.value[i] = ptr_data[i]; // PATCH : zero-copy

			FWHT<gf_size>     (tmp_v.value);
			normalize<gf_size>(tmp_v.value);
			create_list       (l, tmp_v.value);
		}
		update_lists(symbol_id + i, level);
	}
	//
	// Suppression des XOR dans les symboles décidés
	for (int l = 0; l < nLists; l++)
		local_remove_xors(c_dSymbol[l] + symbol_id, size);
}
//
//
//
//
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::middle_node_rate_1_after_g(
	const int o_inputs,
	const int size,
	const int symbol_id,
	const int level)
{
	if (debug)
		printf("middle_node_rate_1_after_g (o_inputs=%d, symbol_id=%d, size=%d)\n", o_inputs, symbol_id, size);
	//
	// Cas premier leaf non-gelé
	//
	if (first_leaf)
	{
		if (size != 1)
		{
			printf("(EE) first_leaf with size != 1 in %s:%d\n", __FILE__, __LINE__);
			printf("(EE) function is %s\n", __FUNCTION__);
			printf("(EE) size value is %d when level = %d\n", size, level);
			exit(EXIT_FAILURE);
		}
		const int idx_in   = c_l_items[0][level];
		float    *ptr_data = c_internal[idx_in][o_inputs].value;

		symbols_s<gf_size> tmp_v;				// PATCH : zero-copy
		for (int i = 0; i < int(gf_size); i++)	// PATCH : zero-copy
			tmp_v.value[i] = ptr_data[i];		// PATCH : zero-copy

		normalize<gf_size>(tmp_v.value);
		if (debug) show_exp<gf_size>(tmp_v.value);
		initia_lists(tmp_v.value, symbol_id, level);
		first_leaf = false;
		return;
	}
	//
	// Cas général : size symboles libres (sortie G déjà en proba)
	//
	for (int i = 0; i < size; i++)
	{
		for (int l = 0; l < nLists; l++)
		{
			const int idx_in   = c_l_items[l][level];
			float    *ptr_data = c_internal[idx_in][o_inputs + i].value;

			symbols_s<gf_size> tmp_v;				// PATCH : zero-copy
			for (int i = 0; i < int(gf_size); i++)  // PATCH : zero-copy
				tmp_v.value[i] = ptr_data[i];       // PATCH : zero-copy

			normalize<gf_size>(tmp_v.value);
			if (debug) show_exp<gf_size>(tmp_v.value);
			create_list(l, tmp_v.value);
		}
		update_lists(symbol_id + i, level);
	}
	//
	for (int l = 0; l < nLists; l++)
		local_remove_xors(c_dSymbol[l] + symbol_id, size);
}
//
//
//
//
//
