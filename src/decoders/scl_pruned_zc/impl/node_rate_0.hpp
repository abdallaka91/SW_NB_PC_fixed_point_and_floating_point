#pragma once
//
// pruned_scl_zc : node_rate_0.hpp
//
// Nœud Rate-0 : tous les symboles sont gelés → on les met à 0 et on
// pénalise chaque liste via penalize_frozen().
// Le zero-copy est respecté : on lit c_internal via c_l_items[l][level].
//
#include "../scl_pruned_zc.hpp"
//
//
//
//
//
template <int gf_size>
inline __attribute__((always_inline))
void scl_pruned_zc<gf_size>::middle_node_rate_0_after_f(
	const int o_var,
	const int size,
	const int symbol_id,
	const int level)
{
	// Tous les symboles sont gelés → décision forcée à 0
	for (int l = 0; l < maxLists; l++)
	{
		for (int i = 0; i < size; i++)
		{
			c_tSymbol[l][symbol_id + i] = 0;
			c_dSymbol[l][symbol_id + i] = 0;
		}
	}
	//
	if (first_leaf)
		return;
	//
	if (debug)
		printf("middle_node_rate_0_after_f (symbol_id=%d, size=%d)\n", symbol_id, size);
	//
	// Pénalisation : on lit c_internal via l'indirection zero-copy
	for (int l = 0; l < maxLists; l++)
	{
		const int idx_in = c_l_items[l][level];
		for (int i = 0; i < size; i++)
		{
			// Retour en domaine proba (on travaille sur une copie locale)
			symbols_s<gf_size> tmp = c_internal[idx_in][o_var + i];
			symbols_s<gf_size> tmp_v;				// PATCH : zero-copy
			for (int i = 0; i < int(gf_size); i++)  // PATCH : zero-copy
				tmp_v.value[i] = tmp.value[i];      // PATCH : zero-copy
			FWHT<gf_size>(tmp_v.value);
			normalize<gf_size>(tmp_v.value);
			penalize_frozen(l, tmp_v.value);
		}
	}
}
//
//
//
//
//
template <int gf_size>
inline __attribute__((always_inline))
void scl_pruned_zc<gf_size>::middle_node_rate_0_after_g(
	const int o_var,
	const int size,
	const int symbol_id,
	const int level)
{
	// Tous les symboles sont gelés → décision forcée à 0
	for (int l = 0; l < maxLists; l++)
	{
		for (int i = 0; i < size; i++)
		{
			c_tSymbol[l][symbol_id + i] = 0;
			c_dSymbol[l][symbol_id + i] = 0;
		}
	}
	//
	if (first_leaf)
		return;
	//
	if (debug)
		printf("middle_node_rate_0_after_g (symbol_id=%d, size=%d)\n", symbol_id, size);
	//
	// Pénalisation : sortie de G déjà en domaine proba, zero-copy
	for (int l = 0; l < maxLists; l++)
	{
		const int idx_in = c_l_items[l][level];
		for (int i = 0; i < size; i++)
		{
			symbols_s<gf_size> tmp = c_internal[idx_in][o_var + i];
			normalize<gf_size>(tmp.value);
			penalize_frozen(l, tmp.value);
		}
	}
}
//
//
//
//
//
