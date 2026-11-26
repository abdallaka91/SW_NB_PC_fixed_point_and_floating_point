#pragma once
//
// pruned_scl_zc : node_leaf.hpp
//
// Les feuilles ne sont plus des fonctions libres mais les méthodes membres
// leaf_node_after_f / leaf_node_after_g sont intégrées directement dans
// middle_node_after_f / middle_node_after_g via les cas LeafRate1FromF/G,
// qui appellent middle_node_rate_1_after_f/g avec size == 1.
//
// Ce fichier conserve les helpers inline utilisés par les nœuds spécialisés.
//
#include "features/archi.hpp"
//
//
//
//
//
// Helper : feuille après F (retour en domaine proba + argmax)
template <int gf_size>
inline __attribute__((always_inline)) void leaf_node_after_f(
	symbols_s<gf_size> *__restrict var,
	uint16_t *__restrict decoded,
	uint16_t *__restrict symbols,
	const int symbol_id,
	const bool frozen)
{
	if (frozen)
	{
		decoded[symbol_id] = 0;
		symbols[symbol_id] = 0;
		return;
	}
	FWHT<gf_size>(var->value);
	const int max_index    = argmax<gf_size>(var->value);
	decoded[symbol_id]     = max_index;
	symbols[symbol_id]     = max_index;
}
//
//
//
//
//
// Helper : feuille après G (déjà en domaine proba)
template <int gf_size>
inline __attribute__((always_inline)) void leaf_node_after_g(
	symbols_s<gf_size> *__restrict var,
	uint16_t *__restrict decoded,
	uint16_t *__restrict symbols,
	const int symbol_id,
	const bool frozen)
{
	if (frozen)
	{
		decoded[symbol_id] = 0;
		symbols[symbol_id] = 0;
		return;
	}
	const int max_index    = argmax<gf_size>(var->value);
	decoded[symbol_id]     = max_index;
	symbols[symbol_id]     = max_index;
}
//
//
//
//
//
