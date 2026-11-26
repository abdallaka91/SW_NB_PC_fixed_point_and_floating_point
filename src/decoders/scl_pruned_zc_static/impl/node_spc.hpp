#pragma once
//
// pruned_scl_zc : node_spc.hpp
//
// Nœud SPC (Single-Parity-Check) : un symbole gelé, les autres libres.
// On décide séquentiellement puis on supprime le XOR d'arbre.
// Lecture de c_internal via c_l_items[l][level] (zero-copy).
//
#include "../scl_pruned_zc_static.hpp"
#include "decoders/dedicated/fix_xor_list.hpp"
//
//
//
//
//
#include "decoders/dedicated/fix_xor_list.hpp"

template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::middle_node_spc_after_f(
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
		for (int l = 0; l < nLists; l++)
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
	for (int l = 0; l < nLists; l++)
		local_remove_xors(c_dSymbol[l] + symbol_id, size);
}
//
//
//
//
//
#if 0
struct candidates
{
	float    n_score;   // nouveau score de la liste
	uint16_t nModifs;   // identifiant de la liste d'origine
	uint16_t symbol1_i; // identifiant de la liste d'origine
	uint16_t symbol1_v; // valeur du symbole
	uint16_t symbol2_i; // identifiant de la liste d'origine
	uint16_t symbol2_v; // valeur du symbole
};

template <int gf_size, int nLists, int Nmax>
class spc_solver {
public:
	 spc_solver();
	~spc_solver();


	spc_solver() :
		choices( nLists * nLists + nLists ), symbols(Nmax), temp(Nmax)
	{
		for (int i = 0; i < int(symbols.size()); i++)
			symbols[i].resize(Nmax);
	}

	void solve(symbols_s<gf_size>* proba, const int nElements, const int list_id, metrics* m)
	{
		const int first_candidate = nLists * list_id;
		//
		// On extrait les argmax1 et les argmax 2
		//
		for (int i = 0; i < Nmax; i++)
		{
			float    *ptr_data    = proba[i].value;					//
			const int max1_p      = argmax<gf_size>(ptr_data);		// 1er argmax
			symbols[list_id][i]   = max1_p;							// on backup
			const int max1_v      = ptr_data[ max1_p ];				// on recupere la proba du 1er argmax
			ptr_data[ max1_p ]    = 0.f;							// On annule la contribution 1
			const int max2_p      = argmax<gf_size>(ptr_data);		//
			temp[i]               = max2_p;							//
			ptr_data[ max1_p ]    = max1_v;							// On remet la contribution 1
		}
		//
		// On verifie que la premiere liste valide le syndrome et on calcule le score
		//
		float score = 0.f;
		uint16_t syndrome = 0;
		uint16_t* ptr_a1 = symbols[list_id].data();
		for (int i = 0; i < nElements; i++) {
			const float *ptr_data = proba[i].value;
			const int symb = ptr_a1[i];
			syndrome ^= symb;
			score += m->symbol_penalty(1.f /*useless*/, ptr_data[ symb ]);
		}
		//
		// Si c'est le cas, alors on memorise
		//
		int is_syndrom_ok = 0;
		if ( syndrome == 0 ) {
			choices[first_candidate] = {score, 0, 0, 0, 0, 0};
			is_syndrom_ok = 1;
		}
		//
		// On extrait les L chemins les plus probables, des argmax1
		//

//		float    n_score;   // nouveau score de la liste
//		uint16_t nModifs;   // identifiant de la liste d'origine
//		uint16_t symbol1_i; // identifiant de la liste d'origine
//		uint16_t symbol1_v; // valeur du symbole
//		uint16_t symbol2_i; // identifiant de la liste d'origine
//		uint16_t symbol2_v; // valeur du symbole

		//
		// On extrait les L ou L-1 chemins les plus probables, des argmax2
		//

		//
		// On trie les 2L listes et on ne conserve que les L premieres
		//
	}

private:
	std::vector< candidates > choices;
	std::vector< std::vector<uint16_t> > symbols;
	std::vector<uint16_t>  temp;
};
#endif
//
//
//
//
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::middle_node_spc_after_g(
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
	for (int l = 0; l < nLists; l++)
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
	for (int l = 0; l < nLists; l++)
		local_remove_xors(c_dSymbol[l] + symbol_id, size);
}
//
//
//
//
//
