#pragma once
//
// pruned_scl_zc : SCL decoder combining
//   - Zero-Copy list management  (from spec_scl_zc)
//   - Tree pruning / node specialisation (from pruned_scl)
//
#include "decoders/decoder.hpp"
#include "definitions/custom_types.hpp"
#include "PruningTree.hpp"
#include "../scl_shared/metrics.hpp"
#include "../scl_shared/vec_copy/simd_memcpy.hpp"
#include <vector>
//
//
//
//
struct pzc_scl_list
{
	int   idx;
	float score;
};
//
//
//
//
struct pzc_scl_choice
{
	float    n_score;    // nouveau score de la liste
	uint16_t list_idx;   // identifiant de la liste d'origine
	uint16_t symbol_v;   // valeur du symbole
};
//
//
//
//
inline bool OrdreCroissant(const pzc_scl_choice &a, const pzc_scl_choice &b)
{
	return a.n_score > b.n_score;
}
//
//
//
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
class scl_pruned_zc_static : public decoder
{
public:
	scl_pruned_zc_static();
	scl_pruned_zc_static(const int* frozen_symb, const int  RepEnable, const int  metric, const int _debug);
	~scl_pruned_zc_static();
	//
	virtual void execute(void *channel, uint16_t *decoded) override;
	//
	virtual int GF() final { return gf_size; }
	//
	virtual void setResult(const uint16_t *decoded) final
	{
		for (int i = 0; i < Ns; i++)
			results[i] = decoded[i];
	}
	//
private:
	// ---------------------------------------------------------------
	// Nœuds récursifs génériques (dispatching via PruningTree)
	// ---------------------------------------------------------------
	void middle_node_after_f(
		const int o_inputs,
		const int o_internal,
		const int o_decoded,
		const int o_symbols,
		const int size,
		const int symbol_id,
		const int level);

	void middle_node_after_g(
		const int o_inputs,
		const int o_internal,
		const int o_decoded,
		const int o_symbols,
		const int size,
		const int symbol_id,
		const int level);

	// ---------------------------------------------------------------
	// Nœuds spécialisés (élagage)
	// ---------------------------------------------------------------
	void middle_node_rate_0_after_f(
		const int o_var,
		const int size,
		const int symbol_id,
		const int level);

	void middle_node_rate_0_after_g(
		const int o_var,
		const int size,
		const int symbol_id,
		const int level);

	void middle_node_rate_1_after_f(
		const int o_inputs,
		const int size,
		const int symbol_id,
		const int level);

	void middle_node_rate_1_after_g(
		const int o_inputs,
		const int size,
		const int symbol_id,
		const int level);

	void middle_node_rep_after_f(
		const int o_inputs,
		const int size,
		const int symbol_id,
		const int level);

	void middle_node_rep_after_g(
		const int o_inputs,
		const int size,
		const int symbol_id,
		const int level);

	void middle_node_spc_after_f(
		const int o_inputs,
		const int size,
		const int symbol_id,
		const int level);

	void middle_node_spc_after_g(
		const int o_inputs,
		const int size,
		const int symbol_id,
		const int level);

	// ---------------------------------------------------------------
	// Fonctions F et G (méthodes membres, vectorisées sur n_symbols)
	// ---------------------------------------------------------------
	void f_function_freq_in(
		symbols_s<gf_size> *__restrict dst,
		const symbols_s<gf_size> *__restrict src_a,
		const symbols_s<gf_size> *__restrict src_b,
		const int n_symbols);

	void f_function_proba_in(
		symbols_s<gf_size> *__restrict dst,
		const symbols_s<gf_size> *__restrict src_a,
		const symbols_s<gf_size> *__restrict src_b,
		const int n_symbols);

	void g_function_freq_in(
		symbols_s<gf_size> *__restrict dst,
		symbols_s<gf_size> *__restrict src_a,
		symbols_s<gf_size> *__restrict src_b,
		const uint16_t *__restrict src_c,
		const int n_symbols);

	void g_function_proba_in(
		symbols_s<gf_size> *__restrict dst,
		symbols_s<gf_size> *__restrict src_a,
		symbols_s<gf_size> *__restrict src_b,
		const uint16_t *__restrict src_c,
		const int n_symbols);

	void g_function_freq_in_after_rate_0(
		symbols_s<gf_size> *__restrict dst,
		symbols_s<gf_size> *__restrict src_a,
		symbols_s<gf_size> *__restrict src_b,
		const int n_symbols);

	void g_function_proba_in_after_rate_0(
		symbols_s<gf_size> *__restrict dst,
		symbols_s<gf_size> *__restrict src_a,
		symbols_s<gf_size> *__restrict src_b,
		const int n_symbols);

	// ---------------------------------------------------------------
	// Exécution interne
	// ---------------------------------------------------------------
	virtual void execute_real(void *channel);

	// ---------------------------------------------------------------
	// Gestion des listes : zero-copy
	//
	// c_l_items[l][level] : indice réel dans c_internal[] à lire
	// pour la liste l au niveau level. Cela évite toute recopie de
	// c_internal lors du tri des listes (seuls les indices sont permutés).
	// ---------------------------------------------------------------
	symbols_s<gf_size> **c_internal; // données LLR internes  (maxLists listes)
	uint16_t           **c_tSymbol;  // symboles codés  Un    (maxLists listes)
	uint16_t           **c_dSymbol;  // symboles décodés      (maxLists listes)

	// Buffers temporaires pour le tri (c_tSymbol / c_dSymbol uniquement)
	uint16_t           **t_tSymbol;
	uint16_t           **t_dSymbol;

	// Tableau d'indirection zero-copy
	uint8_t            **c_l_items; // c_l_items[l][level] -> indice dans c_internal
	uint8_t            **t_l_items; // buffer temporaire pour le tri de c_l_items

	// ---------------------------------------------------------------
	// Gestion des listes : scores et choix
	// ---------------------------------------------------------------
	void swap_buffers   ();
	void create_list    (const int list_id, float *symb_values);
	void update_lists   (const int symbol_id, const int level);
	void initia_lists   (float *ptr_data,    const int symbol_id, const int level);
	void penalize_frozen(const int list_id,  float *ptr_data);

	// ---------------------------------------------------------------
	// Mode Genie-Aided
	// ---------------------------------------------------------------
	uint16_t *results;

	std::vector<pzc_scl_list>   l_scores;
	std::vector<pzc_scl_choice> c_scores;

	bool first_leaf;

	// ---------------------------------------------------------------
	// Élagage : arbre de décision pré-calculé
	// ---------------------------------------------------------------
	int          f_tree_cnt;
	PruningTree *f_tree;
	PruningTree  pruned_tree;

	// ---------------------------------------------------------------
	// Paramètres
	// ---------------------------------------------------------------
	const int debug;

	metrics *penalties = nullptr;
};
//
//
//
//
extern decoder *allocate_scl_pruned_zc_static(
	const int GF,
	const int N,
	const int *f_vector,
	const int nList,
	const int metric,
	const int Options,
	const int debug);
//
//
//
//
