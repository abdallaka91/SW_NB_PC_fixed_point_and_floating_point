#pragma once
#include "decoders/decoder.hpp"
#include "definitions/custom_types.hpp"
#include "features/fwht/fwht_counter.hpp"
#include "PruningTree.hpp"
#include <vector>
#include "../scl_shared/metrics.hpp"
#include "../scl_shared/strutures_f32.hpp"
//
//
//
template <int gf_size>
class scl_pruned : public decoder
{
  public:
	scl_pruned();
	scl_pruned(const int n, const int *frozen_symb, const int L = 2, const int C = 2, const int P = 1, const bool _debug = false);
	~scl_pruned();
	//
	//
	//
	virtual void execute(void *channel, uint16_t *decoded);
	//
	//
	//
	virtual int GF()
	{
		return gf_size;
	}
	//
	//
	//
	virtual void setResult(const uint16_t *decoded)
	{
		for (int i = 0; i < N; i++)
		{
			results[i] = decoded[i];
		}
	}
	//
	//
	//
private:
	void middle_node_pruned_after_f(
		const int o_inputs,		// Inputs are the symbols from the channel (from the right)
		const int o_internal,	// Internal nodes are the symbols computed during the process (to the left)
		const int o_decoded,	// Decoded symbols are the final output of the decoder (done on the left)
		const int o_symbols,	// Symbols are the ones going from leafs to root (done on the left)
		const int size,			// Size is the number of symbols (should be a power of 2)
		const int symbol_id);	// Symbol ID is the index of the FIRST symbol in the symbols array

	void middle_node_pruned_after_g(
		const int o_inputs,		// Inputs are the symbols from the channel (from the right)
		const int o_internal,	// Internal nodes are the symbols computed during the process (to the left)
		const int o_decoded,	// Decoded symbols are the final output of the decoder (done on the left)
		const int o_symbols,	// Symbols are the ones going from leafs to root (done on the left)
		const int size,			// Size is the number of symbols (should be a power of 2)
		const int symbol_id);	// Symbol ID is the index of the FIRST symbol in the symbols array

	void middle_node_pruned_rate_0_after_f(
		const int o_inputs,	  // Inputs are the symbols from the channel (from the right)
		const int size,		  // Size is the number of symbols (should be a power of 2)
		const int symbol_id); // Symbol ID is the index of the FIRST symbol in the symbols array

	void middle_node_pruned_rate_0_after_g(
		const int o_inputs,	    // Inputs are the symbols from the channel (from the right)
		const int size,			// Size is the number of symbols (should be a power of 2)
		const int symbol_id);	// Symbol ID is the index of the FIRST symbol in the symbols array

	void middle_node_pruned_rate_1_after_g(
		const int o_inputs,	  // Inputs are the symbols from the channel (from the right)
		const int size,		  // Size is the number of symbols (should be a power of 2)
		const int symbol_id); // Symbol ID is the index of the FIRST symbol in the symbols array

	void middle_node_pruned_rate_1_after_f(
		const int o_inputs,	  // Inputs are the symbols from the channel (from the right)
		const int size,					  // Size is the number of symbols (should be a power of 2)
		const int symbol_id);		  // Symbol ID is the index of the FIRST symbol in the symbols array

	void middle_node_pruned_spc_after_f(
		const int o_inputs, // Inputs are the symbols from the channel (from the right)
		const int size,					// Size is the number of symbols (should be a power of 2)
		const int symbol_id);		// Symbol ID is the index of the FIRST symbol in the symbols array

	void middle_node_pruned_spc_after_g(
		const int o_inputs, // Inputs are the symbols from the channel (from the right)
		const int size,					// Size is the number of symbols (should be a power of 2)
		const int symbol_id);		// Symbol ID is the index of the FIRST symbol in the symbols array

	void middle_node_pruned_rep_after_f(
		const int o_inputs, // Inputs are the symbols from the channel (from the right)
		const int size,					// Size is the number of symbols (should be a power of 2)
		const int symbol_id);		// Symbol ID is the index of the FIRST symbol in the symbols array

	void middle_node_pruned_rep_after_g(
		const int o_inputs, // Inputs are the symbols from the channel (from the right)
		const int size,					// Size is the number of symbols (should be a power of 2)
		const int symbol_id);		// Symbol ID is the index of the FIRST symbol in the symbols array

private:
	virtual void execute_real(void *channel);

	void g_function_freq_in(
		symbols_s<gf_size>* __restrict dst,	 // the data to be computed for the left side of the graph
		symbols_s<gf_size>* __restrict src_a, // the upper value set from the right side of the graph
		symbols_s<gf_size>* __restrict src_b, // the lower value set from the right side of the graph
		const uint16_t* src_c,
		const int n_symbols);

	void g_function_freq_in_after_rate_0(
		symbols_s<gf_size>* __restrict dst,	 // the data to be computed for the left side of the graph
		symbols_s<gf_size>* __restrict src_a, // the upper value set from the right side of the graph
		symbols_s<gf_size>* __restrict src_b, // the lower value set from the right side of the graph
		const int n_symbols);

	void g_function_proba_in_after_rate_0(
		symbols_s<gf_size>* __restrict dst,	 // the data to be computed for the left side of the graph
		symbols_s<gf_size>* __restrict src_a, // the upper value set from the right side of the graph
		symbols_s<gf_size>* __restrict src_b, // the lower value set from the right side of the graph
		const int n_symbols);

	void g_function_proba_in(
		symbols_s<gf_size>* __restrict dst,	 // the data to be computed for the left side of the graph
		symbols_s<gf_size>* __restrict src_a, // the upper value set from the right side of the graph
		symbols_s<gf_size>* __restrict src_b, // the lower value set from the right side of the graph
		const uint16_t* src_c,
		const int n_symbols);

	void f_function_freq_in(
		symbols_s<gf_size>* __restrict dst,
		const symbols_s<gf_size>* __restrict src_a,
		const symbols_s<gf_size>* __restrict src_b,
		const int n_symbols);

	void f_function_proba_in(
		symbols_s<gf_size>* __restrict dst,
		const symbols_s<gf_size>* __restrict src_a,
		const symbols_s<gf_size>* __restrict src_b,
		const int n_symbols);

	//
	// Structures nécessaires pour gérer le pruning de l'arbre
	//
	int f_tree_cnt;
	PruningTree *f_tree;
	PruningTree pruned_tree;

	//
	// Les listes en interne
	//
	symbols_s<gf_size>** c_internal; // internal (L listes)
	uint16_t**           c_tSymbol;  // internal (L listes)
	uint16_t**           c_dSymbol;  // les symbols decodés (Un) (L listes)

	//
	// Structures nécessaires pour gérer les recopies entre les listes
	//
	symbols_s<gf_size>** t_internal;
	uint16_t**           t_tSymbol;
	uint16_t**           t_dSymbol;

	//
	//
	//
	void swap_buffers   ();
	void create_list    (const int list_id, float* symb_values);
	void update_lists   (const int symbol_id);
	void initia_lists   (float* ptr_data, const int symbol_id);
	void penalize_frozen(const int list_id, float* ptr_data);

	void dump_list   (const int list_idx,   const int nDecSymbol, const std::string m = "");
	void printf_lists(const int maxSymbol,  const std::string m = "");
	void dump_score  (const int nDecSymbol, const std::string m, const bool allScores);

	//
	// Structure nécessaire pour le mode Genius
	//
	uint16_t *results; // les résultats attendus pour le mode GENIE

	std::vector<scl_list_f32>   l_scores;
	std::vector<scl_choice_f32> c_scores;
	bool first_leaf;

	const int maxLists;
	const int nSplit;

	const bool debug;

	metrics* penalties = nullptr;
};
