#pragma once
#include "decoders/decoder.hpp"
#include "definitions/custom_types.hpp"
#include "../scl_shared/metrics.hpp"
#include "../scl_shared/strutures_f32.hpp"
#include "../scl_shared/strutures_i32.hpp"
#include <vector>
//
//
//
//
template <int gf_size, int Ns, int log2N, int nLists, int nSplit>
class scl_spec_zc_f32_t : public decoder
{
  public:
	scl_spec_zc_f32_t();
	scl_spec_zc_f32_t(const int *frozen_symb, const int P = 1);
	~scl_spec_zc_f32_t();
	//
	//
	//
	virtual void execute(void *channel, uint16_t *decoded); // Symbols are the ones going from leafs to root (done on the left)
	//
	//
	//
	virtual int GF() final
	{
		return gf_size;
	}
	//
	//
	virtual void setResult(const uint16_t *decoded) final
	{
		for (int i = 0; i < Ns; i++)
			results[i] = decoded[i];
	}
	//
	//
private:
  	//
	//
	virtual void execute_real(void *channel);
	//
	//
	//
	void middle_node_after_f(
		const int o_inputs,		// Inputs are the symbols from the channel (from the right)
		const int o_internal,	// Internal nodes are the symbols computed during the process (to the left)
		const int o_decoded,	// Decoded symbols are the final output of the decoder (done on the left)
		const int o_symbols,	// Symbols are the ones going from leafs to root (done on the left)
		const int size,			// Size is the number of symbols (should be a power of 2)
		const int symbol_id, 	// Symbol ID is the index of the FIRST symbol in the symbols array
		const int level);
	//
	//
	//
	void middle_node_after_g(
		const int o_inputs,		// Inputs are the symbols from the channel (from the right)
		const int o_internal,	// Internal nodes are the symbols computed during the process (to the left)
		const int o_decoded,	// Decoded symbols are the final output of the decoder (done on the left)
		const int o_symbols,	// Symbols are the ones going from leafs to root (done on the left)
		const int size,			// Size is the number of symbols (should be a power of 2)
		const int symbol_id,	// Symbol ID is the index of the FIRST symbol in the symbols array
		const int level);
	//
	//
	//
	void leaf_node_after_f(
		const int o_var,
		const int symbol_id,
		const bool frozen);

	void leaf_node_after_g(
		const int o_var,
		const int symbol_id,
		const bool frozen);

	//
	//
	symbols_s<gf_size>** c_internal; // internal (L listes)
	uint16_t**           c_tSymbol;  // internal (L listes)
	uint16_t**           c_dSymbol;  // les symbols decodés (Un) (L listes)

	//
	// Structures nécessaires pour gérer les recopies entre les listes
	//
	uint16_t**           t_tSymbol;
	uint16_t**           t_dSymbol;

	//
	//
	//
	void swap_buffers( );
	void create_list (const int list_id, float* symb_values);
	void update_lists(const int symbol_id);
	void initia_lists(float* ptr_data, const int symbol_id);

	//
	// Structure nécessaire pour le mode Genius
	//
	uint16_t *results; // les résultats attendus pour le mode GENIE

	std::vector<scl_list_i32>         l_scores;
	std::vector<scl_choice_short_i32> c_scores;

	uint8_t** c_l_items;
	uint8_t** t_l_items;

	bool first_leaf;

#define _TIME_MEASURE_
#ifdef _TIME_MEASURE_
	double t_exec_leaf = 0.0;
	double t_exec_sort = 0.0;
	double t_exec_copy = 0.0;
#endif
	metrics* penalties = nullptr;
};
//
//
//
//
extern decoder* allocate_scl_spec_zc_f32_t(const int GF, const int N, const int* f_vector, const int nList = 2, const int nSplit = 2, const int metric = 4);
//
//
//
//
