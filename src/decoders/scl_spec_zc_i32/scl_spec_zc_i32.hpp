#pragma once
#include "decoders/decoder.hpp"
#include "definitions/custom_types.hpp"
#include "../scl_shared/metrics.hpp"
#include "../scl_shared/strutures_f32.hpp"
#include <vector>
//
//
//
//
//#define _NEW_SCALE_
//
//
//
//
template <int gf_size>
class scl_spec_zc_i32 : public decoder
{
  public:
	scl_spec_zc_i32();
	scl_spec_zc_i32(const int n, const int *frozen_symb, const int L = 2, const int C = 2, const int P = 1, const bool _debug = false);
	~scl_spec_zc_i32();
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
		for (int i = 0; i < N; i++)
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
	symbols_i32<gf_size>*  f_channel;
	symbols_i32<gf_size>** c_internal; // internal (L listes)
	uint16_t**             c_tSymbol;  // internal (L listes)
	uint16_t**             c_dSymbol;  // les symbols decodés (Un) (L listes)

	//
	// Structures nécessaires pour gérer les recopies entre les listes
	//
	uint16_t**           t_tSymbol;
	uint16_t**           t_dSymbol;

	//
	//
	//
	void swap_buffers( );
	void create_list (const int list_id, int32_t* symb_values);
	void update_lists(const int symbol_id);
	void initia_lists(int32_t* ptr_data, const int symbol_id);

	void dump_list   (const int list_idx,   const int nDecSymbol, const std::string m = "");
	void printf_lists(const int maxSymbol,  const std::string m = "");
	void dump_score  (const int nDecSymbol, const std::string m = "", const bool allScores = true);

	//
	// Structure nécessaire pour le mode Genius
	//
	uint16_t *results; // les résultats attendus pour le mode GENIE

	std::vector<scl_list_f32>   l_scores;
	std::vector<scl_choice_f32> c_scores;

	uint8_t** c_l_items;
	uint8_t** t_l_items;

	bool first_leaf;

	const int maxLists;
	const int nSplit;
	const int log2N;
	const bool debug;
	
	metrics* penalties = nullptr;
};
//
//
//
//
extern decoder* allocate_scl_spec_zc_i32(const int GF, const int N, const int* f_vector, const int nList = 2, const int nSplit = 2, const int metric = 4, const bool debug = false);
//
//
//
//
