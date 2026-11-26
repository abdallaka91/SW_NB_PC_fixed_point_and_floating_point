/*
 * Copyright Université Rennes and Université Bretagne Sud
 * contributor(s) : Bertrand Le Gal,
 *                  Abdallah Abdallah,
 *                  Camille  Monière (2025-2026)
 *
 * bertrand.le-gal@univ-rennes.fr,
 * abdallah.abdallah@univ-ubs.fr,
 * camille.moniere@univ-ubs.fr
 *
 * This software is governed by the CeCILL license under French law and
 * abiding by the rules of distribution of free software.  You can  use,
 * modify and/ or redistribute the software under the terms of the CeCILL
 * license as circulated by CEA, CNRS and INRIA at the following URL
 * "http://www.cecill.info".
 *
 * As a counterpart to the access to the source code and  rights to copy,
 * modify and redistribute granted by the license, users are provided only
 * with a limited warranty  and the software's author,  the holder of the
 * economic rights,  and the successive licensors  have only  limited
 * liability.
 *
 * In this respect, the user's attention is drawn to the risks associated
 * with loading,  using,  modifying and/or developing or reproducing the
 * software by the user in light of its specific status of free software,
 * that may mean  that it is complicated to manipulate,  and  that  also
 * therefore means  that it is reserved for developers  and  experienced
 * professionals having in-depth computer knowledge. Users are therefore
 * encouraged to load and test the software's suitability as regards their
 * requirements in conditions enabling the security of their systems and/or
 * data to be ensured and,  more generally, to use and operate it in the
 * same conditions as regards security.
 *
 * The fact that you are presently reading this means that you have had
 * knowledge of the CeCILL license and that you accept its terms.
 */
#pragma once
#include "decoders/decoder.hpp"
#include "definitions/custom_types.hpp"
#include "features/fwht/fwht_counter.hpp"
#include "../scl_shared/strutures_f32.hpp"
#include <vector>

#include "../scl_shared/metrics.hpp"
//
//
template <int gf_size>
class scl_naive_f32 : public decoder
{
  public:
	using symbols_t = symbols_tagged<gf_size>;
	
	scl_naive_f32();
	scl_naive_f32(const int n, const int *frozen_symb, const int L = 2, const int C = 2, const int P = 1, const bool _debug = false);
	~scl_naive_f32();
	//
	//
	//
	virtual void execute(void *channel, uint16_t *decoded);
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
	virtual void execute_real(void *channel, uint16_t *decoded);

	void middle_node(
		int o_inputs,		  // Inputs are the symbols from the channel (from the right)
		int o_internal,		  // Internal nodes are the symbols computed during the process (to the left)
		int o_decoded,		  // Decoded symbols are the final output of the decoder (done on the left)
		int o_symbols,		  // Symbols are the ones going from leafs to root (done on the left)
		int size,			  // Size is the number of symbols (should be a power of 2)
		const int symbol_id); // Symbol ID is the index of the FIRST symbol in the symbols array

	void leaf_node(
		int o_var,
		int o_decoded,
		int o_symbols,
		const int symbol_id);

	void g_function(
		symbols_tagged<gf_size>*__restrict dst,	 // the data to be computed for the left side of the graph
		symbols_tagged<gf_size>*__restrict src_a, // the upper value set from the right side of the graph
		symbols_tagged<gf_size>*__restrict src_b, // the lower value set from the right side of the graph
		uint32_t src_c);

	void f_function(
		symbols_tagged<gf_size>*__restrict dst,
		symbols_tagged<gf_size>*__restrict src_a,
		symbols_tagged<gf_size>*__restrict src_b);

	symbols_tagged<gf_size>*channel; // channel  (1 liste)

	//
	// Les listes en interne
	//
	symbols_tagged<gf_size>** c_internal; // internal (L listes)
	uint16_t**                c_tSymbol;  // internal (L listes)
	uint16_t**                c_dSymbol;  // les symbols decodés (Un) (L listes)

	//
	// Les listes en interne (uniquement pour les copies apres le tri)
	//
	symbols_tagged<gf_size>** t_internal; // internal (L listes)
	uint16_t**                t_tSymbol;  // internal (L listes)
	uint16_t**                t_dSymbol;  // les symbols decodés (Un) (L listes)

	//
	//
	//
	void swap_buffers( );
	void create_list (const int list_id, float* symb_values);
	void update_lists(const int symbol_id);
	void initia_lists(float* ptr_data, const int symbol_id);

	//
	//
	//
	uint16_t *results; // les résultats attendus pour le mode GENIE

	std::vector<scl_list_f32>   l_scores;
	std::vector<scl_choice_f32> c_scores;
	bool first_leaf;

	void dump_list (const int list_idx, const int nDecSymbol, const std::string m = "");
	void dump_score(const int nDecSymbol, const std::string m, const bool allScores);

	const int maxLists;
	const int nSplit;

	const bool debug = false;

#define _TIME_MEASURE_
#ifdef _TIME_MEASURE_
	double t_exec_leaf = 0.0;
	double t_exec_sort = 0.0;
	double t_exec_copy = 0.0;
#endif
	metrics *penalties = nullptr;
};
//
//
//
//
//
