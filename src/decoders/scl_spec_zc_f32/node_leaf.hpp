#pragma once
//
//
//
//
//
#include "features/archi.hpp"
#include "./scl_spec_zc_f32.hpp"
//
//
//
//
template <int gf_size> inline __attribute__((always_inline))
void scl_spec_zc_f32<gf_size>::leaf_node_after_f(
	const int o_var,
	const int symbol_id,
	const bool frozen)
{
	if (debug == true)
	{
		printf("(DD) Symbol processing in leaf_node_after_f (o_inputs = %d, symbol_id = %d and frozen = %d)\n", o_var, symbol_id, frozen);
	}

	//
	// On repasse dans le domaine des probabilités
	//
	for (int l = 0; l < maxLists; l++)
	{
		FWHT<gf_size>(c_internal[l][o_var].value);
		normalize<gf_size>(c_internal[l][o_var].value);
	}

	//
	// On gère le cas des symbols frozens
	//
	if (frozen == true)
	{
		//
		for (int l = 0; l < maxLists; l++)
		{
			c_tSymbol[l][symbol_id] = 0;
			c_dSymbol[l][symbol_id] = 0;
		}
		//
		if(first_leaf == true)
			return;
		//
		for (int l = 0; l < maxLists; l++) {
			if ((debug == true) && (l == 1))
				show<gf_size>(c_internal[l][o_var].value);
			const uint16_t Si = argmax<gf_size>(c_internal[l][o_var].value);
			const float p_Si = c_internal[l][o_var].value[Si];
			const float p_Sf = std::max(c_internal[l][o_var].value[0], 1e-12f);
			l_scores[l].score += penalties->frozen_penalty(p_Si, p_Sf);
		}
		//
		return;
	}

	//////////////////////////////////////////////////////////////////////////////
	//
	//
	//
	if (first_leaf == true)
	{
		float* ptr_data = c_internal[0][o_var].value;
		if (debug == true)
			show<gf_size>(ptr_data);
		initia_lists( ptr_data, symbol_id );
		first_leaf = false;
		return;
	}

	//////////////////////////////////////////////////////////////////////////////
	//
	//
	//
	for (int l = 0; l < maxLists; l++)
	{
		float* ptr_data = c_internal[l][o_var].value;
		create_list( l, ptr_data );
	}
	//
	update_lists(symbol_id);
	//
}
//
//
//
//
//
template <int gf_size> inline __attribute__((always_inline))
void scl_spec_zc_f32<gf_size>::leaf_node_after_g(
	const int o_var,
	const int symbol_id,
	const bool frozen)
{
	if (debug == true)
	{
		printf("(DD) Symbol processing in leaf_node_after_g (o_inputs = %d, symbol_id = %d and frozen = %d)\n", o_var, symbol_id, frozen);
	}

	//
	// On gère le cas des symbols frozens
	//
	if (frozen == true)
	{
		//
		for (int l = 0; l < maxLists; l++)
		{
			c_tSymbol[l][symbol_id] = 0;
			c_dSymbol[l][symbol_id] = 0;
		}
		//
		if(first_leaf == true)
			return;
		//
		for (int l = 0; l < maxLists; l++) {
			if ((debug == true) && (l == 1))
				show<gf_size>(c_internal[l][o_var].value);
			const uint16_t Si = argmax<gf_size>(c_internal[l][o_var].value);
			const float p_Si = c_internal[l][o_var].value[Si];
			const float p_Sf = std::max(c_internal[l][o_var].value[0], 1e-12f);
			l_scores[l].score += penalties->frozen_penalty(p_Si, p_Sf);
		}
		//
		return;
	}

	if (first_leaf == true)
	{
		float* ptr_data = c_internal[0][o_var].value;
		if (debug == true)
			show<gf_size>(ptr_data);
		initia_lists( ptr_data, symbol_id );
		first_leaf = false;
		return;
	}

	//////////////////////////////////////////////////////////////////////////////
	//
	// On calcule toutes les possibilités qui s'ouvrent à nous ;-)
	//
	for (int l = 0; l < maxLists; l++)
	{
		float* ptr_data = c_internal[l][o_var].value;
		create_list( l, ptr_data );
	}
	//
	update_lists(symbol_id);
	//
}
//
//
//
//
//
