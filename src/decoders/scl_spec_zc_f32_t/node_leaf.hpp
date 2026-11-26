#pragma once
//
//
//
//
//
#include "features/archi.hpp"
#include "./scl_spec_zc_f32_t.hpp"
//
//
//
//
template <int gf_size, int Ns, int log2N, int nLists, int nSplit>
void scl_spec_zc_f32_t<gf_size, Ns, log2N, nLists, nSplit>::leaf_node_after_f(
	const int o_var,
	const int symbol_id,
	const bool frozen)
{
#ifdef _TIME_MEASURE_
	const auto t_leaf_start = std::chrono::steady_clock::now();
#endif
	//
	// On repasse dans le domaine des probabilités
	//
	for (int l = 0; l < nLists; l++)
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
		for (int l = 0; l < nLists; l++)
		{
			c_tSymbol[l][symbol_id] = 0;
			c_dSymbol[l][symbol_id] = 0;
		}
		//
		if(first_leaf == true) {
			return;
#ifdef _TIME_MEASURE_
			const auto t_leaf_stop = std::chrono::steady_clock::now();
			const double time_us = std::chrono::duration<double, std::micro>(t_leaf_stop - t_leaf_start).count();
			t_exec_leaf += time_us;
#endif

		}
		//
		for (int l = 0; l < nLists; l++) {
			const uint16_t Si = argmax<gf_size>(c_internal[l][o_var].value);
			const float p_Si = c_internal[l][o_var].value[Si];
			const float p_Sf = std::max(c_internal[l][o_var].value[0], 1e-12f);
			l_scores[l].score += int32_t(4096.f * penalties->frozen_penalty(p_Si, p_Sf));
		}
		//
#ifdef _TIME_MEASURE_
		const auto t_leaf_stop = std::chrono::steady_clock::now();
		const double time_us = std::chrono::duration<double, std::micro>(t_leaf_stop - t_leaf_start).count();
		t_exec_leaf += time_us;
#endif
		return;
	}

	//////////////////////////////////////////////////////////////////////////////
	//
	//
	//
	if (first_leaf == true)
	{
		float* ptr_data = c_internal[0][o_var].value;
		initia_lists( ptr_data, symbol_id );
		first_leaf = false;
#ifdef _TIME_MEASURE_
		const auto t_leaf_stop = std::chrono::steady_clock::now();
		const double time_us = std::chrono::duration<double, std::micro>(t_leaf_stop - t_leaf_start).count();
		t_exec_leaf += time_us;
#endif
		return;
	}

	//////////////////////////////////////////////////////////////////////////////
	//
	//
	//
	for (int l = 0; l < nLists; l++)
	{
		float* ptr_data = c_internal[l][o_var].value;
		create_list( l, ptr_data );
	}
	//
	update_lists(symbol_id);
	//
#ifdef _TIME_MEASURE_
	const auto t_leaf_stop = std::chrono::steady_clock::now();
	const double time_us = std::chrono::duration<double, std::micro>(t_leaf_stop - t_leaf_start).count();
	t_exec_leaf += time_us;
#endif
}
//
//
//
//
//
template <int gf_size, int Ns, int log2N, int nLists, int nSplit>
void scl_spec_zc_f32_t<gf_size, Ns, log2N, nLists, nSplit>::leaf_node_after_g(
	const int o_var,
	const int symbol_id,
	const bool frozen)
{
#ifdef _TIME_MEASURE_
	const auto t_leaf_start = std::chrono::steady_clock::now();
#endif
	//
	// On gère le cas des symbols frozens
	//
	if (frozen == true)
	{
		//
		for (int l = 0; l < nLists; l++)
		{
			c_tSymbol[l][symbol_id] = 0;
			c_dSymbol[l][symbol_id] = 0;
		}
		//
		if(first_leaf == true) {
			return;
#ifdef _TIME_MEASURE_
			const auto t_leaf_stop = std::chrono::steady_clock::now();
			const double time_us = std::chrono::duration<double, std::micro>(t_leaf_stop - t_leaf_start).count();
			t_exec_leaf += time_us;
#endif

		}
		//
		for (int l = 0; l < nLists; l++) {
			const uint16_t Si = argmax<gf_size>(c_internal[l][o_var].value);
			const float p_Si = c_internal[l][o_var].value[Si];
			const float p_Sf = std::max(c_internal[l][o_var].value[0], 1e-12f);
			l_scores[l].score += int32_t(4096.f * penalties->frozen_penalty(p_Si, p_Sf));
		}
		//
#ifdef _TIME_MEASURE_
		const auto t_leaf_stop = std::chrono::steady_clock::now();
		const double time_us = std::chrono::duration<double, std::micro>(t_leaf_stop - t_leaf_start).count();
		t_exec_leaf += time_us;
#endif
		return;
	}

	if (first_leaf == true)
	{
		float* ptr_data = c_internal[0][o_var].value;
		initia_lists( ptr_data, symbol_id );
		first_leaf = false;
#ifdef _TIME_MEASURE_
		const auto t_leaf_stop = std::chrono::steady_clock::now();
		const double time_us = std::chrono::duration<double, std::micro>(t_leaf_stop - t_leaf_start).count();
		t_exec_leaf += time_us;
#endif
		return;
	}

	//////////////////////////////////////////////////////////////////////////////
	//
	// On calcule toutes les possibilités qui s'ouvrent à nous ;-)
	//
	for (int l = 0; l < nLists; l++)
	{
		float* ptr_data = c_internal[l][o_var].value;
		create_list( l, ptr_data );
	}
	//
	update_lists(symbol_id);
	//
#ifdef _TIME_MEASURE_
	const auto t_leaf_stop = std::chrono::steady_clock::now();
	const double time_us = std::chrono::duration<double, std::micro>(t_leaf_stop - t_leaf_start).count();
	t_exec_leaf += time_us;
#endif
}
//
//
//
//
//
