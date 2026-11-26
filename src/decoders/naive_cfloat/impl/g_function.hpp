#pragma once

#include "../arch//cf_normalize.hpp"
#include "../arch/cf_argmax.hpp"
#include "../arch/cf_fwht.hpp"
#include "../arch/cf_fwht_norm.hpp"

// #define _TEST_

template <int gf_size>
void g_function(
	symbols_cf<gf_size> *__restrict dst,	  // the data to be computed for the left side of the graph
	symbols_cf<gf_size> *__restrict src_a, // the upper value set from the right side of the graph
	symbols_cf<gf_size> *__restrict src_b, // the lower value set from the right side of the graph
	uint32_t src_c)				  // the computed symbols coming from the left side of the graph
{
	if (src_a->is_freq == true)
	{
		const float factor = norm_factor_lwht<gf_size>();
		f_normalize<gf_size>(src_a->value, factor);
		f_normalize<gf_size>(src_a->value, factor);
		fwht<gf_size>(src_a->value);
		src_a->is_freq = false;
	}

	if (src_b->is_freq == true)
	{
		const float factor = norm_factor_lwht<gf_size>();
		f_normalize<gf_size>(src_b->value, factor);
		f_normalize<gf_size>(src_b->value, factor);
		fwht<gf_size>(src_b->value);
		src_b->is_freq = false;
	}

	//  symbols_ttt;
	for (size_t i = 0; i < gf_size; i++)
	{
		const int idx = src_c ^ i;
		dst->value[idx] = src_a->value[i] * src_b->value[idx];
		//      tt.value[i] = float(src_a->value[i]);
	}
	f_normalize<gf_size>(dst->value); // temporal
	dst->is_freq = false;
}
//
//
//
//
//
