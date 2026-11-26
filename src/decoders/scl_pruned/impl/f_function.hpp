#pragma once
//
//
#include "definitions/custom_types.hpp"
#include "features/archi.hpp"
//
//
template <int gf_size>
void scl_pruned<gf_size>::f_function_freq_in(
	symbols_s<gf_size> *__restrict dst,
	const symbols_s<gf_size> *__restrict src_a,
	const symbols_s<gf_size> *__restrict src_b,
	const int n_symbols)
{
	for (int s = 0; s < n_symbols; s++)
	{
		for (int i = 0; i < int(gf_size); i++)
		{
			dst[s].value[i] = src_a[s].value[i] * src_b[s].value[i];
		}
	}
}
//
//
//
//
//
template <int gf_size>
void scl_pruned<gf_size>::f_function_proba_in(
	symbols_s<gf_size> *__restrict dst,
	const symbols_s<gf_size> *__restrict src_a,
	const symbols_s<gf_size> *__restrict src_b,
	const int n_symbols)
{
	for (int s = 0; s < n_symbols; s++)
	{
		symbols_s<gf_size> tmp_a;	// la case sera réutilisée dans la suite du décodage donc on copie
		for (int i = 0; i < int(gf_size); i++)
			tmp_a.value[i] = src_a[s].value[i];
		FWHT<gf_size>(tmp_a.value);

		symbols_s<gf_size> tmp_b;	// la case sera réutilisée dans la suite du décodage donc on copie
		for (int i = 0; i < int(gf_size); i++)
			tmp_b.value[i] = src_b[s].value[i];
		FWHT<gf_size>(tmp_b.value);

		//
		// Element-wise multiplication of the two input symbols because we are in frequency domain !
		//
		for (size_t i = 0; i < gf_size; i++)
		{
			dst[s].value[i] = tmp_a.value[i] * tmp_b.value[i];
		}
	}
}
//
//
//
//
//
