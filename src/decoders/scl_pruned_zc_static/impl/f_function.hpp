#pragma once
//
//
#include "definitions/custom_types.hpp"
#include "features/archi.hpp"
#include "../../scl_shared/vec_max_mul/vec_max_mul.hpp"
#include "../../scl_shared/vec_mul_norm/vec_mul_norm.hpp"
#include "../../scl_shared/vec_max_mul_norm/vec_max_mul_norm.hpp"
//
//
//
//
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::f_function_freq_in(
	symbols_s<gf_size> *__restrict dst,
	const symbols_s<gf_size> *__restrict src_a,
	const symbols_s<gf_size> *__restrict src_b,
	const int n_symbols)
{
	for (int s = 0; s < n_symbols; s++)
	{
		      float* __restrict _dst   = dst[s].value;
		const float* __restrict _src_a = src_a[s].value;
		const float* __restrict _src_b = src_b[s].value;
		for (int i = 0; i < int(gf_size); i++)
		{
			_dst[i] = _src_a[i] * _src_b[i];
		}
	}
}
//
//
//
//
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::f_function_proba_in(
	symbols_s<gf_size> *__restrict dst,
	const symbols_s<gf_size> *__restrict src_a,
	const symbols_s<gf_size> *__restrict src_b,
	const int n_symbols)
{
	for (int s = 0; s < n_symbols; s++)
	{
		// La case source sera réutilisée dans la suite du décodage : on copie
		float* __restrict _dst = dst[s].value;
		for (int i = 0; i < int(gf_size); i++)
			_dst[i] = src_a[s].value[i];
		FWHT<gf_size>(_dst);

		float tmp_b[gf_size];
		for (int i = 0; i < int(gf_size); i++)
			tmp_b[i] = src_b[s].value[i];
		FWHT<gf_size>(tmp_b);

		// Multiplication élément par élément en domaine fréquentiel
		for (size_t i = 0; i < gf_size; i++)
		{
			_dst[i] = _dst[i] * tmp_b[i];
		}
	}
}
//
//
//
//
//
