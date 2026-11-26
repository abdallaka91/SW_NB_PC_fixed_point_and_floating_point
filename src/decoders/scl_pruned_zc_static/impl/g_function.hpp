#pragma once
//
//
#include "definitions/custom_types.hpp"
#include "features/archi.hpp"
#include "features/set_lower_value.hpp"
#include "hadamard/Hadamard.hpp"
#include "../../scl_shared/vec_max_mul/vec_max_mul.hpp"
#include "../../scl_shared/vec_mul_norm/vec_mul_norm.hpp"
#include "../../scl_shared/vec_max_mul_norm/vec_max_mul_norm.hpp"
//
//
//
//
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::g_function_freq_in(
	symbols_s<gf_size> *__restrict dst,
	symbols_s<gf_size> *__restrict src_a,
	symbols_s<gf_size> *__restrict src_b,
	const uint16_t *__restrict src_c,
	const int n_symbols)
{
	for (int s = 0; s < n_symbols; s++)
	{
		const int idx = src_c[s];
		const float *H = gen_Hadamard_line<gf_size>(idx);
		for (size_t i = 0; i < gf_size; i++)
			dst[s].value[i] = src_a[s].value[i] * H[i];

		FWHT<gf_size>(dst[s].value);

		// src_b ne sera pas réutilisée dans la suite : on peut modifier en place
		symbols_s<gf_size> tmp_b;				// PATCH : zero-copy
		for (int i = 0; i < int(gf_size); i++)  // PATCH : zero-copy
			tmp_b.value[i] = src_b[s].value[i]; // PATCH : zero-copy
		FWHT<gf_size>(tmp_b.value);

		vec_max_mul_norm<gf_size>(dst[s].value, dst[s].value, tmp_b.value, 1e-10f);
	}
}
//
//
//
//
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::g_function_proba_in(
	symbols_s<gf_size> *__restrict dst,
	symbols_s<gf_size> *__restrict src_a,
	symbols_s<gf_size> *__restrict src_b,
	const uint16_t *__restrict src_c,
	const int n_symbols)
{
	for (int s = 0; s < n_symbols; s++)
	{

		for (int i = 0; i < (int)gf_size; i++)
		{
			const int k        = src_c[s] ^ i;
			dst[s].value[k]    = src_a[s].value[i];
		}
		vec_max_mul_norm<gf_size>(dst[s].value, dst[s].value, src_b[s].value, 1e-8f);
	}
}
//
//
//
//
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::g_function_freq_in_after_rate_0(
	symbols_s<gf_size> *__restrict dst,
	symbols_s<gf_size> *__restrict src_a,
	symbols_s<gf_size> *__restrict src_b,
	const int n_symbols)
{
	// Cas Rate-0 : src_c est implicitement 0, les symboles XOR sont tous nuls.
	// On revient en proba pour les deux entrées puis on multiplie.
	for (int s = 0; s < n_symbols; s++)
	{
		for (int i = 0; i < int(gf_size); i++)  // PATCH : zero-copy
			dst[s].value[i] = src_a[s].value[i]; // PATCH : zero-copy
		FWHT<gf_size>(dst[s].value);

		// src_b ne sera pas réutilisée dans la suite : on peut modifier en place
		symbols_s<gf_size> tmp_b;				// PATCH : zero-copy
		for (int i = 0; i < int(gf_size); i++)  // PATCH : zero-copy
			tmp_b.value[i] = src_b[s].value[i]; // PATCH : zero-copy
		FWHT<gf_size>(tmp_b.value);

		vec_max_mul_norm<gf_size>(dst[s].value, dst[s].value, tmp_b.value, 1e-10f);
	}
}
//
//
//
//
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::g_function_proba_in_after_rate_0(
	symbols_s<gf_size> *__restrict dst,
	symbols_s<gf_size> *__restrict src_a,
	symbols_s<gf_size> *__restrict src_b,
	const int n_symbols)
{
	for (int s = 0; s < n_symbols; s++)
	{
		vec_max_mul_norm<gf_size>(dst[s].value, src_a[s].value, src_b[s].value, 1e-10f);
	}
}
//
//
//
//
//
