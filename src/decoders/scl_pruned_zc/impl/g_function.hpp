#pragma once
//
//
#include "definitions/custom_types.hpp"
#include "features/archi.hpp"
#include "features/set_lower_value.hpp"
#include "hadamard/Hadamard.hpp"
#include <cmath>
//
//
//
//
//
template <int gf_size>
void scl_pruned_zc<gf_size>::g_function_freq_in(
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
		set_lower_value<gf_size>(dst[s].value);

		// src_b ne sera pas réutilisée dans la suite : on peut modifier en place
		symbols_s<gf_size> tmp_b;				// PATCH : zero-copy
		for (int i = 0; i < int(gf_size); i++)  // PATCH : zero-copy
			tmp_b.value[i] = src_b[s].value[i]; // PATCH : zero-copy
		FWHT<gf_size>(tmp_b.value);
		set_lower_value<gf_size>(tmp_b.value);

		for (size_t i = 0; i < gf_size; i++)
			dst[s].value[i] = dst[s].value[i] * tmp_b.value[i];
		normalize<gf_size>(dst[s].value);
	}
}
//
//
//
//
//
template <int gf_size>
void scl_pruned_zc<gf_size>::g_function_proba_in(
	symbols_s<gf_size> *__restrict dst,
	symbols_s<gf_size> *__restrict src_a,
	symbols_s<gf_size> *__restrict src_b,
	const uint16_t *__restrict src_c,
	const int n_symbols)
{
	for (int s = 0; s < n_symbols; s++)
	{
		vec_max<gf_size>(src_a[s].value, 1e-8f); // 08/05/2026 BLG
		vec_max<gf_size>(src_b[s].value, 1e-8f); // 08/05/2026 BLG

		for (int i = 0; i < (int)gf_size; i++)
		{
			const int k        = src_c[s] ^ i;
			dst[s].value[k]    = src_a[s].value[i] * src_b[s].value[k];
		}
		normalize<gf_size>(dst[s].value);
	}
}
//
//
//
//
//
template <int gf_size>
void scl_pruned_zc<gf_size>::g_function_freq_in_after_rate_0(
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
		set_lower_value<gf_size>(dst[s].value);

		// src_b ne sera pas réutilisée dans la suite : on peut modifier en place
		symbols_s<gf_size> tmp_b;				// PATCH : zero-copy
		for (int i = 0; i < int(gf_size); i++)  // PATCH : zero-copy
			tmp_b.value[i] = src_b[s].value[i]; // PATCH : zero-copy
		FWHT<gf_size>(tmp_b.value);
		set_lower_value<gf_size>(tmp_b.value);

		for (size_t i = 0; i < gf_size; i++)
			dst[s].value[i] = dst[s].value[i] * tmp_b.value[i];
		normalize<gf_size>(dst[s].value);
	}
}
//
//
//
//
//
template <int gf_size>
void scl_pruned_zc<gf_size>::g_function_proba_in_after_rate_0(
	symbols_s<gf_size> *__restrict dst,
	symbols_s<gf_size> *__restrict src_a,
	symbols_s<gf_size> *__restrict src_b,
	const int n_symbols)
{
	for (int s = 0; s < n_symbols; s++)
	{
		vec_max<gf_size>(src_a[s].value, 1e-8f); // 08/05/2026 BLG
		vec_max<gf_size>(src_b[s].value, 1e-8f); // 08/05/2026 BLG

		for (int i = 0; i < (int)gf_size; i++)
		{
			dst[s].value[i]    = src_a[s].value[i] * src_b[s].value[i];
		}
		normalize<gf_size>(dst[s].value);
	}
}
//
//
//
//
//
