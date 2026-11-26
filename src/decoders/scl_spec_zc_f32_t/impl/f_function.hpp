#pragma once
//
//
//
//
//
#include "features/archi.hpp"
#include "../../scl_shared/vec_max_mul/vec_max_mul.hpp"
#include "../../scl_shared/vec_mul_norm/vec_mul_norm.hpp"
#include "../../scl_shared/vec_max_mul_norm/vec_max_mul_norm.hpp"
//
//
//
//
//
template <int gf_size> inline __attribute__((always_inline))
void f_function_freq_in(
	symbols_s<gf_size> *__restrict dst,
	symbols_s<gf_size> *__restrict src_a,
	symbols_s<gf_size> *__restrict src_b)
{
	for (size_t i = 0; i < int(gf_size); i++)
	{
		dst->value[i] = src_a->value[i] * src_b->value[i];
	}
}
//
//
//
//
//
template <uint32_t gf_size>
inline __attribute__((always_inline)) void f_function_proba_in(
	symbols_s<gf_size> *__restrict dst,
	symbols_s<gf_size> *__restrict src_a,
	symbols_s<gf_size> *__restrict src_b)
{
	symbols_s<gf_size> tmp_a;
	for (int i = 0; i < int(gf_size); i++)
		tmp_a.value[i] = src_a->value[i];
	FWHT<gf_size>(tmp_a.value);

	symbols_s<gf_size> tmp_b;
	for (int i = 0; i < int(gf_size); i++)
		tmp_b.value[i] = src_b->value[i];
	FWHT<gf_size>(tmp_b.value);

	//
	// Element-wise multiplication of the two input symbols because we are in frequency domain !
	//
	for (size_t i = 0; i < gf_size; i++)
	{
		dst->value[i] = tmp_a.value[i] * tmp_b.value[i];
	}
}
//
//
//
//
//
