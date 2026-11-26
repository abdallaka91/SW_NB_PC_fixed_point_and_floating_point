#pragma once
//
//
//
//
//
#include "features/archi.hpp"
#include "normalize_freq.hpp"
//
//
//
//
//
template <int gf_size> inline __attribute__((always_inline))
void f_function_freq_in(
	symbols_i32<gf_size> *__restrict dst,
	symbols_i32<gf_size> *__restrict src_a,
	symbols_i32<gf_size> *__restrict src_b)
{
	for (size_t i = 0; i < int(gf_size); i++)
	{
		dst->value[i] = src_a->value[i] * src_b->value[i];
	}

	// Normalization fixed-point
	LZC_normalize<gf_size, I_type::NBITS, BlockType::F>(dst->value);
}
//
//
//
//
//
template <uint32_t gf_size>
inline __attribute__((always_inline)) void f_function_proba_in(
	symbols_i32<gf_size> *__restrict dst,
	symbols_i32<gf_size> *__restrict src_a,
	symbols_i32<gf_size> *__restrict src_b)
{
	symbols_i32<gf_size> tmp_a;
	for (int i = 0; i < int(gf_size); i++)
		tmp_a.value[i] = src_a->value[i];
	I32_FWHT<gf_size>(tmp_a.value);

	symbols_i32<gf_size> tmp_b;
	for (int i = 0; i < int(gf_size); i++)
		tmp_b.value[i] = src_b->value[i];
	I32_FWHT<gf_size>(tmp_b.value);

	LZC_normalize<gf_size, I_type::NBITS, BlockType::PF>(tmp_a.value);
	LZC_normalize<gf_size, I_type::NBITS, BlockType::PF>(tmp_b.value);

	//
	// Element-wise multiplication of the two input symbols because we are in frequency domain !
	//
	for (size_t i = 0; i < gf_size; i++)
	{
		dst->value[i] = tmp_a.value[i] * tmp_b.value[i];
	}
	LZC_normalize<gf_size, I_type::NBITS, BlockType::F>(dst->value);
}
//
//
//
//
//
