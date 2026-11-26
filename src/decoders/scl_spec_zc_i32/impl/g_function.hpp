#pragma once
//
//
//
//
//
#include "definitions/custom_types.hpp"
#include "features/archi.hpp"
#include <cmath>
//
//
//
//
//
#include "hadamard_i32/Hadamard.hpp"
//
//
//
//
//
template <int gf_size>
inline __attribute__((always_inline)) void g_function_freq_in(
	symbols_i32<gf_size> *__restrict dst,
	symbols_i32<gf_size> *__restrict src_a,
	symbols_i32<gf_size> *__restrict src_b,
	const uint32_t src_c)
{
	const int32_t *H = gen_Hadamard_line<gf_size>(src_c);
	for (size_t i = 0; i < gf_size; i++)
		dst->value[i] = src_a->value[i] * H[i];
	I32_FWHT<gf_size>(dst->value);

	symbols_i32<gf_size> tmp_b;
	for (int i = 0; i < int(gf_size); i++)
		tmp_b.value[i] = src_b->value[i];
	I32_FWHT<gf_size>(tmp_b.value);

	// Normalization fixed-point
	LZC_normalize<gf_size, I_type::NBITS, BlockType::FP>(dst->value);
	LZC_normalize<gf_size, I_type::NBITS, BlockType::FP>(tmp_b.value);

	vec_max<gf_size>(dst->value,  1);
	vec_max<gf_size>(tmp_b.value, 1);

	for (size_t i = 0; i < gf_size; i++)
		dst->value[i] = dst->value[i] * tmp_b.value[i];

	// Normalization fixed-point
	LZC_normalize<gf_size, I_type::NBITS, BlockType::P>(dst->value);
}
//
//
//
//
//
template <int gf_size>
inline __attribute__((always_inline)) void g_function_proba_in(
	symbols_i32<gf_size> *__restrict dst,			// the data to be computed for the left side of the graph
	symbols_i32<gf_size> *__restrict src_a, // the upper value set from the right side of the graph
	symbols_i32<gf_size> *__restrict src_b, // the lower value set from the right side of the graph
	const uint32_t src_c						// the computed symbols coming from the left side of the graph
)
{
	// Normalization fixed-point
	vec_max<gf_size>(src_a->value, 1);
	vec_max<gf_size>(src_b->value, 1);

	for (int i = 0; i < (int) gf_size; i += 1)
    {
        const int idx   = src_c ^ i;
        dst->value[idx] = src_a->value[i];
    }
    for (int i = 0; i < (int) gf_size; i += 1)
    {
        dst->value[i] = dst->value[i] * src_b->value[i];
    }

	// Normalization fixed-point
	LZC_normalize<gf_size, I_type::NBITS, BlockType::P>(dst->value);
}
//
//
//
//
//
