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
#include "hadamard/Hadamard.hpp"
//
//
//
//
//
template <int gf_size>
inline __attribute__((always_inline)) void g_function_freq_in(
	symbols_s<gf_size> *__restrict dst,
	symbols_s<gf_size> *__restrict src_a,
	symbols_s<gf_size> *__restrict src_b,
	const uint32_t src_c)
{
	const float *H = gen_Hadamard_line<gf_size>(src_c);
	for (size_t i = 0; i < gf_size; i++)
		dst->value[i] = src_a->value[i] * H[i];
	FWHT<gf_size>(dst->value);
#ifndef _NEW_SCALE_
	vec_max<gf_size>(dst->value, 1e-10);
#endif
	symbols_tagged<gf_size> tmp_b;
	for (int i = 0; i < int(gf_size); i++)
		tmp_b.value[i] = src_b->value[i];

	FWHT<gf_size>(tmp_b.value);
#ifndef _NEW_SCALE_
	vec_max<gf_size>(tmp_b.value, 1e-10);
#endif

	for (size_t i = 0; i < gf_size; i++)
		dst->value[i] = dst->value[i] * tmp_b.value[i];
#ifndef _NEW_SCALE_
	normalize<gf_size>(dst->value);
#else
	normalize<gf_size>(dst->value);
	vec_max<gf_size>(tmp_b.value, 1e-31);
#endif
}
//
//
//
//
//
template <int gf_size>
inline __attribute__((always_inline)) void g_function_proba_in(
	symbols_s<gf_size> *__restrict dst,			// the data to be computed for the left side of the graph
	symbols_s<gf_size> *__restrict src_a, // the upper value set from the right side of the graph
	symbols_s<gf_size> *__restrict src_b, // the lower value set from the right side of the graph
	const uint32_t src_c						// the computed symbols coming from the left side of the graph
)
{
#ifndef _NEW_SCALE_
	vec_max<gf_size>(src_a->value, 1e-8); // 08/05/2026 BLG
	vec_max<gf_size>(src_b->value, 1e-8); // 08/05/2026 BLG
#endif
    for (int i = 0; i < (int) gf_size; i += 1)
    {
        const int idx   = src_c ^ i;
        dst->value[idx] = src_a->value[i];
    }
    for (int i = 0; i < (int) gf_size; i += 1)
    {
        dst->value[i] = dst->value[i] * src_b->value[i];
    }
#ifndef _NEW_SCALE_
	normalize<gf_size>(dst->value); // temporal
#else
	normalize<gf_size>(dst->value);
	vec_max<gf_size>(dst->value, 1e-31);
#endif
}
//
//
//
//
//
