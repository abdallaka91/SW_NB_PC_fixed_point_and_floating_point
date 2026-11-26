#pragma once

#include "definitions/custom_types.hpp"
#include "features/archi.hpp"
#include "../../../features/vec_min.hpp"
#include "../../../features/vec_sub_clamp.hpp"

#include "decoders/naive/decoder_naive.hpp"

template <int gf_size>
void decoder_minsum<gf_size>::f_function(symbols_t*__restrict dst, symbols_t*__restrict src_a, symbols_t*__restrict src_b)
{
	const float* __restrict A = src_a->value;
	const float* __restrict B = src_b->value;
	      float* __restrict D = dst->value;

	for (int i = 0; i < gf_size; i += 1)
		D[i] = std::numeric_limits<float>::infinity();

	for (uint32_t a = 0; a < gf_size; a++)
	{
        const unsigned int ai = A[a];
		for (uint32_t b = 0; b < gf_size; b++)
		{
			const int idx   = a ^ b;
			const float val = ai + B[b];
            const float res = D[idx];
			D[idx]          = (val < res) ? val : res;
		}
	}

	const float offset = vec_min<gf_size>( D );
	//float offset = D[0];
	//for (uint32_t i = 1; i < gf_size; i++)
	//	offset = (D[i] < offset) ? D[i] : offset;

	for (uint32_t i = 0; i < gf_size; i++)
		D[i] -= offset;
}
//
//
//
//
//
