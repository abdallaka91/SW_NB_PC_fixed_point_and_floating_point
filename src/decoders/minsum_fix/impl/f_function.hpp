#pragma once
//

#include "../decoder_minsum_fix.hpp"
#include "../../../features/vec_min.hpp"
#include "../../../features/vec_sub_clamp.hpp"
//
//
//
//
//
template <int gf_size>
void decoder_minsum_fix<gf_size>::f_function(symbols_t*__restrict dst, symbols_t*__restrict src_a, symbols_t*__restrict src_b)
{
	const symbol_t* __restrict A = src_a->value;
	const symbol_t* __restrict B = src_b->value;
	      symbol_t* __restrict D = dst->value;
	//
	for (int i = 0; i < gf_size; i += 1)
		D[i] = clamp;
	//
	for (int a = 0; a < gf_size; a++)
	{
        const unsigned int ai = A[a];
		for (int b = 0; b < gf_size; b++)
		{
			const int idx   = a ^ b;
			const int32_t val = ai + B[b];
            const int32_t res = D[idx];
			D[idx]            = (val < res) ? val : res;
		}
	}
	//
	const int offset = vec_min<gf_size>( D );
	//
	// On normalise les LLRs PUIS ENSUITE on clamp (sinon baisse de perfos)
	//
	vec_sub_clamp<gf_size>(D, offset, clamp);
}
//
//
//
//
//
