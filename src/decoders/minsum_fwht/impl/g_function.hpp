#pragma once
//
#include "../decoder_minsum_fwht.hpp"
#include "../../../features/vec_min.hpp"
#include "../../../features/vec_sub_clamp.hpp"
//
//
//
//
//
template <int gf_size>
void decoder_minsum_fwht<gf_size>::g_function(
	symbols_t*__restrict dst,	 // the data to be computed for the left side of the graph
	symbols_t*__restrict src_a, // the upper value set from the right side of the graph
	symbols_t*__restrict src_b, // the lower value set from the right side of the graph
	uint32_t src_c)				 // the computed symbols coming from the left side of the graph
{
	const uint8_t * __restrict A = src_a->value;
	const uint8_t* __restrict B = src_b->value;
	      uint8_t* __restrict D = dst->value;
	//
	for (int i = 0; i < gf_size; i += 1)
		D[i] = A[src_c ^ i] + B[i];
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
