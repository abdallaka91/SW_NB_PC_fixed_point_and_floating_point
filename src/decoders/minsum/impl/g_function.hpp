#pragma once

#include "features/archi.hpp"
#include "../../../features/vec_min.hpp"
#include "../../../features/vec_sub_clamp.hpp"
//
//
//
//
//
template <int gf_size>
void decoder_minsum<gf_size>::g_function(
	symbols_t*__restrict dst,	 // the data to be computed for the left side of the graph
	symbols_t*__restrict src_a, // the upper value set from the right side of the graph
	symbols_t*__restrict src_b, // the lower value set from the right side of the graph
	uint32_t src_c)				 // the computed symbols coming from the left side of the graph
{
	const float* __restrict A = src_a->value;
	const float* __restrict B = src_b->value;
	      float* __restrict D = dst->value;

	for (uint32_t b = 0; b < gf_size; b++)
		D[b] = A[src_c ^ b] + B[b];

	const float offset = vec_min<gf_size>( D );
	//float offset = D[0];
	//for (uint32_t b = 1; b < gf_size; b++)
	//	offset = (D[b] < offset) ? D[b] : offset;

	//vec_sub_clamp<gf_size>(D, offset, clamp);
	for (uint32_t b = 0; b < gf_size; b++)
		D[b] -= offset;
}
//
//
//
//
//
