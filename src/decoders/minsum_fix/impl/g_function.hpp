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
void decoder_minsum_fix<gf_size>::g_function(
	symbols_t*__restrict dst,	 // the data to be computed for the left side of the graph
	symbols_t*__restrict src_a, // the upper value set from the right side of the graph
	symbols_t*__restrict src_b, // the lower value set from the right side of the graph
	uint32_t src_c)				 // the computed symbols coming from the left side of the graph
{
	const symbol_t* __restrict A = src_a->value;
	const symbol_t* __restrict B = src_b->value;
	      symbol_t* __restrict D = dst->value;
	//
	for (int b = 0; b < gf_size; b++)
		D[b] = A[src_c ^ b] + B[b];

	// on cherche le min
	const int offset = vec_min<gf_size>( D );

	// on normalise les données et on clamp
	vec_sub_clamp<gf_size>(D, offset, clamp);
}
//
//
//
//
//
