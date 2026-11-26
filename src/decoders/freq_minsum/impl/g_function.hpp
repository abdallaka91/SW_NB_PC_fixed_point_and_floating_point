#pragma once

#include "features/archi.hpp"
#include "hadamard/Hadamard.hpp"
//
//
//
//
//
template <int gf_size>
void decoder_freq_minsum<gf_size>::g_function(
	symbols_t*__restrict dst,	 // the data to be computed for the left side of the graph
	symbols_t*__restrict src_a, // the upper value set from the right side of the graph
	symbols_t*__restrict src_b, // the lower value set from the right side of the graph
	uint32_t src_c)				 // the computed symbols coming from the left side of the graph
{
	const float* __restrict A = src_a->value;
	const float* __restrict B = src_b->value;
	      float* __restrict D = dst->value;

	float min_val = std::numeric_limits<float>::infinity();

	for (uint32_t b = 0; b < gf_size; b++)
	{
		float val = A[src_c ^ b] + B[b];
		D[b] = val;
		min_val = (val < min_val) ? val : min_val;
	}

	//
	// On normalise les LLRs PUIS ENSUITE on clamp (sinon baisse de perfos)
	//
	for (uint32_t b = 0; b < gf_size; b++) {
		D[b] = std::fmin(D[b] - min_val, clamp);
	}
}
//
//
//
//
//
