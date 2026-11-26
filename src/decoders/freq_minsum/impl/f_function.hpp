#pragma once
//
//
//
//
//
#include "definitions/custom_types.hpp"
#include "features/archi.hpp"
#include "decoders/naive/decoder_naive.hpp"
//
//
//
//
//
inline float fast_log(float x)
{
	int exp;
	const float mant = std::frexp(x, &exp);
	const float y = mant - 1.0f;
	const float log_m = y - 0.5f * y * y + 0.3333333f * y * y * y;
	return log_m + exp * 0.69314718f;
}
//
//
//
//
//
template <int gf_size>
void decoder_freq_minsum<gf_size>::f_function(symbols_t*__restrict dst, symbols_t*__restrict src_a, symbols_t*__restrict src_b)
{
	alignas(32) float A[gf_size];
	alignas(32) float B[gf_size];

	for (int i = 0; i < gf_size; i++)
	{
		const float val_a = (src_a->value[i] / scale);
		const float val_b = (src_b->value[i] / scale);
		const float prb_a = std::exp(-val_a);
		const float prb_b = std::exp(-val_b);
		A[i] = prb_a;
		B[i] = prb_b;
	}

	fwht<gf_size>(A);
	fwht<gf_size>(B);

	for (int i = 0; i < gf_size; i++)
		A[i] *= B[i];

	fwht<gf_size>(A);

	const float inv_q = 1.0f / gf_size;

	for (int i = 0; i < gf_size; i++)
	{
		const float val = A[i] * inv_q;
		const float sca = std::max(val, 1e-30f);
		const float llr = scale * (-fast_log(sca));
		dst->value[i]   = std::round( llr );
	}

	float min_val = dst->value[0];
	for (int i = 1; i < gf_size; i++)
		min_val = std::min(min_val, dst->value[i]);

	//
	// On normalise les LLRs PUIS ENSUITE on clamp (sinon baisse de perfos)
	//
	for (int i = 0; i < gf_size; i++)
		dst->value[i] = std::fmin(dst->value[i] - min_val, clamp);
}
//
//
//
//
//
