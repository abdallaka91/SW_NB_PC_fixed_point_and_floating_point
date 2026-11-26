#pragma once
#include "../decoder_minsum_fwht.hpp"
#include "../../../features/vec_min.hpp"
#include "../../../features/vec_sub_clamp.hpp"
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
void decoder_minsum_fwht<gf_size>::f_function(symbols_t*__restrict dst, symbols_t*__restrict src_a, symbols_t*__restrict src_b)
{
	const uint8_t* __restrict A = src_a->value;
	const uint8_t* __restrict B = src_b->value;
	      uint8_t* __restrict D = dst->value;

#if 0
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
#else
	alignas(32) float X[gf_size];
	alignas(32) float Y[gf_size];
	for (int i = 0; i < gf_size; i++) {
#if 0
		const float val_a = ((float)A[i] / scale);
		const float val_b = ((float)B[i] / scale);
		const float prb_a = std::exp(-val_a);
		const float prb_b = std::exp(-val_b);
		X[i] = prb_a;
		Y[i] = prb_b;
#else
		X[i] = t_exp[ A[i] ];
		Y[i] = t_exp[ B[i] ];
#endif
	}
	fwht<gf_size>(X);
	fwht<gf_size>(Y);

	for (int i = 0; i < gf_size; i++)
		X[i] *= Y[i];

	fwht<gf_size>(X);

	uint32_t Z[gf_size];
	const float inv_q = 1.0f / gf_size;
	for (int i = 0; i < gf_size; i++)
	{
		const float val = X[i] * inv_q;
#if 1
		const float sca = std::max(val, 1e-30f);
#else
		const float scaling = 65535.f;
		const float sca0    = std::round(scaling * val);
		const float sca1    = sca0 / scaling;
		const float sca  = std::max(sca1, 1e-40f);
#endif
		const float llr  = scale * (-std::log(sca));
		Z[i]             = std::round( llr );
	}
#endif
	//
	const int offset = vec_min<gf_size>( Z );
	for (int i = 0; i < gf_size; i++) {
		const int v = Z[i] - offset;
		D[i] = (v < clamp) ? v : clamp;
	}
}
//
//
//
//
//
