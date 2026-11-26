#pragma once
//
//
//
//
//
#include "floatx.hpp"
//
#define N_EXPO 8
#define N_MANT 23

template <uint32_t gf_size>
struct symbols_cf
{
	flx::floatx<N_EXPO, N_MANT> value[gf_size];
	bool is_freq;
};

template <uint32_t gf_size>
inline float is_issue(const flx::floatx<N_EXPO, N_MANT> *value)
{
	float maxv = 0.f;
	for (size_t i = 0; i < (int) gf_size; i++)
	{
		const float v = float(value[i]);
		maxv = std::fmaxf(maxv, std::fabs(v));
	}
	return maxv;
}

