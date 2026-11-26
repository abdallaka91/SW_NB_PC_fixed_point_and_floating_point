//
// Created by legal on 23/07/2025.
//
#pragma once

#if defined(__ARM_NEON__) || defined(__ARM_NEON)
	#include "./neon/argmax_neon.hpp"
	//#include "./neon/argmax_neon_ai.hpp"
#elif defined(__AVX512F__)
	#include "./avx512/argmax_avx512_ai.hpp"
#elif defined(__AVX2__)
	#include "./avx2/argmax_avx2.hpp"
	//#include "./avx2/argmax_avx2_ai.hpp"
#else
	#error "Oups on ne devrait pas être ici !"
	//#include "argmax_c.hpp"
#endif

template <int gf_size>
inline int argmax2(float *arr, const int argmax1)
{
	const float keep = arr[argmax1];
	arr[argmax1] = 0.f;
	const int arg2 = argmax<gf_size>(arr);
	arr[argmax1] = keep;
	return arg2;
}

template <int gf_size>
int argmin(const float *value)
{
	int min_index   = 0;
	float min_value = value[0];
	for (int i = 1; i < gf_size; i++)
	{
		if (value[i] < min_value)
		{
			min_value = value[i];
			min_index = i;
		}
	}
	return min_index;
}

template <int gf_size>
int argmin(const uint32_t* value)
{
	int min_index   = 0;
	uint32_t min_value = value[0];
	for (int i = 1; i < gf_size; i++)
	{
		if (value[i] < min_value)
		{
			min_value = value[i];
			min_index = i;
		}
	}
	return min_index;
}

template <int gf_size>
int argmin(const uint16_t* value)
{
	int min_index   = 0;
	uint16_t min_value = value[0];
	for (int i = 1; i < gf_size; i++)
	{
		if (value[i] < min_value)
		{
			min_value = value[i];
			min_index = i;
		}
	}
	return min_index;
}

template <int gf_size>
int argmin(const uint8_t* value)
{
	int min_index   = 0;
	uint8_t min_value = value[0];
	for (int i = 1; i < gf_size; i++)
	{
		if (value[i] < min_value)
		{
			min_value = value[i];
			min_index = i;
		}
	}
	return min_index;
}
