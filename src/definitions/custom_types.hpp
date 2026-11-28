#pragma once
//
//
#include "definitions/code.hpp"
#include "features/ap_fixed_tools.hpp"
#include "features/archi.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace I_type
{
	// IMPORTANT: For N=1024, some tested worst-case configurations lose decoding
	// performance at 10 bits. Empirically, 11 bits recovers the reference
	// performance in those cases and is the recommended "golden" minimum for
	// N=1024. Ten bits may still be sufficient for less demanding configurations.
	//constexpr int NBITS = 12;
	constexpr int   NBITS      = 10;
	constexpr float NBITS_FACT = 8192.f;

	enum class ProbabilityClipping
	{
		Disabled,
		ReplaceNonPositive
	};

	constexpr ProbabilityClipping PROBABILITY_CLIPPING = ProbabilityClipping::ReplaceNonPositive;
	constexpr int32_t PROBABILITY_CLIP_VALUE = 1;
}

template <int gf_size>
inline void clip_integer_probabilities(int32_t *values)
{
	if constexpr (I_type::PROBABILITY_CLIPPING == I_type::ProbabilityClipping::ReplaceNonPositive)
	{
		for (int i = 0; i < gf_size; ++i)
		{
			if (values[i] <= 0)
				values[i] = I_type::PROBABILITY_CLIP_VALUE;
		}
	}
}

// For generic NB polar decoders
template <uint32_t gf_size>
struct symbols_tagged
{
	float value[gf_size];
	bool is_freq;
};

template <uint32_t gf_size>
inline symbols_tagged<gf_size> convert_to_symbols_tagged(const float *values,
														 const bool is_freq)
{
	symbols_tagged<gf_size> result;
	result.is_freq = is_freq;
	for (int i = 0; i < (int) gf_size; i++)
	{
		result.value[i] = values[i];
	}
	return result;
}

template <uint32_t gf_size>
inline void convert_from_symbols_tagged(float *dst, const symbols_tagged<gf_size> &src)
{
	for (int i = 0; i < (int) gf_size; i++)
	{
		dst[i] = src.value[i];
	}
}

// For specialized NB polar decoders
template <int gf_size>
struct symbols_s
{
	float value[gf_size];
};

template <int gf_size>
inline symbols_s<gf_size> convert_to_symbols_s(const float *values)
{
	symbols_s<gf_size> result;
	for (int i = 0; i < (int) gf_size; i++)
	{
		result.value[i] = values[i];
	}
	return result;
}
//
//
template <int gf_size>
inline symbols_s<gf_size> convert_to_symbols_s_llr(const float *values)
{
	symbols_s<gf_size> result;
	float* __restrict L = result.value;

	const float eps = 1e-12f; // éviter log(0)

	for (uint32_t i = 0; i < gf_size; i++)
	{
		float p = values[i];
		p = (p < eps) ? eps : p;
		L[i] = -std::log(p);
	}

	// Normalisation (très important)
	float min_val = L[0];
	for (uint32_t i = 1; i < gf_size; i++)
		min_val = (L[i] < min_val) ? L[i] : min_val;

	for (uint32_t i = 0; i < gf_size; i++)
		L[i] -= min_val;

	return result;
}
//
//
template <int gf_size>
inline void convert_from_symbols_s(float *dst, const symbols_s<gf_size> &src)
{
	for (int i = 0; i < (int) gf_size; i++)
	{
		dst[i] = src.value[i];
	}
}
//
//
//
// For specialized NB polar decoders
//
//
//
template <int gf_size>
struct symbols_i
{
	int32_t value[gf_size];
	bool is_freq;
};
//
template <int gf_size>
struct symbols_u32
{
	uint32_t value[gf_size];
};
//
template <int gf_size>
struct symbols_u16
{
	uint16_t value[gf_size];
};
//
template <int gf_size>
struct symbols_u8
{
	uint8_t value[gf_size];
};
//
//
#if 0
#define NEW_QUANTIF 0
#define symbols_i_iscale 268435456
#define symbols_i_fscale 268435456.f
#define symbols_i_shift 28
#elif 0
#define NEW_QUANTIF 1
#define symbols_i_iscale (int64_t)65535
#define symbols_i_fscale 65535.f
#define symbols_i_shift 16
#elif 0
#define NEW_QUANTIF 1
#define symbols_i_iscale (int64_t)131071
#define symbols_i_fscale 131071.f
#define symbols_i_shift 17
#elif 1
#define NEW_QUANTIF 1
#define symbols_i_iscale (int64_t)262144
#define symbols_i_fscale 262144.f
#define symbols_i_shift 18
#else
#define NEW_QUANTIF 1
#define symbols_i_iscale (int64_t)1048576
#define symbols_i_fscale 1048576.f
#define symbols_i_shift 20
#endif
//
//
template <int gf_size>
inline void show(float *symb)
{
	for (int i = 0; i < (int) gf_size; i++)
	{
		if (i == 0)
			printf("%3d :", i);
		else if (i % 8 == 0)
			printf("\n%3d :", i);
		printf("%8.5f ", symb[i]);
	}
	printf("\n");
}

template <int gf_size>
inline void show_exp(float *symb)
{
	for (int i = 0; i < (int) gf_size; i++)
	{
		if (i == 0)
			printf("%3d :", i);
		else if (i % 8 == 0)
			printf("\n%3d :", i);
		printf("%8.5e ", symb[i]);
	}
	printf("\n");
}

template <int gf_size>
inline void show(int32_t *symb)
{
	for (int i = 0; i < (int) gf_size; i++)
	{
		if (i == 0)
			printf("%3d :", i);
		else if (i % 8 == 0)
			printf("\n%3d :", i);
		printf("%+12d ", symb[i]);
	}
	printf("\n");
}
template <int gf_size>
inline void show(int64_t *symb)
{
	for (int i = 0; i < (int) gf_size; i++)
	{
		if (i == 0)
			printf("%3d :", i);
		else if (i % 8 == 0)
			printf("\n%3d :", i);
		printf("%+12lld ", symb[i]);
	}
	printf("\n");
}
//
//
template <int gf_size>
inline bool is_null(int32_t *symb)
{
	int64_t sum = 0;
	for (int i = 0; i < (int) gf_size; i++)
	{
		sum += symb[i];
	}
	return (sum == 0);
}
//
//
template <int gf_size>
inline bool is_in_range(int32_t *symb)
{
	for (int i = 0; i < (int) gf_size; i++)
	{
		if (symb[i] > symbols_i_iscale)
			return false;
		if (symb[i] < -symbols_i_iscale)
			return false;
	}
	return true;
}
//
//
template <int gf_size>
inline symbols_i<gf_size> convert_to_symbols_i(const symbols_s<gf_size> symb)
{
	symbols_i<gf_size> result;
	for (int i = 0; i < (int) gf_size; i++)
	{
		const double v = symb.value[i];
		const int32_t w = (int32_t)round(v * symbols_i_fscale);
		result.value[i] = w;
#if 0
        printf("%3d : %8.6f = %d\n", i, symb.value[i], result.value[i]);
#endif
	}
	result.is_freq = false;
	return result;
}
//
//
template <int gf_size>
inline void convert_from_symbols_i(float *dst, const symbols_i<gf_size> &src)
{
	for (int i = 0; i < (int) gf_size; i++)
	{
		const double v = src.value[i];
		const float w = (float)(v / (double)symbols_i_fscale);
		dst[i] = w;
	}
}
//
//
template <int gf_size>
struct symbols_i32
{
	int32_t value[gf_size];
	bool is_freq;
};
//
//
template <int gf_size, int nbits = I_type::NBITS>
inline symbols_i32<gf_size> convert_to_symbols_i32(const symbols_s<gf_size> symb)
{
	static_assert(nbits >= 2 && nbits <= 16, "integer probability width must be in [2, 16]");

	symbols_i32<gf_size> result;
	float max1 = *std::max_element(symb.value, symb.value + gf_size);

	for (size_t i = 0; i < gf_size; ++i)
	{
		double normalized = static_cast<double>(symb.value[i]) / max1;
		double scaled = normalized * (0.999 * static_cast<double>(1u << 31));
		result.value[i] = static_cast<int32_t>(std::floor(scaled));
	}
	LZC_normalize<gf_size, nbits>(result.value);
	result.is_freq = false;
	return result;
}
//
//
struct scf_couple
{
	int idx;
	float p;
};

struct scf_data
{
	float v;
	int idx;
	scf_couple c1;
	scf_couple c2;
	scf_couple c3;
	scf_couple c4;
};
