//!
//!     Copyright (c) 2020-2023, Bertrand LE GAL
//!     All rights reserved.
//!
//!     Redistribution and use in source and binary forms, with or without
//!     modification, are not permitted with written authorization.
//!
//!
#pragma once
#if defined(__AVX512F__)

#include <immintrin.h>
#include <cstdint>

#if defined(__GNUC__) || defined(__clang__)
#define SIMD_ALWAYS_INLINE __attribute__((always_inline)) inline
#define SIMD_RESTRICT __restrict__
#else
#define SIMD_ALWAYS_INLINE inline
#define SIMD_RESTRICT restrict
#endif

// ============================================================================
// AVX2 HELPERS
// ============================================================================

SIMD_ALWAYS_INLINE
void avx2_argmax_step(
    const __m256 candidate_values,
    const __m256i candidate_indices,
    __m256& maxvalues,
    __m256i& maxindices) noexcept
{
    const __m256 mask =
        _mm256_cmp_ps(candidate_values, maxvalues, _CMP_GT_OQ);

    maxvalues =
        _mm256_blendv_ps(maxvalues, candidate_values, mask);

    maxindices =
        _mm256_castps_si256(
            _mm256_blendv_ps(
                _mm256_castsi256_ps(maxindices),
                _mm256_castsi256_ps(candidate_indices),
                mask));
}

SIMD_ALWAYS_INLINE
void avx2_argmax_step(
    const __m256i candidate_values,
    const __m256i candidate_indices,
    __m256i& maxvalues,
    __m256i& maxindices) noexcept
{
    const __m256i mask =
        _mm256_cmpgt_epi32(candidate_values, maxvalues);

    maxvalues =
        _mm256_blendv_epi8(maxvalues, candidate_values, mask);

    maxindices =
        _mm256_blendv_epi8(maxindices, candidate_indices, mask);
}

// ============================================================================
// AVX512 HELPERS
// ============================================================================

SIMD_ALWAYS_INLINE
void avx512_argmax_step(
    const __m512 candidate_values,
    const __m512i candidate_indices,
    __m512& maxvalues,
    __m512i& maxindices) noexcept
{
    const __mmask16 mask =
        _mm512_cmp_ps_mask(candidate_values, maxvalues, _CMP_GT_OQ);

    maxvalues =
        _mm512_mask_blend_ps(mask, maxvalues, candidate_values);

    maxindices =
        _mm512_mask_blend_epi32(mask, maxindices, candidate_indices);
}

SIMD_ALWAYS_INLINE
void avx512_argmax_step(
    const __m512i candidate_values,
    const __m512i candidate_indices,
    __m512i& maxvalues,
    __m512i& maxindices) noexcept
{
    const __mmask16 mask =
        _mm512_cmpgt_epi32_mask(candidate_values, maxvalues);

    maxvalues =
        _mm512_mask_blend_epi32(mask, maxvalues, candidate_values);

    maxindices =
        _mm512_mask_blend_epi32(mask, maxindices, candidate_indices);
}

// ============================================================================
// REDUCTIONS
// ============================================================================

SIMD_ALWAYS_INLINE
int reduce_float_avx2(
    const __m256 values,
    const __m256i indices) noexcept
{
    alignas(32) float vals[8];
    alignas(32) int32_t idx[8];

    _mm256_store_ps(vals, values);
    _mm256_store_si256((__m256i*)idx, indices);

    int best_idx = idx[0];
    float best_val = vals[0];

    for (int i = 1; i < 8; i++)
    {
        if (vals[i] > best_val)
        {
            best_val = vals[i];
            best_idx = idx[i];
        }
    }

    return best_idx;
}

SIMD_ALWAYS_INLINE
int reduce_float_avx512(
    const __m512 values,
    const __m512i indices) noexcept
{
    alignas(64) float vals[16];
    alignas(64) int32_t idx[16];

    _mm512_store_ps(vals, values);
    _mm512_store_epi32(idx, indices);

    int best_idx = idx[0];
    float best_val = vals[0];

    for (int i = 1; i < 16; i++)
    {
        if (vals[i] > best_val)
        {
            best_val = vals[i];
            best_idx = idx[i];
        }
    }

    return best_idx;
}

// ============================================================================
// AVX2 PATH
// GF < 64
// ============================================================================

template<int gf_size>
SIMD_ALWAYS_INLINE
int argmax(
    const float* SIMD_RESTRICT values) noexcept
requires (gf_size < 64)
{
    static_assert((gf_size % 8) == 0);

    constexpr int chunks = gf_size / 8;

    __m256i scan =
        _mm256_setr_epi32(0,1,2,3,4,5,6,7);

    __m256i maxidx = scan;

    __m256 maxval =
        _mm256_loadu_ps(values);

    const __m256i INC =
        _mm256_set1_epi32(8);

    for (int c = 1; c < chunks; c++)
    {
        scan =
            _mm256_add_epi32(scan, INC);

        avx2_argmax_step(
            _mm256_loadu_ps(values + c * 8),
            scan,
            maxval,
            maxidx);
    }

    return reduce_float_avx2(maxval, maxidx);
}

// ============================================================================
// AVX512 PATH
// GF >= 64
// ============================================================================

template<int gf_size>
SIMD_ALWAYS_INLINE
int argmax(
    const float* SIMD_RESTRICT values) noexcept
requires (gf_size >= 64)
{
    static_assert((gf_size % 16) == 0);

    constexpr int chunks = gf_size / 16;

    __m512i scan =
        _mm512_setr_epi32(
            0,1,2,3,4,5,6,7,
            8,9,10,11,12,13,14,15);

    __m512i maxidx = scan;

    __m512 maxval =
        _mm512_loadu_ps(values);

    const __m512i INC =
        _mm512_set1_epi32(16);

    for (int c = 1; c < chunks; c++)
    {
        scan =
            _mm512_add_epi32(scan, INC);

        avx512_argmax_step(
            _mm512_loadu_ps(values + c * 16),
            scan,
            maxval,
            maxidx);
    }

    return reduce_float_avx512(maxval, maxidx);
}
#endif