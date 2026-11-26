//!
//!     Copyright (c) 2020-2023, Bertrand LE GAL
//!     All rights reserved.
//!
//!     Redistribution and use in source and binary forms, with or without
//!     modification, are not permitted with written authorization.
//!
//!
#pragma once
#ifdef __AVX2__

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
// SSE4.1 STEP (4 floats)
// ============================================================================

SIMD_ALWAYS_INLINE
void sse_argmax_step(
    const __m128 v,
    const __m128i idx,
    __m128& maxv,
    __m128i& maxidx) noexcept
{
    const __m128 mask =
        _mm_cmpgt_ps(v, maxv);

    maxv =
        _mm_blendv_ps(maxv, v, mask);

    maxidx =
        _mm_castps_si128(
            _mm_blendv_ps(
                _mm_castsi128_ps(maxidx),
                _mm_castsi128_ps(idx),
                mask));
}

// ============================================================================
// SSE4 REDUCTION
// ============================================================================

SIMD_ALWAYS_INLINE
int reduce_sse(const __m128 v, const __m128i idx) noexcept
{
    alignas(16) float vals[4];
    alignas(16) int32_t ids[4];

    _mm_store_ps(vals, v);
    _mm_store_si128((__m128i*)ids, idx);

    int best_i = ids[0];
    float best_v = vals[0];

    for (int i = 1; i < 4; i++)
    {
        if (vals[i] > best_v)
        {
            best_v = vals[i];
            best_i = ids[i];
        }
    }
    return best_i;
}

// ============================================================================
// AVX2 STEP (8 floats)
// ============================================================================

SIMD_ALWAYS_INLINE
void avx2_argmax_step(
    const __m256 v,
    const __m256i idx,
    __m256& maxv,
    __m256i& maxidx) noexcept
{
    const __m256 mask =
        _mm256_cmp_ps(v, maxv, _CMP_GT_OQ);

    maxv =
        _mm256_blendv_ps(maxv, v, mask);

    maxidx =
        _mm256_castps_si256(
            _mm256_blendv_ps(
                _mm256_castsi256_ps(maxidx),
                _mm256_castsi256_ps(idx),
                mask));
}

// ============================================================================
// AVX2 REDUCTION
// ============================================================================

SIMD_ALWAYS_INLINE
int reduce_avx2(const __m256 v, const __m256i idx) noexcept
{
    alignas(32) float vals[8];
    alignas(32) int32_t ids[8];

    _mm256_store_ps(vals, v);
    _mm256_store_si256((__m256i*)ids, idx);

    int best_i = ids[0];
    float best_v = vals[0];

    for (int i = 1; i < 8; i++)
    {
        if (vals[i] > best_v)
        {
            best_v = vals[i];
            best_i = ids[i];
        }
    }
    return best_i;
}

// ============================================================================
// SSE PATH (GF <= 16)
// ============================================================================

template<int gf_size>
SIMD_ALWAYS_INLINE
int argmax(const float* SIMD_RESTRICT v) noexcept
requires (gf_size <= 16)
{
    static_assert(gf_size % 4 == 0);

    constexpr int chunks = gf_size / 4;

    __m128i idx =
        _mm_setr_epi32(0,1,2,3);

    __m128 maxv =
        _mm_loadu_ps(v);

    for (int c = 1; c < chunks; c++)
    {
        __m128i idx_c =
            _mm_add_epi32(idx, _mm_set1_epi32(c * 4));

        sse_argmax_step(
            _mm_loadu_ps(v + c * 4),
            idx_c,
            maxv,
            idx);
    }

    return reduce_sse(maxv, idx);
}

// ============================================================================
// AVX2 PATH (16 < GF < 64)
// ============================================================================

template<int gf_size>
SIMD_ALWAYS_INLINE
int argmax(const float* SIMD_RESTRICT v) noexcept
requires (gf_size > 16)
{
    static_assert(gf_size % 8 == 0);

    constexpr int chunks = gf_size / 8;

    __m256i idx =
        _mm256_setr_epi32(0,1,2,3,4,5,6,7);

    __m256 maxv =
        _mm256_loadu_ps(v);

    for (int c = 1; c < chunks; c++)
    {
        __m256i idx_c =
            _mm256_add_epi32(idx, _mm256_set1_epi32(c * 8));

        avx2_argmax_step(
            _mm256_loadu_ps(v + c * 8),
            idx_c,
            maxv,
            idx);
    }

    return reduce_avx2(maxv, idx);
}

#endif