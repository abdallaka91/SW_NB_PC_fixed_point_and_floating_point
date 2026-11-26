#pragma once

#include <cstdint>
#include <cstring>

#if defined(__AVX512F__)
    #include <immintrin.h>
#elif defined(__AVX2__)
    #include <immintrin.h>
#endif

#if defined(__ARM_NEON)
    #include <arm_neon.h>
#endif

#if defined(__GNUC__) || defined(__clang__)
    #define SIMD_INLINE  inline __attribute__((always_inline))
    #define SIMD_RESTRICT __restrict__
#else
    #define SIMD_INLINE inline
    #define SIMD_RESTRICT restrict
#endif

// ============================================================================
//  EXPONENT-ONLY NORMALIZATION
//
//  Goal:
//      dst[i] = a[i] * b[i]
//
//      then:
//
//          if max(dst) < threshold:
//
//              dst *= 2^SHIFT
//
//      WITHOUT:
//
//          - reciprocal
//          - division
//          - extra memory pass
//          - scalar renormalization
//
//  Technique:
//
//      During multiply pass:
//          - compute product
//          - track SIMD max
//
//      After reduction:
//          - if normalization required:
//                directly increment exponent bits
//
//  This avoids:
//      - rereading memory
//      - extra reduction pass
//      - float multiplies
//
// ============================================================================

constexpr int NORMALIZE_THRESHOLD_EXP = 32;
constexpr int NORMALIZE_SHIFT         = 32;

constexpr uint32_t THRESHOLD_BITS =
    (127 - NORMALIZE_THRESHOLD_EXP) << 23;

constexpr uint32_t SCALE_EXP_BITS =
    NORMALIZE_SHIFT << 23;

// ============================================================================
// AVX2
// ============================================================================

#if defined(__AVX2__)

template<int gf_size>
SIMD_INLINE
void mul_normalize_exp_avx2(
    const float* SIMD_RESTRICT a,
    const float* SIMD_RESTRICT b,
    float* SIMD_RESTRICT dst,
    int& exponent_accumulator) noexcept
{
    static_assert(gf_size % 8 == 0);

    constexpr int V = 8;

    // ------------------------------------------------------------------------
    // Multiply + SIMD max reduction
    // ------------------------------------------------------------------------

    __m256 vmax =
        _mm256_setzero_ps();

#if defined(__clang__)
    #pragma clang loop unroll(full)
#elif defined(__GNUC__)
    #pragma GCC unroll 32
#endif
    for (int i = 0; i < gf_size; i += V)
    {
        const __m256 va =
            _mm256_loadu_ps(a + i);

        const __m256 vb =
            _mm256_loadu_ps(b + i);

        const __m256 vp =
            _mm256_mul_ps(va, vb);

        _mm256_storeu_ps(dst + i, vp);

        vmax =
            _mm256_max_ps(vmax, vp);
    }

    // ------------------------------------------------------------------------
    // Horizontal reduction
    // ------------------------------------------------------------------------

    alignas(32) float tmp[8];

    _mm256_store_ps(tmp, vmax);

    float max_scalar = tmp[0];

#pragma unroll
    for (int i = 1; i < 8; i++)
        if (tmp[i] > max_scalar)
            max_scalar = tmp[i];

    // ------------------------------------------------------------------------
    // Need normalization ?
    // ------------------------------------------------------------------------

    uint32_t bits;
    std::memcpy(&bits, &max_scalar, sizeof(bits));

    if (bits >= THRESHOLD_BITS)
        return;

    exponent_accumulator -= NORMALIZE_SHIFT;

    // ------------------------------------------------------------------------
    // Exponent increment pass
    // ------------------------------------------------------------------------

    const __m256i EXP_ADD =
        _mm256_set1_epi32(SCALE_EXP_BITS);

#if defined(__clang__)
    #pragma clang loop unroll(full)
#elif defined(__GNUC__)
    #pragma GCC unroll 32
#endif
    for (int i = 0; i < gf_size; i += V)
    {
        __m256 v =
            _mm256_loadu_ps(dst + i);

        __m256i vi =
            _mm256_castps_si256(v);

        vi =
            _mm256_add_epi32(vi, EXP_ADD);

        v =
            _mm256_castsi256_ps(vi);

        _mm256_storeu_ps(dst + i, v);
    }
}

#endif

// ============================================================================
// AVX512
// ============================================================================

#if defined(__AVX512F__)

template<int gf_size>
SIMD_INLINE
void mul_normalize_exp_avx512(
    const float* SIMD_RESTRICT a,
    const float* SIMD_RESTRICT b,
    float* SIMD_RESTRICT dst,
    int& exponent_accumulator) noexcept
{
    static_assert(gf_size % 16 == 0);

    constexpr int V = 16;

    __m512 vmax =
        _mm512_setzero_ps();

#if defined(__clang__)
    #pragma clang loop unroll(full)
#elif defined(__GNUC__)
    #pragma GCC unroll 64
#endif
    for (int i = 0; i < gf_size; i += V)
    {
        const __m512 va =
            _mm512_loadu_ps(a + i);

        const __m512 vb =
            _mm512_loadu_ps(b + i);

        const __m512 vp =
            _mm512_mul_ps(va, vb);

        _mm512_storeu_ps(dst + i, vp);

        vmax =
            _mm512_max_ps(vmax, vp);
    }

    alignas(64) float tmp[16];

    _mm512_store_ps(tmp, vmax);

    float max_scalar = tmp[0];

#pragma unroll
    for (int i = 1; i < 16; i++)
        if (tmp[i] > max_scalar)
            max_scalar = tmp[i];

    uint32_t bits;
    std::memcpy(&bits, &max_scalar, sizeof(bits));

    if (bits >= THRESHOLD_BITS)
        return;

    exponent_accumulator -= NORMALIZE_SHIFT;

    const __m512i EXP_ADD =
        _mm512_set1_epi32(SCALE_EXP_BITS);

#if defined(__clang__)
    #pragma clang loop unroll(full)
#elif defined(__GNUC__)
    #pragma GCC unroll 64
#endif
    for (int i = 0; i < gf_size; i += V)
    {
        __m512 v =
            _mm512_loadu_ps(dst + i);

        __m512i vi =
            _mm512_castps_si512(v);

        vi =
            _mm512_add_epi32(vi, EXP_ADD);

        v =
            _mm512_castsi512_ps(vi);

        _mm512_storeu_ps(dst + i, v);
    }
}

#endif

// ============================================================================
// NEON
// ============================================================================

#if defined(__ARM_NEON)

template<int gf_size>
SIMD_INLINE
void mul_normalize_exp_neon(
    const float* SIMD_RESTRICT a,
    const float* SIMD_RESTRICT b,
    float* SIMD_RESTRICT dst,
    int& exponent_accumulator) noexcept
{
    static_assert(gf_size % 4 == 0);

    constexpr int V = 4;

    float32x4_t vmax =
        vdupq_n_f32(0.0f);

#if defined(__clang__)
    #pragma unroll
#elif defined(__GNUC__)
    #pragma GCC unroll 32
#endif
    for (int i = 0; i < gf_size; i += V)
    {
        const float32x4_t va =
            vld1q_f32(a + i);

        const float32x4_t vb =
            vld1q_f32(b + i);

        const float32x4_t vp =
            vmulq_f32(va, vb);

        vst1q_f32(dst + i, vp);

        vmax =
            vmaxq_f32(vmax, vp);
    }

    alignas(16) float tmp[4];

    vst1q_f32(tmp, vmax);

    float max_scalar = tmp[0];

#pragma unroll
    for (int i = 1; i < 4; i++)
        if (tmp[i] > max_scalar)
            max_scalar = tmp[i];

    uint32_t bits;
    std::memcpy(&bits, &max_scalar, sizeof(bits));

    if (bits >= THRESHOLD_BITS)
        return;

    exponent_accumulator -= NORMALIZE_SHIFT;

    const uint32x4_t EXP_ADD =
        vdupq_n_u32(SCALE_EXP_BITS);

#if defined(__clang__)
    #pragma unroll
#elif defined(__GNUC__)
    #pragma GCC unroll 32
#endif
    for (int i = 0; i < gf_size; i += V)
    {
        float32x4_t v = vld1q_f32(dst + i);
        uint32x4_t vi = vreinterpretq_u32_f32(v);
        vi = vaddq_u32(vi, EXP_ADD);
        v = vreinterpretq_f32_u32(vi);
        vst1q_f32(dst + i, v);
    }
}

#endif