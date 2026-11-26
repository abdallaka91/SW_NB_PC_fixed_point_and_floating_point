#pragma once

#include <cstdint>
#include <cstring>

#if defined(__GNUC__) || defined(__clang__)
    #define SIMD_INLINE inline __attribute__((always_inline))
    #define SIMD_RESTRICT __restrict__
#else
    #define SIMD_INLINE inline
    #define SIMD_RESTRICT restrict
#endif

// ============================================================================
//  Floating-point exponent scaling normalization
//
//  Goal:
//      Avoid underflow during repeated probability multiplications.
//
//  Principle:
//      If max(v) becomes too small:
//
//          v *= 2^SHIFT
//          exponent_accumulator -= SHIFT
//
//      BUT WITHOUT FLOAT MULTIPLICATION.
//
//  We directly increment the IEEE754 exponent field.
//
//  This is:
//
//      - exact
//      - branch-light
//      - SIMD-friendly
//      - no reciprocal
//      - no division
//      - no float multiply
//
// ============================================================================

constexpr uint32_t FP32_EXP_MASK  = 0x7F800000u;
constexpr uint32_t FP32_MANT_MASK = 0x007FFFFFu;
constexpr uint32_t FP32_SIGN_MASK = 0x80000000u;

// ============================================================================
// Parameters
// ============================================================================

constexpr int NORMALIZE_THRESHOLD_EXP = 32;
constexpr int NORMALIZE_SHIFT         = 32;

// threshold ~= 2^-32
constexpr uint32_t THRESHOLD_BITS = (127 - NORMALIZE_THRESHOLD_EXP) << 23;

// exponent increment for x *= 2^32
constexpr uint32_t SCALE_EXP_BITS = NORMALIZE_SHIFT << 23;

// ============================================================================
// Scalar helper
// ============================================================================

SIMD_INLINE
float scale_pow2_scalar(float x) noexcept
{
    uint32_t bits;
    std::memcpy(&bits, &x, sizeof(bits));
    bits += SCALE_EXP_BITS;
    std::memcpy(&x, &bits, sizeof(x));
    return x;
}

// ============================================================================
// AVX2 normalize
// ============================================================================
#if defined(__AVX2__)

#include <immintrin.h>

template<int gf_size>
SIMD_INLINE
void normalize_freq( float* SIMD_RESTRICT values, int& exponent_accumulator) noexcept
{
    static_assert(gf_size % 8 == 0);

    constexpr int V = 8;

    // ------------------------------------------------------------------------
    // PASS 1 : find max exponent
    // ------------------------------------------------------------------------
    __m256 maxv = _mm256_loadu_ps(values);
    for (int i = V; i < gf_size; i += V) {
        __m256 v = _mm256_loadu_ps(values + i);
        maxv = _mm256_max_ps(maxv, v);
    }

    alignas(32) float tmp[8];
    _mm256_store_ps(tmp, maxv);

    float max_scalar = tmp[0];
    for (int i = 1; i < 8; i++)
        if (tmp[i] > max_scalar)
            max_scalar = tmp[i];

    // ------------------------------------------------------------------------
    // Check threshold
    // ------------------------------------------------------------------------

    uint32_t bits;
    std::memcpy(&bits, &max_scalar, sizeof(bits));

    if (bits >= THRESHOLD_BITS)
        return;

    exponent_accumulator -= NORMALIZE_SHIFT;

    // ------------------------------------------------------------------------
    // PASS 2 : exponent increment
    // ------------------------------------------------------------------------

    const __m256i EXP_ADD = _mm256_set1_epi32(SCALE_EXP_BITS);
    for (int i = 0; i < gf_size; i += V)
    {
        __m256 v   = _mm256_loadu_ps(values + i);
        __m256i vi = _mm256_castps_si256(v);
        vi = _mm256_add_epi32(vi, EXP_ADD);
        v  = _mm256_castsi256_ps(vi);
        _mm256_storeu_ps(values + i, v);
    }
}

// ============================================================================
// AVX512 normalize
// ============================================================================
#elif defined(__AVX512F__)

#include <immintrin.h>

template<int gf_size> SIMD_INLINE
void normalize_freq(  float* SIMD_RESTRICT values, int& exponent_accumulator) noexcept
{
    static_assert(gf_size % 16 == 0);
    constexpr int V = 16; __m512 maxv = _mm512_loadu_ps(values);
    for (int i = V; i < gf_size; i += V) {
        __m512 v = _mm512_loadu_ps(values + i);
        maxv     = _mm512_max_ps(maxv, v);
    }

    alignas(64) float tmp[16];
    _mm512_store_ps(tmp, maxv);

    float max_scalar = tmp[0];
    for (int i = 1; i < 16; i++)
        if (tmp[i] > max_scalar)
            max_scalar = tmp[i];

    uint32_t bits;
    std::memcpy(&bits, &max_scalar, sizeof(bits));

    if (bits >= THRESHOLD_BITS) return;

    exponent_accumulator -= NORMALIZE_SHIFT;

    const __m512i EXP_ADD = _mm512_set1_epi32(SCALE_EXP_BITS);

    for (int i = 0; i < gf_size; i += V)
    {
        __m512 v   = _mm512_loadu_ps(values + i);
        __m512i vi = _mm512_castps_si512(v);
        vi = _mm512_add_epi32(vi, EXP_ADD);
        v  = _mm512_castsi512_ps(vi);
        _mm512_storeu_ps(values + i, v);
    }
}
#endif

// ============================================================================
// NEON normalize
// ============================================================================

#if defined(__ARM_NEON)
#include <arm_neon.h>

template<int gf_size>
SIMD_INLINE
void normalize_freq(float* SIMD_RESTRICT values) noexcept
{
    static_assert(gf_size % 4 == 0);
    constexpr int V = 4;

    float32x4_t maxv = vld1q_f32(values);
    for (int i = V; i < gf_size; i += V) {
        float32x4_t v = vld1q_f32(values + i);
        maxv = vmaxq_f32(maxv, v);
    }

    alignas(16) float tmp[4];
    vst1q_f32(tmp, maxv);

    float max_scalar = tmp[0];

    for (int i = 1; i < 4; i++)
        if (tmp[i] > max_scalar)
            max_scalar = tmp[i];

    uint32_t bits;
    std::memcpy(&bits, &max_scalar, sizeof(bits));

    if (bits >= THRESHOLD_BITS) return;

    const uint32x4_t EXP_ADD = vdupq_n_u32(SCALE_EXP_BITS);
    for (int i = 0; i < gf_size; i += V)
    {
        float32x4_t v = vld1q_f32(values + i);
        uint32x4_t vi = vreinterpretq_u32_f32(v);
        vi = vaddq_u32(vi, EXP_ADD);
        v  = vreinterpretq_f32_u32(vi);
        vst1q_f32(values + i, v);
    }
}

#endif
