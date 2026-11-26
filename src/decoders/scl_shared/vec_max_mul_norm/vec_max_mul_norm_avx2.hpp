#pragma once

#include <immintrin.h>
#include <cstddef>
#include <cstdint>
#include "../simd_hsum_avx2.hpp"

#if defined(__clang__)
#define SIMD_LOOP_OPTIM                         \
    _Pragma("clang loop vectorize(enable)")   \
    _Pragma("clang loop interleave(enable)") \
    _Pragma("clang loop unroll(full)")
#elif defined(__GNUC__)
#define SIMD_LOOP_OPTIM     \
    _Pragma("GCC ivdep")   \
    _Pragma("GCC unroll 64")
#else
#define SIMD_LOOP_OPTIM
#endif
//
//
//
//
//
#if defined(__GNUC__) || defined(__clang__)
#define SIMD_RESTRICT __restrict__
#else
#define SIMD_RESTRICT restrict
#endif
//
//
//
//
//
template<int gf_size> inline __attribute__((always_inline,target("avx2,fma")))
void vec_max_mul_norm(
    float* SIMD_RESTRICT out,
    const float* SIMD_RESTRICT x,
    const float* SIMD_RESTRICT y,
    const float threshold) noexcept
{
    constexpr int vec_count = gf_size >> 3;

    const __m256 vt = _mm256_set1_ps(threshold);

    __m256 vacc = _mm256_setzero_ps();

    SIMD_LOOP_OPTIM
    for (int i = 0; i < vec_count; ++i)
    {
        const __m256 vx = _mm256_loadu_ps(x + 8 * i);
        const __m256 vy = _mm256_loadu_ps(y + 8 * i);

        const __m256 mx = _mm256_max_ps(vx, vt);
        const __m256 my = _mm256_max_ps(vy, vt);

        const __m256 vr = _mm256_mul_ps(mx, my);

        vacc = _mm256_add_ps(vacc, vr);

        _mm256_storeu_ps(out + 8 * i, vr);
    }

    const float inv = 1.0f / hsum256_ps(vacc);

    const __m256 vinv = _mm256_set1_ps(inv);

    SIMD_LOOP_OPTIM
    for (int i = 0; i < vec_count; ++i)
    {
        __m256 v = _mm256_loadu_ps(out + 8 * i);
        v = _mm256_mul_ps(v, vinv);
        _mm256_storeu_ps(out + 8 * i, v);
    }
}
//
//
//
//
//
