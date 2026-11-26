#pragma once

#include <immintrin.h>
#include <cstddef>
#include <cstdint>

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
template<int gf_size>
inline __attribute__((always_inline,target("avx512f,fma")))
void vec_max_mul(
    float* SIMD_RESTRICT out,
    const float* SIMD_RESTRICT x,
    const float* SIMD_RESTRICT y,
    const float threshold) noexcept
{
    static_assert((gf_size & (gf_size - 1)) == 0);

    constexpr int vec_count = gf_size >> 4;

    const __m512 vt = _mm512_set1_ps(threshold);

    SIMD_LOOP_OPTIM
    for (int i = 0; i < vec_count; ++i)
    {
        const __m512 vx = _mm512_loadu_ps(x + 16 * i);
        const __m512 vy = _mm512_loadu_ps(y + 16 * i);

        const __m512 mx = _mm512_max_ps(vx, vt);
        const __m512 my = _mm512_max_ps(vy, vt);

        const __m512 vr = _mm512_mul_ps(mx, my);

        _mm512_storeu_ps(out + 16 * i, vr);
    }
}
//
//
//
//
//