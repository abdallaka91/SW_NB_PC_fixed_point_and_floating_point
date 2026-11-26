#pragma once

#include <arm_neon.h>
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
inline __attribute__((always_inline))
void vec_max_mul(
    float* SIMD_RESTRICT out,
    const float* SIMD_RESTRICT x,
    const float* SIMD_RESTRICT y,
    const float threshold) noexcept
{
    static_assert((gf_size & (gf_size - 1)) == 0);
    static_assert(gf_size >= 8);
    static_assert(gf_size <= 2048);

    constexpr int vec_count = gf_size >> 2;

    const float32x4_t vt = vdupq_n_f32(threshold);

    SIMD_LOOP_OPTIM
    for (int i = 0; i < vec_count; ++i)
    {
        const float32x4_t vx = vld1q_f32(x + 4 * i);
        const float32x4_t vy = vld1q_f32(y + 4 * i);

        const float32x4_t mx = vmaxq_f32(vx, vt);
        const float32x4_t my = vmaxq_f32(vy, vt);

        const float32x4_t vr = vmulq_f32(mx, my);

        vst1q_f32(out + 4 * i, vr);
    }
}
//
//
//
//
//
