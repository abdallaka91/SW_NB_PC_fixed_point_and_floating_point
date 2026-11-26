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
void vec_max_mul_norm(
    float* SIMD_RESTRICT out,
    const float* SIMD_RESTRICT x,
    const float* SIMD_RESTRICT y,
    const float threshold) noexcept
{
    static_assert((gf_size & (gf_size - 1)) == 0);

    constexpr int vec_count = gf_size >> 2;

    const float32x4_t vt = vdupq_n_f32(threshold);

    float32x4_t vacc = vdupq_n_f32(0.0f);

    SIMD_LOOP_OPTIM
    for (int i = 0; i < vec_count; ++i)
    {
        const float32x4_t vx = vld1q_f32(x + 4 * i);
        const float32x4_t vy = vld1q_f32(y + 4 * i);

        const float32x4_t mx = vmaxq_f32(vx, vt);
        const float32x4_t my = vmaxq_f32(vy, vt);

        const float32x4_t vr = vmulq_f32(mx, my);

        vacc = vaddq_f32(vacc, vr);

        vst1q_f32(out + 4 * i, vr);
    }

    const float sum = vaddvq_f32(vacc);
    const float32x4_t vinv = vdupq_n_f32(1.0f / sum);

    SIMD_LOOP_OPTIM
    for (int i = 0; i < vec_count; ++i)
    {
        float32x4_t v = vld1q_f32(out + 4 * i);
        v = vmulq_f32(v, vinv);
        vst1q_f32(out + 4 * i, v);
    }
}
//
//
//
//
//