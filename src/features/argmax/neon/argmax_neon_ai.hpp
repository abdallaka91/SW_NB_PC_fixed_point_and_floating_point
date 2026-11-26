//!
//!     Copyright (c) 2020-2023, Bertrand LE GAL
//!     All rights reserved.
//!
//!     Redistribution and use in source and binary forms, with or without
//!     modification, are not permitted with written authorization.
//!
//!
#pragma once
#if defined(__ARM_NEON__) || defined(__ARM_NEON)

#include <arm_neon.h>
#include <stdint.h>

#if defined(__clang__)

#define SIMD_UNROLL \
    _Pragma("clang loop unroll(full)") \
    _Pragma("clang loop vectorize(enable)") \
    _Pragma("clang loop interleave(enable)")

#elif defined(__GNUC__)

#define SIMD_UNROLL \
    _Pragma("GCC unroll 64") \
    _Pragma("GCC ivdep")

#else

#define SIMD_UNROLL

#endif

#if defined(__GNUC__) || defined(__clang__)
    #define SIMD_RESTRICT __restrict__
#else
    #define SIMD_RESTRICT restrict
#endif

///////////////////////////////////////////////////////////////////////////////////////////////////////////
//
// FLOAT VERSION
//
///////////////////////////////////////////////////////////////////////////////////////////////////////////

template <int length>
inline __attribute__((always_inline))
int argmax(const float* SIMD_RESTRICT values) noexcept
{
    static_assert(length >= 4);
    static_assert((length & 3) == 0);

    constexpr int step = 4;

    const int32x4_t increment =
    {
        step, step, step, step
    };

    int32x4_t indices =
    {
        0, 1, 2, 3
    };

    int32x4_t maxindices = indices;

    float32x4_t maxvalues =
        vld1q_f32(values);

    SIMD_UNROLL
    for (int i = step; i < length; i += step)
    {
        indices = vaddq_s32(indices, increment);

        const float32x4_t v =
            vld1q_f32(values + i);

        const uint32x4_t gt =
            vcgtq_f32(v, maxvalues);

        maxindices =
            vbslq_s32(gt, indices, maxindices);

        maxvalues =
            vmaxq_f32(v, maxvalues);
    }

    //
    // horizontal reduction
    //

    alignas(16) float vmax[4];
    alignas(16) int32_t imax[4];

    vst1q_f32(vmax, maxvalues);
    vst1q_s32(imax, maxindices);

    //
    // scalar tail reduction
    // intentionally branch-light
    //

    int best_idx   = imax[0];
    float best_val = vmax[0];

#define ARGMAX_REDUCE(IDX)          \
    if (vmax[IDX] > best_val)       \
    {                               \
        best_val = vmax[IDX];       \
        best_idx = imax[IDX];       \
    }

    ARGMAX_REDUCE(1)
    ARGMAX_REDUCE(2)
    ARGMAX_REDUCE(3)

#undef ARGMAX_REDUCE

    return best_idx;
}

///////////////////////////////////////////////////////////////////////////////////////////////////////////
//
// INT32 VERSION
//
///////////////////////////////////////////////////////////////////////////////////////////////////////////

template <int length>
inline __attribute__((always_inline))
int argmax(const int32_t* SIMD_RESTRICT values) noexcept
{
    static_assert(length >= 4);
    static_assert((length & 3) == 0);

    constexpr int step = 4;

    const int32x4_t increment =
    {
        step, step, step, step
    };

    int32x4_t indices =
    {
        0, 1, 2, 3
    };

    int32x4_t maxindices = indices;

    int32x4_t maxvalues =
        vld1q_s32(values);

    SIMD_UNROLL
    for (int i = step; i < length; i += step)
    {
        indices = vaddq_s32(indices, increment);

        const int32x4_t v =
            vld1q_s32(values + i);

        const uint32x4_t gt =
            vcgtq_s32(v, maxvalues);

        maxindices =
            vbslq_s32(gt, indices, maxindices);

        maxvalues =
            vbslq_s32(gt, v, maxvalues);
    }

    //
    // horizontal reduction
    //

    alignas(16) int32_t vmax[4];
    alignas(16) int32_t imax[4];

    vst1q_s32(vmax, maxvalues);
    vst1q_s32(imax, maxindices);

    int32_t best_idx = imax[0];
    int32_t best_val = vmax[0];

#define ARGMAX_REDUCE(IDX)          \
    if (vmax[IDX] > best_val)       \
    {                               \
        best_val = vmax[IDX];       \
        best_idx = imax[IDX];       \
    }

    ARGMAX_REDUCE(1)
    ARGMAX_REDUCE(2)
    ARGMAX_REDUCE(3)

#undef ARGMAX_REDUCE

    return best_idx;
}

///////////////////////////////////////////////////////////////////////////////////////////////////////////
//
// OPTIONAL SPECIALIZED VERSION
// lower latency for very small fixed sizes
//
///////////////////////////////////////////////////////////////////////////////////////////////////////////

template <>
inline __attribute__((always_inline))
int argmax<4>(const float* SIMD_RESTRICT values) noexcept
{
    alignas(16) float v[4];

    vst1q_f32(v, vld1q_f32(values));

    int idx = 0;

    if (v[1] > v[idx]) idx = 1;
    if (v[2] > v[idx]) idx = 2;
    if (v[3] > v[idx]) idx = 3;

    return idx;
}

template <>
inline __attribute__((always_inline))
int argmax<4>(const int32_t* SIMD_RESTRICT values) noexcept
{
    alignas(16) int32_t v[4];

    vst1q_s32(v, vld1q_s32(values));

    int idx = 0;

    if (v[1] > v[idx]) idx = 1;
    if (v[2] > v[idx]) idx = 2;
    if (v[3] > v[idx]) idx = 3;

    return idx;
}