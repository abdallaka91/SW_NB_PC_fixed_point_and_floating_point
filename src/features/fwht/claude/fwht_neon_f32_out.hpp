/**
  Copyright (c) 2012-2015 "Bordeaux INP, Bertrand LE GAL"
  [http://legal.vvv.enseirb-matmeca.fr]

  Out-of-place variant of fwht_neon.
  Signature: fwht_neon_out<N>(float* dst, const float* src)
  - src is never modified
  - dst receives the WHT result
  - dst and src must not alias
*/
#pragma once
#if defined(__ARM_NEON__) || defined(__ARM_NEON)
#include <arm_neon.h>

// ---------------------------------------------------------------------------
// Re-use the same NEON helpers and kernels as the in-place version.
// We only need to include the helper file; the kernels (fwht8_neon,
// fwht16_neon, fwht32_neon, fwht64_neon, fwht128_neon) operate purely
// on registers and write to an explicit float* output pointer — they are
// already naturally out-of-place internally.  The in-place specialisations
// (fwht_neon<N>) simply pass x as both source and destination; here we
// load from src and write to dst instead.
// ---------------------------------------------------------------------------
#include "fwht_neon_f32.hpp"

// ---------------------------------------------------------------------------
// Primary template — static_assert for unsupported sizes
// ---------------------------------------------------------------------------
template <uint16_t galois_size>
inline void fwht_neon_out(float* /*dst*/, const float* /*src*/)
{
    static_assert(galois_size == 0,
        "fwht_neon_out<N>: unsupported galois_size. "
        "Supported values: 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096.");
}

// ---------------------------------------------------------------------------
// FWHT-8 out-of-place
// Load from src, compute kernel entirely in registers, store to dst.
// ---------------------------------------------------------------------------
template <>
inline void fwht_neon_out<8>(float* dst, const float* src)
{
    const float32x4x2_t C = fwht8_neon(vld1q_f32(src), vld1q_f32(src + 4));
    neon_store8(dst, C);
}

// ---------------------------------------------------------------------------
// FWHT-16 out-of-place
// ---------------------------------------------------------------------------
template <>
inline void fwht_neon_out<16>(float* dst, const float* src)
{
    const float32x4x2_t A = neon_load8(src);
    const float32x4x2_t B = neon_load8(src + 8);
    float32x4x2_t sum, diff;
    neon_butterfly8(A, B, sum, diff);
    neon_store8(dst,     fwht8_neon(sum.val[0],  sum.val[1]));
    neon_store8(dst + 8, fwht8_neon(diff.val[0], diff.val[1]));
}

// ---------------------------------------------------------------------------
// FWHT-32 out-of-place
// ---------------------------------------------------------------------------
template <>
inline void fwht_neon_out<32>(float* dst, const float* src)
{
    const float32x4x2_t X0 = neon_load8(src);
    const float32x4x2_t X1 = neon_load8(src + 8);
    const float32x4x2_t X2 = neon_load8(src + 16);
    const float32x4x2_t X3 = neon_load8(src + 24);
    fwht32_neon(X0, X1, X2, X3, dst);
}

// ---------------------------------------------------------------------------
// FWHT-64 out-of-place
// ---------------------------------------------------------------------------
template <>
inline void fwht_neon_out<64>(float* dst, const float* src)
{
    const float32x4x2_t X0 = neon_load8(src);
    const float32x4x2_t X1 = neon_load8(src + 8);
    const float32x4x2_t X2 = neon_load8(src + 16);
    const float32x4x2_t X3 = neon_load8(src + 24);
    const float32x4x2_t X4 = neon_load8(src + 32);
    const float32x4x2_t X5 = neon_load8(src + 40);
    const float32x4x2_t X6 = neon_load8(src + 48);
    const float32x4x2_t X7 = neon_load8(src + 56);
    fwht64_neon(X0, X1, X2, X3, X4, X5, X6, X7, dst);
}

// ---------------------------------------------------------------------------
// FWHT-128 out-of-place
// ---------------------------------------------------------------------------
template <>
inline void fwht_neon_out<128>(float* dst, const float* src)
{
    const float32x4x2_t X0  = neon_load8(src);
    const float32x4x2_t X1  = neon_load8(src + 8);
    const float32x4x2_t X2  = neon_load8(src + 16);
    const float32x4x2_t X3  = neon_load8(src + 24);
    const float32x4x2_t X4  = neon_load8(src + 32);
    const float32x4x2_t X5  = neon_load8(src + 40);
    const float32x4x2_t X6  = neon_load8(src + 48);
    const float32x4x2_t X7  = neon_load8(src + 56);
    const float32x4x2_t X8  = neon_load8(src + 64);
    const float32x4x2_t X9  = neon_load8(src + 72);
    const float32x4x2_t X10 = neon_load8(src + 80);
    const float32x4x2_t X11 = neon_load8(src + 88);
    const float32x4x2_t X12 = neon_load8(src + 96);
    const float32x4x2_t X13 = neon_load8(src + 104);
    const float32x4x2_t X14 = neon_load8(src + 112);
    const float32x4x2_t X15 = neon_load8(src + 120);
    fwht128_neon(X0, X1, X2, X3, X4, X5, X6, X7,
                 X8, X9, X10, X11, X12, X13, X14, X15, dst);
}

// ---------------------------------------------------------------------------
// FWHT-256 out-of-place
// Loads each 8-float chunk once from src, writes two 128-float halves to dst.
// ---------------------------------------------------------------------------
template <>
inline void fwht_neon_out<256>(float* dst, const float* src)
{
    const float32x4x2_t X0  = neon_load8(src);
    const float32x4x2_t X1  = neon_load8(src + 8);
    const float32x4x2_t X2  = neon_load8(src + 16);
    const float32x4x2_t X3  = neon_load8(src + 24);
    const float32x4x2_t X4  = neon_load8(src + 32);
    const float32x4x2_t X5  = neon_load8(src + 40);
    const float32x4x2_t X6  = neon_load8(src + 48);
    const float32x4x2_t X7  = neon_load8(src + 56);
    const float32x4x2_t X8  = neon_load8(src + 64);
    const float32x4x2_t X9  = neon_load8(src + 72);
    const float32x4x2_t X10 = neon_load8(src + 80);
    const float32x4x2_t X11 = neon_load8(src + 88);
    const float32x4x2_t X12 = neon_load8(src + 96);
    const float32x4x2_t X13 = neon_load8(src + 104);
    const float32x4x2_t X14 = neon_load8(src + 112);
    const float32x4x2_t X15 = neon_load8(src + 120);
    const float32x4x2_t X16 = neon_load8(src + 128);
    const float32x4x2_t X17 = neon_load8(src + 136);
    const float32x4x2_t X18 = neon_load8(src + 144);
    const float32x4x2_t X19 = neon_load8(src + 152);
    const float32x4x2_t X20 = neon_load8(src + 160);
    const float32x4x2_t X21 = neon_load8(src + 168);
    const float32x4x2_t X22 = neon_load8(src + 176);
    const float32x4x2_t X23 = neon_load8(src + 184);
    const float32x4x2_t X24 = neon_load8(src + 192);
    const float32x4x2_t X25 = neon_load8(src + 200);
    const float32x4x2_t X26 = neon_load8(src + 208);
    const float32x4x2_t X27 = neon_load8(src + 216);
    const float32x4x2_t X28 = neon_load8(src + 224);
    const float32x4x2_t X29 = neon_load8(src + 232);
    const float32x4x2_t X30 = neon_load8(src + 240);
    const float32x4x2_t X31 = neon_load8(src + 248);

    fwht128_neon(
        neon_add8(X0,  X16), neon_add8(X1,  X17),
        neon_add8(X2,  X18), neon_add8(X3,  X19),
        neon_add8(X4,  X20), neon_add8(X5,  X21),
        neon_add8(X6,  X22), neon_add8(X7,  X23),
        neon_add8(X8,  X24), neon_add8(X9,  X25),
        neon_add8(X10, X26), neon_add8(X11, X27),
        neon_add8(X12, X28), neon_add8(X13, X29),
        neon_add8(X14, X30), neon_add8(X15, X31),
        dst);
    fwht128_neon(
        neon_sub8(X0,  X16), neon_sub8(X1,  X17),
        neon_sub8(X2,  X18), neon_sub8(X3,  X19),
        neon_sub8(X4,  X20), neon_sub8(X5,  X21),
        neon_sub8(X6,  X22), neon_sub8(X7,  X23),
        neon_sub8(X8,  X24), neon_sub8(X9,  X25),
        neon_sub8(X10, X26), neon_sub8(X11, X27),
        neon_sub8(X12, X28), neon_sub8(X13, X29),
        neon_sub8(X14, X30), neon_sub8(X15, X31),
        dst + 128);
}

// ---------------------------------------------------------------------------
// FWHT-512, 1024, 2048, 4096 out-of-place
//
// Stratégie identique à la version in-place :
//   1. Premier passage butterfly : dst[i] = src[i] + src[i+half]
//                                  dst[i+half] = src[i] - src[i+half]
//   2. Deux appels récursifs in-place sur les deux moitiés de dst.
//
// On charge src une seule fois, on écrit dans dst, puis on travaille
// entièrement sur dst — ce qui évite tout accès ultérieur à src.
// ---------------------------------------------------------------------------
template <>
inline void fwht_neon_out<512>(float* dst, const float* src)
{
    constexpr int half = 256;
    constexpr int simd = 4; // float32x4_t = 4 floats
    for (int i = 0; i < half; i += simd)
    {
        const float32x4_t A = vld1q_f32(src + i);
        const float32x4_t B = vld1q_f32(src + i + half);
        vst1q_f32(dst + i,        vaddq_f32(A, B));
        vst1q_f32(dst + i + half, vsubq_f32(A, B));
    }
    // Les deux moitiés sont maintenant dans dst : traitement in-place
    fwht_neon<256>(dst);
    fwht_neon<256>(dst + half);
}

template <>
inline void fwht_neon_out<1024>(float* dst, const float* src)
{
    constexpr int half = 512;
    constexpr int simd = 4;
    for (int i = 0; i < half; i += simd)
    {
        const float32x4_t A = vld1q_f32(src + i);
        const float32x4_t B = vld1q_f32(src + i + half);
        vst1q_f32(dst + i,        vaddq_f32(A, B));
        vst1q_f32(dst + i + half, vsubq_f32(A, B));
    }
    fwht_neon<512>(dst);
    fwht_neon<512>(dst + half);
}

template <>
inline void fwht_neon_out<2048>(float* dst, const float* src)
{
    constexpr int half = 1024;
    constexpr int simd = 4;
    for (int i = 0; i < half; i += simd)
    {
        const float32x4_t A = vld1q_f32(src + i);
        const float32x4_t B = vld1q_f32(src + i + half);
        vst1q_f32(dst + i,        vaddq_f32(A, B));
        vst1q_f32(dst + i + half, vsubq_f32(A, B));
    }
    fwht_neon<1024>(dst);
    fwht_neon<1024>(dst + half);
}

template <>
inline void fwht_neon_out<4096>(float* dst, const float* src)
{
    constexpr int half = 2048;
    constexpr int simd = 4;
    for (int i = 0; i < half; i += simd)
    {
        const float32x4_t A = vld1q_f32(src + i);
        const float32x4_t B = vld1q_f32(src + i + half);
        vst1q_f32(dst + i,        vaddq_f32(A, B));
        vst1q_f32(dst + i + half, vsubq_f32(A, B));
    }
    fwht_neon<2048>(dst);
    fwht_neon<2048>(dst + half);
}

#endif // __ARM_NEON