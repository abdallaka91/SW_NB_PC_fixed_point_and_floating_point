/**
  Copyright (c) 2012-2015 "Bordeaux INP, Bertrand LE GAL"
  [http://legal.vvv.enseirb-matmeca.fr]

  This file is part of LDPC_C_Simulator.

  LDPC_C_Simulator is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/
#pragma once
#if defined(__ARM_NEON__) || defined(__ARM_NEON)
#include <arm_neon.h>
#include <cassert>
#include <cstdio>

// ---------------------------------------------------------------------------
// Primary template — triggers a static_assert for unsupported sizes.
// ---------------------------------------------------------------------------

template <uint16_t galois_size>
inline void fwht_neon(float* /*srcdst*/)
{
    static_assert(galois_size == 0,
        "fwht_neon<N>: unsupported galois_size. "
        "Supported values: 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096.");
}

// ---------------------------------------------------------------------------
// NEON utility helpers
// ---------------------------------------------------------------------------

// Load 8 floats (two consecutive float32x4 registers) from ptr.
inline float32x4x2_t neon_load8(const float* ptr)
{
    return { vld1q_f32(ptr), vld1q_f32(ptr + 4) };
}

// Store 8 floats to ptr.
inline void neon_store8(float* ptr, const float32x4x2_t a)
{
    vst1q_f32(ptr,     a.val[0]);
    vst1q_f32(ptr + 4, a.val[1]);
}

// Pairwise add of two float32x4x2 registers.
inline float32x4x2_t neon_add8(const float32x4x2_t a, const float32x4x2_t b)
{
    return { vaddq_f32(a.val[0], b.val[0]),
             vaddq_f32(a.val[1], b.val[1]) };
}

// Pairwise subtract of two float32x4x2 registers.
inline float32x4x2_t neon_sub8(const float32x4x2_t a, const float32x4x2_t b)
{
    return { vsubq_f32(a.val[0], b.val[0]),
             vsubq_f32(a.val[1], b.val[1]) };
}

// Butterfly: compute sum and difference of two float32x4x2 in one pass.
// Returns {a+b, a-b} without re-loading.
inline void neon_butterfly8(
    const float32x4x2_t a, const float32x4x2_t b,
    float32x4x2_t& out_sum, float32x4x2_t& out_diff)
{
    out_sum  = neon_add8(a, b);
    out_diff = neon_sub8(a, b);
}

// ---------------------------------------------------------------------------
// FWHT kernel for 8 elements (core building block)
// ---------------------------------------------------------------------------
// Takes two float32x4 (8 floats total), returns the 8-point WHT result.
// Uses sign-flip via XOR on the sign bit to avoid negation instructions.
// ---------------------------------------------------------------------------

inline float32x4x2_t fwht8_neon(const float32x4_t X0, const float32x4_t X1)
{
    // Sign masks: flip sign of elements 2 & 3 (m0), and elements 1 & 3 (m1)
    const uint32x4_t m0 = { 0x00000000, 0x00000000, 0x80000000, 0x80000000 };
    const uint32x4_t m1 = { 0x00000000, 0x80000000, 0x00000000, 0x80000000 };

    // --- Upper half (sum) ---
    const float32x4_t HH = vaddq_f32(X0, X1);
    const float32x4_t N0 = vextq_f32(HH, HH, 2);
    const float32x4_t N1 = vreinterpretq_f32_u32(veorq_u32(vreinterpretq_u32_f32(HH), m0));
    const float32x4_t N2 = vaddq_f32(N0, N1);
    const float32x4_t V0 = vreinterpretq_f32_u32(veorq_u32(vreinterpretq_u32_f32(N2), m1));
    const float32x4_t V1 = vrev64q_f32(N2);

    // --- Lower half (diff) ---
    const float32x4_t BB = vsubq_f32(X0, X1);
    const float32x4_t O0 = vextq_f32(BB, BB, 2);
    const float32x4_t O1 = vreinterpretq_f32_u32(veorq_u32(vreinterpretq_u32_f32(BB), m0));
    const float32x4_t O2 = vaddq_f32(O0, O1);
    const float32x4_t Q0 = vreinterpretq_f32_u32(veorq_u32(vreinterpretq_u32_f32(O2), m1));
    const float32x4_t Q1 = vrev64q_f32(O2);

    return { vaddq_f32(V0, V1), vaddq_f32(Q0, Q1) };
}

// ---------------------------------------------------------------------------
// FWHT-16 : operates on two float32x4x2 (= 16 floats), writes to y[0..15]
// ---------------------------------------------------------------------------

inline void fwht16_neon(const float32x4x2_t A, const float32x4x2_t B, float* y)
{
    float32x4x2_t sum, diff;
    neon_butterfly8(A, B, sum, diff);
    neon_store8(y,     fwht8_neon(sum.val[0],  sum.val[1]));
    neon_store8(y + 8, fwht8_neon(diff.val[0], diff.val[1]));
}

// ---------------------------------------------------------------------------
// FWHT-16 in-place (flat): loads from x, writes back to x
// ---------------------------------------------------------------------------

template <>
inline void fwht_neon<16>(float* x)
{
    const float32x4x2_t A = neon_load8(x);
    const float32x4x2_t B = neon_load8(x + 8);
    float32x4x2_t sum, diff;
    neon_butterfly8(A, B, sum, diff);
    neon_store8(x,     fwht8_neon(sum.val[0],  sum.val[1]));
    neon_store8(x + 8, fwht8_neon(diff.val[0], diff.val[1]));
}

// ---------------------------------------------------------------------------
// FWHT-8 in-place
// ---------------------------------------------------------------------------

template <>
inline void fwht_neon<8>(float* x)
{
    const float32x4x2_t C = fwht8_neon(vld1q_f32(x), vld1q_f32(x + 4));
    neon_store8(x, C);
}

// ---------------------------------------------------------------------------
// FWHT-32 : operates on four float32x4x2 (= 32 floats), writes to y[0..31]
// ---------------------------------------------------------------------------

inline void fwht32_neon(
    const float32x4x2_t X0, const float32x4x2_t X1,
    const float32x4x2_t X2, const float32x4x2_t X3,
    float* y)
{
    fwht16_neon(neon_add8(X0, X2), neon_add8(X1, X3), y);
    fwht16_neon(neon_sub8(X0, X2), neon_sub8(X1, X3), y + 16);
}

template <>
inline void fwht_neon<32>(float* x)
{
    const float32x4x2_t X0 = neon_load8(x);
    const float32x4x2_t X1 = neon_load8(x + 8);
    const float32x4x2_t X2 = neon_load8(x + 16);
    const float32x4x2_t X3 = neon_load8(x + 24);
    fwht32_neon(X0, X1, X2, X3, x);
}

// ---------------------------------------------------------------------------
// FWHT-64 : eight float32x4x2 → y[0..63]
// ---------------------------------------------------------------------------

inline void fwht64_neon(
    const float32x4x2_t X0, const float32x4x2_t X1,
    const float32x4x2_t X2, const float32x4x2_t X3,
    const float32x4x2_t X4, const float32x4x2_t X5,
    const float32x4x2_t X6, const float32x4x2_t X7,
    float* y)
{
    fwht32_neon(neon_add8(X0, X4), neon_add8(X1, X5), neon_add8(X2, X6), neon_add8(X3, X7), y);
    fwht32_neon(neon_sub8(X0, X4), neon_sub8(X1, X5), neon_sub8(X2, X6), neon_sub8(X3, X7), y + 32);
}

template <>
inline void fwht_neon<64>(float* x)
{
    const float32x4x2_t X0 = neon_load8(x);
    const float32x4x2_t X1 = neon_load8(x + 8);
    const float32x4x2_t X2 = neon_load8(x + 16);
    const float32x4x2_t X3 = neon_load8(x + 24);
    const float32x4x2_t X4 = neon_load8(x + 32);
    const float32x4x2_t X5 = neon_load8(x + 40);
    const float32x4x2_t X6 = neon_load8(x + 48);
    const float32x4x2_t X7 = neon_load8(x + 56);
    fwht64_neon(X0, X1, X2, X3, X4, X5, X6, X7, x);
}

// ---------------------------------------------------------------------------
// FWHT-128 : sixteen float32x4x2 → y[0..127]
// ---------------------------------------------------------------------------

inline void fwht128_neon(
    const float32x4x2_t X0,  const float32x4x2_t X1,
    const float32x4x2_t X2,  const float32x4x2_t X3,
    const float32x4x2_t X4,  const float32x4x2_t X5,
    const float32x4x2_t X6,  const float32x4x2_t X7,
    const float32x4x2_t X8,  const float32x4x2_t X9,
    const float32x4x2_t X10, const float32x4x2_t X11,
    const float32x4x2_t X12, const float32x4x2_t X13,
    const float32x4x2_t X14, const float32x4x2_t X15,
    float* y)
{
    fwht64_neon(
        neon_add8(X0,  X8),  neon_add8(X1,  X9),
        neon_add8(X2,  X10), neon_add8(X3,  X11),
        neon_add8(X4,  X12), neon_add8(X5,  X13),
        neon_add8(X6,  X14), neon_add8(X7,  X15),
        y);
    fwht64_neon(
        neon_sub8(X0,  X8),  neon_sub8(X1,  X9),
        neon_sub8(X2,  X10), neon_sub8(X3,  X11),
        neon_sub8(X4,  X12), neon_sub8(X5,  X13),
        neon_sub8(X6,  X14), neon_sub8(X7,  X15),
        y + 64);
}

template <>
inline void fwht_neon<128>(float* x)
{
    const float32x4x2_t X0  = neon_load8(x);
    const float32x4x2_t X1  = neon_load8(x + 8);
    const float32x4x2_t X2  = neon_load8(x + 16);
    const float32x4x2_t X3  = neon_load8(x + 24);
    const float32x4x2_t X4  = neon_load8(x + 32);
    const float32x4x2_t X5  = neon_load8(x + 40);
    const float32x4x2_t X6  = neon_load8(x + 48);
    const float32x4x2_t X7  = neon_load8(x + 56);
    const float32x4x2_t X8  = neon_load8(x + 64);
    const float32x4x2_t X9  = neon_load8(x + 72);
    const float32x4x2_t X10 = neon_load8(x + 80);
    const float32x4x2_t X11 = neon_load8(x + 88);
    const float32x4x2_t X12 = neon_load8(x + 96);
    const float32x4x2_t X13 = neon_load8(x + 104);
    const float32x4x2_t X14 = neon_load8(x + 112);
    const float32x4x2_t X15 = neon_load8(x + 120);
    fwht128_neon(X0, X1, X2, X3, X4, X5, X6, X7,
                 X8, X9, X10, X11, X12, X13, X14, X15, x);
}

// ---------------------------------------------------------------------------
// FWHT-256 in-place
// Bug fix: original fwht256_flat_neon loaded each 8-float chunk twice
// (once for sums, once for diffs). This version loads each chunk once,
// computes sum and diff simultaneously via neon_butterfly8, then recurses.
// ---------------------------------------------------------------------------

template <>
inline void fwht_neon<256>(float* x)
{
    // Load all 32 chunks of 8 floats once — no double-load
    const float32x4x2_t X0  = neon_load8(x);
    const float32x4x2_t X1  = neon_load8(x + 8);
    const float32x4x2_t X2  = neon_load8(x + 16);
    const float32x4x2_t X3  = neon_load8(x + 24);
    const float32x4x2_t X4  = neon_load8(x + 32);
    const float32x4x2_t X5  = neon_load8(x + 40);
    const float32x4x2_t X6  = neon_load8(x + 48);
    const float32x4x2_t X7  = neon_load8(x + 56);
    const float32x4x2_t X8  = neon_load8(x + 64);
    const float32x4x2_t X9  = neon_load8(x + 72);
    const float32x4x2_t X10 = neon_load8(x + 80);
    const float32x4x2_t X11 = neon_load8(x + 88);
    const float32x4x2_t X12 = neon_load8(x + 96);
    const float32x4x2_t X13 = neon_load8(x + 104);
    const float32x4x2_t X14 = neon_load8(x + 112);
    const float32x4x2_t X15 = neon_load8(x + 120);
    const float32x4x2_t X16 = neon_load8(x + 128);
    const float32x4x2_t X17 = neon_load8(x + 136);
    const float32x4x2_t X18 = neon_load8(x + 144);
    const float32x4x2_t X19 = neon_load8(x + 152);
    const float32x4x2_t X20 = neon_load8(x + 160);
    const float32x4x2_t X21 = neon_load8(x + 168);
    const float32x4x2_t X22 = neon_load8(x + 176);
    const float32x4x2_t X23 = neon_load8(x + 184);
    const float32x4x2_t X24 = neon_load8(x + 192);
    const float32x4x2_t X25 = neon_load8(x + 200);
    const float32x4x2_t X26 = neon_load8(x + 208);
    const float32x4x2_t X27 = neon_load8(x + 216);
    const float32x4x2_t X28 = neon_load8(x + 224);
    const float32x4x2_t X29 = neon_load8(x + 232);
    const float32x4x2_t X30 = neon_load8(x + 240);
    const float32x4x2_t X31 = neon_load8(x + 248);

    fwht128_neon(
        neon_add8(X0,  X16), neon_add8(X1,  X17),
        neon_add8(X2,  X18), neon_add8(X3,  X19),
        neon_add8(X4,  X20), neon_add8(X5,  X21),
        neon_add8(X6,  X22), neon_add8(X7,  X23),
        neon_add8(X8,  X24), neon_add8(X9,  X25),
        neon_add8(X10, X26), neon_add8(X11, X27),
        neon_add8(X12, X28), neon_add8(X13, X29),
        neon_add8(X14, X30), neon_add8(X15, X31),
        x);
    fwht128_neon(
        neon_sub8(X0,  X16), neon_sub8(X1,  X17),
        neon_sub8(X2,  X18), neon_sub8(X3,  X19),
        neon_sub8(X4,  X20), neon_sub8(X5,  X21),
        neon_sub8(X6,  X22), neon_sub8(X7,  X23),
        neon_sub8(X8,  X24), neon_sub8(X9,  X25),
        neon_sub8(X10, X26), neon_sub8(X11, X27),
        neon_sub8(X12, X28), neon_sub8(X13, X29),
        neon_sub8(X14, X30), neon_sub8(X15, X31),
        x + 128);
}

// ---------------------------------------------------------------------------
// FWHT-512, 1024, 2048, 4096 : butterfly first pass then two recursive calls
// The loop fuses add and sub to avoid re-loading data.
// ---------------------------------------------------------------------------

template <>
inline void fwht_neon<512>(float* x)
{
    constexpr int half = 256;
    constexpr int simd = sizeof(float32x4_t) / sizeof(float); // = 4
    for (int i = 0; i < half; i += simd)
    {
        const float32x4_t A = vld1q_f32(x + i);
        const float32x4_t B = vld1q_f32(x + i + half);
        vst1q_f32(x + i,        vaddq_f32(A, B));
        vst1q_f32(x + i + half, vsubq_f32(A, B));
    }
    fwht_neon<256>(x);
    fwht_neon<256>(x + half);
}

template <>
inline void fwht_neon<1024>(float* x)
{
    constexpr int half = 512;
    constexpr int simd = sizeof(float32x4_t) / sizeof(float);
    for (int i = 0; i < half; i += simd)
    {
        const float32x4_t A = vld1q_f32(x + i);
        const float32x4_t B = vld1q_f32(x + i + half);
        vst1q_f32(x + i,        vaddq_f32(A, B));
        vst1q_f32(x + i + half, vsubq_f32(A, B));
    }
    fwht_neon<512>(x);
    fwht_neon<512>(x + half);
}

template <>
inline void fwht_neon<2048>(float* x)
{
    constexpr int half = 1024;
    constexpr int simd = sizeof(float32x4_t) / sizeof(float);
    for (int i = 0; i < half; i += simd)
    {
        const float32x4_t A = vld1q_f32(x + i);
        const float32x4_t B = vld1q_f32(x + i + half);
        vst1q_f32(x + i,        vaddq_f32(A, B));
        vst1q_f32(x + i + half, vsubq_f32(A, B));
    }
    fwht_neon<1024>(x);
    fwht_neon<1024>(x + half);
}

template <>
inline void fwht_neon<4096>(float* x)
{
    constexpr int half = 2048;
    constexpr int simd = sizeof(float32x4_t) / sizeof(float);
    for (int i = 0; i < half; i += simd)
    {
        const float32x4_t A = vld1q_f32(x + i);
        const float32x4_t B = vld1q_f32(x + i + half);
        vst1q_f32(x + i,        vaddq_f32(A, B));
        vst1q_f32(x + i + half, vsubq_f32(A, B));
    }
    fwht_neon<2048>(x);
    fwht_neon<2048>(x + half);
}

#endif // __ARM_NEON
