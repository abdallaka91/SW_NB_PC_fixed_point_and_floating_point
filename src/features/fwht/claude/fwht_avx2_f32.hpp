/**
  Copyright (c) 2012-2015 "Bordeaux INP, Bertrand LE GAL"

  AVX2 SIMD — WHT in-place sur float.
  Signature: fwht_avx2_f32<N>(float* srcdst)

  Registre de base : __m256 (8 floats).
  Le kernel fwht8 tient en un seul registre AVX2.

  Permutations :
  - _mm256_permutevar8x32_ps  : shuffle intra-registre arbitraire (vpermd+vpermps)
  - _mm256_permute2f128_ps    : swap/rotation des deux lanes 128 bits
  Pour float, la négation sélective utilise _mm256_xor_ps avec masque
  de signe 0x80000000 (valide IEEE 754 — flip du bit de signe = -x exact).
*/
#pragma once
#ifdef __AVX2__
#include <immintrin.h>
#include <cstdint>

// ---------------------------------------------------------------------------
// Primary template
// ---------------------------------------------------------------------------
template <uint16_t galois_size>
inline void fwht_avx2_f32(float* /*srcdst*/)
{
    static_assert(galois_size == 0,
        "fwht_avx2_f32<N>: unsupported galois_size. "
        "Supported: 8,16,32,64,128,256,512,1024,2048,4096.");
}

// ---------------------------------------------------------------------------
// Helpers AVX2 float
// ---------------------------------------------------------------------------

// Charge 8 floats depuis ptr
inline __m256 avx2_load8_f32(const float* ptr)
{
    return _mm256_loadu_ps(ptr);
}

// Stocke 8 floats dans ptr
inline void avx2_store8_f32(float* ptr, const __m256 v)
{
    _mm256_storeu_ps(ptr, v);
}

// Butterfly : retourne {a+b, a-b} en deux registres
inline void avx2_butterfly_f32(
    const __m256 a, const __m256 b,
    __m256& sum, __m256& diff)
{
    sum  = _mm256_add_ps(a, b);
    diff = _mm256_sub_ps(a, b);
}

// ---------------------------------------------------------------------------
// Kernel WHT-8 AVX2 float — un seul registre __m256
//
// Implémente le papillon WHT-8 :
//   [x0,x1,x2,x3,x4,x5,x6,x7] -> WHT-8
//
// Structure :
//   Stage 1 : butterfly paires adjacentes (stride 1)
//   Stage 2 : butterfly stride 2
//   Stage 3 : butterfly stride 4
//
// Toutes les permutations sont faites via _mm256_permutevar8x32_ps
// (shuffle intra-registre 8x32) ou _mm256_permute2f128_ps (swap lanes).
// La négation sélective float utilise XOR sur le bit de signe (valide IEEE 754).
// ---------------------------------------------------------------------------
inline __m256 fwht8_avx2_f32(const __m256 x)
{
    // Masques de signe pour les négations sélectives
    // m_odd : flip signe des éléments impairs (1,3,5,7)
    const __m256i m_odd  = _mm256_set_epi32(
        (int)0x80000000u, 0, (int)0x80000000u, 0,
        (int)0x80000000u, 0, (int)0x80000000u, 0);
    // m_hi2 : flip signe des éléments 2,3,6,7
    const __m256i m_hi2  = _mm256_set_epi32(
        (int)0x80000000u, (int)0x80000000u, 0, 0,
        (int)0x80000000u, (int)0x80000000u, 0, 0);
    // m_hi4 : flip signe des éléments 4,5,6,7
    const __m256i m_hi4  = _mm256_set_epi32(
        (int)0x80000000u, (int)0x80000000u,
        (int)0x80000000u, (int)0x80000000u,
        0, 0, 0, 0);

    // --- Stage 1 : butterfly stride 1 ---
    // sum  = [x0+x1, x0-x1, x2+x3, x2-x3, x4+x5, x4-x5, x6+x7, x6-x7]
    // Permutation pour obtenir les paires : swap éléments impairs/pairs
    // idx_swap1 : [1,0,3,2,5,4,7,6]
    const __m256i idx_swap1 = _mm256_set_epi32(6, 7, 4, 5, 2, 3, 0, 1);
    const __m256 xswap1 = _mm256_permutevar8x32_ps(x, idx_swap1);
    // Négation des éléments impairs dans xswap1 pour obtenir x[i]-x[i+1]
    const __m256 xneg1  = _mm256_xor_ps(xswap1,
                              _mm256_castsi256_ps(m_odd));
    const __m256 s1 = _mm256_add_ps(x, xneg1);
    // s1 = [x0+x1, x0-x1, x2+x3, x2-x3, x4+x5, x4-x5, x6+x7, x6-x7]

    // --- Stage 2 : butterfly stride 2 ---
    // idx_swap2 : [2,3,0,1,6,7,4,5]
    const __m256i idx_swap2 = _mm256_set_epi32(4, 5, 6, 7, 0, 1, 2, 3);
    const __m256 s1swap2 = _mm256_permutevar8x32_ps(s1, idx_swap2);
    const __m256 s1neg2  = _mm256_xor_ps(s1swap2,
                               _mm256_castsi256_ps(m_hi2));
    const __m256 s2 = _mm256_add_ps(s1, s1neg2);
    // s2 = [a+b, a-b, c+d, c-d, e+f, e-f, g+h, g-h] au niveau stride-2

    // --- Stage 3 : butterfly stride 4 (swap lanes 128 bits) ---
    // _mm256_permute2f128_ps avec imm=1 : swap les deux lanes
    const __m256 s2swap3 = _mm256_permute2f128_ps(s2, s2, 0x01);
    const __m256 s2neg3  = _mm256_xor_ps(s2swap3,
                               _mm256_castsi256_ps(m_hi4));
    const __m256 s3 = _mm256_add_ps(s2, s2neg3);

    return s3;
}

// ---------------------------------------------------------------------------
// Helpers hiérarchiques
// ---------------------------------------------------------------------------

// fwht16 : deux registres __m256, écriture dans y[0..15]
inline void fwht16_avx2_f32(const __m256 A, const __m256 B, float* y)
{
    __m256 sum, diff;
    avx2_butterfly_f32(A, B, sum, diff);
    avx2_store8_f32(y,     fwht8_avx2_f32(sum));
    avx2_store8_f32(y + 8, fwht8_avx2_f32(diff));
}

// fwht32 : quatre registres __m256
inline void fwht32_avx2_f32(
    const __m256 X0, const __m256 X1,
    const __m256 X2, const __m256 X3,
    float* y)
{
    const __m256 A0 = _mm256_add_ps(X0, X2), A1 = _mm256_add_ps(X1, X3);
    const __m256 B0 = _mm256_sub_ps(X0, X2), B1 = _mm256_sub_ps(X1, X3);
    fwht16_avx2_f32(A0, A1, y);
    fwht16_avx2_f32(B0, B1, y + 16);
}

// fwht64 : huit registres __m256
inline void fwht64_avx2_f32(
    const __m256 X0, const __m256 X1, const __m256 X2, const __m256 X3,
    const __m256 X4, const __m256 X5, const __m256 X6, const __m256 X7,
    float* y)
{
    const __m256 A0 = _mm256_add_ps(X0,X4), A1 = _mm256_add_ps(X1,X5);
    const __m256 A2 = _mm256_add_ps(X2,X6), A3 = _mm256_add_ps(X3,X7);
    fwht32_avx2_f32(A0, A1, A2, A3, y);
    const __m256 B0 = _mm256_sub_ps(X0,X4), B1 = _mm256_sub_ps(X1,X5);
    const __m256 B2 = _mm256_sub_ps(X2,X6), B3 = _mm256_sub_ps(X3,X7);
    fwht32_avx2_f32(B0, B1, B2, B3, y + 32);
}

// fwht128 : seize registres __m256
inline void fwht128_avx2_f32(
    const __m256 X0,  const __m256 X1,  const __m256 X2,  const __m256 X3,
    const __m256 X4,  const __m256 X5,  const __m256 X6,  const __m256 X7,
    const __m256 X8,  const __m256 X9,  const __m256 X10, const __m256 X11,
    const __m256 X12, const __m256 X13, const __m256 X14, const __m256 X15,
    float* y)
{
    const __m256 A0  = _mm256_add_ps(X0,X8),   A1  = _mm256_add_ps(X1,X9);
    const __m256 A2  = _mm256_add_ps(X2,X10),  A3  = _mm256_add_ps(X3,X11);
    const __m256 A4  = _mm256_add_ps(X4,X12),  A5  = _mm256_add_ps(X5,X13);
    const __m256 A6  = _mm256_add_ps(X6,X14),  A7  = _mm256_add_ps(X7,X15);
    fwht64_avx2_f32(A0,A1,A2,A3,A4,A5,A6,A7, y);
    const __m256 B0  = _mm256_sub_ps(X0,X8),   B1  = _mm256_sub_ps(X1,X9);
    const __m256 B2  = _mm256_sub_ps(X2,X10),  B3  = _mm256_sub_ps(X3,X11);
    const __m256 B4  = _mm256_sub_ps(X4,X12),  B5  = _mm256_sub_ps(X5,X13);
    const __m256 B6  = _mm256_sub_ps(X6,X14),  B7  = _mm256_sub_ps(X7,X15);
    fwht64_avx2_f32(B0,B1,B2,B3,B4,B5,B6,B7, y + 64);
}

// fwht256 : 32 registres — chargement unique + butterfly simultané
inline void fwht256_avx2_f32(const float* x, float* y)
{
    __m256 S[16], D[16];
    for (int i = 0; i < 16; i++) {
        const __m256 A = avx2_load8_f32(x + i * 8);
        const __m256 B = avx2_load8_f32(x + 128 + i * 8);
        S[i] = _mm256_add_ps(A, B);
        D[i] = _mm256_sub_ps(A, B);
    }
    fwht128_avx2_f32(S[0],S[1],S[2],S[3],S[4],S[5],S[6],S[7],
                     S[8],S[9],S[10],S[11],S[12],S[13],S[14],S[15], y);
    fwht128_avx2_f32(D[0],D[1],D[2],D[3],D[4],D[5],D[6],D[7],
                     D[8],D[9],D[10],D[11],D[12],D[13],D[14],D[15], y+128);
}

// ---------------------------------------------------------------------------
// Spécialisations in-place
// ---------------------------------------------------------------------------
template <> inline void fwht_avx2_f32<8>(float* x)
{
    avx2_store8_f32(x, fwht8_avx2_f32(avx2_load8_f32(x)));
}

template <> inline void fwht_avx2_f32<16>(float* x)
{
    fwht16_avx2_f32(avx2_load8_f32(x), avx2_load8_f32(x+8), x);
}

template <> inline void fwht_avx2_f32<32>(float* x)
{
    fwht32_avx2_f32(
        avx2_load8_f32(x),    avx2_load8_f32(x+8),
        avx2_load8_f32(x+16), avx2_load8_f32(x+24), x);
}

template <> inline void fwht_avx2_f32<64>(float* x)
{
    fwht64_avx2_f32(
        avx2_load8_f32(x),    avx2_load8_f32(x+8),
        avx2_load8_f32(x+16), avx2_load8_f32(x+24),
        avx2_load8_f32(x+32), avx2_load8_f32(x+40),
        avx2_load8_f32(x+48), avx2_load8_f32(x+56), x);
}

template <> inline void fwht_avx2_f32<128>(float* x)
{
    fwht128_avx2_f32(
        avx2_load8_f32(x),     avx2_load8_f32(x+8),
        avx2_load8_f32(x+16),  avx2_load8_f32(x+24),
        avx2_load8_f32(x+32),  avx2_load8_f32(x+40),
        avx2_load8_f32(x+48),  avx2_load8_f32(x+56),
        avx2_load8_f32(x+64),  avx2_load8_f32(x+72),
        avx2_load8_f32(x+80),  avx2_load8_f32(x+88),
        avx2_load8_f32(x+96),  avx2_load8_f32(x+104),
        avx2_load8_f32(x+112), avx2_load8_f32(x+120), x);
}

template <> inline void fwht_avx2_f32<256>(float* x)
{
    fwht256_avx2_f32(x, x);
}

// Pour 512+, butterfly premier passage puis deux appels récursifs
template <> inline void fwht_avx2_f32<512>(float* x)
{
    constexpr int half = 256;
    for (int i = 0; i < half; i += 8) {
        const __m256 A = avx2_load8_f32(x + i);
        const __m256 B = avx2_load8_f32(x + i + half);
        avx2_store8_f32(x + i,        _mm256_add_ps(A, B));
        avx2_store8_f32(x + i + half, _mm256_sub_ps(A, B));
    }
    fwht_avx2_f32<256>(x);
    fwht_avx2_f32<256>(x + half);
}

template <> inline void fwht_avx2_f32<1024>(float* x)
{
    constexpr int half = 512;
    for (int i = 0; i < half; i += 8) {
        const __m256 A = avx2_load8_f32(x + i);
        const __m256 B = avx2_load8_f32(x + i + half);
        avx2_store8_f32(x + i,        _mm256_add_ps(A, B));
        avx2_store8_f32(x + i + half, _mm256_sub_ps(A, B));
    }
    fwht_avx2_f32<512>(x);
    fwht_avx2_f32<512>(x + half);
}

template <> inline void fwht_avx2_f32<2048>(float* x)
{
    constexpr int half = 1024;
    for (int i = 0; i < half; i += 8) {
        const __m256 A = avx2_load8_f32(x + i);
        const __m256 B = avx2_load8_f32(x + i + half);
        avx2_store8_f32(x + i,        _mm256_add_ps(A, B));
        avx2_store8_f32(x + i + half, _mm256_sub_ps(A, B));
    }
    fwht_avx2_f32<1024>(x);
    fwht_avx2_f32<1024>(x + half);
}

template <> inline void fwht_avx2_f32<4096>(float* x)
{
    constexpr int half = 2048;
    for (int i = 0; i < half; i += 8) {
        const __m256 A = avx2_load8_f32(x + i);
        const __m256 B = avx2_load8_f32(x + i + half);
        avx2_store8_f32(x + i,        _mm256_add_ps(A, B));
        avx2_store8_f32(x + i + half, _mm256_sub_ps(A, B));
    }
    fwht_avx2_f32<2048>(x);
    fwht_avx2_f32<2048>(x + half);
}

#endif // __AVX2__
