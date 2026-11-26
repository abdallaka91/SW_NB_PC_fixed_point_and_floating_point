/**
  Copyright (c) 2012-2015 "Bordeaux INP, Bertrand LE GAL"

  AVX-512 SIMD — WHT in-place sur float.
  Signature: fwht_avx512_f32<N>(float* srcdst)

  Registre de base : __m512 (16 floats).
  Le kernel fwht16 tient en un seul registre AVX-512.

  Permutations :
  - _mm512_permutexvar_ps  : shuffle arbitraire intra-registre 512 bits
  - _mm512_shuffle_f32x4   : réorganisation de blocs 128 bits
  Sélections conditionnelles :
  - _mm512_mask_blend_ps   : blend via k-register (latence 1, préféré)
    pour les sélections simples 0/négatif
  - XOR sur masque de signe 0x80000000 pour la négation float (valide IEEE 754)
*/
#pragma once
#ifdef __AVX512F__
#include <immintrin.h>
#include <cstdint>

// ---------------------------------------------------------------------------
// Primary template
// ---------------------------------------------------------------------------
template <uint16_t galois_size>
inline void fwht_avx512_f32(float* /*srcdst*/)
{
    static_assert(galois_size == 0,
        "fwht_avx512_f32<N>: unsupported galois_size. "
        "Supported: 8,16,32,64,128,256,512,1024,2048,4096.");
}

// ---------------------------------------------------------------------------
// Helpers AVX-512 float
// ---------------------------------------------------------------------------
inline __m512 avx512_load16_f32(const float* ptr)
{
    return _mm512_loadu_ps(ptr);
}

inline void avx512_store16_f32(float* ptr, const __m512 v)
{
    _mm512_storeu_ps(ptr, v);
}

inline void avx512_butterfly_f32(
    const __m512 a, const __m512 b,
    __m512& sum, __m512& diff)
{
    sum  = _mm512_add_ps(a, b);
    diff = _mm512_sub_ps(a, b);
}

// ---------------------------------------------------------------------------
// Kernel WHT-16 AVX-512 float — un seul registre __m512
//
// Structure :
//   Stage 1 : butterfly stride 1  (paires adjacentes)
//   Stage 2 : butterfly stride 2
//   Stage 3 : butterfly stride 4  (blocs de 4)
//   Stage 4 : butterfly stride 8  (swap des deux moitiés 256 bits)
//
// La négation sélective utilise XOR sur masque de signe (valide IEEE 754).
// Les sélections utilisent _mm512_mask_blend_ps (k-register, latence 1)
// quand le masque est constant et simple.
// ---------------------------------------------------------------------------
inline __m512 fwht16_avx512_f32(const __m512 x)
{
    // Masques de signe pour XOR (IEEE 754 : flip bit de signe = -x)
    const __m512 sign_odd  = _mm512_castsi512_ps(_mm512_set_epi32(
        (int)0x80000000u, 0, (int)0x80000000u, 0,
        (int)0x80000000u, 0, (int)0x80000000u, 0,
        (int)0x80000000u, 0, (int)0x80000000u, 0,
        (int)0x80000000u, 0, (int)0x80000000u, 0));
    const __m512 sign_hi2  = _mm512_castsi512_ps(_mm512_set_epi32(
        (int)0x80000000u,(int)0x80000000u, 0, 0,
        (int)0x80000000u,(int)0x80000000u, 0, 0,
        (int)0x80000000u,(int)0x80000000u, 0, 0,
        (int)0x80000000u,(int)0x80000000u, 0, 0));
    const __m512 sign_hi4  = _mm512_castsi512_ps(_mm512_set_epi32(
        (int)0x80000000u,(int)0x80000000u,(int)0x80000000u,(int)0x80000000u,
        0, 0, 0, 0,
        (int)0x80000000u,(int)0x80000000u,(int)0x80000000u,(int)0x80000000u,
        0, 0, 0, 0));
    const __m512 sign_hi8  = _mm512_castsi512_ps(_mm512_set_epi32(
        (int)0x80000000u,(int)0x80000000u,(int)0x80000000u,(int)0x80000000u,
        (int)0x80000000u,(int)0x80000000u,(int)0x80000000u,(int)0x80000000u,
        0, 0, 0, 0, 0, 0, 0, 0));

    // Indices de permutation stride-1 : [1,0,3,2,5,4,7,6,9,8,11,10,13,12,15,14]
    const __m512i idx1 = _mm512_set_epi32(14,15,12,13,10,11,8,9,6,7,4,5,2,3,0,1);
    // Indices stride-2 : [2,3,0,1,6,7,4,5,10,11,8,9,14,15,12,13]
    const __m512i idx2 = _mm512_set_epi32(12,13,14,15,8,9,10,11,4,5,6,7,0,1,2,3);
    // Indices stride-4 : [4,5,6,7,0,1,2,3,12,13,14,15,8,9,10,11]
    const __m512i idx4 = _mm512_set_epi32(8,9,10,11,12,13,14,15,0,1,2,3,4,5,6,7);

    // --- Stage 1 : stride 1 ---
    const __m512 xp1 = _mm512_permutexvar_ps(idx1, x);
    const __m512 xn1 = _mm512_xor_ps(xp1, sign_odd);
    const __m512 s1  = _mm512_add_ps(x, xn1);

    // --- Stage 2 : stride 2 ---
    const __m512 s1p2 = _mm512_permutexvar_ps(idx2, s1);
    const __m512 s1n2 = _mm512_xor_ps(s1p2, sign_hi2);
    const __m512 s2   = _mm512_add_ps(s1, s1n2);

    // --- Stage 3 : stride 4 ---
    const __m512 s2p3 = _mm512_permutexvar_ps(idx4, s2);
    const __m512 s2n3 = _mm512_xor_ps(s2p3, sign_hi4);
    const __m512 s3   = _mm512_add_ps(s2, s2n3);

    // --- Stage 4 : stride 8 — swap moitiés 256 bits ---
    // _mm512_shuffle_f32x4 avec imm=0x4E : swap les deux moitiés 256 bits
    const __m512 s3p4 = _mm512_shuffle_f32x4(s3, s3, 0x4E);
    const __m512 s3n4 = _mm512_xor_ps(s3p4, sign_hi8);
    const __m512 s4   = _mm512_add_ps(s3, s3n4);

    return s4;
}

// ---------------------------------------------------------------------------
// Kernels hiérarchiques
// ---------------------------------------------------------------------------
inline void fwht32_avx512_f32(const __m512 A, const __m512 B, float* y)
{
    __m512 sum, diff;
    avx512_butterfly_f32(A, B, sum, diff);
    avx512_store16_f32(y,      fwht16_avx512_f32(sum));
    avx512_store16_f32(y + 16, fwht16_avx512_f32(diff));
}

inline void fwht64_avx512_f32(
    const __m512 X0, const __m512 X1,
    const __m512 X2, const __m512 X3,
    float* y)
{
    const __m512 A0 = _mm512_add_ps(X0,X2), A1 = _mm512_add_ps(X1,X3);
    const __m512 B0 = _mm512_sub_ps(X0,X2), B1 = _mm512_sub_ps(X1,X3);
    fwht32_avx512_f32(A0, A1, y);
    fwht32_avx512_f32(B0, B1, y + 32);
}

inline void fwht128_avx512_f32(
    const __m512 X0, const __m512 X1, const __m512 X2, const __m512 X3,
    const __m512 X4, const __m512 X5, const __m512 X6, const __m512 X7,
    float* y)
{
    const __m512 A0 = _mm512_add_ps(X0,X4), A1 = _mm512_add_ps(X1,X5);
    const __m512 A2 = _mm512_add_ps(X2,X6), A3 = _mm512_add_ps(X3,X7);
    fwht64_avx512_f32(A0,A1,A2,A3, y);
    const __m512 B0 = _mm512_sub_ps(X0,X4), B1 = _mm512_sub_ps(X1,X5);
    const __m512 B2 = _mm512_sub_ps(X2,X6), B3 = _mm512_sub_ps(X3,X7);
    fwht64_avx512_f32(B0,B1,B2,B3, y + 64);
}

inline void fwht256_avx512_f32(const __m512 X0,  const __m512 X1,
    const __m512 X2,  const __m512 X3,  const __m512 X4,  const __m512 X5,
    const __m512 X6,  const __m512 X7,  const __m512 X8,  const __m512 X9,
    const __m512 X10, const __m512 X11, const __m512 X12, const __m512 X13,
    const __m512 X14, const __m512 X15, float* y)
{
    const __m512 A0 = _mm512_add_ps(X0,X8),   A1 = _mm512_add_ps(X1,X9);
    const __m512 A2 = _mm512_add_ps(X2,X10),  A3 = _mm512_add_ps(X3,X11);
    const __m512 A4 = _mm512_add_ps(X4,X12),  A5 = _mm512_add_ps(X5,X13);
    const __m512 A6 = _mm512_add_ps(X6,X14),  A7 = _mm512_add_ps(X7,X15);
    fwht128_avx512_f32(A0,A1,A2,A3,A4,A5,A6,A7, y);
    const __m512 B0 = _mm512_sub_ps(X0,X8),   B1 = _mm512_sub_ps(X1,X9);
    const __m512 B2 = _mm512_sub_ps(X2,X10),  B3 = _mm512_sub_ps(X3,X11);
    const __m512 B4 = _mm512_sub_ps(X4,X12),  B5 = _mm512_sub_ps(X5,X13);
    const __m512 B6 = _mm512_sub_ps(X6,X14),  B7 = _mm512_sub_ps(X7,X15);
    fwht128_avx512_f32(B0,B1,B2,B3,B4,B5,B6,B7, y + 128);
}

// fwht512 : chargement unique par paire (optimisation double-chargement)
inline void fwht512_flat_avx512_f32(const float* x, float* y)
{
    __m512 S[16], D[16];
    for (int i = 0; i < 16; i++) {
        const __m512 A = avx512_load16_f32(x + i * 16);
        const __m512 B = avx512_load16_f32(x + 256 + i * 16);
        S[i] = _mm512_add_ps(A, B);
        D[i] = _mm512_sub_ps(A, B);
    }
    fwht256_avx512_f32(S[0],S[1],S[2],S[3],S[4],S[5],S[6],S[7],
                       S[8],S[9],S[10],S[11],S[12],S[13],S[14],S[15], y);
    fwht256_avx512_f32(D[0],D[1],D[2],D[3],D[4],D[5],D[6],D[7],
                       D[8],D[9],D[10],D[11],D[12],D[13],D[14],D[15], y+256);
}

// ---------------------------------------------------------------------------
// Spécialisations in-place
// ---------------------------------------------------------------------------
template <> inline void fwht_avx512_f32<8>(float* x)
{
    // 8 éléments : on charge dans la moitié basse d'un __m256
    // et on utilise le kernel AVX2 inclus via fwht_avx512 (pas de __m512 kernel WHT-8)
    // → délégation explicite sur 8 éléments via __m256
    __m256 v = _mm256_loadu_ps(x);
    // WHT-8 via permutations AVX2 (réutilise la même logique)
    const __m256i sign_odd = _mm256_set_epi32(
        (int)0x80000000u,0,(int)0x80000000u,0,
        (int)0x80000000u,0,(int)0x80000000u,0);
    const __m256i sign_hi2 = _mm256_set_epi32(
        (int)0x80000000u,(int)0x80000000u,0,0,
        (int)0x80000000u,(int)0x80000000u,0,0);
    const __m256i sign_hi4 = _mm256_set_epi32(
        (int)0x80000000u,(int)0x80000000u,(int)0x80000000u,(int)0x80000000u,
        0,0,0,0);
    const __m256i idx1 = _mm256_set_epi32(6,7,4,5,2,3,0,1);
    const __m256i idx2 = _mm256_set_epi32(4,5,6,7,0,1,2,3);
    const __m256 xp1 = _mm256_permutevar8x32_ps(v, idx1);
    const __m256 xn1 = _mm256_xor_ps(xp1, _mm256_castsi256_ps(sign_odd));
    const __m256 s1  = _mm256_add_ps(v, xn1);
    const __m256 s1p2= _mm256_permutevar8x32_ps(s1, idx2);
    const __m256 s1n2= _mm256_xor_ps(s1p2, _mm256_castsi256_ps(sign_hi2));
    const __m256 s2  = _mm256_add_ps(s1, s1n2);
    const __m256 s2p3= _mm256_permute2f128_ps(s2, s2, 0x01);
    const __m256 s2n3= _mm256_xor_ps(s2p3, _mm256_castsi256_ps(sign_hi4));
    _mm256_storeu_ps(x, _mm256_add_ps(s2, s2n3));
}

template <> inline void fwht_avx512_f32<16>(float* x)
{
    avx512_store16_f32(x, fwht16_avx512_f32(avx512_load16_f32(x)));
}

template <> inline void fwht_avx512_f32<32>(float* x)
{
    fwht32_avx512_f32(avx512_load16_f32(x), avx512_load16_f32(x+16), x);
}

template <> inline void fwht_avx512_f32<64>(float* x)
{
    fwht64_avx512_f32(
        avx512_load16_f32(x),    avx512_load16_f32(x+16),
        avx512_load16_f32(x+32), avx512_load16_f32(x+48), x);
}

template <> inline void fwht_avx512_f32<128>(float* x)
{
    fwht128_avx512_f32(
        avx512_load16_f32(x),    avx512_load16_f32(x+16),
        avx512_load16_f32(x+32), avx512_load16_f32(x+48),
        avx512_load16_f32(x+64), avx512_load16_f32(x+80),
        avx512_load16_f32(x+96), avx512_load16_f32(x+112), x);
}

template <> inline void fwht_avx512_f32<256>(float* x)
{
    fwht256_avx512_f32(
        avx512_load16_f32(x),     avx512_load16_f32(x+16),
        avx512_load16_f32(x+32),  avx512_load16_f32(x+48),
        avx512_load16_f32(x+64),  avx512_load16_f32(x+80),
        avx512_load16_f32(x+96),  avx512_load16_f32(x+112),
        avx512_load16_f32(x+128), avx512_load16_f32(x+144),
        avx512_load16_f32(x+160), avx512_load16_f32(x+176),
        avx512_load16_f32(x+192), avx512_load16_f32(x+208),
        avx512_load16_f32(x+224), avx512_load16_f32(x+240), x);
}

template <> inline void fwht_avx512_f32<512>(float* x)
{
    fwht512_flat_avx512_f32(x, x);
}

template <> inline void fwht_avx512_f32<1024>(float* x)
{
    constexpr int half = 512;
    for (int i = 0; i < half; i += 16) {
        const __m512 A = avx512_load16_f32(x + i);
        const __m512 B = avx512_load16_f32(x + i + half);
        avx512_store16_f32(x + i,        _mm512_add_ps(A, B));
        avx512_store16_f32(x + i + half, _mm512_sub_ps(A, B));
    }
    fwht_avx512_f32<512>(x);
    fwht_avx512_f32<512>(x + half);
}

template <> inline void fwht_avx512_f32<2048>(float* x)
{
    constexpr int half = 1024;
    for (int i = 0; i < half; i += 16) {
        const __m512 A = avx512_load16_f32(x + i);
        const __m512 B = avx512_load16_f32(x + i + half);
        avx512_store16_f32(x + i,        _mm512_add_ps(A, B));
        avx512_store16_f32(x + i + half, _mm512_sub_ps(A, B));
    }
    fwht_avx512_f32<1024>(x);
    fwht_avx512_f32<1024>(x + half);
}

template <> inline void fwht_avx512_f32<4096>(float* x)
{
    constexpr int half = 2048;
    for (int i = 0; i < half; i += 16) {
        const __m512 A = avx512_load16_f32(x + i);
        const __m512 B = avx512_load16_f32(x + i + half);
        avx512_store16_f32(x + i,        _mm512_add_ps(A, B));
        avx512_store16_f32(x + i + half, _mm512_sub_ps(A, B));
    }
    fwht_avx512_f32<2048>(x);
    fwht_avx512_f32<2048>(x + half);
}

#endif // __AVX512F__
