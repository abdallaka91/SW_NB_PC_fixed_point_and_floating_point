/**
  Copyright (c) 2012-2015 "Bordeaux INP, Bertrand LE GAL"

  AVX-512 SIMD — WHT in-place sur int32_t.
  Signature: fwht_avx512_i32<N>(int32_t* srcdst)

  Registre de base : __m512i (16 × int32_t).
  Le kernel fwht16 tient en un seul registre AVX-512.

  Correction négation sélective int32_t :
  AVX-512 ne dispose pas de _mm512_sign_epi32 (instruction SSSE3 non
  étendue à 512 bits). On utilise à la place :
    _mm512_mask_sub_epi32(v, k, zero, v)
  où k est un k-register constant (masque des positions à négativer).
  Cette instruction est équivalente à : v[i] = (k[i]) ? -v[i] : v[i]
  Latence : 1 cycle, throughput : 0.5 cycle (port 0/5 sur Skylake-X).
  C'est l'option la plus efficace disponible en AVX-512 pour ce pattern.
*/
#pragma once
#ifdef __AVX512F__
#include <immintrin.h>
#include <cstdint>

// ---------------------------------------------------------------------------
// Primary template
// ---------------------------------------------------------------------------
template <uint16_t galois_size>
inline void fwht_avx512_i32(int32_t* /*srcdst*/)
{
    static_assert(galois_size == 0,
        "fwht_avx512_i32<N>: unsupported galois_size. "
        "Supported: 8,16,32,64,128,256,512,1024,2048,4096.");
}

// ---------------------------------------------------------------------------
// Helpers AVX-512 int32
// ---------------------------------------------------------------------------
inline __m512i avx512_load16_i32(const int32_t* ptr)
{
    return _mm512_loadu_si512(reinterpret_cast<const __m512i*>(ptr));
}

inline void avx512_store16_i32(int32_t* ptr, const __m512i v)
{
    _mm512_storeu_si512(reinterpret_cast<__m512i*>(ptr), v);
}

inline void avx512_butterfly_i32(
    const __m512i a, const __m512i b,
    __m512i& sum, __m512i& diff)
{
    sum  = _mm512_add_epi32(a, b);
    diff = _mm512_sub_epi32(a, b);
}

// Helper : négation sélective via k-register
// neg_mask : bitmask des positions à négativer (bit i = 1 → -v[i])
inline __m512i avx512_selective_neg_i32(const __m512i v, const __mmask16 neg_mask)
{
    const __m512i zero = _mm512_setzero_si512();
    return _mm512_mask_sub_epi32(v, neg_mask, zero, v);
}

// ---------------------------------------------------------------------------
// Kernel WHT-16 AVX-512 int32_t — un seul registre __m512i
//
// Stages :
//   Stage 1 : butterfly stride 1
//   Stage 2 : butterfly stride 2
//   Stage 3 : butterfly stride 4
//   Stage 4 : butterfly stride 8
//
// Négation sélective via _mm512_mask_sub_epi32 (k-register, latence 1).
// Permutations via _mm512_permutexvar_epi32.
// ---------------------------------------------------------------------------
inline __m512i fwht16_avx512_i32(const __m512i x)
{
    // k-registers pour les négations sélectives
    // stride 1 : positions impaires (1,3,5,7,9,11,13,15) → mask = 0b1010101010101010 = 0xAAAA
    const __mmask16 k_odd  = 0xAAAAu;
    // stride 2 : positions 2,3,6,7,10,11,14,15 → 0b1100110011001100 = 0xCCCC
    const __mmask16 k_hi2  = 0xCCCCu;
    // stride 4 : positions 4,5,6,7,12,13,14,15 → 0b1111000011110000 = 0xF0F0
    const __mmask16 k_hi4  = 0xF0F0u;
    // stride 8 : positions 8..15 → 0b1111111100000000 = 0xFF00
    const __mmask16 k_hi8  = 0xFF00u;

    // Indices de permutation
    // stride 1 : swap adjacent [1,0,3,2,5,4,7,6,9,8,11,10,13,12,15,14]
    const __m512i idx1 = _mm512_set_epi32(14,15,12,13,10,11,8,9,6,7,4,5,2,3,0,1);
    // stride 2 : [2,3,0,1,6,7,4,5,10,11,8,9,14,15,12,13]
    const __m512i idx2 = _mm512_set_epi32(12,13,14,15,8,9,10,11,4,5,6,7,0,1,2,3);
    // stride 4 : [4,5,6,7,0,1,2,3,12,13,14,15,8,9,10,11]
    const __m512i idx4 = _mm512_set_epi32(8,9,10,11,12,13,14,15,0,1,2,3,4,5,6,7);

    // --- Stage 1 : stride 1 ---
    const __m512i xp1 = _mm512_permutexvar_epi32(idx1, x);
    const __m512i xn1 = avx512_selective_neg_i32(xp1, k_odd);
    const __m512i s1  = _mm512_add_epi32(x, xn1);

    // --- Stage 2 : stride 2 ---
    const __m512i s1p2 = _mm512_permutexvar_epi32(idx2, s1);
    const __m512i s1n2 = avx512_selective_neg_i32(s1p2, k_hi2);
    const __m512i s2   = _mm512_add_epi32(s1, s1n2);

    // --- Stage 3 : stride 4 ---
    const __m512i s2p3 = _mm512_permutexvar_epi32(idx4, s2);
    const __m512i s2n3 = avx512_selective_neg_i32(s2p3, k_hi4);
    const __m512i s3   = _mm512_add_epi32(s2, s2n3);

    // --- Stage 4 : stride 8 — swap moitiés 256 bits ---
    // _mm512_shuffle_i32x4 avec imm=0x4E : swap les deux moitiés 256 bits
    const __m512i s3p4 = _mm512_shuffle_i32x4(s3, s3, 0x4E);
    const __m512i s3n4 = avx512_selective_neg_i32(s3p4, k_hi8);
    const __m512i s4   = _mm512_add_epi32(s3, s3n4);

    return s4;
}

// ---------------------------------------------------------------------------
// Kernels hiérarchiques
// ---------------------------------------------------------------------------
inline void fwht32_avx512_i32(const __m512i A, const __m512i B, int32_t* y)
{
    __m512i sum, diff;
    avx512_butterfly_i32(A, B, sum, diff);
    avx512_store16_i32(y,      fwht16_avx512_i32(sum));
    avx512_store16_i32(y + 16, fwht16_avx512_i32(diff));
}

inline void fwht64_avx512_i32(
    const __m512i X0, const __m512i X1,
    const __m512i X2, const __m512i X3,
    int32_t* y)
{
    const __m512i A0 = _mm512_add_epi32(X0,X2), A1 = _mm512_add_epi32(X1,X3);
    const __m512i B0 = _mm512_sub_epi32(X0,X2), B1 = _mm512_sub_epi32(X1,X3);
    fwht32_avx512_i32(A0, A1, y);
    fwht32_avx512_i32(B0, B1, y + 32);
}

inline void fwht128_avx512_i32(
    const __m512i X0, const __m512i X1, const __m512i X2, const __m512i X3,
    const __m512i X4, const __m512i X5, const __m512i X6, const __m512i X7,
    int32_t* y)
{
    const __m512i A0 = _mm512_add_epi32(X0,X4), A1 = _mm512_add_epi32(X1,X5);
    const __m512i A2 = _mm512_add_epi32(X2,X6), A3 = _mm512_add_epi32(X3,X7);
    fwht64_avx512_i32(A0,A1,A2,A3, y);
    const __m512i B0 = _mm512_sub_epi32(X0,X4), B1 = _mm512_sub_epi32(X1,X5);
    const __m512i B2 = _mm512_sub_epi32(X2,X6), B3 = _mm512_sub_epi32(X3,X7);
    fwht64_avx512_i32(B0,B1,B2,B3, y + 64);
}

inline void fwht256_avx512_i32(
    const __m512i X0,  const __m512i X1,  const __m512i X2,  const __m512i X3,
    const __m512i X4,  const __m512i X5,  const __m512i X6,  const __m512i X7,
    const __m512i X8,  const __m512i X9,  const __m512i X10, const __m512i X11,
    const __m512i X12, const __m512i X13, const __m512i X14, const __m512i X15,
    int32_t* y)
{
    const __m512i A0 = _mm512_add_epi32(X0,X8),   A1 = _mm512_add_epi32(X1,X9);
    const __m512i A2 = _mm512_add_epi32(X2,X10),  A3 = _mm512_add_epi32(X3,X11);
    const __m512i A4 = _mm512_add_epi32(X4,X12),  A5 = _mm512_add_epi32(X5,X13);
    const __m512i A6 = _mm512_add_epi32(X6,X14),  A7 = _mm512_add_epi32(X7,X15);
    fwht128_avx512_i32(A0,A1,A2,A3,A4,A5,A6,A7, y);
    const __m512i B0 = _mm512_sub_epi32(X0,X8),   B1 = _mm512_sub_epi32(X1,X9);
    const __m512i B2 = _mm512_sub_epi32(X2,X10),  B3 = _mm512_sub_epi32(X3,X11);
    const __m512i B4 = _mm512_sub_epi32(X4,X12),  B5 = _mm512_sub_epi32(X5,X13);
    const __m512i B6 = _mm512_sub_epi32(X6,X14),  B7 = _mm512_sub_epi32(X7,X15);
    fwht128_avx512_i32(B0,B1,B2,B3,B4,B5,B6,B7, y + 128);
}

// fwht512 : chargement unique par paire (optimisation double-chargement)
inline void fwht512_flat_avx512_i32(const int32_t* x, int32_t* y)
{
    __m512i S[16], D[16];
    for (int i = 0; i < 16; i++) {
        const __m512i A = avx512_load16_i32(x + i * 16);
        const __m512i B = avx512_load16_i32(x + 256 + i * 16);
        S[i] = _mm512_add_epi32(A, B);
        D[i] = _mm512_sub_epi32(A, B);
    }
    fwht256_avx512_i32(S[0],S[1],S[2],S[3],S[4],S[5],S[6],S[7],
                       S[8],S[9],S[10],S[11],S[12],S[13],S[14],S[15], y);
    fwht256_avx512_i32(D[0],D[1],D[2],D[3],D[4],D[5],D[6],D[7],
                       D[8],D[9],D[10],D[11],D[12],D[13],D[14],D[15], y+256);
}

// ---------------------------------------------------------------------------
// Spécialisations in-place
// ---------------------------------------------------------------------------
template <> inline void fwht_avx512_i32<8>(int32_t* x)
{
    // N=8 : utilise le kernel AVX2 (_mm256i) via dégradation gracieuse
    // On évite un registre __m512i à moitié vide pour 8 éléments
#ifdef __AVX2__
    const __m256i sign_odd = _mm256_set_epi32(
        (int)0x80000000u,1,(int)0x80000000u,1,
        (int)0x80000000u,1,(int)0x80000000u,1);
    const __m256i sign_hi2 = _mm256_set_epi32(
        (int)0x80000000u,(int)0x80000000u,1,1,
        (int)0x80000000u,(int)0x80000000u,1,1);
    const __m256i sign_hi4 = _mm256_set_epi32(
        -1,-1,-1,-1, 1,1,1,1);
    const __m256i idx1 = _mm256_set_epi32(6,7,4,5,2,3,0,1);
    const __m256i idx2 = _mm256_set_epi32(4,5,6,7,0,1,2,3);
    __m256i v = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(x));
    const __m256i xp1 = _mm256_permutevar8x32_epi32(v, idx1);
    const __m256i xn1 = _mm256_sign_epi32(xp1, sign_odd);
    const __m256i s1  = _mm256_add_epi32(v, xn1);
    const __m256i s1p2= _mm256_permutevar8x32_epi32(s1, idx2);
    const __m256i s1n2= _mm256_sign_epi32(s1p2, sign_hi2);
    const __m256i s2  = _mm256_add_epi32(s1, s1n2);
    const __m256i s2p3= _mm256_permute2x128_si256(s2, s2, 0x01);
    const __m256i s2n3= _mm256_sign_epi32(s2p3, sign_hi4);
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(x), _mm256_add_epi32(s2, s2n3));
#endif
}

template <> inline void fwht_avx512_i32<16>(int32_t* x)
{
    avx512_store16_i32(x, fwht16_avx512_i32(avx512_load16_i32(x)));
}

template <> inline void fwht_avx512_i32<32>(int32_t* x)
{
    fwht32_avx512_i32(avx512_load16_i32(x), avx512_load16_i32(x+16), x);
}

template <> inline void fwht_avx512_i32<64>(int32_t* x)
{
    fwht64_avx512_i32(
        avx512_load16_i32(x),    avx512_load16_i32(x+16),
        avx512_load16_i32(x+32), avx512_load16_i32(x+48), x);
}

template <> inline void fwht_avx512_i32<128>(int32_t* x)
{
    fwht128_avx512_i32(
        avx512_load16_i32(x),    avx512_load16_i32(x+16),
        avx512_load16_i32(x+32), avx512_load16_i32(x+48),
        avx512_load16_i32(x+64), avx512_load16_i32(x+80),
        avx512_load16_i32(x+96), avx512_load16_i32(x+112), x);
}

template <> inline void fwht_avx512_i32<256>(int32_t* x)
{
    fwht256_avx512_i32(
        avx512_load16_i32(x),     avx512_load16_i32(x+16),
        avx512_load16_i32(x+32),  avx512_load16_i32(x+48),
        avx512_load16_i32(x+64),  avx512_load16_i32(x+80),
        avx512_load16_i32(x+96),  avx512_load16_i32(x+112),
        avx512_load16_i32(x+128), avx512_load16_i32(x+144),
        avx512_load16_i32(x+160), avx512_load16_i32(x+176),
        avx512_load16_i32(x+192), avx512_load16_i32(x+208),
        avx512_load16_i32(x+224), avx512_load16_i32(x+240), x);
}

template <> inline void fwht_avx512_i32<512>(int32_t* x)
{
    fwht512_flat_avx512_i32(x, x);
}

template <> inline void fwht_avx512_i32<1024>(int32_t* x)
{
    constexpr int half = 512;
    for (int i = 0; i < half; i += 16) {
        const __m512i A = avx512_load16_i32(x + i);
        const __m512i B = avx512_load16_i32(x + i + half);
        avx512_store16_i32(x + i,        _mm512_add_epi32(A, B));
        avx512_store16_i32(x + i + half, _mm512_sub_epi32(A, B));
    }
    fwht_avx512_i32<512>(x);
    fwht_avx512_i32<512>(x + half);
}

template <> inline void fwht_avx512_i32<2048>(int32_t* x)
{
    constexpr int half = 1024;
    for (int i = 0; i < half; i += 16) {
        const __m512i A = avx512_load16_i32(x + i);
        const __m512i B = avx512_load16_i32(x + i + half);
        avx512_store16_i32(x + i,        _mm512_add_epi32(A, B));
        avx512_store16_i32(x + i + half, _mm512_sub_epi32(A, B));
    }
    fwht_avx512_i32<1024>(x);
    fwht_avx512_i32<1024>(x + half);
}

template <> inline void fwht_avx512_i32<4096>(int32_t* x)
{
    constexpr int half = 2048;
    for (int i = 0; i < half; i += 16) {
        const __m512i A = avx512_load16_i32(x + i);
        const __m512i B = avx512_load16_i32(x + i + half);
        avx512_store16_i32(x + i,        _mm512_add_epi32(A, B));
        avx512_store16_i32(x + i + half, _mm512_sub_epi32(A, B));
    }
    fwht_avx512_i32<2048>(x);
    fwht_avx512_i32<2048>(x + half);
}

#endif // __AVX512F__
