/**
  Copyright (c) 2012-2015 "Bordeaux INP, Bertrand LE GAL"

  AVX2 SIMD — WHT in-place sur int32_t.
  Signature: fwht_avx2_i32<N>(int32_t* srcdst)

  Registre de base : __m256i (8 × int32_t).

  Correction critique identique à la version NEON :
  Le XOR sur 0x80000000 en int32_t signé inverse tous les bits (NOT),
  pas uniquement le signe. On utilise _mm256_sign_epi32 (AVX2) qui
  applique la négation arithmétique conditionnelle correctement :
    _mm256_sign_epi32(a, mask) = -a[i] si mask[i] < 0, +a[i] sinon
  C'est l'équivalent exact de vbslq_s32+vnegq_s32 en NEON.
*/
#pragma once
#ifdef __AVX2__
#include <immintrin.h>
#include <cstdint>

// ---------------------------------------------------------------------------
// Primary template
// ---------------------------------------------------------------------------
template <uint16_t galois_size>
inline void fwht_avx2_i32(int32_t* /*srcdst*/)
{
    static_assert(galois_size == 0,
        "fwht_avx2_i32<N>: unsupported galois_size. "
        "Supported: 8,16,32,64,128,256,512,1024,2048,4096.");
}

// ---------------------------------------------------------------------------
// Helpers AVX2 int32
// ---------------------------------------------------------------------------
inline __m256i avx2_load8_i32(const int32_t* ptr)
{
    return _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ptr));
}

inline void avx2_store8_i32(int32_t* ptr, const __m256i v)
{
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(ptr), v);
}

inline void avx2_butterfly_i32(
    const __m256i a, const __m256i b,
    __m256i& sum, __m256i& diff)
{
    sum  = _mm256_add_epi32(a, b);
    diff = _mm256_sub_epi32(a, b);
}

// ---------------------------------------------------------------------------
// Kernel WHT-8 AVX2 int32_t
//
// Structure identique à la version float mais avec :
//   - _mm256_sign_epi32 pour la négation sélective (stage 1 upper half)
//   - _mm256_xor_si256 avec masque 0xFFFFFFFF pour le NOT sélectif
//     (stage 1 lower half et stage 2) — même pattern que NEON
//
// Stages :
//   Stage 1 : butterfly stride 1 → paires adjacentes
//   Stage 2 : butterfly stride 2
//   Stage 3 : butterfly stride 4 (swap lanes 128 bits)
// ---------------------------------------------------------------------------
inline __m256i fwht8_avx2_i32(const __m256i x)
{
    // Masque pour _mm256_sign : négatif sur positions impaires → négation
    // _mm256_sign_epi32(a, sign_mask) : -a[i] si sign_mask[i] < 0
    const __m256i sign_odd = _mm256_set_epi32(
        -1, 1, -1, 1, -1, 1, -1, 1);   // positions 1,3,5,7 négatives
    const __m256i sign_hi2 = _mm256_set_epi32(
        -1, -1, 1, 1, -1, -1, 1, 1);   // positions 2,3,6,7 négatives
    const __m256i sign_hi4 = _mm256_set_epi32(
        -1, -1, -1, -1, 1, 1, 1, 1);   // positions 4,5,6,7 négatives

    // Indices de permutation stride-1 : swap paires adjacentes [1,0,3,2,5,4,7,6]
    const __m256i idx1 = _mm256_set_epi32(6, 7, 4, 5, 2, 3, 0, 1);
    // Indices de permutation stride-2 : [2,3,0,1,6,7,4,5]
    const __m256i idx2 = _mm256_set_epi32(4, 5, 6, 7, 0, 1, 2, 3);

    // --- Stage 1 : stride 1 ---
    const __m256i xp1  = _mm256_permutevar8x32_epi32(x, idx1);
    // Négation sélective des positions impaires via _mm256_sign_epi32
    const __m256i xn1  = _mm256_sign_epi32(xp1, sign_odd);
    const __m256i s1   = _mm256_add_epi32(x, xn1);

    // --- Stage 2 : stride 2 ---
    const __m256i s1p2 = _mm256_permutevar8x32_epi32(s1, idx2);
    const __m256i s1n2 = _mm256_sign_epi32(s1p2, sign_hi2);
    const __m256i s2   = _mm256_add_epi32(s1, s1n2);

    // --- Stage 3 : stride 4 (swap lanes 128 bits) ---
    // _mm256_permute2x128_si256 imm=0x01 : swap les deux lanes
    const __m256i s2p3 = _mm256_permute2x128_si256(s2, s2, 0x01);
    const __m256i s2n3 = _mm256_sign_epi32(s2p3, sign_hi4);
    const __m256i s3   = _mm256_add_epi32(s2, s2n3);

    return s3;
}

// ---------------------------------------------------------------------------
// Kernels hiérarchiques
// ---------------------------------------------------------------------------
inline void fwht16_avx2_i32(const __m256i A, const __m256i B, int32_t* y)
{
    __m256i sum, diff;
    avx2_butterfly_i32(A, B, sum, diff);
    avx2_store8_i32(y,     fwht8_avx2_i32(sum));
    avx2_store8_i32(y + 8, fwht8_avx2_i32(diff));
}

inline void fwht32_avx2_i32(
    const __m256i X0, const __m256i X1,
    const __m256i X2, const __m256i X3,
    int32_t* y)
{
    const __m256i A0 = _mm256_add_epi32(X0,X2), A1 = _mm256_add_epi32(X1,X3);
    const __m256i B0 = _mm256_sub_epi32(X0,X2), B1 = _mm256_sub_epi32(X1,X3);
    fwht16_avx2_i32(A0, A1, y);
    fwht16_avx2_i32(B0, B1, y + 16);
}

inline void fwht64_avx2_i32(
    const __m256i X0, const __m256i X1, const __m256i X2, const __m256i X3,
    const __m256i X4, const __m256i X5, const __m256i X6, const __m256i X7,
    int32_t* y)
{
    const __m256i A0 = _mm256_add_epi32(X0,X4), A1 = _mm256_add_epi32(X1,X5);
    const __m256i A2 = _mm256_add_epi32(X2,X6), A3 = _mm256_add_epi32(X3,X7);
    fwht32_avx2_i32(A0,A1,A2,A3, y);
    const __m256i B0 = _mm256_sub_epi32(X0,X4), B1 = _mm256_sub_epi32(X1,X5);
    const __m256i B2 = _mm256_sub_epi32(X2,X6), B3 = _mm256_sub_epi32(X3,X7);
    fwht32_avx2_i32(B0,B1,B2,B3, y + 32);
}

inline void fwht128_avx2_i32(
    const __m256i X0,  const __m256i X1,  const __m256i X2,  const __m256i X3,
    const __m256i X4,  const __m256i X5,  const __m256i X6,  const __m256i X7,
    const __m256i X8,  const __m256i X9,  const __m256i X10, const __m256i X11,
    const __m256i X12, const __m256i X13, const __m256i X14, const __m256i X15,
    int32_t* y)
{
    const __m256i A0 = _mm256_add_epi32(X0,X8),   A1 = _mm256_add_epi32(X1,X9);
    const __m256i A2 = _mm256_add_epi32(X2,X10),  A3 = _mm256_add_epi32(X3,X11);
    const __m256i A4 = _mm256_add_epi32(X4,X12),  A5 = _mm256_add_epi32(X5,X13);
    const __m256i A6 = _mm256_add_epi32(X6,X14),  A7 = _mm256_add_epi32(X7,X15);
    fwht64_avx2_i32(A0,A1,A2,A3,A4,A5,A6,A7, y);
    const __m256i B0 = _mm256_sub_epi32(X0,X8),   B1 = _mm256_sub_epi32(X1,X9);
    const __m256i B2 = _mm256_sub_epi32(X2,X10),  B3 = _mm256_sub_epi32(X3,X11);
    const __m256i B4 = _mm256_sub_epi32(X4,X12),  B5 = _mm256_sub_epi32(X5,X13);
    const __m256i B6 = _mm256_sub_epi32(X6,X14),  B7 = _mm256_sub_epi32(X7,X15);
    fwht64_avx2_i32(B0,B1,B2,B3,B4,B5,B6,B7, y + 64);
}

// fwht256 : chargement unique par paire (évite le double-chargement)
inline void fwht256_avx2_i32(const int32_t* x, int32_t* y)
{
    __m256i S[16], D[16];
    for (int i = 0; i < 16; i++) {
        const __m256i A = avx2_load8_i32(x + i * 8);
        const __m256i B = avx2_load8_i32(x + 128 + i * 8);
        S[i] = _mm256_add_epi32(A, B);
        D[i] = _mm256_sub_epi32(A, B);
    }
    fwht128_avx2_i32(S[0],S[1],S[2],S[3],S[4],S[5],S[6],S[7],
                     S[8],S[9],S[10],S[11],S[12],S[13],S[14],S[15], y);
    fwht128_avx2_i32(D[0],D[1],D[2],D[3],D[4],D[5],D[6],D[7],
                     D[8],D[9],D[10],D[11],D[12],D[13],D[14],D[15], y+128);
}

// ---------------------------------------------------------------------------
// Spécialisations in-place
// ---------------------------------------------------------------------------
template <> inline void fwht_avx2_i32<8>(int32_t* x)
{
    avx2_store8_i32(x, fwht8_avx2_i32(avx2_load8_i32(x)));
}

template <> inline void fwht_avx2_i32<16>(int32_t* x)
{
    fwht16_avx2_i32(avx2_load8_i32(x), avx2_load8_i32(x+8), x);
}

template <> inline void fwht_avx2_i32<32>(int32_t* x)
{
    fwht32_avx2_i32(
        avx2_load8_i32(x),    avx2_load8_i32(x+8),
        avx2_load8_i32(x+16), avx2_load8_i32(x+24), x);
}

template <> inline void fwht_avx2_i32<64>(int32_t* x)
{
    fwht64_avx2_i32(
        avx2_load8_i32(x),    avx2_load8_i32(x+8),
        avx2_load8_i32(x+16), avx2_load8_i32(x+24),
        avx2_load8_i32(x+32), avx2_load8_i32(x+40),
        avx2_load8_i32(x+48), avx2_load8_i32(x+56), x);
}

template <> inline void fwht_avx2_i32<128>(int32_t* x)
{
    fwht128_avx2_i32(
        avx2_load8_i32(x),     avx2_load8_i32(x+8),
        avx2_load8_i32(x+16),  avx2_load8_i32(x+24),
        avx2_load8_i32(x+32),  avx2_load8_i32(x+40),
        avx2_load8_i32(x+48),  avx2_load8_i32(x+56),
        avx2_load8_i32(x+64),  avx2_load8_i32(x+72),
        avx2_load8_i32(x+80),  avx2_load8_i32(x+88),
        avx2_load8_i32(x+96),  avx2_load8_i32(x+104),
        avx2_load8_i32(x+112), avx2_load8_i32(x+120), x);
}

template <> inline void fwht_avx2_i32<256>(int32_t* x)
{
    fwht256_avx2_i32(x, x);
}

template <> inline void fwht_avx2_i32<512>(int32_t* x)
{
    constexpr int half = 256;
    for (int i = 0; i < half; i += 8) {
        const __m256i A = avx2_load8_i32(x + i);
        const __m256i B = avx2_load8_i32(x + i + half);
        avx2_store8_i32(x + i,        _mm256_add_epi32(A, B));
        avx2_store8_i32(x + i + half, _mm256_sub_epi32(A, B));
    }
    fwht_avx2_i32<256>(x);
    fwht_avx2_i32<256>(x + half);
}

template <> inline void fwht_avx2_i32<1024>(int32_t* x)
{
    constexpr int half = 512;
    for (int i = 0; i < half; i += 8) {
        const __m256i A = avx2_load8_i32(x + i);
        const __m256i B = avx2_load8_i32(x + i + half);
        avx2_store8_i32(x + i,        _mm256_add_epi32(A, B));
        avx2_store8_i32(x + i + half, _mm256_sub_epi32(A, B));
    }
    fwht_avx2_i32<512>(x);
    fwht_avx2_i32<512>(x + half);
}

template <> inline void fwht_avx2_i32<2048>(int32_t* x)
{
    constexpr int half = 1024;
    for (int i = 0; i < half; i += 8) {
        const __m256i A = avx2_load8_i32(x + i);
        const __m256i B = avx2_load8_i32(x + i + half);
        avx2_store8_i32(x + i,        _mm256_add_epi32(A, B));
        avx2_store8_i32(x + i + half, _mm256_sub_epi32(A, B));
    }
    fwht_avx2_i32<1024>(x);
    fwht_avx2_i32<1024>(x + half);
}

template <> inline void fwht_avx2_i32<4096>(int32_t* x)
{
    constexpr int half = 2048;
    for (int i = 0; i < half; i += 8) {
        const __m256i A = avx2_load8_i32(x + i);
        const __m256i B = avx2_load8_i32(x + i + half);
        avx2_store8_i32(x + i,        _mm256_add_epi32(A, B));
        avx2_store8_i32(x + i + half, _mm256_sub_epi32(A, B));
    }
    fwht_avx2_i32<2048>(x);
    fwht_avx2_i32<2048>(x + half);
}

#endif // __AVX2__
