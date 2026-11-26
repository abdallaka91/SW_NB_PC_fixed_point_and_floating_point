/**
  Copyright (c) 2012-2015 "Bordeaux INP, Bertrand LE GAL"

  AVX2 SIMD — WHT out-of-place sur float.
  Signature: fwht_avx2_f32_out<N>(float* dst, const float* src)
  - src jamais modifié, dst et src ne doivent pas se chevaucher.
*/
#pragma once
#ifdef __AVX2__
#include <immintrin.h>
#include "fwht_avx2_f32.hpp"

template <uint16_t galois_size>
inline void fwht_avx2_f32_out(float* /*dst*/, const float* /*src*/)
{
    static_assert(galois_size == 0,
        "fwht_avx2_f32_out<N>: unsupported galois_size. "
        "Supported: 8,16,32,64,128,256,512,1024,2048,4096.");
}

template <> inline void fwht_avx2_f32_out<8>(float* dst, const float* src)
{
    avx2_store8_f32(dst, fwht8_avx2_f32(avx2_load8_f32(src)));
}

template <> inline void fwht_avx2_f32_out<16>(float* dst, const float* src)
{
    fwht16_avx2_f32(avx2_load8_f32(src), avx2_load8_f32(src+8), dst);
}

template <> inline void fwht_avx2_f32_out<32>(float* dst, const float* src)
{
    fwht32_avx2_f32(
        avx2_load8_f32(src),    avx2_load8_f32(src+8),
        avx2_load8_f32(src+16), avx2_load8_f32(src+24), dst);
}

template <> inline void fwht_avx2_f32_out<64>(float* dst, const float* src)
{
    fwht64_avx2_f32(
        avx2_load8_f32(src),    avx2_load8_f32(src+8),
        avx2_load8_f32(src+16), avx2_load8_f32(src+24),
        avx2_load8_f32(src+32), avx2_load8_f32(src+40),
        avx2_load8_f32(src+48), avx2_load8_f32(src+56), dst);
}

template <> inline void fwht_avx2_f32_out<128>(float* dst, const float* src)
{
    fwht128_avx2_f32(
        avx2_load8_f32(src),     avx2_load8_f32(src+8),
        avx2_load8_f32(src+16),  avx2_load8_f32(src+24),
        avx2_load8_f32(src+32),  avx2_load8_f32(src+40),
        avx2_load8_f32(src+48),  avx2_load8_f32(src+56),
        avx2_load8_f32(src+64),  avx2_load8_f32(src+72),
        avx2_load8_f32(src+80),  avx2_load8_f32(src+88),
        avx2_load8_f32(src+96),  avx2_load8_f32(src+104),
        avx2_load8_f32(src+112), avx2_load8_f32(src+120), dst);
}

template <> inline void fwht_avx2_f32_out<256>(float* dst, const float* src)
{
    // Chargement unique par paire, butterfly simultané
    fwht256_avx2_f32(src, dst);
}

// Pour 512+ : butterfly initial src→dst, puis in-place sur dst
template <> inline void fwht_avx2_f32_out<512>(float* dst, const float* src)
{
    constexpr int half = 256;
    for (int i = 0; i < half; i += 8) {
        const __m256 A = avx2_load8_f32(src + i);
        const __m256 B = avx2_load8_f32(src + i + half);
        avx2_store8_f32(dst + i,        _mm256_add_ps(A, B));
        avx2_store8_f32(dst + i + half, _mm256_sub_ps(A, B));
    }
    fwht_avx2_f32<256>(dst);
    fwht_avx2_f32<256>(dst + half);
}

template <> inline void fwht_avx2_f32_out<1024>(float* dst, const float* src)
{
    constexpr int half = 512;
    for (int i = 0; i < half; i += 8) {
        const __m256 A = avx2_load8_f32(src + i);
        const __m256 B = avx2_load8_f32(src + i + half);
        avx2_store8_f32(dst + i,        _mm256_add_ps(A, B));
        avx2_store8_f32(dst + i + half, _mm256_sub_ps(A, B));
    }
    fwht_avx2_f32<512>(dst);
    fwht_avx2_f32<512>(dst + half);
}

template <> inline void fwht_avx2_f32_out<2048>(float* dst, const float* src)
{
    constexpr int half = 1024;
    for (int i = 0; i < half; i += 8) {
        const __m256 A = avx2_load8_f32(src + i);
        const __m256 B = avx2_load8_f32(src + i + half);
        avx2_store8_f32(dst + i,        _mm256_add_ps(A, B));
        avx2_store8_f32(dst + i + half, _mm256_sub_ps(A, B));
    }
    fwht_avx2_f32<1024>(dst);
    fwht_avx2_f32<1024>(dst + half);
}

template <> inline void fwht_avx2_f32_out<4096>(float* dst, const float* src)
{
    constexpr int half = 2048;
    for (int i = 0; i < half; i += 8) {
        const __m256 A = avx2_load8_f32(src + i);
        const __m256 B = avx2_load8_f32(src + i + half);
        avx2_store8_f32(dst + i,        _mm256_add_ps(A, B));
        avx2_store8_f32(dst + i + half, _mm256_sub_ps(A, B));
    }
    fwht_avx2_f32<2048>(dst);
    fwht_avx2_f32<2048>(dst + half);
}

#endif // __AVX2__
