/**
  Copyright (c) 2012-2015 "Bordeaux INP, Bertrand LE GAL"

  AVX2 SIMD — WHT out-of-place sur int32_t.
  Signature: fwht_avx2_i32_out<N>(int32_t* dst, const int32_t* src)
*/
#pragma once
#ifdef __AVX2__
#include <immintrin.h>
#include "fwht_avx2_i32.hpp"

template <uint16_t galois_size>
inline void fwht_avx2_i32_out(int32_t* /*dst*/, const int32_t* /*src*/)
{
    static_assert(galois_size == 0,
        "fwht_avx2_i32_out<N>: unsupported galois_size. "
        "Supported: 8,16,32,64,128,256,512,1024,2048,4096.");
}

template <> inline void fwht_avx2_i32_out<8>(int32_t* dst, const int32_t* src)
{
    avx2_store8_i32(dst, fwht8_avx2_i32(avx2_load8_i32(src)));
}

template <> inline void fwht_avx2_i32_out<16>(int32_t* dst, const int32_t* src)
{
    fwht16_avx2_i32(avx2_load8_i32(src), avx2_load8_i32(src+8), dst);
}

template <> inline void fwht_avx2_i32_out<32>(int32_t* dst, const int32_t* src)
{
    fwht32_avx2_i32(
        avx2_load8_i32(src),    avx2_load8_i32(src+8),
        avx2_load8_i32(src+16), avx2_load8_i32(src+24), dst);
}

template <> inline void fwht_avx2_i32_out<64>(int32_t* dst, const int32_t* src)
{
    fwht64_avx2_i32(
        avx2_load8_i32(src),    avx2_load8_i32(src+8),
        avx2_load8_i32(src+16), avx2_load8_i32(src+24),
        avx2_load8_i32(src+32), avx2_load8_i32(src+40),
        avx2_load8_i32(src+48), avx2_load8_i32(src+56), dst);
}

template <> inline void fwht_avx2_i32_out<128>(int32_t* dst, const int32_t* src)
{
    fwht128_avx2_i32(
        avx2_load8_i32(src),     avx2_load8_i32(src+8),
        avx2_load8_i32(src+16),  avx2_load8_i32(src+24),
        avx2_load8_i32(src+32),  avx2_load8_i32(src+40),
        avx2_load8_i32(src+48),  avx2_load8_i32(src+56),
        avx2_load8_i32(src+64),  avx2_load8_i32(src+72),
        avx2_load8_i32(src+80),  avx2_load8_i32(src+88),
        avx2_load8_i32(src+96),  avx2_load8_i32(src+104),
        avx2_load8_i32(src+112), avx2_load8_i32(src+120), dst);
}

template <> inline void fwht_avx2_i32_out<256>(int32_t* dst, const int32_t* src)
{
    fwht256_avx2_i32(src, dst);
}

template <> inline void fwht_avx2_i32_out<512>(int32_t* dst, const int32_t* src)
{
    constexpr int half = 256;
    for (int i = 0; i < half; i += 8) {
        const __m256i A = avx2_load8_i32(src + i);
        const __m256i B = avx2_load8_i32(src + i + half);
        avx2_store8_i32(dst + i,        _mm256_add_epi32(A, B));
        avx2_store8_i32(dst + i + half, _mm256_sub_epi32(A, B));
    }
    fwht_avx2_i32<256>(dst);
    fwht_avx2_i32<256>(dst + half);
}

template <> inline void fwht_avx2_i32_out<1024>(int32_t* dst, const int32_t* src)
{
    constexpr int half = 512;
    for (int i = 0; i < half; i += 8) {
        const __m256i A = avx2_load8_i32(src + i);
        const __m256i B = avx2_load8_i32(src + i + half);
        avx2_store8_i32(dst + i,        _mm256_add_epi32(A, B));
        avx2_store8_i32(dst + i + half, _mm256_sub_epi32(A, B));
    }
    fwht_avx2_i32<512>(dst);
    fwht_avx2_i32<512>(dst + half);
}

template <> inline void fwht_avx2_i32_out<2048>(int32_t* dst, const int32_t* src)
{
    constexpr int half = 1024;
    for (int i = 0; i < half; i += 8) {
        const __m256i A = avx2_load8_i32(src + i);
        const __m256i B = avx2_load8_i32(src + i + half);
        avx2_store8_i32(dst + i,        _mm256_add_epi32(A, B));
        avx2_store8_i32(dst + i + half, _mm256_sub_epi32(A, B));
    }
    fwht_avx2_i32<1024>(dst);
    fwht_avx2_i32<1024>(dst + half);
}

template <> inline void fwht_avx2_i32_out<4096>(int32_t* dst, const int32_t* src)
{
    constexpr int half = 2048;
    for (int i = 0; i < half; i += 8) {
        const __m256i A = avx2_load8_i32(src + i);
        const __m256i B = avx2_load8_i32(src + i + half);
        avx2_store8_i32(dst + i,        _mm256_add_epi32(A, B));
        avx2_store8_i32(dst + i + half, _mm256_sub_epi32(A, B));
    }
    fwht_avx2_i32<2048>(dst);
    fwht_avx2_i32<2048>(dst + half);
}

#endif // __AVX2__
