/**
  Copyright (c) 2012-2015 "Bordeaux INP, Bertrand LE GAL"

  AVX-512 SIMD — WHT out-of-place sur int32_t.
  Signature: fwht_avx512_i32_out<N>(int32_t* dst, const int32_t* src)
  - src jamais modifié, dst et src ne doivent pas se chevaucher.
*/
#pragma once
#ifdef __AVX512F__
#include <immintrin.h>
#include "fwht_avx512_i32.hpp"

template <uint16_t galois_size>
inline void fwht_avx512_i32_out(int32_t* /*dst*/, const int32_t* /*src*/)
{
    static_assert(galois_size == 0,
        "fwht_avx512_i32_out<N>: unsupported galois_size. "
        "Supported: 8,16,32,64,128,256,512,1024,2048,4096.");
}

template <> inline void fwht_avx512_i32_out<8>(int32_t* dst, const int32_t* src)
{
    __builtin_memcpy(dst, src, 8 * sizeof(int32_t));
    fwht_avx512_i32<8>(dst);
}

template <> inline void fwht_avx512_i32_out<16>(int32_t* dst, const int32_t* src)
{
    avx512_store16_i32(dst, fwht16_avx512_i32(avx512_load16_i32(src)));
}

template <> inline void fwht_avx512_i32_out<32>(int32_t* dst, const int32_t* src)
{
    fwht32_avx512_i32(
        avx512_load16_i32(src), avx512_load16_i32(src + 16), dst);
}

template <> inline void fwht_avx512_i32_out<64>(int32_t* dst, const int32_t* src)
{
    fwht64_avx512_i32(
        avx512_load16_i32(src),      avx512_load16_i32(src + 16),
        avx512_load16_i32(src + 32), avx512_load16_i32(src + 48), dst);
}

template <> inline void fwht_avx512_i32_out<128>(int32_t* dst, const int32_t* src)
{
    fwht128_avx512_i32(
        avx512_load16_i32(src),      avx512_load16_i32(src + 16),
        avx512_load16_i32(src + 32), avx512_load16_i32(src + 48),
        avx512_load16_i32(src + 64), avx512_load16_i32(src + 80),
        avx512_load16_i32(src + 96), avx512_load16_i32(src + 112), dst);
}

template <> inline void fwht_avx512_i32_out<256>(int32_t* dst, const int32_t* src)
{
    fwht256_avx512_i32(
        avx512_load16_i32(src),       avx512_load16_i32(src + 16),
        avx512_load16_i32(src + 32),  avx512_load16_i32(src + 48),
        avx512_load16_i32(src + 64),  avx512_load16_i32(src + 80),
        avx512_load16_i32(src + 96),  avx512_load16_i32(src + 112),
        avx512_load16_i32(src + 128), avx512_load16_i32(src + 144),
        avx512_load16_i32(src + 160), avx512_load16_i32(src + 176),
        avx512_load16_i32(src + 192), avx512_load16_i32(src + 208),
        avx512_load16_i32(src + 224), avx512_load16_i32(src + 240), dst);
}

template <> inline void fwht_avx512_i32_out<512>(int32_t* dst, const int32_t* src)
{
    // Chargement unique src, écriture dans dst, puis in-place sur dst
    fwht512_flat_avx512_i32(src, dst);
}

template <> inline void fwht_avx512_i32_out<1024>(int32_t* dst, const int32_t* src)
{
    constexpr int half = 512;
    for (int i = 0; i < half; i += 16) {
        const __m512i A = avx512_load16_i32(src + i);
        const __m512i B = avx512_load16_i32(src + i + half);
        avx512_store16_i32(dst + i,        _mm512_add_epi32(A, B));
        avx512_store16_i32(dst + i + half, _mm512_sub_epi32(A, B));
    }
    fwht_avx512_i32<512>(dst);
    fwht_avx512_i32<512>(dst + half);
}

template <> inline void fwht_avx512_i32_out<2048>(int32_t* dst, const int32_t* src)
{
    constexpr int half = 1024;
    for (int i = 0; i < half; i += 16) {
        const __m512i A = avx512_load16_i32(src + i);
        const __m512i B = avx512_load16_i32(src + i + half);
        avx512_store16_i32(dst + i,        _mm512_add_epi32(A, B));
        avx512_store16_i32(dst + i + half, _mm512_sub_epi32(A, B));
    }
    fwht_avx512_i32<1024>(dst);
    fwht_avx512_i32<1024>(dst + half);
}

template <> inline void fwht_avx512_i32_out<4096>(int32_t* dst, const int32_t* src)
{
    constexpr int half = 2048;
    for (int i = 0; i < half; i += 16) {
        const __m512i A = avx512_load16_i32(src + i);
        const __m512i B = avx512_load16_i32(src + i + half);
        avx512_store16_i32(dst + i,        _mm512_add_epi32(A, B));
        avx512_store16_i32(dst + i + half, _mm512_sub_epi32(A, B));
    }
    fwht_avx512_i32<2048>(dst);
    fwht_avx512_i32<2048>(dst + half);
}

#endif // __AVX512F__
