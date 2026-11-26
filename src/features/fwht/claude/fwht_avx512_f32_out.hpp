/**
  Copyright (c) 2012-2015 "Bordeaux INP, Bertrand LE GAL"

  AVX-512 SIMD — WHT out-of-place sur float.
  Signature: fwht_avx512_f32_out<N>(float* dst, const float* src)
*/
#pragma once
#ifdef __AVX512F__
#include <immintrin.h>
#include "fwht_avx512_f32.hpp"

template <uint16_t galois_size>
inline void fwht_avx512_f32_out(float* /*dst*/, const float* /*src*/)
{
    static_assert(galois_size == 0,
        "fwht_avx512_f32_out<N>: unsupported galois_size. "
        "Supported: 8,16,32,64,128,256,512,1024,2048,4096.");
}

template <> inline void fwht_avx512_f32_out<8>(float* dst, const float* src)
{
    fwht_avx512_f32<8>(dst);  // copie + WHT-8 via __m256 dégradé
    // Note : pour N=8 on copie d'abord
    __builtin_memcpy(dst, src, 8 * sizeof(float));
    fwht_avx512_f32<8>(dst);
}

template <> inline void fwht_avx512_f32_out<16>(float* dst, const float* src)
{
    avx512_store16_f32(dst, fwht16_avx512_f32(avx512_load16_f32(src)));
}

template <> inline void fwht_avx512_f32_out<32>(float* dst, const float* src)
{
    fwht32_avx512_f32(
        avx512_load16_f32(src), avx512_load16_f32(src+16), dst);
}

template <> inline void fwht_avx512_f32_out<64>(float* dst, const float* src)
{
    fwht64_avx512_f32(
        avx512_load16_f32(src),    avx512_load16_f32(src+16),
        avx512_load16_f32(src+32), avx512_load16_f32(src+48), dst);
}

template <> inline void fwht_avx512_f32_out<128>(float* dst, const float* src)
{
    fwht128_avx512_f32(
        avx512_load16_f32(src),    avx512_load16_f32(src+16),
        avx512_load16_f32(src+32), avx512_load16_f32(src+48),
        avx512_load16_f32(src+64), avx512_load16_f32(src+80),
        avx512_load16_f32(src+96), avx512_load16_f32(src+112), dst);
}

template <> inline void fwht_avx512_f32_out<256>(float* dst, const float* src)
{
    fwht256_avx512_f32(
        avx512_load16_f32(src),     avx512_load16_f32(src+16),
        avx512_load16_f32(src+32),  avx512_load16_f32(src+48),
        avx512_load16_f32(src+64),  avx512_load16_f32(src+80),
        avx512_load16_f32(src+96),  avx512_load16_f32(src+112),
        avx512_load16_f32(src+128), avx512_load16_f32(src+144),
        avx512_load16_f32(src+160), avx512_load16_f32(src+176),
        avx512_load16_f32(src+192), avx512_load16_f32(src+208),
        avx512_load16_f32(src+224), avx512_load16_f32(src+240), dst);
}

template <> inline void fwht_avx512_f32_out<512>(float* dst, const float* src)
{
    fwht512_flat_avx512_f32(src, dst);
}

template <> inline void fwht_avx512_f32_out<1024>(float* dst, const float* src)
{
    constexpr int half = 512;
    for (int i = 0; i < half; i += 16) {
        const __m512 A = avx512_load16_f32(src + i);
        const __m512 B = avx512_load16_f32(src + i + half);
        avx512_store16_f32(dst + i,        _mm512_add_ps(A, B));
        avx512_store16_f32(dst + i + half, _mm512_sub_ps(A, B));
    }
    fwht_avx512_f32<512>(dst);
    fwht_avx512_f32<512>(dst + half);
}

template <> inline void fwht_avx512_f32_out<2048>(float* dst, const float* src)
{
    constexpr int half = 1024;
    for (int i = 0; i < half; i += 16) {
        const __m512 A = avx512_load16_f32(src + i);
        const __m512 B = avx512_load16_f32(src + i + half);
        avx512_store16_f32(dst + i,        _mm512_add_ps(A, B));
        avx512_store16_f32(dst + i + half, _mm512_sub_ps(A, B));
    }
    fwht_avx512_f32<1024>(dst);
    fwht_avx512_f32<1024>(dst + half);
}

template <> inline void fwht_avx512_f32_out<4096>(float* dst, const float* src)
{
    constexpr int half = 2048;
    for (int i = 0; i < half; i += 16) {
        const __m512 A = avx512_load16_f32(src + i);
        const __m512 B = avx512_load16_f32(src + i + half);
        avx512_store16_f32(dst + i,        _mm512_add_ps(A, B));
        avx512_store16_f32(dst + i + half, _mm512_sub_ps(A, B));
    }
    fwht_avx512_f32<2048>(dst);
    fwht_avx512_f32<2048>(dst + half);
}

#endif // __AVX512F__
