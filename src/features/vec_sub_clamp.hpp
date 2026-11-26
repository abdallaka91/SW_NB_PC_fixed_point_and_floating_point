#pragma once
#include <cstddef>
#include <cstdint>
//
#if defined(__ARM_NEON__) || defined(__ARM_NEON)
#include <arm_neon.h>
template <size_t N>
inline void vec_sub_clamp(
    float* __restrict__ src_dst,
    float min_val,
    float clamp)
{
    static_assert(N >= 4 && N <= 4096, "N invalide");
    static_assert((N & (N - 1)) == 0, "puissance de 2 requise");

    const float32x4_t vminval = vdupq_n_f32(min_val);
    const float32x4_t vclamp  = vdupq_n_f32(clamp);

#pragma unroll
    for (size_t i = 0; i < N; i += 4) {
        const float32x4_t v = vld1q_f32(src_dst + i);
        const float32x4_t diff = vsubq_f32(v, vminval);
        const float32x4_t res = vminq_f32(diff, vclamp);
        vst1q_f32(src_dst + i, res);
    }
}
//
template <size_t N>
inline void vec_sub_clamp(
    uint32_t* __restrict__ src_dst,
    uint32_t min_val,
    uint32_t clamp)
{
    static_assert(N >= 4 && N <= 4096, "N invalide");
    static_assert((N & (N - 1)) == 0, "puissance de 2 requise");

    const uint32x4_t vminval = vdupq_n_u32(min_val);
    const uint32x4_t vclamp  = vdupq_n_u32(clamp);

#pragma unroll
    for (size_t i = 0; i < N; i += 4) {
        const uint32x4_t v = vld1q_u32(src_dst + i);
        const uint32x4_t diff = vqsubq_u32(v, vminval);
        const uint32x4_t res  = vminq_u32(diff, vclamp);
        vst1q_u32(src_dst + i, res);
    }
}
//
template <size_t N>
inline void vec_sub_clamp(
    uint16_t* __restrict__ src_dst,
    uint16_t min_val,
    uint16_t clamp)
{
    static_assert(N >= 4 && N <= 4096, "N invalide");
    static_assert((N & (N - 1)) == 0, "puissance de 2 requise");

    const uint16x8_t vminval = vdupq_n_u16(min_val);
    const uint16x8_t vclamp  = vdupq_n_u16(clamp);

#pragma unroll
    for (size_t i = 0; i < N; i += 8) {
        const uint16x8_t v = vld1q_u16(src_dst + i);
        const uint16x8_t diff = vqsubq_u16(v, vminval);
        const uint16x8_t res  = vminq_u16(diff, vclamp);
        vst1q_u16(src_dst + i, res);
    }
}
//
template <size_t N>
inline void vec_sub_clamp(
    uint8_t* __restrict__ src_dst,
    uint8_t min_val,
    uint8_t clamp)
{
    //static_assert(N >= 16 && N <= 4096, "N invalide");
    static_assert((N & (N - 1)) == 0, "puissance de 2 requise");

    const uint8x16_t vminval = vdupq_n_u8(min_val);
    const uint8x16_t vclamp  = vdupq_n_u8(clamp);

#pragma unroll
    for (size_t i = 0; i < N; i += 16) {
        const uint8x16_t v    = vld1q_u8(src_dst + i);
        const uint8x16_t diff = vqsubq_u8(v, vminval);
        const uint8x16_t res  = vminq_u8(diff, vclamp);
        vst1q_u8(src_dst + i, res);
    }
}
//
#endif
#if defined(__AVX2__)
#include <immintrin.h>

template <size_t N>
inline void vec_sub_clamp(
    float* __restrict__ src_dst,
    float min_val,
    float clamp)
{
    static_assert((N & (N - 1)) == 0, "puissance de 2 requise");

    constexpr size_t STEP = 32; // 4 x 8 floats

    __m256 vminval = _mm256_set1_ps(min_val);
    __m256 vclamp  = _mm256_set1_ps(clamp);

    float* ptr = src_dst;

#pragma unroll
    for (size_t i = 0; i < N; i += STEP) {

        _mm_prefetch((const char*)(ptr + 64), _MM_HINT_T0);

        __m256 v0 = _mm256_loadu_ps(ptr +  0);
        __m256 v1 = _mm256_loadu_ps(ptr +  8);
        __m256 v2 = _mm256_loadu_ps(ptr + 16);
        __m256 v3 = _mm256_loadu_ps(ptr + 24);

        v0 = _mm256_min_ps(_mm256_sub_ps(v0, vminval), vclamp);
        v1 = _mm256_min_ps(_mm256_sub_ps(v1, vminval), vclamp);
        v2 = _mm256_min_ps(_mm256_sub_ps(v2, vminval), vclamp);
        v3 = _mm256_min_ps(_mm256_sub_ps(v3, vminval), vclamp);

        _mm256_storeu_ps(ptr +  0, v0);
        _mm256_storeu_ps(ptr +  8, v1);
        _mm256_storeu_ps(ptr + 16, v2);
        _mm256_storeu_ps(ptr + 24, v3);

        ptr += STEP;
    }
}
template <size_t N>
inline void vec_sub_clamp(
    uint8_t* __restrict__ src_dst,
    uint8_t min_val,
    uint8_t clamp)
{
    constexpr size_t STEP = 128; // 4 x 32 bytes

    __m256i vminval = _mm256_set1_epi8(min_val);
    __m256i vclamp  = _mm256_set1_epi8(clamp);

    uint8_t* ptr = src_dst;

#pragma unroll
    for (size_t i = 0; i < N; i += STEP) {

        _mm_prefetch((const char*)(ptr + 256), _MM_HINT_T0);

        __m256i v0 = _mm256_loadu_si256((__m256i*)(ptr +  0));
        __m256i v1 = _mm256_loadu_si256((__m256i*)(ptr + 32));
        __m256i v2 = _mm256_loadu_si256((__m256i*)(ptr + 64));
        __m256i v3 = _mm256_loadu_si256((__m256i*)(ptr + 96));

        v0 = _mm256_min_epu8(_mm256_subs_epu8(v0, vminval), vclamp);
        v1 = _mm256_min_epu8(_mm256_subs_epu8(v1, vminval), vclamp);
        v2 = _mm256_min_epu8(_mm256_subs_epu8(v2, vminval), vclamp);
        v3 = _mm256_min_epu8(_mm256_subs_epu8(v3, vminval), vclamp);

        _mm256_storeu_si256((__m256i*)(ptr +  0), v0);
        _mm256_storeu_si256((__m256i*)(ptr + 32), v1);
        _mm256_storeu_si256((__m256i*)(ptr + 64), v2);
        _mm256_storeu_si256((__m256i*)(ptr + 96), v3);

        ptr += STEP;
    }
}
template <size_t N>
inline void vec_sub_clamp(
    uint16_t* __restrict__ src_dst,
    uint16_t min_val,
    uint16_t clamp)
{
    constexpr size_t STEP = 64; // 4 x 16

    __m256i vminval = _mm256_set1_epi16(min_val);
    __m256i vclamp  = _mm256_set1_epi16(clamp);

    uint16_t* ptr = src_dst;

#pragma unroll
    for (size_t i = 0; i < N; i += STEP) {

        _mm_prefetch((const char*)(ptr + 128), _MM_HINT_T0);

        __m256i v0 = _mm256_loadu_si256((__m256i*)(ptr +  0));
        __m256i v1 = _mm256_loadu_si256((__m256i*)(ptr + 16));
        __m256i v2 = _mm256_loadu_si256((__m256i*)(ptr + 32));
        __m256i v3 = _mm256_loadu_si256((__m256i*)(ptr + 48));

        v0 = _mm256_min_epu16(_mm256_subs_epu16(v0, vminval), vclamp);
        v1 = _mm256_min_epu16(_mm256_subs_epu16(v1, vminval), vclamp);
        v2 = _mm256_min_epu16(_mm256_subs_epu16(v2, vminval), vclamp);
        v3 = _mm256_min_epu16(_mm256_subs_epu16(v3, vminval), vclamp);

        _mm256_storeu_si256((__m256i*)(ptr +  0), v0);
        _mm256_storeu_si256((__m256i*)(ptr + 16), v1);
        _mm256_storeu_si256((__m256i*)(ptr + 32), v2);
        _mm256_storeu_si256((__m256i*)(ptr + 48), v3);

        ptr += STEP;
    }
}
template <size_t N>
inline void vec_sub_clamp(
    uint32_t* __restrict__ src_dst,
    uint32_t min_val,
    uint32_t clamp)
{
    constexpr size_t STEP = 32;

    __m256i vminval = _mm256_set1_epi32(min_val);
    __m256i vclamp  = _mm256_set1_epi32(clamp);
    __m256i vzero   = _mm256_setzero_si256();

    uint32_t* ptr = src_dst;

#pragma unroll
    for (size_t i = 0; i < N; i += STEP) {

        _mm_prefetch((const char*)(ptr + 64), _MM_HINT_T0);

        __m256i v0 = _mm256_loadu_si256((__m256i*)(ptr +  0));
        __m256i v1 = _mm256_loadu_si256((__m256i*)(ptr +  8));
        __m256i v2 = _mm256_loadu_si256((__m256i*)(ptr + 16));
        __m256i v3 = _mm256_loadu_si256((__m256i*)(ptr + 24));

        // diff = max(v - min_val, 0)
        __m256i d0 = _mm256_sub_epi32(v0, vminval);
        __m256i d1 = _mm256_sub_epi32(v1, vminval);
        __m256i d2 = _mm256_sub_epi32(v2, vminval);
        __m256i d3 = _mm256_sub_epi32(v3, vminval);

        d0 = _mm256_max_epu32(d0, vzero);
        d1 = _mm256_max_epu32(d1, vzero);
        d2 = _mm256_max_epu32(d2, vzero);
        d3 = _mm256_max_epu32(d3, vzero);

        d0 = _mm256_min_epu32(d0, vclamp);
        d1 = _mm256_min_epu32(d1, vclamp);
        d2 = _mm256_min_epu32(d2, vclamp);
        d3 = _mm256_min_epu32(d3, vclamp);

        _mm256_storeu_si256((__m256i*)(ptr +  0), d0);
        _mm256_storeu_si256((__m256i*)(ptr +  8), d1);
        _mm256_storeu_si256((__m256i*)(ptr + 16), d2);
        _mm256_storeu_si256((__m256i*)(ptr + 24), d3);

        ptr += STEP;
    }
}
#endif
//
//
//