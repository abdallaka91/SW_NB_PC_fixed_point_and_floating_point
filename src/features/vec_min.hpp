#pragma once
#include <cstdint>
//
//
//
//
//
#if defined(__ARM_NEON__) || defined(__ARM_NEON)
#include <arm_neon.h>

template <size_t N>
inline float vec_min(const float* __restrict__ data) {
    //static_assert(N >= 4 && N <= 4096, "N invalide");
    static_assert((N & (N - 1)) == 0, "puissance de 2 requise");

    float32x4_t vmin0 = vld1q_f32(data);
    float32x4_t vmin1 = vld1q_f32(data + 4);

#pragma unroll
    for (size_t i = 8; i < N; i += 8) {
        float32x4_t v0 = vld1q_f32(data + i);
        float32x4_t v1 = vld1q_f32(data + i + 4);

        vmin0 = vminq_f32(vmin0, v0);
        vmin1 = vminq_f32(vmin1, v1);
    }

    float32x4_t vmin = vminq_f32(vmin0, vmin1);
    return vminvq_f32(vmin);
}
//
template <size_t N>
inline float vec_min(const uint32_t* __restrict__ data) {
    //static_assert(N >= 4 && N <= 4096, "N invalide");
    static_assert((N & (N - 1)) == 0, "puissance de 2 requise");

    uint32x4_t vmin0 = vld1q_u32(data);
    uint32x4_t vmin1 = vld1q_u32(data + 4);

#pragma unroll
    for (size_t i = 8; i < N; i += 8) {
        uint32x4_t v0 = vld1q_u32(data + i);
        uint32x4_t v1 = vld1q_u32(data + i + 4);

        vmin0 = vminq_u32(vmin0, v0);
        vmin1 = vminq_u32(vmin1, v1);
    }

    float32x4_t vmin = vminq_u32(vmin0, vmin1);
    return vminvq_u32(vmin);
}
//
template <size_t N>
inline uint16_t vec_min(const uint16_t* data) {
    //static_assert(N >= 16 && N <= 4096, "N >= 16 requis ici");
    static_assert((N & (N - 1)) == 0, "puissance de 2 requise");

    uint16x8_t vmin0 = vld1q_u16(data);
    uint16x8_t vmin1 = vld1q_u16(data + 8);

#pragma unroll
    for (size_t i = 16; i < N; i += 16) {
        uint16x8_t v0 = vld1q_u16(data + i);
        uint16x8_t v1 = vld1q_u16(data + i + 8);

        vmin0 = vminq_u16(vmin0, v0);
        vmin1 = vminq_u16(vmin1, v1);
    }

    // Fusion finale
    uint16x8_t vmin = vminq_u16(vmin0, vmin1);
    return vminvq_u16(vmin);
}
//
template <size_t N>
inline uint8_t vec_min(const uint8_t* __restrict__ data) {
    //static_assert(N >= 16 && N <= 4096, "N invalide");
    static_assert((N & (N - 1)) == 0, "puissance de 2 requise");

    uint8x16_t vmin0 = vld1q_u8(data);
    uint8x16_t vmin1 = vld1q_u8(data + 16);

#pragma unroll
    for (size_t i = 32; i < N; i += 32) {
        uint8x16_t v0 = vld1q_u8(data + i);
        uint8x16_t v1 = vld1q_u8(data + i + 16);

        vmin0 = vminq_u8(vmin0, v0);
        vmin1 = vminq_u8(vmin1, v1);
    }

    uint8x16_t vmin = vminq_u8(vmin0, vmin1);
    return vminvq_u8(vmin);
}
//
#endif
#if defined(__AVX2__)
#include <immintrin.h>

// ================= FLOAT =================
template <size_t N>
inline float vec_min(const float* __restrict__ data) {
    static_assert((N & (N - 1)) == 0, "puissance de 2 requise");

    __m256 vmin0 = _mm256_loadu_ps(data);
    __m256 vmin1 = _mm256_loadu_ps(data + 8);

#pragma unroll
    for (size_t i = 16; i < N; i += 16) {
        __m256 v0 = _mm256_loadu_ps(data + i);
        __m256 v1 = _mm256_loadu_ps(data + i + 8);

        vmin0 = _mm256_min_ps(vmin0, v0);
        vmin1 = _mm256_min_ps(vmin1, v1);
    }

    __m256 vmin = _mm256_min_ps(vmin0, vmin1);

    // réduction horizontale
    __m128 low  = _mm256_castps256_ps128(vmin);
    __m128 high = _mm256_extractf128_ps(vmin, 1);
    __m128 min128 = _mm_min_ps(low, high);

    min128 = _mm_min_ps(min128, _mm_movehl_ps(min128, min128));
    min128 = _mm_min_ps(min128, _mm_shuffle_ps(min128, min128, 1));

    return _mm_cvtss_f32(min128);
}

// ================= UINT32 =================
template <size_t N>
inline uint32_t vec_min(const uint32_t* __restrict__ data) {
    static_assert((N & (N - 1)) == 0, "puissance de 2 requise");

    __m256i vmin0 = _mm256_loadu_si256((__m256i const*)data);
    __m256i vmin1 = _mm256_loadu_si256((__m256i const*)(data + 8));

#pragma unroll
    for (size_t i = 16; i < N; i += 16) {
        __m256i v0 = _mm256_loadu_si256((__m256i const*)(data + i));
        __m256i v1 = _mm256_loadu_si256((__m256i const*)(data + i + 8));

        vmin0 = _mm256_min_epu32(vmin0, v0);
        vmin1 = _mm256_min_epu32(vmin1, v1);
    }

    __m256i vmin = _mm256_min_epu32(vmin0, vmin1);

    __m128i low  = _mm256_castsi256_si128(vmin);
    __m128i high = _mm256_extracti128_si256(vmin, 1);
    __m128i min128 = _mm_min_epu32(low, high);

    min128 = _mm_min_epu32(min128, _mm_shuffle_epi32(min128, _MM_SHUFFLE(2,3,0,1)));
    min128 = _mm_min_epu32(min128, _mm_shuffle_epi32(min128, _MM_SHUFFLE(1,0,3,2)));

    return _mm_cvtsi128_si32(min128);
}

// ================= UINT16 =================
template <size_t N>
inline uint16_t vec_min(const uint16_t* __restrict__ data) {
    static_assert((N & (N - 1)) == 0, "puissance de 2 requise");

    __m256i vmin0 = _mm256_loadu_si256((__m256i const*)data);
    __m256i vmin1 = _mm256_loadu_si256((__m256i const*)(data + 16));

#pragma unroll
    for (size_t i = 32; i < N; i += 32) {
        __m256i v0 = _mm256_loadu_si256((__m256i const*)(data + i));
        __m256i v1 = _mm256_loadu_si256((__m256i const*)(data + i + 16));

        vmin0 = _mm256_min_epu16(vmin0, v0);
        vmin1 = _mm256_min_epu16(vmin1, v1);
    }

    __m256i vmin = _mm256_min_epu16(vmin0, vmin1);

    __m128i low  = _mm256_castsi256_si128(vmin);
    __m128i high = _mm256_extracti128_si256(vmin, 1);
    __m128i min128 = _mm_min_epu16(low, high);

    min128 = _mm_min_epu16(min128, _mm_shuffle_epi32(min128, _MM_SHUFFLE(2,3,0,1)));
    min128 = _mm_min_epu16(min128, _mm_shuffle_epi32(min128, _MM_SHUFFLE(1,0,3,2)));

    return (uint16_t)_mm_extract_epi16(min128, 0);
}

// ================= UINT8 =================
template <size_t N>
inline uint8_t vec_min(const uint8_t* __restrict__ data) {
    static_assert((N & (N - 1)) == 0, "puissance de 2 requise");

    __m256i vmin0 = _mm256_loadu_si256((__m256i const*)data);
    __m256i vmin1 = _mm256_loadu_si256((__m256i const*)(data + 32));

#pragma unroll
    for (size_t i = 64; i < N; i += 64) {
        __m256i v0 = _mm256_loadu_si256((__m256i const*)(data + i));
        __m256i v1 = _mm256_loadu_si256((__m256i const*)(data + i + 32));

        vmin0 = _mm256_min_epu8(vmin0, v0);
        vmin1 = _mm256_min_epu8(vmin1, v1);
    }

    __m256i vmin = _mm256_min_epu8(vmin0, vmin1);

    __m128i low  = _mm256_castsi256_si128(vmin);
    __m128i high = _mm256_extracti128_si256(vmin, 1);
    __m128i min128 = _mm_min_epu8(low, high);

    min128 = _mm_min_epu8(min128, _mm_shuffle_epi32(min128, _MM_SHUFFLE(2,3,0,1)));
    min128 = _mm_min_epu8(min128, _mm_shuffle_epi32(min128, _MM_SHUFFLE(1,0,3,2)));

    return (uint8_t)_mm_extract_epi8(min128, 0);
}
#endif
