#pragma once
//
// vec_max_i32.hpp
//
// Versions vectorisées de :
//   template <int gf_size>
//   void vec_max_i32(int32_t* s1, const int32_t seuil)
//   → s1[i] = max(s1[i], seuil)  pour i in [0, gf_size)
//
// Converti depuis vec_max.hpp (float) vers int32_t.
//
// Trois ISA couvertes dans le même fichier, sélectionnées à la compilation :
//   - ARM NEON   : vmaxq_s32  (4 int32_t par registre)
//   - x86 AVX2   : _mm256_max_epi32 (8 int32_t par registre)
//   - x86 AVX-512: _mm512_max_epi32 (16 int32_t par registre)
//   - Fallback scalaire si aucune ISA détectée
//
// Tailles supportées : gf_size ∈ {8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096}
// La boucle est déroulée ×4 pour maximiser le ILP du pipeline.
//
#include <cstdint>
#include <algorithm>

// ---------------------------------------------------------------------------
// Détection ISA
// ---------------------------------------------------------------------------
#if defined(__AVX512F__)
#  include <immintrin.h>
#  define VEC_MAX_I32_AVX512 1
#elif defined(__AVX2__)
#  include <immintrin.h>
#  define VEC_MAX_I32_AVX2 1
#elif defined(__ARM_NEON__) || defined(__ARM_NEON)
#  include <arm_neon.h>
#  define VEC_MAX_I32_NEON 1
#endif

// ---------------------------------------------------------------------------
// Primary template — static_assert pour tailles non supportées
// ---------------------------------------------------------------------------
template <int gf_size>
inline void vec_max(int32_t* /*s1*/, const int32_t /*seuil*/) noexcept
{
    static_assert(gf_size == 0,
        "vec_max<N>: unsupported gf_size. "
        "Supported: 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096.");
}

// ============================================================
//  ARM NEON — vmaxq_s32 (4 int32_t par registre)
// ============================================================
#if defined(VEC_MAX_I32_NEON)

#define VEC_MAX_I32_NEON_BODY(gf_size)                                        \
    const int32x4_t vseuil = vdupq_n_s32(seuil);                             \
    constexpr int vec    = 4;                                                  \
    constexpr int nv     = (gf_size) / vec;                                   \
    constexpr int unroll = 4;                                                  \
    constexpr int nu     = nv / unroll;                                        \
    constexpr int rem    = nv % unroll;                                        \
    int32_t* p = s1;                                                           \
    for (int i = 0; i < nu; i++, p += vec * unroll) {                         \
        int32x4_t v0 = vld1q_s32(p);                                           \
        int32x4_t v1 = vld1q_s32(p +  4);                                      \
        int32x4_t v2 = vld1q_s32(p +  8);                                      \
        int32x4_t v3 = vld1q_s32(p + 12);                                      \
        vst1q_s32(p,      vmaxq_s32(v0, vseuil));                              \
        vst1q_s32(p +  4, vmaxq_s32(v1, vseuil));                              \
        vst1q_s32(p +  8, vmaxq_s32(v2, vseuil));                              \
        vst1q_s32(p + 12, vmaxq_s32(v3, vseuil));                              \
    }                                                                          \
    for (int i = 0; i < rem; i++, p += vec)                                   \
        vst1q_s32(p, vmaxq_s32(vld1q_s32(p), vseuil));

template <> inline void vec_max<8>   (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_NEON_BODY(8)    }
template <> inline void vec_max<16>  (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_NEON_BODY(16)   }
template <> inline void vec_max<32>  (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_NEON_BODY(32)   }
template <> inline void vec_max<64>  (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_NEON_BODY(64)   }
template <> inline void vec_max<128> (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_NEON_BODY(128)  }
template <> inline void vec_max<256> (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_NEON_BODY(256)  }
template <> inline void vec_max<512> (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_NEON_BODY(512)  }
template <> inline void vec_max<1024>(int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_NEON_BODY(1024) }
template <> inline void vec_max<2048>(int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_NEON_BODY(2048) }
template <> inline void vec_max<4096>(int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_NEON_BODY(4096) }

#undef VEC_MAX_I32_NEON_BODY

// ============================================================
//  x86 AVX2 — _mm256_max_epi32 (8 int32_t par registre)
// ============================================================
#elif defined(VEC_MAX_I32_AVX2)

#define VEC_MAX_I32_AVX2_BODY(gf_size)                                        \
    const __m256i vseuil = _mm256_set1_epi32(seuil);                         \
    constexpr int vec    = 8;                                                  \
    constexpr int nv     = (gf_size) / vec;                                   \
    constexpr int unroll = 4;                                                  \
    constexpr int nu     = nv / unroll;                                        \
    constexpr int rem    = nv % unroll;                                        \
    int32_t* p = s1;                                                           \
    for (int i = 0; i < nu; i++, p += vec * unroll) {                         \
        __m256i v0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p));         \
        __m256i v1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p +  8));   \
        __m256i v2 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p + 16));   \
        __m256i v3 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p + 24));   \
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(p),      _mm256_max_epi32(v0, vseuil)); \
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(p +  8), _mm256_max_epi32(v1, vseuil)); \
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(p + 16), _mm256_max_epi32(v2, vseuil)); \
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(p + 24), _mm256_max_epi32(v3, vseuil)); \
    }                                                                          \
    for (int i = 0; i < rem; i++, p += vec) {                                 \
        __m256i v = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p));   \
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(p), _mm256_max_epi32(v, vseuil)); \
    }

template <> inline void vec_max<8>   (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX2_BODY(8)    }
template <> inline void vec_max<16>  (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX2_BODY(16)   }
template <> inline void vec_max<32>  (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX2_BODY(32)   }
template <> inline void vec_max<64>  (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX2_BODY(64)   }
template <> inline void vec_max<128> (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX2_BODY(128)  }
template <> inline void vec_max<256> (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX2_BODY(256)  }
template <> inline void vec_max<512> (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX2_BODY(512)  }
template <> inline void vec_max<1024>(int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX2_BODY(1024) }
template <> inline void vec_max<2048>(int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX2_BODY(2048) }
template <> inline void vec_max<4096>(int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX2_BODY(4096) }

#undef VEC_MAX_I32_AVX2_BODY

// ============================================================
//  x86 AVX-512 — _mm512_max_epi32 (16 int32_t par registre)
// ============================================================
#elif defined(VEC_MAX_I32_AVX512)

#define VEC_MAX_I32_AVX512_BODY(gf_size)                                      \
    const __m512i vseuil = _mm512_set1_epi32(seuil);                         \
    constexpr int vec    = 16;                                                 \
    constexpr int nv     = (gf_size) / vec;                                   \
    constexpr int unroll = 4;                                                  \
    constexpr int nu     = nv / unroll;                                        \
    constexpr int rem    = nv % unroll;                                        \
    int32_t* p = s1;                                                           \
    for (int i = 0; i < nu; i++, p += vec * unroll) {                         \
        __m512i v0 = _mm512_loadu_si512(reinterpret_cast<const __m512i*>(p));        \
        __m512i v1 = _mm512_loadu_si512(reinterpret_cast<const __m512i*>(p + 16));   \
        __m512i v2 = _mm512_loadu_si512(reinterpret_cast<const __m512i*>(p + 32));   \
        __m512i v3 = _mm512_loadu_si512(reinterpret_cast<const __m512i*>(p + 48));   \
        _mm512_storeu_si512(reinterpret_cast<__m512i*>(p),      _mm512_max_epi32(v0, vseuil)); \
        _mm512_storeu_si512(reinterpret_cast<__m512i*>(p + 16), _mm512_max_epi32(v1, vseuil)); \
        _mm512_storeu_si512(reinterpret_cast<__m512i*>(p + 32), _mm512_max_epi32(v2, vseuil)); \
        _mm512_storeu_si512(reinterpret_cast<__m512i*>(p + 48), _mm512_max_epi32(v3, vseuil)); \
    }                                                                          \
    for (int i = 0; i < rem; i++, p += vec) {                                 \
        __m512i v = _mm512_loadu_si512(reinterpret_cast<const __m512i*>(p));   \
        _mm512_storeu_si512(reinterpret_cast<__m512i*>(p), _mm512_max_epi32(v, vseuil)); \
    }

template <> inline void vec_max<8>   (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX512_BODY(8)    }
template <> inline void vec_max<16>  (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX512_BODY(16)   }
template <> inline void vec_max<32>  (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX512_BODY(32)   }
template <> inline void vec_max<64>  (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX512_BODY(64)   }
template <> inline void vec_max<128> (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX512_BODY(128)  }
template <> inline void vec_max<256> (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX512_BODY(256)  }
template <> inline void vec_max<512> (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX512_BODY(512)  }
template <> inline void vec_max<1024>(int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX512_BODY(1024) }
template <> inline void vec_max<2048>(int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX512_BODY(2048) }
template <> inline void vec_max<4096>(int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_AVX512_BODY(4096) }

#undef VEC_MAX_I32_AVX512_BODY

// ============================================================
//  Fallback scalaire
// ============================================================
#else

#define VEC_MAX_I32_SCALAR_BODY(gf_size)                                      \
    for (int i = 0; i < (gf_size); i++)                                       \
        s1[i] = std::max(s1[i], seuil);

template <> inline void vec_max<8>   (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_SCALAR_BODY(8)    }
template <> inline void vec_max<16>  (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_SCALAR_BODY(16)   }
template <> inline void vec_max<32>  (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_SCALAR_BODY(32)   }
template <> inline void vec_max<64>  (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_SCALAR_BODY(64)   }
template <> inline void vec_max<128> (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_SCALAR_BODY(128)  }
template <> inline void vec_max<256> (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_SCALAR_BODY(256)  }
template <> inline void vec_max<512> (int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_SCALAR_BODY(512)  }
template <> inline void vec_max<1024>(int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_SCALAR_BODY(1024) }
template <> inline void vec_max<2048>(int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_SCALAR_BODY(2048) }
template <> inline void vec_max<4096>(int32_t* s1, const int32_t seuil) noexcept { VEC_MAX_I32_SCALAR_BODY(4096) }

#undef VEC_MAX_I32_SCALAR_BODY

#endif // ISA selection

// ---------------------------------------------------------------------------
// Nettoyage
// ---------------------------------------------------------------------------
#undef VEC_MAX_I32_NEON
#undef VEC_MAX_I32_AVX2
#undef VEC_MAX_I32_AVX512