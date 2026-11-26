#pragma once
//
// vec_min.hpp
//
// Versions vectorisées de :
//   template <int gf_size>
//   void vec_min(float* s1, const float seuil)
//   → s1[i] = fminf(s1[i], seuil)  pour i in [0, gf_size)
//
// Trois ISA couvertes dans le même fichier, sélectionnées à la compilation :
//   - ARM NEON   : vminq_f32  (4 floats/cycle)
//   - x86 AVX2   : _mm256_min_ps (8 floats/cycle)
//   - x86 AVX-512: _mm512_min_ps (16 floats/cycle)
//   - Fallback scalaire si aucune ISA détectée
//
// Tailles supportées : gf_size ∈ {8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096}
// Déroulage ×4 pour maximiser le ILP du pipeline out-of-order.
//
#include <cmath>
#include <cstdint>

// ---------------------------------------------------------------------------
// Détection ISA
// ---------------------------------------------------------------------------
#if defined(__AVX512F__)
#  include <immintrin.h>
#  define VEC_MIN_AVX512 1
#elif defined(__AVX2__)
#  include <immintrin.h>
#  define VEC_MIN_AVX2 1
#elif defined(__ARM_NEON__) || defined(__ARM_NEON)
#  include <arm_neon.h>
#  define VEC_MIN_NEON 1
#endif

// ---------------------------------------------------------------------------
// Primary template — static_assert pour tailles non supportées
// ---------------------------------------------------------------------------
template <int gf_size>
inline void vec_min(float* /*s1*/, const float /*seuil*/) noexcept
{
    static_assert(gf_size == 0,
        "vec_min<N>: unsupported gf_size. "
        "Supported: 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096.");
}

// ============================================================
//  ARM NEON — vminq_f32 (4 floats par registre)
// ============================================================
#if defined(VEC_MIN_NEON)

#define VEC_MIN_NEON_BODY(gf_size)                                           \
    const float32x4_t vseuil = vdupq_n_f32(seuil);                          \
    constexpr int vec    = 4;                                                 \
    constexpr int nv     = (gf_size) / vec;                                  \
    constexpr int unroll = 4;                                                 \
    constexpr int nu     = nv / unroll;                                       \
    constexpr int rem    = nv % unroll;                                       \
    float* p = s1;                                                            \
    for (int i = 0; i < nu; i++, p += vec * unroll) {                        \
        float32x4_t v0 = vld1q_f32(p);                                        \
        float32x4_t v1 = vld1q_f32(p +  4);                                   \
        float32x4_t v2 = vld1q_f32(p +  8);                                   \
        float32x4_t v3 = vld1q_f32(p + 12);                                   \
        vst1q_f32(p,      vminq_f32(v0, vseuil));                             \
        vst1q_f32(p +  4, vminq_f32(v1, vseuil));                             \
        vst1q_f32(p +  8, vminq_f32(v2, vseuil));                             \
        vst1q_f32(p + 12, vminq_f32(v3, vseuil));                             \
    }                                                                         \
    for (int i = 0; i < rem; i++, p += vec) {                                 \
        vst1q_f32(p, vminq_f32(vld1q_f32(p), vseuil));                        \
    }

template <> inline void vec_min<8>   (float* s1, const float seuil) noexcept { VEC_MIN_NEON_BODY(8)    }
template <> inline void vec_min<16>  (float* s1, const float seuil) noexcept { VEC_MIN_NEON_BODY(16)   }
template <> inline void vec_min<32>  (float* s1, const float seuil) noexcept { VEC_MIN_NEON_BODY(32)   }
template <> inline void vec_min<64>  (float* s1, const float seuil) noexcept { VEC_MIN_NEON_BODY(64)   }
template <> inline void vec_min<128> (float* s1, const float seuil) noexcept { VEC_MIN_NEON_BODY(128)  }
template <> inline void vec_min<256> (float* s1, const float seuil) noexcept { VEC_MIN_NEON_BODY(256)  }
template <> inline void vec_min<512> (float* s1, const float seuil) noexcept { VEC_MIN_NEON_BODY(512)  }
template <> inline void vec_min<1024>(float* s1, const float seuil) noexcept { VEC_MIN_NEON_BODY(1024) }
template <> inline void vec_min<2048>(float* s1, const float seuil) noexcept { VEC_MIN_NEON_BODY(2048) }
template <> inline void vec_min<4096>(float* s1, const float seuil) noexcept { VEC_MIN_NEON_BODY(4096) }

#undef VEC_MIN_NEON_BODY

// ============================================================
//  x86 AVX2 — _mm256_min_ps (8 floats par registre)
// ============================================================
#elif defined(VEC_MIN_AVX2)

#define VEC_MIN_AVX2_BODY(gf_size)                                           \
    const __m256 vseuil = _mm256_set1_ps(seuil);                             \
    constexpr int vec    = 8;                                                  \
    constexpr int nv     = (gf_size) / vec;                                   \
    constexpr int unroll = 4;                                                  \
    constexpr int nu     = nv / unroll;                                        \
    constexpr int rem    = nv % unroll;                                        \
    float* p = s1;                                                             \
    for (int i = 0; i < nu; i++, p += vec * unroll) {                         \
        __m256 v0 = _mm256_loadu_ps(p);                                        \
        __m256 v1 = _mm256_loadu_ps(p +  8);                                   \
        __m256 v2 = _mm256_loadu_ps(p + 16);                                   \
        __m256 v3 = _mm256_loadu_ps(p + 24);                                   \
        _mm256_storeu_ps(p,      _mm256_min_ps(v0, vseuil));                   \
        _mm256_storeu_ps(p +  8, _mm256_min_ps(v1, vseuil));                   \
        _mm256_storeu_ps(p + 16, _mm256_min_ps(v2, vseuil));                   \
        _mm256_storeu_ps(p + 24, _mm256_min_ps(v3, vseuil));                   \
    }                                                                          \
    for (int i = 0; i < rem; i++, p += vec) {                                  \
        _mm256_storeu_ps(p, _mm256_min_ps(_mm256_loadu_ps(p), vseuil));        \
    }

template <> inline void vec_min<8>   (float* s1, const float seuil) noexcept { VEC_MIN_AVX2_BODY(8)    }
template <> inline void vec_min<16>  (float* s1, const float seuil) noexcept { VEC_MIN_AVX2_BODY(16)   }
template <> inline void vec_min<32>  (float* s1, const float seuil) noexcept { VEC_MIN_AVX2_BODY(32)   }
template <> inline void vec_min<64>  (float* s1, const float seuil) noexcept { VEC_MIN_AVX2_BODY(64)   }
template <> inline void vec_min<128> (float* s1, const float seuil) noexcept { VEC_MIN_AVX2_BODY(128)  }
template <> inline void vec_min<256> (float* s1, const float seuil) noexcept { VEC_MIN_AVX2_BODY(256)  }
template <> inline void vec_min<512> (float* s1, const float seuil) noexcept { VEC_MIN_AVX2_BODY(512)  }
template <> inline void vec_min<1024>(float* s1, const float seuil) noexcept { VEC_MIN_AVX2_BODY(1024) }
template <> inline void vec_min<2048>(float* s1, const float seuil) noexcept { VEC_MIN_AVX2_BODY(2048) }
template <> inline void vec_min<4096>(float* s1, const float seuil) noexcept { VEC_MIN_AVX2_BODY(4096) }

#undef VEC_MIN_AVX2_BODY

// ============================================================
//  x86 AVX-512 — _mm512_min_ps (16 floats par registre)
// ============================================================
#elif defined(VEC_MIN_AVX512)

#define VEC_MIN_AVX512_BODY(gf_size)                                          \
    const __m512 vseuil = _mm512_set1_ps(seuil);                              \
    constexpr int vec    = 16;                                                  \
    constexpr int nv     = (gf_size) / vec;                                    \
    constexpr int unroll = 4;                                                   \
    constexpr int nu     = nv / unroll;                                         \
    constexpr int rem    = nv % unroll;                                         \
    float* p = s1;                                                              \
    for (int i = 0; i < nu; i++, p += vec * unroll) {                          \
        __m512 v0 = _mm512_loadu_ps(p);                                         \
        __m512 v1 = _mm512_loadu_ps(p + 16);                                    \
        __m512 v2 = _mm512_loadu_ps(p + 32);                                    \
        __m512 v3 = _mm512_loadu_ps(p + 48);                                    \
        _mm512_storeu_ps(p,      _mm512_min_ps(v0, vseuil));                    \
        _mm512_storeu_ps(p + 16, _mm512_min_ps(v1, vseuil));                    \
        _mm512_storeu_ps(p + 32, _mm512_min_ps(v2, vseuil));                    \
        _mm512_storeu_ps(p + 48, _mm512_min_ps(v3, vseuil));                    \
    }                                                                           \
    for (int i = 0; i < rem; i++, p += vec) {                                   \
        _mm512_storeu_ps(p, _mm512_min_ps(_mm512_loadu_ps(p), vseuil));         \
    }

template <> inline void vec_min<8>   (float* s1, const float seuil) noexcept { VEC_MIN_AVX512_BODY(8)    }
template <> inline void vec_min<16>  (float* s1, const float seuil) noexcept { VEC_MIN_AVX512_BODY(16)   }
template <> inline void vec_min<32>  (float* s1, const float seuil) noexcept { VEC_MIN_AVX512_BODY(32)   }
template <> inline void vec_min<64>  (float* s1, const float seuil) noexcept { VEC_MIN_AVX512_BODY(64)   }
template <> inline void vec_min<128> (float* s1, const float seuil) noexcept { VEC_MIN_AVX512_BODY(128)  }
template <> inline void vec_min<256> (float* s1, const float seuil) noexcept { VEC_MIN_AVX512_BODY(256)  }
template <> inline void vec_min<512> (float* s1, const float seuil) noexcept { VEC_MIN_AVX512_BODY(512)  }
template <> inline void vec_min<1024>(float* s1, const float seuil) noexcept { VEC_MIN_AVX512_BODY(1024) }
template <> inline void vec_min<2048>(float* s1, const float seuil) noexcept { VEC_MIN_AVX512_BODY(2048) }
template <> inline void vec_min<4096>(float* s1, const float seuil) noexcept { VEC_MIN_AVX512_BODY(4096) }

#undef VEC_MIN_AVX512_BODY

// ============================================================
//  Fallback scalaire
// ============================================================
#else

#define VEC_MIN_SCALAR_BODY(gf_size)                                           \
    for (int i = 0; i < (gf_size); i++)                                        \
        s1[i] = std::fminf(s1[i], seuil);

template <> inline void vec_min<8>   (float* s1, const float seuil) noexcept { VEC_MIN_SCALAR_BODY(8)    }
template <> inline void vec_min<16>  (float* s1, const float seuil) noexcept { VEC_MIN_SCALAR_BODY(16)   }
template <> inline void vec_min<32>  (float* s1, const float seuil) noexcept { VEC_MIN_SCALAR_BODY(32)   }
template <> inline void vec_min<64>  (float* s1, const float seuil) noexcept { VEC_MIN_SCALAR_BODY(64)   }
template <> inline void vec_min<128> (float* s1, const float seuil) noexcept { VEC_MIN_SCALAR_BODY(128)  }
template <> inline void vec_min<256> (float* s1, const float seuil) noexcept { VEC_MIN_SCALAR_BODY(256)  }
template <> inline void vec_min<512> (float* s1, const float seuil) noexcept { VEC_MIN_SCALAR_BODY(512)  }
template <> inline void vec_min<1024>(float* s1, const float seuil) noexcept { VEC_MIN_SCALAR_BODY(1024) }
template <> inline void vec_min<2048>(float* s1, const float seuil) noexcept { VEC_MIN_SCALAR_BODY(2048) }
template <> inline void vec_min<4096>(float* s1, const float seuil) noexcept { VEC_MIN_SCALAR_BODY(4096) }

#undef VEC_MIN_SCALAR_BODY

#endif // ISA selection

// ---------------------------------------------------------------------------
// Nettoyage
// ---------------------------------------------------------------------------
#undef VEC_MIN_NEON
#undef VEC_MIN_AVX2
#undef VEC_MIN_AVX512
