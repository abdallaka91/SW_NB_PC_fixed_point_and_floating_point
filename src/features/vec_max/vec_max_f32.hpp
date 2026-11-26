#pragma once
//
// vec_max.hpp
//
// Versions vectorisées de :
//   template <int gf_size>
//   void vec_max(float* s1, const float seuil)
//   → s1[i] = fmaxf(s1[i], seuil)  pour i in [0, gf_size)
//
// Trois ISA couvertes dans le même fichier, sélectionnées à la compilation :
//   - ARM NEON   : vmaxq_f32  (4 floats/cycle)
//   - x86 AVX2   : _mm256_max_ps (8 floats/cycle)
//   - x86 AVX-512: _mm512_max_ps (16 floats/cycle)
//   - Fallback scalaire si aucune ISA détectée
//
// Tailles supportées : gf_size ∈ {8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096}
// Toutes sont des puissances de 2 ≥ 8, donc divisibles par le vecteur de base.
// La boucle est entièrement déroulée × 4 pour maximiser le ILP du pipeline.
//
// Conventions :
//   - s1 doit être aligné sur 16 octets (NEON) / 32 octets (AVX2) / 64 octets (AVX-512)
//     pour des performances optimales, mais loadu/storeu est utilisé en fallback.
//   - seuil est diffusé dans un registre vecteur une seule fois avant la boucle.
//   - Pas d'allocation dynamique, pas d'appel de fonction dans le chemin chaud.
//
#include <cmath>
#include <cstdint>

// ---------------------------------------------------------------------------
// Détection ISA
// ---------------------------------------------------------------------------
#if defined(__AVX512F__)
#  include <immintrin.h>
#  define VEC_MAX_AVX512 1
#elif defined(__AVX2__)
#  include <immintrin.h>
#  define VEC_MAX_AVX2 1
#elif defined(__ARM_NEON__) || defined(__ARM_NEON)
#  include <arm_neon.h>
#  define VEC_MAX_NEON 1
#endif

// ---------------------------------------------------------------------------
// Primary template — static_assert pour tailles non supportées
// ---------------------------------------------------------------------------
template <int gf_size>
inline void vec_max(float* /*s1*/, const float /*seuil*/) noexcept
{
    static_assert(gf_size == 0,
        "vec_max<N>: unsupported gf_size. "
        "Supported: 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096.");
}

// ---------------------------------------------------------------------------
// Macro de génération des spécialisations
//
// Pour chaque ISA, on génère le corps de la spécialisation via une macro
// paramétrée par gf_size. La boucle est déroulée ×4 (4 vecteurs consécutifs
// par itération) pour exploiter le pipeline superscalaire out-of-order.
// ---------------------------------------------------------------------------

// ============================================================
//  ARM NEON — vmaxq_f32 (4 floats par registre)
// ============================================================
#if defined(VEC_MAX_NEON)

#define VEC_MAX_NEON_BODY(gf_size)                                           \
    const float32x4_t vseuil = vdupq_n_f32(seuil);                          \
    constexpr int vec  = 4;                                                   \
    constexpr int nv   = (gf_size) / vec;   /* nombre de vecteurs */         \
    constexpr int unroll = 4;               /* déroulage ×4        */         \
    constexpr int nu   = nv / unroll;       /* itérations déroulées */        \
    constexpr int rem  = nv % unroll;       /* vecteurs résiduels   */        \
    float* p = s1;                                                            \
    for (int i = 0; i < nu; i++, p += vec * unroll) {                        \
        float32x4_t v0 = vld1q_f32(p);                                        \
        float32x4_t v1 = vld1q_f32(p +  4);                                   \
        float32x4_t v2 = vld1q_f32(p +  8);                                   \
        float32x4_t v3 = vld1q_f32(p + 12);                                   \
        vst1q_f32(p,      vmaxq_f32(v0, vseuil));                             \
        vst1q_f32(p +  4, vmaxq_f32(v1, vseuil));                             \
        vst1q_f32(p +  8, vmaxq_f32(v2, vseuil));                             \
        vst1q_f32(p + 12, vmaxq_f32(v3, vseuil));                             \
    }                                                                         \
    /* Résidu (rem < 4 vecteurs de 4 floats) */                               \
    for (int i = 0; i < rem; i++, p += vec) {                                 \
        vst1q_f32(p, vmaxq_f32(vld1q_f32(p), vseuil));                        \
    }

template <> inline void vec_max<8>   (float* s1, const float seuil) noexcept { VEC_MAX_NEON_BODY(8)    }
template <> inline void vec_max<16>  (float* s1, const float seuil) noexcept { VEC_MAX_NEON_BODY(16)   }
template <> inline void vec_max<32>  (float* s1, const float seuil) noexcept { VEC_MAX_NEON_BODY(32)   }
template <> inline void vec_max<64>  (float* s1, const float seuil) noexcept { VEC_MAX_NEON_BODY(64)   }
template <> inline void vec_max<128> (float* s1, const float seuil) noexcept { VEC_MAX_NEON_BODY(128)  }
template <> inline void vec_max<256> (float* s1, const float seuil) noexcept { VEC_MAX_NEON_BODY(256)  }
template <> inline void vec_max<512> (float* s1, const float seuil) noexcept { VEC_MAX_NEON_BODY(512)  }
template <> inline void vec_max<1024>(float* s1, const float seuil) noexcept { VEC_MAX_NEON_BODY(1024) }
template <> inline void vec_max<2048>(float* s1, const float seuil) noexcept { VEC_MAX_NEON_BODY(2048) }
template <> inline void vec_max<4096>(float* s1, const float seuil) noexcept { VEC_MAX_NEON_BODY(4096) }

#undef VEC_MAX_NEON_BODY

// ============================================================
//  x86 AVX2 — _mm256_max_ps (8 floats par registre)
// ============================================================
#elif defined(VEC_MAX_AVX2)

#define VEC_MAX_AVX2_BODY(gf_size)                                           \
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
        _mm256_storeu_ps(p,      _mm256_max_ps(v0, vseuil));                   \
        _mm256_storeu_ps(p +  8, _mm256_max_ps(v1, vseuil));                   \
        _mm256_storeu_ps(p + 16, _mm256_max_ps(v2, vseuil));                   \
        _mm256_storeu_ps(p + 24, _mm256_max_ps(v3, vseuil));                   \
    }                                                                          \
    for (int i = 0; i < rem; i++, p += vec) {                                  \
        _mm256_storeu_ps(p, _mm256_max_ps(_mm256_loadu_ps(p), vseuil));        \
    }

template <> inline void vec_max<8>   (float* s1, const float seuil) noexcept { VEC_MAX_AVX2_BODY(8)    }
template <> inline void vec_max<16>  (float* s1, const float seuil) noexcept { VEC_MAX_AVX2_BODY(16)   }
template <> inline void vec_max<32>  (float* s1, const float seuil) noexcept { VEC_MAX_AVX2_BODY(32)   }
template <> inline void vec_max<64>  (float* s1, const float seuil) noexcept { VEC_MAX_AVX2_BODY(64)   }
template <> inline void vec_max<128> (float* s1, const float seuil) noexcept { VEC_MAX_AVX2_BODY(128)  }
template <> inline void vec_max<256> (float* s1, const float seuil) noexcept { VEC_MAX_AVX2_BODY(256)  }
template <> inline void vec_max<512> (float* s1, const float seuil) noexcept { VEC_MAX_AVX2_BODY(512)  }
template <> inline void vec_max<1024>(float* s1, const float seuil) noexcept { VEC_MAX_AVX2_BODY(1024) }
template <> inline void vec_max<2048>(float* s1, const float seuil) noexcept { VEC_MAX_AVX2_BODY(2048) }
template <> inline void vec_max<4096>(float* s1, const float seuil) noexcept { VEC_MAX_AVX2_BODY(4096) }

#undef VEC_MAX_AVX2_BODY

// ============================================================
//  x86 AVX-512 — _mm512_max_ps (16 floats par registre)
// ============================================================
#elif defined(VEC_MAX_AVX512)

#define VEC_MAX_AVX512_BODY(gf_size)                                          \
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
        _mm512_storeu_ps(p,      _mm512_max_ps(v0, vseuil));                    \
        _mm512_storeu_ps(p + 16, _mm512_max_ps(v1, vseuil));                    \
        _mm512_storeu_ps(p + 32, _mm512_max_ps(v2, vseuil));                    \
        _mm512_storeu_ps(p + 48, _mm512_max_ps(v3, vseuil));                    \
    }                                                                           \
    for (int i = 0; i < rem; i++, p += vec) {                                   \
        _mm512_storeu_ps(p, _mm512_max_ps(_mm512_loadu_ps(p), vseuil));         \
    }

template <> inline void vec_max<8>   (float* s1, const float seuil) noexcept { VEC_MAX_AVX512_BODY(8)    }
template <> inline void vec_max<16>  (float* s1, const float seuil) noexcept { VEC_MAX_AVX512_BODY(16)   }
template <> inline void vec_max<32>  (float* s1, const float seuil) noexcept { VEC_MAX_AVX512_BODY(32)   }
template <> inline void vec_max<64>  (float* s1, const float seuil) noexcept { VEC_MAX_AVX512_BODY(64)   }
template <> inline void vec_max<128> (float* s1, const float seuil) noexcept { VEC_MAX_AVX512_BODY(128)  }
template <> inline void vec_max<256> (float* s1, const float seuil) noexcept { VEC_MAX_AVX512_BODY(256)  }
template <> inline void vec_max<512> (float* s1, const float seuil) noexcept { VEC_MAX_AVX512_BODY(512)  }
template <> inline void vec_max<1024>(float* s1, const float seuil) noexcept { VEC_MAX_AVX512_BODY(1024) }
template <> inline void vec_max<2048>(float* s1, const float seuil) noexcept { VEC_MAX_AVX512_BODY(2048) }
template <> inline void vec_max<4096>(float* s1, const float seuil) noexcept { VEC_MAX_AVX512_BODY(4096) }

#undef VEC_MAX_AVX512_BODY

// ============================================================
//  Fallback scalaire (auto-vectorisation assistée)
//  Le compilateur peut vectoriser cette boucle simple avec
//  -O2 -march=native même sans intrinsics explicites.
// ============================================================
#else

#define VEC_MAX_SCALAR_BODY(gf_size)                                           \
    for (int i = 0; i < (gf_size); i++)                                        \
        s1[i] = std::fmaxf(s1[i], seuil);

template <> inline void vec_max<8>   (float* s1, const float seuil) noexcept { VEC_MAX_SCALAR_BODY(8)    }
template <> inline void vec_max<16>  (float* s1, const float seuil) noexcept { VEC_MAX_SCALAR_BODY(16)   }
template <> inline void vec_max<32>  (float* s1, const float seuil) noexcept { VEC_MAX_SCALAR_BODY(32)   }
template <> inline void vec_max<64>  (float* s1, const float seuil) noexcept { VEC_MAX_SCALAR_BODY(64)   }
template <> inline void vec_max<128> (float* s1, const float seuil) noexcept { VEC_MAX_SCALAR_BODY(128)  }
template <> inline void vec_max<256> (float* s1, const float seuil) noexcept { VEC_MAX_SCALAR_BODY(256)  }
template <> inline void vec_max<512> (float* s1, const float seuil) noexcept { VEC_MAX_SCALAR_BODY(512)  }
template <> inline void vec_max<1024>(float* s1, const float seuil) noexcept { VEC_MAX_SCALAR_BODY(1024) }
template <> inline void vec_max<2048>(float* s1, const float seuil) noexcept { VEC_MAX_SCALAR_BODY(2048) }
template <> inline void vec_max<4096>(float* s1, const float seuil) noexcept { VEC_MAX_SCALAR_BODY(4096) }

#undef VEC_MAX_SCALAR_BODY

#endif // ISA selection

// ---------------------------------------------------------------------------
// Nettoyage des macros de détection internes
// ---------------------------------------------------------------------------
#undef VEC_MAX_NEON
#undef VEC_MAX_AVX2
#undef VEC_MAX_AVX512
