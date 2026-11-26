#pragma once
//
// memcpy_u16.hpp
//
// Fonctions memcpy templatisées et vectorisées pour des tableaux de uint16_t.
// Signature : memcpy_u16<N>(uint16_t* dst, const uint16_t* src)
//
// Tailles supportées : N ∈ {32, 64, 128, 256, 512, 1024}
//
// ISA sélectionnée à la compilation :
//   - ARM NEON   : vld1q_u16 / vst1q_u16   (8 uint16_t par registre)
//   - x86 AVX2   : _mm256_loadu_si256 / _mm256_storeu_si256  (16 uint16_t par registre)
//   - x86 AVX-512: _mm512_loadu_si512 / _mm512_storeu_si512  (32 uint16_t par registre)
//   - Fallback   : __builtin_memcpy (taille fixe connue à la compilation)
//
// Toutes les tailles sont des multiples de la largeur du vecteur de base,
// donc aucun résidu scalaire. La boucle est déroulée ×4 pour exploiter
// le pipeline superscalaire out-of-order.
//
// Note : dst et src ne doivent pas se chevaucher (comportement undefined).
//
#include <cstdint>
#include <cstring>

// ---------------------------------------------------------------------------
// Détection ISA
// ---------------------------------------------------------------------------
#if defined(__AVX512F__) && defined(__AVX512BW__)
#  include <immintrin.h>
#  define MEMCPY_U16_AVX512 1
#elif defined(__AVX2__)
#  include <immintrin.h>
#  define MEMCPY_U16_AVX2 1
#elif defined(__ARM_NEON__) || defined(__ARM_NEON)
#  include <arm_neon.h>
#  define MEMCPY_U16_NEON 1
#endif

// ---------------------------------------------------------------------------
// Primary template — static_assert pour tailles non supportées
// ---------------------------------------------------------------------------
template <int N>
inline void memcpy_u16(uint16_t* /*dst*/, const uint16_t* /*src*/) noexcept
{
    static_assert(N == 0,
        "memcpy_u16<N>: unsupported N. "
        "Supported: 32, 64, 128, 256, 512, 1024.");
}

// ============================================================
//  ARM NEON — vld1q_u16 / vst1q_u16 (8 uint16_t par registre)
// ============================================================
#if defined(MEMCPY_U16_NEON)

// Nombre de registres par taille :
//   N=32  →  4 registres
//   N=64  →  8 registres
//   N=128 → 16 registres
//   N=256 → 32 registres
//   N=512 → 64 registres
//   N=1024→128 registres

// Pour N ≤ 64 : chargement/stockage entièrement déroulé (tout en registres)
// Pour N ≥ 128 : boucle déroulée ×4 (4 × 8 = 32 uint16_t par itération)

#define MEMCPY_U16_NEON_UNROLL(N)                                              \
    constexpr int vec    = 8;          /* uint16_t par registre */             \
    constexpr int nv     = (N) / vec;  /* nombre de registres  */             \
    constexpr int unroll = 4;                                                   \
    constexpr int nu     = nv / unroll;                                         \
    constexpr int rem    = nv % unroll;                                         \
    const uint16_t* s = src;                                                    \
    uint16_t*       d = dst;                                                    \
    for (int i = 0; i < nu; i++, s += vec * unroll, d += vec * unroll) {       \
        const uint16x8_t r0 = vld1q_u16(s);                                    \
        const uint16x8_t r1 = vld1q_u16(s +  8);                               \
        const uint16x8_t r2 = vld1q_u16(s + 16);                               \
        const uint16x8_t r3 = vld1q_u16(s + 24);                               \
        vst1q_u16(d,      r0);                                                  \
        vst1q_u16(d +  8, r1);                                                  \
        vst1q_u16(d + 16, r2);                                                  \
        vst1q_u16(d + 24, r3);                                                  \
    }                                                                           \
    for (int i = 0; i < rem; i++, s += vec, d += vec)                          \
        vst1q_u16(d, vld1q_u16(s));

template <> inline void memcpy_u16<32>  (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_NEON_UNROLL(32)   }
template <> inline void memcpy_u16<64>  (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_NEON_UNROLL(64)   }
template <> inline void memcpy_u16<128> (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_NEON_UNROLL(128)  }
template <> inline void memcpy_u16<256> (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_NEON_UNROLL(256)  }
template <> inline void memcpy_u16<512> (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_NEON_UNROLL(512)  }
template <> inline void memcpy_u16<1024>(uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_NEON_UNROLL(1024) }

#undef MEMCPY_U16_NEON_UNROLL

// ============================================================
//  x86 AVX2 — _mm256_loadu_si256 / _mm256_storeu_si256
//  (16 uint16_t = 256 bits par registre)
// ============================================================
#elif defined(MEMCPY_U16_AVX2)

#define MEMCPY_U16_AVX2_UNROLL(N)                                              \
    constexpr int vec    = 16;         /* uint16_t par registre __m256i */     \
    constexpr int nv     = (N) / vec;                                           \
    constexpr int unroll = 4;                                                   \
    constexpr int nu     = nv / unroll;                                         \
    constexpr int rem    = nv % unroll;                                         \
    const uint16_t* s = src;                                                    \
    uint16_t*       d = dst;                                                    \
    for (int i = 0; i < nu; i++, s += vec * unroll, d += vec * unroll) {       \
        const __m256i r0 = _mm256_loadu_si256(                                  \
            reinterpret_cast<const __m256i*>(s));                               \
        const __m256i r1 = _mm256_loadu_si256(                                  \
            reinterpret_cast<const __m256i*>(s + 16));                          \
        const __m256i r2 = _mm256_loadu_si256(                                  \
            reinterpret_cast<const __m256i*>(s + 32));                          \
        const __m256i r3 = _mm256_loadu_si256(                                  \
            reinterpret_cast<const __m256i*>(s + 48));                          \
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(d),      r0);            \
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(d + 16), r1);            \
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(d + 32), r2);            \
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(d + 48), r3);            \
    }                                                                           \
    for (int i = 0; i < rem; i++, s += vec, d += vec)                          \
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(d),                      \
            _mm256_loadu_si256(reinterpret_cast<const __m256i*>(s)));

template <> inline void memcpy_u16<32>  (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_AVX2_UNROLL(32)   }
template <> inline void memcpy_u16<64>  (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_AVX2_UNROLL(64)   }
template <> inline void memcpy_u16<128> (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_AVX2_UNROLL(128)  }
template <> inline void memcpy_u16<256> (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_AVX2_UNROLL(256)  }
template <> inline void memcpy_u16<512> (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_AVX2_UNROLL(512)  }
template <> inline void memcpy_u16<1024>(uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_AVX2_UNROLL(1024) }

#undef MEMCPY_U16_AVX2_UNROLL

// ============================================================
//  x86 AVX-512 — _mm512_loadu_si512 / _mm512_storeu_si512
//  (32 uint16_t = 512 bits par registre)
// ============================================================
#elif defined(MEMCPY_U16_AVX512)

#define MEMCPY_U16_AVX512_UNROLL(N)                                            \
    constexpr int vec    = 32;         /* uint16_t par registre __m512i */     \
    constexpr int nv     = (N) / vec;                                           \
    constexpr int unroll = 4;                                                   \
    constexpr int nu     = nv / unroll;                                         \
    constexpr int rem    = nv % unroll;                                         \
    const uint16_t* s = src;                                                    \
    uint16_t*       d = dst;                                                    \
    for (int i = 0; i < nu; i++, s += vec * unroll, d += vec * unroll) {       \
        const __m512i r0 = _mm512_loadu_si512(                                  \
            reinterpret_cast<const __m512i*>(s));                               \
        const __m512i r1 = _mm512_loadu_si512(                                  \
            reinterpret_cast<const __m512i*>(s + 32));                          \
        const __m512i r2 = _mm512_loadu_si512(                                  \
            reinterpret_cast<const __m512i*>(s + 64));                          \
        const __m512i r3 = _mm512_loadu_si512(                                  \
            reinterpret_cast<const __m512i*>(s + 96));                          \
        _mm512_storeu_si512(reinterpret_cast<__m512i*>(d),      r0);            \
        _mm512_storeu_si512(reinterpret_cast<__m512i*>(d + 32), r1);            \
        _mm512_storeu_si512(reinterpret_cast<__m512i*>(d + 64), r2);            \
        _mm512_storeu_si512(reinterpret_cast<__m512i*>(d + 96), r3);            \
    }                                                                           \
    for (int i = 0; i < rem; i++, s += vec, d += vec)                          \
        _mm512_storeu_si512(reinterpret_cast<__m512i*>(d),                      \
            _mm512_loadu_si512(reinterpret_cast<const __m512i*>(s)));

// Note pour N=32 avec AVX-512 : N/vec = 1 seul registre, nu=0, rem=1
// → un seul load/store de 512 bits, optimal.
template <> inline void memcpy_u16<32>  (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_AVX512_UNROLL(32)   }
template <> inline void memcpy_u16<64>  (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_AVX512_UNROLL(64)   }
template <> inline void memcpy_u16<128> (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_AVX512_UNROLL(128)  }
template <> inline void memcpy_u16<256> (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_AVX512_UNROLL(256)  }
template <> inline void memcpy_u16<512> (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_AVX512_UNROLL(512)  }
template <> inline void memcpy_u16<1024>(uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_AVX512_UNROLL(1024) }

#undef MEMCPY_U16_AVX512_UNROLL

// ============================================================
//  Fallback — __builtin_memcpy avec taille fixe
//  Le compilateur génère le meilleur code possible pour la cible
//  avec -O2 -march=native, y compris des instructions SIMD.
// ============================================================
#else

#define MEMCPY_U16_FALLBACK(N)                                                 \
    __builtin_memcpy(dst, src, (N) * sizeof(uint16_t));

template <> inline void memcpy_u16<32>  (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_FALLBACK(32)   }
template <> inline void memcpy_u16<64>  (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_FALLBACK(64)   }
template <> inline void memcpy_u16<128> (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_FALLBACK(128)  }
template <> inline void memcpy_u16<256> (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_FALLBACK(256)  }
template <> inline void memcpy_u16<512> (uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_FALLBACK(512)  }
template <> inline void memcpy_u16<1024>(uint16_t* __restrict dst, const uint16_t* __restrict src) noexcept { MEMCPY_U16_FALLBACK(1024) }

#undef MEMCPY_U16_FALLBACK

#endif // ISA selection

// ---------------------------------------------------------------------------
// Nettoyage
// ---------------------------------------------------------------------------
#undef MEMCPY_U16_NEON
#undef MEMCPY_U16_AVX2
#undef MEMCPY_U16_AVX512