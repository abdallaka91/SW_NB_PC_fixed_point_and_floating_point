/*
 * simulator/channel/AWGNFast.cpp
 *
 * Copyright (c) 2026 Bertrand LE GAL <bertrand.le-gal@irisa.fr>
 *                    IRISA / Univ. of Rennes / ENSSAT
 * Copyright (c) 2012-2023 Bordeaux INP / IMS, Bertrand LE GAL
 *
 * This file is part of the NB polar decoder project (software-nb-polar-decoder).
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along
 * with this program; if not, see <https://www.gnu.org/licenses/>.
 */

#include "AWGNFast.h"
#include <cstdint>
#include <cstring>
#include <algorithm>

#if defined(__AVX512F__) || defined(__AVX2__)
#include <immintrin.h>
#endif

AWGNFast::AWGNFast(const int seed)
{
	std::seed_seq seq{ (uint32_t)seed, 0x9E3779B9u, 0x85EBCA6Bu };
	rng.seed( seq );
}

static const float SCALE = 1.0f / 2147483648.0f;       // 31 bits -> [0, 1[

// two independent N(0, sigma^2) from two 32-bit random words : u1 in ]0, 1] (radius), u2 in [0, 1[ (angle, in turns). Branch free, cephes
// polynomials for log / sin / cos. Generic code (the compiler vectorises it : SSE, NEON) and remainder of the SIMD loops below.
static inline void box_muller(uint32_t ra, uint32_t rb, float sigma, float& g1, float& g2)
{
	const float u1 = std::max((float)(int32_t)(ra >> 1) * SCALE, 1e-10f), u2 = (float)(int32_t)(rb >> 1) * SCALE;
	// log(u1) = e ln2 + log(m), u1 = m 2^e, m in [sqrt(1/2), sqrt(2)[
	uint32_t b; memcpy(&b, &u1, 4);
	float e = (float)((int32_t)(b >> 23) - 127);
	const uint32_t mb = (b & 0x7FFFFFu) | 0x3F800000u;
	float m; memcpy(&m, &mb, 4);
	const bool big = (m > 1.41421356f);
	m = big ? m * 0.5f : m;
	e = big ? e + 1.0f : e;
	const float x = m - 1.0f, z = x * x;
	float y = 7.0376836292e-2f;
	y = y * x - 1.1514610310e-1f;  y = y * x + 1.1676998740e-1f;  y = y * x - 1.2420140846e-1f;  y = y * x + 1.4249322787e-1f;
	y = y * x - 1.6668057665e-1f;  y = y * x + 2.0000714765e-1f;  y = y * x - 2.4999993993e-1f;  y = y * x + 3.3333331174e-1f;
	const float logu = x + (y * x * z - 0.5f * z) + e * 0.693147181f;
	const float radius = sigma * __builtin_sqrtf( -2.0f * logu );

	// angle = 2 pi u2 = (k + f) pi/2, f in [-1/2, 1/2] -> a = f pi/2 in [-pi/4, pi/4]
	const float v  = u2 * 4.0f;
	int   k = (int)v;
	float f = v - (float)k;
	k += (f > 0.5f); f = (f > 0.5f) ? f - 1.0f : f;
	const float a = f * 1.57079633f, a2 = a * a;
	const float s = a + a * a2 * (-1.6666654611e-1f + a2 * (8.3321608736e-3f + a2 * -1.9515295891e-4f));
	const float c = 1.0f - 0.5f * a2 + a2 * a2 * (4.166664568298827e-2f + a2 * (-1.388731625493765e-3f + a2 * 2.443315711809948e-5f));
	const float sn = (k & 1) ? c : s,   cs = (k & 1) ? -s : c;                      // rotation by k quadrants
	const float sg = (k & 2) ? -1.0f : 1.0f;
	g1 = radius * sg * cs;
	g2 = radius * sg * sn;
}

// the same with SIMD registers (intrinsics) : AVX-512F (16 floats) or AVX2 (8 floats)
#if defined(__AVX512F__)
	#define LANES 16
	typedef __m512 VF; typedef __m512i VI;
	#define LDI(p)          _mm512_loadu_si512(p)
	#define LD(p)           _mm512_loadu_ps(p)
	#define ST(p,v)         _mm512_storeu_ps(p, v)
	#define SET1(x)         _mm512_set1_ps(x)
	#define SET1I(x)        _mm512_set1_epi32(x)
	#define ADD(a,b)        _mm512_add_ps(a, b)
	#define SUB(a,b)        _mm512_sub_ps(a, b)
	#define MUL(a,b)        _mm512_mul_ps(a, b)
	#define FMA(a,b,c)      _mm512_fmadd_ps(a, b, c)
	#define MAX(a,b)        _mm512_max_ps(a, b)
	#define SQRT(a)         _mm512_sqrt_ps(a)
	#define I2F(a)          _mm512_cvtepi32_ps(a)
	#define F2I(a)          _mm512_cvttps_epi32(a)
	#define SRLI(a,n)       _mm512_srli_epi32(a, n)
	#define SLLI(a,n)       _mm512_slli_epi32(a, n)
	#define AND_I(a,b)      _mm512_and_si512(a, b)
	#define OR_I(a,b)       _mm512_or_si512(a, b)
	#define SUB_I(a,b)      _mm512_sub_epi32(a, b)
	#define CAST_FI(a)      _mm512_castps_si512(a)
	#define CAST_IF(a)      _mm512_castsi512_ps(a)
	#define XORF(v,i)       _mm512_castsi512_ps(_mm512_xor_si512(_mm512_castps_si512(v), i))
	#define GT_SEL(a,b,x,y) _mm512_mask_blend_ps(_mm512_cmp_ps_mask(a, b, _CMP_GT_OQ), y, x)                // a > b ? x : y
	#define GT_INC(k,a,b)   _mm512_mask_add_epi32(k, _mm512_cmp_ps_mask(a, b, _CMP_GT_OQ), k, SET1I(1))       // k + (a > b)
	#define BIT_SEL(k,bit,x,y) _mm512_mask_blend_ps(_mm512_test_epi32_mask(k, SET1I(bit)), y, x)              // k & bit ? x : y
#elif defined(__AVX2__)
	#define LANES 8
	typedef __m256 VF; typedef __m256i VI;
	#define LDI(p)          _mm256_loadu_si256((const __m256i*)(p))
	#define LD(p)           _mm256_loadu_ps(p)
	#define ST(p,v)         _mm256_storeu_ps(p, v)
	#define SET1(x)         _mm256_set1_ps(x)
	#define SET1I(x)        _mm256_set1_epi32(x)
	#define ADD(a,b)        _mm256_add_ps(a, b)
	#define SUB(a,b)        _mm256_sub_ps(a, b)
	#define MUL(a,b)        _mm256_mul_ps(a, b)
	#ifdef __FMA__
	#define FMA(a,b,c)      _mm256_fmadd_ps(a, b, c)
	#else
	#define FMA(a,b,c)      _mm256_add_ps(_mm256_mul_ps(a, b), c)
	#endif
	#define MAX(a,b)        _mm256_max_ps(a, b)
	#define SQRT(a)         _mm256_sqrt_ps(a)
	#define I2F(a)          _mm256_cvtepi32_ps(a)
	#define F2I(a)          _mm256_cvttps_epi32(a)
	#define SRLI(a,n)       _mm256_srli_epi32(a, n)
	#define SLLI(a,n)       _mm256_slli_epi32(a, n)
	#define AND_I(a,b)      _mm256_and_si256(a, b)
	#define OR_I(a,b)       _mm256_or_si256(a, b)
	#define SUB_I(a,b)      _mm256_sub_epi32(a, b)
	#define CAST_FI(a)      _mm256_castps_si256(a)
	#define CAST_IF(a)      _mm256_castsi256_ps(a)
	#define XORF(v,i)       _mm256_xor_ps(v, _mm256_castsi256_ps(i))
	#define GT_SEL(a,b,x,y) _mm256_blendv_ps(y, x, _mm256_cmp_ps(a, b, _CMP_GT_OQ))
	#define GT_INC(k,a,b)   _mm256_sub_epi32(k, _mm256_castps_si256(_mm256_cmp_ps(a, b, _CMP_GT_OQ)))         // the mask is -1
	#define BIT_SEL(k,bit,x,y) _mm256_blendv_ps(y, x, _mm256_castsi256_ps(_mm256_cmpeq_epi32(_mm256_and_si256(k, SET1I(bit)), SET1I(bit))))
#endif

#ifdef LANES
static inline void box_muller_simd(const uint32_t* ra, const uint32_t* rb, float* o1, float* o2, const float sigma)
{
	const VF u1 = MAX( MUL(I2F(SRLI(LDI(ra), 1)), SET1(SCALE)), SET1(1e-10f) );
	const VF u2 = MUL( I2F(SRLI(LDI(rb), 1)), SET1(SCALE) );

	// log(u1)
	const VI b = CAST_FI(u1);
	VF e = I2F( SUB_I(SRLI(b, 23), SET1I(127)) );
	VF m = CAST_IF( OR_I(AND_I(b, SET1I(0x7FFFFF)), SET1I(0x3F800000)) );
	const VF sqrt2 = SET1(1.41421356f);
	e = GT_SEL(m, sqrt2, ADD(e, SET1(1.0f)), e);
	m = GT_SEL(m, sqrt2, MUL(m, SET1(0.5f)), m);
	const VF x = SUB(m, SET1(1.0f)), z = MUL(x, x);
	VF y = SET1(7.0376836292e-2f);
	y = FMA(y, x, SET1(-1.1514610310e-1f)); y = FMA(y, x, SET1( 1.1676998740e-1f)); y = FMA(y, x, SET1(-1.2420140846e-1f)); y = FMA(y, x, SET1( 1.4249322787e-1f));
	y = FMA(y, x, SET1(-1.6668057665e-1f)); y = FMA(y, x, SET1( 2.0000714765e-1f)); y = FMA(y, x, SET1(-2.4999993993e-1f)); y = FMA(y, x, SET1( 3.3333331174e-1f));
	const VF logu   = ADD( ADD(x, FMA(MUL(y, x), z, MUL(SET1(-0.5f), z))), MUL(e, SET1(0.693147181f)) );
	const VF radius = MUL( SET1(sigma), SQRT(MUL(SET1(-2.0f), logu)) );

	// angle
	const VF v = MUL(u2, SET1(4.0f));
	VI k = F2I(v);
	VF f = SUB(v, I2F(k));
	k = GT_INC(k, f, SET1(0.5f));
	f = GT_SEL(f, SET1(0.5f), SUB(f, SET1(1.0f)), f);
	const VF a = MUL(f, SET1(1.57079633f)), a2 = MUL(a, a);
	VF s = FMA(a2, SET1(-1.9515295891e-4f), SET1(8.3321608736e-3f));
	s = FMA(a, MUL(a2, FMA(a2, s, SET1(-1.6666654611e-1f))), a);
	VF c = FMA(a2, SET1(2.443315711809948e-5f), SET1(-1.388731625493765e-3f));
	c = FMA(MUL(a2, a2), FMA(a2, c, SET1(4.166664568298827e-2f)), FMA(SET1(-0.5f), a2, SET1(1.0f)));
	const VF sn = BIT_SEL(k, 1, c, s), cs = BIT_SEL(k, 1, XORF(s, SET1I(INT32_MIN)), c);       // rotation by k quadrants
	const VI sg = SLLI(AND_I(k, SET1I(2)), 30);                                                    // sign bit when k & 2
	ST( o1, ADD(LD(o1), XORF(MUL(radius, cs), sg)) );
	ST( o2, ADD(LD(o2), XORF(MUL(radius, sn), sg)) );
}
#endif

void AWGNFast::add_noise(float* out, const int n, const float sigma) {

	enum { CH = 512 };                                   // pairs per block
	uint32_t r[2 * CH];
	for(int base=0; base<n; base += 2 * CH){
		const int h = std::min((int)CH, (n - base) / 2);                         // the first half of the block takes the first value of each pair,
		for(int i=0; i<2*h; i++) r[i] = rng();                                    // the second half the second one
		float* o1 = out + base; float* o2 = out + base + h;
		int i = 0;
#ifdef LANES
		for(; i + LANES <= h; i += LANES) box_muller_simd( r + i, r + h + i, o1 + i, o2 + i, sigma );
#endif
		for(; i<h; i++){
			float g1, g2;
			box_muller( r[i], r[h + i], sigma, g1, g2 );
			o1[i] += g1;
			o2[i] += g2;
		}
		if( n - base - 2 * h == 1 ){                                              // last sample of an odd length
			float g1, g2;
			box_muller( rng(), rng(), sigma, g1, g2 );
			out[n - 1] += g1;
		}
	}
}
