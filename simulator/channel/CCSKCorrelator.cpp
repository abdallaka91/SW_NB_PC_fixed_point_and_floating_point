/*
 * simulator/channel/CCSKCorrelator.cpp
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

#include "CCSKCorrelator.h"
#include "CCSKSequences.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

CCSKCorrelator::CCSKCorrelator(const int q, const Engine engine)
	: _q(q), _engine(engine)
{
	const unsigned char* seq = ccsk_base_sequence( q );
	if( seq == nullptr ){
		printf("(EE) CCSKCorrelator : no CCSK sequence for GF(%d)\n", q);
		exit( 1 );
	}
	if( _engine == AUTO ){
		_engine = (q <= 64) ? DIRECT : FFT;
	}

	_a2.resize( 2 * q );
	for(int i=0; i<q; i+=1){
		_a2[i] = _a2[i + q] = (seq[i] == 0) ? +1.0f : -1.0f;
	}

	if( _engine == DIRECT ) return;

	const double pi = 3.14159265358979323846;
	_cos.resize( q / 2 );
	_sin.resize( q / 2 );
	for(int k=0; k<q/2; k+=1){
		_cos[k] = (float)cos( 2.0 * pi * k / q );
		_sin[k] = (float)sin( 2.0 * pi * k / q );
	}

	int log2q = 0;
	while( (1 << log2q) < q ) log2q += 1;
	_rev.resize( q );
	for(int i=0; i<q; i+=1){
		int r = 0;
		for(int b=0; b<log2q; b+=1) r |= ((i >> b) & 1) << (log2q - 1 - b);
		_rev[i] = r;
	}

	_re.resize( q );
	_im.resize( q );
	_sre.resize( q );
	_sim.resize( q );
	for(int i=0; i<q; i+=1){
		_sre[i] = _a2[i];
		_sim[i] = 0.0f;
	}
	fft( _sre.data(), _sim.data(), false );
}

// radix-2 decimation in time, in place, unnormalised (the inverse is not divided by q)
void CCSKCorrelator::fft(float* re, float* im, const bool inverse)
{
	const int q = _q;
	for(int i=0; i<q; i+=1){
		const int r = _rev[i];
		if( r > i ){
			const float tr = re[i]; re[i] = re[r]; re[r] = tr;
			const float ti = im[i]; im[i] = im[r]; im[r] = ti;
		}
	}
	const float sgn = inverse ? +1.0f : -1.0f;
	for(int len=2; len<=q; len<<=1){
		const int half = len >> 1;
		const int step = q / len;
		for(int i=0; i<q; i+=len){
			for(int j=0; j<half; j+=1){
				const float wr = _cos[j * step];
				const float wi = sgn * _sin[j * step];
				const int   a  = i + j;
				const int   b  = a + half;
				const float tr = re[b] * wr - im[b] * wi;
				const float ti = re[b] * wi + im[b] * wr;
				re[b] = re[a] - tr;
				im[b] = im[a] - ti;
				re[a] = re[a] + tr;
				im[a] = im[a] + ti;
			}
		}
	}
}

void CCSKCorrelator::correlate(const float* y, const int n, float* out)
{
	const int q = _q;

	if( _engine == DIRECT ){
		for(int s=0; s<n; s+=1){
			const float* ys = y   + (size_t)s * q;
			float*       os = out + (size_t)s * q;
			for(int k=0; k<q; k+=1){
				const float* a = &_a2[q - k];                  // a[(i - k) mod q] = _a2[q + i - k]
				float acc = 0.0f;
				for(int i=0; i<q; i+=1) acc += ys[i] * a[i];
				os[k] = acc;
			}
		}
		return;
	}

	const float scale = 1.0f / (float)q;
	for(int s=0; s<n; s+=2){
		const bool   pair = (s + 1 < n);
		const float* y0   = y + (size_t)s * q;
		memcpy( _re.data(), y0, q * sizeof(float) );
		if( pair ) memcpy( _im.data(), y0 + q, q * sizeof(float) );
		else       memset( _im.data(), 0,      q * sizeof(float) );

		fft( _re.data(), _im.data(), false );

		// Z . conj(S) : the kernel is real, so the real part of the result is the correlation of the first symbol and the
		// imaginary part the one of the second
		for(int k=0; k<q; k+=1){
			const float zr = _re[k];
			const float zi = _im[k];
			_re[k] = zr * _sre[k] + zi * _sim[k];
			_im[k] = zi * _sre[k] - zr * _sim[k];
		}

		fft( _re.data(), _im.data(), true );

		float* o0 = out + (size_t)s * q;
		for(int k=0; k<q; k+=1) o0[k] = _re[k] * scale;
		if( pair ){
			float* o1 = o0 + q;
			for(int k=0; k<q; k+=1) o1[k] = _im[k] * scale;
		}
	}
}
