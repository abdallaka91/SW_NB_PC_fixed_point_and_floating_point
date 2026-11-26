/*
 * simulator/channel/CCSKChannel.cpp
 *
 * Copyright (c) 2026 Bertrand LE GAL <bertrand.le-gal@irisa.fr>
 *                    IRISA / Univ. of Rennes / ENSSAT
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

#include "CCSKChannel.h"
#include "CCSKSequences.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>

CCSKChannel::ThreadResources::ThreadResources(const int q, const int N, const int seed, const CCSKCorrelator::Engine engine)
	: rng(seed),
	  sym_dist(0, q - 1),
	  noise(seed),
	  corr(q, engine),
	  signal((size_t)N * q),
	  proba((size_t)N * q)
{
}

CCSKChannel::CCSKChannel(const int q, const int N, const float noise_sigma, const float llr_sigma, const int num_threads,
                         const CCSKCorrelator::Engine engine)
	: _q(q), _N(N), _noise_sigma(noise_sigma), _llr_sigma(llr_sigma)
{
	const unsigned char* seq = ccsk_base_sequence( q );
	if( seq == nullptr ){
		printf("(EE) CCSKChannel : no CCSK sequence for GF(%d)\n", q);
		exit( EXIT_FAILURE );
	}
	_chips.resize( 2 * q );
	for(int i=0; i<q; i+=1){
		_chips[i] = _chips[i + q] = (seq[i] == 0) ? +1.0f : -1.0f;
	}

	_res.reserve( num_threads );
	for(int t=0; t<num_threads; t+=1){
		_res.push_back( std::make_unique<ThreadResources>(q, N, 42 + t, engine) );
	}
}

CCSKChannel::ThreadResources& CCSKChannel::res(const int thread_id)
{
	if( thread_id < 0 || thread_id >= (int)_res.size() ){
		throw std::runtime_error("CCSKChannel : thread ID exceeds allocated resources");
	}
	return *_res[thread_id];
}

void CCSKChannel::generate_random_symbols(uint16_t* tx_symbol, const int K, const int thread_id)
{
	ThreadResources& r = res( thread_id );
	for(int i=0; i<K; i+=1){
		tx_symbol[i] = (uint16_t)r.sym_dist( r.rng );
	}
}

void CCSKChannel::modulate(const uint16_t* tx_symbol, float* signal) const
{
	for(int n=0; n<_N; n+=1){
		memcpy( signal + (size_t)_q * n, chips( tx_symbol[n] ), _q * sizeof(float) );
	}
}

void CCSKChannel::costs(const float* signal, float* cost, const int thread_id)
{
	ThreadResources& r = res( thread_id );
	r.corr.correlate( signal, _N, cost );

	const float inorm = 1.0f / (_llr_sigma * _llr_sigma);
	for(int n=0; n<_N; n+=1){
		float* c = cost + (size_t)_q * n;
		float cmax = c[0];
		for(int g=1; g<_q; g+=1) cmax = (c[g] > cmax) ? c[g] : cmax;
		for(int g=0; g<_q; g+=1) c[g] = (cmax - c[g]) * inorm;
	}
}

float* CCSKChannel::simulate_frame(const uint16_t* tx_symbol, const int thread_id)
{
	ThreadResources& r = res( thread_id );
	float* y = r.signal.data();
	float* p = r.proba.data();

	modulate( tx_symbol, y );
	r.noise.add_noise( y, _N * _q, _noise_sigma );
	costs( y, p, thread_id );

	for(int n=0; n<_N; n+=1){
		float* ps = p + (size_t)_q * n;
		float sum = 0.0f;
		for(int g=0; g<_q; g+=1){
			ps[g] = std::exp( -ps[g] );
			sum  += ps[g];
		}
		const float isum = 1.0f / sum;
		for(int g=0; g<_q; g+=1) ps[g] *= isum;
	}
	return p;
}
