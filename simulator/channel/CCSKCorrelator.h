/*
 * simulator/channel/CCSKCorrelator.h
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

#ifndef CLASS_CCSKCorrelator
#define CLASS_CCSKCorrelator

#include <vector>

// Correlation of q received chips with the q cyclic shifts of the CCSK base sequence :
//
//                  out[k] = sum over i of  y[i] * a[(i - k) mod q]           k = 0 ... q-1
//
// (a = +-1 chips of the base sequence, as sent by CModulationCCSK for the symbol k). The largest out[k] is the maximum
// likelihood symbol.
//
//   DIRECT : q multiply-adds per output, O(q^2) per symbol
//   FFT    : out = IFFT( FFT(y) . conj(FFT(a)) ) / q, O(q log q) per symbol ; two symbols share one complex FFT, the
//            kernel being real
//   AUTO   : DIRECT up to q = 64, FFT above
//
// The object owns its work buffers : one object per thread.
class CCSKCorrelator
{
public:
	enum Engine { AUTO = 0, DIRECT = 1, FFT = 2 };

private:
	int                _q;
	Engine             _engine;
	std::vector<float> _a2;            // +-1 chips repeated twice (2 q)

	std::vector<float> _cos, _sin;     // twiddle factors exp(2 i pi k / q), k < q/2
	std::vector<int>   _rev;           // bit reversal
	std::vector<float> _sre, _sim;     // FFT of the base sequence
	std::vector<float> _re, _im;       // work buffers

	void fft(float* re, float* im, const bool inverse);

public:
	CCSKCorrelator(const int q, const Engine engine = AUTO);

	int         q()      const { return _q;      }
	Engine      engine() const { return _engine; }   // never AUTO : the engine actually used
	const char* name()   const { return (_engine == FFT) ? "fft" : "direct"; }

	// y : n * q chips, out : n * q correlations
	void correlate(const float* y, const int n, float* out);
};

#endif
