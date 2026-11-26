/*
 * simulator/channel/CCSKSequences.h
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

/*
 * CCSK (Cyclic Code Shift Keying) base sequences : one binary sequence of q chips per field order q.
 *
 * The symbol s of GF(q) is sent as the base sequence cyclically shifted by s positions (see CModulationCCSK). The
 * receiver correlates the q received chips with the q shifts of the sequence, so the sequence must have a periodic
 * autocorrelation as flat as possible : peak = largest |R(t)|, t != 0 ; ISL = sum of R(t)^2, t != 0.
 *
 * q = 64 ... 1024 : sequences of the CCSK simulator of SC_PolarDecFreqDomainFER_Sim (branch ccsk_simulator_fft), unchanged.
 * q = 8, 16, 32   : these used to be the first q chips of the 64 sequence, which is not a CCSK sequence of that length. They
 *                   come from an exhaustive search over the 2^(q-1) sequences (the first chip is fixed to 0, the
 *                   complement having the same autocorrelation), keeping the smallest peak, then the smallest ISL, then the
 *                   smallest word (chip i = bit i of the word) :
 *                        q =  8 : peak 4, ISL  16  (word 0x16)
 *                        q = 16 : peak 4, ISL  48  (word 0xA76)
 *                        q = 32 : peak 4, ISL  80  (word 0x1872576)
 *                   i.e. optimal for these lengths, the search being exhaustive (scripts/codes/ccsk_sequence_search.c).
 */
#ifndef CCSK_SEQUENCES_H_
#define CCSK_SEQUENCES_H_

// Base sequence of GF(q) : q chips equal to 0 / 1 (chip value +1 / -1 on the channel). nullptr if q is not supported.
const unsigned char* ccsk_base_sequence(const int q);

// 1 if a CCSK sequence is available for GF(q), 0 otherwise
int ccsk_supported(const int q);

#endif
