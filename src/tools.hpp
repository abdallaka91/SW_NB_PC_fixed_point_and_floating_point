/*
 * Copyright Université Rennes and Université Bretagne Sud
 * contributor(s) : Bertrand Le Gal   (2025-2026),
 *                  Abdallah Abdallah (2025-2026),
 *                  Camille  Monière  (2025-2026)
 *
 * bertrand.le-gal@univ-rennes.fr,
 * abdallah.abdallah@univ-ubs.fr,
 * camille.moniere@univ-ubs.fr
 *
 * This software is governed by the CeCILL license under French law and
 * abiding by the rules of distribution of free software.  You can  use,
 * modify and/ or redistribute the software under the terms of the CeCILL
 * license as circulated by CEA, CNRS and INRIA at the following URL
 * "http://www.cecill.info".
 *
 * As a counterpart to the access to the source code and  rights to copy,
 * modify and redistribute granted by the license, users are provided only
 * with a limited warranty  and the software's author,  the holder of the
 * economic rights,  and the successive licensors  have only  limited
 * liability.
 *
 * In this respect, the user's attention is drawn to the risks associated
 * with loading,  using,  modifying and/or developing or reproducing the
 * software by the user in light of its specific status of free software,
 * that may mean  that it is complicated to manipulate,  and  that  also
 * therefore means  that it is reserved for developers  and  experienced
 * professionals having in-depth computer knowledge. Users are therefore
 * encouraged to load and test the software's suitability as regards their
 * requirements in conditions enabling the security of their systems and/or
 * data to be ensured and,  more generally, to use and operate it in the
 * same conditions as regards security.
 *
 * The fact that you are presently reading this means that you have had
 * knowledge of the CeCILL license and that you accept its terms.
 */
#ifndef _Tools_
#define _Tools_

#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>

#ifdef __SSE4_2__
#include <immintrin.h>
#endif

using namespace std;

#ifdef __AVX2__
inline void uint8_t_show(const __m256i reg)
{
	uint8_t tmp[sizeof(__m256i)];
	_mm256_storeu_si256((__m256i *)tmp, reg);
	for (uint32_t i = 0; i < sizeof(__m256i); i++)
		printf("%3d ", tmp[sizeof(__m256i) - 1 - i]);
	printf("\n");
}
#endif

#ifdef __SSE4_2__
inline void uint8_t_show(const __m128i reg)
{
	uint8_t tmp[sizeof(__m128i)];
	_mm_storeu_si128((__m128i *)tmp, reg);
	for (uint32_t i = 0; i < sizeof(__m128i); i++)
	{
		if ((i % 4 == 0) && (i != 0))
			printf("| ");
		printf("%3d ", tmp[sizeof(__m128i) - 1 - i]);
	}
	printf("\n");
}
#endif

inline void int8_t_show(const int8_t *ptr)
{
	assert(ptr != nullptr);
	for (uint32_t i = 0; i < 32; i++)
		printf("%4d ", ptr[i]);
	printf("\n");
}

inline void uint8_t_show(const uint8_t *ptr)
{
	assert(ptr != nullptr);
	for (uint32_t i = 0; i < 32; i++)
	{
		if ((i % 16 == 0) && (i != 0))
			printf("\n");
		printf("%4d ", ptr[i]);
	}
	printf("\n");
}

inline void int8_t_show(const int8_t *ptr, const int32_t length)
{
	assert(ptr != nullptr);
	assert(length != 0);
	for (int32_t i = 0; i < length; i += 32)
		int8_t_show(ptr + i);
	printf("\n");
}

inline void uint8_t_show(const uint8_t *ptr, const int32_t length)
{
	assert(ptr != nullptr);
	assert(length != 0);
	for (int32_t i = 0; i < length; i += 32)
		uint8_t_show(ptr + i);
	printf("\n");
}

#endif