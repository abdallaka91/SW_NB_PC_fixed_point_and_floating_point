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
#pragma once
#include "definitions/custom_types.hpp"
#include "features/archi.hpp"
//
//
//
//
//
template <int gf_size>
void f_function_freq_in(
	symbols_s<gf_size> *__restrict dst,
	const symbols_s<gf_size> *__restrict src_a,
	const symbols_s<gf_size> *__restrict src_b,
	const int n_symbols)
{
	for (int s = 0; s < n_symbols; s++)
	{
		for (int i = 0; i < (int) gf_size; i++)
		{
			dst[s].value[i] = src_a[s].value[i] * src_b[s].value[i];
		}
	}
}
//
//
//
//
//
template <int gf_size>
void f_function_proba_in(
	symbols_s<gf_size> *__restrict dst,
	const symbols_s<gf_size> *__restrict src_a,
	const symbols_s<gf_size> *__restrict src_b,
	const int n_symbols)
{
	for (int s = 0; s < n_symbols; s++)
	{
		symbols_s<gf_size> tmp_a;
		for (int i = 0; i < (int) gf_size; i++)
			tmp_a.value[i] = src_a[s].value[i];
		FWHT<gf_size>(tmp_a.value);

		symbols_s<gf_size> tmp_b;
		for (int i = 0; i < (int) gf_size; i++)
			tmp_b.value[i] = src_b[s].value[i];
		FWHT<gf_size>(tmp_b.value);

#if FWHT_COUNTER_ENABLE
		fwht_call_counter += 2;
#endif

		//
		// Element-wise multiplication of the two input symbols because we are in frequency domain !
		//
		for (size_t i = 0; i < gf_size; i++)
		{
			dst[s].value[i] = tmp_a.value[i] * tmp_b.value[i]; // TODO : attention au facteur 10x qui est magique !!!
		}
	}
}
//
//
//
//
//
