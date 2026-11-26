/*
 * Copyright Université Rennes and Université Bretagne Sud
 * contributor(s) : Bertrand Le Gal,
 *                  Abdallah Abdallah,
 *                  Camille  Monière (2025-2026)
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
#include "decoders/specialized_pruning/decoder_specialized_pruning.hpp"
//
//
//
//
//
template <int gf_size>
class scl_fast_sc : public decoder
{
  public:
	//
	//
	scl_fast_sc(): decoder(0, 0, nullptr), dec1(0, nullptr)
	{
		results = nullptr;
		dec2    = nullptr;
		printf("(EE) Error we should never be there...\n");
		printf("(EE) %s %d\n", __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	//
	//
	scl_fast_sc(const int n, const int *frozen_symb, decoder* _dec2)
		: decoder(gf_size, n, frozen_symb), dec1(n, frozen_symb)
	{
		dec2    = _dec2;
		results = new uint16_t[N];
	}
	//
	//
	~scl_fast_sc()
	{
		delete[] results;
		delete   dec2;
	}
	//
	//
	virtual void execute(void *channel, uint16_t *decoded)
	{
		dec_start();

		dec1.execute(channel, decoded);

		if (isCorrectlyCorrected(decoded, results, N) == true)
		{
			dec_stop();
			return;
		}
		dec2->execute(channel, decoded);
		dec_stop();
	}
	//
	//
	virtual void setResult(const uint16_t *decoded)
	{
		for (int i = 0; i < N; i++)
		{
			results[i] = decoded[i];
		}
		dec2->setResult(decoded);
	}
	//
	//
	virtual void setReliability(const uint16_t* node_order) final {
		dec1.setReliability(node_order);
		dec2->setReliability(node_order);
	}
	//
	//
private:
	decoder_specialized_pruning<gf_size> dec1;
	decoder* dec2;
	//
	//
	uint16_t *results; // les résultats attendus pour le mode GENIE
	//
	//
	inline bool isCorrectlyCorrected(const uint16_t *dec, const uint16_t *ref, const int N)
	{
		bool is_correct = true;
		for (int i = 0; i < N; i++)
		{
			is_correct &= (dec[i] == ref[i]);
		}
		return is_correct;
	}
	//
	//
};
//
//
//
//
//
decoder* allocate_fast_scl(const int GF, const int N, const int *frozen_symb, decoder* _dec2) {
	decoder* ptr = nullptr;
		 if (GF ==    8) ptr = new scl_fast_sc<   8>(N, frozen_symb, _dec2);
	else if (GF ==   16) ptr = new scl_fast_sc<  16>(N, frozen_symb, _dec2);
	else if (GF ==   32) ptr = new scl_fast_sc<  32>(N, frozen_symb, _dec2);
	else if (GF ==   64) ptr = new scl_fast_sc<  64>(N, frozen_symb, _dec2);
	else if (GF ==  128) ptr = new scl_fast_sc< 128>(N, frozen_symb, _dec2);
	else if (GF ==  256) ptr = new scl_fast_sc< 256>(N, frozen_symb, _dec2);
	else if (GF ==  512) ptr = new scl_fast_sc< 512>(N, frozen_symb, _dec2);
	else if (GF == 1024) ptr = new scl_fast_sc<1024>(N, frozen_symb, _dec2);
	else if (GF == 2048) ptr = new scl_fast_sc<2048>(N, frozen_symb, _dec2);
	else if (GF == 4096) ptr = new scl_fast_sc<4096>(N, frozen_symb, _dec2);
	return ptr;
}
//
//
//
//
//
