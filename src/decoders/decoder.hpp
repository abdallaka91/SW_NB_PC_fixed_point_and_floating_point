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
#include <chrono>
#include <iostream>
#include <ostream>
#include <vector>
//
//
//
//
//

//
//
//
inline void color_reset  (){ printf("\e[0m"); }

inline void color_red    (){ printf("\e[0;31m"); }
inline void color_green  (){ printf("\e[0;32m"); }
inline void color_yellow (){ printf("\e[0;33m"); }
inline void color_blue   (){ printf("\e[0;34m"); }
inline void color_white  (){ printf("\e[0;37m"); }

inline void color_bred   (){ printf("\e[1;31m"); }
inline void color_bgreen (){ printf("\e[1;32m"); }
inline void color_byellow(){ printf("\e[1;33m"); }
inline void color_bblue  (){ printf("\e[1;34m"); }
inline void color_bwhite (){ printf("\e[1;37m"); }

//
//
class decoder
{
  public:
	decoder(const int _gf_, const int _n_, const int *frozen_symb);
	virtual ~decoder();
	virtual void execute(void *channel, uint16_t *decoded) = 0;
	virtual void setResult(const uint16_t *)
	{
	}
	virtual void setReliability(const uint16_t *)
	{
	}

  public:
	virtual int64_t n_decoded_frames() final;
	virtual float dec_avg_info_mbps() final;
	virtual float dec_min_info_mbps() final;
	virtual float dec_max_info_mbps() final;

	virtual float dec_avg_coded_mbps() final;
	virtual float dec_min_coded_mbps() final;
	virtual float dec_max_coded_mbps() final;

	virtual float dec_avg_latency() final;
	virtual float dec_min_latency() final;
	virtual float dec_max_latency() final;

	virtual int n() final;
	virtual int k() final;
	virtual int gf() final;

  protected:
	void dec_start();
	void dec_stop();

  protected:
	int64_t n_decoding;

private:
	std::chrono::steady_clock::time_point t_start;
	double min_exec_time;
	double max_exec_time;
	double last_exec_time;

protected:
	double sum_exec_time;

protected:
	int GF;
	int N;
	int K;

	std::vector<int32_t> frozen;
	std::vector<int32_t> fiabilite;
};
//
//
//
//
//
