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
#include "scl_naive_f32.hpp"
#include "./impl/f_function.hpp"
#include "./impl/g_function.hpp"
#include <algorithm>
#include <cmath>
//
//
void my_memcpy(void* __restrict _dst, void* __restrict _src, int size) {
	char* __restrict dst = (char*)_dst;
	char* __restrict src = (char*)_src;
	for (int i = 0; i < size; i++) {
		dst[i] = src[i];
	}
}
//
//
#define _DEBUG_1_ false
#define _DEBUG_2_ false
//
template <int gf_size>
inline void show(const float *symb, const bool freq)
{
	if (freq) printf("Frequency values\n");
	else printf("Probability values\n");
	for (int i = 0; i < (int) gf_size; i++)
	{
		if (i == 0)
			printf("%3d :", i);
		else if (i % 8 == 0)
			printf("\n%3d :", i);
		printf("%+1.3f ", symb[i]);
	}
	printf("\n");
}
//
//
//
template <int gf_size>
scl_naive_f32<gf_size>::scl_naive_f32(const int n, const int *frozen_symb, const int L, const int C, const int P, const bool _debug)
	: decoder(gf_size, n, frozen_symb), maxLists(L), nSplit(C), debug(_debug)
{
	channel = new symbols_t[N];
	//
	// Creation des données internes
	//
	c_internal = new symbols_tagged<gf_size>*[maxLists];
	for (int l = 0; l < maxLists; l++)
		c_internal[l] = new symbols_t[N];

	c_tSymbol = new uint16_t *[maxLists];
	for (int l = 0; l < maxLists; l++)
		c_tSymbol[l] = new uint16_t[N];

	c_dSymbol = new uint16_t *[maxLists];
	for (int l = 0; l < maxLists; l++)
		c_dSymbol[l] = new uint16_t[N];
	//
	// Creation des données internes (copies pour le tri)
	//
	t_internal = new symbols_tagged<gf_size>*[maxLists];
	for (int l = 0; l < maxLists; l++)
		t_internal[l] = new symbols_t[N];

	t_tSymbol = new uint16_t *[maxLists];
	for (int l = 0; l < maxLists; l++)
		t_tSymbol[l] = new uint16_t[N];

	t_dSymbol = new uint16_t *[maxLists];
	for (int l = 0; l < maxLists; l++)
		t_dSymbol[l] = new uint16_t[N];

	//
	// Données pour le mode Genie-Aided
	//
	results = new uint16_t[N];

	//
	// Les scores des différentes listes
	//
	l_scores.resize(maxLists);
	c_scores.resize(maxLists * nSplit);

	//
	// On choisi les fonctions de pénalisation des listes
	//
	//
	penalties = allocate_metrics(P);
}
//
//
//
//
//
template <int gf_size>
scl_naive_f32<gf_size>::scl_naive_f32()
	: decoder(0, 0, nullptr), maxLists(0), nSplit(0)
{
	c_internal = nullptr;
	c_tSymbol = nullptr;
	c_dSymbol = nullptr;
	t_internal = nullptr;
	t_tSymbol = nullptr;
	t_dSymbol = nullptr;
	printf("(EE) Error we should never be there...\n");
	printf("(EE) %s %d\n", __FILE__, __LINE__);
	exit(EXIT_FAILURE);
}
//
//
//
//
//
inline int ratio(const double a, const double b) {
	const double c = 100.0 * (a / b);
	return (int)std::round(c);
}
template <int gf_size>
scl_naive_f32<gf_size>::~scl_naive_f32()
{
#ifdef _TIME_MEASURE_
	printf("sum_exec_time = %12.3f (---) (---)\n",     sum_exec_time / 1000.0);
	printf("t_exec_leaf   = %12.3f (%2d%%) (---)\n",   t_exec_leaf   / 1000.0, ratio(t_exec_leaf, sum_exec_time));
	printf("t_exec_sort   = %12.3f (%2d%%) (%2d%%)\n", t_exec_sort   / 1000.0, ratio(t_exec_sort, sum_exec_time), ratio(t_exec_sort, t_exec_leaf));
	printf("t_exec_copy   = %12.3f (%2d%%) (%2d%%)\n", t_exec_copy   / 1000.0, ratio(t_exec_copy, sum_exec_time), ratio(t_exec_copy, t_exec_leaf));
#endif


	delete[] channel;

	for (int l = 0; l < maxLists; l++)
		delete[] c_internal[l];
	delete[] c_internal;

	for (int l = 0; l < maxLists; l++)
		delete[] c_dSymbol[l];
	delete[] c_dSymbol;

	for (int l = 0; l < maxLists; l++)
		delete[] c_tSymbol[l];
	delete[] c_tSymbol;

	for (int l = 0; l < maxLists; l++)
		delete[] t_internal[l];
	delete[] t_internal;

	for (int l = 0; l < maxLists; l++)
		delete[] t_dSymbol[l];
	delete[] t_dSymbol;

	for (int l = 0; l < maxLists; l++)
		delete[] t_tSymbol[l];
	delete[] t_tSymbol;

	delete[] results;

	delete penalties;
}
//
//
//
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
//
//
//
template <int gf_size>
void scl_naive_f32<gf_size>::execute(void *s_channel, uint16_t *decoded)
{
	dec_start();
	//
	//
	// DEBUG DEBUG DEBUG DEBUG DEBUG DEBUG DEBUG DEBUG
	if (debug == true)
	{
		printf("##########################################################\n");
		printf("#\n");
		printf("# STARTING DECODING !\n");
		printf("#\n");
	}

	first_leaf = true;

	//
	//
	execute_real(s_channel, decoded);
	//
	//
	bool is_correct = false;
	for (int l = 0; l < maxLists; l++)
	{
		if (isCorrectlyCorrected(c_dSymbol[l], results, N) == true)
		{
			for (int i = 0; i < N; i++)
			{
				decoded[i] = c_dSymbol[l][i];
			}
			if (debug == true)
			{
				printf(">>> LIST %d : is correct ;-)\n", l);
			}
			is_correct = true;
			break;
		}
	}
	if (is_correct == false)
	{
		if (debug == true)
		{
			printf(">>> No list was identified as correct\n");
		}
		for (int i = 0; i < N; i++)
		{
			decoded[i] = c_dSymbol[0][i];
		}
	}
	//
	// on doit identifier les bons symbols ...
	//
	if (debug == true)
	{
		if (isCorrectlyCorrected(decoded, results, N))
		{
			printf(">>> SCL successfully decoded a list !!!\n");
		}
		else
		{
			printf(">>> SCL failed to decoded a list !!!\n");
			for (int l = 0; l < maxLists; l++) {
				for (int i = 0; i < N; i++) {
					printf("%2d ", (int)c_dSymbol[l][i]);
				}
				printf("\n");
			}
			for (int i = 0; i < N; i++) {
				printf("%2d ", (int)results[i]);
			}
			printf("\n");
			exit(EXIT_FAILURE);
		}
	}
	//
	dec_stop();
}
//
//
//
//
//
template <int gf_size>
void scl_naive_f32<gf_size>::execute_real(void *s_channel, uint16_t *) // decoded removed
{
	//
	//
	//
	symbols_s<gf_size> *i_channel = static_cast<symbols_s<gf_size> *>(s_channel);
	for (int i = 0; i < N; i++)
	{
		channel[i] = convert_to_symbols_tagged<gf_size>(i_channel[i].value,  false);
	}
	//
	const int n = N / 2; // Assuming size is the number of symbols
	//
	// On fait le calcul une fois et on recopie ;-)
	//
	for (int i = 0; i < n; i++)
	{
		f_function(c_internal[0] + i, channel + i, channel + n + i);
	}
	for (int l = 1; l < maxLists; l++)
	{
		for (int i = 0; i < n; i++)
		{
			c_internal[l][i] = c_internal[0][i];
		}
	}
	//
	middle_node(0, 0 + n, 0, 0, n, 0); // On descend à gauche
	//
	for (int l = 0; l < maxLists; l++)
	{ // mode SC-LIST
		for (int i = 0; i < n; i++)
		{
			g_function(c_internal[l] + i, channel + i, channel + n + i, c_tSymbol[l][i]);
		}
	}
	//
	middle_node(0, 0 + n, 0, 0, n, n); // On descend à droite
	//
}
//
//
//
//
//
template <int gf_size>
void scl_naive_f32<gf_size>::middle_node(
	int o_inputs,		 // Inputs are the symbols from the channel (from the right)
	int o_internal,		 // Internal nodes are the symbols computed during the process (to the left)
	int o_decoded,		 // Decoded symbols are the final output of the decoder (done on the left)
	int o_symbols,		 // Symbols are the ones going from leafs to root (done on the left)
	int size,			 // Size is the number of symbols (should be a power of 2)
	const int symbol_id) // Symbol ID is the index of the FIRST symbol in the symbols array
{
	const int n = size / 2; // Assuming size is the number of symbols
	//
	for (int l = 0; l < maxLists; l++)
	{
		for (int i = 0; i < n; i++)
		{
			f_function(c_internal[l] + o_internal + i, c_internal[l] + o_inputs + i, c_internal[l] + o_inputs + i + n);
		}
	}
	//
	if (n == 1)
	{
		leaf_node(o_internal, o_decoded, o_symbols, symbol_id);
	}
	else
	{
		middle_node(o_internal, o_internal + n, o_decoded, o_symbols, n, symbol_id);
	}
	//
	for (int l = 0; l < maxLists; l++)
	{
		for (int i = 0; i < n; i++)
		{
			g_function(c_internal[l] + o_internal + i, c_internal[l] + o_inputs + i, c_internal[l] + o_inputs + n + i, c_tSymbol[l][symbol_id + i]);
		}
	}
	//
	if (n == 1)
	{
		leaf_node( o_internal, o_decoded, o_symbols, symbol_id + n);
	}
	else
	{
		middle_node(o_internal, o_internal + n, o_decoded, o_symbols, n, symbol_id + n);
	}
	//
	for (int l = 0; l < maxLists; l++)
	{
		for (int i = 0; i < n; i++)
		{
			c_tSymbol[l][symbol_id + i] ^= c_tSymbol[l][symbol_id + n + i];
		}
	}
	//
}
//
//
//
//
template <int gf_size>
void scl_naive_f32<gf_size>::dump_list(const int list_idx, const int nDecSymbol, const std::string m)
{
	if (isCorrectlyCorrected(c_dSymbol[list_idx], results, nDecSymbol))
	{
		printf("\e[1;32m");
	}
	else
	{
		printf("\e[1;31m");
	}
	printf("%s# Dumping list %d\n", m.c_str(), list_idx);
	printf("%s# - Score : %1.3f\n", m.c_str(), l_scores[list_idx].score);
	printf("%s# - dSymbol [", m.c_str());
	for (int p = 0; p < nDecSymbol; p++)
	{
		if (frozen[p] == false)
			printf("%3d", c_dSymbol[list_idx][p]);
	}
	printf("]\n");
	printf("%s# - tSymbol [", m.c_str());
	for (int p = 0; p < nDecSymbol; p++)
	{
		if (frozen[p] == false)
			printf("%3d", c_tSymbol[list_idx][p]);
	}
	printf("]\n");
	printf("\e[0m");
}
//
//
//
//
template <int gf_size>
void scl_naive_f32<gf_size>::dump_score(const int nDecSymbol, const std::string m, const bool allScores)
{
	const int length = (allScores == true) ? c_scores.size() : maxLists;
	for (int l = 0; l < length; l++) {

		if (isCorrectlyCorrected(c_dSymbol[c_scores[l].list_idx], results, nDecSymbol) && (results[nDecSymbol] == c_scores[l].symbol_v ))
		{
			printf("\e[1;32m");
		}
		else if (isCorrectlyCorrected(c_dSymbol[c_scores[l].list_idx], results, nDecSymbol))
		{
			printf("\e[1;33m");
		}
		else
		{
			printf("\e[1;31m");
		}
		printf("%s", m.c_str());

		printf(" | L: %d | Symb: %2d - Prob: %0.3f - Sc : %7.3f | Prv: %7.3f - New: %7.3f | ",
			   c_scores[l].list_idx,
			   c_scores[l].symbol_v,
			   c_scores[l].s_score,
			   c_scores[l].p_score,
			   c_scores[l].l_score,
			   c_scores[l].n_score);

		for (int p = 0; p < nDecSymbol; p++)
		{
			if (frozen[p] == false)
				printf("%d ", c_dSymbol[c_scores[l].list_idx][p]);
		}
		printf("\n");
		printf("\e[0m");
	}
}
//
//
//
//
template <int gf_size>
void scl_naive_f32<gf_size>::leaf_node(
	int o_var,
	int ,
	int ,
	const int symbol_id)
{
#ifdef _TIME_MEASURE_
	const auto t_leaf_start = std::chrono::steady_clock::now();
#endif

	// DEBUG DEBUG DEBUG DEBUG DEBUG DEBUG DEBUG DEBUG
	if (debug == true)
	{
		printf("LEAF NODE %d\n", symbol_id);
	}
	// DEBUG DEBUG DEBUG DEBUG DEBUG DEBUG DEBUG DEBUG

	//////////////////////////////////////////////////////////////////////////////
	//
	// On conversion des freq. => proba si nécessaire
	//
	for (int l = 0; l < maxLists; l++)
	{
		if (c_internal[l][o_var].is_freq)
		{
			FWHT<gf_size>(c_internal[l][o_var].value);
			c_internal[l][o_var].is_freq = false;
		}
	}

	//////////////////////////////////////////////////////////////////////////////
	//
	// On normalise la valeur des probablilités
	//
	for (int l = 0; l < maxLists; l++)
	{
		normalize<gf_size>(c_internal[l][o_var].value);
	}
	if (debug == true)
	{
		show<gf_size>(c_internal[0][o_var].value);
	}

	//////////////////////////////////////////////////////////////////////////////
	//
	// Frozen leaf, on ne se prends pas la tete ;-)
	//
	if ( frozen[symbol_id] == true )
	{
		for (int l = 0; l < maxLists; l++)
		{
			c_tSymbol[l][symbol_id] = 0;
			c_dSymbol[l][symbol_id] = 0;
		}
		//
		if (first_leaf == true)
			return;
		//
		for (int l = 0; l < maxLists; l++)
		{
			const uint16_t Si = argmax<gf_size>(c_internal[l][o_var].value);
			const float p_Si = c_internal[l][o_var].value[Si];
			const float p_Sf = std::max(c_internal[l][o_var].value[0], 1e-12f);
			l_scores[l].score += penalties->frozen_penalty(p_Si, p_Sf);
		}
#ifdef _TIME_MEASURE_
		const auto t_leaf_stop = std::chrono::steady_clock::now();
		const double time_us = std::chrono::duration<double, std::micro>(t_leaf_stop - t_leaf_start).count();
		t_exec_leaf += time_us;
#endif
		return;
	}

	//////////////////////////////////////////////////////////////////////////////
	//
	// Si c'est le premier symbol que l'on décode alors on attribue a chaque
	// liste un des argmax que l'on a choisi (pas trop le choix...)
	//
	if (first_leaf == true)
	{
		float* ptr_data = c_internal[0][o_var].value;
		if (debug == true)
			show<gf_size>(ptr_data);
		initia_lists( ptr_data, symbol_id );
		first_leaf = false;
#ifdef _TIME_MEASURE_
		const auto t_leaf_stop = std::chrono::steady_clock::now();
		const double time_us = std::chrono::duration<double, std::micro>(t_leaf_stop - t_leaf_start).count();
		t_exec_leaf += time_us;
#endif
		return;
	}

	//////////////////////////////////////////////////////////////////////////////
	//
	// On calcule toutes les possibilités qui s'ouvrent à nous ;-)
	//
	for (int l = 0; l < maxLists; l++)
	{
		float* ptr_data = c_internal[l][o_var].value;
		create_list( l, ptr_data );
	}
	//
	// On a 2L possibilités
	//
	if (debug == true) {
		for (int l = 0; l < maxLists; l++)
			dump_list(l, symbol_id);
		dump_score(symbol_id, "BEFORE", true);
	}

	update_lists(symbol_id);
#ifdef _TIME_MEASURE_
	const auto t_leaf_stop = std::chrono::steady_clock::now();
	const double time_us = std::chrono::duration<double, std::micro>(t_leaf_stop - t_leaf_start).count();
	t_exec_leaf += time_us;
#endif
}
//
//
//
//
//
template <int gf_size>
void scl_naive_f32<gf_size>::swap_buffers( ) {
	const auto b_internal = c_internal;
	const auto b_tSymbol = c_tSymbol;
	const auto b_dSymbol = c_dSymbol;
	c_internal   = t_internal;
	c_tSymbol    = t_tSymbol;
	c_dSymbol    = t_dSymbol;
	t_internal   = b_internal;
	t_tSymbol    = b_tSymbol;
	t_dSymbol    = b_dSymbol;
}
//
//
//
//
//
template <int gf_size>
void scl_naive_f32<gf_size>::create_list(const int list_id, float* ptr_data)
{
	const int position = list_id * nSplit;
	float p_Smax = 0.f;
	for (int s = 0; s < nSplit; s++)
	{
		const uint16_t Si = argmax<gf_size>(ptr_data);
		const float  p_Si = ptr_data[Si];
		p_Smax = (s == 0) ? p_Si : p_Smax;
		//
		const float p_score = penalties->symbol_penalty(p_Smax, p_Si);
		const float n_score = l_scores[list_id].score + p_score;
		//
		ptr_data[Si]  = 0.f;
		scl_choice_f32 c = {list_id, s, Si, p_Si, p_score, l_scores[list_id].score, n_score};
		c_scores[position + s] = c;
	}
}
//
//
//
//
//
template <int gf_size>
void scl_naive_f32<gf_size>::initia_lists(float* ptr_data, const int symbol_id)
{
	if (debug == true)
	{
		printf("(II) initia_lists\n");
	}

	float p_Smax = 0.f;
	for (int l = 0; l < maxLists; l++)
	{
		//
		const uint16_t Sf = argmax<gf_size>(ptr_data);
		const float p_Sf  = ptr_data[Sf];
		p_Smax = (l == 0) ? p_Sf : p_Smax;
		//
		c_dSymbol[l][symbol_id] = Sf;
		c_tSymbol[l][symbol_id] = Sf;
		l_scores[l].idx         = l;
		l_scores[l].score = penalties->first_penalty(p_Smax, p_Sf);
		//
		ptr_data[Sf] = 0.f;
		if (debug == true)
		{
			printf("%2d (%1.3f) ", l_scores[l].idx, l_scores[l].score);
		}
	}
	if (debug == true)
	{
		printf("\n(II) End of initia_lists\n");
		if (debug == true) {
			for (int l = 0; l < maxLists; l++)
				dump_list(l, symbol_id + 1);
		}
	}
}
//
//
//
//
//
template <int gf_size>
void scl_naive_f32<gf_size>::update_lists(const int symbol_id) {

#ifdef _TIME_MEASURE_
	auto t_sort_start = std::chrono::steady_clock::now();
#endif

	if (debug == true) {
		for (int l = 0; l < maxLists; l++)
			dump_list(l, symbol_id);
		dump_score(symbol_id, "BEFORE", true);
	}

	std::sort(c_scores.begin(), c_scores.end(), OrdreCroissant);

#ifdef _TIME_MEASURE_
	auto t_sort_stop = std::chrono::steady_clock::now();
	double time_us = std::chrono::duration<double, std::micro>(t_sort_stop - t_sort_start).count();
	t_exec_sort += time_us;
#endif

	for (int l = 0; l < maxLists; l++)
	{
		memcpy(t_internal[l], c_internal[c_scores[l].list_idx], N * sizeof(symbols_t));
		memcpy(t_tSymbol[l],  c_tSymbol [c_scores[l].list_idx], N * sizeof(uint16_t));
		memcpy(t_dSymbol[l],  c_dSymbol [c_scores[l].list_idx], N * sizeof(uint16_t));
	}

	if (debug == true) {
		printf("########## AFTER SORTING ##########\n");
		dump_score(symbol_id, "AFTER ", false);
	}
	swap_buffers();

	for (int l = 0; l < maxLists; l++)
	{
		c_dSymbol[l][symbol_id] = c_scores[l].symbol_v;
		c_tSymbol[l][symbol_id] = c_scores[l].symbol_v;
		l_scores[l].idx         = c_scores[l].list_idx;
		l_scores[l].score       = c_scores[l].n_score;
	}

	if (debug == true) {
		for (int l = 0; l < maxLists; l++)
			dump_list(l, symbol_id + 1);
	}
#ifdef _TIME_MEASURE_
	auto t_copy_stop = std::chrono::steady_clock::now();
	time_us = std::chrono::duration<double, std::micro>(t_copy_stop - t_sort_stop).count();
	t_exec_copy += time_us;
#endif
}
//
//
//
//
//
#if (_GF_ == 8) || defined(ALL_GFs)
template class scl_naive_f32<8>;
#endif
#if (_GF_ == 16) || defined(ALL_GFs)
template class scl_naive_f32<16>;
#endif
#if (_GF_ == 32) || defined(ALL_GFs)
template class scl_naive_f32<32>;
#endif
#if (_GF_ == 64) || defined(ALL_GFs)
template class scl_naive_f32<64>;
#endif
#if (_GF_ == 128) || defined(ALL_GFs)
template class scl_naive_f32<128>;
#endif
#if (_GF_ == 256) || defined(ALL_GFs)
template class scl_naive_f32<256>;
#endif
#if (_GF_ == 512) || defined(ALL_GFs)
template class scl_naive_f32<512>;
#endif
#if (_GF_ == 1024) || defined(ALL_GFs)
template class scl_naive_f32<1024>;
#endif
#if (_GF_ == 2048) || defined(ALL_GFs)
template class scl_naive_f32<2048>;
#endif
#if (_GF_ == 4096) || defined(ALL_GFs)
template class scl_naive_f32<4096>;
#endif
//
//
//
//
//
