#include "scl_spec_zc_f32_t.hpp"
#include "./impl/f_function.hpp"
#include "./impl/g_function.hpp"
#include "./middle_node_after_g.hpp" // IWYU pragma: keep
#include "./middle_node_after_f.hpp"
//
#include "../scl_shared/sorting/fast_sorter.hpp"
#include "../scl_shared/sorting/partial_sort_network.hpp"
#include "../scl_shared/vec_copy/simd_memcpy.hpp"
//
//
//
//
//
template <int gf_size, int Ns, int log2N, int nLists, int nSplit>
scl_spec_zc_f32_t<gf_size, Ns, log2N, nLists, nSplit>::scl_spec_zc_f32_t(const int *frozen_symb, const int P)
	: decoder(gf_size, Ns, frozen_symb)
{
	//
	// Creation des données internes
	//
	c_internal = new symbols_s<gf_size>*[nLists];
	for (int l = 0; l < nLists; l++)
		c_internal[l] = new symbols_s<gf_size>[Ns];
	//
	c_tSymbol = new uint16_t *[nLists];
	for (int l = 0; l < nLists; l++)
		c_tSymbol[l] = new uint16_t[Ns];
	//
	c_dSymbol = new uint16_t *[nLists];
	for (int l = 0; l < nLists; l++)
		c_dSymbol[l] = new uint16_t[Ns];
	//
	t_tSymbol = new uint16_t *[nLists];
	for (int l = 0; l < nLists; l++)
		t_tSymbol[l] = new uint16_t[Ns];

	t_dSymbol = new uint16_t *[nLists];
	for (int l = 0; l < nLists; l++)
		t_dSymbol[l] = new uint16_t[Ns];
	//
	results = new uint16_t[Ns];
	//
	l_scores.resize(nLists);
	c_scores.resize(nLists * nSplit);
	//
	c_l_items = new uint8_t*[nLists];
	for (int l = 0; l < nLists; l++)
		c_l_items[l] = new uint8_t[log2N];
	//
	t_l_items = new uint8_t*[nLists];
	for (int l = 0; l < nLists; l++)
		t_l_items[l] = new uint8_t[log2N];
	//
	penalties = allocate_metrics(P);
}
//
//
//
//
//
template <int gf_size, int Ns, int log2N, int nLists, int nSplit>
scl_spec_zc_f32_t<gf_size, Ns, log2N, nLists, nSplit>::scl_spec_zc_f32_t()
	: decoder(0, 0, nullptr)
{
	c_internal = nullptr;
	c_tSymbol  = nullptr;
	c_dSymbol  = nullptr;
	c_l_items  = nullptr;
	t_l_items  = nullptr;
	t_tSymbol  = nullptr;
	t_dSymbol  = nullptr;
	results    = nullptr;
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
template <int gf_size, int Ns, int log2N, int nLists, int nSplit>
scl_spec_zc_f32_t<gf_size, Ns, log2N, nLists, nSplit>::~scl_spec_zc_f32_t()
{
#ifdef _TIME_MEASURE_
	printf("sum_exec_time = %12.3f (---) (---)\n",     sum_exec_time / 1000.0);
	printf("t_exec_leaf   = %12.3f (%2d%%) (---)\n",   t_exec_leaf   / 1000.0, ratio(t_exec_leaf, sum_exec_time));
	printf("t_exec_sort   = %12.3f (%2d%%) (%2d%%)\n", t_exec_sort   / 1000.0, ratio(t_exec_sort, sum_exec_time), ratio(t_exec_sort, t_exec_leaf));
	printf("t_exec_copy   = %12.3f (%2d%%) (%2d%%)\n", t_exec_copy   / 1000.0, ratio(t_exec_copy, sum_exec_time), ratio(t_exec_copy, t_exec_leaf));
#endif

	for (int l = 0; l < nLists; l++)
		delete[] c_internal[l];
	delete[] c_internal;

	for (int l = 0; l < nLists; l++)
		delete[] c_dSymbol[l];
	delete[] c_dSymbol;

	for (int l = 0; l < nLists; l++)
		delete[] c_tSymbol[l];
	delete[] c_tSymbol;

	for (int l = 0; l < nLists; l++)
		delete[] t_dSymbol[l];
	delete[] t_dSymbol;

	for (int l = 0; l < nLists; l++)
		delete[] t_tSymbol[l];
	delete[] t_tSymbol;

	for (int l = 0; l < nLists; l++)
		delete[] c_l_items[l];
	delete[] c_l_items;

	for (int l = 0; l < nLists; l++)
		delete[] t_l_items[l];
	delete[] t_l_items;

	delete[] results;

	delete penalties;
}
//
//
//
//
//
inline bool isCorrectlyCorrected(const uint16_t *dec, const uint16_t *ref, const int Nsymb)
{
	bool is_correct = true;
	for (int i = 0; i < Nsymb; i++)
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
template <int gf_size, int Ns, int log2N, int nLists, int nSplit>
void scl_spec_zc_f32_t<gf_size, Ns, log2N, nLists, nSplit>::execute(void *s_channel, uint16_t *decoded)
{
	dec_start();
	//
	first_leaf = true;
	//
	execute_real(s_channel);
	//
	bool is_correct = false;
	for (int l = 0; l < nLists; l++)
	{
		if (isCorrectlyCorrected(c_dSymbol[l], results, Ns) == true)
		{
			memcpy_u16<Ns>(decoded, c_dSymbol[l]);
			is_correct = true;
			break;
		}
	}
	if (is_correct == false)
	{
			memcpy_u16<Ns>(decoded, c_dSymbol[0]);
	}
	//
	// on doit identifier les bons symbols ...
	//
	dec_stop();
}
//
//
//
//
//
template <int gf_size, int Ns, int log2N, int nLists, int nSplit>
void scl_spec_zc_f32_t<gf_size, Ns, log2N, nLists, nSplit>::execute_real(void *s_channel)
{
	symbols_s<gf_size> *channel = static_cast<symbols_s<gf_size> *>(s_channel);
	const int n = Ns / 2;
	//
	for (int i = 0; i < n; i++)
	{
		f_function_proba_in<gf_size>(c_internal[0] + i, channel + i, channel + n + i);
	}
	for (int l = 1; l < nLists; l++)
	{
		for (int i = 0; i < n; i++)
		{
			c_internal[l][i] = c_internal[0][i];
		}
	}
	//
	middle_node_after_f(0, n, 0, 0, n, 0, 0); // On descend à gauche
	//
	for (int l = 0; l < nLists; l++) {
		for (int i = 0; i < n; i++)
		{
			g_function_proba_in<gf_size>(c_internal[l] + i, channel + i, channel + n + i, c_tSymbol[l][i]);
		}
		c_l_items[l][0] = l;
	}
	//
	middle_node_after_g(0, n, 0, 0, n, n, 0);
}
//
//
//
//
template <int gf_size, int Ns, int log2N, int nLists, int nSplit>
void scl_spec_zc_f32_t<gf_size, Ns, log2N, nLists, nSplit>::swap_buffers( ) {
	const auto b_l_items  = c_l_items;
	const auto b_tSymbol = c_tSymbol;
	const auto b_dSymbol = c_dSymbol;
	c_l_items   = t_l_items;
	c_tSymbol   = t_tSymbol;
	c_dSymbol   = t_dSymbol;
	t_l_items   = b_l_items;
	t_tSymbol   = b_tSymbol;
	t_dSymbol   = b_dSymbol;
}
//
//
//
//
template <int gf_size, int Ns, int log2N, int nLists, int nSplit>
void scl_spec_zc_f32_t<gf_size, Ns, log2N, nLists, nSplit>::create_list(const int list_id, float* ptr_data)
{
#define _NEW_DESIGN_
#ifndef _NEW_DESIGN_
	const int position = list_id * nSplit;
	float p_Smax = 0.f;
	for (int s = 0; s < nSplit; s++)
	{
		const uint16_t Si = argmax<gf_size>(ptr_data);
		const float  p_Si = ptr_data[Si];
		p_Smax = (s == 0) ? p_Si : p_Smax;
		//
		const float p_score   = penalties->symbol_penalty(p_Smax, p_Si);
		const int32_t n_score = l_scores[list_id].score + int32_t(4096.f * p_score);
		//
		ptr_data[Si]  = 0.f;
		c_scores[position + s] = {uint16_t(list_id), uint16_t(Si), n_score};
	}
#else
	const int position = (list_id == 0) ? 0 : nSplit; // On charge dans (0...L-1) ou bien dans (L...2L-1)

	//
	//
	//
	if ( list_id != 0 ) {
		if ( l_scores[list_id].score < c_scores[ nSplit - 1 ].n_score ) {
			return;
		}
	}

	//
	//
	//
	float p_Smax = 0.f;
	for (int s = 0; s < nSplit; s++)
	{
		const uint16_t Si = argmax<gf_size>(ptr_data);
		const float  p_Si = ptr_data[Si];
		p_Smax = (s == 0) ? p_Si : p_Smax;
		//
		const float p_score   = penalties->symbol_penalty(p_Smax, p_Si);
		const int32_t n_score = l_scores[list_id].score + int32_t(4096.f * p_score);
		//
		ptr_data[Si]           = 0.f;
		c_scores[position + s] = {uint16_t(list_id), uint16_t(Si), n_score};
	}
	//
	// Si on a deux liste alors on peut trier
	//
	if ( list_id != 0 ) {
#ifdef _TIME_MEASURE_
		auto t_sort_start = std::chrono::steady_clock::now();
#endif
		top_half_pruned<2 * nLists>( (int64_t*)(c_scores.data()) );
#ifdef _TIME_MEASURE_
		auto t_sort_stop = std::chrono::steady_clock::now();
		double time_us = std::chrono::duration<double, std::micro>(t_sort_stop - t_sort_start).count();
		t_exec_sort += time_us;
#endif
	}
#endif
}
//
//
//
//
//
template <int gf_size, int Ns, int log2N, int nLists, int nSplit>
void scl_spec_zc_f32_t<gf_size, Ns, log2N, nLists, nSplit>::initia_lists(float* ptr_data, const int symbol_id)
{
	float p_Smax = 0.f;
	for (int l = 0; l < nLists; l++)
	{
		//
		const uint16_t Sf = argmax<gf_size>(ptr_data);
		const float p_Sf  = ptr_data[Sf];
		p_Smax = (l == 0) ? p_Sf : p_Smax;
		//
		c_dSymbol[l][symbol_id] = Sf;
		c_tSymbol[l][symbol_id] = Sf;
		l_scores[l].idx         = l;
		l_scores[l].score       = int32_t(4096.f * penalties->first_penalty(p_Smax, p_Sf) );
		//
		ptr_data[Sf] = 0.f;
	}
}
//
//
//
//
//
template <int gf_size, int Ns, int log2N, int nLists, int nSplit>
void scl_spec_zc_f32_t<gf_size, Ns, log2N, nLists, nSplit>::update_lists(const int symbol_id)
{
	//
	// Fonction de tri pas tres rapide...;
	//
#ifndef _NEW_DESIGN_
	int64_t* p_start = (int64_t*)(c_scores.data());
	int64_t* p_mid   = (int64_t*)(c_scores.data() + nLists);
	int64_t* p_stop  = (int64_t*)(c_scores.data() + nLists * nLists);
	std::partial_sort(p_start, p_mid, p_stop, [](int64_t a, int64_t b){return a > b;});
#endif
#ifdef _TIME_MEASURE_
	auto t_copy_start = std::chrono::steady_clock::now();
#endif

	for (int l = 0; l < nLists; l++) {
		const int src = c_scores[l].list_idx;
		for (int x = 0; x < log2N; x++)
			t_l_items[l][x] = c_l_items[src][x];
		memcpy_u16<Ns>(t_tSymbol[l], c_tSymbol[src]);
		memcpy_u16<Ns>(t_dSymbol[l], c_dSymbol[src]);
	}

	swap_buffers();

	for (int l = 0; l < nLists; l++)
	{
		c_dSymbol[l][symbol_id] = c_scores[l].symbol_v;
		c_tSymbol[l][symbol_id] = c_scores[l].symbol_v;
		l_scores[l].idx         = c_scores[l].list_idx;
		l_scores[l].score       = c_scores[l].n_score;
	}
#ifdef _TIME_MEASURE_
	auto t_copy_stop = std::chrono::steady_clock::now();
	auto time_us = std::chrono::duration<double, std::micro>(t_copy_stop - t_copy_start).count();
	t_exec_copy += time_us;
#endif
}
//
//
//
//
decoder* allocate_scl_spec_zc_f32_t(const int GF, const int N, const int* f_vector, const int nList, const int nSplit, const int metric)
{
	if ( nList != nSplit ) {
		printf("Error !\n");
		exit(EXIT_FAILURE);
	}

	decoder* ptr = nullptr;
	     if ((GF ==    8) && (N == 64) && (nList ==  1)) ptr = new scl_spec_zc_f32_t<   8,  64, 6,  1,  1>(f_vector, metric);
	else if ((GF ==    8) && (N == 64) && (nList ==  2)) ptr = new scl_spec_zc_f32_t<   8,  64, 6,  2,  2>(f_vector, metric);
	else if ((GF ==    8) && (N == 64) && (nList ==  4)) ptr = new scl_spec_zc_f32_t<   8,  64, 6,  4,  4>(f_vector, metric);
	else if ((GF ==    8) && (N == 64) && (nList ==  8)) ptr = new scl_spec_zc_f32_t<   8,  64, 6,  8,  8>(f_vector, metric);
	else if ((GF ==    8) && (N == 64) && (nList == 16)) ptr = new scl_spec_zc_f32_t<   8,  64, 6, 16, 16>(f_vector, metric);
	else if ((GF ==    8) && (N == 64) && (nList == 32)) ptr = new scl_spec_zc_f32_t<   8,  64, 6, 32, 32>(f_vector, metric);
	//
	//
	//
	//
	else if ((GF ==   64) && (N ==  64) && (nList ==  1)) ptr = new scl_spec_zc_f32_t<  64,  64, 6,  1,  1>(f_vector, metric);
	else if ((GF ==   64) && (N ==  64) && (nList ==  2)) ptr = new scl_spec_zc_f32_t<  64,  64, 6,  2,  2>(f_vector, metric);
	else if ((GF ==   64) && (N ==  64) && (nList ==  4)) ptr = new scl_spec_zc_f32_t<  64,  64, 6,  4,  4>(f_vector, metric);
	else if ((GF ==   64) && (N ==  64) && (nList ==  8)) ptr = new scl_spec_zc_f32_t<  64,  64, 6,  8,  8>(f_vector, metric);
	else if ((GF ==   64) && (N ==  64) && (nList == 16)) ptr = new scl_spec_zc_f32_t<  64,  64, 6, 16, 16>(f_vector, metric);
	else if ((GF ==   64) && (N ==  64) && (nList == 32)) ptr = new scl_spec_zc_f32_t<  64,  64, 6, 32, 32>(f_vector, metric);
	//
	else if ((GF ==   64) && (N == 128) && (nList ==  1)) ptr = new scl_spec_zc_f32_t<  64, 128, 7,  1,  1>(f_vector, metric);
	else if ((GF ==   64) && (N == 128) && (nList ==  2)) ptr = new scl_spec_zc_f32_t<  64, 128, 7,  2,  2>(f_vector, metric);
	else if ((GF ==   64) && (N == 128) && (nList ==  4)) ptr = new scl_spec_zc_f32_t<  64, 128, 7,  4,  4>(f_vector, metric);
	else if ((GF ==   64) && (N == 128) && (nList ==  8)) ptr = new scl_spec_zc_f32_t<  64, 128, 7,  8,  8>(f_vector, metric);
	else if ((GF ==   64) && (N == 128) && (nList == 16)) ptr = new scl_spec_zc_f32_t<  64, 128, 7, 16, 16>(f_vector, metric);
	else if ((GF ==   64) && (N == 128) && (nList == 32)) ptr = new scl_spec_zc_f32_t<  64, 128, 7, 32, 32>(f_vector, metric);
	//
	else if ((GF ==   64) && (N == 256) && (nList ==  1)) ptr = new scl_spec_zc_f32_t<  64, 256, 8,  1,  1>(f_vector, metric);
	else if ((GF ==   64) && (N == 256) && (nList ==  2)) ptr = new scl_spec_zc_f32_t<  64, 256, 8,  2,  2>(f_vector, metric);
	else if ((GF ==   64) && (N == 256) && (nList ==  4)) ptr = new scl_spec_zc_f32_t<  64, 256, 8,  4,  4>(f_vector, metric);
	else if ((GF ==   64) && (N == 256) && (nList ==  8)) ptr = new scl_spec_zc_f32_t<  64, 256, 8,  8,  8>(f_vector, metric);
	else if ((GF ==   64) && (N == 256) && (nList == 16)) ptr = new scl_spec_zc_f32_t<  64, 256, 8, 16, 16>(f_vector, metric);
	else if ((GF ==   64) && (N == 256) && (nList == 32)) ptr = new scl_spec_zc_f32_t<  64, 256, 8, 32, 32>(f_vector, metric);
	//
	else if ((GF ==   64) && (N == 512) && (nList ==  1)) ptr = new scl_spec_zc_f32_t<  64, 512, 9,  1,  1>(f_vector, metric);
	else if ((GF ==   64) && (N == 512) && (nList ==  2)) ptr = new scl_spec_zc_f32_t<  64, 512, 9,  2,  2>(f_vector, metric);
	else if ((GF ==   64) && (N == 512) && (nList ==  4)) ptr = new scl_spec_zc_f32_t<  64, 512, 9,  4,  4>(f_vector, metric);
	else if ((GF ==   64) && (N == 512) && (nList ==  8)) ptr = new scl_spec_zc_f32_t<  64, 512, 9,  8,  8>(f_vector, metric);
	else if ((GF ==   64) && (N == 512) && (nList == 16)) ptr = new scl_spec_zc_f32_t<  64, 512, 9, 16, 16>(f_vector, metric);
	else if ((GF ==   64) && (N == 512) && (nList == 32)) ptr = new scl_spec_zc_f32_t<  64, 512, 9, 32, 32>(f_vector, metric);
	//
	else if ((GF ==   64) && (N == 1024) && (nList ==  1)) ptr = new scl_spec_zc_f32_t<  64, 1024, 10,  1,  1>(f_vector, metric);
	else if ((GF ==   64) && (N == 1024) && (nList ==  2)) ptr = new scl_spec_zc_f32_t<  64, 1024, 10,  2,  2>(f_vector, metric);
	else if ((GF ==   64) && (N == 1024) && (nList ==  4)) ptr = new scl_spec_zc_f32_t<  64, 1024, 10,  4,  4>(f_vector, metric);
	else if ((GF ==   64) && (N == 1024) && (nList ==  8)) ptr = new scl_spec_zc_f32_t<  64, 1024, 10,  8,  8>(f_vector, metric);
	else if ((GF ==   64) && (N == 1024) && (nList == 16)) ptr = new scl_spec_zc_f32_t<  64, 1024, 10, 16, 16>(f_vector, metric);
	else if ((GF ==   64) && (N == 1024) && (nList == 32)) ptr = new scl_spec_zc_f32_t<  64, 1024, 10, 32, 32>(f_vector, metric);
	//
	//
	//
	//
	else if ((GF ==  128) && (N ==  64) && (nList ==  1)) ptr = new scl_spec_zc_f32_t< 128,  64, 6,  1,  1>(f_vector, metric);
	else if ((GF ==  128) && (N ==  64) && (nList ==  2)) ptr = new scl_spec_zc_f32_t< 128,  64, 6,  2,  2>(f_vector, metric);
	else if ((GF ==  128) && (N ==  64) && (nList ==  4)) ptr = new scl_spec_zc_f32_t< 128,  64, 6,  4,  4>(f_vector, metric);
	else if ((GF ==  128) && (N ==  64) && (nList ==  8)) ptr = new scl_spec_zc_f32_t< 128,  64, 6,  8,  8>(f_vector, metric);
	else if ((GF ==  128) && (N ==  64) && (nList == 16)) ptr = new scl_spec_zc_f32_t< 128,  64, 6, 16, 16>(f_vector, metric);
	else if ((GF ==  128) && (N ==  64) && (nList == 32)) ptr = new scl_spec_zc_f32_t< 128,  64, 6, 32, 32>(f_vector, metric);
	//
	//
	else if ((GF ==  128) && (N == 128) && (nList ==  1)) ptr = new scl_spec_zc_f32_t< 128, 128, 7,  1,  1>(f_vector, metric);
	else if ((GF ==  128) && (N == 128) && (nList ==  2)) ptr = new scl_spec_zc_f32_t< 128, 128, 7,  2,  2>(f_vector, metric);
	else if ((GF ==  128) && (N == 128) && (nList ==  4)) ptr = new scl_spec_zc_f32_t< 128, 128, 7,  4,  4>(f_vector, metric);
	else if ((GF ==  128) && (N == 128) && (nList ==  8)) ptr = new scl_spec_zc_f32_t< 128, 128, 7,  8,  8>(f_vector, metric);
	else if ((GF ==  128) && (N == 128) && (nList == 16)) ptr = new scl_spec_zc_f32_t< 128, 128, 7, 16, 16>(f_vector, metric);
	else if ((GF ==  128) && (N == 128) && (nList == 32)) ptr = new scl_spec_zc_f32_t< 128, 128, 7, 32, 32>(f_vector, metric);
	//
	//
	else if ((GF ==  128) && (N == 256) && (nList ==  1)) ptr = new scl_spec_zc_f32_t< 128, 256, 8,  1,  1>(f_vector, metric);
	else if ((GF ==  128) && (N == 256) && (nList ==  2)) ptr = new scl_spec_zc_f32_t< 128, 256, 8,  2,  2>(f_vector, metric);
	else if ((GF ==  128) && (N == 256) && (nList ==  4)) ptr = new scl_spec_zc_f32_t< 128, 256, 8,  4,  4>(f_vector, metric);
	else if ((GF ==  128) && (N == 256) && (nList ==  8)) ptr = new scl_spec_zc_f32_t< 128, 256, 8,  8,  8>(f_vector, metric);
	else if ((GF ==  128) && (N == 256) && (nList == 16)) ptr = new scl_spec_zc_f32_t< 128, 256, 8, 16, 16>(f_vector, metric);
	else if ((GF ==  128) && (N == 256) && (nList == 32)) ptr = new scl_spec_zc_f32_t< 128, 256, 8, 32, 32>(f_vector, metric);
	//
	//
	//
	//
	else if ((GF ==  256) && (N ==  64) && (nList ==  1)) ptr = new scl_spec_zc_f32_t< 256,  64, 6,  1,  1>(f_vector, metric);
	else if ((GF ==  256) && (N ==  64) && (nList ==  2)) ptr = new scl_spec_zc_f32_t< 256,  64, 6,  2,  2>(f_vector, metric);
	else if ((GF ==  256) && (N ==  64) && (nList ==  4)) ptr = new scl_spec_zc_f32_t< 256,  64, 6,  4,  4>(f_vector, metric);
	else if ((GF ==  256) && (N ==  64) && (nList ==  8)) ptr = new scl_spec_zc_f32_t< 256,  64, 6,  8,  8>(f_vector, metric);
	else if ((GF ==  256) && (N ==  64) && (nList == 16)) ptr = new scl_spec_zc_f32_t< 256,  64, 6, 16, 16>(f_vector, metric);
	else if ((GF ==  256) && (N ==  64) && (nList == 32)) ptr = new scl_spec_zc_f32_t< 256,  64, 6, 32, 32>(f_vector, metric);
	//
	//
	else if ((GF ==  256) && (N == 128) && (nList ==  1)) ptr = new scl_spec_zc_f32_t< 256, 128, 7,  1,  1>(f_vector, metric);
	else if ((GF ==  256) && (N == 128) && (nList ==  2)) ptr = new scl_spec_zc_f32_t< 256, 128, 7,  2,  2>(f_vector, metric);
	else if ((GF ==  256) && (N == 128) && (nList ==  4)) ptr = new scl_spec_zc_f32_t< 256, 128, 7,  4,  4>(f_vector, metric);
	else if ((GF ==  256) && (N == 128) && (nList ==  8)) ptr = new scl_spec_zc_f32_t< 256, 128, 7,  8,  8>(f_vector, metric);
	else if ((GF ==  256) && (N == 128) && (nList == 16)) ptr = new scl_spec_zc_f32_t< 256, 128, 7, 16, 16>(f_vector, metric);
	else if ((GF ==  256) && (N == 128) && (nList == 32)) ptr = new scl_spec_zc_f32_t< 256, 128, 7, 32, 32>(f_vector, metric);
	//
	//
	else if ((GF ==  256) && (N == 256) && (nList ==  1)) ptr = new scl_spec_zc_f32_t< 256, 256, 8,  1,  1>(f_vector, metric);
	else if ((GF ==  256) && (N == 256) && (nList ==  2)) ptr = new scl_spec_zc_f32_t< 256, 256, 8,  2,  2>(f_vector, metric);
	else if ((GF ==  256) && (N == 256) && (nList ==  4)) ptr = new scl_spec_zc_f32_t< 256, 256, 8,  4,  4>(f_vector, metric);
	else if ((GF ==  256) && (N == 256) && (nList ==  8)) ptr = new scl_spec_zc_f32_t< 256, 256, 8,  8,  8>(f_vector, metric);
	else if ((GF ==  256) && (N == 256) && (nList == 16)) ptr = new scl_spec_zc_f32_t< 256, 256, 8, 16, 16>(f_vector, metric);
	else if ((GF ==  256) && (N == 256) && (nList == 32)) ptr = new scl_spec_zc_f32_t< 256, 256, 8, 32, 32>(f_vector, metric);
	//
	//
	return ptr;
}
