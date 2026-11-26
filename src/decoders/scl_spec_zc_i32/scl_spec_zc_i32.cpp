#include "scl_spec_zc_i32.hpp"
#include "./impl/f_function.hpp"
#include "./impl/g_function.hpp"
#include "./middle_node_after_g.hpp" // IWYU pragma: keep
#include "./middle_node_after_f.hpp"
//
//
//
//
//
template <int gf_size>
scl_spec_zc_i32<gf_size>::scl_spec_zc_i32(const int n, const int *frozen_symb, const int L, const int C, const int P, const bool _debug)
	: decoder(gf_size, n, frozen_symb), maxLists(L), nSplit(C), log2N(std::log2(n)), debug(_debug)
{
	//
	// Creation des données internes
	//
	f_channel = new symbols_i32<gf_size>[N];

	c_internal = new symbols_i32<gf_size>*[maxLists];
	for (int l = 0; l < maxLists; l++)
		c_internal[l] = new symbols_i32<gf_size>[N];
	//
	c_tSymbol = new uint16_t *[maxLists];
	for (int l = 0; l < maxLists; l++)
		c_tSymbol[l] = new uint16_t[N];
	//
	c_dSymbol = new uint16_t *[maxLists];
	for (int l = 0; l < maxLists; l++)
		c_dSymbol[l] = new uint16_t[N];
	//
	t_tSymbol = new uint16_t *[maxLists];
	for (int l = 0; l < maxLists; l++)
		t_tSymbol[l] = new uint16_t[N];

	t_dSymbol = new uint16_t *[maxLists];
	for (int l = 0; l < maxLists; l++)
		t_dSymbol[l] = new uint16_t[N];
	//
	results = new uint16_t[N];
	//
	l_scores.resize(maxLists);
	c_scores.resize(maxLists * nSplit);
	//
	c_l_items = new uint8_t*[maxLists];
	for (int l = 0; l < maxLists; l++)
		c_l_items[l] = new uint8_t[log2N];
	//
	t_l_items = new uint8_t*[maxLists];
	for (int l = 0; l < maxLists; l++)
		t_l_items[l] = new uint8_t[log2N];
	//
	penalties = allocate_metrics(P);
}
//
//
//
//
//
template <int gf_size>
scl_spec_zc_i32<gf_size>::scl_spec_zc_i32()
	: decoder(0, 0, nullptr), maxLists(0), nSplit(0), log2N(std::log2(0)), debug(false)
{
	f_channel  = nullptr;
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
template <int gf_size>
scl_spec_zc_i32<gf_size>::~scl_spec_zc_i32()
{
	delete[] f_channel;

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
		delete[] t_dSymbol[l];
	delete[] t_dSymbol;

	for (int l = 0; l < maxLists; l++)
		delete[] t_tSymbol[l];
	delete[] t_tSymbol;

	for (int l = 0; l < maxLists; l++)
		delete[] c_l_items[l];
	delete[] c_l_items;

	for (int l = 0; l < maxLists; l++)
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
void scl_spec_zc_i32<gf_size>::execute(void *s_channel, uint16_t *decoded)
{
	const symbols_s<gf_size> *channel = static_cast<symbols_s<gf_size> *>(s_channel);
	for (int i = 0; i < N; i++)
	{
		f_channel[i] = convert_to_symbols_i32<gf_size>(channel[i]);
	}

	dec_start();
	//
	if (debug == true)
	{
		printf("##########################################################\n");
		printf("#\n");
		printf("# STARTING DECODING !\n");
		printf("#\n");
	}
	//
	first_leaf = true;
	//
	// On initialise les identifiants des listes
	//
	for (int l = 0; l < maxLists; l++)
		for (int x = 0; x < log2N; x++)
			c_l_items[l][x] = 0;
	//
	execute_real(f_channel);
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
void scl_spec_zc_i32<gf_size>::execute_real(void *s_channel)
{
	symbols_i32<gf_size> *channel = static_cast<symbols_i32<gf_size> *>(s_channel);
	const int n = N / 2;
	//
	if (debug == true) {
		printf("(DD) spec_scl_zc<gf_size>::execute_real::f_function_proba_in (size = %d)\n", n);
	}
	//
	for (int i = 0; i < n; i++)
	{
		f_function_proba_in<gf_size>(c_internal[0] + i, channel + i, channel + n + i);
	}
	for (int l = 1; l < maxLists; l++)
	{
		for (int i = 0; i < n; i++)
		{
			c_internal[l][i] = c_internal[0][i];
		}
	}
	//
	middle_node_after_f(0, n, 0, 0, n, 0, 0); // On descend à gauche
	//
	for (int l = 0; l < maxLists; l++) {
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
template <int gf_size>
void scl_spec_zc_i32<gf_size>::swap_buffers( ) {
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
template <int gf_size>
void scl_spec_zc_i32<gf_size>::create_list(const int list_id, int32_t* fix_data)
{
	//
	// Patch pour le SC-Fixed
	//
	float ptr_data[gf_size];
	for (int x = 0; x < gf_size; x++)
		ptr_data[x] = (float)fix_data[x] / I_type::NBITS_FACT; /* OK */
	normalize<gf_size>(ptr_data);
	vec_max<gf_size>(ptr_data, 1e-15);
	//
	// Patch pour le SC-Fixed
	//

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
void scl_spec_zc_i32<gf_size>::initia_lists(int32_t* fix_data, const int symbol_id)
{
	if (debug == true)
	{
		printf("(II) initia_lists\n");
	}
	//
	// Patch pour le SC-Fixed
	//
	float ptr_data[gf_size];
	for (int x = 0; x < gf_size; x++)
		ptr_data[x] = (float)fix_data[x] / I_type::NBITS_FACT; /* OK */
	normalize<gf_size>(ptr_data);
	vec_max<gf_size>(ptr_data, 1e-15);
	//
	// Patch pour le SC-Fixed
	//

	float p_Smax = 0.f;
	for (int l = 0; l < maxLists; l++)
	{
		//
		const uint16_t Sf = argmax<gf_size>(ptr_data);
/*¨BLG*/const float p_Sf  = ptr_data[Sf];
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
			printf("%2d (%2d => %1.3f) ", l_scores[l].idx, Sf, l_scores[l].score);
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
void my_memcpy(float* __restrict dst, const float* __restrict src, const int size) {
	const int length = gf_size * size;
	for (int x = 0; x < length; x++) {
		dst[x] = src[x];
	}
}

template <int gf_size>
void my_memcpy(symbols_s<gf_size>* __restrict dst, const symbols_s<gf_size>* __restrict src, const int size) {
	my_memcpy<gf_size>((float*)dst, (const float*)src, size);
}

template <int gf_size>
void my_memcpy(uint16_t* __restrict dst, const uint16_t* __restrict src, const int size) {
	const int length = size;
	for (int x = 0; x < length; x++) {
		dst[x] = src[x];
	}
}
template <int gf_size>
void my_memcpy(uint8_t* __restrict dst, const uint8_t* __restrict src, const int size) {
	const int length = size;
	for (int x = 0; x < length; x++) {
		dst[x] = src[x];
	}
}
//
//
//
//
//
template <int gf_size>
void scl_spec_zc_i32<gf_size>::update_lists(const int symbol_id) {

	if (debug == true) {
		for (int l = 0; l < maxLists; l++)
			dump_list(l, symbol_id);
		dump_score(symbol_id, "BEFORE", true);
	}

	std::sort(c_scores.begin(), c_scores.end(), OrdreCroissant);

	for (int l = 0; l < maxLists; l++)
	{
		my_memcpy<gf_size>(t_l_items[l], c_l_items[c_scores[l].list_idx], log2N);
		my_memcpy<gf_size>(t_tSymbol[l], c_tSymbol [c_scores[l].list_idx], N);
		my_memcpy<gf_size>(t_dSymbol[l], c_dSymbol [c_scores[l].list_idx], N);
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
}
//
//
//
//
template <int gf_size>
void scl_spec_zc_i32<gf_size>::printf_lists(const int maxSymbol, const std::string m)
{
	for (int l = 0; l < maxLists; l++){
		dump_list(l, maxSymbol, m);	
	}
}
//
//
//
//
template <int gf_size>
void scl_spec_zc_i32<gf_size>::dump_list(const int list_idx, const int nDecSymbol, const std::string m)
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
	printf("%s# - t_l_items [", m.c_str());
	for (int p = 0; p < log2N; p++)
	{
		printf("%3d", t_l_items[list_idx][p]);
	}
	printf("]\n");
	printf("\e[0m");
}
//
//
//
//
template <int gf_size>
void scl_spec_zc_i32<gf_size>::dump_score(const int nDecSymbol, const std::string m, const bool allScores)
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
// ============================================================
//  Fonction d'allocation externe
// ============================================================
//
decoder* allocate_scl_spec_zc_i32(const int GF, const int N, const int* f_vector, const int nList, const int nSplit, const int metric, const bool debug)
{
	decoder* ptr = nullptr;
		 if (GF ==    8) ptr = new scl_spec_zc_i32<   8>(N, f_vector, nList, nSplit, metric, debug);
	else if (GF ==   16) ptr = new scl_spec_zc_i32<  16>(N, f_vector, nList, nSplit, metric, debug);
	else if (GF ==   32) ptr = new scl_spec_zc_i32<  32>(N, f_vector, nList, nSplit, metric, debug);
	else if (GF ==   64) ptr = new scl_spec_zc_i32<  64>(N, f_vector, nList, nSplit, metric, debug);
	else if (GF ==  128) ptr = new scl_spec_zc_i32< 128>(N, f_vector, nList, nSplit, metric, debug);
	else if (GF ==  256) ptr = new scl_spec_zc_i32< 256>(N, f_vector, nList, nSplit, metric, debug);
	else if (GF ==  512) ptr = new scl_spec_zc_i32< 512>(N, f_vector, nList, nSplit, metric, debug);
	else if (GF == 1024) ptr = new scl_spec_zc_i32<1024>(N, f_vector, nList, nSplit, metric, debug);
	return ptr;
}
