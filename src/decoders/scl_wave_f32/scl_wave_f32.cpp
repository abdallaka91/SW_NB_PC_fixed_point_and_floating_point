#include "scl_wave_f32.hpp"
#include "./impl/f_function.hpp"
#include "./impl/g_function.hpp"
// These headers are not used directly but defines template functions and MUST be included here
#include "./middle_node_after_g.hpp" // IWYU pragma: keep
#include "./middle_node_after_f.hpp"

/**
 *
 * @param n
 * @param frozen_symb
 */
template <int gf_size>
scl_wave_f32<gf_size>::scl_wave_f32(const int n, const int *frozen_symb, const int L, const int C, const int P, const bool _debug)
	: decoder(gf_size, n, frozen_symb), maxLists(L), nSplit(C), debug(_debug), p_order(n), n_lists(n)
{
	//
	// Creation des données internes
	//
	c_internal = new symbols_s<gf_size>*[maxLists];
	for (int l = 0; l < maxLists; l++)
		c_internal[l] = new symbols_s<gf_size>[N];

	c_tSymbol = new uint16_t *[maxLists];
	for (int l = 0; l < maxLists; l++)
		c_tSymbol[l] = new uint16_t[N];

	c_dSymbol = new uint16_t *[maxLists];
	for (int l = 0; l < maxLists; l++)
		c_dSymbol[l] = new uint16_t[N];
	//
	// Creation des données internes (copies pour le tri)
	//
	t_internal = new symbols_s<gf_size>*[maxLists];
	for (int l = 0; l < maxLists; l++)
		t_internal[l] = new symbols_s<gf_size>[N];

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
	penalties = allocate_metrics(P);

	//
	//
	//
#ifdef _INTERNAL_PROFILING_
	stats.resize(N);
	for (int n = 0; n < N; n++) {
		stats[n].resize(maxLists);
		for (int l = 0; l < maxLists; l++) {
			stats[n][l] = 0;
		}
	}
#endif
}

/**
 *
 */
template <int gf_size>
scl_wave_f32<gf_size>::scl_wave_f32()
	: decoder(0, 0, nullptr), maxLists(0), nSplit(0), debug(false)
{
	c_internal = nullptr;
	c_tSymbol  = nullptr;
	c_dSymbol  = nullptr;
	t_internal = nullptr;
	t_tSymbol  = nullptr;
	t_dSymbol  = nullptr;
	printf("(EE) Error we should never be there...\n");
	printf("(EE) %s %d\n", __FILE__, __LINE__);
	exit(EXIT_FAILURE);
}
//
//
//
//
template <int gf_size>
scl_wave_f32<gf_size>::~scl_wave_f32()
{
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

#ifdef _INTERNAL_PROFILING_
	for (int n = 0; n < N; n++) {
		if (frozen[n] == false) {

			if( p_order[n] < K/2 )  color_bred();
			printf("Symbol %2d [%2d/%d]: ", n, p_order[n], K);
			if( p_order[n] < K/2 )  color_reset();

			for (int l = 0; l < maxLists; l++) {
				if ( stats[n][l] == 0 ) color_bgreen();
				printf("%8d ", stats[n][l]);
				if ( stats[n][l] == 0 ) color_reset();
			}
			printf("\n");
		}
	}
#endif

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
void scl_wave_f32<gf_size>::execute(void *s_channel, uint16_t *decoded)
{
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
	cur_nLists = 1;//maxLists; // une seule et unique liste pour débuter
	//
	execute_real(s_channel);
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
void scl_wave_f32<gf_size>::execute_real(void *s_channel)
{
	symbols_s<gf_size> *channel = static_cast<symbols_s<gf_size> *>(s_channel);
	const int n = N / 2;
	//
	if (debug == true) {
		printf("(DD) wave_scl<gf_size>::execute_real::f_function_proba_in (size = %d)\n", n);
	}
	//
	for (int i = 0; i < n; i++)
	{
		f_function_proba_in<gf_size>(c_internal[0] + i, channel + i, channel + n + i);
	}
#if 0
	for (int l = 1; l < maxLists; l++)
	{
		for (int i = 0; i < n; i++)
		{
			c_internal[l][i] = c_internal[0][i];
		}
	}
#endif
	//
	middle_node_after_f(0, n, 0, 0, n, 0); // On descend à gauche
	//
	for (int l = 0; l < cur_nLists; l++) {
		for (int i = 0; i < n; i++) {
			g_function_proba_in<gf_size>(c_internal[l] + i, channel + i, channel + n + i, c_tSymbol[l][i]);
		}
	}
	//
	middle_node_after_g(0, n, 0, 0, n, n);
}
//
//
//
//
template <int gf_size>
void scl_wave_f32<gf_size>::swap_buffers( ) {
	const auto b_internal = c_internal;
	const auto b_tSymbol = c_tSymbol;
	const auto b_dSymbol = c_dSymbol;
	c_internal  = t_internal;
	c_tSymbol   = t_tSymbol;
	c_dSymbol   = t_dSymbol;
	t_internal  = b_internal;
	t_tSymbol   = b_tSymbol;
	t_dSymbol   = b_dSymbol;
}
//
//
//
//
template <int gf_size>
void scl_wave_f32<gf_size>::create_list(const int list_id, float* ptr_data)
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
		ptr_data[Si]  = 0.f; // on annule l'element pour la prochaine iteration
		const scl_choice_f32 c = {list_id, s, Si, p_Si, p_score, l_scores[list_id].score, n_score};
		c_scores[position + s] = c;
	}
}
//
//
//
//
//
template <int gf_size>
void scl_wave_f32<gf_size>::initia_lists(float* ptr_data, const int symbol_id)
{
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

	if ( debug == true ) {
		printf("Updating cList = %d\n", cur_nLists);
		printf("      to cList = %d\n", n_lists[symbol_id]);
	}
	//
	cur_nLists = n_lists[symbol_id];
	//
	// On initialise toutes les liste à partir de la premiere, la seule qui
	// a été mise à jour jusqu'à présent !
	//
	for (int l = 1; l < cur_nLists; l++) {
		memcpy(c_internal[l], c_internal[0], N * sizeof(symbols_s<gf_size>));
		memcpy(c_tSymbol[l],  c_tSymbol [0], symbol_id * sizeof(uint16_t));
		memcpy(c_dSymbol[l],  c_dSymbol [0], symbol_id * sizeof(uint16_t));
	}
	//
	if (debug == true) {
		printf_lists(symbol_id + 1);
	}
	//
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
//
//
//
//
//
template <int gf_size>
void scl_wave_f32<gf_size>::update_lists(const int symbol_id) {

	if (debug == true) {
		dump_score(symbol_id);
	}

	std::sort(c_scores.begin(), c_scores.end(), OrdreCroissant);
	//dump_score(symbol_id);

	//
	// On regarde combien de listes on doit conserver !
	//
	cur_nLists = n_lists[symbol_id];


	for (int l = 0; l < cur_nLists; l++)
	{
#if 0
		memcpy(t_internal[l], c_internal[c_scores[l].list_idx], N * sizeof(symbols_s<gf_size>));
		memcpy(t_tSymbol[l],  c_tSymbol [c_scores[l].list_idx], symbol_id * sizeof(uint16_t));
		memcpy(t_dSymbol[l],  c_dSymbol [c_scores[l].list_idx], symbol_id * sizeof(uint16_t));
#else
		my_memcpy<gf_size>(t_internal[l], c_internal[c_scores[l].list_idx], N);
		my_memcpy<gf_size>(t_tSymbol[l],  c_tSymbol [c_scores[l].list_idx], N);
		my_memcpy<gf_size>(t_dSymbol[l],  c_dSymbol [c_scores[l].list_idx], N);
#endif
	}

	swap_buffers();

	for (int l = 0; l < cur_nLists; l++)
	{
		c_dSymbol[l][symbol_id] = c_scores[l].symbol_v;
		c_tSymbol[l][symbol_id] = c_scores[l].symbol_v;
		l_scores[l].idx         = c_scores[l].list_idx;
		l_scores[l].score       = c_scores[l].n_score;
	}

#ifdef _INTERNAL_PROFILING_
	for (int l = 0; l < maxLists; l++)
	{
		bool ok = isCorrectlyCorrected(c_dSymbol[l], results, symbol_id + 1);
		stats[symbol_id][l] += ok;
	}
#endif

	if (debug == true) {
		for (int l = 0; l < maxLists; l++)
			dump_list(l, symbol_id + 1); // on inclu le symbol qui vient d'être choisi !
	}
}
//
//
//
//
template <int gf_size>
void scl_wave_f32<gf_size>::printf_lists(const int maxSymbol, const std::string m) {
	for (int l = 0; l < maxLists; l++) {
		dump_list(l, maxSymbol, m);
	}
}
//
//
//
//
template <int gf_size>
void scl_wave_f32<gf_size>::dump_list(const int list_idx, const int nDecSymbol, const std::string m)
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
		//if (frozen[p] == false)
			printf("%3d", c_dSymbol[list_idx][p]);
	}
	printf("]\n");
	printf("%s# - tSymbol [", m.c_str());
	for (int p = 0; p < nDecSymbol; p++)
	{
		//if (frozen[p] == false)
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
void scl_wave_f32<gf_size>::dump_score(const int nDecSymbol, const std::string m)
{
	printf("#########################################\n");
	for (int l = 0; l < (int)c_scores.size(); l++) {

		if (isCorrectlyCorrected(c_dSymbol[c_scores[l].list_idx], results, nDecSymbol))
		{
			printf("\e[1;33m");
		}
		else
		{
			printf("\e[1;31m");
		}
		printf("%s", m.c_str());

		printf(" | L: %d | Symb: %2d - Prob: %7.5f - Sc : %7.3f | Prv: %7.3f - New: %7.3f | ",
			   c_scores[l].list_idx,
			   c_scores[l].symbol_v,
			   c_scores[l].s_score,
			   c_scores[l].p_score,
			   c_scores[l].l_score,
			   c_scores[l].n_score);
#if 0
		for (int p = 0; p < nDecSymbol; p++)
		{
			if (frozen[p] == false)
				printf("%d ", c_dSymbol[c_scores[l].list_idx][p]);
		}
#endif
		printf("\n");
		printf("\e[0m");
	}

}
//
//
#if (_GF_ == 8) || defined(ALL_GFs)
template class scl_wave_f32<8>;
#endif

#if (_GF_ == 16) || defined(ALL_GFs)
template class scl_wave_f32<16>;
#endif

#if (_GF_ == 32) || defined(ALL_GFs)
template class scl_wave_f32<32>;
#endif

#if (_GF_ == 64) || defined(ALL_GFs)
template class scl_wave_f32<64>;
#endif

#if (_GF_ == 128) || defined(ALL_GFs)
template class scl_wave_f32<128>;
#endif

#if (_GF_ == 256) || defined(ALL_GFs)
template class scl_wave_f32<256>;
#endif

#if (_GF_ == 512) || defined(ALL_GFs)
template class scl_wave_f32<512>;
#endif

#if (_GF_ == 1024) || defined(ALL_GFs)
template class scl_wave_f32<1024>;
#endif

#if (_GF_ == 2048) || defined(ALL_GFs)
template class scl_wave_f32<2048>;
#endif

#if (_GF_ == 4096) || defined(ALL_GFs)
template class scl_wave_f32<4096>;
#endif
