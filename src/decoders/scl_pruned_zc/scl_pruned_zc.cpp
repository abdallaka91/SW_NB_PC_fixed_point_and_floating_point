#include "scl_pruned_zc.hpp"
//
//
//
template <int gf_size>
inline void proba_zero_removal(float *s1, const float seuil = 1e-10f)
{
	for (int i = 0; i < (int)gf_size; i++)
		s1[i] = std::fmaxf(s1[i], seuil);
}
//
//
//
extern void local_remove_xors(uint16_t *values, int size);
extern void remove_xors(uint16_t *values, int size);
//
//
// Implémentations des nœuds spécialisés (ordre : leaf < rate0 < rate1 < rep < spc)
//
#include "./impl/node_leaf.hpp"
#include "./impl/node_rate_0.hpp"
#include "./impl/node_rate_1.hpp"
#include "./impl/node_rep.hpp"
#include "./impl/node_spc.hpp"
//
// Fonctions F et G
//
#include "./impl/f_function.hpp"
#include "./impl/g_function.hpp"
//
//
// ============================================================
//  Constructeur principal
// ============================================================
//
template <int gf_size>
scl_pruned_zc<gf_size>::scl_pruned_zc(
	const int n, const int *frozen_symb,
	const int L, const int RepEnable, const int metric, const bool _debug)
	: decoder(gf_size, n, frozen_symb),
	  f_tree_cnt(0), f_tree(nullptr), pruned_tree(n),
	  maxLists(L), nSplit(L), log2N(std::log2(n)), debug(_debug)
{
	//
	// Données internes — une entrée par liste
	//
	c_internal = new symbols_s<gf_size> *[maxLists];
	for (int l = 0; l < maxLists; l++)
		c_internal[l] = new symbols_s<gf_size>[N];

	c_tSymbol = new uint16_t *[maxLists];
	for (int l = 0; l < maxLists; l++)
		c_tSymbol[l] = new uint16_t[N];

	c_dSymbol = new uint16_t *[maxLists];
	for (int l = 0; l < maxLists; l++)
		c_dSymbol[l] = new uint16_t[N];

	//
	// Buffers temporaires pour le tri (c_tSymbol / c_dSymbol uniquement)
	// Note : c_internal n'a PAS de buffer t_internal car le zero-copy
	//        évite toute recopie de c_internal lors du tri.
	//
	t_tSymbol = new uint16_t *[maxLists];
	for (int l = 0; l < maxLists; l++)
		t_tSymbol[l] = new uint16_t[N];

	t_dSymbol = new uint16_t *[maxLists];
	for (int l = 0; l < maxLists; l++)
		t_dSymbol[l] = new uint16_t[N];

	//
	// Tableau d'indirection zero-copy pour c_internal
	// c_l_items[l][level] indique quel buffer réel lire pour la liste l au niveau level.
	// t_l_items est le buffer temporaire pour le tri de c_l_items.
	//
	c_l_items = new uint8_t *[maxLists];
	for (int l = 0; l < maxLists; l++)
		c_l_items[l] = new uint8_t[log2N + 1];

	t_l_items = new uint8_t *[maxLists];
	for (int l = 0; l < maxLists; l++)
		t_l_items[l] = new uint8_t[log2N + 1];

	//
	// Mode Genie-Aided
	//
	results = new uint16_t[N];

	//
	// Scores et choix
	//
	l_scores.resize(maxLists);
	c_scores.resize(maxLists * nSplit);

	//
	// Métriques de pénalisation
	//
	penalties = allocate_metrics(metric);

	//
	// Construction de l'arbre d'élagage
	//
	pruned_tree.rate0_enabled = true;
	pruned_tree.rate1_enabled = true;
	pruned_tree.rep_enabled   = (RepEnable & 0x2) != 0;
	pruned_tree.spc_enabled   = (RepEnable & 0x1) != 0;
	pruned_tree.debug_enabled = (debug >= 1);
	pruned_tree.analyze(frozen);
	f_tree = &pruned_tree;
	if (debug >= 1)
		pruned_tree.dump();
}
//
//
//
//
//
template <int gf_size>
scl_pruned_zc<gf_size>::scl_pruned_zc()
	: decoder(0, 0, nullptr),
	  f_tree_cnt(0), f_tree(nullptr), pruned_tree(0),
	  maxLists(0), nSplit(0), log2N(0), debug(false)
{
	c_internal = nullptr;
	c_tSymbol  = nullptr;
	c_dSymbol  = nullptr;
	t_tSymbol  = nullptr;
	t_dSymbol  = nullptr;
	c_l_items  = nullptr;
	t_l_items  = nullptr;
	printf("(EE) Default constructor should never be called [%s:%d]\n", __FILE__, __LINE__);
	exit(EXIT_FAILURE);
}
//
//
//
//
//
template <int gf_size>
scl_pruned_zc<gf_size>::~scl_pruned_zc()
{
	for (int l = 0; l < maxLists; l++) delete[] c_internal[l];
	delete[] c_internal;

	for (int l = 0; l < maxLists; l++) delete[] c_tSymbol[l];
	delete[] c_tSymbol;

	for (int l = 0; l < maxLists; l++) delete[] c_dSymbol[l];
	delete[] c_dSymbol;

	for (int l = 0; l < maxLists; l++) delete[] t_tSymbol[l];
	delete[] t_tSymbol;

	for (int l = 0; l < maxLists; l++) delete[] t_dSymbol[l];
	delete[] t_dSymbol;

	for (int l = 0; l < maxLists; l++) delete[] c_l_items[l];
	delete[] c_l_items;

	for (int l = 0; l < maxLists; l++) delete[] t_l_items[l];
	delete[] t_l_items;

	delete[] results;
	delete   penalties;
}
//
//
// ============================================================
//  Helpers internes
// ============================================================
//
static inline bool isCorrectlyCorrected(const uint16_t *dec, const uint16_t *ref, const int N)
{
	bool ok = true;
	for (int i = 0; i < N; i++)
		ok &= (dec[i] == ref[i]);
	return ok;
}
//
//
// ============================================================
//  execute / execute_real
// ============================================================
//
template <int gf_size>
void scl_pruned_zc<gf_size>::execute(void *s_channel, uint16_t *decoded)
{
	dec_start();
	//
	if (debug) {
		printf("##########################################################\n");
		printf("# STARTING DECODING !\n");
		printf("##########################################################\n");
	}
	//
	first_leaf = true;
	//
	// Initialisation du tableau d'indirection zero-copy
	//
	for (int l = 0; l < maxLists; l++)
		for (int x = 0; x <= log2N; x++)
			c_l_items[l][x] = l; // chaque liste pointe sur elle-même au départ
	//
	execute_real(s_channel);
	//
	// Sélection de la meilleure liste
	//
	bool is_correct = false;
	for (int l = 0; l < maxLists; l++) {
		if (isCorrectlyCorrected(c_dSymbol[l], results, N)) {
			for (int i = 0; i < N; i++)
				decoded[i] = c_dSymbol[l][i];
			if (debug) printf(">>> LIST %d : correct\n", l);
			is_correct = true;
			break;
		}
	}
	if (!is_correct) {
		if (debug) printf(">>> No list was correct\n");
		for (int i = 0; i < N; i++)
			decoded[i] = c_dSymbol[0][i];
	}
	//
	if (debug) {
		if (isCorrectlyCorrected(decoded, results, N))
			printf(">>> SCL-ZC successfully decoded !\n");
		else {
			printf(">>> SCL-ZC FAILED to decoded the frame == %d !!!\n", int(n_decoding));
			for (int l = 0; l < maxLists; l++) {
				for (int i = 0; i < N; i++) printf("%2d ", (int)c_dSymbol[l][i]);
				printf("\n");
			}
			for (int i = 0; i < N; i++) printf("%2d ", (int)results[i]);
			printf("\n");
			exit(EXIT_FAILURE);
		}
	}
#if 0
	if ( n_decoded_frames() == 31 ) {
		printf(">>> SCL-ZC SUCCESS to decoded the frame == %d !!!\n", n_decoding);
		for (int l = 0; l < maxLists; l++) {
			for (int i = 0; i < N; i++) printf("%2d ", (int)c_dSymbol[l][i]);
			printf("\n");
		}
		for (int i = 0; i < N; i++) printf("%2d ", (int)results[i]);
		printf("\n");
		exit( 0 );
	}
#endif
	//
	dec_stop();
}
//
//
//
//
//
template <int gf_size>
void scl_pruned_zc<gf_size>::execute_real(void *s_channel)
{
	symbols_s<gf_size> *channel = static_cast<symbols_s<gf_size> *>(s_channel);
	f_tree_cnt = 0;
	const int n = N / 2;
	//
	// Niveau racine : F en domaine proba (données canal)
	//
	if (debug) printf("execute_real::f_function_proba_in (size=%d)\n", n);
	for (int l = 0; l < maxLists; l++) {
		f_function_proba_in(c_internal[l], channel, channel + n, n);
	}
	// Au niveau racine, c_l_items[l][0] == l (initialisé dans execute())
	// → chaque liste lit son propre buffer, pas d'indirection à ce stade.
	//
	NodeType left_edge = f_tree->node_sequence[f_tree_cnt++];
	if      (left_edge == NodeType::Rate0FromF)    middle_node_rate_0_after_f(0, n, 0,  0);
	else if (left_edge == NodeType::Rate1FromF)    middle_node_rate_1_after_f(0, n, 0,  0);
	else if (left_edge == NodeType::LeafRate0FromF)middle_node_rate_0_after_f(0, n, 0,  0);
	else if (left_edge == NodeType::LeafRate1FromF)middle_node_rate_1_after_f(0, n, 0,  0);
	else if (left_edge == NodeType::RepFromF)      middle_node_rep_after_f   (0, n, 0, 0);
	else if (left_edge == NodeType::SpcFromF)      middle_node_spc_after_f   (0, n, 0, 0);
	else if (left_edge == NodeType::MidNodeFromF)  middle_node_after_f       (0, n, 0, 0, n, 0,  0);
	else { printf("(EE) Unexpected left_edge [%s:%d]\n", __FILE__, __LINE__); exit(EXIT_FAILURE); }
	//
	// Niveau racine : G en domaine proba
	//
	if (debug) printf("execute_real::g_function_proba_in (size=%d)\n", n);
	for (int l = 0; l < maxLists; l++) {
		g_function_proba_in(c_internal[l], channel, channel + n, c_tSymbol[l], n);
		c_l_items[l][0] = l; // reset de l'indirection au niveau 0 après G
	}
	//
	NodeType right_edge = f_tree->node_sequence[f_tree_cnt++];
	if      (right_edge == NodeType::Rate0FromG)    middle_node_rate_0_after_g(0, n, n, 0);
	else if (right_edge == NodeType::Rate1FromG)    middle_node_rate_1_after_g(0, n, n, 0);
	else if (right_edge == NodeType::LeafRate0FromG)middle_node_rate_0_after_g(0, n, n, 0);
	else if (right_edge == NodeType::LeafRate1FromG)middle_node_rate_1_after_g(0, n, n, 0);
	else if (right_edge == NodeType::RepFromG)      middle_node_rep_after_g   (0, n, n, 0);
	else if (right_edge == NodeType::SpcFromG)      middle_node_spc_after_g   (0, n, n,    0);
	else if (right_edge == NodeType::MidNodeFromG)  middle_node_after_g       (0, n, 0, 0, n, n, 0);
	else { printf("(EE) Unexpected right_edge [%s:%d]\n", __FILE__, __LINE__); exit(EXIT_FAILURE); }
	//
	// Pas de XOR au niveau racine (code non-systématique)
}
//
//
// ============================================================
//  Nœud récursif générique after_f
//  Domaine : fréquentiel (f_function_freq_in / g_function_freq_in)
//  Zero-copy : lecture via c_l_items[l][level], écriture dans idx_ou=l
// ============================================================
//
template <int gf_size>
void scl_pruned_zc<gf_size>::middle_node_after_f(
	const int o_inputs,
	const int o_internal,
	const int o_decoded,
	const int o_symbols,
	const int size,
	const int symbol_id,
	const int level)
{
	const int n = size / 2;
	//
	if (debug)
		printf("middle_node_after_f (o_inputs=%d, size=%d, level=%d)\n", o_inputs, size, level);
	//
	for (int l = 0; l < maxLists; l++) {
		const int idx_in = c_l_items[l][level];
		f_function_freq_in(c_internal[l] + o_internal, c_internal[idx_in] + o_inputs, c_internal[idx_in] + o_inputs + n, n);
		c_l_items[l][level + 1] = l; // après F, la liste l pointe sur elle-même
	}
	//
	// --- Dispatch gauche ---
	//
	NodeType left_edge = f_tree->node_sequence[f_tree_cnt++];
	if      (left_edge == NodeType::Rate0FromF)    middle_node_rate_0_after_f(o_internal, n, symbol_id,   level+1);
	else if (left_edge == NodeType::Rate1FromF)    middle_node_rate_1_after_f(o_internal, n, symbol_id,   level+1);
	else if (left_edge == NodeType::LeafRate0FromF)middle_node_rate_0_after_f(o_internal, n, symbol_id,   level+1);
	else if (left_edge == NodeType::LeafRate1FromF)middle_node_rate_1_after_f(o_internal,  n, symbol_id,   level+1);
	else if (left_edge == NodeType::RepFromF)      middle_node_rep_after_f   (o_internal, n, symbol_id, level + 1);
	else if (left_edge == NodeType::SpcFromF)      middle_node_spc_after_f   (o_internal, n, symbol_id, level + 1);
	else if (left_edge == NodeType::MidNodeFromF)  middle_node_after_f       (o_internal, o_internal+n, o_decoded, o_symbols, n, symbol_id,   level+1);
	else { printf("(EE) Unexpected left_edge in middle_node_after_f [%s:%d]\n", __FILE__, __LINE__); exit(EXIT_FAILURE); }
	//
	if (debug)
		printf("middle_node_after_f::g_function_freq_in (size=%d)\n", size);
	//
	for (int l = 0; l < maxLists; l++) {
		const int idx_in = c_l_items[l][level];
		g_function_freq_in(
			c_internal[l]      + o_internal,
			c_internal[idx_in] + o_inputs,
			c_internal[idx_in] + o_inputs + n,
			c_tSymbol[l]       + symbol_id,
			n);
		c_l_items[l][level + 1] = l;
	}
	//
	NodeType right_edge = f_tree->node_sequence[f_tree_cnt++];
	if      (right_edge == NodeType::Rate0FromG)    middle_node_rate_0_after_g(o_internal, n, symbol_id+n, level+1);
	else if (right_edge == NodeType::Rate1FromG)    middle_node_rate_1_after_g(o_internal, n, symbol_id+n, level+1);
	else if (right_edge == NodeType::LeafRate0FromG)middle_node_rate_0_after_g(o_internal, n, symbol_id+n, level+1);
	else if (right_edge == NodeType::LeafRate1FromG)middle_node_rate_1_after_g(o_internal, n, symbol_id+n, level+1);
	else if (right_edge == NodeType::RepFromG)      middle_node_rep_after_g   (o_internal, n, symbol_id + n, level + 1);
	else if (right_edge == NodeType::SpcFromG)      middle_node_spc_after_g   (o_internal, n, symbol_id + n, level + 1);
	else if (right_edge == NodeType::MidNodeFromG)  middle_node_after_g       (o_internal, o_internal+n, o_decoded, o_symbols, n, symbol_id+n, level+1);
	else { printf("(EE) Unexpected right_edge in middle_node_after_f [%s:%d]\n", __FILE__, __LINE__); exit(EXIT_FAILURE); }
	//
	// --- XOR de rétro-propagation ---
	//
	for (int l = 0; l < maxLists; l++)
		for (int i = 0; i < n; i++)
			c_tSymbol[l][symbol_id + i] ^= c_tSymbol[l][symbol_id + n + i];
}
//
//
// ============================================================
//  Nœud récursif générique after_g
//  Domaine : probabiliste (f_function_proba_in / g_function_proba_in)
//  Zero-copy : lecture via c_l_items[l][level], écriture dans idx_ou=l
// ============================================================
//
template <int gf_size>
void scl_pruned_zc<gf_size>::middle_node_after_g(
	const int o_inputs,
	const int o_internal,
	const int o_decoded,
	const int o_symbols,
	const int size,
	const int symbol_id,
	const int level)
{
	const int n = size / 2;
	//
	if (debug)
		printf("middle_node_after_g (o_inputs=%d, size=%d, level=%d)\n", o_inputs, size, level);
	//
	for (int l = 0; l < maxLists; l++) {
		const int idx_in = c_l_items[l][level];
		f_function_proba_in(
			c_internal[l]      + o_internal,
			c_internal[idx_in] + o_inputs,
			c_internal[idx_in] + o_inputs + n,
			n);
		c_l_items[l][level + 1] = l;
	}
	//
	// --- Dispatch gauche ---
	//
	NodeType left_edge = f_tree->node_sequence[f_tree_cnt++];
	if      (left_edge == NodeType::Rate0FromF)    middle_node_rate_0_after_f(o_internal, n, symbol_id,   level+1);
	else if (left_edge == NodeType::Rate1FromF)    middle_node_rate_1_after_f(o_internal, n, symbol_id,   level+1);
	else if (left_edge == NodeType::LeafRate0FromF)middle_node_rate_0_after_f(o_internal, n, symbol_id,   level+1);
	else if (left_edge == NodeType::LeafRate1FromF)middle_node_rate_1_after_f(o_internal, n, symbol_id,   level+1);
	else if (left_edge == NodeType::RepFromF)      middle_node_rep_after_f   (o_internal, n, symbol_id, level + 1);
	else if (left_edge == NodeType::SpcFromF)      middle_node_spc_after_f   (o_internal, n, symbol_id, level + 1);
	else if (left_edge == NodeType::MidNodeFromF)  middle_node_after_f       (o_internal, o_internal+n, o_decoded, o_symbols, n, symbol_id,   level+1);
	else if (left_edge == NodeType::Rate1FromG || left_edge == NodeType::LeafRate1FromG || left_edge == NodeType::MidNodeFromG) {
		printf("(EE) FromG type on left branch in middle_node_after_g [%s:%d]\n", __FILE__, __LINE__); exit(EXIT_FAILURE);
	}
	else { printf("(EE) Unexpected left_edge in middle_node_after_g [%s:%d]\n", __FILE__, __LINE__); exit(EXIT_FAILURE); }
	//
	if (debug)
		printf("middle_node_after_g::g_function_proba_in (size=%d)\n", size);
	//
	for (int l = 0; l < maxLists; l++) {
		const int idx_in = c_l_items[l][level];
		g_function_proba_in(
			c_internal[l]      + o_internal,
			c_internal[idx_in] + o_inputs,
			c_internal[idx_in] + o_inputs + n,
			c_tSymbol[l]       + symbol_id,
			n);
		c_l_items[l][level + 1] = l;
	}
	//
	// --- Dispatch droite ---
	//
	NodeType right_edge = f_tree->node_sequence[f_tree_cnt++];
	if      (right_edge == NodeType::Rate0FromG)    middle_node_rate_0_after_g(o_internal, n, symbol_id+n, level+1);
	else if (right_edge == NodeType::Rate1FromG)    middle_node_rate_1_after_g(o_internal, n, symbol_id+n, level+1);
	else if (right_edge == NodeType::LeafRate0FromG)middle_node_rate_0_after_g(o_internal, n, symbol_id+n, level+1);
	else if (right_edge == NodeType::LeafRate1FromG)middle_node_rate_1_after_g(o_internal, n, symbol_id+n, level+1);
	else if (right_edge == NodeType::RepFromG)      middle_node_rep_after_g   (o_internal, n, symbol_id + n, level + 1);
	else if (right_edge == NodeType::SpcFromG)      middle_node_spc_after_g   (o_internal, n, symbol_id + n, level + 1);
	else if (right_edge == NodeType::MidNodeFromG)  middle_node_after_g       (o_internal, o_internal+n, o_decoded, o_symbols, n, symbol_id+n, level+1);
	else if (right_edge == NodeType::Rate1FromF || right_edge == NodeType::LeafRate1FromF || right_edge == NodeType::MidNodeFromF) {
		printf("(EE) FromF type on right branch in middle_node_after_g [%s:%d]\n", __FILE__, __LINE__); exit(EXIT_FAILURE);
	}
	else { printf("(EE) Unexpected right_edge in middle_node_after_g [%s:%d]\n", __FILE__, __LINE__); exit(EXIT_FAILURE); }
	//
	// --- XOR de rétro-propagation ---
	//
	for (int l = 0; l < maxLists; l++)
		for (int i = 0; i < n; i++)
			c_tSymbol[l][symbol_id + i] ^= c_tSymbol[l][symbol_id + n + i];
}
//
//
// ============================================================
//  Gestion des listes
// ============================================================
//
template <int gf_size>
void scl_pruned_zc<gf_size>::swap_buffers()
{
	// Échange des pointeurs c_ <-> t_ pour c_tSymbol, c_dSymbol, c_l_items
	// c_internal n'est PAS échangé : le zero-copy via c_l_items suffit.
	const auto b_tSymbol = c_tSymbol;
	const auto b_dSymbol = c_dSymbol;
	const auto b_l_items = c_l_items;
	c_tSymbol = t_tSymbol;  t_tSymbol = b_tSymbol;
	c_dSymbol = t_dSymbol;  t_dSymbol = b_dSymbol;
	c_l_items = t_l_items;  t_l_items = b_l_items;
}
//
//
//
//
//
template <int gf_size>
void scl_pruned_zc<gf_size>::create_list(const int list_id, float *ptr_data)
{
	const int position = list_id * nSplit;
	float p_Smax = 0.f;
	for (int s = 0; s < nSplit; s++) {
		const uint16_t Si = argmax<gf_size>(ptr_data);
		const float    p_Si = ptr_data[Si];
		p_Smax = (s == 0) ? p_Si : p_Smax;
		//
		const float p_score = penalties->symbol_penalty(p_Smax, p_Si);
		const float n_score = l_scores[list_id].score + p_score;
		//
		ptr_data[Si] = 0.f;
		const scl_choice_short_f32 c = {list_id, Si,  n_score};
		c_scores[position + s] = c;
	}
}
//
//
//
//
//
template <int gf_size>
void scl_pruned_zc<gf_size>::update_lists(const int symbol_id, const int level)
{
	if (debug) {
		for (int l = 0; l < maxLists; l++)
			dump_list(l, symbol_id);
		dump_score(symbol_id, "BEFORE", true);
	}
	//
	std::sort(c_scores.begin(), c_scores.end(), SortShortSclListsIncOrder);
	//
	for (int l = 0; l < maxLists; l++) {
		const int src = c_scores[l].list_idx;
		for (int x = 0; x <= log2N; x++)
			t_l_items[l][x] = c_l_items[src][x];
		t_l_items[l][level] = c_l_items[src][level];
		//
		for (int x = 0; x < N; x++) {
			t_tSymbol[l][x] = c_tSymbol[src][x];
			t_dSymbol[l][x] = c_dSymbol[src][x];
		}
	}
	//
	if (debug) {
		printf("########## AFTER SORTING ##########\n");
		dump_score(symbol_id, "AFTER ", false);
	}
	swap_buffers();
	//
	// Mise à jour des scores et des symboles décidés
	for (int l = 0; l < maxLists; l++) {
		c_dSymbol[l][symbol_id] = c_scores[l].symbol_v;
		c_tSymbol[l][symbol_id] = c_scores[l].symbol_v;
		l_scores[l].idx         = c_scores[l].list_idx;
		l_scores[l].score       = c_scores[l].n_score;
	}
	//
	if (debug) {
		for (int l = 0; l < maxLists; l++)
			dump_list(l, symbol_id + 1);
	}
}
//
//
//
//
//
template <int gf_size>
void scl_pruned_zc<gf_size>::initia_lists(float *ptr_data, const int symbol_id, const int level)
{
	if (debug) printf("(II) initia_lists\n");
	//
	float p_Smax = 0.f;
	for (int l = 0; l < maxLists; l++) {
		const uint16_t Sf = argmax<gf_size>(ptr_data);
		const float    p_Sf = ptr_data[Sf];
		p_Smax = (l == 0) ? p_Sf : p_Smax;
		//
		c_dSymbol[l][symbol_id] = Sf;
		c_tSymbol[l][symbol_id] = Sf;
		l_scores[l].idx         = l;
		l_scores[l].score       = penalties->first_penalty(p_Smax, p_Sf);
		//
		// Toutes les listes partagent le même buffer c_internal[0] à ce stade.
		// On initialise c_l_items pour que chaque liste lise le buffer 0.
		for (int x = 0; x <= log2N; x++)
			c_l_items[l][x] = 0;
		//
		ptr_data[Sf] = 0.f;
		if (debug) printf("%2d (%2d => %1.3f) ", l_scores[l].idx, Sf, l_scores[l].score);
	}
	if (debug) printf("\n(II) End of initia_lists\n");
}
//
//
//
//
//
template <int gf_size>
void scl_pruned_zc<gf_size>::penalize_frozen(const int list_id, float *ptr_data)
{
	const uint16_t Si = argmax<gf_size>(ptr_data);
	const float    p_Si = ptr_data[Si];
	const float    p_Sf = std::max(ptr_data[0], 1e-12f);
	l_scores[list_id].score += penalties->frozen_penalty(p_Si, p_Sf);
}
//
//
// ============================================================
//  Debug
// ============================================================
//
template <int gf_size>
void scl_pruned_zc<gf_size>::printf_lists(const int maxSymbol, const std::string m)
{
	for (int l = 0; l < maxLists; l++)
		dump_list(l, maxSymbol, m);
}
//
//
//
//
//
template <int gf_size>
void scl_pruned_zc<gf_size>::dump_list(const int list_idx, const int nDecSymbol, const std::string m)
{
	if (isCorrectlyCorrected(c_dSymbol[list_idx], results, nDecSymbol))
		printf("\e[1;32m");
	else
		printf("\e[1;31m");
	printf("%s# List %d | score=%1.3f | c_l_items[0]=%d\n",
		m.c_str(), list_idx, l_scores[list_idx].score, c_l_items[list_idx][0]);
	printf("%s# - dSymbol [", m.c_str());
	for (int p = 0; p < nDecSymbol; p++)
		if (!frozen[p]) printf("%3d", c_dSymbol[list_idx][p]);
	printf("]\n");
	printf("%s# - tSymbol [", m.c_str());
	for (int p = 0; p < nDecSymbol; p++)
		if (!frozen[p]) printf("%3d", c_tSymbol[list_idx][p]);
	printf("]\n");
	printf("%s# - c_l_items [", m.c_str());
	for (int p = 0; p <= log2N; p++)
		printf("%2d", c_l_items[list_idx][p]);
	printf("]\n");
	printf("\e[0m");
}
//
//
//
//
//
template <int gf_size>
void scl_pruned_zc<gf_size>::dump_score(const int nDecSymbol, const std::string m, const bool allScores)
{
	const int length = allScores ? (int)c_scores.size() : maxLists;
	for (int l = 0; l < length; l++) {
		if (isCorrectlyCorrected(c_dSymbol[c_scores[l].list_idx], results, nDecSymbol)
		    && (results[nDecSymbol] == c_scores[l].symbol_v))
			printf("\e[1;32m");
		else if (isCorrectlyCorrected(c_dSymbol[c_scores[l].list_idx], results, nDecSymbol))
			printf("\e[1;33m");
		else
			printf("\e[1;31m");
		printf("%s | L:%d | Symb:%2d Prob:%0.3f Sc:%7.3f | Prv:%7.3f New:%7.3f | ",
			m.c_str(),
			c_scores[l].list_idx,
			c_scores[l].symbol_v,
			-1.f,
			-1.f,
			-1.f,
			c_scores[l].n_score);
		for (int p = 0; p < nDecSymbol; p++)
			if (!frozen[p]) printf("%d ", c_dSymbol[c_scores[l].list_idx][p]);
		printf("\n\e[0m");
	}
}
//
//
// ============================================================
//  Instanciations explicites
// ============================================================
//
#if (_GF_ == 8)    || defined(ALL_GFs)
template class scl_pruned_zc<8>;
#endif
#if (_GF_ == 16)   || defined(ALL_GFs)
template class scl_pruned_zc<16>;
#endif
#if (_GF_ == 32)   || defined(ALL_GFs)
template class scl_pruned_zc<32>;
#endif
#if (_GF_ == 64)   || defined(ALL_GFs)
template class scl_pruned_zc<64>;
#endif
#if (_GF_ == 128)  || defined(ALL_GFs)
template class scl_pruned_zc<128>;
#endif
#if (_GF_ == 256)  || defined(ALL_GFs)
template class scl_pruned_zc<256>;
#endif
#if (_GF_ == 512)  || defined(ALL_GFs)
template class scl_pruned_zc<512>;
#endif
#if (_GF_ == 1024) || defined(ALL_GFs)
template class scl_pruned_zc<1024>;
#endif
#if (_GF_ == 2048) || defined(ALL_GFs)
template class scl_pruned_zc<2048>;
#endif
#if (_GF_ == 4096) || defined(ALL_GFs)
template class scl_pruned_zc<4096>;
#endif
//
//
// ============================================================
//  Fonction d'allocation externe
// ============================================================
//
decoder *allocate_pruned_zscl(
	const int GF, const int N, const int *f_vector,
	const int nList, const int nSplit, const int metric, const bool debug)
{
	decoder *ptr = nullptr;
	     if (GF ==    8) ptr = new scl_pruned_zc<   8>(N, f_vector, nList, nSplit, metric, debug);
	else if (GF ==   16) ptr = new scl_pruned_zc<  16>(N, f_vector, nList, nSplit, metric, debug);
	else if (GF ==   32) ptr = new scl_pruned_zc<  32>(N, f_vector, nList, nSplit, metric, debug);
	else if (GF ==   64) ptr = new scl_pruned_zc<  64>(N, f_vector, nList, nSplit, metric, debug);
	else if (GF ==  128) ptr = new scl_pruned_zc< 128>(N, f_vector, nList, nSplit, metric, debug);
	else if (GF ==  256) ptr = new scl_pruned_zc< 256>(N, f_vector, nList, nSplit, metric, debug);
	else if (GF ==  512) ptr = new scl_pruned_zc< 512>(N, f_vector, nList, nSplit, metric, debug);
	else if (GF == 1024) ptr = new scl_pruned_zc<1024>(N, f_vector, nList, nSplit, metric, debug);
	else if (GF == 2048) ptr = new scl_pruned_zc<2048>(N, f_vector, nList, nSplit, metric, debug);
	else if (GF == 4096) ptr = new scl_pruned_zc<4096>(N, f_vector, nList, nSplit, metric, debug);
	else {
		printf("(EE) GF=%d not supported [%s:%d]\n", GF, __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	return ptr;
}
