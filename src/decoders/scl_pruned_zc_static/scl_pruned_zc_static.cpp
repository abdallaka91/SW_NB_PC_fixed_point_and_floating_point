#include "scl_pruned_zc_static.hpp"
//
//
//
extern void local_remove_xors(uint16_t *values, int size);
extern void remove_xors(uint16_t *values, int size);
//
//
// Implémentations des nœuds spécialisés (ordre : leaf < rate0 < rate1 < rep < spc)
//
#include "./impl/node_rate_0.hpp"
#include "./impl/node_rate_1.hpp"
#include "./impl/node_rep.hpp"
#include "./impl/node_spc.hpp"
#include "../scl_shared/sorting/fast_sorter.hpp"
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
template <int gf_size, int Ns, const int log2Ns, int nLists>
scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::scl_pruned_zc_static(
	const int* frozen_symb,
	const int  RepEnable,
	const int  metric,
	const int  _debug)
	: decoder(gf_size, Ns, frozen_symb),
	  f_tree_cnt(0), f_tree(nullptr), pruned_tree(Ns), debug(_debug)
{
	//
	// Données internes — une entrée par liste
	//
	c_internal = new symbols_s<gf_size> * [nLists];
	for (int l = 0; l < nLists; l++)
		c_internal[l] = new symbols_s<gf_size>[Ns];

	c_tSymbol = new uint16_t *[nLists];
	for (int l = 0; l < nLists; l++)
		c_tSymbol[l] = new uint16_t[Ns];

	c_dSymbol = new uint16_t *[Ns];
	for (int l = 0; l < nLists; l++)
		c_dSymbol[l] = new uint16_t[Ns];

	//
	// Buffers temporaires pour le tri (c_tSymbol / c_dSymbol uniquement)
	// Note : c_internal n'a PAS de buffer t_internal car le zero-copy
	//        évite toute recopie de c_internal lors du tri.
	//
	t_tSymbol = new uint16_t *[nLists];
	for (int l = 0; l < nLists; l++)
		t_tSymbol[l] = new uint16_t[Ns];

	t_dSymbol = new uint16_t *[nLists];
	for (int l = 0; l < nLists; l++)
		t_dSymbol[l] = new uint16_t[Ns];

	//
	// Tableau d'indirection zero-copy pour c_internal
	// c_l_items[l][level] indique quel buffer réel lire pour la liste l au niveau level.
	// t_l_items est le buffer temporaire pour le tri de c_l_items.
	//
	c_l_items = new uint8_t *[nLists];
	for (int l = 0; l < nLists; l++)
		c_l_items[l] = new uint8_t[log2Ns + 1];

	t_l_items = new uint8_t *[nLists];
	for (int l = 0; l < nLists; l++)
		t_l_items[l] = new uint8_t[log2Ns + 1];

	//
	// Mode Genie-Aided
	//
	results = new uint16_t[Ns];

	//
	// Scores et choix
	//
	l_scores.resize(nLists);
	c_scores.resize(nLists * nLists);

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
	pruned_tree.debug_enabled = debug;
	pruned_tree.analyze(frozen);
	f_tree = &pruned_tree;
	if (debug)
		pruned_tree.dump();
}
//
//
//
//
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::scl_pruned_zc_static()
	: decoder(0, 0, nullptr),
	  f_tree_cnt(0), f_tree(nullptr), pruned_tree(0), debug(false)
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
template <int gf_size, int Ns, const int log2Ns, int nLists>
scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::~scl_pruned_zc_static()
{
	for (int l = 0; l < nLists; l++) delete[] c_internal[l];
	delete[] c_internal;

	for (int l = 0; l < nLists; l++) delete[] c_tSymbol[l];
	delete[] c_tSymbol;

	for (int l = 0; l < nLists; l++) delete[] c_dSymbol[l];
	delete[] c_dSymbol;

	for (int l = 0; l < nLists; l++) delete[] t_tSymbol[l];
	delete[] t_tSymbol;

	for (int l = 0; l < nLists; l++) delete[] t_dSymbol[l];
	delete[] t_dSymbol;

	for (int l = 0; l < nLists; l++) delete[] c_l_items[l];
	delete[] c_l_items;

	for (int l = 0; l < nLists; l++) delete[] t_l_items[l];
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
static inline bool isCorrectlyCorrected(const uint16_t *dec, const uint16_t *ref, const int Ns)
{
	bool ok = true;
	for (int i = 0; i < Ns; i++)
		ok &= (dec[i] == ref[i]);
	return ok;
}
//
//
// ============================================================
//  execute / execute_real
// ============================================================
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::execute(void *s_channel, uint16_t *decoded)
{
	dec_start();
	//
	first_leaf = true;
	//
	for (int l = 0; l < nLists; l++)
		for (int x = 0; x <= log2Ns; x++)
			c_l_items[l][x] = l; // chaque liste pointe sur elle-même au départ
	//
	execute_real(s_channel);
	//
	bool is_correct = false;
	for (int l = 0; l < nLists; l++) {
		if (isCorrectlyCorrected(c_dSymbol[l], results, Ns)) {
			for (int i = 0; i < Ns; i++)
				decoded[i] = c_dSymbol[l][i];
			is_correct = true;
			break;
		}
	}
	if (!is_correct) {
		for (int i = 0; i < Ns; i++)
			decoded[i] = c_dSymbol[0][i];
	}
	//
	dec_stop();
}
//
//
//
//
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::execute_real(void *s_channel)
{
	symbols_s<gf_size> *channel = static_cast<symbols_s<gf_size> *>(s_channel);
	f_tree_cnt = 0;
	const int n = Ns / 2;
	//
	// Niveau racine : F en domaine proba (données canal)
	//
	for (int l = 0; l < nLists; l++) {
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
	for (int l = 0; l < nLists; l++) {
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
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::middle_node_after_f(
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
	for (int l = 0; l < nLists; l++) {
		const int idx_in = c_l_items[l][level];
		f_function_freq_in(c_internal[l] + o_internal, c_internal[idx_in] + o_inputs, c_internal[idx_in] + o_inputs + n, n);
		c_l_items[l][level + 1] = l; // après F, la liste l pointe sur elle-même
	}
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
	for (int l = 0; l < nLists; l++) {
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
	for (int l = 0; l < nLists; l++)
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
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::middle_node_after_g(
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
	for (int l = 0; l < nLists; l++) {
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
	for (int l = 0; l < nLists; l++) {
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
	for (int l = 0; l < nLists; l++)
		for (int i = 0; i < n; i++)
			c_tSymbol[l][symbol_id + i] ^= c_tSymbol[l][symbol_id + n + i];
}
//
//
// ============================================================
//  Gestion des listes
// ============================================================
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::swap_buffers()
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
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::create_list(const int list_id, float *ptr_data)
{
	const int position = list_id * nLists;
	float p_Smax = 0.f;
	for (int s = 0; s < nLists; s++) {
		const uint16_t Si = argmax<gf_size>(ptr_data);
		const float    p_Si = ptr_data[Si];
		p_Smax = (s == 0) ? p_Si : p_Smax;
		//
		const float p_score = penalties->symbol_penalty(p_Smax, p_Si);
		const float n_score = l_scores[list_id].score + p_score;
		//
		ptr_data[Si] = 0.f;
		pzc_scl_choice c = {n_score, uint16_t(list_id), Si};
		c_scores[position + s] = c;
	}
}
//
//
//
//
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::update_lists(const int symbol_id, const int level)
{
	//
#if 0
	sort_scores<nLists, nLists, pzc_scl_choice>(c_scores);
#else
	std::partial_sort(c_scores.data(), c_scores.data() + nLists, c_scores.data() + nLists * nLists, OrdreCroissant);
#endif
	//
	for (int l = 0; l < nLists; l++) {
		const int src = c_scores[l].list_idx;
		for (int x = 0; x <= log2Ns; x++)
			t_l_items[l][x] = c_l_items[src][x];
		//
		t_l_items[l][level] = c_l_items[src][level];
		//

		memcpy_u16<Ns>(t_tSymbol[l], c_tSymbol[src]);
		memcpy_u16<Ns>(t_dSymbol[l], c_dSymbol[src]);
		//
	}
	//
	swap_buffers();
	//
	// Mise à jour des scores et des symboles décidés
	for (int l = 0; l < nLists; l++) {
		c_dSymbol[l][symbol_id] = c_scores[l].symbol_v;
		c_tSymbol[l][symbol_id] = c_scores[l].symbol_v;
		l_scores[l].idx         = c_scores[l].list_idx;
		l_scores[l].score       = c_scores[l].n_score;
	}
	//
}
//
//
//
//
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::initia_lists(float *ptr_data, const int symbol_id, const int level)
{
	//
	float p_Smax = 0.f;
	for (int l = 0; l < nLists; l++) {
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
		for (int x = 0; x <= log2Ns; x++)
			c_l_items[l][x] = 0;
		//
		ptr_data[Sf] = 0.f;
	}
}
//
//
//
//
//
template <int gf_size, int Ns, const int log2Ns, int nLists>
void scl_pruned_zc_static<gf_size, Ns, log2Ns, nLists>::penalize_frozen(const int list_id, float *ptr_data)
{
	const uint16_t Si = argmax<gf_size>(ptr_data);
	const float    p_Si = ptr_data[Si];
	const float    p_Sf = std::max(ptr_data[0], 1e-12f);
	l_scores[list_id].score += penalties->frozen_penalty(p_Si, p_Sf);
}
//
//
//
//
//
decoder *allocate_scl_pruned_zc_static(
	const int GF,
	const int N,
	const int *f_vector,
	const int nList,
	const int metric,
	const int Options,
	const int debug)
{
	decoder *ptr = nullptr;
	     if ((GF ==    8) && (N == 64) && (nList ==  2)) ptr = new scl_pruned_zc_static<   8,  64, 6,  2>(f_vector, metric, Options, debug);
	else if ((GF ==    8) && (N == 64) && (nList ==  4)) ptr = new scl_pruned_zc_static<   8,  64, 6,  4>(f_vector, metric, Options, debug);
	else if ((GF ==    8) && (N == 64) && (nList ==  8)) ptr = new scl_pruned_zc_static<   8,  64, 6,  8>(f_vector, metric, Options, debug);
	else if ((GF ==    8) && (N == 64) && (nList == 16)) ptr = new scl_pruned_zc_static<   8,  64, 6, 16>(f_vector, metric, Options, debug);
	else if ((GF ==    8) && (N == 64) && (nList == 32)) ptr = new scl_pruned_zc_static<   8,  64, 6, 32>(f_vector, metric, Options, debug);
	//
	//
	else if ((GF ==   64) && (N ==  64) && (nList ==  2)) ptr = new scl_pruned_zc_static<  64,  64, 6,  2>(f_vector, metric, Options, debug);
	else if ((GF ==   64) && (N ==  64) && (nList ==  4)) ptr = new scl_pruned_zc_static<  64,  64, 6,  4>(f_vector, metric, Options, debug);
	else if ((GF ==   64) && (N ==  64) && (nList ==  8)) ptr = new scl_pruned_zc_static<  64,  64, 6,  8>(f_vector, metric, Options, debug);
	else if ((GF ==   64) && (N ==  64) && (nList == 16)) ptr = new scl_pruned_zc_static<  64,  64, 6, 16>(f_vector, metric, Options, debug);
	else if ((GF ==   64) && (N ==  64) && (nList == 32)) ptr = new scl_pruned_zc_static<  64,  64, 6, 32>(f_vector, metric, Options, debug);
	else if ((GF ==   64) && (N == 128) && (nList ==  2)) ptr = new scl_pruned_zc_static<  64, 128, 7,  2>(f_vector, metric, Options, debug);
	else if ((GF ==   64) && (N == 128) && (nList ==  4)) ptr = new scl_pruned_zc_static<  64, 128, 7,  4>(f_vector, metric, Options, debug);
	else if ((GF ==   64) && (N == 128) && (nList ==  8)) ptr = new scl_pruned_zc_static<  64, 128, 7,  8>(f_vector, metric, Options, debug);
	else if ((GF ==   64) && (N == 128) && (nList == 16)) ptr = new scl_pruned_zc_static<  64, 128, 7, 16>(f_vector, metric, Options, debug);
	else if ((GF ==   64) && (N == 128) && (nList == 32)) ptr = new scl_pruned_zc_static<  64, 128, 7, 32>(f_vector, metric, Options, debug);
	else if ((GF ==   64) && (N == 256) && (nList ==  2)) ptr = new scl_pruned_zc_static<  64, 256, 8,  2>(f_vector, metric, Options, debug);
	else if ((GF ==   64) && (N == 256) && (nList ==  4)) ptr = new scl_pruned_zc_static<  64, 256, 8,  4>(f_vector, metric, Options, debug);
	else if ((GF ==   64) && (N == 256) && (nList ==  8)) ptr = new scl_pruned_zc_static<  64, 256, 8,  8>(f_vector, metric, Options, debug);
	else if ((GF ==   64) && (N == 256) && (nList == 16)) ptr = new scl_pruned_zc_static<  64, 256, 8, 16>(f_vector, metric, Options, debug);
	else if ((GF ==   64) && (N == 256) && (nList == 32)) ptr = new scl_pruned_zc_static<  64, 256, 8, 32>(f_vector, metric, Options, debug);
	//
	//
	else if ((GF ==  128) && (N ==  64) && (nList ==  2)) ptr = new scl_pruned_zc_static< 128,  64, 6,  2>(f_vector, metric, Options, debug);
	else if ((GF ==  128) && (N ==  64) && (nList ==  4)) ptr = new scl_pruned_zc_static< 128,  64, 6,  4>(f_vector, metric, Options, debug);
	else if ((GF ==  128) && (N ==  64) && (nList ==  8)) ptr = new scl_pruned_zc_static< 128,  64, 6,  8>(f_vector, metric, Options, debug);
	else if ((GF ==  128) && (N ==  64) && (nList == 16)) ptr = new scl_pruned_zc_static< 128,  64, 6, 16>(f_vector, metric, Options, debug);
	else if ((GF ==  128) && (N ==  64) && (nList == 32)) ptr = new scl_pruned_zc_static< 128,  64, 6, 32>(f_vector, metric, Options, debug);
	else if ((GF ==  128) && (N == 128) && (nList ==  2)) ptr = new scl_pruned_zc_static< 128, 128, 7,  2>(f_vector, metric, Options, debug);
	else if ((GF ==  128) && (N == 128) && (nList ==  4)) ptr = new scl_pruned_zc_static< 128, 128, 7,  4>(f_vector, metric, Options, debug);
	else if ((GF ==  128) && (N == 128) && (nList ==  8)) ptr = new scl_pruned_zc_static< 128, 128, 7,  8>(f_vector, metric, Options, debug);
	else if ((GF ==  128) && (N == 128) && (nList == 16)) ptr = new scl_pruned_zc_static< 128, 128, 7, 16>(f_vector, metric, Options, debug);
	else if ((GF ==  128) && (N == 128) && (nList == 32)) ptr = new scl_pruned_zc_static< 128, 128, 7, 32>(f_vector, metric, Options, debug);
	else if ((GF ==  128) && (N == 256) && (nList ==  2)) ptr = new scl_pruned_zc_static< 128, 256, 8,  2>(f_vector, metric, Options, debug);
	else if ((GF ==  128) && (N == 256) && (nList ==  4)) ptr = new scl_pruned_zc_static< 128, 256, 8,  4>(f_vector, metric, Options, debug);
	else if ((GF ==  128) && (N == 256) && (nList ==  8)) ptr = new scl_pruned_zc_static< 128, 256, 8,  8>(f_vector, metric, Options, debug);
	else if ((GF ==  128) && (N == 256) && (nList == 16)) ptr = new scl_pruned_zc_static< 128, 256, 8, 16>(f_vector, metric, Options, debug);
	else if ((GF ==  128) && (N == 256) && (nList == 32)) ptr = new scl_pruned_zc_static< 128, 256, 8, 32>(f_vector, metric, Options, debug);
	//
	//
	else if ((GF ==  256) && (N ==  64) && (nList ==  2)) ptr = new scl_pruned_zc_static< 256,  64, 6,  2>(f_vector, metric, Options, debug);
	else if ((GF ==  256) && (N ==  64) && (nList ==  4)) ptr = new scl_pruned_zc_static< 256,  64, 6,  4>(f_vector, metric, Options, debug);
	else if ((GF ==  256) && (N ==  64) && (nList ==  8)) ptr = new scl_pruned_zc_static< 256,  64, 6,  8>(f_vector, metric, Options, debug);
	else if ((GF ==  256) && (N ==  64) && (nList == 16)) ptr = new scl_pruned_zc_static< 256,  64, 6, 16>(f_vector, metric, Options, debug);
	else if ((GF ==  256) && (N ==  64) && (nList == 32)) ptr = new scl_pruned_zc_static< 256,  64, 6, 32>(f_vector, metric, Options, debug);
	else if ((GF ==  256) && (N == 128) && (nList ==  2)) ptr = new scl_pruned_zc_static< 256, 128, 7,  2>(f_vector, metric, Options, debug);
	else if ((GF ==  256) && (N == 128) && (nList ==  4)) ptr = new scl_pruned_zc_static< 256, 128, 7,  4>(f_vector, metric, Options, debug);
	else if ((GF ==  256) && (N == 128) && (nList ==  8)) ptr = new scl_pruned_zc_static< 256, 128, 7,  8>(f_vector, metric, Options, debug);
	else if ((GF ==  256) && (N == 128) && (nList == 16)) ptr = new scl_pruned_zc_static< 256, 128, 7, 16>(f_vector, metric, Options, debug);
	else if ((GF ==  256) && (N == 128) && (nList == 32)) ptr = new scl_pruned_zc_static< 256, 128, 7, 32>(f_vector, metric, Options, debug);
	else if ((GF ==  256) && (N == 256) && (nList ==  2)) ptr = new scl_pruned_zc_static< 256, 256, 8,  2>(f_vector, metric, Options, debug);
	else if ((GF ==  256) && (N == 256) && (nList ==  4)) ptr = new scl_pruned_zc_static< 256, 256, 8,  4>(f_vector, metric, Options, debug);
	else if ((GF ==  256) && (N == 256) && (nList ==  8)) ptr = new scl_pruned_zc_static< 256, 256, 8,  8>(f_vector, metric, Options, debug);
	else if ((GF ==  256) && (N == 256) && (nList == 16)) ptr = new scl_pruned_zc_static< 256, 256, 8, 16>(f_vector, metric, Options, debug);
	else if ((GF ==  256) && (N == 256) && (nList == 32)) ptr = new scl_pruned_zc_static< 256, 256, 8, 32>(f_vector, metric, Options, debug);
	//
	//
	else {
		printf("(EE) GF=%d not supported [%s:%d]\n", GF, __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	return ptr;
}
