#include "scl_pruned.hpp"
//
//
//
//
//
template <int gf_size>
inline void proba_zero_removal(float *s1, const float seuil = 1e-10f)
{
	for (int i = 0; i < (int) gf_size; i++)
	{
		s1[i] = std::fmaxf(s1[i], seuil);
	}
}
//
//
//
//
//
//
#include "./impl/node_leaf.hpp"
#include "./impl/node_rate_0.hpp"
#include "./impl/node_rate_1.hpp"
#include "./impl/node_rep.hpp"
#include "./impl/node_spc.hpp"
//
//
//
//
//
template <int gf_size>
scl_pruned<gf_size>::scl_pruned(const int n, const int *frozen_symb, const int L, const int C, const int P, const bool _debug)
	: decoder(gf_size, n, frozen_symb), f_tree_cnt(0), f_tree(nullptr), pruned_tree(n), maxLists(L), nSplit(C), debug(_debug)
//	: decoder(gf_size, n, frozen_symb), f_tree_cnt(0), f_tree(nullptr), pruned_tree(n)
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
	//
	penalties = allocate_metrics(P);

	// DEBUG CODE
	//	pruned_tree.dump();
	// DEBUG CODE
	pruned_tree.rate0_enabled = true;
	pruned_tree.rate1_enabled = true;
	pruned_tree.rep_enabled   = false;
	pruned_tree.spc_enabled   = false;
	pruned_tree.analyze( frozen );
	f_tree = &pruned_tree; // Ici
	if ( debug == true ) {
		pruned_tree.dump();
	}
}
//
//
//
//
//
template <int gf_size>
scl_pruned<gf_size>::scl_pruned()
	: decoder(0, 0, nullptr), f_tree_cnt(0), f_tree(nullptr), pruned_tree(0), maxLists(0), nSplit(0), debug(false)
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
//
template <int gf_size>
scl_pruned<gf_size>::~scl_pruned()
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
void scl_pruned<gf_size>::execute(void *s_channel, uint16_t *decoded)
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
	execute_real(s_channel);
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
			printf(">>> SCL failed to decoded a list !!!\n");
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
void scl_pruned<gf_size>::execute_real(void *s_channel)
{
	//
	symbols_s<gf_size>* channel = static_cast<symbols_s<gf_size> *>(s_channel);
	f_tree_cnt = 0;
	//
	const int n = N / 2; // Assuming size is the number of symbols
	if (debug == true)
		{ printf("execute_real::f_function_proba_in(size = %d)\n", n); }
	for (int l = 0; l < maxLists; l++) {
		f_function_proba_in(c_internal[l], channel, channel + n, n);
	}
	//
	NodeType left_edge = f_tree->node_sequence[f_tree_cnt++];
	if (left_edge == NodeType::Rate0FromF)
	{
		middle_node_pruned_rate_0_after_f(0, n, 0); // On descend à gauche
	}
	else if (left_edge == NodeType::RepFromF)
	{
		middle_node_pruned_rep_after_f(0, n, 0); // On descend à gauche
	}
	else if (left_edge == NodeType::SpcFromF)
	{
		middle_node_pruned_spc_after_f(0, n, 0); // On descend à gauche
	}
	else if (left_edge == NodeType::MidNodeFromF)
	{
		middle_node_pruned_after_f(0, n, 0, 0, n, 0); // On descend à gauche
	}
	else
	{
		printf("(EE) Error we should never be there...\n");
		printf("(EE) %s %d\n", __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	//
	if (debug == true)
		{ printf("execute_real::g_function_proba_in(size = %d)\n", n); }
	for (int l = 0; l < maxLists; l++) {
		g_function_proba_in(c_internal[l], channel, channel + n, c_tSymbol[l], n);
	}
	//
	NodeType right_edge = f_tree->node_sequence[f_tree_cnt++];
	if (right_edge == NodeType::Rate1FromG)
	{
		middle_node_pruned_rate_1_after_g(0, n, n); // On descend à droite
	}
	else if (right_edge == NodeType::SpcFromG)
	{
		middle_node_pruned_spc_after_g(0, n, n); // On descend à droite
	}
	else if (right_edge == NodeType::RepFromG)
	{
		middle_node_pruned_rep_after_g(0, n, n); // On descend à droite
	}
	else if (right_edge == NodeType::MidNodeFromG)
	{
		middle_node_pruned_after_g(0, n, 0, 0, n, n); // On descend à droite
	}
	else
	{
		printf("(EE) Error we should never be there...\n");
		printf("(EE) %s %d\n", __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	// No H computations as we are at the top node and we have a non systematic code !!!
}
//
//
//
//
//
template <int gf_size>
void scl_pruned<gf_size>::middle_node_pruned_after_f(
	const int o_inputs,	 // Inputs are the symbols from the channel (from the right)
	const int o_internal, // Internal nodes are the symbols computed during the process (to the left)
	const int o_decoded,			 // Decoded symbols are the final output of the decoder (done on the left)
	const int o_symbols,			 // Symbols are the ones going from leafs to root (done on the left)
	const int size,								 // Size is the number of symbols (should be a power of 2)
	const int symbol_id)					 // Symbol ID is the index of the FIRST symbol in the symbols array
{
	const int n = size / 2; // Assuming size is the number of symbols
	//
	if (debug == true) {
		printf("middle_node_pruned_after_f::f_function_freq_in(o_inputs = %d, o_internal = %d, size = %d)\n", o_inputs, o_internal, size);
		//show<gf_size>(c_internal[0][o_inputs].value);
	}

	for (int l = 0; l < maxLists; l++) {
		f_function_freq_in(c_internal[l] + o_internal, c_internal[l] + o_inputs, c_internal[l] + o_inputs + n, n);
	}
	//if (debug == true) {
	//	show<gf_size>(c_internal[0][o_internal].value);
	//}
	//
	NodeType left_edge = f_tree->node_sequence[f_tree_cnt++];
	if (left_edge == NodeType::Rate0FromF)
	{
		middle_node_pruned_rate_0_after_f(o_internal, n, symbol_id);
	}
	else if (left_edge == NodeType::Rate1FromF)
	{
		middle_node_pruned_rate_1_after_f(o_internal, n, symbol_id);
	}
	else if (left_edge == NodeType::LeafRate0FromF)
	{
		middle_node_pruned_rate_0_after_f(o_internal, n, symbol_id);
	}
	else if (left_edge == NodeType::LeafRate1FromF)
	{
		middle_node_pruned_rate_1_after_f(o_internal, n, symbol_id);
	}
	else if (left_edge == NodeType::MidNodeFromF)
	{
		middle_node_pruned_after_f(o_internal, o_internal + n, o_decoded, o_symbols, n, symbol_id);
	}
	else if (left_edge == NodeType::RepFromF)
	{
		middle_node_pruned_rep_after_f(o_internal, n, symbol_id);
	}
	else if (left_edge == NodeType::SpcFromF)
	{
		middle_node_pruned_spc_after_f(o_internal, n, symbol_id);
#if 0
    }else if( left_edge == LEAF_RATE_1_FROM_G) { printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__); exit( EXIT_FAILURE );
    }else if( left_edge == RATE_1_FROM_G)      { printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__); exit( EXIT_FAILURE );
    }else if( left_edge == MID_NODE_FROM_G)    { printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__); exit( EXIT_FAILURE );
#endif
	}
	else
	{
		printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	//
	if (debug == true) {
		printf("middle_node_pruned_after_f::g_function_freq_in(o_inputs = %d, o_internal = %d, size = %d)\n", o_inputs, o_internal, size);
		//show<gf_size>(c_internal[0][o_inputs].value);
	}

	for (int l = 0; l < maxLists; l++) {
		g_function_freq_in(
			c_internal[l] + o_internal,
			c_internal[l] + o_inputs,
			c_internal[l] + o_inputs + n,
			c_tSymbol[l]  + symbol_id,
			n);
	}

	//
	NodeType right_edge = f_tree->node_sequence[f_tree_cnt++];
	if (right_edge == NodeType::Rate0FromG)
	{
		middle_node_pruned_rate_0_after_g(o_internal, n, symbol_id + n);
	}
	else if (right_edge == NodeType::Rate1FromG)
	{
		middle_node_pruned_rate_1_after_g(o_internal, n, symbol_id + n);
	}
	else if (right_edge == NodeType::LeafRate0FromG)
	{
		middle_node_pruned_rate_0_after_g(o_internal, n, symbol_id + n);
		//leaf_node_rate_0<gf_size>(o_decoded, o_symbols, symbol_id + n);
		//printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__);
		//exit(EXIT_FAILURE);
	}
	else if (right_edge == NodeType::LeafRate1FromG)
	{
		middle_node_pruned_rate_1_after_g(o_internal, n, symbol_id + n);
		//leaf_node_after_g<gf_size>(o_internal, o_decoded, o_symbols, symbol_id + n, frozen[symbol_id + n]);
		//printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__);
		//exit(EXIT_FAILURE);
	}
	else if (right_edge == NodeType::RepFromG)
	{
		middle_node_pruned_rep_after_g(o_internal, n, symbol_id + n);
	}
	else if (right_edge == NodeType::SpcFromG)
	{
		middle_node_pruned_spc_after_g(o_internal, n, symbol_id + n);
	}
	else if (right_edge == NodeType::MidNodeFromG)
	{
		middle_node_pruned_after_g(o_internal, o_internal + n, o_decoded, o_symbols, n, symbol_id + n);
#if 0
    }else if( right_edge == RATE_1_FROM_F)      { printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__); exit( EXIT_FAILURE );
    }else if( right_edge == LEAF_RATE_1_FROM_F) { printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__); exit( EXIT_FAILURE );
    }else if( right_edge == MID_NODE_FROM_F)    { printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__); exit( EXIT_FAILURE );
#endif
	}
	else
	{
		printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	//
	for (int l = 0; l < maxLists; l++) {
		for (int i = 0; i < n; i++) {
			c_tSymbol[l][symbol_id + i] ^= c_tSymbol[l][symbol_id + n + i];
		}
	}
	//
}
//
//
//
//
//
template <int gf_size>
void scl_pruned<gf_size>::middle_node_pruned_after_g(
	const int o_inputs,	 // Inputs are the symbols from the channel (from the right)
	const int o_internal, // Internal nodes are the symbols computed during the process (to the left)
	const int o_decoded,			 // Decoded symbols are the final output of the decoder (done on the left)
	const int o_symbols,			 // Symbols are the ones going from leafs to root (done on the left)
	const int size,								 // Size is the number of symbols (should be a power of 2)
	const int symbol_id)					 // Symbol ID is the index of the FIRST symbol in the symbols array
{
	const int n = size / 2; // Assuming size is the number of symbols
	//
	if (debug == true) {
		printf("middle_node_pruned_after_g::f_function_proba_in(o_inputs = %d, o_internal = %d, size = %d)\n", o_inputs, o_internal, size);
		//show<gf_size>(c_internal[0][o_inputs].value);
	}


	for (int l = 0; l < maxLists; l++) {
		f_function_proba_in(c_internal[l] + o_internal, c_internal[l] + o_inputs, c_internal[l] + o_inputs + n, n);
	}
	//if (debug == true) {
	//	show<gf_size>(c_internal[0][o_internal].value);
	//}
	//
	NodeType left_edge = f_tree->node_sequence[f_tree_cnt++];
	if (left_edge == NodeType::Rate0FromF)
	{
		middle_node_pruned_rate_0_after_f(o_internal, n, symbol_id);
	}
	else if (left_edge == NodeType::Rate1FromF)
	{
		middle_node_pruned_rate_1_after_f(o_internal, n, symbol_id);
	}
	else if (left_edge == NodeType::LeafRate0FromF)
	{
		middle_node_pruned_rate_0_after_f(o_internal, n, symbol_id);
		//leaf_node_rate_0<gf_size>(o_decoded, o_symbols, symbol_id);
		//printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__);
		//exit(EXIT_FAILURE);
	}
	else if (left_edge == NodeType::LeafRate1FromF)
	{
		middle_node_pruned_rate_1_after_f(o_internal, n, symbol_id);
		//printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__);
		//exit(EXIT_FAILURE);
		//leaf_node_after_f<gf_size>(o_internal, o_decoded, o_symbols, symbol_id, frozen[symbol_id]);
	}
	else if (left_edge == NodeType::RepFromF)
	{
		middle_node_pruned_rep_after_f(o_internal, n, symbol_id);
	}
	else if (left_edge == NodeType::SpcFromF)
	{
		middle_node_pruned_spc_after_f(o_internal, n, symbol_id);
	}
	else if (left_edge == NodeType::MidNodeFromF)
	{
		middle_node_pruned_after_f(o_internal, o_internal + n, o_decoded, o_symbols, n, symbol_id); // l'identifiant du symbole (à gauche)
	}
	else if (left_edge == NodeType::Rate1FromG)
	{
		printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	else if (left_edge == NodeType::LeafRate1FromG)
	{
		printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	else if (left_edge == NodeType::MidNodeFromG)
	{
		printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	else
	{
		printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	//
	//
	//
	if (debug == true)
		{ printf("middle_node_pruned_after_g::g_function_proba_in(size = %d)\n", size); }
	for (int l = 0; l < maxLists; l++) {
		g_function_proba_in(
			c_internal[l]  + o_internal,
			c_internal[l] + o_inputs,
			c_internal[l] + o_inputs + n,
			c_tSymbol[l]  + o_symbols + symbol_id,
			n);
	}
	//
	//
	//
	//  printf("-> middle_node_pruned_after_g (size = %d, f_tree_cnt = %d) - right = %s\n", size, f_tree_cnt, s_next_node[f_tree->next_node_status[f_tree_cnt]].c_str());
	NodeType right_edge = f_tree->node_sequence[f_tree_cnt++];
	if (right_edge == NodeType::Rate0FromG)
	{
		middle_node_pruned_rate_0_after_g(o_internal, n, symbol_id + n);
	}
	else if (right_edge == NodeType::Rate1FromG)
	{
		middle_node_pruned_rate_1_after_g(o_internal, n, symbol_id + n);
	}
	else if (right_edge == NodeType::LeafRate0FromG)
	{
		middle_node_pruned_rate_0_after_g(o_internal, n, symbol_id + n);
		//leaf_node_rate_0<gf_size>(o_decoded, o_symbols, symbol_id + n);
		//printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__);
		//exit(EXIT_FAILURE);
	}
	else if (right_edge == NodeType::LeafRate1FromG)
	{
		middle_node_pruned_rate_1_after_g(o_internal, n, symbol_id + n);
		//leaf_node_after_g<gf_size>(o_internal, o_decoded, o_symbols, symbol_id + n, frozen[symbol_id + n]);
		//printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__);
		//exit(EXIT_FAILURE);
	}
	else if (right_edge == NodeType::RepFromG)
	{
		middle_node_pruned_rep_after_g(o_internal, n, symbol_id + n);
	}
	else if (right_edge == NodeType::SpcFromG)
	{
		middle_node_pruned_spc_after_g(o_internal, n, symbol_id + n);
	}
	else if (right_edge == NodeType::MidNodeFromG)
	{
		middle_node_pruned_after_g(o_internal, o_internal + n, o_decoded, o_symbols, n, symbol_id + n);
	}
	else if (right_edge == NodeType::Rate1FromF)
	{
		printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	else if (right_edge == NodeType::MidNodeFromF)
	{
		printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	else if (right_edge == NodeType::Rate1FromF)
	{
		exit(EXIT_FAILURE);
	}
	else
	{
		printf("(EE) We should never be there (%s, %d)\n", __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	//
	//
	for (int l = 0; l < maxLists; l++) {
		for (int i = 0; i < n; i++) {
			c_tSymbol[l][symbol_id + i] ^= c_tSymbol[l][symbol_id + n + i];
		}
	}
	//
	//
}
//
//
//
//
//
template <int gf_size>
void scl_pruned<gf_size>::create_list(const int list_id, float* ptr_data)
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
void scl_pruned<gf_size>::initia_lists(float* ptr_data, const int symbol_id)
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
void scl_pruned<gf_size>::penalize_frozen(const int list_id, float* ptr_data) {
	const uint16_t Si = argmax<gf_size>(ptr_data);
	const float p_Si  = ptr_data[Si];
	const float p_Sf  = std::max(ptr_data[0], 1e-12f);
	l_scores[list_id].score += penalties->frozen_penalty(p_Si, p_Sf);
}
//
//
//
//
//
template <int gf_size>
void scl_pruned<gf_size>::swap_buffers( ) {
	const auto b_internal = c_internal;
	const auto b_tSymbol = c_tSymbol;
	const auto b_dSymbol = c_dSymbol;
	c_internal = t_internal;
	c_tSymbol  = t_tSymbol;
	c_dSymbol  = t_dSymbol;
	t_internal = b_internal;
	t_tSymbol  = b_tSymbol;
	t_dSymbol  = b_dSymbol;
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
void scl_pruned<gf_size>::update_lists(const int symbol_id)
{
	if (debug == true) {
		for (int l = 0; l < maxLists; l++)
			dump_list(l, symbol_id);
		dump_score(symbol_id, "BEFORE", true);
	}

	std::sort(c_scores.begin(), c_scores.end(), OrdreCroissant);

	for (int l = 0; l < maxLists; l++)
	{
		my_memcpy<gf_size>(t_internal[l], c_internal[c_scores[l].list_idx], N);
		my_memcpy<gf_size>(t_tSymbol[l],  c_tSymbol [c_scores[l].list_idx], N);
		my_memcpy<gf_size>(t_dSymbol[l],  c_dSymbol [c_scores[l].list_idx], N);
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
void scl_pruned<gf_size>::printf_lists(const int maxSymbol, const std::string m) {
	for (int l = 0; l < maxLists; l++) {
		dump_list(l, maxSymbol, m);
	}
}
//
//
//
//
template <int gf_size>
void scl_pruned<gf_size>::dump_list(const int list_idx, const int nDecSymbol, const std::string m)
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
void scl_pruned<gf_size>::dump_score(const int nDecSymbol, const std::string m, const bool allScores)
{
	const int length = (allScores == true) ? c_scores.size() : maxLists;
	for (int l = 0; l < length; l++)
	{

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
#include "./impl/f_function.hpp"
#include "./impl/g_function.hpp"
//
//
//
//
#if (_GF_ == 8) || defined(ALL_GFs)
template class scl_pruned<8>;
#endif

#if (_GF_ == 16) || defined(ALL_GFs)
template class scl_pruned<16>;
#endif

#if (_GF_ == 32) || defined(ALL_GFs)
template class scl_pruned<32>;
#endif

#if (_GF_ == 64) || defined(ALL_GFs)
template class scl_pruned<64>;
#endif

#if (_GF_ == 128) || defined(ALL_GFs)
template class scl_pruned<128>;
#endif

#if (_GF_ == 256) || defined(ALL_GFs)
template class scl_pruned<256>;
#endif

#if (_GF_ == 512) || defined(ALL_GFs)
template class scl_pruned<512>;
#endif

#if (_GF_ == 1024) || defined(ALL_GFs)
template class scl_pruned<1024>;
#endif

#if (_GF_ == 2048) || defined(ALL_GFs)
template class scl_pruned<2048>;
#endif

#if (_GF_ == 4096) || defined(ALL_GFs)
template class scl_pruned<4096>;
#endif