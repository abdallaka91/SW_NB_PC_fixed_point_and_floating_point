#pragma once

#include "decoder_dedicated.hpp"
#include "impl/f_function.hpp"
#include "impl/g_function.hpp"
#include "impl/node_rate_0.hpp"
#include "impl/node_rate_1.hpp"
#include "impl/node_rep.hpp"
#include "impl/node_spc.hpp"

template <int gf_size>
void decoder_dedicated<gf_size>::execute(void* s_channel, uint16_t * decoded)
{
        symbols_s<gf_size>* channel = static_cast< symbols_s<gf_size>* >(s_channel);
// NODE LEVEL (8)
	f_function_proba_in<64>(internal, channel, channel + 4, 4);
	middle_node_pruned_rep_after_f<gf_size>(internal + 0, decoded + 0, symbols + 0, 4);
	g_function_proba_in<gf_size>(internal, channel, channel + 4, symbols, 4);
	middle_node_pruned_spc_after_g<gf_size>(internal + 0, decoded + 4, symbols + 4, 4);
}

template <int gf_size>
const int decoder_dedicated<gf_size>::N_gen = 8;

template <int gf_size>
const int decoder_dedicated<gf_size>::K_gen = 4;

