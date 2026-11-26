#pragma once
#include "decoders/decoder.hpp"
#include "definitions/custom_types.hpp"
//
//
//
//
//
template <int gf_size>
class scl_naive_oracle : public decoder
{
  public:
	using symbols_t = symbols_tagged<gf_size>;

	scl_naive_oracle();
	scl_naive_oracle(const int n, const int *frozen_symb, const int L = 2);
	~scl_naive_oracle();

	virtual void execute(void *channel, uint16_t *decoded);
	virtual void setResult(const uint16_t *decoded)
	{
		for (int i = 0; i < N; i++)
		{
			results[i] = decoded[i];
		}
	}

  private:
	void middle_node(
		symbols_tagged<gf_size> *inputs,   // Inputs are the symbols from the channel (from the right)
		symbols_tagged<gf_size> *internal, // Internal nodes are the symbols computed during the process (to the left)
		uint16_t *decoded,				   // Decoded symbols are the final output of the decoder (done on the left)
		uint16_t *symbols,				   // Symbols are the ones going from leafs to root (done on the left)
		int size,						   // Size is the number of symbols (should be a power of 2)
		const int symbol_id);			   // Symbol ID is the index of the FIRST symbol in the symbols array

	void leaf_node(
		symbols_tagged<gf_size> *var,
		uint16_t *decoded,
		uint16_t *symbols,
		const int symbol_id);

	void g_function(
		symbols_tagged<gf_size> *__restrict dst,   // the data to be computed for the left side of the graph
		symbols_tagged<gf_size> *__restrict src_a, // the upper value set from the right side of the graph
		symbols_tagged<gf_size> *__restrict src_b, // the lower value set from the right side of the graph
		uint32_t src_c);

	void f_function(
		symbols_tagged<gf_size> *__restrict dst,
		symbols_tagged<gf_size> *__restrict src_a,
		symbols_tagged<gf_size> *__restrict src_b);

	symbols_tagged<gf_size> *channel;
	symbols_tagged<gf_size> *internal;
	uint16_t *symbols;
	uint16_t *results; // les résultats attendus pour le mode GENIE

	//
	// Debug statistics
	//
	int n_corrections;
	int nLists;
};
//
//
//
//
//
