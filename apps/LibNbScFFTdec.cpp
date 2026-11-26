#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <string>
#include <vector>

#include "decoders/naive/decoder_naive.hpp"
#include "decoders/naive_integer/decoder_naive_integer.hpp"
#include "decoders/specialized/decoder_specialized.hpp"
#include "decoders/specialized_pruning/decoder_specialized_pruning.hpp"
#include "decoders/specialized_pruning_integer/decoder_specialized_pruning_integer.hpp"
#include "encoder/polar_encoder.hpp"

namespace
{
std::string trim(const std::string &s)
{
	const size_t start = s.find_first_not_of(" \t\n\r");
	const size_t end = s.find_last_not_of(" \t\n\r");
	return (start == std::string::npos) ? "" : s.substr(start, end - start + 1);
}

bool parse_decoder_spec(const std::string &input, std::string &name, std::vector<std::string> &params)
{
	params.clear();
	const size_t open = input.find('{');
	const size_t close = input.find('}');

	if (open == std::string::npos && close == std::string::npos)
	{
		name = trim(input);
		return true;
	}
	if (open == std::string::npos || close == std::string::npos || close < open)
		return false;

	name = trim(input.substr(0, open));
	std::stringstream values(input.substr(open + 1, close - open - 1));
	std::string value;
	while (std::getline(values, value, '-'))
	{
		value = trim(value);
		if (!value.empty())
			params.push_back(value);
	}
	return true;
}

template <template <int> class Decoder>
decoder *allocate_sc_decoder(const int N, const int GF, const int *frozen)
{
	switch (GF)
	{
	case 8: return new Decoder<8>(N, frozen);
	case 16: return new Decoder<16>(N, frozen);
	case 32: return new Decoder<32>(N, frozen);
	case 64: return new Decoder<64>(N, frozen);
	case 128: return new Decoder<128>(N, frozen);
	case 256: return new Decoder<256>(N, frozen);
	case 512: return new Decoder<512>(N, frozen);
	case 1024: return new Decoder<1024>(N, frozen);
	case 2048: return new Decoder<2048>(N, frozen);
	case 4096: return new Decoder<4096>(N, frozen);
	default: return nullptr;
	}
}

template <template <int, int> class Decoder>
decoder *allocate_integer_decoder(const int N, const int GF, const int *frozen,
								   const std::vector<std::string> &params)
{
	if (GF != 64 || params.size() != 1)
		return nullptr;

	int nbits = 0;
	try
	{
		size_t consumed = 0;
		nbits = std::stoi(params[0], &consumed);
		if (consumed != params[0].size())
			return nullptr;
	}
	catch (...)
	{
		return nullptr;
	}

	switch (nbits)
	{
	case 6: return new Decoder<64, 6>(N, frozen);
	case 7: return new Decoder<64, 7>(N, frozen);
	case 8: return new Decoder<64, 8>(N, frozen);
	case 9: return new Decoder<64, 9>(N, frozen);
	case 10: return new Decoder<64, 10>(N, frozen);
	case 11: return new Decoder<64, 11>(N, frozen);
	case 12: return new Decoder<64, 12>(N, frozen);
	case 13: return new Decoder<64, 13>(N, frozen);
	case 14: return new Decoder<64, 14>(N, frozen);
	case 15: return new Decoder<64, 15>(N, frozen);
	case 16: return new Decoder<64, 16>(N, frozen);
	default: return nullptr;
	}
}

[[noreturn]] void unsupported_decoder(const std::string &type, const int N, const int GF)
{
	std::fprintf(stderr, "(EE) Unsupported decoder or field size:\n");
	std::fprintf(stderr, "(EE) - dec = %s\n", type.c_str());
	std::fprintf(stderr, "(EE) - N   = %d\n", N);
	std::fprintf(stderr, "(EE) - GF  = %d\n", GF);
	std::fprintf(stderr,
		"(EE) Available decoders: naive, spec, pruned, naive_integer{6..16}, "
		"specialized_pruning_integer{6..16}\n");
	std::exit(EXIT_FAILURE);
}
} // namespace

extern "C" decoder *allocate_dec(const std::string spec, const int N, const int GF, const int *f_vector)
{
	std::string type;
	std::vector<std::string> params;
	if (!parse_decoder_spec(spec, type, params))
	{
		std::fprintf(stderr, "(EE) Invalid decoder specification: %s\n", spec.c_str());
		std::exit(EXIT_FAILURE);
	}

	decoder *result = nullptr;
	if (type == "naive" || type == "dec1" || type == "sc_naive")
		result = allocate_sc_decoder<decoder_naive>(N, GF, f_vector);
	else if (type == "spec" || type == "dec3" || type == "sc_specialized")
		result = allocate_sc_decoder<decoder_specialized>(N, GF, f_vector);
	else if (type == "pruned" || type == "dec4" || type == "sc_pruned" ||
			 type == "sc_specialized_pruned")
		result = allocate_sc_decoder<decoder_specialized_pruning>(N, GF, f_vector);
	else if (type == "naive_integer" || type == "naive-int")
		result = allocate_integer_decoder<decoder_naive_integer>(N, GF, f_vector, params);
	else if (type == "specialized_pruning_integer" || type == "pruned-int")
		result = allocate_integer_decoder<decoder_specialized_pruning_integer>(N, GF, f_vector, params);

	if (result == nullptr)
		unsupported_decoder(type, N, GF);
	return result;
}

extern "C" polar_encoder *allocate_enc(const int N, const int K, const int GF, const int *f_vector)
{
	if (GF >= 16 && GF <= 4096)
		return new polar_encoder(f_vector, K, N);

	std::fprintf(stderr, "(EE) Unsupported encoder field size: GF=%d, N=%d, K=%d\n", GF, N, K);
	std::exit(EXIT_FAILURE);
}
