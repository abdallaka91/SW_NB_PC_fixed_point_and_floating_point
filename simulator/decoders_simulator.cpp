/*
 * simulator/decoders_simulator.cpp
 *
 * Copyright (c) 2026 Bertrand LE GAL <bertrand.le-gal@irisa.fr>
 *                    IRISA / Univ. of Rennes / ENSSAT
 *
 * This file is part of the NB polar decoder project (software-nb-polar-decoder).
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along
 * with this program; if not, see <https://www.gnu.org/licenses/>.
 */

// #define find_llr_rang // disable it

#include "init.h"
#include "struct.h"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <inttypes.h>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <omp.h>
#include <signal.h>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "./channel/CCSKChannel.h"
#include <chrono>
#include <iostream>

#include "./include/encoder_1.hpp"
#include "./include/loader_so.hpp"

using namespace PoAwN::structures;
using namespace PoAwN::init;

#include <cstdio>
#include <iostream>
#include <string>

#include "crc/crc_16b.hpp"

namespace fs = std::filesystem;

#ifndef SIMULATOR_DATA_DIR
#define SIMULATOR_DATA_DIR "."
#endif

const fs::path simulator_data_dir = SIMULATOR_DATA_DIR;

std::vector<int> make_shortening_mask(const std::vector<uint16_t> &reliability,
									  const int N, const int shortened_N)
{
	std::vector<int> mask(N, 0);
	const int shorten_count = N - shortened_N;
	if (shorten_count == 0)
		return mask;

	std::vector<int> reliability_low_to_high(reliability.rbegin(), reliability.rend());
	std::vector<std::vector<unsigned char>> transform(
		N, std::vector<unsigned char>(N, 0));
	std::vector<int> column_weight(N, 0);
	std::vector<int> active_column(N, 1);

	for (int row = 0; row < N; ++row)
	{
		for (int col = 0; col < N; ++col)
		{
			if ((col & ~row) == 0)
			{
				transform[row][col] = 1;
				++column_weight[col];
			}
		}
	}

	for (int iter = 0; iter < shorten_count; ++iter)
	{
		int selected = -1;
		for (int col = 0; col < N; ++col)
		{
			if (active_column[col] && column_weight[col] == 1 &&
				(selected < 0 || reliability_low_to_high[col] < reliability_low_to_high[selected]))
			{
				selected = col;
			}
		}
		if (selected < 0)
			throw std::runtime_error("shortening construction has no weight-one candidate");

		mask[selected] = 1;
		for (int col = 0; col < N; ++col)
		{
			if (active_column[col] && transform[selected][col])
				--column_weight[col];
		}
		active_column[selected] = 0;
		column_weight[selected] = 0;
	}
	return mask;
}

std::vector<int> make_frozen_mask(const std::vector<uint16_t> &reliability,
								 const std::vector<int> &shortened,
								 const int N, const int K, const int shortened_N)
{
	std::vector<int> frozen(N, 0);
	if (shortened_N == N)
	{
		std::fill(frozen.begin(), frozen.end(), 1);
		for (int i = 0; i < K; ++i)
			frozen[reliability[i]] = 0;
		return frozen;
	}

	const int frozen_count = N - K;
	int selected_frozen = 0;
	for (int row = 0; row < N; ++row)
	{
		for (int col = 0; col < N; ++col)
		{
			if (shortened[col] && (col & ~row) == 0)
			{
				frozen[row] = 1;
				++selected_frozen;
				break;
			}
		}
	}

	for (auto it = reliability.rbegin(); it != reliability.rend() && selected_frozen < frozen_count; ++it)
	{
		if (!frozen[*it])
		{
			frozen[*it] = 1;
			++selected_frozen;
		}
	}
	if (selected_frozen != frozen_count)
		throw std::runtime_error("shortening produced an invalid frozen set");
	return frozen;
}

void apply_shortened_diracs(std::vector<float> &probabilities,
							const std::vector<int> &shortened, const int q)
{
	for (size_t channel = 0; channel < shortened.size(); ++channel)
	{
		if (!shortened[channel])
			continue;
		float *p = probabilities.data() + channel * q;
		std::fill(p, p + q, 0.0f);
		p[0] = 1.0f;
	}
}

std::string format_FER(double FER_value, int width = 10)
{
	std::ostringstream oss;
	if (FER_value < 0.0001)
		oss << std::scientific << std::setprecision(3) << FER_value;
	else
		oss << std::fixed << std::setprecision(10) << FER_value;
	std::string s = oss.str();
	if ((int)s.length() < width)
		s = std::string(width - s.length(), ' ') + s;

	if ((int)s.length() > width)
		s = s.substr(0, width);

	return s;
}
//
//
//
//
void append_results_to_file1(const std::string &dec, int GFx, int Nx, int Kx, int NSx, double SNR, unsigned long nb_err, uint64_t nb_gen_frame, const float forced_EbN0, const bool forced_mode, const float llr_sigma, const int seconds, const int nbits = -1)
{
	fs::path dir = simulator_data_dir / "results";

	std::error_code ec;
	if (!fs::exists(dir))
	{
		if (!fs::create_directories(dir, ec))
		{
			std::cerr << "Error creating directory " << dir << ": " << ec.message()
					  << "\n";
			return;
		}
	}

	std::string code_name = "GF" + std::to_string(GFx) + "_N" + std::to_string(Nx) +
		"_K" + std::to_string(Kx);
	if (NSx != Nx)
		code_name += "_NS" + std::to_string(NSx);
	fs::path filename = dir / (code_name + "_" + dec + ".txt");

	if (forced_mode == true)
	{
		filename = dir / (code_name + "_" + dec.c_str() +
						  "_forced_" + std::to_string(forced_EbN0) + ".txt");
	}

	FILE *fou = fopen(filename.c_str(), "a");

	if (fou == nullptr)
	{
		std::cerr << "Error opening file " << filename << " for appending.\n";
		return;
	}

	double FER_value =
		(nb_gen_frame == 0) ? 0.0 : static_cast<double>(nb_err) / nb_gen_frame;
	std::string FER_str = format_FER(FER_value, 11); // 11 chars wide

	fprintf(fou, "%+7.3f   %s   %6lu   %12" PRIu64, SNR, FER_str.c_str(), nb_err, nb_gen_frame);
	fprintf(fou, " %6d ", seconds);
	if ((nbits > 0))
	{
		fprintf(fou, "    %5d", nbits);
		fprintf(fou, "    %5.3f", llr_sigma);
	}

	if (dec.rfind("dec4", 0) == 0) // prefix check
	{
#ifdef REP_DISABLED
		fprintf(fou, "   REP_DISABLED");
#endif
#ifdef SPC_DISABLED
		fprintf(fou, "   SPC_DISABLED");
#endif
	}
	// ----------------------------------

	fprintf(fou, "\n");
	fclose(fou);
}

#define STR(S) #S

#define EVAL(x) STR(x)
//
//
//
//
static bool force_quit = false;
void intHandler(int dummy)
{
	if (force_quit == true)
	{
		printf("\n#(DD) CTRL+C was already called, forcing the program termination "
			   "!\n");
		exit(EXIT_FAILURE);
	}
	printf("\n#(DD) CTRL+C was detected\n");
	force_quit = true;
}
//
//
//
//
int main(int argc, char *argv[])
{
#ifdef __AVX512BW__
	printf("#(II) Non-binary FFT Successive Cancellation FER simulation "
		   "program (AVX512 version)\n");
#elif __AVX2__
	printf("#(II) Non-binary FFT Successive Cancellation FER simulation "
		   "program (AVX2 version)\n");
#else
	printf("#(II) Non-binary FFT Successive Cancellation FER simulation "
		   "program (ARM NEON version)\n");
#endif

	printf("#(II) + developped by Abdallah ABDALLAH in 2025...\n");
	printf("#(II) +        and by Camille MONIERE   in 2025...\n");
	printf("#(II) +        and by Bertrand LE GAL   in 2025...\n");
	printf("#(II)\n");
	printf("#(II) Binary generated : %s - %s\n", __DATE__, __TIME__);
	printf("#(II)\n");
#if defined(__clang__)
	/* Clang/LLVM. ---------------------------------------------- */
	printf("#(II) + Clang/LLVM version %d.%d.%d\n", __clang_major__, __clang_minor__, __clang_patchlevel__);
#elif defined(__ICC) || defined(__INTEL_COMPILER)
	/* Intel ICC/ICPC. ------------------------------------------ */
	printf("# + Intel ICC/ICPC version %d.%d\n", __INTEL_COMPILER, __INTEL_COMPILER_BUILD_DATE);
#elif defined(__GNUC__) || defined(__GNUG__)
	/* GNU GCC/G++. --------------------------------------------- */
	printf("#(II) + GNU GCC/G++ version %d.%d.%d\n", __GNUC__, __GNUC_MINOR__, __GNUC_PATCHLEVEL__);
#elif defined(_MSC_VER)
	/* Microsoft Visual Studio. --------------------------------- */
	printf("#(II) + Microsoft Visual Studio\n");
#else
	#error "#(II) + Undetected compiler !"
#endif

#if (defined(__ICC) || defined(__INTEL_COMPILER)) == 0
	std::time_t t = std::time(nullptr);
	std::cout << "#(II) + Trace date and time : "
			  << std::put_time(std::localtime(&t), "%c %Z") << '\n';
	printf("#(II)\n");
#endif

    printf("# Run command:\n# ");
    for(uint32_t i = 0; i < argc; i += 1){
        printf("%s ", argv[i]);
    }printf("\n");
	printf("#(II)\n");
	
	signal(SIGINT, intHandler);

#ifdef __APPLE__
	bool ok = loader_so::open("libNbScFFTdec.dylib");
#else
	bool ok = loader_so::open("libNbScFFTdec.so");
#endif

	if (ok == false)
	{
		printf("#(EE) + Error during the library loading...\n");
		exit(EXIT_FAILURE);
	}
	
	/////////////////////////////////////////////////////////////////

	int num_threads = omp_get_max_threads();
	
	/////////////////////////////////////////////////////////////////

	std::string dec_type = "";
	uint64_t NbMonteCarlo = 10000000000;

	float forced_EbN0 = -1000.f;
	bool  forced_mode = false;
	bool  clean_mode = false;


	bool time_limit_ena = false;
	int  time_limit_val =  0;

	float EbN0_mini = -1000.f;
	float EbN0_maxi = -1000.f;
	float EbN0_step = -1000.f;

	bool print_crc_errors = true;

	uint16_t q = 0;
	uint16_t p = 0;
	uint16_t N = 0;
	uint16_t n = 0;
	uint16_t K = 0;
	int shortened_N = -1;
	int shorten_count = -1;

	int FER_STOP = 100;
	uint16_t frozen_val = 0;
	int nbits = -1;

	float llr_sigma_value  = -1.f;
	bool  llr_sigma_forced = false;

	int debug = 0;

	/////////////////////////////////////////////////////////////////

	for (int i = 1; i < argc; i++)
	{
		if (std::string(argv[i]) == "-snr-min" || std::string(argv[i]) == "-m")
		{
			EbN0_mini = stod(std::string(argv[i + 1]));
			i += 1;
		}
		else if (std::string(argv[i]) == "-snr-max" || std::string(argv[i]) == "-M")
		{
			EbN0_maxi = stod(std::string(argv[i + 1]));
			i += 1;
		}
		else if (std::string(argv[i]) == "-snr-step" || std::string(argv[i]) == "-s")
		{
			EbN0_step = stod(std::string(argv[i + 1]));
			i += 1;
		}
		else if (std::string(argv[i]) == "-reliability-snr" ||
				 std::string(argv[i]) == "--reliability-snr" ||
				 std::string(argv[i]) == "-target" || std::string(argv[i]) == "-t")
		{
			forced_EbN0 = stod(std::string(argv[i + 1]));
			forced_mode = true;
			i += 1;
		}
		else if (std::string(argv[i]) == "-q")
		{
			q = stoi(std::string(argv[i + 1]));
			p = log2(q);
			i += 1;
		}
		else if (std::string(argv[i]) == "-N")
		{
			N = stoi(std::string(argv[i + 1]));
			n = log2(N);
			i += 1;
		}
		else if (std::string(argv[i]) == "-K")
		{
			K = stoi(std::string(argv[i + 1]));
			i += 1;
		}
		else if (std::string(argv[i]) == "-NS" ||
				 std::string(argv[i]) == "--shortened-N" ||
				 std::string(argv[i]) == "--shortened-n")
		{
			shortened_N = stoi(std::string(argv[i + 1]));
			i += 1;
		}
		else if (std::string(argv[i]) == "-shorten-count" ||
				 std::string(argv[i]) == "--shorten-count")
		{
			shorten_count = stoi(std::string(argv[i + 1]));
			i += 1;
		}
		else if (std::string(argv[i]) == "-dec")
		{
			dec_type = std::string(argv[i + 1]);
			i += 1;
		}
		else if (std::string(argv[i]) == "-cw")
		{
			NbMonteCarlo = std::stoull(argv[i + 1]);
			i += 1;
		}
		else if (std::string(argv[i]) == "-clean")
		{
			clean_mode = true;
		}
		else if (std::string(argv[i]) == "-thread" || std::string(argv[i]) == "-threads")
		{
			num_threads = std::atoi(argv[i + 1]);
			omp_set_num_threads(num_threads);
			i += 1;
		}
		else if (std::string(argv[i]) == "-cores" || std::string(argv[i]) == "-c")
		{
			num_threads = std::atoi(argv[i + 1]);
			omp_set_num_threads(num_threads);
			i += 1;
		}
		else if (std::string(argv[i]) == "-errors")
		{
			FER_STOP = std::atoi(argv[i + 1]);
			i += 1;
		}
		else if (std::string(argv[i]) == "-nbits")
		{
			nbits = std::atoi(argv[i + 1]);
			i += 1;
		}
		else if (std::string(argv[i]) == "-llr_sigma")
		{
			llr_sigma_value  = std::stof(argv[i + 1]);
			llr_sigma_forced = true;
			i += 1;
		}
		else if (std::string(argv[i]) == "-nbits_dec")
		{
			nbits = std::atoi(argv[i + 1]);
			i += 1;
		}
		else if (std::string(argv[i]) == "-debug")
		{
			debug = true;
		}
		else if (std::string(argv[i]) == "-verbose")
		{
			debug += 1;
		}
		else if (std::string(argv[i]) == "-time-limit")
		{
			time_limit_ena = true;
			time_limit_val = std::atoi(argv[i + 1]);
			i += 1;
		}
		else if( (std::string(argv[i]) == "-no-crc-errors") || (std::string(argv[i]) == "-no-crc-err") )
		{
			print_crc_errors  = false;
		}
		else
		{
			printf("(EE) Error during CLI parsing\n");
			printf("(EE) argument = [%s]\n", argv[i]);
			exit(EXIT_FAILURE);
		}
	}

	/////////////////////////////////////////////////////////////////

	if (EbN0_mini == -1000.f)
	{
		printf("(EE) Error during CLI parsing\n");
		printf("(EE) missing [-snr-min] option\n");
		exit(EXIT_FAILURE);
	}
	if (EbN0_maxi == -1000.f)
	{
		printf("(EE) Error during CLI parsing\n");
		printf("(EE) missing [-snr-max] option\n");
		exit(EXIT_FAILURE);
	}
	if (EbN0_step == -1000.f)
	{
		printf("(EE) Error during CLI parsing\n");
		printf("(EE) missing [-snr-step] option\n");
		exit(EXIT_FAILURE);
	}
	if (q == 0)
	{
		printf("(EE) Error during CLI parsing\n");
		printf("(EE) missing [-q] option\n");
		exit(EXIT_FAILURE);
	}
	if (N == 0)
	{
		printf("(EE) Error during CLI parsing\n");
		printf("(EE) missing [-q] option\n");
		exit(EXIT_FAILURE);
	}
	if (K == 0)
	{
		printf("(EE) Error during CLI parsing\n");
		printf("(EE) missing [-q] option\n");
		exit(EXIT_FAILURE);
	}
	if (dec_type == "")
	{
		printf("(EE) Error during CLI parsing\n");
		printf("(EE) missing [-dec] option\n");
		exit(EXIT_FAILURE);
	}
	if (shortened_N >= 0 && shorten_count >= 0)
	{
		printf("(EE) use either [-NS] or [-shorten-count], not both\n");
		exit(EXIT_FAILURE);
	}
	if (shorten_count >= 0)
		shortened_N = static_cast<int>(N) - shorten_count;
	if (shortened_N < 0)
		shortened_N = N;
	if (shortened_N < K || shortened_N > N)
	{
		printf("(EE) shortening must satisfy K <= NS <= N\n");
		exit(EXIT_FAILURE);
	}


	/////////////////////////////////////////////////////////////////

	std::cout << "#(DD) NbMonteCarlo : " << NbMonteCarlo << std::endl;
	std::cout << "#(DD) EbN0_min     : " << EbN0_mini << " dB" << std::endl;
	std::cout << "#(DD) EbN0_max     : " << EbN0_maxi << " dB" << std::endl;
	std::cout << "#(DD) EbN0_step    : " << EbN0_step << " dB" << std::endl;
	std::cout << "#(DD) N            : " << N << std::endl;
	std::cout << "#(DD) K            : " << K << std::endl;
	std::cout << "#(DD) Shortened N  : " << shortened_N << std::endl;
	std::cout << "#(DD) Short count  : " << (N - shortened_N) << std::endl;
	std::cout << "#(DD) GF(q)        : " << q << std::endl;
	if (forced_mode == true)
		std::cout << "#(DD) Reliability SNR: " << forced_EbN0 << " dB" << std::endl;
	std::cout << "#(DD) dec_type     : " << dec_type << std::endl;
	if (nbits > 0)
		std::cout << "#(DD) Integer bits : " << nbits << std::endl;
	std::cout << "#(DD) FER_STOP     : " << FER_STOP << std::endl;
	std::cout << "#(DD) num_threads  : " << num_threads << std::endl;

	/////////////////////////////////////////////////////////////////

	std::transform(dec_type.begin(), dec_type.end(), dec_type.begin(), ::tolower);

	if (dec_type == "dec1-int" || dec_type == "naive-int" || dec_type == "naive_integer")
	{
		if (nbits < 6 || nbits > 16)
		{
			printf("(EE) naive_integer requires [-nbits] in the range 6..16\n");
			exit(EXIT_FAILURE);
		}
		dec_type = "naive_integer{" + std::to_string(nbits) + "}";
	}
	else if (dec_type == "dec4-int" || dec_type == "pruned-int" ||
			 dec_type == "specialized_pruning_integer")
	{
		if (nbits < 6 || nbits > 16)
		{
			printf("(EE) specialized_pruning_integer requires [-nbits] in the range 6..16\n");
			exit(EXIT_FAILURE);
		}
		dec_type = "specialized_pruning_integer{" + std::to_string(nbits) + "}";
	}
	else if (dec_type == "dec4" || dec_type == "pruned")
	{
		dec_type = "pruned";
	}
	// else if ( dec_type == "dec4_integer" || dec_type == "pruned_integer") {
	//     if (nbits < 1) {
	//         printf("(EE) missing [-nbits] option for dec4_integer\n");
	//         exit(EXIT_FAILURE);
	//     }
	//     dec_type = "pruned-int{" + std::to_string(nbits) + "}";
	// }
	printf("#------+--------+------------+-----------+--------+--------+--------------------------+--------------------------+-----------+\n");
	printf("#         Simulation parameters          | Simualtion time |   Performance evaluation on a single-core decoder   | Simulat°  |\n");
	printf("# SNR  | Simul. |  Simulated |  Obtained | Elaps. | Remain |    decoding throughput   |    decoding latency      | Simulat°  |\n");
	printf("#  dB  | errors |     frames |       FER |   sec. |   sec. |           in MBps        |         in u-sec         |     MBps  |\n");
	printf("#------+--------+------------+-----------+--------+--------+--------------------------+--------------------------+-----------+\n");
	printf("  SNR  | F.Errs |     frames |       FER | E.Time | R.Time |  T.avg |  T.min |  T.max |  L.avg |  L.min |  L.max | Througput |\n");
	//
	// Loop ici mais comment gere t'on le forced SNR ?
	//
	for (float cSNR = EbN0_mini; cSNR <= EbN0_maxi; cSNR += EbN0_step)
	{
		//
		//
		//
		base_code_t code_param(N, K, n, q, p, frozen_val);
		code_param.sig_mod = "CCSK_BIN";

		//		int   gf_rand_SEED = 0;
		//		float nse_rand_SEED = 1.2544;
		//		bool  repeatable_randgen = 0;

		table_GF table;

		// By default the reliability order follows the simulated channel SNR.
		// -reliability-snr decouples code construction from noise generation.
		const float sSNR = (forced_mode == true) ? forced_EbN0 : cSNR;
		if (debug >= 2)
		{
			printf("#(DD)\n");
			printf("#(DD) Frozen vector configured for EbN0 = %f\n", sSNR);
		}
			const std::string matrix_dir = (simulator_data_dir / "matrices").string() + "/";
			LoadCode(code_param, sSNR, matrix_dir, debug >= 2);

			const std::vector<int> shortened =
				make_shortening_mask(code_param.reliab_sequence, N, shortened_N);
			const std::vector<int> frozen_symbols =
				make_frozen_mask(code_param.reliab_sequence, shortened, N, K, shortened_N);
			if (debug >= 1 && shortened_N != N)
			{
				printf("#(DD) Shortened channel positions:");
				for (int i = 0; i < N; ++i)
					if (shortened[i]) printf(" %d", i);
				printf("\n");
			}
		//
		//
		//

		if (debug >= 2)
		{
			printf("#(II) Reliability sequence:\n");
			printf("#(II) ");
			for (int i = 0; i < K; i += 1)
			{
				printf("%2d ", code_param.reliab_sequence[i]);
			}
			printf("\n");
		}

		const auto s_start = std::chrono::system_clock::now();

		//
		// On cree le canal de simulation
		//

		const float noise_sigma = sqrt(1.0 / (pow(10, cSNR / 10.0)));
		const float llr_sigma = (llr_sigma_forced == true) ? llr_sigma_value : noise_sigma;

		if (debug >= 2)
		{
			printf("#(II) Allocating CCSK channel\n");
		}

		CCSKChannel *simulator = new CCSKChannel(q, N, noise_sigma, llr_sigma, num_threads);

		if (simulator == nullptr)
		{
			printf("#(EE) + Error during the simulation env. creation...\n");
			exit(EXIT_FAILURE);
		}
		// std::atomic<uint64_t> frame_errors(0);
		// std::atomic<uint64_t> frames_simulated(0);

		int64_t FER_out = 0;
		int64_t gen_frames_out = 0;
		std::atomic<uint64_t> global_counter(0);
		std::atomic<uint64_t> FER(0);
		std::atomic<bool> stop(false);

		auto start    = std::chrono::high_resolution_clock::now();
		auto watchdod = std::chrono::high_resolution_clock::now();

		//
		//
		//

		if (debug >= 2)
		{
			printf("#(II) Starting openmp section\n");
		}

#pragma omp parallel
		{
			int thread_id = omp_get_thread_num();
			std::vector<uint16_t> K_symb(K);
			std::vector<uint16_t> F_symb(K);
			std::vector<uint16_t> u_symb(N);
			std::vector<uint16_t> r_symb(N);
			std::vector<float> llrs_n(N * q);
			std::vector<uint16_t> decoded_n(N);

			// Initialize decoder
			decoder *dec = nullptr;
#if 0
			printf("dec->k  = %d\n", dec->k());
			printf("dec->n  = %d\n", dec->n());
			printf("dec->gf = %d\n", dec->gf());
#endif

			dec = allocate_dec(dec_type, N, q, frozen_symbols.data());
			dec->setReliability( code_param.reliab_sequence.data() ); // fot SC-flip decoders

			//
			// On genere le mapping des K symbols dans le mot de N
			//
			std::vector<uint16_t> k_pos;
			k_pos.reserve(K);
			for (int x = 0; x < N; ++x)
				if (!frozen_symbols[x]) k_pos.push_back(x);
			if (k_pos.size() != K)
				throw std::runtime_error("shortening construction selected the wrong number of information symbols");
			//
			//
#if 0
			printf("Reordered k_pos[x] : ");
			for (int x = 0; x < K; x += 1) {
				printf("%2d ", k_pos[x]);
			}
			printf("\n");
#endif
			//
			//
			while (true)
			{

				//
				// Generate symbols for THIS frame
				//
				simulator->generate_random_symbols(K_symb.data(), K, thread_id);
#ifdef _CRC_DEBUG_
				printf("GEN : "); for (int i = 0; i < K; i++) printf("%2d ", K_symb[i]); printf("\n");
#endif
				//
				// On insere le CRC 16b
				//
				
				crc16_insert(K_symb.data(), K, q);
				//
				// On verifie le CRC 16b
				//
#ifdef _CRC_DEBUG_
				const bool crc_ok = crc16_verify(K_symb.data(), K, q);
				if( crc_ok == false ){
					printf("CRC error !\n");
					exit(EXIT_FAILURE);
				}
#endif
				//
				//
				//

#ifdef _CRC_DEBUG_
				printf("CRC : "); for (int i = 0; i < K; i++) printf("%2d ", K_symb[i]); printf("\n");
#endif
				for (int u = 0; u < N; u++)
				{
					u_symb[u] = 0;
				}
				for (int u = 0; u < K; u++)
				{
					u_symb[ k_pos[u] ] = K_symb[u];
				}

#ifdef _CRC_DEBUG_
				printf("PRE : "); for (int i = 0; i < N; i++) printf("%2d ", u_symb[i]); printf("\n");
#endif

				for (int u = 0; u < N;
					 u++)
				{						   // on conserve une copie des données afin d'utiliser
					r_symb[u] = u_symb[u]; // le mode génie dans la simulation
				}

				     if (N ==   64) polar_encode<  64>(u_symb.data());
				else if (N ==  128) polar_encode< 128>(u_symb.data());
				else if (N ==  256) polar_encode< 256>(u_symb.data());
				else if (N ==  512) polar_encode< 512>(u_symb.data());
				else if (N == 1024) polar_encode<1024>(u_symb.data());
				else if (N == 2048) polar_encode<2048>(u_symb.data());
				else
					exit(EXIT_FAILURE);
				for (int channel = 0; channel < N; ++channel)
				{
					if (shortened[channel] && u_symb[channel] != 0)
						throw std::runtime_error("shortened codeword position is not known zero");
				}

#ifdef _CRC_DEBUG_
				printf("ENC : "); for (int i = 0; i < N; i++) printf("%2d ", u_symb[i]); printf("\n");
#endif

				//
				// Simulate CCSK transmission
				//
				const float *probabilities = simulator->simulate_frame(u_symb.data(), thread_id);
				std::copy(probabilities, probabilities + N * q, llrs_n.begin());
				apply_shortened_diracs(llrs_n, shortened, q);

				dec->setResult(r_symb.data());

				dec->execute(llrs_n.data(), decoded_n.data());

				//
				// Check for errors
				//
#if 0
				for (int i = 0; i < N * q; i++)
					printf("%1.3f ", llrs_n[i]);
				printf("\n");

				for (int i = 0; i < N; i++)
					printf("%d ", r_symb[i]);
				printf("\n");
				for (int i = 0; i < N; i++)
					printf("%d ", u_symb[i]);
				printf("\n");
				for (int i = 0; i < N; i++)
					printf("%d ", decoded_n[i]);
				printf("\n");
				printf("\n");
#endif

#ifdef _CRC_DEBUG_
				printf("DEC : "); for (int i = 0; i < N; i++) printf("%2d ", decoded_n[i]); printf("\n");
				printf("Kou : "); for (int i = 0; i < K; i++) printf("%2d ", decoded_n[ k_pos[i] ]); printf("\n");
#endif

				//
				// On récupère les K symboles décodés (dans le bon ordre)
				//
				for (int i = 0; i < K; i++){
					F_symb[i] = decoded_n[ k_pos[i] ];
				}
#ifdef _CRC_DEBUG_
				printf("Fou : "); for (int i = 0; i < K; i++) printf("%2d ", F_symb[i]); printf("\n");
#endif

				//
				// On vérifie que la trame recu = trame émise
				//
				bool succ_dec = true;
				for (int i = 0; i < K; i += 1)
				{
					succ_dec &= ( K_symb[i] == F_symb[i] );
				}

				//
				// On verifie le CRC 16b
				//
				const bool dec_crc_ok = crc16_verify(F_symb.data(), K, q);
				if( dec_crc_ok ^ succ_dec )
				{
					if( print_crc_errors == true )
						printf("#(DD) CRC error : the frame is wrong but the CRC is correct !\n");
				}
				//
				//
				//


				//
				//
				//
				global_counter.fetch_add(1);
				// uint64_t succ_now = global_counter.load() - FER.load();
				if (!succ_dec)
				{
					FER.fetch_add(1);
				}
				// succ_now = global_counter.load() - FER.load();

				//
				// Plus d'openmp critical car on filtre sur thread 1
				//
				if ( thread_id == 0 )
				{
					auto curr = std::chrono::high_resolution_clock::now();
					auto sec  = std::chrono::duration<double>(curr - watchdod).count();
					if (sec >= 1)
					{
						if ((global_counter.load() >= NbMonteCarlo) ||
							(FER.load() >= FER_STOP))
						{
							stop.store(true);
						}
						FER_out = FER.load();
						gen_frames_out = global_counter.load();

						const double FER_ratio = (double)FER_out / gen_frames_out;

						auto end   = std::chrono::high_resolution_clock::now();
						double sec = std::chrono::duration<double>(end - start).count();

						// std::cout << "\r" << std::fixed << std::setprecision(1) << cSNR
						//		<< " dB, FER = " << std::setw(8) << FER_out
						//		<< "/" << std::setw(8) << gen_frames_out
						//		<< " = " << FER_str;

						//
						// NB-polar decoder statistics (thread 0)
						//
						const float d_avg = dec->dec_avg_coded_mbps();
						const float d_min = dec->dec_min_coded_mbps();
						const float d_max = dec->dec_max_coded_mbps();

						const float l_avg = dec->dec_avg_latency();
						const float l_min = dec->dec_min_latency();
						const float l_max = (dec->dec_max_latency() > 9999.9) ? 9999.9f : dec->dec_max_latency();

						//
						// Simulation statistics
						//
						auto   cend = std::chrono::high_resolution_clock::now();
						double csec = std::chrono::duration<double>(cend - start).count();
						const float fps = (double)gen_frames_out / (double)csec;
							const float tgt = (fps * shortened_N * p) / 1000.0 / 1000.0;

						if( clean_mode == false )
						{
							if (FER_out != 0)
							{
								double tps_p_err = (double)sec / (double)FER_out;
								double restAnt = (FER_STOP - FER_out);
								double restant = std::max(restAnt, 0.0);
								double tps_rest = (double)(restant)*tps_p_err;
								printf("%6.2f | %6lu | %10lu | %1.3e | %6d | %6d | %6.2f | %6.2f | %6.2f | %6.1f | %6.1f | %6.1f | %9.2f |  \r",
									cSNR,
									FER_out,
									gen_frames_out,
									FER_ratio,
									int(sec), int(tps_rest),
									d_avg, d_min, d_max, l_avg, l_min, l_max, tgt);
							}
							else
							{
								const double FER_ratiO = (double)1.0 / gen_frames_out;
								printf("%6.2f | %6lu | %10lu | %1.3e | %6d | %6d | %6.2f | %6.2f | %6.2f | %6.1f | %6.1f | %6.1f | %9.2f |  \r",
									cSNR,
									FER_out,
									gen_frames_out,
									FER_ratiO,
									int(sec), 0,
									d_avg, d_min, d_max, l_avg, l_min, l_max, tgt);
							}
							fflush(stdout);
						}
						watchdod = std::chrono::high_resolution_clock::now();
					}
				}

				if (stop.load())
				{
					break;
				}

				if (force_quit == true)
				{
					break;
				}

				//
				// Used to limit simulation time of SNR point /OR/ draw throughput curves for SCL/SCF decoders
				//
				if( time_limit_ena == true )
				{
					auto   cend = std::chrono::high_resolution_clock::now();
					double csec = std::chrono::duration<double>(cend - start).count();
					if( csec >= time_limit_val ){
						force_quit = true;
						break;
					}
				}

			}

			delete dec;
		}

		auto   end = std::chrono::high_resolution_clock::now();
		double sec = std::chrono::duration<double>(end - start).count();

		double FER_ratio = (double)FER_out / gen_frames_out;
		// std::ostringstream oss;
		//	FER_ratio < 0.0001 ? oss << std::scientific << std::setprecision(3) <<
		// std::setw(10) << FER_ratio : oss << std::fixed << std::setprecision(6) <<
		// std::setw(10) << FER_ratio;
		// oss << std::scientific << std::setprecision(3) << std::setw(10) <<
		// FER_ratio;

		if( debug >= 1 )
		{
			double fps = (double)gen_frames_out / (double)sec;
				double tgt = (fps * shortened_N * p) / 1000.0 / 1000.0;
			printf("#(DD) Simulation throughput = %f Mbps\n", tgt);
		}

		// std::string FER_str = oss.str();

		// std::cout << "\rSNR: " << std::fixed << std::setprecision(1) << cSNR
		//		<< " dB, FER = " << std::setw(8) << FER_out
		//		<< "/" << std::setw(8) << gen_frames_out
		//		<< " = " << FER_str
		//		<< std::flush;
		printf("\r%6.2f | %6lu | %10lu | %1.3e | %6d | ------ |", cSNR, FER_out, gen_frames_out, FER_ratio, (int)sec);
		printf("\n");
		fflush(stdout);

		append_results_to_file1(dec_type, q, N, K, shortened_N, cSNR, FER_out, gen_frames_out, forced_EbN0, forced_mode, llr_sigma, (int)sec, nbits);

		delete simulator;

		//
		// Si CTRL+C alors on quitte la simulation
		//
		if (force_quit == true)
			break;

	} // fin de la boucle sur le SNR
#ifdef find_llr_rang
	std::cout << "global_llr_max: " << global_llr_max << std::endl;
	std::cout << "global_llr_min: " << global_llr_min << std::endl;
#endif
}
