#pragma once

#if defined(__ARM_NEON__) || defined(__ARM_NEON)
    #include "./vec_max_mul_norm_neon.hpp"
#elif defined(__AVX512F__)
    #include "./vec_max_mul_norm_avx512.hpp"
#elif defined(__AVX2__)
    #include "./vec_max_mul_norm_avx2.hpp"
#endif
