#pragma once

#include "./vec_max/vec_max.hpp"

#if defined(__ARM_NEON__) || defined(__ARM_NEON)

#elif defined(__AVX2__)

#else

#endif

#include "fwht/fwht.hpp"
#include "fwht/i64_fwht.hpp"

//#define _claude_code_

#if defined(__ARM_NEON__) || defined(__ARM_NEON)
#ifdef _claude_code_
    #include "fwht/claude/fwht_neon_f32.hpp"
    #include "fwht/claude/fwht_neon_f32_out.hpp"
    #include "fwht/i32_fwht.hpp"
    #include "fwht/i64_fwht.hpp"
#else
    #include "fwht/fwht_neon.hpp"
    #include "fwht/i32_fwht.hpp"
    #include "fwht/i64_fwht.hpp"
#endif
#endif

#if defined(__AVX512F__)
#ifdef _claude_code_
    #include "fwht/claude/fwht_avx512_f32.hpp"
    #include "fwht/claude/fwht_avx512_f32_out.hpp"
    #include "fwht/i32_fwht.hpp"
    #include "fwht/i64_fwht.hpp"
#else
    #include "fwht/fwht_avx512.hpp"
    #include "fwht/i32_fwht.hpp"
    #include "fwht/i64_fwht.hpp"
#endif
#endif

#if defined(__AVX2__)
#ifdef _claude_code_
    #include "fwht/claude/fwht_avx2_f32.hpp"
    #include "fwht/claude/fwht_avx2_f32_out.hpp"
    #include "fwht/i32_fwht_avx2.hpp"
    #include "fwht/i64_fwht_avx2.hpp"
#else
    #include "fwht/fwht_avx2.hpp"
    #include "fwht/i32_fwht_avx2.hpp"
    #include "fwht/i64_fwht_avx2.hpp"
#endif
#endif

#if defined(__ARM_NEON__) || defined(__ARM_NEON)
#define FUNCTION_SUFFIX _neon
#define FUNCTION_SUFFIX1
#elif defined(__AVX512F__)
#define FUNCTION_SUFFIX _avx2
#define FUNCTION_SUFFIX1
#elif defined(__AVX2__)
#define FUNCTION_SUFFIX _avx2
#define FUNCTION_SUFFIX1 _avx2
#else
#define FUNCTION_SUFFIX
#define FUNCTION_SUFFIX1
#endif

#define PASTER(x, y) x##y
#define EVALUATOR(x, y) PASTER(x, y)

#define FWHT EVALUATOR(fwht, FUNCTION_SUFFIX)
#define I64_FWHT EVALUATOR(i64_fwht, FUNCTION_SUFFIX1)
#define I32_FWHT EVALUATOR(i32_fwht, FUNCTION_SUFFIX1)

#include "ap_fixed_tools.hpp"

#include "argmax/argmax.hpp"

#include "features/argmax/f_argmax.hpp"

#include "normalize/normalize.hpp"

#include "vec_min/vec_min.hpp"
#include "vec_max/vec_max_f32.hpp"

#include "normalize/scale_by_inverse_avx2.hpp"
