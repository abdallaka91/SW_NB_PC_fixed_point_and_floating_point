#pragma once

#pragma GCC diagnostic push
#if __clang__
#pragma clang diagnostic ignored "-Wconstant-conversion"
#pragma clang diagnostic ignored "-Wdeprecated-anon-enum-enum-conversion"
#endif
#pragma GCC diagnostic ignored "-Wunused-parameter"
#pragma GCC diagnostic ignored "-Wdeprecated-copy"
#pragma GCC diagnostic ignored "-Wint-in-bool-context"
#pragma GCC diagnostic ignored "-Wtype-limits"
#pragma GCC diagnostic ignored "-Wstrict-aliasing"
#pragma GCC diagnostic ignored "-Wunused-label"
#pragma GCC diagnostic ignored "-Wunknown-pragmas"
#pragma GCC diagnostic ignored "-Wdeprecated-enum-enum-conversion"
#pragma GCC diagnostic ignored "-Wextra"
#include "include/ap_fixed.h"
#pragma GCC diagnostic pop

namespace f_fype
{
constexpr int NINTG = 2;
constexpr int NBITS = 26;

} // namespace f_fype

template <unsigned Tgf>
struct symbols_f
{
	ap_fixed<f_fype::NBITS, f_fype::NINTG> value[Tgf];
	bool is_freq;
};

template <unsigned Tgf>
inline float is_issue(const ap_fixed<f_fype::NBITS, f_fype::NINTG> *value)
{
	float maxv = 0.f;
	for (size_t i = 0; i < Tgf; i++)
	{
		const float v = value[i].to_float();
		maxv = std::fmaxf(maxv, std::fabs(v));
	}
	return maxv;
}
