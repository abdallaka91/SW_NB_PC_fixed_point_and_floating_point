#pragma once
#include <cstdint>
#include <cmath>
//
//
//
//
//
template <int gf_size>
inline void set_lower_value(float *s1, const float seuil = 1e-10f)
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
