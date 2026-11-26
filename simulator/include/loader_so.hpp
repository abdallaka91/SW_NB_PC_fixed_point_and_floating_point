/*
 * simulator/include/loader_so.hpp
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

//
// loader_so.h
//
// Le simulateur est désormais lié statiquement à libNbScFFTdec : les points
// d'entrée allocate_dec / allocate_enc sont résolus à l'édition de liens et
// non plus via dlopen/dlsym. L'interface loader_so est conservée pour ne pas
// modifier les simulateurs.
//

#ifndef GENERATOR_LOADER_SO_H
#define GENERATOR_LOADER_SO_H

#include <string>
#include "encoder/polar_encoder.hpp"
#include "decoders/decoder.hpp"

// Points d'entrée définis dans apps/LibNbScFFTdec.cpp
extern "C" polar_encoder* allocate_enc(const int N, const int K, const int GF, const int* f_vector);
extern "C" decoder* allocate_dec(const std::string str, const int N, const int GF, const int* f_vector);

class loader_so
{
public:
    // Conservé pour compatibilité : rien à charger avec la bibliothèque statique
    static bool open(const char* /*libname*/) { return true; }

    static void close() { }

    static polar_encoder* allocate_enc(int N, int K, int GF, const int* f_vector)
    {
        return ::allocate_enc(N, K, GF, f_vector);
    }

    static decoder* allocate_dec(const std::string& type, int N, int GF, const int* f_vector)
    {
        return ::allocate_dec(type, N, GF, f_vector);
    }
};

#endif // GENERATOR_LOADER_SO_H
