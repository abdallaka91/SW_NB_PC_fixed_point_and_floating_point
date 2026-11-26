/*
 * simulator/include/init.h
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

#ifndef INIT_H
#define INIT_H

#include "struct.h"
#include <vector>
namespace PoAwN
{
    namespace init
    {
        void LoadCode(PoAwN::structures::base_code_t &code, float SNR,
                      const std::string &base_dir = "./BLG/matrices/", const bool debug = false);
    }
}
#endif
