/*
 * Copyright Université Rennes and Université Bretagne Sud
 * contributor(s) : Bertrand Le Gal,
 *                  Abdallah Abdallah,
 *                  Camille  Monière (2025-2026)
 *
 * bertrand.le-gal@univ-rennes.fr,
 * abdallah.abdallah@univ-ubs.fr,
 * camille.moniere@univ-ubs.fr
 *
 * This software is governed by the CeCILL license under French law and
 * abiding by the rules of distribution of free software.  You can  use,
 * modify and/ or redistribute the software under the terms of the CeCILL
 * license as circulated by CEA, CNRS and INRIA at the following URL
 * "http://www.cecill.info".
 *
 * As a counterpart to the access to the source code and  rights to copy,
 * modify and redistribute granted by the license, users are provided only
 * with a limited warranty  and the software's author,  the holder of the
 * economic rights,  and the successive licensors  have only  limited
 * liability.
 *
 * In this respect, the user's attention is drawn to the risks associated
 * with loading,  using,  modifying and/or developing or reproducing the
 * software by the user in light of its specific status of free software,
 * that may mean  that it is complicated to manipulate,  and  that  also
 * therefore means  that it is reserved for developers  and  experienced
 * professionals having in-depth computer knowledge. Users are therefore
 * encouraged to load and test the software's suitability as regards their
 * requirements in conditions enabling the security of their systems and/or
 * data to be ensured and,  more generally, to use and operate it in the
 * same conditions as regards security.
 *
 * The fact that you are presently reading this means that you have had
 * knowledge of the CeCILL license and that you accept its terms.
 */
#pragma once
#include <cstdint>
//
//
//
//
//
struct scl_list_f32
{
	float score;
	int idx;
};
//
//
struct scl_choice_f32
{
	int list_idx;	   // identifiant de la liste d'origine
	int split_idx;	   // identifiant de la liste d'origine
	uint16_t symbol_v; // valeur du symbole
	float s_score;	   // probabilité du symbol
	float p_score;	   // score metric in log, etc.
	float l_score;	   // score d'origine de la liste
	float n_score;	   // nouveau score de la liste
};
//
//
struct scl_choice_short_f32
{
	int      list_idx;   // identifiant de la liste d'origine
	uint16_t symbol_v;   // valeur du symbole
	float    n_score;    // nouveau score de la liste
};
//
//
inline bool OrdreCroissant(const scl_choice_f32& a, const scl_choice_f32& b)
{
	return a.n_score > b.n_score;
}
//
//
inline bool SortShortSclListsIncOrder(const scl_choice_short_f32& a, const scl_choice_short_f32& b)
{
	return a.n_score > b.n_score;
}
//
//
//
//
