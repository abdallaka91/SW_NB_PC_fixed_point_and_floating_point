/*
 * Copyright Université Rennes and Université Bretagne Sud
 * contributor(s) : Bertrand Le Gal   (2025-2026),
 *                  Abdallah Abdallah (2025-2026),
 *                  Camille  Monière  (2025-2026)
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
#ifndef FROZEN_TREE_H
#define FROZEN_TREE_H

#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

//#define _DEBUG_GEN_ true
#define SPC_DISABLED

enum next_node
{
	RATE_0,
	RATE_1_FROM_F,
	RATE_1_FROM_G,
	REP_FROM_F,
	REP_FROM_G,
	SPC_FROM_F,
	SPC_FROM_G,
	LEAF_RATE_0,
	LEAF_RATE_1_FROM_F,
	LEAF_RATE_1_FROM_G,
	MID_NODE_FROM_F,
	MID_NODE_FROM_G
};

static std::string s_next_node[] = {
	"RATE_0",
	"RATE_1_FROM_F",
	"RATE_1_FROM_G",
	"REP_FROM_F",
	"REP_FROM_G",
	"SPC_FROM_F",
	"SPC_FROM_G",
	"LEAF_RATE_0",
	"LEAF_RATE_1_FROM_F",
	"LEAF_RATE_1_FROM_G",
	"MID_NODE_FROM_F",
	"MID_NODE_FROM_G"};

class frozen_tree
{
  public:
	frozen_tree(const int n, const bool enable_spc = true)
		: spc_enabled(enable_spc)
	{
		next_node_status.resize(2 * n);
	}

	~frozen_tree()
	{
		// nothing
	}

	std::vector<next_node> next_node_status;

	void analyze(const int *frozen, const int size)
	{
#if _DEBUG_GEN_
		printf("\nFrozen matrix [size = %d]:\n", size);
		for (int i = 0; i < size; i += 1)
		{
			if ((i % 8) == 0)
				printf(" | ");
			if ((i % 16) == 0)
				printf("\n | ");
			printf("%2d ", frozen[i]);
		}
		printf(" |\n");
#endif
		const int n_elmnt = execute(frozen, 0, next_node_status.data(), 0, size);
		next_node_status.resize(n_elmnt);
#if _DEBUG_GEN_
		printf("-> #elements : %d\n", n_elmnt);
		printf("-> #elements : %zu\n", next_node_status.size());
#endif
	}

	void dump()
	{
		printf("################################################\n");
		int level = 0;
		for (int i = 0; i < int(next_node_status.size()); i++)
		{
			add_space(level);
			printf(" [%3d] ", i);
			switch (next_node_status[i])
			{
			case RATE_0:
				printf("> Execute RATE_0\n");
				break;
			case RATE_1_FROM_F:
				printf("> Execute RATE_1_FROM_F\n");
				break;
			case RATE_1_FROM_G:
				printf("> Execute RATE_1_FROM_G\n");
				break;
			case REP_FROM_F:
				printf("> Execute REP_FROM_F\n");
				break;
			case REP_FROM_G:
				printf("> Execute REP_FROM_G\n");
				break;
			case SPC_FROM_F:
				printf("> Execute SPC_FROM_F\n");
				break;
			case SPC_FROM_G:
				printf("> Execute SPC_FROM_G\n");
				break;
			case LEAF_RATE_0:
				printf("> Execute LEAF_RATE_0\n");
				break;
			case LEAF_RATE_1_FROM_F:
				printf("> Execute LEAF_RATE_1_FROM_F\n");
				break;
			case LEAF_RATE_1_FROM_G:
				printf("> Execute LEAF_RATE_1_FROM_G\n");
				break;
			case MID_NODE_FROM_F:
				printf("> Execute MID_NODE_FROM_F\n");
				break;
			case MID_NODE_FROM_G:
				printf("> Execute MID_NODE_FROM_G\n");
				break;
			default:
				printf("> Execute ?????? > FAILURE !\n");
				exit(EXIT_FAILURE);
				break;
			}
		}
#ifdef SPC_DISABLED
		printf("> Note: SPC is disabled, enable it from code.hpp!!!!!!!\n");
#else
		if (!spc_enabled)
			printf("> Note: SPC is disabled for this decoder.\n");
#endif

#ifdef REP_DISABLED
		printf("> Note: REP is disabled, enable it from code.hpp!!!!!!!\n");
#endif

		printf("################################################\n");
	}

  private:
	const bool spc_enabled;

	void add_space(const int level)
	{
		for (int i = 0; i < level; i += 1)
		{
			printf(" ");
		}
	}

	int execute(
		const int *frozen,
		const int curr_frozen,
		next_node *array,
		int curr_elmnt,
		const int size,
		const int level = 1)
	{
		const int n = size / 2; // Assuming size is the number of symbols
#if _DEBUG_GEN_
		for (int z = 0; z < level; z += 1)
			printf("+  ");
		printf("NODE LEVEL (%d)\n", size);
		for (int z = 0; z < level; z += 1)
			printf("+  ");
		printf("F edge : ");
		for (int i = 0; i < n; i++)
		{
			if (i == n)
				printf(" | ");
			printf("%d", frozen[curr_frozen + i]);
		}
		printf("\n");
#endif

		//
		// Analyse de la branche gauche
		//
		int suml = 0;
		for (int i = 0; i < n; i++)
			suml += frozen[curr_frozen + i];

		//
		//
		//
		int next_elmnt;
		if (suml == n)
		{
			if (n == 1)
			{
#if _DEBUG_GEN_
				for (int z = 0; z < level; z += 1)
					printf("+  ");
				printf("> Leaf rate-0 node found (%d) [elmt : %d]\n", n, curr_elmnt);
#endif
				array[curr_elmnt] = LEAF_RATE_0;
			}
			else
			{
#if _DEBUG_GEN_
				for (int z = 0; z < level; z += 1)
					printf("+  ");
				printf("> Rate-0 node found (%d)  [elmt : %d]\n", n, curr_elmnt);
#endif
				array[curr_elmnt] = RATE_0;
			}
			next_elmnt = curr_elmnt + 1;
		}
		else if (suml == 0)
		{
			if (n == 1)
			{
#if _DEBUG_GEN_
				for (int z = 0; z < level; z += 1)
					printf("+  ");
				printf("> Leaf rate-1 node found (%d) [elmt : %d]\n", n, curr_elmnt);
#endif
				array[curr_elmnt] = LEAF_RATE_1_FROM_F;
			}
			else
			{
#if _DEBUG_GEN_
				for (int z = 0; z < level; z += 1)
					printf("+  ");
				printf("> Rate-1 node found (%d) [elmt : %d]\n", n, curr_elmnt);
#endif
				array[curr_elmnt] = RATE_1_FROM_F;
			}
			next_elmnt = curr_elmnt + 1;
#ifndef REP_DISABLED
		}
		else if ((suml == (n - 1)) && (frozen[curr_frozen + n - 1] == false))
		{
#if _DEBUG_GEN_
			for (int z = 0; z < level; z += 1)
				printf("+  ");
			printf("> Leaf REP_F node found (%d) [elmt : %d]\n", n, curr_elmnt);
#endif
			array[curr_elmnt] = REP_FROM_F;
			next_elmnt = curr_elmnt + 1;
#endif

#ifndef SPC_DISABLED
		}
		else if (spc_enabled && (suml == 1) && (frozen[curr_frozen] == true))
		{
#if _DEBUG_GEN_
			for (int z = 0; z < level; z += 1)
				printf("+  ");
			printf("> Leaf SPC_FROM_F node found (%d) [elmt : %d]\n", n, curr_elmnt);
#endif
			array[curr_elmnt] = SPC_FROM_F;
			next_elmnt = curr_elmnt + 1;
#endif
		}
		else
		{
#if _DEBUG_GEN_
			for (int z = 0; z < level; z += 1)
				printf("+  ");
			printf("> Normal (f) node found (%d) [elmt : %d]\n", n, curr_elmnt);
#endif
			array[curr_elmnt] = MID_NODE_FROM_F;
			next_elmnt = execute(
				frozen,
				curr_frozen,
				array,
				curr_elmnt + 1,
				n,
				level + 1);
		}

		//
		// Analyse de la branche droite
		//
#if _DEBUG_GEN_
		for (int z = 0; z < level; z += 1)
			printf("+  ");
		printf("G edge : ");
		for (int i = 0; i < n; i++)
			printf("%d", frozen[curr_frozen + n + i]);
		printf("\n");
#endif
		//
		//
		//
		int sumr = 0;
		for (int i = 0; i < n; i++)
			sumr += frozen[curr_frozen + n + i];
		//
		//
		//

		if (sumr == n)
		{
			if (n == 1)
			{
#if _DEBUG_GEN_
				for (int z = 0; z < level; z += 1)
					printf("+  ");
				printf("> Leaf rate-0 node found (size = %d) [elmt : %d]\n", n, next_elmnt);
#endif
				array[next_elmnt] = LEAF_RATE_0;
			}
			else
			{
#if _DEBUG_GEN_
				for (int z = 0; z < level; z += 1)
					printf("+  ");
				printf("> Rate-0 node found (size = %d) [elmt : %d]\n", n, next_elmnt);
#endif
				array[next_elmnt] = RATE_0;
			}
			return next_elmnt + 1;
		}
		else if (sumr == 0)
		{
			if (n == 1)
			{
#if _DEBUG_GEN_
				for (int z = 0; z < level; z += 1)
					printf("+  ");
				printf("> Leaf rate-1 node found (size = %d) [elmt : %d]\n", n, next_elmnt);
#endif
				array[next_elmnt] = LEAF_RATE_1_FROM_G;
			}
			else
			{
#if _DEBUG_GEN_
				for (int z = 0; z < level; z += 1)
					printf("+  ");
				printf("> Rate-1 node found (size = %d) [elmt : %d]\n", n, next_elmnt);
#endif
				array[next_elmnt] = RATE_1_FROM_G;
			}
			return next_elmnt + 1;
#ifndef REP_DISABLED
		}
		else if ((sumr == (n - 1)) && (frozen[curr_frozen + size - 1] == false))
		{
#if _DEBUG_GEN_
			for (int z = 0; z < level; z += 1)
				printf("+  ");
			printf("> Node REP_G node found (%d) [elmt : %d]\n", n, next_elmnt);
#endif
			array[next_elmnt] = REP_FROM_G;
			return next_elmnt + 1;
#endif

#ifndef SPC_DISABLED
		}
		else if (spc_enabled && (sumr == 1) && (frozen[curr_frozen] == true))
		{
#if _DEBUG_GEN_
			for (int z = 0; z < level; z += 1)
				printf("+  ");
			printf("> Node SPC_FROM_G node found (%d) [elmt : %d]\n", n, next_elmnt);
#endif
			array[next_elmnt] = SPC_FROM_G;
			return next_elmnt + 1;
#endif
		}
		else
		{
#if _DEBUG_GEN_
			for (int z = 0; z < level; z += 1)
				printf("+  ");
			printf(" >Normal (g) node found (size = %d) [elmt : %d]\n", n, next_elmnt);
#endif
			array[next_elmnt] = MID_NODE_FROM_G;
			int final_elmnt = execute(
				frozen,
				curr_frozen + n,
				array,
				next_elmnt + 1,
				n,
				level + 1);
			return final_elmnt;
		}
	}
};

#endif // FROZEN_TREE_H
