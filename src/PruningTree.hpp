/*
 * Copyright Université Rennes and Université Bretagne Sud
 * Contributors: Bertrand Le Gal   (2025-2026)
 *               Abdallah Abdallah (2025-2026)
 *               Camille  Monière  (2025-2026)
 *
 * bertrand.le-gal@univ-rennes.fr
 * abdallah.abdallah@univ-ubs.fr
 * camille.moniere@univ-ubs.fr
 *
 * This software is governed by the CeCILL license under French law and
 * abiding by the rules of distribution of free software. You can use,
 * modify and/or redistribute the software under the terms of the CeCILL
 * license as circulated by CEA, CNRS and INRIA at the following URL:
 * http://www.cecill.info
 */

#pragma once

#include <bit>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <string_view>
#include <vector>

// ---------------------------------------------------------------------------
// Node type enumeration
// ---------------------------------------------------------------------------

enum class NodeType : int
{
    Rate0FromF,
    Rate0FromG,
    Rate1FromF,
    Rate1FromG,
    RepFromF,
    RepFromG,
    SpcFromF,
    SpcFromG,
    LeafRate0FromF,
    LeafRate0FromG,
    LeafRate1FromF,
    LeafRate1FromG,
    MidNodeFromF,
    MidNodeFromG,
};

static constexpr std::string_view node_type_names[] = {
    "RATE_0_FROM_F",        // 0  Rate0FromF
    "RATE_0_FROM_G",        // 1  Rate0FromG
    "RATE_1_FROM_F",        // 2  Rate1FromF
    "RATE_1_FROM_G",        // 3  Rate1FromG
    "REP_FROM_F",           // 4  RepFromF
    "REP_FROM_G",           // 5  RepFromG
    "SPC_FROM_F",           // 6  SpcFromF
    "SPC_FROM_G",           // 7  SpcFromG
    "LEAF_RATE_0_FROM_F",   // 8  LeafRate0FromF
    "LEAF_RATE_0_FROM_G",   // 9  LeafRate0FromG
    "LEAF_RATE_1_FROM_F",   // 10 LeafRate1FromF
    "LEAF_RATE_1_FROM_G",   // 11 LeafRate1FromG
    "MID_NODE_FROM_F",      // 12 MidNodeFromF
    "MID_NODE_FROM_G",      // 13 MidNodeFromG
};

static constexpr std::string_view to_string(NodeType type) noexcept
{
    const auto idx = static_cast<std::size_t>(type);
    assert(idx < std::size(node_type_names) && "NodeType value out of range");
    return node_type_names[idx];
}

// ---------------------------------------------------------------------------
// FrozenTree class
// ---------------------------------------------------------------------------

class PruningTree
{
public:
    bool rate0_enabled = true;
    bool rate1_enabled = true;
    bool rep_enabled   = true;
    bool spc_enabled   = true;
    bool debug_enabled = false;

    // n is used as a capacity hint for the internal node sequence.
    explicit PruningTree(int n,
                         bool rate0_enabled = true,
                         bool rate1_enabled = true,
                         bool rep_enabled   = true,
                         bool spc_enabled   = true,
                         bool debug_enabled = false)
        : rate0_enabled(rate0_enabled)
        , rate1_enabled(rate1_enabled)
        , rep_enabled(rep_enabled)
        , spc_enabled(spc_enabled)
        , debug_enabled(debug_enabled)
    {
        node_sequence.reserve(2 * n);
        node_levels.reserve(2 * n);
    }

    // Analyse the frozen bit vector and build the node sequence.
    // Preconditions: frozen.size() >= 2 and frozen.size() must be a power of 2.
    void analyze(const std::vector<int>& frozen)
    {
        assert(frozen.size() >= 2 && "frozen vector must have at least 2 elements");
        assert(std::has_single_bit(frozen.size()) && "frozen vector size must be a power of 2");

        if (debug_enabled) print_frozen(frozen);

        node_sequence.clear();
        node_levels.clear();
        traverse(frozen, 0, static_cast<int>(frozen.size()));

        if (debug_enabled) printf("-> #elements: %zu\n", node_sequence.size());
    }

    // Print the full node sequence with tree indentation.
    void dump() const
    {
        printf("################################################\n");
        for (int i = 0; i < static_cast<int>(node_sequence.size()); ++i)
        {
            for (int d = 0; d < node_levels[i]; ++d) printf("|  ");
            printf("[%3d] > %s\n", i, to_string(node_sequence[i]).data());
        }
        if (!rate0_enabled) printf("> Note: Rate-0 is disabled.\n");
        if (!rate1_enabled) printf("> Note: Rate-1 is disabled.\n");
        if (!rep_enabled)   printf("> Note: REP is disabled.\n");
        if (!spc_enabled)   printf("> Note: SPC is disabled.\n");
        printf("################################################\n");
    }

    [[nodiscard]] const std::vector<NodeType>& sequence() const noexcept { return node_sequence; }

    std::vector<NodeType> node_sequence;
private:
    std::vector<int>      node_levels;   // depth of each node, parallel to node_sequence

    // -----------------------------------------------------------------------
    // Helpers
    // -----------------------------------------------------------------------

    void push_node(NodeType type, int level)
    {
        node_sequence.push_back(type);
        node_levels.push_back(level);
    }

    static int sum_range(const int* frozen, int offset, int length) noexcept
    {
        int s = 0;
        for (int i = 0; i < length; ++i)
            s += frozen[offset + i];
        return s;
    }

    static bool is_rep(int sum, int n, const int* frozen, int last_idx) noexcept
    {
        return (sum == n - 1) && (frozen[last_idx] == 0);
    }

    static bool is_spc(int sum, const int* frozen, int first_idx) noexcept
    {
        return (sum == 1) && (frozen[first_idx] == 1);
    }

    static void print_frozen(const std::vector<int>& frozen)
    {
        printf("\nFrozen vector [size = %zu]:\n | ", frozen.size());
        for (int i = 0; i < static_cast<int>(frozen.size()); ++i)
        {
            if (i > 0 && (i % 16) == 0) printf("\n | ");
            else if (i > 0 && (i % 8) == 0) printf(" | ");
            printf("%2d ", frozen[i]);
        }
        printf("|\n");
    }

    // -----------------------------------------------------------------------
    // Branch classifiers
    // Each method appends one node to node_sequence, then recurses if needed.
    // -----------------------------------------------------------------------

    void classify_f(const std::vector<int>& frozen, int offset, int half, int sum, int level)
    {
        // Leaf nodes must always be classified, regardless of flags,
        // to avoid recursing into half=0 which causes a segfault.
        if (half == 1)
        {
            if (sum == 1)  push_node(NodeType::LeafRate0FromF, level);  // frozen
            else           push_node(NodeType::LeafRate1FromF, level);  // free
            return;
        }
        if (rate0_enabled && sum == half)
        {
            push_node(NodeType::Rate0FromF, level);
            return;
        }
        if (rate1_enabled && sum == 0)
        {
            push_node(NodeType::Rate1FromF, level);
            return;
        }
        if (rep_enabled)
        {
            if (is_rep(sum, half, frozen.data(), offset + half - 1))
            {
                push_node(NodeType::RepFromF, level);
                return;
            }
        }
        if (spc_enabled)
        {
            if (is_spc(sum, frozen.data(), offset))
            {
                push_node(NodeType::SpcFromF, level);
                return;
            }
        }
        push_node(NodeType::MidNodeFromF, level);
        traverse(frozen, offset, half, level + 1);
    }

    void classify_g(const std::vector<int>& frozen, int offset, int half, int size, int sum, int level)
    {
        // Leaf nodes must always be classified, regardless of flags,
        // to avoid recursing into half=0 which causes a segfault.
        if (half == 1)
        {
            if (sum == 1)  push_node(NodeType::LeafRate0FromG, level);
            else           push_node(NodeType::LeafRate1FromG, level);
            return;
        }
        if (rate0_enabled && sum == half)
        {
            push_node(NodeType::Rate0FromG, level);
            return;
        }
        if (rate1_enabled && sum == 0)
        {
            push_node(NodeType::Rate1FromG, level);
            return;
        }
        if (rep_enabled)
        {
            if (is_rep(sum, half, frozen.data(), offset + size - 1))
            {
                push_node(NodeType::RepFromG, level);
                return;
            }
        }
        if (spc_enabled)
        {
            if (is_spc(sum, frozen.data(), offset + half))
            {
                push_node(NodeType::SpcFromG, level);
                return;
            }
        }
        push_node(NodeType::MidNodeFromG, level);
        traverse(frozen, offset + half, half, level + 1);
    }

    // -----------------------------------------------------------------------
    // Core recursive tree traversal
    // -----------------------------------------------------------------------

    // Appends nodes for the left (F) then right (G) sub-trees to node_sequence.
    void traverse(const std::vector<int>& frozen, int offset, int size, int level = 1)
    {
        const int half = size / 2;

        // --- Left (F) branch ---
        const int suml = sum_range(frozen.data(), offset, half);
        classify_f(frozen, offset, half, suml, level);

        // --- Right (G) branch ---
        const int sumr = sum_range(frozen.data(), offset + half, half);
        classify_g(frozen, offset, half, size, sumr, level);
    }
};