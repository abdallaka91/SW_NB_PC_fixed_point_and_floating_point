// ============================================================
//  bench_top_half_inplace.cpp
//
//  Tri IN-PLACE d'un buffer de N int64_t (N pair, N = 2..64).
//  Apres appel, les N/2 plus grandes valeurs sont en tete :
//      data[0 .. N/2-1]  triees en ordre DECROISSANT (data[0] = max).
//  La moitie basse (data[N/2 .. N-1]) contient le reste, dans un
//  ordre non specifie (pour le reseau elague, volontairement pas trie).
//
//  Interface : void top_half_xxx<N>(int64_t* data);
//
//  Approches : (A) partial_sort  (B) sort
//              (C) reseau complet (D) reseau elague
//
//  g++   -O3 -march=native -std=c++17 bench_top_half_inplace.cpp -o bench
//  clang++ -O3 -march=native -std=c++17 bench_top_half_inplace.cpp -o bench
// ============================================================

#include <cstdint>
#include <cstddef>
#include <utility>
#include <algorithm>
#include <functional>
#include <random>
#include <chrono>
#include <cstdio>
#include <vector>
#include <limits>

// ------------------------------------------------------------
//  Comparateur sans branche : a recoit le max, b le min (decroissant).
// ------------------------------------------------------------
static inline void cmp_swap_desc(int64_t* a, int64_t* b) {
    int64_t x = *a, y = *b;
    int64_t mn = x < y ? x : y;
    int64_t mx = x < y ? y : x;
    *a = mx;
    *b = mn;
}

// ------------------------------------------------------------
//  Reseau complet (Bose-Nelson), genere a la compilation.
// ------------------------------------------------------------
template <size_t N>
struct FullNetwork {
    std::pair<size_t, size_t> cmp[N * N];
    size_t count = 0;
    constexpr void emit(size_t i, size_t j) { cmp[count++] = {i, j}; }
    constexpr void merge(size_t i, size_t li, size_t j, size_t lj) {
        if (li == 1 && lj == 1) { emit(i, j); }
        else if (li == 1 && lj == 2) { emit(i, j + 1); emit(i, j); }
        else if (li == 2 && lj == 1) { emit(i, j); emit(i + 1, j); }
        else {
            size_t li1 = li / 2;
            size_t lj1 = (li & 1) ? lj / 2 : (lj + 1) / 2;
            merge(i, li1, j, lj1);
            merge(i + li1, li - li1, j + lj1, lj - lj1);
            merge(i + li1, li - li1, j, lj1);
        }
    }
    constexpr void sort(size_t i, size_t len) {
        if (len < 2) return;
        size_t m = len / 2;
        sort(i, m); sort(i + m, len - m);
        merge(i, m, i + m, len - m);
    }
    constexpr FullNetwork() { sort(0, N); }
};

// ------------------------------------------------------------
//  Reseau elague : garde seulement les comparateurs influencant
//  une des K=N/2 premieres positions (pertinence a rebours).
// ------------------------------------------------------------
template <size_t N, size_t K>
struct PrunedNetwork {
    std::pair<size_t, size_t> cmp[N * N];
    size_t count = 0;
    constexpr PrunedNetwork() {
        FullNetwork<N> full{};
        bool relevant[N] = {};
        for (size_t p = 0; p < K; ++p) relevant[p] = true;
        size_t keep[N * N]; size_t nkeep = 0;
        for (size_t t = full.count; t-- > 0; ) {
            size_t i = full.cmp[t].first, j = full.cmp[t].second;
            if (relevant[i] || relevant[j]) {
                keep[nkeep++] = t; relevant[i] = true; relevant[j] = true;
            }
        }
        for (size_t k = nkeep; k-- > 0; ) cmp[count++] = full.cmp[keep[k]];
    }
};

template <size_t N>
inline constexpr FullNetwork<N> full_for = FullNetwork<N>{};
template <size_t N>
inline constexpr PrunedNetwork<N, N / 2> pruned_for = PrunedNetwork<N, N / 2>{};

template <size_t N, const auto& NET, size_t... I>
static inline void apply_impl(int64_t* a, std::index_sequence<I...>) {
    ((cmp_swap_desc(a + NET.cmp[I].first, a + NET.cmp[I].second)), ...);
}
template <size_t N>
static inline void apply_full(int64_t* a) {
    apply_impl<N, full_for<N>>(a, std::make_index_sequence<full_for<N>.count>{});
}
template <size_t N>
static inline void apply_pruned(int64_t* a) {
    apply_impl<N, pruned_for<N>>(a, std::make_index_sequence<pruned_for<N>.count>{});
}

// ============================================================
//  Implementations IN-PLACE : void f<N>(int64_t* data)
//  Apres appel : data[0..N/2-1] = N/2 plus grands, decroissant.
// ============================================================
template <size_t N>
void top_half_partial(int64_t* data) {
    constexpr size_t K = N / 2;
    std::partial_sort(data, data + K, data + N, std::greater<int64_t>{});
}
template <size_t N>
void top_half_sort(int64_t* data) {
    std::sort(data, data + N, std::greater<int64_t>{});
}
template <size_t N>
void top_half_full(int64_t* data) {
    apply_full<N>(data);
}
template <size_t N>
void top_half_pruned(int64_t* data) {
    apply_pruned<N>(data);
}
